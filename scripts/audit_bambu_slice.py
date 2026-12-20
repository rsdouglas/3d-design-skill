#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
# ]
# ///
"""Headless Bambu Studio CLI slice & G-code auditor.

Runs BambuStudio --slice 0 into a temporary directory, then audits:
- result.json return_code, print time, filament mass, and feature_type_times
  (Overhang wall, Gap infill, Outer/Inner wall, etc.)
- plate_1.gcode G2/G3 arc ratios on Outer wall and Inner wall
- G1-to-G1 consecutive segment corner angles (p50, p90, p99)
- Effective CONFIG_BLOCK overrides against --expect key=value assertions
- Optional extruded-dE Center of Gravity (CG) integration (--cg)
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

DEFAULT_BAMBU_BIN = "/Applications/BambuStudio.app/Contents/MacOS/BambuStudio"
COORD_RE = re.compile(r"([XYZIJEF])([-+]?\d*\.?\d+)")


def parse_gcode(gcode_path: Path, compute_cg: bool) -> dict:
    feature = "Unknown"
    in_config = False
    config: dict[str, str] = {}

    feat_counts: dict[str, dict[str, int]] = defaultdict(lambda: {"G1": 0, "G2G3": 0})
    feat_lengths: dict[str, dict[str, float]] = defaultdict(lambda: {"G1": 0.0, "G2G3": 0.0})
    wall_angles: dict[str, list[float]] = defaultdict(list)

    x = y = z = 0.0
    rel_e = True  # Bambu defaults to M83 relative extrusion; track M82/M83
    e_abs = 0.0
    prev_vec: dict[str, tuple[float, float] | None] = defaultdict(lambda: None)

    cg_e_sum = 0.0
    cg_x_sum = 0.0
    cg_y_sum = 0.0
    cg_z_sum = 0.0

    with gcode_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(";"):
                if line == "; CONFIG_BLOCK_START":
                    in_config = True
                elif line == "; CONFIG_BLOCK_END":
                    in_config = False
                elif in_config and " = " in line:
                    k, v = line[1:].strip().split(" = ", 1)
                    config[k.strip()] = v.strip()
                elif line.startswith("; FEATURE:"):
                    feature = line.split(":", 1)[1].strip()
                    prev_vec[feature] = None
                elif line.startswith("; TYPE:"):
                    feature = line.split(":", 1)[1].strip()
                    prev_vec[feature] = None
                continue

            # Strip inline comments
            if ";" in line:
                line = line.split(";", 1)[0].strip()
            if not line:
                continue

            cmd = line.split(None, 1)[0]
            if cmd == "M83":
                rel_e = True
                continue
            if cmd == "M82":
                rel_e = False
                continue
            if cmd == "G92":
                vals = {m.group(1): float(m.group(2)) for m in COORD_RE.finditer(line)}
                if "E" in vals:
                    e_abs = vals["E"]
                continue
            if cmd not in ("G0", "G1", "G2", "G3"):
                continue

            vals = {m.group(1): float(m.group(2)) for m in COORD_RE.finditer(line)}
            nx = vals.get("X", x)
            ny = vals.get("Y", y)
            nz = vals.get("Z", z)
            if "E" in vals:
                de = vals["E"] if rel_e else (vals["E"] - e_abs)
                if not rel_e:
                    e_abs = vals["E"]
            else:
                de = 0.0

            dx, dy = nx - x, ny - y
            seg_len = math.hypot(dx, dy)

            if de > 0 and seg_len > 1e-6:
                if cmd == "G1":
                    feat_counts[feature]["G1"] += 1
                    feat_lengths[feature]["G1"] += seg_len
                    if feature in ("Outer wall", "Inner wall"):
                        pv = prev_vec[feature]
                        ux, uy = dx / seg_len, dy / seg_len
                        if pv is not None:
                            dot = max(-1.0, min(1.0, pv[0] * ux + pv[1] * uy))
                            ang = math.degrees(math.acos(dot))
                            wall_angles[feature].append(ang)
                        prev_vec[feature] = (ux, uy)
                elif cmd in ("G2", "G3"):
                    # Approximate arc length using chord if I/J present
                    ii = vals.get("I", 0.0)
                    jj = vals.get("J", 0.0)
                    r = math.hypot(ii, jj)
                    if r > 1e-6:
                        cx, cy = x + ii, y + jj
                        a0 = math.atan2(y - cy, x - cx)
                        a1 = math.atan2(ny - cy, nx - cx)
                        da = (a0 - a1) if cmd == "G2" else (a1 - a0)
                        while da <= 0:
                            da += 2 * math.pi
                        arc_len = r * da
                    else:
                        arc_len = seg_len
                    feat_counts[feature]["G2G3"] += 1
                    feat_lengths[feature]["G2G3"] += arc_len
                    prev_vec[feature] = None

                if compute_cg:
                    mx, my, mz = 0.5 * (x + nx), 0.5 * (y + ny), 0.5 * (z + nz)
                    cg_e_sum += de
                    cg_x_sum += de * mx
                    cg_y_sum += de * my
                    cg_z_sum += de * mz
            else:
                prev_vec[feature] = None

            x, y, z = nx, ny, nz

    walls_summary = {}
    for wname in ("Outer wall", "Inner wall"):
        c = feat_counts[wname]
        l = feat_lengths[wname]
        tot_l = l["G1"] + l["G2G3"]
        arc_pct = (100.0 * l["G2G3"] / tot_l) if tot_l > 0 else 0.0
        angs = wall_angles.get(wname, [])
        walls_summary[wname] = {
            "g1_moves": c["G1"],
            "g2g3_moves": c["G2G3"],
            "g1_length_mm": round(l["G1"], 1),
            "g2g3_length_mm": round(l["G2G3"], 1),
            "arc_length_pct": round(arc_pct, 1),
            "g1_corner_deg_p50": round(float(np.percentile(angs, 50)), 2) if angs else None,
            "g1_corner_deg_p90": round(float(np.percentile(angs, 90)), 2) if angs else None,
            "g1_corner_deg_p99": round(float(np.percentile(angs, 99)), 2) if angs else None,
        }

    out: dict = {"walls": walls_summary, "config": config}
    if compute_cg and cg_e_sum > 0:
        out["extruded_cg"] = {
            "x_mm": round(cg_x_sum / cg_e_sum, 3),
            "y_mm": round(cg_y_sum / cg_e_sum, 3),
            "z_mm": round(cg_z_sum / cg_e_sum, 3),
            "total_e_mm": round(cg_e_sum, 1),
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Headless Bambu Studio CLI slice & G-code audit.")
    ap.add_argument("path", type=Path, help="Path to .3mf file")
    ap.add_argument(
        "--bambu-bin",
        default=os.environ.get("BAMBU_STUDIO_BIN", DEFAULT_BAMBU_BIN),
        help="Path to BambuStudio executable",
    )
    ap.add_argument("--plate", type=int, default=0, help="Plate index for --slice (0 = all plates, default: 0)")
    ap.add_argument("--expect", action="append", default=[], help="Assert effective config key=value (repeatable)")
    ap.add_argument("--max-overhang-s", type=float, default=None, help="Fail if Overhang wall time exceeds this (s)")
    ap.add_argument("--max-gap-infill-s", type=float, default=None, help="Fail if Gap infill time exceeds this (s)")
    ap.add_argument("--cg", action="store_true", help="Integrate extruded filament dE for true printed CG")
    ap.add_argument("--keep-dir", type=Path, default=None, help="Keep slice output in this directory")
    ap.add_argument("--json", action="store_true", help="Emit JSON report")
    args = ap.parse_args()

    if not Path(args.bambu_bin).exists():
        print(f"BambuStudio binary not found at: {args.bambu_bin}", file=sys.stderr)
        return 1

    tmp_ctx = None
    if args.keep_dir:
        out_dir = args.keep_dir
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="bs_audit_")
        out_dir = Path(tmp_ctx.name)

    try:
        cmd = [args.bambu_bin, "--slice", str(args.plate), "--outputdir", str(out_dir), str(args.path.resolve())]
        proc = subprocess.run(cmd, capture_output=True, text=True)

        result_path = out_dir / "result.json"
        if not result_path.exists():
            print(f"BambuStudio failed (exit {proc.returncode}); no result.json.\n{proc.stderr}", file=sys.stderr)
            return 1

        result = json.loads(result_path.read_text())
        rc = result.get("return_code", -1)
        issues: list[str] = []
        if rc != 0:
            issues.append(f"BambuStudio return_code={rc}: {result.get('error_string')}")

        plates_report = []
        for plate in result.get("sliced_plates", []):
            pid = plate.get("id", 1)
            ft = plate.get("feature_type_times", {})
            overhang_s = float(ft.get("Overhang wall", 0.0))
            gap_s = float(ft.get("Gap infill", 0.0))
            if args.max_overhang_s is not None and overhang_s > args.max_overhang_s:
                issues.append(f"plate {pid}: Overhang wall {overhang_s:.1f}s > {args.max_overhang_s}s")
            if args.max_gap_infill_s is not None and gap_s > args.max_gap_infill_s:
                issues.append(f"plate {pid}: Gap infill {gap_s:.1f}s > {args.max_gap_infill_s}s")

            gcode_path = out_dir / f"plate_{pid}.gcode"
            gcode_audit = parse_gcode(gcode_path, args.cg) if gcode_path.exists() else {}

            expect_results = {}
            cfg = gcode_audit.get("config", {})
            for expr in args.expect:
                if "=" not in expr:
                    issues.append(f"invalid --expect '{expr}' (want key=value)")
                    continue
                k, want = expr.split("=", 1)
                got = cfg.get(k)
                ok = got == want
                expect_results[k] = {"want": want, "got": got, "ok": ok}
                if not ok:
                    issues.append(f"plate {pid}: config {k}={got!r}, expected {want!r}")

            filaments = plate.get("filaments", [])
            total_g = sum(float(f.get("total_used_g", 0.0)) for f in filaments)
            plates_report.append(
                {
                    "plate_id": pid,
                    "print_time_s": round(float(plate.get("main_predication", 0.0)), 1),
                    "filament_g": round(total_g, 2),
                    "overhang_wall_s": round(overhang_s, 1),
                    "gap_infill_s": round(gap_s, 1),
                    "feature_type_times_s": {k: round(float(v), 1) for k, v in sorted(ft.items())},
                    "walls": gcode_audit.get("walls", {}),
                    "extruded_cg": gcode_audit.get("extruded_cg"),
                    "expect": expect_results,
                }
            )

        summary = {
            "file": str(args.path),
            "return_code": rc,
            "error_string": result.get("error_string"),
            "layer_height": round(float(result.get("layer_height", 0.0)), 4),
            "plates": plates_report,
            "issues": issues,
            "ok": len(issues) == 0,
        }

        if args.json:
            print(json.dumps(summary, indent=2))
        else:
            status = "PASS" if summary["ok"] else "FAIL"
            print(f"[{status}] Slice audit: {args.path} (rc={rc}, layer_height={summary['layer_height']} mm)")
            for pr in plates_report:
                mins = pr["print_time_s"] / 60.0
                print(
                    f"  Plate {pr['plate_id']}: {mins:.1f} min, {pr['filament_g']} g, "
                    f"Overhang={pr['overhang_wall_s']}s, GapInfill={pr['gap_infill_s']}s"
                )
                for wname, ws in pr["walls"].items():
                    print(
                        f"    {wname:10s}: G2/G3={ws['arc_length_pct']:5.1f}% "
                        f"({ws['g2g3_moves']} arcs, {ws['g1_moves']} G1), "
                        f"G1 corner p50={ws['g1_corner_deg_p50']} deg p90={ws['g1_corner_deg_p90']} deg"
                    )
                if pr.get("extruded_cg"):
                    cg = pr["extruded_cg"]
                    print(f"    Extruded CG: X={cg['x_mm']} Y={cg['y_mm']} Z={cg['z_mm']} mm (E={cg['total_e_mm']} mm)")
                for k, er in pr["expect"].items():
                    mark = "OK" if er["ok"] else "MISMATCH"
                    print(f"    config {k}: {er['got']!r} [{mark}]")
            if issues:
                print("  ISSUES:")
                for iss in issues:
                    print(f"    - {iss}")

        return 0 if summary["ok"] else 1
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    raise SystemExit(main())
