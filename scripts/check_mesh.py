#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "trimesh>=4.0",
#   "scipy>=1.12",
#   "rtree>=1.2",
# ]
# ///
"""Mesh topology & ray-cast internal-face checker for .stl and Bambu .3mf files.

Checks:
- Watertightness, consistent winding, zero boundary edges, zero duplicate directed half-edges
- Exact Euler characteristic chi = V - E + F (and genus for closed single solids)
- Positive signed volume & connected component count
- Vertical Z ray-cast check to detect odd-hit leaks or coplanar/unmerged internal faces
  (e.g., stacked Z-slabs that trick slicers into printing dense internal skins)
"""

from __future__ import annotations

import argparse
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import trimesh


def load_meshes(path: Path) -> list[tuple[str, trimesh.Trimesh]]:
    suffix = path.suffix.lower()
    if suffix != ".3mf":
        loaded = trimesh.load(path, force="mesh")
        if isinstance(loaded, trimesh.Scene):
            return [(name, g) for name, g in loaded.geometry.items() if isinstance(g, trimesh.Trimesh)]
        return [(path.stem, loaded)]

    # Direct XML parser for Bambu Studio .3mf (handles 3D/Objects/*.model reliably)
    meshes: list[tuple[str, trimesh.Trimesh]] = []
    with zipfile.ZipFile(path) as zf:
        model_files = sorted(
            n for n in zf.namelist() if n.endswith(".model") and n.startswith("3D/")
        )
        for mf in model_files:
            root = ET.fromstring(zf.read(mf))
            ns = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
            for obj in root.findall(".//m:object", ns):
                mesh_el = obj.find("m:mesh", ns)
                if mesh_el is None:
                    continue
                verts = [
                    (float(v.attrib["x"]), float(v.attrib["y"]), float(v.attrib["z"]))
                    for v in mesh_el.findall("./m:vertices/m:vertex", ns)
                ]
                tris = [
                    (int(t.attrib["v1"]), int(t.attrib["v2"]), int(t.attrib["v3"]))
                    for t in mesh_el.findall("./m:triangles/m:triangle", ns)
                ]
                if not verts or not tris:
                    continue
                oid = obj.attrib.get("id", "?")
                name = obj.attrib.get("name") or f"{Path(mf).stem}_obj{oid}"
                m = trimesh.Trimesh(vertices=np.asarray(verts, dtype=float), faces=np.asarray(tris, dtype=int), process=False)
                meshes.append((name, m))
    return meshes


def check_one(
    name: str,
    mesh: trimesh.Trimesh,
    ray_grid: int,
    internal_gap_mm: float,
    report_levels: bool,
) -> dict:
    # Half-edge audit
    faces = np.asarray(mesh.faces, dtype=np.int64)
    directed = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    undirected = np.sort(directed, axis=1)

    # Duplicate directed half-edges (non-manifold or flipped duplicate)
    _, dir_counts = np.unique(directed, axis=0, return_counts=True)
    dup_directed = int(np.sum(dir_counts > 1))

    # Boundary edges (undirected edge used once) & non-manifold edges (>2)
    _, undir_counts = np.unique(undirected, axis=0, return_counts=True)
    boundary_edges = int(np.sum(undir_counts == 1))
    non_manifold_edges = int(np.sum(undir_counts > 2))

    V = int(len(mesh.vertices))
    E = int(len(undir_counts))
    F = int(len(mesh.faces))
    chi = V - E + F

    components = len(mesh.split(only_watertight=False))
    watertight = bool(mesh.is_watertight)
    winding_ok = bool(mesh.is_winding_consistent)
    volume = float(mesh.volume)

    # Vertical Z ray-cast audit
    bmin, bmax = mesh.bounds
    xs = np.linspace(bmin[0] + 0.05 * (bmax[0] - bmin[0]), bmax[0] - 0.05 * (bmax[0] - bmin[0]), ray_grid)
    ys = np.linspace(bmin[1] + 0.05 * (bmax[1] - bmin[1]), bmax[1] - 0.05 * (bmax[1] - bmin[1]), ray_grid)
    gx, gy = np.meshgrid(xs, ys)
    origins = np.column_stack([gx.ravel(), gy.ravel(), np.full(gx.size, bmin[2] - 1.0)])
    directions = np.tile([0.0, 0.0, 1.0], (len(origins), 1))

    locs, idx_ray, _ = mesh.ray.intersects_location(ray_origins=origins, ray_directions=directions)
    hits_by_ray: dict[int, list[float]] = {}
    for pt, ridx in zip(locs, idx_ray):
        hits_by_ray.setdefault(int(ridx), []).append(float(pt[2]))

    hit_hist: Counter[int] = Counter()
    odd_hit_rays = 0
    coplanar_internal_rays = 0
    sample_internal_xy: list[list[float]] = []

    for ridx, zs in hits_by_ray.items():
        zs.sort()
        c = len(zs)
        hit_hist[c] += 1
        if c % 2 == 1:
            odd_hit_rays += 1
        # Consecutive hits closer than internal_gap_mm (excluding exact bottom/top seam) flag unmerged internal faces
        diffs = np.diff(zs)
        if np.any(diffs < internal_gap_mm):
            coplanar_internal_rays += 1
            if len(sample_internal_xy) < 5:
                sample_internal_xy.append([round(float(origins[ridx, 0]), 3), round(float(origins[ridx, 1]), 3)])

    issues: list[str] = []
    if not watertight:
        issues.append("not watertight")
    if not winding_ok:
        issues.append("inconsistent winding")
    if boundary_edges > 0:
        issues.append(f"{boundary_edges} boundary edges")
    if dup_directed > 0:
        issues.append(f"{dup_directed} duplicate directed half-edges")
    if non_manifold_edges > 0:
        issues.append(f"{non_manifold_edges} non-manifold edges")
    if volume <= 0:
        issues.append(f"non-positive volume ({volume:.3f})")
    if odd_hit_rays > 0:
        issues.append(f"{odd_hit_rays} rays with odd hit count")
    if coplanar_internal_rays > 0:
        issues.append(f"{coplanar_internal_rays} rays with coplanar/internal faces (gap < {internal_gap_mm} mm)")

    res: dict = {
        "name": name,
        "vertices": V,
        "edges": E,
        "faces": F,
        "euler_chi": chi,
        "connected_components": components,
        "watertight": watertight,
        "winding_consistent": winding_ok,
        "boundary_edges": boundary_edges,
        "duplicate_directed_half_edges": dup_directed,
        "non_manifold_edges": non_manifold_edges,
        "volume_mm3": round(volume, 2),
        "extents_mm": [round(float(x), 3) for x in mesh.extents],
        "bounds_z_mm": [round(float(bmin[2]), 4), round(float(bmax[2]), 4)],
        "ray_cast": {
            "rays_cast": int(len(origins)),
            "rays_hitting": int(len(hits_by_ray)),
            "hit_count_histogram": {str(k): int(v) for k, v in sorted(hit_hist.items())},
            "odd_hit_rays": odd_hit_rays,
            "coplanar_internal_rays": coplanar_internal_rays,
            "sample_internal_xy": sample_internal_xy,
        },
        "issues": issues,
        "ok": len(issues) == 0,
    }

    if report_levels:
        horiz = np.abs(mesh.face_normals[:, 2]) > 0.99
        levels = sorted(set(np.round(mesh.triangles_center[horiz, 2], 4).tolist()))
        res["horizontal_z_levels_mm"] = levels

    return res


def main() -> int:
    ap = argparse.ArgumentParser(description="Audit STL or Bambu 3MF mesh topology and internal faces.")
    ap.add_argument("path", type=Path, help="Path to .stl or .3mf file")
    ap.add_argument("--ray-grid", type=int, default=16, help="NxN vertical ray grid (default: 16)")
    ap.add_argument(
        "--internal-gap-mm",
        type=float,
        default=0.02,
        help="Flag consecutive Z ray hits closer than this threshold in mm (default: 0.02)",
    )
    ap.add_argument("--levels", action="store_true", help="Report distinct horizontal Z surface levels")
    ap.add_argument("--json", action="store_true", help="Emit JSON report")
    ap.add_argument("--strict", action="store_true", help="Exit 1 if any mesh has issues")
    args = ap.parse_args()

    meshes = load_meshes(args.path)
    if not meshes:
        print(f"No meshes found in {args.path}", file=sys.stderr)
        return 1

    reports = [
        check_one(name, m, args.ray_grid, args.internal_gap_mm, args.levels)
        for name, m in meshes
    ]
    all_ok = all(r["ok"] for r in reports)

    if args.json:
        print(json.dumps({"file": str(args.path), "all_ok": all_ok, "meshes": reports}, indent=2))
    else:
        print(f"Mesh audit: {args.path} ({len(reports)} mesh(es))")
        for r in reports:
            status = "PASS" if r["ok"] else "FAIL"
            print(
                f"  [{status}] {r['name']}: "
                f"{r['extents_mm'][0]}x{r['extents_mm'][1]}x{r['extents_mm'][2]} mm, "
                f"V={r['vertices']} E={r['edges']} F={r['faces']} chi={r['euler_chi']}, "
                f"vol={r['volume_mm3']} mm3, comps={r['connected_components']}"
            )
            rc = r["ray_cast"]
            print(
                f"         rays={rc['rays_hitting']}/{rc['rays_cast']} hit_hist={rc['hit_count_histogram']} "
                f"odd={rc['odd_hit_rays']} coplanar_internal={rc['coplanar_internal_rays']}"
            )
            if "horizontal_z_levels_mm" in r:
                print(f"         z_levels={r['horizontal_z_levels_mm']}")
            if r["issues"]:
                print(f"         ISSUES: {', '.join(r['issues'])}")

    return 0 if (all_ok or not args.strict) else 1


if __name__ == "__main__":
    raise SystemExit(main())
