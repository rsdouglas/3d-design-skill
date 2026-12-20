#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "trimesh>=4.0",
#   "shapely>=2.0",
#   "manifold3d>=2.5",
#   "mapbox-earcut>=1.0",
#   "opencv-python-headless>=4.9",
#   "pillow>=10.0",
#   "scipy>=1.12",
# ]
# ///
"""Convert 2D PNG artwork (with alpha) into printable cutter & stamp STLs + overlay proof.

Subcommands:
  build  Extract smoothed silhouette + Zhang-Suen thinned ink centerline ridges -> cutter & stamp STLs
  proof  Reload exported stamp STL, rasterize top faces onto source artwork, compute ink-distance metrics
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import cv2
import numpy as np
from PIL import Image, ImageDraw, ImageOps
from shapely import affinity
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union
import trimesh


def zhang_suen_thin(binary: np.ndarray) -> np.ndarray:
    a = np.pad(binary.astype(bool), 1)
    while True:
        changed = False
        for step in range(2):
            p = a[1:-1, 1:-1]
            n = [
                a[:-2, 1:-1],
                a[:-2, 2:],
                a[1:-1, 2:],
                a[2:, 2:],
                a[2:, 1:-1],
                a[2:, :-2],
                a[1:-1, :-2],
                a[:-2, :-2],
            ]
            count = sum(v.astype(np.uint8) for v in n)
            transitions = sum(((~n[i]) & n[(i + 1) % 8]).astype(np.uint8) for i in range(8))
            if step == 0:
                gates = (~(n[0] & n[2] & n[4])) & (~(n[2] & n[4] & n[6]))
            else:
                gates = (~(n[0] & n[2] & n[6])) & (~(n[0] & n[4] & n[6]))
            remove = p & (count >= 2) & (count <= 6) & (transitions == 1) & gates
            if remove.any():
                p[remove] = False
                changed = True
        if not changed:
            return a[1:-1, 1:-1]


def extrude_poly(poly: Polygon, z: float, h: float) -> trimesh.Trimesh:
    m = trimesh.creation.extrude_polygon(poly, h, engine="earcut")
    m.apply_translation([0.0, 0.0, z])
    return m


def union_solids(parts: list[trimesh.Trimesh]) -> trimesh.Trimesh:
    return trimesh.boolean.union(parts, engine="manifold")


def extract_silhouette(im: np.ndarray, height_mm: float, alpha_thresh: int = 100) -> tuple[Polygon, float, np.ndarray]:
    mask = (im[:, :, 3] > alpha_thresh).astype("uint8") * 255
    contours, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    if not contours:
        raise SystemExit("No alpha silhouette found in image")
    largest = max(contours, key=cv2.contourArea)
    poly = Polygon(largest[:, 0, :]).buffer(0)
    s = height_mm / (poly.bounds[3] - poly.bounds[1])
    poly = affinity.scale(poly, xfact=s, yfact=s, origin=(0, 0))
    poly = poly.buffer(0.65).buffer(-0.65).simplify(0.16, preserve_topology=True)
    poly = Polygon(poly.exterior)
    s2 = height_mm / (poly.bounds[3] - poly.bounds[1])
    s *= s2
    poly = affinity.scale(poly, xfact=s2, yfact=s2, origin=(0, 0))
    filled = np.zeros_like(mask)
    cv2.drawContours(filled, [largest], -1, 255, cv2.FILLED)
    return poly, float(s), filled


def cmd_build(args: argparse.Namespace) -> int:
    im = np.array(Image.open(args.image).convert("RGBA"))
    poly, scale, filled = extract_silhouette(im, args.height_mm)

    # 1. Three-tier outline cutter (print flange down)
    flange = poly.buffer(3.5).difference(poly)
    body = poly.buffer(1.6).difference(poly)
    edge = poly.buffer(0.8).difference(poly)
    cutter = union_solids(
        [
            extrude_poly(flange, 0.0, 2.4),
            extrude_poly(body, 2.35, 7.65),
            extrude_poly(edge, 9.95, 3.05),
        ]
    )

    # 2. Interior ink trace -> uniform printable ridges
    ink = ((im[:, :, :3].max(axis=2) < args.ink_threshold) & (im[:, :, 3] > 160)).astype(np.uint8)
    dist = cv2.distanceTransform(filled, cv2.DIST_L2, 5)
    ink[dist < args.border_strip_px] = 0

    skel = zhang_suen_thin(ink)
    n_cc, labels, stats, _ = cv2.connectedComponentsWithStats(skel.astype(np.uint8), 8)
    for lbl in range(1, n_cc):
        if stats[lbl, cv2.CC_STAT_AREA] < 5:
            skel[labels == lbl] = False

    segments = []
    for y, x in zip(*np.where(skel)):
        for dx, dy in ((1, 0), (0, 1), (1, 1), (-1, 1)):
            yy, xx = y + dy, x + dx
            if 0 <= yy < skel.shape[0] and 0 <= xx < skel.shape[1] and skel[yy, xx]:
                segments.append(LineString([(x * scale, y * scale), (xx * scale, yy * scale)]))

    features = unary_union(segments).buffer(args.ridge_width_mm / 2.0, quad_segs=8) if segments else Polygon()

    # Recover tiny closed ink dots (nostrils, buttons, eyes)
    raw = ((im[:, :, :3].max(axis=2) < args.ink_threshold) & (im[:, :, 3] > 160)).astype(np.uint8)
    _, _, st0, centres = cv2.connectedComponentsWithStats(raw, 8)
    dots = [
        Point(*(centre * scale)).buffer(0.6)
        for box, centre in zip(st0[1:], centres[1:])
        if 15 <= box[4] <= 65 and box[2] <= 9 and box[3] <= 9
    ]
    if dots:
        features = unary_union([features, *dots])

    features = features.buffer(0.13).buffer(-0.13).simplify(0.035, preserve_topology=True)
    plate = poly.buffer(-1.3, join_style="round")
    relief = features.intersection(plate.buffer(-0.5))

    stamp_parts = [extrude_poly(plate, 0.0, 2.4)]
    geoms = list(relief.geoms) if hasattr(relief, "geoms") else [relief]
    for g in geoms:
        if g.area > 0.8:
            stamp_parts.append(extrude_poly(g, 2.35, args.ridge_height_mm + 0.05))
    stamp = union_solids(stamp_parts)

    # Coordinate conversion: image Y-down -> Cartesian Y-up; mirror X for stamps unless --display
    cutter.apply_transform(np.diag([1.0, -1.0, 1.0, 1.0]))
    stamp.apply_transform(np.diag([1.0 if args.display else -1.0, -1.0, 1.0, 1.0]))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    tag = f"{int(round(args.height_mm))}mm"
    report = {"scale_mm_per_px": scale, "plate_bounds_mm": list(plate.bounds), "mirrored_stamp": not args.display, "meshes": {}}

    for stem, m in ((f"cutter-{tag}", cutter), (f"stamp-{tag}", stamp)):
        m.apply_translation([-m.bounds[0, 0], -m.bounds[0, 1], -m.bounds[0, 2]])
        dest = args.out_dir / f"{stem}.stl"
        m.export(dest)
        reloaded = trimesh.load(dest, force="mesh")
        report["meshes"][stem] = {
            "path": str(dest),
            "dimensions_mm": [round(float(x), 3) for x in reloaded.extents],
            "watertight": bool(reloaded.is_watertight),
            "winding_consistent": bool(reloaded.is_winding_consistent),
            "connected_solids": len(reloaded.split()),
            "triangles": len(reloaded.faces),
            "volume_mm3": round(float(reloaded.volume), 1),
        }

    (args.out_dir / "build-meta.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    return 0


def cmd_proof(args: argparse.Namespace) -> int:
    im = Image.open(args.image).convert("RGBA")
    im_np = np.array(im)
    poly, scale, _ = extract_silhouette(im_np, args.height_mm)
    plate = poly.buffer(-1.3, join_style="round")

    w, h = im.size
    k = args.upsample
    bg = Image.new("RGBA", im.size, "white")
    bg.alpha_composite(im)
    if not args.display:
        bg = ImageOps.mirror(bg)
    bg_hi = bg.resize((w * k, h * k))

    mesh = trimesh.load(args.stl, force="mesh")
    tris = mesh.triangles
    top = tris[np.all(np.isclose(tris[:, :, 2], mesh.bounds[1, 2], atol=1e-4), axis=1)]

    mask = Image.new("L", bg_hi.size, 0)
    draw = ImageDraw.Draw(mask)
    for tri in top:
        if args.display:
            xy = [(((plate.bounds[0] + v[0]) / scale) * k, ((plate.bounds[3] - v[1]) / scale) * k) for v in tri]
        else:
            xy = [((w - 1 - (plate.bounds[2] - v[0]) / scale) * k, ((plate.bounds[3] - v[1]) / scale) * k) for v in tri]
        draw.polygon(xy, fill=255)

    overlay = bg_hi.copy()
    tint = Image.new("RGBA", bg_hi.size, (240, 0, 180, 0))
    tint.putalpha(mask.point(lambda a: int(a * 0.60)))
    overlay = Image.alpha_composite(overlay, tint)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    overlay.convert("RGB").save(args.out)

    # Distance from exported STL ridge pixels to source ink
    src_ref = np.array(im if args.display else ImageOps.mirror(im))
    ink = (src_ref[:, :, :3].max(axis=2) < args.ink_threshold) & (src_ref[:, :, 3] > 160)
    ink_hi = cv2.resize(ink.astype("uint8"), (w * k, h * k), interpolation=cv2.INTER_NEAREST)
    dist_mm = cv2.distanceTransform(1 - ink_hi, cv2.DIST_L2, 5) / k * scale
    vals = dist_mm[np.array(mask) > 0]

    metrics = {
        "stl": str(args.stl),
        "overlay": str(args.out),
        "top_triangles": int(len(top)),
        "pct_within_0_6mm": round(float(np.mean(vals <= 0.6) * 100.0), 2) if len(vals) else 0.0,
        "p95_distance_mm": round(float(np.percentile(vals, 95)), 3) if len(vals) else None,
    }
    print(json.dumps(metrics, indent=2))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="PNG artwork -> cookie cutter / stamp STLs + overlay proof.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="Generate cutter & stamp STLs from PNG with alpha")
    b.add_argument("image", type=Path)
    b.add_argument("--out-dir", type=Path, required=True)
    b.add_argument("--height-mm", type=float, default=100.0)
    b.add_argument("--ridge-width-mm", type=float, default=0.85)
    b.add_argument("--ridge-height-mm", type=float, default=2.0)
    b.add_argument("--ink-threshold", type=int, default=80)
    b.add_argument("--border-strip-px", type=float, default=3.6)
    b.add_argument("--display", action="store_true", help="Do not mirror X (for display reliefs instead of dough stamps)")
    b.set_defaults(func=cmd_build)

    p = sub.add_parser("proof", help="Overlay exported stamp STL top faces onto source PNG & measure ink distance")
    p.add_argument("image", type=Path)
    p.add_argument("stl", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--height-mm", type=float, default=100.0)
    p.add_argument("--ink-threshold", type=int, default=80)
    p.add_argument("--upsample", type=int, default=4)
    p.add_argument("--display", action="store_true")
    p.set_defaults(func=cmd_proof)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
