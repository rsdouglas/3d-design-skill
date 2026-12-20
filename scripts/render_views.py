#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "trimesh>=4.0",
#   "matplotlib>=3.8",
# ]
# ///
"""Multi-view engineering preview renderer for .stl and Bambu .3mf files.

Renders a 2x2 figure with:
- Isometric 3D detail view (shaded)
- Top planform view (true relative scale, mm grid)
- Front (XZ) elevation
- Side (YZ) elevation
Uses ASCII-only labels to avoid missing Unicode glyphs in system fonts.
"""

from __future__ import annotations

import argparse
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LightSource
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import trimesh


def load_combined_mesh(path: Path) -> trimesh.Trimesh:
    if path.suffix.lower() != ".3mf":
        loaded = trimesh.load(path, force="mesh")
        if isinstance(loaded, trimesh.Scene):
            return trimesh.util.concatenate([g for g in loaded.geometry.values() if isinstance(g, trimesh.Trimesh)])
        return loaded

    parts: list[trimesh.Trimesh] = []
    with zipfile.ZipFile(path) as zf:
        for mf in sorted(n for n in zf.namelist() if n.endswith(".model") and n.startswith("3D/")):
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
                if verts and tris:
                    parts.append(trimesh.Trimesh(vertices=np.asarray(verts), faces=np.asarray(tris), process=False))
    if not parts:
        raise SystemExit(f"No mesh geometry found in {path}")
    return trimesh.util.concatenate(parts)


def decimate_for_plot(tris: np.ndarray, max_tris: int) -> np.ndarray:
    if len(tris) <= max_tris:
        return tris
    idx = np.linspace(0, len(tris) - 1, max_tris, dtype=int)
    return tris[idx]


def main() -> int:
    ap = argparse.ArgumentParser(description="Render 4-view engineering overview PNG from .stl or .3mf.")
    ap.add_argument("path", type=Path, help="Input .stl or .3mf")
    ap.add_argument("--out", type=Path, required=True, help="Output PNG path")
    ap.add_argument("--max-tris", type=int, default=25000, help="Subsample triangles above this count for fast rendering")
    ap.add_argument("--color", default="#3b82f6", help="Mesh fill color")
    ap.add_argument("--dpi", type=int, default=160, help="Output DPI")
    args = ap.parse_args()

    mesh = load_combined_mesh(args.path)
    bmin, bmax = mesh.bounds
    ext = mesh.extents
    tris = decimate_for_plot(mesh.triangles, args.max_tris)

    fig = plt.figure(figsize=(13, 10), facecolor="#f8f9fa")
    fig.suptitle(
        f"{args.path.name}  |  {ext[0]:.2f} x {ext[1]:.2f} x {ext[2]:.2f} mm  |  {len(mesh.faces):,} tris",
        fontsize=12,
        fontweight="bold",
        y=0.97,
    )

    # 1. Isometric 3D view
    ax3d = fig.add_subplot(2, 2, 1, projection="3d")
    ls = LightSource(azdeg=315, altdeg=45)
    pc = Poly3DCollection(tris, facecolors=args.color, shade=True, lightsource=ls, linewidths=0.0)
    ax3d.add_collection3d(pc)
    ax3d.set_xlim(bmin[0], bmax[0])
    ax3d.set_ylim(bmin[1], bmax[1])
    ax3d.set_zlim(bmin[2], bmax[2])
    ax3d.set_box_aspect(np.maximum(ext, 1e-3))
    ax3d.view_init(elev=32, azim=-55)
    ax3d.set_title("Isometric 3D", fontsize=10)
    ax3d.set_xlabel("X (mm)")
    ax3d.set_ylabel("Y (mm)")
    ax3d.set_zlabel("Z (mm)")

    # Helper for 2D orthographic projections
    def draw_ortho(slot: int, title: str, xi: int, yi: int, xlabel: str, ylabel: str) -> None:
        ax = fig.add_subplot(2, 2, slot)
        pts2d = tris[:, :, [xi, yi]]
        coll = PolyCollection(pts2d, facecolors=args.color, edgecolors="none", alpha=0.85, antialiased=False)
        ax.add_collection(coll)
        pad_x = max(ext[xi] * 0.08, 1.0)
        pad_y = max(ext[yi] * 0.08, 1.0)
        ax.set_xlim(bmin[xi] - pad_x, bmax[xi] + pad_x)
        ax.set_ylim(bmin[yi] - pad_y, bmax[yi] + pad_y)
        ax.set_aspect("equal", adjustable="box")
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(f"{xlabel} (mm)")
        ax.set_ylabel(f"{ylabel} (mm)")

    draw_ortho(2, "Top Planform (XY, true scale)", 0, 1, "X", "Y")
    draw_ortho(3, "Front Elevation (XZ)", 0, 2, "X", "Z")
    draw_ortho(4, "Side Elevation (YZ)", 1, 2, "Y", "Z")

    plt.tight_layout(rect=(0, 0, 1, 0.94))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
