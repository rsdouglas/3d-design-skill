#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.11",
#   "torch>=2.2",
#   "trimesh>=4.0",
# ]
# ///
"""
GPU-accelerated 3D D3Q19 Smagorinsky-LES Lattice-Boltzmann Virtual Wind Tunnel
for Aero-Snap 280 (runs on Apple Silicon MPS, CUDA, or CPU).

Pitches the assembled glider STL by trimmed flight AoA (+3.0 deg) inside a
336 x 344 x 96 voxel tunnel (11.1M cells at dx = 0.90 mm) so freestream aligns
strictly with the +X lattice axis (zero stair-stepped inlet angle artifacts).
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_fill_holes
import torch
import trimesh


def select_device() -> torch.device:
    if torch.cuda.is_available():
        return torch.device("cuda")
    if torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def sync_device(dev: torch.device) -> None:
    if dev.type == "cuda":
        torch.cuda.synchronize()
    elif dev.type == "mps":
        torch.mps.synchronize()


def main() -> None:
    default_out_dir = Path(__file__).resolve().parent / "out"
    ap = argparse.ArgumentParser(description="Run 3D D3Q19 Smagorinsky-LES LBM wind tunnel.")
    ap.add_argument("--stl", type=Path, default=default_out_dir / "aero_snap_280_cfd.stl")
    ap.add_argument("--out", type=Path, default=default_out_dir / "lbm_glider.npz")
    ap.add_argument("--alpha-deg", type=float, default=3.0)
    ap.add_argument("--steps", type=int, default=750)
    args = ap.parse_args()

    t_start = time.time()
    dev = select_device()
    print(f"[LBM] Using device: {dev}")

    mesh = trimesh.load(args.stl, force="mesh")
    print(f"[LBM] Loaded mesh: {len(mesh.faces):,} faces, bounds={mesh.bounds.round(1).tolist()}")

    alpha_deg = float(args.alpha_deg)
    ca, sa = math.cos(math.radians(alpha_deg)), math.sin(math.radians(alpha_deg))
    cg = np.array([3.1, 0.0, 5.5], dtype=np.float64)
    v_rel = mesh.vertices.copy() - cg
    vx = ca * v_rel[:, 0] + sa * v_rel[:, 2]
    vz = -sa * v_rel[:, 0] + ca * v_rel[:, 2]
    v_rot = np.column_stack([vx, v_rel[:, 1], vz]) + cg
    mesh_wind = trimesh.Trimesh(vertices=v_rot, faces=mesh.faces.copy(), process=False)

    dx = 0.90
    x0, y0, z0 = -118.0, -154.8, -24.0
    nx, ny, nz = 336, 344, 96
    print(f"[LBM] Grid: {nx}x{ny}x{nz} = {nx * ny * nz / 1e6:.2f}M voxels at dx={dx} mm")

    pts_surf, face_idx = trimesh.sample.sample_surface(mesh_wind, 2_800_000)
    fn = mesh_wind.face_normals[face_idx]
    solid_np = np.zeros((nx, ny, nz), dtype=bool)
    for shift in (-0.32, 0.0, +0.32):
        p = pts_surf + shift * fn
        ix = np.rint((p[:, 0] - x0) / dx).astype(np.int32)
        iy = np.rint((p[:, 1] - y0) / dx).astype(np.int32)
        iz = np.rint((p[:, 2] - z0) / dx).astype(np.int32)
        valid = (ix >= 2) & (ix < nx - 2) & (iy >= 2) & (iy < ny - 2) & (iz >= 2) & (iz < nz - 2)
        solid_np[ix[valid], iy[valid], iz[valid]] = True

    fx_min, fx_max = int((-82 - x0) / dx), int((150 - x0) / dx)
    fy_min, fy_max = int((-8 - y0) / dx), int((8 - y0) / dx)
    solid_np[fx_min:fx_max, fy_min:fy_max, :] = binary_fill_holes(solid_np[fx_min:fx_max, fy_min:fy_max, :])
    print(f"[LBM] Solid voxels: {solid_np.sum():,} ({100 * solid_np.mean():.3f}%), voxelized in {time.time() - t_start:.2f}s")

    c_list = [
        (0, 0, 0),
        (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
        (1, 1, 0), (-1, -1, 0), (1, -1, 0), (-1, 1, 0),
        (1, 0, 1), (-1, 0, -1), (1, 0, -1), (-1, 0, 1),
        (0, 1, 1), (0, -1, -1), (0, 1, -1), (0, -1, 1),
    ]
    opp_idx = [0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17]
    w_t = torch.tensor([1 / 3] + [1 / 18] * 6 + [1 / 36] * 12, dtype=torch.float32, device=dev).view(19, 1, 1, 1)
    cx_t = torch.tensor([c[0] for c in c_list], dtype=torch.float32, device=dev).view(19, 1, 1, 1)
    cy_t = torch.tensor([c[1] for c in c_list], dtype=torch.float32, device=dev).view(19, 1, 1, 1)
    cz_t = torch.tensor([c[2] for c in c_list], dtype=torch.float32, device=dev).view(19, 1, 1, 1)
    solid_t = torch.tensor(solid_np, device=dev)

    sx = np.zeros(nx, dtype=np.float32)
    sy = np.zeros(ny, dtype=np.float32)
    sz = np.zeros(nz, dtype=np.float32)
    for i in range(10):
        sx[i] = ((10 - i) / 10.0) ** 2
    for i in range(18):
        sx[nx - 1 - i] = 0.85 * ((18 - i) / 18.0) ** 2
    for j in range(8):
        sy[j] = sy[ny - 1 - j] = 0.75 * ((8 - j) / 8.0) ** 2
        sz[j] = sz[nz - 1 - j] = 0.75 * ((8 - j) / 8.0) ** 2
    sponge_np = np.maximum(np.maximum(sx[:, None, None], sy[None, :, None]), sz[None, None, :])
    sponge_t = torch.tensor(sponge_np, device=dev).unsqueeze(0)

    u0 = 0.075
    nu0 = 0.00035
    cs_les = 0.16

    def equilibrium(rho: torch.Tensor, ux: torch.Tensor, uy: torch.Tensor, uz: torch.Tensor) -> torch.Tensor:
        u2 = ux * ux + uy * uy + uz * uz
        cu = cx_t * ux + cy_t * uy + cz_t * uz
        return w_t * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2)

    rho0 = torch.ones((1, nx, ny, nz), device=dev, dtype=torch.float32)
    ux0 = torch.full((1, nx, ny, nz), u0, device=dev, dtype=torch.float32)
    uy0 = torch.zeros((1, nx, ny, nz), device=dev, dtype=torch.float32)
    uz0 = torch.zeros((1, nx, ny, nz), device=dev, dtype=torch.float32)
    ux0.masked_fill_(solid_t.unsqueeze(0), 0.0)
    z_s = torch.tensor(0.0, device=dev).view(1, 1, 1, 1)
    f_inf = equilibrium(torch.ones((1, 1, 1, 1), device=dev), torch.tensor(u0, device=dev).view(1, 1, 1, 1), z_s, z_s)
    f = equilibrium(rho0, ux0, uy0, uz0)

    n_steps = int(args.steps)
    avg_start = max(1, int(round(0.77 * n_steps)))
    u_avg = torch.zeros((3, nx, ny, nz), device=dev, dtype=torch.float32)
    rho_avg = torch.zeros((nx, ny, nz), device=dev, dtype=torch.float32)
    n_avg = 0

    sync_device(dev)
    t_sim = time.time()

    for step in range(1, n_steps + 1):
        rho = f.sum(dim=0, keepdim=True).clamp_(0.7, 1.3)
        ux = (f * cx_t).sum(dim=0, keepdim=True) / rho
        uy = (f * cy_t).sum(dim=0, keepdim=True) / rho
        uz = (f * cz_t).sum(dim=0, keepdim=True) / rho
        ux.masked_fill_(solid_t.unsqueeze(0), 0.0)
        uy.masked_fill_(solid_t.unsqueeze(0), 0.0)
        uz.masked_fill_(solid_t.unsqueeze(0), 0.0)

        feq = equilibrium(rho, ux, uy, uz)
        fneq = f - feq

        pxx = (fneq * (cx_t * cx_t)).sum(dim=0, keepdim=True)
        pyy = (fneq * (cy_t * cy_t)).sum(dim=0, keepdim=True)
        pzz = (fneq * (cz_t * cz_t)).sum(dim=0, keepdim=True)
        pxy = (fneq * (cx_t * cy_t)).sum(dim=0, keepdim=True)
        pxz = (fneq * (cx_t * cz_t)).sum(dim=0, keepdim=True)
        pyz = (fneq * (cy_t * cz_t)).sum(dim=0, keepdim=True)
        pi_mag = torch.sqrt(pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz) + 1e-12)

        tau0 = 3.0 * nu0 + 0.5
        tau_eff = 0.5 * (tau0 + torch.sqrt(tau0 * tau0 + 18.0 * (cs_les ** 2) * pi_mag / rho))
        f_post = f - (1.0 / tau_eff) * fneq
        f_coll = torch.where(solid_t.unsqueeze(0), f[opp_idx], f_post)

        for i in range(1, 19):
            dx_i, dy_i, dz_i = c_list[i]
            shifts, dims = [], []
            if dx_i != 0:
                shifts.append(dx_i); dims.append(0)
            if dy_i != 0:
                shifts.append(dy_i); dims.append(1)
            if dz_i != 0:
                shifts.append(dz_i); dims.append(2)
            f[i] = torch.roll(f_coll[i], shifts=tuple(shifts), dims=tuple(dims))
        f[0] = f_coll[0]
        f = f + sponge_t * (f_inf - f)

        if step >= avg_start:
            u_avg[0] += ux[0]
            u_avg[1] += uy[0]
            u_avg[2] += uz[0]
            rho_avg += rho[0]
            n_avg += 1

        if step % 150 == 0 or step == n_steps:
            sync_device(dev)
            vmax = float(torch.sqrt(ux * ux + uy * uy + uz * uz).max().item()) / u0
            print(f"  step {step:4d}/{n_steps} ({time.time() - t_sim:5.1f}s) | max |V|/V_inf = {vmax:.3f}")

    u_mean = (u_avg / n_avg).cpu().numpy()
    rho_mean = (rho_avg / n_avg).cpu().numpy()
    u_inst = torch.cat([ux, uy, uz], dim=0).cpu().numpy()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        args.out,
        u_wind=u_mean.astype(np.float16),
        u_inst=u_inst.astype(np.float16),
        cp=((rho_mean - 1.0) / (1.5 * u0 * u0)).astype(np.float16),
        solid=solid_np,
        meta=np.array([x0, y0, z0, dx, nx, ny, nz, u0, alpha_deg, cg[0], cg[1], cg[2]], dtype=np.float64),
    )
    print(f"[LBM] Saved {args.out} in {time.time() - t_start:.1f}s total!")


if __name__ == "__main__":
    main()
