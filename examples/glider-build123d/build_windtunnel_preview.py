#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "build123d>=0.8",
#   "numpy>=1.26",
#   "pillow>=10.0",
#   "scikit-image>=0.22",
#   "scipy>=1.11",
#   "trimesh>=4.0",
# ]
# ///
"""
Build the standalone WebGL CAD + 3D Lattice-Boltzmann Wind Tunnel viewer
(`out/aero_snap_280_preview.html`) from `build_glider.py` STEP/STL outputs
and `run_lbm_windtunnel.py` (`out/lbm_glider.npz`).
"""

from __future__ import annotations

import argparse
import base64
import io
import json
import math
import sys
from pathlib import Path

import build123d as bd
import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt, gaussian_filter, gaussian_filter1d, map_coordinates
from skimage.measure import marching_cubes
import trimesh

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_glider as bg


def hex_to_rgb(hx: str) -> list[float]:
    hx = hx.lstrip("#")
    return [round(int(hx[i : i + 2], 16) / 255.0, 4) for i in (0, 2, 4)]


def extract_buffers(mesh: trimesh.Trimesh, crease_deg: float = 26.0) -> dict:
    m = mesh.copy()
    tris = m.triangles.astype(np.float32)
    fn = m.face_normals.astype(np.float32)
    pos = tris.reshape(-1, 3)
    nrm = np.repeat(fn, 3, axis=0)

    adj_f = m.face_adjacency
    adj_e = m.face_adjacency_edges
    if len(adj_f) > 0:
        dots = np.clip(np.einsum("ij,ij->i", fn[adj_f[:, 0]], fn[adj_f[:, 1]]), -1.0, 1.0)
        sharp = adj_e[np.degrees(np.arccos(dots)) >= crease_deg]
    else:
        sharp = np.zeros((0, 2), dtype=np.int64)
    edge_pos = m.vertices[sharp].reshape(-1, 3).astype(np.float32) if len(sharp) else np.zeros((0, 3), dtype=np.float32)

    return {
        "pos_b64": base64.b64encode(pos.tobytes()).decode("ascii"),
        "norm_b64": base64.b64encode(nrm.tobytes()).decode("ascii"),
        "edge_b64": base64.b64encode(edge_pos.tobytes()).decode("ascii"),
        "tri_count": int(len(tris)),
        "edge_vert_count": int(len(edge_pos)),
    }


def cad_edges_array(solid: bd.Solid, offset: tuple[float, float, float] = (0.0, 0.0, 0.0), max_seg_len: float | None = None) -> np.ndarray:
    ox, oy, oz = offset
    segs = []
    for e in solid.edges():
        L = float(e.length)
        if L < 1e-5:
            continue
        if e.geom_type == bd.GeomType.LINE and max_seg_len is None:
            pts_v = [e.start_point(), e.end_point()]
        else:
            step = max_seg_len if max_seg_len is not None else 0.65
            n = max(2 if e.geom_type == bd.GeomType.LINE else 10, min(140, int(math.ceil(L / step)) + 1))
            pts_v = e.positions(np.linspace(0.0, 1.0, n))
        pts = np.array([[p.X + ox, p.Y + oy, p.Z + oz] for p in pts_v], dtype=np.float32)
        pair = np.empty(((len(pts) - 1) * 2, 3), dtype=np.float32)
        pair[0::2] = pts[:-1]
        pair[1::2] = pts[1:]
        segs.append(pair)
    return np.vstack(segs) if segs else np.zeros((0, 3), dtype=np.float32)


def map_flat_wing_pts_to_bent(pts_plate_centered: np.ndarray) -> np.ndarray:
    v = pts_plate_centered.copy()
    v[:, 0] -= -12.0
    v[:, 1] -= +12.0
    ca_r, sa_r = math.cos(math.radians(45.0)), math.sin(math.radians(45.0))
    vx = ca_r * v[:, 0] - sa_r * v[:, 1]
    vy = sa_r * v[:, 0] + ca_r * v[:, 1]
    vz = v[:, 2]
    out_v = np.zeros_like(v, dtype=np.float32)
    d_rad, a_w = math.radians(bg.DIHEDRAL_DEG), math.radians(bg.WING_INC_DEG)
    ca_w, sa_w = math.cos(a_w), math.sin(a_w)
    cd_r, sd_r = math.cos(d_rad), math.sin(d_rad)
    for i in range(len(v)):
        xf, yf, zf = float(vx[i]), float(vy[i]), float(vz[i])
        ay = abs(yf)
        sgn = 1.0 if yf >= 0.0 else -1.0
        xl_p, xt_p = bg.wing_planform_proj(ay)
        xl_f, xt_f = bg.wing_planform_flat(ay)
        cp = xt_p - xl_p
        cf = max(xt_f - xl_f, 1e-6)
        u = min(1.0, max(0.0, (xf - xl_f) / cf))
        xp = xl_p + u * cp
        bl = min(1.0, max(0.0, (ay - 4.5) / 3.0))
        zc = bl * cp * bg.camber_z_unit(u) + (1.0 - bl) * (48.0 * bg.camber_z_unit(min(1.0, max(0.0, (xp + 12.0) / 48.0))))
        z_dih = bg.z_dih_curve(ay)
        out_v[i, 0] = xp * ca_w + zc * sa_w + zf * (-sa_w * cd_r)
        out_v[i, 1] = yf + zf * (sgn * sd_r)
        out_v[i, 2] = 5.73 + z_dih + (zc * ca_w - xp * sa_w) + zf * (-ca_w * cd_r)
    return out_v


def turbo_rgb(t: np.ndarray) -> np.ndarray:
    x = np.clip(t, 0.0, 1.0)
    r = np.clip(0.13572 + x * (4.61539 + x * (-42.6603 + x * (132.131 - x * 152.942 + x * 59.2864))), 0, 1)
    g = np.clip(0.09140 + x * (2.19418 + x * (4.84296 + x * (-14.1850 + x * (4.27729 + x * 2.82956)))), 0, 1)
    b = np.clip(0.10667 + x * (12.6419 + x * (-60.5820 + x * (110.362 - x * 89.9031 + x * 27.3482))), 0, 1)
    return np.stack([r, g, b], axis=-1)


def build_lbm_layers(lbm_npz: Path) -> tuple[dict, tuple]:
    d = np.load(lbm_npz)
    u_wind = d["u_wind"].astype(np.float32)
    cp_grid = d["cp"].astype(np.float32)
    solid = d["solid"].astype(bool)
    X0, Y0, Z0, DX, NX, NY, NZ, U0, ALPHA_DEG, cgx, cgy, cgz = [float(x) for x in d["meta"]]
    NX, NY, NZ = int(NX), int(NY), int(NZ)
    ca, sa = math.cos(math.radians(ALPHA_DEG)), math.sin(math.radians(ALPHA_DEG))
    cg = np.array([cgx, cgy, cgz], dtype=np.float32)

    def body_to_wind(pts_b: np.ndarray) -> np.ndarray:
        p = pts_b - cg
        return np.column_stack([ca * p[:, 0] + sa * p[:, 2] + cg[0], p[:, 1] + cg[1], -sa * p[:, 0] + ca * p[:, 2] + cg[2]])

    def wind_to_body(pts_w: np.ndarray) -> np.ndarray:
        p = pts_w - cg
        return np.column_stack([ca * p[:, 0] - sa * p[:, 2] + cg[0], p[:, 1] + cg[1], sa * p[:, 0] + ca * p[:, 2] + cg[2]])

    def trilinear(vol: np.ndarray, pts_w: np.ndarray) -> np.ndarray:
        return map_coordinates(vol, np.vstack([(pts_w[:, 0] - X0) / DX, (pts_w[:, 1] - Y0) / DX, (pts_w[:, 2] - Z0) / DX]), order=1, mode="nearest")

    dist_vox = gaussian_filter(distance_transform_edt(~solid).astype(np.float32), sigma=0.85)
    gx, gy, gz = np.gradient(dist_vox, axis=0), np.gradient(dist_vox, axis=1), np.gradient(dist_vox, axis=2)
    gn = np.sqrt(gx * gx + gy * gy + gz * gz + 1e-8)
    wnx, wny, wnz = gx / gn, gy / gn, gz / gn

    _, nearest_idx = distance_transform_edt(solid, return_indices=True)
    cp_smooth = gaussian_filter(cp_grid[tuple(nearest_idx)], sigma=0.85)
    spd_grid = np.sqrt(u_wind[0] ** 2 + u_wind[1] ** 2 + u_wind[2] ** 2) / U0
    spd_smooth = gaussian_filter(spd_grid[tuple(nearest_idx)], sigma=0.75)
    u_clean = np.stack([gaussian_filter(u_wind[c][tuple(nearest_idx)], sigma=0.65) for c in range(3)], axis=0)

    a_w = math.radians(bg.WING_INC_DEG)
    seeds_ranked = []
    for idx_y, y_mm in enumerate(np.linspace(-130.0, 130.0, 20)):
        if abs(y_mm) < 8.0:
            continue
        xl, _ = bg.wing_planform_proj(abs(y_mm))
        z_le = 5.73 + bg.z_dih_curve(abs(y_mm)) - xl * math.sin(a_w)
        pw = body_to_wind(np.array([[xl, y_mm, z_le]], dtype=np.float32))[0]
        seeds_ranked.append((0.05 + 0.30 * ((idx_y * 7) % 20) / 20.0, wind_to_body(np.array([[-102.0, pw[1], pw[2] + 2.8]], dtype=np.float32))[0]))

    xl_t, _ = bg.wing_planform_proj(139.5)
    z_tip = 5.73 + bg.z_dih_curve(139.5) - xl_t * math.sin(a_w)
    pw_tip = body_to_wind(np.array([[xl_t, 139.5, z_tip]], dtype=np.float32))[0]
    for sgn in (-1.0, 1.0):
        for k in range(10):
            ang = 2.0 * math.pi * k / 10.0
            ry = sgn * (139.2 + 2.8 * math.cos(ang))
            rz = pw_tip[2] + 2.8 * math.sin(ang)
            rk = 0.12 + 0.28 * (k / 10.0) if (k % 2 == 0) else 0.55 + 0.35 * (k / 10.0)
            seeds_ranked.append((rk, wind_to_body(np.array([[-102.0, ry, rz]], dtype=np.float32))[0]))

    for k, (ym, zw) in enumerate([(-28, 8.5), (28, 8.5), (0.0, 12.5), (0.0, 22.0), (-5.5, 9.0), (5.5, 9.0)]):
        seeds_ranked.append((0.18 + 0.04 * k, wind_to_body(np.array([[-102.0, ym, zw]], dtype=np.float32))[0]))

    for idx_y, y_mm in enumerate(np.linspace(-126.0, 126.0, 18)):
        if abs(y_mm) < 8.0:
            continue
        xl, _ = bg.wing_planform_proj(abs(y_mm))
        z_le = 5.73 + bg.z_dih_curve(abs(y_mm)) - xl * math.sin(a_w)
        pw = body_to_wind(np.array([[xl, y_mm, z_le]], dtype=np.float32))[0]
        seeds_ranked.append((0.48 + 0.24 * (idx_y / 18.0), wind_to_body(np.array([[-102.0, pw[1], pw[2] - 2.6]], dtype=np.float32))[0]))
        seeds_ranked.append((0.74 + 0.25 * (idx_y / 18.0), wind_to_body(np.array([[-102.0, pw[1], pw[2] + 6.0]], dtype=np.float32))[0]))

    ranks = np.array([r for r, _ in seeds_ranked], dtype=np.float32)
    cur_w = body_to_wind(np.array([pt for _, pt in seeds_ranked], dtype=np.float32))
    N_LINES, N_STEPS, STEP_MM = len(cur_w), 148, 1.92

    def sample_vel_w(pts_w: np.ndarray) -> np.ndarray:
        return np.column_stack([trilinear(u_clean[0], pts_w), trilinear(u_clean[1], pts_w), trilinear(u_clean[2], pts_w)])

    traj_w = np.zeros((N_LINES, N_STEPS, 3), dtype=np.float32)
    spd_s = np.zeros((N_LINES, N_STEPS), dtype=np.float32)
    for s in range(N_STEPS):
        d_v = trilinear(dist_vox, cur_w)
        too_close = d_v < 1.75
        if np.any(too_close):
            nx_c, ny_c, nz_c = trilinear(wnx, cur_w[too_close]), trilinear(wny, cur_w[too_close]), trilinear(wnz, cur_w[too_close])
            cur_w[too_close] += ((1.80 - d_v[too_close])[:, None] * DX) * np.column_stack([nx_c, ny_c, nz_c])
        v1 = sample_vel_w(cur_w)
        vmag1 = np.linalg.norm(v1, axis=1)
        traj_w[:, s, :] = cur_w
        spd_s[:, s] = np.clip(vmag1 / U0, 0.35, 1.40)
        dir1 = v1 / np.maximum(vmag1[:, None], 0.15 * U0)
        v2 = sample_vel_w(cur_w + 0.5 * STEP_MM * dir1)
        dir2 = v2 / np.maximum(np.linalg.norm(v2, axis=1, keepdims=True), 0.15 * U0)
        v3 = sample_vel_w(cur_w + 0.5 * STEP_MM * dir2)
        dir3 = v3 / np.maximum(np.linalg.norm(v3, axis=1, keepdims=True), 0.15 * U0)
        v4 = sample_vel_w(cur_w + STEP_MM * dir3)
        dir4 = v4 / np.maximum(np.linalg.norm(v4, axis=1, keepdims=True), 0.15 * U0)
        cur_w = cur_w + (STEP_MM / 6.0) * (dir1 + 2.0 * dir2 + 2.0 * dir3 + dir4)
        cur_w[:, 0] = np.clip(cur_w[:, 0], X0 + 2 * DX, X0 + (NX - 3) * DX)
        cur_w[:, 1] = np.clip(cur_w[:, 1], Y0 + 2 * DX, Y0 + (NY - 3) * DX)
        cur_w[:, 2] = np.clip(cur_w[:, 2], Z0 + 2 * DX, Z0 + (NZ - 3) * DX)

    traj_b = gaussian_filter1d(wind_to_body(traj_w.reshape(-1, 3)).reshape(N_LINES, N_STEPS, 3), sigma=1.8, axis=1, mode="nearest")
    spd_s = gaussian_filter1d(spd_s, sigma=1.6, axis=1, mode="nearest")
    tans = np.zeros_like(traj_b)
    tans[:, 1:-1, :] = traj_b[:, 2:, :] - traj_b[:, :-2, :]
    tans[:, 0, :] = traj_b[:, 1, :] - traj_b[:, 0, :]
    tans[:, -1, :] = traj_b[:, -1, :] - traj_b[:, -2, :]
    tans /= np.maximum(np.linalg.norm(tans, axis=2, keepdims=True), 1e-6)
    phase_s = np.cumsum(1.0 / (N_STEPS * np.maximum(spd_s, 0.40)), axis=1).astype(np.float32)
    phase_s -= phase_s[:, 0:1]

    order_idx = np.argsort(ranks)
    traj_b, tans, spd_s, phase_s = traj_b[order_idx], tans[order_idx], spd_s[order_idx], phase_s[order_idx]
    n_segs = N_STEPS - 1
    rib_verts = np.empty((N_LINES * n_segs * 6, 10), dtype=np.float32)
    u_norm = np.linspace(0.0, 1.0, N_STEPS, dtype=np.float32)
    for i in range(N_LINES):
        ph_off = (i * 0.61803398875) % 1.0
        p0, p1 = traj_b[i, :-1], traj_b[i, 1:]
        t0_v, t1_v = tans[i, :-1], tans[i, 1:]
        s0_v, s1_v = spd_s[i, :-1], spd_s[i, 1:]
        ph0, ph1 = phase_s[i, :-1] + ph_off, phase_s[i, 1:] + ph_off
        u0_n, u1_n = u_norm[:-1], u_norm[1:]

        def make_v(p_a, t_a, s_a, ph_a, side_val, u_a):
            out = np.empty((n_segs, 10), dtype=np.float32)
            out[:, 0:3] = p_a; out[:, 3:6] = t_a; out[:, 6] = s_a; out[:, 7] = ph_a; out[:, 8] = side_val; out[:, 9] = u_a
            return out

        v00, v01 = make_v(p0, t0_v, s0_v, ph0, -1.0, u0_n), make_v(p0, t0_v, s0_v, ph0, +1.0, u0_n)
        v10, v11 = make_v(p1, t1_v, s1_v, ph1, -1.0, u1_n), make_v(p1, t1_v, s1_v, ph1, +1.0, u1_n)
        blk = np.empty((n_segs * 6, 10), dtype=np.float32)
        blk[0::6] = v00; blk[1::6] = v01; blk[2::6] = v11; blk[3::6] = v00; blk[4::6] = v11; blk[5::6] = v10
        rib_verts[i * n_segs * 6 : (i + 1) * n_segs * 6] = blk

    # Wake & vortex iso-plumes
    ux, uy, uz = u_wind[0] / U0, u_wind[1] / U0, u_wind[2] / U0
    dv_dy = np.gradient(uy, DX, axis=1)
    dw_dy = np.gradient(uz, DX, axis=1)
    dv_dz = np.gradient(uy, DX, axis=2)
    omega_x = np.abs(dw_dy - dv_dz)
    vort_mag = gaussian_filter(np.where(dist_vox < 2.2, 0.0, omega_x), sigma=1.1)
    vort_mag[:14, :, :] = 0.0; vort_mag[-20:, :, :] = 0.0
    deficit = gaussian_filter(np.where(dist_vox < 2.4, 0.0, 1.0 - ux), sigma=1.1)
    deficit[:16, :, :] = 0.0; deficit[-20:, :, :] = 0.0

    def extract_iso(vol: np.ndarray, level: float) -> tuple[str, str, int]:
        v_mc, f_mc, n_mc, _ = marching_cubes(vol, level=level, spacing=(DX, DX, DX), step_size=2)
        v_w = v_mc + np.array([X0, Y0, Z0], dtype=np.float32)
        v_b = wind_to_body(v_w)
        n_b = np.column_stack([ca * n_mc[:, 0] - sa * n_mc[:, 2], n_mc[:, 1], sa * n_mc[:, 0] + ca * n_mc[:, 2]]).astype(np.float32)
        return (
            base64.b64encode(v_b[f_mc].reshape(-1, 3).astype(np.float32).tobytes()).decode("ascii"),
            base64.b64encode(n_b[f_mc].reshape(-1, 3).astype(np.float32).tobytes()).decode("ascii"),
            int(len(f_mc)),
        )

    vp_pos, vp_nrm, vp_tris = extract_iso(vort_mag, float(np.percentile(vort_mag[vort_mag > 0.005], 95.5)))
    wk_pos, wk_nrm, wk_tris = extract_iso(deficit, 0.22)

    # 50 Span Y & Wake X laser sheets
    span_slices = []
    for y_val in np.linspace(-138.0, 138.0, 29):
        iy = int(np.clip(round((y_val - Y0) / DX), 2, NY - 3))
        spd_xz = spd_grid[:, iy, :].T
        sol_xz = solid[:, iy, :].T
        rgb = (turbo_rgb((spd_xz - 0.55) / (1.30 - 0.55)) * 255.0).astype(np.uint8)
        alpha = (np.clip(np.abs(spd_xz - 1.0) * 5.2 + 0.14, 0.14, 0.90) * 255.0).astype(np.uint8)
        alpha[sol_xz] = 0
        img = Image.fromarray(np.dstack([rgb, alpha])[::-1, :, :], mode="RGBA")
        buf = io.BytesIO()
        img.save(buf, format="PNG", optimize=True)
        c_w = np.array([[X0, y_val, Z0 + (NZ - 1) * DX], [X0 + (NX - 1) * DX, y_val, Z0 + (NZ - 1) * DX], [X0 + (NX - 1) * DX, y_val, Z0], [X0, y_val, Z0]], dtype=np.float32)
        span_slices.append({"val": round(float(y_val), 1), "png": "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii"), "quad": wind_to_body(c_w).round(2).tolist()})

    wake_slices = []
    for x_val in np.linspace(-55.0, 165.0, 21):
        ix = int(np.clip(round((x_val - X0) / DX), 2, NX - 3))
        om_yz = omega_x[ix, :, :].T
        def_yz = (1.0 - ux[ix, :, :]).T
        sol_yz = solid[ix, :, :].T
        intensity = np.clip(om_yz * 11.0 + np.maximum(def_yz, 0.0) * 1.4, 0.0, 1.0)
        rgb = (turbo_rgb(intensity) * 255.0).astype(np.uint8)
        alpha = (np.clip(intensity * 1.35 + 0.08, 0.08, 0.90) * 255.0).astype(np.uint8)
        alpha[sol_yz] = 0
        img = Image.fromarray(np.dstack([rgb, alpha])[::-1, :, :], mode="RGBA")
        buf = io.BytesIO()
        img.save(buf, format="PNG", optimize=True)
        c_w = np.array([[x_val, Y0, Z0 + (NZ - 1) * DX], [x_val, Y0 + (NY - 1) * DX, Z0 + (NZ - 1) * DX], [x_val, Y0 + (NY - 1) * DX, Z0], [x_val, Y0, Z0]], dtype=np.float32)
        wake_slices.append({"val": round(float(x_val), 1), "png": "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii"), "quad": wind_to_body(c_w).round(2).tolist()})

    lbm_dict = {
        "ribbons_b64": base64.b64encode(rib_verts.tobytes()).decode("ascii"),
        "ribbon_verts": int(len(rib_verts)),
        "line_count": int(N_LINES),
        "verts_per_line": int(n_segs * 6),
        "vort_pos_b64": vp_pos, "vort_nrm_b64": vp_nrm, "vort_tris": vp_tris,
        "wake_pos_b64": wk_pos, "wake_nrm_b64": wk_nrm, "wake_tris": wk_tris,
        "span_slices": span_slices,
        "wake_slices": wake_slices,
    }
    return lbm_dict, (cp_smooth, spd_smooth, ca, sa, cg, trilinear)


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Aero-Snap 280 v2 — 3D CAD &amp; Navier-Stokes Wind Tunnel</title>
<style>
  * { box-sizing: border-box; margin: 0; padding: 0; }
  html, body { width: 100%; height: 100%; overflow: hidden; background: #070c18; color: #e2e8f0; font-family: -apple-system, BlinkMacSystemFont, "Inter", "Segoe UI", sans-serif; }
  canvas { width: 100%; height: 100%; display: block; cursor: grab; }
  canvas:active { cursor: grabbing; }
  .panel {
    position: fixed; top: 14px; left: 14px; width: 302px; max-height: calc(100vh - 28px);
    overflow-y: auto; background: rgba(11, 18, 34, 0.90); backdrop-filter: blur(14px);
    border: 1px solid rgba(148, 163, 184, 0.18); border-radius: 12px; padding: 13px;
    box-shadow: 0 18px 44px rgba(0, 0, 0, 0.55); font-size: 12px; user-select: none;
  }
  h1 { font-size: 13.5px; font-weight: 650; color: #f8fafc; letter-spacing: -0.01em; }
  .meta { color: #94a3b8; font-size: 11px; margin-top: 2px; line-height: 1.35; font-variant-numeric: tabular-nums; }
  .seg {
    display: grid; grid-template-columns: 1fr 1fr; gap: 3px; background: #060a14;
    padding: 3px; border-radius: 8px; margin-top: 10px; border: 1px solid rgba(148, 163, 184, 0.14);
  }
  .seg button {
    background: transparent; color: #94a3b8; border: none; padding: 5px 4px;
    border-radius: 6px; font-size: 11px; font-weight: 550; cursor: pointer; transition: background 0.12s, color 0.12s;
  }
  .seg button:hover { color: #e2e8f0; }
  .seg button[aria-pressed="true"] { background: #2563eb; color: #ffffff; }
  .sec { margin-top: 11px; padding-top: 10px; border-top: 1px solid rgba(148, 163, 184, 0.14); }
  .sec-hdr { display: flex; justify-content: space-between; align-items: center; color: #cbd5e1; font-weight: 600; margin-bottom: 6px; font-size: 11.5px; }
  .kbd { color: #64748b; font-weight: 400; font-size: 10.5px; }
  .chips { display: grid; grid-template-columns: repeat(5, 1fr); gap: 4px; }
  .chips button, .btn {
    background: rgba(30, 41, 59, 0.85); color: #cbd5e1; border: 1px solid rgba(148, 163, 184, 0.2);
    border-radius: 6px; padding: 5px 4px; font-size: 11px; cursor: pointer;
  }
  .chips button:hover, .btn:hover { background: rgba(51, 65, 85, 0.95); color: #fff; }
  .slider-row { display: flex; align-items: center; gap: 7px; margin-top: 5px; }
  input[type="range"] { flex: 1; accent-color: #3b82f6; cursor: pointer; height: 16px; }
  .toggles { display: grid; grid-template-columns: 1fr 1fr; gap: 6px 10px; margin-bottom: 7px; }
  .toggles label, .part-row label { display: flex; align-items: center; gap: 6px; cursor: pointer; color: #cbd5e1; font-size: 11.5px; }
  .parts { display: flex; flex-direction: column; gap: 4px; }
  .swatch { width: 10px; height: 10px; border-radius: 3px; flex-shrink: 0; border: 1px solid rgba(255,255,255,0.25); }
  .ramp-bar { height: 6px; border-radius: 3px; background: linear-gradient(90deg, #1c3ada 0%, #06b6d4 32%, #22c55e 56%, #facc15 78%, #ef4444 100%); margin: 5px 0 3px; }
  .ramp-lbls { display: flex; justify-content: space-between; font-size: 10px; color: #94a3b8; font-variant-numeric: tabular-nums; }
  .hint { position: fixed; bottom: 12px; right: 14px; background: rgba(11, 18, 34, 0.82); border: 1px solid rgba(148, 163, 184, 0.15); border-radius: 8px; padding: 6px 10px; font-size: 11px; color: #94a3b8; pointer-events: none; }
</style>
</head>
<body>
<canvas id="glcanvas"></canvas>

<div class="panel">
  <h1>Aero-Snap 280 v2</h1>
  <div class="meta">280 mm · 9.06 g PLA · 11.1M-cell 3D LBM Wind Tunnel (Re 14k, α 3.0°)</div>

  <div class="seg" role="group" aria-label="View mode">
    <button id="modeAsm" aria-pressed="true">Wind Tunnel / 3D</button>
    <button id="modePlate" aria-pressed="false">A1 Plate (256²)</button>
  </div>

  <div class="sec" id="tunnelSec">
    <div class="sec-hdr">
      <span>Virtual Wind Tunnel</span>
      <span class="kbd">F: tubes · P: surface</span>
    </div>
    <div class="toggles">
      <label><input id="flowToggle" type="checkbox" checked/> 3D Flow Tubes</label>
      <label><input id="smokeToggle" type="checkbox" checked/> Smoke Pulses</label>
      <label><input id="wakeToggle" type="checkbox"/> Wake Plumes</label>
      <label><input id="sliceToggle" type="checkbox"/> Laser Sheet</label>
    </div>

    <div class="slider-row" style="margin: 2px 0 8px;">
      <span style="color:#94a3b8;font-size:11px;width:52px;">Density</span>
      <input id="densSlider" type="range" min="0.12" max="1.0" step="0.02" value="0.42"/>
      <span id="densVal" style="color:#cbd5e1;font-size:11px;width:30px;text-align:right;font-variant-numeric:tabular-nums;">42%</span>
    </div>

    <div id="sliceControls" style="display:none; background:rgba(6,10,20,0.65); padding:7px 8px; border-radius:7px; margin-bottom:7px; border:1px solid rgba(148,163,184,0.12);">
      <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:4px;">
        <div class="seg" style="margin-top:0; width:138px;">
          <button data-saxis="y" aria-pressed="true" style="padding:3px 4px;font-size:10.5px;">Span Y</button>
          <button data-saxis="x" aria-pressed="false" style="padding:3px 4px;font-size:10.5px;">Wake X</button>
        </div>
        <span id="sliceLabel" style="font-size:11px; color:#e2e8f0; font-variant-numeric:tabular-nums;">y = +36 mm</span>
      </div>
      <div class="slider-row" style="margin-top:2px;">
        <input id="sliceSlider" type="range" min="0" max="24" step="1" value="6"/>
      </div>
    </div>

    <div class="sec-hdr" style="margin-bottom:4px; margin-top:4px;"><span>Surface Coloring</span></div>
    <div class="seg" style="grid-template-columns: repeat(3, 1fr); margin-top: 0;">
      <button data-surf="part" aria-pressed="true">CAD Parts</button>
      <button data-surf="cp" aria-pressed="false">Pressure Cp</button>
      <button data-surf="bl" aria-pressed="false">Boundary V</button>
    </div>

    <div class="ramp-bar"></div>
    <div class="ramp-lbls">
      <span id="legLo">0.70× V∞ (wake)</span>
      <span id="legMid">1.00× V∞</span>
      <span id="legHi">1.22× V∞ (suction)</span>
    </div>
  </div>

  <div class="sec" id="explodeSec">
    <div class="sec-hdr">
      <span>Explode Assembly</span>
      <span id="explodeVal">0%</span>
    </div>
    <div class="slider-row">
      <input id="explodeSlider" type="range" min="0" max="1" step="0.01" value="0"/>
      <button id="playBtn" class="btn" style="padding: 4px 9px;">Play</button>
    </div>
  </div>

  <div class="sec">
    <div class="sec-hdr"><span>Edges</span><span class="kbd">key: E</span></div>
    <div class="seg" style="grid-template-columns: repeat(4, 1fr); margin-top: 0;">
      <button data-shade="cad" aria-pressed="true">All CAD</button>
      <button data-shade="xray" aria-pressed="false">X-Ray</button>
      <button data-shade="creases" aria-pressed="false">Creases</button>
      <button data-shade="off" aria-pressed="false">None</button>
    </div>
  </div>

  <div class="sec">
    <div class="sec-hdr"><span>Camera</span></div>
    <div class="chips">
      <button data-cam="iso">Iso</button>
      <button data-cam="top">Top</button>
      <button data-cam="side">Side</button>
      <button data-cam="front">Front</button>
      <button data-cam="bottom">Under</button>
    </div>
  </div>

  <div class="sec">
    <div class="sec-hdr"><span>Components</span></div>
    <div class="parts" id="partsList"></div>
  </div>
</div>

<div class="hint">Drag: orbit · Shift+drag / right-drag: pan · Scroll: zoom · F: flow · P: Cp · E: edges</div>

<script>
const SCENES = __SCENES_JSON__;

const canvas = document.getElementById('glcanvas');
const gl = canvas.getContext('webgl', { antialias: true, alpha: false });
if (!gl) alert('WebGL unavailable');

const RAMP_GLSL = `
  vec3 turboRamp(float t) {
    t = clamp(t, 0.0, 1.0);
    vec3 c0 = vec3(0.11, 0.23, 0.85);
    vec3 c1 = vec3(0.02, 0.71, 0.83);
    vec3 c2 = vec3(0.13, 0.77, 0.37);
    vec3 c3 = vec3(0.98, 0.80, 0.08);
    vec3 c4 = vec3(0.94, 0.27, 0.27);
    if (t < 0.32) return mix(c0, c1, t / 0.32);
    if (t < 0.56) return mix(c1, c2, (t - 0.32) / 0.24);
    if (t < 0.78) return mix(c2, c3, (t - 0.56) / 0.22);
    return mix(c3, c4, (t - 0.78) / 0.22);
  }
`;

const VS_SOLID = `
  attribute vec3 aPos;
  attribute vec3 aNorm;
  attribute float aCp;
  attribute float aBl;
  uniform mat4 uMVP;
  uniform vec3 uOffset;
  varying vec3 vNorm;
  varying float vCp;
  varying float vBl;
  void main() {
    vNorm = aNorm;
    vCp = aCp;
    vBl = aBl;
    gl_Position = uMVP * vec4(aPos + uOffset, 1.0);
  }
`;
const FS_SOLID = `
  precision mediump float;
  uniform vec3 uColor;
  uniform float uAlpha;
  uniform int uSurfMode;
  varying vec3 vNorm;
  varying float vCp;
  varying float vBl;
` + RAMP_GLSL + `
  void main() {
    vec3 n = normalize(vNorm);
    if (!gl_FrontFacing) n = -n;
    vec3 l1 = normalize(vec3(-0.45, 0.50, 0.74));
    vec3 l2 = normalize(vec3(0.60, -0.40, 0.35));
    vec3 l3 = normalize(vec3(0.0, 0.0, -1.0));
    float shade = 0.30 + 0.54 * max(dot(n, l1), 0.0) + 0.20 * max(dot(n, l2), 0.0) + 0.12 * max(dot(n, l3), 0.0);
    vec3 baseCol = uColor;
    if (uSurfMode == 1) {
      // High-contrast aerodynamic Cp: [-0.62 (deep suction blue) .. 0.0 (cyan/green) .. +0.42 (stagnation red)]
      baseCol = turboRamp((vCp + 0.62) / 1.04);
    } else if (uSurfMode == 2) {
      // Near-wall boundary-layer speed [0.35 (stagnant/separated wake) .. 1.18 (fast attached suction)]
      baseCol = turboRamp((vBl - 0.35) / 0.83);
    }
    gl_FragColor = vec4(baseCol * shade, uAlpha);
  }
`;

const VS_LINE = `
  attribute vec3 aPos;
  uniform mat4 uMVP;
  uniform vec3 uOffset;
  void main() { gl_Position = uMVP * vec4(aPos + uOffset, 1.0); }
`;
const FS_LINE = `
  precision mediump float;
  uniform vec4 uColor;
  void main() { gl_FragColor = uColor; }
`;

// Camera-facing 3D Volumetric Tube Shader for Streamlines!
const VS_RIBBON = `
  attribute vec3 aPos;
  attribute vec3 aTan;
  attribute float aSpd;
  attribute float aPhase;
  attribute float aSide;
  attribute float aU;
  uniform mat4 uMVP;
  uniform vec3 uCamPos;
  uniform float uRadius;
  varying float vSpd;
  varying float vPhase;
  varying float vSide;
  varying float vU;
  void main() {
    vec3 toCam = normalize(uCamPos - aPos);
    vec3 perp = cross(toCam, normalize(aTan));
    float plen = length(perp);
    perp = (plen > 1e-4) ? (perp / plen) : vec3(0.0, 0.0, 1.0);
    // Slightly thicker in fast suction cores & vortex spirals!
    float rad = uRadius * (0.82 + 0.30 * clamp((aSpd - 0.8) / 0.5, 0.0, 1.0));
    vec3 worldPos = aPos + perp * (aSide * rad);
    vSpd = aSpd;
    vPhase = aPhase;
    vSide = aSide;
    vU = aU;
    gl_Position = uMVP * vec4(worldPos, 1.0);
  }
`;
const FS_RIBBON = `
  precision mediump float;
  uniform float uTime;
  uniform float uSmoke;
  uniform float uFade;
  varying float vSpd;
  varying float vPhase;
  varying float vSide;
  varying float vU;
` + RAMP_GLSL + `
  void main() {
    float r2 = clamp(vSide * vSide, 0.0, 1.0);
    float cyl = sqrt(1.0 - r2);
    // Center freestream 1.00x at cool cyan-teal (t=0.36); wakes <0.85x drop to deep cobalt; suction >1.06x blooms gold -> coral-red!
    float tCol = (vSpd < 1.0)
      ? 0.36 * clamp((vSpd - 0.68) / 0.32, 0.0, 1.0)
      : 0.36 + 0.64 * pow(clamp((vSpd - 1.00) / 0.21, 0.0, 1.0), 0.78);
    vec3 col = turboRamp(tCol);

    // AirShaper disturbance weighting: calm undisturbed freestream stays subtle so perturbed suction/wake/vortex tubes POP!
    float disturb = clamp(abs(vSpd - 1.0) / 0.085, 0.0, 1.0);
    float baseVis = mix(0.08, 0.34, disturb);
    float spec = pow(cyl, 3.0) * (0.12 + 0.22 * disturb);
    float ends = smoothstep(0.0, 0.08, vU) * smoothstep(1.0, 0.86, vU);

    float alpha = baseVis * cyl * ends * uFade;
    vec3 finalCol = col * (0.78 + 0.32 * cyl) + vec3(spec * 0.35);

    if (uSmoke > 0.5) {
      float cyc = fract(vPhase * 2.8 - uTime * 0.62);
      float wave = smoothstep(0.28, 0.92, cyc) * smoothstep(1.0, 0.92, cyc);
      finalCol = mix(finalCol * 0.85, mix(col, vec3(1.0), 0.28), wave);
      alpha = (baseVis * 0.45 + (0.16 + 0.36 * disturb) * wave) * cyl * ends * uFade;
    }
    if (alpha < 0.01) discard;
    gl_FragColor = vec4(finalCol, alpha);
  }
`;

// Fresnel Rim-Lit Volumetric Wake & Vortex Plume Shader!
const VS_WAKE = `
  attribute vec3 aPos;
  attribute vec3 aNorm;
  uniform mat4 uMVP;
  varying vec3 vPos;
  varying vec3 vNorm;
  void main() {
    vPos = aPos;
    vNorm = aNorm;
    gl_Position = uMVP * vec4(aPos, 1.0);
  }
`;
const FS_WAKE = `
  precision mediump float;
  uniform vec3 uCamPos;
  uniform float uFade;
  varying vec3 vPos;
  varying vec3 vNorm;
  void main() {
    vec3 V = normalize(uCamPos - vPos);
    vec3 N = normalize(vNorm);
    float ndv = abs(dot(N, V));
    // Soft volumetric cloud: glowing interior + Fresnel silhouette!
    float alpha = (0.11 + 0.24 * pow(1.0 - ndv, 1.6)) * uFade;
    vec3 cCore = vec3(0.22, 0.62, 0.98);
    vec3 cRim  = vec3(0.68, 0.88, 1.00);
    gl_FragColor = vec4(mix(cCore, cRim, 1.0 - ndv), alpha);
  }
`;

// Textured 2D Laser-Sheet Slice Shader!
const VS_SLICE = `
  attribute vec3 aPos;
  attribute vec2 aUV;
  uniform mat4 uMVP;
  varying vec2 vUV;
  void main() {
    vUV = aUV;
    gl_Position = uMVP * vec4(aPos, 1.0);
  }
`;
const FS_SLICE = `
  precision mediump float;
  uniform sampler2D uTex;
  uniform float uSliceIdx;
  uniform float uSliceCount;
  varying vec2 vUV;
  void main() {
    float v = (uSliceIdx + clamp(vUV.y, 0.006, 0.994)) / uSliceCount;
    vec4 tex = texture2D(uTex, vec2(clamp(vUV.x, 0.002, 0.998), v));
    // Crisp glowing laser border!
    float bx = min(vUV.x, 1.0 - vUV.x);
    float by = min(vUV.y, 1.0 - vUV.y);
    if (bx < 0.004 || by < 0.007) {
      gl_FragColor = vec4(0.38, 0.78, 1.0, 0.85);
      return;
    }
    gl_FragColor = tex;
  }
`;

function compile(t, s) {
  const sh = gl.createShader(t); gl.shaderSource(sh, s); gl.compileShader(sh);
  if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh));
  return sh;
}
function link(vs, fs) {
  const p = gl.createProgram();
  gl.attachShader(p, compile(gl.VERTEX_SHADER, vs));
  gl.attachShader(p, compile(gl.FRAGMENT_SHADER, fs));
  gl.linkProgram(p);
  if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  return p;
}

const progSolid  = link(VS_SOLID, FS_SOLID);
const progLine   = link(VS_LINE, FS_LINE);
const progRibbon = link(VS_RIBBON, FS_RIBBON);
const progWake   = link(VS_WAKE, FS_WAKE);
const progSlice  = link(VS_SLICE, FS_SLICE);

function b64ToF32(b64) {
  if (!b64) return new Float32Array(0);
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return new Float32Array(bytes.buffer);
}
function makeBuf(arr, usage) {
  const b = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, b);
  gl.bufferData(gl.ARRAY_BUFFER, arr, usage || gl.STATIC_DRAW);
  return b;
}
function loadAtlasTex(url) {
  const tex = gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D, tex);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array([0,0,0,0]));
  const img = new Image();
  img.onload = () => {
    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL, false);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, img);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
  };
  img.src = url;
  return tex;
}

// 256x256 A1 build-plate grid
const gridVerts = [];
for (let i = 0; i <= 256; i += 16) {
  gridVerts.push(i, 0, -0.04, i, 256, -0.04, 0, i, -0.04, 256, i, -0.04);
}
const bedGridBuf = makeBuf(new Float32Array(gridVerts));
const bedGridCount = gridVerts.length / 3;
const bedQuadBuf = makeBuf(new Float32Array([0,0,-0.08, 256,0,-0.08, 256,256,-0.08, 0,0,-0.08, 256,256,-0.08, 0,256,-0.08]));
const bedNormBuf = makeBuf(new Float32Array(new Array(6).fill([0,0,1]).flat()));
const bedZeroBuf = makeBuf(new Float32Array(6));

for (const key of Object.keys(SCENES)) {
  SCENES[key].gpuParts = SCENES[key].parts.map(p => {
    const pos = b64ToF32(p.pos_b64);
    const norm = b64ToF32(p.norm_b64);
    const edges = b64ToF32(p.edges_b64);
    const cadEdges = b64ToF32(p.cad_edges_b64);
    const cp = b64ToF32(p.cp_b64);
    const bl = b64ToF32(p.bl_b64);
    return {
      ...p,
      posBuf: makeBuf(pos),
      normBuf: makeBuf(norm),
      cpBuf: makeBuf(cp),
      blBuf: makeBuf(bl),
      triVerts: pos.length / 3,
      edgeBuf: makeBuf(edges),
      edgeVerts: edges.length / 3,
      cadBuf: makeBuf(cadEdges),
      cadVerts: cadEdges.length / 3,
    };
  });
}

const LBM = SCENES.assembled.lbm;
const ribbonBuf = makeBuf(b64ToF32(LBM.ribbons_b64));
const wakePosBuf = makeBuf(b64ToF32(LBM.wake_pos_b64));
const wakeNrmBuf = makeBuf(b64ToF32(LBM.wake_nrm_b64));
const yAtlasTex = loadAtlasTex(LBM.y_atlas);
const xAtlasTex = loadAtlasTex(LBM.x_atlas);
const sliceQuadBuf = gl.createBuffer();

let activeMode = 'assembled';
let explodeT = 0.0, playing = false, playDir = 1;
let shadeMode = 'cad';
let surfMode = 0; // 0=part, 1=cp, 2=bl
let showFlow = true, showSmoke = true, showWake = false, showSlice = false;
let flowDensity = 0.42;
let sliceAxis = 'y', sliceIdx = 6;

function defaultCam(mode) {
  const sc = SCENES[mode];
  if (mode === 'plate') return { yaw: -1.5708, pitch: 1.05, dist: 340, target: [...sc.center] };
  return { yaw: -2.32, pitch: 0.44, dist: sc.radius * 2.55, target: [22.0, 0.0, 10.0] };
}
let cam = defaultCam('assembled');

function updateSliceLabel() {
  const lbl = document.getElementById('sliceLabel');
  if (sliceAxis === 'y') {
    const yv = LBM.y_min + (LBM.y_max - LBM.y_min) * (sliceIdx / (LBM.y_count - 1));
    lbl.textContent = `y = +${Math.round(yv)} mm`;
  } else {
    const xv = LBM.x_min + (LBM.x_max - LBM.x_min) * (sliceIdx / (LBM.x_count - 1));
    lbl.textContent = `x = ${xv >= 0 ? '+' : ''}${Math.round(xv)} mm`;
  }
}
updateSliceLabel();

function syncLegend() {
  const lo = document.getElementById('legLo'), mid = document.getElementById('legMid'), hi = document.getElementById('legHi');
  if (surfMode === 1) {
    lo.textContent = 'Cp -0.75 (suction)'; mid.textContent = '-0.10'; hi.textContent = '+0.55 (stagnation)';
  } else if (surfMode === 2) {
    lo.textContent = '0.25× V∞ (wake)'; mid.textContent = '0.75×'; hi.textContent = '1.25× V∞ (attached)';
  } else {
    lo.textContent = '0.70× V∞ (wake)'; mid.textContent = '1.00× V∞'; hi.textContent = '1.22× V∞ (suction)';
  }
}

function rebuildPartsUI() {
  const list = document.getElementById('partsList');
  list.innerHTML = '';
  SCENES[activeMode].gpuParts.forEach(p => {
    const row = document.createElement('div');
    row.className = 'part-row';
    const lbl = document.createElement('label');
    const cb = document.createElement('input');
    cb.type = 'checkbox'; cb.checked = p.visible;
    cb.addEventListener('change', () => { p.visible = cb.checked; });
    const sw = document.createElement('span');
    sw.className = 'swatch'; sw.style.background = p.hex;
    lbl.append(cb, sw, document.createTextNode(p.name));
    row.append(lbl);
    list.append(row);
  });
  const isAsm = activeMode === 'assembled';
  document.getElementById('explodeSec').style.display = isAsm ? 'block' : 'none';
  document.getElementById('tunnelSec').style.display = isAsm ? 'block' : 'none';
}
rebuildPartsUI();

function setMode(m) {
  activeMode = m;
  document.getElementById('modeAsm').setAttribute('aria-pressed', m === 'assembled');
  document.getElementById('modePlate').setAttribute('aria-pressed', m === 'plate');
  cam = defaultCam(m);
  rebuildPartsUI();
}
document.getElementById('modeAsm').addEventListener('click', () => setMode('assembled'));
document.getElementById('modePlate').addEventListener('click', () => setMode('plate'));

document.getElementById('flowToggle').addEventListener('change', e => { showFlow = e.target.checked; });
document.getElementById('smokeToggle').addEventListener('change', e => { showSmoke = e.target.checked; });
document.getElementById('wakeToggle').addEventListener('change', e => { showWake = e.target.checked; });
document.getElementById('densSlider').addEventListener('input', e => {
  flowDensity = parseFloat(e.target.value);
  document.getElementById('densVal').textContent = `${Math.round(flowDensity * 100)}%`;
});
document.getElementById('sliceToggle').addEventListener('change', e => {
  showSlice = e.target.checked;
  document.getElementById('sliceControls').style.display = showSlice ? 'block' : 'none';
});
document.getElementById('sliceSlider').addEventListener('input', e => {
  sliceIdx = parseInt(e.target.value, 10);
  updateSliceLabel();
});
document.querySelectorAll('[data-saxis]').forEach(btn => btn.addEventListener('click', () => {
  sliceAxis = btn.dataset.saxis;
  document.querySelectorAll('[data-saxis]').forEach(b => b.setAttribute('aria-pressed', b.dataset.saxis === sliceAxis));
  const sl = document.getElementById('sliceSlider');
  sl.max = (sliceAxis === 'y' ? LBM.y_count : LBM.x_count) - 1;
  sliceIdx = Math.min(sliceIdx, parseInt(sl.max, 10));
  sl.value = sliceIdx;
  updateSliceLabel();
}));

const surfKeys = ['part', 'cp', 'bl'];
function setSurf(name) {
  surfMode = surfKeys.indexOf(name);
  document.querySelectorAll('[data-surf]').forEach(b => b.setAttribute('aria-pressed', b.dataset.surf === name));
  syncLegend();
}
document.querySelectorAll('[data-surf]').forEach(b => b.addEventListener('click', () => setSurf(b.dataset.surf)));

const shadeOrder = ['cad', 'xray', 'creases', 'off'];
function setShade(m) {
  shadeMode = m;
  document.querySelectorAll('[data-shade]').forEach(b => b.setAttribute('aria-pressed', b.dataset.shade === m));
}
document.querySelectorAll('[data-shade]').forEach(b => b.addEventListener('click', () => setShade(b.dataset.shade)));

window.addEventListener('keydown', e => {
  const k = e.key.toLowerCase();
  if (k === 'e' || k === 'w') setShade(shadeOrder[(shadeOrder.indexOf(shadeMode) + 1) % shadeOrder.length]);
  else if (k === 'f') { showFlow = !showFlow; document.getElementById('flowToggle').checked = showFlow; }
  else if (k === 'p') setSurf(surfKeys[(surfMode + 1) % surfKeys.length]);
  else if (k === 's') {
    showSlice = !showSlice;
    document.getElementById('sliceToggle').checked = showSlice;
    document.getElementById('sliceControls').style.display = showSlice ? 'block' : 'none';
  }
});

const slider = document.getElementById('explodeSlider');
const expVal = document.getElementById('explodeVal');
const playBtn = document.getElementById('playBtn');
slider.addEventListener('input', () => {
  explodeT = parseFloat(slider.value);
  expVal.textContent = `${Math.round(explodeT * 100)}%`;
  playing = false; playBtn.textContent = 'Play';
});
playBtn.addEventListener('click', () => { playing = !playing; playBtn.textContent = playing ? 'Pause' : 'Play'; });

document.querySelectorAll('[data-cam]').forEach(btn => btn.addEventListener('click', () => {
  const sc = SCENES[activeMode], preset = btn.dataset.cam;
  cam.target = activeMode === 'plate' ? [...sc.center] : [22.0, 0.0, 10.0];
  cam.dist = activeMode === 'plate' ? 340 : sc.radius * 2.35;
  if (preset === 'iso') cam = defaultCam(activeMode);
  else if (preset === 'top') { cam.yaw = -1.5708; cam.pitch = 1.51; }
  else if (preset === 'side') { cam.yaw = -1.5708; cam.pitch = 0.03; }
  else if (preset === 'front') { cam.yaw = 3.1416; cam.pitch = 0.05; }
  else if (preset === 'bottom') { cam.yaw = -2.35; cam.pitch = -0.62; }
}));

canvas.addEventListener('dblclick', () => { cam = defaultCam(activeMode); });
canvas.addEventListener('contextmenu', e => e.preventDefault());
let drag = null, lx = 0, ly = 0;
canvas.addEventListener('pointerdown', e => {
  canvas.setPointerCapture(e.pointerId);
  drag = (e.button === 2 || e.shiftKey) ? 'pan' : 'orbit';
  lx = e.clientX; ly = e.clientY;
});
canvas.addEventListener('pointermove', e => {
  if (!drag) return;
  const dx = e.clientX - lx, dy = e.clientY - ly;
  lx = e.clientX; ly = e.clientY;
  if (drag === 'orbit') {
    cam.yaw -= dx * 0.0075;
    cam.pitch = Math.max(-1.53, Math.min(1.53, cam.pitch + dy * 0.0075));
  } else {
    const sc = cam.dist * 0.0014;
    const rx = -Math.sin(cam.yaw), ry = Math.cos(cam.yaw);
    const ux = -Math.cos(cam.yaw) * Math.sin(cam.pitch);
    const uy = -Math.sin(cam.yaw) * Math.sin(cam.pitch);
    const uz = Math.cos(cam.pitch);
    cam.target[0] += (-dx * rx + dy * ux) * sc;
    cam.target[1] += (-dx * ry + dy * uy) * sc;
    cam.target[2] += (dy * uz) * sc;
  }
});
canvas.addEventListener('pointerup', () => { drag = null; });
canvas.addEventListener('wheel', e => {
  e.preventDefault();
  cam.dist = Math.max(18, Math.min(1400, cam.dist * Math.exp(e.deltaY * 0.0011)));
}, { passive: false });

function mat4Perspective(fov, aspect, near, far) {
  const f = 1.0 / Math.tan(fov / 2), nf = 1 / (near - far);
  return new Float32Array([f/aspect,0,0,0, 0,f,0,0, 0,0,(far+near)*nf,-1, 0,0,2*far*near*nf,0]);
}
function mat4LookAt(eye, ctr, up) {
  let zx = eye[0]-ctr[0], zy = eye[1]-ctr[1], zz = eye[2]-ctr[2];
  let l = Math.hypot(zx,zy,zz); zx/=l; zy/=l; zz/=l;
  let xx = up[1]*zz - up[2]*zy, xy = up[2]*zx - up[0]*zz, xz = up[0]*zy - up[1]*zx;
  l = Math.hypot(xx,xy,xz); xx/=l; xy/=l; xz/=l;
  let yx = zy*xz - zz*xy, yy = zz*xx - zx*xz, yz = zx*xy - zy*xx;
  return new Float32Array([
    xx, yx, zx, 0,  xy, yy, zy, 0,  xz, yz, zz, 0,
    -(xx*eye[0]+xy*eye[1]+xz*eye[2]), -(yx*eye[0]+yy*eye[1]+yz*eye[2]), -(zx*eye[0]+zy*eye[1]+zz*eye[2]), 1
  ]);
}
function mat4Mul(a, b) {
  const o = new Float32Array(16);
  for (let i=0;i<4;i++) for (let j=0;j<4;j++) o[j*4+i] = a[i]*b[j*4] + a[4+i]*b[j*4+1] + a[8+i]*b[j*4+2] + a[12+i]*b[j*4+3];
  return o;
}

let lastT = performance.now();
function frame(now) {
  const dt = Math.min(0.05, (now - lastT) / 1000); lastT = now;
  if (playing && activeMode === 'assembled') {
    explodeT += playDir * dt * 0.42;
    if (explodeT >= 1) { explodeT = 1; playDir = -1; }
    if (explodeT <= 0) { explodeT = 0; playDir = 1; }
    slider.value = explodeT;
    expVal.textContent = `${Math.round(explodeT * 100)}%`;
  }

  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.floor(canvas.clientWidth * dpr), h = Math.floor(canvas.clientHeight * dpr);
  if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
  gl.viewport(0, 0, w, h);
  gl.clearColor(0.028, 0.047, 0.094, 1.0);
  gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
  gl.enable(gl.DEPTH_TEST);
  gl.depthFunc(gl.LESS);

  const eye = [
    cam.target[0] + cam.dist * Math.cos(cam.pitch) * Math.cos(cam.yaw),
    cam.target[1] + cam.dist * Math.cos(cam.pitch) * Math.sin(cam.yaw),
    cam.target[2] + cam.dist * Math.sin(cam.pitch),
  ];
  const mvp = mat4Mul(mat4Perspective(0.68, w / Math.max(h, 1), 1.5, 3200.0), mat4LookAt(eye, cam.target, [0, 0, 1]));
  const sc = SCENES[activeMode];
  const tExp = activeMode === 'assembled' ? explodeT : 0.0;
  const tunnelFade = Math.max(0.0, 1.0 - tExp * 1.25);

  if (sc.show_bed) {
    gl.useProgram(progSolid);
    gl.uniformMatrix4fv(gl.getUniformLocation(progSolid, 'uMVP'), false, mvp);
    gl.uniform3f(gl.getUniformLocation(progSolid, 'uOffset'), 0, 0, 0);
    gl.uniform3f(gl.getUniformLocation(progSolid, 'uColor'), 0.11, 0.15, 0.23);
    gl.uniform1f(gl.getUniformLocation(progSolid, 'uAlpha'), 1.0);
    gl.uniform1i(gl.getUniformLocation(progSolid, 'uSurfMode'), 0);
    const ap = gl.getAttribLocation(progSolid, 'aPos'), an = gl.getAttribLocation(progSolid, 'aNorm');
    const acp = gl.getAttribLocation(progSolid, 'aCp'), abl = gl.getAttribLocation(progSolid, 'aBl');
    gl.bindBuffer(gl.ARRAY_BUFFER, bedQuadBuf); gl.enableVertexAttribArray(ap); gl.vertexAttribPointer(ap, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, bedNormBuf); gl.enableVertexAttribArray(an); gl.vertexAttribPointer(an, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, bedZeroBuf); gl.enableVertexAttribArray(acp); gl.vertexAttribPointer(acp, 1, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, bedZeroBuf); gl.enableVertexAttribArray(abl); gl.vertexAttribPointer(abl, 1, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, 6);

    gl.useProgram(progLine);
    gl.uniformMatrix4fv(gl.getUniformLocation(progLine, 'uMVP'), false, mvp);
    gl.uniform3f(gl.getUniformLocation(progLine, 'uOffset'), 0, 0, 0);
    gl.uniform4f(gl.getUniformLocation(progLine, 'uColor'), 0.28, 0.36, 0.50, 0.52);
    const lp = gl.getAttribLocation(progLine, 'aPos');
    gl.bindBuffer(gl.ARRAY_BUFFER, bedGridBuf); gl.enableVertexAttribArray(lp); gl.vertexAttribPointer(lp, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.LINES, 0, bedGridCount);
  }

  // Pass 1: Opaque CAD Solids (builds complete Z-buffer)
  gl.disable(gl.BLEND);
  gl.depthMask(true);
  gl.depthFunc(gl.LESS);
  gl.useProgram(progSolid);
  gl.enable(gl.POLYGON_OFFSET_FILL);
  gl.polygonOffset(1.0, 1.0);
  gl.uniformMatrix4fv(gl.getUniformLocation(progSolid, 'uMVP'), false, mvp);
  gl.uniform1i(gl.getUniformLocation(progSolid, 'uSurfMode'), activeMode === 'assembled' ? surfMode : 0);
  const ap = gl.getAttribLocation(progSolid, 'aPos'), an = gl.getAttribLocation(progSolid, 'aNorm');
  const acp = gl.getAttribLocation(progSolid, 'aCp'), abl = gl.getAttribLocation(progSolid, 'aBl');
  for (const p of sc.gpuParts) {
    if (!p.visible || p.triVerts === 0 || p.opacity < 0.99) continue;
    gl.uniform3f(gl.getUniformLocation(progSolid, 'uOffset'), p.motion[0]*tExp, p.motion[1]*tExp, p.motion[2]*tExp);
    gl.uniform3f(gl.getUniformLocation(progSolid, 'uColor'), p.color[0], p.color[1], p.color[2]);
    gl.uniform1f(gl.getUniformLocation(progSolid, 'uAlpha'), 1.0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.posBuf); gl.enableVertexAttribArray(ap); gl.vertexAttribPointer(ap, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.normBuf); gl.enableVertexAttribArray(an); gl.vertexAttribPointer(an, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.cpBuf); gl.enableVertexAttribArray(acp); gl.vertexAttribPointer(acp, 1, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.blBuf); gl.enableVertexAttribArray(abl); gl.vertexAttribPointer(abl, 1, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, p.triVerts);
  }
  gl.disable(gl.POLYGON_OFFSET_FILL);
  gl.disableVertexAttribArray(an); gl.disableVertexAttribArray(acp); gl.disableVertexAttribArray(abl);

  // Pass 2: Crisp CAD B-Rep / X-Ray / Crease Edges
  if (shadeMode !== 'off') {
    gl.useProgram(progLine);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    gl.uniformMatrix4fv(gl.getUniformLocation(progLine, 'uMVP'), false, mvp);
    const lp = gl.getAttribLocation(progLine, 'aPos');
    for (const p of sc.gpuParts) {
      if (!p.visible || p.triVerts === 0 || p.opacity < 0.99) continue;
      gl.uniform3f(gl.getUniformLocation(progLine, 'uOffset'), p.motion[0]*tExp, p.motion[1]*tExp, p.motion[2]*tExp);
      if ((shadeMode === 'cad' || shadeMode === 'xray') && p.cadVerts > 0) {
        gl.bindBuffer(gl.ARRAY_BUFFER, p.cadBuf);
        gl.enableVertexAttribArray(lp); gl.vertexAttribPointer(lp, 3, gl.FLOAT, false, 0, 0);
        gl.depthFunc(gl.LEQUAL);
        gl.uniform4f(gl.getUniformLocation(progLine, 'uColor'), 0.02, 0.05, 0.11, 0.82);
        gl.drawArrays(gl.LINES, 0, p.cadVerts);
        if (shadeMode === 'xray') {
          gl.depthFunc(gl.GREATER);
          gl.uniform4f(gl.getUniformLocation(progLine, 'uColor'), p.color[0]*0.65+0.35, p.color[1]*0.65+0.35, p.color[2]*0.65+0.35, 0.30);
          gl.drawArrays(gl.LINES, 0, p.cadVerts);
        }
      } else if (shadeMode === 'creases' && p.edgeVerts > 0) {
        gl.depthFunc(gl.LEQUAL);
        gl.uniform4f(gl.getUniformLocation(progLine, 'uColor'), 0.03, 0.06, 0.12, 0.78);
        gl.bindBuffer(gl.ARRAY_BUFFER, p.edgeBuf);
        gl.enableVertexAttribArray(lp); gl.vertexAttribPointer(lp, 3, gl.FLOAT, false, 0, 0);
        gl.drawArrays(gl.LINES, 0, p.edgeVerts);
      }
    }
    gl.depthFunc(gl.LESS);
  }

  // Pass 3: Interactive 2D Laser-Sheet Cross-Section Curtain
  if (activeMode === 'assembled' && showSlice && tunnelFade > 0.02) {
    gl.useProgram(progSlice);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    gl.uniformMatrix4fv(gl.getUniformLocation(progSlice, 'uMVP'), false, mvp);
    let q;
    if (sliceAxis === 'y') {
      const yv = LBM.y_min + (LBM.y_max - LBM.y_min) * (sliceIdx / (LBM.y_count - 1));
      const [x0, x1] = LBM.y_xbounds, [z0, z1] = LBM.y_zbounds;
      q = new Float32Array([
        x0,yv,z0, 0,0,  x1,yv,z0, 1,0,  x1,yv,z1, 1,1,
        x0,yv,z0, 0,0,  x1,yv,z1, 1,1,  x0,yv,z1, 0,1,
      ]);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, yAtlasTex);
      gl.uniform1f(gl.getUniformLocation(progSlice, 'uSliceCount'), LBM.y_count);
    } else {
      const xv = LBM.x_min + (LBM.x_max - LBM.x_min) * (sliceIdx / (LBM.x_count - 1));
      const [y0, y1] = LBM.x_ybounds, [z0, z1] = LBM.x_zbounds;
      q = new Float32Array([
        xv,y0,z0, 0,0,  xv,y1,z0, 1,0,  xv,y1,z1, 1,1,
        xv,y0,z0, 0,0,  xv,y1,z1, 1,1,  xv,y0,z1, 0,1,
      ]);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, xAtlasTex);
      gl.uniform1f(gl.getUniformLocation(progSlice, 'uSliceCount'), LBM.x_count);
    }
    gl.uniform1i(gl.getUniformLocation(progSlice, 'uTex'), 0);
    gl.uniform1f(gl.getUniformLocation(progSlice, 'uSliceIdx'), sliceIdx);
    gl.bindBuffer(gl.ARRAY_BUFFER, sliceQuadBuf);
    gl.bufferData(gl.ARRAY_BUFFER, q, gl.DYNAMIC_DRAW);
    const sp = gl.getAttribLocation(progSlice, 'aPos'), suv = gl.getAttribLocation(progSlice, 'aUV');
    gl.enableVertexAttribArray(sp); gl.vertexAttribPointer(sp, 3, gl.FLOAT, false, 20, 0);
    gl.enableVertexAttribArray(suv); gl.vertexAttribPointer(suv, 2, gl.FLOAT, false, 20, 12);
    gl.drawArrays(gl.TRIANGLES, 0, 6);
    gl.disableVertexAttribArray(suv);
  }

  // Pass 4: 3D Volumetric Wake & Wingtip-Vortex Plume Cloud
  if (activeMode === 'assembled' && showWake && tunnelFade > 0.02 && LBM.wake_verts > 0) {
    gl.useProgram(progWake);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    gl.uniformMatrix4fv(gl.getUniformLocation(progWake, 'uMVP'), false, mvp);
    gl.uniform3f(gl.getUniformLocation(progWake, 'uCamPos'), eye[0], eye[1], eye[2]);
    gl.uniform1f(gl.getUniformLocation(progWake, 'uFade'), tunnelFade);
    const wp = gl.getAttribLocation(progWake, 'aPos'), wn = gl.getAttribLocation(progWake, 'aNorm');
    gl.bindBuffer(gl.ARRAY_BUFFER, wakePosBuf); gl.enableVertexAttribArray(wp); gl.vertexAttribPointer(wp, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, wakeNrmBuf); gl.enableVertexAttribArray(wn); gl.vertexAttribPointer(wn, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, LBM.wake_verts);
    gl.disableVertexAttribArray(wn);
  }

  // Pass 5: 3D Volumetric Shaded Streamline Tubes + 60 FPS Convective Smoke Comets!
  if (activeMode === 'assembled' && showFlow && tunnelFade > 0.02 && LBM.ribbon_verts > 0) {
    gl.useProgram(progRibbon);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    gl.uniformMatrix4fv(gl.getUniformLocation(progRibbon, 'uMVP'), false, mvp);
    gl.uniform3f(gl.getUniformLocation(progRibbon, 'uCamPos'), eye[0], eye[1], eye[2]);
    gl.uniform1f(gl.getUniformLocation(progRibbon, 'uRadius'), 0.22);
    gl.uniform1f(gl.getUniformLocation(progRibbon, 'uTime'), now * 0.001);
    gl.uniform1f(gl.getUniformLocation(progRibbon, 'uSmoke'), showSmoke ? 1.0 : 0.0);
    gl.uniform1f(gl.getUniformLocation(progRibbon, 'uFade'), tunnelFade);

    gl.bindBuffer(gl.ARRAY_BUFFER, ribbonBuf);
    const rp = gl.getAttribLocation(progRibbon, 'aPos');
    const rt = gl.getAttribLocation(progRibbon, 'aTan');
    const rs = gl.getAttribLocation(progRibbon, 'aSpd');
    const rph = gl.getAttribLocation(progRibbon, 'aPhase');
    const rsd = gl.getAttribLocation(progRibbon, 'aSide');
    const ru = gl.getAttribLocation(progRibbon, 'aU');
    gl.enableVertexAttribArray(rp);  gl.vertexAttribPointer(rp,  3, gl.FLOAT, false, 40, 0);
    gl.enableVertexAttribArray(rt);  gl.vertexAttribPointer(rt,  3, gl.FLOAT, false, 40, 12);
    gl.enableVertexAttribArray(rs);  gl.vertexAttribPointer(rs,  1, gl.FLOAT, false, 40, 24);
    gl.enableVertexAttribArray(rph); gl.vertexAttribPointer(rph, 1, gl.FLOAT, false, 40, 28);
    gl.enableVertexAttribArray(rsd); gl.vertexAttribPointer(rsd, 1, gl.FLOAT, false, 40, 32);
    gl.enableVertexAttribArray(ru);  gl.vertexAttribPointer(ru,  1, gl.FLOAT, false, 40, 36);
    const nLinesDraw = Math.max(4, Math.round(LBM.line_count * flowDensity));
    gl.drawArrays(gl.TRIANGLES, 0, nLinesDraw * LBM.verts_per_line);
    gl.disableVertexAttribArray(rt); gl.disableVertexAttribArray(rs);
    gl.disableVertexAttribArray(rph); gl.disableVertexAttribArray(rsd); gl.disableVertexAttribArray(ru);
  }

  // Pass 6: Translucent Ballast Core (Plate mode if toggled)
  gl.useProgram(progSolid);
  gl.uniform1i(gl.getUniformLocation(progSolid, 'uSurfMode'), 0);
  gl.enableVertexAttribArray(an); gl.enableVertexAttribArray(acp); gl.enableVertexAttribArray(abl);
  for (const p of sc.gpuParts) {
    if (!p.visible || p.triVerts === 0 || p.opacity >= 0.99) continue;
    gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.depthMask(false);
    gl.uniform3f(gl.getUniformLocation(progSolid, 'uOffset'), p.motion[0]*tExp, p.motion[1]*tExp, p.motion[2]*tExp);
    gl.uniform3f(gl.getUniformLocation(progSolid, 'uColor'), p.color[0], p.color[1], p.color[2]);
    gl.uniform1f(gl.getUniformLocation(progSolid, 'uAlpha'), p.opacity);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.posBuf); gl.enableVertexAttribArray(ap); gl.vertexAttribPointer(ap, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.normBuf); gl.enableVertexAttribArray(an); gl.vertexAttribPointer(an, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.cpBuf); gl.enableVertexAttribArray(acp); gl.vertexAttribPointer(acp, 1, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.blBuf); gl.enableVertexAttribArray(abl); gl.vertexAttribPointer(abl, 1, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, p.triVerts);
  }
  gl.disableVertexAttribArray(an); gl.disableVertexAttribArray(acp); gl.disableVertexAttribArray(abl);
  gl.depthMask(true);
  gl.disable(gl.BLEND);

  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
</script>
</body>
</html>
"""


def main() -> None:
    default_out = Path(__file__).resolve().parent / "out"
    ap = argparse.ArgumentParser(description="Build standalone WebGL CAD + LBM Wind Tunnel preview HTML.")
    ap.add_argument("--out-dir", type=Path, default=default_out)
    ap.add_argument("--lbm", type=Path, default=None, help="Path to lbm_glider.npz (defaults to <out-dir>/lbm_glider.npz)")
    args = ap.parse_args()

    out_dir = args.out_dir.resolve()
    parts_dir = out_dir / "parts_stl"
    asm_dir = out_dir / "asm_stl"
    lbm_path = args.lbm if args.lbm is not None else (out_dir / "lbm_glider.npz")
    if not lbm_path.exists():
        raise SystemExit(f"Missing {lbm_path}; run run_lbm_windtunnel.py first.")

    plate_solids = bd.import_step(out_dir / "aero_snap_280_plate.step").solids()
    asm_solids = bd.import_step(out_dir / "aero_snap_280_assembly.step").solids()
    plate_cad_edges = [cad_edges_array(s, offset=(128.0, 128.0, 0.0)) for s in plate_solids]
    wing_cad_bent = map_flat_wing_pts_to_bent(cad_edges_array(plate_solids[0], offset=(0.0, 0.0, 0.0), max_seg_len=1.4))
    asm_cad_edges = [wing_cad_bent] + [cad_edges_array(s) for s in asm_solids[1:]]

    def load_plate_stl(name: str) -> trimesh.Trimesh:
        tm = trimesh.load(parts_dir / f"{name}.stl", force="mesh")
        tm.apply_translation([128.0, 128.0, 0.0])
        return tm

    wing_plate = load_plate_stl("1_Wing_280mm")
    v = wing_plate.vertices.copy()
    v[:, 0] -= 128.0 - 12.0
    v[:, 1] -= 128.0 + 12.0
    ca_r, sa_r = math.cos(math.radians(45.0)), math.sin(math.radians(45.0))
    wing_local = trimesh.Trimesh(vertices=np.column_stack([ca_r * v[:, 0] - sa_r * v[:, 1], sa_r * v[:, 0] + ca_r * v[:, 1], v[:, 2]]), faces=wing_plate.faces.copy(), process=False)
    for _ in range(5):
        if wing_local.edges_unique_length.max() <= 1.8:
            break
        wing_local = wing_local.subdivide_to_size(max_edge=1.8)

    vw = wing_local.vertices.copy()
    out_v = np.zeros_like(vw)
    d_rad, a_w = math.radians(bg.DIHEDRAL_DEG), math.radians(bg.WING_INC_DEG)
    ca_w, sa_w = math.cos(a_w), math.sin(a_w)
    cd_r, sd_r = math.cos(d_rad), math.sin(d_rad)
    for i, (xf, yf, zf) in enumerate(vw):
        ay = abs(float(yf)); sgn = 1.0 if yf >= 0.0 else -1.0
        xl_p, xt_p = bg.wing_planform_proj(ay); xl_f, xt_f = bg.wing_planform_flat(ay)
        cp = xt_p - xl_p; cf = max(xt_f - xl_f, 1e-6)
        u = min(1.0, max(0.0, (xf - xl_f) / cf)); xp = xl_p + u * cp
        bl = min(1.0, max(0.0, (ay - 4.5) / 3.0))
        zc = bl * cp * bg.camber_z_unit(u) + (1.0 - bl) * (48.0 * bg.camber_z_unit(min(1.0, max(0.0, (xp + 12.0) / 48.0))))
        z_dih = bg.z_dih_curve(ay)
        out_v[i, 0] = xp * ca_w + zc * sa_w + zf * (-sa_w * cd_r)
        out_v[i, 1] = yf + zf * (sgn * sd_r)
        out_v[i, 2] = 5.73 + z_dih + (zc * ca_w - xp * sa_w) + zf * (-ca_w * cd_r)
    wing_bent_tm = trimesh.Trimesh(vertices=out_v, faces=wing_local.faces[:, ::-1].copy(), process=False)

    asm_specs = [
        ("Wing 280mm (Compact Sockets)", wing_bent_tm, asm_cad_edges[0], "#2563eb", [0.0, 0.0, 22.0], 1.0, True),
        ("Fuselage Datum (Seamless)", trimesh.load(asm_dir / "fuselage.stl", force="mesh"), asm_cad_edges[1], "#cbd5e1", [0.0, 0.0, 0.0], 1.0, True),
        ("H-Stab (Rounded Tips)", trimesh.load(asm_dir / "hstab.stl", force="mesh"), asm_cad_edges[2], "#3b82f6", [0.0, 0.0, 16.0], 1.0, True),
        ("Vertical Fin", trimesh.load(asm_dir / "vfin.stl", force="mesh"), asm_cad_edges[3], "#1d4ed8", [20.0, 0.0, 14.0], 1.0, True),
        ("Batten Inboard L (y=-35)", trimesh.load(asm_dir / "batten_in_L.stl", force="mesh"), asm_cad_edges[4], "#ea580c", [0.0, -8.0, -10.0], 1.0, True),
        ("Batten Inboard R (y=+35)", trimesh.load(asm_dir / "batten_in_R.stl", force="mesh"), asm_cad_edges[5], "#ea580c", [0.0, +8.0, -10.0], 1.0, True),
        ("Batten Outboard L (y=-95)", trimesh.load(asm_dir / "batten_out_L.stl", force="mesh"), asm_cad_edges[6], "#f97316", [0.0, -12.0, -10.0], 1.0, True),
        ("Batten Outboard R (y=+95)", trimesh.load(asm_dir / "batten_out_R.stl", force="mesh"), asm_cad_edges[7], "#f97316", [0.0, +12.0, -10.0], 1.0, True),
        ("Wing Dihedral Clamp (Square Lock)", trimesh.load(asm_dir / "wing_clip.stl", force="mesh"), asm_cad_edges[8], "#16a34a", [0.0, 0.0, 38.0], 1.0, True),
    ]
    plate_specs = [
        ("1_Wing_280mm", wing_plate, plate_cad_edges[0], "#2563eb", [0.0, 0.0, 0.0], 1.0, True),
        ("2_Horizontal_Stab", load_plate_stl("2_Horizontal_Stab"), plate_cad_edges[1], "#3b82f6", [0.0, 0.0, 0.0], 1.0, True),
        ("3_Fuselage_Datum", load_plate_stl("3_Fuselage_Datum"), plate_cad_edges[2], "#cbd5e1", [0.0, 0.0, 0.0], 1.0, True),
        ("4_Vertical_Fin", load_plate_stl("4_Vertical_Fin"), plate_cad_edges[3], "#1d4ed8", [0.0, 0.0, 0.0], 1.0, True),
        ("5_Batten_Inboard_L", load_plate_stl("5_Batten_Inboard_L"), plate_cad_edges[4], "#ea580c", [0.0, 0.0, 0.0], 1.0, True),
        ("6_Batten_Inboard_R", load_plate_stl("6_Batten_Inboard_R"), plate_cad_edges[5], "#ea580c", [0.0, 0.0, 0.0], 1.0, True),
        ("7_Batten_Outboard_L", load_plate_stl("7_Batten_Outboard_L"), plate_cad_edges[6], "#f97316", [0.0, 0.0, 0.0], 1.0, True),
        ("8_Batten_Outboard_R", load_plate_stl("8_Batten_Outboard_R"), plate_cad_edges[7], "#f97316", [0.0, 0.0, 0.0], 1.0, True),
        ("9_Wing_Dihedral_Clamp", load_plate_stl("9_Wing_Dihedral_Clamp"), plate_cad_edges[8], "#16a34a", [0.0, 0.0, 0.0], 1.0, True),
        ("Inset 100% Ballast Core", load_plate_stl("MOD_nose_100pct_ballast"), np.zeros((0, 3), dtype=np.float32), "#f59e0b", [0.0, 0.0, 0.0], 0.40, False),
    ]

    lbm_dict, (cp_smooth, spd_smooth, ca_p, sa_p, cg, trilinear) = build_lbm_layers(lbm_path)

    def pack_scene(specs: list, show_bed: bool, sample_lbm: bool) -> dict:
        comb = trimesh.util.concatenate([m for _, m, _, _, _, op, _ in specs if op >= 0.99])
        bmin, bmax = comb.bounds
        parts_json = []
        for nm, m, cad_e, hx, mot, op, vis in specs:
            bufs = extract_buffers(m)
            bufs["cad_edges_b64"] = base64.b64encode(np.asarray(cad_e, dtype=np.float32).tobytes()).decode("ascii")
            pos_b = np.frombuffer(base64.b64decode(bufs["pos_b64"]), dtype=np.float32).reshape(-1, 3)
            nrm_b = np.frombuffer(base64.b64decode(bufs["norm_b64"]), dtype=np.float32).reshape(-1, 3)
            if sample_lbm:
                p = pos_b - cg
                pos_w = np.column_stack([ca_p * p[:, 0] + sa_p * p[:, 2] + cg[0], p[:, 1] + cg[1], -sa_p * p[:, 0] + ca_p * p[:, 2] + cg[2]])
                nrm_w = np.column_stack([ca_p * nrm_b[:, 0] + sa_p * nrm_b[:, 2], nrm_b[:, 1], -sa_p * nrm_b[:, 0] + ca_p * nrm_b[:, 2]])
                cp_v = np.clip(trilinear(cp_smooth, pos_w + 1.85 * nrm_w), -1.05, 0.75).astype(np.float32)
                bl_v = np.clip(trilinear(spd_smooth, pos_w + 2.35 * nrm_w), 0.0, 1.45).astype(np.float32)
            else:
                cp_v = np.zeros(len(pos_b), dtype=np.float32)
                bl_v = np.zeros(len(pos_b), dtype=np.float32)
            bufs["cp_b64"] = base64.b64encode(cp_v.tobytes()).decode("ascii")
            bufs["bl_b64"] = base64.b64encode(bl_v.tobytes()).decode("ascii")
            parts_json.append({"name": nm, "hex": hx, "color": hex_to_rgb(hx), "motion": mot, "opacity": op, "visible": vis, **bufs})
        out = {"center": [128.0, 128.0, 4.0] if show_bed else (0.5 * (bmin + bmax)).tolist(), "extents": (bmax - bmin).tolist(), "radius": 182.0 if show_bed else float(0.5 * np.linalg.norm(bmax - bmin)), "show_bed": show_bed, "parts": parts_json}
        if sample_lbm:
            out["lbm"] = lbm_dict
        return out

    scenes = {"assembled": pack_scene(asm_specs, False, True), "plate": pack_scene(plate_specs, True, False)}
    out_html = out_dir / "aero_snap_280_preview.html"
    out_html.write_text(HTML_TEMPLATE.replace("__SCENES_JSON__", json.dumps(scenes)), encoding="utf-8")
    print(f"Wrote {out_html} ({out_html.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
