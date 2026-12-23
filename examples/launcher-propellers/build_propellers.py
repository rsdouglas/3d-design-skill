#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "numpy>=1.26.0",
#     "pillow>=10.0.0",
# ]
# ///
"""Parametric launcher-propeller generator (pure numpy analytic 2-manifold).

Generates three purpose-built, support-free shrouded propellers sharing the exact
5-station tapered rounded-square launcher drive socket:
  1. prop_1_peak_altitude   — 190 mm, 2-blade bellmouth flywheel rotor
  2. prop_2_max_hangtime    — 218 mm, 3-blade low-disk-loading autogyro floater
  3. prop_3_indoor_durable  — 138 mm, 4-blade recessed ceiling-safe bumper shroud

All meshes are strictly watertight 2-manifolds (genus == B, Euler chi == 2 - 2*B,
zero internal faces, iso-Z quad diagonals, sub-micron outer-rim sagitta for G2/G3
arc fitting, planar Layer-1 landing strip, and pointwise printable overhang floor).

Hub reinforcement uses a strictly INSET internal core modifier (radius inset >=
wall_loops Classic perimeters inside r_hub, Z inset inside top/bottom shells,
sparse_infill_density=100%, sparse_infill_pattern=zig-zag, NO wall_loops override)
so Bambu Studio never splits the outer hub or blade-root perimeters.
"""

from __future__ import annotations

import argparse
import json
import os
import struct
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

# ---------------------------------------------------------------------------
# 1. EXACT INNER SQUARE SOCKET GEOMETRY (5 CAD Z-stations)
# ---------------------------------------------------------------------------
# (z_mm, width_x_mm, height_y_mm, corner_radius_mm)
SOCKET_STATIONS = [
    (-5.000, 8.1920, 7.6930, 2.2210),
    (-4.703, 6.5940, 6.5110, 1.5660),
    (-1.400, 5.6760, 5.5940, 1.1060),
    ( 1.000, 5.6760, 5.5940, 1.1060),
    ( 3.000, 4.8760, 4.7940, 0.7020),
]

R_HUB_MM = 7.55


def rounded_rect_polar_r(theta: np.ndarray, w: float, h: float, rc: float) -> np.ndarray:
    """Exact radial distance r(theta) from origin to a centered rounded rectangle."""
    hx = 0.5 * w
    hy = 0.5 * h
    rc = min(rc, hx - 1e-4, hy - 1e-4)
    cx = hx - rc
    cy = hy - rc
    dx = np.abs(np.cos(theta))
    dy = np.abs(np.sin(theta))

    r_vert = hx / np.maximum(dx, 1e-12)
    r_horz = hy / np.maximum(dy, 1e-12)

    on_vert = (r_vert * dy) <= cy + 1e-9
    on_horz = (r_horz * dx) <= cx + 1e-9

    b_half = cx * dx + cy * dy
    c_term = cx * cx + cy * cy - rc * rc
    disc = np.maximum(b_half * b_half - c_term, 0.0)
    r_corn = b_half + np.sqrt(disc)

    return np.where(on_vert, r_vert, np.where(on_horz, r_horz, r_corn))


def socket_r_at_z(theta: np.ndarray, z: float) -> np.ndarray:
    zs = [s[0] for s in SOCKET_STATIONS]
    ws = [s[1] for s in SOCKET_STATIONS]
    hs = [s[2] for s in SOCKET_STATIONS]
    rcs = [s[3] for s in SOCKET_STATIONS]
    w = float(np.interp(z, zs, ws))
    h = float(np.interp(z, zs, hs))
    rc = float(np.interp(z, zs, rcs))
    return rounded_rect_polar_r(theta, w, h, rc)


# ---------------------------------------------------------------------------
# 2. WATERTIGHT 2-MANIFOLD PROPELLER MESH GENERATOR
# ---------------------------------------------------------------------------
def generate_propeller_mesh(cfg: dict) -> tuple[np.ndarray, np.ndarray]:
    """Generate a watertight, outward-oriented 2-manifold triangle mesh."""
    B = cfg["B"]
    R_out = cfg["D_mm"] * 0.5
    rim_t = cfg["rim_t_mm"]
    R_in = R_out - rim_t
    r_hub = R_HUB_MM
    z_bed = -5.000

    N_c = 64  # chordwise panels per side
    # Outer-rim arc chord <= 0.85 mm -> sagitta < 0.0009 mm << 0.012 mm G2/G3 tolerance
    N_gap = max(160, int(np.ceil((2.0 * np.pi * R_out / B) / 0.85)))
    M_sec = N_c + N_gap
    M_tot = B * M_sec
    N_r = 140  # spanwise stations (max dr <= 0.85 mm midspan)
    N_z_lo = 2
    N_z_up = 5

    s_lin = np.linspace(0.0, 1.0, N_r + 1)
    s_rad = 0.55 * s_lin + 0.45 * 0.5 * (1.0 - np.cos(np.pi * s_lin))
    r_grid = r_hub + (R_in - r_hub) * s_rad

    k_idx = np.arange(N_c + 1)
    u_chord = 0.5 * (1.0 - np.cos(np.pi * k_idx / N_c))  # u=0 (TE) .. u=1 (LE)

    def eval_blade_station(r_val: float):
        x = (r_val - r_hub) / (R_in - r_hub)
        c_base = (
            2 * (x - 0.5) * (x - 1) * cfg["c_root"]
            - 4 * x * (x - 1) * cfg["c_mid"]
            + 2 * x * (x - 0.5) * cfg["c_tip"]
        )
        fillet_w = cfg["fillet_span_mm"]
        d_root = max(0.0, 1.0 - (r_val - r_hub) / fillet_w)
        d_tip = max(0.0, 1.0 - (R_in - r_val) / fillet_w)
        c_val = c_base + cfg["fillet_chord_add_mm"] * (
            0.55 * (d_root**2.2) + 0.95 * (d_tip**2.2)
        )

        t_base = cfg["t_root"] * (1.0 - x) + cfg["t_tip"] * x
        t_val = max(
            cfg.get("t_min_mm", 1.05),
            t_base + cfg["fillet_thick_add_mm"] * (d_root**2.0 + 0.85 * (d_tip**2.0)),
        )

        P_val = cfg["D_mm"] * (cfg["pd_root"] * (1.0 - x) + cfg["pd_tip"] * x)
        beta_ideal = np.arctan2(P_val, 2.0 * np.pi * r_val)
        beta_max = np.radians(cfg.get("beta_max_deg", 46.0))
        beta = beta_max * np.tanh(beta_ideal / beta_max)

        # C^infinity smooth height envelope cap
        z_te = z_bed + 0.002
        dz_raw = c_val * np.sin(beta)
        dz_cap = cfg["max_le_z"] - z_te
        dz_span = (
            dz_cap * np.tanh(dz_raw / dz_cap)
            if cfg.get("soft_z_cap", False)
            else dz_cap * (dz_raw / ((dz_raw**6 + dz_cap**6) ** (1.0 / 6.0)))
        )
        c_val = dz_span / np.sin(beta)
        w_circ = c_val * np.cos(beta)

        sweep_th = cfg.get("sweep_rad", 0.0) * np.sin(np.pi * x)
        s_arc = u_chord * w_circ

        # Planar Layer-1 landing strip + pointwise printable overhang slope floor
        s_foot = min(cfg.get("s_foot_mm", 1.20), 0.22 * w_circ)
        min_slope = np.tan(np.radians(cfg.get("min_underside_deg", 24.5)))

        cam_shape = 4.0 * u_chord * (1.0 - u_chord) * (0.72 + 0.56 * u_chord)
        cam_shape /= cam_shape.max()
        f_max = cfg["camber"] * c_val * (1.0 - 0.45 * (d_root**2 + 0.6 * d_tip**2))

        th_shape = 1.65 * np.sqrt(np.maximum(1.0 - u_chord, 0.0)) * (u_chord**0.28)
        th_shape /= th_shape.max()

        cos_b = np.cos(beta)
        dz_cam = (f_max * cam_shape) / cos_b
        dz_half_t = 0.5 * (t_val * th_shape) / cos_b

        z_chord = z_te + u_chord * dz_span
        z_lo_aero = z_chord + dz_cam - dz_half_t
        z_up_aero = z_chord + dz_cam + dz_half_t

        z_lo = np.empty_like(u_chord)
        z_lo[0] = z_te
        for k in range(1, len(u_chord)):
            ds = s_arc[k] - s_arc[k - 1]
            if s_arc[k] <= s_foot:
                z_lo[k] = z_te
            else:
                ds_climb = ds if s_arc[k - 1] >= s_foot else (s_arc[k] - s_foot)
                dz_floor = min_slope * ds_climb
                dz_aero_step = z_lo_aero[k] - z_lo_aero[k - 1]
                step = 0.5 * (
                    dz_aero_step + dz_floor + np.hypot(dz_aero_step - dz_floor, 0.015)
                )
                z_lo[k] = z_lo[k - 1] + step

        foot_ramp = np.minimum(s_arc / max(s_foot * 0.18, 0.15), 1.0)
        min_vert_thick = (t_val * th_shape) / cos_b
        min_vert_thick = np.maximum(
            min_vert_thick, 0.55 * foot_ramp * np.sqrt(np.maximum(1.0 - u_chord, 0.0))
        )
        z_up = np.maximum(z_up_aero, z_lo + min_vert_thick)

        z_lo[0] = z_up[0] = z_te
        z_le_tip = (
            0.65 * z_lo[-2] + 0.35 * z_up[-2] + min_slope * (s_arc[-1] - s_arc[-2])
        )
        z_lo[-1] = z_up[-1] = z_le_tip

        th_rel = sweep_th + (s_arc / r_val)
        return th_rel, z_lo, z_up

    blade_th = np.zeros((N_r + 1, N_c + 1))
    blade_zlo = np.zeros((N_r + 1, N_c + 1))
    blade_zup = np.zeros((N_r + 1, N_c + 1))
    for i, rv in enumerate(r_grid):
        blade_th[i], blade_zlo[i], blade_zup[i] = eval_blade_station(rv)

    sector_ang = 2.0 * np.pi / B
    max_occ = (blade_th[:, -1] - blade_th[:, 0]).max() / sector_ang
    assert max_occ < 0.82, f"Blade angular occupancy too wide: {max_occ:.2f}"

    z_hub_wall_top = max(float(blade_zup[0].max()) + 0.35, cfg["z_hub_wall_top"])
    z_hub_dome_top = cfg["z_hub_dome_top"]
    z_rim_in_top = max(float(blade_zup[-1].max()) + 0.25, cfg["z_rim_in_top"])

    def build_cyl_theta_grid(th_blade_1d: np.ndarray) -> np.ndarray:
        thetas = np.zeros(M_tot)
        th_te0 = th_blade_1d[0]
        th_le0 = th_blade_1d[-1]
        th_next_te = th_te0 + sector_ang
        gap_u = np.linspace(0.0, 1.0, N_gap + 1)[1:-1]
        for b in range(B):
            base = b * M_sec
            off = b * sector_ang
            thetas[base : base + N_c + 1] = off + th_blade_1d
            thetas[base + N_c + 1 : base + M_sec] = (
                off + th_le0 + gap_u * (th_next_te - th_le0)
            )
        return thetas

    theta_hub = build_cyl_theta_grid(blade_th[0])
    theta_rim = build_cyl_theta_grid(blade_th[-1])

    verts: list[list[float]] = []
    tris: list[list[int]] = []

    def add_verts(arr: np.ndarray) -> int:
        start = len(verts)
        verts.extend(arr.tolist())
        return start

    def add_quad(a: int, b: int, c: int, d: int) -> None:
        # Iso-Z diagonal selection eliminates staircase ripple on horizontal Z-slices
        if abs(verts[a][2] - verts[c][2]) <= abs(verts[b][2] - verts[d][2]):
            tris.append([a, b, c])
            tris.append([a, c, d])
        else:
            tris.append([a, b, d])
            tris.append([b, c, d])

    def build_slotted_cylinder(
        radius: float,
        thetas: np.ndarray,
        b_zlo: np.ndarray,
        b_zup: np.ndarray,
        z_bot: float,
        z_top: float,
        outward_sign: int,
    ):
        col_lo_ids = [None] * M_tot
        col_up_ids = [None] * M_tot
        z_te = b_zlo[0]
        z_le = b_zlo[-1]
        for b in range(B):
            base = b * M_sec
            for sub in range(M_sec):
                m = base + sub
                th = thetas[m]
                ct, st = np.cos(th), np.sin(th)
                if 1 <= sub <= N_c - 1:
                    zl = b_zlo[sub]
                    zu = b_zup[sub]
                    zs_lo = np.linspace(z_bot, zl, N_z_lo + 1)
                    zs_up = np.linspace(zu, z_top, N_z_up + 1)
                    pts_lo = np.column_stack(
                        [
                            np.full_like(zs_lo, radius * ct),
                            np.full_like(zs_lo, radius * st),
                            zs_lo,
                        ]
                    )
                    pts_up = np.column_stack(
                        [
                            np.full_like(zs_up, radius * ct),
                            np.full_like(zs_up, radius * st),
                            zs_up,
                        ]
                    )
                    id0_lo = add_verts(pts_lo)
                    id0_up = add_verts(pts_up)
                    col_lo_ids[m] = np.arange(id0_lo, id0_lo + N_z_lo + 1)
                    col_up_ids[m] = np.arange(id0_up, id0_up + N_z_up + 1)
                else:
                    if sub == 0:
                        z_sp = z_te
                    elif sub == N_c:
                        z_sp = z_le
                    else:
                        frac = (sub - N_c) / float(N_gap)
                        z_sp = z_le + frac * (z_te - z_le)
                    zs_lo = np.linspace(z_bot, z_sp, N_z_lo + 1)
                    zs_up = np.linspace(z_sp, z_top, N_z_up + 1)[1:]
                    pts_all = np.concatenate([zs_lo, zs_up])
                    pts_xyz = np.column_stack(
                        [
                            np.full_like(pts_all, radius * ct),
                            np.full_like(pts_all, radius * st),
                            pts_all,
                        ]
                    )
                    id0 = add_verts(pts_xyz)
                    col_lo_ids[m] = np.arange(id0, id0 + N_z_lo + 1)
                    col_up_ids[m] = np.arange(id0 + N_z_lo, id0 + N_z_lo + N_z_up + 1)

        for m in range(M_tot):
            m_next = (m + 1) % M_tot
            for j in range(N_z_lo):
                v00, v10 = int(col_lo_ids[m][j]), int(col_lo_ids[m_next][j])
                v11, v01 = int(col_lo_ids[m_next][j + 1]), int(col_lo_ids[m][j + 1])
                if outward_sign > 0:
                    add_quad(v00, v10, v11, v01)
                else:
                    add_quad(v00, v01, v11, v10)
            for j in range(N_z_up):
                v00, v10 = int(col_up_ids[m][j]), int(col_up_ids[m_next][j])
                v11, v01 = int(col_up_ids[m_next][j + 1]), int(col_up_ids[m][j + 1])
                if outward_sign > 0:
                    add_quad(v00, v10, v11, v01)
                else:
                    add_quad(v00, v01, v11, v10)

        bot_ring = np.array([col_lo_ids[m][0] for m in range(M_tot)], dtype=int)
        top_ring = np.array([col_up_ids[m][-1] for m in range(M_tot)], dtype=int)
        blade_loops = []
        for b in range(B):
            base = b * M_sec
            lo_ids = np.array(
                [col_lo_ids[base + k][-1] for k in range(N_c + 1)], dtype=int
            )
            up_ids = np.array(
                [col_up_ids[base + k][0] for k in range(N_c + 1)], dtype=int
            )
            assert lo_ids[0] == up_ids[0] and lo_ids[-1] == up_ids[-1]
            blade_loops.append((lo_ids, up_ids))
        return bot_ring, top_ring, blade_loops

    hub_bot_ring, hub_top_ring, hub_blade_loops = build_slotted_cylinder(
        r_hub, theta_hub, blade_zlo[0], blade_zup[0], z_bed, z_hub_wall_top, +1
    )
    rim_bot_ring, rim_top_ring, rim_blade_loops = build_slotted_cylinder(
        R_in, theta_rim, blade_zlo[-1], blade_zup[-1], z_bed, z_rim_in_top, -1
    )

    # Blades welded directly onto hub_blade_loops and rim_blade_loops
    for b in range(B):
        off_ang = b * sector_ang
        station_loops = [None] * (N_r + 1)
        station_loops[0] = hub_blade_loops[b]
        station_loops[N_r] = rim_blade_loops[b]
        for i in range(1, N_r):
            rv = r_grid[i]
            ths = off_ang + blade_th[i]
            zlo = blade_zlo[i]
            zup = blade_zup[i]
            p_te = np.array([[rv * np.cos(ths[0]), rv * np.sin(ths[0]), zlo[0]]])
            p_lo = np.column_stack(
                [rv * np.cos(ths[1:-1]), rv * np.sin(ths[1:-1]), zlo[1:-1]]
            )
            p_up = np.column_stack(
                [rv * np.cos(ths[1:-1]), rv * np.sin(ths[1:-1]), zup[1:-1]]
            )
            p_le = np.array([[rv * np.cos(ths[-1]), rv * np.sin(ths[-1]), zlo[-1]]])

            id_te = add_verts(p_te)
            id_lo = add_verts(p_lo)
            id_up = add_verts(p_up)
            id_le = add_verts(p_le)

            lo_arr = np.concatenate([[id_te], np.arange(id_lo, id_lo + N_c - 1), [id_le]])
            up_arr = np.concatenate([[id_te], np.arange(id_up, id_up + N_c - 1), [id_le]])
            station_loops[i] = (lo_arr, up_arr)

        for i in range(N_r):
            lo0, up0 = station_loops[i]
            lo1, up1 = station_loops[i + 1]
            for k in range(N_c):
                add_quad(int(up0[k]), int(up1[k]), int(up1[k + 1]), int(up0[k + 1]))
                add_quad(int(lo0[k]), int(lo0[k + 1]), int(lo1[k + 1]), int(lo1[k]))

    # Close hub: bottom annulus, inner square socket, blind roof, and top dome
    z_sock_levels = [-5.000, -4.703, -3.050, -1.400, -0.200, 1.000, 2.000, 3.000]
    sock_rings = []
    for zv in z_sock_levels:
        rs = socket_r_at_z(theta_hub, zv)
        pts = np.column_stack(
            [rs * np.cos(theta_hub), rs * np.sin(theta_hub), np.full_like(theta_hub, zv)]
        )
        id0 = add_verts(pts)
        sock_rings.append(np.arange(id0, id0 + M_tot))

    for m in range(M_tot):
        mn = (m + 1) % M_tot
        add_quad(
            int(sock_rings[0][m]),
            int(sock_rings[0][mn]),
            int(hub_bot_ring[mn]),
            int(hub_bot_ring[m]),
        )

    for lev in range(len(z_sock_levels) - 1):
        r0, r1 = sock_rings[lev], sock_rings[lev + 1]
        for m in range(M_tot):
            mn = (m + 1) % M_tot
            add_quad(int(r0[mn]), int(r0[m]), int(r1[m]), int(r1[mn]))

    id_sock_roof_ctr = add_verts(np.array([[0.0, 0.0, 3.000]]))
    top_sock = sock_rings[-1]
    for m in range(M_tot):
        mn = (m + 1) % M_tot
        tris.append([id_sock_roof_ctr, int(top_sock[mn]), int(top_sock[m])])

    n_dome = 6
    prev_ring = hub_top_ring
    for d in range(1, n_dome):
        frac = d / float(n_dome)
        rd = r_hub * (1.0 - frac)
        zd = z_hub_wall_top + (z_hub_dome_top - z_hub_wall_top) * np.sqrt(
            1.0 - (1.0 - frac) ** 2
        )
        pts = np.column_stack(
            [rd * np.cos(theta_hub), rd * np.sin(theta_hub), np.full_like(theta_hub, zd)]
        )
        id0 = add_verts(pts)
        cur_ring = np.arange(id0, id0 + M_tot)
        for m in range(M_tot):
            mn = (m + 1) % M_tot
            add_quad(
                int(prev_ring[m]),
                int(prev_ring[mn]),
                int(cur_ring[mn]),
                int(cur_ring[m]),
            )
        prev_ring = cur_ring
    id_dome_ctr = add_verts(np.array([[0.0, 0.0, z_hub_dome_top]]))
    for m in range(M_tot):
        mn = (m + 1) % M_tot
        tris.append([id_dome_ctr, int(prev_ring[m]), int(prev_ring[mn])])

    # Close outer flywheel / bumper shroud ring
    prof_rz = cfg["rim_profile_fn"](R_in, R_out, z_bed, z_rim_in_top)
    prof_rings = [rim_top_ring]
    for rp, zp in prof_rz[1:-1]:
        pts = np.column_stack(
            [rp * np.cos(theta_rim), rp * np.sin(theta_rim), np.full_like(theta_rim, zp)]
        )
        id0 = add_verts(pts)
        prof_rings.append(np.arange(id0, id0 + M_tot))
    prof_rings.append(rim_bot_ring)

    for p in range(len(prof_rings) - 1):
        rA, rB = prof_rings[p], prof_rings[p + 1]
        for m in range(M_tot):
            mn = (m + 1) % M_tot
            add_quad(int(rA[mn]), int(rA[m]), int(rB[m]), int(rB[mn]))

    return np.array(verts, dtype=np.float64), np.array(tris, dtype=np.int32)


# ---------------------------------------------------------------------------
# 3. RIM CROSS-SECTION PROFILES
# ---------------------------------------------------------------------------
def bellmouth_rim_profile(R_in, R_out, z_bed, z_in_top, z_lip_peak_offset=0.55):
    pts = []
    rmid = 0.5 * (R_in + R_out)
    hr = 0.5 * (R_out - R_in)
    for a in np.linspace(np.pi, 0.0, 11):
        pts.append((rmid + hr * np.cos(a), z_in_top + z_lip_peak_offset * np.sin(a)))
    z_bev = z_bed + 0.25
    for zp in np.linspace(z_in_top - 0.3, z_bev, 5):
        pts.append((R_out, zp))
    pts.append((R_out - 0.20, z_bed))
    pts.append((rmid, z_bed))
    pts.append((R_in, z_bed))
    return pts


def indoor_bumper_torus_profile(R_in, R_out, z_bed, z_in_top, z_lip_peak=2.40):
    pts = []
    rmid = 0.5 * (R_in + R_out)
    hr = 0.5 * (R_out - R_in)
    arch_h = z_lip_peak - z_in_top
    for a in np.linspace(np.pi, 0.0, 13):
        pts.append((rmid + hr * np.cos(a), z_in_top + arch_h * np.sin(a)))
    rc_bot = 0.65
    for zp in np.linspace(z_in_top - 0.4, z_bed + rc_bot, 5)[:-1]:
        pts.append((R_out, zp))
    for a in np.linspace(0.0, -0.5 * np.pi, 6):
        pts.append(
            ((R_out - rc_bot) + rc_bot * np.cos(a), (z_bed + rc_bot) + rc_bot * np.sin(a))
        )
    pts.append((rmid, z_bed))
    pts.append((R_in, z_bed))
    return pts


# ---------------------------------------------------------------------------
# 4. STRICT MANIFOLD & GEOMETRIC VERIFIER + STL WRITER
# ---------------------------------------------------------------------------
def verify_mesh(name: str, verts: np.ndarray, tris: np.ndarray, B: int):
    half_edges = []
    for a, b, c in tris:
        half_edges.append((int(a), int(b)))
        half_edges.append((int(b), int(c)))
        half_edges.append((int(c), int(a)))
    he_counts = Counter(half_edges)
    max_dup_he = max(he_counts.values())
    missing_twins = sum(1 for (u, v) in he_counts if (v, u) not in he_counts)

    V, F = len(verts), len(tris)
    E = len(he_counts) // 2
    chi = V - E + F
    expected_chi = 2 - 2 * B

    v0, v1, v2 = verts[tris[:, 0]], verts[tris[:, 1]], verts[tris[:, 2]]
    areas = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)
    vols = np.einsum("ij,ij->i", v0, np.cross(v1, v2)) / 6.0
    total_vol = float(np.sum(vols))
    com = np.sum(((v0 + v1 + v2) / 4.0) * vols[:, None], axis=0) / total_vol

    def tet_sq(c0, c1, c2):
        return float(
            np.sum(vols / 10.0 * (c0**2 + c1**2 + c2**2 + c0 * c1 + c1 * c2 + c2 * c0))
        )

    Izz_rho = tet_sq(
        v0[:, 0] - com[0], v1[:, 0] - com[0], v2[:, 0] - com[0]
    ) + tet_sq(v0[:, 1] - com[1], v1[:, 1] - com[1], v2[:, 1] - com[1])
    rg = float(np.sqrt(Izz_rho / total_vol))
    R_max = float(np.hypot(verts[:, 0], verts[:, 1]).max())

    print(f"[{name}]")
    print(
        f"  V={V}, E={E}, F={F} | chi={chi} (expected {expected_chi}) | "
        f"dup_he={max_dup_he - 1} | boundary={missing_twins}"
    )
    print(
        f"  Vol={total_vol / 1000:.2f} cm^3 | R_max={R_max:.2f} mm | "
        f"z=[{verts[:, 2].min():.3f}, {verts[:, 2].max():.3f}] mm | "
        f"r_g={rg:.2f} mm ({rg / R_max:.3f} R)"
    )

    assert max_dup_he == 1, f"{name}: duplicate half-edges!"
    assert missing_twins == 0, f"{name}: {missing_twins} boundary edges!"
    assert chi == expected_chi, f"{name}: Euler chi {chi} != {expected_chi}!"
    assert areas.min() > 1e-7, f"{name}: degenerate triangle!"
    assert total_vol > 0, f"{name}: negative volume!"
    return total_vol, Izz_rho, rg


def write_binary_stl(path: Path, verts: np.ndarray, tris: np.ndarray) -> None:
    v0, v1, v2 = verts[tris[:, 0]], verts[tris[:, 1]], verts[tris[:, 2]]
    nrm = np.cross(v1 - v0, v2 - v0)
    norms = np.linalg.norm(nrm, axis=1, keepdims=True)
    nrm = np.divide(nrm, np.maximum(norms, 1e-12))

    rec = np.zeros(
        len(tris),
        dtype=[
            ("n", "<f4", 3),
            ("v0", "<f4", 3),
            ("v1", "<f4", 3),
            ("v2", "<f4", 3),
            ("attr", "<u2"),
        ],
    )
    rec["n"] = nrm.astype(np.float32)
    rec["v0"] = v0.astype(np.float32)
    rec["v1"] = v1.astype(np.float32)
    rec["v2"] = v2.astype(np.float32)

    with open(path, "wb") as f:
        header = b"Generated by build_propellers.py (3d-design-skill)".ljust(80, b"\x00")
        f.write(header[:80])
        f.write(struct.pack("<I", len(tris)))
        f.write(rec.tobytes())


# ---------------------------------------------------------------------------
# 5. INSET HUB-CORE MODIFIER & BAMBU 3MF PACKAGER
# ---------------------------------------------------------------------------
def compute_inset_hub_radius(wall_loops: int) -> float:
    """Compute a modifier cylinder radius strictly inside the hub's outer wall stack.

    Classic 0.4 mm nozzle widths: outer wall = 0.42 mm, inner walls = 0.45 mm.
    Staying >= 0.15 mm inside the innermost outer-hub perimeter guarantees Bambu
    Studio never splits the outer hub wall or blade-root perimeters.
    """
    outer_stack = 0.42 + max(wall_loops - 1, 0) * 0.45
    return round(R_HUB_MM - outer_stack - 0.15, 3)


def make_cylinder_mesh(
    radius: float, z_min: float, z_max: float, n_seg: int = 48
) -> tuple[np.ndarray, np.ndarray]:
    th = np.linspace(0.0, 2.0 * np.pi, n_seg, endpoint=False)
    verts = [(0.0, 0.0, z_min), (0.0, 0.0, z_max)]
    for t in th:
        verts.append((radius * np.cos(t), radius * np.sin(t), z_min))
    for t in th:
        verts.append((radius * np.cos(t), radius * np.sin(t), z_max))
    tris = []
    for i in range(n_seg):
        j = (i + 1) % n_seg
        b_i, b_j = 2 + i, 2 + j
        t_i, t_j = 2 + n_seg + i, 2 + n_seg + j
        tris.append((0, b_j, b_i))
        tris.append((1, t_i, t_j))
        tris.append((b_i, b_j, t_j))
        tris.append((b_i, t_j, t_i))
    return np.array(verts, dtype=np.float64), np.array(tris, dtype=np.int32)


def mesh_to_3mf_object_xml(
    obj_id: int, uuid_str: str, verts: np.ndarray, tris: np.ndarray
) -> bytes:
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<model unit="millimeter" xml:lang="en-US" '
        'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" '
        'xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" '
        'xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" '
        'requiredextensions="p">',
        ' <metadata name="BambuStudio:3mfVersion">1</metadata>',
        " <resources>",
        f'  <object id="{obj_id}" p:UUID="{uuid_str}" type="model">',
        "   <mesh>",
        "    <vertices>",
    ]
    for vx, vy, vz in verts:
        lines.append(f'     <vertex x="{vx:.6f}" y="{vy:.6f}" z="{vz:.6f}"/>')
    lines.append("    </vertices>")
    lines.append("    <triangles>")
    for a, b, c in tris:
        lines.append(f'     <triangle v1="{a}" v2="{b}" v3="{c}"/>')
    lines.append("    </triangles>")
    lines.append("   </mesh>")
    lines.append("  </object>")
    lines.append(" </resources>")
    lines.append("</model>")
    return "\n".join(lines).encode("utf-8")


def render_shaded_png(
    verts: np.ndarray,
    tris: np.ndarray,
    out_png: Path,
    size: int = 512,
    elev_deg: float = 38.0,
    azim_deg: float = -35.0,
    accent_rgb=(235, 125, 45),
    bg_rgb=(24, 26, 30),
) -> None:
    az, el = np.radians(azim_deg), np.radians(elev_deg)
    ca, sa = np.cos(az), np.sin(az)
    ce, se = np.cos(el), np.sin(el)
    x1 = verts[:, 0] * ca - verts[:, 1] * sa
    y1 = verts[:, 0] * sa + verts[:, 1] * ca
    z1 = verts[:, 2]
    sx = x1
    sy = y1 * se + z1 * ce
    depth = -y1 * ce + z1 * se

    v0, v1, v2 = verts[tris[:, 0]], verts[tris[:, 1]], verts[tris[:, 2]]
    nrm = np.cross(v1 - v0, v2 - v0)
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
    tri_d = (depth[tris[:, 0]] + depth[tris[:, 1]] + depth[tris[:, 2]]) / 3.0
    view_dir = np.array([-sa * ce, -ca * ce, se])
    vis_idx = np.where((nrm @ view_dir) > -0.05)[0]
    order = vis_idx[np.argsort(tri_d[vis_idx])]

    light1 = np.array([-0.35, -0.45, 0.82])
    light1 /= np.linalg.norm(light1)
    light2 = np.array([0.60, 0.30, 0.40])
    light2 /= np.linalg.norm(light2)

    max_span = max(float(np.ptp(sx)), float(np.ptp(sy)), 1.0)
    scale = (size * 0.84) / max_span
    cx_s = 0.5 * (sx.min() + sx.max())
    cy_s = 0.5 * (sy.min() + sy.max())
    px = (size * 0.5 + (sx - cx_s) * scale).astype(np.float32)
    py = (size * 0.5 - (sy - cy_s) * scale).astype(np.float32)

    img = Image.new("RGB", (size, size), bg_rgb)
    draw = ImageDraw.Draw(img)
    base = np.array(accent_rgb, dtype=float)
    d1 = np.clip(nrm[order] @ light1, 0.0, 1.0)
    d2 = np.clip(nrm[order] @ light2, 0.0, 1.0)
    shade = 0.22 + 0.65 * d1 + 0.22 * d2
    cols = np.clip(base[None, :] * shade[:, None], 0, 255).astype(np.uint8)

    for idx_i, ti in enumerate(order):
        a, b, c = tris[ti]
        col = (int(cols[idx_i, 0]), int(cols[idx_i, 1]), int(cols[idx_i, 2]))
        draw.polygon([(px[a], py[a]), (px[b], py[b]), (px[c], py[c])], fill=col)
    img.save(out_png)


def write_bambu_3mf(
    out_path: Path,
    verts: np.ndarray,
    tris: np.ndarray,
    mod_verts: np.ndarray,
    mod_tris: np.ndarray,
    cfg: dict,
    template_3mf: Path,
    thumb_dir: Path,
) -> tuple[Path, Path]:
    z_min = float(verts[:, 2].min())
    z_shift = -z_min

    obj1_xml = mesh_to_3mf_object_xml(
        1, "00010001-0000-0000-0000-000000000001", verts, tris
    )
    mod_xml = mesh_to_3mf_object_xml(
        3, "00010002-0000-0000-0000-000000000003", mod_verts, mod_tris
    )

    root_model_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">
 <metadata name="Application">BambuStudio-02.09.02.62</metadata>
 <metadata name="BambuStudio:3mfVersion">1</metadata>
 <metadata name="Designer">Ross Douglas</metadata>
 <metadata name="ProfileUserName">Ross Douglas</metadata>
 <metadata name="Copyright">Ross Douglas</metadata>
 <metadata name="Description">{cfg["title"]}</metadata>
 <metadata name="Title">{cfg["title"]}</metadata>
 <resources>
  <object id="2" p:UUID="00000001-61cb-4c03-9d28-80fed5dfa1dc" type="model">
   <components>
    <component p:path="/3D/Objects/object_1.model" objectid="1" p:UUID="00010000-0000-0000-0000-000000000000" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>
    <component p:path="/3D/Objects/object_2.model" objectid="3" p:UUID="00010002-0000-0000-0000-000000000000" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>
   </components>
  </object>
 </resources>
 <build p:UUID="2c7c17d8-22b5-4d84-8835-1976022ea369">
  <item objectid="2" p:UUID="00000003-b1ec-4553-aec9-835e5b724bb4" transform="1 0 0 0 1 0 0 0 1 128 128 {z_shift:.6f}" printable="1"/>
 </build>
</model>""".encode("utf-8")

    rels_3d_xml = """<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
 <Relationship Target="/3D/Objects/object_1.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
 <Relationship Target="/3D/Objects/object_2.model" Id="rel-2" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>""".encode("utf-8")

    # Strictly inset hub core: 100% zig-zag infill ONLY (no wall_loops override!)
    model_settings_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<config>
  <object id="2">
    <metadata key="name" value="{cfg["obj_name"]}"/>
    <metadata key="extruder" value="1"/>
    <part id="1" subtype="normal_part">
      <metadata key="name" value="{cfg["obj_name"]}"/>
      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>
      <metadata key="source_object_id" value="0"/>
      <metadata key="source_volume_id" value="0"/>
      <metadata key="source_offset_x" value="0"/>
      <metadata key="source_offset_y" value="0"/>
      <metadata key="source_offset_z" value="{z_shift:.6f}"/>
      <mesh_stat edges_fixed="0" degenerate_facets="0" facets_removed="0" facets_reversed="0" backwards_edges="0"/>
    </part>
    <part id="3" subtype="modifier_part">
      <metadata key="name" value="hub_core_100pct"/>
      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>
      <metadata key="sparse_infill_density" value="100%"/>
      <metadata key="sparse_infill_pattern" value="zig-zag"/>
      <mesh_stat edges_fixed="0" degenerate_facets="0" facets_removed="0" facets_reversed="0" backwards_edges="0"/>
    </part>
  </object>
  <plate>
    <metadata key="plater_id" value="1"/>
    <metadata key="plater_name" value=""/>
    <metadata key="locked" value="false"/>
    <metadata key="thumbnail_file" value="Metadata/plate_1.png"/>
    <metadata key="thumbnail_no_light_file" value="Metadata/plate_1_small.png"/>
    <metadata key="top_file" value="Metadata/top_1.png"/>
    <metadata key="pick_file" value="Metadata/pick_1.png"/>
    <model_instance>
      <metadata key="object_id" value="2"/>
      <metadata key="instance_id" value="0"/>
      <metadata key="identify_id" value="82"/>
    </model_instance>
  </plate>
  <assemble>
   <assemble_item object_id="2" instance_id="0" transform="1 0 0 0 1 0 0 0 1 128 128 {z_shift:.6f}" offset="0 0 0" />
  </assemble>
</config>""".encode("utf-8")

    thumb_dir.mkdir(parents=True, exist_ok=True)
    iso_p = thumb_dir / f"{cfg['obj_name']}_iso.png"
    top_p = thumb_dir / f"{cfg['obj_name']}_top.png"
    sm_p = thumb_dir / f"{cfg['obj_name']}_sm.png"
    render_shaded_png(
        verts, tris, iso_p, size=512, elev_deg=38.0, azim_deg=-35.0, accent_rgb=cfg["accent_rgb"]
    )
    render_shaded_png(
        verts, tris, top_p, size=512, elev_deg=89.0, azim_deg=0.0, accent_rgb=cfg["accent_rgb"]
    )
    Image.open(iso_p).resize((128, 128)).save(sm_p)

    with zipfile.ZipFile(template_3mf, "r") as zt:
        proj_cfg = json.loads(zt.read("Metadata/project_settings.config").decode("utf-8"))
        for k, v in cfg["slicer"].items():
            proj_cfg[k] = v

        # Keep all 3 slots of different_settings_to_system intact
        diff_list = list(proj_cfg.get("different_settings_to_system", ["", "", ""]))
        while len(diff_list) < 3:
            diff_list.append("")
        existing_keys = set(k for k in diff_list[0].split(";") if k)
        existing_keys.update(cfg["slicer"].keys())
        diff_list[0] = ";".join(sorted(existing_keys)) + ";"
        proj_cfg["different_settings_to_system"] = diff_list
        proj_bytes = json.dumps(proj_cfg, indent=4).encode("utf-8")

        with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zo:
            for copy_name in [
                "[Content_Types].xml",
                "_rels/.rels",
                "Metadata/filament_sequence.json",
            ]:
                if copy_name in zt.namelist():
                    zo.writestr(copy_name, zt.read(copy_name))
            zo.writestr("3D/_rels/3dmodel.model.rels", rels_3d_xml)
            zo.writestr("3D/3dmodel.model", root_model_xml)
            zo.writestr("3D/Objects/object_1.model", obj1_xml)
            zo.writestr("3D/Objects/object_2.model", mod_xml)
            zo.writestr("Metadata/model_settings.config", model_settings_xml)
            zo.writestr("Metadata/project_settings.config", proj_bytes)
            iso_b = iso_p.read_bytes()
            top_b = top_p.read_bytes()
            sm_b = sm_p.read_bytes()
            zo.writestr("Metadata/plate_1.png", iso_b)
            zo.writestr("Metadata/plate_1_small.png", sm_b)
            zo.writestr("Metadata/top_1.png", top_b)
            zo.writestr("Auxiliaries/.thumbnails/thumbnail_middle.png", iso_b)
            zo.writestr("Auxiliaries/.thumbnails/thumbnail_3mf.png", iso_b)
            zo.writestr("Auxiliaries/.thumbnails/thumbnail_small.png", sm_b)

    return iso_p, top_p


# ---------------------------------------------------------------------------
# 6. THREE PURPOSE-BUILT PROPELLER PRESETS
# ---------------------------------------------------------------------------
DESIGNS = [
    {
        "slug": "peak-altitude",
        "filename": "prop_1_peak_altitude.3mf",
        "title": "Peak Altitude Rocket Rotor (190mm 2-Blade Bellmouth)",
        "obj_name": "prop_1_peak_altitude",
        "accent_rgb": (242, 98, 46),
        "B": 2,
        "D_mm": 190.0,
        "rim_t_mm": 2.50,
        "c_root": 9.8,
        "c_mid": 13.6,
        "c_tip": 9.2,
        "t_root": 1.75,
        "t_tip": 1.05,
        "t_min_mm": 1.02,
        "s_foot_mm": 1.10,
        "min_underside_deg": 22.0,
        "camber": 0.052,
        "pd_root": 1.25,
        "pd_tip": 1.42,
        "beta_max_deg": 48.0,
        "max_le_z": 3.65,
        "sweep_rad": 0.035,
        "fillet_span_mm": 5.0,
        "fillet_chord_add_mm": 2.8,
        "fillet_thick_add_mm": 0.85,
        "z_hub_wall_top": 4.35,
        "z_hub_dome_top": 5.00,
        "z_rim_in_top": -0.50,
        "rim_profile_fn": lambda rin, rout, zbed, ztop: bellmouth_rim_profile(
            rin, rout, zbed, ztop, z_lip_peak_offset=0.60
        ),
        "slicer": {
            "layer_height": "0.1",
            "initial_layer_print_height": "0.2",
            "wall_generator": "classic",
            "detect_thin_wall": "1",
            "wall_loops": "3",
            "bottom_surface_pattern": "concentric",
            "top_surface_pattern": "concentric",
            "internal_solid_infill_pattern": "concentric",
            "sparse_infill_density": "15%",
            "sparse_infill_pattern": "gyroid",
            "enable_arc_fitting": "1",
            "enable_support": "0",
        },
    },
    {
        "slug": "max-hangtime",
        "filename": "prop_2_max_hangtime.3mf",
        "title": "Max Hang-Time Autogyro Floater (218mm 3-Blade Low-Loading)",
        "obj_name": "prop_2_max_hangtime",
        "accent_rgb": (46, 184, 158),
        "B": 3,
        "D_mm": 218.0,
        "rim_t_mm": 1.68,
        "c_root": 9.6,
        "c_mid": 14.2,
        "c_tip": 8.5,
        "t_root": 1.50,
        "t_tip": 0.95,
        "t_min_mm": 0.92,
        "s_foot_mm": 1.05,
        "min_underside_deg": 21.5,
        "camber": 0.058,
        "pd_root": 1.08,
        "pd_tip": 0.95,
        "beta_max_deg": 46.0,
        "max_le_z": 3.45,
        "sweep_rad": 0.025,
        "fillet_span_mm": 4.5,
        "fillet_chord_add_mm": 1.8,
        "fillet_thick_add_mm": 0.65,
        "z_hub_wall_top": 4.30,
        "z_hub_dome_top": 4.95,
        "z_rim_in_top": -1.05,
        "rim_profile_fn": lambda rin, rout, zbed, ztop: bellmouth_rim_profile(
            rin, rout, zbed, ztop, z_lip_peak_offset=0.45
        ),
        "slicer": {
            "layer_height": "0.1",
            "initial_layer_print_height": "0.2",
            "wall_generator": "classic",
            "detect_thin_wall": "1",
            "wall_loops": "2",
            "bottom_surface_pattern": "concentric",
            "top_surface_pattern": "concentric",
            "internal_solid_infill_pattern": "concentric",
            "sparse_infill_density": "8%",
            "sparse_infill_pattern": "gyroid",
            "enable_arc_fitting": "1",
            "enable_support": "0",
        },
    },
    {
        "slug": "indoor-durable",
        "filename": "prop_3_indoor_durable.3mf",
        "title": "Indoor Ceiling-Skater Bumper Shroud (138mm 4-Blade Recessed)",
        "obj_name": "prop_3_indoor_durable",
        "accent_rgb": (94, 129, 244),
        "B": 4,
        "D_mm": 138.0,
        "rim_t_mm": 2.85,
        "c_root": 9.0,
        "c_mid": 12.8,
        "c_tip": 11.4,
        "t_root": 1.90,
        "t_tip": 1.45,
        "t_min_mm": 1.35,
        "s_foot_mm": 1.50,
        "min_underside_deg": 26.5,
        "camber": 0.048,
        "pd_root": 0.96,
        "pd_tip": 1.06,
        "beta_max_deg": 38.0,
        "max_le_z": 1.25,
        "soft_z_cap": True,
        "sweep_rad": 0.048,
        "fillet_span_mm": 5.5,
        "fillet_chord_add_mm": 3.4,
        "fillet_thick_add_mm": 1.05,
        "z_hub_wall_top": 3.00,
        "z_hub_dome_top": 3.90,
        "z_rim_in_top": 1.40,
        "rim_profile_fn": lambda rin, rout, zbed, ztop: indoor_bumper_torus_profile(
            rin, rout, zbed, ztop, z_lip_peak=2.65
        ),
        "slicer": {
            "layer_height": "0.12",
            "initial_layer_print_height": "0.2",
            "wall_generator": "classic",
            "detect_thin_wall": "1",
            "wall_loops": "4",
            "bottom_surface_pattern": "concentric",
            "top_surface_pattern": "concentric",
            "internal_solid_infill_pattern": "concentric",
            "sparse_infill_density": "25%",
            "sparse_infill_pattern": "gyroid",
            "enable_arc_fitting": "1",
            "enable_support": "0",
        },
    },
]


def main() -> None:
    parser = argparse.ArgumentParser(description="Build watertight launcher propellers.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "out",
        help="Output directory for STL/3MF files (default: ./out)",
    )
    parser.add_argument(
        "--variant",
        choices=["all", "peak-altitude", "max-hangtime", "indoor-durable"],
        default="all",
        help="Which propeller variant(s) to generate",
    )
    parser.add_argument(
        "--template-3mf",
        type=Path,
        default=None,
        help="Optional Bambu Studio template .3mf for packaging ready-to-slice .3mf files",
    )
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    stl_dir = out_dir / "stl"
    thumb_dir = out_dir / "thumbs"
    stl_dir.mkdir(parents=True, exist_ok=True)

    selected = (
        DESIGNS if args.variant == "all" else [d for d in DESIGNS if d["slug"] == args.variant]
    )

    for d in selected:
        verts, tris = generate_propeller_mesh(d)
        verify_mesh(d["obj_name"], verts, tris, d["B"])

        # Shift STL so Z_min = 0.000 mm for direct slicer import
        z_min = float(verts[:, 2].min())
        z_max = float(verts[:, 2].max())
        verts_stl = verts.copy()
        verts_stl[:, 2] -= z_min
        stl_path = stl_dir / f"{d['obj_name']}.stl"
        write_binary_stl(stl_path, verts_stl, tris)

        # Strictly inset hub-core modifier (both in R and in Z)
        wall_loops = int(d["slicer"]["wall_loops"])
        r_mod = compute_inset_hub_radius(wall_loops)
        mod_verts, mod_tris = make_cylinder_mesh(
            radius=r_mod, z_min=z_min + 0.80, z_max=z_max - 0.80, n_seg=48
        )
        mod_verts_stl = mod_verts.copy()
        mod_verts_stl[:, 2] -= z_min
        mod_stl_path = stl_dir / f"{d['obj_name']}_hub_core_mod.stl"
        write_binary_stl(mod_stl_path, mod_verts_stl, mod_tris)
        print(
            f"  -> STL: {stl_path} | Inset hub-core modifier: r={r_mod:.2f} mm "
            f"(wall_loops={wall_loops}, inset inside r_hub={R_HUB_MM:.2f} mm)"
        )

        if args.template_3mf is not None:
            out_3mf = out_dir / d["filename"]
            write_bambu_3mf(
                out_3mf, verts, tris, mod_verts, mod_tris, d, args.template_3mf, thumb_dir
            )
            print(f"  -> 3MF: {out_3mf} ({out_3mf.stat().st_size / 1024:.0f} KB)")
        print()


if __name__ == "__main__":
    main()
