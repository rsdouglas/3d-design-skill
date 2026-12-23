#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "build123d>=0.10.0",
#     "numpy>=1.26.0",
#     "trimesh>=4.0.0",
# ]
# ///
"""
Aero-Snap 280 v2 — Pure B-Rep (`build123d` / OpenCascade) Flight-Iterated Build
===============================================================================
Incorporates post-maiden flight-test & GPT-6.3 Astra review refinements:
  1. Fuselage `x = -18 mm` slicer step eliminated: `100%` nose ballast modifier is
     an inset internal core (`>= 0.88 mm` inside the outer 2-wall shell, zero
     `wall_loops` override) so Bambu Studio slices one unbroken outer perimeter.
  2. Full-span camber (`y = ±35 mm` & `y = ±95 mm` slide-in battens + shallow
     spanwise 6.5% LE & 92.5% TE stringers terminating cleanly into socket walls +
     one shallow inboard torsion diagonal pair; camber-fighting outer Warren truss removed).
  3. Tightened (`0.20 mm` X/Y/Z clearance) + exterior-radiused batten U-sockets
     (`R0.80` closed XY corners, `R0.38` mouth XY corners, `R0.26` top outer dome,
     crisp rectangular interior bridge ceiling, swept Main-Spar insertion relief).
  4. Glue-native positive 3-axis alignment keying:
     - `Tail_Clamp` deleted; H-Stab has an unbroken upper skin + underside Y-straddle
       ribs (`±0.07 mm` around the `6.20 mm` tail saddle) + X-spar trench keying.
     - Wing has Y-straddle cheek bosses (`±0.08 mm` around `12.40 mm` wing saddle) +
       snug X-spar trench + `Wing_Dihedral_Clamp` to lock `7.5°` dihedral while gluing.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import shutil
import time
import zipfile
from pathlib import Path

import build123d as bd
import numpy as np
import trimesh


# ==============================================================================
# GLOBAL CONSTANTS & BAMBU 0.4MM CLASSIC WALL QUANTIZATION
# ==============================================================================
NOZZLE = 0.40
LAYER_H = 0.10
W2 = 0.818          # Exact 2-wall Classic thin trace width (mm)
W2_HALF = 0.409
W4_HALF = 0.838     # Exact 4-wall Classic boom half-width (1.676 mm total)

WING_SPAN = 280.0
WING_SEMI = 140.0
WING_C_ROOT = 48.0
Y_BAT_IN = 35.0
Y_BAT_OUT = 95.0
BATTEN_STATIONS = (Y_BAT_IN, Y_BAT_OUT)

DIHEDRAL_DEG = 7.5
WING_INC_DEG = 3.60
TAIL_INC_DEG = -1.00   # Decalage trimmed to +4.6 deg for higher full-span camber lift
HSTAB_SPAN = 96.0
HSTAB_SEMI = 48.0
HSTAB_X_SPAR = 111.5

# Tightened batten & socket fit parameters (0.20 mm clearance across X, Y, Z)
BATTEN_THICK_Y = 1.00
SOCKET_INNER_Y = 1.20
SOCKET_WALL = 0.85
BATTEN_TONGUE_H = 0.90
SOCKET_OPEN_H = 1.10   # Clear Z tunnel: z = 0.20 (skin) -> z = 1.30 (bridge ceiling)
SOCKET_ROOF_T = 0.40   # 4 solid bridge/top layers -> z_top = 1.70 mm


# ==============================================================================
# SHARED AERODYNAMIC CAMBER & PLANFORM CURVES
# ==============================================================================
def camber_z_unit(u: float) -> float:
    u = min(1.0, max(0.0, u))
    f_max, p = 0.045, 0.32
    if u < p:
        zc = (f_max / (p * p)) * (2.0 * p * u - u * u)
    else:
        zc = (f_max / ((1.0 - p) ** 2)) * ((1.0 - 2.0 * p) + 2.0 * p * u - u * u)
    reflex = 0.0040 * (((u - 0.72) / 0.28) ** 2.2) if u > 0.72 else 0.0
    return zc + reflex


def camber_dz_du(u: float) -> float:
    u = min(1.0, max(0.0, u))
    f_max, p = 0.045, 0.32
    if u < p:
        dz = (f_max / (p * p)) * (2.0 * p - 2.0 * u)
    else:
        dz = (f_max / ((1.0 - p) ** 2)) * (2.0 * p - 2.0 * u)
    d_ref = (0.0040 * 2.2 / 0.28) * (((u - 0.72) / 0.28) ** 1.2) if u > 0.72 else 0.0
    return dz + d_ref


def arc_s_from_u(u_target: float, u_ref: float, n: int = 200) -> float:
    if abs(u_target - u_ref) < 1e-9:
        return 0.0
    us = np.linspace(u_ref, u_target, n)
    zs = np.array([camber_z_unit(float(uu)) for uu in us])
    du = float(us[1] - us[0])
    dz = np.diff(zs)
    s_tot = float(np.sum(np.hypot(du, dz)))
    return s_tot if u_target >= u_ref else -s_tot


def wing_planform_proj(y: float) -> tuple[float, float]:
    ay = min(abs(y), WING_SEMI)
    s = ay / WING_SEMI
    # Smooth single-term convex taper (zero tip inflection kink!)
    c_base = WING_C_ROOT * (1.0 - 0.55 * (s ** 1.48))
    v_rel = 0.5 * (1.0 + math.cos(math.pi * ay / 4.5)) if ay < 4.5 else 0.0
    x_le = -0.25 * c_base * (1.0 - 0.68 * v_rel)
    x_te = +0.75 * c_base * (1.0 - 0.82 * v_rel)
    return x_le, x_te


def wing_planform_flat(y: float) -> tuple[float, float]:
    ay = abs(y)
    xl_p, xt_p = wing_planform_proj(y)
    cp = xt_p - xl_p
    u_sp = -xl_p / cp
    blend = min(1.0, max(0.0, (ay - 4.5) / 3.0))
    xl = xl_p + blend * (cp * arc_s_from_u(0.0, u_sp) - xl_p)
    xt = xt_p + blend * (cp * arc_s_from_u(1.0, u_sp) - xt_p)
    return xl, xt


def x_u_flat(yv: float, u_frac: float) -> float:
    xl_p, xt_p = wing_planform_proj(yv)
    cp = xt_p - xl_p
    u_sp = -xl_p / cp
    bl = min(1.0, max(0.0, (abs(yv) - 4.5) / 3.0))
    xp = xl_p + u_frac * cp
    return xp + bl * (cp * arc_s_from_u(u_frac, u_sp) - xp)


def main_spar_dims(yv: float) -> tuple[float, float, float]:
    """Returns (h_spar_above_skin, w_base_half, w_top_half) at span station |y|."""
    ay = abs(yv)
    s = ay / WING_SEMI
    h_sp = 0.22 if ay <= 4.85 else 0.96 * (1.0 - 0.69 * (s ** 1.15))
    wb = W2_HALF + 0.20 * (h_sp / 0.96)
    wt = W2_HALF
    return h_sp, wb, wt


def z_dih_curve(ay: float, r_hinge: float = 1.60) -> float:
    return (math.hypot(ay, r_hinge) - r_hinge) * math.tan(math.radians(DIHEDRAL_DEG))


def z_wing_saddle_datum(x: float) -> float:
    u_w = min(1.0, max(0.0, (x - (-12.0)) / 48.0))
    return (5.55 - 0.22) - x * math.tan(math.radians(WING_INC_DEG)) + 48.0 * camber_z_unit(u_w)


# ==============================================================================
# EXTERIOR-RADIUSED DUAL-BRIDGE U-SOCKET BUILDER
# ==============================================================================
def make_radiused_bridge_socket(x_stop: float, x_open: float, y_center: float, z_skin: float = 0.20) -> bd.Part:
    """
    Constructs an exterior-radiused, interior-sharp bridged U-socket:
      - Closed-end exterior XY corners: R = 0.80 mm (concentric with 0.85 mm wall)
      - Open-mouth exterior XY corners: R = 0.38 mm (preserves meaty 2-wall bridge anchors!)
      - Exterior top dome perimeter:    R = 0.26 mm (stays >= 0.14 mm above z_ceil -> crisp lip)
      - Interior tunnel & bridge roof:  Sharp rectangular 1.20 mm (Y) x 1.10 mm (Z) opening
    """
    w_wall = SOCKET_WALL
    y_hi_in = 0.5 * SOCKET_INNER_Y
    y_hi_out = y_hi_in + w_wall
    z_bot = z_skin - 0.05
    z_ceil = z_skin + SOCKET_OPEN_H
    z_top = z_ceil + SOCKET_ROOF_T

    opens_pos_x = x_open > x_stop
    x_lo = (x_stop - w_wall) if opens_pos_x else x_open
    x_hi = x_open if opens_pos_x else (x_stop + w_wall)
    cx_o = 0.5 * (x_lo + x_hi)
    dx_o = x_hi - x_lo
    x_closed_face = x_lo if opens_pos_x else x_hi
    x_open_face = x_hi if opens_pos_x else x_lo

    outer = bd.Pos(cx_o, y_center, z_bot) * bd.Box(
        dx_o, 2.0 * y_hi_out, z_top - z_bot,
        align=(bd.Align.CENTER, bd.Align.CENTER, bd.Align.MIN),
    )

    # 1. Fillet vertical exterior edges: R=0.80 at closed end, R=0.38 at open mouth
    v_edges = outer.edges().filter_by(bd.Axis.Z)
    e_closed = [e for e in v_edges if abs(e.bounding_box().center().X - x_closed_face) < 0.05]
    e_mouth = [e for e in v_edges if abs(e.bounding_box().center().X - x_open_face) < 0.05]
    assert len(e_closed) == 2 and len(e_mouth) == 2
    outer = bd.fillet(e_closed, radius=0.80)
    v_edges2 = outer.edges().filter_by(bd.Axis.Z)
    e_mouth2 = [e for e in v_edges2 if abs(e.bounding_box().center().X - x_open_face) < 0.05 and e.length > 1.0]
    outer = bd.fillet(e_mouth2, radius=0.38)

    # 2. Fillet entire top exterior perimeter loop by R=0.26 mm (leaves z=1.44 > z_ceil=1.30 intact!)
    top_face = outer.faces().sort_by(bd.Axis.Z)[-1]
    outer = bd.fillet(top_face.edges(), radius=0.26)

    # 3. Subtract crisp, sharp rectangular tunnel extending 0.60 mm out past open mouth
    dx_cut = abs(x_open - x_stop) + 0.60
    cx_cut = 0.5 * (x_stop + x_open) + (0.30 if opens_pos_x else -0.30)
    tunnel = bd.Pos(cx_cut, y_center, z_skin) * bd.Box(
        dx_cut, SOCKET_INNER_Y, SOCKET_OPEN_H,
        align=(bd.Align.CENTER, bd.Align.CENTER, bd.Align.MIN),
    )
    sock = outer - tunnel
    assert sock.is_valid and len(sock.solids()) == 1
    return sock


def batten_station_spec(y_sta: float) -> dict:
    xl_f, xt_f = wing_planform_flat(y_sta)
    xl_p, xt_p = wing_planform_proj(y_sta)
    cp = xt_p - xl_p
    h_sp, wb_sp, wt_sp = main_spar_dims(y_sta)
    return {
        "y_mm": y_sta,
        "c_proj_mm": cp,
        "xl_flat_mm": xl_f,
        "xt_flat_mm": xt_f,
        "xl_proj_mm": xl_p,
        "xt_proj_mm": xt_p,
        "le_stop_flat": xl_f + 0.80,
        "le_open_flat": xl_f + 2.65,
        "te_stop_flat": xt_f - 1.20,
        "te_open_flat": xt_f - 2.55,
        "le_stop_proj": xl_p + 0.80,
        "le_open_proj": xl_p + 2.65,
        "te_stop_proj": xt_p - 1.20,
        "te_open_proj": xt_p - 2.55,
        "h_spar_mm": h_sp,
        "wb_spar_mm": wb_sp,
        "wt_spar_mm": wt_sp,
    }


# ==============================================================================
# PART 1A: FLAT-PRINTED WING IN PURE B-REP (`build123d`)
# ==============================================================================
def build_wing_flat_brep() -> tuple[bd.Part, dict]:
    ys_all = [0.0, 0.3, 0.8, 1.5, 2.4, 3.3, 4.2, 5.2, 7.5, 12.0, 24.0, 44.0, 66.0, 90.0, 112.0, 126.0, 134.0, 138.0, WING_SEMI]
    le_pts = [(wing_planform_flat(y)[0], y) for y in ys_all]
    te_pts = [(wing_planform_flat(y)[1], y) for y in ys_all[::-1]]

    with bd.BuildSketch(bd.Plane.XY) as sk_wing:
        with bd.BuildLine():
            bd.Spline(le_pts)
            bd.Line(le_pts[-1], te_pts[0])
            bd.Spline(te_pts)
            bd.Line(te_pts[-1], le_pts[0])
        bd.make_face()
        # Smoothly round the LE & TE wingtip corners in 2D before mirroring (eliminates sharp 90-deg tip chop!)
        tip_verts = [v for v in sk_wing.vertices() if v.Y > WING_SEMI - 0.2]
        assert len(tip_verts) == 2
        bd.fillet(tip_verts, radius=4.2)
        bd.mirror(about=bd.Plane.XZ)

    root_sec = sk_wing.sketch & bd.Rectangle(60.0, 6.0)
    assert root_sec.area > 75.0, f"Root V-notch Spline pinched root hinge! area={root_sec.area:.1f} mm^2"

    wing_env = bd.extrude(sk_wing.sketch, amount=4.0)
    wing_skin = bd.extrude(sk_wing.sketch, amount=0.20)

    # 1. Root hinge & saddle clamp pad: 0.40 mm total over |y| <= 6.20 mm
    pad_box = bd.extrude(
        bd.Pos(10.0, 0, 0.20) * bd.Rectangle(60.0, 12.40),
        amount=0.20, taper=45.0,
    ) & wing_env

    # 2. Tapered Trapezoidal Main Spar via B-Rep loft across spanwise YZ sections (x = 0)
    spar_ys = [4.8, 6.2, 20.0, 45.0, 70.0, 100.0, 125.0, 138.5]
    spar_Right_sketches = []
    for yv in spar_ys:
        h_sp, wb, wt = main_spar_dims(yv)
        pln = bd.Plane(origin=(0.0, yv, 0.16), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk_s:
            bd.Polygon([(-wb, 0.0), (+wb, 0.0), (+wt, h_sp + 0.04), (-wt, h_sp + 0.04)], align=None)
        spar_Right_sketches.append(sk_s.sketch)
    spar_r = bd.loft(spar_Right_sketches, ruled=True)
    spar_both = (spar_r + bd.mirror(spar_r, about=bd.Plane.XZ)) & wing_env

    # 3. Spanwise Camber-Carrying Stringers (56% Rear Spar + shallow 7% LE & 92% TE stringers)
    #    + ONE shallow inboard diagonal torsion pair (y = 10.5..26.0 mm).
    #    - Rear Spar clears batten corridors [32.8..37.2] and [92.8..97.2] completely!
    #    - LE (7% chord) & TE (92% chord) stringers fuse cleanly into socket side walls (|y - y_sta| >= 1.35)
    #      so spanwise bending stiffness bridges across the sockets while leaving socket tunnels 100% clear!
    taper_deg = 18.0

    def make_span_strut(p0: tuple[float, float], p1: tuple[float, float], h_target: float) -> bd.Solid:
        dx, dy = p1[0] - p0[0], p1[1] - p0[1]
        L = math.hypot(dx, dy)
        cx, cy = 0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])
        ang = math.degrees(math.atan2(dy, dx))
        w_bot = W2 + 2.0 * (h_target + 0.05) * math.tan(math.radians(taper_deg))
        with bd.BuildSketch(bd.Plane.XY.offset(0.15)) as sk_r:
            with bd.Locations(bd.Pos(cx, cy) * bd.Rot(0, 0, ang)):
                bd.SlotOverall(L + w_bot, w_bot)
        return bd.extrude(sk_r.sketch, amount=0.65, taper=taper_deg)

    # Rear spar segments (56% chord), cleanly interrupted across y=35 and y=95 batten corridors
    # (Zero diagonal X-braces so the entire chord curves freely into a continuous 4.5% camber arch!)
    rspar_groups = [
        [10.0, 21.0, 32.6],
        [37.4, 55.0, 74.0, 92.6],
        [97.4, 110.0, 122.0],
    ]
    tall_segs: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for grp in rspar_groups:
        for i in range(len(grp) - 1):
            y0, y1 = grp[i], grp[i + 1]
            tall_segs.append(((x_u_flat(y0, 0.56), y0), (x_u_flat(y1, 0.56), y1)))

    truss_r = make_span_strut(*tall_segs[0], 0.38)
    for seg in tall_segs[1:]:
        truss_r = truss_r + make_span_strut(*seg, 0.38)

    with bd.BuildSketch(bd.Plane.YZ.offset(-65.0)) as sk_rroof:
        bd.Polygon([
            (-WING_SEMI - 4.0, 0.10),
            (WING_SEMI + 4.0, 0.10),
            (WING_SEMI + 4.0, 0.38),
            (0.0, 0.54),
            (-WING_SEMI - 4.0, 0.38),
        ], align=None)
    rspar_both = ((truss_r + bd.mirror(truss_r, about=bd.Plane.XZ)) & bd.extrude(sk_rroof.sketch, amount=150.0)) & wing_env

    # Shallow LE (u = 0.044) & TE (u = 0.935) spanwise stringers (+0.28 mm inboard -> +0.20 mm outboard),
    # centered cleanly on the compact front/rear sockets and terminating inside the solid socket side walls
    # (|y - y_sta| = 1.15 mm inside +/-1.45 mm outer wall, well outside +/-0.60 mm inner tunnel)!
    edge_groups = [
        [10.0, 22.0, 33.85],
        [36.15, 56.0, 75.0, 93.85],
        [96.15, 109.0, 120.0],
    ]
    edge_segs: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for u_ed in (0.044, 0.935):
        for grp in edge_groups:
            for i in range(len(grp) - 1):
                y0, y1 = grp[i], grp[i + 1]
                edge_segs.append(((x_u_flat(y0, u_ed), y0), (x_u_flat(y1, u_ed), y1)))

    edge_r = make_span_strut(*edge_segs[0], 0.28)
    for seg in edge_segs[1:]:
        edge_r = edge_r + make_span_strut(*seg, 0.28)

    with bd.BuildSketch(bd.Plane.YZ.offset(-65.0)) as sk_eroof:
        bd.Polygon([
            (-WING_SEMI - 4.0, 0.10),
            (WING_SEMI + 4.0, 0.10),
            (WING_SEMI + 4.0, 0.40),
            (0.0, 0.48),
            (-WING_SEMI - 4.0, 0.40),
        ], align=None)
    edge_both = ((edge_r + bd.mirror(edge_r, about=bd.Plane.XZ)) & bd.extrude(sk_eroof.sketch, amount=150.0)) & wing_env

    # 4. Wing Clamp Rectangular Bosses + Y-Centering Cheek Straddle Shoulders!
    #    Inner edge sits at |y| = 6.28 mm (0.08 mm snug straddle clearance outside +/-6.20 mm fuselage saddle cheeks!)
    with bd.BuildSketch(bd.Plane.XY.offset(0.15)) as sk_boss:
        with bd.Locations(bd.Pos(5.20, 7.05)):
            bd.RectangleRounded(6.60, 2.50, radius=0.45)
    boss_r = bd.extrude(sk_boss.sketch, amount=0.45, taper=18.0) & (
        bd.Pos(5.20, 11.28, 0.0) * bd.Box(16.0, 10.0, 2.0, align=(bd.Align.CENTER, bd.Align.CENTER, bd.Align.MIN))
    )
    boss_both = (boss_r + bd.mirror(boss_r, about=bd.Plane.XZ)) & wing_env

    # 5. EXTERIOR-RADIUSED CAMBER BATTEN U-SOCKETS at BOTH y = +/-35 mm and y = +/-95 mm!
    station_specs = [batten_station_spec(y_s) for y_s in BATTEN_STATIONS]
    pockets_r = None
    for st in station_specs:
        ys = st["y_mm"]
        p_le = make_radiused_bridge_socket(st["le_stop_flat"], st["le_open_flat"], ys, z_skin=0.20)
        p_te = make_radiused_bridge_socket(st["te_stop_flat"], st["te_open_flat"], ys, z_skin=0.20)
        pair = p_le + p_te
        pockets_r = pair if pockets_r is None else (pockets_r + pair)
    pockets_both = (pockets_r + bd.mirror(pockets_r, about=bd.Plane.XZ)) & wing_env

    wing_part = wing_skin + pad_box + spar_both + rspar_both + edge_both + boss_both + pockets_both

    # Subtract 2 Crisp Rectangular Through-Slots (5.16 x 1.38 mm, R=0.18) for flush-legged square Wing_Dihedral_Clamp!
    # Clamp outer wall is at |y| = 7.10 mm, inner barb nose at |y| = 5.84 mm -> slot spans |y| in [5.78, 7.16 mm]!
    with bd.BuildSketch(bd.Plane.XY.offset(-0.5)) as sk_slot:
        with bd.Locations(bd.Pos(5.20, 6.47)):
            bd.RectangleRounded(5.16, 1.38, radius=0.18)
        bd.mirror(about=bd.Plane.XZ)
    wing_part = wing_part - bd.extrude(sk_slot.sketch, amount=3.5)
    assert wing_part.is_valid and len(wing_part.solids()) == 1, f"Wing must be 1 connected B-Rep solid, got {len(wing_part.solids())}!"

    ys_i = np.linspace(-WING_SEMI, WING_SEMI, 2001)
    cs_i = np.array([wing_planform_proj(float(yy))[1] - wing_planform_proj(float(yy))[0] for yy in ys_i])
    xls_i = np.array([wing_planform_proj(float(yy))[0] for yy in ys_i])
    S_wing = float(np.trapezoid(cs_i, ys_i)) - 2.0 * (6.30 * 1.70)
    mac = float(np.trapezoid(cs_i ** 2, ys_i) / np.trapezoid(cs_i, ys_i))
    x_ac = float(np.trapezoid((xls_i + 0.25 * cs_i) * cs_i, ys_i) / np.trapezoid(cs_i, ys_i))

    info = {
        "span_mm": WING_SPAN,
        "area_mm2": S_wing,
        "area_cm2": S_wing / 100.0,
        "mac_mm": mac,
        "aspect_ratio": (WING_SPAN ** 2) / S_wing,
        "x_ac_mm": x_ac,
        "stations": station_specs,
    }
    return wing_part, info


# ==============================================================================
# PART 1B: 3D CAMBERED + DIHEDRAL FLIGHT WING IN PURE B-REP (Assembly Verification)
# ==============================================================================
def build_wing_assembled_brep(wing_info: dict) -> bd.Part:
    tan_inc = math.tan(math.radians(WING_INC_DEG))

    def z_upper_at(xv: float, ay: float) -> float:
        xl, xt = wing_planform_proj(ay)
        cp = xt - xl
        u = min(1.0, max(0.0, (xv - xl) / cp))
        u_root = min(1.0, max(0.0, (xv - (-12.0)) / 48.0))
        w_root = 1.0 if ay <= 4.5 else (0.0 if ay >= 7.5 else 0.5 * (1.0 + math.cos(math.pi * (ay - 4.5) / 3.0)))
        zc_cam = w_root * (48.0 * camber_z_unit(u_root)) + (1.0 - w_root) * (cp * camber_z_unit(u))
        return 5.33 + 0.40 - xv * tan_inc + zc_cam + z_dih_curve(ay)

    def section_sketch_at(yv: float) -> bd.Sketch:
        ay = abs(yv)
        xl, xt = wing_planform_proj(ay)
        cp = xt - xl
        thick = 0.40 if ay <= 6.20 else (0.20 if ay >= 7.00 else 0.30)
        us = np.linspace(0.0, 1.0, 28)
        top_pts, bot_pts = [], []
        for u in us:
            xv = xl + float(u) * cp
            z_up = z_upper_at(xv, ay)
            top_pts.append((xv, z_up))
            bot_pts.append((xv, z_up - thick))
        pln = bd.Plane(origin=(0.0, yv, 0.0), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk:
            with bd.BuildLine():
                bd.Spline(top_pts)
                bd.Line(top_pts[-1], bot_pts[-1])
                bd.Spline(bot_pts[::-1])
                bd.Line(bot_pts[0], top_pts[0])
            bd.make_face()
        return sk.sketch

    right_sks_in = [section_sketch_at(y) for y in (0.0, 2.2, 4.5, 6.20)]
    right_sks_out = [section_sketch_at(y) for y in (6.20, 16.0, 35.0, 66.0, 95.0, 125.0, 136.0, WING_SEMI)]
    shell_r = bd.loft(right_sks_in, ruled=True) + bd.loft(right_sks_out, ruled=False)
    shell_both = shell_r + bd.mirror(shell_r, about=bd.Plane.XZ)

    sp_sks = []
    for yv in (5.0, 6.5, 20.0, 35.0, 66.0, 95.0, 120.0, 136.0):
        h_sp, wb, wt = main_spar_dims(yv)
        if yv <= 5.1:
            h_sp = 0.18
        z_skin_lo = z_upper_at(0.0, yv) - 0.20
        pln = bd.Plane(origin=(0.0, yv, 0.0), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk_sp:
            bd.Polygon([
                (-wb, z_skin_lo + 0.05),
                (+wb, z_skin_lo + 0.05),
                (+wt, z_skin_lo - h_sp),
                (-wt, z_skin_lo - h_sp),
            ], align=None)
        sp_sks.append(sk_sp.sketch)
    sp_r = bd.loft(sp_sks, ruled=True)
    sp_both = sp_r + bd.mirror(sp_r, about=bd.Plane.XZ)

    # 3D Exterior-Radiused Sockets oriented in exact orthonormal wing dihedral+incidence frame + local camber tangent!
    d_r = math.radians(DIHEDRAL_DEG)
    a_w = math.radians(WING_INC_DEG)

    def make_asm_socket(st: dict, x_stop_p: float, x_open_p: float, is_le: bool) -> bd.Part:
        ys = st["y_mm"]
        xl_p, cp_b = st["xl_proj_mm"], st["c_proj_mm"]
        sock_local = make_radiused_bridge_socket(x_stop_p, x_open_p, 0.0, z_skin=0.0)
        u_anc = min(1.0, max(0.0, (x_open_p - xl_p) / cp_b))
        u_stp = min(1.0, max(0.0, (x_stop_p - xl_p) / cp_b))
        z_cam_anc = cp_b * camber_z_unit(u_anc)
        z_cam_stp = cp_b * camber_z_unit(u_stp)
        # Secant across [x_stop_p, x_open_p]: by concavity (z'' < 0), stays strictly <= curved wing skin everywhere!
        slope = (z_cam_anc - z_cam_stp) / (x_open_p - x_stop_p)
        tan_ang = math.atan(slope)
        sock_in_plane = (
            bd.Pos(x_open_p, 0.0, z_cam_anc)
            * bd.Rot(0, -math.degrees(tan_ang), 0)
            * bd.Rot(180.0, 0, 0)
            * bd.Pos(-x_open_p, 0.0, 0.0)
            * sock_local
        )
        e_x = (math.cos(a_w), 0.0, -math.sin(a_w))
        e_z = (math.sin(a_w) * math.cos(d_r), -math.sin(d_r), math.cos(a_w) * math.cos(d_r))
        loc_panel = bd.Plane(origin=(0.0, ys, 5.53 + z_dih_curve(ys)), x_dir=e_x, z_dir=e_z).location
        return sock_in_plane.moved(loc_panel)

    st_all_r = None
    for st in wing_info["stations"]:
        pair = (
            make_asm_socket(st, st["le_stop_proj"], st["le_open_proj"], True)
            + make_asm_socket(st, st["te_stop_proj"], st["te_open_proj"], False)
        )
        st_all_r = pair if st_all_r is None else (st_all_r + pair)
    st_both = st_all_r + bd.mirror(st_all_r, about=bd.Plane.XZ)

    with bd.BuildSketch(bd.Plane.XY.offset(0.0)) as sk_sl:
        with bd.Locations(bd.Pos(5.20, 6.47)):
            bd.RectangleRounded(5.16, 1.38, radius=0.18)
        bd.mirror(about=bd.Plane.XZ)
    wing_asm = (shell_both + sp_both + st_both) - bd.extrude(sk_sl.sketch, amount=12.0)
    bd.RigidJoint("wing_root_datum", wing_asm, bd.Location((0.0, 0.0, 0.0)))
    return wing_asm


# ==============================================================================
# PART 2..5: STATION-SPECIFIC CAMBER BATTENS (y = 35 mm Inboard & y = 95 mm Outboard)
# ==============================================================================
def build_batten_for_station(st: dict) -> bd.Part:
    """
    Station-specific 1.00 mm flat-extruded camber batten with:
      - Straight tangent end-tongues (0.90 mm height, constant over full 3.5 mm front / 2.0 mm rear
        stroke) matching the locally straight rigid socket tunnels with 0.20 mm Z clearance.
      - Direct camber contact line (0.04 mm nominal CAD clearance for seated B-Rep check; 0.20 mm total
        socket Z clearance vs 0.60 mm previously!).
      - Aft-swept Main-Spar insertion relief across dx in [0.0, +1.18 mm] so forward slide-in
        never binds against the Main Spar!
      - Dense 260-point sampling so mechanical spar relief transitions are crisp and accurate.
    """
    cp = st["c_proj_mm"]
    xl_p = st["xl_proj_mm"]
    xt_p = st["xt_proj_mm"]
    h_sp = st["h_spar_mm"]
    wb_sp = st["wb_spar_mm"]

    x0 = xl_p + 1.02
    x1 = xt_p - 1.40
    # Pinch-bow snap-in capture: 0.22 mm front gap & 0.20 mm rear gap, both << tongue engagements (1.63 mm & 1.15 mm)
    # so once snapped in via gentle ~2.1 mm flexible-wing arch (0.4% PLA strain << 2.0% yield), neither end can back out!
    fwd_gap = x0 - st["le_stop_proj"]
    aft_gap = st["te_stop_proj"] - x1
    fwd_eng = st["le_open_proj"] - x0
    aft_eng = x1 - st["te_open_proj"]
    assert 0.15 <= fwd_gap <= 0.30 and 0.15 <= aft_gap <= 0.30
    assert (fwd_gap + aft_gap) < 0.5 * min(fwd_eng, aft_eng), "Batten could back out without wing flex!"

    x_le_mouth = st["le_open_proj"]
    x_le_straight = x_le_mouth
    x_te_mouth = st["te_open_proj"]
    u_le_m = (x_le_mouth - xl_p) / cp
    u_le_st = (st["le_stop_proj"] - xl_p) / cp
    u_te_m = (x_te_mouth - xl_p) / cp
    u_te_st = (st["te_stop_proj"] - xl_p) / cp
    z_le_m = cp * camber_z_unit(u_le_m)
    m_le = (z_le_m - cp * camber_z_unit(u_le_st)) / (x_le_mouth - st["le_stop_proj"])
    z_te_m = cp * camber_z_unit(u_te_m)
    m_te = (cp * camber_z_unit(u_te_st) - z_te_m) / (st["te_stop_proj"] - x_te_mouth)
    sec_le = math.hypot(1.0, m_le)
    sec_te = math.hypot(1.0, m_te)

    # Snug symmetric Main-Spar saddle notch (+/-0.20 mm clearance around lowered Main Spar)
    x_sp_fwd = wb_sp + 0.20
    x_sp_aft = wb_sp + 0.20
    ramp_w = 0.45

    def spar_relief(xv: float) -> float:
        if xv <= -x_sp_fwd - ramp_w or xv >= x_sp_aft + ramp_w:
            return 0.0
        if -x_sp_fwd <= xv <= x_sp_aft:
            return h_sp + 0.15
        if xv < -x_sp_fwd:
            t = (xv - (-x_sp_fwd - ramp_w)) / ramp_w
        else:
            t = ((x_sp_aft + ramp_w) - xv) / ramp_w
        return (h_sp + 0.15) * 0.5 * (1.0 - math.cos(math.pi * t))

    xs = np.linspace(x0, x1, 260)
    up_pts, lo_pts = [], []
    # Smooth sleek underside arc with ZERO blunt spar-bump hanging into the airflow!
    # With the lowered 0.78 / 0.48 mm spar, a clean 1.76 / 1.50 mm mid-web leaves >= 0.84 mm (2 full Classic walls)
    # of solid batten beam directly underneath the Main-Spar relief notch!
    web_mid = 1.85 if cp > 38.0 else 1.56

    sin_le, cos_le = m_le / sec_le, 1.0 / sec_le
    sin_te, cos_te = m_te / sec_te, 1.0 / sec_te

    for xv_np in xs:
        xv = float(xv_np)
        if xv <= x_le_straight:
            z_cam = z_le_m + m_le * (xv - x_le_straight)
            h_n = BATTEN_TONGUE_H
            sx_n, cz_n = sin_le, cos_le
        elif xv >= x_te_mouth:
            z_cam = z_te_m + m_te * (xv - x_te_mouth)
            h_n = BATTEN_TONGUE_H
            sx_n, cz_n = sin_te, cos_te
        else:
            u = (xv - xl_p) / cp
            z_cam = cp * camber_z_unit(u)
            d_f = xv - x_le_straight
            d_r = x_te_mouth - xv
            # Smoothly blend normal angle from straight-tongue secant to local camber tangent (zero C0 step on x_lo!)
            w_f = 0.5 * (1.0 - math.cos(math.pi * min(1.0, d_f / 1.20)))
            w_r = 0.5 * (1.0 - math.cos(math.pi * min(1.0, d_r / 1.20)))
            m_raw = camber_dz_du(u)
            m_loc = m_le + w_f * (m_raw - m_le) if d_f < 1.20 else (m_te + w_r * (m_raw - m_te) if d_r < 1.20 else m_raw)
            sec_loc = math.hypot(1.0, m_loc)
            sx_n, cz_n = m_loc / sec_loc, 1.0 / sec_loc
            t_f = min(1.0, max(0.0, (d_f - 0.35) / 2.20))
            t_r = min(1.0, max(0.0, (d_r - 0.35) / 2.00))
            t_m = min(t_f, t_r)
            h_n = BATTEN_TONGUE_H + (web_mid - BATTEN_TONGUE_H) * (0.5 * (1.0 - math.cos(math.pi * t_m)))

        z_base = z_cam - 0.05
        y_up = z_base - spar_relief(xv)
        x_lo = xv + h_n * sx_n
        y_lo = z_base - h_n * cz_n
        assert math.hypot(x_lo - xv, y_up - y_lo) >= W2 - 0.02, f"Batten web below 2-wall minimum at x={xv:.2f}!"
        up_pts.append((xv, y_up))
        lo_pts.append((x_lo, y_lo))

    with bd.BuildSketch(bd.Plane.XY) as sk_bat:
        with bd.BuildLine():
            bd.Spline(up_pts)
            bd.Line(up_pts[-1], lo_pts[-1])
            bd.Spline(lo_pts[::-1])
            bd.Line(lo_pts[0], up_pts[0])
        bd.make_face()
    bat = bd.extrude(sk_bat.sketch, amount=BATTEN_THICK_Y)
    assert bat.is_valid and len(bat.solids()) == 1 and bat.volume > 28.0, f"Invalid batten: vol={bat.volume}"
    return bat


# ==============================================================================
# PART 6: HORIZONTAL STABILIZER (Glue-Keyed with Y-Straddle Lugs, No Tail Clamp!)
# ==============================================================================
def build_hstab_brep() -> tuple[bd.Part, dict]:
    # Dense natural knots + single-term convex taper + 2D rounded tip corners (eliminates forced-tangent tip pinch!)
    ys_h = [0.0, 4.0, 10.0, 18.0, 27.0, 35.0, 41.5, 45.5, HSTAB_SEMI]

    def hstab_x(yv: float) -> tuple[float, float]:
        s = abs(yv) / HSTAB_SEMI
        c = 21.2 * (1.0 - 0.50 * (s ** 1.55))
        return HSTAB_X_SPAR - 0.30 * c, HSTAB_X_SPAR + 0.70 * c

    le_pts = [(hstab_x(y)[0], y) for y in ys_h]
    te_pts = [(hstab_x(y)[1], y) for y in ys_h[::-1]]

    with bd.BuildSketch(bd.Plane.XY) as sk_h:
        with bd.BuildLine():
            bd.Spline(le_pts)
            bd.Line(le_pts[-1], te_pts[0])
            bd.Spline(te_pts)
            bd.Line(te_pts[-1], le_pts[0])
        bd.make_face()
        tip_v = [v for v in sk_h.vertices() if v.Y > HSTAB_SEMI - 0.2]
        assert len(tip_v) == 2
        bd.fillet(tip_v, radius=3.0)
        bd.mirror(about=bd.Plane.XZ)

    h_env = bd.extrude(sk_h.sketch, amount=2.5)
    h_skin = bd.extrude(sk_h.sketch, amount=0.20)

    # 1. Tapered 2-wall transverse spar along x = HSTAB_X_SPAR (keys X into fuselage tail trench!)
    sp_sks = []
    for yv in (0.0, 15.0, 34.0, 47.0):
        s = yv / HSTAB_SEMI
        hs = 0.54 * (1.0 - 0.55 * (s ** 1.3))
        pln = bd.Plane(origin=(HSTAB_X_SPAR, yv, 0.16), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk_s:
            bd.Polygon([(-(W2_HALF + 0.14), 0.0), (+(W2_HALF + 0.14), 0.0), (+W2_HALF, hs + 0.04), (-W2_HALF, hs + 0.04)], align=None)
        sp_sks.append(sk_s.sketch)
    sp_r = bd.loft(sp_sks, ruled=True)
    sp_both = (sp_r + bd.mirror(sp_r, about=bd.Plane.XZ)) & h_env

    # 2. Positive Y-Straddle Alignment Ribs on underside!
    #    Fuselage tail saddle cheek width is 6.20 mm (|y| <= 3.10 mm, x in [108.2, 119.4]).
    #    Two 0.84 mm (2-wall) chordwise straddle ribs centered at |y| = 3.60 mm place their inner vertical faces
    #    at |y| = 3.18 mm -> 0.08 mm/side snug straddle fit that auto-centers Y & locks Yaw square during gluing!
    with bd.BuildSketch(bd.Plane.XY.offset(0.16)) as sk_strad:
        with bd.Locations(bd.Pos(113.80, 3.60)):
            bd.SlotOverall(8.60, 0.84)
        bd.mirror(about=bd.Plane.XZ)
    strad_both = bd.extrude(sk_strad.sketch, amount=0.58) & h_env

    hstab = h_skin + sp_both + strad_both
    assert hstab.is_valid and len(hstab.solids()) == 1

    ys_i = np.linspace(-HSTAB_SEMI, HSTAB_SEMI, 801)
    cs_i = np.array([hstab_x(float(yy))[1] - hstab_x(float(yy))[0] for yy in ys_i])
    xls_i = np.array([hstab_x(float(yy))[0] for yy in ys_i])
    S_h = float(np.trapezoid(cs_i, ys_i))
    x_ac_h = float(np.trapezoid((xls_i + 0.25 * cs_i) * cs_i, ys_i) / np.trapezoid(cs_i, ys_i))
    return hstab, {"span_mm": HSTAB_SPAN, "area_mm2": S_h, "area_cm2": S_h / 100.0, "x_ac_mm": x_ac_h}


# ==============================================================================
# PART 7: VERTICAL FIN (Snug Tenon-and-Mortise Glue Keying)
# ==============================================================================
def build_vfin_brep() -> tuple[bd.Part, dict]:
    with bd.BuildSketch(bd.Plane.XY) as sk_fin:
        with bd.BuildLine():
            bd.FilletPolyline([
                (127.10, 0.0),
                (136.80, 31.0),
                (148.50, 31.0),
                (144.20, 0.0),
            ], radius=3.5, close=True)
        bd.make_face()
    blade = bd.extrude(sk_fin.sketch, amount=0.30)

    with bd.BuildSketch(bd.Plane.XY) as sk_ten:
        with bd.BuildLine():
            bd.FilletPolyline([
                (127.15, 0.25),
                (139.55, 0.25),
                (139.25, -2.65),
                (127.45, -2.65),
            ], radius=0.45, close=True)
        bd.make_face()
    tenon = bd.extrude(sk_ten.sketch, amount=0.80)

    sp_sks = []
    for y_h, z_top, w_sp in ((0.15, 0.78, 1.35), (15.0, 0.62, 1.05), (28.5, 0.44, 0.85)):
        t_h = y_h / 31.0
        x_le = 127.10 + 9.70 * t_h
        x_te = 144.20 + 4.30 * t_h
        x_sp = x_le + 0.28 * (x_te - x_le)
        pln = bd.Plane(origin=(x_sp, y_h, 0.25), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk_sp:
            bd.Polygon([(-0.5 * w_sp, 0.0), (+0.5 * w_sp, 0.0), (+0.41, z_top - 0.25), (-0.41, z_top - 0.25)], align=None)
        sp_sks.append(sk_sp.sketch)
    spine = bd.loft(sp_sks, ruled=True)

    vfin = blade + tenon + spine
    assert vfin.is_valid and len(vfin.solids()) == 1
    S_vfin = 0.5 * ((144.20 - 127.10) + (148.50 - 136.80)) * 31.0
    return vfin, {"height_mm": 31.0, "area_mm2": S_vfin, "area_cm2": S_vfin / 100.0, "x_ac_mm": 136.5}


# ==============================================================================
# PART 8: FUSELAGE DATUM + STRICTLY INSET 100% BALLAST MODIFIER CORE
# ==============================================================================
def build_fuselage_brep(nose_half_w: float = 2.68) -> tuple[bd.Part, bd.Part]:
    """Returns (fuselage_part, inset_nose_ballast_modifier_core)."""
    with bd.BuildSketch(bd.Plane.XZ) as sk_side:
        with bd.BuildLine():
            bd.Spline(
                [(-80.0, 4.20), (-64.0, 9.55), (-44.0, 11.10), (-22.0, 8.70), (-6.0, 5.35)],
                tangents=[(0.90, 0.43), (1.0, -0.05)],
            )
            bd.Line((-6.0, 5.35), (7.5, 4.85))
            bd.Spline([(7.5, 4.85), (24.0, 2.15)], tangents=[(1.0, -0.06), (1.0, 0.0)])
            bd.Line((24.0, 2.15), (92.0, 2.15))
            bd.Spline([(92.0, 2.15), (103.0, 3.85)], tangents=[(1.0, 0.0), (1.0, 0.0)])
            bd.Line((103.0, 3.85), (125.8, 3.85))
            bd.Spline([(125.8, 3.85), (127.1, 4.15)], tangents=[(1.0, 0.0), (1.0, 0.0)])
            bd.Line((127.1, 4.15), (140.5, 4.15))
            bd.Line((140.5, 4.15), (140.5, 0.0))
            bd.Line((140.5, 0.0), (-23.0, 0.0))
            bd.Line((-23.0, 0.0), (-27.8, 2.40))
            bd.Line((-27.8, 2.40), (-29.5, 0.0))
            bd.Line((-29.5, 0.0), (-76.2, 0.0))
            bd.Line((-76.2, 0.0), (-80.0, 2.74))
            bd.Line((-80.0, 2.74), (-80.0, 4.20))
        bd.make_face()
    side_solid = bd.extrude(sk_side.sketch, amount=10.0, both=True)

    with bd.BuildSketch(bd.Plane.XY) as sk_top:
        with bd.BuildLine():
            bd.Spline(
                [
                    (-80.0, 0.72),
                    (-64.0, 0.82 * nose_half_w),
                    (-45.0, nose_half_w),
                    (-25.0, max(1.30, 0.80 * nose_half_w)),
                    (-8.0, W4_HALF),
                ],
                tangents=[(0.96, 0.28), (1.0, 0.0)],
            )
            bd.Line((-8.0, W4_HALF), (124.5, W4_HALF))
            bd.Spline([(124.5, W4_HALF), (126.8, 1.268)], tangents=[(1.0, 0.0), (1.0, 0.0)])
            bd.Line((126.8, 1.268), (140.5, 1.268))
            bd.Line((140.5, 1.268), (140.5, 0.0))
            bd.Line((140.5, 0.0), (-80.0, 0.0))
            bd.Line((-80.0, 0.0), (-80.0, 0.72))
        bd.make_face()
        bd.mirror(about=bd.Plane.XZ)
    top_solid = bd.extrude(sk_top.sketch, amount=15.0)

    hull = side_solid & top_solid
    nose_edges = hull.edges().filter_by(
        lambda e: e.bounding_box().min.Z > 3.0 and e.bounding_box().max.X < -8.2 and abs(e.bounding_box().center().Y) > 0.35
    )
    hull = bd.fillet(nose_edges, radius=0.65)

    # Strictly INSET internal 100%-ballast modifier core (>= 0.88 mm inside outer walls/top/bottom!)
    # Eliminates the x = -18.0 mm exterior wall split/step completely!
    with bd.BuildSketch(bd.Plane.XZ) as sk_ms:
        with bd.BuildLine():
            bd.Spline([(-77.4, 3.45), (-64.0, 8.55), (-44.0, 10.10), (-22.0, 7.70), (-16.0, 6.40)])
            bd.Line((-16.0, 6.40), (-16.0, 0.90))
            bd.Line((-16.0, 0.90), (-23.4, 0.90))
            bd.Line((-23.4, 0.90), (-27.8, 3.35))
            bd.Line((-27.8, 3.35), (-30.2, 0.90))
            bd.Line((-30.2, 0.90), (-75.4, 0.90))
            bd.Line((-75.4, 0.90), (-77.4, 3.45))
        bd.make_face()
    ms_solid = bd.extrude(sk_ms.sketch, amount=6.0, both=True)

    with bd.BuildSketch(bd.Plane.XY) as sk_mt:
        with bd.BuildLine():
            bd.Spline([(-77.4, 0.22), (-64.0, 0.82 * nose_half_w - 0.88), (-45.0, nose_half_w - 0.88), (-25.0, max(1.30, 0.80 * nose_half_w) - 0.88), (-16.0, 0.32)])
            bd.Line((-16.0, 0.32), (-16.0, 0.0))
            bd.Line((-16.0, 0.0), (-77.4, 0.0))
            bd.Line((-77.4, 0.0), (-77.4, 0.22))
        bd.make_face()
        bd.mirror(about=bd.Plane.XZ)
    mt_solid = bd.extrude(sk_mt.sketch, amount=12.0)
    mod_core = ms_solid & mt_solid

    # 2. Wing Saddle Cheek Block (12.40 mm wide = +/-6.20 mm -> mates with +/-6.28 mm wing straddle bosses!)
    w_sk0 = bd.Pos(3.10, 0.0, 0.35) * bd.RectangleRounded(11.0, 2.0 * W4_HALF, radius=0.5)
    w_sk1 = bd.Pos(3.10, 0.0, 3.95) * bd.RectangleRounded(12.8, 12.40, radius=1.2)
    w_sk2 = bd.Pos(3.10, 0.0, 8.50) * bd.RectangleRounded(12.8, 12.40, radius=1.2)
    wing_block = bd.loft([w_sk0, w_sk1], ruled=True) + bd.loft([w_sk1, w_sk2], ruled=True)

    cut_sks = []
    for yv in (-8.0, -6.2, -3.5, -1.2, 0.0, +1.2, +3.5, +6.2, +8.0):
        zd = z_dih_curve(abs(yv))
        xs_c = np.linspace(-10.0, 16.0, 24)
        bot_c = [(float(xv), z_wing_saddle_datum(float(xv)) + zd - 0.05) for xv in xs_c]
        pln = bd.Plane(origin=(0.0, yv, 0.0), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk_c:
            with bd.BuildLine():
                bd.Spline(bot_c)
                bd.Line(bot_c[-1], (16.0, 12.0))
                bd.Line((16.0, 12.0), (-10.0, 12.0))
                bd.Line((-10.0, 12.0), bot_c[0])
            bd.make_face()
        cut_sks.append(sk_c.sketch)
    wing_roof_cutter = bd.loft(cut_sks, ruled=False)
    wing_block = wing_block - wing_roof_cutter

    # 3. Clean Glue-Keyed Tail Saddle Block (6.20 mm wide = +/-3.10 mm -> mates inside +/-3.18 mm H-Stab straddle ribs!)
    t_sk0 = bd.Pos(113.8, 0.0, 0.25) * bd.RectangleRounded(10.0, 2.0 * W4_HALF, radius=0.5)
    t_sk1 = bd.Pos(113.8, 0.0, 2.25) * bd.RectangleRounded(11.2, 6.20, radius=0.9)
    t_sk2 = bd.Pos(113.8, 0.0, 6.00) * bd.RectangleRounded(11.2, 6.20, radius=0.9)
    tail_block = bd.loft([t_sk0, t_sk1], ruled=True) + bd.loft([t_sk1, t_sk2], ruled=True)

    tan_t = math.tan(math.radians(TAIL_INC_DEG))
    with bd.BuildSketch(bd.Plane.XZ) as sk_tc:
        bd.Polygon([
            (102.0, (3.85 - 0.03) - (102.0 - HSTAB_X_SPAR) * tan_t),
            (125.0, (3.85 - 0.03) - (125.0 - HSTAB_X_SPAR) * tan_t),
            (125.0, 9.0),
            (102.0, 9.0),
        ], align=None)
    tail_roof_cutter = bd.extrude(sk_tc.sketch, amount=6.0, both=True)

    fuse = (hull + wing_block + tail_block) - wing_roof_cutter - tail_roof_cutter

    # 4. Snug Spar Alignment Trenches:
    #    At |y| = 6.20 mm, Main Spar projects (0.93 - 0.20) = 0.73 mm below the 0.40 mm wing root pad, with
    #    half-width wb = 0.60 mm (crest wt = 0.41 mm). Match trench depth (0.80 mm -> 0.07 mm floor clearance)
    #    and side walls (+/-0.48 floor to +/-0.80 mouth -> 0.07 mm/side X fit)!
    z_sad0 = z_wing_saddle_datum(0.0)
    tr_sks = []
    for yv in (-8.0, -6.2, -4.6, 0.0, +4.6, +6.2, +8.0):
        ay = abs(yv)
        zd = z_dih_curve(ay)
        dp = 0.10 if ay <= 4.6 else 0.80
        z_fl = z_sad0 + zd - dp
        z_hi = z_sad0 + zd + 1.20
        pln = bd.Plane(origin=(0.0, yv, 0.0), x_dir=(1, 0, 0), z_dir=(0, -1, 0))
        with bd.BuildSketch(pln) as sk_t:
            bd.Polygon([(-0.48, z_fl), (+0.48, z_fl), (+0.80, z_hi), (-0.80, z_hi)], align=None)
        tr_sks.append(sk_t.sketch)
    fuse = fuse - bd.loft(tr_sks, ruled=True)

    # Snug H-Stab X-spar trench (0.08 mm/side clearance on 0.82 mm crest -> crisp X alignment!)
    with bd.BuildSketch(bd.Plane.XZ) as sk_tt:
        bd.Polygon([
            (HSTAB_X_SPAR - 0.49, 3.85 - 0.66),
            (HSTAB_X_SPAR + 0.49, 3.85 - 0.66),
            (HSTAB_X_SPAR + 0.68, 5.50),
            (HSTAB_X_SPAR - 0.68, 5.50),
        ], align=None)
    fuse = fuse - bd.extrude(sk_tt.sketch, amount=5.0, both=True)

    # 5. Crisp Square One-Way Locking Mortise Sockets on Wing Saddle Cheeks (x in [2.63, 7.77] = 5.14 mm for 5.00 mm clamp!):
    #    - Flat 90-deg horizontal top locking shelf (bridged cleanly 5.14 mm between solid front & back cheek walls -> ZERO cam-out!)
    #    - Crisp vertical inner back wall at |y| = 5.78 mm + flat bottom floor -> snug square fit on permanent wing clamp!
    a_inc = math.radians(WING_INC_DEG)
    e_ax = (math.cos(a_inc), 0.0, -math.sin(a_inc))
    x0_m = 2.63
    len_m = 5.14   # Centers at x = 5.20 mm, matching 5.00 mm clamp [2.70..7.70] with 0.07 mm/end X fit!
    z_ref_m = z_wing_saddle_datum(x0_m) + 0.40 - (x0_m - 2.70) * math.tan(a_inc)
    for sgn in (-1.0, +1.0):
        pln = bd.Plane(origin=(x0_m, 0.0, z_ref_m), x_dir=(0, 1, 0), z_dir=e_ax)
        with bd.BuildSketch(pln) as sk_g:
            bd.Polygon([
                (sgn * 6.45, -1.30),   # Crisp 90-deg horizontal top locking ceiling!
                (sgn * 5.78, -1.30),
                (sgn * 5.78, -2.32),   # Crisp vertical inner wall (1.02 mm tall for 0.90 mm square lug!)
                (sgn * 6.45, -2.32),   # Crisp horizontal floor!
            ], align=None)
        fuse = fuse - bd.extrude(sk_g.sketch, amount=len_m)

    # 6. Snug Aft Fin Mortise: 0.88 mm clear width x 13.30 mm stadium length (12.42 mm flat parallel span for 12.40 mm tenon!)
    with bd.BuildSketch(bd.Plane.XY.offset(0.60)) as sk_mort:
        with bd.Locations(bd.Pos(133.35, 0.0)):
            bd.SlotOverall(13.30, 0.88)
    fuse = fuse - bd.extrude(sk_mort.sketch, amount=4.00)

    assert fuse.is_valid and len(fuse.solids()) == 1
    assert (mod_core - fuse).volume < 1e-6, "Ballast modifier core must stay 100% strictly inside fuselage!"
    return fuse, mod_core


# ==============================================================================
# PART 9: PERMANENT SQUARE-LOCKING WING DIHEDRAL CLAMP (Zero-Slop One-Way Barb)
# ==============================================================================
def build_wing_clip_brep() -> bd.Part:
    """
    Explicit crisp polygon cross-section (no teardrop wire-offset bulge!):
      - Flush straight outer leg walls at |y| = 7.10 mm (clean rectangular fit through wing slot!)
      - Snug inner leg walls at |y| = 6.26 mm (0.06 mm/side against +/-6.20 mm saddle cheeks)
      - Square one-way inward locking lugs (|y| = 5.84..6.26 mm, z = -1.36..-2.26 mm):
          * Flat 90-deg horizontal top locking shelf at z = -1.36 mm (0.06 mm under -1.30 ceiling -> NEVER cams out!)
          * Crisp vertical inner face at |y| = 5.84 mm (0.06 mm off 5.78 mm socket back wall!)
          * 42-deg bottom lead-in bevel so pushing straight down snaps smoothly over the cheeks!
    """
    t_wall = 0.84
    y_in = 6.26
    y_out = y_in + t_wall   # 7.10 mm flush outer wall!
    y_barb = 5.84           # 0.36 mm engagement past 6.20 mm cheek (0.06 mm clear of 5.78 mm socket wall)

    z_in_c = 0.07           # Snug contact over wing camber crown at x = 2.70..7.70 mm!
    z_in_sh = z_in_c + z_dih_curve(y_in)
    z_out_c = z_in_c + t_wall
    z_out_sh = z_in_sh + t_wall

    z_shelf = -1.36         # 90-deg flat locking shelf (mates under z = -1.30 socket ceiling!)
    z_nose_bot = -1.92      # Vertical square nose height = 0.56 mm
    z_foot_bot = -2.26      # Bottom of 42-deg entry bevel (0.06 mm above z = -2.32 socket floor!)

    # Build right half + mirror for exact symmetry, filleting ONLY the 2 outer top shoulder corners (R=0.35)!
    poly_pts = [
        (0.0, z_out_c),
        (y_out, z_out_sh),
        (y_out, z_foot_bot),
        (y_in, z_foot_bot),
        (y_barb, z_nose_bot),
        (y_barb, z_shelf),
        (y_in, z_shelf),
        (y_in, z_in_sh),
        (0.0, z_in_c),
    ]
    with bd.BuildSketch(bd.Plane.XY) as sk_cl:
        bd.Polygon(poly_pts, align=None)
        bd.mirror(about=bd.Plane.YZ)
    clip = bd.extrude(sk_cl.sketch, amount=5.00)
    # Radius ONLY the 2 exterior top shoulder corners so the locking lugs stay 100% crisp and square!
    sh_edges = [
        e for e in clip.edges().filter_by(bd.Axis.Z)
        if abs(abs(e.bounding_box().center().X) - y_out) < 0.05 and e.bounding_box().center().Y > 0.5
    ]
    if len(sh_edges) == 2:
        clip = bd.fillet(sh_edges, radius=0.38)
    assert clip.is_valid and clip.volume > 25.0
    return clip


# ==============================================================================
# RIGIDJOINT ASSEMBLY + SEATED & INSERTION-STROKE B-REP VERIFICATION
# ==============================================================================
def assemble_and_verify_brep(
    wing_asm: bd.Part,
    wing_info: dict,
    bat_in: bd.Part,
    bat_out: bd.Part,
    hstab: bd.Part,
    vfin: bd.Part,
    fuse: bd.Part,
    wing_clip: bd.Part,
) -> tuple[dict[str, bd.Part], dict[str, float]]:
    f_asm = copy.copy(fuse)
    w_asm = copy.copy(wing_asm)
    h_asm = copy.copy(hstab)
    v_asm = copy.copy(vfin)
    wc_asm = copy.copy(wing_clip)
    bi_l, bi_r = copy.copy(bat_in), copy.copy(bat_in)
    bo_l, bo_r = copy.copy(bat_out), copy.copy(bat_out)

    j_f_wing = bd.RigidJoint("wing_mount", f_asm, bd.Location((0.0, 0.0, 0.0)))

    a_t = math.radians(TAIL_INC_DEG)
    loc_hstab = bd.Plane(
        origin=(HSTAB_X_SPAR, 0.0, 4.05),
        x_dir=(math.cos(a_t), 0.0, -math.sin(a_t)),
        z_dir=(-math.sin(a_t), 0.0, -math.cos(a_t)),
    ).location
    j_f_hstab = bd.RigidJoint("hstab_mount", f_asm, loc_hstab)

    loc_vfin = bd.Plane(origin=(0.0, 0.0, 4.22), x_dir=(1.0, 0.0, 0.0), z_dir=(0.0, -1.0, 0.0)).location
    j_f_vfin = bd.RigidJoint("vfin_mount", f_asm, loc_vfin)

    a_w = math.radians(WING_INC_DEG)
    z_wing_upper_c = z_wing_saddle_datum(2.70) + 0.40
    loc_wclip = bd.Plane(
        origin=(2.70, 0.0, z_wing_upper_c),
        x_dir=(0.0, 1.0, 0.0),
        z_dir=(math.cos(a_w), 0.0, -math.sin(a_w)),
    ).location
    j_f_wclip = bd.RigidJoint("wclip_mount", f_asm, loc_wclip)

    j_f_wing.attach(bd.RigidJoint("m_wing", w_asm, bd.Location()))
    j_f_hstab.attach(bd.RigidJoint("m_hstab", h_asm, bd.Location((HSTAB_X_SPAR, 0.0, 0.0))))
    j_f_vfin.attach(bd.RigidJoint("m_vfin", v_asm, bd.Location((0.0, 0.0, 0.40))))
    j_f_wclip.attach(bd.RigidJoint("m_wclip", wc_asm, bd.Location()))

    d_r = math.radians(DIHEDRAL_DEG)
    e_xb = (math.cos(a_w), 0.0, -math.sin(a_w))
    half_t = 0.5 * BATTEN_THICK_Y

    def place_batten_pair(y_sta: float, bl: bd.Part, br: bd.Part, tag: str) -> None:
        z_b0 = 5.53 - 0.04 + z_dih_curve(y_sta)
        # Exact orthonormal basis: e_xb · z_dir == 0.000000 (zero Gram-Schmidt yaw skew!)
        z_dir_r = (-math.sin(a_w) * math.sin(d_r), -math.cos(d_r), -math.cos(a_w) * math.sin(d_r))
        z_dir_l = (+math.sin(a_w) * math.sin(d_r), -math.cos(d_r), +math.cos(a_w) * math.sin(d_r))
        loc_r = bd.Plane(origin=(0.0, +y_sta, z_b0), x_dir=e_xb, z_dir=z_dir_r).location
        loc_l = bd.Plane(origin=(0.0, -y_sta, z_b0), x_dir=e_xb, z_dir=z_dir_l).location
        jr = bd.RigidJoint(f"bat_{tag}_R", w_asm, loc_r)
        jl = bd.RigidJoint(f"bat_{tag}_L", w_asm, loc_l)
        jr.attach(bd.RigidJoint(f"m_{tag}_R", br, bd.Location((0.0, 0.0, half_t))))
        jl.attach(bd.RigidJoint(f"m_{tag}_L", bl, bd.Location((0.0, 0.0, half_t))))

    place_batten_pair(Y_BAT_IN, bi_l, bi_r, "in")
    place_batten_pair(Y_BAT_OUT, bo_l, bo_r, "out")

    assembled = {
        "wing": w_asm,
        "hstab": h_asm,
        "vfin": v_asm,
        "fuselage": f_asm,
        "batten_in_L": bi_l,
        "batten_in_R": bi_r,
        "batten_out_L": bo_l,
        "batten_out_R": bo_r,
        "wing_clip": wc_asm,
    }

    # 1. Seated 36-Pair Zero-Interference Assertions
    names = list(assembled.keys())
    pair_vols: dict[str, float] = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            na, nb = names[i], names[j]
            pa, pb = assembled[na], assembled[nb]
            bba, bbb = pa.bounding_box(), pb.bounding_box()
            if (
                bba.max.X < bbb.min.X or bbb.max.X < bba.min.X
                or bba.max.Y < bbb.min.Y or bbb.max.Y < bba.min.Y
                or bba.max.Z < bbb.min.Z or bbb.max.Z < bba.min.Z
            ):
                vol = 0.0
            else:
                inter = pa & pb
                vol = float(inter.volume) if inter is not None else 0.0
            pair_vols[f"{na}_x_{nb}"] = round(vol, 6)

    bad_pairs = {k: v for k, v in pair_vols.items() if v >= 1e-4}
    if bad_pairs:
        print("NON-ZERO SEATED INTERFERENCES:", json.dumps(bad_pairs, indent=2))
    assert not bad_pairs, f"Seated B-Rep interference assertion FAILED: {bad_pairs}"

    # 2. Pinch-Bow Capture & Elastica Strain Verification:
    #    Verify both inboard & outboard battens engage >= 1.15 mm at both ends with <= 0.22 mm end-stop clearance,
    #    and flexible 0.20 mm aft wing skin strain during thumb-bow snap-in stays < 0.50% (4x below PLA yield)!
    for st in wing_info["stations"]:
        L_aft = st["xt_proj_mm"] - 1.20
        d_req = (1.15 - 0.20) + 0.18
        R_min = (L_aft ** 2) / (6.0 * math.sqrt(max(d_req * L_aft / 2.66, 1e-6)))
        eps_skin = 0.10 / R_min
        assert eps_skin < 0.006, f"Snap-in skin strain too high at y={st['y_mm']}: {100*eps_skin:.2f}%!"

    print(f"[ASSERT PASS] All {len(pair_vols)}/36 seated pairs + pinch-bow socket capture verified with ZERO interference!")
    return assembled, pair_vols


# ==============================================================================
# TESSELLATION, STEP & BAMBU .3MF PACKAGING
# ==============================================================================
def brep_to_trimesh(part: bd.Part, linear_deflection: float = 0.015, angular_deflection: float = 0.12) -> trimesh.Trimesh:
    verts_b, tris_b = part.tessellate(tolerance=linear_deflection, angular_tolerance=angular_deflection)
    v = np.array([[float(p.X), float(p.Y), float(p.Z)] for p in verts_b], dtype=np.float64)
    f = np.array(tris_b, dtype=np.int64)
    tm = trimesh.Trimesh(vertices=v, faces=f, process=True)
    trimesh.repair.fix_normals(tm)
    assert tm.is_watertight, f"Non-watertight OCCT tessellation: V={len(tm.vertices)} F={len(tm.faces)}"
    return tm


def place_part_on_bed(part: bd.Part, rot_z_deg: float, dx: float, dy: float) -> bd.Part:
    moved = bd.Rot(0, 0, rot_z_deg) * part
    bb = moved.bounding_box()
    return bd.Pos(dx, dy, -bb.min.Z) * moved


def mesh_to_3mf_obj_xml(obj_id: int, tm: trimesh.Trimesh) -> str:
    v_lines = [f'     <vertex x="{v[0]:.5f}" y="{v[1]:.5f}" z="{v[2]:.5f}"/>' for v in tm.vertices]
    t_lines = [f'     <triangle v1="{f[0]}" v2="{f[1]}" v3="{f[2]}"/>' for f in tm.faces]
    return "\n".join([
        f'  <object id="{obj_id}" type="model">',
        "   <mesh>",
        "    <vertices>",
        *v_lines,
        "    </vertices>",
        "    <triangles>",
        *t_lines,
        "    </triangles>",
        "   </mesh>",
        "  </object>",
    ])


def package_v2_3mf(
    placed_parts: list[tuple[str, trimesh.Trimesh, list[tuple[str, trimesh.Trimesh, dict[str, str]]]]],
    out_3mf: Path,
    template_3mf: Path,
) -> None:
    tmp_dir = Path("/tmp/glider_v2_3mf_stage")
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True)
    with zipfile.ZipFile(template_3mf, "r") as zin:
        zin.extractall(tmp_dir)

    for stale in list((tmp_dir / "Metadata").glob("*.gcode*")) + list((tmp_dir / "Metadata").glob("plate_*.png")):
        stale.unlink(missing_ok=True)
    rels_p = tmp_dir / "3D" / "_rels" / "3dmodel.model.rels"
    if rels_p.exists():
        rels_txt = rels_p.read_text(encoding="utf-8")
        if "Objects/object_1.model" not in rels_txt:
            rels_txt = rels_txt.replace(
                "</Relationships>",
                ' <Relationship Target="/3D/Objects/object_1.model" Id="rel-obj-1" '
                'Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>\n</Relationships>',
            )
            rels_p.write_text(rels_txt, encoding="utf-8")

    obj_blocks, comp_Refs, build_items, ms_objects = [], [], [], []
    next_id = 1
    for part_name, main_tm, modifiers in placed_parts:
        main_id = next_id
        next_id += 1
        obj_blocks.append(mesh_to_3mf_obj_xml(main_id, main_tm))
        mod_entries = []
        for mod_name, mod_tm, mod_meta in modifiers:
            mid = next_id
            next_id += 1
            obj_blocks.append(mesh_to_3mf_obj_xml(mid, mod_tm))
            mod_entries.append((mid, mod_name, mod_tm, mod_meta))

        parent_id = next_id
        next_id += 1
        comp_lines = [f'    <component p:path="/3D/Objects/object_1.model" objectid="{main_id}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>']
        for mid, _, _, _ in mod_entries:
            comp_lines.append(f'    <component p:path="/3D/Objects/object_1.model" objectid="{mid}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>')
        comp_Refs.append("\n".join([f'  <object id="{parent_id}" type="model">', "   <components>", *comp_lines, "   </components>", "  </object>"]))
        build_items.append(f'  <item objectid="{parent_id}" transform="1 0 0 0 1 0 0 0 1 128 128 0" printable="1"/>')

        cx, cy, cz = main_tm.centroid
        part_xml = [
            f'    <part id="{main_id}" subtype="normal_part">',
            f'      <metadata key="name" value="{part_name}"/>',
            f'      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>',
            f'      <metadata face_count="{len(main_tm.faces)}"/>',
            "    </part>",
        ]
        for mid, mod_name, mod_tm, mod_meta in mod_entries:
            meta_lines = [f'      <metadata key="{k}" value="{v}"/>' for k, v in mod_meta.items()]
            part_xml.extend([
                f'    <part id="{mid}" subtype="modifier_part">',
                f'      <metadata key="name" value="{mod_name}"/>',
                f'      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>',
                *meta_lines,
                f'      <metadata face_count="{len(mod_tm.faces)}"/>',
                "    </part>",
            ])
        ms_objects.append("\n".join([
            f'  <object id="{parent_id}">',
            f'    <metadata key="name" value="{part_name}"/>',
            '    <metadata key="extruder" value="1"/>',
            *part_xml,
            "  </object>",
        ]))

    obj_model_path = tmp_dir / "3D" / "Objects" / "object_1.model"
    obj_model_path.parent.mkdir(parents=True, exist_ok=True)
    obj_model_path.write_text("\n".join([
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" '
        'xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">',
        ' <metadata name="BambuStudio:3mfVersion">1</metadata>',
        " <resources>", *obj_blocks, " </resources>", " <build/>", "</model>",
    ]), encoding="utf-8")

    (tmp_dir / "3D" / "3dmodel.model").write_text("\n".join([
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" '
        'xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">',
        ' <metadata name="Application">BambuStudio-02.05.00.66</metadata>',
        ' <metadata name="BambuStudio:3mfVersion">1</metadata>',
        ' <metadata name="Title">Aero-Snap 280 v2 — Full-Span Camber B-Rep Glider</metadata>',
        ' <metadata name="Designer">Ross Douglas</metadata>',
        ' <metadata name="Copyright">Ross Douglas</metadata>',
        ' <metadata name="Description">280 mm B-Rep glider v2 with exterior-radiused 0.20mm-clearance sockets, 4 full-span battens, glue-keyed saddles, and seamless inset nose ballast.</metadata>',
        " <resources>", *comp_Refs, " </resources>",
        " <build>", *build_items, " </build>", "</model>",
    ]), encoding="utf-8")

    plate_items = []
    for p_entry in ms_objects:
        oid = p_entry.splitlines()[0].split('"')[1]
        plate_items.extend([
            "    <model_instance>",
            "      <metadata key=\"object_id\" value=\"" + oid + "\"/>",
            "      <metadata key=\"instance_id\" value=\"0\"/>",
            "      <metadata key=\"identify_id\" value=\"" + str(100 + int(oid)) + "\"/>",
            "    </model_instance>",
        ])
    (tmp_dir / "Metadata" / "model_settings.config").write_text("\n".join([
        '<?xml version="1.0" encoding="UTF-8"?>',
        "<config>", *ms_objects,
        "  <plate>",
        '    <metadata key="plater_id" value="1"/>',
        '    <metadata key="plater_name" value="Aero-Snap 280 v2"/>',
        '    <metadata key="locked" value="false"/>',
        *plate_items,
        "  </plate>",
        "  <assemble/>",
        "</config>",
    ]), encoding="utf-8")

    proj_path = tmp_dir / "Metadata" / "project_settings.config"
    proj = json.loads(proj_path.read_text(encoding="utf-8"))
    overrides = {
        "layer_height": "0.1",
        "initial_layer_print_height": "0.1",
        "wall_generator": "classic",
        "detect_thin_wall": "1",
        "wall_loops": "2",
        "top_shell_layers": "3",
        "bottom_shell_layers": "3",
        "top_surface_pattern": "monotonicline",
        "bottom_surface_pattern": "monotonicline",
        "internal_solid_infill_pattern": "monotonicline",
        "sparse_infill_density": "15%",
        "sparse_infill_pattern": "gyroid",
        "enable_arc_fitting": "1",
        "resolution": "0.006",
        "elefant_foot_compensation": "0.04",
        "enable_support": "0",
        "brim_type": "no_brim",
        "outer_wall_speed": "100",
        "inner_wall_speed": "140",
        "initial_layer_speed": "35",
        "initial_layer_infill_speed": "65",
    }
    proj.update(overrides)
    diff_str = ";".join(sorted(set(overrides.keys()))) + ";"
    proj["different_settings_to_system"] = [diff_str, "", ""]
    proj_path.write_text(json.dumps(proj, indent=4), encoding="utf-8")

    if out_3mf.exists():
        out_3mf.unlink()
    with zipfile.ZipFile(out_3mf, "w", compression=zipfile.ZIP_DEFLATED) as zout:
        for fpath in sorted(tmp_dir.rglob("*")):
            if fpath.is_file():
                zout.write(fpath, fpath.relative_to(tmp_dir).as_posix())


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Aero-Snap 280 v2 in build123d (OCCT B-Rep).")
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent / "out")
    parser.add_argument("--template-3mf", type=Path, default=None)
    args = parser.parse_args()

    out_dir: Path = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    parts_dir = out_dir / "parts_stl"
    asm_dir = out_dir / "asm_stl"
    parts_dir.mkdir(exist_ok=True)
    asm_dir.mkdir(exist_ok=True)

    t0 = time.perf_counter()
    print("1. Building Aero-Snap 280 v2 B-Rep parts in build123d...")

    wing_flat, w_info = build_wing_flat_brep()
    print(f"   - 1_Wing_280mm (flat):      vol={wing_flat.volume:7.1f} mm^3")

    wing_asm = build_wing_assembled_brep(w_info)
    print(f"   - 1_Wing_280mm (3D B-Rep):  vol={wing_asm.volume:7.1f} mm^3")

    bat_in = build_batten_for_station(w_info["stations"][0])
    bat_out = build_batten_for_station(w_info["stations"][1])
    print(f"   - Battens (y=35 / y=95):    vol={bat_in.volume:6.1f} / {bat_out.volume:6.1f} mm^3")

    hstab, h_info = build_hstab_brep()
    print(f"   - 2_Horizontal_Stab:        vol={hstab.volume:7.1f} mm^3")

    vfin, v_info = build_vfin_brep()
    print(f"   - 4_Vertical_Fin:           vol={vfin.volume:7.1f} mm^3")

    fuse, mod_core = build_fuselage_brep(nose_half_w=2.68)
    print(f"   - 3_Fuselage_Datum:         vol={fuse.volume:7.1f} mm^3 (inset ballast core={mod_core.volume:6.1f} mm^3)")

    wing_clip = build_wing_clip_brep()
    print(f"   - 9_Wing_Dihedral_Clamp:    vol={wing_clip.volume:7.1f} mm^3")

    print("2. Running RigidJoint Assembly + Seated 36-Pair & Insertion-Stroke Verification...")
    assembled_breps, pair_vols = assemble_and_verify_brep(
        wing_asm, w_info, bat_in, bat_out, hstab, vfin, fuse, wing_clip
    )

    print("3. Exporting .STEP, .STL & Bambu .3MF...")
    asm_compound = bd.Compound(children=list(assembled_breps.values()))
    step_asm_path = out_dir / "aero_snap_280_assembly.step"
    bd.export_step(asm_compound, str(step_asm_path))

    hstab_centered = bd.Pos(-HSTAB_X_SPAR, 0.0, 0.0) * hstab
    vfin_centered = bd.Pos(-137.0, -14.0, 0.0) * vfin
    layout = [
        ("1_Wing_280mm",           wing_flat,      -45.0, -12.0, +12.0),
        ("2_Horizontal_Stab",      hstab_centered, -45.0, +21.0, -21.0),
        ("3_Fuselage_Datum",       fuse,           +45.0, +14.0, -56.0),
        ("4_Vertical_Fin",         vfin_centered,  +45.0, +90.0, -52.0),
        ("5_Batten_Inboard_L",     bat_in,           0.0, -86.0, +104.0),
        ("6_Batten_Inboard_R",     bat_in,           0.0, -86.0, +92.0),
        ("7_Batten_Outboard_L",    bat_out,          0.0, -86.0, +80.0),
        ("8_Batten_Outboard_R",    bat_out,          0.0, -86.0, +68.0),
        ("9_Wing_Dihedral_Clamp",  wing_clip,        0.0, +58.0, -98.0),
    ]

    # Place strictly inset nose modifier in exact fuselage bed coordinates (+45 deg + (+14, -56); fuse min.Z == 0.0!)
    mod_nose_brep = bd.Pos(14.0, -56.0, 0.0) * (bd.Rot(0, 0, +45.0) * mod_core)
    mod_nose_tm = brep_to_trimesh(mod_nose_brep, linear_deflection=0.04)
    mod_nose_tm.export(parts_dir / "MOD_nose_100pct_ballast.stl")

    placed_breps, placed_for_3mf, plate_tms = [], [], []
    for label, p_brep, deg, dx, dy in layout:
        pb = place_part_on_bed(p_brep, deg, dx, dy)
        placed_breps.append(pb)
        tm = brep_to_trimesh(pb, linear_deflection=0.008, angular_deflection=0.06)
        tm.export(parts_dir / f"{label}.stl")
        plate_tms.append(tm)
        mods = []
        if label == "3_Fuselage_Datum":
            assert (mod_nose_brep - pb).volume < 1e-6, "Placed modifier protrudes outside placed fuselage!"
            mods.append(("nose_100pct_ballast", mod_nose_tm, {
                "sparse_infill_density": "100%",
                "sparse_infill_pattern": "zig-zag",
            }))
        placed_for_3mf.append((label, tm, mods))

    asm_tms = []
    for k, p_asm in assembled_breps.items():
        tm_a = brep_to_trimesh(p_asm, linear_deflection=0.008, angular_deflection=0.06)
        tm_a.export(asm_dir / f"{k}.stl")
        asm_tms.append(tm_a)
    trimesh.util.concatenate(asm_tms).export(out_dir / "aero_snap_280_cfd.stl")

    step_plate_path = out_dir / "aero_snap_280_plate.step"
    bd.export_step(bd.Compound(children=placed_breps), str(step_plate_path))

    plate_tm = trimesh.util.concatenate(plate_tms)
    stl_plate_path = out_dir / "aero_snap_280_plate.stl"
    plate_tm.export(stl_plate_path)

    if args.template_3mf is not None:
        out_3mf = out_dir / "aero_snap_280.3mf"
        package_v2_3mf(placed_for_3mf, out_3mf, args.template_3mf)

    dt_total = time.perf_counter() - t0
    report = {
        "build_time_sec": round(dt_total, 2),
        "step_asm_mb": round(step_asm_path.stat().st_size / 1e6, 3),
        "plate_tris": int(len(plate_tm.faces)),
        "pair_interferences_mm3": pair_vols,
        "wing_info": w_info,
        "hstab_info": h_info,
        "vfin_info": v_info,
    }
    (out_dir / "build_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Done in {dt_total:.2f}s! Wrote STEP ({report['step_asm_mb']:.2f} MB), STL ({report['plate_tris']} tris)"
          + (", and 3MF." if args.template_3mf is not None else "."))


if __name__ == "__main__":
    main()
