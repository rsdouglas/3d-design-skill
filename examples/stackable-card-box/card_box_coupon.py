#!/usr/bin/env python3
"""Parametric Fine-Honeycomb Stackable Card Box & Fit-Test Coupon Generator (v3).

Built for Bambu Lab A1 (0.4 mm nozzle, standard PLA, 0.20 mm layer height, support-free).
v3 tunes tolerances from physical v2 coupon feedback:
- Lid dovetail tightened to 0.12 mm (1 notch) & 0.15 mm (2 notches), 0.10 mm Z recess.
- Lid XY compliant detent bumped to 0.80 mm horizontal nub on an 11.5 mm beam (~0.60 mm
  deflection per side, <0.9% PLA strain) for a crisp, audible click.
- Base stacking dovetail tightened to 0.15 mm standalone (~0.22 mm assembled) +
  Layer-1 flat XY compliant center-island stacking latch (0.40 mm deflection per side)
  snapping into pockets on the inner vertical walls of the lid's male rails.
"""

from __future__ import annotations

import argparse
import math
import pathlib
import struct
import numpy as np
import manifold3d as m3d


# --- Core Shared Parameters (mm) ---
WALL_T = 1.65          # 4 Classic walls at 0.42/0.45 mm, h=0.20 mm (W4 = 1.611 mm)
CORNER_W = 4.0         # Slim protective corner pillar width
CORNER_CH = 1.8        # 45 deg outer corner chamfer

# Top lid dovetail interface
LID_SLOT_H = 2.50      # Female 45 deg dovetail groove height
LID_T = 2.40           # Flush lid thickness (0.10 mm Z recess under top lip)
LEDGE_W = 1.30         # Inward lower bearing shelf establishing exact lid Z datum (45 deg underside)
SPRING_W = 1.22        # 3 longitudinal Classic strands (outer + gap/inner + outer at 0.40 mm pitch)
SPRING_SLOT_W = 1.05   # Relief slot width (plenty of clearance for 0.60 mm spring deflection)

# Shared center twin-rail stacking interface (identical for Bridge 60.7 mm and Poker 67.7 mm!)
STACK_RAIL_H = 1.80    # Slim male 45 deg stacking rail on top of lid
STACK_GROOVE_H = 2.00  # Recessed female 45 deg groove in flat Z=0 base
BASE_TOTAL_H = 3.20    # Total base height (2.00 mm groove + 1.20 mm solid card floor)
RAIL_IN_X = 9.60       # Inner vertical face of male rail cheek (19.2 mm open center window)
RAIL_BOT_X = 11.60     # Outer X of male rail at z = LID_T
RAIL_TOP_X = RAIL_BOT_X + STACK_RAIL_H  # 13.40 mm at z = LID_T + STACK_RAIL_H (exact 45 deg)

# Fine Honeycomb parameters (true regular hexagons — short ~2.9 mm roofs print cleanly on A1)
HEX_R = 3.8
HEX_RIB = 1.45
HEX_Z_STRETCH = 1.0


def box_solid(x0: float, y0: float, z0: float, x1: float, y1: float, z1: float) -> m3d.Manifold:
    sx, sy, sz = x1 - x0, y1 - y0, z1 - z0
    if sx <= 0 or sy <= 0 or sz <= 0:
        return m3d.Manifold()
    return m3d.Manifold.cube([sx, sy, sz], center=False).translate([x0, y0, z0])


def _ensure_ccw(pts: list[tuple[float, float]]) -> list[tuple[float, float]]:
    area = sum(
        pts[i][0] * pts[(i + 1) % len(pts)][1] - pts[(i + 1) % len(pts)][0] * pts[i][1]
        for i in range(len(pts))
    )
    return list(reversed(pts)) if area < 0 else pts


def extrude_z(poly: list[tuple[float, float]], z0: float, z1: float) -> m3d.Manifold:
    cs = m3d.CrossSection([_ensure_ccw(poly)])
    return m3d.Manifold.extrude(cs, z1 - z0).translate([0.0, 0.0, z0])


def extrude_y(poly_xz: list[tuple[float, float]], y0: float, y1: float) -> m3d.Manifold:
    """Extrude a 2D (x, z) polygon along +Y from y0 to y1."""
    pts = _ensure_ccw([(x, -z) for (x, z) in poly_xz])
    cs = m3d.CrossSection([pts])
    return m3d.Manifold.extrude(cs, y1 - y0).rotate([-90.0, 0.0, 0.0]).translate([0.0, y0, 0.0])


def extrude_x(poly_yz: list[tuple[float, float]], x0: float, x1: float) -> m3d.Manifold:
    """Extrude a 2D (y, z) polygon along +X from x0 to x1."""
    pts = _ensure_ccw([(-z, y) for (y, z) in poly_yz])
    cs = m3d.CrossSection([pts])
    return m3d.Manifold.extrude(cs, x1 - x0).rotate([0.0, 90.0, 0.0]).translate([x0, 0.0, 0.0])


def make_bevel_diamond(
    sgn: float,
    x_at_z0: float,
    slope_dx_dz: float,
    y_center: float,
    half_x_in: float,
    half_x_out: float,
    half_y: float,
    z0: float,
    z1: float,
) -> m3d.Manifold:
    """Create a 3D prism whose XY cross-section is a diamond that SHEARS parallel
    to an inclined face x(z) = sgn * (x_at_z0 + slope_dx_dz * (z - z0)).
    Set slope_dx_dz = 0.0 for vertical faces.
    """
    if sgn > 0:
        poly_xy = [
            (x_at_z0 - half_x_in, y_center),
            (x_at_z0, y_center - half_y),
            (x_at_z0 + half_x_out, y_center),
            (x_at_z0, y_center + half_y),
        ]
    else:
        poly_xy = [
            (-x_at_z0 - half_x_out, y_center),
            (-x_at_z0, y_center - half_y),
            (-x_at_z0 + half_x_in, y_center),
            (-x_at_z0, y_center + half_y),
        ]
    dz = z1 - z0
    base = extrude_z(poly_xy, 0.0, dz)
    sh = sgn * slope_dx_dz
    mat = [
        [1.0, 0.0, sh, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, z0],
    ]
    return base.transform(mat)


def chamfered_rect_poly(w_half: float, l_half: float, ch: float) -> list[tuple[float, float]]:
    return [
        (-w_half + ch, -l_half),
        (w_half - ch, -l_half),
        (w_half, -l_half + ch),
        (w_half, l_half - ch),
        (w_half - ch, l_half),
        (-w_half + ch, l_half),
        (-w_half, l_half - ch),
        (-w_half, -l_half + ch),
    ]


def pointy_hex_holes_2d(
    u0: float, u1: float, v0: float, v1: float, r_hex: float, rib: float, v_stretch: float = 1.0
) -> list[list[tuple[float, float]]]:
    """Generate pointy-top hex cutout polygons clipped cleanly inside [u0, u1] x [v0, v1]."""
    r_hole = r_hex - rib / math.sqrt(3.0)
    if r_hole <= 0.6:
        return []
    dx = math.sqrt(3.0) * r_hex
    dy = 1.5 * r_hex * v_stretch

    uc = 0.5 * (u0 + u1)
    vc = 0.5 * (v0 + v1)
    nu = int(math.ceil((u1 - u0) / dx)) + 2
    nv = int(math.ceil((v1 - v0) / dy)) + 2

    clip_cs = m3d.CrossSection([[(u0, v0), (u1, v0), (u1, v1), (u0, v1)]])
    polys: list[list[tuple[float, float]]] = []
    for iv in range(-nv, nv + 1):
        v = vc + iv * dy
        u_off = (iv % 2) * (0.5 * dx)
        for iu in range(-nu, nu + 1):
            u = uc + iu * dx + u_off
            if u + r_hole < u0 or u - r_hole > u1 or v + r_hole * v_stretch < v0 or v - r_hole * v_stretch > v1:
                continue
            hex_pts = [
                (u + r_hole * math.cos(math.radians(90 + 60 * k)),
                 v + r_hole * v_stretch * math.sin(math.radians(90 + 60 * k)))
                for k in range(6)
            ]
            cell_cs = m3d.CrossSection([hex_pts])
            inter = cell_cs ^ clip_cs
            if inter.area() >= 0.48 * cell_cs.area():
                for p in inter.to_polygons():
                    if len(p) >= 3:
                        polys.append([(float(pt[0]), float(pt[1])) for pt in p])
    return polys


def shared_datums(slice_len: float) -> dict[str, float]:
    """Single source of truth for all seated Y coordinates across rim, lid, and base."""
    l_half = 0.5 * slice_len
    rim_stop_y = -l_half + WALL_T + 0.35        # Rear solid stop face of lid groove
    lid_y0 = rim_stop_y + 0.20                  # Seated lid rear edge (0.20 mm stop play)
    lid_y1 = l_half                             # Seated lid front edge (flush with +Y rim)
    lid_detent_y = lid_y1 - 5.2                 # Shared Y center of lid nub & rim pocket
    # Stacking rail runs on top of lid; base slides ON from -Y -> +Y (groove OPEN at +Y, STOP at -Y!)
    rail_y0 = lid_y0 + 1.8
    rail_y1 = lid_y1 - 1.8
    base_stop_y = rail_y0 - 0.25                # Base -Y rear stop meets rail_y0 with 0.25 mm play
    stack_detent_y = rail_y0 + 5.5              # Shared Y center of base stacking spring nub & lid rail pocket
    return {
        "l_half": l_half,
        "rim_stop_y": rim_stop_y,
        "lid_y0": lid_y0,
        "lid_y1": lid_y1,
        "lid_detent_y": lid_detent_y,
        "rail_y0": rail_y0,
        "rail_y1": rail_y1,
        "base_stop_y": base_stop_y,
        "stack_detent_y": stack_detent_y,
    }


def make_top_rim_slice(w_half: float, slice_len: float = 26.0, height: float = 16.0) -> m3d.Manifold:
    """Box top rim test slice with 1.30 mm lower bearing ledge, exact 45.000 deg groove,
    and 0.85 mm deep bevel-following detent pockets."""
    d = shared_datums(slice_len)
    l_half = d["l_half"]
    inner_x = w_half - WALL_T
    inner_y_back = -l_half + WALL_T
    z_groove_bot = height - LID_SLOT_H
    ledge_in_x = inner_x - LEDGE_W

    outer = extrude_z(chamfered_rect_poly(w_half, l_half, CORNER_CH), 0.0, height)

    cavity_xz = [
        (-inner_x, 1.4),
        (inner_x, 1.4),
        (inner_x, z_groove_bot - LEDGE_W),
        (ledge_in_x, z_groove_bot),
        (-ledge_in_x, z_groove_bot),
        (-inner_x, z_groove_bot - LEDGE_W),
    ]
    cavity = extrude_y(cavity_xz, inner_y_back, l_half + 1.0)
    center_floor_cut = box_solid(-inner_x + 3.0, inner_y_back + 3.0, -1.0, inner_x - 3.0, l_half + 1.0, 2.0)

    eps = 0.05
    top_open_x = inner_x - LID_SLOT_H
    groove_cut = extrude_y(
        [
            (-inner_x, z_groove_bot),
            (inner_x, z_groove_bot),
            (top_open_x - eps, height + eps),
            (-top_open_x + eps, height + eps),
        ],
        d["rim_stop_y"],
        l_half + 1.0,
    )

    # Bevel-following female detent pockets (0.85 mm horizontal depth, min outer wall = 1.10 mm!)
    z_p0 = z_groove_bot + 0.30
    z_p1 = height - 0.25
    x_face_at_zp0 = inner_x - 0.30
    dimple_l = make_bevel_diamond(-1.0, x_face_at_zp0, -1.0, d["lid_detent_y"], 0.40, 0.85, 2.3, z_p0, z_p1)
    dimple_r = make_bevel_diamond(+1.0, x_face_at_zp0, -1.0, d["lid_detent_y"], 0.40, 0.85, 2.3, z_p0, z_p1)

    part = outer - cavity - center_floor_cut - groove_cut - dimple_l - dimple_r

    z_hex_hi = z_groove_bot - LEDGE_W - 1.2
    side_holes = pointy_hex_holes_2d(-l_half + CORNER_W, l_half - CORNER_W, 2.4, z_hex_hi, HEX_R, HEX_RIB, HEX_Z_STRETCH)
    if side_holes:
        cuts = m3d.Manifold.batch_boolean([extrude_x(p, -w_half - 1.0, w_half + 1.0) for p in side_holes], m3d.OpType.Add)
        part = part - cuts

    back_holes = pointy_hex_holes_2d(-w_half + CORNER_W, w_half - CORNER_W, 2.4, z_hex_hi, HEX_R, HEX_RIB, HEX_Z_STRETCH)
    if back_holes:
        bcuts = m3d.Manifold.batch_boolean([extrude_y(p, -l_half - 1.0, inner_y_back + 1.0) for p in back_holes], m3d.OpType.Add)
        part = part - bcuts

    return part


def make_lid_slice(w_half: float, perp_clearance: float, notch_count: int, slice_len: float = 26.0) -> m3d.Manifold:
    """Flush slide-lid test slice:
    - Exact 45.000 deg beveled outer edges (0.12 or 0.15 mm perpendicular clearance)
    - 11.5 mm bevel-following XY compliant spring beams + 0.80 mm detent nubs (~0.60 mm deflection!)
    - Slim 1.80 mm twin-cheek 45 deg male stacking rail with inner vertical detent pockets
    - Functional front V-notch clearance markers (1 = 0.12 mm tight, 2 = 0.15 mm smooth)
    """
    d = shared_datums(slice_len)
    inner_x = w_half - WALL_T
    dx = perp_clearance * math.sqrt(2.0)

    x_bot = inner_x - dx
    x_top = (inner_x - LID_T) - dx
    lid_poly = [(-x_bot, 0.0), (x_bot, 0.0), (x_top, LID_T), (-x_top, LID_T)]
    lid = extrude_y(lid_poly, d["lid_y0"], d["lid_y1"])

    det_y = d["lid_detent_y"]
    beam_len = 11.5
    slot_y0 = det_y - beam_len
    tip_y0 = det_y + 2.7     # nub ends at det_y + 2.0 -> 0.7 mm clear before tip cut!
    tip_y1 = tip_y0 + 1.0
    eps = 0.20

    for sgn in (-1.0, 1.0):
        xo_lo = sgn * (x_bot + eps - SPRING_W)
        xi_lo = sgn * (x_bot + eps - SPRING_W - SPRING_SLOT_W)
        xo_hi = sgn * (x_bot - (LID_T + eps) - SPRING_W)
        xi_hi = sgn * (x_bot - (LID_T + eps) - SPRING_W - SPRING_SLOT_W)
        slot_xz = [(xi_lo, -eps), (xo_lo, -eps), (xo_hi, LID_T + eps), (xi_hi, LID_T + eps)]
        slot = extrude_y(slot_xz, slot_y0, tip_y1)

        root_r = 0.5 * SPRING_SLOT_W
        root_pts = [
            (sgn * (x_bot - SPRING_W - root_r) + root_r * math.cos(2 * math.pi * k / 16),
             slot_y0 + root_r * math.sin(2 * math.pi * k / 16))
            for k in range(16)
        ]
        root_cyl = extrude_z(root_pts, -eps, LID_T + eps).transform([
            [1.0, 0.0, -sgn * 1.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ])

        tip_cut = box_solid(
            min(sgn * (x_top - SPRING_W - SPRING_SLOT_W), sgn * (x_bot + 1.0)),
            tip_y0,
            -eps,
            max(sgn * (x_top - SPRING_W - SPRING_SLOT_W), sgn * (x_bot + 1.0)),
            tip_y1,
            LID_T + eps,
        )

        # Bevel-following 0.80 mm detent nub (uniform 0.80 mm horizontal protrusion at EVERY Z!)
        z_n0 = 0.35
        z_n1 = LID_T - 0.35
        x_lid_at_zn0 = x_bot - z_n0
        nub = make_bevel_diamond(sgn, x_lid_at_zn0, -1.0, det_y, 0.35, 0.80, 2.0, z_n0, z_n1)

        lid = (lid - slot - root_cyl - tip_cut) + nub

    # Slim 1.80 mm twin-cheek 45 deg male stacking rail on top of lid (exact 45.000 deg!)
    embed = 0.10
    rail_l = extrude_y(
        [
            (-(RAIL_BOT_X - embed), LID_T - embed),
            (-RAIL_IN_X, LID_T - embed),
            (-RAIL_IN_X, LID_T + STACK_RAIL_H),
            (-RAIL_TOP_X, LID_T + STACK_RAIL_H),
        ],
        d["rail_y0"],
        d["rail_y1"],
    )
    rail_r = extrude_y(
        [
            (RAIL_IN_X, LID_T - embed),
            (RAIL_BOT_X - embed, LID_T - embed),
            (RAIL_TOP_X, LID_T + STACK_RAIL_H),
            (RAIL_IN_X, LID_T + STACK_RAIL_H),
        ],
        d["rail_y0"],
        d["rail_y1"],
    )
    lid = lid + rail_l + rail_r

    # Vertical detent pockets on the inner vertical faces (x = +-RAIL_IN_X) of the male rails
    # Receives the bottom base's center-island compliant stacking latch (0.70 mm deep, zero overhang!)
    sp_l = make_bevel_diamond(-1.0, RAIL_IN_X, 0.0, d["stack_detent_y"], 0.40, 0.70, 2.1, LID_T, LID_T + STACK_RAIL_H + 0.10)
    sp_r = make_bevel_diamond(+1.0, RAIL_IN_X, 0.0, d["stack_detent_y"], 0.40, 0.70, 2.1, LID_T, LID_T + STACK_RAIL_H + 0.10)
    lid = lid - sp_l - sp_r

    # Fine Honeycomb across the lid: center window right up to the rails (leaving 0.7 mm border
    # around the inner rail pockets) + outer wings between rails and spring relief slots!
    lid_holes = pointy_hex_holes_2d(
        -RAIL_IN_X + 0.6, RAIL_IN_X - 0.6,
        d["lid_y0"] + 1.6, d["lid_y1"] - 2.0,
        3.4, 1.35, 1.0,
    )
    wing_in_x = RAIL_TOP_X + 1.0
    wing_out_x = x_top - SPRING_W - SPRING_SLOT_W - 1.2
    if wing_out_x - wing_in_x >= 4.0:
        for sgn in (-1.0, 1.0):
            u0, u1 = sorted([sgn * wing_in_x, sgn * wing_out_x])
            lid_holes.extend(pointy_hex_holes_2d(u0, u1, d["lid_y0"] + 1.6, d["lid_y1"] - 2.0, 3.4, 1.35, 1.0))
    if lid_holes:
        lcuts = m3d.Manifold.batch_boolean([extrude_z(p, -0.5, LID_T + 0.5) for p in lid_holes], m3d.OpType.Add)
        lid = lid - lcuts

    # Functional front V-notch clearance markers on +Y edge (1 = 0.12 mm tight, 2 = 0.15 mm smooth)
    for k in range(notch_count):
        nx = (k - 0.5 * (notch_count - 1)) * 4.5
        vnotch = extrude_z(
            [(nx - 1.1, d["lid_y1"] + 0.2), (nx, d["lid_y1"] - 1.3), (nx + 1.1, d["lid_y1"] + 0.2)],
            -0.2,
            LID_T + 0.2,
        )
        lid = lid - vnotch

    return lid


def make_bottom_base_slice(w_half: float, stack_clearance: float = 0.15, slice_len: float = 26.0, height: float = 9.0) -> m3d.Manifold:
    """Box bottom base test slice:
    - Dead-flat Z=0 outer perimeter feet AND central Z=0 bearing island!
    - Twin recessed 45 deg female stacking channels (0.15 mm standalone / ~0.22 mm assembled)
    - Opposite-direction stop: OPEN at +Y, STOP at -Y
    - Layer-1 flat XY compliant stacking latch beams on both sides of the center island
      (10.5 mm long, 1.22 mm wide, full-floor vertical slots = ZERO overhangs, 0.65 mm nub ->
       0.40 mm real deflection per side into the lid rail inner pockets!).
    """
    d = shared_datums(slice_len)
    l_half = d["l_half"]
    inner_x = w_half - WALL_T
    dx = stack_clearance * math.sqrt(2.0)

    outer = extrude_z(chamfered_rect_poly(w_half, l_half, CORNER_CH), 0.0, height)
    cavity = box_solid(-inner_x, -l_half + WALL_T, BASE_TOTAL_H, inner_x, l_half - WALL_T, height + 1.0)

    eps = 0.05
    ch_in_x = RAIL_IN_X - 0.25   # 9.35 mm (0.25 mm gap to lid rail inner face 9.60 mm)
    g_bot_x = RAIL_BOT_X + dx
    g_top_x = RAIL_BOT_X + STACK_GROOVE_H + dx

    slot_l_xz = [
        (-(g_bot_x - eps), -eps),
        (-ch_in_x, -eps),
        (-ch_in_x, STACK_GROOVE_H),
        (-g_top_x, STACK_GROOVE_H),
    ]
    slot_r_xz = [
        (ch_in_x, -eps),
        (g_bot_x - eps, -eps),
        (g_top_x, STACK_GROOVE_H),
        (ch_in_x, STACK_GROOVE_H),
    ]
    groove_l = extrude_y(slot_l_xz, d["base_stop_y"], l_half + 1.0)
    groove_r = extrude_y(slot_r_xz, d["base_stop_y"], l_half + 1.0)

    base = outer - cavity - groove_l - groove_r

    # Layer-1 flat XY compliant stacking latch beams on +-X edges of the center island!
    # Full vertical cut through BASE_TOTAL_H (0 .. 3.20 mm) so the beam flexes freely with ZERO overhangs.
    sdet_y = d["stack_detent_y"]
    sbeam_len = 10.5
    sroot_y = sdet_y + sbeam_len
    stip_y1 = sdet_y - 2.4       # nub ends at sdet_y - 1.8 -> 0.6 mm clear before tip cut!
    stip_y0 = stip_y1 - 1.0      # clears base_stop_y by >2.0 mm!
    root_r = 0.5 * SPRING_SLOT_W

    for sgn in (-1.0, 1.0):
        xo = sgn * (ch_in_x - SPRING_W)
        xi = sgn * (ch_in_x - SPRING_W - SPRING_SLOT_W)
        # Longitudinal relief slot through full floor thickness
        lslot = box_solid(min(xi, xo), stip_y0, -0.2, max(xi, xo), sroot_y, BASE_TOTAL_H + 0.2)
        # Rounded stress-relief root at +Y
        rpts = [
            (sgn * (ch_in_x - SPRING_W - root_r) + root_r * math.cos(2 * math.pi * k / 16),
             sroot_y + root_r * math.sin(2 * math.pi * k / 16))
            for k in range(16)
        ]
        rcyl = extrude_z(rpts, -0.2, BASE_TOTAL_H + 0.2)
        # Transverse free-tip cut at -Y reaching into the channel (x = ch_in_x)
        tcut = box_solid(
            min(xi, sgn * (ch_in_x + 0.3)),
            stip_y0,
            -0.2,
            max(xi, sgn * (ch_in_x + 0.3)),
            stip_y1,
            BASE_TOTAL_H + 0.2,
        )
        # Open the channel roof above the active spring length so the outward face of the
        # cantilever is 100% free (never fused to the Z=2.00..3.20 card floor roof!).
        roof_cut = box_solid(
            min(sgn * ch_in_x, sgn * g_top_x),
            stip_y0,
            STACK_GROOVE_H - 0.05,
            max(sgn * ch_in_x, sgn * g_top_x),
            sroot_y,
            BASE_TOTAL_H + 0.2,
        )
        # Vertical 0.65 mm detent nub starting right on Z=0 (ZERO floating start!) up to z=1.60 mm
        snub = make_bevel_diamond(sgn, ch_in_x, 0.0, sdet_y, 0.35, 0.65, 1.8, 0.0, 1.60)
        base = (base - lslot - rcyl - tcut - roof_cut) + snub

    return base


def write_binary_stl(manifold: m3d.Manifold, path: pathlib.Path) -> tuple[int, int]:
    mesh = manifold.to_mesh()
    verts = np.asarray(mesh.vert_properties, dtype=np.float32)[:, :3]
    tris = np.asarray(mesh.tri_verts, dtype=np.int32)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(b"Parametric Card Box STL v3".ljust(80, b"\x00"))
        f.write(struct.pack("<I", len(tris)))
        v0 = verts[tris[:, 0]]
        v1 = verts[tris[:, 1]]
        v2 = verts[tris[:, 2]]
        norms = np.cross(v1 - v0, v2 - v0)
        nlen = np.linalg.norm(norms, axis=1, keepdims=True)
        norms = np.divide(norms, np.where(nlen > 1e-12, nlen, 1.0))
        buf = bytearray(len(tris) * 50)
        for i in range(len(tris)):
            struct.pack_into(
                "<12fH",
                buf,
                i * 50,
                float(norms[i, 0]), float(norms[i, 1]), float(norms[i, 2]),
                float(v0[i, 0]), float(v0[i, 1]), float(v0[i, 2]),
                float(v1[i, 0]), float(v1[i, 1]), float(v1[i, 2]),
                float(v2[i, 0]), float(v2[i, 1]), float(v2[i, 2]),
                0,
            )
        f.write(buf)
    return len(verts), len(tris)


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate stackable Fine-Honeycomb card box STLs (v3).")
    ap.add_argument("--cards", choices=["bridge", "poker"], default="bridge")
    ap.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("out_coupon_v3"))
    args = ap.parse_args()

    card_w = 56.0 if args.cards == "bridge" else 63.0
    w_half = 0.5 * (card_w + 1.4) + WALL_T  # 30.35 mm for Bridge (60.7 mm outer)

    parts = {
        "box_top_rim": make_top_rim_slice(w_half),
        "lid_012_tight": make_lid_slice(w_half, perp_clearance=0.12, notch_count=1),
        "lid_015_smooth": make_lid_slice(w_half, perp_clearance=0.15, notch_count=2),
        "box_bottom_base": make_bottom_base_slice(w_half, stack_clearance=0.15),
    }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, mf in parts.items():
        bb = mf.bounding_box()
        mf = mf.translate([0.0, 0.0, -bb[2]])
        parts[name] = mf
        nv, nt = write_binary_stl(mf, args.out_dir / f"{name}.stl")
        bb2 = mf.bounding_box()
        print(
            f"{name:16s}: verts={nv:5d} tris={nt:5d} "
            f"vol={mf.volume():.1f} mm^3 "
            f"size=({bb2[3]-bb2[0]:.2f} x {bb2[4]-bb2[1]:.2f} x {bb2[5]-bb2[2]:.2f} mm) "
            f"genus={mf.genus()} status={mf.status()}"
        )

    plate = (
        parts["box_top_rim"].translate([-38.0, 19.0, 0.0])
        + parts["box_bottom_base"].translate([38.0, 19.0, 0.0])
        + parts["lid_012_tight"].translate([-38.0, -19.0, 0.0])
        + parts["lid_015_smooth"].translate([38.0, -19.0, 0.0])
    )
    bb_p = plate.bounding_box()
    plate = plate.translate([0.0, 0.0, -bb_p[2]])
    write_binary_stl(plate, args.out_dir / "fit_test_plate.stl")
    print(f"Combined plate written to {args.out_dir / 'fit_test_plate.stl'}")


if __name__ == "__main__":
    main()
