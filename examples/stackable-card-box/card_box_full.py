#!/usr/bin/env python3
"""Parametric Full Stackable Fine-Honeycomb Card Box Generator (v1 — Production).

Uses the physically validated v3 single-V tolerances on Bambu Lab A1 (0.4 mm nozzle, PLA, 0.20 mm):
- Lid dovetail: 0.12 mm perpendicular clearance, dead-flush 2.40 mm Z (exact 0.20 mm layer multiple),
  2.40 mm outward 45 deg cornice flare creating a flat bearing shelf with zero cavity intrusion.
- Lid XY compliant detent: 0.80 mm bevel-following nub on 11.5 mm beam (0.85 mm rim pocket).
- Base stacking dovetail: 0.15 mm standalone, twin recessed channels, opposite-direction stop.
- Base XY compliant center-island travel latch: 10.5 mm Layer-1 flat beam, 0.65 mm nub,
  freed roof window, snapping into 0.70 mm pockets on the lid's inner rail walls.
- Uniform true regular hexagons (HEX_R = 3.8 mm, HEX_RIB = 1.45 mm) on ALL surfaces:
  full-height sides, front/back walls, lid (center + wings), and bottom floor (center + wings).
"""

from __future__ import annotations

import argparse
import math
import pathlib
import struct
import numpy as np
import manifold3d as m3d


# --- Deck Presets (card_w, card_l, internal_card_h) in mm ---
PRESETS: dict[str, tuple[float, float, float]] = {
    "monopoly-deal": (57.0, 88.0, 37.0),  # Measured 57x88x35 mm (cards + rules) + 2 mm headroom
    "uno":           (57.0, 88.0, 37.0),  # 108 Bridge cards (~34 mm) + rules
    "skipbo":        (57.0, 88.0, 55.0),  # 162 Bridge cards (~52 mm)
    "bridge-single": (57.0, 88.0, 20.0),  # 54-card Bridge deck (~17 mm)
    "poker-single":  (63.0, 88.0, 20.0),  # 54-card Poker deck (~17 mm)
    "poker-double":  (63.0, 88.0, 38.0),  # 108-card Poker game
}

# --- Proven v3 Single-V Mechanical Parameters (mm) ---
WALL_T = 1.65          # 4 Classic walls at 0.42/0.45 mm, h=0.20 mm
CORNER_W = 4.0         # Slim protective corner pillar width
CORNER_CH = 1.8        # 45 deg outer corner chamfer

# Lid dovetail + XY compliant detent
LID_CLEARANCE = 0.12   # Proven single-V tight/smooth perpendicular clearance
LID_SLOT_H = 2.40      # Female 45 deg dovetail groove height (dead-flush with LID_T = 2.40!)
LID_T = 2.40           # Flush lid thickness (exact 12 layers -> zero rim-rounding stack drift!)
RIM_FLARE = 2.40       # 45 deg outward side-wall cornice below lid groove:
                       # gives 58.60 mm clear vertical drop-in opening for 57 mm cards
                       # AND forms a flat 2.40 mm bearing ledge with ZERO card-cavity intrusion!
SPRING_W = 1.22        # 3 longitudinal Classic strands
SPRING_SLOT_W = 1.05   # Relief slot width

# Shared center twin-rail stacking interface (works across Bridge & Poker widths!)
STACK_CLEARANCE = 0.15 # Proven v3 standalone perpendicular clearance
STACK_RAIL_H = 1.80    # Slim male 45 deg stacking rail on top of lid
STACK_GROOVE_H = 2.00  # Recessed female 45 deg groove in flat Z=0 base
BASE_TOTAL_H = 3.20    # Total base height (2.00 mm groove + 1.20 mm solid card floor)
RAIL_IN_X = 9.60       # Inner vertical face of male rail cheek (19.2 mm center window)
RAIL_BOT_X = 11.60     # Outer X of male rail at z = LID_T
RAIL_TOP_X = RAIL_BOT_X + STACK_RAIL_H  # 13.40 mm (exact 45.000 deg)

# Uniform Regular Honeycomb across ALL surfaces (sides, front, back, lid, bottom!)
HEX_R = 3.8
HEX_RIB = 1.45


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
    pts = _ensure_ccw([(x, -z) for (x, z) in poly_xz])
    cs = m3d.CrossSection([pts])
    return m3d.Manifold.extrude(cs, y1 - y0).rotate([-90.0, 0.0, 0.0]).translate([0.0, y0, 0.0])


def extrude_x(poly_yz: list[tuple[float, float]], x0: float, x1: float) -> m3d.Manifold:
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
    """Diamond prism sheared parallel to x(z) = sgn * (x_at_z0 + slope_dx_dz * (z - z0))."""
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
    base = extrude_z(poly_xy, 0.0, z1 - z0)
    sh = sgn * slope_dx_dz
    return base.transform([
        [1.0, 0.0, sh, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, z0],
    ])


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


def regular_hex_holes_2d(
    u0: float, u1: float, v0: float, v1: float,
    r_hex: float = HEX_R, rib: float = HEX_RIB,
    min_area_frac: float = 0.55,
) -> list[list[tuple[float, float]]]:
    """Generate uniform pointy-top regular hexagons clipped inside [u0, u1] x [v0, v1].
    Using min_area_frac=0.55 keeps clean hexagons and avoids tiny sharp slivers near borders.
    """
    if u1 <= u0 + 1.0 or v1 <= v0 + 1.0:
        return []
    r_hole = r_hex - rib / math.sqrt(3.0)
    if r_hole <= 0.6:
        return []
    dx = math.sqrt(3.0) * r_hex
    dy = 1.5 * r_hex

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
            if u + r_hole < u0 or u - r_hole > u1 or v + r_hole < v0 or v - r_hole > v1:
                continue
            hex_pts = [
                (u + r_hole * math.cos(math.radians(90 + 60 * k)),
                 v + r_hole * math.sin(math.radians(90 + 60 * k)))
                for k in range(6)
            ]
            cell_cs = m3d.CrossSection([hex_pts])
            inter = cell_cs ^ clip_cs
            if inter.area() >= min_area_frac * cell_cs.area():
                for p in inter.to_polygons():
                    if len(p) >= 3:
                        polys.append([(float(pt[0]), float(pt[1])) for pt in p])
    return polys


def shared_datums(outer_l: float) -> dict[str, float]:
    """Single source of truth for all seated Y coordinates across full box body and lid."""
    l_half = 0.5 * outer_l
    rim_stop_y = -l_half + WALL_T               # Inner face of solid back wall = rear lid stop
    lid_y0 = rim_stop_y + 0.20                  # Seated lid rear edge (0.20 mm stop play)
    lid_y1 = l_half                             # Seated lid front edge (flush with +Y rim)
    lid_detent_y = lid_y1 - 6.0                 # Lid detent near +Y opening
    rail_y0 = lid_y0 + 3.0                      # Stacking rail start (-Y)
    rail_y1 = lid_y1 - 3.0                      # Stacking rail end (+Y)
    base_stop_y = rail_y0 - 0.25                # Base -Y stop meets rail_y0 (0.25 mm play)
    stack_detent_y = rail_y0 + 7.5              # Stacking latch clicks home right at -Y stop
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


def make_full_box_body(card_w: float, card_l: float, card_h: float) -> m3d.Manifold:
    """Complete stackable Fine-Honeycomb card box body:
    - Flat Z=0 perimeter feet + center island with twin recessed 45 deg stacking channels
    - Freed Layer-1 flat XY compliant center-island stacking latches (0.40 mm deflection/side)
    - Uniform HEX_R=3.8 regular honeycomb on bottom floor (center + outer wings)
    - Full-height uniform HEX_R=3.8 regular honeycomb on left, right, front, and back walls
    - 2.40 mm outward 45 deg cornice creating a flat lid bearing shelf (zero cavity intrusion)
    - Exact 45.000 deg female lid dovetail groove + 0.85 mm bevel-following detent pockets
    """
    inner_w = card_w + 1.6
    inner_l = card_l + 2.0
    w_half = 0.5 * inner_w + WALL_T
    w_rim = w_half + RIM_FLARE
    outer_l = inner_l + 2.0 * WALL_T
    d = shared_datums(outer_l)
    l_half = d["l_half"]

    inner_x = w_half - WALL_T
    rim_inner_x = w_rim - WALL_T
    inner_y_back = -l_half + WALL_T
    inner_y_front = l_half - WALL_T

    # Total height: base floor + full unobstructed card_h + lid groove
    z_groove_bot = BASE_TOTAL_H + card_h
    z_flare_bot = z_groove_bot - RIM_FLARE
    height = z_groove_bot + LID_SLOT_H

    # 1. Outer chamfered shell with exact 45 deg support-free side-wall cornice flare
    lower_shell = extrude_z(chamfered_rect_poly(w_half, l_half, CORNER_CH), 0.0, z_flare_bot)
    flare_shell = m3d.Manifold.hull(
        extrude_z(chamfered_rect_poly(w_half, l_half, CORNER_CH), z_flare_bot - 0.05, z_flare_bot + 0.05)
        + extrude_z(chamfered_rect_poly(w_rim, l_half, CORNER_CH), z_groove_bot - 0.05, z_groove_bot + 0.05)
    )
    upper_shell = extrude_z(chamfered_rect_poly(w_rim, l_half, CORNER_CH), z_groove_bot, height)
    outer = lower_shell + flare_shell + upper_shell

    # 2. Full rectangular card cavity (57.4 x 89.0 x 37.0 mm — ZERO ledge intrusion!)
    # The outward rim flare naturally creates a flat 2.40 mm lid bearing shelf at z = z_groove_bot!
    cavity = box_solid(-inner_x, inner_y_back, BASE_TOTAL_H, inner_x, inner_y_front, z_groove_bot + 0.05)

    # 3. Exact 45.000 deg female lid dovetail groove (open at +Y, rear stop at inner back wall)
    # Top opening = 2 * (rim_inner_x - LID_SLOT_H) = 57.20 mm -> 56 mm deck drops straight in!
    eps = 0.05
    top_open_x = rim_inner_x - LID_SLOT_H
    groove_cut = extrude_y(
        [
            (-rim_inner_x, z_groove_bot),
            (rim_inner_x, z_groove_bot),
            (top_open_x - eps, height + eps),
            (-top_open_x + eps, height + eps),
        ],
        d["rim_stop_y"],
        l_half + 1.0,
    )

    # 4. Bevel-following female lid detent pockets (snug zero-deadband fit!)
    # Shift pocket -0.35 mm toward rear stop and match steepness (half_y=1.65, depth=0.72)
    # so the seated nub (half_y=1.50, effective protrusion 0.63 mm) sits right against the
    # +Y opening ramp with <0.3 mm play instead of ~2 mm free travel in an oversized V-trough.
    z_p0 = z_groove_bot + 0.30
    z_p1 = height - 0.25
    x_face_at_zp0 = rim_inner_x - 0.30
    rim_pocket_y = d["lid_detent_y"] - 0.35
    dimple_l = make_bevel_diamond(-1.0, x_face_at_zp0, -1.0, rim_pocket_y, 0.40, 0.72, 1.65, z_p0, z_p1)
    dimple_r = make_bevel_diamond(+1.0, x_face_at_zp0, -1.0, rim_pocket_y, 0.40, 0.72, 1.65, z_p0, z_p1)

    # 5. Twin recessed 45 deg female stacking channels in flat Z=0 base (OPEN at +Y, STOP at -Y)
    dx_s = STACK_CLEARANCE * math.sqrt(2.0)
    ch_in_x = RAIL_IN_X - 0.25   # 9.35 mm
    g_bot_x = RAIL_BOT_X + dx_s
    g_top_x = RAIL_BOT_X + STACK_GROOVE_H + dx_s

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

    part = outer - cavity - groove_cut - dimple_l - dimple_r - groove_l - groove_r

    # 6. Freed Layer-1 flat XY compliant stacking latch beams on +-X edges of the center island
    sdet_y = d["stack_detent_y"]
    sbeam_len = 10.5
    sroot_y = sdet_y + sbeam_len
    stip_y1 = sdet_y - 2.4
    stip_y0 = stip_y1 - 1.0
    root_r = 0.5 * SPRING_SLOT_W

    for sgn in (-1.0, 1.0):
        xo = sgn * (ch_in_x - SPRING_W)
        xi = sgn * (ch_in_x - SPRING_W - SPRING_SLOT_W)
        lslot = box_solid(min(xi, xo), stip_y0, -0.2, max(xi, xo), sroot_y, BASE_TOTAL_H + 0.2)
        rpts = [
            (sgn * (ch_in_x - SPRING_W - root_r) + root_r * math.cos(2 * math.pi * k / 16),
             sroot_y + root_r * math.sin(2 * math.pi * k / 16))
            for k in range(16)
        ]
        rcyl = extrude_z(rpts, -0.2, BASE_TOTAL_H + 0.2)
        tcut = box_solid(
            min(xi, sgn * (ch_in_x + 0.3)),
            stip_y0,
            -0.2,
            max(xi, sgn * (ch_in_x + 0.3)),
            stip_y1,
            BASE_TOTAL_H + 0.2,
        )
        # Open the channel roof over the active spring so the cantilever is 100% free!
        roof_cut = box_solid(
            min(sgn * ch_in_x, sgn * g_top_x),
            stip_y0,
            STACK_GROOVE_H - 0.05,
            max(sgn * ch_in_x, sgn * g_top_x),
            sroot_y,
            BASE_TOTAL_H + 0.2,
        )
        snub = make_bevel_diamond(sgn, ch_in_x, 0.0, sdet_y, 0.35, 0.65, 1.45, 0.0, 1.60)
        part = (part - lslot - rcyl - tcut - roof_cut) + snub

    # 7. Uniform HEX_R=3.8 regular honeycomb on BOTTOM FLOOR (flat Z=0, zero overhang!)
    #    a) Center island ahead of spring roots (sroot_y + 1.8 .. inner_y_front - 1.4)
    #    b) Both outer wings outside the stacking channels (g_top_x + 1.2 .. inner_x - 1.2)
    bot_holes = regular_hex_holes_2d(
        -(ch_in_x - 1.1), ch_in_x - 1.1,
        sroot_y + 1.8, inner_y_front - 1.4,
    )
    wing_b_in = g_top_x + 1.2
    wing_b_out = inner_x - 1.2
    if wing_b_out - wing_b_in >= 5.0:
        for sgn in (-1.0, 1.0):
            u0, u1 = sorted([sgn * wing_b_in, sgn * wing_b_out])
            bot_holes.extend(regular_hex_holes_2d(u0, u1, inner_y_back + 1.4, inner_y_front - 1.4))
    if bot_holes:
        bot_cuts = m3d.Manifold.batch_boolean(
            [extrude_z(p, -0.5, BASE_TOTAL_H + 0.5) for p in bot_holes], m3d.OpType.Add
        )
        part = part - bot_cuts

    # 8. Full-height uniform HEX_R=3.8 regular honeycomb on ALL FOUR WALLS!
    z_hex_lo = BASE_TOTAL_H + 1.4
    z_hex_hi_side = z_flare_bot - 1.2
    z_hex_hi_end = z_groove_bot - 1.6

    # Left & Right side walls (through +-X)
    side_holes = regular_hex_holes_2d(-l_half + CORNER_W, l_half - CORNER_W, z_hex_lo, z_hex_hi_side)
    if side_holes:
        scuts = m3d.Manifold.batch_boolean(
            [extrude_x(p, -w_rim - 1.0, w_rim + 1.0) for p in side_holes], m3d.OpType.Add
        )
        part = part - scuts

    # Front (+Y) & Back (-Y) end walls (through +-Y, below z_groove_bot)
    end_holes = regular_hex_holes_2d(-w_half + CORNER_W, w_half - CORNER_W, z_hex_lo, z_hex_hi_end)
    if end_holes:
        ecuts = m3d.Manifold.batch_boolean(
            [extrude_y(p, -l_half - 1.0, l_half + 1.0) for p in end_holes], m3d.OpType.Add
        )
        part = part - ecuts

    return part


def make_full_lid(card_w: float, card_l: float) -> m3d.Manifold:
    """Complete flush slide-lid (proven single-V 0.12 mm clearance):
    - Exact 45.000 deg beveled outer edges
    - 11.5 mm bevel-following XY compliant spring beams + 0.80 mm detent nubs
    - Slim 1.80 mm twin-cheek 45 deg male stacking rails with 0.70 mm inner vertical latch pockets
    - Uniform HEX_R=3.8 regular honeycomb across center window AND both outer wings!
    """
    inner_w = card_w + 1.6
    inner_l = card_l + 2.0
    w_half = 0.5 * inner_w + WALL_T
    w_rim = w_half + RIM_FLARE
    outer_l = inner_l + 2.0 * WALL_T
    d = shared_datums(outer_l)

    inner_x = w_rim - WALL_T
    dx = LID_CLEARANCE * math.sqrt(2.0)

    x_bot = inner_x - dx
    x_top = (inner_x - LID_T) - dx
    lid_poly = [(-x_bot, 0.0), (x_bot, 0.0), (x_top, LID_T), (-x_top, LID_T)]
    lid = extrude_y(lid_poly, d["lid_y0"], d["lid_y1"])

    det_y = d["lid_detent_y"]
    beam_len = 11.5
    slot_y0 = det_y - beam_len
    tip_y0 = det_y + 2.7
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

        z_n0 = 0.35
        z_n1 = LID_T - 0.35
        x_lid_at_zn0 = x_bot - z_n0
        nub = make_bevel_diamond(sgn, x_lid_at_zn0, -1.0, det_y, 0.35, 0.80, 1.50, z_n0, z_n1)

        lid = (lid - slot - root_cyl - tip_cut) + nub

    # Twin-cheek 45 deg male stacking rail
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

    # Inner vertical rail pockets receiving the base stacking latch (snug zero-deadband fit!)
    stack_pocket_y = d["stack_detent_y"] + 0.35
    sp_l = make_bevel_diamond(-1.0, RAIL_IN_X, 0.0, stack_pocket_y, 0.40, 0.58, 1.55, LID_T, LID_T + STACK_RAIL_H + 0.10)
    sp_r = make_bevel_diamond(+1.0, RAIL_IN_X, 0.0, stack_pocket_y, 0.40, 0.58, 1.55, LID_T, LID_T + STACK_RAIL_H + 0.10)
    lid = lid - sp_l - sp_r

    # Uniform HEX_R=3.8 regular honeycomb across center window AND both outer wings!
    lid_holes = regular_hex_holes_2d(
        -RAIL_IN_X + 0.6, RAIL_IN_X - 0.6,
        d["lid_y0"] + 2.0, d["lid_y1"] - 2.0,
    )
    wing_in_x = RAIL_TOP_X + 0.8
    wing_out_x = x_top - SPRING_W - SPRING_SLOT_W - 1.2
    if wing_out_x - wing_in_x >= 5.0:
        for sgn in (-1.0, 1.0):
            u0, u1 = sorted([sgn * wing_in_x, sgn * wing_out_x])
            lid_holes.extend(regular_hex_holes_2d(u0, u1, d["lid_y0"] + 2.0, d["lid_y1"] - 2.0))
    if lid_holes:
        lcuts = m3d.Manifold.batch_boolean(
            [extrude_z(p, -0.5, LID_T + 0.5) for p in lid_holes], m3d.OpType.Add
        )
        lid = lid - lcuts

    return lid


def write_binary_stl(manifold: m3d.Manifold, path: pathlib.Path) -> tuple[int, int]:
    mesh = manifold.to_mesh()
    verts = np.asarray(mesh.vert_properties, dtype=np.float32)[:, :3]
    tris = np.asarray(mesh.tri_verts, dtype=np.int32)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(b"Parametric Card Box Full STL v1".ljust(80, b"\x00"))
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
    ap = argparse.ArgumentParser(description="Generate full stackable Fine-Honeycomb card box + lid.")
    ap.add_argument("--preset", choices=sorted(PRESETS.keys()), default="monopoly-deal")
    ap.add_argument("--card-w", type=float, default=None)
    ap.add_argument("--card-l", type=float, default=None)
    ap.add_argument("--card-h", type=float, default=None)
    ap.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("out_full_box"))
    args = ap.parse_args()

    cw, cl, ch = PRESETS[args.preset]
    if args.card_w is not None:
        cw = args.card_w
    if args.card_l is not None:
        cl = args.card_l
    if args.card_h is not None:
        ch = args.card_h

    body = make_full_box_body(cw, cl, ch)
    lid = make_full_lid(cw, cl)

    parts = {"box_body": body, "box_lid": lid}
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, mf in parts.items():
        bb = mf.bounding_box()
        mf = mf.translate([0.0, 0.0, -bb[2]])
        parts[name] = mf
        nv, nt = write_binary_stl(mf, args.out_dir / f"{args.preset}_{name}.stl")
        bb2 = mf.bounding_box()
        print(
            f"{name:12s}: verts={nv:5d} tris={nt:5d} "
            f"vol={mf.volume():.1f} mm^3 "
            f"size=({bb2[3]-bb2[0]:.2f} x {bb2[4]-bb2[1]:.2f} x {bb2[5]-bb2[2]:.2f} mm) "
            f"genus={mf.genus()} status={mf.status()}"
        )

    # Combined bed plate (body on left, lid on right, 10 mm gap)
    b_bb = parts["box_body"].bounding_box()
    l_bb = parts["box_lid"].bounding_box()
    bw = b_bb[3] - b_bb[0]
    lw = l_bb[3] - l_bb[0]
    gap = 10.0
    plate = (
        parts["box_body"].translate([-0.5 * (lw + gap), 0.0, 0.0])
        + parts["box_lid"].translate([0.5 * (bw + gap), 0.0, 0.0])
    )
    bb_p = plate.bounding_box()
    plate = plate.translate([0.0, 0.0, -bb_p[2]])
    write_binary_stl(plate, args.out_dir / f"{args.preset}_plate.stl")
    print(f"Combined plate written to {args.out_dir / f'{args.preset}_plate.stl'}")


if __name__ == "__main__":
    main()
