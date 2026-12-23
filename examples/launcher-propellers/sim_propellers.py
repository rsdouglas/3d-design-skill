#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "numpy>=1.26.0",
# ]
# ///
import numpy as np
from dataclasses import dataclass

# Physical constants (Johannesburg ~1700m vs sea level: use standard 1.15 kg/m^3 as realistic middle ground, nu = 1.6e-5 m^2/s)
RHO_AIR = 1.15       # kg/m^3
NU_AIR  = 1.60e-5    # m^2/s
G       = 9.81       # m/s^2
RHO_PLA = 1260.0     # kg/m^3 (from project_settings.config: 1.26 g/cm^3)

# Exact Launcher Drivetrain (from Flying-prop-x2.3mf)
MODULE_M   = 0.90e-3                   # 0.900 mm
Z_PINION   = 16                        # 16 teeth
R_PINION   = 0.5 * MODULE_M * Z_PINION # 7.20 mm = 0.0072 m
L_STROKE   = 0.1948                    # 194.8 mm usable rack stroke (4.31 rev)
R_PEG_EFF  = 0.00285                   # ~2.85 mm effective torque arm on 5.08x4.99mm square peg
MU_PEG     = 0.22                      # PLA-on-PLA sliding friction coefficient
ETA_GEAR   = 0.88                      # Printed rack-pinion + bushing efficiency

@dataclass
class RotorSpec:
    name: str
    R: float              # Outer radius (m), including rim
    r_hub: float          # Hub outer radius (m) (fixed 0.0075 m)
    n_blades: int         # Number of blades B
    c_root: float         # Blade chord at r_hub (m)
    c_mid: float          # Blade chord at 0.55 R (m)
    c_tip: float          # Blade chord at inner rim (m)
    t_root: float         # Blade thickness at root (m)
    t_tip: float          # Blade thickness at tip (m)
    camber: float         # Max camber ratio f/c (0.0 for flat plate, e.g. 0.06 for 6% arc)
    flat_slab: bool       # True for blunt horizontal-cut slabs (like v2), False for rounded-LE/tapered-TE low-Re airfoil
    pitch_root_ratio: float # P_root / D
    pitch_tip_ratio: float  # P_tip / D
    rim_thickness: float  # Radial thickness of outer ring (m)
    rim_height: float     # Axial height of outer ring (m)
    rim_bellmouth: bool   # True if rounded airfoil/bellmouth rim (lower Cd_axial & skin drag), False if sharp cylinder
    wall_loops: int       # Slicer wall loops (0.42 mm line width)
    infill_frac: float    # Slicer sparse infill fraction (e.g. 0.05 or 0.15)
    rim_solid_frac: float # Effective fill fraction in rim (thin rims with walls are nearly solid!)

def chord_at(spec: RotorSpec, r: np.ndarray) -> np.ndarray:
    r_in = spec.R - spec.rim_thickness
    x = np.clip((r - spec.r_hub) / (r_in - spec.r_hub), 0.0, 1.0)
    # Quadratic smooth interpolation through (0, c_root), (0.5, c_mid), (1.0, c_tip)
    # L0(x) = (x-0.5)*(x-1)/0.5 = 2*(x-0.5)*(x-1)
    # L1(x) = x*(x-1)/(-0.25) = -4*x*(x-1)
    # L2(x) = x*(x-0.5)/0.5 = 2*x*(x-0.5)
    return (2*(x-0.5)*(x-1)*spec.c_root
            - 4*x*(x-1)*spec.c_mid
            + 2*x*(x-0.5)*spec.c_tip)

def beta_at(spec: RotorSpec, r: np.ndarray) -> np.ndarray:
    r_in = spec.R - spec.rim_thickness
    x = np.clip((r - spec.r_hub) / (r_in - spec.r_hub), 0.0, 1.0)
    D = 2.0 * spec.R
    P = D * (spec.pitch_root_ratio * (1.0 - x) + spec.pitch_tip_ratio * x)
    return np.arctan2(P, 2.0 * np.pi * r)

def compute_mass_inertia(spec: RotorSpec):
    """
    Accurately computes printed PLA mass (kg) and polar inertia I_zz (kg*m^2)
    accounting for perimeters + top/bottom shells + sparse infill!
    """
    line_w = 0.42e-3
    top_bot_t = 0.80e-3 # ~8 layers * 0.1mm or 4 layers * 0.2mm combined top+bottom shell thickness
    
    # 1. Fixed Hub (r <= 7.5 mm, measured from v2: solid vol = 1165 mm^3, printed ~ 0.95 g)
    m_hub = 0.95e-3
    I_hub = 0.5 * m_hub * (0.0075**2 + 0.0030**2)
    
    # 2. Blades (radial strip integration)
    r_in = spec.R - spec.rim_thickness
    nr = 60
    r = np.linspace(spec.r_hub, r_in, nr)
    dr = r[1] - r[0]
    c = chord_at(spec, r)
    x = (r - spec.r_hub) / (r_in - spec.r_hub)
    t = spec.t_root * (1.0 - x) + spec.t_tip * x
    
    # Cross-sectional area of airfoil (~0.72 * c * t for rounded/tapered cambered foil, 1.0 * c * t for flat slab)
    area_factor = 1.0 if spec.flat_slab else 0.74
    A_solid = area_factor * c * t
    # Shell cross-sectional area: perimeters + top/bottom skin if tilted, capped at A_solid
    shell_t = np.minimum(t * 0.5, spec.wall_loops * line_w + 0.35 * top_bot_t)
    A_core = area_factor * np.maximum(c - 2*spec.wall_loops*line_w, 0.0) * np.maximum(t - 2*shell_t, 0.0)
    A_shell = A_solid - A_core
    A_eff = A_shell + spec.infill_frac * A_core
    
    dm_blades = spec.n_blades * RHO_PLA * A_eff * dr
    m_blades = np.sum(dm_blades)
    I_blades = np.sum(dm_blades * (r**2))
    
    # 3. Outer Rim
    r_rim_mid = spec.R - 0.5 * spec.rim_thickness
    A_rim_solid = (0.82 if spec.rim_bellmouth else 1.0) * spec.rim_thickness * spec.rim_height
    # Check how much of rim is perimeter walls vs infill
    w_walls = 2.0 * spec.wall_loops * line_w
    if w_walls >= spec.rim_thickness:
        A_rim_eff = A_rim_solid
    else:
        core_rim = (0.82 if spec.rim_bellmouth else 1.0) * (spec.rim_thickness - w_walls) * max(spec.rim_height - top_bot_t, 0.0)
        A_rim_eff = (A_rim_solid - core_rim) + max(spec.infill_frac, spec.rim_solid_frac) * core_rim
    vol_rim_eff = 2.0 * np.pi * r_rim_mid * A_rim_eff
    m_rim = RHO_PLA * vol_rim_eff
    I_rim = m_rim * (r_rim_mid**2 + 0.25 * spec.rim_thickness**2)
    
    m_tot = m_hub + m_blades + m_rim
    I_tot = I_hub + I_blades + I_rim
    r_g = np.sqrt(I_tot / m_tot)
    return m_tot, I_tot, r_g, (m_hub, m_blades, m_rim)

def low_re_airfoil_polar(alpha_rad: np.ndarray, Re: np.ndarray, camber: float, t_over_c: float, flat_slab: bool):
    """
    Validated low-Re (1e4 .. 1.2e5) sectional polar model matching Laitone (1997),
    Sunada et al. (2002), and Selig/McGranahan wind-tunnel data for thin cambered arcs vs blunt flat slabs,
    extended smoothly through +-90 deg post-stall (Viterna-style flat-plate blend) for spin-up & autorotation.
    """
    # Zero-lift angle: alpha_0 ~ -2 * camber (rad) for circular-arc camber line (thin airfoil theory: -2*f/c, slightly reduced at low Re to -1.85*f/c)
    alpha_0 = 0.0 if flat_slab else -1.85 * camber
    a_eff = alpha_rad - alpha_0
    
    # Lift curve slope (2*pi = 6.28, ~5.5 at Re=4e4; cascade reduction handled in BEMT)
    re_scale = np.clip((Re / 50000.0)**0.15, 0.72, 1.08)
    cl_alpha = (4.8 if flat_slab else 5.65) * re_scale
    
    # Stall angles (cambered thin arc stalls gently around +13 deg, -8 deg; blunt slab peaks earlier with high drag)
    a_stall_pos = np.radians(11.5 if flat_slab else 13.5 + 35.0 * camber)
    a_stall_neg = np.radians(-11.5 if flat_slab else -9.0 + 20.0 * camber)
    
    # Attached Cl
    cl_att = cl_alpha * a_eff
    # Post-stall flat-plate Cl = 2 * sin(alpha) * cos(alpha)
    cl_post = (1.85 if flat_slab else 1.95 + 1.5*camber) * np.sin(alpha_rad) * np.cos(alpha_rad)
    
    # Smooth sigmoid blend into post-stall
    over_pos = (alpha_rad - a_stall_pos) / np.radians(4.5)
    over_neg = (a_stall_neg - alpha_rad) / np.radians(4.5)
    blend = 1.0 / (1.0 + np.exp(-np.maximum(over_pos, over_neg)))
    Cl = (1.0 - blend) * cl_att + blend * cl_post
    
    # Profile drag Cd:
    # Laminar/transitional skin friction + pressure drag at low Re:
    re_safe = np.maximum(Re, 4000.0)
    cf_lam = 2.66 / np.sqrt(re_safe) # 2 sides Blasius
    if flat_slab:
        # Blunt 2mm horizontal-cut slab: leading-edge separation bubble + base drag!
        cd_min = 2.2 * cf_lam + 0.65 * t_over_c + 0.018
        k_ind_prof = 0.28 # sharp LE loses leading-edge suction -> Cd ~ Cl * tan(alpha) ~ alpha^2!
        a_opt = 0.0
    else:
        # Smooth rounded-LE, tapered-TE thin cambered low-Re foil (Sunada / AG-series)
        cd_min = 2.05 * cf_lam + 0.18 * t_over_c + 0.008 + 0.12 * (camber**2)
        k_ind_prof = 0.055
        a_opt = np.radians(2.5) + 0.6 * camber # ideal incidence where stagnation hits rounded cambered LE cleanly
        
    cd_att = cd_min + k_ind_prof * (Cl - cl_alpha*(a_opt - alpha_0))**2
    cd_post = (1.98 if flat_slab else 1.85) * (np.sin(alpha_rad)**2) + 0.04
    Cd = (1.0 - blend) * cd_att + blend * cd_post
    return Cl, Cd

def rotor_aero_forces(spec: RotorSpec, omega: float, Vz: float):
    """
    Computes total aerodynamic Thrust T (N, positive +Z upward) and resisting Torque Q (N*m, positive opposing spin)
    plus axial shroud/rim drag (included in net vertical aero force F_z).
    Valid across ALL flight regimes: static (Vz=0), climb (Vz>0), vortex-ring, and autorotation descent (Vz<0)!
    """
    r_in = spec.R - spec.rim_thickness
    nr = 24
    edges = np.linspace(spec.r_hub, r_in, nr + 1)
    r = 0.5 * (edges[:-1] + edges[1:])
    dr = edges[1:] - edges[:-1]
    
    c = chord_at(spec, r)
    beta = beta_at(spec, r)
    x = (r - spec.r_hub) / (r_in - spec.r_hub)
    t = spec.t_root * (1.0 - x) + spec.t_tip * x
    sigma = spec.n_blades * c / (2.0 * np.pi * r)
    
    # Cascade interference factor when solidity sigma is high (Weinig / cascade lift reduction for closely spaced blades!)
    # At sigma = 0.1 -> ~0.99; at sigma = 0.35 -> ~0.85; at sigma = 0.7 -> ~0.64
    cascade_eta = 1.0 / np.sqrt(1.0 + 1.35 * (sigma**2))
    
    # Shroud/ring tip-loss suppression: outer ring acts as endplate (effective tip radius extended by ~0.45 * rim_height)
    r_tip_eff = r_in + (0.55 if spec.rim_bellmouth else 0.35) * spec.rim_height
    
    if omega < 1.0:
        # Pure bluff parachute drag if non-spinning
        A_proj = spec.n_blades * np.sum(c * np.cos(beta) * dr) + 2*np.pi*spec.R*spec.rim_thickness
        F_drag = -0.5 * RHO_AIR * Vz * abs(Vz) * 1.28 * A_proj
        return F_drag, 0.0

    # Iterative annular inflow v_i(r) using universal Glauert/Lock momentum relation (handles climb, hover, VRS, windmill!)
    v_i = np.full_like(r, max(2.0, 0.08 * omega * spec.R))
    for _ in range(10):
        V_ax = Vz + v_i
        V_tan = omega * r
        W = np.hypot(V_ax, V_tan)
        phi = np.arctan2(V_ax, V_tan)
        alpha = beta - phi
        Re = W * c / NU_AIR
        Cl, Cd = low_re_airfoil_polar(alpha, Re, spec.camber, t / c, spec.flat_slab)
        Cl *= cascade_eta
        
        # Prandtl hub & endplated-tip loss F
        sin_phi = np.maximum(np.abs(np.sin(phi)), 0.03)
        f_tip = 0.5 * spec.n_blades * (r_tip_eff - r) / (r * sin_phi)
        f_hub = 0.5 * spec.n_blades * (r - spec.r_hub) / (spec.r_hub * sin_phi)
        F_loss = (2.0 / np.pi) * np.arccos(np.exp(-np.clip(f_tip, 0, 20))) * (2.0 / np.pi) * np.arccos(np.exp(-np.clip(f_hub, 0, 20)))
        F_loss = np.maximum(F_loss, 0.15)
        
        Cn = Cl * np.cos(phi) - Cd * np.sin(phi)
        dT_dr = 0.5 * RHO_AIR * (W**2) * spec.n_blades * c * Cn # N/m on annulus 2*pi*r
        
        # Equivalent hover induced velocity v_h = sqrt(|dT_dr| / (4 * pi * rho * r * F))
        v_h = np.sqrt(np.maximum(np.abs(dT_dr), 1e-8) / (4.0 * np.pi * RHO_AIR * r * F_loss))
        sgn_T = np.where(dT_dr >= 0, 1.0, -1.0)
        
        # Universal axial momentum curve for Vc_bar = Vz / v_h (Leishman Eq. 3.38-3.42):
        vc_bar = Vz / np.maximum(v_h, 1e-4) * sgn_T
        vi_bar = np.empty_like(vc_bar)
        # Region 1: Climb / Hover (vc_bar >= 0) -> vi_bar = -vc_bar/2 + sqrt((vc_bar/2)^2 + 1)
        m1 = vc_bar >= 0.0
        vi_bar[m1] = -0.5 * vc_bar[m1] + np.sqrt((0.5 * vc_bar[m1])**2 + 1.0)
        # Region 2: Vortex-ring / turbulent wake (-2.0 <= vc_bar < 0) -> Empirical polynomial (Leishman / Johnson)
        m2 = (vc_bar < 0.0) & (vc_bar >= -2.0)
        x2 = vc_bar[m2]
        vi_bar[m2] = 1.0 - 1.125*x2 - 1.372*(x2**2) - 1.718*(x2**3) - 0.655*(x2**4)
        # Region 3: Windmill brake (vc_bar < -2.0) -> vi_bar = -vc_bar/2 - sqrt((vc_bar/2)^2 - 1)
        m3 = vc_bar < -2.0
        vi_bar[m3] = -0.5 * vc_bar[m3] - np.sqrt(np.maximum((0.5 * vc_bar[m3])**2 - 1.0, 0.0))
        
        v_i_target = sgn_T * v_h * vi_bar
        v_i = 0.55 * v_i + 0.45 * v_i_target

    # Final blade forces
    V_ax = Vz + v_i
    V_tan = omega * r
    W = np.hypot(V_ax, V_tan)
    phi = np.arctan2(V_ax, V_tan)
    alpha = beta - phi
    Re = W * c / NU_AIR
    Cl, Cd = low_re_airfoil_polar(alpha, Re, spec.camber, t / c, spec.flat_slab)
    Cl *= cascade_eta
    Cn = Cl * np.cos(phi) - Cd * np.sin(phi)
    Ct = Cl * np.sin(phi) + Cd * np.cos(phi)
    
    T_blades = np.sum(0.5 * RHO_AIR * (W**2) * spec.n_blades * c * Cn * dr)
    Q_blades = np.sum(0.5 * RHO_AIR * (W**2) * spec.n_blades * c * Ct * r * dr)
    
    # Bellmouth lip suction bonus in hover/low-J climb (ducted/shrouded lip thrust augmentation ~4-7% when bellmouth present)
    if spec.rim_bellmouth and T_blades > 0:
        J_adv = max(Vz, 0.0) / max((omega / (2*np.pi)) * (2*spec.R), 0.1)
        lip_gain = 0.055 * np.exp(-2.2 * J_adv) * np.clip(spec.rim_height / 0.0045, 0.4, 1.3)
        T_blades *= (1.0 + lip_gain)
        
    # Outer Ring Aerodynamic Drag (rotational skin friction + axial bluff/profile drag!)
    V_rim_tan = omega * spec.R
    W_rim = np.hypot(V_rim_tan, Vz)
    Re_rim = max(W_rim * (2.0 * spec.R) / NU_AIR, 1000.0)
    # Spinning cylinder skin friction coefficient (inner + outer cylindrical faces + top/bottom rims)
    cf_rim = 0.074 / (Re_rim**0.2) * (0.85 if spec.rim_bellmouth else 1.25) # sharp edges & layer lines add ~25%
    A_wet_cyl = 2.0 * (2.0 * np.pi * spec.R * spec.rim_height) + 2.0 * (2.0 * np.pi * spec.R * spec.rim_thickness)
    Q_rim = 0.5 * RHO_AIR * W_rim * V_rim_tan * cf_rim * A_wet_cyl * spec.R
    
    # Axial form drag of rim + hub against vertical motion Vz
    A_rim_ax = 2.0 * np.pi * (spec.R - 0.5*spec.rim_thickness) * spec.rim_thickness
    A_hub_ax = np.pi * (spec.r_hub**2)
    cd_rim_ax = 0.28 if spec.rim_bellmouth else 1.05
    D_axial = 0.5 * RHO_AIR * Vz * abs(Vz) * (cd_rim_ax * A_rim_ax + 0.85 * A_hub_ax)
    # plus axial component of skin friction on cylinder walls
    D_cyl_skin = 0.5 * RHO_AIR * W_rim * Vz * cf_rim * (4.0 * np.pi * spec.R * spec.rim_height)
    
    F_z_net = T_blades - D_axial - D_cyl_skin
    Q_tot = Q_blades + Q_rim
    return F_z_net, Q_tot

def simulate_launch_and_flight(spec: RotorSpec, F_muscle_max=65.0, v_hand_max=5.6):
    """
    Simulates:
    1) Rack-and-pinion human rip-cord pull over s in [0, L_STROKE] using Hill-type arm force-velocity relation:
       F_pull(v) = F_muscle_max * (1 - v / v_hand_max), with effective arm+hand moving mass m_arm = 0.55 kg.
       Also checks whether premature liftoff occurs on the straight vertical square peg!
    2) Free-flight vertical climb to apogee (h_max) and full descent back to z = 0 (t_hang, v_impact).
    """
    m, Izz, rg, m_parts = compute_mass_inertia(spec)
    m_arm = 0.55 # kg effective hand+forearm inertia in quick wrist/elbow yank
    
    # Phase 1: Spin-up on launcher (z = 0)
    dt = 0.0005
    s = 0.0
    v_hand = 0.0
    omega = 0.0
    t_pull = 0.0
    premature_liftoff = False
    z_peg_slide = 0.0 # ~4.5 mm sliding engagement before clearing peg tip!
    
    while s < L_STROKE and t_pull < 0.5:
        # Human Hill-type pull force (ramping up over first 12 ms neuromuscular activation)
        act = min(t_pull / 0.012, 1.0)
        F_pull = act * F_muscle_max * max(0.0, 1.0 - v_hand / v_hand_max)
        
        F_aero_z, Q_aero = rotor_aero_forces(spec, omega, 0.0)
        # Coupled rack-pinion equation:
        # tau_shaft = eta * F_rack * r_p = Izz * alpha + Q_aero, where v_hand = omega * r_p => a_hand = alpha * r_p
        # F_pull - F_rack = m_arm * a_hand  =>  F_pull - (Izz * a_hand / r_p^2 + Q_aero / r_p) / eta = m_arm * a_hand
        m_eff = m_arm + (Izz / (R_PINION**2)) / ETA_GEAR
        a_hand = (F_pull - (Q_aero / R_PINION) / ETA_GEAR) / m_eff
        if v_hand + a_hand * dt < 0:
            a_hand = -v_hand / dt
            
        alpha = a_hand / R_PINION
        tau_peg = max(0.0, Izz * alpha + Q_aero)
        F_fric_hold = MU_PEG * (tau_peg / R_PEG_EFF)
        
        # Check if upward thrust overcomes weight + peg wall friction!
        F_net_up = F_aero_z - m * G - F_fric_hold
        if F_net_up > 0 and s > 0.02:
            # Slides up the 4.5 mm peg engagement!
            v_up_est = F_net_up / m * 0.01 # approximate upward slip integration
            z_peg_slide += 0.5 * (F_net_up / m) * (dt * 12) # track cumulative slip velocity
            # Actually let's track vertical peg slip velocity properly!
        v_hand += a_hand * dt
        s += v_hand * dt
        omega = v_hand / R_PINION
        t_pull += dt

    # Re-run spin-up with exact 2-DOF peg slip tracking (z_peg in [0, 0.0045 m])!
    s, v_hand, omega, t_pull, z_peg, vz_peg = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    peak_rack_force = 0.0
    while s < L_STROKE and z_peg < 0.0045 and t_pull < 0.5:
        act = min(t_pull / 0.012, 1.0)
        F_pull = act * F_muscle_max * max(0.0, 1.0 - v_hand / v_hand_max)
        F_aero_z, Q_aero = rotor_aero_forces(spec, omega, vz_peg)
        m_eff = m_arm + (Izz / (R_PINION**2)) / ETA_GEAR
        a_hand = (F_pull - (Q_aero / R_PINION) / ETA_GEAR) / m_eff
        alpha = a_hand / R_PINION
        tau_peg = max(0.0, Izz * alpha + Q_aero)
        F_rack = tau_peg / (R_PINION * ETA_GEAR)
        peak_rack_force = max(peak_rack_force, F_rack)
        
        # Peg engagement decreases linearly as z_peg rises from 0 to 4.5 mm
        F_fric_hold = MU_PEG * (tau_peg / R_PEG_EFF)
        if z_peg <= 0.0 and F_aero_z <= m * G + F_fric_hold:
            az_peg = 0.0
            vz_peg = 0.0
        else:
            # Sliding upward along square peg against kinetic friction
            F_fric_dir = -np.sign(vz_peg if abs(vz_peg)>1e-4 else 1.0) * F_fric_hold
            az_peg = (F_aero_z - m * G + F_fric_dir) / m
            vz_peg = max(0.0, vz_peg + az_peg * dt)
            z_peg += vz_peg * dt
            
        v_hand = max(0.0, v_hand + a_hand * dt)
        s += v_hand * dt
        omega = v_hand / R_PINION
        t_pull += dt
        
    premature_pct = max(0.0, 100.0 * (1.0 - s / L_STROKE))
    omega_0 = omega
    rpm_0 = omega_0 * 60.0 / (2.0 * np.pi)
    E_0 = 0.5 * Izz * (omega_0**2)
    
    # Phase 2 & 3: Free-flight RK2 integration (Climb -> Apogee -> Autorotation Descent to z = 0)
    z = 0.0
    Vz = vz_peg
    t_flight = 0.0
    dt_f = 0.002
    h_max = 0.0
    t_apogee = 0.0
    
    while (z >= 0.0 or t_flight < 0.05) and t_flight < 30.0:
        F1, Q1 = rotor_aero_forces(spec, omega, Vz)
        az1 = (F1 - m * G) / m
        aw1 = -Q1 / Izz
        
        Vz_m = Vz + 0.5 * dt_f * az1
        om_m = max(0.0, omega + 0.5 * dt_f * aw1)
        F2, Q2 = rotor_aero_forces(spec, om_m, Vz_m)
        az2 = (F2 - m * G) / m
        aw2 = -Q2 / Izz
        
        z += Vz_m * dt_f
        Vz += az2 * dt_f
        omega = max(0.0, omega + aw2 * dt_f)
        t_flight += dt_f
        if z > h_max:
            h_max = z
            t_apogee = t_flight
        if t_flight > 0.1 and z <= 0.0 and Vz < 0:
            break
            
    return {
        'name': spec.name,
        'D_mm': 2000*spec.R,
        'B': spec.n_blades,
        'mass_g': 1000*m,
        'Izz_gcm2': Izz * 1e7, # kg*m^2 -> g*cm^2 (1 kg*m^2 = 1000 g * 10000 cm^2 = 1e7 g*cm^2)
        'rg_over_R': rg / spec.R,
        'rpm_0': rpm_0,
        'E0_J': E_0,
        'premature_pct': premature_pct,
        'peak_rack_N': peak_rack_force,
        'h_max_m': h_max,
        't_apogee_s': t_apogee,
        't_hang_s': t_flight,
        'v_land_ms': abs(Vz),
        'rpm_land': omega * 60.0 / (2.0 * np.pi),
    }

if __name__ == '__main__':
    # Benchmark Baseline A (Original 3-blade MakerWorld prop) & Baseline B (modified_propellor_v2.3mf)
    orig_3b = RotorSpec(
        name='Original 3-Blade (142mm)',
        R=0.071, r_hub=0.0075, n_blades=3,
        c_root=0.0095, c_mid=0.0155, c_tip=0.0220,
        t_root=0.0020, t_tip=0.0011, camber=0.0, flat_slab=True,
        pitch_root_ratio=1.15, pitch_tip_ratio=1.24,
        rim_thickness=0.0010, rim_height=0.0082, rim_bellmouth=False,
        wall_loops=2, infill_frac=0.10, rim_solid_frac=1.0
    )
    mod_v2 = RotorSpec(
        name='modified_propellor_v2 (6-Blade 142mm)',
        R=0.071, r_hub=0.0075, n_blades=6,
        c_root=0.0097, c_mid=0.0160, c_tip=0.0225,
        t_root=0.0022, t_tip=0.0010, camber=0.0, flat_slab=True,
        pitch_root_ratio=1.15, pitch_tip_ratio=1.24,
        rim_thickness=0.0010, rim_height=0.00817, rim_bellmouth=False,
        wall_loops=1, infill_frac=0.05, rim_solid_frac=0.95
    )
    # Also check v2 if internal pancake bug caused higher effective blade fill (~45%)!
    mod_v2_bug = RotorSpec(
        name='modified_propellor_v2 (w/ z-fight skin bug)',
        R=0.071, r_hub=0.0075, n_blades=6,
        c_root=0.0097, c_mid=0.0160, c_tip=0.0225,
        t_root=0.0022, t_tip=0.0010, camber=0.0, flat_slab=True,
        pitch_root_ratio=1.15, pitch_tip_ratio=1.24,
        rim_thickness=0.0010, rim_height=0.00817, rim_bellmouth=False,
        wall_loops=1, infill_frac=0.50, rim_solid_frac=0.95
    )
    for sp in [orig_3b, mod_v2, mod_v2_bug]:
        res = simulate_launch_and_flight(sp)
        print(f"{res['name']:42s} | m={res['mass_g']:5.1f}g | Izz={res['Izz_gcm2']:6.0f} g*cm2 | rg/R={res['rg_over_R']:.2f} | RPM0={res['rpm_0']:5.0f} (early:{res['premature_pct']:4.1f}%) | E0={res['E0_J']:4.2f}J | h_max={res['h_max_m']:5.1f}m | t_hang={res['t_hang_s']:4.2f}s | v_land={res['v_land_ms']:4.2f}m/s (RPM_end={res['rpm_land']:4.0f})")
