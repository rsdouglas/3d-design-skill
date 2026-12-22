# Parametric CAD, Mesh & Bambu FDM Slicing Rules

Engineering rules for generating clean `.3mf` parts, smooth `G2`/`G3` toolpaths, support-free overhangs, and durable prints on Bambu Lab FDM printers (A1 / P1S / X1C, `0.4 mm` nozzle, standard PLA).

---

## 1. Eliminating Toolpath Jitter on Circles, Shells & Twisted Surfaces

Toolhead and bed jitter on curved parts comes from **four distinct mechanisms**—fixing only one leaves the others active:

1. **Circular chord sagitta vs. `G2`/`G3` arc-fitting tolerance (`resolution = 0.012 mm`):**
   - If a circle's mesh sagitta $s = R(1 - \cos(\Delta\theta / 2))$ exceeds ~`0.012 mm`, Bambu Studio will not fit a `G2`/`G3` arc—it emits flat `G1` polygon facets with corner-jerk decelerations (`~30 Hz` mechanical judder at `200–300 mm/s`).
   - **Rule:** Size circumferential steps so $s \le 0.001\text{ mm}$ (`>= 10x` tighter than `resolution`; e.g., chord $\le 0.80\text{ mm}$ at $R = 109\text{ mm}$).
   - **Audit nuance:** On mixed straight-and-curved parts, replacing segmented/heightfield walls with exact straight analytic edges reduces total `G1` moves and can lower *global* `G2`/`G3` % even when the toolpath is smoother—always audit `G2`/`G3` % on curved features alongside total `G1` count rather than as a blind global ratio.

2. **Arachne variable-width micro-segmentation on thin rings:**
   - When a thin cylindrical wall isn't an exact multiple of nominal bead widths, `wall_generator: "arachne"` varies `LINE_WIDTH` by sub-micron amounts (`0.5636 -> 0.5640 -> 0.5635 mm`) across polygon vertices. Every width change breaks `G2`/`G3` arc fitting, splitting a single smooth inner wall into `300+` tiny `1.5 mm` moves per layer with jumping `I, J` centers.
   - **Rule:** On precision circular shells/rings, use `wall_generator: "classic"` + `detect_thin_wall: "1"` and quantize radial wall thickness to an exact Slic3r overlap multiple:
     $$W_{2N} = 2 w_{\text{outer}} + (2N - 2) w_{\text{inner}} - (2N - 1)\, h \left(1 - \frac{\pi}{4}\right)$$
     At $h = 0.10\text{ mm}$, $w_{\text{outer}} = 0.42\text{ mm}$, $w_{\text{inner}} = 0.45\text{ mm}$:
     - **4 walls (`wall_loops = 2`):** `1.68 mm`
     - **6 walls (`wall_loops = 3`):** `2.53 mm`

3. **Narrow annular raster buzz (`monotonic` / `zig-zag`):**
   - Default `monotonic` top/bottom skins and `zig-zag` internal solid infill fill a narrow `0.5–1.0 mm` circular ring gap with `1,000+` short `45°` strokes per layer.
   - **Rule:** Set `bottom_surface_pattern`, `top_surface_pattern`, and `internal_solid_infill_pattern` to `"concentric"` on rotational/annular parts.

4. **Twisted / lofted surface sawtooth ripple (blades, helicoids, impellers):**
   - On any surface $z(r, u)$ with twist ($\frac{\partial^2 z}{\partial r \partial u} \ne 0$), coarse `(dr, du)` quads are warped saddles. Triangulating warped quads with `3–4 mm` radial steps produces alternating slope kinks (`~5°` corners) on every horizontal Z-slice.
   - **Rule:** Keep spanwise spacing `dr <= 0.85 mm` (use a blended `0.55*linear + 0.45*cosine` grid so root/tip fillets stay dense without starving mid-span) and chordwise spacing `du <= 0.35 mm`, **and** split every quad along whichever diagonal has smaller $|\Delta z|$ (`|z_a - z_c| <= |z_b - z_d|`).

---

## 2. Support-Free Overhangs & Bedslinger First-Layer Adhesion

1. **Enforce a pointwise underside slope floor (never trust mean angle):**
   - On cambered or twisted sections (`z_lo = z_chord + dz_cam - dz_half_t`), decreasing camber past mid-chord cancels rising pitch and flattens the forward underside locally. When horizontal advance per layer $\Delta s = \Delta z / \tan\alpha_{\text{local}}$ exceeds bead width (`0.42 mm`), PLA curls upward and the nozzle rubs/chatters across it.
   - **Rule:** Enforce $\frac{dz_{\text{lo}}}{ds} \ge \tan(21.5^\circ\text{--}25^\circ)$ pointwise across every unsupported underside (`<= 0.22–0.25 mm` horizontal step per `0.10 mm` layer = `40–50%` bead overlap).

2. **Build an explicit planar `Z = 0` landing strip (never knife-edge into the bed):**
   - Bambu's default first-layer width is `0.50 mm`. Thin knife-edge trailing edges (`< 0.45 mm` slice width at `Z = 0.10 mm`) get skipped on Layer 1 and print in mid-air on Layer 2, peeling off on a moving A1 Y-bed.
   - **Rule:** Design a flat `>= 1.0–1.2 mm` wide planar foot coplanar with `Z = 0` (`2+` fused first-layer lines) before ramping upward at the printable slope floor. Keep bottom outer chamfers on thin wall-quantized rings tiny (`<= 0.06 mm`) so Layer 1 and Layer 2 keep identical perimeter counts.

---

## 3. Parametric Cleanliness, Mating Fits & Standard PLA Structural Design

1. **Mating sockets, shafts & handedness:**
   - Extract the full 2D cross-section (`width`, `height`, `corner_radius`) at every Z-station of both mating parts—flat-to-flat clearance alone misses corner interference and intentional retention tapers/blind stops.
   - Verify **rotation / thrust handedness** from the assembled mechanism (`component` transforms + gear mesh side + blade $\partial z / \partial \theta$ sign), never from an isolated part thumbnail.

2. **Unconditional $C^1/C^\infty$ smooth bounds & non-inverting caps:**
   - Never switch conditionally into a power-norm soft-min (`if x > cap: (x^-p + cap^-p)^(-1/p)` jumps downward by `1 - 2^(-1/p)` right at `x = cap`, creating an instant step/kink). Use smooth expressions over the entire domain (`cap * tanh(x / cap)` or `cap * x / (x^p + cap^p)^(1/p)`).
   - When dynamically raising hub/rim walls to clear blades, ensure dome peaks scale above wall tops (`z_dome_top >= z_wall_top + dome_rise`) so domes never invert into concave cups, and watch rim height creep that silently adds outer-radius mass.

3. **Standard PLA durability & local `modifier_part` reinforcement:**
   - Standard glossy PLA has high stiffness (`~3.5 GPa`) for thin aero/structural sections, **provided** you avoid Matte or Silk PLA (poor layer adhesion; shatters on impact) and use generous `4–5 mm` root/tip fillets.
   - Rather than making an entire lightweight part heavy, reinforce concentrated torque sockets, bosses, and blade roots locally by embedding a closed watertight volume (`subtype="modifier_part"`) with `wall_loops = 5` and `sparse_infill_density = 80%` (or `100%` with `zig-zag`).

---

## 4. Aero Membranes, Developable Shells & G-Code CG Verification

- **Orthotropic `0°/90°` 2-layer membranes:** Rotating a `2 × 0.10 mm` (`0.20 mm`) flat wing/membrane `-45°` on the plate while keeping `monotonic` infill at `45°` converts the two raster layers into a **`0°/90°` orthotropic layup** (Layer 1 continuous spanwise tip-to-tip fibers; Layer 2 continuous chordwise LE-to-TE fibers), with the mirror-smooth PEI bed side (`Ra < 1 µm`) serving as the upper laminar suction surface. Always let `0.20 mm` PLA membranes cool completely to room temperature before peeling off a PEI bed—peeling at `45–55 °C` permanently curls tips and bakes in twist.
- **Developable folding (*Theorema Egregium*):** Because $K = \kappa_x \kappa_y = 0$ for a flat sheet, a single flat membrane cannot simultaneously fold in dihedral at $y = 0$ and curve into chordwise camber without kinking; relieve the centerline with fore/aft V-notches leaving only a narrow bridge across the main spar.
- **Extruded-$\Delta E$ CG verification:** On CG-critical parts combining sparse infill (`15%` gyroid) with `100%`-dense ballast `modifier_part` zones, uniform mesh-volume centroids shift CG by `1.5+ mm`. Always integrate actual extruded filament `ΔE` per `(X, Y, Z)` segment from `plate_1.gcode` (`scripts/audit_bambu_slice.py --cg`).

---

## 5. Empirical Bambu A1 PLA Tolerances & Fit-Test Coupons (`0.4 mm` Nozzle, Classic Walls)

**Stop using generic `0.30–0.50 mm` RepRap/Ender-3 clearances.** A calibrated Bambu Lab A1 with Classic walls holds much tighter XY/Z accuracy—`0.40 mm` total clearance (`0.20 mm`/side) produces noticeably sloppy, rattling joints on this printer.

### Validated Clearance Table (A1, `0.4 mm` Nozzle, Standard PLA)

| Joint Type | Target Clearance | What It Feels Like / Evidence |
| :--- | :--- | :--- |
| **Press / snug mortise-and-tenon (glue-keyed)** | **`0.08 mm` total** (`0.04 mm`/side) | Firm drop-in alignment for CA glue (e.g. `0.80 mm` fin tenon in `0.88 mm` mortise). |
| **Self-centering straddle ribs / glue alignment cheeks** | **`0.08 mm` per side** (`0.16 mm` total) | Zero-play lateral + yaw centering over a saddle cheek without forcing. |
| **Precision sliding `45°` dovetail (lid)** | **`0.12 mm` perpendicular** | Smooth, zero-rattle slide (beat `0.15`, `0.18`, and `0.25 mm` in side-by-side coupon tests). |
| **Comfortable stacking `45°` dovetail** | **`0.15 mm` perpendicular** | Easy repeated engagement and release on stacked boxes. |
| **Dry-friction slide-in pocket (XY width & X stop)** | **`0.20 mm` total** (`0.10 mm`/side in Y, `0.20 mm` X) | Snug dry-fit slide (`0.40 mm` Y / `0.60 mm` X felt noticeably sloppy in every direction). |
| **Vertical (Z) clearance under a *bridged* roof** | **`0.20 mm` total** | Clears `~0.10–0.15 mm` of bridge strand sag cleanly (`0.44 mm` felt sloppy). |
| **Sloppy / avoid for precision mates** | **`>= 0.35–0.40 mm` total** | Noticeable rattle and deadband; only use for intentional loose pass-throughs. |

### Compliant Detents & Fit-Test Workflow

- **XY compliant PLA cantilever spring:** `1.22 mm` wide (3 longitudinal Classic strands at `0.40 mm` pitch), `1.05 mm` relief slot, rounded root `R = 0.525 mm`, `L = 10.5–11.5 mm`, with **`~0.60 mm` net horizontal nub deflection** (`< 1%` bending strain) prints cleanly detached and clicks reliably. *(Note the asymmetry: sliding clearances want `0.08–0.20 mm`, whereas **detent interference** `< 0.17 mm`/side disappears into `0.4 mm` nozzle corner rounding.)*
- **Fit-test coupon workflow:** Whenever a new joint style is sensitive to `±0.05 mm`, print a `5–40 min` (`0.5–15 g`) coupon spanning 2–3 candidate clearances, marked with physical V-notch IDs (1 notch vs. 2 notches) so variants stay unambiguous off the bed.
- **Independent mechanical + G-code audit:** Having a fresh reviewer/model audit the generator code, STLs, and sliced G-code catches fused springs, slope drift, insertion-stroke collisions, and stop reversals before hitting Print.
