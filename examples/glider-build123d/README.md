# Aero-Snap 280 Glider (`build123d` B-Rep + GPU LBM Wind Tunnel)

Support-free `280 mm` hand-launched / catapult glider (`9.06 g` printed PLA mass, aspect ratio `10.1`) authored in **`build123d` (OpenCascade B-Rep)** for **Bambu Lab A1** (`256 × 256 mm` bed, `0.4 mm` nozzle, standard PLA, `0.10 mm` Classic wall generator), paired with a **GPU D3Q19 Lattice-Boltzmann Virtual Wind Tunnel** and STEP-edge WebGL viewer.

![3D LBM wind tunnel, rounded planforms, compact pinch-bow batten socket cross-section, and dead-square dihedral lock](preview.png)

## Why `build123d` (B-Rep)

An airframe combines flat-bottom print datums, rounded fuselage saddles, tapered spars, 3-axis alignment keys, exterior-radiused sockets, and tight multi-part mating clearances:

- **Analytic & NURBS surfaces without grid-aliasing or loft-ring seams:** Tapered spars, exterior-radiused batten sockets (`R0.80` closed corners, `R0.38` mouth corners, `R0.26` top dome), rounded wing/stabilizer tips, and fuselage saddles slice into smooth `G2`/`G3` arcs (`24.6%` outer wall, `31.8%` inner wall).
- **Exact `RigidJoint` assembly & 36-pair zero-interference proof:** All 9 parts mate via `bd.RigidJoint.attach()`, asserting `(a & b).volume < 1e-4` (`actual = 0.000000 mm³`) across **all 36/36 seated part pairs** plus batten capture clearances before exporting any mesh.
- **Native `.step` B-Rep edges (`All CAD` & `X-Ray`):** Extracting topological `solid.edges()` directly from exported `.step` files gives crisp feature curves and hidden internal `X-Ray` inspection (`gl.depthFunc(gl.GREATER)`) without diagonal STL tessellation clutter.

## Mechanical & Aerodynamic Architecture

- **Chordwise-compliant `0.20 mm` aeroelastic wing (`1_Wing_280mm`):** Prints upside-down and flat on the bed (`2 × 0.10 mm` Monotonic Line skin layers) with a low-drag `0.30 mm`-tall tapered Main Spar, `56%`-chord Rear Spar, leading/trailing-edge edge stringers, smooth convex tip taper (`R = 4.2 mm` rounded tips), and zero diagonal X-ribs so chordwise camber bends freely without anticlastic buckling.
- **4 dry snap-in camber battens with pinch-bow capture (`5..8_Batten_*` at `y = ±35, ±95 mm`):** Each batten seats with uniform `0.20 mm` normal clearance inside compact, exterior-radiused LE/TE bridged sockets (`1.63 mm` front engagement, `1.15 mm` rear engagement, `±0.20 mm` symmetric Main-Spar saddle). Thumb-arching the flexible `0.20 mm` PLA wing chord `~2.1 mm` (`0.4%` skin strain vs. `~2.0%` PLA yield) snaps the rear tongue cleanly in without needing an oversized empty front overtravel pocket.
- **Glue-keyed primary airframe + permanent square-lock dihedral clamp (`9_Wing_Dihedral_Clamp`):** Positive 3-axis alignment keys (`wing` root front/rear lugs, `H-Stab` Y-straddle cheek lugs, and `Vertical Fin` slot) hold parts square during CA bonding, while the overhead dihedral clamp drops into dead-square rectangular mortises (`0.12 mm` clearance) to lock the `7.5°` dihedral angle permanently.
- **Strictly inset slicer-native CG ballast core (`MOD_nose_100pct_ballast.stl`):** Built analytically `0.95 mm` (`> 2` Classic perimeters) inside the fuselage outer hull so `100%` `zig-zag` nose infill transitions to the `15%` gyroid tail boom with **zero** exterior wall step in G-code.

## Key `build123d` / Slicer / CFD Invariants

1. **Never trust `.is_valid` alone — assert `volume`, `len(solids()) == 1`, and `Z_min == 0`:**
   - Offsetting an open `FilletPolyline` returns a closed `Wire`, not a `Face`; extruding without `make_face()` yields a `0.0 mm³` hollow `Shell` with `is_valid == True`.
   - Unconstrained `loft(..., ruled=False)` across keel height changes can dip below `Z = 0`; intersecting orthogonal `XZ` and `XY` extrusions (`side_solid & top_solid`) + 3D `fillet()` keeps the bed datum dead flat (`Z = 0.000000 mm`).
2. **Avoid forced end-tangents on `bd.Spline` planforms:**
   - Passing `tangents=(..., ...)` without `tangent_scalars` scales tangent magnitude by total curve length, whipping narrow wing/stabilizer tips into S-hook pinches. Use natural splines through smooth convex taper stations and 2D corner `fillet()`s at tips.
3. **Inset `100%`-infill modifier volumes inside the outer perimeter shell:**
   - Bounding-box modifiers protruding past curved shells force Bambu Studio to split perimeter loops at the boundary, leaving a visible `0.15–0.25 mm` exterior step. Keep structural infill modifiers inset by `≥ 2` perimeter widths (`0.90–1.00 mm`).
4. **Square angled socket tongues & pitch the mesh in lattice-aligned LBM:**
   - Rotating a bridged socket by local camber slope tilts its inner stop wall in `X`; cutting batten tongue end-faces perpendicular to the tongue normal preserves uniform `0.20 mm` clearance top-to-bottom.
   - Pitching the watertight STL by trimmed `AoA (+3.0°)` inside the `336 × 344 × 96` (`dx = 0.90 mm`) D3Q19 Smagorinsky-LES grid aligns freestream strictly with `+X`, eliminating angled-inlet stair-step artifacts.

## Usage

All generated `.step`, `.stl`, `.3mf`, `.npz`, and `*_preview.html` outputs write to `examples/glider-build123d/out/` (gitignored):

```bash
# 1. Build B-Rep solids, verify all 36/36 zero-interference pairs, and export STEP + STL (+ optional Bambu .3MF)
uv run examples/glider-build123d/build_glider.py --template-3mf /path/to/bambu_a1_template.3mf

# 2. Run strict 2-manifold mesh & Bambu Studio CLI G-code audits
uv run scripts/check_mesh.py examples/glider-build123d/out/aero_snap_280_plate.stl --strict
uv run scripts/audit_bambu_slice.py examples/glider-build123d/out/aero_snap_280.3mf \
  --expect wall_generator=classic --expect layer_height=0.1 \
  --expect enable_arc_fitting=1 --expect top_surface_pattern=monotonicline

# 3. Solve 11.1M-cell GPU D3Q19 LBM Wind Tunnel (~3.5 min on Apple Silicon MPS) & build WebGL viewer
uv run examples/glider-build123d/run_lbm_windtunnel.py
uv run examples/glider-build123d/build_windtunnel_preview.py
```
