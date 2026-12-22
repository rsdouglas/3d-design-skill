# Aero-Snap 280 Glider (`build123d` B-Rep)

Support-free, snap-fit `280 mm` hand-launched / catapult glider (`~9.3 g` printed mass, aspect ratio `10.1`) authored in pure **`build123d` (OpenCascade B-Rep)** for **Bambu Lab A1** (`256 × 256 mm` bed, `0.4 mm` nozzle, standard PLA, `0.10 mm` Classic wall generator).

![Assembled glider, A1 print plate, fuselage wing saddle, and spar-keyed dual-bridge camber batten](preview.png)

## Why `build123d` (B-Rep)

Unlike lattice-heavy parts where `manifold3d` CSG excels, an airframe combines analytic flat-bottom print datums, rounded fuselage saddles, tapered spars, diagonal Warren torsion trusses, tenon/mortise joints, and multi-axis mating clearances:

- **Zero grid-aliasing or loft-ring seam artifacts:** Tapered spars, diagonal Warren ribs (`SlotOverall` + `extrude(..., taper=...)`), stadium clamp bosses, and `RectangleRounded` saddle cheeks are exact analytic/NURBS surfaces rather than discretized heightfields or hand-indexed vertex rings.
- **Exact `RigidJoint` assembly & zero-interference proof:** All 8 parts mate via `bd.RigidJoint.attach()`, and the build script asserts `(a & b).volume < 1e-4` (`actual = 0.000000 mm³`) across **all 28/28 part pairs** before exporting a single mesh.
- **Native `.step` + compact adaptive meshes:** Exports exact AP214 `.step` assemblies alongside adaptive `.stl`/`.3mf` meshes (`~43k–87k` triangles at `0.008–0.012 mm` chordal deflection).

## Mechanical & Aerodynamic Architecture

- **Flat-printed `0.20 mm` aeroelastic wing (`1_Wing_280mm`):** Prints upside-down and flat on the bed (`2 × 0.10 mm` Monotonic Line skin layers) with an integrally lofted tapered Main Spar, `56%`-chord Rear Spar, geodesic Warren diagonal torsion truss, and `0.40 mm` central dihedral living hinge.
- **Spar-keyed dual-bridge camber battens (`5/6_Camber_Batten_L/R`):** Replaces fragile sub-nozzle snap undercuts with two `≥ 0.85 mm` (`2-wall`) bridged U-pockets (`0.42 mm` 4-layer solid bridged roofs). Sliding the batten `0.95 mm` forward into the `3.30 mm` deep leading-edge pocket clears the `1.50 mm` trailing-edge roof; sliding `0.95 mm` aft captures **`0.90 mm`** of solid roof overlap while dropping narrow notches over the Main and Rear Spars to lock chordwise position.
- **Fuselage datum (`3_Fuselage_Datum`) + seated `45°` L-clamps (`7/8_*_Clamp`):** Sets exact `+3.6°` wing incidence, `7.5°` dihedral, and `-1.5°` tail incidence (`Δi = 5.1°` decalage). Clamp hooks flex `0.16 mm`/side over the saddle cheeks during installation and rest inside `45°` print-safe recessed grooves with `0.08 mm` seated clearance.
- **Slicer-native CG ballast modifier:** A `MOD_nose_100pct_ballast.stl` modifier volume switches the forward nose pod (`x = -80..-18 mm`) to `100%` `zig-zag` solid PLA while keeping the aft boom lightweight (`15%` gyroid, `2` Classic walls), placing CG ahead of the neutral point without metal nose weights.

## Key `build123d` / OpenCascade Invariants & Lessons

1. **Never trust `.is_valid` alone — assert `volume`, `len(solids()) == 1`, and bed `Z = 0`:**
   - Offsetting an open `FilletPolyline` returns a closed `Wire`, not a `Face`; calling `extrude()` without `make_face()` produces a `0.0 mm³` hollow `Shell` where `part.is_valid` still returns `True`.
   - When a dense cubic `Spline` self-loops on a steep notch ramp, OpenCascade's `ShapeFix_Face` can silently discard `99%` of the face while still reporting `is_valid == True`. Always pair B-Rep builds with `assert part.volume > V_min` and `assert len(part.solids()) == 1`.
2. **Watch `Spline(tangents=...)` scaling and unconstrained `loft(ruled=False)` overshoot:**
   - Passing unit tangents to `bd.Spline` without `tangent_scalars` scales tangent vectors by total curve arc length, which can whip short local features (like a `5 mm` root V-notch on a `140 mm` wing) into an hourglass pinch that passes mesh/slicer checks and only shows up in macro crease renders or area assertions (`assert root_sec.area > 75.0`).
   - Multi-station `loft(..., ruled=False)` across step changes in keel height can overshoot below the `Z = 0` build plate (`z_min = -3.24 mm`). Intersecting orthogonal `XZ` side-elevation and `XY` planform extrusions (`side_solid & top_solid`) + 3D `fillet()` keeps the bed floor dead flat (`Z = 0.000000 mm`).
3. **Draft convex struts individually, then trim against one roof solid:**
   - Applying `extrude(..., taper=18)` to a 2D boolean union with acute concave V-corners (diagonal Warren ribs meeting a spar) pinches the concave corner inside-out into non-manifold boundary cracks. Extruding each convex `SlotOverall` strut over-tall (`z = 0.15..0.85 mm`), unioning in 3D, and intersecting (`&`) against one planar tapered roof wedge (`z = 0.62 → 0.39 mm`) makes every truss node `100%` flush and watertight.
4. **`RigidJoint.attach()` semantics & local `Plane` handedness:**
   - Copy reusable part prototypes with `copy.copy(part)` (not `bd.Part(part.wrapped)`), and put local offsets inside the child's `RigidJoint(..., bd.Location(...))` because `attach()` overwrites `part.location`.
   - Always check $\hat{y} = \hat{z} \times \hat{x}$ when constructing custom `bd.Plane(origin=..., x_dir=..., z_dir=...)` frames (`x_dir=(1,0,0), z_dir=(0,+1,0)` points local `+Y` along `-Z`).

## Usage

Generate `.step` assemblies, per-part `.stl`s, `MOD_nose_100pct_ballast.stl`, combined A1 `plate.stl`, and run all 28-pair B-Rep zero-interference assertions:

```bash
uv run examples/glider-build123d/build_glider_b123d.py --out-dir /tmp/glider_b123d
```

Optionally pass `--template-3mf /path/to/bambu_a1_template.3mf` (or use `scripts/package_3mf.py` with `parts_stl/*.stl` and `MOD_nose_100pct_ballast.stl`), then run the `3d-design` verification gates:

```bash
uv run scripts/check_mesh.py /tmp/glider_b123d/aero_snap_280_b123d_plate.stl --strict
uv run scripts/audit_bambu_slice.py /tmp/glider_b123d/aero_snap_280_b123d.3mf \
  --expect wall_generator=classic --expect layer_height=0.1 \
  --expect enable_arc_fitting=1 --expect top_surface_pattern=monotonicline
```
