# Shrouded Launcher Propellers (`numpy` Analytic 2-Manifold + BEMT Physics)

Three purpose-built, support-free shrouded propellers sharing an exact 5-station tapered rounded-square pull-cord launcher drive socket (`5.68 × 5.59 mm` land, CCW spin), authored directly as watertight analytic triangle meshes in **`numpy`** for **Bambu Lab A1** (`256 × 256 mm` bed, `0.4 mm` nozzle, standard PLA, `0.10–0.12 mm` Classic wall generator).

![Three launcher propeller variants: Peak Altitude, Max Hang-Time, and Indoor Durable](preview.png)

## Why Pure `numpy` Analytic Mesh

Twisted cambered low-Re blades welded seamlessly to a slotted hub cylinder and contoured outer flywheel shroud require direct control over triangle topology that boolean/B-Rep lofts struggle to match cleanly:

- **Zero internal faces & exact topological genus:** Slotted hub (`r_hub = 7.55 mm`) and inner rim (`R_in`) cylinders leave exact matching openings where each blade welds vertex-for-vertex, guaranteeing watertight 2-manifolds with Euler characteristic $\chi = 2 - 2B$ (`-2`, `-4`, `-6` for 2-, 3-, and 4-blade rotors).
- **Sub-micron sagitta + iso-Z quad diagonals:** Outer-rim angular spacing keeps arc chord $\le 0.85\text{ mm}$ (sagitta $< 0.0009\text{ mm} \ll 0.012\text{ mm}$ Bambu arc tolerance), and choosing the quad diagonal with smaller $|\Delta Z|$ prevents horizontal slice staircase ripple—yielding **`88–94%` `G2`/`G3` arc ratios** on outer walls and **`94–96%`** on inner walls.
- **Pointwise printable overhang floor + planar Layer-1 landing strip:** Every blade station starts with a dead-flat `1.05–1.50 mm` trailing-edge landing strip on `Z = 0` and enforces a smooth pointwise underside slope floor (`21.5°–26.5°`), keeping `Overhang wall` time at **`0.0–0.9 s`** with zero supports.

## Three Purpose-Built Variants

| Variant | Diameter / Blades | Rim | Sliced Mass / Time | Aerodynamic Role |
|---|---|---|---|---|
| `prop_1_peak_altitude` | `190 mm` / `2` | `2.50 mm` bellmouth | `15.7 g` / `41 min` (`0.10 mm`, 3 walls) | Steep climb pitch (`P/D 1.25 → 1.42`), tapered tips, high-$r_g$ flywheel rim (`0.853 R`) |
| `prop_2_max_hangtime` | `218 mm` / `3` | `1.68 mm` bellmouth | `13.1 g` / `40 min` (`0.10 mm`, 2 walls) | Low disk loading (`218 mm` swept disk), spanwise washout (`P/D 1.08 → 0.95`), 3-spoke ring stiffness |
| `prop_3_indoor_durable` | `138 mm` / `4` | `2.85 mm` bumper torus | `16.5 g` / `39 min` (`0.12 mm`, 4 walls) | Blades recessed `~1.4 mm` below rounded torus lip + hub dome; wall/ceiling-safe |

## Key Slicing & Structural Invariants

1. **Strictly inset hub-core reinforcement (never cross the blade root with a `modifier_part`):**
   - A `modifier_part` cylinder extending past `r_hub = 7.55 mm` (e.g. `r = 9.50 mm` with `wall_loops = 5`) forces Bambu Studio to split every blade's perimeter loops into two butt-joined islands at the modifier boundary—leaving a visible line across the blade root that fractures under flight loads.
   - Instead, `build_propellers.py` computes a strictly inset hub core cylinder (`r_mod = r_hub - outer_wall_stack - 0.15 mm`, `Z` inset `0.80 mm` from bottom/top shells) with **only** `sparse_infill_density=100%` and `sparse_infill_pattern=zig-zag` (**no `wall_loops` override**).
   - Sliced G-code verification confirms the exact topological minimum `B + 2` outer-wall loops at mid-height (`4`, `5`, and `6` loops for 2-, 3-, and 4-blade rotors): every blade outer wall runs continuously from hub through the root fillet to the outer rim.
2. **Classic wall-width quantization on thin rims:**
   - `prop_2_max_hangtime` pairs `wall_loops = 2` (`0.42 + 0.45 mm` per side) with `rim_t_mm = 1.68 mm` so the thin outer ring prints as 4 clean concentric perimeters with minimal gap infill.
3. **Concentric shells on rotational parts:**
   - `top_surface_pattern`, `bottom_surface_pattern`, and `internal_solid_infill_pattern` are set to `concentric` so blade and hub shells follow the radial/circumferential load path smoothly.

## Files

- `build_propellers.py` — Parametric watertight 2-manifold generator, binary `.stl` + inset hub-core modifier `.stl` exporter, and optional Bambu Studio `.3mf` packager.
- `sim_propellers.py` — Coupled pull-cord rack-and-pinion drivetrain + Blade Element Momentum Theory (BEMT) climb/hang-time simulator.

## Usage

All generated `.stl`, `.3mf`, and thumbnail outputs write to `examples/launcher-propellers/out/` (gitignored):

```bash
# 1. Build all 3 propellers (STL + inset hub-core modifier STL + optional Bambu .3mf)
uv run examples/launcher-propellers/build_propellers.py --template-3mf /path/to/bambu_a1_template.3mf

# Or build a single variant without a template (exports watertight STLs only)
uv run examples/launcher-propellers/build_propellers.py --variant max-hangtime

# 2. Run strict 2-manifold mesh & Bambu Studio CLI G-code audits
uv run scripts/check_mesh.py examples/launcher-propellers/out/stl/prop_2_max_hangtime.stl --strict
uv run scripts/audit_bambu_slice.py examples/launcher-propellers/out/prop_2_max_hangtime.3mf \
  --expect wall_generator=classic --expect layer_height=0.1 \
  --expect wall_loops=2 --expect enable_arc_fitting=1

# 3. Run the BEMT + launcher drivetrain physics comparison
uv run examples/launcher-propellers/sim_propellers.py
```
