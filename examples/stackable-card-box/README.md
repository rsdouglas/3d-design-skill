# Stackable Fine-Honeycomb Card Box (`manifold3d` + `numpy`)

Parametric, support-free, stackable card storage boxes for Bridge and Poker decks (Monopoly Deal, Uno, Skip-Bo, standard playing cards), tuned for **Bambu Lab A1** (`0.4 mm` nozzle, standard PLA, `0.20 mm` Classic wall generator).

![Multi-view render of the Monopoly Deal / Uno box and lid](preview.png)

## Why `manifold3d` + `numpy`

This design punches **200–450+ regular honeycomb cutouts** across all four walls, the lid, and the bottom floor alongside sheared 45° dovetail bevels, bevel-following compliant springs, and twin recessed stacking channels.

- **`manifold3d`** evaluates all 300+ boolean subtractions in **< 1 second** with guaranteed watertight 2-manifold output (`genus = 287–455`, zero non-manifold edges, zero coplanar internal faces).
- Pure CSG + affine shear transforms (`Manifold.transform`) make it trivial to shear detent nubs, receiving pockets, relief slots, and rounded spring roots **parallel to an inclined 45° bevel** so clearance and protrusion stay uniform at every Z layer.

## Architecture & Mechanical Features

- **Unified 45° dovetail system:** Every box has its own flush slide-on lid (`2.40 mm` thick, exact 12-layer multiple) and clips onto other boxes via a shared center twin-rail interface (`RAIL_IN_X = 9.60 mm`), so Bridge (`57 mm`) and Poker (`63 mm`) boxes stack together natively without spacers.
- **45° outward cornice flare (`RIM_FLARE = 2.40 mm`):** Keeps the lower body slim and rattle-free around the cards while opening the top rim wide enough (`58.6 mm` for `57 mm` cards) for effortless vertical drop-in loading and forming a flat `2.40 mm` lid bearing shelf with zero intrusion into the card cavity.
- **Flat `Z = 0` base with twin slim channels:** Instead of a wide `~28 mm` recessed groove that sags when bridged, the lid's male stacking rail is split into two slim cheeks (`x ∈ [±9.60, ±13.40]`), so the box base has **two `4.5 mm` channels** separated by a flat `Z = 0` center island (cutting `Overhang wall` time by 97%).
- **Opposite-direction stacking stop:** The base groove is open at `+Y` and stopped at `-Y`, so unclipping an upper box pushes the lower box's lid *harder closed* against its rear stop rather than sliding it open.
- **Layer-1 flat XY compliant latches:** Both the lid detent (bevel-following cantilever) and the base stacking latch (center-island cantilever with freed channel roof) print flat in XY with `< 0.9%` nominal PLA bending strain and zero supports.
- **Uniform regular hexagons (`HEX_R = 3.8 mm`, `HEX_RIB = 1.45 mm`):** Identical regular hex lattice across all four full-height walls, lid (center + outer wings), and bottom floor (center + outer wings), bringing a full Monopoly Deal / Uno box + lid down to **`~37.9 g` PLA** (`~2h 20m` on an A1).

## Empirically Validated Bambu A1 PLA Tolerances

Calibrated via the 4-piece slice fit-test coupon (`card_box_coupon.py`, ~14 g / ~35–42 min) before printing full boxes:

| Interface | Setting | Notes |
|---|---|---|
| Lid 45° dovetail | `0.12 mm` perpendicular | Smooth, zero-rattle slide (outperformed `0.15`, `0.18`, `0.25 mm`) |
| Lid Z fit | `2.40 mm` lid / `2.40 mm` slot | Exact `12 × 0.20 mm` layers; dead-flush rim avoids stacking clearance drift |
| Lid XY compliant detent | `11.5 × 1.22 mm` beam, `1.05 mm` slot, `0.80 mm` nub | `~0.63 mm` net deflection/side (`0.87%` strain); pocket shifted `-0.35 mm` toward stop (`0.72 × 1.65 mm`) for zero deadband |
| Base 45° stacking rail | `0.15 mm` perpendicular | Comfortable clip-on fit across both standalone and assembled stacks |
| Base stacking latch | `10.5 × 1.22 mm` beam, `0.65 mm` nub (`Z = 0..1.60`) | `0.40 mm` net deflection/side (`0.66%` strain) into `0.58 × 1.55 mm` inner rail pockets |
| Wall thickness | `1.65 mm` | 4 Classic perimeters (`wall_loops = 2`, `0.42/0.45 mm` widths) |

## Files

- `card_box_full.py` — Parametric full box + lid generator with presets (`monopoly-deal`, `uno`, `skipbo`, `bridge-single`, `poker-single`, `poker-double`) plus `--card-w`, `--card-l`, `--card-h` overrides.
- `card_box_coupon.py` — 4-piece short-slice fit-test coupon generator (`box_top_rim`, two lid clearance variants with 1 vs. 2 front V-notches, and `box_bottom_base`) for calibrating a new printer or filament in ~14 g of PLA.

## Usage

Generate a full box + lid plate (e.g. Monopoly Deal / Uno, or Skip-Bo):

```bash
uv run --with manifold3d --with numpy card_box_full.py --preset monopoly-deal --out-dir out_box
uv run --with manifold3d --with numpy card_box_full.py --preset skipbo --out-dir out_skipbo
```

Or generate a custom deck size (always measure the real deck including folded rules/sleeves):

```bash
uv run --with manifold3d --with numpy card_box_full.py --card-w 57 --card-l 88 --card-h 37 --out-dir out_custom
```

Then run the standard `3d-design` verification pipeline (`scripts/check_mesh.py --strict`, `scripts/package_3mf.py`, `scripts/audit_bambu_slice.py`, `scripts/render_views.py`) with:

- `layer_height=0.2`, `initial_layer_print_height=0.2`
- `wall_generator=classic`, `wall_loops=2`, `detect_thin_wall=1`
- `sparse_infill_density=15%`, `sparse_infill_pattern=gyroid`
- `top_surface_pattern=monotonicline`, `bottom_surface_pattern=monotonic`, `internal_solid_infill_pattern=monotonic`
- `brim_type=no_brim`, `enable_support=0`
