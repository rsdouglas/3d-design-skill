---
name: 3d-design
description: "Design, preview, package, slice-verify, and audit 3D-printable models (.stl / .3mf) for FDM printers (tuned for Bambu Lab A1/P1S/X1C, 0.4 mm nozzle, PLA). Use whenever generating parametric meshes, building interactive WebGL mechanical previews, converting 2D artwork/PNGs into cookie cutters, stamps, or multi-level colour reliefs, packaging Bambu Studio .3mf files with custom overrides or modifier_part reinforcement, or auditing sliced G-code for toolpath jitter, overhangs, and CG."
---

# 3D Design & Print Verification

Procedural workflow for generating watertight meshes, smooth `G2`/`G3` toolpaths, support-free overhangs, verified `.3mf` packages, interactive WebGL previews, and artwork-derived STLs for Bambu Lab FDM printers (`0.4 mm` nozzle, standard PLA).

## Choosing a CAD Kernel

Pick the geometry kernel that fits the part (details and OCCT traps in [references/build123d-guide.md](references/build123d-guide.md)):

- **`build123d` (OCCT B-Rep) — default for mechanical/prismatic assemblies:** brackets, enclosures, saddles, dovetails, ribs, fillets, `RigidJoint` clearances, exact `(a & b).volume == 0` collision assertions, and native `.step` output. Always pair with explicit volume/solid/Z/cross-section assertions—never trust `.is_valid` alone.
- **`numpy` + `manifold3d`:** twisted aero surfaces (propellers, helicoids needing sub-micron sagitta + iso-Z quad diagonals), non-linear mesh deformation (elastica-bent wings), and massive repetitive 3D boolean patterns (150+ honeycomb cutouts).
- **`Shapely` + `earcut` + `manifold3d`:** 2D PNG/artwork → cookie cutters, mirrored stamps, and layer-quantized multi-level colour reliefs.

See [examples/](examples/README.md) for side-by-side reference builds (`examples/glider-build123d/` for `build123d`, `examples/launcher-propellers/` for pure `numpy` analytic aero surfaces, and `examples/stackable-card-box/` for `manifold3d`).

## Mandatory Verification Pipeline

Topology checks alone are never sufficient—a valid 2-manifold can still chatter the toolhead, drop Layer-1 ribs, curl on overhangs, or lose custom slicer settings on open. Run all four gates before handing off any `.3mf` or `.stl`:

1. **Mesh & ray-cast integrity (`scripts/check_mesh.py`)**
   - Verify watertightness, consistent winding, zero boundary edges, zero duplicate directed half-edges, valid Euler characteristic $\chi = V - E + F$, positive signed volume, and expected connected components.
   - Run the vertical ray-cast check to catch unmerged stacked Z-slabs / coplanar internal faces that trick slicers into printing dense internal top/bottom skins.
   ```bash
   uv run scripts/check_mesh.py part.stl --strict
   ```

2. **Multi-view, macro crease-edge & interactive WebGL visual inspection (`scripts/render_views.py`, `scripts/export_webgl_preview.py`)**
   - Render isometric detail + true-relative-scale top planform + front/side elevations **plus zoomed `~26°` crease-edge macro panels** of every rib, notch, fillet, and mating joint (whole-part renders hide local defects like heightfield sawtooths, nose beaks, and spline pinches).
   - For mechanical assemblies (lids, clips, stackable parts, mating fits), export a standalone zero-dependency **WebGL HTML preview** (`gl.enable(gl.DEPTH_TEST)` real Z-buffer, flat-shaded `gl.TRIANGLES` + `gl.POLYGON_OFFSET_FILL`, crease-only `gl.LINES`, orbit camera, and mechanism motion slider) that opens in any browser and also embeds cleanly in Wonderful Code GenUI (`show_ui`, `mode: "custom"`). Never use a 2D canvas painter's algorithm for overlapping 3D parts.
   - Visually inspect for inverted domes, piecewise kinks, scale surprises, clearance collisions, and missing font glyphs (stick to ASCII in matplotlib labels).
   ```bash
   uv run scripts/render_views.py part.3mf --out overview.png
   uv run scripts/export_webgl_preview.py --part Base=base.stl:#3b82f6 --part Lid=lid.stl:#f59e0b:0,65,0 --slider-label "Slide Lid" --out preview.html
   ```

3. **Headless Bambu Studio CLI slice & G-code audit (`scripts/audit_bambu_slice.py`)**
   - Slice headlessly and inspect `result.json` + `plate_1.gcode`:
     - `return_code == 0`
     - `Overhang wall` time near `0 s` on support-free parts
     - Low `Gap infill` time (no multi-minute radial buzz inside thin walls)
     - High `G2`/`G3` arc ratio on both `Outer wall` and `Inner wall` of curved features, and `< 1°` p90 corner angles on `G1`-to-`G1` curves
     - Effective config block (`; CONFIG_BLOCK_START` … `; CONFIG_BLOCK_END`) confirming custom overrides survived slicing
     - Optional `--cg` to integrate actual extruded filament `ΔE` per `(X, Y, Z)` segment for CG-critical parts
   ```bash
   uv run scripts/audit_bambu_slice.py part.3mf --expect wall_generator=classic --expect layer_height=0.1
   ```

4. **Independent review & failure-compendium check on non-trivial functional parts**
   - Check [references/failure-compendium.md](references/failure-compendium.md) for recurring mechanical/slicing traps (fused cantilever springs, bevel overshoot drift, layer-height Z-datum quantization, detent deadband, CW `manifold3d` polygon drops, template `.3mf` bleed-through).
   - For sliding/clipping mechanisms, validate tolerances with a quick `13–15 g` fit-test coupon (with physical V-notch IDs) before printing full parts.
   - Have a fresh reviewer inspect generator equations, pointwise overhang derivatives, mating clearances (full 2D cross-section at every Z-station), and sliced G-code metrics before printing.

## Packaging `.3mf` Files (`scripts/package_3mf.py`)

When packaging STL(s) into a Bambu Studio `.3mf` with custom settings or local reinforcement:

```bash
uv run scripts/package_3mf.py \
  --template base_profile.3mf \
  --part MainBody=body.stl \
  --modifier MainBody:HubReinforce=hub_mod.stl:wall_loops=5,sparse_infill_density=80%,sparse_infill_pattern=zig-zag \
  --set layer_height=0.1 \
  --set wall_generator=classic \
  --set detect_thin_wall=1 \
  --author "Your Name" \
  --out final_part.3mf
```

Critical `.3mf` rules (full details in [references/3mf-packaging.md](references/3mf-packaging.md)):
- Every modified key in `Metadata/project_settings.config` **must** also be listed in `"different_settings_to_system": ["process;", "filament;", "printer;"]` (always keep all 3 slots) or Bambu Studio silently reverts it on open.
- Never combine `sparse_infill_density: "100%"` with `"cubic"` or `"rectilinear"` (`return_code = -18`); use `"zig-zag"`.
- Normalize build-plate Z transform so `Z_plate = 0.000 mm`, strip stale `Metadata/slice_info.config`, and regenerate fresh thumbnails.

## 2D Artwork to Printable STL (`scripts/artwork_to_stl.py`)

For turning PNG artwork (with alpha) into a cookie cutter + mirrored impression stamp or an unmirrored display relief, then proofing the exported STL directly against the source image:

```bash
# Build cutter + mirrored stamp
uv run scripts/artwork_to_stl.py build artwork.png --out-dir out --height-mm 100

# Proof exported stamp STL against source artwork (magenta overlay + distance metrics)
uv run scripts/artwork_to_stl.py proof artwork.png out/stamp-100mm.stl --out out/overlay.png
```

## Reference Guides

Load the relevant reference when working on that problem class:
- [references/build123d-guide.md](references/build123d-guide.md) — Kernel decision matrix (`build123d` vs. `manifold3d`/`numpy` vs. `Shapely`), mandatory B-Rep invariant assertions, and 10 concrete OCCT/`build123d` traps.
- [references/design-and-slicing-rules.md](references/design-and-slicing-rules.md) — Eliminating toolpath jitter (4 mechanisms + Classic wall-width quantization formula), pointwise overhang slope floor, planar Layer-1 landing strips, $C^1/C^\infty$ smooth bounds, PLA durability & `modifier_part`, aero membranes & orthotropic layup, **print-confirmed Bambu A1 PLA clearance table (`0.12–0.15 mm` validated—never default to sloppy `0.30–0.50 mm` RepRap gaps)**, and fit-test coupons.
- [references/3mf-packaging.md](references/3mf-packaging.md) — Bambu `.3mf` internal archive schema, `different_settings_to_system` 3-slot lock, `modifier_part` XML wiring, build-plate transforms, and thumbnail generation.
- [references/artwork-to-3d.md](references/artwork-to-3d.md) — Alpha silhouette smoothing, distance-transform outer-ink stripping, Zhang-Suen thinning + dot recovery, `earcut` + `manifold` union, stamp X-mirroring, layer-quantized multi-level colour reliefs, and exported-STL overlay proofing.
- [references/interactive-preview.md](references/interactive-preview.md) — Standalone zero-dependency WebGL HTML viewer pattern (hardware `DEPTH_TEST` Z-buffer, `POLYGON_OFFSET_FILL`, feature-only crease edges, orbit camera, and mechanism sliders).
- [references/failure-compendium.md](references/failure-compendium.md) — Compendium of past mistakes & physical-print iterations (pre-print mechanical/G-code audit catches and post-print discoveries) to avoid repeating.
