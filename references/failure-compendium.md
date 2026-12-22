# Failure & Iteration Compendium (Pre-Print Audits & Physical Prints)

Concrete mistakes caught either **after physical printing** or **during pre-print mechanical/G-code audits** (Bambu Lab A1, `0.4 mm` nozzle, standard PLA). Review this checklist before committing to a full print.

---

## A. Discovered After Physical Printing

1. **Imperceptible compliant detent interference (`0.066–0.165 mm`/side)**
   - **Failure:** On a `0.4 mm` nozzle, `< 0.17 mm` horizontal nub interference per side disappears into nozzle corner rounding and rail play—the detent feels nonexistent.
   - **Fix:** For a tactile PLA click on an `11.5 mm × 1.22 mm` cantilever beam, target **`~0.60 mm` net horizontal deflection per side** (`0.80 mm` nub at `0.12 mm` perpendicular rail clearance → `< 0.9%` bending strain).

2. **Oversized V-pocket deadband (`~2 mm` free lid play before detent engages)**
   - **Failure:** A `0.85 mm` deep × `4.6 mm` wide (`half_y = 2.3 mm`) V-pocket with a gentle `21.8°` ramp + `0.20 mm` rear stop play + nozzle rounding lets a closed lid drift `~2 mm` before the nub climbs the opening ramp.
   - **Fix:** Shift the pocket `0.35 mm` toward the stop and tighten/steepen both pocket (`depth 0.72 mm, half_y 1.65 mm`) and nub (`protrusion 0.80 mm, half_y 1.50 mm`) so the seated nub rests directly against the opening ramp.

3. **Unnecessary Z-stretching of regular wall hexagons**
   - **Failure:** Stretching wall hexagons `1.45×` in Z to steepen `30°` roofs to `40°` made them look visibly distorted (tall diamonds) on the printed part.
   - **Fix:** On a Bambu A1 (`0.20 mm` layers, PLA), short `~2.9 mm` regular-hex roof facets (`HEX_R = 3.8 mm`, `rib = 1.45 mm`) print cleanly without Z-distortion.

4. **Nominal spec vs. real measured object + accessories**
   - **Failure:** Designing to nominal Bridge card specs (`56 × 87 × 34 mm`) would have pinched a real Monopoly Deal deck + folded paper rules (`57 × 88 × 35 mm`) on a `57.2 mm` opening.
   - **Fix:** Always measure the actual physical object including manuals, sleeves, or rubber bands before printing full parts.

---

## B. Caught in Pre-Print Mechanical & G-Code Audits

5. **Inward dovetail narrowing the loading opening below object width**
   - **Failure:** A `2.50 mm` tall `45°` inward dovetail narrowed a `57.4 mm` cavity to a `52.4 mm` top opening, blocking vertical drop-in of `56–57 mm` cards.
   - **Fix:** Add a `45°` support-free outward side-wall cornice flare (`2.40 mm`/side) below the groove, preserving full vertical drop-in clearance and creating a flat `2.40 mm` lid bearing shelf with zero cavity intrusion.

6. **Cantilever spring inadvertently fused to an upper roof**
   - **Failure:** Cutting a relief slot only on the inward side of a center-island spring left its outward face continuously fused to the `Z = 2.00–3.20 mm` channel roof (`31` G-code crossings).
   - **Fix:** Open the roof (`roof_cut`) over the full active spring length and audit sliced G-code to confirm **zero** extrusions cross either side of the beam.

7. **Boolean overshoot corrupting `45°` slopes**
   - **Failure:** Extending a `45°` bevel polygon by `±eps` in Z without also shifting X by `±eps` silently turns `45.00°` into `46.08°` and drifts mating clearances across Z.
   - **Fix:** Always shift X and Z together along the bevel slope vector when overshooting booleans.

8. **Missing lower bearing ledge on flush slide-lids**
   - **Failure:** A beveled lid narrower than the cavity drops straight into an empty box if no bearing shelf establishes a repeatable lower Z datum.
   - **Fix:** Include an explicit horizontal bearing shelf under the lid edges.

9. **Axis-aligned vertical detents on an inclined `45°` face**
   - **Failure:** Placing a vertical nub/pocket on a `45°` bevel causes protrusion to vary across Z—exceeding the relief slot at the top while burying the female pocket behind solid wall at the bottom.
   - **Fix:** Affine-shear nubs, pockets, relief slots, and rounded roots parallel to the bevel plane.

10. **Layer-height quantization shifting mated/stacked clearances**
    - **Failure:** A `42.70 mm` CAD rim slices to `42.80 mm` at `0.20 mm` layers, doubling a `0.10 mm` lid recess to `0.20 mm` and tightening an assembled `45°` stacking rail by $r/\sqrt{2}$.
    - **Fix:** Quantize critical mating Z datums to exact integer multiples of `layer_height` (e.g. dead-flush `2.40 mm` lid in `2.40 mm` groove → `42.60 mm` = 213 layers).

11. **Wide recessed base groove + mid-air cutout vs. twin slim channels**
    - **Failure:** A `27.8 mm` wide base groove with a floor window created an unsupported mid-air rectangular perimeter loop (`16.0 s` `Overhang wall`).
    - **Fix:** Split into **twin `4.5 mm` recessed channels separated by a flat `Z = 0` center island**—cut `Overhang wall` from `16.0 s` to `0.44 s` (`97.3%` reduction) and gave rock-solid flat bed/table contact.

12. **Reversed stop kinematics on stacked sliding parts**
    - **Failure:** Unclipping an upper stacked box could drag the lower box's lid open if stop directions align the wrong way.
    - **Fix:** Orient stops so unclipping Box 2 pushes Box 1's lid *harder closed* against its rear stop.

13. **Silent clockwise (CW) polygon drop in `manifold3d.CrossSection`**
    - **Failure:** Clockwise 2D polygons silently produce empty extrusions in `manifold3d.CrossSection` (physical V-notch ID markers vanished without raising an error).
    - **Fix:** Enforce `_ensure_ccw()` (positive signed area) inside every `extrude_x`/`extrude_y`/`extrude_z` helper.

14. **Template `.3mf` settings bleed-through**
    - **Failure:** Reusing a rotational/propeller `.3mf` template for a prismatic box silently inherited `concentric` top/bottom/internal solid patterns and `auto_brim`.
    - **Fix:** Explicitly set `top_surface_pattern=monotonicline`, `bottom_surface_pattern=monotonic`, `internal_solid_infill_pattern=monotonic`, and `brim_type=no_brim` on prismatic parts, and verify `Metadata/project_settings.config` + sliced `CONFIG_BLOCK`.

15. **Rasterizing narrow angled features onto an axis-aligned heightfield**
    - **Failure:** Sampling `0.82 mm`-wide `±45°` diagonal ribs onto a `~0.55 × 0.45 mm` `(span, chord)` heightfield produced jagged sawtooth ribs that passed every mesh and slicer check until spotted visually.
    - **Fix:** Build steep/angled ribs, bosses, and tenons as exact vector primitives (3D frustums/extrusions or B-Rep `SlotOverall`), never raster heightfields.

16. **Sub-nozzle snap undercuts (`55 µm`) vs. slide-and-lock dual-bridge pockets**
    - **Failure:** A `0.055 mm` (`55 µm`) vertical snap-clevis lip is buried inside `0.4 mm` nozzle corner-rounding noise.
    - **Fix:** Replace tiny vertical snap lips with **slide-and-lock dual-bridge pockets**: over-travel into a deep front pocket, swing flat, slide back under a solid 4-layer bridged rear roof (`~0.90 mm` positive mechanical capture, `16×` larger), and drop a notch over a spar/pin to lock X.

17. **Proud snap bumps vs. `45°` recessed snap-grooves**
    - **Failure:** Proud cheek bumps force overlapping seated CAD geometry (breaking exact `(a & b).volume == 0` assertions) and keep PLA under constant resting creep.
    - **Fix:** Let clamp hooks flex briefly over outer cheeks during push-on, then drop into `45°` support-free recessed grooves with `0.08 mm` seated clearance (`0.000000 mm³` interference, zero resting stress).

18. **Relying on whole-part renders without zoomed macro crease-edge panels**
    - **Failure:** Jagged heightfield ribs, a nose-tip beak, and a `Spline` V-notch hourglass pinch all passed `check_mesh.py --strict`, `audit_bambu_slice.py`, and full-part 4-view renders.
    - **Fix:** Always inspect zoomed `~26°` crease-edge macro renders of every rib, notch, fillet, and mating joint before presenting or printing.
