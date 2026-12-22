# Choosing a CAD Kernel & `build123d` (OCCT B-Rep) Guide

Use the right geometry kernel for the part class. The verification, preview, `.3mf` packaging, and G-code audit pipeline is kernel-agnostic—every `.stl` / `.3mf` still goes through the same 4 gates.

---

## 1. Kernel Decision Matrix

| Part Class | Preferred Kernel | Why |
| :--- | :--- | :--- |
| **Mechanical / prismatic assemblies** (saddles, ribs, brackets, dovetails, enclosures, fillets, mating clearances, `.step` output) | **`build123d` (OCCT B-Rep)** | ~Half the LOC, exact analytic faces & `fillet()`/`chamfer()`, native `RigidJoint` assembly, exact `(a & b).volume == 0` collision checks, native `.step`, 2–3× lighter meshes. |
| **Twisted aero / math / deformed surfaces** (propellers, helicoids, elastica-bent wings) | **`numpy` + explicit triangulation (+ `manifold3d`)** | Vertex-level control over circular chord sagitta (`<= 0.001 mm`), blended span grids, iso-Z quad diagonals, and non-linear mesh deformation (OCCT cannot elastica-bend a ribbed B-Rep). |
| **Massive repetitive 3D boolean patterns** (150+ honeycomb cutouts across curved/beveled walls) | **`manifold3d`** *(or 2D sketch-then-extrude per flat face in `build123d`)* | 3D-boolean-subtracting hundreds of prisms in OCCT is slow (`20–90 s`) and coplanar-brittle vs. `< 0.5 s` in `manifold3d`. |
| **2D artwork → 3D** (cookie cutters, mirrored stamps, Zhang-Suen ink skeletons, multi-level colour reliefs) | **`Shapely` + `earcut` + `manifold3d`** | Handles noisy raster-derived polylines with thousands of micro-segments cleanly; OCCT chokes or silently amputates dirty polylines. |

---

## 2. Mandatory `build123d` Invariant Assertions

**Never trust `part.is_valid` alone.** OpenCascade returns `.is_valid == True` on `0.0 mm³` hollow shells and `99%`-amputated faces. Every `build123d` generator must assert:

```python
# 1. Non-empty single solid resting on Z = 0
assert part.is_valid
assert len(part.solids()) == 1, f"expected 1 solid, got {len(part.solids())}"
assert part.volume > V_MIN_MM3, f"suspicious volume {part.volume:.3f} mm3 (possible silent amputation or hollow shell)"
bb = part.bounding_box()
assert abs(bb.min.Z) < 1e-4, f"part not flush on Z=0: min.Z={bb.min.Z:.4f}"

# 2. Exact zero-interference across all seated pairs AND insertion-stroke poses
for (name_a, a), (name_b, b) in seated_and_stroke_pairs:
    overlap = (a & b).volume
    assert overlap < 1e-6, f"collision {name_a} x {name_b}: {overlap:.4f} mm3"

# 3. Critical cross-section area checks (catches spline pinch / waisting)
sec = part.intersect(bd.Plane.YZ.offset(x_station))
assert sec.area > MIN_AREA_MM2, f"pinched cross-section at X={x_station}: {sec.area:.2f} mm2"
```

Pair these assertions with **zoomed `~26°` crease-edge macro renders** of every fillet, notch, and mating joint—visual inspection caught a `Spline` tangent-whip pinch that passed `.is_valid`, `28/28` collision checks, `check_mesh.py --strict`, and `audit_bambu_slice.py`.

---

## 3. Ten Concrete `build123d` / OpenCascade Traps

1. **Unconstrained `loft(..., ruled=False)` plunging below `Z = 0`:**
   - Multi-station spline lofts can overshoot smoothly below the `Z = 0` print bed near upturned noses or boat-tails.
   - **Fix:** Use `ruled=True` where linear transitions are intended, or intersect orthogonal `XY ∩ XZ` piecewise `Spline + Line` extrusions + 3D `fillet()`, and always assert `abs(bb.min.Z) < 1e-4`.

2. **Silent `ShapeFix_Face` amputation while `.is_valid == True`:**
   - Self-looping high-knot `Spline` curves cause OCCT's `ShapeFix_Face` to silently discard `99%` of the face (e.g., `81.8 mm³ → 0.77 mm³`) with no exception and `.is_valid == True`. Mixing a long straight span (`124 mm`) with a tiny flare (`3 mm`) in one `Spline` can also throw `nanocct.Standard.Standard_TypeMismatch: TopoDS::Face`.
   - **Fix:** Split straight segments (`Line`) from curved transitions (`Spline` with sparse knots) and assert `part.volume > V_MIN_MM3`.

3. **`Spline(tangents=...)` `140×` tangent whip without `tangent_scalars`:**
   - Passing unit tangent vectors without `tangent_scalars` scales tangents by the full curve length, whipping small notches into pinched hourglass waists. Passes B-Rep, mesh, and G-code checks.
   - **Fix:** Always pass explicit `tangent_scalars`, assert critical cross-section areas, and inspect zoomed crease-edge renders.

4. **`offset(open_wire)` silently extrudes a `0.0 mm³` hollow `Shell`:**
   - Offsetting an open `FilletPolyline` returns a closed `Wire`, not a `Face`. Calling `extrude()` directly creates a `0.0 mm³` hollow surface `Shell` with `.is_valid == True`.
   - **Fix:** Always call `make_face()` before `extrude()` and assert `part.volume > V_MIN_MM3`.

5. **`FilletPolyline` crashes with `IndexError` on `180°` collinear points:**
   - Works when points bend (e.g. `7.5°` dihedral), crashes inside `objects_curve.py` (`filter_by(GeomType.CIRCLE)[0]`) when three consecutive points become collinear (`0.0°`).
   - **Fix:** Deduplicate/drop collinear intermediate points before passing to `FilletPolyline`, or guard `abs(angle) < 1e-3`.

6. **`RigidJoint.attach()` footguns:**
   - Wrapping `.wrapped` (`bd.Part(p.wrapped)`) silently fails to move parts on `attach()`—use `copy.copy(p)` instead.
   - `attach()` completely overwrites `part.location`, wiping out any prior `bd.Pos(...) * part` pre-shift; put offsets inside the child's own `RigidJoint` location.

7. **No elastica / non-linear sheet-metal bending:**
   - OCCT cannot non-linearly warp a flat-printed ribbed B-Rep into a flexed flight/assembled shape. Authoring a separate `build_*_assembled_brep()` introduces twin-divergence risk (a bug can hit the flat print part while the assembled preview looks clean).
   - **Fix:** Share all dimensional constants and profile helpers between flat and assembled builders, and run cross-section/macro audits on the **flat print part** itself, not just the assembled view.

8. **API naming traps:**
   - `FilletPolyline` vs. `RectangleRounded`
   - `tangent_scalars=` (not `scale=`, which raises `TypeError`)
   - `attach()` (not `connect_to()`, which emits `DeprecationWarning`)

9. **Never `extrude(..., taper=...)` a concave 2D union with acute V-corners:**
   - Drafting a 2D boolean union where angled ribs meet a spar at an acute corner pinches the concave V-corner inside-out into non-manifold boundary cracks.
   - **Clean pattern:** Extrude each **convex** strut individually slightly over-tall with draft, union in 3D, and intersect (`&`) once against a single planar/tapered roof solid. Every truss node is `100%` flush and watertight, with zero discrete strut-height steps (`~25 µm`).

10. **Custom `bd.Plane(x_dir=..., z_dir=...)` right-hand-rule handedness:**
    - Local axes follow $\hat{y} = \hat{z} \times \hat{x}$, so `bd.Plane(x_dir=(1, 0, 0), z_dir=(0, +1, 0))` points local `+Y` along **`-Z`** (upside-down sketch). Always verify local `+Y` direction before sketching on custom planes.
