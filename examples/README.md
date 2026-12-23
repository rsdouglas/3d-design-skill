# Examples

Reference implementations demonstrating the two primary CAD authoring approaches supported by the `3d-design` skill:

- **`glider-build123d/`** — Mechanical/aerodynamic multi-part assembly authored in **`build123d` (OCCT B-Rep)** with `RigidJoint` mating, exact `(a & b).volume == 0` collision assertions, `.step` export, and Bambu `.3mf` packaging.
- **`launcher-propellers/`** — Three support-free shrouded launcher propellers authored as pure **`numpy` analytic 2-manifolds** (slotted hub/rim welds, sub-micron sagitta + iso-Z quad diagonals, pointwise overhang floor, strictly inset `100%` `zig-zag` hub-core modifiers, and BEMT physics simulation).
- **`stackable-card-box/`** — Parametric stackable honeycomb card box authored in **`manifold3d` + `numpy`** with empirically validated Bambu A1 PLA dovetail clearances, XY compliant cantilevers, and 200+ honeycomb cutouts.
