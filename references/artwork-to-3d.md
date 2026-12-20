# 2D Artwork to Printable 3D Parts (Cutters, Stamps & Colour Reliefs)

Workflow for turning PNG illustrations or photos into watertight cookie cutters, mirrored impression stamps, and layer-quantized multi-level colour reliefs—and proving that the exported STL actually matches the source artwork.

---

## 1. Outline Cutter & Mirrored Impression Stamp from PNG + Alpha

Implemented in `scripts/artwork_to_stl.py`.

1. **Alpha silhouette extraction & smoothing:**
   - Threshold the alpha channel (`alpha > 100`) and extract the largest external contour via `cv2.findContours(..., cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)`.
   - Scale to nominal height (e.g., `100 mm`).
   - Apply morphological close (`poly.buffer(+0.65).buffer(-0.65)`) + `simplify(0.16, preserve_topology=True)` to remove raster teeth and acute corners that trap dough.
   - Re-scale once more so nominal height is exact after smoothing.

2. **Three-tier cutter profile (print flange down):**
   - **Flange:** `poly.buffer(3.5).difference(poly)`, `Z = 0 → 2.4 mm`
   - **Body:** `poly.buffer(1.6).difference(poly)`, `Z = 2.35 → 10.0 mm` (`0.05 mm` Z-overlap for clean boolean union)
   - **Cutting edge:** `poly.buffer(0.8).difference(poly)`, `Z = 9.95 → 13.0 mm`
   - Extrude with `trimesh.creation.extrude_polygon(..., engine="earcut")` and merge with `trimesh.boolean.union(..., engine="manifold")`.

3. **Interior ink tracing via Zhang-Suen thinning:**
   - Extract dark ink pixels: `(rgb.max(axis=2) < 80) & (alpha > 160)`.
   - Compute `cv2.distanceTransform` on the filled silhouette and zero out ink within `~3.6 px` of the outer boundary so the stamp does not duplicate the cutter outline.
   - Run **Zhang-Suen skeleton thinning** to preserve exact centerline topology without hand-approximating curves.
   - Filter tiny antialias speckles (`area < 5 px`) via 8-connected components.
   - **Small-dot recovery:** Closed tiny ink rings (nostrils, eyes, buttons) thin to a single pixel or vanish; recover raw ink components with small area/bounding box (e.g. `15 <= area <= 65`, `w,h <= 9 px`) as circular `Point.buffer(0.6 mm)` dots.
   - Vectorize 8-connected skeleton neighbor pairs into `LineString` segments, `unary_union`, buffer to uniform printable ridge width (`0.85 mm` = `buffer(0.425, quad_segs=8)`), smooth stair-steps (`buffer(+0.13).buffer(-0.13)`), and intersect with an inset backing plate (`poly.buffer(-1.3)`).

4. **Coordinate system & stamp mirroring:**
   - Image Y points down; 3D Cartesian Y points up (`diag([1, -1, 1, 1])`).
   - **Stamps must be mirrored in X** (`diag([-1, -1, 1, 1])`) so that printing relief-up and pressing face-down into dough produces an impression matching the original artwork.
   - **Display reliefs are NOT mirrored in X** (`diag([1, -1, 1, 1])`).

---

## 2. Layer-Quantized Multi-Level Colour Reliefs

When turning multi-colour artwork into a single-nozzle filament-swap or tactile relief (e.g. `0.20 mm` layer height):

- Quantize every height step to an exact integer multiple of layer height (e.g. `0.60 mm` = 3 × `0.20 mm` layers for crisp colour opacity, or `0.20 mm` for subtle recessed lines).
- Build distinct Z-levels cleanly via `manifold` boolean union/difference so top faces land at exact, verifiable Z coordinates (`assert set(levels) == {0.0, 1.2, 1.4, 2.0, 2.6}`).
- When extending features (like forehead stripes) to the silhouette edge, extend open endpoints along their tangent direction and `.intersection(backing)` so no thin unraised lip remains at the perimeter.

---

## 3. Mandatory Exported-STL Overlay Proof

Never trust the intermediate 2D polygons alone—always reload the **exported `.stl` from disk** and prove registration against the source image (`scripts/artwork_to_stl.py proof`):

1. Select top-face triangles (`z ≈ z_max` with upward normal `nz > 0.9`).
2. Undo the STL translation/scale (and X-mirror if it's a stamp) to map triangles back into source-image pixel space.
3. Rasterize the actual STL top faces into a mask and alpha-composite magenta (`60%` opacity) over the mirrored reference image.
4. Compute `cv2.distanceTransform` from the source black ink and report:
   - `% of STL ridge area within 0.6 mm of source ink`
   - `95th percentile distance (mm)`
