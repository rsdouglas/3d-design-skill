# Interactive 3D HTML/WebGL Preview Pattern

Before slicing or printing mechanical assemblies (sliding lids, clips, stackable boxes, mating sockets), generate a standalone, zero-dependency HTML/WebGL viewer so clearances and motion can be inspected in any browser in 5 seconds—or embedded directly inside Wonderful Code's GenUI (`show_ui`, `mode: "custom"`).

## Core Technical Rules

1. **Always use WebGL with a real hardware Z-buffer (`gl.enable(gl.DEPTH_TEST)`):**
   - Never use a 2D `<canvas>` painter's algorithm (centroid depth-sorting). Painter's algorithm clips and z-fights badly on overlapping ribs, nested internal walls, clips, and straps.
   - Standard WebGL 1.0 works offline from `file://` in every browser with zero external libraries or CDN dependencies.

2. **Flat-shaded triangles + `POLYGON_OFFSET_FILL` + feature-only edges:**
   - Render solid faces as flat-shaded `gl.TRIANGLES` with `gl.enable(gl.POLYGON_OFFSET_FILL)` and `gl.polygonOffset(1.0, 1.0)`.
   - Extract **feature-only edges** (`gl.LINES`) where the dihedral angle between adjacent faces exceeds `~25°` (plus any boundary edges). This gives crisp CAD silhouettes without cluttering flat faces with diagonal triangle seams.

3. **Interactive inspection controls & edge view modes (`E` to cycle):**
   - Orbit drag (left-drag), pan (shift-drag / right-drag), zoom (wheel), double-click to reset camera.
   - **Edge modes** rendered in Pass 2 against the completed multi-part Pass-1 Z-buffer (`gl.depthMask(false)` + `gl.BLEND`):
     - **`Creases`:** Sharp `> 26°` dihedral & boundary edges (`gl.depthFunc(gl.LEQUAL)`).
     - **`X-Ray`:** Visible edges (`gl.LEQUAL`) **plus** occluded internal edges (`gl.GREATER`, tinted with each part's lightened color at `alpha = 0.32`) so hidden dovetails, mortises, and internal ribs are inspectable through solid walls.
     - **`Mesh`:** All STL triangle edges (built client-side from the triangle buffer—zero HTML size overhead) to inspect tessellation density.
     - **`CAD`** *(optional, when B-Rep edges are provided via `cad_edges_b64`)*: All exact OpenCascade B-Rep edges including fillet tangent seams.
     - **`Off`:** Clean shaded solids only.
   - Mechanism / explode slider with Play/Pause animation to inspect sliding lids, stacking engagement, and mating clearances along arbitrary `(dx, dy, dz)` travel vectors.
   - Per-part visibility toggles for multi-part assemblies.

4. **Coplanar reference geometry Z-fighting offset:**
   - When adding translucent dummy/reference geometry (such as a card deck or battery sitting inside an enclosure), offset its faces by `+0.2 mm` from coplanar inner floors/walls so WebGL does not produce Z-fighting triangulation streaks.

5. **Deform the *actual* flat-printed mesh for flex-assembled previews (never show a simplified B-Rep twin):**
   - When a part prints flat and flexes into its assembled pose (e.g., a flat-printed ribbed wing bent into camber + dihedral), deform the vertices of the actual flat-printed mesh in the `Assembled` view rather than displaying a simplified B-Rep stand-in—otherwise the `Plate` and `Assembled` tabs silently disagree on ribs, bosses, and pockets.

## Generating a Viewer (`scripts/export_webgl_preview.py`)

```bash
# Single .stl or .3mf
uv run scripts/export_webgl_preview.py model.3mf --out preview.html

# Multi-part mechanical assembly with sliding/stacking motion vector (dx,dy,dz in mm)
uv run scripts/export_webgl_preview.py \
  --part Base=base.stl:#3b82f6 \
  --part Lid=lid.stl:#f59e0b:0,65,0 \
  --slider-label "Slide Lid" \
  --out preview.html
```

Open `preview.html` directly in any browser—no local server or internet connection required.
