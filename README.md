# 3D Design & Print Verification Skill

A reusable [Agent Skill](https://agentskills.io) and standalone Python toolkit for designing, previewing, packaging, slice-verifying, and auditing 3D-printable parts (`.stl` / `.3mf`) for FDM printers (tuned for Bambu Lab A1/P1S/X1C, `0.4 mm` nozzle, standard PLA).

Works with Claude Code, Wonderful Code, Cursor, Codex, and any agent supporting the Agent Skills specification.

## What's Inside

- **`SKILL.md`** — Core 4-gate verification pipeline and workflow rules.
- **`references/`**
  - [`design-and-slicing-rules.md`](references/design-and-slicing-rules.md) — Toolpath jitter elimination (sagitta, Classic wall quantization, concentric annular skins, iso-Z quad diagonals), pointwise overhang floors, planar Layer-1 landing strips, $C^1/C^\infty$ smooth bounds, PLA durability, and aero membrane layups.
  - [`3mf-packaging.md`](references/3mf-packaging.md) — Bambu `.3mf` archive anatomy, `different_settings_to_system` 3-slot lock, `modifier_part` wiring, 100% infill `zig-zag` requirement, and build-plate transforms.
  - [`artwork-to-3d.md`](references/artwork-to-3d.md) — PNG/alpha artwork to cookie cutters, mirrored stamps, and layer-quantized multi-level colour reliefs, with quantitative exported-STL overlay proofing.
  - [`interactive-preview.md`](references/interactive-preview.md) — Standalone zero-dependency WebGL HTML preview pattern (hardware Z-buffer `DEPTH_TEST`, flat-shaded triangles + `POLYGON_OFFSET_FILL`, crease-only edges, orbit camera, and mechanism sliders).
  - [`failure-compendium.md`](references/failure-compendium.md) — Compendium of past physical-print iterations and pre-print mechanical/G-code audit catches to avoid repeating.
- **`scripts/`** — Standalone CLI utilities with PEP 723 inline dependencies (run directly with [`uv run`](https://docs.astral.sh/uv/) or with a Python venv via `requirements.txt`):
  - `check_mesh.py` — Watertightness, Euler $\chi$, signed volume, connected components, and vertical ray-cast internal-face check (`.stl` / `.3mf`).
  - `audit_bambu_slice.py` — Headless Bambu Studio CLI slice + G-code audit (`result.json`, overhang/gap-infill times, `G2`/`G3` arc ratios, `G1` corner-angle percentiles, effective config verification, and extruded-$\Delta E$ CG integration).
  - `package_3mf.py` — Package STL parts + `modifier_part` volumes into a clean Bambu `.3mf` with proper `different_settings_to_system` locking, `Z = 0` plate placement, creator metadata, and fresh thumbnails.
  - `render_views.py` — Multi-view engineering overview PNG (isometric + true-scale top planform + front/side elevations) for `.stl` / `.3mf`.
  - `export_webgl_preview.py` — Export `.stl` / `.3mf` part(s) into a single, zero-dependency HTML/WebGL viewer with real hardware Z-buffer, feature-only crease edges, orbit controls, part toggles, and mechanism motion slider.
  - `artwork_to_stl.py` — PNG-with-alpha to watertight cutter & stamp STLs + independent exported-STL magenta overlay and ink-distance fidelity proof.

## Install

```bash
npx skills add rsdouglas/3d-design-skill --skill 3d-design -g
```

### Manual install

```bash
git clone https://github.com/rsdouglas/3d-design-skill.git ~/.agents/skills/3d-design
```

## Requirements

- [uv](https://docs.astral.sh/uv/) (recommended — scripts declare inline PEP 723 dependencies) **or** Python 3.11+ with `pip install -r requirements.txt`
- [Bambu Studio](https://bambulab.com/en/download/studio) installed locally for `scripts/audit_bambu_slice.py` (defaults to `/Applications/BambuStudio.app/Contents/MacOS/BambuStudio` on macOS; override via `--bambu-bin` or `BAMBU_STUDIO_BIN`)

## Quick CLI Examples

```bash
# 1. Mesh & ray-cast internal-face check
uv run scripts/check_mesh.py model.stl --strict

# 2. Multi-view PNG & interactive standalone WebGL HTML preview
uv run scripts/render_views.py model.3mf --out preview.png
uv run scripts/export_webgl_preview.py --part Base=base.stl:#3b82f6 --part Lid=lid.stl:#f59e0b:0,65,0 --slider-label "Slide Lid" --out preview.html

# 3. Headless Bambu Studio slice & G-code audit (+ extruded CG)
uv run scripts/audit_bambu_slice.py model.3mf --cg --expect wall_generator=classic

# 4. Package STLs + modifier_part into a clean Bambu .3mf
uv run scripts/package_3mf.py \
  --template template.3mf \
  --part Body=body.stl \
  --modifier Body:Reinforce=reinforce.stl:wall_loops=5,sparse_infill_density=80%,sparse_infill_pattern=zig-zag \
  --set layer_height=0.1 \
  --set wall_generator=classic \
  --out output.3mf

# 5. Convert PNG artwork to cookie cutter + mirrored stamp and proof STL fidelity
uv run scripts/artwork_to_stl.py build art.png --out-dir out --height-mm 100
uv run scripts/artwork_to_stl.py proof art.png out/stamp-100mm.stl --out out/overlay.png
```

## License

MIT
