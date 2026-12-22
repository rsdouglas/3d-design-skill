# 3D Design & Print Verification Skill

An [Agent Skill](https://agentskills.io) and Python verification toolkit for AI agents designing 3D-printable parts (`.stl` / `.step` / `.3mf`), tuned for Bambu Lab FDM printers (`0.4 mm` nozzle, standard PLA).

Works with Claude Code, Wonderful Code, Cursor, Codex, and any agent supporting the Agent Skills specification.

## Install

```bash
npx skills add rsdouglas/3d-design-skill --skill 3d-design -g
```

Or clone manually:

```bash
git clone https://github.com/rsdouglas/3d-design-skill.git ~/.agents/skills/3d-design
```

## Requirements

- [uv](https://docs.astral.sh/uv/) (recommended — helper scripts declare inline PEP 723 dependencies) or Python 3.11+ with `pip install -r requirements.txt`
- [Bambu Studio](https://bambulab.com/en/download/studio) installed locally for headless slice & G-code auditing

## What's Inside

- **`SKILL.md`** — Kernel selection rules, 4-gate verification pipeline, and tool invocation instructions for agents.
- **`references/`**
  - [`build123d-guide.md`](references/build123d-guide.md) — When to author in `build123d` (OCCT B-Rep) vs. `manifold3d`/`numpy` vs. `Shapely`, mandatory B-Rep assertions, and OCCT traps.
  - [`design-and-slicing-rules.md`](references/design-and-slicing-rules.md) — Toolpath jitter elimination, Classic wall quantization, pointwise overhang floors, Layer-1 landing strips, empirical A1 PLA tolerances, and fit-test coupons.
  - [`3mf-packaging.md`](references/3mf-packaging.md) — Bambu `.3mf` archive schema, `different_settings_to_system` 3-slot lock, `modifier_part` wiring, and preventing template bleed-through.
  - [`artwork-to-3d.md`](references/artwork-to-3d.md) — PNG/alpha artwork to cookie cutters, mirrored stamps, and layer-quantized colour reliefs with exported-STL overlay proofing.
  - [`interactive-preview.md`](references/interactive-preview.md) — Standalone zero-dependency WebGL HTML viewer pattern (hardware Z-buffer, flat-shaded triangles, feature-only crease edges, mechanism sliders).
  - [`failure-compendium.md`](references/failure-compendium.md) — Compendium of past physical-print iterations and pre-print mechanical/G-code audit catches.
- **`scripts/`** — Standalone utilities invoked by the agent (`check_mesh.py`, `audit_bambu_slice.py`, `package_3mf.py`, `render_views.py`, `export_webgl_preview.py`, `artwork_to_stl.py`).
- **`examples/`** — Reference builds comparing the two main CAD authoring approaches (`glider-build123d/` and `stackable-card-box/`).

## License

MIT
