# Bambu Studio `.3mf` Packaging Reference

Bambu Studio `.3mf` files are ZIP archives following the 3MF Production Extension plus Bambu-specific metadata under `Metadata/`.

## Archive Layout

```
[Content_Types].xml
_rels/.rels
3D/3dmodel.model                   # Top-level scene + <item transform=...> plate placement + creator metadata
3D/_rels/3dmodel.model.rels        # Relationships to 3D/Objects/*.model
3D/Objects/object_N.model          # Actual vertex/triangle meshes (referenced by p:path)
Metadata/project_settings.config   # JSON slicer profile + different_settings_to_system
Metadata/model_settings.config     # XML object/part hierarchy, modifier_part overrides, plate assembly
Metadata/_rels/model_settings.config.rels
Metadata/plate_1.png               # Isometric plate preview
Metadata/top_1.png                 # Top-down plate preview
Metadata/plate_no_light_1.png      # Flat silhouette preview
Auxiliaries/.thumbnails/           # thumbnail_3mf.png, thumbnail_middle.png, thumbnail_small.png
```

## Critical Rules & Traps

### 1. The `different_settings_to_system` 3-Slot Lock

Overwriting keys in `Metadata/project_settings.config` does **nothing** when Bambu Studio opens the `.3mf` unless every modified key name is also appended to the matching semicolon-separated slot inside `"different_settings_to_system"`:

```json
"different_settings_to_system": [
  "layer_height;wall_generator;detect_thin_wall;wall_loops;",
  "",
  ""
]
```

- Slot `0`: Process settings (`layer_height`, `wall_generator`, `sparse_infill_density`, etc.)
- Slot `1`: Filament settings
- Slot `2`: Printer settings
- **Always preserve all 3 list elements.** Collapsing to a 1-element list drops filament/printer overrides.

### 2. `100%` Infill Pattern Rejection (`return_code = -18`)

Bambu Studio rejects `"cubic"` or `"rectilinear"` at `100%` `sparse_infill_density` with `return_code = -18`. Always use `"sparse_infill_pattern": "zig-zag"` (or `"alignedrectilinear"`) whenever setting `100%` density on a part or a `modifier_part`.

### 3. Local Reinforcement via `modifier_part`

Embed a closed watertight mesh inside the same `<object>` in `3D/Objects/object_N.model` (referenced as a `<component>` of the parent object in `3D/3dmodel.model`), then mark it `subtype="modifier_part"` in `Metadata/model_settings.config`:

```xml
<object id="7">
  <metadata key="name" value="2_Fuselage_Datum_Pod"/>
  <metadata key="extruder" value="1"/>
  <part id="4" subtype="normal_part">
    <metadata key="name" value="body"/>
    <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>
  </part>
  <part id="6" subtype="modifier_part">
    <metadata key="name" value="nose_ballast"/>
    <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>
    <metadata key="sparse_infill_density" value="100%"/>
    <metadata key="sparse_infill_pattern" value="zig-zag"/>
  </part>
</object>
```

**Inset-core rule (preventing exterior wall steps):** Never let a `modifier_part` with a different `wall_loops` count cross the outer surface. In Bambu Studio, a modifier box touching or poking through the outer skin splits the outer perimeter into two butt-joined loops at the modifier boundary—creating a visible `~0.15 mm` vertical step and a weak internal butt-weld. Model density/ballast modifiers as an **inset internal core** (`>= 2 × wall_width`, e.g. `>= 0.88 mm` inside the outer shell, `0.0 mm³` external protrusion) and omit exterior `wall_loops` overrides.

### 4. Build Plate Transform (`Z_plate = 0.000 mm`)

If a mesh's minimum Z is `z_min`, set the `<item>` transform in `3D/3dmodel.model` to:

```xml
<item objectid="5" transform="1 0 0 0 1 0 0 0 1 128 128 -z_min" printable="1"/>
```

and keep `Metadata/model_settings.config` (`assemble_item` / `source_offset_z`) consistent so the part rests flush at `Z = 0.000 mm` centered on the `256 × 256 mm` plate.

### 5. Headless CLI Slicing Quirk

```bash
mkdir -p /tmp/bs_check
/Applications/BambuStudio.app/Contents/MacOS/BambuStudio \
  --slice 0 --outputdir /tmp/bs_check /path/to/part.3mf
```

- If passing `--export-3mf`, pass only a filename **relative to `--outputdir`**, never an absolute path, or BambuStudio drops a stray `result.json` into `cwd`.
- Never copy stale `Metadata/slice_info.config` from a template `.3mf`.
- Always regenerate `Metadata/plate_1.png`, `Metadata/top_1.png`, and `Auxiliaries/.thumbnails/*` from the actual mesh so Bambu Studio and the printer touchscreen display the real part.

### 6. Template `.3mf` Settings Bleed-Through

Reusing a template `.3mf` from a different part class silently inherits its overrides (e.g., a rotational propeller template brings `concentric` top/bottom/internal solid patterns and `auto_brim` into a prismatic box). When packaging prismatic parts from a shared template, explicitly pass:
- `--set top_surface_pattern=monotonicline`
- `--set bottom_surface_pattern=monotonic`
- `--set internal_solid_infill_pattern=monotonic`
- `--set brim_type=no_brim`

and assert them in `audit_bambu_slice.py --expect ...`.
