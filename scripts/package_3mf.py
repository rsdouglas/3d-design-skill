#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "trimesh>=4.0",
#   "matplotlib>=3.8",
#   "pillow>=10.0",
# ]
# ///
"""Package STL part(s) and optional modifier_part volumes into a clean Bambu Studio .3mf.

Handles all Bambu .3mf packaging invariants automatically:
- Updates Metadata/project_settings.config AND appends every modified key to the
  correct slot of `different_settings_to_system` (strictly preserving all 3 slots)
- Guards against 100% infill + cubic/rectilinear rejection (enforces zig-zag)
- Normalizes Z_plate = 0.000 mm centered on the build plate (default 256x256)
- Strips stale Metadata/slice_info.config
- Writes Author/Copyright metadata in 3D/3dmodel.model
- Renders fresh Metadata/plate_1.png, Metadata/top_1.png, and Auxiliaries/.thumbnails/*
"""

from __future__ import annotations

import argparse
import datetime
import io
import json
import sys
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
from PIL import Image
import trimesh


def append_diff_key(slots: list[str], slot_idx: int, key: str) -> None:
    while len(slots) < 3:
        slots.append("")
    existing = [k for k in slots[slot_idx].split(";") if k]
    if key not in existing:
        existing.append(key)
    slots[slot_idx] = ";".join(sorted(existing)) + ";"


def mesh_to_xml_object(obj_id: int, mesh: trimesh.Trimesh) -> str:
    v_lines = [
        f'     <vertex x="{v[0]:.5f}" y="{v[1]:.5f}" z="{v[2]:.5f}"/>'
        for v in mesh.vertices
    ]
    t_lines = [
        f'     <triangle v1="{f[0]}" v2="{f[1]}" v3="{f[2]}"/>'
        for f in mesh.faces
    ]
    return "\n".join(
        [
            f'  <object id="{obj_id}" type="model">',
            "   <mesh>",
            "    <vertices>",
            *v_lines,
            "    </vertices>",
            "    <triangles>",
            *t_lines,
            "    </triangles>",
            "   </mesh>",
            "  </object>",
        ]
    )


def render_thumbnail(meshes: list[trimesh.Trimesh], elev: float, azim: float, size: tuple[int, int]) -> bytes:
    combined = trimesh.util.concatenate(meshes)
    tris = combined.triangles
    if len(tris) > 20000:
        tris = tris[np.linspace(0, len(tris) - 1, 20000, dtype=int)]
    bmin, bmax = combined.bounds
    ext = np.maximum(combined.extents, 1e-3)

    fig = plt.figure(figsize=(size[0] / 100.0, size[1] / 100.0), dpi=100, facecolor="#e9ecef")
    ax = fig.add_subplot(111, projection="3d", facecolor="#e9ecef")
    pc = Poly3DCollection(
        tris,
        facecolors="#2563eb",
        shade=True,
        lightsource=LightSource(azdeg=315, altdeg=45),
        linewidths=0.0,
    )
    ax.add_collection3d(pc)
    ax.set_xlim(bmin[0], bmax[0])
    ax.set_ylim(bmin[1], bmax[1])
    ax.set_zlim(bmin[2], bmax[2])
    ax.set_box_aspect(ext)
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    plt.subplots_adjust(left=0, right=1, top=1, bottom=0)

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=100, facecolor=fig.get_facecolor())
    plt.close(fig)
    return buf.getvalue()


def parse_kv_list(items: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"Expected key=value, got: {item!r}")
        k, v = item.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Package STL parts & modifiers into a Bambu Studio .3mf.")
    ap.add_argument("--template", type=Path, required=True, help="Base Bambu Studio .3mf providing printer/filament profile")
    ap.add_argument("--part", action="append", required=True, help="Part spec: Name=/path/to/part.stl (repeatable)")
    ap.add_argument(
        "--modifier",
        action="append",
        default=[],
        help="Modifier spec: ParentName:ModName=/path/to/mod.stl:k1=v1,k2=v2 (repeatable)",
    )
    ap.add_argument("--set", dest="proc_sets", action="append", default=[], help="Process override key=value (slot 0)")
    ap.add_argument("--filament-set", dest="fil_sets", action="append", default=[], help="Filament override key=value (slot 1)")
    ap.add_argument("--printer-set", dest="prt_sets", action="append", default=[], help="Printer override key=value (slot 2)")
    ap.add_argument("--plate-size", type=float, default=256.0, help="Square build plate size in mm (default: 256)")
    ap.add_argument("--author", default="", help="Creator/Copyright metadata string")
    ap.add_argument("--out", type=Path, required=True, help="Output .3mf path")
    args = ap.parse_args()

    # Parse parts
    parts: dict[str, trimesh.Trimesh] = {}
    for spec in args.part:
        if "=" not in spec:
            raise SystemExit(f"Invalid --part {spec!r}; expected Name=/path/to/file.stl")
        name, pstr = spec.split("=", 1)
        mesh = trimesh.load(Path(pstr), force="mesh")
        parts[name.strip()] = mesh

    # Parse modifiers
    modifiers: dict[str, list[tuple[str, trimesh.Trimesh, dict[str, str]]]] = {k: [] for k in parts}
    for spec in args.modifier:
        try:
            head, rest = spec.split("=", 1)
            parent, mod_name = head.split(":", 1)
            if ":" in rest:
                mpath, kv_str = rest.split(":", 1)
                kvs = parse_kv_list([x for x in kv_str.split(",") if x])
            else:
                mpath, kvs = rest, {}
        except ValueError:
            raise SystemExit(f"Invalid --modifier {spec!r}; expected Parent:Mod=/path.stl:k=v,k2=v2")
        if parent not in parts:
            raise SystemExit(f"Modifier parent {parent!r} not found in --part names: {list(parts)}")
        if kvs.get("sparse_infill_density") == "100%" and kvs.get("sparse_infill_pattern") in ("cubic", "rectilinear"):
            raise SystemExit("Bambu Studio rejects 100% infill with cubic/rectilinear; use sparse_infill_pattern=zig-zag")
        modifiers[parent].append((mod_name.strip(), trimesh.load(Path(mpath), force="mesh"), kvs))

    proc_ov = parse_kv_list(args.proc_sets)
    fil_ov = parse_kv_list(args.fil_sets)
    prt_ov = parse_kv_list(args.prt_sets)

    # Read template project_settings.config and update with 3-slot different_settings_to_system
    with zipfile.ZipFile(args.template, "r") as tz:
        if "Metadata/project_settings.config" not in tz.namelist():
            raise SystemExit(f"Template {args.template} missing Metadata/project_settings.config")
        proj_cfg = json.loads(tz.read("Metadata/project_settings.config"))
        template_files = {
            n: tz.read(n)
            for n in tz.namelist()
            if n in ("[Content_Types].xml", "_rels/.rels", "Metadata/filament_sequence.json", "Metadata/cut_information.xml")
        }

    diff_slots = list(proj_cfg.get("different_settings_to_system", ["", "", ""]))
    for slot_idx, ov in ((0, proc_ov), (1, fil_ov), (2, prt_ov)):
        for k, v in ov.items():
            proj_cfg[k] = v
            append_diff_key(diff_slots, slot_idx, k)
    proj_cfg["different_settings_to_system"] = diff_slots

    if proj_cfg.get("sparse_infill_density") == "100%" and proj_cfg.get("sparse_infill_pattern") in ("cubic", "rectilinear"):
        raise SystemExit("Bambu Studio rejects 100% infill with cubic/rectilinear; set --set sparse_infill_pattern=zig-zag")

    # Build 3D/Objects/object_1.model, 3D/3dmodel.model, and Metadata/model_settings.config
    center_xy = args.plate_size / 2.0
    sub_objects_xml: list[str] = []
    top_objects_xml: list[str] = []
    build_items_xml: list[str] = []
    model_settings_objs: list[str] = []
    plate_instances: list[str] = []
    assemble_items: list[str] = []
    all_placed_meshes: list[trimesh.Trimesh] = []

    next_id = 1
    for part_name, mesh in parts.items():
        part_id = next_id
        next_id += 1
        sub_objects_xml.append(mesh_to_xml_object(part_id, mesh))

        comp_lines = [f'    <component p:path="/3D/Objects/object_1.model" objectid="{part_id}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>']
        ms_parts = [
            f'    <part id="{part_id}" subtype="normal_part">',
            f'      <metadata key="name" value="{part_name}"/>',
            '      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>',
            "    </part>",
        ]

        for mod_name, mod_mesh, mod_kvs in modifiers[part_name]:
            mod_id = next_id
            next_id += 1
            sub_objects_xml.append(mesh_to_xml_object(mod_id, mod_mesh))
            comp_lines.append(
                f'    <component p:path="/3D/Objects/object_1.model" objectid="{mod_id}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>'
            )
            ms_parts.append(f'    <part id="{mod_id}" subtype="modifier_part">')
            ms_parts.append(f'      <metadata key="name" value="{mod_name}"/>')
            ms_parts.append('      <metadata key="matrix" value="1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"/>')
            for mk, mv in mod_kvs.items():
                ms_parts.append(f'      <metadata key="{mk}" value="{mv}"/>')
            ms_parts.append("    </part>")

        parent_id = next_id
        next_id += 1
        top_objects_xml.append(
            "\n".join([f'  <object id="{parent_id}" type="model">', "   <components>", *comp_lines, "   </components>", "  </object>"])
        )

        # Center XY on build plate and sit flush at Z_plate = 0.000
        bmin, bmax = mesh.bounds
        tx = center_xy - 0.5 * (bmin[0] + bmax[0])
        ty = center_xy - 0.5 * (bmin[1] + bmax[1])
        tz = -bmin[2]
        build_items_xml.append(
            f'  <item objectid="{parent_id}" transform="1 0 0 0 1 0 0 0 1 {tx:.5f} {ty:.5f} {tz:.5f}" printable="1"/>'
        )
        placed = mesh.copy()
        placed.apply_translation([tx, ty, tz])
        all_placed_meshes.append(placed)

        model_settings_objs.append(
            "\n".join(
                [
                    f'  <object id="{parent_id}">',
                    f'    <metadata key="name" value="{part_name}"/>',
                    '    <metadata key="extruder" value="1"/>',
                    *ms_parts,
                    "  </object>",
                ]
            )
        )
        plate_instances.append(
            "\n".join(
                [
                    "    <model_instance>",
                    f'      <metadata key="object_id" value="{parent_id}"/>',
                    '      <metadata key="instance_id" value="0"/>',
                    f'      <metadata key="identify_id" value="{parent_id}"/>',
                    "    </model_instance>",
                ]
            )
        )
        assemble_items.append(
            f'    <assemble_item object_id="{parent_id}" instance_id="0" transform="1 0 0 0 1 0 0 0 1 {tx:.5f} {ty:.5f} {tz:.5f}" offset="0 0 0"/>'
        )

    today = datetime.date.today().isoformat()
    object_1_xml = "\n".join(
        [
            '<?xml version="1.0" encoding="UTF-8"?>',
            '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">',
            " <resources>",
            *sub_objects_xml,
            " </resources>",
            " <build/>",
            "</model>",
        ]
    )

    meta_lines = [
        ' <metadata name="Application">BambuStudio-02.09.02.62</metadata>',
        ' <metadata name="BambuStudio:3mfVersion">1</metadata>',
        f' <metadata name="CreationDate">{today}</metadata>',
    ]
    if args.author:
        meta_lines.append(f' <metadata name="Designer">{args.author}</metadata>')
        meta_lines.append(f' <metadata name="Copyright">{args.author}</metadata>')

    root_model_xml = "\n".join(
        [
            '<?xml version="1.0" encoding="UTF-8"?>',
            '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" '
            'xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" '
            'xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">',
            *meta_lines,
            " <resources>",
            *top_objects_xml,
            " </resources>",
            " <build>",
            *build_items_xml,
            " </build>",
            "</model>",
        ]
    )

    model_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n'
        ' <Relationship Target="/3D/Objects/object_1.model" Id="rel-1" '
        'Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>\n'
        "</Relationships>\n"
    )

    model_settings_xml = "\n".join(
        [
            '<?xml version="1.0" encoding="UTF-8"?>',
            "<config>",
            *model_settings_objs,
            "  <plate>",
            '    <metadata key="plater_id" value="1"/>',
            '    <metadata key="plater_name" value=""/>',
            '    <metadata key="locked" value="false"/>',
            '    <metadata key="thumbnail_file" value="Metadata/plate_1.png"/>',
            '    <metadata key="thumbnail_no_light_file" value="Metadata/plate_no_light_1.png"/>',
            '    <metadata key="top_file" value="Metadata/top_1.png"/>',
            *plate_instances,
            "  </plate>",
            "  <assemble>",
            *assemble_items,
            "  </assemble>",
            "</config>",
        ]
    )

    # Render fresh thumbnails
    plate_png = render_thumbnail(all_placed_meshes, elev=35, azim=-45, size=(512, 512))
    top_png = render_thumbnail(all_placed_meshes, elev=90, azim=-90, size=(512, 512))
    small_buf = io.BytesIO()
    Image.open(io.BytesIO(plate_png)).resize((256, 256)).save(small_buf, format="PNG")
    small_png = small_buf.getvalue()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(args.out, "w", compression=zipfile.ZIP_DEFLATED) as oz:
        for fname, data in template_files.items():
            oz.writestr(fname, data)
        if "[Content_Types].xml" not in template_files:
            oz.writestr(
                "[Content_Types].xml",
                '<?xml version="1.0" encoding="UTF-8"?>'
                '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                '<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>'
                '<Default Extension="png" ContentType="image/png"/>'
                "</Types>",
            )
        if "_rels/.rels" not in template_files:
            oz.writestr(
                "_rels/.rels",
                '<?xml version="1.0" encoding="UTF-8"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Target="/3D/3dmodel.model" Id="rel-1" '
                'Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>'
                "</Relationships>",
            )
        oz.writestr("3D/3dmodel.model", root_model_xml)
        oz.writestr("3D/_rels/3dmodel.model.rels", model_rels_xml)
        oz.writestr("3D/Objects/object_1.model", object_1_xml)
        oz.writestr("Metadata/project_settings.config", json.dumps(proj_cfg, indent=4))
        oz.writestr("Metadata/model_settings.config", model_settings_xml)
        oz.writestr("Metadata/plate_1.png", plate_png)
        oz.writestr("Metadata/plate_no_light_1.png", small_png)
        oz.writestr("Metadata/top_1.png", top_png)
        oz.writestr("Auxiliaries/.thumbnails/thumbnail_3mf.png", plate_png)
        oz.writestr("Auxiliaries/.thumbnails/thumbnail_middle.png", plate_png)
        oz.writestr("Auxiliaries/.thumbnails/thumbnail_small.png", small_png)

    print(f"Packaged {args.out} ({len(parts)} part(s), {sum(len(v) for v in modifiers.values())} modifier(s))")
    print(f"  different_settings_to_system: {proj_cfg['different_settings_to_system']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
