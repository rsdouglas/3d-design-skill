#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "trimesh>=4.0",
# ]
# ///
"""Export one or more .stl / Bambu .3mf meshes to a standalone zero-dependency WebGL HTML viewer.

Key rendering details:
- Real hardware WebGL Z-buffer (`gl.enable(gl.DEPTH_TEST)`) — no 2D painter's algorithm clipping
- Flat-shaded `gl.TRIANGLES` with `gl.POLYGON_OFFSET_FILL`
- Feature-only `gl.LINES` crease edges (dihedral angle > --crease-deg) so flat faces have no diagonal seams
- Orbit-drag, pan, scroll-zoom, double-click reset, per-part visibility toggles, and mechanism/explode slider
- Binary base64 Float32Array geometry buffers — works offline from file:// or embedded in GenUI custom HTML
"""

from __future__ import annotations

import argparse
import base64
import html
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import trimesh

PALETTE = [
    "#3b82f6",
    "#f59e0b",
    "#10b981",
    "#ef4444",
    "#8b5cf6",
    "#06b6d4",
    "#ec4899",
    "#84cc16",
]


def hex_to_rgb(hex_color: str) -> list[float]:
    h = hex_color.lstrip("#")
    if len(h) != 6:
        raise ValueError(f"Expected 6-digit hex color, got {hex_color!r}")
    return [int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4)]


def load_meshes_from_file(path: Path) -> list[tuple[str, trimesh.Trimesh]]:
    if path.suffix.lower() != ".3mf":
        loaded = trimesh.load(path, force="mesh")
        if isinstance(loaded, trimesh.Scene):
            return [(n, g) for n, g in loaded.geometry.items() if isinstance(g, trimesh.Trimesh)]
        return [(path.stem, loaded)]

    out: list[tuple[str, trimesh.Trimesh]] = []
    with zipfile.ZipFile(path) as zf:
        for mf in sorted(n for n in zf.namelist() if n.endswith(".model") and n.startswith("3D/")):
            root = ET.fromstring(zf.read(mf))
            ns = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
            for obj in root.findall(".//m:object", ns):
                mesh_el = obj.find("m:mesh", ns)
                if mesh_el is None:
                    continue
                verts = [
                    (float(v.attrib["x"]), float(v.attrib["y"]), float(v.attrib["z"]))
                    for v in mesh_el.findall("./m:vertices/m:vertex", ns)
                ]
                tris = [
                    (int(t.attrib["v1"]), int(t.attrib["v2"]), int(t.attrib["v3"]))
                    for t in mesh_el.findall("./m:triangles/m:triangle", ns)
                ]
                if verts and tris:
                    oid = obj.attrib.get("id", "?")
                    name = obj.attrib.get("name") or f"{Path(mf).stem}_obj{oid}"
                    out.append((name, trimesh.Trimesh(vertices=np.asarray(verts), faces=np.asarray(tris), process=True)))
    return out


def extract_buffers(mesh: trimesh.Trimesh, crease_deg: float) -> tuple[bytes, bytes, bytes]:
    # Flat-shaded triangle positions + normals (unshared per-face vertices)
    tris = np.asarray(mesh.triangles, dtype=np.float32)  # (F, 3, 3)
    normals = np.repeat(np.asarray(mesh.face_normals, dtype=np.float32)[:, None, :], 3, axis=1)  # (F, 3, 3)

    # Feature-only edges: sharp dihedral creases + boundary edges
    edge_segs: list[np.ndarray] = []
    if len(mesh.face_adjacency_edges) > 0:
        sharp = mesh.face_adjacency_angles > np.radians(crease_deg)
        if np.any(sharp):
            sharp_edges = mesh.face_adjacency_edges[sharp]
            edge_segs.append(mesh.vertices[sharp_edges])

    # Boundary edges (edges used once)
    edges_sorted = mesh.edges_sorted
    if len(edges_sorted) > 0:
        uniq, counts = np.unique(edges_sorted, axis=0, return_counts=True)
        bnd = uniq[counts == 1]
        if len(bnd) > 0:
            edge_segs.append(mesh.vertices[bnd])

    if edge_segs:
        edges_arr = np.concatenate(edge_segs, axis=0).astype(np.float32)
    else:
        edges_arr = np.zeros((0, 2, 3), dtype=np.float32)

    return tris.tobytes(), normals.tobytes(), edges_arr.tobytes()


HTML_TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root { color-scheme: light dark; }
  * { box-sizing: border-box; }
  html, body { margin: 0; height: 100%; overflow: hidden; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; background: #14171d; color: #e6e9ef; }
  canvas { display: block; width: 100%; height: 100%; cursor: grab; touch-action: none; }
  canvas:active { cursor: grabbing; }
  .hud {
    position: fixed; top: 12px; left: 12px; z-index: 10;
    background: rgba(20, 23, 29, 0.84); backdrop-filter: blur(8px);
    border: 1px solid rgba(255,255,255,0.12); border-radius: 10px;
    padding: 10px 12px; min-width: 210px; max-width: 280px; font-size: 12px;
  }
  .title { font-weight: 600; font-size: 13px; margin-bottom: 2px; }
  .dims { color: #9aa4b2; font-variant-numeric: tabular-nums; margin-bottom: 8px; }
  .row { display: flex; align-items: center; gap: 8px; margin-top: 6px; }
  .row label { flex: 1; display: flex; align-items: center; gap: 6px; cursor: pointer; }
  .swatch { width: 10px; height: 10px; border-radius: 2px; display: inline-block; flex: none; }
  input[type=range] { width: 100%; accent-color: #3b82f6; }
  button {
    background: rgba(255,255,255,0.08); color: #e6e9ef; border: 1px solid rgba(255,255,255,0.16);
    border-radius: 6px; padding: 4px 8px; font-size: 11px; cursor: pointer;
  }
  button:hover { background: rgba(255,255,255,0.15); }
  .parts { border-top: 1px solid rgba(255,255,255,0.1); margin-top: 8px; padding-top: 6px; max-height: 180px; overflow: auto; }
  .help { position: fixed; bottom: 10px; left: 12px; font-size: 11px; color: #8c96a6; pointer-events: none; }
</style>
</head>
<body>
<canvas id="gl"></canvas>
<div class="hud">
  <div class="title">__TITLE__</div>
  <div class="dims" id="dims"></div>
  <div id="sliderBox" style="display:none">
    <div class="row" style="justify-content:space-between">
      <span id="sliderLabel"></span>
      <span id="sliderVal" style="font-variant-numeric:tabular-nums">0%</span>
    </div>
    <div class="row">
      <input id="motion" type="range" min="0" max="1" step="0.005" value="0">
      <button id="playBtn" type="button">Play</button>
    </div>
  </div>
  <div class="row">
    <label><input id="edgesToggle" type="checkbox" checked> Feature edges</label>
    <button id="resetBtn" type="button">Reset</button>
  </div>
  <div class="parts" id="partsBox" style="display:none"></div>
</div>
<div class="help">Drag: orbit · Shift-drag / right-drag: pan · Scroll: zoom · Double-click: reset</div>
<script>
const SCENE = __SCENE_JSON__;

function b64ToF32(b64) {
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return new Float32Array(bytes.buffer);
}

const canvas = document.getElementById('gl');
const gl = canvas.getContext('webgl', { antialias: true, alpha: false });
if (!gl) { document.body.innerHTML = '<p style="padding:20px">WebGL unavailable in this browser.</p>'; throw new Error('No WebGL'); }

const VS_SOLID = `
  attribute vec3 aPos;
  attribute vec3 aNorm;
  uniform mat4 uMVP;
  uniform vec3 uOffset;
  varying vec3 vNorm;
  void main() {
    vNorm = aNorm;
    gl_Position = uMVP * vec4(aPos + uOffset, 1.0);
  }
`;
const FS_SOLID = `
  precision mediump float;
  uniform vec3 uColor;
  varying vec3 vNorm;
  void main() {
    vec3 n = normalize(vNorm);
    vec3 l1 = normalize(vec3(0.55, 0.45, 0.70));
    vec3 l2 = normalize(vec3(-0.60, -0.35, 0.40));
    float d1 = max(dot(n, l1), 0.0);
    float d2 = max(dot(n, l2), 0.0);
    float shade = 0.28 + 0.58 * d1 + 0.22 * d2;
    gl_FragColor = vec4(uColor * shade, 1.0);
  }
`;
const VS_LINE = `
  attribute vec3 aPos;
  uniform mat4 uMVP;
  uniform vec3 uOffset;
  void main() { gl_Position = uMVP * vec4(aPos + uOffset, 1.0); }
`;
const FS_LINE = `
  precision mediump float;
  uniform vec4 uColor;
  void main() { gl_FragColor = uColor; }
`;

function compile(type, src) {
  const s = gl.createShader(type);
  gl.shaderSource(s, src);
  gl.compileShader(s);
  if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
  return s;
}
function link(vs, fs) {
  const p = gl.createProgram();
  gl.attachShader(p, compile(gl.VERTEX_SHADER, vs));
  gl.attachShader(p, compile(gl.FRAGMENT_SHADER, fs));
  gl.linkProgram(p);
  if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  return p;
}

const progSolid = link(VS_SOLID, FS_SOLID);
const progLine = link(VS_LINE, FS_LINE);

function makeBuf(arr) {
  const b = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, b);
  gl.bufferData(gl.ARRAY_BUFFER, arr, gl.STATIC_DRAW);
  return b;
}

const parts = SCENE.parts.map(p => {
  const pos = b64ToF32(p.pos_b64);
  const norm = b64ToF32(p.norm_b64);
  const edges = b64ToF32(p.edges_b64);
  return {
    name: p.name, color: p.color, hex: p.hex, motion: p.motion, visible: true,
    posBuf: makeBuf(pos), normBuf: makeBuf(norm), triVerts: pos.length / 3,
    edgeBuf: makeBuf(edges), edgeVerts: edges.length / 3,
  };
});

document.getElementById('dims').textContent =
  `${SCENE.extents[0].toFixed(1)} x ${SCENE.extents[1].toFixed(1)} x ${SCENE.extents[2].toFixed(1)} mm`;

// UI setup
let motionT = 0;
let playing = false;
let playDir = 1;
const hasMotion = parts.some(p => Math.hypot(...p.motion) > 1e-4);
const sliderEl = document.getElementById('motion');
const sliderVal = document.getElementById('sliderVal');
if (hasMotion) {
  document.getElementById('sliderBox').style.display = 'block';
  document.getElementById('sliderLabel').textContent = SCENE.slider_label;
  sliderEl.addEventListener('input', () => {
    motionT = parseFloat(sliderEl.value);
    sliderVal.textContent = `${Math.round(motionT * 100)}%`;
    playing = false;
    document.getElementById('playBtn').textContent = 'Play';
  });
  document.getElementById('playBtn').addEventListener('click', () => {
    playing = !playing;
    document.getElementById('playBtn').textContent = playing ? 'Pause' : 'Play';
  });
}

let showEdges = true;
document.getElementById('edgesToggle').addEventListener('change', e => { showEdges = e.target.checked; });

if (parts.length > 1) {
  const box = document.getElementById('partsBox');
  box.style.display = 'block';
  parts.forEach(p => {
    const row = document.createElement('div');
    row.className = 'row';
    const lbl = document.createElement('label');
    const cb = document.createElement('input');
    cb.type = 'checkbox'; cb.checked = true;
    cb.addEventListener('change', () => { p.visible = cb.checked; });
    const sw = document.createElement('span');
    sw.className = 'swatch'; sw.style.background = p.hex;
    lbl.append(cb, sw, document.createTextNode(p.name));
    row.append(lbl);
    box.append(row);
  });
}

// Camera state (Z-up CAD orbit)
const defaultCam = () => ({
  yaw: -0.78, pitch: 0.52,
  dist: Math.max(SCENE.radius * 2.7, 10),
  target: [...SCENE.center],
});
let cam = defaultCam();
document.getElementById('resetBtn').addEventListener('click', () => { cam = defaultCam(); });
canvas.addEventListener('dblclick', () => { cam = defaultCam(); });
canvas.addEventListener('contextmenu', e => e.preventDefault());

let dragMode = null, lastX = 0, lastY = 0;
canvas.addEventListener('pointerdown', e => {
  canvas.setPointerCapture(e.pointerId);
  dragMode = (e.button === 2 || e.shiftKey) ? 'pan' : 'orbit';
  lastX = e.clientX; lastY = e.clientY;
});
canvas.addEventListener('pointermove', e => {
  if (!dragMode) return;
  const dx = e.clientX - lastX, dy = e.clientY - lastY;
  lastX = e.clientX; lastY = e.clientY;
  if (dragMode === 'orbit') {
    cam.yaw -= dx * 0.008;
    cam.pitch = Math.max(-1.52, Math.min(1.52, cam.pitch + dy * 0.008));
  } else {
    const scale = cam.dist * 0.0015;
    const rx = -Math.sin(cam.yaw), ry = Math.cos(cam.yaw);
    const ux = -Math.cos(cam.yaw) * Math.sin(cam.pitch);
    const uy = -Math.sin(cam.yaw) * Math.sin(cam.pitch);
    const uz = Math.cos(cam.pitch);
    cam.target[0] += (-dx * rx + dy * ux) * scale;
    cam.target[1] += (-dx * ry + dy * uy) * scale;
    cam.target[2] += (dy * uz) * scale;
  }
});
canvas.addEventListener('pointerup', () => { dragMode = null; });
canvas.addEventListener('wheel', e => {
  e.preventDefault();
  cam.dist = Math.max(SCENE.radius * 0.3, Math.min(SCENE.radius * 12, cam.dist * Math.exp(e.deltaY * 0.0012)));
}, { passive: false });

// Minimal column-major 4x4 matrix math
function mat4Mul(a, b) {
  const o = new Float32Array(16);
  for (let c = 0; c < 4; c++)
    for (let r = 0; r < 4; r++)
      o[c*4+r] = a[r]*b[c*4] + a[4+r]*b[c*4+1] + a[8+r]*b[c*4+2] + a[12+r]*b[c*4+3];
  return o;
}
function mat4Persp(fovy, aspect, near, far) {
  const f = 1 / Math.tan(fovy / 2), nf = 1 / (near - far);
  const o = new Float32Array(16);
  o[0] = f / aspect; o[5] = f; o[10] = (far + near) * nf; o[11] = -1; o[14] = 2 * far * near * nf;
  return o;
}
function mat4LookAt(eye, tgt, up) {
  let zx = eye[0]-tgt[0], zy = eye[1]-tgt[1], zz = eye[2]-tgt[2];
  let zl = Math.hypot(zx, zy, zz) || 1; zx /= zl; zy /= zl; zz /= zl;
  let xx = up[1]*zz - up[2]*zy, xy = up[2]*zx - up[0]*zz, xz = up[0]*zy - up[1]*zx;
  let xl = Math.hypot(xx, xy, xz) || 1; xx /= xl; xy /= xl; xz /= xl;
  const yx = zy*xz - zz*xy, yy = zz*xx - zx*xz, yz = zx*xy - zy*xx;
  return new Float32Array([
    xx, yx, zx, 0,
    xy, yy, zy, 0,
    xz, yz, zz, 0,
    -(xx*eye[0]+xy*eye[1]+xz*eye[2]),
    -(yx*eye[0]+yy*eye[1]+yz*eye[2]),
    -(zx*eye[0]+zy*eye[1]+zz*eye[2]),
    1,
  ]);
}

function resize() {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.floor(canvas.clientWidth * dpr);
  const h = Math.floor(canvas.clientHeight * dpr);
  if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
}

gl.enable(gl.DEPTH_TEST);
gl.depthFunc(gl.LEQUAL);
gl.enable(gl.POLYGON_OFFSET_FILL);
gl.polygonOffset(1.0, 1.0);

let lastTime = performance.now();
function frame(now) {
  const dt = Math.min((now - lastTime) / 1000, 0.05);
  lastTime = now;
  if (playing && hasMotion) {
    motionT += playDir * dt * 0.55;
    if (motionT >= 1) { motionT = 1; playDir = -1; }
    else if (motionT <= 0) { motionT = 0; playDir = 1; }
    sliderEl.value = motionT.toFixed(3);
    sliderVal.textContent = `${Math.round(motionT * 100)}%`;
  }

  resize();
  gl.viewport(0, 0, canvas.width, canvas.height);
  gl.clearColor(0.078, 0.090, 0.114, 1.0);
  gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);

  const eye = [
    cam.target[0] + cam.dist * Math.cos(cam.pitch) * Math.cos(cam.yaw),
    cam.target[1] + cam.dist * Math.cos(cam.pitch) * Math.sin(cam.yaw),
    cam.target[2] + cam.dist * Math.sin(cam.pitch),
  ];
  const proj = mat4Persp(0.68, canvas.width / Math.max(canvas.height, 1), Math.max(cam.dist * 0.005, 0.1), cam.dist * 20);
  const view = mat4LookAt(eye, cam.target, [0, 0, 1]);
  const mvp = mat4Mul(proj, view);

  // Pass 1: flat-shaded solid triangles with hardware depth test & polygon offset
  gl.useProgram(progSolid);
  gl.uniformMatrix4fv(gl.getUniformLocation(progSolid, 'uMVP'), false, mvp);
  const locPos = gl.getAttribLocation(progSolid, 'aPos');
  const locNorm = gl.getAttribLocation(progSolid, 'aNorm');
  const locCol = gl.getUniformLocation(progSolid, 'uColor');
  const locOff = gl.getUniformLocation(progSolid, 'uOffset');

  for (const p of parts) {
    if (!p.visible || p.triVerts === 0) continue;
    gl.uniform3fv(locCol, p.color);
    gl.uniform3f(locOff, p.motion[0] * motionT, p.motion[1] * motionT, p.motion[2] * motionT);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.posBuf);
    gl.enableVertexAttribArray(locPos);
    gl.vertexAttribPointer(locPos, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, p.normBuf);
    gl.enableVertexAttribArray(locNorm);
    gl.vertexAttribPointer(locNorm, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, p.triVerts);
  }

  // Pass 2: feature-only crease/boundary edges (no diagonal triangle seams)
  if (showEdges) {
    gl.useProgram(progLine);
    gl.uniformMatrix4fv(gl.getUniformLocation(progLine, 'uMVP'), false, mvp);
    gl.uniform4f(gl.getUniformLocation(progLine, 'uColor'), 0.05, 0.06, 0.08, 0.85);
    const lPos = gl.getAttribLocation(progLine, 'aPos');
    const lOff = gl.getUniformLocation(progLine, 'uOffset');
    for (const p of parts) {
      if (!p.visible || p.edgeVerts === 0) continue;
      gl.uniform3f(lOff, p.motion[0] * motionT, p.motion[1] * motionT, p.motion[2] * motionT);
      gl.bindBuffer(gl.ARRAY_BUFFER, p.edgeBuf);
      gl.enableVertexAttribArray(lPos);
      gl.vertexAttribPointer(lPos, 3, gl.FLOAT, false, 0, 0);
      gl.drawArrays(gl.LINES, 0, p.edgeVerts);
    }
  }

  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
</script>
</body>
</html>
"""


def parse_part_spec(spec: str, idx: int) -> tuple[str, Path, str, list[float]]:
    # Format: Name=path[:#hex[:dx,dy,dz]]
    if "=" not in spec:
        p = Path(spec)
        return p.stem, p, PALETTE[idx % len(PALETTE)], [0.0, 0.0, 0.0]
    name, rest = spec.split("=", 1)
    tokens = rest.split(":")
    path = Path(tokens[0])
    color = tokens[1] if len(tokens) >= 2 and tokens[1] else PALETTE[idx % len(PALETTE)]
    motion = [float(x) for x in tokens[2].split(",")] if len(tokens) >= 3 and tokens[2] else [0.0, 0.0, 0.0]
    if len(motion) != 3:
        raise ValueError(f"Motion vector must be dx,dy,dz; got {tokens[2]!r}")
    return name.strip(), path, color, motion


def main() -> int:
    ap = argparse.ArgumentParser(description="Export .stl/.3mf parts to a standalone WebGL HTML preview.")
    ap.add_argument("inputs", nargs="*", type=Path, help="Optional positional .stl or .3mf input files")
    ap.add_argument(
        "--part",
        action="append",
        default=[],
        help="Named part spec: Name=path.stl[:#rrggbb[:dx,dy,dz]] (repeatable)",
    )
    ap.add_argument("--title", default=None, help="Viewer title")
    ap.add_argument("--slider-label", default="Mechanism", help="Label for motion slider")
    ap.add_argument("--crease-deg", type=float, default=25.0, help="Dihedral angle threshold for feature edges (default: 25)")
    ap.add_argument("--out", type=Path, required=True, help="Output standalone .html path")
    args = ap.parse_args()

    loaded_parts: list[tuple[str, trimesh.Trimesh, str, list[float]]] = []
    idx = 0
    for spec in args.part:
        name, path, color, motion = parse_part_spec(spec, idx)
        for sub_name, mesh in load_meshes_from_file(path):
            label = name if len(load_meshes_from_file(path)) == 1 else f"{name} ({sub_name})"
            loaded_parts.append((label, mesh, color, motion))
            idx += 1

    for path in args.inputs:
        for sub_name, mesh in load_meshes_from_file(path):
            loaded_parts.append((sub_name, mesh, PALETTE[idx % len(PALETTE)], [0.0, 0.0, 0.0]))
            idx += 1

    if not loaded_parts:
        raise SystemExit("Provide at least one positional input file or --part spec")

    all_bounds = np.vstack([m.bounds for _, m, _, _ in loaded_parts])
    bmin = all_bounds.min(axis=0)
    bmax = all_bounds.max(axis=0)
    extents = (bmax - bmin).tolist()
    center = (0.5 * (bmin + bmax)).tolist()
    radius = float(np.linalg.norm(bmax - bmin) * 0.5)

    scene_parts = []
    for name, mesh, hex_col, motion in loaded_parts:
        pos_b, norm_b, edge_b = extract_buffers(mesh, args.crease_deg)
        scene_parts.append(
            {
                "name": name,
                "hex": hex_col,
                "color": hex_to_rgb(hex_col),
                "motion": motion,
                "pos_b64": base64.b64encode(pos_b).decode("ascii"),
                "norm_b64": base64.b64encode(norm_b).decode("ascii"),
                "edges_b64": base64.b64encode(edge_b).decode("ascii"),
            }
        )

    title = args.title or (loaded_parts[0][0] if len(loaded_parts) == 1 else f"3D Preview ({len(loaded_parts)} parts)")
    scene_json = json.dumps(
        {
            "extents": extents,
            "center": center,
            "radius": radius,
            "slider_label": args.slider_label,
            "parts": scene_parts,
        },
        separators=(",", ":"),
    )

    out_html = (
        HTML_TEMPLATE.replace("__TITLE__", html.escape(title)).replace("__SCENE_JSON__", scene_json)
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(out_html, encoding="utf-8")
    print(f"Wrote standalone WebGL viewer: {args.out} ({len(out_html) / 1024:.1f} KB, {len(scene_parts)} part(s))")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
