"""Interactive 3D view of the radiation front: a page you open in a browser and can rotate, zoom and step through time.

  python front_3d.py OUTPUTDIR --centre 10 10 10 [--snap SNAPSHOT] [--nframes 8] [--res 128] [--out front3d.html]

The surface drawn is the boundary of the region the AGN light has reached (cells with any incoming photons), so it
shows the light front early on and, later, the shadows the clouds cast behind them as tunnels in that surface.
With --snap, the clouds are drawn as solid surfaces: each cell adds its volume to the grid cell it sits in, and the
surface encloses grid cells more than --cloud-level filled with cloud gas, so clouds smaller than a grid cell still
show (as blobs of about one grid cell). Either all the cool gas (--clouds cool: T < --tcut), or only the outflowing
cloudlets (--clouds outflow: cool gas moving outwards faster than --vmin), coloured by radial velocity, over the rest
of the cool gas drawn faintly, since that is what casts the shadows. --zoom W shows a box W kpc wide around the AGN
at the same resolution, to resolve individual cloudlets.
The page loads three.js from a CDN, so it needs an internet connection when opened. Needs scikit-image.
"""
import argparse
import base64
import json
import os
import sys
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output, list_outputs

p = argparse.ArgumentParser()
p.add_argument("outdir")
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--snap", default=None, help="snapshot, to draw the dense clouds")
p.add_argument("--clouds", choices=["cool", "dense", "outflow"], default="cool",
               help="cool (or dense): all cool gas; outflow: cool gas moving outwards, coloured by v_r")
p.add_argument("--look", choices=["rays", "surface"], default="rays",
               help="rays: glowing light rays (default); surface: translucent surface around the lit region")
p.add_argument("--cloud-smooth", type=float, default=1.6, help="smoothing of the cloud surfaces, in grid cells")
p.add_argument("--colour-vr", action="store_true", help="outflow: colour the cloudlets by radial velocity")
p.add_argument("--cloud-level", type=float, default=0.05,
               help="draw cloud surfaces where this fraction of a grid cell's volume is cloud gas")
p.add_argument("--zoom", type=float, default=None, help="show only a box of this width (kpc) around the AGN, at the same --res")
p.add_argument("--vmin", type=float, default=50.0, help="outflow: radial velocity above this (km/s)")
p.add_argument("--vmax", type=float, default=500.0, help="outflow: top of the colour scale (km/s)")
p.add_argument("--tcut", type=float, default=2e4, help="outflow: cool gas is below this temperature (K)")
p.add_argument("--nframes", type=int, default=8, help="number of outputs shown, spread over the run")
p.add_argument("--outputs", type=int, nargs="*", default=None, help="output numbers to show (overrides --nframes)")
p.add_argument("--res", type=int, default=128, help="grid cells per side")
p.add_argument("--rmax", type=float, default=None, help="radius of the run region (default: largest cell distance / 1.2)")
p.add_argument("--smooth", type=float, default=0.8, help="Gaussian smoothing of the surfaces, in grid cells")
p.add_argument("--nrays", type=int, default=10000, help="light rays drawn from the AGN (each stops where the light stops)")
p.add_argument("--time-unit-yr", type=float, default=9.778e8)
p.add_argument("--out", default="front3d.html")
a = p.parse_args()

files = list_outputs(a.outdir)
if not files:
    raise SystemExit(f"no HIIfraction_NNN files in {a.outdir}")
number = lambda f: int(os.path.basename(f).split("_")[1].split(".")[0])
if a.outputs:
    chosen = [f for f in files if number(f) in set(a.outputs)]
else:
    pick = np.unique(np.linspace(0, len(files) - 1, min(a.nframes, len(files))).round().astype(int))
    chosen = [files[i] for i in pick]
print(f"{len(chosen)} frames: " + ", ".join(os.path.basename(f) for f in chosen))

first = read_output(files[0])
pos = first[["x", "y", "z"]].to_numpy()
index0 = first["index"].to_numpy()
c = np.array(a.centre)
rmax = a.rmax or np.sqrt(((pos - c)**2).sum(axis=1)).max() / 1.2

# Regular grid over the run region (or the zoom box); each grid point takes the value of the cell containing it
half = min(rmax, a.zoom / 2) if a.zoom else rmax
g = np.linspace(-half, half, a.res)
X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()]) + c
print(f"finding the cell under each of {a.res}^3 grid points...")
_, nearest = cKDTree(pos).query(pts, workers=-1)
inside = (np.sqrt(((pts - c)**2).sum(axis=1)) <= rmax).reshape(X.shape)
nearest = nearest.reshape(X.shape)
spacing = g[1] - g[0]


def surface(field, level, colour_grid=None, smooth=None):
    """Triangulated isosurface; vertices stored as uint16 grid coordinates to keep the page small.
    colour_grid: optional RGB (uint8) per grid point, sampled at each vertex."""
    sigma = a.smooth if smooth is None else smooth
    f = gaussian_filter(field.astype(np.float32), sigma) if sigma > 0 else field.astype(np.float32)
    if f.max() <= level or f.min() >= level:
        return None
    # pad with empty cells so surfaces cut by the edge of the box are closed, not left open
    verts, faces, _, _ = marching_cubes(np.pad(f, 1, constant_values=min(f.min(), 0.0)), level)
    verts = np.clip(verts - 1, 0, a.res - 1)
    q = np.round(verts / (a.res - 1) * 65535).astype(np.uint16)
    m = {"v": base64.b64encode(q.tobytes()).decode(), "f": base64.b64encode(faces.astype(np.uint32).tobytes()).decode(),
         "nv": len(q), "nf": len(faces)}
    if colour_grid is not None:
        ijk = np.clip(np.round(verts).astype(int), 0, a.res - 1)
        m["c"] = base64.b64encode(colour_grid[ijk[:, 0], ijk[:, 1], ijk[:, 2]].astype(np.uint8).tobytes()).decode()
    return m


# Light rays for display: evenly spread directions (Fibonacci sphere), each drawn out to where the light stops
nr = a.nrays
k = np.arange(nr) + 0.5
cos_t = 1 - 2 * k / nr
phi_r = np.pi * (1 + 5**0.5) * k
sin_t = np.sqrt(1 - cos_t**2)
dirs = np.column_stack([sin_t * np.cos(phi_r), sin_t * np.sin(phi_r), cos_t])
nsteps = 2 * a.res
ray_max = min(rmax, half * np.sqrt(3))
radii = (np.arange(nsteps) + 1) / nsteps * ray_max
samples = np.clip(np.round((dirs[:, None, :] * radii[None, :, None] + half) / spacing).astype(int), 0, a.res - 1)
in_box = (np.abs(dirs[:, None, :] * radii[None, :, None]) <= half).all(axis=2)
skip = int(np.ceil(3 * spacing / (ray_max / nsteps)))   # the AGN's own cell gets no incoming photons: start past it


def ray_lengths(lit):
    on = lit[samples[..., 0], samples[..., 1], samples[..., 2]]
    on[:, :skip] = True
    dark = ~on | ~in_box
    first = np.where(dark.any(axis=1), dark.argmax(axis=1), nsteps)
    length = np.where(first > 0, radii[np.minimum(first, nsteps) - 1], 0.0)
    if not lit.any():
        length[:] = 0.0
    return base64.b64encode(np.round(length / ray_max * 255).astype(np.uint8).tobytes()).decode()


frames = []
for f in chosen:
    d = read_output(f, coords=False, fields=["rate"])
    if not np.array_equal(d["index"].to_numpy(), index0):
        raise ValueError(f"{f} has different cells from the first output")
    lit = (d["rate"].to_numpy() > 0)[nearest] & inside
    t = d["time"].iloc[0] * a.time_unit_yr
    label = f"t = {t / 1e3:.3g} kyr" if t < 1e6 else f"t = {t / 1e6:.3g} Myr"
    s = surface(lit, 0.5) if a.look == "surface" else None
    frames.append({"label": label, "mesh": s, "litFraction": float(lit.sum() / inside.sum()), "rays": ray_lengths(lit)})
    print(f"  {os.path.basename(f)}: {label}, {100 * frames[-1]['litFraction']:.1f}% of the region lit, "
          f"{'' if s is None else str(s['nf']) + ' triangles'}")

clouds = None
dense = None
cloud_label = "cool gas"
colourbar = None


def deposit(sel, weight, extra=None):
    """Sum weight (and weight*extra) of the selected cells into the grid cells they sit in."""
    ijk = np.round((pos[sel] - c + half) / spacing).astype(int)
    ok = (ijk >= 0).all(axis=1) & (ijk < a.res).all(axis=1)
    flat = np.ravel_multi_index(ijk[ok].T, (a.res,) * 3)
    w = weight[sel][ok]
    total = np.bincount(flat, w, a.res**3).reshape((a.res,) * 3)
    if extra is None:
        return total
    return total, np.bincount(flat, w * extra[sel][ok], a.res**3).reshape((a.res,) * 3)


if a.snap:
    import h5py
    import matplotlib
    from scipy.ndimage import distance_transform_edt
    with h5py.File(a.snap, "r") as h:
        mass = h["PartType0/Masses"][:][index0]
        rho = h["PartType0/Density"][:][index0]
        vel = h["PartType0/Velocities"][:][index0] if a.clouds == "outflow" else None
    T = read_output(files[0], coords=False, fields=["T"])["T"].to_numpy()
    vol = mass / rho
    rvec = pos - c
    rcell = np.sqrt((rvec**2).sum(axis=1))
    cool = (T < a.tcut) & (rcell <= rmax)
    voxel = spacing**3
    if a.clouds == "outflow":
        vr = (vel * rvec).sum(axis=1) / np.maximum(rcell, 1e-30)
        cloudlet = cool & (vr > a.vmin)
        fvol, fvr = deposit(cloudlet, vol, vr)
        frac = np.minimum(fvol / voxel, 1.0)
        mean_vr = np.where(fvol > 0, fvr / np.maximum(fvol, 1e-300), 0.0)
        _, idx = distance_transform_edt(fvol <= 0, return_indices=True)    # colour just outside a cloud from inside it
        mean_vr = mean_vr[idx[0], idx[1], idx[2]]
        cmap = matplotlib.colormaps["plasma"]
        colours = (cmap(0.1 + 0.85 * np.clip((mean_vr - a.vmin) / (a.vmax - a.vmin), 0, 1))[..., :3] * 255).round()
        clouds = surface(frac, a.cloud_level, colours if a.colour_vr else None, smooth=a.cloud_smooth)
        dense = surface(np.minimum(deposit(cool & ~cloudlet, vol) / voxel, 1.0), a.cloud_level, smooth=a.cloud_smooth)
        cloud_label = f"outflowing cloudlets (T < {a.tcut:g} K, v_r > {a.vmin:g} km/s)"
        if a.colour_vr:
            cloud_label += ", coloured by v_r"
            colourbar = {"vmin": a.vmin, "vmax": a.vmax,
                         "stops": ["#%02x%02x%02x" % tuple((np.array(cmap(0.1 + 0.85 * x)[:3]) * 255).round().astype(int))
                                   for x in np.linspace(0, 1, 6)]}
        print(f"outflowing cloudlets: {cloudlet.sum()} cells, {0 if clouds is None else clouds['nf']} triangles; "
              f"other cool gas: {0 if dense is None else dense['nf']} triangles")
    else:
        clouds = surface(np.minimum(deposit(cool, vol) / voxel, 1.0), a.cloud_level, smooth=a.cloud_smooth)
        cloud_label = f"cool gas (T < {a.tcut:g} K)"
        print(f"cool gas: {cool.sum()} cells, {0 if clouds is None else clouds['nf']} triangles")

data = {"look": a.look, "rmax": float(half), "ringR": float(min(rmax, half)), "rayMax": float(ray_max), "res": a.res, "frames": frames,
        "dirs": base64.b64encode(dirs.astype(np.float32).tobytes()).decode(), "clouds": clouds, "cloudLabel": cloud_label,
        "colourbar": colourbar, "dense": dense}
html = r"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>Radiation front</title>
<style>
 body { margin: 0; background: #0d1117; color: #e6edf3; font: 14px -apple-system, Helvetica, Arial, sans-serif; overflow: hidden; }
 #ui { position: absolute; left: 16px; top: 14px; background: rgba(13,17,23,0.82); padding: 10px 14px; border-radius: 8px; }
 #ui input[type=range] { width: 260px; vertical-align: middle; }
 #time { font-weight: 600; font-size: 16px; }
 .key { display: inline-block; width: 11px; height: 11px; border-radius: 2px; margin: 0 5px 0 12px; vertical-align: -1px; }
 #hint { position: absolute; right: 16px; bottom: 12px; opacity: 0.6; font-size: 12px; }
</style></head><body>
<div id="ui">
 <div><span id="time"></span> <span id="lit" style="opacity:0.75"></span></div>
 <div style="margin-top:6px"><input id="slider" type="range" min="0" step="1" value="0">
  <button id="play">Play</button> <button id="record">Record video</button> <span id="recstate" style="opacity:0.75"></span></div>
 <div style="margin-top:6px"><span class="key" style="background:#ffd27a;margin-left:0"></span><label><input id="showRays" type="checkbox"> light rays</label>
  <span class="key" style="background:#ff9e2c"></span><span id="frontkey"><label><input id="showFront" type="checkbox"> edge of the lit region</label></span>
  <span id="cloudkey"><span class="key" style="background:#7d93b8"></span><label><input id="showClouds" type="checkbox" checked> <span id="cloudlabel">dense clouds</span></label></span></div>
 <div id="densekey" style="margin-top:6px; display:none"><span class="key" style="background:#9aa4b2;margin-left:0"></span><label><input id="showDense" type="checkbox" checked> the rest of the cool gas (it casts the shadows)</label></div>
 <div id="cloudctl" style="margin-top:6px">clouds: opacity <input id="opacity" type="range" min="0.05" max="1" step="0.05" value="0.5" style="width:90px">
  <label style="margin-left:10px"><input id="wedge" type="checkbox" checked> cut away a wedge</label>
  <input id="wedgeAngle" type="range" min="20" max="180" step="5" value="90" style="width:90px"> <span id="wedgeDeg">90&deg;</span></div>
 <div id="cbar" style="margin-top:6px; display:none">v<sub>r</sub> <span id="cbmin"></span>
  <span id="cbgrad" style="display:inline-block; width:160px; height:10px; vertical-align:middle; border-radius:2px"></span>
  <span id="cbmax"></span> km/s</div>
</div>
<div id="hint">drag to rotate, scroll to zoom, right-drag to pan</div>
<script type="importmap">{"imports": {"three": "https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js",
 "three/addons/": "https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/"}}</script>
<script type="module">
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { OutputPass } from 'three/addons/postprocessing/OutputPass.js';
const D = __DATA__;
const renderer = new THREE.WebGLRenderer({ antialias: true }); renderer.localClippingEnabled = true;
renderer.setPixelRatio(window.devicePixelRatio); renderer.setSize(innerWidth, innerHeight);
document.body.appendChild(renderer.domElement);
const scene = new THREE.Scene(); scene.background = new THREE.Color(0x0d1117);
const camera = new THREE.PerspectiveCamera(40, innerWidth / innerHeight, 0.01, 100);
camera.position.set(2.6 * D.rmax, -2.2 * D.rmax, 1.6 * D.rmax); camera.up.set(0, 0, 1);
const controls = new OrbitControls(camera, renderer.domElement); controls.enableDamping = true;
scene.add(new THREE.HemisphereLight(0xffffff, 0x334455, 1.1));
const sun = new THREE.DirectionalLight(0xffffff, 1.4); sun.position.set(1, -1, 2); scene.add(sun);
const sun2 = new THREE.DirectionalLight(0xffffff, 0.5); sun2.position.set(-1, 1, -1); scene.add(sun2);

function decode(b64, Type) { const s = atob(b64); const u = new Uint8Array(s.length);
  for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return new Type(u.buffer); }
function makeMesh(m, material) {
  if (!m) return null;
  const q = decode(m.v, Uint16Array), pos = new Float32Array(q.length);
  for (let i = 0; i < q.length; i++) pos[i] = (q[i] / 65535 * 2 - 1) * D.rmax;
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  geo.setIndex(new THREE.BufferAttribute(decode(m.f, Uint32Array), 1));
  if (m.c) { const c8 = decode(m.c, Uint8Array), col = new Float32Array(c8.length);
    for (let i = 0; i < c8.length; i++) col[i] = c8[i] / 255;
    geo.setAttribute('color', new THREE.BufferAttribute(col, 3)); }
  geo.computeVertexNormals();
  return new THREE.Mesh(geo, material);
}
const frontMat = new THREE.MeshStandardMaterial({ color: 0xff9e2c, roughness: 0.55, metalness: 0.0, side: THREE.DoubleSide,
  transparent: true, opacity: 0.72, depthWrite: false });
const fronts = D.frames.map(f => { const m = makeMesh(f.mesh, frontMat); if (m) { m.visible = false; scene.add(m); } return m; });
let showFront = D.look === 'surface';
document.getElementById('showFront').checked = showFront;
if (!D.frames.some(f => f.mesh)) document.getElementById('frontkey').previousElementSibling.style.display = document.getElementById('frontkey').style.display = 'none';
document.getElementById('showFront').onchange = e => { showFront = e.target.checked; show(+slider.value); };

// Light: a soft line from the AGN along each ray direction, out to where the light stops. The shader fades each
// ray in away from the AGN (where all rays overlap) and out towards its end, so rays dissolve rather than stop,
// and a faint shimmer drifts outwards along them. A haze of soft sprites fills the lit volume.
const dirs = decode(D.dirs, Float32Array), nRays = dirs.length / 3;
const rayPos = new Float32Array(nRays * 6), rayRad = new Float32Array(nRays * 2), rayLen = new Float32Array(nRays * 2),
      rayPhase = new Float32Array(nRays * 2);
for (let r = 0; r < nRays; r++) rayPhase[2 * r] = rayPhase[2 * r + 1] = Math.random() * 6.283;
const rayGeo = new THREE.BufferGeometry();
rayGeo.setAttribute('position', new THREE.BufferAttribute(rayPos, 3));
rayGeo.setAttribute('rad', new THREE.BufferAttribute(rayRad, 1));
rayGeo.setAttribute('len', new THREE.BufferAttribute(rayLen, 1));
rayGeo.setAttribute('phase', new THREE.BufferAttribute(rayPhase, 1));
const rayMat = new THREE.ShaderMaterial({
  uniforms: { time: { value: 0 }, rmax: { value: D.rayMax }, strength: { value: Math.min(1, 1600 / nRays) } },
  vertexShader: `attribute float rad; attribute float len; attribute float phase;
    varying float vRad; varying float vLen; varying float vPhase;
    void main() { vRad = rad; vLen = len; vPhase = phase; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`,
  fragmentShader: `uniform float time; uniform float rmax; uniform float strength;
    varying float vRad; varying float vLen; varying float vPhase;
    void main() {
      float t = vRad / rmax;
      float fadeIn = min(1.0, (t / 0.45) * (t / 0.45));   // rays crowd as 1/r^2 near the AGN: compensate
      float tail = smoothstep(0.0, 0.25, (vLen - vRad) / rmax);
      float shimmer = 0.7 + 0.3 * sin(28.0 * t - 1.6 * time + vPhase);
      vec3 near = vec3(1.0, 0.95, 0.86), far = vec3(1.0, 0.72, 0.42);
      vec3 c = mix(near, far, clamp(t * 1.4, 0.0, 1.0)) * fadeIn * tail * shimmer * (1.0 - 0.35 * t);
      gl_FragColor = vec4(c * strength, 1.0);
    }`,
  transparent: true, blending: THREE.AdditiveBlending, depthWrite: false });
const rays = new THREE.LineSegments(rayGeo, rayMat);
scene.add(rays);

// Haze: soft sprites scattered along the lit part of each ray
const nHaze = nRays * 2, hazeU = new Float32Array(nHaze), hazePos = new Float32Array(nHaze * 3);
for (let k = 0; k < nHaze; k++) hazeU[k] = 0.2 + 0.8 * Math.cbrt(Math.random());   // roughly even in volume
const hazeGeo = new THREE.BufferGeometry(); hazeGeo.setAttribute('position', new THREE.BufferAttribute(hazePos, 3));
const hazeCanvas = document.createElement('canvas'); hazeCanvas.width = hazeCanvas.height = 64;
const hctx = hazeCanvas.getContext('2d'), hgrad = hctx.createRadialGradient(32, 32, 0, 32, 32, 32);
hgrad.addColorStop(0, 'rgba(255,255,255,1)'); hgrad.addColorStop(0.4, 'rgba(255,255,255,0.35)'); hgrad.addColorStop(1, 'rgba(255,255,255,0)');
hctx.fillStyle = hgrad; hctx.fillRect(0, 0, 64, 64);
const haze = new THREE.Points(hazeGeo, new THREE.PointsMaterial({ size: 0.09 * D.rmax, sizeAttenuation: true,
  map: new THREE.CanvasTexture(hazeCanvas), color: 0xffd9a8, transparent: true, opacity: Math.min(0.06, 150 / nHaze),
  blending: THREE.AdditiveBlending, depthWrite: false }));
scene.add(haze);
rays.visible = haze.visible = D.look === 'rays'; document.getElementById('showRays').checked = rays.visible;
document.getElementById('showRays').onchange = e => { rays.visible = haze.visible = glow.visible = e.target.checked; };
const lengths = D.frames.map(f => decode(f.rays, Uint8Array));
function setRays(i) {
  const L = lengths[i];
  for (let r = 0; r < nRays; r++) {
    const len = L[r] / 255 * D.rayMax, o = 6 * r;
    rayPos[o] = rayPos[o + 1] = rayPos[o + 2] = 0;
    rayPos[o + 3] = dirs[3 * r] * len; rayPos[o + 4] = dirs[3 * r + 1] * len; rayPos[o + 5] = dirs[3 * r + 2] * len;
    rayRad[2 * r] = 0; rayRad[2 * r + 1] = len; rayLen[2 * r] = rayLen[2 * r + 1] = len;
  }
  for (let k = 0; k < nHaze; k++) {
    const r = k % nRays, rad = hazeU[k] * L[r] / 255 * D.rayMax;
    hazePos[3 * k] = dirs[3 * r] * rad; hazePos[3 * k + 1] = dirs[3 * r + 1] * rad; hazePos[3 * k + 2] = dirs[3 * r + 2] * rad;
  }
  for (const n of ['position', 'rad', 'len']) rayGeo.attributes[n].needsUpdate = true;
  hazeGeo.attributes.position.needsUpdate = true;
  rayGeo.computeBoundingSphere(); hazeGeo.computeBoundingSphere();
}

// Glow around the AGN
const glowCanvas = document.createElement('canvas'); glowCanvas.width = glowCanvas.height = 128;
const gctx = glowCanvas.getContext('2d'), grad = gctx.createRadialGradient(64, 64, 0, 64, 64, 64);
grad.addColorStop(0, 'rgba(255,250,235,1)'); grad.addColorStop(0.15, 'rgba(255,210,140,0.8)');
grad.addColorStop(0.5, 'rgba(255,140,40,0.18)'); grad.addColorStop(1, 'rgba(255,120,20,0)');
gctx.fillStyle = grad; gctx.fillRect(0, 0, 128, 128);
const glow = new THREE.Sprite(new THREE.SpriteMaterial({ map: new THREE.CanvasTexture(glowCanvas),
  blending: THREE.AdditiveBlending, depthWrite: false, transparent: true }));
glow.scale.set(0.14 * D.rmax, 0.14 * D.rmax, 1); scene.add(glow); glow.visible = D.look === 'rays';
const cloudMat = new THREE.MeshStandardMaterial({ color: 0x7d93b8, roughness: 0.8, side: THREE.DoubleSide });
if (D.clouds && D.clouds.c) { cloudMat.vertexColors = true; cloudMat.color.set(0xffffff); }
document.getElementById('cloudlabel').textContent = D.cloudLabel;
if (D.colourbar) { document.getElementById('cbar').style.display = 'block';
  document.getElementById('cbmin').textContent = D.colourbar.vmin; document.getElementById('cbmax').textContent = D.colourbar.vmax;
  document.getElementById('cbgrad').style.background = 'linear-gradient(to right,' + D.colourbar.stops.join(',') + ')'; }
const denseMat = new THREE.MeshStandardMaterial({ color: 0x9aa4b2, roughness: 0.9, side: THREE.DoubleSide,
  transparent: true, opacity: 0.25, depthWrite: false });
const dense = makeMesh(D.dense, denseMat);
if (dense) { scene.add(dense); document.getElementById('densekey').style.display = 'block'; }
document.getElementById('showDense').onchange = e => { if (dense) dense.visible = e.target.checked; };
const clouds = makeMesh(D.clouds, cloudMat);
if (clouds) scene.add(clouds); else { document.getElementById('cloudkey').style.display = 'none'; document.getElementById('cloudctl').style.display = 'none'; }

// Cloud opacity, and a wedge cut out of the clouds (between two vertical planes through the AGN) to see inside
function setOpacity(v) {
  cloudMat.opacity = v; cloudMat.transparent = v < 1; cloudMat.depthWrite = v >= 1; cloudMat.needsUpdate = true;
  denseMat.opacity = 0.5 * v; denseMat.needsUpdate = true;
}
const opacityInput = document.getElementById('opacity');
opacityInput.oninput = () => setOpacity(+opacityInput.value); setOpacity(+opacityInput.value);
const planeA = new THREE.Plane(), planeB = new THREE.Plane();
function setWedge() {
  const on = document.getElementById('wedge').checked, deg = +document.getElementById('wedgeAngle').value;
  document.getElementById('wedgeDeg').innerHTML = deg + '&deg;';
  // the wedge opens towards the camera's starting direction, symmetric about it
  const h = deg / 2 * Math.PI / 180, c = Math.atan2(-2.2, 2.6);
  planeA.setFromNormalAndCoplanarPoint(new THREE.Vector3(Math.sin(c - h), -Math.cos(c - h), 0), new THREE.Vector3());
  planeB.setFromNormalAndCoplanarPoint(new THREE.Vector3(-Math.sin(c + h), Math.cos(c + h), 0), new THREE.Vector3());
  for (const m of [cloudMat, denseMat]) {
    m.clippingPlanes = on ? (deg <= 180 ? [planeA, planeB] : []) : [];
    m.clipIntersection = true; m.needsUpdate = true;
  }
}
document.getElementById('wedge').onchange = setWedge;
document.getElementById('wedgeAngle').oninput = setWedge; setWedge();
document.getElementById('showClouds').onchange = e => { if (clouds) clouds.visible = e.target.checked; };

const agn = new THREE.Mesh(new THREE.SphereGeometry(0.012 * D.rmax, 16, 16), new THREE.MeshBasicMaterial({ color: 0xffffff }));
scene.add(agn);
if (D.look === 'rays') scene.background = new THREE.Color(0x05070b);
const ring = new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(
  Array.from({ length: 128 }, (_, i) => new THREE.Vector3(D.ringR * Math.cos(i / 128 * 2 * Math.PI), D.ringR * Math.sin(i / 128 * 2 * Math.PI), 0))),
  new THREE.LineBasicMaterial({ color: 0x3d4a5c }));
scene.add(ring);
const axes = new THREE.AxesHelper(0.25 * D.rmax); scene.add(axes);

const slider = document.getElementById('slider'); slider.max = D.frames.length - 1;
function show(i) {
  fronts.forEach((m, k) => { if (m) m.visible = showFront && (k === i); });
  setRays(i);
  document.getElementById('time').textContent = D.frames[i].label;
  document.getElementById('lit').textContent = '  ' + (100 * D.frames[i].litFraction).toFixed(1) + '% of the region lit';
}
slider.oninput = () => show(+slider.value);
const start = Math.min(Math.max(parseInt(location.hash.slice(1)) || 0, 0), D.frames.length - 1);   // page.html#3 opens frame 3
slider.value = start; show(start);
let timer = null;
document.getElementById('play').onclick = e => {
  if (timer) { clearInterval(timer); timer = null; e.target.textContent = 'Play'; return; }
  e.target.textContent = 'Pause';
  timer = setInterval(() => { slider.value = (+slider.value + 1) % D.frames.length; show(+slider.value); }, 900);
};
// Recording: copies each rendered frame plus the time label to a 2D canvas and records that canvas while the
// camera turns slowly and the time steps through every frame; the file downloads when it is done.
const rec = document.createElement('canvas'), rctx = rec.getContext('2d');
let recorder = null;
function drawRecFrame() {
  if (!recorder) return;
  rctx.drawImage(renderer.domElement, 0, 0, rec.width, rec.height);
  const fs = Math.round(rec.height / 28);
  rctx.font = `600 ${fs}px -apple-system, Helvetica, Arial, sans-serif`; rctx.fillStyle = '#e6edf3';
  rctx.fillText(D.frames[+slider.value].label, fs, 1.6 * fs);
}
document.getElementById('record').onclick = () => {
  if (recorder) return;
  if (timer) document.getElementById('play').click();
  rec.width = 2 * Math.round(renderer.domElement.width / 2); rec.height = 2 * Math.round(renderer.domElement.height / 2);
  const type = ['video/mp4;codecs=avc1', 'video/webm;codecs=vp9', 'video/webm'].find(t => MediaRecorder.isTypeSupported(t)) || '';
  const chunks = [];
  recorder = new MediaRecorder(rec.captureStream(30), { mimeType: type, videoBitsPerSecond: 12e6 });
  recorder.ondataavailable = e => chunks.push(e.data);
  recorder.onstop = () => {
    const a = document.createElement('a'), ext = type.startsWith('video/mp4') ? 'mp4' : 'webm';
    a.href = URL.createObjectURL(new Blob(chunks, { type: type || 'video/webm' }));
    a.download = 'front3d.' + ext; a.click();
    recorder = null; controls.autoRotate = false; document.getElementById('recstate').textContent = 'saved front3d.' + ext;
  };
  controls.autoRotate = true; controls.autoRotateSpeed = 1.2;
  slider.value = 0; show(0); recorder.start();
  document.getElementById('recstate').textContent = 'recording...';
  let i = 0;
  const step = () => {
    if (i < D.frames.length - 1) { i++; slider.value = i; show(i); setTimeout(step, 1300); }
    else setTimeout(() => recorder.stop(), 5000);   // hold the last frame while the camera keeps turning
  };
  setTimeout(step, 1300);
};

const composer = new EffectComposer(renderer);
composer.addPass(new RenderPass(scene, camera));
if (D.look === 'rays') composer.addPass(new UnrealBloomPass(new THREE.Vector2(innerWidth, innerHeight), 0.5, 0.8, 0.7));
composer.addPass(new OutputPass());
addEventListener('resize', () => { camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix();
  renderer.setSize(innerWidth, innerHeight); composer.setSize(innerWidth, innerHeight); });
(function loop() { requestAnimationFrame(loop); rayMat.uniforms.time.value = performance.now() / 1000;
  controls.update(); composer.render(); drawRecFrame(); })();
</script></body></html>
"""
with open(a.out, "w") as fh:
    fh.write(html.replace("__DATA__", json.dumps(data)))
print(f"wrote {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB); open it in a browser")
