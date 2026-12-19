"""Interactive 3D view of the radiation front: a page you open in a browser and can rotate, zoom and step through time.

  python front_3d.py OUTPUTDIR --centre 10 10 10 [--snap SNAPSHOT] [--nframes 8] [--res 128] [--out front3d.html]

The surface drawn is the boundary of the region the AGN light has reached (cells with any incoming photons), so it
shows the light front early on and, later, the shadows the clouds cast behind them as tunnels in that surface.
With --snap, the dense clouds (gas above the --cloud-percentile of density in the region) are drawn as well.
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
p.add_argument("--cloud-percentile", type=float, default=95.0, help="density percentile that defines a cloud")
p.add_argument("--nframes", type=int, default=8, help="number of outputs shown, spread over the run")
p.add_argument("--outputs", type=int, nargs="*", default=None, help="output numbers to show (overrides --nframes)")
p.add_argument("--res", type=int, default=128, help="grid cells per side")
p.add_argument("--rmax", type=float, default=None, help="radius of the run region (default: largest cell distance / 1.2)")
p.add_argument("--smooth", type=float, default=0.8, help="Gaussian smoothing of the surfaces, in grid cells")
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

# Regular grid over the run region; each grid point takes the value of the cell containing it
g = np.linspace(-rmax, rmax, a.res)
X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()]) + c
print(f"finding the cell under each of {a.res}^3 grid points...")
_, nearest = cKDTree(pos).query(pts, workers=-1)
inside = (np.sqrt(((pts - c)**2).sum(axis=1)) <= rmax).reshape(X.shape)
nearest = nearest.reshape(X.shape)
spacing = g[1] - g[0]


def surface(field, level):
    """Triangulated isosurface; vertices stored as uint16 grid coordinates to keep the page small."""
    f = gaussian_filter(field.astype(np.float32), a.smooth) if a.smooth > 0 else field.astype(np.float32)
    if f.max() <= level or f.min() >= level:
        return None
    verts, faces, _, _ = marching_cubes(f, level)
    q = np.round(verts / (a.res - 1) * 65535).astype(np.uint16)
    return {"v": base64.b64encode(q.tobytes()).decode(), "f": base64.b64encode(faces.astype(np.uint32).tobytes()).decode(),
            "nv": len(q), "nf": len(faces)}


frames = []
for f in chosen:
    d = read_output(f, coords=False, fields=["rate"])
    if not np.array_equal(d["index"].to_numpy(), index0):
        raise ValueError(f"{f} has different cells from the first output")
    lit = (d["rate"].to_numpy() > 0)[nearest] & inside
    t = d["time"].iloc[0] * a.time_unit_yr
    label = f"t = {t / 1e3:.3g} kyr" if t < 1e6 else f"t = {t / 1e6:.3g} Myr"
    s = surface(lit, 0.5)
    frames.append({"label": label, "mesh": s, "litFraction": float(lit.sum() / inside.sum())})
    print(f"  {os.path.basename(f)}: {label}, {100 * frames[-1]['litFraction']:.1f}% of the region lit, "
          f"{0 if s is None else s['nf']} triangles")

clouds = None
if a.snap:
    import h5py
    with h5py.File(a.snap, "r") as h:
        rho = h["PartType0/Density"][:][index0]
    level = np.percentile(rho, a.cloud_percentile)
    if level <= rho.min() or level >= rho.max():   # only a few density values: put the surface between them
        level = np.sqrt(rho.min() * rho.max())
    field = np.where(inside, np.log10(rho[nearest]), np.log10(rho.min()))
    clouds = surface(field, np.log10(level))
    print(f"clouds: density above the {a.cloud_percentile:g}th percentile, "
          f"{0 if clouds is None else clouds['nf']} triangles")

data = {"rmax": float(rmax), "res": a.res, "frames": frames, "clouds": clouds}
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
  <button id="play">Play</button></div>
 <div style="margin-top:6px"><span class="key" style="background:#ff9e2c;margin-left:0"></span>edge of the region reached by AGN light
  <span id="cloudkey"><span class="key" style="background:#7d93b8"></span><label><input id="showClouds" type="checkbox" checked> dense clouds</label></span></div>
</div>
<div id="hint">drag to rotate, scroll to zoom, right-drag to pan</div>
<script type="importmap">{"imports": {"three": "https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js",
 "three/addons/": "https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/"}}</script>
<script type="module">
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
const D = __DATA__;
const renderer = new THREE.WebGLRenderer({ antialias: true });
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
  geo.computeVertexNormals();
  return new THREE.Mesh(geo, material);
}
const frontMat = new THREE.MeshStandardMaterial({ color: 0xff9e2c, roughness: 0.55, metalness: 0.0, side: THREE.DoubleSide,
  transparent: true, opacity: 0.72, depthWrite: false });
const cloudMat = new THREE.MeshStandardMaterial({ color: 0x7d93b8, roughness: 0.8, side: THREE.DoubleSide });
const fronts = D.frames.map(f => { const m = makeMesh(f.mesh, frontMat); if (m) { m.visible = false; scene.add(m); } return m; });
const clouds = makeMesh(D.clouds, cloudMat); if (clouds) scene.add(clouds); else document.getElementById('cloudkey').style.display = 'none';
document.getElementById('showClouds').onchange = e => { if (clouds) clouds.visible = e.target.checked; };

const agn = new THREE.Mesh(new THREE.SphereGeometry(0.015 * D.rmax, 16, 16), new THREE.MeshBasicMaterial({ color: 0xffffff }));
scene.add(agn);
const ring = new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(
  Array.from({ length: 128 }, (_, i) => new THREE.Vector3(D.rmax * Math.cos(i / 128 * 2 * Math.PI), D.rmax * Math.sin(i / 128 * 2 * Math.PI), 0))),
  new THREE.LineBasicMaterial({ color: 0x3d4a5c }));
scene.add(ring);
const axes = new THREE.AxesHelper(0.25 * D.rmax); scene.add(axes);

const slider = document.getElementById('slider'); slider.max = D.frames.length - 1;
function show(i) {
  fronts.forEach((m, k) => { if (m) m.visible = (k === i); });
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
addEventListener('resize', () => { camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix(); renderer.setSize(innerWidth, innerHeight); });
(function loop() { requestAnimationFrame(loop); controls.update(); renderer.render(scene, camera); })();
</script></body></html>
"""
with open(a.out, "w") as fh:
    fh.write(html.replace("__DATA__", json.dumps(data)))
print(f"wrote {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB); open it in a browser")
