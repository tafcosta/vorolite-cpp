"""Video of a VoroLite++ run: a slice through the source, one frame per output.

  python make_video.py OUTPUTDIR --centre 10 10 10 [--field xHI] [--plane xz] [--width 4] [--offset 0 0]
                       [--res 800] [--fps 8] [--out front.mp4] [--time-unit-yr 9.778e8]

Each pixel shows the Voronoi cell containing it (nearest cell centre in 3D). The mesh does not move between
outputs, so this is worked out once; each frame then only reads the chosen field. Works with text or HDF5
outputs (HDF5 is much faster to read). Fields: xHI (log), xHII, xHeIII, T (log), rate (log), and lit (1 where
a cell receives any AGN photons: shows the light front and the shadows behind clouds, whatever the cell size).
With --snap SNAPSHOT, the gas density from the snapshot is drawn in grey underneath, and the field 'lit' becomes a
warm tint over the gas the AGN light has reached, so the light front and the shadows behind clouds show against
the gas structure.
Writes an MP4 with ffmpeg if available, otherwise an animated GIF. --frames DIR also saves each frame as PNG.
"""
import argparse
import os
import shutil
import sys
import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.colors import LogNorm, Normalize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output, list_outputs

FIELDS = {  # name: (label, log, default range, colour map)
    "xHI":    ("neutral hydrogen fraction", True,  (1e-6, 1.0), "magma"),
    "xHII":   ("HII fraction",              False, (0.0, 1.0),  "viridis"),
    "xHeIII": ("HeIII fraction",            False, (0.0, 1.0),  "cividis"),
    "T":      ("temperature [K]",           True,  (1e3, 1e8),  "inferno"),
    "rate":   ("incoming photon rate [1/s]", True, (1e30, 1e50), "cubehelix"),
    "lit":    ("reached by AGN photons",     False, (0.0, 1.0),  "gray"),
}
SOURCE_FIELD = {"lit": "rate"}   # derived fields and the output column they come from

p = argparse.ArgumentParser()
p.add_argument("outdir")
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--field", default="xHI", choices=list(FIELDS))
p.add_argument("--vrange", type=float, nargs=2, default=None)
p.add_argument("--plane", default="xz", choices=["xy", "xz", "yz"])
p.add_argument("--rmax", type=float, default=None, help="radius of the run region, i.e. maxRadius (default: largest cell distance / 1.2)")
p.add_argument("--width", type=float, default=None, help="map width (default: diameter of the run region)")
p.add_argument("--offset", type=float, nargs=2, default=[0.0, 0.0], help="shift the view within the plane")
p.add_argument("--snap", default=None, help="snapshot: draw its gas density in grey underneath (with --field lit)")
p.add_argument("--res", type=int, default=800)
p.add_argument("--fps", type=float, default=8)
p.add_argument("--out", default=None, help="output file (.mp4 or .gif)")
p.add_argument("--frames", default=None, help="also save each frame as PNG in this directory")
p.add_argument("--time-unit-yr", type=float, default=9.778e8, help="code time unit in years (kpc/(km/s): 9.778e8)")
a = p.parse_args()

files = list_outputs(a.outdir)
if not files:
    raise SystemExit(f"no HIIfraction_NNN files in {a.outdir}")
print(f"{len(files)} outputs, {files[0]} ... {files[-1]}")

# Geometry from the first output: which cell each pixel falls in
first = read_output(files[0])
pos = first[["x", "y", "z"]].to_numpy()
c = np.array(a.centre)
# VoroLite keeps cells out to 1.2 maxRadius as a buffer; rays stop at maxRadius, so only that region is shown
rmax = a.rmax or np.sqrt(((pos - c)**2).sum(axis=1)).max() / 1.2
i, j, k = {"xy": (0, 1, 2), "xz": (0, 2, 1), "yz": (1, 2, 0)}[a.plane]
half = (a.width or 2 * rmax) / 2
u = np.linspace(-half, half, a.res) + a.offset[0]
v = np.linspace(-half, half, a.res) + a.offset[1]
U, V = np.meshgrid(u, v)
pts = np.zeros((U.size, 3))
pts[:, i], pts[:, j] = U.ravel(), V.ravel()
pts += c
print("finding the cell under each pixel...")
_, nearest = cKDTree(pos).query(pts, workers=-1)
outside = (np.sqrt(((pts - c)**2).sum(axis=1)) > rmax).reshape(U.shape)
nearest = nearest.reshape(U.shape)
index0 = first["index"].to_numpy()

label, logscale, default_range, cmap = FIELDS[a.field]
vr = a.vrange or default_range
norm = LogNorm(*vr) if logscale else Normalize(*vr)
overlay = a.field == "lit" and a.snap is not None

fig, ax = plt.subplots(figsize=(7, 6.2), constrained_layout=True)
extent = [u[0], u[-1], v[0], v[-1]]
if overlay:
    # Grey density underneath (fixed), warm tint where the AGN light has arrived (changes per frame)
    import h5py
    with h5py.File(a.snap, "r") as f:
        rho_all = f["PartType0/Density"][:]
    rho = rho_all[index0][nearest].astype(float)
    lo, hi = np.percentile(rho[~outside], [1, 99.5])
    grey = np.clip((np.log10(rho) - np.log10(lo)) / (np.log10(hi) - np.log10(lo)), 0, 1)
    base = plt.get_cmap("bone")(0.08 + 0.8 * grey)[..., :3]
    tint = np.array([1.0, 0.62, 0.18])
    background = np.array([1.0, 1.0, 1.0])
    img = ax.imshow(base, origin="lower", extent=extent, interpolation="nearest")
    from matplotlib.patches import Patch
    mid = np.array(plt.get_cmap("bone")(0.5)[:3])
    ax.legend(handles=[Patch(color=0.55 * mid + 0.45 * tint, label="reached by AGN light"),
                       Patch(color=mid, label="not reached (gas density in grey)")],
              loc="upper right", fontsize=8, framealpha=0.9)
else:
    img = ax.imshow(np.zeros(U.shape), origin="lower", extent=extent, cmap=cmap, norm=norm, interpolation="nearest")
    cmap_obj = img.get_cmap().copy(); cmap_obj.set_bad("white"); img.set_cmap(cmap_obj)
    if a.field != "lit":
        fig.colorbar(img, ax=ax, label=label, shrink=0.85)
names = "xyz"
ax.set_xlabel(f"{names[i]} - {names[i]}_source"); ax.set_ylabel(f"{names[j]} - {names[j]}_source")
title = ax.set_title("")

def frame(n):
    column = SOURCE_FIELD.get(a.field, a.field)
    d = read_output(files[n], coords=False, fields=[column])
    if not np.array_equal(d["index"].to_numpy(), index0):
        raise ValueError(f"{files[n]} has different cells from the first output")
    vals = d[column].to_numpy()[nearest].astype(float)
    if a.field == "lit":
        vals = (vals > 0).astype(float)
    if overlay:
        lit = vals[..., None] > 0.5
        rgb = np.where(lit, 0.55 * base + 0.45 * tint, base)
        rgb[outside] = background
        img.set_data(rgb)
    else:
        if logscale:
            vals = np.maximum(vals, vr[0])
        vals[outside] = np.nan
        img.set_data(vals)
    t = d["time"].iloc[0] * a.time_unit_yr
    title.set_text(f"t = {t / 1e3:.3g} kyr" if t < 1e6 else f"t = {t / 1e6:.3g} Myr")
    if a.frames:
        os.makedirs(a.frames, exist_ok=True)
        fig.savefig(os.path.join(a.frames, f"frame_{n:04d}.png"), dpi=120)
    print(f"  frame {n + 1}/{len(files)}: {os.path.basename(files[n])}, {title.get_text()}")
    return img, title

out = a.out or os.path.join(a.outdir, f"video_{a.field}_{a.plane}" + (".mp4" if shutil.which("ffmpeg") else ".gif"))
if out.endswith(".mp4") and not shutil.which("ffmpeg"):
    out = out[:-4] + ".gif"
    print("ffmpeg not found: writing an animated GIF instead")
writer = animation.FFMpegWriter(fps=a.fps, bitrate=4000) if out.endswith(".mp4") else animation.PillowWriter(fps=a.fps)
anim = animation.FuncAnimation(fig, frame, frames=len(files), blit=False)
anim.save(out, writer=writer, dpi=120)
print("wrote", out)
