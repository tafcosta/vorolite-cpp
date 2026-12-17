"""Slice map showing where the outflow is and which part the quasar has ionised.

  python outflow_map.py HIIfraction_NNN.txt|.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--plane xz] [--width 4]
                        [--vmin 50] [--Tcut 2e4] [--res 1000]

A slice through the source. Each pixel shows the Voronoi cell containing it (nearest cell centre in 3D):
  grey scale:  gas density, for gas that is not outflowing
  blue:        outflowing cool gas photoionised by the quasar (T < Tcut, xHII > 0.5, reached by photons)
  red:         outflowing hot gas (T > Tcut; ionised by collisions and/or the quasar)
  yellow:      outflowing cool neutral gas
Outflowing means radial velocity > vmin (km/s). Writes NNN_outflowmap.png.
"""
import argparse
import numpy as np
import pandas as pd
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output
import h5py
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

p = argparse.ArgumentParser()
p.add_argument("rtfile")
p.add_argument("snap")
p.add_argument("--centre", type=float, nargs=3, required=True, help="source position")
p.add_argument("--plane", default="xz", choices=["xy", "xz", "yz"])
p.add_argument("--width", type=float, default=None, help="map width (default: 2 x radius of the output)")
p.add_argument("--offset", type=float, nargs=2, default=[0.0, 0.0], help="shift the map centre within the plane")
p.add_argument("--vmin", type=float, default=50.0, help="outflow: radial velocity above this (km/s)")
p.add_argument("--Tcut", type=float, default=2e4)
p.add_argument("--res", type=int, default=1000)
a = p.parse_args()

rt = read_output(a.rtfile)
idx = rt["index"].to_numpy().astype(np.int64)
pos_rt = rt[["x", "y", "z"]].to_numpy()
xHII, rate, T = rt["xHII"].to_numpy(), rt["rate"].to_numpy(), rt["T"].to_numpy()

with h5py.File(a.snap, "r") as f:
    g, h = f["PartType0"], f["Header"].attrs
    uL, uM, uV = h["UnitLength_in_cm"], h["UnitMass_in_g"], h["UnitVelocity_in_cm_per_s"]
    rho = g["Density"][:][idx]
    vel = g["Velocities"][:][idx]

c = np.array(a.centre)
d = pos_rt - c
r = np.sqrt((d**2).sum(axis=1))
vr = (vel * d).sum(axis=1) / np.maximum(r, 1e-12) * uV / 1e5
nH = rho * uM / uL**3 * 0.76 / 1.6726e-24

out = vr > a.vmin
cool = T <= a.Tcut
lit = rate > 1e-20 * rate.max()
photo = out & cool & (xHII > 0.5) & lit
hotout = out & ~cool
neutral = out & cool & (xHII <= 0.5)

# Pixel grid on the slice plane through the source; nearest cell centre in 3D = the Voronoi cell containing the pixel
axes_of = {"xy": (0, 1, 2), "xz": (0, 2, 1), "yz": (1, 2, 0)}
i, j, k = axes_of[a.plane]
half = (a.width or 2 * r.max()) / 2
u = np.linspace(-half, half, a.res) + a.offset[0]
v = np.linspace(-half, half, a.res) + a.offset[1]
U, V = np.meshgrid(u, v)
pts = np.zeros((U.size, 3))
pts[:, i], pts[:, j], pts[:, k] = U.ravel(), V.ravel(), 0.0
pts += c

print("building tree...")
tree = cKDTree(pos_rt)
dist, nearest = tree.query(pts, workers=-1)
outside = r[nearest] > r.max() * 0.999   # pixels beyond the run region
nearest = nearest.reshape(U.shape)

# Grey-scale density background
logn = np.log10(nH[nearest])
lo, hi = np.percentile(logn, [1, 99.5])
grey = np.clip((logn - lo) / (hi - lo), 0, 1)
img = np.dstack([grey, grey, grey]) * 0.85

colours = {"photo": (0.12, 0.47, 0.90), "hot": (0.85, 0.15, 0.15), "neutral": (0.98, 0.82, 0.10)}
for key, sel in [("hot", hotout), ("neutral", neutral), ("photo", photo)]:
    m = sel[nearest]
    img[m] = colours[key]
img[outside.reshape(U.shape)] = 1.0

fig, ax = plt.subplots(figsize=(8, 8), constrained_layout=True)
names = "xyz"
ax.imshow(img, origin="lower", extent=[u[0], u[-1], v[0], v[-1]], interpolation="nearest")
ax.set_xlabel(f"{names[i]} - {names[i]}_source"); ax.set_ylabel(f"{names[j]} - {names[j]}_source")
ax.legend(handles=[Patch(color=colours["photo"], label="outflow, cool, photoionised by the quasar"),
                   Patch(color=colours["hot"], label=f"outflow, hot (T > {a.Tcut:g} K)"),
                   Patch(color=colours["neutral"], label="outflow, cool, neutral"),
                   Patch(color="0.5", label="not outflowing (grey: density)")],
          loc="upper right", fontsize=8, framealpha=0.85)
t0 = rt["time"].iloc[0]
ax.set_title(f"slice through the source ({a.plane} plane), outflow: $v_r$ > {a.vmin:g} km/s, t = {t0:.3g} code units",
             fontsize=10)

frac = {key: sel[nearest].mean() for key, sel in [("photo", photo), ("hot", hotout), ("neutral", neutral)]}
print("share of map area: " + ", ".join(f"{k} {100 * f:.1f}%" for k, f in frac.items()))
outfile = a.rtfile.rsplit(".", 1)[0] + f"_outflowmap_{a.plane}.png"
fig.savefig(outfile, dpi=150)
print("wrote", outfile)
