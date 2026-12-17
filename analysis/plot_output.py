"""Quick-look plots of a VoroLite++ output file: slices through the source and radial profiles.

  python plot_output.py HIIfraction_NNN.txt|.hdf5 --centre 10 10 10 [--snap snap.hdf5] [--width 4] [--thickness 0.05]

Makes NNN_slice.png (HII fraction, HeIII fraction, temperature, incoming photon rate in a thin slab
through the source, in the x-y plane) and NNN_profile.png (mean fractions and temperature against
distance from the source). With --snap, profiles are mass-weighted and the slices show gas density too.
"""
import argparse
import numpy as np
import pandas as pd
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument("file")
p.add_argument("--centre", type=float, nargs=3, required=True, help="source position (code units)")
p.add_argument("--snap", help="snapshot, for masses and densities")
p.add_argument("--width", type=float, default=None, help="slice width (default: 2 x max radius in the file)")
p.add_argument("--thickness", type=float, default=0.05, help="slab thickness (code units)")
p.add_argument("--pixels", type=int, default=600)
a = p.parse_args()

d = read_output(a.file)
print(f"{len(d)} cells, t = {d['time'].iloc[0]:.3e} code units ({d['time'].iloc[0] * 977.8e6:.3g} yr if 1 unit = 0.978 Gyr)")

c = np.array(a.centre)
dx, dy, dz = (d[k].to_numpy() - c[i] for i, k in enumerate("xyz"))
r = np.sqrt(dx**2 + dy**2 + dz**2)

mass = dens = None
if a.snap:
    import h5py
    with h5py.File(a.snap, "r") as f:
        idx = d["index"].to_numpy().astype(np.int64)
        order = np.argsort(idx)
        g = f["PartType0"]
        mass = np.empty(len(idx)); dens = np.empty(len(idx))
        mass[order] = g["Masses"][:][idx[order]]
        dens[order] = g["Density"][:][idx[order]]

# Slices: nearest cell along each pixel in a thin slab (cells are small near the source, so a slab is fine)
half = (a.width or 2 * r.max()) / 2
slab = (np.abs(dz) < a.thickness / 2) & (np.abs(dx) < half) & (np.abs(dy) < half)
print(f"{slab.sum()} cells in the slab")
from scipy.spatial import cKDTree
tree = cKDTree(np.c_[dx[slab], dy[slab]])
g1 = np.linspace(-half, half, a.pixels)
X, Y = np.meshgrid(g1, g1)
_, nearest = tree.query(np.c_[X.ravel(), Y.ravel()])

panels = [("xHII", "HII fraction", "viridis", False), ("xHeIII", "HeIII fraction", "magma", False)]
if "T" in d: panels.append(("T", "temperature [K]", "inferno", True))
panels.append(("rate", "incoming photon rate [1/s]", "cividis", True))
if dens is not None: panels.insert(0, ("density", "density [code units]", "gray", True))

fig, axes = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 4), constrained_layout=True)
for ax, (key, label, cmap, log) in zip(np.atleast_1d(axes), panels):
    v = (dens if key == "density" else d[key].to_numpy())[slab][nearest].reshape(X.shape)
    if log:
        v = np.log10(np.maximum(v, 1e-30 if key != "T" else 1.0)); label = "log " + label
    im = ax.imshow(v, origin="lower", extent=[-half, half, -half, half], cmap=cmap)
    ax.set_xlabel("x - x_src"); ax.set_ylabel("y - y_src"); ax.set_title(label, fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.8)
stem = a.file.rsplit(".", 1)[0]
fig.savefig(stem + "_slice.png", dpi=130)

# Radial profiles (mass-weighted if masses are available)
w = mass if mass is not None else np.ones_like(r)
bins = np.linspace(0, r.max(), 60)
k = np.digitize(r, bins) - 1
def prof(v):
    num = np.bincount(k, w * v, len(bins)); den = np.bincount(k, w, len(bins))
    return np.where(den > 0, num / np.maximum(den, 1e-300), np.nan)[:-1]
rc = 0.5 * (bins[1:] + bins[:-1])
fig, ax = plt.subplots(1, 2 if "T" in d else 1, figsize=(10 if "T" in d else 5, 4), constrained_layout=True)
ax = np.atleast_1d(ax)
for key, lab in [("xHII", "HII"), ("xHeII", "HeII"), ("xHeIII", "HeIII")]:
    ax[0].plot(rc, prof(d[key].to_numpy()), label=lab)
ax[0].set_xlabel("distance from source"); ax[0].set_ylabel(("mass-weighted " if mass is not None else "") + "mean fraction")
ax[0].legend()
if "T" in d:
    ax[1].semilogy(rc, prof(d["T"].to_numpy())); ax[1].set_xlabel("distance from source"); ax[1].set_ylabel("mean T [K]")
fig.savefig(stem + "_profile.png", dpi=130)

if mass is not None:
    print(f"mass-weighted HII fraction within {r.max():.2f}: {np.sum(mass * d['xHII']) / mass.sum():.4f}")
print("wrote", stem + "_slice.png", stem + "_profile.png")
