"""Phase diagrams of a VoroLite++ output, showing which gas is ionised and how.

  python phase_diagram.py HIIfraction_NNN.txt|.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--vrmin 100] [--wind]

Reads the VoroLite output and the snapshot (Density, Masses, Velocities, and AGNWindFraction if present)
and writes NNN_phase.png with four panels:
  1. density-temperature, all gas, coloured by mass-weighted HII fraction
  2. the same for outflowing gas: radial velocity > vrmin (km/s), or wind material with --wind
  3. density-temperature, coloured by how the gas is ionised: photoionised (lit, cold),
     photo + collisional (lit, hot), collisional only (dark, hot), or neutral
  4. radial velocity against radius, coloured by HII fraction
Temperatures are the ones VoroLite used (from the snapshot). Densities are hydrogen number densities.
"""
import argparse
import numpy as np
import pandas as pd
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

p = argparse.ArgumentParser()
p.add_argument("rtfile")
p.add_argument("snap")
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--vrmin", type=float, default=100.0, help="outflow: radial velocity above this (km/s)")
p.add_argument("--wind", action="store_true", help="outflow: AGNWindFraction > 0.5 instead of radial velocity")
p.add_argument("--Thot", type=float, default=2e4, help="temperature above which collisional ionisation matters")
p.add_argument("--bins", type=int, default=200)
a = p.parse_args()

# VoroLite output
rt = read_output(a.rtfile)
idx = rt["index"].to_numpy().astype(np.int64)
xHII, rate, T = rt["xHII"].to_numpy(), rt["rate"].to_numpy(), rt["T"].to_numpy()
time0 = rt["time"].iloc[0]
print(f"{len(rt)} cells, time {time0:.3e} code units")

# Snapshot fields for the same cells
with h5py.File(a.snap, "r") as f:
    g, h = f["PartType0"], f["Header"].attrs
    uL, uM, uV = h["UnitLength_in_cm"], h["UnitMass_in_g"], h["UnitVelocity_in_cm_per_s"]
    rho = g["Density"][:][idx]
    mass = g["Masses"][:][idx]
    vel = g["Velocities"][:][idx]
    wind = g["AGNWindFraction"][:][idx] if "AGNWindFraction" in g else None
    pos = g["Coordinates"][:][idx]

# Check alignment with the VoroLite positions
mismatch = np.abs(pos[:1000] - rt[["x", "y", "z"]].to_numpy()[:1000]).max()
assert mismatch < 1e-4, f"positions do not match ({mismatch}): wrong snapshot for this output?"

nH = rho * uM / uL**3 * 0.76 / 1.6726e-24
d = pos - np.array(a.centre)
r = np.sqrt((d**2).sum(axis=1))
vr = (vel * d).sum(axis=1) / np.maximum(r, 1e-12) * uV / 1e5   # km/s

if a.wind:
    if wind is None:
        raise SystemExit("snapshot has no AGNWindFraction; use --vrmin instead")
    outflow, outlabel = wind > 0.5, "wind material (AGNWindFraction > 0.5)"
else:
    outflow, outlabel = vr > a.vrmin, f"outflowing gas (v_r > {a.vrmin:g} km/s)"

ion = xHII > 0.5
lit = rate > 1e-20 * rate.max()
hot = T > a.Thot
category = np.select([ion & lit & ~hot, ion & lit & hot, ion & ~lit & hot], [0, 1, 2], default=3)
names = ["photoionised (lit, cold)", "photo + collisional (lit, hot)", "collisional only (dark, hot)", "neutral / other"]

M = mass.sum()
print("mass fractions:")
for k, nm in enumerate(names):
    print(f"  {nm:32s} {100 * mass[category == k].sum() / M:6.2f}%   of outflow: "
          f"{100 * mass[(category == k) & outflow].sum() / max(mass[outflow].sum(), 1e-300):6.2f}%")
print(f"{outlabel}: {100 * mass[outflow].sum() / M:.2f}% of the mass")

lnH, lT = np.log10(np.maximum(nH, 1e-10)), np.log10(np.maximum(T, 1.0))
ex = [np.percentile(lnH, 0.1) - 0.2, np.percentile(lnH, 99.9) + 0.2, np.percentile(lT, 0.1) - 0.2, np.percentile(lT, 99.9) + 0.2]
edges = [np.linspace(ex[0], ex[1], a.bins + 1), np.linspace(ex[2], ex[3], a.bins + 1)]

def weighted_mean_map(sel, value):
    m, _, _ = np.histogram2d(lnH[sel], lT[sel], bins=edges, weights=mass[sel])
    v, _, _ = np.histogram2d(lnH[sel], lT[sel], bins=edges, weights=(mass * value)[sel])
    return np.where(m > 0, v / np.maximum(m, 1e-300), np.nan).T, m.T

fig, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
for ax, sel, title in [(axes[0, 0], np.ones_like(ion), "all gas"), (axes[0, 1], outflow, outlabel)]:
    v, m = weighted_mean_map(sel, xHII)
    im = ax.imshow(v, origin="lower", extent=ex, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.contour(np.log10(np.maximum(m, 1e-30)), levels=np.log10(m.max()) - np.array([4, 3, 2, 1]),
               extent=ex, colors="w", linewidths=0.5, alpha=0.6)
    ax.set_title(title + f"  ({100 * mass[sel].sum() / M:.1f}% of mass)", fontsize=10)
    fig.colorbar(im, ax=ax, label="mass-weighted HII fraction")

# Dominant ionisation process (by mass) in each pixel
ms = np.stack([np.histogram2d(lnH[category == k], lT[category == k], bins=edges, weights=mass[category == k])[0].T
               for k in range(4)])
dominant = np.where(ms.sum(axis=0) > 0, ms.argmax(axis=0), np.nan)
cmap = ListedColormap(["#1f77b4", "#9467bd", "#d62728", "#7f7f7f"])
im = axes[1, 0].imshow(dominant, origin="lower", extent=ex, aspect="auto", cmap=cmap,
                       norm=BoundaryNorm(np.arange(-0.5, 4.5), 4))
cb = fig.colorbar(im, ax=axes[1, 0], ticks=range(4)); cb.ax.set_yticklabels(names, fontsize=8)
axes[1, 0].axhline(np.log10(a.Thot), color="k", ls=":", lw=0.8)
axes[1, 0].set_title("how the gas is ionised (dominant by mass)", fontsize=10)

for ax in [axes[0, 0], axes[0, 1], axes[1, 0]]:
    ax.set_xlabel(r"log $n_{\rm H}$ [cm$^{-3}$]"); ax.set_ylabel("log T [K]")

# Radial velocity against radius
re = np.linspace(0, r.max(), a.bins + 1)
ve = np.linspace(np.percentile(vr, 0.5), np.percentile(vr, 99.5), a.bins + 1)
m, _, _ = np.histogram2d(r, vr, bins=[re, ve], weights=mass)
v, _, _ = np.histogram2d(r, vr, bins=[re, ve], weights=mass * xHII)
im = axes[1, 1].imshow(np.where(m > 0, v / np.maximum(m, 1e-300), np.nan).T, origin="lower",
                       extent=[re[0], re[-1], ve[0], ve[-1]], aspect="auto", cmap="viridis", vmin=0, vmax=1)
fig.colorbar(im, ax=axes[1, 1], label="mass-weighted HII fraction")
axes[1, 1].axhline(0, color="w", lw=0.5)
axes[1, 1].set_xlabel("distance from source [code units]"); axes[1, 1].set_ylabel(r"$v_r$ [km/s]")
axes[1, 1].set_title("radial velocity", fontsize=10)

out = a.rtfile.rsplit(".", 1)[0] + "_phase.png"
fig.savefig(out, dpi=130)
print("wrote", out)
