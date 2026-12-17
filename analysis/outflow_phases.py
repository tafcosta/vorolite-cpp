"""Ionisation state of outflowing gas.

  python outflow_phases.py HIIfraction_NNN.txt|.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--vmin 50] [--Tcut 2e4] [--rmax 2]

Gas with radial velocity above vmin (km/s), in three phases:
  cool neutral (T < Tcut, xHII <= 0.5), cool photoionised (T < Tcut, xHII > 0.5), hot (T > Tcut).
Writes NNN_outflowphases.png with three panels:
  1. cool gas only: share of cool neutral and cool photoionised mass in each velocity bin
  2. all gas: share of cool neutral, cool photoionised and hot mass in each velocity bin
  3. density distribution of each phase, as a fraction of the total outflow mass per dex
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

p = argparse.ArgumentParser()
p.add_argument("rtfile")
p.add_argument("snap")
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--vmin", type=float, default=50.0, help="outflow: radial velocity above this (km/s)")
p.add_argument("--Tcut", type=float, default=2e4, help="temperature separating cool and hot gas (K)")
p.add_argument("--rmax", type=float, default=None, help="only gas within this distance (code units)")
p.add_argument("--nbins", type=int, default=30)
a = p.parse_args()

rt = read_output(a.rtfile, coords=False, fields=["xHII", "T"])
idx = rt["index"].to_numpy().astype(np.int64)
xHII, T = rt["xHII"].to_numpy(), rt["T"].to_numpy()

with h5py.File(a.snap, "r") as f:
    g, h = f["PartType0"], f["Header"].attrs
    uL, uM, uV = h["UnitLength_in_cm"], h["UnitMass_in_g"], h["UnitVelocity_in_cm_per_s"]
    mass = g["Masses"][:][idx]
    rho = g["Density"][:][idx]
    pos = g["Coordinates"][:][idx] - np.array(a.centre)
    vel = g["Velocities"][:][idx]

r = np.sqrt((pos**2).sum(axis=1))
vr = (vel * pos).sum(axis=1) / np.maximum(r, 1e-12) * uV / 1e5   # km/s
nH = rho * uM / uL**3 * 0.76 / 1.6726e-24

out = (vr > a.vmin) & (r < (a.rmax if a.rmax else np.inf))
cool, hot = out & (T <= a.Tcut), out & (T > a.Tcut)
phases = [("cool neutral", cool & (xHII <= 0.5), "0.55"),
          ("cool photoionised", cool & (xHII > 0.5), "tab:blue"),
          ("hot", hot, "tab:red")]

Mout, Mcool = mass[out].sum(), mass[cool].sum()
print(f"outflow (v_r > {a.vmin:g} km/s): {100 * Mout / mass.sum():.2f}% of the gas mass in the region")
for label, sel, _ in phases:
    print(f"  {label:18s} {100 * mass[sel].sum() / Mout:6.2f}% of outflow mass"
          + (f", {100 * mass[sel].sum() / Mcool:6.2f}% of cool outflow mass" if label != "hot" else ""))

vedges = np.logspace(np.log10(a.vmin), np.log10(vr[out].max()), a.nbins + 1)
vcentres = np.sqrt(vedges[1:] * vedges[:-1])
binned = {label: np.histogram(vr[sel], bins=vedges, weights=mass[sel])[0] for label, sel, _ in phases}

def stacked(ax, labels, title):
    total = sum(binned[l] for l in labels)
    bottom = np.zeros_like(vcentres)
    for label, _, colour in phases:
        if label not in labels:
            continue
        share = np.where(total > 0, binned[label] / np.maximum(total, 1e-300), 0.0)
        ax.fill_between(vedges, np.r_[bottom, bottom[-1]], np.r_[bottom + share, (bottom + share)[-1]],
                        step="post", color=colour, lw=0, label=label)
        bottom += share
    ax.set_xscale("log"); ax.set_ylim(0, 1); ax.set_xlim(vedges[0], vedges[-1])
    ax.set_xlabel(r"$v_r$ [km/s]"); ax.set_ylabel("share of mass in velocity bin")
    ax.set_title(title, fontsize=10)
    # mark bins with very little mass, where the shares are noisy
    sparse = total < 1e-4 * total.max()
    for lo, hi, s in zip(vedges[:-1], vedges[1:], sparse):
        if s:
            ax.axvspan(lo, hi, color="w", alpha=0.6, lw=0)

fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
stacked(axes[0], ["cool neutral", "cool photoionised"], f"cool gas (T < {a.Tcut:g} K)")
stacked(axes[1], ["cool neutral", "cool photoionised", "hot"], "all gas")
axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=9, frameon=False)

# Density distribution of each phase, normalised to the total outflow mass
lnH = np.log10(nH[out])
nedges = np.linspace(lnH.min(), lnH.max(), 2 * a.nbins + 1)
dex = np.diff(nedges)
for label, sel, colour in phases:
    hist, _ = np.histogram(np.log10(nH[sel]), bins=nedges, weights=mass[sel])
    axes[2].step(10**nedges[:-1], hist / dex / Mout, where="post", color=colour, lw=1.8,
                 label=f"{label} ({100 * mass[sel].sum() / Mout:.0f}%)")
axes[2].set_xscale("log"); axes[2].set_yscale("log")
axes[2].set_xlabel(r"$n_{\rm H}$ [cm$^{-3}$]"); axes[2].set_ylabel("fraction of outflow mass per dex")
axes[2].set_title("density distribution", fontsize=10)
axes[2].legend(fontsize=8)

fig.suptitle(f"outflowing gas, $v_r$ > {a.vmin:g} km/s" + (f", r < {a.rmax:g}" if a.rmax else ""), fontsize=11)
outfile = a.rtfile.rsplit(".", 1)[0] + "_outflowphases.png"
fig.savefig(outfile, dpi=150)
print("wrote", outfile)
