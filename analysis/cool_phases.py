"""Compare cool ionised and cool neutral gas in the outflow.

  python cool_phases.py HIIfraction_NNN.txt|.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--vmin 50] [--Tcut 2e4] [--rmax 2]

Cool gas (T < Tcut) with radial velocity above vmin (km/s), split by HII fraction (> 0.5 ionised, else neutral).
Writes NNN_coolphases.png: mass-weighted distributions, each normalised to its own total mass, of
radial velocity, hydrogen density and distance from the source. Use --vmin -1e9 to include all cool gas.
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
p.add_argument("--vmin", type=float, default=50.0, help="only gas with radial velocity above this (km/s)")
p.add_argument("--Tcut", type=float, default=2e4, help="cool gas: T below this (K)")
p.add_argument("--rmax", type=float, default=None, help="only gas within this distance (code units)")
p.add_argument("--nbins", type=int, default=40)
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

base = (T <= a.Tcut) & (vr > a.vmin) & (r < (a.rmax if a.rmax else np.inf))
phases = [("cool ionised", base & (xHII > 0.5), "tab:blue"),
          ("cool neutral", base & (xHII <= 0.5), "tab:gray")]

def weighted_median(x, w):
    if len(x) == 0:
        return np.nan
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return x[o][np.searchsorted(c, 0.5 * c[-1])]

Mcool = mass[base].sum()
print(f"cool gas (T < {a.Tcut:g} K) with v_r > {a.vmin:g} km/s: {base.sum()} cells")
for label, sel, _ in phases:
    m = mass[sel]
    print(f"  {label:12s} {100 * m.sum() / max(Mcool, 1e-300):5.1f}% of the mass; mass-weighted medians: "
          f"v_r {weighted_median(vr[sel], m):7.1f} km/s, n_H {weighted_median(nH[sel], m):9.3g} cm^-3, "
          f"r {weighted_median(r[sel], m):5.2f}")

panels = [("radial velocity [km/s]", vr, a.vmin > 0),
          (r"$n_{\rm H}$ [cm$^{-3}$]", nH, True),
          ("distance from source [code units]", r, False)]

fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
for ax, (xlabel, x, logx) in zip(axes, panels):
    xs = x[base]
    if logx:
        lo, hi = np.log10(xs[xs > 0].min()), np.log10(xs.max())
        if hi - lo < 1e-6: lo, hi = lo - 0.5, hi + 0.5          # all values equal
        edges = np.logspace(lo, hi, a.nbins + 1)
        width = np.diff(np.log10(edges))
    else:
        lo, hi = xs.min(), xs.max()
        if hi - lo < 1e-12 * max(abs(hi), 1.0): lo, hi = lo - 0.5, hi + 0.5
        edges = np.linspace(lo, hi, a.nbins + 1)
        width = np.diff(edges)
    for label, sel, colour in phases:
        if not sel.any():
            continue
        hist, _ = np.histogram(x[sel], bins=edges, weights=mass[sel])
        ax.step(edges[:-1], hist / width / mass[sel].sum(), where="post", color=colour, lw=1.8,
                label=f"{label} ({100 * mass[sel].sum() / max(Mcool, 1e-300):.0f}% of mass)")
    if logx:
        ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("mass fraction per " + ("dex" if logx else "unit"))
axes[0].legend(fontsize=8)
fig.suptitle(f"cool gas (T < {a.Tcut:g} K), $v_r$ > {a.vmin:g} km/s"
             + (f", r < {a.rmax:g}" if a.rmax else "") + "; each curve normalised to its own mass", fontsize=10)

outfile = a.rtfile.rsplit(".", 1)[0] + "_coolphases.png"
fig.savefig(outfile, dpi=150)
print("wrote", outfile)
