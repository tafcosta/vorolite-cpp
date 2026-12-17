"""Radial velocity distribution of hot ionised, cool ionised and cool neutral gas.

  python velocity_plot.py HIIfraction_NNN.txt|.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--rmax 2] [--Tcut 2e4]

Mass-weighted dM/dv_r for three kinds of gas within rmax of the source:
  hot ionised  (T > Tcut), cool ionised (T < Tcut, xHII > 0.5), cool neutral (T < Tcut, xHII < 0.5).
Writes NNN_velocity.png.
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
p.add_argument("--rmax", type=float, default=None, help="only gas within this distance (code units)")
p.add_argument("--Tcut", type=float, default=2e4, help="temperature separating hot and cool gas (K)")
a = p.parse_args()

rt = read_output(a.rtfile, coords=False, fields=["xHII", "T"])
idx = rt["index"].to_numpy().astype(np.int64)
xHII, T = rt["xHII"].to_numpy(), rt["T"].to_numpy()

with h5py.File(a.snap, "r") as f:
    g, uV = f["PartType0"], f["Header"].attrs["UnitVelocity_in_cm_per_s"]
    mass = g["Masses"][:][idx]
    pos = g["Coordinates"][:][idx] - np.array(a.centre)
    vel = g["Velocities"][:][idx]

r = np.sqrt((pos**2).sum(axis=1))
vr = (vel * pos).sum(axis=1) / np.maximum(r, 1e-12) * uV / 1e5   # km/s
inside = r < (a.rmax if a.rmax else np.inf)

groups = [("hot ionised", inside & (T > a.Tcut), "tab:red"),
          ("cool ionised (photoionised)", inside & (T <= a.Tcut) & (xHII > 0.5), "tab:blue"),
          ("cool neutral", inside & (T <= a.Tcut) & (xHII <= 0.5), "tab:gray")]

edges = np.linspace(np.percentile(vr[inside], 0.1), np.percentile(vr[inside], 99.9), 151)
dv = edges[1] - edges[0]
fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
Mtot = mass[inside].sum()
for label, sel, colour in groups:
    h, _ = np.histogram(vr[sel], bins=edges, weights=mass[sel])
    frac = mass[sel].sum() / Mtot
    vmean = np.sum(mass[sel] * vr[sel]) / max(mass[sel].sum(), 1e-300)
    ax.step(edges[:-1], h / dv, where="post", color=colour, lw=1.5,
            label=f"{label}: {100 * frac:.1f}% of mass, <v_r> = {vmean:.0f} km/s")
    print(f"{label:28s} {100 * frac:6.2f}% of mass, mass-weighted <v_r> = {vmean:7.1f} km/s, "
          f"outflowing (v_r > 100 km/s): {100 * mass[sel & (vr > 100)].sum() / max(mass[sel].sum(), 1e-300):5.1f}%")
ax.set_yscale("log")
ax.set_xlabel(r"$v_r$ [km/s]")
ax.set_ylabel(r"d$M$/d$v_r$ [code mass per km/s]")
ax.axvline(0, color="k", lw=0.5)
ax.legend(fontsize=8)
ax.set_title(f"gas within {a.rmax if a.rmax else 'the run region'} of the source, T split at {a.Tcut:g} K", fontsize=10)

out = a.rtfile.rsplit(".", 1)[0] + "_velocity.png"
fig.savefig(out, dpi=150)
print("wrote", out)
