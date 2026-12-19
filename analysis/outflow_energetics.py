"""Energy and momentum of the outflow, split into cool neutral, cool photoionised and hot gas.

  python outflow_energetics.py HIIfraction_NNN.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--lbol 1e45] [--vmin 50] [--Tcut 2e4] [--rmax 2]

Outflowing gas is gas with radial velocity above vmin (km/s); phases as in outflow_phases.py:
  cool neutral (T < Tcut, xHII <= 0.5), cool photoionised (T < Tcut, xHII > 0.5), hot (T > Tcut).
Writes NNN_energetics.png with three panels:
  1. share of the outflow's mass, radial momentum, kinetic energy and thermal energy in each phase
  2. radial momentum outflow rate through spherical shells, in units of L_bol / c
  3. kinetic (solid) and thermal (dotted) energy outflow rates through spherical shells, in units of L_bol
"""
import argparse
import os
import sys
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output

p = argparse.ArgumentParser()
p.add_argument("rtfile")
p.add_argument("snap")
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--lbol", type=float, default=1e45, help="AGN bolometric luminosity (erg/s), for normalising")
p.add_argument("--vmin", type=float, default=50.0, help="outflow: radial velocity above this (km/s)")
p.add_argument("--Tcut", type=float, default=2e4, help="temperature separating cool and hot gas (K)")
p.add_argument("--rmax", type=float, default=None, help="only gas within this distance (code units)")
p.add_argument("--nbins", type=int, default=20, help="radial shells")
a = p.parse_args()

kB, mp, c_light, X = 1.380649e-16, 1.6726e-24, 2.9979e10, 0.76

rt = read_output(a.rtfile, coords=False, fields=["xHII", "T"])
idx = rt["index"].to_numpy().astype(np.int64)
xHII, T = rt["xHII"].to_numpy(), rt["T"].to_numpy()

with h5py.File(a.snap, "r") as f:
    g, h = f["PartType0"], f["Header"].attrs
    uL, uM, uV = h["UnitLength_in_cm"], h["UnitMass_in_g"], h["UnitVelocity_in_cm_per_s"]
    mass = g["Masses"][:][idx] * uM                                  # g
    pos = (g["Coordinates"][:][idx] - np.array(a.centre)) * uL       # cm
    vel = g["Velocities"][:][idx] * uV                               # cm/s

r = np.sqrt((pos**2).sum(axis=1))
vr = (vel * pos).sum(axis=1) / np.maximum(r, 1e-30)
v2 = (vel**2).sum(axis=1)
# mean molecular weight: helium neutral in cool gas, everything ionised in hot gas
mu = np.where(T > a.Tcut, 0.59, 4.0 / (1.0 + 3.0 * X + 4.0 * X * xHII))
e_kin = 0.5 * mass * v2                                              # erg
e_th = 1.5 * mass / (mu * mp) * kB * T                               # erg
p_r = mass * vr                                                      # g cm/s

rmax_cm = (a.rmax * uL) if a.rmax else r.max()
out = (vr > a.vmin * 1e5) & (r < rmax_cm)
cool = out & (T <= a.Tcut)
phases = [("cool neutral", cool & (xHII <= 0.5), "0.55"),
          ("cool photoionised", cool & (xHII > 0.5), "tab:blue"),
          ("hot", out & (T > a.Tcut), "tab:red")]

# --- totals
quantities = [("mass", mass), ("radial momentum", p_r), ("kinetic energy", e_kin), ("thermal energy", e_th)]
units = {"mass": (1.989e33, "Msun"), "radial momentum": (1.989e33 * 1e5, "Msun km/s"),
         "kinetic energy": (1.0, "erg"), "thermal energy": (1.0, "erg")}
print(f"outflow (v_r > {a.vmin:g} km/s, r < {rmax_cm / uL:g}):")
for qname, q in quantities:
    tot = q[out].sum()
    shares = "  ".join(f"{label} {100 * q[sel].sum() / tot:5.1f}%" for label, sel, _ in phases)
    print(f"  {qname:16s} {tot / units[qname][0]:.3e} {units[qname][1]:10s} {shares}")

# --- radial outflow rates through shells: sum over the shell of (quantity * v_r) / shell width
edges = np.linspace(0, rmax_cm, a.nbins + 1)
centres_kpc = 0.5 * (edges[1:] + edges[:-1]) / 3.0857e21
dr = edges[1] - edges[0]


def rate(q, sel):
    return np.histogram(r[sel], bins=edges, weights=(q * vr)[sel])[0] / dr


fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)

ax = axes[0]
x = np.arange(len(quantities))
bottom = np.zeros(len(quantities))
for label, sel, colour in phases:
    share = np.array([q[sel].sum() / q[out].sum() for _, q in quantities])
    ax.bar(x, share, bottom=bottom, color=colour, width=0.65, label=label)
    for xi, b, s in zip(x, bottom, share):
        if s > 0.06:
            ax.text(xi, b + s / 2, f"{100 * s:.0f}%", ha="center", va="center", fontsize=9,
                    color="w" if colour != "0.55" else "k")
    bottom += share
ax.set_xticks(x, [qn.replace(" ", "\n") for qn, _ in quantities])
ax.set_ylim(0, 1); ax.set_ylabel("share of the outflow")
ax.set_title(f"outflowing gas (v_r > {a.vmin:g} km/s)", fontsize=10)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=9, frameon=False)

ax = axes[1]
for label, sel, colour in phases:
    ax.plot(centres_kpc, rate(p_r, sel) / (a.lbol / c_light), color=colour, lw=2, label=label)
ax.plot(centres_kpc, rate(p_r, out) / (a.lbol / c_light), color="k", lw=1, ls="--", label="all outflow")
ax.set_yscale("log"); ax.set_xlabel("r [kpc]"); ax.set_ylabel(r"$\dot p_r \,/\, (L_{\rm bol}/c)$")
ax.set_title("radial momentum outflow rate", fontsize=10)
ax.legend(fontsize=8, frameon=False)

ax = axes[2]
for label, sel, colour in phases:
    ax.plot(centres_kpc, rate(e_kin, sel) / a.lbol, color=colour, lw=2)
    ax.plot(centres_kpc, rate(e_th, sel) / a.lbol, color=colour, lw=1.5, ls=":")
ax.plot([], [], color="k", lw=2, label="kinetic"); ax.plot([], [], color="k", lw=1.5, ls=":", label="thermal")
ax.set_yscale("log"); ax.set_xlabel("r [kpc]"); ax.set_ylabel(r"$\dot E \,/\, L_{\rm bol}$")
ax.set_title("energy outflow rate", fontsize=10)
ax.legend(fontsize=8, frameon=False)

base = os.path.splitext(a.rtfile)[0]
fig.savefig(base + "_energetics.png", dpi=150)
print(f"wrote {base}_energetics.png")
