"""How the photoionised outflow scales with AGN luminosity, across several VoroLite runs.

  python luminosity_scaling.py --run 1e44 RT_L44.hdf5 snap_L44.hdf5 --run 1e45 RT_L45.hdf5 snap_L45.hdf5 \
         --run 1e46 RT_L46.hdf5 snap_L46.hdf5 --centre 10 10 10 [--vmin 50] [--Tcut 2e4] [--rmax 2] [--out scaling.png]

Each --run gives L_bol (erg/s), a VoroLite output and its snapshot. Outflowing gas (v_r > vmin km/s, r < rmax) is
split as in outflow_phases.py: cool photoionised (T < Tcut, xHII > 0.5), cool neutral (T < Tcut, xHII <= 0.5)
and hot (T > Tcut).

Kinetic power of a phase: sum over its cells of (1/2) m v^2 * v_r / r, i.e. each cell's kinetic energy crossing
its own radius; summed this is the familiar observational estimate (1/2) M v^3 / R. Ratios use the same
definition for every phase.

Electron density of the photoionised outflow: n_e = n_H (xHII + (Y / 4X) (xHeII + 2 xHeIII)), given as the
mass-weighted median and the emission-weighted median (weights n_e^2 V, as line-ratio densities are weighted),
each with the 16-84 percentile range.

Prints a table and power-law slopes between the runs, and writes a three-panel figure:
  1. kinetic power of the photoionised outflow (erg/s) and as a fraction of L_bol
  2. photoionised share of the outflow's kinetic power, and its ratio to the rest (cool neutral + hot);
     the photoionised share of the outflow mass for comparison
  3. electron density of the photoionised outflow (mass- and emission-weighted)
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
p.add_argument("--run", nargs=3, action="append", metavar=("LBOL", "RTFILE", "SNAP"), required=True)
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--vmin", type=float, default=50.0)
p.add_argument("--Tcut", type=float, default=2e4)
p.add_argument("--rmax", type=float, default=None, help="only gas within this distance (code units)")
p.add_argument("--out", default="luminosity_scaling.png")
a = p.parse_args()

X, Y, mp = 0.76, 0.24, 1.6726e-24
yHe = Y / (4 * X)


def wquantiles(v, w, qs):
    if len(v) == 0 or w.sum() <= 0:
        return [np.nan] * len(qs)
    o = np.argsort(v)
    c = np.cumsum(w[o]) / w.sum()
    return [v[o][min(np.searchsorted(c, q), len(v) - 1)] for q in qs]


results = []
for Lstr, rtfile, snap in a.run:
    L = float(Lstr)
    rt = read_output(rtfile, coords=False, fields=["xHII", "xHeII", "xHeIII", "T"])
    idx = rt["index"].to_numpy().astype(np.int64)
    xHII, xHeII, xHeIII, T = (rt[k].to_numpy() for k in ("xHII", "xHeII", "xHeIII", "T"))
    with h5py.File(snap, "r") as f:
        g, h = f["PartType0"], f["Header"].attrs
        uL, uM, uV = h["UnitLength_in_cm"], h["UnitMass_in_g"], h["UnitVelocity_in_cm_per_s"]
        mass = g["Masses"][:][idx].astype(float) * uM
        rho = g["Density"][:][idx].astype(float) * uM / uL**3
        pos = (g["Coordinates"][:][idx].astype(float) - np.array(a.centre)) * uL
        vel = g["Velocities"][:][idx].astype(float) * uV
    r = np.sqrt((pos**2).sum(axis=1))
    vr = (vel * pos).sum(axis=1) / np.maximum(r, 1e-30)
    v2 = (vel**2).sum(axis=1)
    rmax = a.rmax * uL if a.rmax else r.max()
    out = (vr > a.vmin * 1e5) & (r < rmax) & (r > 0)
    cool = out & (T <= a.Tcut)
    ion, neu, hot = cool & (xHII > 0.5), cool & (xHII <= 0.5), out & (T > a.Tcut)
    Ek = 0.5 * mass * v2 * vr / np.maximum(r, 1e-30)   # erg/s per cell
    P = {k: Ek[s].sum() for k, s in (("ion", ion), ("neu", neu), ("hot", hot))}
    M = {k: mass[s].sum() for k, s in (("ion", ion), ("neu", neu), ("hot", hot))}
    nH = X * rho / mp
    ne = nH * (xHII + yHe * (xHeII + 2 * xHeIII))
    V = mass / rho
    ne_m = wquantiles(ne[ion], mass[ion], [0.16, 0.5, 0.84])
    ne_e = wquantiles(ne[ion], (ne**2 * V)[ion], [0.16, 0.5, 0.84])
    Ptot = sum(P.values())
    results.append(dict(L=L, Pion=P["ion"], Ptot=Ptot, Prest=P["neu"] + P["hot"], Mion=M["ion"], Mtot=sum(M.values()),
                        Mcool=M["ion"] + M["neu"], ne_m=ne_m, ne_e=ne_e, P=P))
    print(f"L_bol = {L:.2e} erg/s ({os.path.basename(rtfile)})")
    print(f"  kinetic power: photoionised {P['ion']:.3e}, cool neutral {P['neu']:.3e}, hot {P['hot']:.3e} erg/s; "
          f"photoionised / L_bol = {P['ion'] / L:.2e}")
    print(f"  photoionised share of kinetic power {P['ion'] / Ptot:.3f}, ratio to the rest {P['ion'] / max(P['neu'] + P['hot'], 1e-300):.3f}; "
          f"share of outflow mass {M['ion'] / sum(M.values()):.3f}, of cool outflow mass {M['ion'] / max(M['ion'] + M['neu'], 1e-300):.3f}")
    print(f"  n_e of photoionised outflow [cm^-3]: mass-weighted {ne_m[1]:.3g} ({ne_m[0]:.3g}-{ne_m[2]:.3g}), "
          f"emission-weighted {ne_e[1]:.3g} ({ne_e[0]:.3g}-{ne_e[2]:.3g})")

results.sort(key=lambda d: d["L"])
Ls = np.array([d["L"] for d in results])
if len(results) >= 2:
    def slope(y):
        y = np.asarray(y, float)
        ok = (y > 0) & np.isfinite(y)
        return np.polyfit(np.log10(Ls[ok]), np.log10(y[ok]), 1)[0] if ok.sum() >= 2 else np.nan
    print("power-law slopes d log / d log L_bol (least squares over the runs):")
    print(f"  photoionised kinetic power {slope([d['Pion'] for d in results]):.2f}; "
          f"photoionised share of kinetic power {slope([d['Pion'] / d['Ptot'] for d in results]):.2f}; "
          f"photoionised mass {slope([d['Mion'] for d in results]):.2f}")
    print(f"  n_e (mass-weighted median) {slope([d['ne_m'][1] for d in results]):.2f}; "
          f"n_e (emission-weighted median) {slope([d['ne_e'][1] for d in results]):.2f}")

def pos(v):   # non-positive values cannot go on log axes: leave them out
    v = np.asarray(v, float)
    return np.where(v > 0, v, np.nan)


fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
ax = axes[0]
ax.plot(Ls, pos([d["Pion"] for d in results]), "o-", color="tab:blue", label="photoionised")
ax.plot(Ls, pos([d["Ptot"] for d in results]), "s--", color="k", label="whole outflow")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel(r"$L_{\rm bol}$ [erg/s]"); ax.set_ylabel(r"$\dot E_{\rm kin}$ [erg/s]")
ax.set_title("kinetic power", fontsize=10); ax.legend(fontsize=8, frameon=False)
ax2 = ax.twinx()
ax2.plot(Ls, pos([d["Pion"] / d["L"] for d in results]), "o:", color="tab:blue", alpha=0.5)
ax2.set_yscale("log"); ax2.set_ylabel(r"photoionised $\dot E_{\rm kin}/L_{\rm bol}$ (dotted)", color="tab:blue")

ax = axes[1]
ax.plot(Ls, pos([d["Pion"] / d["Ptot"] for d in results]), "o-", color="tab:blue", label="share of the outflow's kinetic power")
ax.plot(Ls, pos([d["Pion"] / max(d["Prest"], 1e-300) for d in results]), "D-", color="tab:green", label="ratio to the rest (neutral + hot)")
ax.plot(Ls, pos([d["Mion"] / d["Mtot"] for d in results]), "s--", color="0.5", label="share of the outflow mass")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel(r"$L_{\rm bol}$ [erg/s]")
ax.set_title("photoionised outflow relative to the rest", fontsize=10); ax.legend(fontsize=8, frameon=False)

ax = axes[2]
for key, mk, col, lab in (("ne_m", "o", "tab:blue", "mass-weighted"), ("ne_e", "s", "tab:red", "emission-weighted")):
    med = pos([d[key][1] for d in results])
    lo = med - np.array([d[key][0] for d in results])
    hi = np.array([d[key][2] for d in results]) - med
    ax.errorbar(Ls * (1.05 if key == "ne_e" else 1.0), med, yerr=[lo, hi], fmt=mk + "-", color=col, capsize=3, label=lab)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel(r"$L_{\rm bol}$ [erg/s]"); ax.set_ylabel(r"$n_e$ [cm$^{-3}$]")
ax.set_title("electron density of the photoionised outflow (median, 16-84%)", fontsize=10)
ax.legend(fontsize=8, frameon=False)
fig.savefig(a.out, dpi=150)
print(f"wrote {a.out}")
