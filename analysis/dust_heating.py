"""How strongly AGN light heats the dust: radiation field, dust temperatures and absorbed power.

  python dust_heating.py HIIfraction_NNN.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--axis 0 0 1] [--dust-field DGR]
         [--distance 0.15] [--aperture 0.12] [--rmax 2] [--lbol 1e44]

Needs a VoroLite run with dustField set (the output then has DustAbsorbedPower, erg/s per cell).

From the power each cell's dust absorbs and its dust mass, the script infers the radiation flux the dust
sees, F = (absorbed power per gram of dust) / kappa_UV, expressed as U in units of the Habing flux
(1.6e-3 erg cm^-2 s^-1) as in Haidar et al. Grains of radius a then absorb pi a^2 Q_UV(a) F and settle at the
temperature where they re-emit that power with a far-IR efficiency Q(lambda) = 1.4e-3 (a / 0.1 um)
(lambda / 100 um)^-2 (silicate-like, beta = 2); Q_UV(a) = min(1, a / 0.03 um). These are equilibrium
temperatures: grains of a few nm are heated one photon at a time and their mid-IR colour temperature can
be higher. kappa_UV is the dust absorption per gram of dust averaged over the run's frequency groups,
taken as 3.5e4 cm^2/g: the UV (5-10 eV) value of the Milky Way curve VoroLite uses (absorption cross-section
per H of about 8e-22 cm^2 at a dust-to-gas ratio of 0.01).

Writes NNN_dustheating.png with three panels:
  1. radiation field U against radius, in the cones and in the disc plane, with the unattenuated 1/r^2 value
  2. equilibrium dust temperature against radius in the cones, for three grain sizes
  3. power absorbed by dust in apertures at --distance along both cone directions (the most the dust there
     can re-radiate), compared with what Haidar et al.'s formula predicts for unattenuated light
and prints the aperture numbers.
"""
import argparse
import os
import sys
import numpy as np
import h5py
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_vorolite import read_output

p = argparse.ArgumentParser()
p.add_argument("rtfile")
p.add_argument("snap")
p.add_argument("--centre", type=float, nargs=3, required=True)
p.add_argument("--axis", type=float, nargs=3, default=[0, 0, 1], help="cone axis (disc normal)")
p.add_argument("--dust-field", default="DGR")
p.add_argument("--distance", type=float, default=0.15, help="aperture distance from the AGN (code length units)")
p.add_argument("--aperture", type=float, default=0.12, help="aperture diameter (code length units)")
p.add_argument("--cone", type=float, default=35.0, help="half-opening angle counted as cone (deg)")
p.add_argument("--rmax", type=float, default=None)
p.add_argument("--lbol", type=float, default=None, help="AGN bolometric luminosity (erg/s), for the 1/r^2 reference")
p.add_argument("--kappa-uv", type=float, default=3.5e4, help="dust absorption per gram of dust in the UV (cm^2/g)")
a = p.parse_args()

kpc, habing = 3.0857e21, 1.6e-3
_trapz = getattr(np, "trapezoid", None) or np.trapz   # numpy 2 renamed trapz
rt = read_output(a.rtfile, coords=False, fields=["T"])
with h5py.File(a.rtfile, "r") as f:
    if "DustAbsorbedPower" not in f:
        raise SystemExit("this output has no DustAbsorbedPower: run VoroLite with dustField set")
    power = f["DustAbsorbedPower"][:]
idx = rt["index"].to_numpy().astype(np.int64)
with h5py.File(a.snap, "r") as f:
    g, h = f["PartType0"], f["Header"].attrs
    uL, uM = h["UnitLength_in_cm"], h["UnitMass_in_g"]
    mass = g["Masses"][:][idx] * uM
    dgr = np.maximum(g[a.dust_field][:][idx], 0.0)
    pos = g["Coordinates"][:][idx] - np.array(a.centre)

r = np.sqrt((pos**2).sum(axis=1))
axis = np.array(a.axis, float) / np.linalg.norm(a.axis)
cos_t = (pos @ axis) / np.maximum(r, 1e-30)
mdust = mass * dgr
ok = (mdust > 0) & (r > 0) & (r < (a.rmax if a.rmax else r.max()))
U = np.zeros_like(r)
U[ok] = power[ok] / mdust[ok] / a.kappa_uv / habing
cone = ok & (np.abs(cos_t) > np.cos(np.radians(a.cone)))
disc = ok & (np.abs(cos_t) < np.sin(np.radians(15.0)))


# --- equilibrium temperature of a grain of radius a_um in flux F
def emitted(T, a_um):
    lam = np.logspace(0, 4, 400) * 1e-4                   # 1 um - 1 cm, in cm
    x = np.minimum(1.4388 / (lam * T), 700)
    B = 2 * 6.626e-27 * 2.998e10**2 / lam**5 / np.expm1(x)  # erg s^-1 cm^-2 cm^-1 sr^-1
    Q = np.minimum(1.0, 1.4e-3 * (a_um / 0.1) * (lam / 100e-4)**-2)
    return 4 * np.pi * (a_um * 1e-4)**2 * _trapz(Q * np.pi * B, lam)


def temperature(F, a_um):
    absorbed = np.pi * (a_um * 1e-4)**2 * min(1.0, a_um / 0.03) * F
    return brentq(lambda T: emitted(T, a_um) - absorbed, 2.0, 3000.0)


sizes = [0.005, 0.05, 0.25]
Ugrid = np.logspace(-1, 8, 46)
Tgrid = {s: np.array([temperature(u * habing, s) for u in Ugrid]) for s in sizes}
T_of_U = lambda u, s: np.interp(np.log10(np.maximum(u, Ugrid[0])), np.log10(Ugrid), Tgrid[s])

# --- radial profiles (median U per shell, dust-mass weighted)
edges = np.linspace(0, (a.rmax if a.rmax else r[ok].max()), 31)
cen = 0.5 * (edges[1:] + edges[:-1])


def wmedian(vals, w):
    if len(vals) == 0 or w.sum() <= 0:
        return np.nan
    o = np.argsort(vals)
    c = np.cumsum(w[o])
    return vals[o][np.searchsorted(c, 0.5 * c[-1])]


def profile(sel):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = sel & (r >= lo) & (r < hi)
        out.append(wmedian(U[s], mdust[s]))
    return np.array(out)


Ucone, Udisc = profile(cone), profile(disc)

# --- apertures along both cone directions
rad_ap = 0.5 * a.aperture
print(f"apertures: diameter {a.aperture:g}, at {a.distance:g} along +/- axis {a.axis}")
ap_rows = []
for sgn in (+1, -1):
    c_ap = sgn * a.distance * axis
    s = ok & (np.sqrt(((pos - c_ap)**2).sum(axis=1)) < rad_ap)
    Pabs, Md = power[s].sum(), mdust[s].sum()
    Umed = wmedian(U[s], mdust[s])
    Ts = [T_of_U(Umed, sz) for sz in sizes]
    ap_rows.append((sgn, Pabs, Md, Umed, Ts))
    print(f"  {'+' if sgn > 0 else '-'}axis: absorbed {Pabs:.3e} erg/s, dust mass {Md / 1.989e33:.3e} Msun, median U {Umed:.3g}, "
          f"T_eq(a = {', '.join(f'{sz:g}' for sz in sizes)} um) = {', '.join(f'{t:.0f}' for t in Ts)} K")
if a.lbol:
    d_cm = a.distance * uL
    U_unatt = a.lbol / (4 * np.pi * d_cm**2) / habing
    print(f"  unattenuated AGN at {a.distance:g}: U = {U_unatt:.3g} (L_bol / 4 pi d^2 / Habing), "
          f"T_eq = {', '.join(f'{T_of_U(U_unatt, sz):.0f}' for sz in sizes)} K")

# --- figure
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
ax = axes[0]
x = cen * uL / kpc
ax.plot(x, Ucone, color="tab:orange", lw=2, label=f"cones (within {a.cone:g} deg of axis)")
ax.plot(x, Udisc, color="tab:blue", lw=2, label="disc plane (within 15 deg)")
if a.lbol:
    rr = np.linspace(edges[1], edges[-1], 100)
    ax.plot(rr * uL / kpc, a.lbol / (4 * np.pi * (rr * uL)**2) / habing, "k--", lw=1, label="unattenuated L_bol / 4 pi r^2")
ax.set_yscale("log"); ax.set_xlabel("r [kpc]"); ax.set_ylabel("U [Habing]")
ax.set_title("radiation field seen by the dust (dust-mass-weighted median)", fontsize=10)
ax.legend(fontsize=8, frameon=False)

ax = axes[1]
for sz, ls in zip(sizes, ["-", "--", ":"]):
    ax.plot(x, T_of_U(Ucone, sz), color="tab:orange", ls=ls, lw=2, label=f"a = {sz:g} um")
ax.axhspan(150, 220, color="0.85", zorder=0, label="Haidar et al. NLR dust")
ax.set_xlabel("r [kpc]"); ax.set_ylabel("equilibrium T_dust [K]")
ax.set_title("dust temperature in the cones (equilibrium)", fontsize=10)
ax.legend(fontsize=8, frameon=False)

ax = axes[2]
labels = [f"{'+' if sgn > 0 else '-'}axis" for sgn, *_ in ap_rows]
ax.bar(labels, [row[1] for row in ap_rows], color="tab:orange", width=0.5)
ax.set_yscale("log"); ax.set_ylabel("power absorbed by dust [erg/s]")
ax.set_title(f"apertures of {a.aperture:g} at {a.distance:g} along the axis\n(the most IR the dust there can emit)", fontsize=10)

base = os.path.splitext(a.rtfile)[0]
fig.savefig(base + "_dustheating.png", dpi=150)
print(f"wrote {base}_dustheating.png")
