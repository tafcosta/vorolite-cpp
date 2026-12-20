"""Heating and mid-IR emission of each dust population (grain size x composition) in the AGN radiation field.

  python dust_populations.py HIIfraction_NNN.hdf5 snap_NNN.hdf5 --centre 10 10 10 [--axis 0 0 1]
         [--transfer-field DGR] [--sizes 0.01 0.1 1] [--types 0 1 2] [--type-materials silicate graphite mixture]
         [--distance 0.15] [--aperture 0.12]

Needs a VoroLite run with dustField set (output dataset DustAbsorbedPowerGroup, with the group energies and the
dust cross-section VoroLite used as attributes).

1. Radiation field per cell and group: VoroLite's dust (from --transfer-field, Milky Way cross-section kappa_g)
   absorbed P_g, so the energy flux the cell's dust sees in group g is F_g = P_g / (kappa_g * M_dust).
2. Each population is a test grain of radius a and one material, its abundance given by its own tracer
   DustGasRatio_a{a}_type{t} (the dust-to-gas ratio if all dust were that population). A grain absorbs
   pi a^2 sum_g F_g Q_abs(a, lambda_g) and, in equilibrium, re-emits it with 4 pi a^2 int Q_abs pi B_lambda(T).
3. In apertures at --distance along both cone directions, the script sums each population's emission in the
   five MIRI bands (5.6, 10, 15, 18, 21 um) and fits a single blackbody to 10-21 um, as Haidar et al. did, so
   the fitted temperature can be compared directly with their 150-220 K.

Absorption efficiencies use Q_abs = 1 - exp(-4 x I(lambda)), x = 2 pi a / lambda, with I = Im[(m^2-1)/(m^2+2)]
approximated per material: carbon strongly absorbing from the UV to the near-IR; silicate absorbing in the UV,
nearly transparent in the optical, with the 9.7 and 18 um features; both with Q ~ lambda^-2 in the far-IR,
normalised to Q(100 um) = 1.0e-3 (carbon) and 1.4e-3 (silicate) for a = 0.1 um. 'mixture' averages the two.
These are approximations (tens of per cent in the UV/optical); Draine's tables would be the next step.
Temperatures are equilibrium temperatures: grains of ~0.01 um and smaller are heated one photon at a time,
which this script does not model.

Writes NNN_dustpopulations.png and prints a table per population and aperture.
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
p.add_argument("--axis", type=float, nargs=3, default=[0, 0, 1])
p.add_argument("--transfer-field", default="DGR", help="the dustField used in the VoroLite run")
p.add_argument("--tracer", default="DustGasRatio_a{a}_type{t}", help="name pattern of the population tracers")
p.add_argument("--sizes", nargs="+", default=["0.01", "0.1", "1"], help="grain radii in um, as written in the tracer names")
p.add_argument("--types", nargs="+", default=["0", "1", "2"])
p.add_argument("--type-materials", nargs="+", default=["silicate", "graphite", "mixture"],
               help="material of each type, in the order of --types (Arepo dust model: 0 silicate, 1 graphite, 2 mixed)")
p.add_argument("--distance", type=float, default=0.15)
p.add_argument("--aperture", type=float, default=0.12)
a = p.parse_args()

h_eV_um = 1.23984   # lambda [um] = 1.23984 / E [eV]
mpX = 1.6726e-24 / 0.76
rho_grain = {"graphite": 2.2, "silicate": 3.5, "mixture": 2.85}
_trapz = getattr(np, "trapezoid", None) or np.trapz


def I_carbon(lam):
    lam = np.asarray(lam, float)
    return np.minimum(0.6, 0.04 * (lam / 100.0)**-1)


def I_silicate(lam):
    lam = np.asarray(lam, float)
    base = np.where(lam < 0.15, 0.5, np.where(lam < 0.25, 0.25, np.where(lam < 1.0, 0.015, 0.01)))
    fir = 0.056 * (lam / 100.0)**-1 * (1 + 1.5 * np.exp(-(lam - 9.7)**2 / 2.0) + 0.8 * np.exp(-(lam - 18.0)**2 / 12.5))
    return np.where(lam < 8.0, base, np.maximum(fir, 0.01))


def Qabs(a_um, lam_um, material):
    I = {"graphite": I_carbon, "silicate": I_silicate}.get(material)
    if I is None:
        I = lambda l: 0.5 * (I_carbon(l) + I_silicate(l))
    x = 2 * np.pi * a_um / np.asarray(lam_um, float)
    return 1.0 - np.exp(-4.0 * x * I(lam_um))


def planck_lam(lam_cm, T):
    x = np.minimum(1.4388 / (lam_cm * T), 700.0)
    return 2 * 6.626e-27 * 2.998e10**2 / lam_cm**5 / np.expm1(x)   # erg s^-1 cm^-2 cm^-1 sr^-1


lam_fir = np.logspace(0, 4, 500)   # um, for emission
Tgrid = np.logspace(np.log10(3.0), np.log10(3000.0), 300)

# --- read the run and the snapshot
rt = read_output(a.rtfile, coords=False, fields=["T"])
idx = rt["index"].to_numpy().astype(np.int64)
with h5py.File(a.rtfile, "r") as f:
    if "DustAbsorbedPowerGroup" not in f:
        raise SystemExit("this output has no DustAbsorbedPowerGroup: rerun with the current VoroLite and dustField set")
    ds = f["DustAbsorbedPowerGroup"]
    Pg = ds[:].astype(float)
    Emean = ds.attrs["GroupMeanEnergy_eV"]
    sigma_H = ds.attrs["DustSigmaPerH_at_DGR0.01"]
lam_g = h_eV_um / Emean
kappa_g = sigma_H / (0.01 * mpX)   # cm^2 per gram of dust, as used by VoroLite

with h5py.File(a.snap, "r") as f:
    g, hd = f["PartType0"], f["Header"].attrs
    uM = hd["UnitMass_in_g"]
    mass = g["Masses"][:][idx].astype(float) * uM
    D_transfer = np.maximum(g[a.transfer_field][:][idx], 0.0)
    pos = g["Coordinates"][:][idx].astype(float) - np.array(a.centre)
    tracers = {}
    for s in a.sizes:
        for t in a.types:
            name = a.tracer.format(a=s, t=t)
            tracers[(s, t)] = np.maximum(g[name][:][idx], 0.0) if name in g else None

Md = mass * D_transfer
F = np.zeros_like(Pg)
okd = Md > 0
F[okd] = Pg[okd] / (kappa_g[None, :] * Md[okd, None])   # erg cm^-2 s^-1 per group

r = np.sqrt((pos**2).sum(axis=1))
axis = np.array(a.axis, float) / np.linalg.norm(a.axis)
apertures = {sgn: okd & (np.sqrt(((pos - sgn * a.distance * axis)**2).sum(axis=1)) < 0.5 * a.aperture) for sgn in (+1, -1)}
bands = np.array([5.6, 10.0, 15.0, 18.0, 21.0])


def fit_bb(Fnu):
    """single-blackbody temperature fitted (in log, free normalisation) to the 10-21 um bands"""
    lam = bands[1:] * 1e-4
    best, bestT = np.inf, np.nan
    for T in np.linspace(40, 600, 561):
        model = planck_lam(lam, T) * lam**2          # ~ B_nu
        resid = np.log(Fnu[1:]) - np.log(model)
        resid -= resid.mean()
        chi = (resid**2).sum()
        if chi < best:
            best, bestT = chi, T
    return bestT


print(f"apertures: diameter {a.aperture:g} at {a.distance:g} along +/- {a.axis}; materials "
      + ", ".join(f"type {t} = {m}" for t, m in zip(a.types, a.type_materials)))
rows = []
for (s, t), D in tracers.items():
    if D is None:
        print(f"  a = {s} um, type {t}: tracer not in snapshot, skipped")
        continue
    a_um = float(s)
    mat = a.type_materials[a.types.index(t)]
    Qg = Qabs(a_um, lam_g, mat)
    absorbed = np.pi * (a_um * 1e-4)**2 * (F * Qg[None, :]).sum(axis=1)         # erg/s per grain
    Qf = Qabs(a_um, lam_fir, mat)
    emit = np.array([4 * np.pi * (a_um * 1e-4)**2 * _trapz(Qf * np.pi * planck_lam(lam_fir * 1e-4, T), lam_fir * 1e-4) for T in Tgrid])
    Tcell = np.interp(np.log(np.maximum(absorbed, 1e-300)), np.log(emit), Tgrid, left=Tgrid[0], right=Tgrid[-1])
    mgrain = 4.0 / 3.0 * np.pi * (a_um * 1e-4)**3 * rho_grain[mat]
    Ngr = mass * D / mgrain
    Qb = Qabs(a_um, bands, mat)
    for sgn, sel in apertures.items():
        if sel.sum() == 0:
            continue
        w = Ngr[sel]
        Labs = (w * absorbed[sel]).sum()
        Tmed = np.average(Tcell[sel], weights=w) if w.sum() > 0 else np.nan
        # emission in the bands: L_lambda = sum N 4 pi a^2 Q pi B_lambda(T); F_nu ~ L_lambda lambda^2
        Llam = np.array([(w * 4 * np.pi * (a_um * 1e-4)**2 * q * np.pi * planck_lam(lb * 1e-4, Tcell[sel])).sum()
                         for lb, q in zip(bands, Qb)])
        Fnu = Llam * (bands * 1e-4)**2
        Tbb = fit_bb(Fnu) if np.all(Fnu[1:] > 0) else np.nan
        ratio = Fnu[3] / Fnu[1] if Fnu[1] > 0 else np.nan
        rows.append((s, t, mat, sgn, Labs, Tmed, Tbb, ratio, Fnu / Fnu[2] if Fnu[2] > 0 else Fnu))
        print(f"  a = {s:>4} um, {mat:8s} {'+' if sgn > 0 else '-'}axis: absorbed {Labs:.3e} erg/s, "
              f"mean T_eq {Tmed:6.1f} K, blackbody fit to 10-21 um {Tbb:6.1f} K, F18/F10 {ratio:.2f}")

if not rows:
    raise SystemExit("no populations found in the apertures")

fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
cols = {"graphite": "k", "silicate": "tab:blue", "mixture": "tab:purple"}
mk = {a.sizes[0]: "o", a.sizes[1]: "s", a.sizes[2]: "^"} if len(a.sizes) >= 3 else {s: "o" for s in a.sizes}
for s, t, mat, sgn, Labs, Tmed, Tbb, ratio, sed in rows:
    lab = f"a = {s} um, {mat}" if sgn > 0 else None
    axes[0].scatter(Tmed, Tbb, color=cols.get(mat, "0.5"), marker=mk.get(s, "o"), label=lab)
    axes[1].plot(bands, sed, color=cols.get(mat, "0.5"), marker=mk.get(s, "o"), lw=1, alpha=0.8 if sgn > 0 else 0.4)
    axes[2].scatter(Labs, Tbb, color=cols.get(mat, "0.5"), marker=mk.get(s, "o"))
for ax in (axes[0], axes[2]):
    ax.axhspan(150, 220, color="0.88", zorder=0)
axes[0].plot([0, 600], [0, 600], "k:", lw=0.8)
axes[0].set_xlabel("mean equilibrium T [K]"); axes[0].set_ylabel("blackbody fit to 10-21 um [K]")
axes[0].set_title("temperature in the apertures (grey: Haidar et al. 150-220 K)", fontsize=10)
axes[0].legend(fontsize=7, frameon=False)
axes[1].set_yscale("log"); axes[1].set_xlabel("wavelength [um]"); axes[1].set_ylabel("F_nu / F_nu(15 um)")
axes[1].set_title("MIRI-band SEDs (observed NLR dust: F18/F10 ~ 4)", fontsize=10)
axes[2].set_xscale("log"); axes[2].set_xlabel("power absorbed by the population in the aperture [erg/s]")
axes[2].set_ylabel("blackbody fit [K]"); axes[2].set_title("energy budget vs fitted temperature", fontsize=10)
base = os.path.splitext(a.rtfile)[0]
fig.savefig(base + "_dustpopulations.png", dpi=150)
print(f"wrote {base}_dustpopulations.png")
