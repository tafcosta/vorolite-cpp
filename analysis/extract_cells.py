"""
Write a small, compressed extract of an Arepo snapshot for quick analysis elsewhere.

Keeps every cell that is hot (T > --Tkeep) and still dusty (any dust tracer above --dkeep),
because those are the cells that matter for collisional dust heating and dust cooling,
plus a random fraction --frac of all other cells within --rmax of the centre.
Each cell carries a weight (1/hotfrac or 1/frac) so totals can still be computed.

Example:
  python extract_cells.py snap_008.hdf5 --centre 10 10 10 --rmax 2 --out snap008_L45_extract.npz
"""
import argparse
import h5py
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("snap")
p.add_argument("--centre", nargs=3, type=float, default=[10, 10, 10])
p.add_argument("--rmax", type=float, default=2.0, help="code units (kpc)")
p.add_argument("--Tkeep", type=float, default=1e5)
p.add_argument("--dkeep", type=float, default=1e-5)
p.add_argument("--frac", type=float, default=0.02)
p.add_argument("--hotfrac", type=float, default=1.0, help="fraction of hot dusty cells to keep (lower it if the file is too big)")
p.add_argument("--seed", type=int, default=1)
p.add_argument("--out", default="extract.npz")
a = p.parse_args()

kB, mp, X = 1.380649e-16, 1.6726e-24, 0.76

with h5py.File(a.snap, "r") as f:
    g, h = f["PartType0"], f["Header"].attrs
    units = {k: float(h[k]) for k in ["UnitLength_in_cm", "UnitMass_in_g", "UnitVelocity_in_cm_per_s"]}
    time = float(h["Time"])
    pos = g["Coordinates"][:].astype(np.float64) - np.array(a.centre)
    r = np.sqrt((pos ** 2).sum(1))
    inside = r < a.rmax
    u = g["InternalEnergy"][:][inside].astype(np.float64) * units["UnitVelocity_in_cm_per_s"] ** 2
    xe = g["ElectronAbundance"][:][inside].astype(np.float64) if "ElectronAbundance" in g else np.full(u.size, 1.2)
    mu = 4.0 / (1 + 3 * X + 4 * X * xe)
    T = (2.0 / 3.0) * u * mu * mp / kB
    dust_names = sorted(n for n in g.keys() if n.startswith("DustGasRatio"))
    dmax = np.zeros(u.size)
    for n in dust_names:
        dmax = np.maximum(dmax, g[n][:][inside])
    rng = np.random.default_rng(a.seed)
    hot = (T > a.Tkeep) & (dmax > a.dkeep)
    keep_all = hot & (rng.random(u.size) < a.hotfrac)
    keep_rand = ~hot & (rng.random(u.size) < a.frac)
    sel = keep_all | keep_rand
    weight = np.where(keep_all[sel], 1.0 / a.hotfrac, 1.0 / a.frac).astype(np.float32)

    ids = np.flatnonzero(inside)[sel]
    out = {"weight": weight, "T": T[sel].astype(np.float32), "ElectronAbundance": xe[sel].astype(np.float32),
           "Coordinates": pos[ids].astype(np.float32), "time": time, "centre": np.array(a.centre)}
    for n in ["Velocities", "Masses", "Density", "InternalEnergy", "GFM_Metallicity", "Metallicity"]:
        if n in g:
            out[n] = g[n][:][ids].astype(np.float32)
    for n in dust_names:
        out[n] = g[n][:][ids].astype(np.float32)
    for k, v in units.items():
        out[k] = v
    np.savez_compressed(a.out, **out)

print(f"{inside.sum()} cells inside {a.rmax}; kept {keep_all.sum()} hot dusty + {keep_rand.sum()} random "
      f"({sel.sum()} total); dust fields: {len(dust_names)}; wrote {a.out}")
