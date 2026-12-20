"""Compare VoroLite++ with the Iliev et al. (2006) tests 1-3.

  python check_iliev.py 1|2 OUTDIR SNAP [--plot FILE]   # tests 1 and 2: I-front radius vs time, radial profiles
  python check_iliev.py 3 OUTDIR SNAP [--plot FILE]      # test 3: I-front along the clump axis, shadow
Test 1 is checked against the analytic solution: R_I = R_S (1 - exp(-t/t_rec))^(1/3), and, at 500 Myr, the
equilibrium neutral-fraction profile of a Stromgren sphere with exact attenuation (integrated here in 1D).
"""
import sys, argparse, os
import numpy as np
import h5py
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "analysis"))
from read_vorolite import read_output, list_outputs

kpc, yr, Myr = 3.0857e21, 3.156e7, 3.156e13
tunit = kpc / 1e5
p = argparse.ArgumentParser()
p.add_argument("test", type=int); p.add_argument("outdir"); p.add_argument("snap")
p.add_argument("--plot", default=None)
a = p.parse_args()

with h5py.File(a.snap) as f:
    pos_all = f["PartType0/Coordinates"][:]
    vol_all = f["PartType0/Masses"][:] / f["PartType0/Density"][:]

files = list_outputs(a.outdir)[1:]
data = []
for fn in files:
    d = read_output(fn, coords=False, fields=["xHI", "T"])
    i = d["index"].to_numpy()
    data.append((d["time"].iloc[0] * tunit / Myr, i, d["xHI"].to_numpy(), d["T"].to_numpy()))

alphaB, nH, Ndot, sigma = 2.59e-13, 1e-3, 5e48, 6.3e-18
Rs = (3 * Ndot / (4 * np.pi * alphaB * nH ** 2)) ** (1 / 3) / kpc
trec = 1 / (alphaB * nH) / Myr

def profile(i, y, rbins, w=None):
    pos = pos_all[i]
    if a.test in (1, 2):
        box = np.all((pos > 0) & (pos < 6.6), axis=1)
        r = np.linalg.norm(pos, axis=1)
    else:
        box = np.ones(len(i), bool)
        r = pos[:, 0]
    w = vol_all[i] if w is None else w
    h, _ = np.histogram(r[box], rbins, weights=(w * y)[box])
    v, _ = np.histogram(r[box], rbins, weights=w[box])
    return h / np.maximum(v, 1e-300)

def stromgren_equilibrium(r):
    """Neutral fraction of a static Stromgren sphere, monochromatic, case B, on-the-spot (1D shooting)."""
    rc = r * kpc; x = np.zeros_like(rc); tau = 0.0; dr = np.diff(rc, prepend=0.0)
    for k, rr in enumerate(rc):
        G = Ndot * np.exp(-tau) * sigma / (4 * np.pi * max(rr, 1e-3 * kpc) ** 2)   # photoionisation rate
        b = alphaB * nH
        xn = ((2 * b + G) - np.sqrt((2 * b + G) ** 2 - 4 * b * b)) / (2 * b)       # x_HI from G x = b (1-x)^2
        x[k] = xn; tau += sigma * nH * xn * dr[k]
    return x

if a.test in (1, 2):
    rb = np.linspace(0, 6.6, 67); rc = 0.5 * (rb[1:] + rb[:-1])
    print(f"R_S = {Rs:.3f} kpc, t_rec = {trec:.1f} Myr")
    print(f"{'t [Myr]':>8} {'R_I (x_HI=0.5)':>15} {'R_I (volume)':>13} {'analytic':>9} {'ratio':>6}")
    for t, i, xHI, T in data:
        prof = profile(i, xHI, rb)
        Rhalf = np.interp(0.5, prof, rc) if (prof < 0.5).any() else 0.0
        # volume of ionised gas in the octant -> radius of the equivalent full sphere
        pos = pos_all[i]; box = np.all((pos > 0) & (pos < 6.6), axis=1)
        Rvol = (3 * 8 * np.sum(((1 - xHI) * vol_all[i])[box]) / (4 * np.pi)) ** (1 / 3)
        Ran = Rs * (1 - np.exp(-t / trec)) ** (1 / 3)
        if min(abs(t - v) for v in (10, 20, 30, 50, 100, 200, 300, 400, 500)) < 1.5:
            print(f"{t:8.1f} {Rhalf:15.3f} {Rvol:13.3f} {Ran:9.3f} {Rvol / Ran if a.test == 1 else float('nan'):6.3f}")
    if a.test == 1:
        t, i, xHI, T = data[-1]
        prof = profile(i, xHI, rb)
        ex = stromgren_equilibrium(rc)
        sel = rc < 0.9 * Rs
        print(f"500 Myr neutral fraction inside 0.9 R_S: median |log10(x_sim/x_eq)| = "
              f"{np.median(np.abs(np.log10(prof[sel] / ex[sel]))):.3f} dex (equilibrium is ~1% from the 500 Myr state)")
    else:
        for t, i, xHI, T in data:
            if min(abs(t - v) for v in (10, 30, 100, 500)) < 1.5:
                Tp = profile(i, T, rb)
                print(f"t = {t:.0f} Myr: T at r = 1, 3, 5, 6 kpc: " + ", ".join(f"{np.interp(r, rc, Tp):.3g}" for r in (1, 3, 5, 6)))
    if a.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2 if a.test == 1 else 3, figsize=(11 if a.test == 1 else 15, 4))
        for t, i, xHI, T in data:
            if min(abs(t - v) for v in (10, 30, 100, 200, 500)) < 1.5:
                prof = profile(i, xHI, rb)
                ax[0].semilogy(rc / Rs if a.test == 1 else rc, prof, label=f"{t:.0f} Myr")
                ax[0].semilogy(rc / Rs if a.test == 1 else rc, 1 - prof, ls=":", color=ax[0].lines[-1].get_color())
                if a.test == 2:
                    ax[2].semilogy(rc, profile(i, T, rb), color=ax[0].lines[-1].get_color())
        if a.test == 1:
            ax[0].semilogy(rc / Rs, stromgren_equilibrium(rc), "k--", lw=1, label="equilibrium")
        ax[0].set_xlabel("r / R_S" if a.test == 1 else "r [kpc]"); ax[0].set_ylabel("x_HI (solid), x_HII (dotted)")
        ax[0].set_ylim(1e-5, 1.5); ax[0].legend(fontsize=8)
        ts = np.array([d[0] for d in data])
        Rv = [(3 * 8 * np.sum(((1 - d[2]) * vol_all[d[1]])[np.all((pos_all[d[1]] > 0) & (pos_all[d[1]] < 6.6), axis=1)]) / (4 * np.pi)) ** (1 / 3) for d in data]
        ax[1].plot(ts, Rv, "o", ms=3, label="VoroLite++")
        if a.test == 1:
            tt = np.linspace(0, 500, 300); ax[1].plot(tt, Rs * (1 - np.exp(-tt / trec)) ** (1 / 3), "k-", lw=1, label="analytic")
        ax[1].set_xlabel("t [Myr]"); ax[1].set_ylabel("R_I [kpc]"); ax[1].legend(fontsize=8)
        if a.test == 2:
            ax[2].set_xlabel("r [kpc]"); ax[2].set_ylabel("T [K]")
        fig.tight_layout(); fig.savefig(a.plot, dpi=110); print("wrote", a.plot)
else:
    rb = np.linspace(0, 6.6, 67); rc = 0.5 * (rb[1:] + rb[:-1])
    print(f"{'t [Myr]':>8} {'front on axis [kpc]':>20} {'shadow x_HI (x>6, behind clump)':>32}")
    for t, i, xHI, T in data:
        pos = pos_all[i]
        axis = (np.abs(pos[:, 1] - 3.3) < 0.15) & (np.abs(pos[:, 2] - 3.3) < 0.15) & (pos[:, 0] > 0) & (pos[:, 0] < 6.6)
        x = pos[axis, 0]; o = np.argsort(x); xa, ya = x[o], xHI[axis][o]
        front = xa[np.argmax(ya > 0.5)] if (ya > 0.5).any() else np.nan
        shadow = np.mean(ya[xa > 6.0]) if (xa > 6.0).any() else np.nan
        print(f"{t:8.2f} {front:20.3f} {shadow:32.3f}")
    if a.plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
        for k, (t, i, xHI, T) in enumerate([data[j] for j in (0, len(data) // 3, -1)]):
            pos = pos_all[i]; sl = (np.abs(pos[:, 2] - 3.3) < 0.08) & (pos[:, 0] > 0)
            s = ax[k].scatter(pos[sl, 0], pos[sl, 1], c=np.log10(np.maximum(xHI[sl], 1e-5)), s=6, vmin=-4, vmax=0, cmap="viridis")
            ax[k].set_title(f"log x_HI, z = 3.3 kpc, t = {t:.1f} Myr"); ax[k].set_xlim(0, 6.6); ax[k].set_ylim(0, 6.6)
            ax[k].add_patch(plt.Circle((5, 3.3), 0.8, fill=False, color="w", lw=0.8))
        fig.colorbar(s, ax=ax[-1]); fig.tight_layout(); fig.savefig(a.plot, dpi=110); print("wrote", a.plot)
