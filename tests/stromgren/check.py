"""Check VoroLite++ output against analytic solutions.

  python check.py stromgren OUTDIR SNAPFILE   # ionised-volume radius vs R_s (1 - e^{-t/t_rec})^{1/3}
  python check.py front     OUTDIR            # light-limited I-front vs c t
  python check.py balance   OUTDIR            # photoionisations vs recombinations per species (equilibrium)

Assumes the set-up from make_stromgren.py (n_H = 1e-3 cm^-3, T = 1e4 K, kpc / 1e10 Msun / km/s units).
The source position is taken as the centre of the source's host cell, read from OUTDIR/log.txt."""
import sys, glob, re
import numpy as np

kpc, c, yr = 3.0857e21, 2.99792458e10, 3.156e7
tunit = kpc / 1e5

def source_pos(d):
    m = re.search(r"centre of its host cell: ([-\d.e+]+) ([-\d.e+]+) ([-\d.e+]+)", open(f"{d}/log.txt").read())
    return np.array([float(v) for v in m.groups()])

def outputs(d):
    return sorted(glob.glob(f"{d}/HIIfraction_*.txt"))[1:]

mode, d = sys.argv[1], sys.argv[2]

if mode == "balance":
    log = open(f"{d}/log.txt").read()
    num = r"([-\d.e+]+)"
    p = re.findall(rf"source {num}, absorbed HI {num}, HeI {num}, HeII {num}, escaped at maxRadius {num}", log)[-1]
    r = re.findall(rf"recombinations/s: HII {num}, HeII {num}, HeIII {num}", log)[-1]
    src_, aHI, aHeI, aHeII, esc = map(float, p)
    rHII, rHeII, rHeIII = map(float, r)
    print(f"photon conservation: (absorbed + escaped) / source = {(aHI + aHeI + aHeII + esc) / src_:.6f}")
    for name, a, rec in [("HI   (vs HII recombinations)  ", aHI, rHII), ("HeI  (vs HeII recombinations) ", aHeI, rHeII),
                         ("HeII (vs HeIII recombinations)", aHeII, rHeIII)]:
        print(f"photoionisations of {name}: ratio = {a / rec:.4f}")
    sys.exit(0)

src = source_pos(d)

if mode == "stromgren":
    import h5py
    f = h5py.File(sys.argv[3])
    vol = f["PartType0/Masses"][:] / f["PartType0/Density"][:]
    alphaB, nH, Ndot = 2.59e-13, 1e-3, 5e48
    Rs = (3 * Ndot / (4 * np.pi * alphaB * nH**2)) ** (1 / 3) / kpc
    trec = 1 / (alphaB * nH)
    print(f"{'t [Myr]':>8} {'R_ion':>7} {'R_analytic':>10} {'ratio':>6}")
    for fn in outputs(d):
        a = np.loadtxt(fn); t = a[0, 8] * tunit   # column 8 = time (code units)
        Rion = (3 / (4 * np.pi) * np.sum(a[:, 4] * vol[a[:, 0].astype(int)])) ** (1 / 3)
        Ran = Rs * (1 - np.exp(-t / trec)) ** (1 / 3)
        print(f"{t/yr/1e6:8.1f} {Rion:7.3f} {Ran:10.3f} {Rion/Ran:6.3f}")
elif mode == "front":
    print(f"{'t [yr]':>8} {'c t [kpc]':>9} {'r_max(x>0.5)':>12} {'ratio':>6}")
    for fn in outputs(d):
        a = np.loadtxt(fn); t = a[0, 8] * tunit   # column 8 = time (code units)
        r = np.linalg.norm(a[:, 1:4] - src, axis=1)
        rmax = r[a[:, 4] > 0.5].max() if (a[:, 4] > 0.5).any() else 0.0
        print(f"{t/yr:8.0f} {c*t/kpc:9.2f} {rmax:12.2f} {rmax/(c*t/kpc):6.2f}")
