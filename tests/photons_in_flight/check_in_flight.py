"""Tests of the photonsInFlight option. Run from the repository root:

  python tests/photons_in_flight/check_in_flight.py WORKDIR [--exe ./vorolite]

1. front:  steady source in uniform hydrogen, front speed a sizeable fraction of c. Photons still under way have not
           ionised anything yet, so the front obeys N (t - r/c) = 4/3 pi r^3 n_H (recombinations are negligible here).
2. pulse:  a source that goes on, off and on again in almost transparent gas: light at r left at t - r/c.
3. steady: a run in equilibrium gives the same ionisation with and without the option.
4. Every photon emitted is absorbed, gone or in flight (all runs), whatever the number of threads.
"""
import os, re, subprocess, sys
import numpy as np, h5py
w = os.path.abspath(sys.argv[1]); exe = sys.argv[sys.argv.index("--exe") + 1] if "--exe" in sys.argv else "./vorolite"
os.makedirs(w, exist_ok=True)
if not os.path.exists(w + "/tess.dat"):
    subprocess.run([sys.executable, "tests/stromgren/make_stromgren.py", w, "30"], check=True)
kpc, c, yr = 3.0857e21, 2.99792458e10, 3.156e7
code = kpc / 1e5                        # s per code time unit
with h5py.File(w + "/snap.hdf5") as f: vol = f["PartType0/Masses"][:] / f["PartType0/Density"][:]
fails = 0
def check(ok, text):
    global fails; fails += not ok; print(("  ok    " if ok else "  FAIL  ") + text)
def run(name, flight, threads=None, **par):
    d = f"{w}/{name}_{'flight' if flight else 'default'}{threads or ''}/"; os.makedirs(d, exist_ok=True)
    p = dict(cosmo="false", sourceLocation="10, 10, 10", maxRadius=7.5, Nside=4, meshFile=w + "/tess.dat", snapFile=w + "/snap.hdf5", outputDirectory=d, **par)
    if flight: p["photonsInFlight"] = "true"
    open(d + "run.param", "w").write("".join(f"{k} = {v}\n" for k, v in p.items()))
    env = dict(os.environ, **({"OMP_NUM_THREADS": str(threads)} if threads else {}))
    log = subprocess.run([exe, d + "run.param"], capture_output=True, text=True, check=True, env=env).stdout
    src = np.array([float(x) for x in re.search(r"centre of its host cell: (\S+) (\S+) (\S+)", log).groups()])
    out = [np.loadtxt(f"{d}HIIfraction_{i:03d}.txt") for i in range(1, int(par["nOutputs"]) + 1)]
    err = [float(x) for x in re.findall(r"balance error (\S+)", log)]
    if flight: check(len(err) > 0 and max(map(abs, err)) < 1e-5, f"photon balance: largest error {max(map(abs, err)):.1e}")
    return out, src

print("1. front: N (t - r/c) = 4/3 pi r^3 n_H")
N, nH = 3e52, 1e-3
par = dict(HIionisationCrossSection=6.3e-18, lumTotal=N, timeMax=5e-5, dtime=1e-7, nOutputs=5)
rows = {}
for flight in (False, True):
    out, src = run("front", flight, **par)
    rows[flight] = [(3 / (4 * np.pi) * np.sum(a[:, 4] * vol[a[:, 0].astype(int)]))**(1 / 3) for a in out]
print("     t [kyr]   exact   default   in flight  [kpc]")
worst = worst0 = 0; dx = 20 / 30
for i, a in enumerate(out):
    t = a[0, 8] * code; r = np.linspace(0, 12, 200001) * kpc
    ex = r[np.argmin(np.abs(N * (t - r / c) - 4 / 3 * np.pi * r**3 * nH))] / kpc
    print(f"     {t/yr/1e3:7.1f} {ex:7.3f} {rows[False][i]:9.3f} {rows[True][i]:11.3f}")
    worst = max(worst, abs(rows[True][i] - ex) / dx); worst0 = max(worst0, abs(rows[False][i] - ex) / dx)
# The front is smeared over the cell it is in, so the error is set by the cell size, not by dtime: at 9.8 kyr it is
# 9%, 5.6% and 2.5% of r for cells of 1, 0.67 and 0.33 kpc.
check(worst < 0.25, f"in flight: front within {worst:.2f} cells of the exact radius (default: {worst0:.2f})")

print("2. pulse: on 0-6 kyr, off 6-12, on from 12; seen at 18 kyr")
u = lambda t: t * 1e3 * yr / code
open(w + "/lc.txt", "w").write("".join(f"{u(t):.9e} {L}\n" for t, L in [(0, 1e57), (6, 1e57), (6.001, 0), (12, 0), (12.001, 1e57), (1e3, 1e57)]))
par = dict(frequencyGroups="13.598, 24.587, 54.418, 1000", lightcurveFile=w + "/lc.txt", timeMax=u(18), dtime=u(0.1), nOutputs=1)
res = {}
for flight in (False, True):
    out, src = run("pulse", flight, **par); a = out[0]; r = np.linalg.norm(a[:, 1:4] - src, axis=1)
    res[flight] = [np.median((a[:, 7] * r**2)[(r > x) & (r < y)]) for x, y in ((0.7, 1.4), (2.5, 3.1), (4.2, 5.0))]
    print(f"     {'in flight' if flight else 'default  '}  shells emitted on/off/on: " + "  ".join(f"{v:.2e}" for v in res[flight]))
check(res[True][1] == 0 and min(res[True][0], res[True][2]) > 1e55, "the shell emitted while the source was off is dark")

print("3. steady source, equilibrium with helium")
par = dict(frequencyGroups="13.598, 24.587, 54.418, 1000", lumTotal=5e48, timeMax=1.5, dtime=0.0025, nOutputs=1)
(a, _), (b, _) = run("steady", False, **par), run("steady", True, **par)
d = np.abs(a[0][:, 4:7] - b[0][:, 4:7]).max()
check(d < 1e-3, f"largest difference in HII, HeII, HeIII fractions: {d:.1e}")

print("4. threads")
par = dict(frequencyGroups="13.598, 24.587, 54.418, 1000", lightcurveFile=w + "/lc.txt", timeMax=u(18), dtime=u(0.1), nOutputs=1)
(a, _), (b, _) = run("pulse", True, 1, **par), run("pulse", True, 2, **par)
d = np.abs(a[0][:, 4:7] - b[0][:, 4:7]).max(); check(d < 1e-10, f"1 against 2 threads: largest difference {d:.1e}")
print("ALL PASSED" if not fails else f"{fails} FAILED"); sys.exit(bool(fails))
