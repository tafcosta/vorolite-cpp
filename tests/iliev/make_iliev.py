"""Initial conditions for the Iliev et al. (2006) radiative transfer comparison tests 1-3.

  python make_iliev.py OUTDIR 1|2|3 [N]

Tests 1 and 2: uniform hydrogen, n_H = 1e-3 cm^-3, a point source of 5e48 photons/s at the corner of a 6.6 kpc box
(test 1: T = 1e4 K fixed; test 2: T = 100 K initially, 1e5 K blackbody, thermal evolution). The mesh extends
`pad` beyond the box on every side so that the source sits inside the mesh; only the box octant is analysed.
Test 3: a dense clump (r = 0.8 kpc, n_H = 0.04, 40 K) at (5, 3.3, 3.3) kpc in gas with n_H = 2e-4 and 8000 K,
lit by a plane-parallel flux of 1e6 photons/s/cm^2 from the x = 0 face. VoroLite has point sources only, so the
source sits far away (d = 1 Mpc, flux dilution across the box ~1%); the gap is filled with a sparse chain of
near-empty cells, and lightTravel = false makes the distance irrelevant for timing. Use Nside >= 2048 so that
HEALPix pixels (0.5 kpc at the box) are much smaller than the box.
N: cells per 6.6 kpc (Iliev et al. used 128; default 64).
"""
import struct, sys
import numpy as np
import h5py
from scipy.spatial import Voronoi, ConvexHull

out, test = sys.argv[1], int(sys.argv[2])
n = int(sys.argv[3]) if len(sys.argv) > 3 else 64

kpc, msun, mp, kB = 3.0857e21, 1.989e33, 1.6726e-24, 1.380649e-16
uL, uM, uV = kpc, 1e10 * msun, 1e5
L = 6.6
dx = L / n
rng = np.random.default_rng(7)

def lattice(lo, hi, d):
    g = np.arange(lo + 0.5 * d, hi, d)
    p = np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
    return p + rng.uniform(-0.2, 0.2, p.shape) * d

if test in (1, 2):
    pad = 8 * dx
    pos = lattice(-pad, L + pad, dx)
    nH = np.full(len(pos), 1e-3)
    T = np.full(len(pos), 1e4 if test == 1 else 100.0)
else:
    pos = lattice(0.0, L, dx)
    r = np.linalg.norm(pos - np.array([5.0, 3.3, 3.3]), axis=1)
    clump = r < 0.8
    nH = np.where(clump, 0.04, 2e-4)
    T = np.where(clump, 40.0, 8000.0)
    # sparse chain of near-empty cells from the source (x = -d) to the box, widening as it goes
    d = 1000.0
    xs = -np.geomspace(dx, d + dx, 160)[::-1] + 0.0
    chain = []
    for x in xs:
        w = max(dx, (x + d) / d * L * 0.75)          # chain rays stay outside the cone that holds the box
        for oy in (-1, 0, 1):
            for oz in (-1, 0, 1):
                if oy or oz:   # none on the axis: their rays would point into the box and take a share of its light
                    chain.append([x, L / 2 + oy * w, L / 2 + oz * w])
    chain = np.array(chain)
    nH = np.concatenate([nH, np.full(len(chain), 1e-12)])
    T = np.concatenate([T, np.full(len(chain), 8000.0)])
    pos = np.concatenate([pos, chain])

N = len(pos)
ids = np.arange(1, N + 1, dtype=np.int32)
print(f"test {test}: {N} cells, dx = {dx:.4f} kpc; building Voronoi mesh ...", flush=True)
vor = Voronoi(pos)
vol = np.full(N, dx ** 3)
for i, rg in enumerate(vor.point_region):
    reg = vor.regions[rg]
    if reg and -1 not in reg:
        try:
            vol[i] = ConvexHull(vor.vertices[reg]).volume
        except Exception:
            pass

rho = nH * mp / 1.0 / (uM / uL ** 3)      # pure hydrogen (X = 1)
mu = 1.0                                  # neutral pure hydrogen
u = kB * T / ((2.0 / 3.0) * mu * mp) / uV ** 2

with h5py.File(f"{out}/snap.hdf5", "w") as f:
    h = f.create_group("Header")
    for k, v in dict(BoxSize=L, UnitLength_in_cm=uL, UnitMass_in_g=uM, UnitVelocity_in_cm_per_s=uV,
                     HubbleParam=1.0, Time=1.0).items():
        h.attrs[k] = v
    p = f.create_group("PartType0")
    p["Coordinates"] = pos.astype(np.float64)
    p["Velocities"] = np.zeros((N, 3), np.float32)
    p["Density"] = rho
    p["Masses"] = rho * vol
    p["InternalEnergy"] = u
    p["StarFormationRate"] = np.zeros(N)
    p["ParticleIDs"] = ids

with open(f"{out}/tess.dat", "wb") as f:
    f.write(struct.pack("i", 0))
    for (a, b), verts in zip(vor.ridge_points, vor.ridge_vertices):
        f.write(struct.pack("iii", ids[a], ids[b], len(verts)))
        f.write(struct.pack(f"{len(verts)}i", *[max(v, 0) for v in verts]))
print("wrote", out)
