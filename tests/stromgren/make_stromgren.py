"""Build a small Arepo-like snapshot + Voronoi face file for a Stromgren-sphere test.

Uniform hydrogen gas (n_H = 1e-3 cm^-3, T = 1e4 K via SFR>0), source at the box centre.
Usage: python make_stromgren.py OUTDIR [N_per_side]
"""
import struct, sys
import numpy as np
import h5py
from scipy.spatial import Voronoi

out = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 22

kpc, msun, mp = 3.0857e21, 1.989e33, 1.673e-24
unitLength, unitMass, unitVelocity = kpc, 1e10 * msun, 1e5
box = 20.0                       # kpc
nH = 1e-3                        # cm^-3
X = 0.76
rho_cgs = nH * mp / X
rho = rho_cgs / (unitMass / unitLength**3)

rng = np.random.default_rng(42)
dx = box / n
g = (np.arange(n) + 0.5) * dx
pos = np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
pos += rng.uniform(-0.25, 0.25, pos.shape) * dx
N = len(pos)
ids = np.arange(1, N + 1, dtype=np.int32)

vor = Voronoi(pos)
from scipy.spatial import ConvexHull
vol = np.full(N, dx**3)          # true Voronoi volume for closed cells, dx^3 at the edge
for i, r in enumerate(vor.point_region):
    reg = vor.regions[r]
    if reg and -1 not in reg:
        vol[i] = ConvexHull(vor.vertices[reg]).volume
mass = rho * vol

with h5py.File(f"{out}/snap.hdf5", "w") as f:
    h = f.create_group("Header")
    for k, v in dict(BoxSize=box, UnitLength_in_cm=unitLength, UnitMass_in_g=unitMass,
                     UnitVelocity_in_cm_per_s=unitVelocity, HubbleParam=1.0, Time=1.0).items():
        h.attrs[k] = v
    p = f.create_group("PartType0")
    p["Coordinates"] = pos.astype(np.float32)
    p["Velocities"] = np.zeros((N, 3), np.float32)
    p["Density"] = np.full(N, rho)
    p["Masses"] = mass
    p["InternalEnergy"] = np.full(N, 1.0)
    p["StarFormationRate"] = np.full(N, 1.0)   # forces T = 1e4 K in the code
    p["ParticleIDs"] = ids

with open(f"{out}/tess.dat", "wb") as f:
    f.write(struct.pack("i", 0))
    for (a, b), verts in zip(vor.ridge_points, vor.ridge_vertices):
        f.write(struct.pack("iii", ids[a], ids[b], len(verts)))
        f.write(struct.pack(f"{len(verts)}i", *[max(v, 0) for v in verts]))

alphaB = 2.59e-13
Ndot = 5e48
Rs = (3 * Ndot / (4 * np.pi * alphaB * nH**2)) ** (1 / 3) / kpc
trec = 1 / (alphaB * nH) / 3.156e13
print(f"N={N} cells, dx={dx:.3f} kpc, Rs={Rs:.3f} kpc, t_rec={trec:.1f} Myr")
