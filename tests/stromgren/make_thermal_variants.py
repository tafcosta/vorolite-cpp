"""From the Stromgren snapshot, write the snapshots used by the thermal tests:
  snap_T100.hdf5: no star formation, 100 K neutral gas (photoheating test)
  snap_hot.hdf5:  no star formation, 10x denser (n_H = 0.01), 1e6 K (cooling test)
Usage: python make_thermal_variants.py DATADIR"""
import shutil, sys
import h5py

d = sys.argv[1]
k, mp, X, gamma = 1.380649e-16, 1.673e-24, 0.76, 5 / 3
mu_neutral = 4 / (1 + 3 * X)
u_of = lambda T: k * T / ((gamma - 1) * mu_neutral * mp) / 1e10   # (km/s)^2

for name, T, densityFactor in [("snap_T100.hdf5", 100.0, 1.0), ("snap_hot.hdf5", 1e6, 10.0)]:
    shutil.copy(f"{d}/snap.hdf5", f"{d}/{name}")
    with h5py.File(f"{d}/{name}", "r+") as f:
        p = f["PartType0"]
        p["StarFormationRate"][...] = 0.0
        p["InternalEnergy"][...] = u_of(T)
        p["Density"][...] *= densityFactor
        p["Masses"][...] *= densityFactor
    print("wrote", name)
