# Strömgren-sphere and light-front tests

A small synthetic Arepo-like snapshot (uniform hydrogen, jittered 22^3 lattice, real Voronoi faces) with checks against analytic solutions. Run from the repository root:

```sh
pip install numpy scipy h5py
mkdir -p tests/stromgren/data tests/stromgren/out_stromgren tests/stromgren/out_front tests/stromgren/out_helium
python tests/stromgren/make_stromgren.py tests/stromgren/data
make
./vorolite tests/stromgren/stromgren.param > tests/stromgren/out_stromgren/log.txt
./vorolite tests/stromgren/front.param     > tests/stromgren/out_front/log.txt
python tests/stromgren/check.py stromgren tests/stromgren/out_stromgren tests/stromgren/data/snap.hdf5
python tests/stromgren/check.py front     tests/stromgren/out_front
./vorolite tests/stromgren/helium.param    > tests/stromgren/out_helium/log.txt
python tests/stromgren/check.py balance   tests/stromgren/out_helium
make test    # exact helium step vs fine RK4 integration

# Thermal evolution
python tests/stromgren/make_thermal_variants.py tests/stromgren/data
mkdir -p tests/stromgren/out_heating tests/stromgren/out_cooling
./vorolite tests/stromgren/cooling.param > tests/stromgren/out_cooling/log.txt
python tests/stromgren/cooling_ref.py tests/stromgren/out_cooling
./vorolite tests/stromgren/heating.param > tests/stromgren/out_heating/log.txt
```

Expected: the ionised-volume radius stays within ~4% of the analytic Strömgren solution (~3% with `make_stromgren.py ... 60`, i.e. 0.33 kpc cells), and the light-limited front stays within about half a cell (~0.4 kpc) of c t. In the helium run (power-law spectrum, three groups) photons are conserved to round-off and, in equilibrium, photoionisations of HI, HeI and HeII match the corresponding recombinations to within ~1%. In the cooling test the temperature follows an independent high-accuracy integration of the same equations to ~1e-3 down to 2e5 K; the final collapse through the cooling peak at ~240 Myr is captured to within a time step (the error shrinks in proportion to dtime). In the heating test the ionised region reaches ~1-2e4 K (hottest near the source, where HeII is ionised) and gas the radiation never reaches stays at 100 K. Each run takes a few seconds.
