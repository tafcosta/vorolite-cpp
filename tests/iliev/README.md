# Iliev et al. (2006) comparison tests 1-3

Tests 1-3 of the Cosmological Radiative Transfer Codes Comparison Project (Iliev et al. 2006, MNRAS 371, 1057), in pure hydrogen (`hydrogenMassFraction = 1`) with an infinite speed of light (`lightTravel = false`), as in the paper. Run from the repository root:

```sh
pip install numpy scipy h5py matplotlib
for t in 1 3; do mkdir -p tests/iliev/data$t tests/iliev/out$t; python tests/iliev/make_iliev.py tests/iliev/data$t $t 64; done
mkdir -p tests/iliev/data2 tests/iliev/out2 && cp tests/iliev/data1/tess.dat tests/iliev/data2/   # test 2 uses the test 1 mesh at 100 K
python -c "import h5py,shutil; shutil.copy('tests/iliev/data1/snap.hdf5','tests/iliev/data2/snap.hdf5'); f=h5py.File('tests/iliev/data2/snap.hdf5','r+'); f['PartType0/InternalEnergy'][...]=1.380649e-16*100/(2/3*1.6726e-24)/1e10"
make
for t in 1 2 3; do ./vorolite tests/iliev/test$t.param > tests/iliev/out$t/log.txt; done
python tests/iliev/check_iliev.py 1 tests/iliev/out1 tests/iliev/data1/snap.hdf5 --plot tests/iliev/test1.png
python tests/iliev/check_iliev.py 2 tests/iliev/out2 tests/iliev/data2/snap.hdf5 --plot tests/iliev/test2.png
python tests/iliev/check_iliev.py 3 tests/iliev/out3 tests/iliev/data3/snap.hdf5 --plot tests/iliev/test3.png
```

The last argument of `make_iliev.py` is the number of cells per 6.6 kpc (128 in the paper; 64 takes about 20 minutes per test on two cores).

- **Test 1** (Strömgren sphere, 1e4 K, monochromatic). At 500 Myr the ionised volume is within 0.2% of the equilibrium solution with exact attenuation (5.60 kpc), and the neutral fraction inside the sphere follows the equilibrium profile to 0.03 dex. The classic formula R_S (1 - e^{-t/t_rec})^{1/3} ignores the neutral gas inside the sphere and lies about 4% lower at late times.
- **Test 2** (Strömgren sphere with photoheating, 1e5 K blackbody, 100 K initially): front position and temperature profiles; there is no analytic solution, so compare with the codes in the paper.
- **Test 3** (I-front trapping in a dense clump). The plane-parallel flux is emulated with a point source 1 Mpc away (flux dilution across the box about 1%), joined to the box by a sparse chain of near-empty cells. `Nside = 2048` keeps the HEALPix pixels (0.5 kpc at the box) small compared with the box; pixels on the box edges are partly empty and brighten a thin rim, which does not affect the clump. The front enters the clump at 4.2 kpc, slows as recombinations balance the flux, and stands at about 5.3 kpc at 15 Myr; the shadow stays neutral, narrows as the edges of the clump are ionised, and is preheated by hard photons.
