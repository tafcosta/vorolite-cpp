# VoroLite++

Vorolite++ solves for multi-frequency radiative transfer from a point source, such as an AGN, on the Voronoi mesh of an Arepo snapshot. It follows the time-dependent ionisation of hydrogen and helium, with optional heating, cooling and dust absorption.

To use Vorolite++ to calculate column densities along rays only, without radiative transfer, use the branch `column-density-tracer`.

## Build

Compilation requires a C++20 compiler, HDF5 (with C++ bindings) and chealpix.

```
git clone https://github.com/tafcosta/vorolite-cpp.git
cd vorolite-cpp
make
```

If the libraries are not found, set `HDF5_INC`, `HDF5_LIB`, `HEALPIX_INC` and `HEALPIX_LIB` in the makefile.

## Run

```
OMP_NUM_THREADS=16 ./vorolite rayParam.txt
```

A minimal parameter file, in the code units of the snapshot:

```
sourceLocation = 10.0, 10.0, 10.0
maxRadius = 2.0
# ionising photons per second
lumTotal = 5e54
frequencyGroups = 13.598, 24.587, 54.418, 1000
timeMax = 1e-4
dtime = 2e-7
nOutputs = 10
meshFile = mesh_010.dat
snapFile = snap_010.hdf5
outputDirectory = output/
```

`outputDirectory` must exist. Keep `dtime` below the time a front takes to cross a cell.

## Options

| Parameter | Effect |
|---|---|
| `spectrum` | `powerlaw`, `blackbody`, `agn` or `file` |
| `lightcurveFile` | time and photon rate, for a variable source |
| `photonsInFlight` | follow photons at the speed of light |
| `coneHalfAngle`, `coneAxis` | shine only into two opposite cones |
| `thermalEvolution` | photoheating and cooling (no metal lines) |
| `dustField` | snapshot field with the dust-to-gas ratio |
| `Nside` | HEALPix resolution of the ray weights |
| `outputFormat` | `text` or `hdf5` |
| `cosmo` | comoving snapshot |

All parameters and their defaults are in `VoroLite.cpp` (`RunParameters`), `Spectrum.h` and `Mesh.h`.

## Output

`HIIfraction_NNN` holds, for each cell: index, position, HII, HeII and HeIII fractions, incoming photon rate, time and temperature. `analysis/read_vorolite.py` reads it.

## Tests

`make test`, and see `tests/` for comparisons with analytic solutions and Iliev et al. (2006).
