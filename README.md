# VoroLite++

VoroLite++ is a C++ tool for radiative transfer on a Voronoi grid. It traces rays from a point source, such as an AGN, through the cells of an Arepo snapshot and follows the time-dependent ionisation of hydrogen and helium. The gas temperature can either be kept fixed or evolved with photoheating and cooling. The tool works with Arepo snapshot files and requires a parameter file to configure the run.

This branch contains the radiative transfer code. The original ray tracing tool for column densities is on the `main` branch.

## Requirements

- A C++20 compiler.
- HDF5 library with C++ bindings (for reading snapshot data).
- chealpix (HEALPix C library, for weighting the rays by solid angle).
- OpenMP (optional, used by default).
- Python 3 with numpy, scipy and h5py (only for the tests).

## File Structure

- **rayParam.txt**: Parameter file that configures the run.
- **meshFile**: Mesh file containing the Voronoi tessellation indices, written by Arepo alongside the snapshot.
- **snapFile**: Arepo snapshot (HDF5) with the gas data.
- **HIIfraction_NNN.txt**: Output files with the ionisation state and temperature of every cell.
- **rays_output_000.txt**: Output file with the list of rays, ray directions, column densities and distances.
- **analysis/**: Python scripts to read the outputs, make maps, phase diagrams and videos.
- **tests/**: Test problems with analytic or reference solutions, and a unit test.

## Installation

To compile and run VoroLite++, follow these steps:

1. Clone the repository:
   - `git clone -b dev/radiative-transfer https://github.com/tafcosta/vorolite-cpp.git`
   - `cd vorolite-cpp`

2. Compile the code:
   - `make`
   - If HDF5 or chealpix are not in the default locations: `make HDF5_INC=/path/include HDF5_LIB=/path/lib HEALPIX_INC=/path/include HEALPIX_LIB=/path/lib`
   - If linking fails with undefined `ff...` symbols, chealpix was built with FITS support: `make HEALPIX_LIBS="-lchealpix -lcfitsio"`. This is added automatically if a cfitsio module is loaded.
   - To compile without OpenMP: `make OPENMP=0`. On macOS, OpenMP with Apple clang needs `brew install libomp`.
   - On clusters, loading the compiler, HDF5, HEALPix and cfitsio modules is usually enough for `make` to find everything.

3. The executable `vorolite` will be created.

4. Optional:
   - `make meshcheck` builds a tool to check a Voronoi mesh file against its snapshot (see below).
   - `make test` runs the unit test of the helium solver. `tests/iliev` sets up tests 1-3 of the Iliev et al. (2006) code comparison: a Strömgren sphere, the same with photoheating, and an ionisation front trapped by a dense clump.

## Usage

1. **Check the mesh file** (recommended for a new snapshot): Run

   - `./meshcheck snapshot.hdf5 mesh_indices.dat [cx cy cz radius]`

   This reads the whole mesh file and checks that it parses cleanly to its end, that all faces refer to cells in the snapshot, and that every cell appears in at least one face. The optional centre and radius restrict the checks on cells to the region of the run (use 1.2 times `maxRadius`). It should end with "RESULT: mesh file looks complete and consistent with the snapshot".

2. **Create a `rayParam.txt` file**: This file contains the parameters for the run. Lines starting with `#` are comments, and unknown parameters produce a warning. It should look like the following:

```txt
cosmo = false
sourceLocation = 10.0, 10.0, 10.0
maxRadius = 2.0
Nside = 16
lumTotal = 5e54
frequencyGroups = 13.598, 24.587, 54.418, 1000
spectrum = powerlaw
spectralIndex = 1.5
timeMax = 1e-4
dtime = 2e-7
nOutputs = 10
meshFile = ./output/voronoi_mesh_010_indices.dat
snapFile = ./output/snap_010.hdf5
outputDirectory = ./rt_output/
```

Lengths, positions and times are in the code units of the snapshot. Default values are given in brackets.

**Domain and time stepping**

- `cosmo`: Set to `false` for a non-cosmological run, `true` for a cosmological one. In a cosmological run, `sourceLocation` and `maxRadius` are given in comoving code units and converted to physical units with the scale factor and Hubble parameter of the snapshot (`false`).
- `sourceLocation`: Position of the source (x, y, z). The source is moved to the centre of its host cell (0.5, 0.5, 0.5).
- `maxRadius`: Rays are traced out to this distance. Cells out to 1.2 times `maxRadius` are read in. The number of rays equals the number of cells in this region, so `maxRadius` sets the memory and run time.
- `Nside`: HEALPix resolution used to weight the rays by solid angle. Each of the 12 Nside^2 pixels should contain several rays; a warning is printed if some are empty (4).
- `timeMax`: Duration of the run.
- `dtime`: Time step. An ionisation front can move by at most about one cell per step along a ray, so `dtime` should be smaller than the cell size divided by the front speed. Light travel time is taken into account, so `dtime` should also be small compared with the light crossing time of the region if the early evolution matters.
- `nOutputs`: Number of outputs (100).
- `outputSpacing`: `linear` spaces the outputs evenly up to `timeMax`. `log` spaces them logarithmically from `firstOutputTime` to `timeMax`, which suits videos of an ionisation front (`linear`).
- `firstOutputTime`: Time of the first output for `outputSpacing = log` (`timeMax`/1000). Output times that fall within the same time step are merged into one output.
- `outputFormat`: `text` or `hdf5`. HDF5 files are compressed and about ten times smaller (`text`).

**Source**

- `lumTotal`: Ionising photon rate of the source in photons/s, summed over all frequency groups.
- `lightcurveFile`: File with two columns, time (code units) and photon rate (photons/s). If set, it replaces `lumTotal`, interpolating linearly between the entries (not set).
- `frequencyGroups`: Edges of the frequency groups in eV. N edges give N-1 groups (at most 32). The edges should be placed at the ionisation thresholds of HI, HeI and HeII (13.598, 24.587 and 54.418 eV); a warning is printed if a group contains a threshold. Groups below 13.6 eV carry non-ionising (optical and UV) photons, which only dust absorbs; `lumTotal` remains the ionising photon rate, and the spectrum sets how many extra photons these groups carry. Without this parameter, a single grey group is used with the cross-sections below (not set).
- `spectrum`: Source spectrum, used to split photons between the groups and to average the cross-sections over each group: `powerlaw`, `blackbody`, `agn` or `file`. `agn` is a broken power law in L_nu, with index `opticalSpectralIndex` below `breakEnergy` and `spectralIndex` above it. The shape of the spectrum is fixed in time; a light curve only changes its normalisation (`powerlaw`).
- `spectralIndex`: Index alpha of the power law, L_nu ~ nu^-alpha (1.5).
- `opticalSpectralIndex`, `breakEnergy`: For `spectrum = agn`, the index alpha below the break (0.44) and the break energy in eV (10.33, i.e. 1200 A).
- `blackbodyTemperature`: Temperature of the blackbody in K (1e5).
- `spectrumFile`: For `spectrum = file`, two columns: photon energy in eV and L_nu in any units (not set).
- `HIionisationCrossSection`, `HeIionisationCrossSection`, `HeIIionisationCrossSection`: Cross-sections in cm^2 for a single grey group. Ignored if `frequencyGroups` is set (0).
- `greyExcessEnergy`: Energy in eV deposited as heat per absorption for a single grey group, used with thermal evolution (0).
- `dustAbsorptionOpacity`: Dust opacity in cm^2 per gram of gas, with the dust-to-gas ratio included. The same value is used in all groups (0).
- `dustField`: Name of a snapshot field with the dust-to-gas mass ratio of each cell (e.g. `DGR`). If set, dust absorbs in every group with a cross-section from an approximate Milky Way extinction curve (R_V = 3.1) scaled by the cell's dust-to-gas ratio, `dustAbsorptionOpacity` is ignored, and the power absorbed by dust is written out (not set).

**Initial state and temperature**

- `initHIIFile`: Initial HII fractions, one line per cell: `ParticleID snapIndex xHII`. These values also act as a floor, e.g. for a UV background (not set).
- `initialIonisation`: `neutral` starts hydrogen at the values from `initHIIFile` (or 1e-10) and helium neutral. `cie` starts every cell in collisional ionisation equilibrium at its initial temperature, never below `initHIIFile`. `cie` should be used for hot gas (`cie` with thermal evolution, `neutral` otherwise).
- `temperatureMode`: How the cell temperatures are set. `snapshot` computes them once from the internal energy, with the mean molecular weight from `ElectronAbundance` in the snapshot. `constant` uses `constantTemperature` in every cell. `currentMu` recomputes them from the internal energy and the current ionisation state; with fixed internal energy, gas then cools as it is ionised, so this mode is kept only for comparison (`snapshot`).
- `constantTemperature`: Temperature in K for `temperatureMode = constant` (1e4).
- `starFormingTemperature`: Temperature in K of star-forming cells (1e4).
- `meanMolecularWeight`: Mean molecular weight used in `snapshot` mode if the snapshot has no `ElectronAbundance` (neutral gas, 1.22).
- `thermalEvolution`: Set to `true` to evolve the temperature with photoheating and cooling. The temperature mode then only sets the initial temperature. Star-forming cells keep `starFormingTemperature` (`false`).
- `coolingBaseline`: With thermal evolution, the initial cooling rate of each cell is added as a constant heating term. This stands in for the heating already present in the simulation, so that gas not reached by the source keeps its temperature (`true`).
- `minimumTemperature`: Temperature floor in K with thermal evolution (10).
- `hydrogenMassFraction`: Hydrogen mass fraction X; helium is 1 - X (0.76; 1 for pure hydrogen).
- `lightTravel`: Limit the radiation to distances c t from the source (true; false for an infinite speed of light).
- `coneHalfAngle`, `coneAxis`: Let the source shine only into two opposite cones of this half-angle in degrees about this axis (90, i.e. all directions; 0, 0, 1). Inside the cones the source is as bright as an isotropic one with the given luminosity; `lumTotal` and the "source" line of the photon budget remain the isotropic values.
- `photonsInFlight`: Follow the photons along the rays (`false`). By default the light along a ray is recomputed at every step from the current source and gas, and only its first arrival is limited by the speed of light; a change in a light curve is then felt everywhere at once. With `true`, the photons emitted in each step move outward by c `dtime` per step and are absorbed by the gas they meet at that moment. Use it when the source varies faster than light crosses the region, or when the photons in transit are a sizeable part of all photons emitted. It takes 4 bytes per ray, frequency group and step of the crossing time `maxRadius`/c, and `dtime` must stay the same through the run. The log then also gives the photons emitted, absorbed, gone and in flight since the start.

**Files**

- `meshFile`: Path to the Voronoi mesh file (typically `.dat`). Files with 32-bit and 64-bit cell IDs are both recognised.
- `snapFile`: Path to the snapshot file (typically `.hdf5`). The snapshot needs `Coordinates`, `Velocities`, `Density`, `Masses`, `InternalEnergy` and `ParticleIDs` for the gas. `StarFormationRate` and `ElectronAbundance` are used if present.
- `outputDirectory`: Directory for the output files. It has to exist.

3. **Run the code**:
- `OMP_NUM_THREADS=16 ./vorolite rayParam.txt`

4. **Output**:
- Each `HIIfraction_NNN.txt` file has one line per cell with the columns: cell index, x, y, z, HII fraction (HII/H), HeII fraction (HeII/He), HeIII fraction (HeIII/He), incoming photon rate (1/s), time (code units), temperature (K). `HIIfraction_000.txt` is the initial state.
- With `outputFormat = hdf5`, each `HIIfraction_NNN.hdf5` file contains the datasets `Index` (cell index in the snapshot), `HI` (neutral hydrogen fraction), `HeII`, `HeIII`, `IncomingPhotonRate` (1/s, ionising photons), `Temperature` (K), `DustAbsorbedPower` (erg/s, only with `dustField`) and `DustAbsorbedPowerGroup` (erg/s per frequency group, with the group energies and dust cross-sections as attributes), and the attribute `Time`. The neutral fraction is stored instead of the HII fraction so that small neutral fractions keep their precision in single precision. The cell positions (`Coordinates`) are only stored in `HIIfraction_000.hdf5`.
- `rays_output_000.txt` lists, for each ray, its direction (theta, phi), the initial HI column density out to `maxRadius` (cm^-2), its length, a flag for rays that ran into problems, and the cell it was aimed at. The flag adds 1 (interface ambiguity, resolved), 2 (overshoot failure), 4 (ray stopped before `maxRadius`) and 8 (ray relocated after losing its exit face). The log summarises these after the ray walk, and the photon budget lists the photons left on stopped rays separately from those that escaped.
- At the start, the log reports the frequency groups with their cross-sections and heating energies, how the temperatures were set, the number of cells and ray crossings with the memory they take, and any warnings. At each output it reports the photon budget (photons absorbed by HI, HeI and HeII, and photons escaping at `maxRadius`) and the total recombination rates. In ionisation equilibrium, the photoionisations of each species balance its recombinations. A timing summary is printed at the end.

## Analysis

The scripts in `analysis/` read text or HDF5 outputs (`read_vorolite.py` does the reading) and take the snapshot where they need velocities, masses or densities. Run any of them with `-h` for the options.

- `make_video.py`: Video of a slice through the source, one frame per output (neutral fraction, HII or HeIII fraction, temperature, photon rate, or which cells the AGN light has reached). Uses ffmpeg if available, otherwise writes a GIF. With `--snap` and `--field lit`, the gas density is drawn in grey and the gas the AGN light has reached is tinted orange.
- `front_3d.py`: Interactive 3D view of the radiation front, a page to open in a browser (rotate, zoom, step through time), with the cool gas as solid surfaces if `--snap` is given (built from the volume each cell adds to the grid, so pc-sized cloudlets still show), or (`--clouds outflow`) only the cool outflowing cloudlets coloured by radial velocity, over the rest of the cool gas drawn faintly. `--zoom` shows a smaller box around the AGN in more detail. Needs scikit-image.
- `plot_output.py`: Slices through the source and radial profiles.
- `dust_populations.py`: For runs with `dustField`: recovers the radiation field per frequency group from `DustAbsorbedPowerGroup`, then treats each grain population (size x composition tracer, e.g. `DustGasRatio_a0.1_type1`) as test grains in it: equilibrium temperatures, absorbed power, emission in the five MIRI bands and a blackbody fit to 10-21 um as in Haidar et al.
- `make_mesh.py`, `setup_vorolite.py`, `agn_map.py`: Mock JWST/MIRI maps of dust lit by an AGN in light cones. They make a mesh file if Arepo wrote none, write the parameter file, and map the light absorbed by dust in a run (`agn_map.py SNAPSHOT --vorolite HIIfraction_NNN.hdf5`).
- `dust_heating.py`: For runs with `dustField`: the radiation field seen by the dust in the cones and the disc plane, equilibrium dust temperatures for three grain sizes, and the power absorbed by dust in apertures along the axis (the most IR the dust there can emit).
- `phase_diagram.py`: Density-temperature diagrams coloured by ionisation, for all gas and for outflowing gas.
- `outflow_phases.py`: Share of cool neutral, cool photoionised and hot gas in each velocity bin of the outflow, and their density distributions.
- `outflow_map.py`: Slice showing where the outflow is and which part is photoionised by the source.
- `cool_phases.py`, `velocity_plot.py`: Velocity, density and distance distributions of the cool ionised and cool neutral gas.

For example:

- `python analysis/make_video.py rt_output/ --centre 10 10 10 --field xHI --width 4`

## Tests

The tests in `tests/stromgren` create a small synthetic snapshot and compare the results with analytic or reference solutions: a Strömgren sphere, an ionisation front limited by the speed of light, helium ionisation equilibrium, cooling of hot gas compared with a high-accuracy integration, and photoheating by a blackbody source. Each takes a few seconds. See `tests/stromgren/README.md` for how to run them. `make test` runs the unit test of the helium solver. `tests/iliev` sets up tests 1-3 of the Iliev et al. (2006) code comparison: a Strömgren sphere, the same with photoheating, and an ionisation front trapped by a dense clump.

## Notes

- One ray is cast from the source towards the centre of each cell within `maxRadius`. The luminosity is shared equally between the HEALPix pixels, and within each pixel equally between its rays. The paths of the rays through the mesh are traced once at the start and stored (about 16 bytes per cell crossed).
- The faces of a cell are the planes halfway between its centre and the centres of its neighbours, so only the neighbour list is needed from the mesh file.
- The transfer is photon-conserving, so the ionisation rates are correct even in optically thick cells. A cell only receives photons once light from the source has reached it.
- Hydrogen and helium are evolved with a predictor-corrector scheme. Within each step the electron density and photoionisation rates are kept fixed, so the ionisation equations are linear and are solved exactly.
- With thermal evolution, the internal energy is updated implicitly, which is stable for any time step. Cooling includes collisional ionisation and excitation, recombination, dielectronic recombination and bremsstrahlung for hydrogen and helium, and Compton cooling in cosmological runs.
- Cross-sections are from Verner et al. (1996), recombination rates from Hui & Gnedin (1997), and collisional rates and cooling from Cen (1992) and Katz, Weinberg & Hernquist (1996). Recombination radiation is absorbed on the spot.
- Metal-line cooling is not included, so with thermal evolution metal-rich gas between about 1e4 and 1e7 K will be too hot.
- The gas does not move during the run, so the results apply to times shorter than the dynamical time of the gas.
- The region of the run should not cross the edge of the box.
