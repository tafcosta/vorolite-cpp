# VoroLite++

VoroLite++ is a C++ tool designed for ray tracing on a Voronoi grid. It performs ray tracing calculations and returns valuable information, including column densities and lists of densities along the rays. The tool works with Arepo snapshot files and requires a parameter file to configure the ray tracing process.
  
## Requirements

- A C++20 compiler.
- HDF5 with the C++ bindings (for reading snapshot data).
- chealpix (HEALPix C library), used to weight rays by solid angle.

## File Structure

- **rayParam.txt**: Parameter file that configures the run.
- **meshFile**: Mesh file containing the Voronoi tessellation indices.
- **snapFile**: Arepo snapshot (HDF5) with the gas data.
- **HIIfraction_NNN.txt**: Ionisation state of every cell at each output.
- **rays_output_000.txt**: Ray directions, columns and distances after ray set-up.

## Installation

1. Clone the repository:
   - `git clone https://github.com/tafcosta/vorolite-cpp.git`
   - `cd vorolite-cpp`

2. Compile:
   - `make`
   - If HDF5 or chealpix are not in the default locations, pass them in, e.g. `make HDF5_INC=/path/include HDF5_LIB=/path/lib HEALPIX_INC=... HEALPIX_LIB=...`
   - If linking fails with undefined `ff...` symbols, your chealpix was built with FITS support: `make HEALPIX_LIBS="-lchealpix -lcfitsio"`.
   - To check a Voronoi mesh file against its snapshot before a run: `make meshcheck`, then `./meshcheck snapshot.hdf5 mesh_indices.dat [cx cy cz radius]`.
   - OpenMP is on by default. On macOS, Apple clang needs `brew install libomp`; or build single-threaded with `make OPENMP=0`.

3. The executable `vorolite` will be created.

## Usage

1. **Create a `rayParam.txt` file**. Lines starting with `#` are comments. Example:

```txt
cosmo = false
nOutputs = 100
HIionisationCrossSection = 6.3e-18
HeIionisationCrossSection = 0.0
HeIIionisationCrossSection = 0.0
dustAbsorptionOpacity = 0.0
maxRadius = 0.12
sourceLocation = 0.5, 0.5, 0.5
lumTotal = 1.e54
timeMax  = 2e-6
dtime    = 5.e-10
Nside    = 4
meshFile = /path/to/tess_005_indices.dat
snapFile = /path/to/snap_005.hdf5
outputDirectory = /path/to/output/
# initHIIFile = /path/to/initial_HII.txt
# lightcurveFile = /path/to/lightcurve.txt

# Optional: how cell temperatures are set (default: fixed from the snapshot)
# temperatureMode = snapshot
# starFormingTemperature = 1e4

# Optional: evolve temperatures with photoheating and primordial cooling
# thermalEvolution = true

# Optional: multi-frequency transfer with hydrogen and helium (replaces the cross-sections above)
# frequencyGroups = 13.598, 24.587, 54.418, 1000
# spectrum = powerlaw
# spectralIndex = 1.5
```

- `cosmo`: `false`/`0` for a non-cosmological run, `true`/`1` for a cosmological one (positions, radii and densities are then converted to physical units using the snapshot's scale factor and Hubble parameter).
- `nOutputs`: Number of outputs, evenly spaced between 0 and `timeMax`.
- `HIionisationCrossSection`, `HeIionisationCrossSection`, `HeIIionisationCrossSection`: Photoionisation cross-sections in cm^2 for a single grey frequency group. Ignored when `frequencyGroups` is set.
- `dustAbsorptionOpacity`: Dust absorption opacity in cm^2 per gram of gas (dust-to-gas ratio folded in). Default 0.
- `maxRadius`: Rays are traced from the source out to this distance (code units).
- `sourceLocation`: Source position (x, y, z) in code units. The source is moved to the centre of its host cell.
- `lumTotal`: Ionising photon rate in photons/s (constant source).
- `timeMax`: Final time in code units.
- `dtime`: Time step in code units.
- `Nside`: HEALPix resolution used to weight the rays (default 4). A warning is printed if some pixels contain no rays.
- `meshFile`: Path to the Voronoi mesh file (typically `.dat`).
- `snapFile`: Path to the snapshot file (`.hdf5`).
- `outputDirectory`: Directory for the output files.
- `initHIIFile` (optional): Initial HII fractions, one line per cell: `ParticleID  snapIndex  xHII`. These also act as a floor (e.g. a UV background).
- `lightcurveFile` (optional): Two columns, time (code units) and photon rate (photons/s); comma or space separated, `#` comments allowed. When set, it replaces `lumTotal` with a linearly interpolated light curve.
- `temperatureMode` (optional): how cell temperatures are set. They are not evolved by the radiation.
  - `snapshot` (default): computed once from the snapshot internal energy, with the mean molecular weight from the snapshot's `ElectronAbundance` (mu = 4 / (1 + 3X + 4X n_e/n_H), as in Arepo), then held fixed. If the snapshot has no `ElectronAbundance`, `meanMolecularWeight` is used (default: neutral gas, 1.22).
  - `constant`: `constantTemperature` K in every cell (default 1e4).
  - `currentMu`: recomputed from the internal energy with the current ionisation state. This was the behaviour before December 2026; with fixed internal energy, gas cools as it ionises (by about 2x for full H ionisation), so it is kept only for comparison.
- `thermalEvolution` (optional, default false): evolve each cell's internal energy with photoheating and primordial H/He cooling. `temperatureMode` (`snapshot` or `constant`) then sets only the initial temperature. Star-forming cells stay at `starFormingTemperature`.
- `coolingBaseline` (optional, default true): with thermal evolution, add each cell's initial cooling rate as a constant background heating term. This stands in for heating already present in the simulation (e.g. a UV background), so gas the source never reaches keeps its snapshot temperature. Set to false for pure cooling.
- `initialIonisation` (optional): `neutral` (hydrogen at 1e-10 or `initHIIFile`, helium neutral) or `cie` (collisional ionisation equilibrium at each cell's initial temperature, never below `initHIIFile`). Default: `cie` with thermal evolution, `neutral` without. Use `cie` for hot gas: starting hot gas neutral makes it radiate spuriously while it ionises.
- `minimumTemperature` (optional, default 10 K): temperature floor with thermal evolution.
- `greyExcessEnergy` (optional): heating per absorption in eV for a single grey group (with frequency groups this comes from the spectrum).
- `starFormingTemperature` (optional): temperature of cells with SFR > 0 in modes `snapshot` and `currentMu` (default 1e4 K).
- `meanMolecularWeight` (optional): mean molecular weight for mode `snapshot` when the snapshot has no `ElectronAbundance`.
- `frequencyGroups` (optional): Group edges in eV, increasing; N edges give N-1 groups (at most 32). Put edges at the ionisation thresholds (13.598, 24.587, 54.418 eV); a warning is printed if a group straddles one. `lumTotal` (or the light curve) is then the total ionising photon rate over all groups.
- `spectrum`: Source spectrum used to split photons between groups and to average the cross-sections: `powerlaw` (default), `blackbody` or `file`. The shape is fixed in time; a light curve scales its normalisation.
- `spectralIndex`: For `powerlaw`, alpha in L_nu ∝ nu^-alpha (default 1.5).
- `blackbodyTemperature`: For `blackbody`, temperature in K (default 1e5).
- `spectrumFile`: For `file`, two columns: photon energy (eV) and L_nu (any units), log-log interpolated, zero outside the table.

2. **Run**:
- `OMP_NUM_THREADS=16 ./vorolite rayParam.txt`
- A timing summary (reading, ray set-up, transfer, ionisation, output) is printed at the end.

3. **Output**: At each output the log also prints a photon budget: the source photon rate, photons absorbed by HI, HeI and HeII, photons escaping at `maxRadius`, the remainder (dust, photons still in transit behind the light front, empty HEALPix pixels), and total recombination rates. In ionisation equilibrium, photoionisations of HI, HeI and HeII balance HII, HeII and HeIII recombinations respectively.

   Each `HIIfraction_NNN.txt` has one line per cell with the columns: cell index, x, y, z, xHII, xHeII, xHeIII, incoming photon rate (1/s), time (code units), temperature (K). `rays_output_000.txt` lists, for each ray, its direction, initial HI column out to `maxRadius` (cm^-2), distance travelled, a flag for problematic rays and the cell it was aimed at.

## Method notes

- One ray is cast from the source's host cell towards the centre of every other cell within `maxRadius`. Rays in the same HEALPix pixel share that pixel's share of the luminosity equally.
- Ray paths are traced once and stored as one flat array (about 16 bytes per cell crossing); the set-up prints how many crossings there are and how much memory they take.
- Rays, and cells in the ionisation update, are shared between OpenMP threads. Each thread keeps its own per-cell photon sums (16 bytes per cell per thread), added in a fixed order, so results are reproducible for a given thread count and differ only at round-off level between thread counts.
- Transfer along each ray is photon-conserving. A cell only receives photons once light has had time to reach the point where the ray leaves it (evaluated at the middle of each step).
- Frequency groups: photons are split between groups according to the spectrum, and each group uses photon-weighted mean cross-sections from the Verner et al. (1996) fits. The groups and their cross-sections are printed at start-up. Dust opacity is the same in every group. Without `frequencyGroups`, a single grey group with the given cross-sections is used.
- Hydrogen and helium (HI/HII, HeI/HeII/HeIII) are evolved with a predictor-corrector scheme: an RT pass with the old state gives the state averaged over the step, and a second RT pass with that state gives the final update. Over a step the electron density and photoionisation rates are held fixed, which makes the network linear, so it is solved exactly (scalar relaxation for hydrogen, a 2x2 matrix exponential for helium).
- Rates: case B recombination for HII, HeII and HeIII (Hui & Gnedin 1997), HeII dielectronic recombination and collisional ionisation (Cen 1992). Recombination photons are not followed (on-the-spot approximation). Helium starts neutral; only hydrogen has an initial/floor file (`initHIIFile`).
- Temperatures are fixed for the run (see `temperatureMode`) unless `thermalEvolution` is on; the start-up log reports how they were set and their range.
- Thermal evolution: photoheating uses the mean photon energy above threshold per absorption for each group and absorber (from the spectrum). Cooling includes collisional ionisation and excitation, recombination, HeII dielectronic recombination and bremsstrahlung for H and He (Cen 1992; Katz, Weinberg & Hernquist 1996), tabulated in temperature, plus Compton cooling off the CMB in cosmological runs. Metal-line cooling is not included. Each step, after the ionisation update, the internal energy is advanced with a backward-Euler (implicit) solve using the step-averaged ionisation state, which is stable for any step and relaxes to thermal equilibrium over long steps. The temperature then follows from the energy and the current mean molecular weight. Gas does not move, so heated gas cannot expand.
