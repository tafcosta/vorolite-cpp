#include "common_includes.h"
#include "Mesh.h"
#include "Photochemistry.h"
#include "Rays.h"
#include "Source.h"
#include "SourceVariable.h"
#include "Spectrum.h"

struct RunParameters {
	bool cosmo = false;
	int nOutputs = 100;

	double HIionisationCrossSection   = 0.0;
	double HeIionisationCrossSection  = 0.0;
	double HeIIionisationCrossSection = 0.0;
	double dustAbsorptionOpacity      = 0.0;

	double maxRadius = 0.0;
	std::vector<double> sourcePosition = std::vector<double>(3, 0.5);
	double lumTotal = 0.0;
	double timeMax  = 0.0;
	double dtime    = 1.e-9;
	int64_t Nside   = 4;
	double greyExcessEnergy = 0.0;   // eV deposited per absorption in grey mode (thermal evolution)

	std::string meshFile, snapFile, outputDirectory, initHIIFile, lightcurveFile;

	SpectrumSettings spectrum;   // frequency groups; none = single grey group with the cross-sections above
	TemperatureSettings temperature;
};

RunParameters parseRayParamFile(const std::string& fileName);
void writeIonisationState(const std::string& fileName, Mesh& mesh, double time);
void printPhotonBudget(Mesh& mesh, Rays& rays, Photochemistry& photochemistry, double luminosity);

// Wall-clock timer for the run summary
struct PhaseTimer {
	using clock = std::chrono::steady_clock;
	double seconds = 0.0;
	clock::time_point start;
	void begin() { start = clock::now(); }
	void end()   { seconds += std::chrono::duration<double>(clock::now() - start).count(); }
};

static std::string formatSnapshotIndex(int index) {
	std::ostringstream ss;
	ss << std::setw(3) << std::setfill('0') << index;
	return ss.str();
}

int main(int argc, char* argv[]) {

	if (argc < 2) {
		std::cerr << "Usage: " << argv[0] << " <parameter_file>" << std::endl;
		return 1;
	}

	const std::string paramFile = argv[1];
	std::cout << "We are getting our parameters from '" << paramFile << "'" << std::endl;

	RunParameters par;
	try {
		par = parseRayParamFile(paramFile);
	} catch (const std::exception& e) {
		std::cerr << "Error: " << e.what() << std::endl;
		return 1;
	}

	if (par.maxRadius <= 0.0 || par.meshFile.empty() || par.snapFile.empty() || par.timeMax <= 0.0 || par.dtime <= 0.0) {
		std::cerr << "Error: maxRadius, meshFile, snapFile, timeMax and dtime must all be set (and positive) in "
		          << paramFile << std::endl;
		return 1;
	}

	std::cout << "Starting VoroLite++ RT (Version 1.0)!" << std::endl;
#ifdef _OPENMP
	std::cout << "Running with " << omp_get_max_threads() << " OpenMP threads" << std::endl;
#endif

	PhaseTimer tMesh, tSetup, tRT, tChem, tThermal, tOutput;

	try {
		const std::vector<FrequencyGroup> groups = Spectrum::buildGroups(par.spectrum, par.HIionisationCrossSection,
		                                                                 par.HeIionisationCrossSection, par.HeIIionisationCrossSection,
		                                                                 par.greyExcessEnergy);
		if (par.temperature.thermalEvolution && par.spectrum.groupEdges.empty() && par.greyExcessEnergy <= 0.0)
			std::cout << "Warning: thermalEvolution with a grey group but greyExcessEnergy = 0: there is no photoheating, "
			             "only cooling. Set greyExcessEnergy (eV per absorption) or use frequencyGroups." << std::endl;
		Spectrum::printGroups(groups);
		if (!par.spectrum.groupEdges.empty() && (par.HIionisationCrossSection > 0.0 || par.HeIionisationCrossSection > 0.0
		                                         || par.HeIIionisationCrossSection > 0.0))
			std::cout << "Note: frequencyGroups is set, so the *ionisationCrossSection parameters are ignored "
			             "(cross-sections come from the spectrum)." << std::endl;

		tMesh.begin();
		Mesh mesh(par.meshFile, par.snapFile, par.maxRadius, par.sourcePosition, par.cosmo, par.initHIIFile, par.temperature);

		// Mesh converts maxRadius and the source position to physical internal units
		std::unique_ptr<Source> source;
		if (par.lightcurveFile.empty())
			source = std::make_unique<Source>(mesh.sourcePosition, par.lumTotal);
		else
			source = std::make_unique<SourceVariable>(mesh.sourcePosition, par.lumTotal, par.lightcurveFile);

		tMesh.end();

		Rays rays(groups, par.dustAbsorptionOpacity, mesh.maxRadius, par.Nside, mesh, *source);
		Photochemistry photochemistry(mesh);
		photochemistry.initialiseIonisation();
		photochemistry.initialiseThermal();

		writeIonisationState(par.outputDirectory + "HIIfraction_" + formatSnapshotIndex(0) + ".txt", mesh, 0.0);

		std::cout << "Setting up rays..." << std::endl;
		tSetup.begin();
		rays.calculateRays();
		tSetup.end();
		std::cout << "Setting up rays OK." << std::endl;
		rays.outputResults(par.outputDirectory + "rays_output_" + formatSnapshotIndex(0) + ".txt");

		// Integer step counter avoids round-off drift in the time and output schedule
		const long nSteps = static_cast<long>(std::ceil(par.timeMax / par.dtime - 1e-9));
		const double printInterval = par.timeMax / par.nOutputs;
		int outputIndex = 0;

		std::cout << "Starting radiative transfer: " << nSteps << " steps" << std::endl;
		for (long step = 0; step < nSteps; ++step) {
			const double time = step * par.dtime;

			photochemistry.storeOldIonisation();

			// Predictor: RT with the old ionisation state, then time-averaged HII fraction over the step
			tRT.begin();
			mesh.resetPhotons();
			rays.doRadiativeTransfer(time, par.dtime, false);
			tRT.end();
			tChem.begin();
			photochemistry.predictIonisation(par.dtime);
			tChem.end();

			// Corrector: RT with the predicted HII fraction, then the final update
			tRT.begin();
			mesh.resetPhotons();
			rays.doRadiativeTransfer(time, par.dtime, true);
			tRT.end();
			tChem.begin();
			photochemistry.evolveIonisation(par.dtime);
			tChem.end();

			tThermal.begin();
			photochemistry.evolveTemperature(par.dtime);
			tThermal.end();

			const double newTime = (step + 1) * par.dtime;
			if (newTime >= (outputIndex + 1) * printInterval * (1.0 - 1e-12)) {
				// Skip output slots that a large dtime jumped over, so outputs stay aligned with time
				while (newTime >= (outputIndex + 1) * printInterval * (1.0 - 1e-12))
					++outputIndex;
				std::cout << "outputIndex = " << outputIndex << " time = " << newTime << std::endl;
				tOutput.begin();
				writeIonisationState(par.outputDirectory + "HIIfraction_" + formatSnapshotIndex(outputIndex) + ".txt",
				                     mesh, newTime);
				printPhotonBudget(mesh, rays, photochemistry, source->getLuminosity(time + 0.5 * par.dtime));
				tOutput.end();
			}
		}
	} catch (const std::exception& e) {
		std::cerr << "Error: " << e.what() << std::endl;
		return 1;
	}

	std::cout << std::fixed << std::setprecision(2)
	          << "Timing [s]: read+mesh " << tMesh.seconds << ", ray set-up " << tSetup.seconds
	          << ", transfer " << tRT.seconds << ", ionisation " << tChem.seconds << ", thermal " << tThermal.seconds
	          << ", output " << tOutput.seconds << std::endl;

	return 0;
}

// Columns: cell index, x, y, z, xHII, xHeII, xHeIII, incoming photon rate [1/s], time [code units], temperature [K]
void writeIonisationState(const std::string& fileName, Mesh& mesh, double time) {
	std::ofstream outFile(fileName);
	if (!outFile.is_open()) {
		std::cerr << "Unable to open file " << fileName << " for writing." << std::endl;
		return;
	}

	outFile << std::setprecision(15) << std::scientific;
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		outFile << mesh.getIndex(iCell) << " ";
		for (float coord : mesh.cellCoordinates[iCell])
			outFile << coord << " ";
		outFile << mesh.getHIIFraction(iCell) << " "
		        << mesh.getHeIIFraction(iCell) << " "
		        << mesh.getHeIIIFraction(iCell) << " "
		        << mesh.cellIncomingPhotonRate[iCell] << " "
		        << time << " "
		        << mesh.getTemperature_in_K(iCell) << "\n";
	}
}

// Where the source's photons went in the last RT pass, and total recombinations, in photons/s.
// In ionisation equilibrium, photoionisations of each species balance its recombinations.
void printPhotonBudget(Mesh& mesh, Rays& rays, Photochemistry& photochemistry, double luminosity) {
	double absHI = 0.0, absHeI = 0.0, absHeII = 0.0, escaped = 0.0;
	for (int c = 0; c < mesh.numCells; c++) {
		absHI   += mesh.getPhotonAbsorptionRateHI(c);
		absHeI  += mesh.getPhotonAbsorptionRateHeI(c);
		absHeII += mesh.getPhotonAbsorptionRateHeII(c);
	}
	for (int r = 0; r < rays.nRays; r++)
		escaped += rays.finalLuminosity[r];
	const auto rec = photochemistry.getRecombinationTotals();

	std::cout << std::scientific << std::setprecision(6)
	          << "  photons/s: source " << luminosity << ", absorbed HI " << absHI << ", HeI " << absHeI
	          << ", HeII " << absHeII << ", escaped at maxRadius " << escaped
	          << ", rest (dust, in transit, empty pixels) " << luminosity - absHI - absHeI - absHeII - escaped << "\n"
	          << "  recombinations/s: HII " << rec.HII << ", HeII " << rec.HeII << ", HeIII " << rec.HeIII
	          << std::defaultfloat << std::endl;
}

static bool parseBool(const std::string& key, const std::string& value) {
	if (value == "true" || value == "1")  return true;
	if (value == "false" || value == "0") return false;
	throw std::runtime_error("Invalid value for " + key + ": " + value + " (use true or false)");
}

static std::vector<double> parseList(const std::string& value) {
	std::string v = value;
	std::replace(v.begin(), v.end(), ',', ' ');
	std::stringstream ss(v);
	std::vector<double> out;
	double x;
	while (ss >> x)
		out.push_back(x);
	return out;
}

static std::string trim(const std::string& s) {
	const auto first = s.find_first_not_of(" \t\r");
	if (first == std::string::npos)
		return "";
	const auto last = s.find_last_not_of(" \t\r");
	return s.substr(first, last - first + 1);
}

RunParameters parseRayParamFile(const std::string& fileName) {
	std::ifstream inputFile(fileName);
	if (!inputFile.is_open())
		throw std::runtime_error("Cannot open parameter file: " + fileName);

	RunParameters par;
	std::string line;

	while (std::getline(inputFile, line)) {
		line = trim(line);
		if (line.empty() || line[0] == '#')
			continue;

		const auto eq = line.find('=');
		if (eq == std::string::npos) {
			std::cerr << "Warning: ignoring line without '=' in " << fileName << ": " << line << std::endl;
			continue;
		}
		const std::string key   = trim(line.substr(0, eq));
		const std::string value = trim(line.substr(eq + 1));

		if (key == "cosmo") {
			if (value == "true" || value == "1")       par.cosmo = true;
			else if (value == "false" || value == "0") par.cosmo = false;
			else throw std::runtime_error("Invalid value for cosmo: " + value);
		}
		else if (key == "nOutputs")                   par.nOutputs = std::stoi(value);
		else if (key == "HIionisationCrossSection")   par.HIionisationCrossSection = std::stod(value);
		else if (key == "HeIionisationCrossSection")  par.HeIionisationCrossSection = std::stod(value);
		else if (key == "HeIIionisationCrossSection") par.HeIIionisationCrossSection = std::stod(value);
		else if (key == "dustAbsorptionOpacity")      par.dustAbsorptionOpacity = std::stod(value);
		else if (key == "maxRadius")                  par.maxRadius = std::stod(value);
		else if (key == "sourceLocation") {
			std::string v = value;
			std::replace(v.begin(), v.end(), ',', ' ');
			std::stringstream locStream(v);
			double x, y, z;
			if (!(locStream >> x >> y >> z))
				throw std::runtime_error("Invalid sourceLocation: " + value);
			par.sourcePosition = {x, y, z};
		}
		else if (key == "lumTotal")        par.lumTotal = std::stod(value);
		else if (key == "timeMax")         par.timeMax = std::stod(value);
		else if (key == "dtime")           par.dtime = std::stod(value);
		else if (key == "Nside")           par.Nside = std::stoll(value);
		else if (key == "meshFile")        par.meshFile = value;
		else if (key == "snapFile")        par.snapFile = value;
		else if (key == "outputDirectory") par.outputDirectory = value;
		else if (key == "initHIIFile")     par.initHIIFile = value;
		else if (key == "lightcurveFile")  par.lightcurveFile = value;
		else if (key == "frequencyGroups")      par.spectrum.groupEdges = parseList(value);
		else if (key == "spectrum")             par.spectrum.type = value;
		else if (key == "spectralIndex")        par.spectrum.spectralIndex = std::stod(value);
		else if (key == "blackbodyTemperature") par.spectrum.blackbodyTemperature = std::stod(value);
		else if (key == "spectrumFile")         par.spectrum.spectrumFile = value;
		else if (key == "temperatureMode")        par.temperature.mode = value;
		else if (key == "constantTemperature")    par.temperature.constantTemperature = std::stod(value);
		else if (key == "starFormingTemperature") par.temperature.starFormingTemperature = std::stod(value);
		else if (key == "meanMolecularWeight")    par.temperature.meanMolecularWeight = std::stod(value);
		else if (key == "thermalEvolution")       par.temperature.thermalEvolution = parseBool(key, value);
		else if (key == "coolingBaseline")        par.temperature.coolingBaseline = parseBool(key, value);
		else if (key == "minimumTemperature")     par.temperature.minimumTemperature = std::stod(value);
		else if (key == "greyExcessEnergy")       par.greyExcessEnergy = std::stod(value);
		else if (key == "initialIonisation")      par.temperature.initialIonisation = value;
		else
			std::cerr << "Warning: unknown parameter '" << key << "' in " << fileName << " (ignored)" << std::endl;
	}

	if (!par.outputDirectory.empty() && par.outputDirectory.back() != '/')
		par.outputDirectory += '/';

	return par;
}
