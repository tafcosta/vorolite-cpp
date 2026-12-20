/*
 * Spectrum.cpp
 */

#include "Spectrum.h"

namespace {

// Verner, Ferland, Korista & Yakovlev (1996), ApJ 465, 487, analytic fit:
//   x = E/E0 - y0,  y = sqrt(x^2 + y1^2)
//   sigma = sigma0 [(x-1)^2 + yw^2] y^(0.5P - 5.5) (1 + sqrt(y/ya))^(-P)   [Mb = 1e-18 cm^2]
struct VernerFit { double Eth, E0, sigma0, ya, P, yw, y0, y1; };

constexpr VernerFit fitHI   = { 13.598, 4.298e-1, 5.475e4, 3.288e1, 2.963, 0.0,   0.0,    0.0   };
constexpr VernerFit fitHeI  = { 24.587, 1.361e1,  9.492e2, 1.469,   3.188, 2.039, 0.4434, 2.136 };
constexpr VernerFit fitHeII = { 54.418, 1.720,    1.369e4, 3.288e1, 2.963, 0.0,   0.0,    0.0   };

double verner(const VernerFit& f, double E) {
	if (E < f.Eth)
		return 0.0;
	const double x = E / f.E0 - f.y0;
	const double y = std::sqrt(x * x + f.y1 * f.y1);
	const double F = ((x - 1.0) * (x - 1.0) + f.yw * f.yw) * std::pow(y, 0.5 * f.P - 5.5)
	               * std::pow(1.0 + std::sqrt(y / f.ya), -f.P);
	return f.sigma0 * F * 1e-18;
}

// Photon number spectrum dN/dE (arbitrary normalisation) for the chosen source.
class PhotonSpectrum {
public:
	explicit PhotonSpectrum(const SpectrumSettings& s) : settings(s) {
		if (s.type == "file")
			loadTable(s.spectrumFile);
		else if (s.type != "powerlaw" && s.type != "blackbody" && s.type != "agn")
			throw std::runtime_error("Unknown spectrum type '" + s.type + "' (use powerlaw, blackbody, agn or file)");
	}

	double dNdE(double E) const {
		if (settings.type == "powerlaw")          // L_nu ~ nu^-alpha  ->  dN/dE ~ E^(-alpha-1)
			return std::pow(E, -settings.spectralIndex - 1.0);
		if (settings.type == "agn") {             // broken power law in L_nu, continuous at the break
			const double Eb = settings.breakEnergy;
			const double a = (E < Eb) ? settings.opticalSpectralIndex : settings.spectralIndex;
			return std::pow(E / Eb, -a - 1.0);
		}
		if (settings.type == "blackbody") {       // B_nu / (h nu) ~ E^2 / (exp(E/kT) - 1)
			const double kT = 8.617333262e-5 * settings.blackbodyTemperature;   // eV
			const double u = E / kT;
			return (u > 700.0) ? 0.0 : E * E / std::expm1(u);
		}
		return tableLnu(E) / E;                   // file: L_nu given, photons ~ L_nu / E
	}

private:
	SpectrumSettings settings;
	std::vector<double> lnE, lnL;

	void loadTable(const std::string& file) {
		std::ifstream in(file);
		if (!in)
			throw std::runtime_error("Cannot open spectrum file: " + file);
		std::string line;
		while (std::getline(in, line)) {
			if (line.empty() || line[0] == '#')
				continue;
			std::replace(line.begin(), line.end(), ',', ' ');
			std::stringstream ss(line);
			double E, L;
			if (!(ss >> E >> L) || E <= 0.0)
				continue;
			lnE.push_back(std::log(E));
			lnL.push_back(std::log(std::max(L, 1e-300)));
		}
		if (lnE.size() < 2)
			throw std::runtime_error("Spectrum file needs at least two (E [eV], L_nu) rows: " + file);
		for (size_t i = 1; i < lnE.size(); i++)
			if (lnE[i] <= lnE[i - 1])
				throw std::runtime_error("Spectrum file energies must increase: " + file);
		std::cout << "Loaded spectrum from " << file << " (" << lnE.size() << " points, "
		          << std::exp(lnE.front()) << " - " << std::exp(lnE.back()) << " eV)" << std::endl;
	}

	// Log-log interpolation; zero outside the tabulated range.
	double tableLnu(double E) const {
		const double x = std::log(E);
		if (x < lnE.front() || x > lnE.back())
			return 0.0;
		const auto it = std::upper_bound(lnE.begin(), lnE.end(), x);
		const size_t i = std::min<size_t>(std::max<long>(it - lnE.begin() - 1, 0), lnE.size() - 2);
		const double w = (x - lnE[i]) / (lnE[i + 1] - lnE[i]);
		return std::exp(lnL[i] + w * (lnL[i + 1] - lnL[i]));
	}
};

} // namespace

// Approximate Milky Way dust (R_V = 3.1): A_lambda / A_V (Cardelli, Clayton & Mathis 1989 in the IR to
// far-UV; rough extrapolation into the extreme UV) and albedo, with sigma_ext(V) = 4.9e-22 cm^2 per H
// (A_V / N_H = 5.3e-22 mag cm^2). Good to tens of per cent in the optical/UV, cruder in the EUV; replace
// with Draine's tables for precise work.
static const double dustE[]      = { 0.3,  0.5,  0.75, 1.0,  1.5,  2.25, 3.0,  4.0,  5.0,  5.7,  6.5,  8.0,  10.0, 12.0, 13.6, 20.0, 40.0, 80.0, 100.0 };
static const double dustAAV[]    = { 0.04, 0.09, 0.18, 0.28, 0.48, 1.0,  1.32, 1.75, 2.3,  3.0,  2.6,  2.6,  3.2,  4.0,  4.5,  5.0,  3.5,  1.8,  1.4 };
static const double dustAlbedo[] = { 0.3,  0.4,  0.5,  0.55, 0.6,  0.6,  0.6,  0.55, 0.45, 0.35, 0.4,  0.4,  0.35, 0.3,  0.3,  0.25, 0.2,  0.15, 0.1 };

double Spectrum::dustAbsorptionPerH(double E) {
	const int n = sizeof(dustE) / sizeof(dustE[0]);
	auto absAt = [](int i) { return 4.9e-22 * dustAAV[i] * (1.0 - dustAlbedo[i]); };
	if (E <= dustE[0])
		return absAt(0) * std::pow(E / dustE[0], 1.8);           // near-IR: roughly lambda^-1.8
	if (E >= dustE[n - 1])
		return absAt(n - 1) * std::pow(E / dustE[n - 1], -1.0);  // X-ray side: falls steeply, roughly E^-1 here
	int i = 0;
	while (dustE[i + 1] < E)
		i++;
	const double w = std::log(E / dustE[i]) / std::log(dustE[i + 1] / dustE[i]);
	return std::exp(std::log(absAt(i)) + w * (std::log(absAt(i + 1)) - std::log(absAt(i))));
}

double Spectrum::crossSectionHI(double E)   { return verner(fitHI, E); }
double Spectrum::crossSectionHeI(double E)  { return verner(fitHeI, E); }
double Spectrum::crossSectionHeII(double E) { return verner(fitHeII, E); }

std::vector<FrequencyGroup> Spectrum::buildGroups(const SpectrumSettings& s,
                                                  double greySigmaHI, double greySigmaHeI, double greySigmaHeII,
                                                  double greyExcessEnergy) {
	if (s.groupEdges.empty()) {
		// Grey group: photon energy taken as 13.6 eV plus the heating per absorption; dust as at that energy
		const double E = thresholdHI + greyExcessEnergy;
		return { { 0.0, 0.0, 1.0, greySigmaHI, greySigmaHeI, greySigmaHeII,
		           greyExcessEnergy, greyExcessEnergy, greyExcessEnergy, E, dustAbsorptionPerH(E) / referenceDustToGas } };
	}

	if (s.groupEdges.size() < 2)
		throw std::runtime_error("frequencyGroups needs at least two edges (eV)");
	for (size_t i = 1; i < s.groupEdges.size(); i++)
		if (s.groupEdges[i] <= s.groupEdges[i - 1])
			throw std::runtime_error("frequencyGroups edges must increase");
	if (s.groupEdges.front() < thresholdHI - 1e-3)
		std::cout << "Groups below 13.6 eV carry non-ionising photons, absorbed only by dust; lumTotal stays the "
		             "ionising photon rate." << std::endl;

	const PhotonSpectrum spectrum(s);
	const int nPerGroup = 4000;   // midpoint-rule bins in ln E per group (no samples exactly on the edges)

	std::vector<FrequencyGroup> groups;
	double totalPhotons = 0.0, ionisingPhotons = 0.0;

	for (size_t g = 0; g + 1 < s.groupEdges.size(); g++) {
		const double E0 = s.groupEdges[g], E1 = s.groupEdges[g + 1];
		const double dlnE = std::log(E1 / E0) / nPerGroup;

		double N = 0.0, NsHI = 0.0, NsHeI = 0.0, NsHeII = 0.0, NE = 0.0, NsDust = 0.0;
		double NsEHI = 0.0, NsEHeI = 0.0, NsEHeII = 0.0;   // sigma-weighted excess energy, for photoheating
		for (int i = 0; i < nPerGroup; i++) {
			const double E = E0 * std::exp((i + 0.5) * dlnE);
			const double w = dlnE * E * spectrum.dNdE(E);   // dN = E dN/dE dlnE
			N      += w;
			NE     += w * E;
			NsDust += w * dustAbsorptionPerH(E);
			const double sHI = crossSectionHI(E), sHeI = crossSectionHeI(E), sHeII = crossSectionHeII(E);
			NsHI    += w * sHI;
			NsHeI   += w * sHeI;
			NsHeII  += w * sHeII;
			NsEHI   += w * sHI   * (E - thresholdHI);
			NsEHeI  += w * sHeI  * (E - thresholdHeI);
			NsEHeII += w * sHeII * (E - thresholdHeII);
		}

		for (double th : { thresholdHI, thresholdHeI, thresholdHeII })
			if (th > E0 * (1.0 + 1e-3) && th < E1 * (1.0 - 1e-3))
				std::cout << "Warning: group " << g << " (" << E0 << " - " << E1 << " eV) contains the " << th
				          << " eV threshold; consider putting a group edge there." << std::endl;

		// Excess energy per absorption is weighted by sigma * photons (absorption-weighted), as appropriate
		// for the energy deposited by the photons a species actually absorbs.
		groups.push_back({ E0, E1, N, (N > 0) ? NsHI / N : 0.0, (N > 0) ? NsHeI / N : 0.0, (N > 0) ? NsHeII / N : 0.0,
		                   (NsHI > 0) ? NsEHI / NsHI : 0.0, (NsHeI > 0) ? NsEHeI / NsHeI : 0.0,
		                   (NsHeII > 0) ? NsEHeII / NsHeII : 0.0,
		                   (N > 0) ? NE / N : 0.5 * (E0 + E1), (N > 0) ? NsDust / N / referenceDustToGas : 0.0 });
		totalPhotons += N;
		if (E0 >= thresholdHI * (1.0 - 1e-6))
			ionisingPhotons += N;
	}

	if (totalPhotons <= 0.0)
		throw std::runtime_error("The spectrum has no photons in the frequency groups");
	// Fractions relative to the ionising photons, so lumTotal keeps meaning the ionising photon rate
	const double norm = (ionisingPhotons > 0.0) ? ionisingPhotons : totalPhotons;
	if (ionisingPhotons <= 0.0)
		std::cout << "No ionising groups: lumTotal is the total photon rate in the groups." << std::endl;
	for (auto& grp : groups)
		grp.photonFraction /= norm;

	return groups;
}

void Spectrum::printGroups(const std::vector<FrequencyGroup>& groups) {
	if (groups.size() == 1 && groups[0].Emax == 0.0) {
		std::cout << "Single grey frequency group: sigma_HI = " << groups[0].sigmaHI << ", sigma_HeI = "
		          << groups[0].sigmaHeI << ", sigma_HeII = " << groups[0].sigmaHeII << " cm^2, heating per absorption "
		          << groups[0].excessEnergyHI << " eV" << std::endl;
		return;
	}
	std::cout << "Frequency groups (photon-weighted cross-sections in cm^2):" << std::endl;
	std::cout << std::scientific << std::setprecision(3);
	for (size_t g = 0; g < groups.size(); g++)
		std::cout << "  group " << g << ": " << groups[g].Emin << " - " << groups[g].Emax << " eV, photon fraction "
		          << groups[g].photonFraction << ", sigma_HI " << groups[g].sigmaHI << ", sigma_HeI "
		          << groups[g].sigmaHeI << ", sigma_HeII " << groups[g].sigmaHeII << std::endl
		          << "           mean photon energy " << groups[g].meanEnergy << " eV, dust absorption per H "
		          << groups[g].sigmaDust * referenceDustToGas << " cm^2 at dust-to-gas 0.01" << std::endl
		          << "           heating per absorption [eV]: HI " << groups[g].excessEnergyHI << ", HeI "
		          << groups[g].excessEnergyHeI << ", HeII " << groups[g].excessEnergyHeII << std::endl;
	std::cout << std::defaultfloat;
}
