/*
 * Spectrum.h
 *
 * Frequency groups for multi-group radiative transfer: the source spectrum fixes the share of
 * ionising photons in each group, and photoionisation cross-sections are averaged over each group
 * weighted by photon number.
 */

#ifndef SPECTRUM_H_
#define SPECTRUM_H_

#include "common_includes.h"

struct FrequencyGroup {
	double Emin, Emax;        // eV
	double photonFraction;    // share of the source's ionising photon rate in this group
	double sigmaHI;           // photon-weighted mean cross-sections, cm^2
	double sigmaHeI;
	double sigmaHeII;
	double excessEnergyHI;    // mean photon energy above threshold per absorption, eV (sets photoheating)
	double excessEnergyHeI;
	double excessEnergyHeII;
	double meanEnergy;        // photon-weighted mean photon energy, eV (sets the power absorbed by dust)
	double sigmaDust;         // photon-weighted dust absorption cross-section per H nucleus, per unit
	                          // dust-to-gas mass ratio, cm^2 (multiply by the cell's dust-to-gas ratio)
};

struct SpectrumSettings {
	std::vector<double> groupEdges;     // eV, increasing; empty = single grey group
	std::string type = "powerlaw";      // powerlaw | blackbody | agn | file
	double spectralIndex = 1.5;         // L_nu ~ nu^-alpha (agn: above breakEnergy)
	double opticalSpectralIndex = 0.44; // agn: L_nu ~ nu^-alpha below breakEnergy
	double breakEnergy = 10.33;         // agn: eV (1200 A)
	double blackbodyTemperature = 1e5;  // K
	std::string spectrumFile;           // two columns: E [eV], L_nu [any units]
};

namespace Spectrum {

	constexpr double thresholdHI   = 13.598;   // eV
	constexpr double thresholdHeI  = 24.587;
	constexpr double thresholdHeII = 54.418;

	// Photoionisation cross-sections in cm^2 at photon energy E [eV] (Verner et al. 1996 fits); 0 below threshold.
	double crossSectionHI(double E);
	double crossSectionHeI(double E);
	double crossSectionHeII(double E);

	// Dust absorption cross-section per H nucleus at photon energy E [eV], for Milky-Way-like dust
	// (R_V = 3.1, dust-to-gas mass ratio 0.01): approximate extinction curve times (1 - albedo).
	double dustAbsorptionPerH(double E);
	constexpr double referenceDustToGas = 0.01;

	// Builds the groups from the settings. With no group edges, returns one grey group carrying all
	// photons with the given cross-sections (the behaviour of single-frequency runs).
	// Photon fractions are relative to the ionising photons (groups above 13.6 eV), so the source
	// luminosity (lumTotal) stays the ionising photon rate; groups below 13.6 eV carry extra photons,
	// absorbed only by dust.
	// greyExcessEnergy (eV) is the heating per absorption used for the grey group.
	std::vector<FrequencyGroup> buildGroups(const SpectrumSettings& settings,
	                                        double greySigmaHI, double greySigmaHeI, double greySigmaHeII,
	                                        double greyExcessEnergy = 0.0);

	void printGroups(const std::vector<FrequencyGroup>& groups);
}

#endif /* SPECTRUM_H_ */
