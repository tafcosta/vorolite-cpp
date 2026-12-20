/*
 * Mesh.h
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#ifndef MESH_H_
#define MESH_H_

#include "common_includes.h"
#include <array>

// How cell temperatures are set. They are not evolved by the radiation.
struct TemperatureSettings {
	// snapshot:  from the snapshot internal energy and its electron abundance, computed once (default)
	// constant:  constantTemperature in every cell
	// currentMu: internal energy with the current ionisation state (old behaviour: ionised gas cools)
	std::string mode = "snapshot";
	double constantTemperature = 1e4;       // K, for mode = constant
	double starFormingTemperature = 1e4;    // K, for cells with SFR > 0 (modes snapshot and currentMu)
	double meanMolecularWeight = 0.0;       // used if the snapshot has no ElectronAbundance; 0 = neutral gas
	double hydrogenMassFraction = 0.76;     // X; helium Y = 1 - X (X = 1: pure hydrogen, as in the Iliev et al. 2006 tests)

	// Thermal evolution (photoheating and primordial cooling); the modes above then set the initial temperature
	bool thermalEvolution = false;
	bool coolingBaseline = true;            // add each cell's initial cooling rate as constant background heating
	double minimumTemperature = 10.0;       // K

	// Initial ionisation state: "neutral" (H at 1e-10 or initHIIFile, He neutral) or "cie" (collisional
	// ionisation equilibrium at each cell's initial temperature, never below initHIIFile).
	// Empty = cie with thermal evolution, neutral without (the behaviour of earlier versions).
	std::string initialIonisation;
};

class Mesh {
public:
	Mesh(std::string fileMeshIndices, std::string snapshot, double maxRadius, std::vector<double> sourcePosition, bool cosmo,
	     const std::string& initHIIFile, const TemperatureSettings& temperatureSettings = TemperatureSettings(),
	     const std::string& dustField = "");
	virtual ~Mesh();

	const double boltzmannConstant = 1.380649e-16;
	const double protonMass = 1.673e-24;
	const double adiabaticIndex = 5./3;

	bool cosmo;
	int numCells;
	double boxSize;
	double maxRadius;
    std::vector<double> sourcePosition;

    double unitLength;
    double unitMass;
    double unitVelocity;
	double HubbleParam;
	double scaleFactor;

	double xHydrogen = 0.76;
	double yHelium   = 0.24;

    std::vector<int> cellVisitsByRay;

    std::vector<double> cellIncomingPhotonRate;
    std::vector<double> cellPhotoheatingRate;   // erg/s deposited by photoionisation in the last RT pass
	std::vector<double> cellSpecificInternalEnergy;
	std::vector<double> cellStarFormationRate;
	std::vector<double> cellElectronAbundance;   // n_e / n_H from the snapshot, if present
	bool hasElectronAbundance = false;
	std::string dustField;                       // snapshot field holding the dust-to-gas mass ratio ("" = none)
	bool hasDust = false;
	std::vector<double> cellDustToGas;           // dust-to-gas mass ratio per cell, if dustField is set
	std::vector<double> cellDustAbsorbedPower;   // erg/s absorbed by dust in the last RT pass
	std::vector<double> cellDustAbsorbedPowerGroup;   // the same per frequency group: [cell * nGroups + group]
	int nDustGroups = 0;

	TemperatureSettings temperatureSettings;
    std::vector<std::array<float, 3>> cellVelocities;
    std::vector<std::array<double, 3>> cellCoordinates;   // double: the ray walk builds faces from these

    // Ionisation state at the start of the step (old) and averaged over the step (pred), used by the RT passes
    std::vector<double> xH_old,  xH_pred;    // HII / H
    std::vector<double> yHe_old, yHe_pred;   // HeII / He
    std::vector<double> zHe_old, zHe_pred;   // HeIII / He

	std::vector<std::vector<int>> neighbourList;
	std::vector<int> findHostCellID(const std::vector<double>& target, int cellGuess);

	double getDistanceToCell(const std::vector<double>& target, int cellIndex);

	double getHIIFraction_init(int iCell);
	double getHIIFraction(int iCell);
	double getHeIIFraction(int iCell);
	double getHeIIIFraction(int iCell);

	double getMass(int iCell);
	double getDensity(int iCell);
	double getHNumberDensity_in_cgs(int iCell);
	double getHeNumberDensity_in_cgs(int iCell);
	double getVolume_in_cgs(int iCell);
	const std::array<double, 3>& getCoordinates(int iCell);

	double getMeanMolecularWeight(int iCell);
	double getSpecificInternalEnergy(int iCell);
	double getStarFormationRate(int iCell);
	double getTemperature_in_K(int iCell);
    double getIncomingPhotonRate(int iCell);

    double getPhotonAbsorptionRateHI(int iCell);
    double getPhotonAbsorptionRateHeI(int iCell);
    double getPhotonAbsorptionRateHeII(int iCell);

    void setPhotonAbsorptionRateHI(int iCell, double newValue);
    void setPhotonAbsorptionRateHeI(int iCell, double newValue);
    void setPhotonAbsorptionRateHeII(int iCell, double newValue);

	int getIndex(int iCell);

	void setHIIFraction(int iCell, double newValue);
	void setHeIIFraction(int iCell, double newValue);
	void setHeIIIFraction(int iCell, double newValue);

    void resetPhotons();

private:
	std::vector<int> cellIndices;
	std::vector<int64_t> cellIDs;   // ParticleIDs (read as 64-bit; snapshots may store 32- or 64-bit IDs)
    std::vector<double> cellMass;
    std::vector<double> cellDensity;

	std::vector<double> cellHIIFraction_init;
    std::vector<double> cellHIIFraction;
    std::vector<double> cellHeIIFraction;
    std::vector<double> cellHeIIIFraction;

    std::vector<double> cellTemperature;   // K (empty in mode currentMu); evolves if thermalEvolution is on

public:
    // Thermal evolution state (cgs), used only when thermalEvolution is on
    std::vector<double> cellInternalEnergy_cgs;   // erg/g
    std::vector<double> cellBackgroundHeating;    // erg/cm^3/s
    void setTemperature_in_K(int iCell, double T) { cellTemperature[iCell] = T; }
    double getDensity_in_cgs(int iCell) { return cellDensity[iCell] * unitMass / (unitLength * unitLength * unitLength); }
    double getRedshift() const { return cosmo ? 1.0 / scaleFactor - 1.0 : 0.0; }

private:

    std::vector<double> cellHNumberDensity_cgs;
    std::vector<double> cellHeNumberDensity_cgs;
    std::vector<double> cellVolume_cgs;

    std::vector<double> cellPhotonAbsorptionRateHI;
    std::vector<double> cellPhotonAbsorptionRateHeI;
    std::vector<double> cellPhotonAbsorptionRateHeII;

    void appendDensity(H5::H5File& file);
    void appendSpecificInternalEnergy(H5::H5File& file);
    void appendMass(H5::H5File& file);
    void appendIDs(H5::H5File& file);
    void appendCoordinates(H5::H5File& file);
    void appendVelocities(H5::H5File& file);
	void appendStarFormationRate(H5::H5File& file);
	void appendElectronAbundance(H5::H5File& file);
	void appendDustToGas(H5::H5File& file);
	void setTemperatures();
    void readHeader(H5::H5File& file);

	std::vector<std::vector<int>> readNeighbourList(const std::string& filename);

	void getNumCellsInRegion();
	void readSnapshot(const std::string& snapshotFile);
	double squaredDistance(const std::array<double, 3>& point1, const std::vector<double>& point2);

protected:
	std::string fileMeshIndices;
	std::string snapshot;

};

#endif /* MESH_H_ */
