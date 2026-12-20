/*
 * Rays.h
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#ifndef RAYS_H_
#define RAYS_H_

#include "Mesh.h"
#include "Source.h"
#include "Spectrum.h"

class Rays {
public:
	Rays(const std::vector<FrequencyGroup>& groups, double dustAbsorptionOpacity, double maxRadius, int64_t Nside,
	     Mesh& mesh, Source& source);
	virtual ~Rays() = default;

	Mesh& mesh;
	Source& source;

	std::vector<FrequencyGroup> groups;
	int nGroups;
	static constexpr int maxGroups = 32;

	double dustAbsorptionOpacity;      // cm^2 per gram of gas (dust-to-gas ratio folded in), same in every group
	double dustAbsorptionOpacity_inInternalUnits;

	// Per-group cross-sections per unit gas mass in internal units: tau = sigma_int * (density * length)_int
	std::vector<double> sigmaHI_int, sigmaHeI_int, sigmaHeII_int;

	double maxRadius;
	int64_t Nside;
	int nRays;

	std::vector<double> sourcePosition;
	std::vector<double> phi, theta;

	std::vector<std::vector<double>> rayDirection;
	std::vector<std::vector<double>> rayPosition;

	std::vector<double> rayWeight;
	std::vector<double> distanceTravelled;
	std::vector<double> finalLuminosity;

	// Ray paths, stored flat: the entries of ray i are path[pathOffset[i] .. pathOffset[i+1]).
	// One entry per cell crossed by a ray, in order of increasing distance from the source.
	struct PathEntry {
		double column;     // path length * density inside the cell (internal units)
		float  distance;   // distance from the source to where the ray leaves the cell (internal units)
		int    cell;       // cell index
	};
	std::vector<int64_t>   pathOffset;
	std::vector<PathEntry> path;

	std::vector<char> insideDomain;      // char, not bool: written concurrently by threads
	// Bit flags per ray: what went wrong geometrically while it was walked through the mesh.
	enum RayFlag : char { flagInterface = 1, flagOvershoot = 2, flagStopped = 4, flagRelocated = 8 };
	std::vector<char> flagRay;
	std::vector<unsigned char> consecutiveRelocations;
	static constexpr int maxConsecutiveRelocations = 8;

	static constexpr double speedOfLight = 2.99792458e10;  // cm/s

	// Totals from the last transfer pass (photons/s and erg/s)
	double dustAbsorbedIonising = 0.0, dustAbsorbedNonIonising = 0.0, dustAbsorbedPower = 0.0;
	double sourceNonIonising = 0.0;   // non-ionising photon rate emitted at the last pass

	void calculateRays();
	void doRadiativeTransfer(double time, double dtime, bool useAverageXH);
	void outputResults(const std::string& ofileName);

protected:
	// Per-ray path lists, only used while the rays are being traced; flattened into path* afterwards.
	std::vector<std::vector<int>>    visitedCells;
	std::vector<std::vector<double>> visitedCellColumn;
	std::vector<std::vector<double>> visitedCellDistance;

	// Work arrays for each transfer sweep
	std::vector<std::vector<double>> threadIncoming;   // per-thread sums over rays: [cell] (all groups)
	std::vector<std::vector<double>> threadAbsorbed;   // per-thread sums over rays: [cell * nGroups + group]
	std::vector<double> cellOpacity;     // optical depth per unit column: [cell * nGroups + group]
	std::vector<double> cellShare;       // share of absorptions taken by HI, HeI, HeII: [(cell * nGroups + group) * 3 + absorber]
	std::vector<double> excessEnergy_erg;   // heating per absorption: [group * 3 + absorber], erg
	std::vector<double> sigmaDust_int;      // dust opacity per unit gas mass per unit dust-to-gas ratio, internal units
	std::vector<double> meanEnergy_erg;     // mean photon energy per group, erg
	std::vector<char>   groupIonising;      // 1 if the group is above 13.6 eV

	int startCell;
	std::vector<int> rayTargetCell;
	std::vector<double> carriedDistance;   // length already travelled inside the current cell (overshoot past the last face)

	int  travelToNextCell(int iCell, int iRay, bool verbose);
	void updateRayPosition(int iRay, double distance);
	void flattenPaths();
	int  findExitCellAndSetDistance(int iCell, int iRay, int& exitCell, double& distanceToExit, bool verbose);
	int  modifyExitCellIfOnInterface(int iCell, int iRay, int exitCell, double distanceToExit, bool verbose);
	double getOvershootDistance(int exitCell, int iRay, bool verbose);

private:
	void setNumRays();
	void initializeDirections();
	void initializePositions();
	void assignToHealpix(int64_t healpixNside);

	// A ray stops once its photon rate falls below this fraction of what it started with (far below round-off).
	static constexpr double negligibleFraction = 1e-20;

	double minTolerance = 1.e-7;
	int maxnIter = 100;
};

#endif /* RAYS_H_ */
