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

class Rays {
public:
	Rays(double ionisationCrossSectionHI, double ionisationCrossSectionHeI, double ionisationCrossSectionHeII,
	     double dustAbsorptionOpacity, double maxRadius, int64_t Nside, Mesh& mesh, Source& source);
	virtual ~Rays() = default;

	Mesh& mesh;
	Source& source;

	double ionisationCrossSectionHI;
	double ionisationCrossSectionHeI;
	double ionisationCrossSectionHeII;
	double dustAbsorptionOpacity;      // cm^2 per gram of gas (dust-to-gas ratio folded in)

	double ionisationCrossSectionHI_inInternalUnits;
	double ionisationCrossSectionHeI_inInternalUnits;
	double ionisationCrossSectionHeII_inInternalUnits;
	double dustAbsorptionOpacity_inInternalUnits;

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
	std::vector<char> flagRay;

	static constexpr double speedOfLight = 2.99792458e10;  // cm/s

	void calculateRays();
	void doRadiativeTransfer(double time, double dtime, bool useAverageXH);
	void outputResults(const std::string& ofileName);

protected:
	// Per-ray path lists, only used while the rays are being traced; flattened into path* afterwards.
	std::vector<std::vector<int>>    visitedCells;
	std::vector<std::vector<double>> visitedCellColumn;
	std::vector<std::vector<double>> visitedCellDistance;

	// Work arrays for each transfer sweep
	std::vector<std::vector<double>> threadIncoming;   // per-thread sums over rays, per cell
	std::vector<std::vector<double>> threadAbsorbed;
	std::vector<double> cellOpacity;     // total optical depth per unit column, per cell
	std::vector<double> cellShareHI, cellShareHeI, cellShareHeII;  // share of absorptions per absorber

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
