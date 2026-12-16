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

	std::vector<double> columnHI;
	std::vector<double> columnDust;

	std::vector<double> rayWeight;
	std::vector<double> distanceTravelled;
	std::vector<double> finalLuminosity;

	// One entry per cell crossed by a ray, all three vectors share the same index:
	std::vector<std::vector<int>>    visitedCells;         // cell index
	std::vector<std::vector<double>> visitedCellColumn;    // path length * density inside that cell
	std::vector<std::vector<double>> visitedCellDistance;  // distance from the source to where the ray leaves that cell

	std::vector<bool> insideDomain;
	std::vector<bool> flagRay;

	static constexpr double speedOfLight = 2.99792458e10;  // cm/s

	void calculateRays();
	void doRadiativeTransfer(double time, double dtime, bool useAverageXH);
	void outputResults(const std::string& ofileName);

protected:
	int startCell;
	std::vector<int> rayTargetCell;
	std::vector<double> carriedDistance;   // length already travelled inside the current cell (overshoot past the last face)

	int  travelToNextCell(int iCell, int iRay, bool verbose);
	void updateRayPosition(int iRay, double distance);
	void updateColumnAndFlux(int iRay, double time, double dtime, bool useAverageXH);
	int  findExitCellAndSetDistance(int iCell, int iRay, int& exitCell, double& distanceToExit, bool verbose);
	int  modifyExitCellIfOnInterface(int iCell, int iRay, int exitCell, double distanceToExit, bool verbose);
	double getOvershootDistance(int exitCell, int iRay, bool verbose);
	bool hasLightReachedThisCell(double totalDistance, double time) const;

private:
	void setNumRays();
	void initializeDirections();
	void initializePositions();
	void assignToHealpix(int64_t healpixNside);

	double minTolerance = 1.e-7;
	int maxnIter = 100;
};

#endif /* RAYS_H_ */
