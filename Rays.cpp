/*
 * Rays.cpp
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#include "common_includes.h"
#include "Rays.h"
#include "Mesh.h"

Rays::Rays(double ionisationCrossSectionHI, double ionisationCrossSectionHeI, double ionisationCrossSectionHeII,
           double dustAbsorptionOpacity, double maxRadius, int64_t Nside, Mesh& mesh, Source& source)
	: mesh(mesh), source(source),
	  ionisationCrossSectionHI(ionisationCrossSectionHI),
	  ionisationCrossSectionHeI(ionisationCrossSectionHeI),
	  ionisationCrossSectionHeII(ionisationCrossSectionHeII),
	  dustAbsorptionOpacity(dustAbsorptionOpacity),
	  maxRadius(maxRadius), Nside(Nside)
{
	// Cross-sections per unit gas mass, in internal units, so that tau = sigma_int * (density * length)_int
	const double perMassToInternal = mesh.unitMass / (mesh.unitLength * mesh.unitLength);
	ionisationCrossSectionHI_inInternalUnits   = ionisationCrossSectionHI   / mesh.protonMass         * perMassToInternal;
	ionisationCrossSectionHeI_inInternalUnits  = ionisationCrossSectionHeI  / (4.0 * mesh.protonMass) * perMassToInternal;
	ionisationCrossSectionHeII_inInternalUnits = ionisationCrossSectionHeII / (4.0 * mesh.protonMass) * perMassToInternal;
	dustAbsorptionOpacity_inInternalUnits      = dustAbsorptionOpacity                                * perMassToInternal;

	sourcePosition = source.getPosition();
	startCell = mesh.findHostCellID(sourcePosition, -1)[0];
	std::cout << "Source host cell ID = " << startCell << std::endl;

	setNumRays();
	rayTargetCell = std::vector<int>(nRays);
	for (int iRay = 0; iRay < nRays; ++iRay)
		rayTargetCell[iRay] = iRay;

	rayDirection = std::vector<std::vector<double>>(nRays, std::vector<double>(3, 0.0));
	theta        = std::vector<double>(nRays, 0.0);
	phi          = std::vector<double>(nRays, 0.0);
	rayWeight    = std::vector<double>(nRays, 0.0);
	insideDomain = std::vector<bool>(nRays, true);
	flagRay      = std::vector<bool>(nRays, false);

	initializeDirections();
	assignToHealpix(Nside);

	rayPosition = std::vector<std::vector<double>>(nRays, std::vector<double>(3, 0.0));
	initializePositions();

	columnHI          = std::vector<double>(nRays, 0.0);
	columnDust        = std::vector<double>(nRays, 0.0);
	distanceTravelled = std::vector<double>(nRays, 0.0);
	carriedDistance   = std::vector<double>(nRays, 0.0);
	finalLuminosity   = std::vector<double>(nRays, 0.0);

	visitedCellColumn   = std::vector<std::vector<double>>(nRays);
	visitedCellDistance = std::vector<std::vector<double>>(nRays);
	visitedCells        = std::vector<std::vector<int>>(nRays);
}

void Rays::setNumRays(){
	nRays = mesh.numCells;
}

// One ray per cell, aimed from the centre of the source's host cell at that cell's centre.
// The host cell itself gets no ray (it would have no direction), and it is skipped from here on.
void Rays::initializeDirections() {
	const std::vector<float>& origin = mesh.cellCoordinates[startCell];

	for (int iRay = 0; iRay < nRays; ++iRay) {
		if (rayTargetCell[iRay] == startCell) {
			insideDomain[iRay] = false;
			continue;
		}

		const std::vector<float>& cellPos = mesh.cellCoordinates[rayTargetCell[iRay]];
		const double dx = cellPos[0] - origin[0];
		const double dy = cellPos[1] - origin[1];
		const double dz = cellPos[2] - origin[2];
		const double r  = std::sqrt(dx*dx + dy*dy + dz*dz);

		if (r > 0.) {
			rayDirection[iRay] = {dx / r, dy / r, dz / r};
			phi[iRay]   = std::atan2(dy, dx);
			theta[iRay] = std::acos(dz / r);
		} else {
			insideDomain[iRay] = false;   // coincident cell centres: no meaningful direction
		}
	}
}

// Each HEALPix pixel carries an equal share of the luminosity, split evenly between the rays inside it.
void Rays::assignToHealpix(int64_t healpixNside) {
	const int64_t nPix = nside2npix(healpixNside);
	std::vector<int> raysPerPixel(nPix, 0);
	std::vector<int64_t> rayToPixel(nRays, -1);

	for (int i = 0; i < nRays; ++i) {
		if (!insideDomain[i])
			continue;
		long iPix;
		ang2pix_ring(healpixNside, theta[i], phi[i], &iPix);
		rayToPixel[i] = static_cast<int64_t>(iPix);
		raysPerPixel[iPix]++;
	}

	const double pixelWeight = 1.0 / static_cast<double>(nPix);
	for (int i = 0; i < nRays; ++i)
		rayWeight[i] = (rayToPixel[i] < 0) ? 0.0 : pixelWeight / raysPerPixel[rayToPixel[i]];

	const int64_t emptyPixels = std::count(raysPerPixel.begin(), raysPerPixel.end(), 0);
	if (emptyPixels > 0)
		std::cout << "Warning: " << emptyPixels << " of " << nPix << " HEALPix pixels (Nside = " << healpixNside
		          << ") contain no rays, so " << 100.0 * emptyPixels / nPix
		          << "% of the source luminosity is not propagated. Lower Nside or use more cells." << std::endl;
}

void Rays::initializePositions() {
	for (int iRay = 0; iRay < nRays; ++iRay)
		for (int i = 0; i < 3; ++i)
			rayPosition[iRay][i] = mesh.cellCoordinates[startCell][i];

	std::cout << "Source position moved to the centre of its host cell: " << mesh.cellCoordinates[startCell][0] << " "
	          << mesh.cellCoordinates[startCell][1] << " " << mesh.cellCoordinates[startCell][2] << std::endl;
}

// Moves the ray through iCell and just into the next cell. Records one entry (cell, column, distance at exit)
// per crossed cell, and stops the ray exactly at maxRadius. Returns the next cell, or -1 once the ray is done.
int Rays::travelToNextCell(int iCell, int iRay, bool verbose){
	double distanceToExit = std::numeric_limits<double>::max();
	int exitCell = -1;

	if (verbose) {
		std::cout << "Host index = " << iCell << ", distance from ray to host centre = "
		          << mesh.getDistanceToCell(rayPosition[iRay], iCell) << "\n";
	}

	exitCell = findExitCellAndSetDistance(iCell, iRay, exitCell, distanceToExit, verbose);
	exitCell = modifyExitCellIfOnInterface(iCell, iRay, exitCell, distanceToExit, verbose);

	if (exitCell == -1) {
		std::cerr << "Ray " << iRay << ": no exit cell found from cell " << iCell
		          << ". You need a larger domain buffer size." << std::endl;
		insideDomain[iRay] = false;
		flagRay[iRay] = true;
		return -1;
	}

	if (distanceToExit < 1e-10)
		std::cerr << "Warning: distanceToExit = " << distanceToExit
		          << ". You seem to have ended up on an edge; how did you do that?!" << std::endl;

	// Segment of the ray inside iCell: from where it entered (including any overshoot carried over)
	// to the exit face, cut at maxRadius.
	const double segmentStart = distanceTravelled[iRay] - carriedDistance[iRay];
	double segmentEnd = distanceTravelled[iRay] + distanceToExit;
	const bool reachedMaxRadius = (segmentEnd >= maxRadius);
	if (reachedMaxRadius) {
		segmentEnd = maxRadius;
		distanceToExit = std::max(0.0, maxRadius - distanceTravelled[iRay]);
	}

	visitedCells[iRay].push_back(iCell);
	visitedCellColumn[iRay].push_back(std::max(0.0, segmentEnd - segmentStart) * mesh.getDensity(iCell));
	visitedCellDistance[iRay].push_back(segmentEnd);
	mesh.cellVisitsByRay[iCell] += 1;

	updateRayPosition(iRay, distanceToExit);
	distanceTravelled[iRay] += distanceToExit;
	carriedDistance[iRay] = 0.0;

	if (reachedMaxRadius) {
		distanceTravelled[iRay] = maxRadius;   // an earlier overshoot may have stepped just past it
		insideDomain[iRay] = false;
		return -1;
	}

	// Step a little past the face so the ray is unambiguously inside exitCell; that length counts towards exitCell.
	const double overshoot = getOvershootDistance(exitCell, iRay, verbose);
	updateRayPosition(iRay, overshoot);
	distanceTravelled[iRay] += overshoot;
	carriedDistance[iRay] = overshoot;

	if (verbose) {
		std::cout << "Ray position (after update) = " << rayPosition[iRay][0] << " " << rayPosition[iRay][1] << " "
		          << rayPosition[iRay][2] << ", next cell = " << exitCell << "\n";
	}

	return exitCell;
}

void Rays::updateRayPosition(int iRay, double distance){
	for (int i = 0; i < 3; i++)
		rayPosition[iRay][i] += rayDirection[iRay][i] * distance;
}

// Smallest step (halving from 1/10 of the distance to the cell centre) that puts the ray inside exitCell.
double Rays::getOvershootDistance(int exitCell, int iRay, bool verbose){
	std::vector<double> positionTmp(3, 0.0);
	double overshoot = mesh.getDistanceToCell(rayPosition[iRay], exitCell) / 10.0;

	for (int nIter = 0; nIter < maxnIter; ++nIter) {
		for (int i = 0; i < 3; i++)
			positionTmp[i] = rayPosition[iRay][i] + rayDirection[iRay][i] * overshoot;

		if (mesh.findHostCellID(positionTmp, exitCell)[0] == exitCell)
			return overshoot;

		overshoot /= 2.0;
	}

	if (verbose)
		std::cout << "Ray " << iRay << ": could not place the ray inside cell " << exitCell << "\n";
	flagRay[iRay] = true;
	return overshoot;
}

int Rays::modifyExitCellIfOnInterface(int iCell, int iRay, int exitCell, double distanceToExit, bool verbose){
	if (exitCell == -1)
		return exitCell;

	const std::vector<float>& cellPos = mesh.cellCoordinates[iCell];
	std::vector<double> normalVector(3, 0.0);
	std::vector<double> pointOnInterface(3, 0.0);
	std::vector<double> positionTmp(3, 0.0);

	for (int i = 0; i < 3; i++)
		positionTmp[i] = rayPosition[iRay][i] + rayDirection[iRay][i] * distanceToExit;

	const int targetCell = mesh.findHostCellID(positionTmp, exitCell)[0];

	if (targetCell != exitCell && targetCell != iCell) {
		flagRay[iRay] = true;
		if (verbose)
			std::cout << "Interface issue: iCell = " << iCell << ", exitCell = " << exitCell
			          << ", wants to be in cell = " << targetCell << std::endl;

		for (int neighbour : mesh.neighbourList[iCell]) {
			const std::vector<float>& neighbourPos = mesh.cellCoordinates[neighbour];

			for (int i = 0; i < 3; i++) {
				normalVector[i] = neighbourPos[i] - cellPos[i];
				pointOnInterface[i] = 0.5 * (cellPos[i] + neighbourPos[i]);
			}

			const double denominator = normalVector[0] * rayDirection[iRay][0] + normalVector[1] * rayDirection[iRay][1]
			                         + normalVector[2] * rayDirection[iRay][2];
			if (denominator <= 0.)
				continue;

			double distanceToExitTmp = normalVector[0] * (pointOnInterface[0] - rayPosition[iRay][0])
			                         + normalVector[1] * (pointOnInterface[1] - rayPosition[iRay][1])
			                         + normalVector[2] * (pointOnInterface[2] - rayPosition[iRay][2]);
			distanceToExitTmp /= denominator;

			if (verbose)
				std::cout << "cell index = " << neighbour << ", distance = " << distanceToExitTmp << std::endl;

			if ((distanceToExitTmp < 0) && (distanceToExitTmp > -minTolerance))
				exitCell = neighbour;
			else if ((neighbour == targetCell) && (std::fabs(distanceToExitTmp - distanceToExit) < minTolerance))
				exitCell = neighbour;
		}
	}

	return exitCell;
}

int Rays::findExitCellAndSetDistance(int iCell, int iRay, int& exitCell, double& distanceToExit, bool verbose){
	const std::vector<float>& cellPos = mesh.cellCoordinates[iCell];
	std::vector<double> normalVector(3, 0.0);
	std::vector<double> pointOnInterface(3, 0.0);

	for (int neighbour : mesh.neighbourList[iCell]) {
		const std::vector<float>& neighbourPos = mesh.cellCoordinates[neighbour];

		for (int i = 0; i < 3; i++) {
			normalVector[i] = neighbourPos[i] - cellPos[i];
			pointOnInterface[i] = 0.5 * (cellPos[i] + neighbourPos[i]);
		}

		const double denominator = normalVector[0] * rayDirection[iRay][0] + normalVector[1] * rayDirection[iRay][1]
		                         + normalVector[2] * rayDirection[iRay][2];
		if (denominator <= 0.)
			continue;

		double distanceToExitTmp = normalVector[0] * (pointOnInterface[0] - rayPosition[iRay][0])
		                         + normalVector[1] * (pointOnInterface[1] - rayPosition[iRay][1])
		                         + normalVector[2] * (pointOnInterface[2] - rayPosition[iRay][2]);
		distanceToExitTmp /= denominator;

		if (verbose)
			std::cout << std::scientific << std::setprecision(12) << "Neighbour " << neighbour
			          << ": distance = " << distanceToExitTmp << ", denominator = " << denominator << "\n";

		if ((distanceToExitTmp <= distanceToExit) && (distanceToExitTmp > 0)) {
			distanceToExit = distanceToExitTmp;
			exitCell = neighbour;
		}
	}

	return exitCell;
}

void Rays::outputResults(const std::string& ofileName) {
	std::ofstream outputFile(ofileName);

	if (!outputFile.is_open()) {
		std::cerr << "Error opening file for output: " << ofileName << std::endl;
		return;
	}

	outputFile << std::left
	           << std::setw(8)  << "Ray"
	           << std::setw(10) << "Theta"
	           << std::setw(10) << "Phi"
	           << std::setw(15) << "Column"
	           << std::setw(15) << "Distance"
	           << std::setw(6)  << "Flag"
	           << std::setw(10) << "Target"
	           << std::endl;

	for (int i = 0; i < nRays; ++i) {
		outputFile << std::left
		           << std::setw(8)  << i
		           << std::setw(10) << std::fixed << std::setprecision(3) << theta[i]
		           << std::setw(10) << std::fixed << std::setprecision(3) << phi[i]
		           << std::setw(15) << std::scientific << std::setprecision(6) << columnHI[i]
		           << std::setw(15) << std::fixed << std::setprecision(6) << distanceTravelled[i]
		           << std::setw(6)  << flagRay[i]
		           << std::setw(10) << rayTargetCell[i]
		           << std::endl;
	}

	std::cout << "Ray properties have been written to '" << ofileName << "'" << std::endl;
}

// Photon-conserving transfer along one ray. Luminosity and the light-travel condition are evaluated
// at the middle of the step.
void Rays::updateColumnAndFlux(int iRay, double time, double dtime, bool useAverageXH){
	const double tMid = time + 0.5 * dtime;
	double Ndot = source.getLuminosity(tMid) * rayWeight[iRay];

	for (size_t i = 0; i < visitedCells[iRay].size(); i++) {
		if (Ndot <= 0.0 || !hasLightReachedThisCell(visitedCellDistance[iRay][i], tMid)) {
			Ndot = 0.0;
			break;
		}

		const int iCell = visitedCells[iRay][i];

		double xHII = useAverageXH ? mesh.xH_pred[iCell] : mesh.xH_old[iCell];
		xHII = std::clamp(xHII, 0.0, 1.0);

		const double yHe       = mesh.getHeIIFraction(iCell);
		const double zHe       = mesh.getHeIIIFraction(iCell);
		const double neutralHe = 1.0 - yHe - zHe;

		const double dColumnHI   = visitedCellColumn[iRay][i] * mesh.xHydrogen * (1.0 - xHII);
		const double dColumnHeI  = visitedCellColumn[iRay][i] * mesh.yHelium   * neutralHe;
		const double dColumnHeII = visitedCellColumn[iRay][i] * mesh.yHelium   * yHe;
		const double dColumnDust = visitedCellColumn[iRay][i];   // total gas column; dust-to-gas ratio is in the opacity

		const double tauHI   = ionisationCrossSectionHI_inInternalUnits   * dColumnHI;
		const double tauHeI  = ionisationCrossSectionHeI_inInternalUnits  * dColumnHeI;
		const double tauHeII = ionisationCrossSectionHeII_inInternalUnits * dColumnHeII;
		const double tauDust = dustAbsorptionOpacity_inInternalUnits      * dColumnDust;

		const double dtau = tauHI + tauHeI + tauHeII + tauDust;
		const double fractionAbsorbed = -std::expm1(-dtau);
		const double Nabs = fractionAbsorbed * Ndot;

		// Absorbed photons are shared between absorbers in proportion to their optical depth.
		if (dtau > 0.0) {
			mesh.setPhotonAbsorptionRateHI(iCell,   mesh.getPhotonAbsorptionRateHI(iCell)   + Nabs * tauHI   / dtau);
			mesh.setPhotonAbsorptionRateHeI(iCell,  mesh.getPhotonAbsorptionRateHeI(iCell)  + Nabs * tauHeI  / dtau);
			mesh.setPhotonAbsorptionRateHeII(iCell, mesh.getPhotonAbsorptionRateHeII(iCell) + Nabs * tauHeII / dtau);
		}
		mesh.cellIncomingPhotonRate[iCell] += Ndot;

		columnHI[iRay]   += dColumnHI;
		columnDust[iRay] += dColumnDust;

		Ndot -= Nabs;
	}

	finalLuminosity[iRay] = Ndot;
}

bool Rays::hasLightReachedThisCell(double totalDistance, double time) const {
	const double lightTravelDistance_in_cgs = speedOfLight * time * mesh.unitLength / mesh.unitVelocity;
	return lightTravelDistance_in_cgs >= totalDistance * mesh.unitLength;
}

void Rays::calculateRays(){
	for (int iRay = 0; iRay < nRays; iRay++) {
		int iCell = startCell;
		while (insideDomain[iRay])
			iCell = travelToNextCell(iCell, iRay, false);
	}

	const int nFlagged = std::count(flagRay.begin(), flagRay.end(), true);
	if (nFlagged > 0)
		std::cout << "Warning: " << nFlagged << " of " << nRays
		          << " rays were flagged (no exit cell, interface ambiguity or overshoot failure)." << std::endl;
}

void Rays::doRadiativeTransfer(double time, double dtime, bool useAverageXH){
	for (int iRay = 0; iRay < nRays; iRay++) {
		columnHI[iRay]   = 0.;
		columnDust[iRay] = 0.;
		updateColumnAndFlux(iRay, time, dtime, useAverageXH);
	}
}
