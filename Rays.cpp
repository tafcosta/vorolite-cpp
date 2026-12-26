#include <limits>
/*
 * Rays.cpp
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#include "common_includes.h"
#include "Rays.h"
#include "Mesh.h"

Rays::Rays(const std::vector<FrequencyGroup>& groups, double dustAbsorptionOpacity, double maxRadius, int64_t Nside,
           Mesh& mesh, Source& source)
	: mesh(mesh), source(source), groups(groups), nGroups(static_cast<int>(groups.size())),
	  dustAbsorptionOpacity(dustAbsorptionOpacity), maxRadius(maxRadius), Nside(Nside)
{
	if (nGroups < 1 || nGroups > maxGroups)
		throw std::runtime_error("Number of frequency groups must be between 1 and " + std::to_string(maxGroups));

	// Cross-sections per unit gas mass, in internal units, so that tau = sigma_int * (density * length)_int
	const double perMassToInternal = mesh.unitMass / (mesh.unitLength * mesh.unitLength);
	for (const auto& g : groups) {
		sigmaHI_int.push_back(  g.sigmaHI   / mesh.protonMass         * perMassToInternal);
		sigmaHeI_int.push_back( g.sigmaHeI  / (4.0 * mesh.protonMass) * perMassToInternal);
		sigmaHeII_int.push_back(g.sigmaHeII / (4.0 * mesh.protonMass) * perMassToInternal);
	}
	dustAbsorptionOpacity_inInternalUnits = dustAbsorptionOpacity * perMassToInternal;
	for (const auto& g : groups) {
		// per H nucleus -> per unit gas mass: one H nucleus per (proton mass / hydrogen mass fraction) of gas
		sigmaDust_int.push_back(g.sigmaDust / (mesh.protonMass / mesh.xHydrogen) * perMassToInternal);
		meanEnergy_erg.push_back(g.meanEnergy * 1.602176634e-12);
		groupIonising.push_back((g.Emax == 0.0 || g.Emin >= Spectrum::thresholdHI * (1.0 - 1e-6)) ? 1 : 0);
	}
	if (mesh.hasDust) {
		mesh.nDustGroups = nGroups;
		mesh.cellDustAbsorbedPowerGroup.assign(static_cast<size_t>(mesh.numCells) * nGroups, 0.0);
	}
	if (mesh.hasDust && dustAbsorptionOpacity > 0.0)
		std::cout << "Note: dust comes from the snapshot's dust-to-gas ratio; dustAbsorptionOpacity is ignored." << std::endl;

	const double eV = 1.602176634e-12;
	for (const auto& g : groups) {
		excessEnergy_erg.push_back(g.excessEnergyHI   * eV);
		excessEnergy_erg.push_back(g.excessEnergyHeI  * eV);
		excessEnergy_erg.push_back(g.excessEnergyHeII * eV);
	}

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
	insideDomain = std::vector<char>(nRays, 1);
	flagRay      = std::vector<char>(nRays, 0);
	consecutiveRelocations = std::vector<unsigned char>(nRays, 0);

	initializeDirections();
	assignToHealpix(Nside);

	rayPosition = std::vector<std::vector<double>>(nRays, std::vector<double>(3, 0.0));
	initializePositions();

	distanceTravelled = std::vector<double>(nRays, 0.0);
	carriedDistance   = std::vector<double>(nRays, 0.0);
	finalLuminosity   = std::vector<double>(nRays, 0.0);

	rayPath = std::vector<std::vector<PathEntry>>(nRays);
}

void Rays::setNumRays(){
	nRays = mesh.numCells;
}

// One ray per cell, aimed from the centre of the source's host cell at that cell's centre.
// The host cell itself gets no ray (it would have no direction), and it is skipped from here on.
void Rays::initializeDirections() {
	const std::array<double, 3>& origin = mesh.cellCoordinates[startCell];

	for (int iRay = 0; iRay < nRays; ++iRay) {
		if (rayTargetCell[iRay] == startCell) {
			insideDomain[iRay] = false;
			continue;
		}

		const std::array<double, 3>& cellPos = mesh.cellCoordinates[rayTargetCell[iRay]];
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
		// No face ahead. Usually the last overshoot left the ray just on the far side of a face, so it already
		// sits in a neighbour: relocate it there and carry on. Stop only if that fails repeatedly.
		const int host = mesh.findHostCellID(rayPosition[iRay], iCell)[0];
		if (host != iCell && consecutiveRelocations[iRay] < maxConsecutiveRelocations) {
			flagRay[iRay] |= flagRelocated;
			++consecutiveRelocations[iRay];
			return host;
		}
		insideDomain[iRay] = false;
		flagRay[iRay] |= flagStopped;
		return -1;
	}
	consecutiveRelocations[iRay] = 0;

	// Segment of the ray inside iCell: from where it entered (including any overshoot carried over)
	// to the exit face, cut at maxRadius.
	const double segmentStart = distanceTravelled[iRay] - carriedDistance[iRay];
	double segmentEnd = distanceTravelled[iRay] + distanceToExit;
	const bool reachedMaxRadius = (segmentEnd >= maxRadius);
	if (reachedMaxRadius) {
		segmentEnd = maxRadius;
		distanceToExit = std::max(0.0, maxRadius - distanceTravelled[iRay]);
	}

	rayPath[iRay].push_back({ std::max(0.0, segmentEnd - segmentStart) * mesh.getDensity(iCell),
	                          static_cast<float>(segmentEnd), iCell });
	#pragma omp atomic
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
	flagRay[iRay] |= flagOvershoot;
	return overshoot;
}

int Rays::modifyExitCellIfOnInterface(int iCell, int iRay, int exitCell, double distanceToExit, bool verbose){
	if (exitCell == -1)
		return exitCell;

	const std::array<double, 3>& cellPos = mesh.cellCoordinates[iCell];
	std::vector<double> normalVector(3, 0.0);
	std::vector<double> pointOnInterface(3, 0.0);
	std::vector<double> positionTmp(3, 0.0);

	for (int i = 0; i < 3; i++)
		positionTmp[i] = rayPosition[iRay][i] + rayDirection[iRay][i] * distanceToExit;

	const int targetCell = mesh.findHostCellID(positionTmp, exitCell)[0];

	if (targetCell != exitCell && targetCell != iCell) {
		flagRay[iRay] |= flagInterface;
		if (verbose)
			std::cout << "Interface issue: iCell = " << iCell << ", exitCell = " << exitCell
			          << ", wants to be in cell = " << targetCell << std::endl;

		for (int neighbour : mesh.neighbourList[iCell]) {
			const std::array<double, 3>& neighbourPos = mesh.cellCoordinates[neighbour];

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
	const std::array<double, 3>& cellPos = mesh.cellCoordinates[iCell];
	std::vector<double> normalVector(3, 0.0);
	std::vector<double> pointOnInterface(3, 0.0);

	for (int neighbour : mesh.neighbourList[iCell]) {
		const std::array<double, 3>& neighbourPos = mesh.cellCoordinates[neighbour];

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

	// HI column out to maxRadius along each ray, for the current ionisation state, in cm^-2
	const double toCgs = mesh.unitMass / (mesh.unitLength * mesh.unitLength) / mesh.protonMass;
	std::vector<double> columnHI(nRays, 0.0);
	for (int i = 0; i < nRays; ++i)
		for (const PathEntry& e : rayPath[i])
			columnHI[i] += e.column * mesh.xHydrogen * (1.0 - mesh.getHIIFraction(e.cell)) * toCgs;

	outputFile << std::left
	           << std::setw(8)  << "Ray"
	           << std::setw(10) << "Theta"
	           << std::setw(10) << "Phi"
	           << std::setw(15) << "N_HI[cm^-2]"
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
		           << std::setw(6)  << static_cast<int>(flagRay[i])
		           << std::setw(10) << rayTargetCell[i]
		           << std::endl;
	}

	std::cout << "Ray properties have been written to '" << ofileName << "'" << std::endl;
}

// Let the source shine only into two opposite cones about an axis. Inside them it is as bright as an isotropic source
// of the same luminosity; rays outside carry no light and are not traced, which saves their time and memory.
void Rays::limitToCones(double halfAngle, const std::vector<double>& axis){
	const double norm = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
	if (halfAngle <= 0.0 || halfAngle > 90.0 || norm <= 0.0)
		throw std::runtime_error("coneHalfAngle must be between 0 and 90 degrees, and coneAxis not zero");
	const double cosLimit = std::cos(halfAngle * std::acos(-1.0) / 180.0);
	int nLit = 0;
	double fraction = 0.0;
	for (int i = 0; i < nRays; ++i) {
		const auto& d = rayDirection[i];
		const double mu = std::abs(d[0] * axis[0] + d[1] * axis[1] + d[2] * axis[2]) / norm;
		if (mu < cosLimit) {
			insideDomain[i] = false;
			rayWeight[i] = 0.0;
		} else if (insideDomain[i]) {
			++nLit;
			fraction += rayWeight[i];
		}
	}
	std::cout << "Light cones: half-angle " << halfAngle << " degrees, " << nLit << " of " << nRays << " rays, "
	          << fraction << " of the isotropic luminosity" << std::endl;
}

void Rays::calculateRays(){
	// Rays are independent; the only shared write is cellVisitsByRay (atomic).
	#pragma omp parallel for schedule(dynamic, 64)
	for (int iRay = 0; iRay < nRays; iRay++) {
		int iCell = startCell;
		while (insideDomain[iRay])
			iCell = travelToNextCell(iCell, iRay, false);
		rayPath[iRay].shrink_to_fit();   // drop the growth slack (up to 2x) now the ray is complete
	}

	int64_t nFlag[4] = {0, 0, 0, 0};
	for (char f : flagRay)
		for (int b = 0; b < 4; ++b)
			if (f & (1 << b))
				++nFlag[b];
	std::cout << "Ray walk: " << nRays << " rays; interface ambiguities resolved on " << nFlag[0]
	          << ", overshoot failures on " << nFlag[1] << ", relocated after losing the exit face " << nFlag[3]
	          << ", stopped early " << nFlag[2] << std::endl;
	if (nFlag[2] > 0)
		std::cout << "Warning: " << nFlag[2] << " rays stopped before maxRadius; cells behind them get no light "
		          << "from those rays (see 'stopped' in the photon budget)." << std::endl;

	flattenPaths();
}

void Rays::flattenPaths(){
	int64_t nEntries = 0;
	for (const auto& rp : rayPath)
		nEntries += static_cast<int64_t>(rp.size());

	cellOpacity.assign(static_cast<size_t>(mesh.numCells) * nGroups, 0.0);
	cellShare.assign(static_cast<size_t>(mesh.numCells) * nGroups * 3, 0.0);

	const double mb = nEntries * sizeof(PathEntry) / 1048576.0;
	std::cout << "Ray paths: " << nEntries << " cell crossings (" << std::fixed << std::setprecision(1)
	          << static_cast<double>(nEntries) / std::max(nRays, 1) << " per ray, " << mb << " MB)" << std::defaultfloat
	          << std::endl;
}

// 1 - exp(-tau): a short series for small tau (relative error < tau^4/120 < 1e-14), and 1 - exp(-tau)
// otherwise (relative error ~1e-16/tau < 1e-13). Both are cheaper than expm1, which dominated the sweep.
static inline double absorbedFraction(double tau) {
	if (tau < 1e-3)
		return tau * (1.0 - tau * (0.5 - tau * (1.0 / 6.0 - tau * (1.0 / 24.0))));
	return 1.0 - std::exp(-tau);
}

// Photon-conserving transfer along every ray, in three passes:
//   1. per cell and group: opacity per unit column, and how absorptions are shared between HI, HeI, HeII and dust;
//   2. per ray: attenuate the photon rate of every group along the path, adding what enters and what is absorbed
//      to per-thread, per-cell sums (these fit in cache, unlike per-crossing arrays);
//   3. per cell: add the per-thread sums in thread order and split absorptions between absorbers.
// Rays are split statically between threads, so results are reproducible for a given thread count
// (and differ only at round-off level between thread counts).
// Luminosity and the light-travel condition are evaluated at the middle of the step.
//
// By default the photon rates along a ray are those of a ray in equilibrium with the current source and the current
// gas, cut off at c t. With photonsInFlight, pass 2 follows the photons themselves instead (sweepInFlight).

// Packets for the photons in flight: as many per ray as fit between the source and the end of the ray.
void Rays::setUpPackets(double dtime){
	packetStep = speedOfLight * dtime / mesh.unitVelocity;
	packets.resize(nRays);
	size_t total = 0;
	for (int i = 0; i < nRays; i++) {
		const double length = rayPath[i].empty() ? 0.0 : rayPath[i].back().distance;
		total += (static_cast<size_t>(length / packetStep + 0.5) + 2) * nGroups;
	}
	std::cout << "Photons in flight: light moves " << packetStep << " (internal length units) per step; packets take "
	          << std::fixed << std::setprecision(1) << total * sizeof(float) / 1048576.0 << " MB" << std::defaultfloat << std::endl;
	#pragma omp parallel for schedule(static)
	for (int i = 0; i < nRays; i++) {
		const double length = rayPath[i].empty() ? 0.0 : rayPath[i].back().distance;
		packets[i].assign((static_cast<size_t>(length / packetStep + 0.5) + 2) * nGroups, 0.0f);
	}
}

// One step of a ray with photons in flight. The photons emitted in step s leave at its middle, so in step n they
// cover the stretch [(n-s-1/2), (n-s+1/2)] c dt from the source ([0, 1/2] c dt in the step they are emitted). These
// stretches tile the ray, so walking along it once moves every packet by c dt through the gas in its way.
// A packet's photons are either absorbed, kept, or counted in finalLuminosity when they reach the end of the ray.
// Only the corrector pass (commit) moves the packets; the predictor leaves them where they were.
void Rays::sweepInFlight(int iRay, bool commit, std::vector<double>& incoming, std::vector<double>& absorbed,
                         double& absorbedSum, double& leftSum){
	const int G = nGroups;
	const std::vector<PathEntry>& rp = rayPath[iRay];
	std::vector<float>& store = packets[iRay];
	const int64_t nSlots = static_cast<int64_t>(store.size()) / G;
	const int64_t step = static_cast<int64_t>(emittedLuminosity.size()) - 1;   // the current step

	finalLuminosity[iRay] = 0.0;
	if (rp.empty())
		return;

	double Ndot[maxGroups], scale[maxGroups];
	int64_t age = -1;            // age of the packet being followed, in steps
	float* slot = nullptr;
	bool alive = false;          // the packet has photons left
	double packetEnd = 0.0;      // where the packet's stretch ends

	auto save = [&]() {
		if (commit && alive)
			for (int g = 0; g < G; g++)
				slot[g] = static_cast<float>(Ndot[g] / scale[g]);
	};
	auto next = [&]() {
		save();
		++age;
		packetEnd = (age + 0.5) * packetStep;
		alive = false;
		if (age > step)
			return;
		slot = &store[((step - age) % nSlots) * G];
		const double L = emittedLuminosity[step - age] * rayWeight[iRay];
		if (age == 0 && commit)
			std::fill(slot, slot + G, 1.0f);
		if (L <= 0.0)
			return;
		double total = 0.0;
		for (int g = 0; g < G; g++) {
			const double f = (age == 0) ? 1.0 : slot[g];
			scale[g] = L * groups[g].photonFraction;
			Ndot[g]  = scale[g] * f;
			total   += Ndot[g];
			if (scale[g] <= 0.0)
				scale[g] = 1.0;
		}
		alive = total > 0.0;
	};

	next();
	double position = 0.0;
	for (size_t k = 0; k < rp.size() && age <= step; k++) {
		const PathEntry& e = rp[k];
		const double cellStart = position, cellEnd = std::max(static_cast<double>(e.distance), position);
		const double columnPerLength = (cellEnd > cellStart) ? e.column / (cellEnd - cellStart) : 0.0;
		const size_t cg = static_cast<size_t>(e.cell) * G;

		if (alive)   // the photons that cross the face into this cell during the step
			for (int g = 0; g < G; g++)
				if (groupIonising[g])
					incoming[e.cell] += Ndot[g];

		while (age <= step) {
			const double end = std::min(cellEnd, packetEnd);
			if (alive && end > position) {
				const double column = columnPerLength * (end - position);
				for (int g = 0; g < G; g++) {
					const double Nabs = absorbedFraction(cellOpacity[cg + g] * column) * Ndot[g];
					absorbed[cg + g] += Nabs;
					absorbedSum += Nabs;
					Ndot[g] -= Nabs;
					if (Ndot[g] < negligibleFraction * scale[g]) {   // far below round-off; avoids denormal numbers
						absorbed[cg + g] += Ndot[g];
						absorbedSum += Ndot[g];
						Ndot[g] = 0.0;
					}
				}
			}
			position = end;
			if (packetEnd > cellEnd)
				break;
			next();
		}
		position = cellEnd;
	}

	// The packet that crosses the end of the ray in this step leaves
	if (age <= step) {
		if (alive)
			for (int g = 0; g < G; g++) {
				leftSum += Ndot[g];
				if (groupIonising[g])
					finalLuminosity[iRay] += Ndot[g];
				Ndot[g] = 0.0;
			}
		save();
	}
}

// Photons (all groups) emitted but not yet absorbed or gone, summed from the packets
double Rays::photonsNowInFlight() const {
	const int64_t nSteps = static_cast<int64_t>(emittedLuminosity.size());
	double sum = 0.0;
	#pragma omp parallel for reduction(+:sum) schedule(static)
	for (int i = 0; i < static_cast<int>(packets.size()); i++) {
		const int64_t nSlots = static_cast<int64_t>(packets[i].size()) / nGroups;
		if (rayPath[i].empty())
			continue;
		for (int64_t s = std::max<int64_t>(0, nSteps - nSlots); s < nSteps; s++)
			for (int g = 0; g < nGroups; g++)
				sum += emittedLuminosity[s] * rayWeight[i] * groups[g].photonFraction * packets[i][(s % nSlots) * nGroups + g];
	}
	return sum * packetStep * mesh.unitVelocity / speedOfLight * mesh.unitLength / mesh.unitVelocity;
}

void Rays::doRadiativeTransfer(double time, double dtime, bool useAverageXH){
	const int numCells = mesh.numCells;
	const int G = nGroups;

	#pragma omp parallel for schedule(static)
	for (int c = 0; c < numCells; c++) {
		const double xHII = std::clamp(useAverageXH ? mesh.xH_pred[c] : mesh.xH_old[c], 0.0, 1.0);
		const double yHe  = std::clamp(useAverageXH ? mesh.yHe_pred[c] : mesh.yHe_old[c], 0.0, 1.0);
		const double zHe  = std::clamp(useAverageXH ? mesh.zHe_pred[c] : mesh.zHe_old[c], 0.0, 1.0 - yHe);

		const double fHI   = mesh.xHydrogen * (1.0 - xHII);
		const double fHeI  = mesh.yHelium   * (1.0 - yHe - zHe);
		const double fHeII = mesh.yHelium   * yHe;
		const double dustToGas = mesh.hasDust ? mesh.cellDustToGas[c] : 0.0;

		for (int g = 0; g < G; g++) {
			const double kHI   = sigmaHI_int[g]   * fHI;
			const double kHeI  = sigmaHeI_int[g]  * fHeI;
			const double kHeII = sigmaHeII_int[g] * fHeII;
			const double kDust = mesh.hasDust ? sigmaDust_int[g] * dustToGas : dustAbsorptionOpacity_inInternalUnits;
			const double k     = kHI + kHeI + kHeII + kDust;

			const size_t cg = static_cast<size_t>(c) * G + g;
			cellOpacity[cg]       = k;
			cellShare[cg * 3 + 0] = (k > 0.0) ? kHI   / k : 0.0;
			cellShare[cg * 3 + 1] = (k > 0.0) ? kHeI  / k : 0.0;
			cellShare[cg * 3 + 2] = (k > 0.0) ? kHeII / k : 0.0;
		}
	}

	const double tMid = time + 0.5 * dtime;
	const double luminosity = source.getLuminosity(tMid);
	const double lightTravelDistance = lightTravel ? speedOfLight * tMid / mesh.unitVelocity   // internal length units
	                                               : std::numeric_limits<double>::infinity();

	if (photonsInFlight) {
		if (packets.empty())
			setUpPackets(dtime);
		if (!useAverageXH)   // predictor: a new step starts, with a new packet on every ray
			emittedLuminosity.push_back(luminosity);
	}

	int nThreads = 1;
#ifdef _OPENMP
	nThreads = omp_get_max_threads();
#endif
	if (static_cast<int>(threadIncoming.size()) != nThreads) {
		threadIncoming.assign(nThreads, std::vector<double>(numCells, 0.0));
		threadAbsorbed.assign(nThreads, std::vector<double>(static_cast<size_t>(numCells) * G, 0.0));
	}

	double dIon = 0.0, dNon = 0.0, dPow = 0.0;
	double absorbedSum = 0.0, leftSum = 0.0;
	double nonIonisingFraction = 0.0;
	for (int g = 0; g < G; g++)
		if (!groupIonising[g])
			nonIonisingFraction += groups[g].photonFraction;
	sourceNonIonising = luminosity * nonIonisingFraction;

	#pragma omp parallel num_threads(nThreads)
	{
		int tid = 0;
#ifdef _OPENMP
		tid = omp_get_thread_num();
#endif
		std::vector<double>& incoming = threadIncoming[tid];
		std::vector<double>& absorbed = threadAbsorbed[tid];
		std::fill(incoming.begin(), incoming.end(), 0.0);
		std::fill(absorbed.begin(), absorbed.end(), 0.0);

		double Ndot[maxGroups];
		double ionMask[maxGroups];
		for (int g = 0; g < G; g++)
			ionMask[g] = groupIonising[g] ? 1.0 : 0.0;

		#pragma omp for schedule(static) reduction(+:absorbedSum, leftSum)
		for (int iRay = 0; iRay < nRays; iRay++) {
			if (photonsInFlight) {
				sweepInFlight(iRay, useAverageXH, incoming, absorbed, absorbedSum, leftSum);
				continue;
			}
			double NdotTotal = luminosity * rayWeight[iRay];
			const double NdotNegligible = negligibleFraction * NdotTotal;
			double Nion = 0.0;   // ionising part of the photon rate
			for (int g = 0; g < G; g++) {
				Ndot[g] = NdotTotal * groups[g].photonFraction;
				Nion += ionMask[g] * Ndot[g];
			}

			const std::vector<PathEntry>& rp = rayPath[iRay];
			const size_t end = rp.size();
			size_t k = 0;

			for (; k < end; k++) {
				const PathEntry& e = rp[k];
				if (NdotTotal <= NdotNegligible || e.distance > lightTravelDistance)
					break;

				const size_t cg = static_cast<size_t>(e.cell) * G;
				incoming[e.cell] += Nion;   // ionising photons only, as before non-ionising groups existed
				NdotTotal = 0.0;
				double NionNext = 0.0;
				for (int g = 0; g < G; g++) {
					const double Nabs = absorbedFraction(cellOpacity[cg + g] * e.column) * Ndot[g];
					absorbed[cg + g] += Nabs;
					Ndot[g] -= Nabs;
					NdotTotal += Ndot[g];
					NionNext  += ionMask[g] * Ndot[g];
				}
				Nion = NionNext;
			}
			finalLuminosity[iRay] = (k < end) ? 0.0 : Nion;
		}

		#pragma omp for schedule(static) reduction(+:dIon, dNon, dPow)
		for (int c = 0; c < numCells; c++) {
			double inc = 0.0;
			for (int t = 0; t < nThreads; t++)
				inc += threadIncoming[t][c];

			double absHI = 0.0, absHeI = 0.0, absHeII = 0.0, heating = 0.0, dustPower = 0.0;
			for (int g = 0; g < G; g++) {
				const size_t cg = static_cast<size_t>(c) * G + g;
				double abs = 0.0;
				for (int t = 0; t < nThreads; t++)
					abs += threadAbsorbed[t][cg];
				const double aHI = abs * cellShare[cg * 3 + 0], aHeI = abs * cellShare[cg * 3 + 1], aHeII = abs * cellShare[cg * 3 + 2];
				absHI   += aHI;
				absHeI  += aHeI;
				absHeII += aHeII;
				heating += aHI * excessEnergy_erg[3 * g] + aHeI * excessEnergy_erg[3 * g + 1] + aHeII * excessEnergy_erg[3 * g + 2];
				const double aDust = std::max(abs - aHI - aHeI - aHeII, 0.0);
				dustPower += aDust * meanEnergy_erg[g];
				if (mesh.hasDust)
					mesh.cellDustAbsorbedPowerGroup[cg] = aDust * meanEnergy_erg[g];
				(groupIonising[g] ? dIon : dNon) += aDust;
			}
			mesh.cellPhotoheatingRate[c] = heating;
			mesh.cellDustAbsorbedPower[c] = dustPower;
			dPow += dustPower;

			mesh.cellIncomingPhotonRate[c] = inc;
			mesh.setPhotonAbsorptionRateHI(c,   absHI);
			mesh.setPhotonAbsorptionRateHeI(c,  absHeI);
			mesh.setPhotonAbsorptionRateHeII(c, absHeII);
		}
	}
	if (photonsInFlight && useAverageXH) {
		const double dt = dtime * mesh.unitLength / mesh.unitVelocity;   // s
		double weights = 0.0, fractions = 0.0;
		for (int i = 0; i < nRays; i++)
			if (!rayPath[i].empty())
				weights += rayWeight[i];
		for (const auto& g : groups)
			fractions += g.photonFraction;
		photonsEmitted  += luminosity * weights * fractions * dt;
		photonsAbsorbed += absorbedSum * dt;
		photonsLeft     += leftSum * dt;
	}
	dustAbsorbedIonising = dIon;
	dustAbsorbedNonIonising = dNon;
	dustAbsorbedPower = dPow;
}
