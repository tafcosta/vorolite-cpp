/*
 * Mesh.cpp
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#include "common_includes.h"
#include "Mesh.h"
#include "MeshFile.h"

Mesh::Mesh(std::string fileMeshIndices, std::string snapshot, double maxRadius, std::vector<double> sourcePosition, bool cosmo,
           const std::string& initHIIFile, const TemperatureSettings& temperatureSettings, const std::string& dustField)
	: cosmo(cosmo), maxRadius(maxRadius), sourcePosition(sourcePosition), temperatureSettings(temperatureSettings),
	  fileMeshIndices(fileMeshIndices), snapshot(snapshot) {
    this->dustField = dustField;
    xHydrogen = temperatureSettings.hydrogenMassFraction;
    yHelium   = 1.0 - xHydrogen;

    readSnapshot(snapshot);

    for (int dim = 0; dim < 3; ++dim) {
        this->sourcePosition[dim] *= scaleFactor / HubbleParam;
    }
    this->maxRadius *= scaleFactor / HubbleParam;

    for (int iCell = 0; iCell < numCells; ++iCell) {
        cellDensity[iCell] *= 1.0 / (scaleFactor * scaleFactor * scaleFactor) * HubbleParam * HubbleParam;
        cellMass[iCell] *= 1.0 / HubbleParam;

        for (int dim = 0; dim < 3; ++dim) {
            cellCoordinates[iCell][dim] *= scaleFactor / HubbleParam;
        }
    }

    getNumCellsInRegion();

	cellVisitsByRay.resize(numCells, 0);
    cellIncomingPhotonRate.resize(numCells, 0.0);
    cellPhotoheatingRate.resize(numCells, 0.0);
    cellDustAbsorbedPower.resize(numCells, 0.0);

    cellPhotonAbsorptionRateHI.resize(numCells, 0.0);
    cellPhotonAbsorptionRateHeI.resize(numCells, 0.0);
    cellPhotonAbsorptionRateHeII.resize(numCells, 0.0);

    cellHIIFraction.resize(numCells, 1.e-10);
    cellHIIFraction_init.resize(numCells, 1.e-10);
    if (!initHIIFile.empty()) {
        std::unordered_map<long long, double> xhiiById;
        xhiiById.reserve(numCells);

        std::ifstream inFile(initHIIFile);
        if (!inFile.is_open()) {
            std::cerr << "Unable to open initHIIFile: " << initHIIFile << std::endl;
        } else {
            std::string line;
            while (std::getline(inFile, line)) {
                if (line.empty() || line[0] == '#') {
                    continue;
                }
                std::stringstream ss(line);
                long long cellId = 0;
                int snapIndex = 0;
                double xHII = 0.0;
                if (!(ss >> cellId >> snapIndex >> xHII)) {
                    continue;
                }
                xhiiById[cellId] = xHII;
            }
        }

        int matched = 0;
        for (int iCell = 0; iCell < numCells; ++iCell) {
            auto it = xhiiById.find(static_cast<long long>(cellIDs[iCell]));
            if (it != xhiiById.end()) {
                double xHII = it->second;
                if (xHII <= 0.0) xHII = 1.e-10;
                if (xHII > 1.0) xHII = 1.0;
                cellHIIFraction[iCell] = xHII;
                cellHIIFraction_init[iCell] = xHII;
                ++matched;
            }
        }
        double minX = 1.0;
        double maxX = 0.0;
        for (int iCell = 0; iCell < numCells; ++iCell) {
            if (cellHIIFraction[iCell] < minX) minX = cellHIIFraction[iCell];
            if (cellHIIFraction[iCell] > maxX) maxX = cellHIIFraction[iCell];
        }
        std::cout << "Initialized HII fraction from " << initHIIFile
                  << " (matched " << matched << " / " << numCells << ")"
                  << " min=" << minX << " max=" << maxX << std::endl;
    }
	cellHeIIFraction.resize(numCells, 0.0);
	cellHeIIIFraction.resize(numCells, 0.0);

    xH_old.resize(numCells, 0.0);
    xH_pred.resize(numCells, 0.0);
    yHe_old.resize(numCells, 0.0);
    yHe_pred.resize(numCells, 0.0);
    zHe_old.resize(numCells, 0.0);
    zHe_pred.resize(numCells, 0.0);

	// Quantities that do not change during the run, cached per cell
	const double densityToNumber = unitMass / (unitLength * unitLength * unitLength) / protonMass;
	cellHNumberDensity_cgs.resize(numCells);
	cellHeNumberDensity_cgs.resize(numCells);
	cellVolume_cgs.resize(numCells);
	for (int iCell = 0; iCell < numCells; ++iCell) {
		cellHNumberDensity_cgs[iCell]  = xHydrogen * cellDensity[iCell] * densityToNumber;
		cellHeNumberDensity_cgs[iCell] = yHelium   * cellDensity[iCell] * densityToNumber / 4.0;
		cellVolume_cgs[iCell]          = cellMass[iCell] / cellDensity[iCell] * unitLength * unitLength * unitLength;
	}

	setTemperatures();

	neighbourList = readNeighbourList(fileMeshIndices);
}

void Mesh::setTemperatures() {
	const TemperatureSettings& ts = temperatureSettings;
	if (ts.mode != "snapshot" && ts.mode != "constant" && ts.mode != "currentMu")
		throw std::runtime_error("Unknown temperatureMode '" + ts.mode + "' (use snapshot, constant or currentMu)");

	if (ts.thermalEvolution && ts.mode == "currentMu")
		throw std::runtime_error("thermalEvolution needs temperatureMode = snapshot or constant (for the initial temperature)");

	if (ts.mode == "currentMu") {
		std::cout << "Temperature: internal energy with the current ionisation state (ionised gas cools as it ionises); "
		          << "star-forming cells at " << ts.starFormingTemperature << " K" << std::endl;
		return;
	}

	cellTemperature.resize(numCells);

	if (ts.mode == "constant") {
		std::fill(cellTemperature.begin(), cellTemperature.end(), ts.constantTemperature);
		std::cout << "Temperature: constant " << ts.constantTemperature << " K in every cell" << std::endl;
		return;
	}

	// mode == snapshot: mu from the snapshot's electron abundance (as in Arepo), or a given / neutral value
	const double muNeutral = 4.0 / (1.0 + 3.0 * xHydrogen);
	const double muFallback = (ts.meanMolecularWeight > 0.0) ? ts.meanMolecularWeight : muNeutral;
	const double uToT = unitVelocity * unitVelocity * (adiabaticIndex - 1.0) * protonMass / boltzmannConstant;

	int nStarForming = 0;
	for (int iCell = 0; iCell < numCells; ++iCell) {
		if (cellStarFormationRate[iCell] > 0.0) {
			cellTemperature[iCell] = ts.starFormingTemperature;
			++nStarForming;
			continue;
		}
		const double mu = hasElectronAbundance
		                ? 4.0 / (1.0 + 3.0 * xHydrogen + 4.0 * xHydrogen * cellElectronAbundance[iCell])
		                : muFallback;
		cellTemperature[iCell] = cellSpecificInternalEnergy[iCell] * uToT * mu;
	}

	std::vector<double> sorted(cellTemperature);
	std::sort(sorted.begin(), sorted.end());
	std::cout << "Temperature: fixed from the snapshot internal energy, "
	          << (hasElectronAbundance ? std::string("mean molecular weight from ElectronAbundance")
	                                   : "mean molecular weight " + std::to_string(muFallback)
	                                     + (ts.meanMolecularWeight > 0.0 ? " (given)" : " (neutral; snapshot has no ElectronAbundance)"))
	          << "; " << nStarForming << " star-forming cells at " << ts.starFormingTemperature << " K" << std::endl;
	if (!sorted.empty())
		std::cout << "  T [K]: min " << sorted.front() << ", median " << sorted[sorted.size() / 2]
		          << ", max " << sorted.back() << std::endl;
}

double Mesh::getMass(int iCell){
	return cellMass[iCell];
}

double Mesh::getDensity(int iCell){
	return cellDensity[iCell];
}

double Mesh::getSpecificInternalEnergy(int iCell){
	return cellSpecificInternalEnergy[iCell];
}

double Mesh::getStarFormationRate(int iCell){
	return cellStarFormationRate[iCell];
}

double Mesh::getHNumberDensity_in_cgs(int iCell){
	return cellHNumberDensity_cgs[iCell];
}

double Mesh::getHeNumberDensity_in_cgs(int iCell) {
	return cellHeNumberDensity_cgs[iCell];
}

double Mesh::getVolume_in_cgs(int iCell) {
	return cellVolume_cgs[iCell];
}

double Mesh::getMeanMolecularWeight(int iCell){
    double xHII = getHIIFraction(iCell);
    double yHeII = getHeIIFraction(iCell);
    double zHeIII = getHeIIIFraction(iCell);

    double muInv = xHydrogen * (1.0 + xHII) + (yHelium / 4.0) * (1.0 + yHeII + 2.0 * zHeIII);
    return 1.0 / muInv;
}

double Mesh::getTemperature_in_K(int iCell){
    if (!cellTemperature.empty())
        return cellTemperature[iCell];

    // mode currentMu: recomputed from the current ionisation state
    if (getStarFormationRate(iCell) > 0.0)
        return temperatureSettings.starFormingTemperature;
    return getSpecificInternalEnergy(iCell) * unitVelocity * unitVelocity * (adiabaticIndex - 1.0)
         * getMeanMolecularWeight(iCell) * protonMass / boltzmannConstant;
}

double Mesh::getIncomingPhotonRate(int iCell){
	return cellIncomingPhotonRate[iCell];
}

double Mesh::getPhotonAbsorptionRateHI(int iCell){
	return cellPhotonAbsorptionRateHI[iCell];
}

double Mesh::getPhotonAbsorptionRateHeI(int iCell){
	return cellPhotonAbsorptionRateHeI[iCell];
}

double Mesh::getPhotonAbsorptionRateHeII(int iCell){
	return cellPhotonAbsorptionRateHeII[iCell];
}

double Mesh::getHIIFraction_init(int iCell){
    return cellHIIFraction_init[iCell];
}

double Mesh::getHIIFraction(int iCell){
	return cellHIIFraction[iCell];
}

double Mesh::getHeIIFraction(int iCell){
	return cellHeIIFraction[iCell];
}

double Mesh::getHeIIIFraction(int iCell){
	return cellHeIIIFraction[iCell];
}

const std::array<double, 3>& Mesh::getCoordinates(int iCell){
	return cellCoordinates[iCell];
}

int Mesh::getIndex(int iCell){
	return cellIndices[iCell];
}

void Mesh::setPhotonAbsorptionRateHI(int iCell, double newValue){
	cellPhotonAbsorptionRateHI[iCell] = newValue;
}

void Mesh::setPhotonAbsorptionRateHeI(int iCell, double newValue){
	cellPhotonAbsorptionRateHeI[iCell] = newValue;
}

void Mesh::setPhotonAbsorptionRateHeII(int iCell, double newValue){
	cellPhotonAbsorptionRateHeII[iCell] = newValue;
}

void Mesh::setHIIFraction(int iCell, double newValue){
	cellHIIFraction[iCell] = newValue;
}

void Mesh::setHeIIFraction(int iCell, double newValue){
	cellHeIIFraction[iCell] = newValue;
}

void Mesh::setHeIIIFraction(int iCell, double newValue){
	cellHeIIIFraction[iCell] = newValue;
}

void Mesh::getNumCellsInRegion(){
    std::vector<std::array<double, 3>> filteredCoordinates;
    std::vector<std::array<float, 3>> filteredVelocities;
    std::vector<double> filteredDensity;
    std::vector<double> filteredSpecificInternalEnergy;
    std::vector<double> filteredMasses;
    std::vector<double> filteredStarFormationRate;
    std::vector<double> filteredElectronAbundance;
    std::vector<double> filteredDustToGas;
    std::vector<int64_t> filteredIDs;
    std::vector<int> filteredCellIndices;

	int startCell = findHostCellID(sourcePosition, -1)[0];

	for(int iCell = 0; iCell < numCells; iCell++){
		const std::array<double, 3>& cellPos = cellCoordinates[iCell];
        double dx = cellPos[0] - cellCoordinates[startCell][0];
        double dy = cellPos[1] - cellCoordinates[startCell][1];
        double dz = cellPos[2] - cellCoordinates[startCell][2];
        double rDistance = std::sqrt(dx*dx + dy*dy + dz*dz);

		if(rDistance <= 1.2 * maxRadius){
            filteredCoordinates.push_back(cellCoordinates[iCell]);
            filteredVelocities.push_back(cellVelocities[iCell]);
            filteredDensity.push_back(cellDensity[iCell]);
            filteredSpecificInternalEnergy.push_back(cellSpecificInternalEnergy[iCell]);
            filteredMasses.push_back(cellMass[iCell]);
            filteredStarFormationRate.push_back(cellStarFormationRate[iCell]);
            if (hasElectronAbundance)
                filteredElectronAbundance.push_back(cellElectronAbundance[iCell]);
            if (hasDust)
                filteredDustToGas.push_back(cellDustToGas[iCell]);
            filteredIDs.push_back(cellIDs[iCell]);
            filteredCellIndices.push_back(cellIndices[iCell]);
		}
	}

    cellCoordinates = std::move(filteredCoordinates);
    cellVelocities = std::move(filteredVelocities);
    cellDensity = std::move(filteredDensity);
    cellSpecificInternalEnergy = std::move(filteredSpecificInternalEnergy);
    cellIDs = std::move(filteredIDs);
    cellIndices = std::move(filteredCellIndices);
    cellMass = std::move(filteredMasses);
    cellStarFormationRate = std::move(filteredStarFormationRate);
    cellElectronAbundance = std::move(filteredElectronAbundance);
    cellDustToGas = std::move(filteredDustToGas);

    numCells = cellDensity.size();

    std::cout << "Reduced to " << numCells << " cells within maxRadius = " << maxRadius << std::endl;
}

void Mesh::resetPhotons(){
    for(int iCell = 0; iCell < numCells; iCell++){
        cellIncomingPhotonRate[iCell] = 0.;
        cellPhotonAbsorptionRateHI[iCell] = 0.;
        cellPhotonAbsorptionRateHeI[iCell] = 0.;
        cellPhotonAbsorptionRateHeII[iCell] = 0.;
    }
}



void Mesh::readSnapshot(const std::string& snapshotFile) {
    try {
        H5::H5File file(snapshotFile, H5F_ACC_RDONLY);
        readHeader(file);

        if (!cosmo) {
            scaleFactor = 1.0;
            HubbleParam = 1.0;
        }

        std::cout << "Using cosmology: scaleFactor: " << scaleFactor << "; HubbleParam: " << HubbleParam << std::endl;

        appendDensity(file);
        appendSpecificInternalEnergy(file);
        appendMass(file);
        appendIDs(file);
        appendCoordinates(file);
        appendVelocities(file);
        appendStarFormationRate(file);
        appendElectronAbundance(file);
        appendDustToGas(file);

        numCells = cellDensity.size();
        cellIndices.resize(numCells);
        std::iota(cellIndices.begin(), cellIndices.end(), 0);

        std::cout << "Done reading snapshot: " << snapshotFile << std::endl;
        std::cout << "Total number of cells: " << numCells << std::endl;

    } catch (H5::Exception& e) {
        throw std::runtime_error("HDF5 error while reading " + snapshotFile + ": " + e.getDetailMsg());
    }
}

void Mesh::readHeader(H5::H5File& file) {
    H5::Group headerGroup = file.openGroup("/Header");

    headerGroup.openAttribute("BoxSize").read(H5::PredType::NATIVE_DOUBLE, &boxSize);
    headerGroup.openAttribute("UnitLength_in_cm").read(H5::PredType::NATIVE_DOUBLE, &unitLength);
    headerGroup.openAttribute("UnitMass_in_g").read(H5::PredType::NATIVE_DOUBLE, &unitMass);
    headerGroup.openAttribute("UnitVelocity_in_cm_per_s").read(H5::PredType::NATIVE_DOUBLE, &unitVelocity);
    headerGroup.openAttribute("HubbleParam").read(H5::PredType::NATIVE_DOUBLE, &HubbleParam);
    headerGroup.openAttribute("Time").read(H5::PredType::NATIVE_DOUBLE, &scaleFactor);
}


// Reads the Voronoi face list written by Arepo and builds the neighbour list of the cells kept in the region.
// The layout (32- or 64-bit IDs) is detected from the start of the file. The file is streamed, so the
// whole-box face list never has to fit in memory.
std::vector<std::vector<int>> Mesh::readNeighbourList(const std::string& filename) {
    std::unordered_map<int64_t, int> cellIDToIndex;
    cellIDToIndex.reserve(2 * cellIDs.size());
    for (size_t i = 0; i < cellIDs.size(); ++i)
        cellIDToIndex[cellIDs[i]] = static_cast<int>(i);

    {
        std::ifstream test(filename, std::ios::binary);
        if (!test)
            throw std::runtime_error("Cannot open Voronoi mesh file: " + filename);
    }
    const FaceFileLayout layout = detectFaceFileLayout(filename);
    std::cout << "Voronoi mesh file " << filename << ": " << layout.headerBytes << "-byte header, "
              << 8 * layout.idBytes << "-bit cell IDs" << std::endl;

    std::ifstream file;
    std::vector<char> streamBuffer(1 << 22);
    file.rdbuf()->pubsetbuf(streamBuffer.data(), streamBuffer.size());
    file.open(filename, std::ios::binary);
    file.ignore(layout.headerBytes);

    std::vector<std::vector<int>> neighbours(numCells);
    int64_t nFaces = 0, nKept = 0;
    char header[20];
    const std::streamsize headerSize = 2 * layout.idBytes + 4;

    while (file.read(header, headerSize)) {
        ++nFaces;
        int32_t nv;
        std::memcpy(&nv, header + 2 * layout.idBytes, 4);
        file.ignore(static_cast<std::streamsize>(nv) * sizeof(int32_t));   // skip vertices

        const auto it1 = cellIDToIndex.find(readId(header, layout.idBytes));
        if (it1 == cellIDToIndex.end()) continue;
        const auto it2 = cellIDToIndex.find(readId(header + layout.idBytes, layout.idBytes));
        if (it2 == cellIDToIndex.end()) continue;

        neighbours[it1->second].push_back(it2->second);
        neighbours[it2->second].push_back(it1->second);
        ++nKept;
    }

    int fewNeighbours = 0;
    for (auto& list : neighbours) {   // a face can appear more than once
        std::sort(list.begin(), list.end());
        list.erase(std::unique(list.begin(), list.end()), list.end());
        if (list.size() < 4)
            ++fewNeighbours;
    }

    std::cout << "Collected " << nFaces << " faces, " << nKept << " between cells in the region" << std::endl;
    if (nKept == 0)
        throw std::runtime_error("No faces in " + filename + " connect cells of the snapshot region: "
                                 "is it the mesh file for this snapshot?");
    if (fewNeighbours > 0.01 * numCells)
        std::cout << "Warning: " << fewNeighbours << " of " << numCells << " cells have fewer than 4 neighbours. "
                  << "The mesh file may not belong to this snapshot." << std::endl;
    return neighbours;
}

double Mesh::squaredDistance(const std::array<double, 3>& point1, const std::vector<double>& point2) {
    double dist = 0.0;
    for (size_t i = 0; i < 3; ++i) {
        dist += (point1[i] - point2[i]) * (point1[i] - point2[i]);
    }
    return dist;
}

std::vector<int> Mesh::findHostCellID(const std::vector<double>& target, int cellGuess) {
    // Searches cellGuess and its neighbours, or every cell if cellGuess == -1.
    // Returns all cells tied (to 1e-10) for the smallest distance.
    std::vector<int> closestCells;
    double minDistance = std::numeric_limits<double>::infinity();

    auto consider = [&](int iCell) {
        const double distance = squaredDistance(cellCoordinates[iCell], target);
        if (std::fabs(distance - minDistance) < 1.e-10) {
            closestCells.push_back(iCell);
        } else if (distance < minDistance) {
            closestCells.assign(1, iCell);
            minDistance = distance;
        }
    };

    if (cellGuess != -1) {
        consider(cellGuess);
        for (int neighbour : neighbourList[cellGuess])
            consider(neighbour);
    } else {
        for (int iCell = 0; iCell < numCells; ++iCell)
            consider(iCell);
    }

    return closestCells;
}


double Mesh::getDistanceToCell(const std::vector<double>& target, int cellIndex) {
    return sqrt(squaredDistance(cellCoordinates[cellIndex], target));

}

void Mesh::appendDensity(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/Density");
    H5::DataSpace space = dataset.getSpace();

    hsize_t numElements;
    space.getSimpleExtentDims(&numElements);

    std::vector<double> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);
    cellDensity.insert(cellDensity.end(), buffer.begin(), buffer.end());
}

void Mesh::appendSpecificInternalEnergy(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/InternalEnergy");
    H5::DataSpace space = dataset.getSpace();

    hsize_t numElements;
    space.getSimpleExtentDims(&numElements);

    std::vector<double> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);
    cellSpecificInternalEnergy.insert(cellSpecificInternalEnergy.end(), buffer.begin(), buffer.end());
}

void Mesh::appendMass(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/Masses");
    H5::DataSpace space = dataset.getSpace();

    hsize_t numElements;
    space.getSimpleExtentDims(&numElements);

    std::vector<double> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);
    cellMass.insert(cellMass.end(), buffer.begin(), buffer.end());
}

void Mesh::appendIDs(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/ParticleIDs");
    H5::DataSpace space = dataset.getSpace();

    hsize_t numElements;
    space.getSimpleExtentDims(&numElements);

    std::vector<int64_t> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_INT64);   // HDF5 converts 32-bit or unsigned IDs
    cellIDs.insert(cellIDs.end(), buffer.begin(), buffer.end());
}

void Mesh::appendCoordinates(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/Coordinates");
    H5::DataSpace space = dataset.getSpace();

    hsize_t dims[2];
    space.getSimpleExtentDims(dims);

    // Read in double whatever the file stores: positions rounded to float (~1e-6 kpc at 10 kpc) misplace
    // the faces of the smallest cells, and rays then lose their way.
    std::vector<double> buffer(dims[0] * dims[1]);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);

    for (hsize_t i = 0; i < dims[0]; ++i)
        cellCoordinates.push_back({buffer[3 * i], buffer[3 * i + 1], buffer[3 * i + 2]});
}

void Mesh::appendVelocities(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/Velocities");
    H5::DataSpace space = dataset.getSpace();

    hsize_t dims[2];
    space.getSimpleExtentDims(dims);

    std::vector<float> buffer(dims[0] * dims[1]);
    dataset.read(buffer.data(), H5::PredType::NATIVE_FLOAT);

    for (hsize_t i = 0; i < dims[0]; ++i)
        cellVelocities.push_back({buffer[3 * i], buffer[3 * i + 1], buffer[3 * i + 2]});
}

// Optional: Arepo writes ElectronAbundance (n_e / n_H) when cooling is on.
void Mesh::appendElectronAbundance(H5::H5File& file) {
    if (H5Lexists(file.getId(), "/PartType0", H5P_DEFAULT) <= 0 ||
        H5Lexists(file.getId(), "/PartType0/ElectronAbundance", H5P_DEFAULT) <= 0) {
        hasElectronAbundance = false;
        return;
    }
    H5::DataSet dataset = file.openDataSet("/PartType0/ElectronAbundance");
    H5::DataSpace space = dataset.getSpace();

    hsize_t numElements;
    space.getSimpleExtentDims(&numElements);

    std::vector<double> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);
    cellElectronAbundance.insert(cellElectronAbundance.end(), buffer.begin(), buffer.end());
    hasElectronAbundance = true;
}

// Optional: dust-to-gas mass ratio per cell from the field named by dustField (e.g. DGR).
void Mesh::appendDustToGas(H5::H5File& file) {
    if (dustField.empty())
        return;
    const std::string path = "/PartType0/" + dustField;
    if (H5Lexists(file.getId(), path.c_str(), H5P_DEFAULT) <= 0)
        throw std::runtime_error("dustField '" + dustField + "' is not in the snapshot (looked for " + path + ")");
    H5::DataSet dataset = file.openDataSet(path);
    hsize_t numElements;
    dataset.getSpace().getSimpleExtentDims(&numElements);
    std::vector<double> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);
    for (double& d : buffer)
        d = std::max(d, 0.0);
    cellDustToGas.insert(cellDustToGas.end(), buffer.begin(), buffer.end());
    hasDust = true;
    std::cout << "Dust-to-gas ratio from " << path << std::endl;
}

void Mesh::appendStarFormationRate(H5::H5File& file) {
    if (H5Lexists(file.getId(), "/PartType0/StarFormationRate", H5P_DEFAULT) <= 0) {
        hsize_t n = 0;
        file.openDataSet("/PartType0/Density").getSpace().getSimpleExtentDims(&n);
        cellStarFormationRate.insert(cellStarFormationRate.end(), n, 0.0);
        std::cout << "Snapshot has no StarFormationRate: treating all cells as non-star-forming" << std::endl;
        return;
    }
    H5::DataSet dataset = file.openDataSet("/PartType0/StarFormationRate");
    H5::DataSpace space = dataset.getSpace();

    hsize_t numElements;
    space.getSimpleExtentDims(&numElements);

    std::vector<double> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_DOUBLE);
    cellStarFormationRate.insert(cellStarFormationRate.end(), buffer.begin(), buffer.end());
}

Mesh::~Mesh() {

}
