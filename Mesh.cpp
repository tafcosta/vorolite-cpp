/*
 * Mesh.cpp
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#include "common_includes.h"
#include "Mesh.h"

Mesh::Mesh(std::string fileMeshIndices, std::string snapshot, double maxRadius, std::vector<double> sourcePosition, bool cosmo, const std::string& initHIIFile) : cosmo(cosmo), maxRadius(maxRadius), sourcePosition(sourcePosition), fileMeshIndices(fileMeshIndices), snapshot(snapshot) {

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

	IdPairs       = readVoronoiIndices(fileMeshIndices);
	neighbourList = collectNeighbours(IdPairs, cellIDs);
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
	return xHydrogen * cellDensity[iCell] / protonMass * unitMass / std::pow(unitLength, 3.0);
}

double Mesh::getHeNumberDensity_in_cgs(int iCell) {
    double heliumMass = 4.0 * protonMass;
    return yHelium * cellDensity[iCell] / heliumMass * unitMass / std::pow(unitLength, 3.0);
}

double Mesh::getMeanMolecularWeight(int iCell){
    double xHII = getHIIFraction(iCell);
    double yHeII = getHeIIFraction(iCell);
    double zHeIII = getHeIIIFraction(iCell);

    double muInv = xHydrogen * (1.0 + xHII) + (yHelium / 4.0) * (1.0 + yHeII + 2.0 * zHeIII);
    return 1.0 / muInv;
}

double Mesh::getTemperature_in_K(int iCell){
    double SFR = getStarFormationRate(iCell);

    double temperature = 0.;
    if (SFR > 0.0) {
        temperature = 1.e4; // Assume 1e4 K for star-forming cells
    }
	else {
        temperature = getSpecificInternalEnergy(iCell) * unitVelocity * unitVelocity * (adiabaticIndex - 1.0) * getMeanMolecularWeight(iCell) * protonMass / boltzmannConstant;
    }
    return temperature;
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

std::vector<float> Mesh::getCoordinates(int iCell){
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
    std::vector<std::vector<float>> filteredCoordinates;
    std::vector<std::vector<float>> filteredVelocities;
    std::vector<double> filteredDensity;
    std::vector<double> filteredSpecificInternalEnergy;
    std::vector<double> filteredMasses;
    std::vector<double> filteredStarFormationRate;
    std::vector<int> filteredIDs;
    std::vector<int> filteredCellIndices;
	std::vector<float> cellPos;

	int startCell = findHostCellID(sourcePosition, -1)[0];

	for(int iCell = 0; iCell < numCells; iCell++){
		cellPos   = cellCoordinates[iCell];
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


std::vector<std::pair<int, int>> Mesh::readVoronoiIndices(const std::string& filename) {
    std::ifstream file(filename, std::ios::binary);

    if (!file) {
        throw std::runtime_error("Cannot open Voronoi mesh file: " + filename);
    }

    // Get file size
    file.seekg(0, std::ios::end);
    size_t fileSize = file.tellg();
    file.seekg(0, std::ios::beg);

    // Read entire file into buffer
    std::vector<char> buffer(fileSize);
    file.read(buffer.data(), fileSize);
    file.close();

    const char* data = buffer.data();
    const char* end = data + fileSize;

    // Skip initial offset
    data += sizeof(int);

    std::vector<std::pair<int, int>> IdPairs;

    while (data + 3 * sizeof(int) <= end) {
        int faceId      = *reinterpret_cast<const int*>(data);
        int faceIdOther = *reinterpret_cast<const int*>(data + sizeof(int));
        int numVertices = *reinterpret_cast<const int*>(data + 2 * sizeof(int));
        data += 3 * sizeof(int);

        IdPairs.emplace_back(faceId, faceIdOther);

        // Skip vertices
        data += numVertices * sizeof(int);
    }

    std::cout << "Collected " << IdPairs.size() << " cell pairs..." << std::endl;
    return IdPairs;
}

std::vector<std::vector<int>> Mesh::collectNeighbours(const std::vector<std::pair<int, int>>& IdPairs, std::vector<int>& cellIDs)
{
    std::unordered_map<int, int> cellIDToIndex;
    std::unordered_map<int, std::unordered_set<int>> neighboursMap;
    std::vector<std::vector<int>> neighbourList;

    for (size_t i = 0; i < cellIDs.size(); ++i)
        cellIDToIndex[cellIDs[i]] = i;

    for (const auto& pair : IdPairs) {
        int cell1 = pair.first;
        int cell2 = pair.second;

        if (cellIDToIndex.find(cell1) != cellIDToIndex.end() && cellIDToIndex.find(cell2) != cellIDToIndex.end()) {
            int index1 = cellIDToIndex[cell1];
            int index2 = cellIDToIndex[cell2];

            neighboursMap[index1].insert(index2);
            neighboursMap[index2].insert(index1);
        }
    }

    for (size_t i = 0; i < cellIDs.size(); ++i) {
        if (neighboursMap.find(i) != neighboursMap.end()) {
            neighbourList.push_back(std::vector<int>(neighboursMap[i].begin(), neighboursMap[i].end()));
        } else {
            neighbourList.push_back({});
        }
    }

    return neighbourList;
}


double Mesh::squaredDistance(const std::vector<float>& point1, const std::vector<double>& point2) {
    double dist = 0.0;
    for (size_t i = 0; i < point1.size(); ++i) {
        dist += (point1[i] - point2[i]) * (point1[i] - point2[i]);
    }
    return dist;
}

std::vector<int> Mesh::findHostCellID(const std::vector<double>& target, int cellGuess) {
    std::vector<int> closestCells;
    std::vector<int> possibleCells;
    closestCells.reserve(numCells);
    possibleCells.reserve(numCells);

    if (cellGuess != -1) {
    	possibleCells.push_back(cellGuess);
    	for (int neighbour : neighbourList[cellGuess])
    		possibleCells.push_back(neighbour);
    }
    else{
    	possibleCells.resize(numCells);
        std::iota(possibleCells.begin(), possibleCells.end(), 0);
    }

    double minDistance = std::numeric_limits<double>::infinity();

    for (int iCell : possibleCells) {
        double distance = squaredDistance(cellCoordinates[iCell], target);

        if (std::fabs(distance - minDistance) < 1.e-10) {
            closestCells.push_back(iCell);
        } else if (distance < minDistance) {
            closestCells = {iCell};
            minDistance = distance;
        }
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

    std::vector<int> buffer(numElements);
    dataset.read(buffer.data(), H5::PredType::NATIVE_INT);
    cellIDs.insert(cellIDs.end(), buffer.begin(), buffer.end());
}

void Mesh::appendCoordinates(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/Coordinates");
    H5::DataSpace space = dataset.getSpace();

    hsize_t dims[2];
    space.getSimpleExtentDims(dims);

    std::vector<float> buffer(dims[0] * dims[1]);
    dataset.read(buffer.data(), H5::PredType::NATIVE_FLOAT);

    for (hsize_t i = 0; i < dims[0]; ++i) {
        std::vector<float> row(dims[1]);
        for (hsize_t j = 0; j < dims[1]; ++j) {
            row[j] = buffer[i * dims[1] + j];
        }
        cellCoordinates.push_back(std::move(row));
    }
}

void Mesh::appendVelocities(H5::H5File& file) {
    H5::DataSet dataset = file.openDataSet("/PartType0/Velocities");
    H5::DataSpace space = dataset.getSpace();

    hsize_t dims[2];
    space.getSimpleExtentDims(dims);

    std::vector<float> buffer(dims[0] * dims[1]);
    dataset.read(buffer.data(), H5::PredType::NATIVE_FLOAT);

    for (hsize_t i = 0; i < dims[0]; ++i) {
        std::vector<float> row(dims[1]);
        for (hsize_t j = 0; j < dims[1]; ++j) {
            row[j] = buffer[i * dims[1] + j];
        }
        cellVelocities.push_back(std::move(row));
    }
}

void Mesh::appendStarFormationRate(H5::H5File& file) {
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
