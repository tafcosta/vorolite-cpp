// meshcheck: checks that a Voronoi mesh file (voronoi_mesh_NNN_indices.dat) is complete and matches a snapshot.
//
//   ./meshcheck snapshot.hdf5 mesh_indices.dat [cx cy cz radius]
//
// Reads every ParticleID from the snapshot and the whole mesh file, then reports:
//   - the detected layout, and whether the file parses cleanly to its last byte (no truncation or garbage);
//   - faces whose cell IDs are not in the snapshot, and cells that appear in no face;
//   - the distribution of faces per cell (a Voronoi cell has ~10-20 faces; ~2x that if faces are listed twice).
// With a centre and radius (code units), the cell checks are restricted to cells within that radius.
#include "MeshFile.h"

int main(int argc, char* argv[]) {
	if (argc != 3 && argc != 7) {
		std::cerr << "Usage: " << argv[0] << " snapshot.hdf5 mesh_indices.dat [cx cy cz radius]" << std::endl;
		return 2;
	}
	const std::string snapFile = argv[1], meshFile = argv[2];
	const bool region = (argc == 7);
	double c[3] = {0, 0, 0}, radius = 0;
	if (region) { c[0] = std::stod(argv[3]); c[1] = std::stod(argv[4]); c[2] = std::stod(argv[5]); radius = std::stod(argv[6]); }

	try {
		// Snapshot IDs (and positions, if a region is given)
		H5::H5File snap(snapFile, H5F_ACC_RDONLY);
		H5::DataSet ds = snap.openDataSet("/PartType0/ParticleIDs");
		hsize_t nCells = 0;
		ds.getSpace().getSimpleExtentDims(&nCells);
		std::vector<int64_t> ids(nCells);
		ds.read(ids.data(), H5::PredType::NATIVE_INT64);

		std::vector<char> inRegion(nCells, 1);
		if (region) {
			std::vector<float> pos(3 * nCells);
			snap.openDataSet("/PartType0/Coordinates").read(pos.data(), H5::PredType::NATIVE_FLOAT);
			for (hsize_t i = 0; i < nCells; i++) {
				const double dx = pos[3*i] - c[0], dy = pos[3*i+1] - c[1], dz = pos[3*i+2] - c[2];
				inRegion[i] = (dx*dx + dy*dy + dz*dz <= radius * radius);
			}
		}
		std::cout << "Snapshot: " << nCells << " gas cells";
		if (region) std::cout << ", " << std::count(inRegion.begin(), inRegion.end(), 1) << " within " << radius << " of the centre";
		std::cout << std::endl;

		std::unordered_map<int64_t, int64_t> index;
		index.reserve(2 * nCells);
		int64_t duplicateIds = 0;
		for (hsize_t i = 0; i < nCells; i++)
			if (!index.emplace(ids[i], static_cast<int64_t>(i)).second)
				duplicateIds++;
		if (duplicateIds)
			std::cout << "WARNING: " << duplicateIds << " duplicate ParticleIDs in the snapshot" << std::endl;

		// Mesh file
		const FaceFileLayout L = detectFaceFileLayout(meshFile);
		std::ifstream file;
		std::vector<char> sbuf(1 << 22);
		file.rdbuf()->pubsetbuf(sbuf.data(), sbuf.size());
		file.open(meshFile, std::ios::binary);
		file.seekg(0, std::ios::end);
		const int64_t fileSize = file.tellg();
		file.seekg(L.headerBytes, std::ios::beg);
		std::cout << "Mesh file: " << fileSize / 1e9 << " GB, " << L.headerBytes << "-byte header, "
		          << 8 * L.idBytes << "-bit IDs" << std::endl;

		std::vector<uint16_t> faces(nCells, 0);
		int64_t nFaces = 0, unknown = 0, selfFaces = 0, badVertexCount = 0, consumed = L.headerBytes;
		char h[20];
		const int hs = 2 * L.idBytes + 4;
		while (file.read(h, hs)) {
			int32_t nv;
			std::memcpy(&nv, h + 2 * L.idBytes, 4);
			if (nv < 3 || nv > 1000) { badVertexCount++; break; }   // layout lost: stop
			file.ignore(static_cast<std::streamsize>(nv) * 4);
			if (file.gcount() != static_cast<std::streamsize>(nv) * 4) break;   // file ends mid-record
			consumed += hs + 4 * static_cast<int64_t>(nv);
			nFaces++;

			const int64_t a = readId(h, L.idBytes), b = readId(h + L.idBytes, L.idBytes);
			if (a == b) selfFaces++;
			const auto ia = index.find(a), ib = index.find(b);
			if (ia == index.end() || ib == index.end()) { unknown++; continue; }
			if (faces[ia->second] < 65535) faces[ia->second]++;
			if (faces[ib->second] < 65535) faces[ib->second]++;
			if (nFaces % 100000000 == 0)
				std::cout << "  ... " << nFaces / 1000000 << " M faces read" << std::endl;
		}

		std::cout << "Faces read: " << nFaces << std::endl;
		const bool clean = (consumed == fileSize) && badVertexCount == 0;
		std::cout << (clean ? "OK: " : "PROBLEM: ") << "parsed " << consumed << " of " << fileSize << " bytes"
		          << (clean ? " (the file parses cleanly to its end)" : " (truncated file, trailing data or wrong layout)") << std::endl;
		std::cout << (unknown == 0 ? "OK: " : "PROBLEM: ") << unknown << " faces refer to IDs not in the snapshot" << std::endl;
		if (selfFaces) std::cout << "PROBLEM: " << selfFaces << " faces connect a cell to itself" << std::endl;

		// Faces per cell, over the checked cells
		std::vector<uint16_t> counts;
		int64_t noFaces = 0, fewFaces = 0;
		for (hsize_t i = 0; i < nCells; i++) {
			if (!inRegion[i]) continue;
			counts.push_back(faces[i]);
			if (faces[i] == 0) noFaces++;
			else if (faces[i] < 4) fewFaces++;
		}
		std::sort(counts.begin(), counts.end());
		const double mean = counts.empty() ? 0.0 : std::accumulate(counts.begin(), counts.end(), 0.0) / counts.size();
		std::cout << (noFaces == 0 ? "OK: " : "PROBLEM: ") << noFaces << " of " << counts.size()
		          << " checked cells appear in no face" << std::endl;
		if (fewFaces) std::cout << "WARNING: " << fewFaces << " checked cells have fewer than 4 faces" << std::endl;
		if (!counts.empty())
			std::cout << "Faces per cell: min " << counts.front() << ", median " << counts[counts.size() / 2]
			          << ", mean " << std::setprecision(3) << mean << ", max " << counts.back()
			          << (mean > 24 ? "  (faces appear to be listed twice, once from each side: fine)" : "") << std::endl;

		const bool ok = clean && unknown == 0 && noFaces == 0 && selfFaces == 0;
		std::cout << (ok ? "RESULT: mesh file looks complete and consistent with the snapshot"
		                 : "RESULT: problems found (see above)") << std::endl;
		return ok ? 0 : 1;
	} catch (const std::exception& e) {
		std::cerr << "Error: " << e.what() << std::endl;
		return 2;
	} catch (H5::Exception& e) {
		std::cerr << "HDF5 error: " << e.getDetailMsg() << std::endl;
		return 2;
	}
}
