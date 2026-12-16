/*
 * MeshFile.h
 *
 * Reading Arepo's Voronoi face files (voronoi_mesh_NNN_indices.dat), shared by Mesh and the meshcheck tool.
 */

#ifndef MESHFILE_H_
#define MESHFILE_H_

#include "common_includes.h"

// Layout of the Voronoi face file: a header of headerBytes, then per face
//   id, idOther (idBytes each), numVertices (int32), numVertices vertex indices (int32).
struct FaceFileLayout { int headerBytes; int idBytes; };

inline int64_t readId(const char* p, int idBytes) {
    if (idBytes == 4) { int32_t v; std::memcpy(&v, p, 4); return v; }
    int64_t v; std::memcpy(&v, p, 8); return v;
}

// Tries the possible layouts on the start of the file and returns the first one whose records all look
// valid (3-1000 vertices, positive distinct IDs, non-negative vertex indices).
inline FaceFileLayout detectFaceFileLayout(const std::string& filename) {
    std::ifstream file(filename, std::ios::binary);
    std::vector<char> buf(1 << 20);
    file.read(buf.data(), buf.size());
    const size_t n = static_cast<size_t>(file.gcount());

    for (FaceFileLayout L : { FaceFileLayout{4, 4}, FaceFileLayout{4, 8}, FaceFileLayout{8, 4}, FaceFileLayout{8, 8} }) {
        size_t pos = L.headerBytes;
        int records = 0;
        bool ok = true;
        while (ok && records < 2000 && pos + 2 * L.idBytes + 4 <= n) {
            const int64_t a = readId(&buf[pos], L.idBytes), b = readId(&buf[pos + L.idBytes], L.idBytes);
            int32_t nv;
            std::memcpy(&nv, &buf[pos + 2 * L.idBytes], 4);
            pos += 2 * L.idBytes + 4;
            if (a <= 0 || b <= 0 || a == b || nv < 3 || nv > 1000) { ok = false; break; }
            if (pos + 4 * static_cast<size_t>(nv) > n) break;
            for (int k = 0; k < nv && ok; k++) {
                int32_t v;
                std::memcpy(&v, &buf[pos + 4 * k], 4);
                if (v < 0) ok = false;
            }
            pos += 4 * static_cast<size_t>(nv);
            records++;
        }
        if (ok && records >= 100)
            return L;
    }
    throw std::runtime_error("Could not recognise the layout of Voronoi mesh file " + filename +
                             " (tried 4/8-byte header and 4/8-byte IDs)");
}

#endif /* MESHFILE_H_ */
