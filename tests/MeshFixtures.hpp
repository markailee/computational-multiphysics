#pragma once

#include "mesh/Mesh.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

namespace mptest {

// Unit-square mesh of nx*ny quads (or 2*nx*ny triangles). Interior nodes are
// displaced by `skew` to produce non-orthogonal, non-uniform cells.
// Patch 0 = "left" (x=0), patch 1 = "other".
inline mp::Mesh unitSquareMesh(int nx, int ny, bool triangles, double skew = 0.0) {
    mp::Mesh mesh;
    auto id = [nx](int i, int j) { return j * (nx + 1) + i; };
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            double x = static_cast<double>(i) / nx;
            double y = static_cast<double>(j) / ny;
            if (i > 0 && i < nx && j > 0 && j < ny) {
                x += skew * std::sin(7.0 * i + 3.0 * j) / nx;
                y += skew * std::cos(5.0 * i - 2.0 * j) / ny;
            }
            mesh.nodes.push_back({x, y});
        }
    }
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const int a = id(i, j), b = id(i + 1, j), c = id(i + 1, j + 1), d = id(i, j + 1);
            if (triangles) {
                mesh.cells.push_back({});
                mesh.cells.back().nodes = {a, b, c};
                mesh.cells.push_back({});
                mesh.cells.back().nodes = {a, c, d};
            } else {
                mesh.cells.push_back({});
                mesh.cells.back().nodes = {a, b, c, d};
            }
        }
    }
    mesh.patches = {{"left", {}}, {"other", {}}};
    // boundary edges = edges listed by exactly one cell
    std::map<std::pair<int, int>, int> count;
    for (const mp::Cell& cell : mesh.cells) {
        for (std::size_t k = 0; k < cell.nodes.size(); ++k) {
            const int p = cell.nodes[k], q = cell.nodes[(k + 1) % cell.nodes.size()];
            ++count[{std::min(p, q), std::max(p, q)}];
        }
    }
    mp::Mesh::BoundaryFaceMap boundary;
    for (const auto& [edge, n] : count) {
        if (n != 1) continue;
        const bool left = mesh.nodes[edge.first].x < 1e-12 && mesh.nodes[edge.second].x < 1e-12;
        boundary[edge] = left ? 0 : 1;
    }
    mesh.buildGeometry(boundary);
    return mesh;
}

} // namespace mptest
