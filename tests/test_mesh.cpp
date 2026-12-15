#include "TestHarness.hpp"
#include "MeshFixtures.hpp"

#include <numeric>

using mp::Mesh;

namespace {

void checkMeshInvariants(const Mesh& mesh, double expectedArea) {
    double volume = 0.0;
    for (const mp::Cell& c : mesh.cells) volume += c.volume;
    CHECK_NEAR(volume, expectedArea, 1e-12);

    // internal faces come first, boundary faces after
    const std::size_t nInternal = mesh.internalFaceCount();
    for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
        CHECK(mesh.faces[f].isBoundary() == (f >= nInternal));
    }

    // Euler-type count: each cell face is either shared by two cells or on the boundary
    std::size_t cellFaceEntries = 0;
    for (const mp::Cell& c : mesh.cells) cellFaceEntries += c.faces.size();
    CHECK(cellFaceEntries == 2 * nInternal + mesh.boundaryFaceCount());

    // each cell is a closed polygon: sum of outward area vectors vanishes
    for (const mp::Cell& c : mesh.cells) {
        mp::Vector2 sum;
        for (std::size_t k = 0; k < c.faces.size(); ++k) {
            const mp::Face& f = mesh.faces[c.faces[k]];
            sum += f.normal * (f.area * c.faceSigns[k]);
            // sign convention: +1 for the owner, -1 for the neighbour
            CHECK(c.faceSigns[k] == (f.owner == &c - mesh.cells.data() ? 1 : -1));
        }
        CHECK_NEAR(sum.x, 0.0, 1e-13);
        CHECK_NEAR(sum.y, 0.0, 1e-13);
    }

    // the face normal points owner -> neighbour (delta > 0) and weights are in (0,1)
    for (const mp::Face& f : mesh.faces) {
        CHECK(f.delta > 0.0);
        CHECK(f.area > 0.0);
        if (!f.isBoundary()) CHECK(f.ownerWeight > 0.0 && f.ownerWeight < 1.0);
        CHECK_NEAR(mp::norm(f.normal), 1.0, 1e-14);
    }

    // patches partition the boundary faces
    std::size_t patchFaces = 0;
    for (const mp::BoundaryPatch& p : mesh.patches) patchFaces += p.faces.size();
    CHECK(patchFaces == mesh.boundaryFaceCount());
}

} // namespace

TEST(quad_mesh_counts_and_invariants) {
    const Mesh mesh = mptest::unitSquareMesh(4, 3, false);
    CHECK(mesh.cells.size() == 12);
    CHECK(mesh.internalFaceCount() == 4 * 2 + 3 * 3); // vertical + horizontal interior edges
    CHECK(mesh.boundaryFaceCount() == 2 * (4 + 3));
    CHECK(mesh.patches[0].faces.size() == 3); // left side
    checkMeshInvariants(mesh, 1.0);
}

TEST(triangle_mesh_invariants) {
    const Mesh mesh = mptest::unitSquareMesh(3, 3, true);
    CHECK(mesh.cells.size() == 18);
    checkMeshInvariants(mesh, 1.0);
}

TEST(skewed_mesh_keeps_invariants) {
    checkMeshInvariants(mptest::unitSquareMesh(5, 5, false, 0.2), 1.0);
    checkMeshInvariants(mptest::unitSquareMesh(5, 5, true, 0.2), 1.0);
}

TEST(uniform_mesh_has_midpoint_weights_and_known_geometry) {
    const Mesh mesh = mptest::unitSquareMesh(2, 2, false);
    for (std::size_t f = 0; f < mesh.internalFaceCount(); ++f) {
        CHECK_NEAR(mesh.faces[f].ownerWeight, 0.5, 1e-14);
        CHECK_NEAR(mesh.faces[f].delta, 0.5, 1e-14);
        CHECK_NEAR(mesh.faces[f].area, 0.5, 1e-14);
    }
    CHECK_NEAR(mesh.minDelta(), 0.25, 1e-14); // boundary faces: half a cell width
    CHECK(mesh.patchIndex("left") == 0);
    CHECK(mesh.patchIndex("nope") == -1);
}

TEST(clockwise_cells_are_reordered) {
    Mesh mesh;
    mesh.nodes = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    mesh.cells.push_back({});
    mesh.cells.back().nodes = {0, 3, 2, 1}; // clockwise
    mesh.patches = {{"all", {}}};
    Mesh::BoundaryFaceMap boundary{{{0, 1}, 0}, {{1, 2}, 0}, {{2, 3}, 0}, {{0, 3}, 0}};
    mesh.buildGeometry(boundary);
    CHECK_NEAR(mesh.cells[0].volume, 1.0, 1e-14);
}

TEST(missing_boundary_tag_or_empty_mesh_throws) {
    Mesh empty;
    CHECK_THROWS(empty.buildGeometry());
    Mesh mesh;
    mesh.nodes = {{0, 0}, {1, 0}, {0, 1}};
    mesh.cells.push_back({});
    mesh.cells.back().nodes = {0, 1, 2};
    mesh.patches = {{"all", {}}};
    CHECK_THROWS(mesh.buildGeometry()); // boundary faces without Gmsh line elements
}

TEST(recompute_geometry_tracks_node_motion) {
    Mesh mesh = mptest::unitSquareMesh(2, 2, false);
    for (mp::Vector2& n : mesh.nodes) n.x *= 2.0; // stretch in x
    mesh.recomputeGeometry();
    double volume = 0.0;
    for (const mp::Cell& c : mesh.cells) volume += c.volume;
    CHECK_NEAR(volume, 2.0, 1e-13);
}
