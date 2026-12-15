#include "TestHarness.hpp"
#include "MeshFixtures.hpp"

#include "fvm/Field.hpp"
#include "fvm/Gradient.hpp"

using mp::Vector2;

namespace {

double linear(const Vector2& p) { return 1.0 + 2.0 * p.x - 3.0 * p.y; }

mp::ScalarField linearField(const mp::Mesh& mesh) {
    mp::ScalarField u("u", mesh);
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) u[c] = linear(mesh.cells[c].centre);
    for (std::size_t f = mesh.internalFaceCount(); f < mesh.faces.size(); ++f) {
        u.boundary(f) = linear(mesh.faces[f].centre);
        u.boundaryDirichlet(f) = 1;
    }
    return u;
}

void checkExact(const mp::GradientScheme& scheme, const mp::Mesh& mesh, double tolerance) {
    const auto gradients = scheme.scalar(linearField(mesh));
    for (const Vector2& g : gradients) {
        CHECK_NEAR(g.x, 2.0, tolerance);
        CHECK_NEAR(g.y, -3.0, tolerance);
    }
}

} // namespace

TEST(least_squares_reproduces_linear_field_exactly) {
    for (bool triangles : {false, true}) {
        checkExact(mp::LeastSquaresGradient(), mptest::unitSquareMesh(5, 4, triangles, 0.2), 1e-11);
    }
}

TEST(gauss_is_exact_for_linear_fields_on_regular_meshes) {
    // Regular quads and regular (right) triangles: the line joining the two cell centres
    // crosses the face at its centre, so linear interpolation is exact for any number of
    // correction iterations.
    for (int iterations : {0, 2, 5}) {
        checkExact(mp::GaussGradient(iterations), mptest::unitSquareMesh(4, 4, false), 1e-12);
        checkExact(mp::GaussGradient(iterations), mptest::unitSquareMesh(4, 4, true), 1e-12);
    }
}

// NOTE (characterisation, not a requirement): on skewed meshes the Green-Gauss gradient is
// only first-order accurate and the "correction iterations" converge very slowly (measured
// error ~0.2-0.6 for |grad u| = 3.6 on an 8x8 mesh with 10% node perturbation, still large
// after 20 iterations). Least-squares is exact there, see the test above.

TEST(vector_gradient_matches_componentwise_scalar_gradient) {
    const mp::Mesh mesh = mptest::unitSquareMesh(4, 4, true, 0.15);
    mp::VectorField v("v", mesh);
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
        const Vector2& p = mesh.cells[c].centre;
        v[c] = {linear(p), 4.0 * p.x + p.y};
    }
    for (std::size_t f = mesh.internalFaceCount(); f < mesh.faces.size(); ++f) {
        const Vector2& p = mesh.faces[f].centre;
        v.boundary(f) = {linear(p), 4.0 * p.x + p.y};
        v.boundaryDirichlet(f) = 1;
    }
    const auto g = mp::LeastSquaresGradient().vector(v);
    for (const auto& cell : g) {
        CHECK_NEAR(cell[0].x, 2.0, 1e-11);
        CHECK_NEAR(cell[0].y, -3.0, 1e-11);
        CHECK_NEAR(cell[1].x, 4.0, 1e-11);
        CHECK_NEAR(cell[1].y, 1.0, 1e-11);
    }
}

TEST(barth_jespersen_limiter_preserves_extrema) {
    const mp::Mesh mesh = mptest::unitSquareMesh(4, 4, false);
    mp::ScalarField u = linearField(mesh);
    // a step in the middle of the domain
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) u[c] = mesh.cells[c].centre.x < 0.5 ? 0.0 : 1.0;
    for (std::size_t f = mesh.internalFaceCount(); f < mesh.faces.size(); ++f) {
        u.boundary(f) = mesh.faces[f].centre.x < 0.5 ? 0.0 : 1.0;
    }
    auto g = mp::LeastSquaresGradient().scalar(u);
    g = mp::applyGradientLimiter(u, g, mp::GradientLimiter::BarthJespersen);
    // reconstructed face values stay within the neighbour min/max (here [0,1])
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
        for (int fi : mesh.cells[c].faces) {
            const double value = u[c] + mp::dot(g[c], mesh.faces[fi].centre - mesh.cells[c].centre);
            CHECK(value >= -1e-12 && value <= 1.0 + 1e-12);
        }
    }
}

TEST(unknown_gradient_scheme_throws) {
    CHECK_THROWS(mp::makeGradientScheme("not-a-scheme"));
    CHECK(mp::makeGradientScheme("gauss") != nullptr);
    CHECK(mp::makeGradientScheme("least_squares") != nullptr);
}
