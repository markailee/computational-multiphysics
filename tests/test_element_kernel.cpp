#include "TestHarness.hpp"
#include "MeshFixtures.hpp"

#include "mesh/ElementKernel.hpp"

using mp::ElementKernel;
using mp::Vector2;

namespace {
double sum(const std::vector<double>& v) { double s = 0; for (double x : v) s += x; return s; }
}

TEST(triangle_shape_gradients_are_constant_and_sum_to_zero) {
    const mp::Mesh mesh = mptest::unitSquareMesh(2, 2, true, 0.1);
    const ElementKernel kernel(mesh, {"test", false, 1e-13});
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
        const auto g = kernel.shapeGradients(static_cast<int>(c), mesh.cells[c].centre);
        Vector2 total;
        for (const Vector2& v : g) total += v;
        CHECK_NEAR(total.x, 0.0, 1e-12);
        CHECK_NEAR(total.y, 0.0, 1e-12);
        // reproduces the gradient of a linear field: sum_i x_i grad N_i = (1, 0)
        Vector2 gx;
        for (std::size_t i = 0; i < g.size(); ++i) gx += g[i] * mesh.nodes[mesh.cells[c].nodes[i]].x;
        CHECK_NEAR(gx.x, 1.0, 1e-12);
        CHECK_NEAR(gx.y, 0.0, 1e-12);
    }
}

TEST(quad_gradients_reproduce_linear_fields_on_skewed_cells) {
    const mp::Mesh mesh = mptest::unitSquareMesh(3, 3, false, 0.25);
    for (bool earlyExit : {false, true}) {
        const ElementKernel kernel(mesh, {"test", earlyExit, earlyExit ? 1e-10 : 1e-13});
        for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
            // arbitrary interior point: a convex combination of the corners
            const mp::Cell& cell = mesh.cells[c];
            Vector2 point;
            const double w[4] = {0.4, 0.3, 0.2, 0.1};
            for (int i = 0; i < 4; ++i) point += mesh.nodes[cell.nodes[i]] * w[i];
            const auto g = kernel.shapeGradients(static_cast<int>(c), point);
            Vector2 gy;
            for (std::size_t i = 0; i < 4; ++i) gy += g[i] * mesh.nodes[cell.nodes[i]].y;
            CHECK_NEAR(gy.x, 0.0, 1e-9);
            CHECK_NEAR(gy.y, 1.0, 1e-9);
        }
    }
}

TEST(quadrature_weights_integrate_the_cell_area_and_shapes_partition_unity) {
    for (bool triangles : {false, true}) {
        const mp::Mesh mesh = mptest::unitSquareMesh(3, 3, triangles, 0.2);
        const ElementKernel kernel(mesh, {"test", false, 1e-13});
        for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
            double area = 0.0;
            if (triangles) {
                // one-point rule at the centroid, reference weight 1/2 -> weight*2 = area
                const auto q = kernel.quadraturePoint(static_cast<int>(c), 1.0 / 3.0, 1.0 / 3.0, 1.0);
                area = q.weight;
                CHECK_NEAR(sum(q.shape), 1.0, 1e-14);
            } else {
                const double p = 1.0 / std::sqrt(3.0);
                for (double xi : {-p, p}) {
                    for (double eta : {-p, p}) {
                        const auto q = kernel.quadraturePoint(static_cast<int>(c), xi, eta, 1.0);
                        area += q.weight;
                        CHECK_NEAR(sum(q.shape), 1.0, 1e-14);
                        Vector2 total;
                        for (const Vector2& g : q.gradients) total += g;
                        CHECK_NEAR(total.x, 0.0, 1e-12);
                    }
                }
            }
            CHECK_NEAR(area, mesh.cells[c].volume, 1e-13);
        }
    }
}

TEST(unsupported_element_type_reports_the_label) {
    mp::Mesh mesh;
    mesh.nodes = {{0, 0}, {1, 0}, {1, 1}, {0.5, 1.5}, {0, 1}};
    mesh.cells.push_back({});
    mesh.cells.back().nodes = {0, 1, 2, 3, 4};
    mesh.cells.back().volume = 1.0;
    const ElementKernel kernel(mesh, {"elastic", false, 1e-13});
    try {
        (void)kernel.shapeGradients(0, {0.5, 0.5});
        CHECK(false);
    } catch (const std::exception& e) {
        CHECK(std::string(e.what()).find("Elastic elements must be") != std::string::npos);
    }
}
