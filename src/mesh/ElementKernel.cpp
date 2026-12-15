#include "mesh/ElementKernel.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace mp {
namespace {

constexpr std::array<double, 4> kSigns{-1.0, 1.0, 1.0, -1.0};

std::string capitalised(std::string text) {
    if (!text.empty()) text[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(text[0])));
    return text;
}

// Constant gradients of the three linear shape functions of a triangle.
void triangleGradients(const Mesh& mesh, const Cell& cell, std::vector<Vector2>& gradients) {
    const Vector2& a = mesh.nodes[cell.nodes[0]];
    const Vector2& b = mesh.nodes[cell.nodes[1]];
    const Vector2& c = mesh.nodes[cell.nodes[2]];
    const double twiceArea = cross(b - a, c - a);
    gradients[0] = {b.y - c.y, c.x - b.x};
    gradients[1] = {c.y - a.y, a.x - c.x};
    gradients[2] = {a.y - b.y, b.x - a.x};
    for (Vector2& gradient : gradients) gradient /= twiceArea;
}

} // namespace

std::vector<Vector2> ElementKernel::shapeGradients(int cellIndex, const Vector2& point) const {
    const Mesh& mesh = *mesh_;
    const Cell& cell = mesh.cells[cellIndex];
    const std::size_t count = cell.nodes.size();
    std::vector<Vector2> gradients(count);
    if (count == 3) {
        triangleGradients(mesh, cell, gradients);
        return gradients;
    }
    if (count != 4) {
        throw std::runtime_error(capitalised(options_.label) + " elements must be linear triangles or quadrilaterals");
    }

    // Newton iteration for the reference coordinates of `point`.
    double xi = 0.0;
    double eta = 0.0;
    double determinant = 0.0;
    for (int iteration = 0; iteration < 20; ++iteration) {
        Vector2 mapped;
        Vector2 xXi;
        Vector2 xEta;
        for (std::size_t i = 0; i < 4; ++i) {
            const double shape = 0.25 * (1.0 + kSigns[i] * xi) * (1.0 + kSigns[(i + 3) % 4] * eta);
            const double dXi = 0.25 * kSigns[i] * (1.0 + kSigns[(i + 3) % 4] * eta);
            const double dEta = 0.25 * kSigns[(i + 3) % 4] * (1.0 + kSigns[i] * xi);
            const Vector2& coordinate = mesh.nodes[cell.nodes[i]];
            mapped += coordinate * shape;
            xXi += coordinate * dXi;
            xEta += coordinate * dEta;
        }
        const Vector2 residual = mapped - point;
        if (options_.stopOnSmallResidual && norm(residual) <= 1.0e-12 * std::sqrt(cell.volume)) break;
        determinant = xXi.x * xEta.y - xEta.x * xXi.y;
        if (std::abs(determinant) <= 1.0e-15) {
            throw std::runtime_error("Singular quadrilateral Jacobian in " + options_.label + " inverse mapping");
        }
        const double deltaXi = (xEta.y * residual.x - xEta.x * residual.y) / determinant;
        const double deltaEta = (-xXi.y * residual.x + xXi.x * residual.y) / determinant;
        xi -= deltaXi;
        eta -= deltaEta;
        if (std::abs(deltaXi) + std::abs(deltaEta) < options_.inverseMapTolerance) break;
        if (iteration == 19) {
            throw std::runtime_error(capitalised(options_.label) + " quadrilateral inverse mapping did not converge");
        }
    }

    Vector2 xXi;
    Vector2 xEta;
    std::array<double, 4> dXi{};
    std::array<double, 4> dEta{};
    for (std::size_t i = 0; i < 4; ++i) {
        dXi[i] = 0.25 * kSigns[i] * (1.0 + kSigns[(i + 3) % 4] * eta);
        dEta[i] = 0.25 * kSigns[(i + 3) % 4] * (1.0 + kSigns[i] * xi);
        const Vector2& coordinate = mesh.nodes[cell.nodes[i]];
        xXi += coordinate * dXi[i];
        xEta += coordinate * dEta[i];
    }
    determinant = xXi.x * xEta.y - xEta.x * xXi.y;
    if (std::abs(determinant) <= 1.0e-15) {
        throw std::runtime_error("Singular quadrilateral Jacobian in " + options_.label + " element");
    }
    for (std::size_t i = 0; i < 4; ++i) {
        gradients[i] = {(xEta.y * dXi[i] - xXi.y * dEta[i]) / determinant,
                        (-xEta.x * dXi[i] + xXi.x * dEta[i]) / determinant};
    }
    return gradients;
}

ElementQuadraturePoint ElementKernel::quadraturePoint(int cellIndex, double xi, double eta,
                                                      double referenceWeight) const {
    const Mesh& mesh = *mesh_;
    const Cell& cell = mesh.cells[cellIndex];
    const std::size_t count = cell.nodes.size();
    ElementQuadraturePoint result;
    result.shape.resize(count);
    result.gradients.resize(count);
    if (count == 3) {
        triangleGradients(mesh, cell, result.gradients);
        result.shape = {1.0 - xi - eta, xi, eta};
        result.weight = referenceWeight * cell.volume;
        return result;
    }
    if (count != 4) {
        throw std::runtime_error(capitalised(options_.label) + " elements must be linear triangles or quadrilaterals");
    }

    Vector2 xXi;
    Vector2 xEta;
    for (std::size_t i = 0; i < 4; ++i) {
        const double etaSign = kSigns[(i + 3) % 4];
        result.shape[i] = 0.25 * (1.0 + kSigns[i] * xi) * (1.0 + etaSign * eta);
        const double dXi = 0.25 * kSigns[i] * (1.0 + etaSign * eta);
        const double dEta = 0.25 * etaSign * (1.0 + kSigns[i] * xi);
        const Vector2& coordinate = mesh.nodes[cell.nodes[i]];
        xXi += coordinate * dXi;
        xEta += coordinate * dEta;
        result.gradients[i] = {dXi, dEta};
    }
    const double determinant = xXi.x * xEta.y - xEta.x * xXi.y;
    if (!(determinant > 1.0e-14 * cell.volume)) {
        throw std::runtime_error("Non-positive quadrilateral Jacobian in " + options_.label +
                                 " primary-element quadrature");
    }
    for (std::size_t i = 0; i < 4; ++i) {
        const double dXi = result.gradients[i].x;
        const double dEta = result.gradients[i].y;
        result.gradients[i] = {(xEta.y * dXi - xXi.y * dEta) / determinant,
                               (-xEta.x * dXi + xXi.x * dEta) / determinant};
    }
    result.weight = referenceWeight * determinant;
    return result;
}

} // namespace mp
