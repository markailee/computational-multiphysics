#pragma once

#include "mesh/Mesh.hpp"

#include <string>
#include <vector>

namespace mp {

// Shape functions, shape-function gradients and quadrature weight at one reference point of a
// linear triangle (3 nodes) or bilinear quadrilateral (4 nodes).
struct ElementQuadraturePoint {
    std::vector<double> shape;
    std::vector<Vector2> gradients;
    double weight = 0.0;
};

// Behavioural switches that the two vertex-centred solvers historically differ in. They are
// kept explicit (instead of silently unified) so that moving the code into this kernel does
// not change a single bit of any result.
struct ElementKernelOptions {
    // Prefix for error messages, e.g. "elastic".
    std::string label;
    // Inverse isoparametric map (quadrilaterals): stop as soon as the mapped point matches the
    // target to 1e-12*sqrt(area) before computing a Newton update.
    bool stopOnSmallResidual = false;
    // Newton stopping tolerance on |d xi| + |d eta|.
    double inverseMapTolerance = 1.0e-10;
};

// Element geometry used by the median-dual / primary-element solvers (ElasticSolver,
// AcousticSolver). Reads node coordinates from the mesh at call time, so it stays valid
// after ALE node motion.
class ElementKernel {
public:
    ElementKernel(const Mesh& mesh, ElementKernelOptions options)
        : mesh_(&mesh), options_(std::move(options)) {}

    // Gradients of the nodal shape functions at the physical point `point` inside the cell.
    std::vector<Vector2> shapeGradients(int cellIndex, const Vector2& point) const;
    // Shape functions/gradients at reference coordinates (xi, eta); triangles use area
    // coordinates, quadrilaterals use [-1,1]^2. `weight` = referenceWeight * |J|.
    ElementQuadraturePoint quadraturePoint(int cellIndex, double xi, double eta, double referenceWeight) const;

private:
    const Mesh* mesh_;
    ElementKernelOptions options_;
};

} // namespace mp
