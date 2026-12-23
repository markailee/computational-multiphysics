#pragma once

#include "fvm/Field.hpp"
#include "fvm/Gradient.hpp"

#include <algorithm>
#include <cmath>
#include <type_traits>

namespace mp {

template <typename Value>
Value interpolate(const Mesh& mesh, const Field<Value>& field, std::size_t faceIndex) {
    const Face& face = mesh.faces[faceIndex];
    if (face.isBoundary()) {
        return field.boundary(faceIndex);
    }
    return face.ownerWeight * field[face.owner] + (1.0 - face.ownerWeight) * field[face.neighbour];
}

template <typename Gradient>
Gradient interpolateGradient(const Mesh& mesh, const std::vector<Gradient>& gradient,
                             std::size_t faceIndex) {
    const Face& face = mesh.faces[faceIndex];
    if (face.isBoundary()) {
        return gradient[face.owner];
    }
    return face.ownerWeight * gradient[face.owner] + (1.0 - face.ownerWeight) * gradient[face.neighbour];
}

Vector2 faceVector(const Mesh& mesh, std::size_t faceIndex);
Vector2 nonOrthogonalVector(const Mesh& mesh, std::size_t faceIndex);

inline double reconstruct(double value, const Vector2& gradient, const Vector2& displacement) {
    return value + dot(gradient, displacement);
}

inline Vector2 reconstruct(const Vector2& value, const VectorGradient& gradient,
                           const Vector2& displacement) {
    return {value.x + dot(gradient[0], displacement), value.y + dot(gradient[1], displacement)};
}

// TVD limiter function psi(r) (Sweby form, 0 <= psi <= 2): the face value is phi_C + w psi(r) (phi_D - phi_C).
inline double tvdLimiterFunction(GradientLimiter limiter, double r) {
    if (!(r > 0.0)) return 0.0;
    switch (limiter) {
    case GradientLimiter::VanLeer: return 2.0 * r / (1.0 + r);
    case GradientLimiter::VanAlbada: return r * (1.0 + r) / (1.0 + r * r);
    default: return std::min(r, 1.0);
    }
}

// Face value of an upwind cell C (value phiC, gradient dotted with the C->D vector gradD) for the downwind value phiD.
// With r = 2 grad(phi)_C.d/(phi_D - phi_C) - 1 = (phi_C - phi_U)/(phi_D - phi_C) the smooth r-limiters keep the
// reconstruction monotone through shocks, where cell-based limiters (Barth-Jespersen/Venkatakrishnan) leave
// post-shock overshoots; w is the face position along C->D (1/2 on a uniform grid).
inline double tvdFaceValue(GradientLimiter limiter, double phiC, double phiD, double gradDotD, double w) {
    const double jump = phiD - phiC;
    const double scale = std::max({std::abs(phiC), std::abs(phiD), 1.0e-300});
    if (std::abs(jump) <= 1.0e-12 * scale) return phiC;
    const double r = 2.0 * gradDotD / jump - 1.0;
    return phiC + w * tvdLimiterFunction(limiter, r) * jump;
}

template <typename Value, typename Gradient>
Value secondOrderUpwindFaceValue(const Mesh& mesh, const Field<Value>& field,
                                 const std::vector<Gradient>& gradients, std::size_t faceIndex,
                                 double massFlux, GradientLimiter limiter = GradientLimiter::None) {
    const Face& face = mesh.faces[faceIndex];
    if (face.isBoundary() && field.boundaryDirichlet(faceIndex)) return field.boundary(faceIndex);
    const int upwindCell = !face.isBoundary() && massFlux < 0.0 ? face.neighbour : face.owner;
    if (!face.isBoundary() && isFaceTvdLimiter(limiter)) {
        const int downwindCell = upwindCell == face.owner ? face.neighbour : face.owner;
        const Vector2 span = mesh.cells[downwindCell].centre - mesh.cells[upwindCell].centre;
        const Vector2 offset = face.centre - mesh.cells[upwindCell].centre;
        const double w = std::clamp(dot(offset, span) / std::max(dot(span, span), 1.0e-300), 0.0, 1.0);
        if constexpr (std::is_same_v<Value, double>) {
            return tvdFaceValue(limiter, field[upwindCell], field[downwindCell], dot(gradients[upwindCell], span), w);
        } else {
            Value result{};
            for (int component = 0; component < 2; ++component) {
                result[component] = tvdFaceValue(limiter, field[upwindCell][component], field[downwindCell][component],
                                                 dot(gradients[upwindCell][component], span), w);
            }
            return result;
        }
    }
    return reconstruct(field[upwindCell], gradients[upwindCell], face.centre - mesh.cells[upwindCell].centre);
}

struct ConvectionCoefficients {
    double ownerDiagonal = 0.0;
    double neighbourDiagonal = 0.0;
    double ownerToNeighbour = 0.0;
    double neighbourToOwner = 0.0;
};

ConvectionCoefficients upwindConvection(double massFlux);
double diffusionConductance(const Mesh& mesh, std::size_t faceIndex, double diffusivity);
double rhieChowCoefficient(const Mesh& mesh, std::size_t faceIndex,
                           const std::vector<double>& momentumDiagonal, double density);

} // namespace mp
