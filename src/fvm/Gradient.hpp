#pragma once

#include "fvm/Config.hpp"
#include "fvm/Field.hpp"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace mp {

class GradientScheme {
public:
    virtual ~GradientScheme() = default;
    virtual std::vector<ScalarGradient> scalar(const ScalarField& field) const = 0;
    virtual std::vector<VectorGradient> vector(const VectorField& field) const = 0;
};

class GaussGradient final : public GradientScheme {
public:
    explicit GaussGradient(int correctionIterations = 2) : correctionIterations_(correctionIterations) {}
    std::vector<ScalarGradient> scalar(const ScalarField& field) const override;
    std::vector<VectorGradient> vector(const VectorField& field) const override;

private:
    int correctionIterations_;
};

class LeastSquaresGradient final : public GradientScheme {
public:
    std::vector<ScalarGradient> scalar(const ScalarField& field) const override;
    std::vector<VectorGradient> vector(const VectorField& field) const override;
};

// None/BarthJespersen/Venkatakrishnan limit the reconstruction gradient cell by cell; VanLeer/VanAlbada/Minmod are
// face-based TVD limiters psi(r) of the gradient ratio r = 2 grad(phi)_C.d/(phi_D - phi_C) - 1 (see Operators.hpp).
enum class GradientLimiter { None, BarthJespersen, Venkatakrishnan, VanLeer, VanAlbada, Minmod };
inline bool isFaceTvdLimiter(GradientLimiter limiter) {
    return limiter == GradientLimiter::VanLeer || limiter == GradientLimiter::VanAlbada ||
           limiter == GradientLimiter::Minmod;
}

GradientLimiter readGradientLimiter(const Config& config);
bool useBarthJespersenLimiter(const Config& config);
std::vector<ScalarGradient> applyGradientLimiter(const ScalarField& field,
                                                 std::vector<ScalarGradient> gradients,
                                                 GradientLimiter limiter);
std::vector<VectorGradient> applyGradientLimiter(const VectorField& field,
                                                 std::vector<VectorGradient> gradients,
                                                 GradientLimiter limiter);
std::vector<ScalarGradient> applyBarthJespersenLimiter(const ScalarField& field,
                                                       std::vector<ScalarGradient> gradients);
std::vector<VectorGradient> applyBarthJespersenLimiter(const VectorField& field,
                                                       std::vector<VectorGradient> gradients);

// Symmetric second-derivative tensor of a scalar field, estimated by a least-squares fit of the cell gradients.
struct Hessian2 {
    double xx = 0.0;
    double xy = 0.0;
    double yy = 0.0;
    Hessian2& operator+=(const Hessian2& other) { xx += other.xx; xy += other.xy; yy += other.yy; return *this; }
    Hessian2 operator+(const Hessian2& other) const { return {xx + other.xx, xy + other.xy, yy + other.yy}; }
    Hessian2 operator*(double factor) const { return {xx * factor, xy * factor, yy * factor}; }
    // v = n . H . w
    double bilinear(const Vector2& n, const Vector2& w) const {
        return n.x * (xx * w.x + xy * w.y) + n.y * (xy * w.x + yy * w.y);
    }
};
// Quadratic least-squares fit  phi_j - phi_P = g.d_j + d_j.H.d_j/2  over the vertex-neighbour cells (and Dirichlet
// boundary faces); exact for quadratic fields. Cells with a rank-deficient stencil get H = 0.
std::vector<Hessian2> estimateHessian(const ScalarField& field);

// Skewness correction of the diffusive face flux. A two-point (compact) normal derivative approximates the gradient at
// the point f' where the line between the cell centres crosses the face, not at the face centre f. On a mesh whose
// centre-to-centre lines do not pass through the face centres (e.g. a triangulation with centroids) the sum over the
// faces of the resulting error does not cancel, so the Laplacian is inconsistent. The correction
//   n . H . (x_f - x_f') * A
// restores second-order consistency; hessian arrays come from estimateHessian.
double skewDiffusionCorrection(const Mesh& mesh, std::size_t faceIndex, const std::vector<Hessian2>& hessian);

// Smooth saturation of an explicit correction: equals `term` for |term| << bound and tends to +-bound otherwise.
// A hard clamp would make the deferred correction non-smooth in the solution and can stall steady iterations.
inline double saturateCorrection(double term, double bound) {
    if (!(bound > 0.0)) return 0.0;
    return bound * std::tanh(term / bound);
}

std::unique_ptr<GradientScheme> makeGradientScheme(const std::string& name);

} // namespace mp
