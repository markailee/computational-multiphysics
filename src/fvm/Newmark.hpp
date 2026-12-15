#pragma once

#include "fvm/PetscLinearSystem.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace mp {

// Newmark-beta update coefficients for  M a + C v + K u = f  (textbook Chap4 Sec. on dynamics),
//   a_{n+1} = a0 (u_{n+1}-u_n) - a2 v_n - a3 a_n
//   v_{n+1} = a1 (u_{n+1}-u_n) - a4 v_n - a5 a_n
// and effective system  (K + a0 M + a1 C) u_{n+1} = f + M (a0 u + a2 v + a3 a) + C (a1 u + a4 v + a5 a).
// The expressions are kept in exactly the order used by the solvers before they shared this
// header, so results are bit-identical.
struct NewmarkCoefficients {
    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, a4 = 0.0, a5 = 0.0;

    NewmarkCoefficients() = default;
    NewmarkCoefficients(double beta, double gamma, double dt)
        : a0(1.0 / (beta * dt * dt)), a1(gamma / (beta * dt)), a2(1.0 / (beta * dt)),
          a3(1.0 / (2.0 * beta) - 1.0), a4(gamma / beta - 1.0), a5(0.5 * dt * (gamma / beta - 2.0)) {}

    // Terms multiplying the mass and damping matrices on the right-hand side.
    double massHistory(double u, double v, double a) const { return a0 * u + a2 * v + a3 * a; }
    double dampingHistory(double u, double v, double a) const { return a1 * u + a4 * v + a5 * a; }
    // Updated acceleration / velocity given the new and old displacement.
    double acceleration(double uNext, double u, double v, double a) const {
        return a0 * (uNext - u) - a2 * v - a3 * a;
    }
    double velocity(double uNext, double u, double v, double a) const {
        return a1 * (uNext - u) - a4 * v - a5 * a;
    }
};

// Effective matrix (before Dirichlet pinning) that stays valid while dt is unchanged.
class EffectiveMatrixCache {
public:
    SparseMatrix raw;

    bool stale(double dt) const { return !valid_ || std::abs(dt - dt_) > 1.0e-14 * std::max(1.0, dt); }
    void markBuilt(double dt) {
        dt_ = dt;
        valid_ = true;
    }
    void invalidate() { valid_ = false; }

    // raw = K + a0 M + a1 C  (M lumped, stored as a vector; C sparse)
    void buildNewmark(const SparseMatrix& stiffness, const std::vector<double>& lumpedMass,
                      const SparseMatrix& damping, const NewmarkCoefficients& c) {
        raw = stiffness;
        const int count = static_cast<int>(lumpedMass.size());
        for (int row = 0; row < count; ++row) {
            raw.add(row, row, c.a0 * lumpedMass[row]);
            for (const auto& [column, value] : damping.row(row)) raw.add(row, column, c.a1 * value);
        }
    }

private:
    double dt_ = -1.0;
    bool valid_ = false;
};

} // namespace mp
