#include "TestHarness.hpp"

#include "fvm/Newmark.hpp"

#include <cmath>

using mp::NewmarkCoefficients;

TEST(newmark_average_acceleration_coefficients) {
    const double dt = 0.1;
    const NewmarkCoefficients c(0.25, 0.5, dt);
    CHECK_NEAR(c.a0, 400.0, 1e-9);
    CHECK_NEAR(c.a1, 20.0, 1e-12);
    CHECK_NEAR(c.a2, 40.0, 1e-12);
    CHECK_NEAR(c.a3, 1.0, 1e-14);
    CHECK_NEAR(c.a4, 1.0, 1e-14);
    CHECK_NEAR(c.a5, 0.0, 1e-14);
}

TEST(newmark_single_dof_oscillator_conserves_energy) {
    // m u'' + k u = 0 with the average-acceleration scheme is unconditionally stable and
    // exactly energy conserving.
    const double m = 2.0, k = 50.0, dt = 0.05;
    const NewmarkCoefficients c(0.25, 0.5, dt);
    double u = 1.0, v = 0.0, a = -k * u / m;
    const double energy0 = 0.5 * m * v * v + 0.5 * k * u * u;
    for (int step = 0; step < 2000; ++step) {
        // (k + a0 m) u1 = m (a0 u + a2 v + a3 a)
        const double next = m * c.massHistory(u, v, a) / (k + c.a0 * m);
        const double aNext = c.acceleration(next, u, v, a);
        const double vNext = c.velocity(next, u, v, a);
        u = next; v = vNext; a = aNext;
    }
    CHECK_NEAR(0.5 * m * v * v + 0.5 * k * u * u, energy0, 1e-9 * energy0);
}

TEST(newmark_reproduces_a_quadratic_motion_exactly) {
    // u(t) = 1 + 2t + 3t^2: constant acceleration is integrated exactly for beta=1/4, gamma=1/2
    const double dt = 0.2;
    const NewmarkCoefficients c(0.25, 0.5, dt);
    double u = 1.0, v = 2.0, a = 6.0;
    const double next = 1.0 + 2.0 * dt + 3.0 * dt * dt;
    CHECK_NEAR(c.acceleration(next, u, v, a), 6.0, 1e-12);
    CHECK_NEAR(c.velocity(next, u, v, a), 2.0 + 6.0 * dt, 1e-12);
}

TEST(effective_matrix_cache_tracks_dt) {
    mp::EffectiveMatrixCache cache;
    CHECK(cache.stale(0.1));
    cache.markBuilt(0.1);
    CHECK(!cache.stale(0.1));
    CHECK(cache.stale(0.2));
    cache.invalidate();
    CHECK(cache.stale(0.1));
}

TEST(effective_matrix_is_K_plus_a0_M_plus_a1_C) {
    mp::SparseMatrix K(2), C(2);
    K.add(0, 0, 3.0); K.add(0, 1, -1.0); K.add(1, 0, -1.0); K.add(1, 1, 3.0);
    C.add(0, 0, 0.5); C.add(1, 1, 0.5);
    const std::vector<double> M{2.0, 4.0};
    const NewmarkCoefficients c(0.25, 0.5, 0.1);
    mp::EffectiveMatrixCache cache;
    cache.buildNewmark(K, M, C, c);
    CHECK_NEAR(cache.raw.diagonal(0), 3.0 + c.a0 * 2.0 + c.a1 * 0.5, 1e-9);
    CHECK_NEAR(cache.raw.diagonal(1), 3.0 + c.a0 * 4.0 + c.a1 * 0.5, 1e-9);
    CHECK_NEAR(cache.raw.row(0).at(1), -1.0, 0.0);
}
