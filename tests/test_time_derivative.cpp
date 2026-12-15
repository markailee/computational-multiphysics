#include "TestHarness.hpp"

#include "fvm/TimeDerivative.hpp"

using mp::TimeDerivative;

TEST(steady_has_no_time_terms) {
    const auto k = TimeDerivative("steady").coefficients(0.1, true);
    CHECK(k.current == 0.0 && k.previous == 0.0 && k.previousPrevious == 0.0);
    CHECK(TimeDerivative("steady").isSteady());
}

TEST(euler_coefficients) {
    const auto k = TimeDerivative("euler").coefficients(0.25, true);
    CHECK_NEAR(k.current, 4.0, 1e-14);
    CHECK_NEAR(k.previous, 4.0, 1e-14);
    CHECK_NEAR(k.previousPrevious, 0.0, 0.0);
    CHECK(TimeDerivative("backward_euler").scheme() == mp::TimeScheme::Euler);
}

TEST(bdf2_coefficients_and_euler_start) {
    const double dt = 0.5;
    const auto k = TimeDerivative("BDF2").coefficients(dt, true);
    CHECK_NEAR(k.current, 1.5 / dt, 1e-14);
    CHECK_NEAR(k.previous, 2.0 / dt, 1e-14);
    CHECK_NEAR(k.previousPrevious, -0.5 / dt, 1e-14);
    // first step has no u^{n-2}: falls back to Euler
    const auto first = TimeDerivative("bdf2").coefficients(dt, false);
    CHECK_NEAR(first.current, 1.0 / dt, 1e-14);
    CHECK_NEAR(first.previousPrevious, 0.0, 0.0);
}

TEST(coefficients_are_consistent_with_constants) {
    // d/dt of a constant must vanish: current - previous - previousPrevious_term == 0
    for (const char* name : {"euler", "bdf2"}) {
        const auto k = TimeDerivative(name).coefficients(0.1, true);
        // BDF2 form: a*u^{n+1} - b*u^n - c*u^{n-1}  with c stored as negative of -c
        CHECK_NEAR(k.current - k.previous - k.previousPrevious, 0.0, 1e-12);
    }
}

TEST(bdf2_is_exact_for_quadratics) {
    const double dt = 0.1;
    const auto k = TimeDerivative("bdf2").coefficients(dt, true);
    auto u = [](double t) { return 3.0 * t * t - 2.0 * t + 1.0; };
    const double t = 0.7;
    const double derivative = k.current * u(t + dt) - k.previous * u(t) - k.previousPrevious * u(t - dt);
    CHECK_NEAR(derivative, 6.0 * (t + dt) - 2.0, 1e-10);
}

TEST(invalid_input_throws) {
    CHECK_THROWS(TimeDerivative("rk4"));
    CHECK_THROWS(TimeDerivative("euler").coefficients(0.0, false));
}
