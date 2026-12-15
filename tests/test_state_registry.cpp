#include "TestHarness.hpp"

#include "fvm/StateRegistry.hpp"

#include <vector>

using mp::StateRegistry;

TEST(registry_captures_and_restores_vectors_and_scalars) {
    std::vector<double> u{1.0, 2.0, 3.0};
    std::vector<int> flags{1, 0, 1};
    double time = 0.5;
    StateRegistry state;
    state.track("u", u);
    state.track("flags", flags);
    state.track("time", time);
    CHECK(state.size() == 3);

    state.capture();
    u = {9.0, 9.0};          // even a size change must be rolled back
    flags[1] = 7;
    time = 4.0;
    state.apply();
    CHECK(u.size() == 3 && u[0] == 1.0 && u[2] == 3.0);
    CHECK(flags[1] == 0);
    CHECK(time == 0.5);
}

TEST(registry_apply_before_capture_is_a_noop) {
    std::vector<double> u{1.0};
    StateRegistry state;
    state.track("u", u);
    CHECK(!state.captured());
    u[0] = 5.0;
    state.apply();
    CHECK(u[0] == 5.0);
}

TEST(registry_keeps_the_latest_capture_and_can_restore_repeatedly) {
    std::vector<double> u{1.0};
    StateRegistry state;
    state.track("u", u);
    state.capture();
    u[0] = 2.0;
    state.capture(); // new snapshot replaces the old one
    u[0] = 3.0;
    state.apply();
    CHECK(u[0] == 2.0);
    u[0] = 8.0;
    state.apply(); // restoring does not consume the snapshot (iterative sub-cycling)
    CHECK(u[0] == 2.0);
}

TEST(registry_reports_registered_names) {
    double a = 0.0, b = 0.0;
    StateRegistry state;
    state.track("alpha", a);
    state.track("beta", b);
    const auto names = state.names();
    CHECK(names.size() == 2 && names[0] == "alpha" && names[1] == "beta");
}
