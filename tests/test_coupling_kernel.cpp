#include "TestHarness.hpp"

#include "coupling/CouplingKernel.hpp"

#include <string>
#include <vector>

using namespace mp;

namespace {

// Records every call so that the order imposed by the kernel can be asserted.
class RecordingPhysics final : public CoupledPhysics {
public:
    RecordingPhysics(std::string name, std::vector<std::string>& log) : name_(std::move(name)), log_(log) {}
    const char* name() const override { return name_.c_str(); }
    void snapshot() override { log_.push_back(name_ + ".snapshot"); }
    void restore() override { log_.push_back(name_ + ".restore"); }
    void trialStep(double, int) override { log_.push_back(name_ + ".trial"); }
    void steadyStep(int) override { log_.push_back(name_ + ".steady"); }
    void commit(double) override { log_.push_back(name_ + ".commit"); }

private:
    std::string name_;
    std::vector<std::string>& log_;
};

// Converges after `convergeAt` passes; logs its own hooks into the same journal.
class CountingScheme final : public CouplingScheme {
public:
    CountingScheme(std::vector<std::string>& log, int convergeAt) : log_(log), convergeAt_(convergeAt) {}
    void beginStep(const StepInfo&, std::vector<double>&) override { log_.push_back("begin"); }
    void beforeRestore(const StepInfo&, int iteration) override {
        log_.push_back("beforeRestore" + std::to_string(iteration));
    }
    bool iterate(const StepInfo&, int iteration, std::vector<double>& state, AitkenRelaxation&) override {
        log_.push_back("iterate" + std::to_string(iteration));
        state[0] += 1.0;
        return iteration >= convergeAt_;
    }
    void endStep(const StepInfo&, int used, std::vector<double>&) override {
        log_.push_back("end" + std::to_string(used));
    }

private:
    std::vector<std::string>& log_;
    int convergeAt_;
};

std::string join(const std::vector<std::string>& v) {
    std::string s;
    for (const auto& x : v) s += (s.empty() ? "" : " ") + x;
    return s;
}

} // namespace

TEST(transient_step_snapshots_restores_between_passes_and_commits) {
    std::vector<std::string> log;
    RecordingPhysics a("A", log), b("B", log);
    CountingScheme scheme(log, 3);
    CouplingKernel kernel({&a, &b}, {0.0}, {10, 0.5, 0.05, 1.0, false});
    const int used = kernel.runStep(scheme, {1, 0.1, 0.1, true});
    CHECK(used == 3);
    CHECK(join(log) ==
          "A.snapshot B.snapshot begin iterate1 beforeRestore2 A.restore B.restore iterate2 "
          "beforeRestore3 A.restore B.restore iterate3 A.commit B.commit end3");
    CHECK(kernel.state()[0] == 3.0);
}

TEST(restore_before_first_pass_option) {
    std::vector<std::string> log;
    RecordingPhysics a("A", log);
    CountingScheme scheme(log, 1);
    CouplingKernel kernel({&a}, {0.0}, {10, 0.5, 0.05, 1.0, true});
    kernel.runStep(scheme, {1, 0.1, 0.1, true});
    CHECK(join(log) == "A.snapshot begin beforeRestore1 A.restore iterate1 A.commit end1");
}

TEST(steady_solve_neither_snapshots_nor_commits) {
    std::vector<std::string> log;
    RecordingPhysics a("A", log);
    CountingScheme scheme(log, 2);
    CouplingKernel kernel({&a}, {0.0}, {10, 0.5, 0.05, 1.0, false});
    kernel.runStep(scheme, {0, 0.0, 0.0, false});
    CHECK(join(log) == "begin iterate1 iterate2 end2");
}

TEST(iteration_cap_is_respected_and_state_persists_across_steps) {
    std::vector<std::string> log;
    CountingScheme scheme(log, 1000);
    CouplingKernel kernel({}, {0.0}, {4, 0.5, 0.05, 1.0, false});
    CHECK(kernel.runStep(scheme, {1, 0.1, 0.1, true}) == 4);
    CHECK(kernel.runStep(scheme, {2, 0.2, 0.1, true}) == 4);
    CHECK(kernel.state()[0] == 8.0); // the interface state is carried from step to step
}

TEST(time_schedule_lands_exactly_on_the_end_time) {
    const TimeSchedule s = TimeSchedule::fromEndTime(1.0, 0.3);
    CHECK(s.steps == 4);
    CHECK_NEAR(s.dt * s.steps, 1.0, 1e-15);
    const TimeSchedule exact = TimeSchedule::fromEndTime(1.0, 0.25);
    CHECK(exact.steps == 4); // no spurious extra step from round-off
}

TEST(aitken_object_is_reset_for_every_step) {
    struct Probe final : CouplingScheme {
        std::vector<double> omegas;
        bool iterate(const StepInfo&, int, std::vector<double>& x, AitkenRelaxation& aitken) override {
            std::vector<double> pred{x[0] + 1.0};
            aitken.update(x, pred);
            omegas.push_back(aitken.omega());
            return false;
        }
    } probe;
    CouplingKernel kernel({}, {0.0}, {2, 0.6, 0.05, 1.0, false});
    kernel.runStep(probe, {1, 0.1, 0.1, true});
    kernel.runStep(probe, {2, 0.2, 0.1, true});
    CHECK(probe.omegas.size() == 4);
    CHECK_NEAR(probe.omegas[0], 0.6, 1e-12); // first pass of each step uses the initial omega
    CHECK_NEAR(probe.omegas[2], 0.6, 1e-12);
}
