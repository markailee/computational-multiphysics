#pragma once

#include "coupling/CoupledPhysics.hpp"
#include "coupling/InterfaceMapper.hpp"

#include <cmath>
#include <vector>

namespace mp {

// Time-stepping bookkeeping shared by the coupled drivers (textbook Chap. 8, Sec. 8.2).
struct StepInfo {
    int step = 0;          // 0 for a steady solve, 1..N for transient steps
    double time = 0.0;
    double dt = 0.0;
    bool transient = false;
};

struct TimeSchedule {
    int steps = 0;
    double dt = 0.0;
    // N = ceil(T/dt) equal steps, so the last step lands exactly on T.
    static TimeSchedule fromEndTime(double endTime, double requestedDt) {
        TimeSchedule schedule;
        schedule.steps = static_cast<int>(std::ceil(endTime / requestedDt - 1.0e-12));
        schedule.dt = endTime / schedule.steps;
        return schedule;
    }
};

// One coupling algorithm = what is exchanged and how it is judged converged. The partitioned
// skeleton (snapshot, rollback, commit, the Aitken object, the iteration cap) belongs to
// CouplingKernel; a scheme implements the physics-specific parts:
//
//   beginStep : initialise the interface state x for the step (after the snapshot)
//   beforeRestore : (optional) read predicted fields before they are rolled back
//   iterate   : ONE partitioned pass: exchange x with the sub-solvers, advance them, form the
//               predicted interface state, relax it into x (typically with `aitken.update`),
//               log, and return true when converged. The order of these sub-steps is the
//               scheme's own (CHT predicts before it solves, FSI solves before it predicts).
//   endStep   : post-processing after the step is committed
class CouplingScheme {
public:
    virtual ~CouplingScheme() = default;

    virtual void beginStep(const StepInfo& info, std::vector<double>& state) {
        (void)info; (void)state;
    }
    // Called right before the participants are rolled back for pass `iteration` (>= 2): the last
    // chance to read the *predicted* fields of the previous pass.
    virtual void beforeRestore(const StepInfo& info, int iteration) {
        (void)info; (void)iteration;
    }
    virtual bool iterate(const StepInfo& info, int iteration, std::vector<double>& state,
                         AitkenRelaxation& aitken) = 0;
    virtual void endStep(const StepInfo& info, int iterationsUsed, std::vector<double>& state) {
        (void)info; (void)iterationsUsed; (void)state;
    }
};

struct KernelOptions {
    int maxIterations = 40;
    double initialOmega = 0.5;
    double minOmega = 0.05;
    double maxOmega = 1.0;
    // Roll back also before the first pass of a step (needed by solvers whose trial step
    // commits internally and that were snapshotted just before).
    bool restoreBeforeFirstPass = false;
};

class CouplingKernel {
public:
    CouplingKernel(std::vector<CoupledPhysics*> participants, std::vector<double> initialState,
                   KernelOptions options)
        : participants_(std::move(participants)), state_(std::move(initialState)), options_(options),
          aitken_(options.initialOmega, options.minOmega, options.maxOmega) {}

    // Runs one (sub-iterated) coupling step. Transient steps snapshot the participants, restore
    // them before every re-pass, and commit them at the end; steady solves touch none of that.
    int runStep(CouplingScheme& scheme, const StepInfo& info);

    std::vector<double>& state() { return state_; }
    AitkenRelaxation& aitken() { return aitken_; }

private:
    std::vector<CoupledPhysics*> participants_;
    std::vector<double> state_;
    KernelOptions options_;
    AitkenRelaxation aitken_;
};

} // namespace mp
