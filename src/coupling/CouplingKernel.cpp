#include "coupling/CouplingKernel.hpp"

namespace mp {

int CouplingKernel::runStep(CouplingScheme& scheme, const StepInfo& info) {
    const bool transient = info.transient;
    if (transient) {
        for (CoupledPhysics* participant : participants_) participant->snapshot();
    }
    scheme.beginStep(info, state_);
    aitken_.reset();

    int used = 0;
    for (int iteration = 1; iteration <= options_.maxIterations; ++iteration) {
        used = iteration;
        if (transient && (iteration > 1 || options_.restoreBeforeFirstPass)) {
            scheme.beforeRestore(info, iteration);
            for (CoupledPhysics* participant : participants_) participant->restore();
        }
        if (scheme.iterate(info, iteration, state_, aitken_)) break;
    }
    if (transient) {
        for (CoupledPhysics* participant : participants_) participant->commit(info.dt);
    }
    scheme.endStep(info, used, state_);
    return used;
}

} // namespace mp
