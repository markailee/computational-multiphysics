#pragma once

#include "acoustic/AcousticSolver.hpp"
#include "elastic/ElasticSolver.hpp"
#include "flow/SimpleSolver.hpp"
#include "heat/SolidHeatSolver.hpp"
#include "neutron/NeutronSolver.hpp"

#include <stdexcept>

namespace mp {

// The uniform face a physics solver shows to the coupling layer.
//
// The solvers keep their historical method names; each adapter below translates them to one
// vocabulary so that a coupling algorithm can be written once for "a set of participants":
//
//   snapshot()           remember the state at the start of a time step
//   restore()            roll back to that snapshot before re-solving (sub-iteration)
//   trialStep(dt, n)     advance one transient step from the snapshot (n = inner iteration cap)
//   steadyStep(n)        solve the steady problem with the current interface data
//   commit(dt)           accept the converged step (shift time levels)
//   commitsInTrialStep() true if the solver accepts the step inside trialStep() itself
//                        (ElasticSolver/AcousticSolver: restore() is then what undoes it)
class CoupledPhysics {
public:
    virtual ~CoupledPhysics() = default;
    virtual const char* name() const = 0;
    virtual void snapshot() = 0;
    virtual void restore() = 0;
    virtual void trialStep(double dt, int subIterations) = 0;
    virtual void steadyStep(int subIterations) = 0;
    virtual void commit(double dt) { (void)dt; }
    virtual bool commitsInTrialStep() const { return false; }
};

class FlowPhysics final : public CoupledPhysics {
public:
    explicit FlowPhysics(SimpleSolver& solver) : solver_(solver) {}
    const char* name() const override { return "flow"; }
    void snapshot() override { solver_.saveState(); }
    void restore() override { solver_.restoreState(); }
    void trialStep(double dt, int n) override { solver_.advanceCoupledStep(dt, n); }
    void steadyStep(int n) override { solver_.solveSteadyStep(n); }
    void commit(double dt) override { solver_.commitTimeStep(dt); }

private:
    SimpleSolver& solver_;
};

class SolidHeatPhysics final : public CoupledPhysics {
public:
    explicit SolidHeatPhysics(SolidHeatSolver& solver) : solver_(solver) {}
    const char* name() const override { return "solid_heat"; }
    void snapshot() override { solver_.saveState(); }
    void restore() override { solver_.restoreState(); }
    void trialStep(double dt, int n) override { solver_.advanceCoupledStep(dt, n); }
    void steadyStep(int n) override { solver_.solveSteadyStep(n); }
    void commit(double dt) override { solver_.commitTimeStep(dt); }

private:
    SolidHeatSolver& solver_;
};

class ElasticPhysics final : public CoupledPhysics {
public:
    explicit ElasticPhysics(ElasticSolver& solver) : solver_(solver) {}
    const char* name() const override { return "elastic"; }
    void snapshot() override { solver_.saveState(); }
    void restore() override { solver_.restoreState(); }
    void trialStep(double dt, int) override { solver_.advance(dt); }
    void steadyStep(int) override { solver_.solveSteadyStep(); }
    bool commitsInTrialStep() const override { return true; }

private:
    ElasticSolver& solver_;
};

class AcousticPhysics final : public CoupledPhysics {
public:
    explicit AcousticPhysics(AcousticSolver& solver) : solver_(solver) {}
    const char* name() const override { return "acoustic"; }
    void snapshot() override { solver_.saveState(); }
    void restore() override { solver_.restoreState(); }
    void trialStep(double dt, int) override { solver_.advance(dt); }
    void steadyStep(int) override {
        throw std::runtime_error("AcousticSolver has no steady coupled step");
    }
    bool commitsInTrialStep() const override { return true; }

private:
    AcousticSolver& solver_;
};

class NeutronPhysics final : public CoupledPhysics {
public:
    explicit NeutronPhysics(NeutronSolver& solver) : solver_(solver) {}
    const char* name() const override { return "neutron"; }
    void snapshot() override { solver_.saveCoupledState(); }
    void restore() override { solver_.restoreCoupledState(); }
    void trialStep(double dt, int) override { solver_.advanceCoupledTransientStep(dt); }
    // The steady "step" of neutronics is the k-eigenvalue problem; k_eff is read back from the solver.
    void steadyStep(int) override { solver_.solveCoupledEigenvalue(); }
    void commit(double dt) override { solver_.commitCoupledTransientStep(dt); }

private:
    NeutronSolver& solver_;
};

} // namespace mp
