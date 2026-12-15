#pragma once

#include "flow/multiphase/MultiphaseModel.hpp"

namespace mp {

class EulerEulerModel final : public MultiphaseModel {
public:
    EulerEulerModel(const Mesh& mesh, const Config& config);

    std::string name() const override { return "euler-euler"; }
    void initialize(MaterialModel& material) override;
    void beginOuterIteration() override;
    void solve(MultiphaseContext& context) override;
    void updateProperties(MaterialModel& material,
                          std::vector<double>& density,
                          std::vector<double>& viscosity) const override;
    Vector2 momentumSource(std::size_t cell) const override;
    void updateTimeHistory() override;
    void saveState() override;
    void restoreState() override;
    double change() const override { return change_; }
    void appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                            std::map<std::string, const VectorField*>& vectors) const override;

    const ScalarField& phaseFraction(std::size_t phase) const;
    const VectorField& phaseVelocity(std::size_t phase) const;
    const VectorField& interphaseMomentumTransfer(std::size_t phase) const;

private:
    void applyInitialRegions();
    void updateAlphaBoundaries(ScalarField& field) const;

    const Mesh& mesh_;
    const Config& config_;
    double particleDiameter_ = 1.0e-3;
    double maxPacking_ = 0.63;
    double phaseRelaxation_ = 0.7;
    double maxCourantSubstep_ = 0.25;
    std::vector<bool> boundaryDirichlet_;
    std::vector<double> boundaryValues_;

    ScalarField alphaContinuous_;
    ScalarField alphaDispersed_;
    ScalarField previousAlpha_;
    ScalarField oldAlpha_;
    VectorField velocityContinuous_;
    VectorField velocityDispersed_;
    VectorField oldVelocityContinuous_;
    VectorField oldVelocityDispersed_;
    VectorField interphaseTransferContinuous_;
    VectorField interphaseTransferDispersed_;
    VectorField driftMomentumSource_;

    std::vector<double> savedAlpha_;
    std::vector<double> savedOldAlpha_;
    std::vector<Vector2> savedVel0_;
    std::vector<Vector2> savedVel1_;
    std::vector<Vector2> savedOldVel0_;
    std::vector<Vector2> savedOldVel1_;
    double change_ = 0.0;
    bool initialized_ = false;
};

} // namespace mp
