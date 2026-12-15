#pragma once

#include "flow/multiphase/MultiphaseModel.hpp"

namespace mp {

class AlgebraicSlipModel final : public MultiphaseModel {
public:
    AlgebraicSlipModel(const Mesh& mesh, const Config& config);

    std::string name() const override { return "algebraic-slip"; }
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
    const VectorField& slipVelocity(std::size_t phase) const;

private:
    void applyInitialRegions();
    void updateBoundaries(ScalarField& field) const;
    void computeSlipAndDrift(const MaterialModel& material, const Vector2& gravity,
                             const std::vector<double>& mixDensity);

    const Mesh& mesh_;
    const Config& config_;
    double particleDiameter_ = 1.0e-4;
    double maxPacking_ = 0.63;
    double hinderedExponent_ = 0.0;
    double diffusivity_ = 0.0;
    double maxCourantSubstep_ = 0.25;
    std::vector<bool> boundaryDirichlet_;
    std::vector<double> boundaryValues_;

    ScalarField alphaDispersed_;
    ScalarField alphaContinuous_;
    ScalarField previousAlpha_;
    ScalarField oldAlpha_;
    VectorField slipVelocity_;
    VectorField driftVelocityDispersed_;
    VectorField driftVelocityContinuous_;
    VectorField driftMomentumSource_;

    std::vector<double> savedAlpha_;
    std::vector<double> savedOldAlpha_;
    double change_ = 0.0;
    bool initialized_ = false;
};

} // namespace mp
