#pragma once

#include "flow/multiphase/MultiphaseModel.hpp"

namespace mp {

class VofModel final : public MultiphaseModel {
public:
    VofModel(const Mesh& mesh, const Config& config);

    std::string name() const override { return "vof"; }
    void initialize(MaterialModel& material) override;
    void beginOuterIteration() override;
    void solve(MultiphaseContext& context) override;
    void updateProperties(MaterialModel& material,
                          std::vector<double>& density,
                          std::vector<double>& viscosity) const override;
    Vector2 momentumSource(std::size_t cell) const override;
    double faceBodyForceJump(std::size_t faceIndex) const override;
    void updateTimeHistory() override;
    void saveState() override;
    void restoreState() override;
    double change() const override { return change_; }
    void appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                            std::map<std::string, const VectorField*>& vectors) const override;

    const ScalarField& volumeFraction(std::size_t phase) const;
    const VectorField& surfaceTensionForce() const { return surfaceTension_; }
    const ScalarField& curvature() const { return curvature_; }

private:
    void applyInitialRegions();
    void updateBoundaries(ScalarField& field) const;
    void computeSurfaceTension(const GradientScheme& gradient);

    const Mesh& mesh_;
    const Config& config_;
    double surfaceTensionCoeff_ = 0.0;
    double cicsamK_ = 1.0;
    int curvatureSmoothingPasses_ = 2;
    double maxCourantSubstep_ = 0.25;
    std::vector<bool> boundaryDirichlet_;
    std::vector<double> boundaryValues_;

    ScalarField alpha_;
    ScalarField alphaSecondary_;
    ScalarField previousAlpha_;
    ScalarField oldAlpha_;
    ScalarField curvature_;
    VectorField surfaceTension_;
    // Face-normal surface-tension force sigma*kappa_f*(alpha_N-alpha_O)/delta_f. The same face value feeds both the
    // cell-centred force reconstruction and the Rhie-Chow face jump, which is what makes the force balanced.
    std::vector<double> faceSurfaceTension_;
    ScalarField densityField_;
    ScalarField viscosityField_;

    std::vector<double> savedAlpha_;
    std::vector<double> savedOldAlpha_;
    double change_ = 0.0;
    bool initialized_ = false;
};

} // namespace mp
