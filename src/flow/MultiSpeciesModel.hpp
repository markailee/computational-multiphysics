#pragma once

#include "flow/ChemistryModel.hpp"
#include "fvm/Config.hpp"
#include "fvm/Field.hpp"
#include "fvm/Gradient.hpp"
#include "fvm/PetscLinearSystem.hpp"
#include "fvm/TimeDerivative.hpp"
#include "material/MaterialModel.hpp"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace mp {

struct SpeciesBoundaryCondition {
    bool fixedValue = false;
    std::vector<double> massFractions;
};

class MultiSpeciesModel final {
public:
    MultiSpeciesModel(const Mesh& mesh, const Config& config, std::shared_ptr<MaterialModel> material);

    void initialize();
    void updateBoundaries();
    void beginIteration();
    void solve(double dt, bool hasOldOld, const std::vector<double>& massFlux,
               const GradientScheme& gradient, double carrierDensity,
               const ScalarField* turbulentViscosity,
               const std::vector<double>* oldVolumes = nullptr,
               const std::vector<double>* oldOldVolumes = nullptr);
    void solve(double dt, bool hasOldOld, const std::vector<double>& massFlux,
               const GradientScheme& gradient, const std::vector<double>& density,
               const std::vector<double>& oldDensity, const std::vector<double>& oldOldDensity,
               const ScalarField* temperature, const ScalarField* pressure,
               const ScalarField* turbulentViscosity, const ChemistryModel* chemistry,
               const std::vector<double>* oldVolumes = nullptr,
               const std::vector<double>* oldOldVolumes = nullptr);
    void updateProperties(const ScalarField* temperature = nullptr, const ScalarField* pressure = nullptr);
    void updateTimeHistory();
    void saveState();
    void restoreState();
    void appendOutputFields(std::map<std::string, const ScalarField*>& scalars) const;

    std::size_t count() const { return fields_.size(); }
    ScalarField& massFraction(std::size_t species) { return fields_.at(species); }
    const ScalarField& massFraction(std::size_t species) const { return fields_.at(species); }
    const std::vector<ScalarField>& massFractions() const { return fields_; }
    const std::vector<ScalarField>& oldMassFractions() const { return oldFields_; }
    std::vector<double> cellMassFractions(std::size_t cell) const;
    std::vector<double> boundaryMassFractions(std::size_t faceIndex) const;
    const std::vector<std::vector<double>>& diffusiveFaceFluxes() const { return diffusiveFaceFluxes_; }
    const std::vector<std::vector<double>>& gradientFaceFluxes() const { return gradientFaceFluxes_; }
    double change() const { return change_; }
    double compositionError() const { return compositionError_; }
    double minimumMassFraction() const { return minimumMassFraction_; }
    double maximumMassFraction() const { return maximumMassFraction_; }
    bool bounded(double tolerance) const;
    int linearIterations() const { return linearIterations_; }
    double linearResidual() const { return linearResidual_; }
    const std::vector<double>& linearResiduals() const { return linearResiduals_; }

private:
    SpeciesBoundaryCondition readBoundary(const std::string& patch) const;
    void applyInitialRegions();
    void updateFieldBoundaries(std::size_t species);
    void updateBackgroundSpecies();
    void computeTransportDiffusivities(const std::vector<double>& density, const ScalarField* turbulentViscosity);
    void computeCorrectionFluxes(const GradientScheme& gradient);
    void updateDiagnostics();

    const Mesh& mesh_;
    const Config& config_;
    std::shared_ptr<MaterialModel> material_;
    std::size_t speciesCount_ = 0;
    double temperature_;
    double thermodynamicPressure_;
    double relaxation_;
    double turbulentSchmidt_;
    double linearRelativeTolerance_;
    double linearAbsoluteTolerance_;
    int maximumLinearIterations_;
    TimeDerivative timeDerivative_;

    std::vector<ScalarField> fields_;
    std::vector<ScalarField> previousFields_;
    std::vector<ScalarField> oldFields_;
    std::vector<ScalarField> oldOldFields_;
    std::vector<ScalarField> molecularDiffusivityFields_;
    std::vector<SpeciesBoundaryCondition> boundaries_;
    ScalarField densityField_;
    ScalarField viscosityField_;
    ScalarField conductivityField_;
    ScalarField heatCapacityField_;

    std::vector<std::vector<double>> diffusivities_;
    std::vector<std::vector<double>> correctionFluxes_;
    std::vector<std::vector<double>> diffusiveFaceFluxes_;
    std::vector<std::vector<double>> gradientFaceFluxes_;
    std::vector<std::vector<ScalarGradient>> gradients_;
    std::vector<double> source_;
    std::vector<double> destruction_;
    std::vector<char> constrainedCells_;
    std::vector<double> constrainedValues_;
    PetscLinearSystem transportSystem_;

    std::vector<std::vector<double>> savedFields_;
    std::vector<std::vector<double>> savedOldFields_;
    std::vector<std::vector<double>> savedOldOldFields_;
    double change_ = 0.0;
    double compositionError_ = 0.0;
    double minimumMassFraction_ = 0.0;
    double maximumMassFraction_ = 1.0;
    int linearIterations_ = 0;
    double linearResidual_ = 0.0;
    std::vector<double> linearResiduals_;
    bool initialized_ = false;
};

std::unique_ptr<MultiSpeciesModel> makeMultiSpeciesModel(const Mesh& mesh, const Config& config,
                                                         std::shared_ptr<MaterialModel> material);

} // namespace mp
