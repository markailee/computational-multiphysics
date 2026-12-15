#pragma once

#include "flow/ChemistryModel.hpp"
#include "flow/MultiSpeciesModel.hpp"
#include "fvm/Config.hpp"
#include "fvm/Field.hpp"
#include "fvm/Gradient.hpp"
#include "fvm/PetscLinearSystem.hpp"
#include "fvm/TimeDerivative.hpp"
#include "material/MaterialModel.hpp"

#include <vector>

namespace mp {

enum class EnergyBoundaryType { FixedValue, ZeroGradient, FixedHeatFlux, TotalTemperature };

struct EnergyBoundaryCondition {
    EnergyBoundaryType type = EnergyBoundaryType::ZeroGradient;
    double value = 300.0;
};

class EnergyModel final {
public:
    EnergyModel(const Mesh& mesh, const Config& config, bool compressible);

    void initialize(const VectorField& velocity, const std::vector<double>& heatCapacity,
                    const MaterialModel* material = nullptr, const MultiSpeciesModel* species = nullptr);
    void beginIteration();
    void updateBoundaries(const VectorField& velocity, const std::vector<double>& heatCapacity,
                          const MaterialModel* material = nullptr, const MultiSpeciesModel* species = nullptr);
    LinearSolveInfo solve(double dt, bool hasOldOld, const std::vector<double>& massFlux,
                          const GradientScheme& gradient, const std::vector<double>& density,
                          const std::vector<double>& oldDensity, const std::vector<double>& oldOldDensity,
                          const std::vector<double>& viscosity, const std::vector<double>& conductivity,
                          const std::vector<double>& heatCapacity, const ScalarField* turbulentViscosity,
                          const VectorField& velocity, const ScalarField& pressure,
                          const ScalarField& oldPressure, const ScalarField& oldOldPressure,
                          const Vector2& bodyForce, const MaterialModel* material = nullptr,
                          const MultiSpeciesModel* species = nullptr,
                          const ChemistryModel* chemistry = nullptr,
                          const std::vector<double>* oldVolumes = nullptr,
                          const std::vector<double>* oldOldVolumes = nullptr);
    void updateTimeHistory();
    void setInterfaceTemperature(int patchIndex, const std::vector<double>& faceTemperatures);
    void setInterfaceHeatFlux(int patchIndex, const std::vector<double>& inwardHeatFlux);
    void clearInterfaceOverrides();
    void setCellHeatSource(const std::vector<double>& heatSource);
    void setVolumetricHeatSink(double gamma, double referenceTemp);
    double volumetricHeatSinkCoeff() const { return volumetricSinkCoeff_; }
    double volumetricHeatSinkTemp() const { return volumetricSinkTemp_; }
    void saveState();
    void restoreState();

    ScalarField& temperature() { return temperature_; }
    const ScalarField& temperature() const { return temperature_; }
    const ScalarField& oldTemperature() const { return oldTemperature_; }
    const ScalarField& totalEnthalpy() const { return totalEnthalpy_; }
    bool includeFormationEnthalpy() const { return includeFormationEnthalpy_; }
    double turbulentPrandtl() const { return turbulentPrandtl_; }
    bool isTotalTemperature(std::size_t faceIndex) const;
    double boundaryValue(std::size_t faceIndex) const;
    double change() const { return change_; }
    bool temperatureLimited() const { return temperatureLimited_; }
    int linearIterations() const { return linearIterations_; }
    double linearResidual() const { return linearResidual_; }

private:
    EnergyBoundaryCondition readBoundary(const std::string& patch) const;
    void applyInitialRegions();
    void updateKineticEnergy(const VectorField& velocity);

    const Mesh& mesh_;
    const Config& config_;
    bool compressible_ = false;
    bool includeFormationEnthalpy_ = true;
    double relaxation_;
    double turbulentPrandtl_;
    double heatSource_;
    double volumetricSinkCoeff_ = 0.0;
    double volumetricSinkTemp_ = 300.0;
    std::vector<double> cellHeatSource_;
    bool viscousDissipation_;
    double linearRelativeTolerance_;
    double linearAbsoluteTolerance_;
    int maximumLinearIterations_;
    TimeDerivative timeDerivative_;

    ScalarField temperature_;
    ScalarField previousTemperature_;
    ScalarField oldTemperature_;
    ScalarField oldOldTemperature_;
    ScalarField totalEnthalpy_;
    ScalarField previousEnthalpy_;
    ScalarField oldEnthalpy_;
    ScalarField oldOldEnthalpy_;
    ScalarField kineticEnergy_;
    std::vector<EnergyBoundaryCondition> boundaries_;
    std::vector<double> diffusivity_;
    std::vector<double> source_;
    std::vector<double> additionalFaceFlux_;
    std::vector<double> destruction_;
    std::vector<char> constrainedCells_;
    std::vector<double> constrainedValues_;
    std::vector<double> interfaceTemp_;
    std::vector<char> hasInterfaceTemp_;
    std::vector<double> interfaceFlux_;
    std::vector<char> hasInterfaceFlux_;
    std::vector<double> savedTemp_;
    std::vector<double> savedOldTemp_;
    std::vector<double> savedOldOldTemp_;
    std::vector<double> savedEnthalpy_;
    std::vector<double> savedOldEnthalpy_;
    std::vector<double> savedOldOldEnthalpy_;
    PetscLinearSystem energySystem_;

    double change_ = 0.0;
    int linearIterations_ = 0;
    double linearResidual_ = 0.0;
    bool initialized_ = false;
    bool temperatureLimited_ = false;
};

} // namespace mp
