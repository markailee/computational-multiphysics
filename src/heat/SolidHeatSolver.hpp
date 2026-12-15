#pragma once

#include "fvm/Config.hpp"
#include "fvm/Field.hpp"
#include "fvm/Gradient.hpp"
#include "fvm/PetscLinearSystem.hpp"
#include "fvm/PhysicsSolver.hpp"
#include "fvm/TimeDerivative.hpp"

#include <filesystem>
#include <string>
#include <vector>

namespace mp {

enum class SolidHeatBoundaryType { FixedValue, ZeroGradient, FixedHeatFlux, Convection };

struct SolidHeatBoundaryCondition {
    SolidHeatBoundaryType type = SolidHeatBoundaryType::ZeroGradient;
    double value = 300.0;
    double coefficient = 0.0;
};

class SolidHeatSolver final : public PhysicsSolver {
public:
    SolidHeatSolver(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory);

    std::string name() const override { return "solid-heat-fvm"; }
    void initialize() override;
    void advance(double dt) override;
    void write(const std::filesystem::path& file) const override;
    void run();

    // Multi-region coupling interface
    const Mesh& mesh() const { return mesh_; }
    void solveSteadyStep(int maxIterations = 200);
    void advanceCoupledStep(double dt, int maxIterations = 50);
    void saveState();
    void restoreState();
    void commitTimeStep(double dt);
    void updateMeshGeometry();

    void setInterfaceTemperature(int patchIndex, const std::vector<double>& faceTemperatures);
    void setInterfaceHeatFlux(int patchIndex, const std::vector<double>& inwardHeatFlux);
    void clearInterfaceOverrides();
    void setCellHeatSource(const std::vector<double>& heatSource);
    void setCellConductivity(const std::vector<double>& conductivity);
    double totalHeatSource() const;

    std::vector<double> boundaryCellTemperatures(int patchIndex) const;
    std::vector<double> boundaryFaceTemperatures(int patchIndex) const;
    std::vector<double> boundaryConductances(int patchIndex) const;
    std::vector<double> boundaryHeatFluxes(int patchIndex) const; // q leaving solid into interface: k*(T_owner - T_face)/delta
    std::vector<double> nodalTemperature() const;
    const ScalarField& temperature() const { return temperature_; }
    double conductivity() const { return conductivity_; }
    double currentTime() const { return currentTime_; }
    double lastChange() const { return lastChange_; }

private:
    SolidHeatBoundaryCondition readBoundary(const std::string& patch) const;
    void updateBoundaries();
    double solveIteration(double dt);

    const Mesh& mesh_;
    const Config& config_;
    std::filesystem::path caseDirectory_;
    double density_ = 1.0;
    double heatCapacity_ = 1.0;
    double conductivity_ = 1.0;
    double heatSource_ = 0.0;
    std::vector<double> cellConductivity_;
    std::vector<double> cellHeatSource_;
    double relaxation_ = 0.95;
    double tolerance_ = 1.0e-9;
    double linearRelativeTolerance_ = 1.0e-10;
    double linearAbsoluteTolerance_ = 1.0e-13;
    int maximumLinearIterations_ = 1000;
    TimeDerivative timeDerivative_;
    std::unique_ptr<GradientScheme> gradient_;
    std::vector<SolidHeatBoundaryCondition> boundaries_;
    ScalarField temperature_;
    ScalarField previousTemperature_;
    ScalarField oldTemperature_;
    ScalarField oldOldTemperature_;
    std::vector<double> savedTemp_;
    std::vector<double> savedOldTemp_;
    std::vector<double> savedOldOldTemp_;
    double savedTime_ = 0.0;
    bool savedHasOldOld_ = false;
    std::vector<double> interfaceTemp_;
    std::vector<char> hasInterfaceTemp_;
    std::vector<double> interfaceFlux_;
    std::vector<char> hasInterfaceFlux_;
    PetscLinearSystem system_;
    double currentTime_ = 0.0;
    double lastChange_ = 0.0;
    bool initialized_ = false;
    bool hasOldOld_ = false;
};

} // namespace mp
