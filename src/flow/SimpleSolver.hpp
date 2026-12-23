#pragma once

#include "flow/BoundaryConditions.hpp"
#include "flow/ChemistryModel.hpp"
#include "flow/EnergyModel.hpp"
#include "flow/MultiSpeciesModel.hpp"
#include "flow/TurbulenceModel.hpp"
#include "flow/multiphase/MultiphaseModel.hpp"
#include "fvm/PetscLinearSystem.hpp"
#include "fvm/Config.hpp"
#include "fvm/Gradient.hpp"
#include "fvm/PhysicsSolver.hpp"
#include "fvm/TimeDerivative.hpp"
#include "material/MaterialModel.hpp"

#include <array>
#include <filesystem>
#include <memory>
#include <vector>

namespace mp {

enum class FlowModel { Incompressible, Boussinesq, Compressible };

struct FlowForceDiagnostics {
    Vector2 total;
    Vector2 pressure;
    Vector2 viscous;
};

struct FlowDiagnostics {
    int iterations = 0;
    double velocityChange = 0.0;
    double pressureChange = 0.0;
    double maxCellImbalance = 0.0;
    double netBoundaryFlux = 0.0;
    int momentumLinearIterations = 0;
    int pressureLinearIterations = 0;
    double turbulenceChange = 0.0;
    int turbulenceLinearIterations = 0;
    double speciesChange = 0.0;
    double speciesCompositionError = 0.0;
    double minimumMassFraction = 0.0;
    double maximumMassFraction = 1.0;
    int speciesLinearIterations = 0;
    double temperatureChange = 0.0;
    double densityChange = 0.0;
    int energyLinearIterations = 0;
    bool converged = false;
};

class SimpleSolver final : public PhysicsSolver {
public:
    SimpleSolver(Mesh& mesh, const Config& config, std::filesystem::path caseDirectory);

    std::string name() const override {
        if (flowModel_ == FlowModel::Boussinesq) return "boussinesq-simple";
        if (flowModel_ == FlowModel::Compressible) return "compressible-simple";
        return "incompressible-simple";
    }
    void initialize() override;
    void advance(double dt) override;
    void write(const std::filesystem::path& file) const override;
    void run();

    const FlowDiagnostics& diagnostics() const { return diagnostics_; }
    double currentTime() const { return currentTime_; }

    // Multi-region coupling interface
    const Mesh& mesh() const { return mesh_; }
    Mesh& mutableMesh() { return mesh_; }
    FlowDiagnostics solveSteadyStep(int maxIterations);
    FlowDiagnostics advanceCoupledStep(double dt, int maxIterations);
    void saveState();
    void restoreState();
    void commitTimeStep(double dt);
    void updateMeshGeometry(double dt = 0.0);
    void setMeshMotion(const std::vector<Vector2>& newNodes, double dt);
    void resetTimeHistoryForTransient();
    const std::vector<double>& faceMeshVolumeFlux() const { return faceMeshVolumeFlux_; }

    std::vector<Vector2> boundaryTractions(int patchIndex) const;
    std::vector<double> boundaryPressures(int patchIndex) const;
    std::vector<double> boundaryCellTemperatures(int patchIndex) const;
    std::vector<double> boundaryFaceTemperatures(int patchIndex) const;
    std::vector<double> boundaryConductances(int patchIndex) const;
    std::vector<double> boundaryHeatFluxes(int patchIndex) const;
    void setInterfaceTemperature(int patchIndex, const std::vector<double>& faceTemperatures);
    void setInterfaceHeatFlux(int patchIndex, const std::vector<double>& inwardHeatFlux);
    void setInterfaceVelocity(int patchIndex, const std::vector<Vector2>& faceVelocities);
    void clearInterfaceVelocity();
    void setCellHeatSource(const std::vector<double>& heatSource);
    void setVolumetricHeatSink(double gamma, double referenceTemp);
    std::vector<double> volumetricFlux() const;
    std::vector<double> effectiveDensityField() const;
    std::vector<double> effectiveEddyViscosity() const;
    double referenceDensity() const { return density_; }
    double referenceTemperature() const { return referenceTemperature_; }
    double thermalExpansion() const { return thermalExpansion_; }
    const std::vector<double>& massFlux() const { return massFlux_; }

    const VectorField& velocity() const { return velocity_; }
    const ScalarField& pressure() const { return pressure_; }
    const ScalarField& oldPressure() const { return oldPressure_; }
    const std::vector<double>& densityField() const { return densityField_; }
    const std::vector<double>& conductivityField() const { return conductivityField_; }
    const std::vector<double>& heatCapacityField() const { return heatCapacityField_; }
    const std::vector<double>& gasConstantField() const { return gasConstantField_; }
    bool isCompressible() const { return flowModel_ == FlowModel::Compressible; }
    // Incompressible flow without any fixed-pressure boundary (a closed domain): the flow equations then
    // leave the pressure level undetermined, and a moving boundary must preserve the enclosed area.
    bool hasUndeterminedPressureLevel() const { return !isCompressible() && !boundaryConditions_.hasFixedPressure(); }
    const EnergyModel* energy() const { return energy_.get(); }
    FlowForceDiagnostics patchForce(int patchIndex) const;

private:
    FlowDiagnostics solveStep(double dt, int maximumIterations);
    void updateBoundaries();
    void readRestart(const std::filesystem::path& file);
    void updateMaterialProperties();
    double boundaryDensity(std::size_t faceIndex) const;
    double totalInletCoefficient(std::size_t faceIndex) const;
    void computeMassFlux(bool rhieChow);
    std::array<LinearSolveInfo, 2> solveMomentum(double dt);
    LinearSolveInfo correctPressure(double dt);
    std::vector<double> cellImbalance() const;
    double netBoundaryFlux() const;
    void updateTimeHistory();
    FlowForceDiagnostics forceDiagnostics() const;
    std::filesystem::path forceFile() const;
    void writeForceHistory(const std::filesystem::path& file, double time, bool append) const;
    void writeWallDistribution(const std::filesystem::path& file) const;
    std::filesystem::path outputFile() const;
    void writeSummary(const std::filesystem::path& file, double time,
                      const FlowDiagnostics& diagnostics, bool append) const;
    void writeWallDiagnostics(const std::filesystem::path& file) const;

    Mesh& mesh_;
    const Config& config_;
    std::filesystem::path caseDirectory_;
    FlowModel flowModel_;
    std::shared_ptr<MaterialModel> material_;
    double density_;
    double viscosity_;
    double gasConstant_;
    double velocityRelaxation_;
    double pressureRelaxation_;
    GradientLimiter gradientLimiter_;
    double outerTolerance_;
    double continuityTolerance_;
    double linearRelativeTolerance_;
    double linearAbsoluteTolerance_;
    int maximumLinearIterations_;
    Vector2 bodyForce_;
    Vector2 gravity_;
    double thermalExpansion_;
    double referenceTemperature_;
    int forcePatch_ = -1;
    double forceReferenceVelocity_ = 1.0;
    double forceReferenceLength_ = 1.0;
    TimeDerivative timeDerivative_;
    FlowBoundaryConditions boundaryConditions_;
    std::unique_ptr<GradientScheme> gradient_;
    std::unique_ptr<GradientScheme> pressureGradient_;
    VectorField velocity_;
    ScalarField pressure_;
    ScalarField pressureCorrection_;
    VectorField previousVelocity_;
    VectorField oldVelocity_;
    VectorField oldOldVelocity_;
    ScalarField oldPressure_;
    ScalarField oldOldPressure_;
    std::vector<double> massFlux_;
    std::vector<double> faceDensityField_;
    std::vector<double> densityField_;
    std::vector<double> previousDensityField_;
    std::vector<double> oldDensityField_;
    std::vector<double> oldOldDensityField_;
    std::vector<double> viscosityField_;
    std::vector<double> conductivityField_;
    std::vector<double> heatCapacityField_;
    std::vector<double> gasConstantField_;
    std::vector<double> pressureDerivativeField_;
    std::vector<double> momentumDiagonal_;      // relaxed momentum diagonal a_P/alpha_u (used by Rhie-Chow)
    std::vector<double> correctionDiagonal_;    // diagonal used by the pressure-correction step (SIMPLE or SIMPLEC)
    bool simplec_ = false;
    bool wallForceReconstruction_ = false;      // second-order wall pressure / compact wall shear in patchForce
    bool skewCorrection_ = true;                // Hessian-based skewness correction of diffusive fluxes
    bool relaxationCorrection_ = false;         // Majumdar relaxation-independent Rhie-Chow interpolation
    std::vector<double> lastImbalance_;
    PetscLinearSystem momentumSystem_;
    PetscLinearSystem pressureSystem_;
    std::unique_ptr<EnergyModel> energy_;
    std::unique_ptr<TurbulenceModel> turbulence_;
    std::unique_ptr<MultiSpeciesModel> multiSpecies_;
    std::unique_ptr<ChemistryModel> chemistry_;
    std::unique_ptr<MultiphaseModel> multiphase_;
    std::vector<Vector2> interfaceVelocity_;
    std::vector<char> hasInterfaceVelocity_;
    std::vector<Vector2> oldNodes_;
    std::vector<double> oldCellVolumes_;
    std::vector<double> oldOldCellVolumes_;
    std::vector<double> currentFaceSweptVolume_;
    std::vector<double> oldFaceSweptVolume_;
    std::vector<double> faceMeshVolumeFlux_;
    bool aleActive_ = false;
    std::vector<Vector2> savedVelocity_;
    std::vector<Vector2> savedOldVelocity_;
    std::vector<Vector2> savedOldOldVelocity_;
    std::vector<double> savedPressure_;
    std::vector<double> savedOldPressure_;
    std::vector<double> savedOldOldPressure_;
    std::vector<double> savedDensity_;
    std::vector<double> savedOldDensity_;
    std::vector<double> savedOldOldDensity_;
    std::vector<double> savedMassFlux_;
    std::vector<Vector2> savedNodes_;
    std::vector<Vector2> savedOldNodes_;
    std::vector<double> savedOldCellVolumes_;
    std::vector<double> savedOldOldCellVolumes_;
    std::vector<double> savedCurrentFaceSweptVolume_;
    std::vector<double> savedOldFaceSweptVolume_;
    std::vector<double> savedFaceMeshVolumeFlux_;
    std::vector<Vector2> savedInterfaceVelocity_;
    std::vector<char> savedHasInterfaceVelocity_;
    bool savedAleActive_ = false;
    double savedTime_ = 0.0;
    bool savedHasOldOld_ = false;
    FlowDiagnostics diagnostics_;
    double currentTime_ = 0.0;
    bool initialized_ = false;
    bool hasOldOldVelocity_ = false;
};

} // namespace mp
