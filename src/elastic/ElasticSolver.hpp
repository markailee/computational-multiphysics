#pragma once

#include "elastic/ElasticBoundaryConditions.hpp"
#include "fvm/Config.hpp"
#include "fvm/PhysicsSolver.hpp"
#include "fvm/Newmark.hpp"
#include "fvm/PetscLinearSystem.hpp"
#include "mesh/ElementKernel.hpp"

#include <array>
#include <filesystem>
#include <string>
#include <vector>

namespace mp {

class ElasticSolver final : public PhysicsSolver {
public:
    ElasticSolver(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory);

    std::string name() const override;
    void initialize() override;
    void advance(double dt) override;
    void write(const std::filesystem::path& file) const override;
    void run();

    // Coupling and multi-region interface
    const Mesh& mesh() const { return mesh_; }
    void solveSteadyStep();
    void saveState();
    void restoreState();
    void setNodalTemperature(const std::vector<double>& nodalTemperatures);
    void setBoundaryTraction(int patchIndex, const std::vector<Vector2>& faceTractions);
    void setBoundaryPressure(int patchIndex, const std::vector<double>& facePressures);
    void setExternalNodalForces(const std::vector<Vector2>& nodalForces);
    // Constraint of a structure that bounds a closed incompressible fluid. The next solves satisfy
    // sum_a gradient[a] . u_a = target, and the multiplier p0 of this constraint (the pressure level,
    // which the flow equations leave undetermined) acts through the nodal forces p0 * unitLoad, where
    // unitLoad is the force per unit thickness produced by a unit fluid pressure.
    void setVolumeConstraint(const std::vector<Vector2>& gradient, const std::vector<Vector2>& unitLoad,
                             double target);
    double pressureLevel() const { return pressureLevel_; }
    void clearCouplingLoads();
    double thickness() const { return material_.thickness; }
    Vector2 nodalDisplacement(int node) const { return {displacement_[2 * node], displacement_[2 * node + 1]}; }
    Vector2 nodalVelocity(int node) const { return {velocity_[2 * node], velocity_[2 * node + 1]}; }
    Vector2 nodalAcceleration(int node) const { return {acceleration_[2 * node], acceleration_[2 * node + 1]}; }
    const std::vector<double>& displacement() const { return displacement_; }
    const std::vector<double>& velocity() const { return velocity_; }
    const std::vector<double>& acceleration() const { return acceleration_; }
    const std::vector<double>& nodalArea() const { return nodalArea_; }
    double currentTime() const { return currentTime_; }
    double totalEnergy() const { return kineticEnergy() + strainEnergy(); }
    double maxDisplacement() const { return maximumDisplacement(); }
    double balanceResidual() const { return residualNorm(); }
    void writeStepOutputs(const std::filesystem::path& prefix, bool append) const;

private:
    enum class Discretization { MedianDual, FiniteElement };

    struct Material {
        double youngsModulus = 1.0;
        double poissonRatio = 0.0;
        double density = 1.0;
        double thickness = 1.0;
        double mu = 0.5;
        double lambdaBar = 0.0;
        double thermalExpansion = 0.0;
        double referenceTemperature = 300.0;
        double thermalStressFactor = 0.0;
    };

    struct GeometryCheck {
        double area = 0.0;
        double integratedArea = 0.0;
        double gradientSum = 0.0;
    };

    using QuadraturePoint = ElementQuadraturePoint;

    struct CellField {
        std::array<double, 3> strain{};
        std::array<double, 3> stress{};
        double vonMises = 0.0;
    };

    void assembleOperators();
    void assembleThermalLoad();
    void initializeTemperatureField();
    double interpolateTemperature(int cellIndex, const Vector2& point) const;
    QuadraturePoint quadraturePoint(int cellIndex, double xi, double eta, double referenceWeight) const;
    std::vector<Vector2> shapeGradients(int cellIndex, const Vector2& point) const;
    std::vector<double> externalLoad(double time) const;
    double loadScale(double time) const;
    std::vector<double> multiply(const SparseMatrix& matrix, const std::vector<double>& values) const;
    void applyPrescribed(SparseMatrix& matrix, std::vector<double>& rhs,
                         const std::vector<double>& values) const;
    void solveSteady();
    // Adds the pressure level to the unconstrained solution `next` of the operator held by system_
    void enforceVolumeConstraint(std::vector<double>& next);
    LinearSolveInfo solveSystem(const std::vector<double>& rhs, std::vector<double>& solution);
    void recoverFields();
    double kineticEnergy() const;
    double strainEnergy() const;
    double residualNorm() const;
    double maximumDisplacement() const;
    std::vector<double> reactions() const;
    std::filesystem::path outputFile() const;
    void writeSummary(const std::filesystem::path& file, bool append) const;
    void writeProbe(const std::filesystem::path& file, bool append) const;
    void writeProbeArray(const std::filesystem::path& file, bool append) const;
    void writeGeometry(const std::filesystem::path& file) const;
    void writeCells(const std::filesystem::path& file) const;
    void writeReactions(const std::filesystem::path& file) const;

    const Mesh& mesh_;
    ElementKernel elements_;
    const Config& config_;
    std::filesystem::path caseDirectory_;
    ElasticBoundaryConditions boundaryConditions_;
    Material material_;
    Discretization discretization_ = Discretization::MedianDual;
    std::vector<double> mass_;
    std::vector<double> nodalArea_;
    SparseMatrix stiffness_;
    SparseMatrix damping_;
    PetscLinearSystem system_;
    std::vector<double> displacement_;
    std::vector<double> velocity_;
    std::vector<double> acceleration_;
    std::vector<double> savedDisplacement_;
    std::vector<double> savedVelocity_;
    std::vector<double> savedAcceleration_;
    double savedTime_ = 0.0;
    std::vector<double> temperature_;
    std::vector<double> thermalLoad_;
    std::vector<double> bodyLoad_;
    std::vector<Vector2> couplingTraction_;
    std::vector<char> hasCouplingTraction_;
    std::vector<double> couplingPressure_;
    std::vector<char> hasCouplingPressure_;
    std::vector<Vector2> externalNodalForces_;
    bool hasExternalNodalForces_ = false;
    std::vector<Vector2> constraintGradient_;
    std::vector<Vector2> constraintUnitLoad_;
    double constraintTarget_ = 0.0;
    double pressureLevel_ = 0.0;
    bool hasVolumeConstraint_ = false;
    bool hasExternalTemperature_ = false;
    EffectiveMatrixCache newmarkCache_;
    std::vector<char> prescribed_;
    std::vector<double> prescribedValue_;
    std::vector<GeometryCheck> geometryChecks_;
    std::vector<CellField> cellFields_;
    double dualClosureError_ = 0.0;
    std::string timeScheme_;
    std::string initialCondition_;
    std::string loadTimeFunction_;
    Vector2 domainOrigin_;
    Vector2 domainLengths_;
    Vector2 modeIndices_{2.0, 1.0};
    double initialAmplitude_ = 1.0;
    double newmarkBeta_ = 0.25;
    double newmarkGamma_ = 0.5;
    double rayleighMass_ = 0.0;
    double rayleighStiffness_ = 0.0;
    double loadFrequency_ = 1.0;
    double loadPhase_ = 0.0;
    double loadRampTime_ = 0.0;
    double linearRelativeTolerance_ = 1.0e-11;
    double linearAbsoluteTolerance_ = 1.0e-13;
    double currentTime_ = 0.0;
    int maximumLinearIterations_ = 2000;
    int modeNumber_ = 1;
    int lastLinearIterations_ = 0;
    int probeNode_ = -1;
    std::vector<int> probeNodes_;
    double lastLinearResidual_ = 0.0;
    double stiffnessAsymmetry_ = 0.0;
    bool planeStrain_ = false;
    bool initialized_ = false;
};

} // namespace mp
