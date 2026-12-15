#include "flow/TurbulenceModel.hpp"

#include "fvm/Operators.hpp"
#include "fvm/ScalarTransport.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace mp {
namespace {

constexpr double cMu = 0.09;
constexpr double cEpsilon1 = 1.44;
constexpr double cEpsilon2 = 1.92;
constexpr double sigmaKEpsilon = 1.0;
constexpr double sigmaEpsilon = 1.3;
constexpr double betaStar = 0.09;
constexpr double kappa = 0.41;
constexpr double wallE = 9.8;
constexpr double a1 = 0.31;
constexpr double sigmaK1 = 0.85;
constexpr double sigmaK2 = 1.0;
constexpr double sigmaOmega1 = 0.5;
constexpr double sigmaOmega2 = 0.856;
constexpr double beta1 = 0.075;
constexpr double beta2 = 0.0828;
constexpr double gamma1 = 5.0 / 9.0;
constexpr double gamma2 = 0.44;

double pointSegmentDistance(const Vector2& point, const Vector2& a, const Vector2& b) {
    const Vector2 segment = b - a;
    const double lengthSquared = normSquared(segment);
    if (lengthSquared <= 0.0) return norm(point - a);
    const double fraction = std::clamp(dot(point - a, segment) / lengthSquared, 0.0, 1.0);
    return norm(point - (a + segment * fraction));
}

double normalizedUpdate(const ScalarField& field, const ScalarField& previous, double floor) {
    double scale = floor;
    double update = 0.0;
    for (std::size_t cell = 0; cell < field.size(); ++cell) {
        scale = std::max(scale, std::abs(field[cell]));
        update = std::max(update, std::abs(field[cell] - previous[cell]));
    }
    return update / scale;
}

} // namespace

TurbulenceModel::TurbulenceModel(const Mesh& mesh, const Config& config,
                                 const FlowBoundaryConditions& boundaryConditions,
                                 double density, double viscosity, TurbulenceModelKind kind)
    : mesh_(mesh), config_(config), boundaryConditions_(boundaryConditions), density_(density),
      viscosity_(viscosity), densityField_(mesh.cells.size(), density),
      oldDensityField_(mesh.cells.size(), density), oldOldDensityField_(mesh.cells.size(), density),
      viscosityField_(mesh.cells.size(), viscosity), kind_(kind), relaxation_(config.number("turbulence_relaxation", 0.5)),
      minimumK_(config.number("minimum_k", 1.0e-12)),
      minimumEpsilon_(config.number("minimum_epsilon", 1.0e-12)),
      minimumOmega_(config.number("minimum_omega", 1.0e-8)),
      maximumEddyViscosityRatio_(config.number("maximum_eddy_viscosity_ratio", 1000.0)),
      k_("k", mesh, config.number("initial_k", 1.0e-6)),
      epsilon_("epsilon", mesh, config.number("initial_epsilon", 1.0e-6)),
      omega_("omega", mesh, config.number("initial_omega", 1.0)),
      previousK_("previousK", mesh), previousEpsilon_("previousEpsilon", mesh),
      previousOmega_("previousOmega", mesh), oldK_("oldK", mesh), oldEpsilon_("oldEpsilon", mesh),
      oldOmega_("oldOmega", mesh), oldOldK_("oldOldK", mesh), oldOldEpsilon_("oldOldEpsilon", mesh),
      oldOldOmega_("oldOldOmega", mesh), eddyViscosity_("mu_t", mesh, 0.0),
      blendingF1_("F1", mesh, kind == TurbulenceModelKind::KEpsilon ? 0.0 : 1.0),
      blendingF2_("F2", mesh, 0.0), wallDistance_(mesh.cells.size(), 1.0e30),
      production_(mesh.cells.size(), 0.0), strainInvariant_(mesh.cells.size(), 0.0),
      divergence_(mesh.cells.size(), 0.0),
      sigmaK_(mesh.cells.size(), kind == TurbulenceModelKind::KEpsilon ? sigmaKEpsilon : sigmaK1),
      sigmaOmega_(mesh.cells.size(), kind == TurbulenceModelKind::KEpsilon ? sigmaEpsilon : sigmaOmega1),
      beta_(mesh.cells.size(), beta1), gamma_(mesh.cells.size(), gamma1),
      constrainedCells_(mesh.cells.size(), 0), constrainedValues_(mesh.cells.size(), 0.0),
      kSystem_(static_cast<int>(mesh.cells.size())), scaleSystem_(static_cast<int>(mesh.cells.size())) {
    if (relaxation_ <= 0.0 || relaxation_ > 1.0) {
        throw std::runtime_error("turbulence_relaxation must be in (0, 1]");
    }
    if (minimumK_ <= 0.0 || minimumEpsilon_ <= 0.0 || minimumOmega_ <= 0.0 ||
        maximumEddyViscosityRatio_ <= 0.0) {
        throw std::runtime_error("Turbulence bounds and viscosity-ratio limit must be positive");
    }
    if (k_[0] < minimumK_ || epsilon_[0] < minimumEpsilon_ || omega_[0] < minimumOmega_) {
        throw std::runtime_error("Initial turbulence values must exceed their lower bounds");
    }

    for (const BoundaryPatch& patch : mesh_.patches) {
        const bool noSlip = boundaryConditions_.noSlip(patch.faces.front());
        kBoundaries_.push_back(readBoundary(patch.name, "k", noSlip));
        if (kind_ == TurbulenceModelKind::KEpsilon) {
            epsilonBoundaries_.push_back(readBoundary(patch.name, "epsilon", noSlip));
        } else {
            omegaBoundaries_.push_back(readBoundary(patch.name, "omega", noSlip));
        }
    }

    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
            if (!boundaryConditions_.noSlip(face)) continue;
            const Face& wall = mesh_.faces[face];
            wallDistance_[cell] = std::min(wallDistance_[cell],
                pointSegmentDistance(mesh_.cells[cell].centre, mesh_.nodes[wall.node0], mesh_.nodes[wall.node1]));
        }
        wallDistance_[cell] = std::max(wallDistance_[cell], 1.0e-12);
        eddyViscosity_[cell] = kind_ == TurbulenceModelKind::KEpsilon
            ? std::min(cMu * density_ * k_[cell] * k_[cell] / epsilon_[cell],
                       maximumEddyViscosityRatio_ * viscosity_)
            : density_ * k_[cell] / omega_[cell];
    }
    previousK_.values() = k_.values();
    previousEpsilon_.values() = epsilon_.values();
    previousOmega_.values() = omega_.values();
    oldK_.values() = k_.values();
    oldEpsilon_.values() = epsilon_.values();
    oldOmega_.values() = omega_.values();
    oldOldK_.values() = k_.values();
    oldOldEpsilon_.values() = epsilon_.values();
    oldOldOmega_.values() = omega_.values();
    updateBoundaries();
}

std::string TurbulenceModel::name() const {
    return kind_ == TurbulenceModelKind::KEpsilon ? "standard-k-epsilon-wall-function" : "menter-sst-2003";
}

void TurbulenceModel::setProperties(const std::vector<double>& density, const std::vector<double>& oldDensity,
                                    const std::vector<double>& oldOldDensity, const std::vector<double>& viscosity) {
    if (density.size() != mesh_.cells.size() || oldDensity.size() != mesh_.cells.size() ||
        oldOldDensity.size() != mesh_.cells.size() || viscosity.size() != mesh_.cells.size()) {
        throw std::runtime_error("Turbulence property-field size does not match the mesh");
    }
    densityField_ = density;
    oldDensityField_ = oldDensity;
    oldOldDensityField_ = oldOldDensity;
    viscosityField_ = viscosity;
}

double TurbulenceModel::dissipationRate(std::size_t cell) const {
    if (kind_ == TurbulenceModelKind::KEpsilon) return std::max(epsilon_[cell], minimumEpsilon_);
    return std::max(betaStar * std::max(k_[cell], minimumK_) * std::max(omega_[cell], minimumOmega_), minimumEpsilon_);
}

double TurbulenceModel::mixingRate(std::size_t cell) const {
    if (kind_ == TurbulenceModelKind::KEpsilon) {
        return std::max(epsilon_[cell], minimumEpsilon_) / std::max(k_[cell], minimumK_);
    }
    return betaStar * std::max(omega_[cell], minimumOmega_);
}

TurbulenceBoundaryCondition TurbulenceModel::readBoundary(const std::string& patch,
                                                           const std::string& variable,
                                                           bool noSlip) const {
    const std::string key = "boundary." + patch + "." + variable;
    std::istringstream input(config_.require(key));
    std::string typeName;
    input >> typeName;
    const std::string type = lowercase(typeName);
    TurbulenceBoundaryCondition condition;
    if (type == "fixedvalue") {
        condition.type = TurbulenceBoundaryType::FixedValue;
        input >> condition.value;
        if (!input || (variable == "k" ? condition.value < 0.0 : condition.value <= 0.0)) {
            throw std::runtime_error("Invalid turbulence boundary data for " + key);
        }
    } else if (type == "zerogradient") {
        condition.type = TurbulenceBoundaryType::ZeroGradient;
    } else if (type == "wallfunction") {
        condition.type = TurbulenceBoundaryType::WallFunction;
    } else {
        throw std::runtime_error("Unknown turbulence boundary condition for " + key);
    }

    if (condition.type == TurbulenceBoundaryType::WallFunction &&
        !(noSlip && ((kind_ == TurbulenceModelKind::KEpsilon && variable == "epsilon") ||
                     (kind_ == TurbulenceModelKind::SSTMenter2003 && variable == "omega")))) {
        throw std::runtime_error("wallFunction is not valid for " + key);
    }
    if (noSlip && kind_ == TurbulenceModelKind::KEpsilon && variable == "k" &&
        condition.type != TurbulenceBoundaryType::ZeroGradient) {
        throw std::runtime_error("Standard k-epsilon requires zeroGradient k at no-slip patch " + patch);
    }
    if (noSlip && kind_ == TurbulenceModelKind::KEpsilon && variable == "epsilon" &&
        condition.type != TurbulenceBoundaryType::WallFunction) {
        throw std::runtime_error("Standard k-epsilon requires wallFunction epsilon at no-slip patch " + patch);
    }
    if (noSlip && kind_ == TurbulenceModelKind::SSTMenter2003 && variable == "omega" &&
        condition.type != TurbulenceBoundaryType::WallFunction) {
        throw std::runtime_error("SST requires wallFunction omega at no-slip patch " + patch);
    }
    if (noSlip && kind_ == TurbulenceModelKind::SSTMenter2003 && variable == "k" &&
        (condition.type != TurbulenceBoundaryType::FixedValue || condition.value != 0.0)) {
        throw std::runtime_error("SST requires fixedValue 0 for k at no-slip patch " + patch);
    }
    return condition;
}

void TurbulenceModel::updateFieldBoundaries(
    ScalarField& field, const std::vector<TurbulenceBoundaryCondition>& conditions) {
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const TurbulenceBoundaryCondition& condition = conditions[face.patch];
        switch (condition.type) {
        case TurbulenceBoundaryType::FixedValue:
            field.boundary(faceIndex) = condition.value;
            field.boundaryDirichlet(faceIndex) = true;
            break;
        case TurbulenceBoundaryType::ZeroGradient:
            field.boundary(faceIndex) = field[face.owner];
            field.boundaryDirichlet(faceIndex) = false;
            break;
        case TurbulenceBoundaryType::WallFunction:
            if (kind_ == TurbulenceModelKind::SSTMenter2003) {
                const double y = face.delta;
                // Cell-centered smooth-wall condition (y = face.delta = dy_1 / 2)
                field.boundary(faceIndex) = 6.0 * viscosityField_[face.owner] /
                    (densityField_[face.owner] * beta1 * y * y);
                field.boundaryDirichlet(faceIndex) = true;
            } else {
                field.boundary(faceIndex) = field[face.owner];
                field.boundaryDirichlet(faceIndex) = false;
            }
            break;
        }
    }
}

void TurbulenceModel::updateBoundaries() {
    updateFieldBoundaries(k_, kBoundaries_);
    if (kind_ == TurbulenceModelKind::KEpsilon) updateFieldBoundaries(epsilon_, epsilonBoundaries_);
    else updateFieldBoundaries(omega_, omegaBoundaries_);
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const int owner = mesh_.faces[face].owner;
        eddyViscosity_.boundary(face) = kind_ == TurbulenceModelKind::SSTMenter2003 &&
            boundaryConditions_.noSlip(face) ? 0.0 : eddyViscosity_[owner];
        blendingF1_.boundary(face) = blendingF1_[owner];
        blendingF2_.boundary(face) = blendingF2_[owner];
    }
}

void TurbulenceModel::beginIteration() {
    previousK_.values() = k_.values();
    previousEpsilon_.values() = epsilon_.values();
    previousOmega_.values() = omega_.values();
}

void TurbulenceModel::computeProduction(const std::vector<VectorGradient>& velocityGradient) {
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        const double duDx = velocityGradient[cell][0].x;
        const double duDy = velocityGradient[cell][0].y;
        const double dvDx = velocityGradient[cell][1].x;
        const double dvDy = velocityGradient[cell][1].y;
        const double divergence = duDx + dvDy;
        const double strainSquared = 2.0 * duDx * duDx + 2.0 * dvDy * dvDy +
            (duDy + dvDx) * (duDy + dvDx);
        strainInvariant_[cell] = std::sqrt(std::max(strainSquared, 0.0));
        divergence_[cell] = divergence;
        production_[cell] = eddyViscosity_[cell] * (strainSquared - (2.0 / 3.0) * divergence * divergence) -
            (2.0 / 3.0) * densityField_[cell] * k_[cell] * divergence;
        production_[cell] = std::max(production_[cell], 0.0);
    }
}

void TurbulenceModel::updateSSTProperties(const GradientScheme& gradient,
                                          const std::vector<VectorGradient>& velocityGradient) {
    const auto kGradient = gradient.scalar(k_);
    const auto omegaGradient = gradient.scalar(omega_);
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        const double k = std::max(k_[cell], minimumK_);
        const double omega = std::max(omega_[cell], minimumOmega_);
        const double distance = wallDistance_[cell];
        const double rho = densityField_[cell];
        const double mu = viscosityField_[cell];
        const double kinematicViscosity = mu / rho;
        const double crossDiffusion = 2.0 * rho * sigmaOmega2 *
            dot(kGradient[cell], omegaGradient[cell]) / omega;
        const double cd = std::max(crossDiffusion, 1.0e-10);
        const double first = std::max(std::sqrt(k) / (betaStar * omega * distance),
                                      500.0 * kinematicViscosity / (distance * distance * omega));
        const double second = 4.0 * rho * sigmaOmega2 * k / (cd * distance * distance);
        const double argument1 = std::min(first, second);
        const double argument2 = std::max(2.0 * std::sqrt(k) / (betaStar * omega * distance),
                                          500.0 * kinematicViscosity / (distance * distance * omega));
        blendingF1_[cell] = std::tanh(std::pow(argument1, 4));
        blendingF2_[cell] = std::tanh(argument2 * argument2);
        const double f1 = blendingF1_[cell];
        sigmaK_[cell] = f1 * sigmaK1 + (1.0 - f1) * sigmaK2;
        sigmaOmega_[cell] = f1 * sigmaOmega1 + (1.0 - f1) * sigmaOmega2;
        beta_[cell] = f1 * beta1 + (1.0 - f1) * beta2;
        gamma_[cell] = f1 * gamma1 + (1.0 - f1) * gamma2;

        const double duDx = velocityGradient[cell][0].x;
        const double duDy = velocityGradient[cell][0].y;
        const double dvDx = velocityGradient[cell][1].x;
        const double dvDy = velocityGradient[cell][1].y;
        const double strainSquared = 2.0 * duDx * duDx + 2.0 * dvDy * dvDy +
            (duDy + dvDx) * (duDy + dvDx);
        strainInvariant_[cell] = std::sqrt(std::max(strainSquared, 0.0));
        const double limit = mu > 0.0 ? maximumEddyViscosityRatio_ * mu : 1.0e30;
        eddyViscosity_[cell] = std::min(
            rho * a1 * k / std::max(a1 * omega, strainInvariant_[cell] * blendingF2_[cell]),
            limit);
    }
}

LinearSolveInfo TurbulenceModel::solveField(
    ScalarField& field, ScalarField& previous, ScalarField& old, ScalarField& oldOld,
    PetscLinearSystem& system, const std::vector<double>& massFlux, const GradientScheme& gradient,
    const std::vector<double>& diffusivity, const std::vector<double>& source,
    const std::vector<double>& destruction, const std::vector<char>& constrained,
    const std::vector<double>& constrainedValues, double dt, bool hasOldOld,
    const std::vector<double>* oldVolumes, const std::vector<double>* oldOldVolumes) {
    const TimeDerivative timeDerivative(config_.get("time_scheme", "steady"));
    ScalarTransportEquation equation{field, previous, old, oldOld, massFlux, diffusivity, source,
        destruction, constrained, constrainedValues, density_, TimeCoefficients{}, relaxation_,
        config_.number("linear_tolerance", 1.0e-9),
        config_.number("linear_absolute_tolerance", 1.0e-12),
        config_.integer("maximum_linear_iterations", 1000),
        config_.get("turbulence_ksp", "bcgs"), config_.get("turbulence_pc", "ilu")};
    equation.gradientLimiter = readGradientLimiter(config_);
    equation.time = timeDerivative.coefficients(dt, hasOldOld);
    equation.densityField = &densityField_;
    equation.oldDensityField = &oldDensityField_;
    equation.oldOldDensityField = &oldOldDensityField_;
    equation.oldVolumeField = oldVolumes;
    equation.oldOldVolumeField = oldOldVolumes;
    return solveScalarTransport(mesh_, gradient, system, equation);
}

void TurbulenceModel::clip(ScalarField& field, double floor) {
    for (double& value : field.values()) {
        if (!std::isfinite(value)) throw std::runtime_error("Non-finite value in turbulence field " + field.name());
        value = std::max(value, floor);
    }
}

void TurbulenceModel::solveKEpsilon(double dt, bool hasOldOld, const std::vector<double>& massFlux,
                                    const GradientScheme& gradient,
                                    const std::vector<double>* oldVolumes,
                                    const std::vector<double>* oldOldVolumes) {
    const std::size_t count = mesh_.cells.size();
    std::vector<double> diffusivityK(count), diffusivityEpsilon(count);
    std::vector<double> destructionK(count), destructionEpsilon(count), sourceEpsilon(count);
    std::fill(constrainedCells_.begin(), constrainedCells_.end(), 0);
    std::fill(constrainedValues_.begin(), constrainedValues_.end(), 0.0);

    for (std::size_t cell = 0; cell < count; ++cell) {
        diffusivityK[cell] = viscosityField_[cell] + eddyViscosity_[cell] / sigmaKEpsilon;
        diffusivityEpsilon[cell] = viscosityField_[cell] + eddyViscosity_[cell] / sigmaEpsilon;
        destructionK[cell] = densityField_[cell] * epsilon_[cell] / std::max(k_[cell], minimumK_);
    }
    const LinearSolveInfo kInfo = solveField(k_, previousK_, oldK_, oldOldK_, kSystem_, massFlux,
        gradient, diffusivityK, production_, destructionK, constrainedCells_, constrainedValues_,
        dt, hasOldOld, oldVolumes, oldOldVolumes);
    clip(k_, minimumK_);
    updateBoundaries();

    std::vector<double> wallAreaSum(count, 0.0);
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        if (!boundaryConditions_.noSlip(faceIndex)) continue;
        const Face& face = mesh_.faces[faceIndex];
        const double rho = densityField_[face.owner];
        const double mu = viscosityField_[face.owner];
        const double kVal = std::max(k_[face.owner], minimumK_);
        const double uTau = std::pow(cMu, 0.25) * std::sqrt(kVal);
        const double yEff = (mu > 0.0 && rho * uTau > 1.0e-12)
            ? std::max(face.delta, 11.53 * mu / (rho * uTau)) : face.delta;
        const double epsilon = std::pow(cMu, 0.75) * std::pow(kVal, 1.5) / (kappa * yEff);
        constrainedCells_[face.owner] = 1;
        constrainedValues_[face.owner] += epsilon * face.area;
        wallAreaSum[face.owner] += face.area;
    }
    for (std::size_t cell = 0; cell < count; ++cell) {
        if (constrainedCells_[cell] && wallAreaSum[cell] > 0.0) {
            constrainedValues_[cell] /= wallAreaSum[cell];
        }
    }
    for (std::size_t cell = 0; cell < count; ++cell) {
        const double k = std::max(k_[cell], minimumK_);
        sourceEpsilon[cell] = cEpsilon1 * epsilon_[cell] * production_[cell] / k;
        destructionEpsilon[cell] = cEpsilon2 * densityField_[cell] * epsilon_[cell] / k;
    }
    const LinearSolveInfo epsilonInfo = solveField(epsilon_, previousEpsilon_, oldEpsilon_, oldOldEpsilon_,
        scaleSystem_, massFlux, gradient, diffusivityEpsilon, sourceEpsilon, destructionEpsilon,
        constrainedCells_, constrainedValues_, dt, hasOldOld, oldVolumes, oldOldVolumes);
    clip(epsilon_, minimumEpsilon_);
    for (std::size_t cell = 0; cell < count; ++cell) {
        const double limit = viscosityField_[cell] > 0.0
            ? maximumEddyViscosityRatio_ * viscosityField_[cell] : 1.0e30;
        eddyViscosity_[cell] = std::min(cMu * densityField_[cell] * k_[cell] * k_[cell] / epsilon_[cell], limit);
    }
    linearIterations_ = kInfo.iterations + epsilonInfo.iterations;
    linearResidual_ = std::max(kInfo.residual, epsilonInfo.residual);
    kLinearResidual_ = kInfo.residual;
    scaleLinearResidual_ = epsilonInfo.residual;
}

void TurbulenceModel::solveSST(double dt, bool hasOldOld, const std::vector<double>& massFlux,
                               const GradientScheme& gradient,
                               const std::vector<double>* oldVolumes,
                               const std::vector<double>* oldOldVolumes) {
    const std::size_t count = mesh_.cells.size();
    const auto kGradient = gradient.scalar(k_);
    const auto omegaGradient = gradient.scalar(omega_);
    std::vector<double> diffusivityK(count), diffusivityOmega(count);
    std::vector<double> limitedProduction(count), destructionK(count);
    std::vector<double> sourceOmega(count), destructionOmega(count), crossDiffusion(count);
    std::fill(constrainedCells_.begin(), constrainedCells_.end(), 0);
    std::fill(constrainedValues_.begin(), constrainedValues_.end(), 0.0);

    for (std::size_t cell = 0; cell < count; ++cell) {
        const double k = std::max(k_[cell], minimumK_);
        const double omega = std::max(omega_[cell], minimumOmega_);
        const double rho = densityField_[cell];
        const double mu = viscosityField_[cell];
        limitedProduction[cell] = std::min(production_[cell], 10.0 * betaStar * rho * k * omega);
        diffusivityK[cell] = mu + sigmaK_[cell] * eddyViscosity_[cell];
        diffusivityOmega[cell] = mu + sigmaOmega_[cell] * eddyViscosity_[cell];
        destructionK[cell] = betaStar * rho * omega;
        crossDiffusion[cell] = 2.0 * (1.0 - blendingF1_[cell]) * rho * sigmaOmega2 *
            dot(kGradient[cell], omegaGradient[cell]) / omega;
    }
    const LinearSolveInfo kInfo = solveField(k_, previousK_, oldK_, oldOldK_, kSystem_, massFlux,
        gradient, diffusivityK, limitedProduction, destructionK, constrainedCells_, constrainedValues_,
        dt, hasOldOld, oldVolumes, oldOldVolumes);
    clip(k_, minimumK_);
    updateBoundaries();

    for (std::size_t cell = 0; cell < count; ++cell) {
        const double omega = std::max(omega_[cell], minimumOmega_);
        const double s = strainInvariant_[cell];
        const double div = divergence_[cell];
        const double omegaEff = std::max(omega, s * blendingF2_[cell] / a1);
        // Exact analytical cancellation of nu_t = k / omegaEff in (gamma / nu_t) * P_k_tilde:
        // avoids 0 / 1e-25 blow-up when k approaches its floor while div(U) != 0 during startup.
        const double gByNu = std::min(
            std::max(s * s - (2.0 / 3.0) * div * div - (2.0 / 3.0) * omegaEff * div, 0.0),
            10.0 * betaStar * omega * omegaEff);
        sourceOmega[cell] = std::max(crossDiffusion[cell], 0.0) +
            gamma_[cell] * densityField_[cell] * gByNu;
        destructionOmega[cell] = beta_[cell] * densityField_[cell] * omega +
            std::max(-crossDiffusion[cell], 0.0) / omega;
    }
    const LinearSolveInfo omegaInfo = solveField(omega_, previousOmega_, oldOmega_, oldOldOmega_,
        scaleSystem_, massFlux, gradient, diffusivityOmega, sourceOmega, destructionOmega,
        constrainedCells_, constrainedValues_, dt, hasOldOld, oldVolumes, oldOldVolumes);
    clip(omega_, minimumOmega_);
    linearIterations_ = kInfo.iterations + omegaInfo.iterations;
    linearResidual_ = std::max(kInfo.residual, omegaInfo.residual);
    kLinearResidual_ = kInfo.residual;
    scaleLinearResidual_ = omegaInfo.residual;
}

void TurbulenceModel::solve(double dt, bool hasOldOld, const VectorField& velocity,
                            const std::vector<double>& massFlux, const GradientScheme& gradient,
                            const std::vector<double>* oldVolumes,
                            const std::vector<double>* oldOldVolumes) {
    const auto velocityGradient = gradient.vector(velocity);
    if (kind_ == TurbulenceModelKind::SSTMenter2003) updateSSTProperties(gradient, velocityGradient);
    computeProduction(velocityGradient);
    if (kind_ == TurbulenceModelKind::KEpsilon) {
        std::vector<double> wallProdSum(mesh_.cells.size(), 0.0);
        std::vector<double> wallAreaSum(mesh_.cells.size(), 0.0);
        for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
            if (!boundaryConditions_.noSlip(faceIndex)) continue;
            const Face& face = mesh_.faces[faceIndex];
            const double rho = densityField_[face.owner];
            const double mu = viscosityField_[face.owner];
            const double kVal = std::max(k_[face.owner], minimumK_);
            const double uTau = std::pow(cMu, 0.25) * std::sqrt(kVal);
            const double yPlus = mu > 0.0 ? rho * uTau * face.delta / mu : 100.0;
            const double shear = norm(wallShearStress(faceIndex, velocity[face.owner]));
            const double frictionVelocity = std::sqrt(shear / rho);
            double faceProd = 0.0;
            if (yPlus > 11.53) {
                faceProd = shear * frictionVelocity / (kappa * face.delta);
            } else {
                const double yEff = (mu > 0.0 && rho * uTau > 1.0e-12)
                    ? std::max(face.delta, 11.53 * mu / (rho * uTau)) : face.delta;
                faceProd = shear * frictionVelocity / (kappa * yEff) * (yPlus / 11.53);
            }
            wallProdSum[face.owner] += faceProd * face.area;
            wallAreaSum[face.owner] += face.area;
        }
        for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
            if (wallAreaSum[cell] > 0.0) {
                production_[cell] = wallProdSum[cell] / wallAreaSum[cell];
            }
        }
        solveKEpsilon(dt, hasOldOld, massFlux, gradient, oldVolumes, oldOldVolumes);
    } else {
        solveSST(dt, hasOldOld, massFlux, gradient, oldVolumes, oldOldVolumes);
        updateSSTProperties(gradient, velocityGradient);
    }
    updateBoundaries();
    updateChange();
}

void TurbulenceModel::updateChange() {
    change_ = normalizedUpdate(k_, previousK_, minimumK_);
    change_ = std::max(change_, kind_ == TurbulenceModelKind::KEpsilon
        ? normalizedUpdate(epsilon_, previousEpsilon_, minimumEpsilon_)
        : normalizedUpdate(omega_, previousOmega_, minimumOmega_));
}

double TurbulenceModel::wallFunctionViscosity(std::size_t faceIndex, const Vector2& cellVelocity) const {
    (void)cellVelocity;
    const Face& face = mesh_.faces[faceIndex];
    const double rho = densityField_[face.owner];
    const double mu = viscosityField_[face.owner];
    const double uTau = std::pow(cMu, 0.25) * std::sqrt(std::max(k_[face.owner], minimumK_));
    const double yPlus = rho * uTau * face.delta / mu;
    if (yPlus <= 11.53) return mu;
    const double uPlus = std::log(wallE * yPlus) / kappa;
    return rho * uTau * face.delta / std::max(uPlus, 1.0e-12);
}

double TurbulenceModel::wallEffectiveViscosity(std::size_t faceIndex, const Vector2& cellVelocity) const {
    return usesStandardWallFunction()
        ? wallFunctionViscosity(faceIndex, cellVelocity)
        : viscosityField_[mesh_.faces[faceIndex].owner];
}

Vector2 TurbulenceModel::wallShearStress(std::size_t faceIndex, const Vector2& cellVelocity) const {
    const Face& face = mesh_.faces[faceIndex];
    const Vector2 tangentialVelocity = cellVelocity - face.normal * dot(cellVelocity, face.normal);
    const double wallViscosity = wallEffectiveViscosity(faceIndex, cellVelocity);
    return tangentialVelocity * (wallViscosity / face.delta);
}

TurbulenceWallDiagnostics TurbulenceModel::wallDiagnostics(std::size_t faceIndex,
                                                            const Vector2& cellVelocity) const {
    const Face& face = mesh_.faces[faceIndex];
    TurbulenceWallDiagnostics result;
    result.face = faceIndex;
    result.owner = face.owner;
    result.distance = face.delta;
    result.shear = wallShearStress(faceIndex, cellVelocity);
    result.frictionVelocity = std::sqrt(norm(result.shear) / densityField_[face.owner]);
    result.yPlus = densityField_[face.owner] * result.frictionVelocity * face.delta / viscosityField_[face.owner];
    return result;
}

void TurbulenceModel::updateTimeHistory(bool& hasOldOld) {
    oldOldK_.values() = oldK_.values();
    oldK_.values() = k_.values();
    oldOldEpsilon_.values() = oldEpsilon_.values();
    oldEpsilon_.values() = epsilon_.values();
    oldOldOmega_.values() = oldOmega_.values();
    oldOmega_.values() = omega_.values();
    hasOldOld = true;
}

void TurbulenceModel::saveState() {
    savedK_ = k_.values();
    savedOldK_ = oldK_.values();
    savedOldOldK_ = oldOldK_.values();
    savedEpsilon_ = epsilon_.values();
    savedOldEpsilon_ = oldEpsilon_.values();
    savedOldOldEpsilon_ = oldOldEpsilon_.values();
    savedOmega_ = omega_.values();
    savedOldOmega_ = oldOmega_.values();
    savedOldOldOmega_ = oldOldOmega_.values();
    savedEddyViscosity_ = eddyViscosity_.values();
}

void TurbulenceModel::restoreState() {
    if (savedK_.empty()) return;
    k_.values() = savedK_;
    oldK_.values() = savedOldK_;
    oldOldK_.values() = savedOldOldK_;
    epsilon_.values() = savedEpsilon_;
    oldEpsilon_.values() = savedOldEpsilon_;
    oldOldEpsilon_.values() = savedOldOldEpsilon_;
    omega_.values() = savedOmega_;
    oldOmega_.values() = savedOldOmega_;
    oldOldOmega_.values() = savedOldOldOmega_;
    eddyViscosity_.values() = savedEddyViscosity_;
    updateBoundaries();
}

std::unique_ptr<TurbulenceModel> makeTurbulenceModel(const Mesh& mesh, const Config& config,
                                                     const FlowBoundaryConditions& boundaryConditions,
                                                     double density, double viscosity) {
    const std::string model = lowercase(config.get("turbulence_model", "laminar"));
    if (model == "laminar" || model == "none" || model == "off") return nullptr;
    if (model == "k_epsilon" || model == "k-epsilon" || model == "kepsilon" ||
        model == "standard_k_epsilon") {
        return std::make_unique<TurbulenceModel>(mesh, config, boundaryConditions, density, viscosity,
                                                 TurbulenceModelKind::KEpsilon);
    }
    if (model == "sst" || model == "sst_k_omega" || model == "sst-k-omega" ||
        model == "k_omega_sst" || model == "sst_2003") {
        return std::make_unique<TurbulenceModel>(mesh, config, boundaryConditions, density, viscosity,
                                                 TurbulenceModelKind::SSTMenter2003);
    }
    throw std::runtime_error("Unknown turbulence_model: " + model);
}

} // namespace mp
