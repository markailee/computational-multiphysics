#include "elastic/ElasticSolver.hpp"

#include "fvm/TecplotWriter.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace mp {
namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

double polygonArea(const std::vector<Vector2>& points) {
    double twiceArea = 0.0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        twiceArea += cross(points[i], points[(i + 1) % points.size()]);
    }
    return 0.5 * twiceArea;
}

double vectorNorm(const std::vector<double>& values) {
    double result = 0.0;
    for (double value : values) result += value * value;
    return std::sqrt(result);
}

Vector2 kirschTraction(const ElasticBoundaryCondition& condition, const Vector2& point, const Vector2& normal) {
    const Vector2 offset = point - condition.kirschCenter;
    const double radius2 = normSquared(offset);
    if (radius2 <= 0.0) throw std::runtime_error("Kirsch traction cannot be evaluated at the hole centre");
    const double ratio = condition.kirschRadius * condition.kirschRadius / radius2;
    const double cosine = (offset.x * offset.x - offset.y * offset.y) / radius2;
    const double sine = 2.0 * offset.x * offset.y / radius2;
    const double halfTension = 0.5 * condition.kirschTension;
    const double radial = halfTension * (1.0 - ratio + (1.0 - 4.0 * ratio + 3.0 * ratio * ratio) * cosine);
    const double hoop = halfTension * (1.0 + ratio - (1.0 + 3.0 * ratio * ratio) * cosine);
    const double shear = -halfTension * (1.0 + 2.0 * ratio - 3.0 * ratio * ratio) * sine;
    const double cosine2 = 0.5 * (1.0 + cosine);
    const double sine2 = 0.5 * (1.0 - cosine);
    const double sineCosine = 0.5 * sine;
    const double xx = radial * cosine2 + hoop * sine2 - 2.0 * shear * sineCosine;
    const double yy = radial * sine2 + hoop * cosine2 + 2.0 * shear * sineCosine;
    const double xy = (radial - hoop) * sineCosine + shear * (cosine2 - sine2);
    return {xx * normal.x + xy * normal.y, xy * normal.x + yy * normal.y};
}

} // namespace

std::string ElasticSolver::name() const {
    return discretization_ == Discretization::MedianDual
        ? "median-dual-fvm-linear-elasticity" : "finite-element-linear-elasticity";
}

ElasticSolver::ElasticSolver(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory)
    : mesh_(mesh), config_(config), caseDirectory_(std::move(caseDirectory)),
      boundaryConditions_(mesh, config), mass_(2 * mesh.nodes.size(), 0.0),
      nodalArea_(mesh.nodes.size(), 0.0), stiffness_(2 * static_cast<int>(mesh.nodes.size())),
      damping_(2 * static_cast<int>(mesh.nodes.size())), system_(2 * static_cast<int>(mesh.nodes.size())),
      displacement_(2 * mesh.nodes.size(), 0.0), velocity_(2 * mesh.nodes.size(), 0.0),
      acceleration_(2 * mesh.nodes.size(), 0.0), temperature_(mesh.nodes.size(), 300.0),
      thermalLoad_(2 * mesh.nodes.size(), 0.0), bodyLoad_(2 * mesh.nodes.size(), 0.0),
      couplingTraction_(mesh.faces.size()), hasCouplingTraction_(mesh.faces.size(), 0),
      couplingPressure_(mesh.faces.size(), 0.0), hasCouplingPressure_(mesh.faces.size(), 0),
      prescribed_(2 * mesh.nodes.size(), false), prescribedValue_(2 * mesh.nodes.size(), 0.0),
      geometryChecks_(mesh.cells.size()), cellFields_(mesh.cells.size()) {
    material_.youngsModulus = config.number("youngs_modulus", config.number("elastic_modulus", 1.0));
    material_.poissonRatio = config.number("poisson_ratio", 0.0);
    material_.density = config.number("density", 1.0);
    material_.thickness = config.number("thickness", 1.0);
    material_.thermalExpansion = config.number("thermal_expansion", 0.0);
    material_.referenceTemperature = config.number("reference_temperature", 300.0);
    if (material_.youngsModulus <= 0.0 || material_.density <= 0.0 || material_.thickness <= 0.0 ||
        material_.poissonRatio <= -1.0 || material_.poissonRatio >= 0.5) {
        throw std::runtime_error("Elastic material requires E > 0, rho > 0, thickness > 0, and -1 < nu < 0.5");
    }
    const std::string discretization = lowercase(config.get("elastic_discretization", "median_dual"));
    if (discretization == "median_dual" || discretization == "dual" ||
        discretization == "node_centered" || discretization == "vertex_centered" ||
        discretization == "fvm") {
        discretization_ = Discretization::MedianDual;
    } else if (discretization == "finite_element" || discretization == "fem" ||
               discretization == "primary_element" || discretization == "primary" ||
               discretization == "element") {
        discretization_ = Discretization::FiniteElement;
    } else {
        throw std::runtime_error("elastic_discretization must be median_dual or finite_element");
    }
    const std::string planeCondition = lowercase(config.get("plane_condition", "plane_stress"));
    if (planeCondition == "plane_strain" || planeCondition == "planestrain") planeStrain_ = true;
    else if (planeCondition != "plane_stress" && planeCondition != "planestress") {
        throw std::runtime_error("Elastic plane_condition must be plane_stress or plane_strain");
    }
    material_.mu = material_.youngsModulus / (2.0 * (1.0 + material_.poissonRatio));
    const double lambda = material_.youngsModulus * material_.poissonRatio /
        ((1.0 + material_.poissonRatio) * (1.0 - 2.0 * material_.poissonRatio));
    material_.lambdaBar = planeStrain_ ? lambda : 2.0 * material_.mu * lambda / (lambda + 2.0 * material_.mu);
    material_.thermalStressFactor = planeStrain_
        ? material_.youngsModulus * material_.thermalExpansion / (1.0 - 2.0 * material_.poissonRatio)
        : material_.youngsModulus * material_.thermalExpansion / (1.0 - material_.poissonRatio);
    std::fill(temperature_.begin(), temperature_.end(), material_.referenceTemperature);

    timeScheme_ = lowercase(config.get("time_scheme", "steady"));
    if (timeScheme_ == "static") timeScheme_ = "steady";
    if (timeScheme_ == "transient" || timeScheme_ == "dynamic") timeScheme_ = "newmark";
    if (timeScheme_ != "steady" && timeScheme_ != "newmark") {
        throw std::runtime_error("Elastic time_scheme must be steady or newmark");
    }
    newmarkBeta_ = config.number("newmark_beta", 0.25);
    newmarkGamma_ = config.number("newmark_gamma", 0.5);
    if (newmarkBeta_ <= 0.0 || newmarkGamma_ < 0.5) {
        throw std::runtime_error("Elastic Newmark requires beta > 0 and gamma >= 0.5 for unconditional stability");
    }
    rayleighMass_ = config.number("rayleigh_mass", 0.0);
    rayleighStiffness_ = config.number("rayleigh_stiffness", 0.0);
    if (rayleighMass_ < 0.0 || rayleighStiffness_ < 0.0) {
        throw std::runtime_error("Elastic Rayleigh damping coefficients cannot be negative");
    }

    initialCondition_ = lowercase(config.get("initial_condition", "zero"));
    if (initialCondition_ == "constant") initialCondition_ = "zero";
    if (initialCondition_ == "longitudinal" || initialCondition_ == "longitudinalmode") {
        initialCondition_ = "longitudinal_mode";
    }
    if (initialCondition_ == "potential" || initialCondition_ == "potentialmode" ||
        initialCondition_ == "rectangular_mode") {
        initialCondition_ = "potential_mode";
    }
    if (initialCondition_ != "zero" && initialCondition_ != "longitudinal_mode" &&
        initialCondition_ != "potential_mode") {
        throw std::runtime_error("Elastic initial_condition must be zero, longitudinal_mode, or potential_mode");
    }
    initialAmplitude_ = config.number("initial_amplitude", 1.0);
    modeNumber_ = config.integer("mode_number", 1);
    modeIndices_ = config.vector("mode_indices", {2.0, 1.0});
    if (modeNumber_ <= 0) throw std::runtime_error("Elastic mode_number must be positive");
    if (modeIndices_.x <= 0.0 || modeIndices_.y <= 0.0 ||
        std::abs(modeIndices_.x - std::round(modeIndices_.x)) > 1.0e-10 ||
        std::abs(modeIndices_.y - std::round(modeIndices_.y)) > 1.0e-10) {
        throw std::runtime_error("Elastic mode_indices must be positive integers");
    }

    domainOrigin_ = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
    Vector2 upper{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest()};
    for (const Vector2& node : mesh.nodes) {
        domainOrigin_.x = std::min(domainOrigin_.x, node.x);
        domainOrigin_.y = std::min(domainOrigin_.y, node.y);
        upper.x = std::max(upper.x, node.x);
        upper.y = std::max(upper.y, node.y);
    }
    domainLengths_ = upper - domainOrigin_;
    if (domainLengths_.x <= 0.0 || domainLengths_.y <= 0.0) {
        throw std::runtime_error("Elastic cases require a non-degenerate two-dimensional domain");
    }

    loadTimeFunction_ = lowercase(config.get("load_time_function", "constant"));
    if (loadTimeFunction_ != "constant" && loadTimeFunction_ != "ramp" &&
        loadTimeFunction_ != "harmonic" && loadTimeFunction_ != "ramped_harmonic") {
        throw std::runtime_error("Elastic load_time_function must be constant, ramp, harmonic, or ramped_harmonic");
    }
    loadFrequency_ = config.number("load_frequency", 1.0);
    loadPhase_ = config.number("load_phase", 0.0);
    loadRampTime_ = config.number("load_ramp_time", 0.0);
    if (loadFrequency_ <= 0.0 || loadRampTime_ < 0.0) {
        throw std::runtime_error("Elastic load_frequency must be positive and load_ramp_time non-negative");
    }
    linearRelativeTolerance_ = config.number("linear_tolerance", 1.0e-11);
    linearAbsoluteTolerance_ = config.number("linear_absolute_tolerance", 1.0e-13);
    maximumLinearIterations_ = config.integer("maximum_linear_iterations", 2000);
    if (linearRelativeTolerance_ <= 0.0 || linearAbsoluteTolerance_ <= 0.0 || maximumLinearIterations_ <= 0) {
        throw std::runtime_error("Invalid elastic linear-solver settings");
    }
    if (config.has("probe_position")) {
        const Vector2 probe = config.vector("probe_position", {});
        probeNode_ = static_cast<int>(std::min_element(mesh.nodes.begin(), mesh.nodes.end(),
            [&probe](const Vector2& a, const Vector2& b) {
                return normSquared(a - probe) < normSquared(b - probe);
            }) - mesh.nodes.begin());
    }
    if (config.has("probe_positions")) {
        std::istringstream input(config.require("probe_positions"));
        std::vector<double> coordinates;
        double value = 0.0;
        while (input >> value) coordinates.push_back(value);
        if (!input.eof() || coordinates.empty() || coordinates.size() % 2 != 0) {
            throw std::runtime_error("Elastic probe_positions requires x y pairs");
        }
        for (std::size_t index = 0; index < coordinates.size(); index += 2) {
            const Vector2 probe{coordinates[index], coordinates[index + 1]};
            probeNodes_.push_back(static_cast<int>(std::min_element(mesh.nodes.begin(), mesh.nodes.end(),
                [&probe](const Vector2& a, const Vector2& b) {
                    return normSquared(a - probe) < normSquared(b - probe);
                }) - mesh.nodes.begin()));
        }
    }
}

std::vector<Vector2> ElasticSolver::shapeGradients(int cellIndex, const Vector2& point) const {
    const Cell& cell = mesh_.cells[cellIndex];
    const std::size_t count = cell.nodes.size();
    std::vector<Vector2> gradients(count);
    if (count == 3) {
        const Vector2& a = mesh_.nodes[cell.nodes[0]];
        const Vector2& b = mesh_.nodes[cell.nodes[1]];
        const Vector2& c = mesh_.nodes[cell.nodes[2]];
        const double twiceArea = cross(b - a, c - a);
        gradients[0] = {b.y - c.y, c.x - b.x};
        gradients[1] = {c.y - a.y, a.x - c.x};
        gradients[2] = {a.y - b.y, b.x - a.x};
        for (Vector2& gradient : gradients) gradient /= twiceArea;
        return gradients;
    }
    if (count != 4) throw std::runtime_error("Elastic elements must be linear triangles or quadrilaterals");

    constexpr std::array<double, 4> signs{-1.0, 1.0, 1.0, -1.0};
    double xi = 0.0;
    double eta = 0.0;
    double determinant = 0.0;
    for (int iteration = 0; iteration < 20; ++iteration) {
        Vector2 mapped;
        Vector2 xXi;
        Vector2 xEta;
        for (std::size_t i = 0; i < 4; ++i) {
            const double shape = 0.25 * (1.0 + signs[i] * xi) * (1.0 + signs[(i + 3) % 4] * eta);
            const double dXi = 0.25 * signs[i] * (1.0 + signs[(i + 3) % 4] * eta);
            const double dEta = 0.25 * signs[(i + 3) % 4] * (1.0 + signs[i] * xi);
            const Vector2& coordinate = mesh_.nodes[cell.nodes[i]];
            mapped += coordinate * shape;
            xXi += coordinate * dXi;
            xEta += coordinate * dEta;
        }
        const Vector2 residual = mapped - point;
        if (norm(residual) <= 1.0e-12 * std::sqrt(cell.volume)) break;
        determinant = xXi.x * xEta.y - xEta.x * xXi.y;
        if (std::abs(determinant) <= 1.0e-15) {
            throw std::runtime_error("Singular quadrilateral Jacobian in elastic inverse mapping");
        }
        const double deltaXi = (xEta.y * residual.x - xEta.x * residual.y) / determinant;
        const double deltaEta = (-xXi.y * residual.x + xXi.x * residual.y) / determinant;
        xi -= deltaXi;
        eta -= deltaEta;
        if (std::abs(deltaXi) + std::abs(deltaEta) < 1.0e-10) break;
        if (iteration == 19) throw std::runtime_error("Elastic quadrilateral inverse mapping did not converge");
    }

    Vector2 xXi;
    Vector2 xEta;
    std::array<double, 4> dXi{};
    std::array<double, 4> dEta{};
    for (std::size_t i = 0; i < 4; ++i) {
        dXi[i] = 0.25 * signs[i] * (1.0 + signs[(i + 3) % 4] * eta);
        dEta[i] = 0.25 * signs[(i + 3) % 4] * (1.0 + signs[i] * xi);
        const Vector2& coordinate = mesh_.nodes[cell.nodes[i]];
        xXi += coordinate * dXi[i];
        xEta += coordinate * dEta[i];
    }
    determinant = xXi.x * xEta.y - xEta.x * xXi.y;
    if (std::abs(determinant) <= 1.0e-15) throw std::runtime_error("Singular quadrilateral Jacobian in elastic element");
    for (std::size_t i = 0; i < 4; ++i) {
        gradients[i] = {(xEta.y * dXi[i] - xXi.y * dEta[i]) / determinant,
                        (-xEta.x * dXi[i] + xXi.x * dEta[i]) / determinant};
    }
    return gradients;
}

ElasticSolver::QuadraturePoint ElasticSolver::quadraturePoint(
    int cellIndex, double xi, double eta, double referenceWeight) const {
    const Cell& cell = mesh_.cells[cellIndex];
    const std::size_t count = cell.nodes.size();
    QuadraturePoint result;
    result.shape.resize(count);
    result.gradients.resize(count);
    if (count == 3) {
        const Vector2& a = mesh_.nodes[cell.nodes[0]];
        const Vector2& b = mesh_.nodes[cell.nodes[1]];
        const Vector2& c = mesh_.nodes[cell.nodes[2]];
        const double twiceArea = cross(b - a, c - a);
        result.gradients[0] = {b.y - c.y, c.x - b.x};
        result.gradients[1] = {c.y - a.y, a.x - c.x};
        result.gradients[2] = {a.y - b.y, b.x - a.x};
        for (Vector2& gradient : result.gradients) gradient /= twiceArea;
        result.shape = {1.0 - xi - eta, xi, eta};
        result.weight = referenceWeight * cell.volume;
        return result;
    }
    if (count != 4) throw std::runtime_error("Elastic elements must be linear triangles or quadrilaterals");

    constexpr std::array<double, 4> signs{-1.0, 1.0, 1.0, -1.0};
    Vector2 xXi;
    Vector2 xEta;
    for (std::size_t i = 0; i < 4; ++i) {
        const double etaSign = signs[(i + 3) % 4];
        result.shape[i] = 0.25 * (1.0 + signs[i] * xi) * (1.0 + etaSign * eta);
        const double dXi = 0.25 * signs[i] * (1.0 + etaSign * eta);
        const double dEta = 0.25 * etaSign * (1.0 + signs[i] * xi);
        const Vector2& coordinate = mesh_.nodes[cell.nodes[i]];
        xXi += coordinate * dXi;
        xEta += coordinate * dEta;
        result.gradients[i] = {dXi, dEta};
    }
    const double determinant = xXi.x * xEta.y - xEta.x * xXi.y;
    if (!(determinant > 1.0e-14 * cell.volume)) {
        throw std::runtime_error("Non-positive quadrilateral Jacobian in elastic primary-element quadrature");
    }
    for (std::size_t i = 0; i < 4; ++i) {
        const double dXi = result.gradients[i].x;
        const double dEta = result.gradients[i].y;
        result.gradients[i] = {(xEta.y * dXi - xXi.y * dEta) / determinant,
                               (-xEta.x * dXi + xXi.x * dEta) / determinant};
    }
    result.weight = referenceWeight * determinant;
    return result;
}

void ElasticSolver::assembleOperators() {
    const int nodeCount = static_cast<int>(mesh_.nodes.size());
    const int dofCount = 2 * nodeCount;
    std::fill(mass_.begin(), mass_.end(), 0.0);
    std::fill(nodalArea_.begin(), nodalArea_.end(), 0.0);
    std::fill(bodyLoad_.begin(), bodyLoad_.end(), 0.0);
    stiffness_ = SparseMatrix(dofCount);
    damping_ = SparseMatrix(dofCount);
    const Vector2 bodyForce = config_.vector("body_force", {});
    const double d00 = material_.lambdaBar + 2.0 * material_.mu;
    const double d01 = material_.lambdaBar;

    for (std::size_t cellIndex = 0; cellIndex < mesh_.cells.size(); ++cellIndex) {
        const Cell& cell = mesh_.cells[cellIndex];
        const std::size_t count = cell.nodes.size();
        const std::vector<Vector2> centreGradients = shapeGradients(static_cast<int>(cellIndex), cell.centre);
        Vector2 centreGradientSum;
        for (const Vector2& gradient : centreGradients) centreGradientSum += gradient;
        double gradientSum = norm(centreGradientSum);

        if (discretization_ == Discretization::FiniteElement) {
            double integratedArea = 0.0;
            const auto integrate = [&](const QuadraturePoint& point) {
                integratedArea += point.weight;
                Vector2 sum;
                for (const Vector2& gradient : point.gradients) sum += gradient;
                gradientSum = std::max(gradientSum, norm(sum));
                for (std::size_t a = 0; a < count; ++a) {
                    const int row = cell.nodes[a];
                    const double weightedShape = material_.thickness * point.weight * point.shape[a];
                    nodalArea_[row] += point.weight * point.shape[a];
                    mass_[2 * row] += material_.density * weightedShape;
                    mass_[2 * row + 1] += material_.density * weightedShape;
                    for (int component = 0; component < 2; ++component) {
                        bodyLoad_[2 * row + component] += weightedShape * bodyForce[component];
                    }
                    const Vector2& gradientA = point.gradients[a];
                    const std::array<std::array<double, 2>, 3> ba{{
                        {gradientA.x, 0.0}, {0.0, gradientA.y}, {gradientA.y, gradientA.x}
                    }};
                    for (std::size_t b = 0; b < count; ++b) {
                        const Vector2& gradientB = point.gradients[b];
                        const std::array<std::array<double, 2>, 3> db{{
                            {d00 * gradientB.x, d01 * gradientB.y},
                            {d01 * gradientB.x, d00 * gradientB.y},
                            {material_.mu * gradientB.y, material_.mu * gradientB.x}
                        }};
                        for (int i = 0; i < 2; ++i) {
                            for (int j = 0; j < 2; ++j) {
                                double coefficient = 0.0;
                                for (int k = 0; k < 3; ++k) coefficient += ba[k][i] * db[k][j];
                                stiffness_.add(2 * row + i, 2 * cell.nodes[b] + j,
                                               material_.thickness * point.weight * coefficient);
                            }
                        }
                    }
                }
            };
            if (count == 3) {
                integrate(quadraturePoint(static_cast<int>(cellIndex), 1.0 / 3.0, 1.0 / 3.0, 1.0));
            } else if (count == 4) {
                const double gauss = 1.0 / std::sqrt(3.0);
                for (double xi : {-gauss, gauss}) {
                    for (double eta : {-gauss, gauss}) {
                        integrate(quadraturePoint(static_cast<int>(cellIndex), xi, eta, 1.0));
                    }
                }
            } else {
                throw std::runtime_error("Elastic elements must be linear triangles or quadrilaterals");
            }
            geometryChecks_[cellIndex] = {cell.volume, integratedArea, gradientSum};
            if (std::abs(integratedArea - cell.volume) > 1.0e-10 * cell.volume) {
                throw std::runtime_error("Elastic primary-element quadrature does not reproduce element area");
            }
            if (gradientSum > 1.0e-9 / std::sqrt(cell.volume)) {
                throw std::runtime_error("Elastic shape functions violate the zero-gradient partition check");
            }
            continue;
        }

        double subAreaSum = 0.0;
        for (std::size_t a = 0; a < count; ++a) {
            const int row = cell.nodes[a];
            const Vector2& vertex = mesh_.nodes[row];
            const Vector2 previousMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + count - 1) % count]]);
            const Vector2 nextMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + 1) % count]]);
            const double subArea = polygonArea({vertex, nextMiddle, cell.centre, previousMiddle});
            if (subArea <= 0.0) throw std::runtime_error("Non-positive elastic median-dual sub-area");
            subAreaSum += subArea;
            nodalArea_[row] += subArea;
            mass_[2 * row] += material_.density * material_.thickness * subArea;
            mass_[2 * row + 1] += material_.density * material_.thickness * subArea;
            for (int component = 0; component < 2; ++component) {
                bodyLoad_[2 * row + component] += material_.thickness * subArea * bodyForce[component];
            }

            const std::array<std::pair<Vector2, Vector2>, 2> segments{{
                {nextMiddle, cell.centre}, {cell.centre, previousMiddle}
            }};
            for (const auto& [start, end] : segments) {
                const Vector2 areaVector = material_.thickness *
                    Vector2{end.y - start.y, start.x - end.x};
                const Vector2 middle = 0.5 * (start + end);
                const std::vector<Vector2> gradients = shapeGradients(static_cast<int>(cellIndex), middle);
                Vector2 sum;
                for (const Vector2& gradient : gradients) sum += gradient;
                gradientSum = std::max(gradientSum, norm(sum));
                for (std::size_t b = 0; b < count; ++b) {
                    const Vector2& gradient = gradients[b];
                    const std::array<std::array<double, 2>, 3> db{{
                        {d00 * gradient.x, d01 * gradient.y},
                        {d01 * gradient.x, d00 * gradient.y},
                        {material_.mu * gradient.y, material_.mu * gradient.x}
                    }};
                    const std::array<std::array<double, 3>, 2> normal{{
                        {areaVector.x, 0.0, areaVector.y},
                        {0.0, areaVector.y, areaVector.x}
                    }};
                    for (int i = 0; i < 2; ++i) {
                        for (int j = 0; j < 2; ++j) {
                            double coefficient = 0.0;
                            for (int k = 0; k < 3; ++k) coefficient += normal[i][k] * db[k][j];
                            stiffness_.add(2 * row + i, 2 * cell.nodes[b] + j, -coefficient);
                        }
                    }
                }
            }
        }
        geometryChecks_[cellIndex] = {cell.volume, subAreaSum, gradientSum};
        if (std::abs(subAreaSum - cell.volume) > 1.0e-10 * cell.volume) {
            throw std::runtime_error("Elastic dual areas do not reproduce element area");
        }
        if (gradientSum > 1.0e-9 / std::sqrt(cell.volume)) {
            throw std::runtime_error("Elastic shape functions violate the zero-gradient partition check");
        }
    }
    // Check closed dual control volume area-vector balance for interior nodes
    dualClosureError_ = 0.0;
    if (discretization_ == Discretization::MedianDual) {
        std::vector<Vector2> dualFluxSum(nodeCount);
        std::vector<char> boundaryNode(nodeCount, 0);
        for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
            const Face& face = mesh_.faces[faceIndex];
            boundaryNode[face.node0] = 1;
            boundaryNode[face.node1] = 1;
            const Vector2 halfArea = (0.5 * material_.thickness * face.area) * face.normal;
            dualFluxSum[face.node0] += halfArea;
            dualFluxSum[face.node1] += halfArea;
        }
        for (const Cell& cell : mesh_.cells) {
            const std::size_t count = cell.nodes.size();
            for (std::size_t a = 0; a < count; ++a) {
                const int row = cell.nodes[a];
                const Vector2& vertex = mesh_.nodes[row];
                const Vector2 previousMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + count - 1) % count]]);
                const Vector2 nextMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + 1) % count]]);
                const std::array<std::pair<Vector2, Vector2>, 2> segments{{
                    {nextMiddle, cell.centre}, {cell.centre, previousMiddle}
                }};
                for (const auto& [start, end] : segments) {
                    dualFluxSum[row] += material_.thickness * Vector2{end.y - start.y, start.x - end.x};
                }
            }
        }
        for (int node = 0; node < nodeCount; ++node) {
            dualClosureError_ = std::max(dualClosureError_, norm(dualFluxSum[node]));
        }
    }

    for (double value : mass_) {
        if (!(value > 0.0)) throw std::runtime_error("Elastic lumped mass is not positive at every degree of freedom");
    }
    for (int row = 0; row < dofCount; ++row) {
        damping_.add(row, row, rayleighMass_ * mass_[row]);
        for (const auto& [column, value] : stiffness_.row(row)) {
            damping_.add(row, column, rayleighStiffness_ * value);
        }
    }

    std::fill(prescribed_.begin(), prescribed_.end(), false);
    std::fill(prescribedValue_.begin(), prescribedValue_.end(), 0.0);
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const ElasticBoundaryCondition& condition = boundaryConditions_.face(static_cast<int>(faceIndex));
        for (int node : {mesh_.faces[faceIndex].node0, mesh_.faces[faceIndex].node1}) {
            for (int component = 0; component < 2; ++component) {
                if (!condition.fixed[component]) continue;
                const int dof = 2 * node + component;
                if (prescribed_[dof] &&
                    std::abs(prescribedValue_[dof] - condition.displacement[component]) > 1.0e-12) {
                    throw std::runtime_error("Conflicting prescribed elastic displacements at a boundary node");
                }
                prescribed_[dof] = true;
                prescribedValue_[dof] = condition.displacement[component];
            }
        }
    }
    if (!hasExternalTemperature_) initializeTemperatureField();
    assembleThermalLoad();
    hasCachedNewmark_ = false;
}

void ElasticSolver::initializeTemperatureField() {
    std::fill(temperature_.begin(), temperature_.end(), material_.referenceTemperature);
    if (!config_.has("temperature_field")) return;
    std::istringstream input(config_.require("temperature_field"));
    std::string kind;
    input >> kind;
    kind = lowercase(kind);
    if (kind == "uniform" || kind == "constant") {
        double value = material_.referenceTemperature;
        if (!(input >> value)) throw std::runtime_error("temperature_field uniform requires a temperature value");
        std::fill(temperature_.begin(), temperature_.end(), value);
    } else if (kind == "linear_x") {
        double t0 = 0.0, t1 = 0.0;
        if (!(input >> t0 >> t1)) throw std::runtime_error("temperature_field linear_x requires T0 T1");
        for (std::size_t n = 0; n < mesh_.nodes.size(); ++n) {
            const double frac = (mesh_.nodes[n].x - domainOrigin_.x) / domainLengths_.x;
            temperature_[n] = t0 + (t1 - t0) * frac;
        }
    } else if (kind == "linear_y") {
        double t0 = 0.0, t1 = 0.0;
        if (!(input >> t0 >> t1)) throw std::runtime_error("temperature_field linear_y requires T0 T1");
        for (std::size_t n = 0; n < mesh_.nodes.size(); ++n) {
            const double frac = (mesh_.nodes[n].y - domainOrigin_.y) / domainLengths_.y;
            temperature_[n] = t0 + (t1 - t0) * frac;
        }
    } else if (kind == "radial_log") {
        double r1 = 1.0, t1 = 300.0, r2 = 2.0, t2 = 300.0;
        if (!(input >> r1 >> t1 >> r2 >> t2) || !(r1 > 0.0) || !(r2 > r1)) {
            throw std::runtime_error("temperature_field radial_log requires r1 T1 r2 T2 with 0 < r1 < r2");
        }
        Vector2 center{0.0, 0.0};
        double cx = 0.0, cy = 0.0;
        if (input >> cx) {
            if (!(input >> cy)) throw std::runtime_error("temperature_field radial_log optional center requires cx cy");
            center = {cx, cy};
        }
        const double denom = std::log(r2 / r1);
        for (std::size_t n = 0; n < mesh_.nodes.size(); ++n) {
            const double r = std::max(r1, std::min(r2, norm(mesh_.nodes[n] - center)));
            temperature_[n] = t1 + (t2 - t1) * std::log(r / r1) / denom;
        }
    } else {
        throw std::runtime_error("Unknown elastic temperature_field: " + kind);
    }
}

double ElasticSolver::interpolateTemperature(int cellIndex, const Vector2& point) const {
    const Cell& cell = mesh_.cells[cellIndex];
    const std::size_t count = cell.nodes.size();
    if (count == 3) {
        const Vector2& a = mesh_.nodes[cell.nodes[0]];
        const Vector2& b = mesh_.nodes[cell.nodes[1]];
        const Vector2& c = mesh_.nodes[cell.nodes[2]];
        const double twiceArea = cross(b - a, c - a);
        const double n0 = cross(b - point, c - point) / twiceArea;
        const double n1 = cross(c - point, a - point) / twiceArea;
        const double n2 = 1.0 - n0 - n1;
        return n0 * temperature_[cell.nodes[0]] + n1 * temperature_[cell.nodes[1]] + n2 * temperature_[cell.nodes[2]];
    }
    constexpr std::array<double, 4> signs{-1.0, 1.0, 1.0, -1.0};
    double xi = 0.0, eta = 0.0;
    for (int iteration = 0; iteration < 20; ++iteration) {
        Vector2 mapped, xXi, xEta;
        for (std::size_t i = 0; i < 4; ++i) {
            const double shape = 0.25 * (1.0 + signs[i] * xi) * (1.0 + signs[(i + 3) % 4] * eta);
            const double dXi = 0.25 * signs[i] * (1.0 + signs[(i + 3) % 4] * eta);
            const double dEta = 0.25 * signs[(i + 3) % 4] * (1.0 + signs[i] * xi);
            const Vector2& coordinate = mesh_.nodes[cell.nodes[i]];
            mapped += coordinate * shape;
            xXi += coordinate * dXi;
            xEta += coordinate * dEta;
        }
        const Vector2 residual = mapped - point;
        if (norm(residual) <= 1.0e-12 * std::sqrt(cell.volume)) break;
        const double det = xXi.x * xEta.y - xEta.x * xXi.y;
        if (std::abs(det) <= 1.0e-14 * cell.volume) {
            throw std::runtime_error("Singular quadrilateral Jacobian in elastic temperature interpolation");
        }
        const double dxi = (xEta.y * residual.x - xEta.x * residual.y) / det;
        const double deta = (-xXi.y * residual.x + xXi.x * residual.y) / det;
        xi -= dxi;
        eta -= deta;
        if (std::abs(dxi) + std::abs(deta) < 1.0e-10) break;
    }
    double value = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        const double shape = 0.25 * (1.0 + signs[i] * xi) * (1.0 + signs[(i + 3) % 4] * eta);
        value += shape * temperature_[cell.nodes[i]];
    }
    return value;
}

void ElasticSolver::assembleThermalLoad() {
    std::fill(thermalLoad_.begin(), thermalLoad_.end(), 0.0);
    if (std::abs(material_.thermalStressFactor) <= 0.0) return;

    for (std::size_t cellIndex = 0; cellIndex < mesh_.cells.size(); ++cellIndex) {
        const Cell& cell = mesh_.cells[cellIndex];
        const std::size_t count = cell.nodes.size();
        if (discretization_ == Discretization::FiniteElement) {
            const auto integrate = [&](const QuadraturePoint& point) {
                double temp = 0.0;
                for (std::size_t b = 0; b < count; ++b) temp += point.shape[b] * temperature_[cell.nodes[b]];
                const double sigmaTh = material_.thermalStressFactor * (temp - material_.referenceTemperature);
                for (std::size_t a = 0; a < count; ++a) {
                    const int row = cell.nodes[a];
                    thermalLoad_[2 * row] += material_.thickness * point.weight * point.gradients[a].x * sigmaTh;
                    thermalLoad_[2 * row + 1] += material_.thickness * point.weight * point.gradients[a].y * sigmaTh;
                }
            };
            if (count == 3) {
                integrate(quadraturePoint(static_cast<int>(cellIndex), 1.0 / 3.0, 1.0 / 3.0, 1.0));
            } else {
                const double gauss = 1.0 / std::sqrt(3.0);
                for (double xi : {-gauss, gauss}) {
                    for (double eta : {-gauss, gauss}) {
                        integrate(quadraturePoint(static_cast<int>(cellIndex), xi, eta, 1.0));
                    }
                }
            }
            continue;
        }
        for (std::size_t a = 0; a < count; ++a) {
            const int row = cell.nodes[a];
            const Vector2& vertex = mesh_.nodes[row];
            const Vector2 previousMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + count - 1) % count]]);
            const Vector2 nextMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + 1) % count]]);
            const std::array<std::pair<Vector2, Vector2>, 2> segments{{
                {nextMiddle, cell.centre}, {cell.centre, previousMiddle}
            }};
            for (const auto& [start, end] : segments) {
                const Vector2 areaVector = material_.thickness * Vector2{end.y - start.y, start.x - end.x};
                const Vector2 middle = 0.5 * (start + end);
                const double temp = interpolateTemperature(static_cast<int>(cellIndex), middle);
                const double sigmaTh = material_.thermalStressFactor * (temp - material_.referenceTemperature);
                thermalLoad_[2 * row] -= areaVector.x * sigmaTh;
                thermalLoad_[2 * row + 1] -= areaVector.y * sigmaTh;
            }
        }
    }
}

void ElasticSolver::setNodalTemperature(const std::vector<double>& nodalTemperatures) {
    if (nodalTemperatures.size() != mesh_.nodes.size()) {
        throw std::runtime_error("Elastic nodal temperature vector size mismatch");
    }
    temperature_ = nodalTemperatures;
    hasExternalTemperature_ = true;
    if (initialized_) assembleThermalLoad();
}

void ElasticSolver::setBoundaryTraction(int patchIndex, const std::vector<Vector2>& faceTractions) {
    if (patchIndex < 0 || patchIndex >= static_cast<int>(mesh_.patches.size())) {
        throw std::runtime_error("Invalid patch index in ElasticSolver::setBoundaryTraction");
    }
    const auto& patchFaces = mesh_.patches[patchIndex].faces;
    if (faceTractions.size() != patchFaces.size()) {
        throw std::runtime_error("Face traction count mismatch on elastic coupling patch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        couplingTraction_[patchFaces[i]] = faceTractions[i];
        hasCouplingTraction_[patchFaces[i]] = 1;
    }
}

void ElasticSolver::setBoundaryPressure(int patchIndex, const std::vector<double>& facePressures) {
    if (patchIndex < 0 || patchIndex >= static_cast<int>(mesh_.patches.size())) {
        throw std::runtime_error("Invalid patch index in ElasticSolver::setBoundaryPressure");
    }
    const auto& patchFaces = mesh_.patches[patchIndex].faces;
    if (facePressures.size() != patchFaces.size()) {
        throw std::runtime_error("Face pressure count mismatch on elastic coupling patch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        couplingPressure_[patchFaces[i]] = facePressures[i];
        hasCouplingPressure_[patchFaces[i]] = 1;
    }
}

void ElasticSolver::setExternalNodalForces(const std::vector<Vector2>& nodalForces) {
    if (nodalForces.size() != mesh_.nodes.size()) {
        throw std::runtime_error("ElasticSolver::setExternalNodalForces size mismatch");
    }
    externalNodalForces_ = nodalForces;
    hasExternalNodalForces_ = true;
}

void ElasticSolver::clearCouplingLoads() {
    std::fill(hasCouplingTraction_.begin(), hasCouplingTraction_.end(), 0);
    std::fill(hasCouplingPressure_.begin(), hasCouplingPressure_.end(), 0);
    hasExternalNodalForces_ = false;
}

void ElasticSolver::saveState() {
    savedDisplacement_ = displacement_;
    savedVelocity_ = velocity_;
    savedAcceleration_ = acceleration_;
    savedTime_ = currentTime_;
}

void ElasticSolver::restoreState() {
    if (savedDisplacement_.empty()) return;
    displacement_ = savedDisplacement_;
    velocity_ = savedVelocity_;
    acceleration_ = savedAcceleration_;
    currentTime_ = savedTime_;
    recoverFields();
}

void ElasticSolver::solveSteadyStep() {
    if (!initialized_) initialize();
    solveSteady();
}

void ElasticSolver::writeStepOutputs(const std::filesystem::path& prefix, bool append) const {
    const std::filesystem::path summary = prefix.parent_path() / (prefix.stem().string() + "_summary.csv");
    const std::filesystem::path geometry = prefix.parent_path() / (prefix.stem().string() + "_geometry.csv");
    const std::filesystem::path cells = prefix.parent_path() / (prefix.stem().string() + "_cells.csv");
    const std::filesystem::path reactionsFile = prefix.parent_path() / (prefix.stem().string() + "_reactions.csv");
    if (!append) writeGeometry(geometry);
    writeSummary(summary, append);
    write(prefix);
    writeCells(cells);
    writeReactions(reactionsFile);
}

void ElasticSolver::initialize() {
    if (initialized_) return;
    assembleOperators();
    const Vector2 initialDisplacement = config_.vector("initial_displacement", {});
    const Vector2 initialVelocity = config_.vector("initial_velocity", {});
    const double waveNumber = (modeNumber_ - 0.5) * pi / domainLengths_.x;
    const double waveNumberX = modeIndices_.x * pi / domainLengths_.x;
    const double waveNumberY = modeIndices_.y * pi / domainLengths_.y;
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        Vector2 value = initialDisplacement;
        if (initialCondition_ == "longitudinal_mode") {
            value = {initialAmplitude_ * std::sin(waveNumber * (mesh_.nodes[node].x - domainOrigin_.x)), 0.0};
        } else if (initialCondition_ == "potential_mode") {
            const Vector2 offset = mesh_.nodes[node] - domainOrigin_;
            value = {initialAmplitude_ * std::sin(waveNumberX * offset.x) * std::cos(waveNumberY * offset.y),
                     initialAmplitude_ * (waveNumberY / waveNumberX) *
                         std::cos(waveNumberX * offset.x) * std::sin(waveNumberY * offset.y)};
        }
        for (int component = 0; component < 2; ++component) {
            const int dof = 2 * static_cast<int>(node) + component;
            displacement_[dof] = prescribed_[dof] ? prescribedValue_[dof] : value[component];
            velocity_[dof] = prescribed_[dof] ? 0.0 : initialVelocity[component];
        }
    }
    const std::vector<double> stiffnessDisplacement = multiply(stiffness_, displacement_);
    const std::vector<double> dampingVelocity = multiply(damping_, velocity_);
    const std::vector<double> forcing = externalLoad(0.0);
    for (std::size_t dof = 0; dof < displacement_.size(); ++dof) {
        acceleration_[dof] = prescribed_[dof] ? 0.0 :
            (forcing[dof] - dampingVelocity[dof] - stiffnessDisplacement[dof]) / mass_[dof];
    }
    recoverFields();
    initialized_ = true;

    int triangles = 0;
    int quadrilaterals = 0;
    double areaError = 0.0;
    double gradientSum = 0.0;
    for (const GeometryCheck& check : geometryChecks_) {
        areaError = std::max(areaError, std::abs(check.integratedArea - check.area));
        gradientSum = std::max(gradientSum, check.gradientSum);
    }
    for (const Cell& cell : mesh_.cells) {
        if (cell.nodes.size() == 3) ++triangles;
        else if (cell.nodes.size() == 4) ++quadrilaterals;
    }
    double symmetryError = 0.0;
    double stiffnessScale = 0.0;
    for (int row = 0; row < stiffness_.size(); ++row) {
        for (const auto& [column, value] : stiffness_.row(row)) {
            stiffnessScale = std::max(stiffnessScale, std::abs(value));
            const auto iterator = stiffness_.row(column).find(row);
            const double transpose = iterator == stiffness_.row(column).end() ? 0.0 : iterator->second;
            symmetryError = std::max(symmetryError, std::abs(value - transpose));
        }
    }
    stiffnessAsymmetry_ = symmetryError / std::max(stiffnessScale, 1.0e-30);
    std::cout << "Elastic discretization: "
              << (discretization_ == Discretization::MedianDual ? "median_dual" : "finite_element") << '\n'
              << "Elastic mesh: " << mesh_.nodes.size() << " nodes, " << triangles << " triangles, "
              << quadrilaterals << " quadrilaterals\n"
              << "Geometry checks: max area error " << areaError << ", max |sum(grad N)| " << gradientSum
              << ", max dual closure " << dualClosureError_
              << ", relative stiffness asymmetry " << stiffnessAsymmetry_ << '\n';
}

std::vector<double> ElasticSolver::multiply(const SparseMatrix& matrix,
                                            const std::vector<double>& values) const {
    std::vector<double> result(values.size(), 0.0);
    for (int row = 0; row < matrix.size(); ++row) {
        for (const auto& [column, coefficient] : matrix.row(row)) result[row] += coefficient * values[column];
    }
    return result;
}

double ElasticSolver::loadScale(double time) const {
    double ramp = 1.0;
    if ((loadTimeFunction_ == "ramp" || loadTimeFunction_ == "ramped_harmonic") &&
        loadRampTime_ > 0.0 && time < loadRampTime_) {
        ramp = 0.5 * (1.0 - std::cos(pi * time / loadRampTime_));
    }
    const double harmonic = loadTimeFunction_ == "harmonic" || loadTimeFunction_ == "ramped_harmonic"
        ? std::sin(2.0 * pi * loadFrequency_ * time + loadPhase_) : 1.0;
    return ramp * harmonic;
}

std::vector<double> ElasticSolver::externalLoad(double time) const {
    const double scale = loadScale(time);
    std::vector<double> result = bodyLoad_;
    for (std::size_t dof = 0; dof < result.size(); ++dof) {
        result[dof] = result[dof] * scale + thermalLoad_[dof];
    }
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const ElasticBoundaryCondition& condition = boundaryConditions_.face(static_cast<int>(faceIndex));
        Vector2 traction = condition.traction;
        if (condition.usePressure) traction -= face.normal * condition.pressure;
        if (condition.useKirsch) traction = kirschTraction(condition, face.centre, face.normal);
        if (condition.useParabolicY) {
            // Consistent 2-point Gauss quadrature on edge integrates parabolic shear force & moment exactly
            const double halfHeight = 0.5 * (condition.parabolicYMax - condition.parabolicYMin);
            const double yMid = 0.5 * (condition.parabolicYMax + condition.parabolicYMin);
            const double peak = 0.75 * condition.parabolicLoad / (material_.thickness * halfHeight);
            const Vector2& p0 = mesh_.nodes[face.node0];
            const Vector2& p1 = mesh_.nodes[face.node1];
            const double gauss = 1.0 / std::sqrt(3.0);
            double f0y = 0.0, f1y = 0.0;
            for (double xi : {-gauss, gauss}) {
                const double n0 = 0.5 * (1.0 - xi);
                const double n1 = 0.5 * (1.0 + xi);
                const double y = n0 * p0.y + n1 * p1.y;
                const double eta = (y - yMid) / halfHeight;
                const double ty = scale * peak * std::max(0.0, 1.0 - eta * eta);
                const double w = 0.5 * material_.thickness * face.area;
                f0y += w * n0 * ty;
                f1y += w * n1 * ty;
            }
            result[2 * face.node0 + 1] += f0y;
            result[2 * face.node1 + 1] += f1y;
            Vector2 extraTraction;
            if (hasCouplingTraction_[faceIndex]) extraTraction += couplingTraction_[faceIndex];
            if (hasCouplingPressure_[faceIndex]) extraTraction -= face.normal * couplingPressure_[faceIndex];
            const Vector2 extraNodal = extraTraction * (0.5 * material_.thickness * face.area);
            for (int node : {face.node0, face.node1}) {
                result[2 * node] += extraNodal.x;
                result[2 * node + 1] += extraNodal.y;
            }
            continue;
        }
        Vector2 totalTraction = traction * scale;
        if (hasCouplingTraction_[faceIndex]) totalTraction += couplingTraction_[faceIndex];
        if (hasCouplingPressure_[faceIndex]) totalTraction -= face.normal * couplingPressure_[faceIndex];
        const Vector2 nodalForce = totalTraction * (0.5 * material_.thickness * face.area);
        for (int node : {face.node0, face.node1}) {
            result[2 * node] += nodalForce.x;
            result[2 * node + 1] += nodalForce.y;
        }
    }
    if (hasExternalNodalForces_) {
        for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
            result[2 * node] += material_.thickness * externalNodalForces_[node].x;
            result[2 * node + 1] += material_.thickness * externalNodalForces_[node].y;
        }
    }
    return result;
}

void ElasticSolver::applyPrescribed(SparseMatrix& matrix, std::vector<double>& rhs,
                                    const std::vector<double>& values) const {
    for (std::size_t dof = 0; dof < prescribed_.size(); ++dof) {
        if (!prescribed_[dof]) continue;
        const double value = values[dof];
        for (int row = 0; row < matrix.size(); ++row) {
            if (row == static_cast<int>(dof) || prescribed_[row]) continue;
            const auto iterator = matrix.row(row).find(static_cast<int>(dof));
            if (iterator != matrix.row(row).end()) rhs[row] -= iterator->second * value;
        }
        matrix.pinZero(static_cast<int>(dof));
        rhs[dof] = value;
    }
}

void ElasticSolver::solveSteady() {
    SparseMatrix effective = stiffness_;
    std::vector<double> rhs = externalLoad(0.0);
    std::vector<double> next = displacement_;
    for (std::size_t dof = 0; dof < prescribed_.size(); ++dof) {
        if (prescribed_[dof]) next[dof] = prescribedValue_[dof];
    }
    applyPrescribed(effective, rhs, next);
    system_.setMatrix(effective);
    const LinearSolveInfo info = system_.solve(rhs, next, config_.get("elastic_ksp", discretization_ == Discretization::FiniteElement ? "cg" : "bcgs"),
        config_.get("elastic_pc", discretization_ == Discretization::FiniteElement ? "icc" : "ilu"), linearRelativeTolerance_, linearAbsoluteTolerance_,
        maximumLinearIterations_);
    lastLinearIterations_ = info.iterations;
    lastLinearResidual_ = info.residual;
    displacement_ = std::move(next);
    std::fill(velocity_.begin(), velocity_.end(), 0.0);
    std::fill(acceleration_.begin(), acceleration_.end(), 0.0);
    currentTime_ = 0.0;
    recoverFields();
}

void ElasticSolver::advance(double dt) {
    if (!initialized_) initialize();
    if (timeScheme_ != "newmark") throw std::runtime_error("advance is available only for elastic Newmark analysis");
    if (!(dt > 0.0)) throw std::runtime_error("Elastic time step must be positive");
    const int count = static_cast<int>(displacement_.size());
    const double targetTime = currentTime_ + dt;
    const double a0 = 1.0 / (newmarkBeta_ * dt * dt);
    const double a1 = newmarkGamma_ / (newmarkBeta_ * dt);
    const double a2 = 1.0 / (newmarkBeta_ * dt);
    const double a3 = 1.0 / (2.0 * newmarkBeta_) - 1.0;
    const double a4 = newmarkGamma_ / newmarkBeta_ - 1.0;
    const double a5 = 0.5 * dt * (newmarkGamma_ / newmarkBeta_ - 2.0);

    std::vector<double> rhs = externalLoad(targetTime);
    std::vector<double> dampingHistory(count, 0.0);
    for (int dof = 0; dof < count; ++dof) {
        rhs[dof] += mass_[dof] * (a0 * displacement_[dof] + a2 * velocity_[dof] + a3 * acceleration_[dof]);
        dampingHistory[dof] = a1 * displacement_[dof] + a4 * velocity_[dof] + a5 * acceleration_[dof];
    }
    const std::vector<double> dampingContribution = multiply(damping_, dampingHistory);
    for (int dof = 0; dof < count; ++dof) rhs[dof] += dampingContribution[dof];

    std::vector<double> next = displacement_;
    for (int dof = 0; dof < count; ++dof) {
        if (prescribed_[dof]) next[dof] = prescribedValue_[dof];
    }

    if (!hasCachedNewmark_ || std::abs(dt - cachedNewmarkDt_) > 1.0e-14 * std::max(1.0, dt)) {
        cachedNewmarkRaw_ = stiffness_;
        for (int row = 0; row < count; ++row) {
            cachedNewmarkRaw_.add(row, row, a0 * mass_[row]);
            for (const auto& [column, value] : damping_.row(row)) cachedNewmarkRaw_.add(row, column, a1 * value);
        }
        SparseMatrix pinned = cachedNewmarkRaw_;
        std::vector<double> dummyRhs(count, 0.0);
        applyPrescribed(pinned, dummyRhs, next);
        system_.setMatrix(pinned);
        cachedNewmarkDt_ = dt;
        hasCachedNewmark_ = true;
    }
    // Apply prescribed DOF values to RHS using the unpinned effective matrix
    for (int row = 0; row < count; ++row) {
        if (prescribed_[row]) {
            rhs[row] = next[row];
            continue;
        }
        for (const auto& [col, val] : cachedNewmarkRaw_.row(row)) {
            if (prescribed_[col] && next[col] != 0.0) rhs[row] -= val * next[col];
        }
    }
    const LinearSolveInfo info = system_.solve(rhs, next, config_.get("elastic_ksp", discretization_ == Discretization::FiniteElement ? "cg" : "bcgs"),
        config_.get("elastic_pc", discretization_ == Discretization::FiniteElement ? "icc" : "ilu"), linearRelativeTolerance_, linearAbsoluteTolerance_,
        maximumLinearIterations_);
    lastLinearIterations_ = info.iterations;
    lastLinearResidual_ = info.residual;

    std::vector<double> nextVelocity(count, 0.0);
    std::vector<double> nextAcceleration(count, 0.0);
    for (int dof = 0; dof < count; ++dof) {
        nextAcceleration[dof] = a0 * (next[dof] - displacement_[dof]) - a2 * velocity_[dof] -
            a3 * acceleration_[dof];
        nextVelocity[dof] = a1 * (next[dof] - displacement_[dof]) - a4 * velocity_[dof] -
            a5 * acceleration_[dof];
        if (prescribed_[dof]) {
            nextVelocity[dof] = 0.0;
            nextAcceleration[dof] = 0.0;
        }
        if (!std::isfinite(next[dof]) || !std::isfinite(nextVelocity[dof]) || !std::isfinite(nextAcceleration[dof])) {
            throw std::runtime_error("Non-finite elastic solution at time " + std::to_string(targetTime));
        }
    }
    displacement_ = std::move(next);
    velocity_ = std::move(nextVelocity);
    acceleration_ = std::move(nextAcceleration);
    currentTime_ = targetTime;
    recoverFields();
}

void ElasticSolver::recoverFields() {
    const double d00 = material_.lambdaBar + 2.0 * material_.mu;
    for (std::size_t cellIndex = 0; cellIndex < mesh_.cells.size(); ++cellIndex) {
        const Cell& cell = mesh_.cells[cellIndex];
        const std::vector<Vector2> gradients = shapeGradients(static_cast<int>(cellIndex), cell.centre);
        CellField field;
        for (std::size_t a = 0; a < cell.nodes.size(); ++a) {
            const int dof = 2 * cell.nodes[a];
            field.strain[0] += gradients[a].x * displacement_[dof];
            field.strain[1] += gradients[a].y * displacement_[dof + 1];
            field.strain[2] += gradients[a].y * displacement_[dof] + gradients[a].x * displacement_[dof + 1];
        }
        const double cellTemp = interpolateTemperature(static_cast<int>(cellIndex), cell.centre);
        const double sigmaTh = material_.thermalStressFactor * (cellTemp - material_.referenceTemperature);
        field.stress = {d00 * field.strain[0] + material_.lambdaBar * field.strain[1] - sigmaTh,
                        material_.lambdaBar * field.strain[0] + d00 * field.strain[1] - sigmaTh,
                        material_.mu * field.strain[2]};
        const double stressZZ = planeStrain_
            ? material_.lambdaBar * (field.strain[0] + field.strain[1]) - sigmaTh : 0.0;
        field.vonMises = std::sqrt(std::max(0.0,
            0.5 * ((field.stress[0] - field.stress[1]) * (field.stress[0] - field.stress[1]) +
                   (field.stress[1] - stressZZ) * (field.stress[1] - stressZZ) +
                   (stressZZ - field.stress[0]) * (stressZZ - field.stress[0])) +
            3.0 * field.stress[2] * field.stress[2]));
        cellFields_[cellIndex] = field;
    }
}

std::vector<double> ElasticSolver::reactions() const {
    const std::vector<double> stiffnessDisplacement = multiply(stiffness_, displacement_);
    const std::vector<double> dampingVelocity = multiply(damping_, velocity_);
    const std::vector<double> forcing = externalLoad(currentTime_);
    std::vector<double> result(displacement_.size(), 0.0);
    for (std::size_t dof = 0; dof < result.size(); ++dof) {
        if (prescribed_[dof]) {
            result[dof] = mass_[dof] * acceleration_[dof] + dampingVelocity[dof] +
                stiffnessDisplacement[dof] - forcing[dof];
        }
    }
    return result;
}

double ElasticSolver::residualNorm() const {
    const std::vector<double> stiffnessDisplacement = multiply(stiffness_, displacement_);
    const std::vector<double> dampingVelocity = multiply(damping_, velocity_);
    const std::vector<double> forcing = externalLoad(currentTime_);
    double residual2 = 0.0;
    for (std::size_t dof = 0; dof < displacement_.size(); ++dof) {
        if (prescribed_[dof]) continue;
        const double residual = forcing[dof] - mass_[dof] * acceleration_[dof] -
            dampingVelocity[dof] - stiffnessDisplacement[dof];
        residual2 += residual * residual;
    }
    return std::sqrt(residual2) / std::max(1.0, vectorNorm(forcing));
}

double ElasticSolver::kineticEnergy() const {
    double result = 0.0;
    for (std::size_t dof = 0; dof < displacement_.size(); ++dof) {
        result += 0.5 * mass_[dof] * velocity_[dof] * velocity_[dof];
    }
    return result;
}

double ElasticSolver::strainEnergy() const {
    if (std::abs(material_.thermalStressFactor) > 0.0) {
        bool nonZeroDeltaT = false;
        for (double t : temperature_) {
            if (std::abs(t - material_.referenceTemperature) > 1.0e-14) {
                nonZeroDeltaT = true;
                break;
            }
        }
        if (nonZeroDeltaT) {
            double result = 0.0;
            for (std::size_t cellIndex = 0; cellIndex < mesh_.cells.size(); ++cellIndex) {
                const Cell& cell = mesh_.cells[cellIndex];
                const CellField& cf = cellFields_[cellIndex];
                const double cellTemp = interpolateTemperature(static_cast<int>(cellIndex), cell.centre);
                const double epsTh = material_.thermalExpansion * (cellTemp - material_.referenceTemperature);
                double density = cf.stress[0] * (cf.strain[0] - epsTh) +
                                 cf.stress[1] * (cf.strain[1] - epsTh) +
                                 cf.stress[2] * cf.strain[2];
                if (planeStrain_) {
                    const double sigmaTh = material_.thermalStressFactor * (cellTemp - material_.referenceTemperature);
                    const double stressZZ = material_.lambdaBar * (cf.strain[0] + cf.strain[1]) - sigmaTh;
                    density += stressZZ * (-epsTh);
                }
                result += 0.5 * material_.thickness * cell.volume * density;
            }
            return std::max(0.0, result);
        }
    }
    const std::vector<double> stiffnessDisplacement = multiply(stiffness_, displacement_);
    double result = 0.0;
    for (std::size_t dof = 0; dof < displacement_.size(); ++dof) {
        result += 0.5 * displacement_[dof] * stiffnessDisplacement[dof];
    }
    return result;
}

double ElasticSolver::maximumDisplacement() const {
    double result = 0.0;
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        result = std::max(result, std::sqrt(displacement_[2 * node] * displacement_[2 * node] +
                                            displacement_[2 * node + 1] * displacement_[2 * node + 1]));
    }
    return result;
}

std::filesystem::path ElasticSolver::outputFile() const {
    std::filesystem::path output = config_.get("output", "results/elastic.plt");
    return output.is_absolute() ? output : caseDirectory_ / output;
}

void ElasticSolver::write(const std::filesystem::path& file) const {
    const std::size_t nodes = mesh_.nodes.size();
    std::vector<double> ux(nodes), uy(nodes), vx(nodes), vy(nodes), ax(nodes), ay(nodes), magnitude(nodes);
    std::vector<double> sigmaXX(nodes, 0.0), sigmaYY(nodes, 0.0), sigmaXY(nodes, 0.0), vonMises(nodes, 0.0);
    std::vector<double> weights(nodes, 0.0);
    for (std::size_t node = 0; node < nodes; ++node) {
        ux[node] = displacement_[2 * node];
        uy[node] = displacement_[2 * node + 1];
        vx[node] = velocity_[2 * node];
        vy[node] = velocity_[2 * node + 1];
        ax[node] = acceleration_[2 * node];
        ay[node] = acceleration_[2 * node + 1];
        magnitude[node] = std::sqrt(ux[node] * ux[node] + uy[node] * uy[node]);
    }
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        const double weight = mesh_.cells[cell].volume / mesh_.cells[cell].nodes.size();
        const CellField& field = cellFields_[cell];
        for (int node : mesh_.cells[cell].nodes) {
            weights[node] += weight;
            sigmaXX[node] += weight * field.stress[0];
            sigmaYY[node] += weight * field.stress[1];
            sigmaXY[node] += weight * field.stress[2];
            vonMises[node] += weight * field.vonMises;
        }
    }
    for (std::size_t node = 0; node < nodes; ++node) {
        sigmaXX[node] /= weights[node];
        sigmaYY[node] /= weights[node];
        sigmaXY[node] /= weights[node];
        vonMises[node] /= weights[node];
    }
    writeNodalTecplot(file, mesh_, {{"u_x", &ux}, {"u_y", &uy}, {"v_x", &vx}, {"v_y", &vy},
        {"a_x", &ax}, {"a_y", &ay}, {"displacement_magnitude", &magnitude}, {"sigma_xx", &sigmaXX},
        {"sigma_yy", &sigmaYY}, {"sigma_xy", &sigmaXY}, {"von_mises", &vonMises},
        {"nodal_area", &nodalArea_}, {"dual_area", &nodalArea_}},
        name(), currentTime_);
}

void ElasticSolver::writeSummary(const std::filesystem::path& file, bool append) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write elastic summary: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) {
        output << "time,max_abs_u_x,max_abs_u_y,max_displacement,kinetic_energy,strain_energy,total_energy,"
                  "residual_norm,external_force_x,external_force_y,reaction_force_x,reaction_force_y,"
                  "linear_iterations,linear_residual,discretization,stiffness_relative_asymmetry,"
                  "nodal_area_sum,total_mass\n";
    }
    double maximumX = 0.0;
    double maximumY = 0.0;
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        maximumX = std::max(maximumX, std::abs(displacement_[2 * node]));
        maximumY = std::max(maximumY, std::abs(displacement_[2 * node + 1]));
    }
    const std::vector<double> forcing = externalLoad(currentTime_);
    const std::vector<double> reaction = reactions();
    Vector2 externalForce;
    Vector2 reactionForce;
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        externalForce += {forcing[2 * node], forcing[2 * node + 1]};
        reactionForce += {reaction[2 * node], reaction[2 * node + 1]};
    }
    const double kinetic = kineticEnergy();
    const double strain = strainEnergy();
    double nodalAreaSum = 0.0;
    double totalMass = 0.0;
    for (double value : nodalArea_) nodalAreaSum += value;
    for (double value : mass_) totalMass += 0.5 * value;
    output << currentTime_ << ',' << maximumX << ',' << maximumY << ',' << maximumDisplacement() << ','
           << kinetic << ',' << strain << ',' << kinetic + strain << ',' << residualNorm() << ','
           << externalForce.x << ',' << externalForce.y << ',' << reactionForce.x << ',' << reactionForce.y << ','
           << lastLinearIterations_ << ',' << lastLinearResidual_ << ','
           << (discretization_ == Discretization::MedianDual ? "median_dual" : "finite_element") << ','
           << stiffnessAsymmetry_ << ',' << nodalAreaSum << ',' << totalMass << '\n';
}

void ElasticSolver::writeProbe(const std::filesystem::path& file, bool append) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write elastic probe: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) output << "time,node,x,y,u_x,u_y,v_x,v_y,a_x,a_y\n";
    const int dof = 2 * probeNode_;
    output << currentTime_ << ',' << probeNode_ << ',' << mesh_.nodes[probeNode_].x << ',' << mesh_.nodes[probeNode_].y
           << ',' << displacement_[dof] << ',' << displacement_[dof + 1] << ',' << velocity_[dof] << ','
           << velocity_[dof + 1] << ',' << acceleration_[dof] << ',' << acceleration_[dof + 1] << '\n';
}

void ElasticSolver::writeProbeArray(const std::filesystem::path& file, bool append) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write elastic probe array: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) output << "time,probe,node,x,y,u_x,u_y,v_x,v_y,a_x,a_y\n";
    for (std::size_t probe = 0; probe < probeNodes_.size(); ++probe) {
        const int node = probeNodes_[probe];
        const int dof = 2 * node;
        output << currentTime_ << ',' << probe << ',' << node << ',' << mesh_.nodes[node].x << ',' << mesh_.nodes[node].y
               << ',' << displacement_[dof] << ',' << displacement_[dof + 1] << ',' << velocity_[dof] << ','
               << velocity_[dof + 1] << ',' << acceleration_[dof] << ',' << acceleration_[dof + 1] << '\n';
    }
}

void ElasticSolver::writeGeometry(const std::filesystem::path& file) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file);
    if (!output) throw std::runtime_error("Cannot write elastic geometry diagnostics: " + file.string());
    output << std::setprecision(12) << std::scientific
           << "cell,area,integrated_area_sum,subarea_sum,area_error,gradient_sum\n";
    for (std::size_t cell = 0; cell < geometryChecks_.size(); ++cell) {
        const GeometryCheck& check = geometryChecks_[cell];
        output << cell << ',' << check.area << ',' << check.integratedArea << ',' << check.integratedArea << ','
               << std::abs(check.area - check.integratedArea) << ',' << check.gradientSum << '\n';
    }
}

void ElasticSolver::writeCells(const std::filesystem::path& file) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file);
    if (!output) throw std::runtime_error("Cannot write elastic cell fields: " + file.string());
    output << std::setprecision(12) << std::scientific
           << "cell,x,y,strain_xx,strain_yy,strain_xy,sigma_xx,sigma_yy,sigma_xy,von_mises\n";
    for (std::size_t cell = 0; cell < cellFields_.size(); ++cell) {
        const CellField& field = cellFields_[cell];
        const Vector2& centre = mesh_.cells[cell].centre;
        output << cell << ',' << centre.x << ',' << centre.y;
        for (double value : field.strain) output << ',' << value;
        for (double value : field.stress) output << ',' << value;
        output << ',' << field.vonMises << '\n';
    }
}

void ElasticSolver::writeReactions(const std::filesystem::path& file) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file);
    if (!output) throw std::runtime_error("Cannot write elastic reactions: " + file.string());
    const std::vector<double> reaction = reactions();
    output << std::setprecision(12) << std::scientific
           << "node,x,y,fixed_x,fixed_y,reaction_x,reaction_y,displacement_x,displacement_y\n";
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        const int dof = 2 * static_cast<int>(node);
        if (!prescribed_[dof] && !prescribed_[dof + 1]) continue;
        output << node << ',' << mesh_.nodes[node].x << ',' << mesh_.nodes[node].y << ','
               << static_cast<int>(prescribed_[dof]) << ',' << static_cast<int>(prescribed_[dof + 1]) << ','
               << reaction[dof] << ',' << reaction[dof + 1] << ',' << displacement_[dof] << ','
               << displacement_[dof + 1] << '\n';
    }
}

void ElasticSolver::run() {
    initialize();
    const std::filesystem::path output = outputFile();
    const std::filesystem::path summary = output.parent_path() / (output.stem().string() + "_summary.csv");
    const std::filesystem::path geometry = output.parent_path() / (output.stem().string() + "_geometry.csv");
    const std::filesystem::path cells = output.parent_path() / (output.stem().string() + "_cells.csv");
    const std::filesystem::path reactionsFile = output.parent_path() / (output.stem().string() + "_reactions.csv");
    writeGeometry(geometry);
    if (timeScheme_ == "steady") {
        solveSteady();
        writeSummary(summary, false);
        write(output);
        writeCells(cells);
        writeReactions(reactionsFile);
        std::cout << "Steady elastic solve: linear iterations " << lastLinearIterations_ << ", residual "
                  << lastLinearResidual_ << ", max|u| " << maximumDisplacement() << ", balance residual "
                  << residualNorm() << "\nTecplot output: " << output << '\n';
        return;
    }

    const double endTime = config_.number("end_time", 1.0);
    double dt = config_.number("dt", 0.01);
    if (endTime <= 0.0 || dt <= 0.0) throw std::runtime_error("Elastic end_time and dt must be positive");
    const int maximumSteps = config_.integer("maximum_steps", 1000000);
    const int steps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
    if (steps <= 0 || steps > maximumSteps) throw std::runtime_error("Elastic step count exceeds maximum_steps");
    dt = endTime / static_cast<double>(steps);
    const int outputInterval = config_.integer("output_interval", steps);
    const int logInterval = config_.integer("log_interval", 100);
    const std::filesystem::path probe = output.parent_path() / (output.stem().string() + "_probe.csv");
    const std::filesystem::path probeArray = output.parent_path() / (output.stem().string() + "_probes.csv");
    writeSummary(summary, false);
    if (probeNode_ >= 0) writeProbe(probe, false);
    if (!probeNodes_.empty()) writeProbeArray(probeArray, false);
    std::cout << "Elastic Newmark: steps " << steps << ", dt " << dt << ", beta " << newmarkBeta_
              << ", gamma " << newmarkGamma_ << '\n';

    for (int step = 1; step <= steps; ++step) {
        advance(dt);
        writeSummary(summary, true);
        if (probeNode_ >= 0) writeProbe(probe, true);
        if (!probeNodes_.empty()) writeProbeArray(probeArray, true);
        if ((outputInterval > 0 && step % outputInterval == 0) || step == steps) {
            const std::filesystem::path stepFile = output.parent_path() /
                (output.stem().string() + "_" + std::to_string(step) + output.extension().string());
            write(stepFile);
        }
        if (step == 1 || step == steps || (logInterval > 0 && step % logInterval == 0)) {
            std::cout << "step " << step << ", time " << currentTime_ << ", max|u| " << maximumDisplacement()
                      << ", energy " << kineticEnergy() + strainEnergy() << ", linear " << lastLinearIterations_ << '\n';
        }
    }
    writeCells(cells);
    writeReactions(reactionsFile);
    std::cout << "Tecplot output: " << output.parent_path() << '\n';
}

} // namespace mp
