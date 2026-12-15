#include "acoustic/AcousticSolver.hpp"

#include "fvm/TecplotWriter.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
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

Vector2 polygonCentroid(const std::vector<Vector2>& points) {
    double twiceArea = 0.0;
    Vector2 centroid;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const Vector2& a = points[i];
        const Vector2& b = points[(i + 1) % points.size()];
        const double contribution = cross(a, b);
        twiceArea += contribution;
        centroid += (a + b) * contribution;
    }
    return centroid / (3.0 * twiceArea);
}

bool diagonalMatrix(const SparseMatrix& matrix) {
    for (int row = 0; row < matrix.size(); ++row) {
        for (const auto& [column, value] : matrix.row(row)) {
            if (column != row && value != 0.0) return false;
        }
    }
    return true;
}

} // namespace

std::string AcousticSolver::name() const {
    return discretization_ == Discretization::MedianDual
        ? "median-dual-fvm-acoustic" : "finite-element-acoustic";
}

AcousticSolver::AcousticSolver(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory)
    : mesh_(mesh), config_(config), caseDirectory_(std::move(caseDirectory)),
      boundaryConditions_(mesh, config), properties_(mesh.cells.size()),
      mass_(mesh.nodes.size(), 0.0), nodalArea_(mesh.nodes.size(), 0.0),
      damping_(static_cast<int>(mesh.nodes.size())), stiffness_(static_cast<int>(mesh.nodes.size())),
      system_(static_cast<int>(mesh.nodes.size())), pressure_(mesh.nodes.size(), 0.0),
      pressureRate_(mesh.nodes.size(), 0.0), pressureAcceleration_(mesh.nodes.size(), 0.0),
      previousPressure_(mesh.nodes.size(), 0.0),
      couplingNormalAccel_(mesh.faces.size(), 0.0), hasCouplingNormalAccel_(mesh.faces.size(), 0),
      externalNodalSource_(mesh.nodes.size(), 0.0),
      prescribedKind_(mesh.nodes.size(), -1),
      prescribedValue_(mesh.nodes.size(), 0.0), sourceWeights_(mesh.nodes.size(), 0.0),
      dipoleWeights_(mesh.nodes.size()), geometryChecks_(mesh.cells.size()) {
    soundSpeed_ = config.number("sound_speed", 1.0);
    const double density = config.number("density", 1.0);
    meanVelocity_ = config.vector("mean_velocity", {});
    if (soundSpeed_ <= 0.0 || density <= 0.0) {
        throw std::runtime_error("Acoustic density and sound_speed must be positive");
    }
    const std::string discretization = lowercase(config.get("acoustic_discretization", "median_dual"));
    if (discretization == "median_dual" || discretization == "dual" ||
        discretization == "node_centered" || discretization == "vertex_centered" ||
        discretization == "fvm") {
        discretization_ = Discretization::MedianDual;
    } else if (discretization == "finite_element" || discretization == "fem" ||
               discretization == "primary_element" || discretization == "primary" ||
               discretization == "element") {
        discretization_ = Discretization::FiniteElement;
    } else {
        throw std::runtime_error("acoustic_discretization must be median_dual or finite_element");
    }
    const bool hasSecondMedium = config.has("second_medium_x_min");
    const double secondXMin = config.number("second_medium_x_min", 0.0);
    const double secondDensity = config.number("second_medium_density", density);
    const double secondSoundSpeed = config.number("second_medium_sound_speed", soundSpeed_);
    const Vector2 secondVelocity = config.vector("second_medium_velocity", meanVelocity_);
    if (hasSecondMedium && (secondDensity <= 0.0 || secondSoundSpeed <= 0.0)) {
        throw std::runtime_error("Second acoustic medium requires positive density and sound_speed");
    }
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        CellProperties& property = properties_[cell];
        const bool inSecond = hasSecondMedium && mesh.cells[cell].centre.x >= secondXMin;
        property.density = inSecond ? secondDensity : density;
        property.soundSpeed = inSecond ? secondSoundSpeed : soundSpeed_;
        const Vector2 vel = inSecond ? secondVelocity : meanVelocity_;
        property.mach = vel / property.soundSpeed;
        if (normSquared(property.mach) >= 1.0) {
            throw std::runtime_error("The acoustic formulation requires a subsonic background: |M| < 1");
        }
    }

    cavityOrigin_ = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
    Vector2 upper{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest()};
    for (const Vector2& node : mesh.nodes) {
        cavityOrigin_.x = std::min(cavityOrigin_.x, node.x);
        cavityOrigin_.y = std::min(cavityOrigin_.y, node.y);
        upper.x = std::max(upper.x, node.x);
        upper.y = std::max(upper.y, node.y);
    }
    cavityLengths_ = upper - cavityOrigin_;
    if (cavityLengths_.x <= 0.0 || cavityLengths_.y <= 0.0) {
        throw std::runtime_error("Acoustic cases require a non-degenerate two-dimensional domain");
    }

    const std::string initial = lowercase(config.get("initial_condition", "zero"));
    if (initial == "zero" || initial == "constant") initialKind_ = InitialKind::Zero;
    else if (initial == "cavity_mode" || initial == "cavitymode") initialKind_ = InitialKind::CavityMode;
    else if (initial == "plane_wave" || initial == "planewave") initialKind_ = InitialKind::PlaneWave;
    else if (initial == "gaussian_pulse" || initial == "gaussianpulse") initialKind_ = InitialKind::GaussianPulse;
    else throw std::runtime_error("Unknown acoustic initial_condition: " + initial);

    initialAmplitude_ = config.number("initial_amplitude", 1.0);
    initialPressureOffset_ = config.number("initial_pressure", 0.0);
    initialUniformRate_ = config.number("initial_pressure_rate", 0.0);
    modeIndices_ = config.vector("mode_indices", {2.0, 1.0});
    if (modeIndices_.x < 0.0 || modeIndices_.y < 0.0 ||
        std::abs(modeIndices_.x - std::round(modeIndices_.x)) > 1.0e-10 ||
        std::abs(modeIndices_.y - std::round(modeIndices_.y)) > 1.0e-10 ||
        (modeIndices_.x == 0.0 && modeIndices_.y == 0.0)) {
        throw std::runtime_error("mode_indices must be non-negative integers and cannot both be zero");
    }

    waveDirection_ = config.vector("wave_direction", {1.0, 0.0});
    if (normSquared(waveDirection_) <= 0.0) throw std::runtime_error("wave_direction cannot be zero");
    waveDirection_ = normalized(waveDirection_);
    const double waveNumber = config.number("wave_number", 2.0 * pi);
    if (waveNumber <= 0.0) throw std::runtime_error("wave_number must be positive");
    waveVector_ = waveDirection_ * waveNumber;
    wavePhase_ = config.number("wave_phase", 0.0);
    waveFrequency_ = soundSpeed_ * waveNumber + dot(meanVelocity_, waveVector_);

    gaussianCenter_ = config.vector("gaussian_center", cavityOrigin_ + 0.5 * cavityLengths_);
    gaussianWidth_ = config.number("gaussian_width", 0.1);
    if (gaussianWidth_ <= 0.0) throw std::runtime_error("gaussian_width must be positive");
    if (initialKind_ == InitialKind::GaussianPulse && soundSpeed_ + dot(meanVelocity_, waveDirection_) <= 0.0) {
        throw std::runtime_error("The Gaussian pulse propagation speed must be positive");
    }

    timeScheme_ = lowercase(config.get("time_scheme", "newmark"));
    if (timeScheme_ == "central" || timeScheme_ == "explicit" || timeScheme_ == "centraldifference") {
        timeScheme_ = "central_difference";
    }
    if (timeScheme_ != "newmark" && timeScheme_ != "central_difference") {
        throw std::runtime_error("Acoustic time_scheme must be newmark or central_difference");
    }
    newmarkBeta_ = config.number("newmark_beta", 0.25);
    newmarkGamma_ = config.number("newmark_gamma", 0.5);
    if ((timeScheme_ == "newmark" && newmarkBeta_ <= 0.0) || newmarkGamma_ <= 0.0) {
        throw std::runtime_error("Newmark beta and gamma must be positive");
    }

    sourceAmplitude_ = config.number("source_amplitude", 0.0);
    sourceFrequency_ = config.number("source_frequency", 1.0);
    sourcePhase_ = config.number("source_phase", 0.0);
    sourcePosition_ = config.vector("source_position", cavityOrigin_ + 0.5 * cavityLengths_);
    sourceWidth_ = config.number("source_width", 0.1);
    sourceScale_ = config.number("source_scale", 1.0);
    sourceRampTime_ = config.number("source_ramp_time", 0.0);
    const std::string sourceType = lowercase(config.get("source_type", sourceAmplitude_ == 0.0 ? "none" : "harmonic"));
    if (sourceType == "none") sourceKind_ = SourceKind::None;
    else if (sourceType == "harmonic" || sourceType == "monopole") sourceKind_ = SourceKind::HarmonicMonopole;
    else if (sourceType == "flow_dipole" || sourceType == "flowdipole") sourceKind_ = SourceKind::FlowDipole;
    else throw std::runtime_error("Unknown acoustic source_type: " + sourceType);
    if (sourceRampTime_ < 0.0) throw std::runtime_error("source_ramp_time cannot be negative");
    if (sourceKind_ == SourceKind::HarmonicMonopole && (sourceFrequency_ <= 0.0 || sourceWidth_ <= 0.0)) {
        throw std::runtime_error("A harmonic source requires positive source_frequency and source_width");
    }
    if (sourceKind_ == SourceKind::FlowDipole) {
        if (sourceWidth_ <= 0.0) throw std::runtime_error("A flow dipole requires positive source_width");
        if (config.has("source_file")) {
            std::filesystem::path sourceFile = config.require("source_file");
            if (sourceFile.is_relative()) sourceFile = caseDirectory_ / sourceFile;
            loadFlowSource(sourceFile);
        }
    }

    linearRelativeTolerance_ = config.number("linear_tolerance", 1.0e-10);
    linearAbsoluteTolerance_ = config.number("linear_absolute_tolerance", 1.0e-13);
    maximumLinearIterations_ = config.integer("maximum_linear_iterations", 1000);
    if (linearRelativeTolerance_ <= 0.0 || linearAbsoluteTolerance_ <= 0.0 || maximumLinearIterations_ <= 0) {
        throw std::runtime_error("Invalid acoustic linear-solver settings");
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
            throw std::runtime_error("probe_positions requires x y pairs");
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

std::vector<Vector2> AcousticSolver::shapeGradients(int cellIndex, const Vector2& point) const {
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
    if (count != 4) throw std::runtime_error("Acoustic elements must be linear triangles or quadrilaterals");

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
        determinant = xXi.x * xEta.y - xEta.x * xXi.y;
        if (std::abs(determinant) <= 1.0e-15) {
            throw std::runtime_error("Singular quadrilateral Jacobian in acoustic inverse mapping");
        }
        const double deltaXi = (xEta.y * residual.x - xEta.x * residual.y) / determinant;
        const double deltaEta = (-xXi.y * residual.x + xXi.x * residual.y) / determinant;
        xi -= deltaXi;
        eta -= deltaEta;
        if (std::abs(deltaXi) + std::abs(deltaEta) < 1.0e-13) break;
        if (iteration == 19) throw std::runtime_error("Quadrilateral inverse mapping did not converge");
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
    if (std::abs(determinant) <= 1.0e-15) throw std::runtime_error("Singular quadrilateral Jacobian");
    for (std::size_t i = 0; i < 4; ++i) {
        gradients[i] = {(xEta.y * dXi[i] - xXi.y * dEta[i]) / determinant,
                        (-xEta.x * dXi[i] + xXi.x * dEta[i]) / determinant};
    }
    return gradients;
}

AcousticSolver::QuadraturePoint AcousticSolver::quadraturePoint(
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
    if (count != 4) throw std::runtime_error("Acoustic elements must be linear triangles or quadrilaterals");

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
        throw std::runtime_error("Non-positive quadrilateral Jacobian in acoustic primary-element quadrature");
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

void AcousticSolver::assembleOperators() {
    const int nodeCount = static_cast<int>(mesh_.nodes.size());
    std::fill(mass_.begin(), mass_.end(), 0.0);
    std::fill(nodalArea_.begin(), nodalArea_.end(), 0.0);
    damping_ = SparseMatrix(nodeCount);
    stiffness_ = SparseMatrix(nodeCount);
    minimumEdge_ = std::numeric_limits<double>::max();

    for (std::size_t cellIndex = 0; cellIndex < mesh_.cells.size(); ++cellIndex) {
        const Cell& cell = mesh_.cells[cellIndex];
        const CellProperties& property = properties_[cellIndex];
        const std::size_t count = cell.nodes.size();
        const std::vector<Vector2> centreGradients = shapeGradients(static_cast<int>(cellIndex), cell.centre);
        Vector2 centreGradientSum;
        for (const Vector2& gradient : centreGradients) centreGradientSum += gradient;
        double gradientSum = norm(centreGradientSum);
        double subAreaSum = 0.0;
        for (std::size_t edge = 0; edge < count; ++edge) {
            minimumEdge_ = std::min(minimumEdge_, norm(mesh_.nodes[cell.nodes[(edge + 1) % count]] -
                                                       mesh_.nodes[cell.nodes[edge]]));
        }

        if (discretization_ == Discretization::FiniteElement) {
            double integratedArea = 0.0;
            const auto integrate = [&](const QuadraturePoint& point) {
                integratedArea += point.weight;
                Vector2 sum;
                for (const Vector2& gradient : point.gradients) sum += gradient;
                gradientSum = std::max(gradientSum, norm(sum));
                for (std::size_t a = 0; a < count; ++a) {
                    const int row = cell.nodes[a];
                    const double weightedShape = point.weight * point.shape[a];
                    nodalArea_[row] += weightedShape;
                    mass_[row] += weightedShape / (property.density * property.soundSpeed * property.soundSpeed);
                    const Vector2& gradientA = point.gradients[a];
                    const Vector2 tensorGradientA = gradientA - property.mach * dot(property.mach, gradientA);
                    for (std::size_t b = 0; b < count; ++b) {
                        const Vector2& gradientB = point.gradients[b];
                        damping_.add(row, cell.nodes[b], 2.0 * weightedShape /
                            (property.density * property.soundSpeed) * dot(property.mach, gradientB));
                        stiffness_.add(row, cell.nodes[b], point.weight *
                            dot(tensorGradientA, gradientB) / property.density);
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
                throw std::runtime_error("Acoustic elements must be linear triangles or quadrilaterals");
            }
            geometryChecks_[cellIndex] = {cell.volume, integratedArea, gradientSum};
            if (std::abs(integratedArea - cell.volume) > 1.0e-10 * cell.volume) {
                throw std::runtime_error("Acoustic primary-element quadrature does not reproduce element area");
            }
            if (gradientSum > 1.0e-9 / std::sqrt(cell.volume)) {
                throw std::runtime_error("Acoustic shape functions violate the zero-gradient partition check");
            }
            continue;
        }

        for (std::size_t a = 0; a < count; ++a) {
            const int row = cell.nodes[a];
            const Vector2& vertex = mesh_.nodes[row];
            const Vector2 previousMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + count - 1) % count]]);
            const Vector2 nextMiddle = 0.5 * (vertex + mesh_.nodes[cell.nodes[(a + 1) % count]]);
            const std::vector<Vector2> subPolygon{vertex, nextMiddle, cell.centre, previousMiddle};
            const double subArea = polygonArea(subPolygon);
            if (subArea <= 0.0) throw std::runtime_error("Non-positive acoustic median-dual sub-area");
            subAreaSum += subArea;
            nodalArea_[row] += subArea;
            mass_[row] += subArea / (property.density * property.soundSpeed * property.soundSpeed);
            if (normSquared(property.mach) > 0.0) {
                const std::vector<Vector2> subGradients = count == 3
                    ? centreGradients
                    : shapeGradients(static_cast<int>(cellIndex), polygonCentroid(subPolygon));
                for (std::size_t b = 0; b < count; ++b) {
                    damping_.add(row, cell.nodes[b], 2.0 * subArea / (property.density * property.soundSpeed) *
                        dot(property.mach, subGradients[b]));
                }
            }

            const std::array<std::pair<Vector2, Vector2>, 2> segments{{
                {nextMiddle, cell.centre}, {cell.centre, previousMiddle}
            }};
            for (const auto& [start, end] : segments) {
                const Vector2 areaVector{end.y - start.y, start.x - end.x};
                const Vector2 middle = 0.5 * (start + end);
                const std::vector<Vector2> gradients = shapeGradients(static_cast<int>(cellIndex), middle);
                Vector2 sum;
                for (const Vector2& gradient : gradients) sum += gradient;
                gradientSum = std::max(gradientSum, norm(sum));
                for (std::size_t b = 0; b < count; ++b) {
                    const Vector2 tensorGradient = gradients[b] - property.mach * dot(property.mach, gradients[b]);
                    stiffness_.add(row, cell.nodes[b], -dot(tensorGradient, areaVector) / property.density);
                }
            }
        }
        geometryChecks_[cellIndex] = {cell.volume, subAreaSum, gradientSum};
        if (std::abs(subAreaSum - cell.volume) > 1.0e-10 * cell.volume) {
            throw std::runtime_error("Acoustic dual areas do not reproduce element area");
        }
        if (gradientSum > 1.0e-9 / std::sqrt(cell.volume)) {
            throw std::runtime_error("Acoustic shape functions violate the zero-gradient partition check");
        }
    }
    dualClosureError_ = 0.0;
    if (discretization_ == Discretization::MedianDual) {
        std::vector<Vector2> dualFluxSum(nodeCount);
        for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
            const Face& face = mesh_.faces[faceIndex];
            const Vector2 halfArea = (0.5 * face.area) * face.normal;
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
                    dualFluxSum[row] += Vector2{end.y - start.y, start.x - end.x};
                }
            }
        }
        for (int node = 0; node < nodeCount; ++node) {
            dualClosureError_ = std::max(dualClosureError_, norm(dualFluxSum[node]));
        }
    }

    for (double value : mass_) {
        if (!(value > 0.0)) throw std::runtime_error("Acoustic lumped mass is not positive at every node");
    }

    std::fill(prescribedKind_.begin(), prescribedKind_.end(), -1);
    std::fill(prescribedValue_.begin(), prescribedValue_.end(), 0.0);
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const AcousticBoundaryCondition& condition = boundaryConditions_.face(static_cast<int>(faceIndex));
        const CellProperties& property = properties_[face.owner];
        const double normalMach = dot(property.mach, face.normal);
        if (AcousticBoundaryConditions::isDirichlet(condition.kind)) {
            const int kind = condition.kind == AcousticBoundaryKind::FixedValue ? 0 : 1;
            for (int node : {face.node0, face.node1}) {
                if (prescribedKind_[node] >= 0 && prescribedKind_[node] != kind) {
                    throw std::runtime_error("Conflicting prescribed acoustic pressures at a boundary node");
                }
                if (kind == 0 && prescribedKind_[node] == 0 &&
                    std::abs(prescribedValue_[node] - condition.value) > 1.0e-12) {
                    throw std::runtime_error("Conflicting fixed acoustic pressures at a boundary node");
                }
                prescribedKind_[node] = kind;
                prescribedValue_[node] = condition.value;
            }
            continue;
        }
        if (condition.kind == AcousticBoundaryKind::Rigid ||
            condition.kind == AcousticBoundaryKind::VibratingWall) continue;

        if (condition.kind == AcousticBoundaryKind::Impedance) {
            const double halfLength = 0.5 * face.area;
            for (int node : {face.node0, face.node1}) {
                damping_.add(node, node, halfLength / condition.impedance);
            }
            continue;
        }

        const double outgoingSpeed = property.soundSpeed * (1.0 + normalMach);
        if (outgoingSpeed <= 0.0 || 1.0 - normalMach * normalMach <= 0.0) {
            throw std::runtime_error("Invalid outgoing characteristic speed on an absorbing boundary");
        }
        const Vector2 tensorNormal = face.normal - property.mach * normalMach;
        const std::vector<Vector2> gradients = shapeGradients(face.owner, face.centre);
        for (int node : {face.node0, face.node1}) {
            const double halfLength = 0.5 * face.area;
            damping_.add(node, node, halfLength * (1.0 - normalMach * normalMach) /
                (property.density * outgoingSpeed));
            const auto& connectivity = mesh_.cells[face.owner].nodes;
            for (std::size_t b = 0; b < connectivity.size(); ++b) {
                const Vector2 tangentialGradient = gradients[b] - face.normal * dot(face.normal, gradients[b]);
                const double shapeWeight = halfLength;
                stiffness_.add(node, connectivity[b], -shapeWeight * dot(tensorNormal, tangentialGradient) /
                    property.density);
            }
        }
    }

    std::fill(sourceWeights_.begin(), sourceWeights_.end(), 0.0);
    std::fill(dipoleWeights_.begin(), dipoleWeights_.end(), Vector2{});
    if (sourceKind_ == SourceKind::HarmonicMonopole) {
        double total = 0.0;
        for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
            const double distance2 = normSquared(mesh_.nodes[node] - sourcePosition_);
            sourceWeights_[node] = nodalArea_[node] * std::exp(-distance2 / (2.0 * sourceWidth_ * sourceWidth_));
            total += sourceWeights_[node];
        }
        if (!(total > 0.0)) throw std::runtime_error("Acoustic source normalization failed");
        for (double& weight : sourceWeights_) weight /= total;
    } else if (sourceKind_ == SourceKind::FlowDipole) {
        double total = 0.0;
        std::vector<double> gaussian(mesh_.nodes.size(), 0.0);
        std::vector<double> nodalRho(mesh_.nodes.size(), 0.0);
        std::vector<double> nodalRhoWeight(mesh_.nodes.size(), 0.0);
        for (std::size_t cellIdx = 0; cellIdx < mesh_.cells.size(); ++cellIdx) {
            const Cell& cell = mesh_.cells[cellIdx];
            const double w = cell.volume / static_cast<double>(cell.nodes.size());
            for (int nd : cell.nodes) {
                nodalRho[nd] += w * properties_[cellIdx].density;
                nodalRhoWeight[nd] += w;
            }
        }
        for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
            gaussian[node] = std::exp(-normSquared(mesh_.nodes[node] - sourcePosition_) /
                (2.0 * sourceWidth_ * sourceWidth_));
            total += nodalArea_[node] * gaussian[node];
            nodalRho[node] = nodalRhoWeight[node] > 0.0 ? nodalRho[node] / nodalRhoWeight[node] : properties_[0].density;
        }
        if (!(total > 0.0)) throw std::runtime_error("Flow-dipole normalization failed");
        Vector2 sumWeights{};
        for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
            const Vector2 gradient = (mesh_.nodes[node] - sourcePosition_) *
                (-gaussian[node] / (total * sourceWidth_ * sourceWidth_));
            dipoleWeights_[node] = gradient * (nodalArea_[node] / nodalRho[node]);
            sumWeights += dipoleWeights_[node];
        }
        // Remove discrete residual monopole component on unstructured meshes: sum_a w_a = 0
        for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
            dipoleWeights_[node] -= sumWeights * (nodalArea_[node] * gaussian[node] / total);
        }
    }
    hasCachedEffective_ = false;
    // Build quadrature table for physical acoustic kinetic energy tracking (rho * |u'|^2 / 2)
    qpWeight_.clear();
    qpDensity_.clear();
    qpCell_.clear();
    qpGradients_.clear();
    const double gauss = 1.0 / std::sqrt(3.0);
    for (std::size_t cellIndex = 0; cellIndex < mesh_.cells.size(); ++cellIndex) {
        const std::size_t count = mesh_.cells[cellIndex].nodes.size();
        const double rhoCell = properties_[cellIndex].density;
        if (count == 3) {
            const QuadraturePoint qp = quadraturePoint(static_cast<int>(cellIndex), 1.0 / 3.0, 1.0 / 3.0, 1.0);
            qpWeight_.push_back(qp.weight);
            qpDensity_.push_back(rhoCell);
            qpCell_.push_back(static_cast<int>(cellIndex));
            qpGradients_.push_back(qp.gradients);
        } else {
            for (double xi : {-gauss, gauss}) {
                for (double eta : {-gauss, gauss}) {
                    const QuadraturePoint qp = quadraturePoint(static_cast<int>(cellIndex), xi, eta, 1.0);
                    qpWeight_.push_back(qp.weight);
                    qpDensity_.push_back(rhoCell);
                    qpCell_.push_back(static_cast<int>(cellIndex));
                    qpGradients_.push_back(qp.gradients);
                }
            }
        }
    }
    if (qpParticleVelocity_.size() != qpWeight_.size()) {
        qpParticleVelocity_.assign(qpWeight_.size(), Vector2{});
    }
}

double AcousticSolver::planeWavePressure(const Vector2& point, double time) const {
    return initialAmplitude_ * std::sin(dot(waveVector_, point) - waveFrequency_ * time + wavePhase_);
}

double AcousticSolver::planeWaveRate(const Vector2& point, double time) const {
    return -initialAmplitude_ * waveFrequency_ * std::cos(dot(waveVector_, point) - waveFrequency_ * time + wavePhase_);
}

double AcousticSolver::initialPressure(const Vector2& point) const {
    switch (initialKind_) {
        case InitialKind::Zero:
            return initialPressureOffset_;
        case InitialKind::CavityMode:
            return initialAmplitude_ *
                std::cos(modeIndices_.x * pi * (point.x - cavityOrigin_.x) / cavityLengths_.x) *
                std::cos(modeIndices_.y * pi * (point.y - cavityOrigin_.y) / cavityLengths_.y);
        case InitialKind::PlaneWave:
            return planeWavePressure(point, 0.0);
        case InitialKind::GaussianPulse: {
            const double distance = dot(point - gaussianCenter_, waveDirection_);
            return initialAmplitude_ * std::exp(-distance * distance / (2.0 * gaussianWidth_ * gaussianWidth_));
        }
    }
    return 0.0;
}

double AcousticSolver::initialPressureRate(const Vector2& point) const {
    switch (initialKind_) {
        case InitialKind::Zero:
        case InitialKind::CavityMode:
            return initialUniformRate_;
        case InitialKind::PlaneWave:
            return planeWaveRate(point, 0.0);
        case InitialKind::GaussianPulse: {
            const double distance = dot(point - gaussianCenter_, waveDirection_);
            const double pressure = initialPressure(point);
            // Use local cell properties at pulse center when media or background flow vary spatially
            double localC = soundSpeed_;
            Vector2 localU = meanVelocity_;
            double bestDist2 = std::numeric_limits<double>::max();
            for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
                const double d2 = normSquared(mesh_.cells[c].centre - gaussianCenter_);
                if (d2 < bestDist2) {
                    bestDist2 = d2;
                    localC = properties_[c].soundSpeed;
                    localU = properties_[c].mach * properties_[c].soundSpeed;
                }
            }
            const double propagationSpeed = localC + dot(localU, waveDirection_);
            return propagationSpeed * distance * pressure / (gaussianWidth_ * gaussianWidth_);
        }
    }
    return 0.0;
}

double AcousticSolver::prescribedPressure(int node, double time) const {
    return prescribedKind_[node] == 0 ? prescribedValue_[node] : planeWavePressure(mesh_.nodes[node], time);
}

double AcousticSolver::prescribedRate(int node, double time) const {
    return prescribedKind_[node] == 0 ? 0.0 : planeWaveRate(mesh_.nodes[node], time);
}

double AcousticSolver::prescribedAcceleration(int node, double time) const {
    if (prescribedKind_[node] == 0) return 0.0;
    return -waveFrequency_ * waveFrequency_ * planeWavePressure(mesh_.nodes[node], time);
}

void AcousticSolver::initialize() {
    if (initialized_) return;
    assembleOperators();
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        pressure_[node] = initialPressure(mesh_.nodes[node]);
        pressureRate_[node] = initialPressureRate(mesh_.nodes[node]);
        if (isPrescribed(static_cast<int>(node))) {
            pressure_[node] = prescribedPressure(static_cast<int>(node), 0.0);
            pressureRate_[node] = prescribedRate(static_cast<int>(node), 0.0);
        }
    }
    const std::vector<double> dampingRate = multiply(damping_, pressureRate_);
    const std::vector<double> stiffnessPressure = multiply(stiffness_, pressure_);
    const std::vector<double> forcing = source(0.0);
    for (std::size_t node = 0; node < mesh_.nodes.size(); ++node) {
        pressureAcceleration_[node] = isPrescribed(static_cast<int>(node))
            ? prescribedAcceleration(static_cast<int>(node), 0.0)
            : (forcing[node] - dampingRate[node] - stiffnessPressure[node]) / mass_[node];
    }
    previousPressure_ = pressure_;
    initializeParticleVelocity();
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
    std::cout << "Acoustic discretization: "
              << (discretization_ == Discretization::MedianDual ? "median_dual" : "finite_element") << '\n'
              << "Acoustic mesh: " << mesh_.nodes.size() << " nodes, " << triangles << " triangles, "
              << quadrilaterals << " quadrilaterals\n"
              << "Geometry checks: max area error " << areaError << ", max |sum(grad N)| " << gradientSum
              << ", max dual closure " << dualClosureError_
              << ", relative stiffness asymmetry " << stiffnessAsymmetry_ << '\n';
}

std::vector<double> AcousticSolver::multiply(const SparseMatrix& matrix,
                                             const std::vector<double>& values) const {
    std::vector<double> result(values.size(), 0.0);
    for (int row = 0; row < matrix.size(); ++row) {
        for (const auto& [column, coefficient] : matrix.row(row)) result[row] += coefficient * values[column];
    }
    return result;
}

void AcousticSolver::loadFlowSource(const std::filesystem::path& file) {
    std::ifstream input(file);
    if (!input) throw std::runtime_error("Cannot open flow-dipole source file: " + file.string());
    const auto split = [](const std::string& line) {
        std::vector<std::string> fields;
        std::istringstream stream(line);
        std::string field;
        while (std::getline(stream, field, ',')) fields.push_back(field);
        return fields;
    };
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Empty flow-dipole source file");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const std::vector<std::string> header = split(line);
    int timeColumn = -1, xColumn = -1, yColumn = -1;
    for (std::size_t column = 0; column < header.size(); ++column) {
        if (header[column] == "time") timeColumn = static_cast<int>(column);
        else if (header[column] == "force_x") xColumn = static_cast<int>(column);
        else if (header[column] == "force_y") yColumn = static_cast<int>(column);
    }
    if (timeColumn < 0 || xColumn < 0 || yColumn < 0) {
        throw std::runtime_error("Flow-dipole CSV requires time, force_x, and force_y columns");
    }
    const int requiredColumns = std::max(timeColumn, std::max(xColumn, yColumn));
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        const std::vector<std::string> fields = split(line);
        if (static_cast<int>(fields.size()) <= requiredColumns) {
            throw std::runtime_error("Incomplete row in flow-dipole source file");
        }
        FlowForceSample sample;
        try {
            sample.time = std::stod(fields[timeColumn]);
            sample.force = {std::stod(fields[xColumn]), std::stod(fields[yColumn])};
        } catch (const std::exception&) {
            throw std::runtime_error("Invalid number in flow-dipole source file");
        }
        if (!flowForceHistory_.empty() && sample.time <= flowForceHistory_.back().time) {
            throw std::runtime_error("Flow-dipole source times must be strictly increasing");
        }
        flowForceHistory_.push_back(sample);
    }
    if (flowForceHistory_.size() < 2) throw std::runtime_error("Flow dipole requires at least two force samples");
}

Vector2 AcousticSolver::flowForce(double time) const {
    if (flowForceHistory_.empty()) {
        throw std::runtime_error("Flow dipole requires source_file or setLiveFlowForce()");
    }
    const double tolerance = 1.0e-10;
    if (time < flowForceHistory_.front().time - tolerance || time > flowForceHistory_.back().time + tolerance) {
        throw std::runtime_error("Acoustic time is outside the flow-force history");
    }
    if (time <= flowForceHistory_.front().time) return flowForceHistory_.front().force;
    if (time >= flowForceHistory_.back().time) return flowForceHistory_.back().force;
    const auto upper = std::lower_bound(flowForceHistory_.begin(), flowForceHistory_.end(), time,
        [](const FlowForceSample& sample, double value) { return sample.time < value; });
    const auto lower = upper - 1;
    const double fraction = (time - lower->time) / (upper->time - lower->time);
    return lower->force * (1.0 - fraction) + upper->force * fraction;
}

std::vector<double> AcousticSolver::source(double time) const {
    std::vector<double> result(mesh_.nodes.size(), 0.0);
    if (sourceKind_ == SourceKind::HarmonicMonopole) {
        const double ramp = sourceRampTime_ > 0.0 && time < sourceRampTime_
            ? 0.5 * (1.0 - std::cos(pi * time / sourceRampTime_)) : 1.0;
        const double temporal = ramp * sourceAmplitude_ * std::sin(2.0 * pi * sourceFrequency_ * time + sourcePhase_);
        for (std::size_t node = 0; node < result.size(); ++node) result[node] = temporal * sourceWeights_[node];
    } else if (sourceKind_ == SourceKind::FlowDipole) {
        const Vector2 force = (hasLiveFlowForce_ ? liveFlowForce_ : flowForce(time)) * sourceScale_;
        const double ramp = sourceRampTime_ > 0.0 && time < sourceRampTime_
            ? 0.5 * (1.0 - std::cos(pi * time / sourceRampTime_)) : 1.0;
        for (std::size_t node = 0; node < result.size(); ++node) {
            result[node] = ramp * dot(dipoleWeights_[node], force);
        }
    }
    for (std::size_t node = 0; node < result.size(); ++node) {
        result[node] += externalNodalSource_[node];
    }
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const AcousticBoundaryCondition& condition = boundaryConditions_.face(static_cast<int>(faceIndex));
        double inwardAccel = 0.0;
        if (condition.kind == AcousticBoundaryKind::VibratingWall) {
            const double ramp = condition.accelerationRampTime > 0.0 && time < condition.accelerationRampTime
                ? 0.5 * (1.0 - std::cos(pi * time / condition.accelerationRampTime)) : 1.0;
            inwardAccel += ramp * condition.accelerationAmplitude *
                std::cos(2.0 * pi * condition.accelerationFrequency * time + condition.accelerationPhase);
        }
        if (hasCouplingNormalAccel_[faceIndex]) {
            inwardAccel += couplingNormalAccel_[faceIndex];
        }
        if (inwardAccel != 0.0) {
            const double flux = 0.5 * face.area * inwardAccel;
            result[face.node0] += flux;
            result[face.node1] += flux;
        }
    }
    return result;
}

void AcousticSolver::saveState() {
    savedPressure_ = pressure_;
    savedPressureRate_ = pressureRate_;
    savedPressureAcceleration_ = pressureAcceleration_;
    savedPreviousPressure_ = previousPressure_;
    savedQpParticleVelocity_ = qpParticleVelocity_;
    savedTime_ = currentTime_;
    savedHasPreviousPressure_ = hasPreviousPressure_;
}

void AcousticSolver::restoreState() {
    if (savedPressure_.empty()) return;
    pressure_ = savedPressure_;
    pressureRate_ = savedPressureRate_;
    pressureAcceleration_ = savedPressureAcceleration_;
    previousPressure_ = savedPreviousPressure_;
    if (savedQpParticleVelocity_.size() == qpParticleVelocity_.size()) {
        qpParticleVelocity_ = savedQpParticleVelocity_;
    }
    currentTime_ = savedTime_;
    hasPreviousPressure_ = savedHasPreviousPressure_;
}

void AcousticSolver::setCellProperties(const std::vector<double>& densities,
                                       const std::vector<double>& soundSpeeds,
                                       const std::vector<Vector2>& meanVelocities) {
    if (densities.size() != mesh_.cells.size() || soundSpeeds.size() != mesh_.cells.size() ||
        meanVelocities.size() != mesh_.cells.size()) {
        throw std::runtime_error("Acoustic setCellProperties size mismatch");
    }
    double maxSpeed = 0.0;
    double totalVolume = 0.0;
    Vector2 meanVelSum{};
    double meanCSum = 0.0;
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        if (!(densities[cell] > 0.0) || !(soundSpeeds[cell] > 0.0)) {
            throw std::runtime_error("Acoustic cell density and sound speed must be positive");
        }
        properties_[cell].density = densities[cell];
        properties_[cell].soundSpeed = soundSpeeds[cell];
        properties_[cell].mach = meanVelocities[cell] / soundSpeeds[cell];
        if (normSquared(properties_[cell].mach) >= 1.0) {
            throw std::runtime_error("Coupled acoustic background must be subsonic: |M| < 1");
        }
        const double vol = mesh_.cells[cell].volume;
        totalVolume += vol;
        meanVelSum += meanVelocities[cell] * vol;
        meanCSum += soundSpeeds[cell] * vol;
        maxSpeed = std::max(maxSpeed, soundSpeeds[cell]);
    }
    soundSpeed_ = maxSpeed;
    if (totalVolume > 0.0) {
        meanVelocity_ = meanVelSum / totalVolume;
        const double meanC = meanCSum / totalVolume;
        waveFrequency_ = meanC * norm(waveVector_) + dot(meanVelocity_, waveVector_);
    }
    hasCachedEffective_ = false;
    if (initialized_) assembleOperators();
}

void AcousticSolver::setLiveFlowForce(const Vector2& force) {
    liveFlowForce_ = force;
    hasLiveFlowForce_ = true;
}

void AcousticSolver::clearLiveFlowForce() {
    hasLiveFlowForce_ = false;
}

void AcousticSolver::setBoundaryNormalAcceleration(int patchIndex, const std::vector<double>& inwardNormalAccel) {
    if (patchIndex < 0 || patchIndex >= static_cast<int>(mesh_.patches.size())) {
        throw std::runtime_error("Invalid patch index in AcousticSolver::setBoundaryNormalAcceleration");
    }
    const auto& patchFaces = mesh_.patches[patchIndex].faces;
    if (inwardNormalAccel.size() != patchFaces.size()) {
        throw std::runtime_error("Face acceleration count mismatch on acoustic coupling patch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        couplingNormalAccel_[patchFaces[i]] = inwardNormalAccel[i];
        hasCouplingNormalAccel_[patchFaces[i]] = 1;
    }
}

void AcousticSolver::clearBoundaryNormalAcceleration() {
    std::fill(hasCouplingNormalAccel_.begin(), hasCouplingNormalAccel_.end(), 0);
}

void AcousticSolver::setExternalNodalSource(const std::vector<double>& nodalSource) {
    if (nodalSource.size() != mesh_.nodes.size()) {
        throw std::runtime_error("Acoustic external nodal source size mismatch");
    }
    externalNodalSource_ = nodalSource;
}

void AcousticSolver::writeStepOutputs(const std::filesystem::path& file, bool append, double courant) const {
    const std::filesystem::path summary = file.parent_path() / (file.stem().string() + "_summary.csv");
    const std::filesystem::path geometry = file.parent_path() / (file.stem().string() + "_geometry.csv");
    if (!append) writeGeometry(geometry);
    writeSummary(summary, append, lastLinearIterations_, lastLinearResidual_, courant);
    write(file);
}

void AcousticSolver::applyPrescribedPressure(SparseMatrix& matrix, std::vector<double>& rhs,
                                             const std::vector<double>& values) const {
    for (int node = 0; node < matrix.size(); ++node) {
        if (!isPrescribed(node)) continue;
        const double value = values[node];
        for (int row = 0; row < matrix.size(); ++row) {
            if (row == node || isPrescribed(row)) continue;
            const auto iterator = matrix.row(row).find(node);
            if (iterator != matrix.row(row).end()) rhs[row] -= iterator->second * value;
        }
        matrix.pinZero(node);
        rhs[node] = value;
    }
}

void AcousticSolver::advance(double dt) {
    if (!initialized_) initialize();
    if (!(dt > 0.0)) throw std::runtime_error("Acoustic time step must be positive");
    const int count = static_cast<int>(mesh_.nodes.size());
    const double targetTime = currentTime_ + dt;
    std::vector<double> nextPressure = pressure_;
    std::vector<double> rhs;
    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, a4 = 0.0, a5 = 0.0;

    const std::vector<double> oldPressureForVel = pressure_;
    const bool needRebuild = !hasCachedEffective_ ||
        std::abs(dt - cachedEffectiveDt_) > 1.0e-14 * std::max(1.0, dt);

    if (timeScheme_ == "newmark") {
        a0 = 1.0 / (newmarkBeta_ * dt * dt);
        a1 = newmarkGamma_ / (newmarkBeta_ * dt);
        a2 = 1.0 / (newmarkBeta_ * dt);
        a3 = 1.0 / (2.0 * newmarkBeta_) - 1.0;
        a4 = newmarkGamma_ / newmarkBeta_ - 1.0;
        a5 = 0.5 * dt * (newmarkGamma_ / newmarkBeta_ - 2.0);
        if (needRebuild) {
            cachedEffectiveRaw_ = stiffness_;
            for (int row = 0; row < count; ++row) {
                cachedEffectiveRaw_.add(row, row, a0 * mass_[row]);
                for (const auto& [column, value] : damping_.row(row)) cachedEffectiveRaw_.add(row, column, a1 * value);
            }
        }
        rhs = source(targetTime);
        std::vector<double> dampingHistory(count, 0.0);
        for (int node = 0; node < count; ++node) {
            rhs[node] += mass_[node] * (a0 * pressure_[node] + a2 * pressureRate_[node] +
                                        a3 * pressureAcceleration_[node]);
            dampingHistory[node] = a1 * pressure_[node] + a4 * pressureRate_[node] +
                                   a5 * pressureAcceleration_[node];
        }
        const std::vector<double> dampingContribution = multiply(damping_, dampingHistory);
        for (int node = 0; node < count; ++node) rhs[node] += dampingContribution[node];
    } else {
        if (hasPreviousPressure_ && lastCentralDiffDt_ > 0.0 &&
            std::abs(dt - lastCentralDiffDt_) > 1.0e-12 * std::max(1.0, dt)) {
            throw std::runtime_error("Acoustic central_difference requires a constant time step dt");
        }
        lastCentralDiffDt_ = dt;
        if (!hasPreviousPressure_) {
            for (int node = 0; node < count; ++node) {
                previousPressure_[node] = pressure_[node] - dt * pressureRate_[node] +
                    0.5 * dt * dt * pressureAcceleration_[node];
                if (isPrescribed(node)) previousPressure_[node] = prescribedPressure(node, currentTime_ - dt);
            }
        }
        if (needRebuild) {
            cachedEffectiveRaw_ = SparseMatrix(count);
            for (int row = 0; row < count; ++row) {
                cachedEffectiveRaw_.add(row, row, mass_[row] / (dt * dt));
                for (const auto& [column, value] : damping_.row(row)) cachedEffectiveRaw_.add(row, column, value / (2.0 * dt));
            }
        }
        rhs = source(currentTime_);
        const std::vector<double> stiffnessPressure = multiply(stiffness_, pressure_);
        const std::vector<double> dampingPrevious = multiply(damping_, previousPressure_);
        for (int node = 0; node < count; ++node) {
            rhs[node] += -stiffnessPressure[node] + mass_[node] * (2.0 * pressure_[node] - previousPressure_[node]) /
                (dt * dt) + dampingPrevious[node] / (2.0 * dt);
        }
    }

    for (int node = 0; node < count; ++node) {
        if (isPrescribed(node)) nextPressure[node] = prescribedPressure(node, targetTime);
    }
    if (needRebuild) {
        cachedEffectiveDiagonal_ = diagonalMatrix(cachedEffectiveRaw_);
        if (!cachedEffectiveDiagonal_) {
            SparseMatrix pinned = cachedEffectiveRaw_;
            std::vector<double> dummyRhs(count, 0.0);
            applyPrescribedPressure(pinned, dummyRhs, nextPressure);
            system_.setMatrix(pinned);
        }
        cachedEffectiveDt_ = dt;
        hasCachedEffective_ = true;
    }

    lastLinearIterations_ = 0;
    lastLinearResidual_ = 0.0;
    if (cachedEffectiveDiagonal_) {
        for (int node = 0; node < count; ++node) {
            if (isPrescribed(node)) continue;
            const double diagonal = cachedEffectiveRaw_.diagonal(node);
            if (std::abs(diagonal) <= 1.0e-30) throw std::runtime_error("Singular diagonal acoustic update");
            nextPressure[node] = rhs[node] / diagonal;
        }
    } else {
        for (int row = 0; row < count; ++row) {
            if (isPrescribed(row)) {
                rhs[row] = nextPressure[row];
                continue;
            }
            for (const auto& [col, val] : cachedEffectiveRaw_.row(row)) {
                if (isPrescribed(col) && nextPressure[col] != 0.0) rhs[row] -= val * nextPressure[col];
            }
        }
        const LinearSolveInfo info = system_.solve(rhs, nextPressure, config_.get("acoustic_ksp", "bcgs"),
            config_.get("acoustic_pc", "ilu"), linearRelativeTolerance_, linearAbsoluteTolerance_,
            maximumLinearIterations_);
        lastLinearIterations_ = info.iterations;
        lastLinearResidual_ = info.residual;
    }

    if (timeScheme_ == "newmark") {
        std::vector<double> nextRate(count, 0.0);
        std::vector<double> nextAcceleration(count, 0.0);
        for (int node = 0; node < count; ++node) {
            nextAcceleration[node] = a0 * (nextPressure[node] - pressure_[node]) - a2 * pressureRate_[node] -
                a3 * pressureAcceleration_[node];
            nextRate[node] = a1 * (nextPressure[node] - pressure_[node]) - a4 * pressureRate_[node] -
                a5 * pressureAcceleration_[node];
        }
        pressure_ = std::move(nextPressure);
        pressureRate_ = std::move(nextRate);
        pressureAcceleration_ = std::move(nextAcceleration);
    } else {
        std::vector<double> nextRate(count, 0.0);
        std::vector<double> nextAcceleration(count, 0.0);
        for (int node = 0; node < count; ++node) {
            // Second-order BDF2 rate at t_{n+1} (avoids O(dt) lag vs p^{n+1} and prescribed boundaries)
            nextRate[node] = (3.0 * nextPressure[node] - 4.0 * pressure_[node] + previousPressure_[node]) / (2.0 * dt);
            nextAcceleration[node] = (nextPressure[node] - 2.0 * pressure_[node] + previousPressure_[node]) / (dt * dt);
        }
        previousPressure_ = pressure_;
        pressure_ = std::move(nextPressure);
        pressureRate_ = std::move(nextRate);
        pressureAcceleration_ = std::move(nextAcceleration);
        hasPreviousPressure_ = true;
    }
    currentTime_ = targetTime;
    for (int node = 0; node < count; ++node) {
        if (isPrescribed(node)) {
            pressureRate_[node] = prescribedRate(node, currentTime_);
            pressureAcceleration_[node] = prescribedAcceleration(node, currentTime_);
        }
        if (!std::isfinite(pressure_[node]) || !std::isfinite(pressureRate_[node]) ||
            !std::isfinite(pressureAcceleration_[node])) {
            throw std::runtime_error("Non-finite acoustic solution at time " + std::to_string(currentTime_));
        }
    }
    updateParticleVelocity(oldPressureForVel, dt);
}

void AcousticSolver::initializeParticleVelocity() {
    qpParticleVelocity_.assign(qpWeight_.size(), Vector2{});
    if (initialKind_ == InitialKind::Zero || initialKind_ == InitialKind::CavityMode) return;
    for (std::size_t q = 0; q < qpWeight_.size(); ++q) {
        const int cellIdx = qpCell_[q];
        const Vector2 pt = mesh_.cells[cellIdx].centre;
        const double pVal = initialPressure(pt);
        const double rho = qpDensity_[q];
        const double c = properties_[cellIdx].soundSpeed;
        if (initialKind_ == InitialKind::PlaneWave) {
            const double kMag = norm(waveVector_);
            if (kMag > 0.0) qpParticleVelocity_[q] = (waveVector_ / kMag) * (pVal / (rho * c));
        } else if (initialKind_ == InitialKind::GaussianPulse) {
            qpParticleVelocity_[q] = waveDirection_ * (pVal / (rho * c));
        }
    }
}

void AcousticSolver::updateParticleVelocity(const std::vector<double>& oldPressure, double dt) {
    if (!(dt > 0.0) || qpParticleVelocity_.size() != qpWeight_.size()) return;
    for (std::size_t q = 0; q < qpWeight_.size(); ++q) {
        const Cell& cell = mesh_.cells[qpCell_[q]];
        const auto& grads = qpGradients_[q];
        Vector2 gradOld{}, gradNew{};
        for (std::size_t a = 0; a < cell.nodes.size(); ++a) {
            const int nd = cell.nodes[a];
            gradOld += grads[a] * oldPressure[nd];
            gradNew += grads[a] * pressure_[nd];
        }
        qpParticleVelocity_[q] -= (gradOld + gradNew) * (0.5 * dt / qpDensity_[q]);
    }
}

double AcousticSolver::physicalEnergy() const {
    double ePot = 0.0;
    for (std::size_t node = 0; node < pressure_.size(); ++node) {
        ePot += 0.5 * mass_[node] * pressure_[node] * pressure_[node];
    }
    double eKin = 0.0;
    for (std::size_t q = 0; q < qpWeight_.size(); ++q) {
        eKin += 0.5 * qpWeight_[q] * qpDensity_[q] * normSquared(qpParticleVelocity_[q]);
    }
    return ePot + eKin;
}

double AcousticSolver::energy() const {
    const std::vector<double> stiffnessPressure = multiply(stiffness_, pressure_);
    double result = 0.0;
    for (std::size_t node = 0; node < pressure_.size(); ++node) {
        result += 0.5 * (mass_[node] * pressureRate_[node] * pressureRate_[node] +
                         pressure_[node] * stiffnessPressure[node]);
    }
    return result;
}

double AcousticSolver::pressureScale() const {
    double result = 0.0;
    for (double value : pressure_) result = std::max(result, std::abs(value));
    return result;
}

std::filesystem::path AcousticSolver::outputFile() const {
    std::filesystem::path output = config_.get("output", "results/acoustic.plt");
    return output.is_absolute() ? output : caseDirectory_ / output;
}

void AcousticSolver::write(const std::filesystem::path& file) const {
    writeNodalTecplot(file, mesh_, {{"p", &pressure_}, {"p_t", &pressureRate_},
        {"p_tt", &pressureAcceleration_}, {"nodal_area", &nodalArea_}, {"dual_area", &nodalArea_}},
        name(), currentTime_);
}

void AcousticSolver::writeSummary(const std::filesystem::path& file, bool append, int linearIterations,
                                  double linearResidual, double courant) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write acoustic summary: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) {
        output << "time,min_pressure,max_pressure,energy,linear_iterations,linear_residual,courant,"
                  "discretization,nodal_area_sum,stiffness_relative_asymmetry\n";
    }
    const auto [minimum, maximum] = std::minmax_element(pressure_.begin(), pressure_.end());
    double nodalAreaSum = 0.0;
    for (double value : nodalArea_) nodalAreaSum += value;
    output << currentTime_ << ',' << *minimum << ',' << *maximum << ',' << energy() << ','
           << linearIterations << ',' << linearResidual << ',' << courant << ','
           << (discretization_ == Discretization::MedianDual ? "median_dual" : "finite_element") << ','
           << nodalAreaSum << ',' << stiffnessAsymmetry_ << '\n';
}

void AcousticSolver::writeProbe(const std::filesystem::path& file, bool append) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write acoustic probe: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) output << "time,p,p_t,p_tt\n";
    output << currentTime_ << ',' << pressure_[probeNode_] << ',' << pressureRate_[probeNode_] << ','
           << pressureAcceleration_[probeNode_] << '\n';
}

void AcousticSolver::writeProbeArray(const std::filesystem::path& file, bool append) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write acoustic probe array: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) output << "time,probe,x,y,p,p_t,p_tt\n";
    for (std::size_t probe = 0; probe < probeNodes_.size(); ++probe) {
        const int node = probeNodes_[probe];
        output << currentTime_ << ',' << probe << ',' << mesh_.nodes[node].x << ',' << mesh_.nodes[node].y << ','
               << pressure_[node] << ',' << pressureRate_[node] << ',' << pressureAcceleration_[node] << '\n';
    }
}

void AcousticSolver::writeGeometry(const std::filesystem::path& file) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file);
    if (!output) throw std::runtime_error("Cannot write acoustic geometry diagnostics: " + file.string());
    output << std::setprecision(12) << std::scientific
           << "cell,area,integrated_area_sum,subarea_sum,area_error,gradient_sum\n";
    for (std::size_t cell = 0; cell < geometryChecks_.size(); ++cell) {
        const GeometryCheck& check = geometryChecks_[cell];
        output << cell << ',' << check.area << ',' << check.integratedArea << ',' << check.integratedArea << ','
               << std::abs(check.area - check.integratedArea) << ',' << check.gradientSum << '\n';
    }
}

void AcousticSolver::run() {
    initialize();
    const double endTime = config_.number("end_time", sourceKind_ == SourceKind::FlowDipole
        ? flowForceHistory_.back().time : 1.0);
    if (endTime <= 0.0) throw std::runtime_error("Acoustic end_time must be positive");
    double dt = config_.number("dt", 0.0);
    double propagationSpeed = soundSpeed_ + norm(meanVelocity_);
    for (const CellProperties& property : properties_) {
        propagationSpeed = std::max(propagationSpeed, property.soundSpeed * (1.0 + norm(property.mach)));
    }
    if (dt <= 0.0) {
        const double cfl = config_.number("cfl", 0.4);
        if (cfl <= 0.0) throw std::runtime_error("Acoustic cfl must be positive");
        dt = cfl * minimumEdge_ / propagationSpeed;
    }
    const int maximumSteps = config_.integer("maximum_steps", 1000000);
    const int steps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
    if (steps <= 0 || steps > maximumSteps) throw std::runtime_error("Acoustic step count exceeds maximum_steps");
    dt = endTime / static_cast<double>(steps);
    const double courant = propagationSpeed * dt / minimumEdge_;
    const int outputInterval = config_.integer("output_interval", steps);
    const int logInterval = config_.integer("log_interval", 100);
    const std::filesystem::path output = outputFile();
    const std::filesystem::path summary = output.parent_path() / (output.stem().string() + "_summary.csv");
    const std::filesystem::path probe = output.parent_path() / (output.stem().string() + "_probe.csv");
    const std::filesystem::path probeArray = output.parent_path() / (output.stem().string() + "_probes.csv");
    const std::filesystem::path geometry = output.parent_path() / (output.stem().string() + "_geometry.csv");
    writeGeometry(geometry);
    writeSummary(summary, false, 0, 0.0, courant);
    if (probeNode_ >= 0) writeProbe(probe, false);
    if (!probeNodes_.empty()) writeProbeArray(probeArray, false);
    std::cout << "Acoustic time scheme: " << timeScheme_ << ", steps " << steps << ", dt " << dt
              << ", Courant " << courant << '\n';

    for (int step = 1; step <= steps; ++step) {
        advance(dt);
        writeSummary(summary, true, lastLinearIterations_, lastLinearResidual_, courant);
        if (probeNode_ >= 0) writeProbe(probe, true);
        if (!probeNodes_.empty()) writeProbeArray(probeArray, true);
        if ((outputInterval > 0 && step % outputInterval == 0) || step == steps) {
            const std::filesystem::path stepFile = output.parent_path() /
                (output.stem().string() + "_" + std::to_string(step) + output.extension().string());
            write(stepFile);
        }
        if (step == 1 || step == steps || (logInterval > 0 && step % logInterval == 0)) {
            std::cout << "step " << step << ", time " << currentTime_ << ", max|p| " << pressureScale()
                      << ", energy " << energy() << ", linear " << lastLinearIterations_ << '\n';
        }
    }
    std::cout << "Tecplot output: " << output.parent_path() << '\n';
}

} // namespace mp
