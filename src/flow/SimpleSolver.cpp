#include "flow/SimpleSolver.hpp"

#include "fvm/Operators.hpp"
#include "fvm/TecplotWriter.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace mp {
namespace {

FlowModel readFlowModel(const Config& config);

// Pressure-gradient scheme used by the momentum source and by Rhie-Chow.  Least squares is not a sum of face forces:
// it is inconsistent for the pressure on triangular meshes (the O(1) error does not vanish under refinement) and it
// does not conserve momentum across shocks, which then ring.  Meshes with triangles and compressible flow therefore
// default to Green-Gauss; other pure quadrilateral cases follow `gradient`.
std::string pressureGradientName(const Config& config, const Mesh& mesh) {
    if (config.has("pressure_gradient")) return config.get("pressure_gradient", "gauss");
    if (readFlowModel(config) == FlowModel::Compressible) return "gauss";
    for (const Cell& cell : mesh.cells) {
        if (cell.nodes.size() == 3) return "gauss";
    }
    return config.get("gradient", "least_squares");
}

FlowModel readFlowModel(const Config& config) {
    const std::string model = lowercase(config.get("flow_model", "incompressible"));
    if (model == "incompressible" || model == "constant_density") return FlowModel::Incompressible;
    if (model == "boussinesq" || model == "thermal" || model == "thermal_dilation") return FlowModel::Boussinesq;
    if (model == "compressible" || model == "real_density" || model == "ideal_gas") return FlowModel::Compressible;
    throw std::runtime_error("Unknown flow_model: " + model);
}

double initialFlowPressure(const Config& config) {
    if (config.has("initial_pressure")) return config.number("initial_pressure", 0.0);
    const FlowModel model = readFlowModel(config);
    return model == FlowModel::Compressible
        ? config.number("thermo_pressure", 101325.0) : 0.0;
}

} // namespace

SimpleSolver::SimpleSolver(Mesh& mesh, const Config& config, std::filesystem::path caseDirectory)
    : mesh_(mesh), config_(config), caseDirectory_(std::move(caseDirectory)),
      flowModel_(readFlowModel(config)), material_(makeMaterialModel(config)),
      density_(config.number("density", 1.0)), viscosity_(config.number("viscosity", 0.01)),
      gasConstant_(config.number("gas_constant", 287.0)),
      velocityRelaxation_(config.number("velocity_relaxation", 0.7)),
      pressureRelaxation_(config.number("pressure_relaxation", 0.3)),
      gradientLimiter_(readGradientLimiter(config)),
      outerTolerance_(config.number("tolerance", 1.0e-6)),
      continuityTolerance_(config.number("continuity_tolerance", 1.0e-8)),
      linearRelativeTolerance_(config.number("linear_tolerance", 1.0e-9)),
      linearAbsoluteTolerance_(config.number("linear_absolute_tolerance", 1.0e-12)),
      maximumLinearIterations_(config.integer("maximum_linear_iterations", 1000)),
      bodyForce_(config.vector("body_force", {})), gravity_(config.vector("gravity", {})),
      thermalExpansion_(config.number("thermal_expansion", 0.0)),
      referenceTemperature_(config.number("reference_temperature", config.number("initial_temperature", 300.0))),
      timeDerivative_(config.get("time_scheme", "steady")),
      boundaryConditions_(mesh, config),
      gradient_(makeGradientScheme(config.get("gradient", "least_squares"))),
      pressureGradient_(makeGradientScheme(pressureGradientName(config, mesh))),
      velocity_("U", mesh, config.vector("initial_velocity", {})),
      pressure_("p", mesh, initialFlowPressure(config)),
      pressureCorrection_("pCorrection", mesh, 0.0),
      previousVelocity_("previousU", mesh),
      oldVelocity_("oldU", mesh),
      oldOldVelocity_("oldOldU", mesh),
      oldPressure_("oldP", mesh, pressure_[0]), oldOldPressure_("oldOldP", mesh, pressure_[0]),
      massFlux_(mesh.faces.size(), 0.0), faceDensityField_(mesh.faces.size(), density_),
      densityField_(mesh.cells.size(), density_),
      previousDensityField_(mesh.cells.size(), density_), oldDensityField_(mesh.cells.size(), density_),
      oldOldDensityField_(mesh.cells.size(), density_), viscosityField_(mesh.cells.size(), viscosity_),
      conductivityField_(mesh.cells.size(), 0.0), heatCapacityField_(mesh.cells.size(), 0.0),
      gasConstantField_(mesh.cells.size(), gasConstant_),
      pressureDerivativeField_(mesh.cells.size(), 0.0), momentumDiagonal_(mesh.cells.size(), 1.0), correctionDiagonal_(mesh.cells.size(), 1.0),
      lastImbalance_(mesh.cells.size(), 0.0),
      momentumSystem_(static_cast<int>(mesh.cells.size())), pressureSystem_(static_cast<int>(mesh.cells.size())),
      interfaceVelocity_(mesh.faces.size()), hasInterfaceVelocity_(mesh.faces.size(), 0),
      oldNodes_(mesh.nodes), oldCellVolumes_(mesh.cells.size(), 0.0), oldOldCellVolumes_(mesh.cells.size(), 0.0),
      currentFaceSweptVolume_(mesh.faces.size(), 0.0), oldFaceSweptVolume_(mesh.faces.size(), 0.0),
      faceMeshVolumeFlux_(mesh.faces.size(), 0.0) {
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
        oldCellVolumes_[c] = mesh.cells[c].volume;
        oldOldCellVolumes_[c] = mesh.cells[c].volume;
    }
    if (density_ <= 0.0 || viscosity_ < 0.0) throw std::runtime_error("Density must be positive and viscosity non-negative");
    if (velocityRelaxation_ <= 0.0 || velocityRelaxation_ > 1.0 ||
        pressureRelaxation_ <= 0.0 || pressureRelaxation_ > 1.0) {
        throw std::runtime_error("SIMPLE relaxation factors must be in (0, 1]");
    }
    {
        const std::string coupling = lowercase(config.get("pressure_velocity_coupling", "simple"));
        if (coupling == "simplec") simplec_ = true;
        else if (coupling != "simple") throw std::runtime_error("Unknown pressure_velocity_coupling: " + coupling);
        relaxationCorrection_ = config.boolean("rhie_chow_relaxation_correction", timeDerivative_.isSteady());
        skewCorrection_ = config.boolean("skew_correction", true);
        wallForceReconstruction_ = config.boolean("wall_force_reconstruction", false);
    }
    if (flowModel_ == FlowModel::Incompressible && config.boolean("energy", false)) {
        energy_ = std::make_unique<EnergyModel>(mesh_, config_, false);
    }
    if (flowModel_ == FlowModel::Boussinesq) {
        if (material_->kind() != MaterialKind::Constant) {
            throw std::runtime_error("Boussinesq flow requires material_model = constant");
        }
        if (!(thermalExpansion_ > 0.0) || !(referenceTemperature_ > 0.0)) {
            throw std::runtime_error("Boussinesq flow requires positive thermal_expansion and reference_temperature");
        }
        energy_ = std::make_unique<EnergyModel>(mesh_, config_, false);
    }
    if (flowModel_ == FlowModel::Compressible) {
        if (material_->kind() != MaterialKind::IdealGas && material_->kind() != MaterialKind::IdealGasMixture) {
            throw std::runtime_error("Compressible flow requires material_model = ideal_gas or ideal_gas_mixture");
        }
        if (timeDerivative_.isSteady() && !boundaryConditions_.hasFixedPressure()) {
            throw std::runtime_error("Steady compressible flow requires at least one fixedValue absolute-pressure boundary");
        }
        energy_ = std::make_unique<EnergyModel>(mesh_, config_, true);
        std::cout << "Compressible " << material_->name() << " flow: pressure is absolute\n";
    }
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        if (!boundaryConditions_.totalPressure(face)) continue;
        if (flowModel_ != FlowModel::Compressible) {
            throw std::runtime_error("totalPressure boundary requires flow_model = compressible");
        }
        if (!energy_ || !energy_->isTotalTemperature(face)) {
            throw std::runtime_error("totalPressure boundary requires matching totalTemperature boundary on patch " +
                mesh_.patches[mesh_.faces[face].patch].name);
        }
    }
    turbulence_ = makeTurbulenceModel(mesh_, config_, boundaryConditions_, density_, viscosity_);
    if (turbulence_) std::cout << "Turbulence model: " << turbulence_->name() << '\n';
    multiSpecies_ = makeMultiSpeciesModel(mesh_, config_, material_);
    chemistry_ = makeChemistryModel(mesh_, config_, material_);
    multiphase_ = makeMultiphaseModel(mesh_, config_, caseDirectory_);
    if (material_->kind() == MaterialKind::IdealGasMixture && !multiSpecies_) {
        throw std::runtime_error("An ideal-gas mixture requires species_model = transport in the current flow solver");
    }
    if (chemistry_ && !multiSpecies_) {
        throw std::runtime_error("Chemistry model requires species_model = transport");
    }
    if (chemistry_ && chemistry_->requiresTurbulence() && !turbulence_) {
        throw std::runtime_error("Selected chemistry model '" + chemistry_->name() + "' requires an active turbulence_model");
    }
    if (material_->kind() == MaterialKind::VolumeFractionMixture && !multiphase_) {
        throw std::runtime_error("A volume-fraction material requires an active multiphase_model");
    }
    if (multiSpecies_) {
        std::cout << "Material model: " << material_->name() << "; "
                  << (flowModel_ == FlowModel::Compressible ? "compressible" : "passive")
                  << " species transport with " << multiSpecies_->count() << " species\n";
    }
    if (chemistry_) std::cout << "Chemistry model: " << chemistry_->name() << '\n';
    if (chemistry_ && chemistry_->usesOdeSplitting() && timeDerivative_.scheme() == TimeScheme::BDF2) {
        throw std::runtime_error("ODE operator-splitting chemistry is first-order and requires time_scheme = backward_euler (not bdf2)");
    }
    if (multiphase_) std::cout << "Multiphase model: " << multiphase_->name() << '\n';
    if (config.has("force_patch")) {
        forcePatch_ = mesh_.patchIndex(config.require("force_patch"));
        if (forcePatch_ < 0) throw std::runtime_error("Unknown force_patch: " + config.require("force_patch"));
        forceReferenceVelocity_ = config.number("force_reference_velocity", 1.0);
        forceReferenceLength_ = config.number("force_reference_length", 1.0);
        if (forceReferenceVelocity_ <= 0.0 || forceReferenceLength_ <= 0.0) {
            throw std::runtime_error("Force reference velocity and length must be positive");
        }
    }
}

void SimpleSolver::initialize() {
    if (initialized_) return;
    if (config_.has("restart")) readRestart(caseDirectory_ / config_.require("restart"));
    oldVelocity_.values() = velocity_.values();
    oldOldVelocity_.values() = velocity_.values();
    oldPressure_.values() = pressure_.values();
    oldOldPressure_.values() = pressure_.values();
    if (multiSpecies_) multiSpecies_->initialize();
    if (multiphase_) multiphase_->initialize(*material_);
    updateMaterialProperties();
    oldDensityField_ = densityField_;
    oldOldDensityField_ = densityField_;
    previousDensityField_ = densityField_;
    if (turbulence_) {
        turbulence_->setProperties(densityField_, oldDensityField_, oldOldDensityField_, viscosityField_);
    }
    updateBoundaries();
    if (energy_) energy_->initialize(velocity_, heatCapacityField_, material_.get(), multiSpecies_.get());
    if (multiSpecies_ && flowModel_ == FlowModel::Compressible) {
        multiSpecies_->updateProperties(&energy_->temperature(), &pressure_);
    }
    oldNodes_ = mesh_.nodes;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        oldCellVolumes_[c] = mesh_.cells[c].volume;
        oldOldCellVolumes_[c] = mesh_.cells[c].volume;
    }
    std::fill(currentFaceSweptVolume_.begin(), currentFaceSweptVolume_.end(), 0.0);
    std::fill(oldFaceSweptVolume_.begin(), oldFaceSweptVolume_.end(), 0.0);
    std::fill(faceMeshVolumeFlux_.begin(), faceMeshVolumeFlux_.end(), 0.0);
    computeMassFlux(false);
    initialized_ = true;
    std::cout << "Mesh: " << mesh_.cells.size() << " cells, " << mesh_.faces.size() << " faces, "
              << mesh_.nodes.size() << " nodes\n";
}

void SimpleSolver::readRestart(const std::filesystem::path& file) {
    std::ifstream input(file);
    if (!input) throw std::runtime_error("Cannot open restart file: " + file.string());
    std::vector<std::string> names;
    std::string line;
    std::size_t cellOffset = 0;
    bool foundZone = false;
    bool foundTemperature = false;
    while (std::getline(input, line)) {
        if (line.rfind("VARIABLES", 0) == 0) {
            names.clear();
            std::size_t start = line.find('"');
            while (start != std::string::npos) {
                const std::size_t end = line.find('"', start + 1);
                if (end == std::string::npos) throw std::runtime_error("Invalid variable list in restart file");
                names.push_back(line.substr(start + 1, end - start - 1));
                start = line.find('"', end + 1);
            }
            continue;
        }
        if (line.rfind("ZONE", 0) != 0) continue;
        if (names.size() < 3) throw std::runtime_error("Restart zone has no cell-centered fields");
        const std::size_t nPosition = line.find("N=");
        const std::size_t ePosition = line.find("E=");
        if (nPosition == std::string::npos || ePosition == std::string::npos) {
            throw std::runtime_error("Cannot read restart zone dimensions");
        }
        const int nodeCount = std::stoi(line.substr(nPosition + 2));
        const int cellCount = std::stoi(line.substr(ePosition + 2));
        if (nodeCount < 0 || cellCount < 0 || cellOffset + static_cast<std::size_t>(cellCount) > mesh_.cells.size()) {
            throw std::runtime_error("Restart cell count does not match the mesh");
        }
        // Match TecplotWriter's element-type zone ordering (triangles then quads) on hybrid meshes
        std::vector<std::size_t> zoneCells;
        const bool isTriZone = line.find("FETRIANGLE") != std::string::npos;
        const bool isQuadZone = line.find("FEQUADRILATERAL") != std::string::npos;
        if (isTriZone || isQuadZone) {
            const std::size_t expectedNodes = isTriZone ? 3 : 4;
            zoneCells.reserve(static_cast<std::size_t>(cellCount));
            for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
                if (mesh_.cells[c].nodes.size() == expectedNodes) zoneCells.push_back(c);
            }
        }
        if (zoneCells.size() != static_cast<std::size_t>(cellCount)) {
            zoneCells.resize(static_cast<std::size_t>(cellCount));
            for (int c = 0; c < cellCount; ++c) zoneCells[c] = cellOffset + static_cast<std::size_t>(c);
        }
        std::vector<double> values(nodeCount);
        for (int component = 0; component < 2; ++component) {
            for (int node = 0; node < nodeCount; ++node) input >> values[node];
        }
        for (std::size_t variable = 2; variable < names.size(); ++variable) {
            values.resize(cellCount);
            for (int cell = 0; cell < cellCount; ++cell) input >> values[cell];
            if (!input) throw std::runtime_error("Unexpected end of restart data");
            for (int cell = 0; cell < cellCount; ++cell) {
                const std::size_t target = zoneCells[static_cast<std::size_t>(cell)];
                if (names[variable] == "U_x") velocity_[target].x = values[cell];
                else if (names[variable] == "U_y") velocity_[target].y = values[cell];
                else if (names[variable] == "p") pressure_[target] = values[cell];
                else if (names[variable] == "T" && energy_) {
                    energy_->temperature()[target] = values[cell];
                    foundTemperature = true;
                } else if (names[variable] == "k" && turbulence_) {
                    turbulence_->k()[target] = values[cell];
                } else if (turbulence_ && names[variable] == turbulence_->scale().name()) {
                    turbulence_->scale()[target] = values[cell];
                } else if (multiSpecies_) {
                    for (std::size_t sp = 0; sp < multiSpecies_->count(); ++sp) {
                        if (names[variable] == multiSpecies_->massFraction(sp).name()) {
                            multiSpecies_->massFraction(sp)[target] = values[cell];
                            break;
                        }
                    }
                }
            }
        }
        cellOffset += static_cast<std::size_t>(cellCount);
        foundZone = true;
    }
    if (!foundZone || cellOffset != mesh_.cells.size()) {
        throw std::runtime_error("Restart cell count does not match the mesh");
    }
    if (energy_ && !foundTemperature) throw std::runtime_error("Restart file has no temperature field");
    std::cout << "Restart: " << file << '\n';
}

void SimpleSolver::updateBoundaries() {
    if (multiSpecies_) multiSpecies_->updateBoundaries();
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const Face& boundaryFace = mesh_.faces[face];
        const int owner = boundaryFace.owner;
        if (flowModel_ == FlowModel::Compressible && boundaryConditions_.totalPressure(face)) {
            const double p0 = boundaryConditions_.totalPressureValue(face);
            const double t0 = energy_->boundaryValue(face);
            const double cp = heatCapacityField_[owner];
            const double gasR = gasConstantField_[owner];
            const double gamma = cp / (cp - gasR);
            const double pStatic = std::clamp(pressure_[owner], 0.05 * p0, (1.0 - 1.0e-6) * p0);
            const double tStatic = t0 * std::pow(pStatic / p0, (gamma - 1.0) / gamma);
            const double speed = std::sqrt(std::max(0.0, 2.0 * cp * (t0 - tStatic)));
            const Vector2 direction = boundaryConditions_.hasInflowDirection(face)
                ? boundaryConditions_.inflowDirection(face) : -boundaryFace.normal;
            velocity_.boundary(face) = direction * speed;
            velocity_.boundaryDirichlet(face) = true;
            pressure_.boundary(face) = pStatic;
            pressure_.boundaryDirichlet(face) = false;
            continue;
        }
        if (hasInterfaceVelocity_[face]) {
            velocity_.boundary(face) = interfaceVelocity_[face];
            velocity_.boundaryDirichlet(face) = true;
        } else {
            velocity_.boundary(face) = boundaryConditions_.velocity(face, velocity_[owner]);
            velocity_.boundaryDirichlet(face) = boundaryConditions_.fixedVelocity(face);
        }
        if (!boundaryConditions_.fixedPressure(face) &&
            (multiphase_ || flowModel_ == FlowModel::Compressible) &&
            normSquared(gravity_) > 0.0) {
            // Hydrostatic momentum-consistent boundary pressure (fixedFluxPressure):
            // preserves exact dp/dn = rho * g . n at walls and corners in gravity flows
            pressure_.boundary(face) = pressure_[owner] +
                densityField_[owner] * dot(gravity_, boundaryFace.centre - mesh_.cells[owner].centre);
        } else {
            pressure_.boundary(face) = boundaryConditions_.pressure(face, pressure_[owner]);
        }
        pressure_.boundaryDirichlet(face) = boundaryConditions_.fixedPressure(face);
        if ((flowModel_ == FlowModel::Compressible) &&
            !(pressure_.boundary(face) > 0.0)) {
            throw std::runtime_error("Compressible boundary pressure must be absolute and positive");
        }
    }
    if (flowModel_ == FlowModel::Compressible && config_.boolean("wall_pressure_curvature", false)) {
        // Normal momentum balance at an inviscid slip wall: dp/dn = -rho n.(U.grad U) = rho |U_t|^2 kappa.  A
        // zero-gradient wall pressure ignores this centrifugal term and produces an O(h) pressure-force error (entropy
        // and symmetry error) on curved walls such as the bump.
        const std::vector<VectorGradient> velocityGradient = gradient_->vector(velocity_);
        for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
            if (!boundaryConditions_.slip(face) || boundaryConditions_.fixedPressure(face)) continue;
            const Face& boundaryFace = mesh_.faces[face];
            const int owner = boundaryFace.owner;
            const Vector2& u = velocity_[owner];
            const Vector2 normal = boundaryFace.normal;
            // n . (U . grad) U = n_i U_j d_j U_i
            const double normalAcceleration = normal.x * dot(velocityGradient[owner][0], u) +
                                              normal.y * dot(velocityGradient[owner][1], u);
            const double distance = dot(boundaryFace.centre - mesh_.cells[owner].centre, normal);
            pressure_.boundary(face) = std::max(1.0e-3 * pressure_[owner],
                pressure_[owner] - densityField_[owner] * normalAcceleration * distance);
        }
    }
    if (energy_) energy_->updateBoundaries(velocity_, heatCapacityField_, material_.get(), multiSpecies_.get());
    if (turbulence_) turbulence_->updateBoundaries();
}

void SimpleSolver::updateMaterialProperties() {
    MaterialState state;
    const bool coupledMixture = flowModel_ == FlowModel::Compressible &&
        material_->kind() == MaterialKind::IdealGasMixture && multiSpecies_;
    if (coupledMixture) state.massFractions.resize(multiSpecies_->count());
    if (material_->kind() == MaterialKind::VolumeFractionMixture && multiphase_) {
        multiphase_->updateProperties(*material_, densityField_, viscosityField_);
        std::fill(conductivityField_.begin(), conductivityField_.end(), 0.0);
        std::fill(heatCapacityField_.begin(), heatCapacityField_.end(), 0.0);
        std::fill(gasConstantField_.begin(), gasConstantField_.end(), gasConstant_);
        std::fill(pressureDerivativeField_.begin(), pressureDerivativeField_.end(), 0.0);
        return;
    }
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        if (material_->kind() == MaterialKind::IdealGasMixture && !coupledMixture) {
            densityField_[cell] = density_;
            viscosityField_[cell] = viscosity_;
            conductivityField_[cell] = 0.0;
            heatCapacityField_[cell] = 0.0;
            gasConstantField_[cell] = gasConstant_;
            pressureDerivativeField_[cell] = 0.0;
            continue;
        }
        state.temperature = energy_ ? energy_->temperature()[cell] : config_.number("temperature", 300.0);
        state.pressure = flowModel_ == FlowModel::Compressible
            ? pressure_[cell] : config_.number("thermo_pressure", 101325.0);
        if (coupledMixture) {
            for (std::size_t k = 0; k < multiSpecies_->count(); ++k) {
                state.massFractions[k] = multiSpecies_->massFraction(k)[cell];
            }
        }
        const MaterialProperties properties = material_->properties(state);
        if (!(properties.density > 0.0) || properties.viscosity < 0.0 ||
            properties.thermalConductivity < 0.0 || properties.specificHeatCapacity < 0.0) {
            throw std::runtime_error("Material returned invalid flow properties");
        }
        densityField_[cell] = flowModel_ == FlowModel::Compressible
            ? properties.density : density_;
        viscosityField_[cell] = properties.viscosity;
        conductivityField_[cell] = properties.thermalConductivity;
        heatCapacityField_[cell] = properties.specificHeatCapacity;
        gasConstantField_[cell] = properties.gasConstant > 0.0 ? properties.gasConstant : gasConstant_;
        pressureDerivativeField_[cell] = flowModel_ == FlowModel::Compressible
            ? densityField_[cell] / pressure_[cell] : 0.0;
    }
}

double SimpleSolver::boundaryDensity(std::size_t faceIndex) const {
    if (material_->kind() == MaterialKind::VolumeFractionMixture) {
        return densityField_[mesh_.faces[faceIndex].owner];
    }
    if (flowModel_ != FlowModel::Compressible) return density_;
    MaterialState state;
    state.pressure = pressure_.boundary(faceIndex);
    state.temperature = energy_->temperature().boundary(faceIndex);
    if (material_->kind() == MaterialKind::IdealGasMixture && multiSpecies_) {
        state.massFractions = multiSpecies_->boundaryMassFractions(faceIndex);
    }
    return material_->properties(state).density;
}

double SimpleSolver::totalInletCoefficient(std::size_t faceIndex) const {
    const Face& face = mesh_.faces[faceIndex];
    const int owner = face.owner;
    const double p0 = boundaryConditions_.totalPressureValue(faceIndex);
    const double t0 = energy_->boundaryValue(faceIndex);
    const double cp = heatCapacityField_[owner];
    const double gasR = gasConstantField_[owner];
    const double gamma = cp / (cp - gasR);
    const double pStatic = std::clamp(pressure_[owner], 0.05 * p0, (1.0 - 1.0e-6) * p0);
    const double tStatic = t0 * std::pow(pStatic / p0, (gamma - 1.0) / gamma);
    const double speed = std::sqrt(std::max(0.0, 2.0 * cp * (t0 - tStatic)));
    const double soundSpeed = std::sqrt(gamma * gasR * tStatic);
    const double mach = speed / soundSpeed;
    if (mach >= 1.0) return 0.0;
    const Vector2 direction = boundaryConditions_.hasInflowDirection(faceIndex)
        ? boundaryConditions_.inflowDirection(faceIndex) : -face.normal;
    const double effectiveArea = std::max(0.0, -face.area * dot(direction, face.normal));
    return effectiveArea * (1.0 - mach * mach) / std::max(speed, 0.05 * soundSpeed);
}

void SimpleSolver::computeMassFlux(bool rhieChow) {
    const bool balancedGravity = multiphase_ &&
        material_->kind() == MaterialKind::VolumeFractionMixture &&
        normSquared(gravity_) > 0.0;
    std::vector<ScalarGradient> pressureGradient;
    std::vector<double> facePgNormal;
    std::vector<Vector2> cellPgForce;
    if (rhieChow) {
        if (balancedGravity) {
            facePgNormal.assign(mesh_.faces.size(), 0.0);
            cellPgForce.assign(mesh_.cells.size(), Vector2{});
            for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
                const Face& face = mesh_.faces[f];
                const int o = face.owner, n = face.neighbour;
                const double rhoF = face.ownerWeight * densityField_[o] + (1.0 - face.ownerWeight) * densityField_[n];
                const Vector2 dVec = mesh_.cells[n].centre - mesh_.cells[o].centre;
                const double fn = (-(pressure_[n] - pressure_[o]) + rhoF * dot(gravity_, dVec)) / face.delta;
                facePgNormal[f] = fn;
                cellPgForce[o] += (face.centre - mesh_.cells[o].centre) * (fn * face.area);
                cellPgForce[n] -= (face.centre - mesh_.cells[n].centre) * (fn * face.area);
            }
            for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
                const Face& face = mesh_.faces[f];
                if (!boundaryConditions_.fixedPressure(f)) continue;
                const int o = face.owner;
                const Vector2 dVec = face.centre - mesh_.cells[o].centre;
                const double fn = (-(pressure_.boundary(f) - pressure_[o]) + densityField_[o] * dot(gravity_, dVec)) / face.delta;
                facePgNormal[f] = fn;
                cellPgForce[o] += dVec * (fn * face.area);
            }
            for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
                cellPgForce[c] /= mesh_.cells[c].volume;
            }
        } else {
            pressureGradient = pressureGradient_->scalar(pressure_);
        }
    }
    // Skewness-corrected face velocity: u_f = w u_P + (1-w) u_N + grad(u)_f . (x_f - x_f').
    // Without the correction the continuity equation is inconsistent on skewed (e.g. centroid-based triangular) meshes.
    const std::vector<VectorGradient> velocityGradient = gradient_->vector(velocity_);
    const auto skewedFaceVelocity = [&](const VectorField& field, std::size_t faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        Vector2 value = face.lineWeight * field[face.owner] + (1.0 - face.lineWeight) * field[face.neighbour];
        for (int component = 0; component < 2; ++component) {
            const Vector2 gradientComponent = face.lineWeight * velocityGradient[face.owner][component] +
                (1.0 - face.lineWeight) * velocityGradient[face.neighbour][component];
            value[component] += dot(gradientComponent, face.skew);
        }
        return value;
    };
    // Majumdar/Choi relaxation correction: adding (1-alpha_u)(F_old - interp(u_old).S) removes the dependence of the
    // converged flux on alpha_u (the Rhie-Chow smoothing scales with V/a_P^relaxed = alpha_u V/a_P otherwise).
    const bool majumdar = relaxationCorrection_ && rhieChow && !aleActive_ &&
        velocityRelaxation_ < 1.0 && previousVelocity_.size() == mesh_.cells.size();
    std::vector<ScalarGradient> densityGradient;
    ScalarField densityScalar("rho", mesh_);
    if (flowModel_ == FlowModel::Compressible && gradientLimiter_ != GradientLimiter::None) {
        densityScalar.values() = densityField_;
        for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
            densityScalar.boundary(faceIndex) = boundaryDensity(faceIndex);
            densityScalar.boundaryDirichlet(faceIndex) = boundaryConditions_.fixedPressure(faceIndex) ||
                boundaryConditions_.totalPressure(faceIndex);
        }
        densityGradient = applyGradientLimiter(densityScalar, gradient_->scalar(densityScalar), gradientLimiter_);
    }
    for (std::size_t faceIndex = 0; faceIndex < mesh_.internalFaceCount(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const Vector2 interpolatedVelocity = skewedFaceVelocity(velocity_, faceIndex);
        double normalVelocity = dot(interpolatedVelocity, face.normal);
        if (majumdar) {
            const double oldVolumetricFlux = massFlux_[faceIndex] / std::max(faceDensityField_[faceIndex], 1.0e-30);
            const double oldInterpolated = dot(skewedFaceVelocity(previousVelocity_, faceIndex), face.normal) * face.area;
            normalVelocity += (1.0 - velocityRelaxation_) * (oldVolumetricFlux - oldInterpolated) / face.area;
        }
        if (rhieChow) {
            const double ownerD = mesh_.cells[face.owner].volume / momentumDiagonal_[face.owner];
            const double neighbourD = mesh_.cells[face.neighbour].volume / momentumDiagonal_[face.neighbour];
            const double faceD = face.ownerWeight * ownerD + (1.0 - face.ownerWeight) * neighbourD;
            const Vector2 centreDistance = mesh_.cells[face.neighbour].centre - mesh_.cells[face.owner].centre;
            const double bodyForceJump = multiphase_ ? multiphase_->faceBodyForceJump(faceIndex) : 0.0;
            if (balancedGravity) {
                const Vector2 interpPg = face.ownerWeight * cellPgForce[face.owner] +
                    (1.0 - face.ownerWeight) * cellPgForce[face.neighbour];
                const double netFaceJump = facePgNormal[faceIndex] - dot(interpPg, centreDistance) / face.delta;
                normalVelocity += faceD * (netFaceJump * (face.delta * face.delta / normSquared(centreDistance)) + bodyForceJump);
            } else {
                const Vector2 interpolatedGradient = face.ownerWeight * pressureGradient[face.owner] +
                    (1.0 - face.ownerWeight) * pressureGradient[face.neighbour];
                // Rhie-Chow: compact face-normal gradient minus the interpolated cell gradient, both evaluated
                // consistently with the over-relaxed split S = (A/delta) d + k used by the pressure equation:
                // [(pN - pP) - grad(p)_f . d] / delta  vanishes identically for a linear pressure field even
                // on non-orthogonal meshes (the old (pN-pP)/delta - grad(p).n did not).
                const double compactJump = ((pressure_[face.neighbour] - pressure_[face.owner]) -
                                            dot(interpolatedGradient, centreDistance)) / face.delta;
                normalVelocity -= faceD * (compactJump - bodyForceJump);
            }
        }
        if (flowModel_ == FlowModel::Compressible) {
            const int upwindCell = normalVelocity >= 0.0 ? face.owner : face.neighbour;
            double rhoFace = densityField_[upwindCell];
            if (gradientLimiter_ != GradientLimiter::None) {
                rhoFace = std::max(1.0e-12, secondOrderUpwindFaceValue(mesh_, densityScalar, densityGradient, faceIndex,
                                                                       normalVelocity, gradientLimiter_));
            }
            faceDensityField_[faceIndex] = rhoFace;
        } else if (multiphase_) {
            faceDensityField_[faceIndex] = face.ownerWeight * densityField_[face.owner] +
                (1.0 - face.ownerWeight) * densityField_[face.neighbour];
        } else {
            faceDensityField_[faceIndex] = density_;
        }
        const double volFlux = face.area * normalVelocity - (aleActive_ ? faceMeshVolumeFlux_[faceIndex] : 0.0);
        massFlux_[faceIndex] = faceDensityField_[faceIndex] * volFlux;
    }
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const Vector2 value = velocity_.boundary(faceIndex);
        double normalVelocity = dot(value, face.normal);
        if (majumdar && boundaryConditions_.fixedPressure(faceIndex) && !boundaryConditions_.fixedVelocity(faceIndex)) {
            const double oldVolumetricFlux = massFlux_[faceIndex] / std::max(faceDensityField_[faceIndex], 1.0e-30);
            const Vector2 oldBoundaryVelocity = boundaryConditions_.velocity(faceIndex, previousVelocity_[face.owner]);
            normalVelocity += (1.0 - velocityRelaxation_) *
                (oldVolumetricFlux / face.area - dot(oldBoundaryVelocity, face.normal));
        }
        if (rhieChow && boundaryConditions_.fixedPressure(faceIndex) && !boundaryConditions_.fixedVelocity(faceIndex)) {
            const double ownerD = mesh_.cells[face.owner].volume / momentumDiagonal_[face.owner];
            const Vector2 centreDistance = face.centre - mesh_.cells[face.owner].centre;
            if (balancedGravity) {
                const double netJump = facePgNormal[faceIndex] - dot(cellPgForce[face.owner], centreDistance) / face.delta;
                normalVelocity += ownerD * netJump * (face.delta * face.delta / normSquared(centreDistance));
            } else {
                const double pressureJump = (pressure_.boundary(faceIndex) - pressure_[face.owner]) -
                    dot(pressureGradient[face.owner], centreDistance);
                normalVelocity -= ownerD * pressureJump / face.delta;
            }
        }
        faceDensityField_[faceIndex] = boundaryDensity(faceIndex);
        if (aleActive_ && hasInterfaceVelocity_[faceIndex]) {
            // Impermeable moving wall: relative normal mass flux (U - U_g) . A_f = 0;
            // wall-swept volume is accounted for exactly via the ALE cell volume derivative (GCL).
            massFlux_[faceIndex] = 0.0;
        } else {
            const double volFlux = face.area * normalVelocity - (aleActive_ ? faceMeshVolumeFlux_[faceIndex] : 0.0);
            massFlux_[faceIndex] = faceDensityField_[faceIndex] * volFlux;
        }
    }
}

std::array<LinearSolveInfo, 2> SimpleSolver::solveMomentum(double dt) {
    const auto velocityGradient = gradient_->vector(velocity_);
    std::vector<VectorGradient> limitedVelocityGradient;
    const std::vector<VectorGradient>* convectionGradient = &velocityGradient;
    if (gradientLimiter_ != GradientLimiter::None) {
        limitedVelocityGradient = applyGradientLimiter(velocity_, velocityGradient, gradientLimiter_);
        convectionGradient = &limitedVelocityGradient;
    }
    const auto pressureGradient = pressureGradient_->scalar(pressure_);
    std::array<std::vector<Hessian2>, 2> velocityHessian;
    if (skewCorrection_) {
        for (int component = 0; component < 2; ++component) {
            ScalarField componentField("U_component", mesh_);
            for (std::size_t c = 0; c < mesh_.cells.size(); ++c) componentField[c] = velocity_[c][component];
            for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
                componentField.boundary(f) = velocity_.boundary(f)[component];
                componentField.boundaryDirichlet(f) = velocity_.boundaryDirichlet(f);
            }
            velocityHessian[component] = estimateHessian(componentField);
        }
    }
    std::vector<ScalarGradient> rhoKGradient;
    if (turbulence_) {
        ScalarField rhoK("rhoK", mesh_);
        const ScalarField& kField = turbulence_->k();
        for (std::size_t c = 0; c < mesh_.cells.size(); ++c) rhoK[c] = densityField_[c] * kField[c];
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            rhoK.boundary(f) = boundaryDensity(f) * kField.boundary(f);
            rhoK.boundaryDirichlet(f) = kField.boundaryDirichlet(f);
        }
        rhoKGradient = pressureGradient_->scalar(rhoK);
    }
    const TimeCoefficients time = timeDerivative_.coefficients(dt, hasOldOldVelocity_);
    const int cellCount = static_cast<int>(mesh_.cells.size());
    SparseMatrix matrix(cellCount);
    std::vector<double> rhsX(cellCount, 0.0), rhsY(cellCount, 0.0);
    std::vector<Vector2> rhs(cellCount);

    auto turbulentStressFlux = [&](std::size_t faceIndex, const VectorGradient& faceGradient,
                                   double eddyViscosity) {
        Vector2 result;
        if (eddyViscosity <= 0.0) return result;
        const Vector2 area = faceVector(mesh_, faceIndex);
        const double divergence = faceGradient[0].x + faceGradient[1].y;
        for (int component = 0; component < 2; ++component) {
            const Vector2 transposeRow{faceGradient[0][component], faceGradient[1][component]};
            result[component] = eddyViscosity * (dot(transposeRow, area) -
                (2.0 / 3.0) * divergence * area[component]);
        }
        return result;
    };

    const bool balancedGravity = multiphase_ &&
        material_->kind() == MaterialKind::VolumeFractionMixture &&
        normSquared(gravity_) > 0.0;
    std::vector<Vector2> cellPgForce;
    if (balancedGravity) {
        cellPgForce.assign(cellCount, Vector2{});
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            const int o = face.owner, n = face.neighbour;
            const double rhoF = face.ownerWeight * densityField_[o] + (1.0 - face.ownerWeight) * densityField_[n];
            const Vector2 dVec = mesh_.cells[n].centre - mesh_.cells[o].centre;
            const double fn = (-(pressure_[n] - pressure_[o]) + rhoF * dot(gravity_, dVec)) / face.delta;
            cellPgForce[o] += (face.centre - mesh_.cells[o].centre) * (fn * face.area);
            cellPgForce[n] -= (face.centre - mesh_.cells[n].centre) * (fn * face.area);
        }
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            const Face& face = mesh_.faces[f];
            if (!boundaryConditions_.fixedPressure(f)) continue;
            const int o = face.owner;
            const Vector2 dVec = face.centre - mesh_.cells[o].centre;
            const double fn = (-(pressure_.boundary(f) - pressure_[o]) + densityField_[o] * dot(gravity_, dVec)) / face.delta;
            cellPgForce[o] += dVec * (fn * face.area);
        }
        for (int c = 0; c < cellCount; ++c) cellPgForce[c] /= mesh_.cells[c].volume;
    }

    for (int cell = 0; cell < cellCount; ++cell) {
        const double volume = mesh_.cells[cell].volume;
        const double oldVol = aleActive_ ? oldCellVolumes_[cell] : volume;
        const double oldOldVol = aleActive_ ? oldOldCellVolumes_[cell] : volume;
        if (balancedGravity) {
            rhs[cell] = (bodyForce_ * densityField_[cell] + cellPgForce[cell]) * volume;
        } else {
            Vector2 acceleration = bodyForce_;
            if (flowModel_ == FlowModel::Compressible || multiphase_) acceleration += gravity_;
            rhs[cell] = acceleration * (densityField_[cell] * volume) - pressureGradient[cell] * volume;
        }
        if (flowModel_ == FlowModel::Boussinesq) {
            rhs[cell] -= gravity_ * (density_ * thermalExpansion_ * volume *
                (energy_->temperature()[cell] - referenceTemperature_));
        }
        matrix.add(cell, cell, densityField_[cell] * volume * time.current);
        rhs[cell] += oldVelocity_[cell] * (oldDensityField_[cell] * oldVol * time.previous) +
                     oldOldVelocity_[cell] * (oldOldDensityField_[cell] * oldOldVol * time.previousPrevious);
        if (turbulence_) {
            rhs[cell] -= rhoKGradient[cell] * ((2.0 / 3.0) * volume);
        }
        if (multiphase_) {
            rhs[cell] += multiphase_->momentumSource(cell) * volume;
        }
    }

    for (std::size_t faceIndex = 0; faceIndex < mesh_.internalFaceCount(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const int owner = face.owner;
        const int neighbour = face.neighbour;
        const double eddyViscosity = turbulence_
            ? interpolate(mesh_, turbulence_->turbulentViscosity(), faceIndex) : 0.0;
        const double molecularViscosity = face.ownerWeight * viscosityField_[owner] +
            (1.0 - face.ownerWeight) * viscosityField_[neighbour];
        const double effectiveViscosity = molecularViscosity + eddyViscosity;
        const double diffusion = diffusionConductance(mesh_, faceIndex, effectiveViscosity);
        matrix.add(owner, owner, diffusion);
        matrix.add(owner, neighbour, -diffusion);
        matrix.add(neighbour, neighbour, diffusion);
        matrix.add(neighbour, owner, -diffusion);

        const Vector2 correctionVector = nonOrthogonalVector(mesh_, faceIndex);
        VectorGradient faceGradient;
        for (int component = 0; component < 2; ++component) {
            faceGradient[component] = face.ownerWeight * velocityGradient[owner][component] +
                (1.0 - face.ownerWeight) * velocityGradient[neighbour][component];
            const double correction = effectiveViscosity * dot(correctionVector, faceGradient[component]);
            rhs[owner][component] += correction;
            rhs[neighbour][component] -= correction;
        }
        const double secondaryViscosity = eddyViscosity +
            (flowModel_ == FlowModel::Compressible ? molecularViscosity : 0.0);
        const Vector2 secondaryFlux = turbulentStressFlux(faceIndex, faceGradient, secondaryViscosity);
        rhs[owner] += secondaryFlux;
        rhs[neighbour] -= secondaryFlux;
        if (skewCorrection_) {
            for (int component = 0; component < 2; ++component) {
                double skewTerm = skewDiffusionCorrection(mesh_, faceIndex, velocityHessian[component]);
                const double bound = std::abs(velocity_[neighbour][component] - velocity_[owner][component]) *
                    diffusionConductance(mesh_, faceIndex, 1.0);
                skewTerm = saturateCorrection(skewTerm, bound);
                const double skewFlux = effectiveViscosity * skewTerm;
                rhs[owner][component] += skewFlux;
                rhs[neighbour][component] -= skewFlux;
            }
        }

        const double flux = massFlux_[faceIndex];
        const ConvectionCoefficients convection = upwindConvection(flux);
        matrix.add(owner, owner, convection.ownerDiagonal);
        matrix.add(owner, neighbour, convection.ownerToNeighbour);
        matrix.add(neighbour, neighbour, convection.neighbourDiagonal);
        matrix.add(neighbour, owner, convection.neighbourToOwner);
        const Vector2 upwind = flux >= 0.0 ? velocity_[owner] : velocity_[neighbour];
        const Vector2 reconstructed = secondOrderUpwindFaceValue(mesh_, velocity_, *convectionGradient, faceIndex, flux, gradientLimiter_);
        const Vector2 deferred = flux * (reconstructed - upwind);
        rhs[owner] -= deferred;
        rhs[neighbour] += deferred;
    }

    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const int owner = face.owner;
        const Vector2 boundaryVelocity = velocity_.boundary(faceIndex);
        if (velocity_.boundaryDirichlet(faceIndex)) {
            if (turbulence_ && turbulence_->usesStandardWallFunction() &&
                boundaryConditions_.noSlip(faceIndex) && !hasInterfaceVelocity_[faceIndex]) {
                const double muWall = turbulence_->wallEffectiveViscosity(faceIndex, velocity_[owner]);
                const double coeff = muWall * face.area / face.delta;
                matrix.add(owner, owner, coeff);
                const Vector2 relVel = velocity_[owner] - boundaryVelocity;
                const Vector2 normalProj = face.normal * dot(relVel, face.normal);
                rhs[owner] += (boundaryVelocity + normalProj) * coeff;
            } else {
                const double eddyViscosity = turbulence_ ? turbulence_->faceEddyViscosity(faceIndex) : 0.0;
                const double effectiveViscosity = viscosityField_[owner] + eddyViscosity;
                const double diffusion = diffusionConductance(mesh_, faceIndex, effectiveViscosity);
                matrix.add(owner, owner, diffusion);
                const Vector2 correctionVector = nonOrthogonalVector(mesh_, faceIndex);
                for (int component = 0; component < 2; ++component) {
                    rhs[owner][component] += diffusion * boundaryVelocity[component] +
                        effectiveViscosity * dot(correctionVector, velocityGradient[owner][component]);
                }
                rhs[owner] += turbulentStressFlux(faceIndex, velocityGradient[owner], eddyViscosity +
                    (flowModel_ == FlowModel::Compressible ? viscosityField_[owner] : 0.0));
            }
        }

        const double flux = massFlux_[faceIndex];
        const Vector2 upwind = flux >= 0.0 ? velocity_[owner] : velocity_.boundary(faceIndex);
        const Vector2 reconstructed = secondOrderUpwindFaceValue(mesh_, velocity_, *convectionGradient, faceIndex, flux, gradientLimiter_);
        if (flux >= 0.0) matrix.add(owner, owner, flux);
        else rhs[owner] -= flux * upwind;
        rhs[owner] -= flux * (reconstructed - upwind);
    }

    for (int cell = 0; cell < cellCount; ++cell) {
        const Cell& controlVolume = mesh_.cells[cell];
        const double vol = controlVolume.volume;
        const double oldVol = aleActive_ ? oldCellVolumes_[cell] : vol;
        const double oldOldVol = aleActive_ ? oldOldCellVolumes_[cell] : vol;
        double imbalance = time.current * densityField_[cell] * vol -
            time.previous * oldDensityField_[cell] * oldVol -
            time.previousPrevious * oldOldDensityField_[cell] * oldOldVol;
        for (std::size_t i = 0; i < controlVolume.faces.size(); ++i) {
            imbalance += controlVolume.faceSigns[i] * massFlux_[controlVolume.faces[i]];
        }
        if (imbalance < 0.0) {
            matrix.add(cell, cell, -imbalance);
        } else if (imbalance > 0.0) {
            rhs[cell] += previousVelocity_[cell] * imbalance;
        }
    }

    for (int cell = 0; cell < cellCount; ++cell) {
        const double diagonal = matrix.diagonal(cell);
        if (!(diagonal > 0.0)) throw std::runtime_error("Non-positive momentum diagonal; check mesh and boundary conditions");
        const double relaxation = diagonal * (1.0 / velocityRelaxation_ - 1.0);
        matrix.add(cell, cell, relaxation);
        rhs[cell] += relaxation * previousVelocity_[cell];
        momentumDiagonal_[cell] = matrix.diagonal(cell);
        double neighbourSum = 0.0;
        for (const auto& entry : matrix.row(cell)) {
            if (entry.first != cell) neighbourSum -= entry.second;
        }
        // SIMPLEC: u' = V/(a_P - sum a_nb) * grad p' ; SIMPLE: u' = V/a_P * grad p'
        correctionDiagonal_[cell] = simplec_
            ? std::max(momentumDiagonal_[cell] - neighbourSum, 0.05 * momentumDiagonal_[cell])
            : momentumDiagonal_[cell];
        rhsX[cell] = rhs[cell].x;
        rhsY[cell] = rhs[cell].y;
    }

    std::vector<double> solutionX(cellCount), solutionY(cellCount);
    for (int cell = 0; cell < cellCount; ++cell) {
        solutionX[cell] = velocity_[cell].x;
        solutionY[cell] = velocity_[cell].y;
    }
    momentumSystem_.setMatrix(matrix);
    const std::string solver = config_.get("momentum_ksp", "bcgs");
    const std::string preconditioner = config_.get("momentum_pc", "ilu");
    const LinearSolveInfo infoX = momentumSystem_.solve(rhsX, solutionX, solver, preconditioner,
        linearRelativeTolerance_, linearAbsoluteTolerance_, maximumLinearIterations_);
    const LinearSolveInfo infoY = momentumSystem_.solve(rhsY, solutionY, solver, preconditioner,
        linearRelativeTolerance_, linearAbsoluteTolerance_, maximumLinearIterations_);
    for (int cell = 0; cell < cellCount; ++cell) velocity_[cell] = {solutionX[cell], solutionY[cell]};
    updateBoundaries();
    computeMassFlux(true);
    return {infoX, infoY};
}

LinearSolveInfo SimpleSolver::correctPressure(double dt) {
    const int cellCount = static_cast<int>(mesh_.cells.size());
    const bool compressible = flowModel_ == FlowModel::Compressible;
    const TimeCoefficients time = timeDerivative_.coefficients(dt, hasOldOldVelocity_);
    SparseMatrix matrix(cellCount);
    std::vector<double> rhs(cellCount, 0.0);
    const bool variableDensityMultiphase = multiphase_ && material_->kind() == MaterialKind::VolumeFractionMixture;
    if (compressible || aleActive_) {
        for (int cell = 0; cell < cellCount; ++cell) {
            const double volume = mesh_.cells[cell].volume;
            const double oldVol = aleActive_ ? oldCellVolumes_[cell] : volume;
            const double oldOldVol = aleActive_ ? oldOldCellVolumes_[cell] : volume;
            if (compressible) {
                matrix.add(cell, cell, pressureRelaxation_ * pressureDerivativeField_[cell] * volume * time.current);
                rhs[cell] -= (time.current * densityField_[cell] * volume
                    - time.previous * oldDensityField_[cell] * oldVol
                    - time.previousPrevious * oldOldDensityField_[cell] * oldOldVol);
            } else {
                const double rhoScale = variableDensityMultiphase ? 1.0 : densityField_[cell];
                rhs[cell] -= rhoScale * (time.current * volume - time.previous * oldVol - time.previousPrevious * oldOldVol);
            }
        }
    }
    for (std::size_t faceIndex = 0; faceIndex < mesh_.internalFaceCount(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const double density = faceDensityField_[faceIndex];
        const double coeffDensity = variableDensityMultiphase ? 1.0 : density;
        const double faceFlow = variableDensityMultiphase ? massFlux_[faceIndex] / std::max(density, 1.0e-30) : massFlux_[faceIndex];
        const double coefficient = rhieChowCoefficient(mesh_, faceIndex, correctionDiagonal_, coeffDensity);
        matrix.add(face.owner, face.owner, coefficient);
        matrix.add(face.owner, face.neighbour, -coefficient);
        matrix.add(face.neighbour, face.neighbour, coefficient);
        matrix.add(face.neighbour, face.owner, -coefficient);
        rhs[face.owner] -= faceFlow;
        rhs[face.neighbour] += faceFlow;
        if (compressible) {
            const double volumetricFlux = massFlux_[faceIndex] / density;
            const double upwindDerivative = pressureRelaxation_ * (volumetricFlux >= 0.0
                ? pressureDerivativeField_[face.owner] : pressureDerivativeField_[face.neighbour]);
            const ConvectionCoefficients convection = upwindConvection(volumetricFlux * upwindDerivative);
            matrix.add(face.owner, face.owner, convection.ownerDiagonal);
            matrix.add(face.owner, face.neighbour, convection.ownerToNeighbour);
            matrix.add(face.neighbour, face.neighbour, convection.neighbourDiagonal);
            matrix.add(face.neighbour, face.owner, convection.neighbourToOwner);
        }
    }
    std::vector<double> totalInletCoefficients(mesh_.faces.size() - mesh_.internalFaceCount(), 0.0);
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const double density = faceDensityField_[faceIndex];
        const double coeffDensity = variableDensityMultiphase ? 1.0 : density;
        const double faceFlow = variableDensityMultiphase ? massFlux_[faceIndex] / std::max(density, 1.0e-30) : massFlux_[faceIndex];
        if (compressible && boundaryConditions_.totalPressure(faceIndex)) {
            const double coefficient = pressureRelaxation_ * totalInletCoefficient(faceIndex);
            totalInletCoefficients[faceIndex - mesh_.internalFaceCount()] = coefficient;
            matrix.add(face.owner, face.owner, coefficient);
        } else if (boundaryConditions_.fixedPressure(faceIndex) && !boundaryConditions_.fixedVelocity(faceIndex)) {
            const double coefficient = rhieChowCoefficient(mesh_, faceIndex, correctionDiagonal_, coeffDensity);
            matrix.add(face.owner, face.owner, coefficient);
        } else if (compressible && !boundaryConditions_.fixedPressure(faceIndex) &&
                   !boundaryConditions_.fixedVelocity(faceIndex) && massFlux_[faceIndex] > 0.0) {
            const double coefficient = massFlux_[faceIndex] / density * pressureRelaxation_ *
                pressureDerivativeField_[face.owner];
            matrix.add(face.owner, face.owner, coefficient);
        }
        rhs[face.owner] -= faceFlow;
    }
    if (!compressible && !boundaryConditions_.hasFixedPressure()) {
        matrix.pinZero(0);
        rhs[0] = 0.0;
    }
    std::fill(pressureCorrection_.values().begin(), pressureCorrection_.values().end(), 0.0);
    pressureSystem_.setMatrix(matrix);
    const std::string defaultSolver = compressible ? "bcgs" : "cg";
    // Incomplete Cholesky needs O(1/h) CG iterations; algebraic multigrid keeps the count nearly mesh-independent,
    // so it is the default for incompressible pressure-correction systems on larger meshes.
    const std::string defaultPreconditioner = compressible ? "ilu" : (mesh_.cells.size() > 10000 ? "gamg" : "icc");
    const LinearSolveInfo info = pressureSystem_.solve(rhs, pressureCorrection_.values(),
        config_.get("pressure_ksp", defaultSolver), config_.get("pressure_pc", defaultPreconditioner),
        linearRelativeTolerance_, linearAbsoluteTolerance_, maximumLinearIterations_);

    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const int owner = mesh_.faces[faceIndex].owner;
        // A prescribed boundary velocity requires u_b' = 0, i.e. homogeneous Neumann for p'
        // (zero normal pressure-correction gradient), even when the static pressure is also
        // prescribed. Only a fixed-pressure boundary with an extrapolated velocity uses p_b' = 0.
        const bool correctionDirichlet = boundaryConditions_.fixedPressure(faceIndex) &&
            !boundaryConditions_.fixedVelocity(faceIndex);
        pressureCorrection_.boundary(faceIndex) = correctionDirichlet ? 0.0 : pressureCorrection_[owner];
        pressureCorrection_.boundaryDirichlet(faceIndex) = correctionDirichlet;
    }
    const auto correctionGradient = gradient_->scalar(pressureCorrection_);
    for (int cell = 0; cell < cellCount; ++cell) {
        velocity_[cell] -= correctionGradient[cell] * (mesh_.cells[cell].volume / correctionDiagonal_[cell]);
        pressure_[cell] += pressureRelaxation_ * pressureCorrection_[cell];
        if (compressible && !(pressure_[cell] > 0.0)) {
            throw std::runtime_error("Pressure correction produced a non-positive absolute pressure; reduce pressure_relaxation");
        }
    }
    for (std::size_t faceIndex = 0; faceIndex < mesh_.internalFaceCount(); ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const double density = faceDensityField_[faceIndex];
        const double predictedMassFlux = massFlux_[faceIndex];
        const double coefficient = rhieChowCoefficient(mesh_, faceIndex, correctionDiagonal_, density);
        massFlux_[faceIndex] += coefficient * (pressureCorrection_[face.owner] - pressureCorrection_[face.neighbour]);
        if (compressible) {
            const double volumetricFlux = predictedMassFlux / density;
            massFlux_[faceIndex] += volumetricFlux * pressureRelaxation_ * (volumetricFlux >= 0.0
                ? pressureCorrection_[face.owner] * pressureDerivativeField_[face.owner]
                : pressureCorrection_[face.neighbour] * pressureDerivativeField_[face.neighbour]);
        }
    }
    for (std::size_t faceIndex = mesh_.internalFaceCount(); faceIndex < mesh_.faces.size(); ++faceIndex) {
        const int owner = mesh_.faces[faceIndex].owner;
        const double density = faceDensityField_[faceIndex];
        const double predictedMassFlux = massFlux_[faceIndex];
        if (compressible && boundaryConditions_.totalPressure(faceIndex)) {
            massFlux_[faceIndex] += totalInletCoefficients[faceIndex - mesh_.internalFaceCount()] *
                pressureCorrection_[owner];
        } else if (boundaryConditions_.fixedPressure(faceIndex) && !boundaryConditions_.fixedVelocity(faceIndex)) {
            const double coefficient = rhieChowCoefficient(mesh_, faceIndex, correctionDiagonal_, density);
            massFlux_[faceIndex] += coefficient * pressureCorrection_[owner];
        } else if (compressible && !boundaryConditions_.fixedPressure(faceIndex) &&
                   !boundaryConditions_.fixedVelocity(faceIndex) && predictedMassFlux > 0.0) {
            massFlux_[faceIndex] += predictedMassFlux / density * pressureRelaxation_ *
                pressureDerivativeField_[owner] * pressureCorrection_[owner];
        }
    }
    updateBoundaries();
    updateMaterialProperties();
    return info;
}

std::vector<double> SimpleSolver::cellImbalance() const {
    std::vector<double> imbalance(mesh_.cells.size(), 0.0);
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        const Cell& controlVolume = mesh_.cells[cell];
        for (std::size_t i = 0; i < controlVolume.faces.size(); ++i) {
            imbalance[cell] += controlVolume.faceSigns[i] * massFlux_[controlVolume.faces[i]];
        }
    }
    return imbalance;
}

double SimpleSolver::netBoundaryFlux() const {
    double result = 0.0;
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) result += massFlux_[face];
    return result;
}

FlowDiagnostics SimpleSolver::solveStep(double dt, int maximumIterations) {
    FlowDiagnostics diagnostics;
    const int logInterval = config_.integer("log_interval", 10);
    const double turbulenceTolerance = config_.number("turbulence_tolerance", outerTolerance_);
    const double speciesTolerance = config_.number("species_tolerance", outerTolerance_);
    const double compositionTolerance = config_.number("species_composition_tolerance", 1.0e-8);
    const double energyTolerance = config_.number("energy_tolerance", outerTolerance_);
    const double densityTolerance = config_.number("density_tolerance", outerTolerance_);
    const TimeCoefficients time = timeDerivative_.coefficients(dt, hasOldOldVelocity_);
    if (chemistry_ && chemistry_->usesOdeSplitting() && dt > 0.0) {
        if (energy_) {
            chemistry_->evaluateOdeStep(dt, oldDensityField_, oldPressure_, energy_->oldTemperature(),
                multiSpecies_->oldMassFractions());
        } else {
            ScalarField isothermalTemperature("T_iso", mesh_, config_.number("temperature", 300.0));
            ScalarField thermoPressure("p_iso", mesh_, config_.number("thermo_pressure", 101325.0));
            chemistry_->evaluateOdeStep(dt, oldDensityField_, thermoPressure, isothermalTemperature,
                multiSpecies_->oldMassFractions());
        }
    }
    for (int iteration = 1; iteration <= maximumIterations; ++iteration) {
        previousVelocity_.values() = velocity_.values();
        previousDensityField_ = densityField_;
        if (energy_) energy_->beginIteration();
        if (turbulence_) turbulence_->beginIteration();
        if (multiSpecies_) multiSpecies_->beginIteration();
        if (multiphase_) multiphase_->beginOuterIteration();
        const std::array<LinearSolveInfo, 2> momentum = solveMomentum(dt);
        const LinearSolveInfo pressure = correctPressure(dt);
        if (multiphase_) {
            const std::vector<double> volFlux = volumetricFlux();
            MultiphaseContext context{mesh_, velocity_, pressure_, massFlux_, volFlux, densityField_, viscosityField_,
                *gradient_, *material_, multiSpecies_.get(), gravity_, dt, currentTime_, hasOldOldVelocity_};
            multiphase_->solve(context);
        }
        if (turbulence_) {
            turbulence_->setProperties(densityField_, oldDensityField_, oldOldDensityField_, viscosityField_);
            turbulence_->solve(dt, hasOldOldVelocity_, velocity_, massFlux_, *gradient_,
                               aleActive_ ? &oldCellVolumes_ : nullptr,
                               aleActive_ ? &oldOldCellVolumes_ : nullptr);
        }
        if (chemistry_ && !(chemistry_->usesOdeSplitting() && dt > 0.0)) {
            if (energy_) {
                chemistry_->evaluate(densityField_, pressure_.values(), energy_->temperature(),
                    multiSpecies_->massFractions(), viscosityField_, turbulence_.get());
            } else {
                ScalarField isothermalTemperature("T_iso", mesh_, config_.number("temperature", 300.0));
                std::vector<double> thermoPressure(mesh_.cells.size(), config_.number("thermo_pressure", 101325.0));
                chemistry_->evaluate(densityField_, thermoPressure, isothermalTemperature,
                    multiSpecies_->massFractions(), viscosityField_, turbulence_.get());
            }
        }
        if (multiSpecies_) {
            const std::vector<double>* oldVolPtr = aleActive_ ? &oldCellVolumes_ : nullptr;
            const std::vector<double>* oldOldVolPtr = aleActive_ ? &oldOldCellVolumes_ : nullptr;
            if (flowModel_ == FlowModel::Compressible) {
                multiSpecies_->solve(dt, hasOldOldVelocity_, massFlux_, *gradient_, densityField_,
                    oldDensityField_, oldOldDensityField_, energy_ ? &energy_->temperature() : nullptr,
                    &pressure_, turbulence_ ? &turbulence_->turbulentViscosity() : nullptr, chemistry_.get(),
                    oldVolPtr, oldOldVolPtr);
                updateMaterialProperties();
            } else if (chemistry_) {
                const std::vector<double> constRho(mesh_.cells.size(), density_);
                multiSpecies_->solve(dt, hasOldOldVelocity_, massFlux_, *gradient_, constRho, constRho, constRho,
                    nullptr, nullptr, turbulence_ ? &turbulence_->turbulentViscosity() : nullptr, chemistry_.get(),
                    oldVolPtr, oldOldVolPtr);
            } else {
                multiSpecies_->solve(dt, hasOldOldVelocity_, massFlux_, *gradient_, density_,
                    turbulence_ ? &turbulence_->turbulentViscosity() : nullptr, oldVolPtr, oldOldVolPtr);
            }
        }
        LinearSolveInfo energyInfo;
        if (energy_) {
            const Vector2 acceleration = bodyForce_ + (flowModel_ == FlowModel::Compressible ? gravity_ : Vector2{});
            energyInfo = energy_->solve(dt, hasOldOldVelocity_, massFlux_, *gradient_, densityField_,
                oldDensityField_, oldOldDensityField_, viscosityField_, conductivityField_, heatCapacityField_,
                turbulence_ ? &turbulence_->turbulentViscosity() : nullptr, velocity_, pressure_, oldPressure_,
                oldOldPressure_, acceleration, material_.get(), multiSpecies_.get(), chemistry_.get(),
                aleActive_ ? &oldCellVolumes_ : nullptr,
                aleActive_ ? &oldOldCellVolumes_ : nullptr);
            updateMaterialProperties();
            if (multiSpecies_ && flowModel_ == FlowModel::Compressible) {
                multiSpecies_->updateProperties(&energy_->temperature(), &pressure_);
            }
        }
        std::vector<double> imbalance(mesh_.cells.size(), 0.0);
        if (multiphase_ && material_->kind() == MaterialKind::VolumeFractionMixture) {
            const std::vector<double> volFlux = volumetricFlux();
            for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
                const Cell& controlVolume = mesh_.cells[cell];
                for (std::size_t i = 0; i < controlVolume.faces.size(); ++i) {
                    imbalance[cell] += controlVolume.faceSigns[i] * volFlux[controlVolume.faces[i]];
                }
            }
        } else {
            imbalance = cellImbalance();
            if (flowModel_ == FlowModel::Compressible || aleActive_) {
                for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
                    const double vol = mesh_.cells[cell].volume;
                    const double oldVol = aleActive_ ? oldCellVolumes_[cell] : vol;
                    const double oldOldVol = aleActive_ ? oldOldCellVolumes_[cell] : vol;
                    imbalance[cell] += time.current * densityField_[cell] * vol
                        - time.previous * oldDensityField_[cell] * oldVol
                        - time.previousPrevious * oldOldDensityField_[cell] * oldOldVol;
                }
            }
        }
        lastImbalance_ = imbalance;
        diagnostics.iterations = iteration;
        diagnostics.momentumLinearIterations = momentum[0].iterations + momentum[1].iterations;
        diagnostics.pressureLinearIterations = pressure.iterations;
        diagnostics.turbulenceChange = turbulence_ ? turbulence_->change() : 0.0;
        diagnostics.turbulenceLinearIterations = turbulence_ ? turbulence_->linearIterations() : 0;
        diagnostics.speciesChange = multiSpecies_ ? multiSpecies_->change() : 0.0;
        diagnostics.speciesCompositionError = multiSpecies_ ? multiSpecies_->compositionError() : 0.0;
        diagnostics.minimumMassFraction = multiSpecies_ ? multiSpecies_->minimumMassFraction() : 0.0;
        diagnostics.maximumMassFraction = multiSpecies_ ? multiSpecies_->maximumMassFraction() : 1.0;
        diagnostics.speciesLinearIterations = multiSpecies_ ? multiSpecies_->linearIterations() : 0;
        diagnostics.temperatureChange = energy_ ? energy_->change() : 0.0;
        diagnostics.energyLinearIterations = energy_ ? energy_->linearIterations() : 0;
        diagnostics.velocityChange = 0.0;
        diagnostics.pressureChange = 0.0;
        diagnostics.densityChange = 0.0;
        diagnostics.maxCellImbalance = 0.0;
        for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
            diagnostics.velocityChange = std::max(diagnostics.velocityChange, norm(velocity_[cell] - previousVelocity_[cell]));
            diagnostics.pressureChange = std::max(diagnostics.pressureChange,
                std::abs(pressureRelaxation_ * pressureCorrection_[cell]));
            diagnostics.densityChange = std::max(diagnostics.densityChange,
                std::abs(densityField_[cell] - previousDensityField_[cell]));
            diagnostics.maxCellImbalance = std::max(diagnostics.maxCellImbalance, std::abs(imbalance[cell]));
        }
        diagnostics.netBoundaryFlux = netBoundaryFlux();
        diagnostics.converged = diagnostics.velocityChange < outerTolerance_ &&
            diagnostics.pressureChange < outerTolerance_ && diagnostics.maxCellImbalance < continuityTolerance_ &&
            (!turbulence_ || diagnostics.turbulenceChange < turbulenceTolerance) &&
            (!multiSpecies_ || (diagnostics.speciesChange < speciesTolerance &&
                diagnostics.speciesCompositionError < compositionTolerance &&
                multiSpecies_->bounded(compositionTolerance))) &&
            (!energy_ || (diagnostics.temperatureChange < energyTolerance && !energy_->temperatureLimited())) &&
            (flowModel_ != FlowModel::Compressible || diagnostics.densityChange < densityTolerance);
        if (iteration == 1 || iteration % logInterval == 0 || diagnostics.converged || iteration == maximumIterations) {
            std::cout << (timeDerivative_.isSteady() ? "SIMPLE " : "  outer ")
                      << std::setw(6) << iteration << std::scientific
                      << "residuals:" 
                      << momentum[0].residual
                      << "," << momentum[1].residual
                      << "," << pressure.residual;
            if (energy_) {
                std::cout << "," << energyInfo.residual;
            }
            if (turbulence_) {
                std::cout << "," << turbulence_->kLinearResidual();
            }
            if (multiSpecies_) {
                const std::vector<double>& residuals = multiSpecies_->linearResiduals();
                for (std::size_t species = 0; species < residuals.size(); ++species) {
                    std::cout << "  " << multiSpecies_->massFraction(species).name() << "=" << residuals[species];
                }
                std::cout << "  Ysum=" << diagnostics.speciesCompositionError;
            }
            std::cout << "  linear=" << diagnostics.momentumLinearIterations + diagnostics.pressureLinearIterations +
                         diagnostics.turbulenceLinearIterations + diagnostics.speciesLinearIterations +
                         diagnostics.energyLinearIterations << '\n';
        }
        if (diagnostics.converged) break;
    }
    diagnostics_ = diagnostics;
    return diagnostics;
}

void SimpleSolver::advance(double dt) {
    initialize();
    const FlowDiagnostics result = solveStep(dt, config_.integer("maximum_iterations", 100));
    currentTime_ += dt;
    updateTimeHistory();
    if (!result.converged) throw std::runtime_error("SIMPLE did not converge at time " + std::to_string(currentTime_));
}

void SimpleSolver::updateTimeHistory() {
    oldOldVelocity_.values() = oldVelocity_.values();
    oldVelocity_.values() = velocity_.values();
    oldOldPressure_.values() = oldPressure_.values();
    oldPressure_.values() = pressure_.values();
    oldOldDensityField_ = oldDensityField_;
    oldDensityField_ = densityField_;
    oldNodes_ = mesh_.nodes;
    oldOldCellVolumes_ = oldCellVolumes_;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) oldCellVolumes_[c] = mesh_.cells[c].volume;
    oldFaceSweptVolume_ = currentFaceSweptVolume_;
    if (energy_) energy_->updateTimeHistory();
    if (turbulence_) turbulence_->updateTimeHistory(hasOldOldVelocity_);
    if (multiSpecies_) multiSpecies_->updateTimeHistory();
    if (multiphase_) multiphase_->updateTimeHistory();
    hasOldOldVelocity_ = true;
}

FlowForceDiagnostics SimpleSolver::forceDiagnostics() const {
    if (forcePatch_ < 0) return {};
    return patchForce(forcePatch_);
}

std::filesystem::path SimpleSolver::forceFile() const {
    std::filesystem::path output = config_.get("force_output", "results/forces.csv");
    return output.is_absolute() ? output : caseDirectory_ / output;
}

void SimpleSolver::writeForceHistory(const std::filesystem::path& file, double time, bool append) const {
    const FlowForceDiagnostics force = forceDiagnostics();
    const double dynamicPressure = 0.5 * density_ * forceReferenceVelocity_ * forceReferenceVelocity_ * forceReferenceLength_;
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write flow force history: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) {
        output << "time,force_x,force_y,pressure_force_x,pressure_force_y,viscous_force_x,viscous_force_y,cd,cl\n";
    }
    output << time << ',' << force.total.x << ',' << force.total.y << ','
           << force.pressure.x << ',' << force.pressure.y << ',' << force.viscous.x << ',' << force.viscous.y << ','
           << force.total.x / dynamicPressure << ',' << force.total.y / dynamicPressure << '\n';
    output.close();
    if (config_.boolean("wall_distribution_output", false)) {
        std::filesystem::path wall = file;
        wall.replace_filename(file.stem().string() + "_wall.csv");
        writeWallDistribution(wall);
    }
}

std::filesystem::path SimpleSolver::outputFile() const {
    std::filesystem::path output = config_.get("output", "results/flow.plt");
    return output.is_absolute() ? output : caseDirectory_ / output;
}

void SimpleSolver::write(const std::filesystem::path& file) const {
    ScalarField imbalance("mass_imbalance", mesh_);
    imbalance.values() = lastImbalance_;
    std::map<std::string, const ScalarField*> scalars{{"p", &pressure_}, {"mass_imbalance", &imbalance}};
    ScalarField density("rho", mesh_), conductivity("lambda", mesh_), heatCapacity("cp", mesh_), mach("Mach", mesh_);
    if (flowModel_ != FlowModel::Incompressible) {
        density.values() = densityField_;
        conductivity.values() = conductivityField_;
        heatCapacity.values() = heatCapacityField_;
        scalars["rho"] = &density;
        scalars["lambda"] = &conductivity;
        scalars["cp"] = &heatCapacity;
    }
    if (flowModel_ == FlowModel::Compressible) {
        for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
            const double gasR = gasConstantField_[cell];
            const double gamma = heatCapacityField_[cell] / (heatCapacityField_[cell] - gasR);
            mach[cell] = norm(velocity_[cell]) / std::sqrt(gamma * pressure_[cell] / densityField_[cell]);
        }
        scalars["Mach"] = &mach;
    }
    if (energy_) scalars["T"] = &energy_->temperature();
    if (flowModel_ == FlowModel::Compressible) scalars["H0"] = &energy_->totalEnthalpy();
    ScalarField vorticity("vorticity", mesh_);
    if (config_.boolean("output_vorticity", false)) {
        const std::vector<VectorGradient> gradient = gradient_->vector(velocity_);
        for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
            vorticity[cell] = gradient[cell][1].x - gradient[cell][0].y;
        }
        scalars["vorticity"] = &vorticity;
    }
    if (turbulence_) {
        scalars["k"] = &turbulence_->k();
        scalars[turbulence_->scale().name()] = &turbulence_->scale();
        scalars["mu_t"] = &turbulence_->turbulentViscosity();
        if (turbulence_->kind() == TurbulenceModelKind::SSTMenter2003) {
            scalars["F1"] = &turbulence_->blendingF1();
            scalars["F2"] = &turbulence_->blendingF2();
        }
    }
    std::map<std::string, const VectorField*> vectors{{"U", &velocity_}};
    if (multiSpecies_) multiSpecies_->appendOutputFields(scalars);
    if (chemistry_) chemistry_->appendOutputFields(scalars);
    if (multiphase_) multiphase_->appendOutputFields(scalars, vectors);
    writeTecplot(file, mesh_, scalars, vectors, name(), currentTime_);
    if (turbulence_) {
        writeWallDiagnostics(file.parent_path() / (file.stem().string() + "_wall.csv"));
    }
}

void SimpleSolver::writeSummary(const std::filesystem::path& file, double time,
                                const FlowDiagnostics& diagnostics, bool append) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, append ? std::ios::app : std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write flow summary: " + file.string());
    output << std::setprecision(12) << std::scientific;
    if (!append) output << "time,iterations,velocity_change,pressure_change,max_cell_imbalance,net_boundary_flux,turbulence_change,turbulence_linear_iterations,species_change,species_composition_error,minimum_mass_fraction,maximum_mass_fraction,species_linear_iterations,temperature_change,density_change,energy_linear_iterations,converged\n";
    output << time << ',' << diagnostics.iterations << ',' << diagnostics.velocityChange << ','
           << diagnostics.pressureChange << ',' << diagnostics.maxCellImbalance << ','
           << diagnostics.netBoundaryFlux << ',' << diagnostics.turbulenceChange << ','
           << diagnostics.turbulenceLinearIterations << ',' << diagnostics.speciesChange << ','
           << diagnostics.speciesCompositionError << ',' << diagnostics.minimumMassFraction << ','
           << diagnostics.maximumMassFraction << ',' << diagnostics.speciesLinearIterations << ','
           << diagnostics.temperatureChange << ',' << diagnostics.densityChange << ','
           << diagnostics.energyLinearIterations << ',' << (diagnostics.converged ? 1 : 0) << '\n';
}

void SimpleSolver::writeWallDiagnostics(const std::filesystem::path& file) const {
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file);
    if (!output) throw std::runtime_error("Cannot write wall diagnostics: " + file.string());
    output << std::setprecision(12) << std::scientific;
    output << "patch,x,y,distance,tau_x,tau_y,friction_velocity,y_plus\n";
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        if (!boundaryConditions_.noSlip(face)) continue;
        const TurbulenceWallDiagnostics diagnostics = turbulence_->wallDiagnostics(face, velocity_[mesh_.faces[face].owner]);
        const Face& wall = mesh_.faces[face];
        output << mesh_.patches[wall.patch].name << ',' << wall.centre.x << ',' << wall.centre.y << ','
               << diagnostics.distance << ',' << diagnostics.shear.x << ',' << diagnostics.shear.y << ','
               << diagnostics.frictionVelocity << ',' << diagnostics.yPlus << '\n';
    }
}

void SimpleSolver::run() {
    initialize();
    const std::filesystem::path output = outputFile();
    const std::filesystem::path summary = output.parent_path() / (output.stem().string() + "_summary.csv");
    if (timeDerivative_.isSteady()) {
        const FlowDiagnostics result = solveStep(0.0, config_.integer("maximum_iterations", 2000));
        write(output);
        writeSummary(summary, 0.0, result, false);
        if (forcePatch_ >= 0) writeForceHistory(forceFile(), 0.0, false);
        std::cout << "Tecplot output: " << output << '\n';
        if (!result.converged) throw std::runtime_error("Steady SIMPLE iteration did not converge; output was written for diagnosis");
        return;
    }

    const double dt = config_.number("dt", 0.01);
    const double endTime = config_.number("end_time", 1.0);
    const int maximumSteps = config_.integer("maximum_steps", 1000000);
    const int outputInterval = config_.integer("output_interval", 10);
    const bool allowIncomplete = config_.boolean("allow_incomplete_time_steps", false);
    if (dt <= 0.0 || endTime <= 0.0) throw std::runtime_error("dt and end_time must be positive");
    bool wroteSummary = false;
    if (forcePatch_ >= 0) writeForceHistory(forceFile(), currentTime_, false);
    int step = 0;
    while (currentTime_ < endTime - 1.0e-12 && step < maximumSteps) {
        if (endTime - currentTime_ <= 1.0e-8 * dt) {
            currentTime_ = endTime;
            break;
        }
        const double stepSize = std::min(dt, endTime - currentTime_);
        const bool finalStep = currentTime_ + stepSize >= endTime - 1.0e-12;
        const int iterationLimit = finalStep
            ? config_.integer("final_maximum_iterations", config_.integer("maximum_iterations", 100))
            : config_.integer("maximum_iterations", 100);
        const FlowDiagnostics result = solveStep(stepSize, iterationLimit);
        currentTime_ += stepSize;
        ++step;
        updateTimeHistory();
        writeSummary(summary, currentTime_, result, wroteSummary);
        wroteSummary = true;
        if (forcePatch_ >= 0) writeForceHistory(forceFile(), currentTime_, true);
        if (step % outputInterval == 0 || currentTime_ >= endTime - 1.0e-12) {
            const std::filesystem::path stepFile = output.parent_path() /
                (output.stem().string() + "_" + std::to_string(step) + output.extension().string());
            write(stepFile);
        }
        if (!result.converged && (!allowIncomplete || finalStep)) {
            throw std::runtime_error("SIMPLE did not converge at time " + std::to_string(currentTime_));
        }
    }
    if (currentTime_ < endTime - 1.0e-12) throw std::runtime_error("maximum_steps reached before end_time");
    std::cout << "Tecplot output: " << output.parent_path() << '\n';
}

FlowDiagnostics SimpleSolver::solveSteadyStep(int maxIterations) {
    initialize();
    return solveStep(0.0, maxIterations);
}

FlowDiagnostics SimpleSolver::advanceCoupledStep(double dt, int maxIterations) {
    initialize();
    return solveStep(dt, maxIterations);
}

void SimpleSolver::saveState() {
    savedVelocity_ = velocity_.values();
    savedOldVelocity_ = oldVelocity_.values();
    savedOldOldVelocity_ = oldOldVelocity_.values();
    savedPressure_ = pressure_.values();
    savedOldPressure_ = oldPressure_.values();
    savedOldOldPressure_ = oldOldPressure_.values();
    savedDensity_ = densityField_;
    savedOldDensity_ = oldDensityField_;
    savedOldOldDensity_ = oldOldDensityField_;
    savedMassFlux_ = massFlux_;
    savedNodes_ = mesh_.nodes;
    savedOldNodes_ = oldNodes_;
    savedOldCellVolumes_ = oldCellVolumes_;
    savedOldOldCellVolumes_ = oldOldCellVolumes_;
    savedCurrentFaceSweptVolume_ = currentFaceSweptVolume_;
    savedOldFaceSweptVolume_ = oldFaceSweptVolume_;
    savedFaceMeshVolumeFlux_ = faceMeshVolumeFlux_;
    savedInterfaceVelocity_ = interfaceVelocity_;
    savedHasInterfaceVelocity_ = hasInterfaceVelocity_;
    savedAleActive_ = aleActive_;
    savedTime_ = currentTime_;
    savedHasOldOld_ = hasOldOldVelocity_;
    if (energy_) energy_->saveState();
    if (turbulence_) turbulence_->saveState();
    if (multiSpecies_) multiSpecies_->saveState();
    if (multiphase_) multiphase_->saveState();
}

void SimpleSolver::restoreState() {
    if (savedVelocity_.empty()) return;
    velocity_.values() = savedVelocity_;
    oldVelocity_.values() = savedOldVelocity_;
    oldOldVelocity_.values() = savedOldOldVelocity_;
    pressure_.values() = savedPressure_;
    oldPressure_.values() = savedOldPressure_;
    oldOldPressure_.values() = savedOldOldPressure_;
    densityField_ = savedDensity_;
    oldDensityField_ = savedOldDensity_;
    oldOldDensityField_ = savedOldOldDensity_;
    massFlux_ = savedMassFlux_;
    if (savedNodes_.size() == mesh_.nodes.size()) {
        mesh_.nodes = savedNodes_;
        mesh_.recomputeGeometry();
        boundaryConditions_.updateGeometry();
        gradient_ = makeGradientScheme(config_.get("gradient", "least_squares"));
        pressureGradient_ = makeGradientScheme(pressureGradientName(config_, mesh_));
    }
    oldNodes_ = savedOldNodes_;
    oldCellVolumes_ = savedOldCellVolumes_;
    oldOldCellVolumes_ = savedOldOldCellVolumes_;
    currentFaceSweptVolume_ = savedCurrentFaceSweptVolume_;
    oldFaceSweptVolume_ = savedOldFaceSweptVolume_;
    faceMeshVolumeFlux_ = savedFaceMeshVolumeFlux_;
    interfaceVelocity_ = savedInterfaceVelocity_;
    hasInterfaceVelocity_ = savedHasInterfaceVelocity_;
    aleActive_ = savedAleActive_;
    currentTime_ = savedTime_;
    hasOldOldVelocity_ = savedHasOldOld_;
    if (energy_) energy_->restoreState();
    if (turbulence_) turbulence_->restoreState();
    if (multiSpecies_) multiSpecies_->restoreState();
    if (multiphase_) multiphase_->restoreState();
    updateBoundaries();
}

void SimpleSolver::commitTimeStep(double dt) {
    currentTime_ += dt;
    updateTimeHistory();
}

void SimpleSolver::resetTimeHistoryForTransient() {
    oldVelocity_.values() = velocity_.values();
    oldOldVelocity_.values() = velocity_.values();
    oldPressure_.values() = pressure_.values();
    oldOldPressure_.values() = pressure_.values();
    oldDensityField_ = densityField_;
    oldOldDensityField_ = densityField_;
    oldNodes_ = mesh_.nodes;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        oldCellVolumes_[c] = mesh_.cells[c].volume;
        oldOldCellVolumes_[c] = mesh_.cells[c].volume;
    }
    std::fill(currentFaceSweptVolume_.begin(), currentFaceSweptVolume_.end(), 0.0);
    std::fill(oldFaceSweptVolume_.begin(), oldFaceSweptVolume_.end(), 0.0);
    std::fill(faceMeshVolumeFlux_.begin(), faceMeshVolumeFlux_.end(), 0.0);
    if (energy_) {
        energy_->updateTimeHistory();
        energy_->updateTimeHistory();
    }
    hasOldOldVelocity_ = false;
}

void SimpleSolver::updateMeshGeometry(double dt) {
    mesh_.recomputeGeometry();
    boundaryConditions_.updateGeometry();
    gradient_ = makeGradientScheme(config_.get("gradient", "least_squares"));
    pressureGradient_ = makeGradientScheme(pressureGradientName(config_, mesh_));
    if (dt > 0.0) {
        aleActive_ = true;
        const bool useBdf2 = timeDerivative_.scheme() == TimeScheme::BDF2 && hasOldOldVelocity_;
        for (std::size_t f = 0; f < mesh_.faces.size(); ++f) {
            const Face& face = mesh_.faces[f];
            // Exact translation-invariant swept volume of edge (node0 -> node1) from oldNodes_ to mesh_.nodes
            const double dV = 0.5 * cross(mesh_.nodes[face.node1] - oldNodes_[face.node0],
                                          oldNodes_[face.node1] - mesh_.nodes[face.node0]);
            currentFaceSweptVolume_[f] = dV;
            faceMeshVolumeFlux_[f] = useBdf2
                ? (1.5 * dV - 0.5 * oldFaceSweptVolume_[f]) / dt
                : dV / dt;
        }
    } else {
        aleActive_ = false;
        oldNodes_ = mesh_.nodes;
        for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
            oldCellVolumes_[c] = mesh_.cells[c].volume;
            oldOldCellVolumes_[c] = mesh_.cells[c].volume;
        }
        std::fill(currentFaceSweptVolume_.begin(), currentFaceSweptVolume_.end(), 0.0);
        std::fill(oldFaceSweptVolume_.begin(), oldFaceSweptVolume_.end(), 0.0);
        std::fill(faceMeshVolumeFlux_.begin(), faceMeshVolumeFlux_.end(), 0.0);
    }
    updateBoundaries();
}

void SimpleSolver::setMeshMotion(const std::vector<Vector2>& newNodes, double dt) {
    if (newNodes.size() != mesh_.nodes.size()) {
        throw std::runtime_error("SimpleSolver::setMeshMotion node count mismatch");
    }
    mesh_.nodes = newNodes;
    updateMeshGeometry(dt);
}

FlowForceDiagnostics SimpleSolver::patchForce(int patchIndex) const {
    FlowForceDiagnostics result;
    if (patchIndex < 0 || patchIndex >= static_cast<int>(mesh_.patches.size())) return result;
    const std::vector<VectorGradient> velocityGradient = gradient_->vector(velocity_);
    std::vector<ScalarGradient> pressureGradient;
    if (wallForceReconstruction_) pressureGradient = pressureGradient_->scalar(pressure_);
    for (int faceIndex : mesh_.patches[patchIndex].faces) {
        const Face& face = mesh_.faces[faceIndex];
        const Cell& owner = mesh_.cells[face.owner];
        double wallPressure = pressure_.boundary(faceIndex);
        const bool reconstruct = wallForceReconstruction_ && velocity_.boundaryDirichlet(faceIndex) &&
            !pressure_.boundaryDirichlet(faceIndex) && normSquared(gravity_) == 0.0;
        if (reconstruct) wallPressure = pressure_[face.owner] + dot(pressureGradient[face.owner], face.centre - owner.centre);
        result.pressure += face.normal * (wallPressure * face.area);
        if (turbulence_ && turbulence_->usesStandardWallFunction() && boundaryConditions_.noSlip(faceIndex)) {
            result.viscous += turbulence_->wallShearStress(faceIndex, velocity_[face.owner]) * face.area;
            continue;
        }
        if (reconstruct) {
            // Wall-normal compact difference of the tangential velocity (the normal part 2 mu du_n/dn vanishes
            // at a no-penetration wall for incompressible flow); distance measured along the face normal.
            const double normalDistance = std::max(dot(face.normal, face.centre - owner.centre), 1.0e-300);
            Vector2 relative = velocity_.boundary(faceIndex) - velocity_[face.owner];
            relative = relative - face.normal * dot(relative, face.normal);
            const double effMu = viscosityField_[face.owner] +
                (turbulence_ ? turbulence_->faceEddyViscosity(faceIndex) : 0.0);
            result.viscous -= relative * (effMu * face.area / normalDistance);
            continue;
        }
        const auto& grad = velocityGradient[face.owner];
        const double divergence = grad[0].x + grad[1].y;
        const double eddyViscosity = turbulence_ ? turbulence_->faceEddyViscosity(faceIndex) : 0.0;
        const double effMu = viscosityField_[face.owner] + eddyViscosity;
        Vector2 viscousTraction;
        for (int component = 0; component < 2; ++component) {
            const double transpose = grad[0][component] * face.normal.x + grad[1][component] * face.normal.y;
            const double dilatation = flowModel_ == FlowModel::Compressible
                ? (2.0 / 3.0) * divergence * face.normal[component] : 0.0;
            viscousTraction[component] = effMu * face.area *
                (dot(grad[component], face.normal) + transpose - dilatation);
        }
        result.viscous -= viscousTraction;
    }
    result.total = result.pressure + result.viscous;
    return result;
}

void SimpleSolver::writeWallDistribution(const std::filesystem::path& file) const {
    if (forcePatch_ < 0) return;
    std::filesystem::create_directories(file.parent_path());
    std::ofstream output(file, std::ios::trunc);
    if (!output) throw std::runtime_error("Cannot write wall distribution: " + file.string());
    output << std::setprecision(12) << std::scientific;
    output << "x,y,nx,ny,pressure,shear_x,shear_y,area\n";
    const std::vector<ScalarGradient> pressureGradient = pressureGradient_->scalar(pressure_);
    for (int faceIndex : mesh_.patches[forcePatch_].faces) {
        const Face& face = mesh_.faces[faceIndex];
        const Cell& owner = mesh_.cells[face.owner];
        const double wallPressure = pressure_[face.owner] + dot(pressureGradient[face.owner], face.centre - owner.centre);
        const double normalDistance = std::max(dot(face.normal, face.centre - owner.centre), 1.0e-300);
        Vector2 relative = velocity_.boundary(faceIndex) - velocity_[face.owner];
        relative = relative - face.normal * dot(relative, face.normal);
        // shear = force per area exerted by the fluid on the wall
        const Vector2 shear = relative * (-(viscosityField_[face.owner] / normalDistance));
        output << face.centre.x << ',' << face.centre.y << ',' << face.normal.x << ',' << face.normal.y << ','
               << wallPressure << ',' << shear.x << ',' << shear.y << ',' << face.area << '\n';
    }
}

std::vector<Vector2> SimpleSolver::boundaryTractions(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<Vector2> result(patchFaces.size());
    const std::vector<VectorGradient> velocityGradient = gradient_->vector(velocity_);
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const int faceIndex = patchFaces[i];
        const Face& face = mesh_.faces[faceIndex];
        if (turbulence_ && turbulence_->usesStandardWallFunction() && boundaryConditions_.noSlip(faceIndex)) {
            // wallShearStress is force by wall on fluid (opposing U), so force by fluid on solid is +wallShearStress
            result[i] = face.normal * pressure_.boundary(faceIndex) +
                turbulence_->wallShearStress(faceIndex, velocity_[face.owner]);
            continue;
        }
        const auto& grad = velocityGradient[face.owner];
        const double divergence = grad[0].x + grad[1].y;
        const double eddyViscosity = turbulence_ ? turbulence_->faceEddyViscosity(faceIndex) : 0.0;
        const double effMu = viscosityField_[face.owner] + eddyViscosity;
        Vector2 viscousStressNormal;
        for (int component = 0; component < 2; ++component) {
            const double transpose = grad[0][component] * face.normal.x + grad[1][component] * face.normal.y;
            const double dilatation = flowModel_ == FlowModel::Compressible
                ? (2.0 / 3.0) * divergence * face.normal[component] : 0.0;
            viscousStressNormal[component] = effMu *
                (dot(grad[component], face.normal) + transpose - dilatation);
        }
        // Traction exerted BY fluid ON solid: t_{f->s} = -sigma_f * n_f = p * n_f - tau * n_f
        result[i] = face.normal * pressure_.boundary(faceIndex) - viscousStressNormal;
    }
    return result;
}

std::vector<double> SimpleSolver::boundaryPressures(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        result[i] = pressure_.boundary(patchFaces[i]);
    }
    return result;
}

std::vector<double> SimpleSolver::boundaryCellTemperatures(int patchIndex) const {
    if (!energy_) throw std::runtime_error("SimpleSolver has no active energy model");
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    const auto gradT = gradient_->scalar(energy_->temperature());
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const int faceIdx = patchFaces[i];
        const Face& f = mesh_.faces[faceIdx];
        // Orthogonalized effective cell temperature so h_f * (T_eff - T_face) == boundaryHeatFluxes identically
        const double nonOrth = dot(nonOrthogonalVector(mesh_, faceIdx), gradT[f.owner]) / f.area;
        result[i] = energy_->temperature()[f.owner] - f.delta * nonOrth;
    }
    return result;
}

std::vector<double> SimpleSolver::boundaryFaceTemperatures(int patchIndex) const {
    if (!energy_) throw std::runtime_error("SimpleSolver has no active energy model");
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        result[i] = energy_->temperature().boundary(patchFaces[i]);
    }
    return result;
}

std::vector<double> SimpleSolver::boundaryConductances(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    const double prT = energy_ ? energy_->turbulentPrandtl() : 0.85;
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const Face& f = mesh_.faces[patchFaces[i]];
        const double kEff = conductivityField_[f.owner] +
            (turbulence_ ? turbulence_->eddyViscosity(f.owner) * heatCapacityField_[f.owner] / prT : 0.0);
        result[i] = kEff / f.delta;
    }
    return result;
}

std::vector<double> SimpleSolver::boundaryHeatFluxes(int patchIndex) const {
    if (!energy_) throw std::runtime_error("SimpleSolver has no active energy model");
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    const auto gradT = gradient_->scalar(energy_->temperature());
    const double prT = energy_->turbulentPrandtl();
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const int faceIdx = patchFaces[i];
        const Face& f = mesh_.faces[faceIdx];
        const double kEff = conductivityField_[f.owner] +
            (turbulence_ ? turbulence_->eddyViscosity(f.owner) * heatCapacityField_[f.owner] / prT : 0.0);
        // Exact discrete outward flux matching ScalarTransport: kEff * ((T_P - T_f)/delta - (k_no . gradT)/A_f)
        const double nonOrth = dot(nonOrthogonalVector(mesh_, faceIdx), gradT[f.owner]) / f.area;
        result[i] = kEff * ((energy_->temperature()[f.owner] - energy_->temperature().boundary(faceIdx)) / f.delta - nonOrth);
    }
    return result;
}

void SimpleSolver::setInterfaceTemperature(int patchIndex, const std::vector<double>& faceTemperatures) {
    if (!energy_) throw std::runtime_error("SimpleSolver has no active energy model");
    energy_->setInterfaceTemperature(patchIndex, faceTemperatures);
}

void SimpleSolver::setInterfaceHeatFlux(int patchIndex, const std::vector<double>& inwardHeatFlux) {
    if (!energy_) throw std::runtime_error("SimpleSolver has no active energy model");
    energy_->setInterfaceHeatFlux(patchIndex, inwardHeatFlux);
}

void SimpleSolver::setInterfaceVelocity(int patchIndex, const std::vector<Vector2>& faceVelocities) {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    if (faceVelocities.size() != patchFaces.size()) {
        throw std::runtime_error("SimpleSolver::setInterfaceVelocity size mismatch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        interfaceVelocity_[patchFaces[i]] = faceVelocities[i];
        hasInterfaceVelocity_[patchFaces[i]] = 1;
    }
}

void SimpleSolver::clearInterfaceVelocity() {
    std::fill(hasInterfaceVelocity_.begin(), hasInterfaceVelocity_.end(), 0);
}

void SimpleSolver::setCellHeatSource(const std::vector<double>& heatSource) {
    if (!energy_) throw std::runtime_error("SimpleSolver::setCellHeatSource requires an active energy model");
    energy_->setCellHeatSource(heatSource);
}

void SimpleSolver::setVolumetricHeatSink(double gamma, double referenceTemp) {
    if (!energy_) throw std::runtime_error("SimpleSolver::setVolumetricHeatSink requires an active energy model");
    energy_->setVolumetricHeatSink(gamma, referenceTemp);
}

std::vector<double> SimpleSolver::volumetricFlux() const {
    std::vector<double> volFlux(mesh_.faces.size(), 0.0);
    for (std::size_t f = 0; f < mesh_.faces.size(); ++f) {
        const double rho = std::max(faceDensityField_[f], 1.0e-30);
        volFlux[f] = massFlux_[f] / rho;
    }
    return volFlux;
}

std::vector<double> SimpleSolver::effectiveDensityField() const {
    std::vector<double> rho(mesh_.cells.size(), density_);
    if (flowModel_ == FlowModel::Boussinesq && energy_) {
        for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
            rho[c] = density_ * std::max(0.1, 1.0 - thermalExpansion_ * (energy_->temperature()[c] - referenceTemperature_));
        }
    } else {
        rho = densityField_;
    }
    return rho;
}

std::vector<double> SimpleSolver::effectiveEddyViscosity() const {
    std::vector<double> nuT(mesh_.cells.size(), 0.0);
    if (turbulence_) {
        const ScalarField& muT = turbulence_->turbulentViscosity();
        for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
            nuT[c] = muT[c] / std::max(densityField_[c], 1.0e-30);
        }
    }
    return nuT;
}

} // namespace mp
