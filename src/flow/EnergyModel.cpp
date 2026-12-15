#include "flow/EnergyModel.hpp"

#include "fvm/Operators.hpp"
#include "fvm/ScalarTransport.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace mp {

EnergyModel::EnergyModel(const Mesh& mesh, const Config& config, bool compressible)
    : mesh_(mesh), config_(config), compressible_(compressible),
      relaxation_(config.number("energy_relaxation", 0.7)),
      turbulentPrandtl_(config.number("turbulent_prandtl", 0.9)),
      heatSource_(config.number("heat_source", 0.0)),
      volumetricSinkCoeff_(config.number("volumetric_heat_sink", 0.0)),
      volumetricSinkTemp_(config.number("volumetric_heat_sink_temperature",
                                        config.number("reference_temperature", 300.0))),
      cellHeatSource_(mesh.cells.size(), 0.0),
      viscousDissipation_(config.boolean("viscous_dissipation", compressible)),
      linearRelativeTolerance_(config.number("linear_tolerance", 1.0e-9)),
      linearAbsoluteTolerance_(config.number("linear_absolute_tolerance", 1.0e-12)),
      maximumLinearIterations_(config.integer("maximum_linear_iterations", 1000)),
      timeDerivative_(config.get("time_scheme", "steady")),
      temperature_("T", mesh, config.number("initial_temperature", config.number("temperature", 300.0))),
      previousTemperature_("previousT", mesh, temperature_[0]),
      oldTemperature_("oldT", mesh, temperature_[0]),
      oldOldTemperature_("oldOldT", mesh, temperature_[0]),
      totalEnthalpy_("H0", mesh), previousEnthalpy_("previousH0", mesh),
      oldEnthalpy_("oldH0", mesh), oldOldEnthalpy_("oldOldH0", mesh),
      kineticEnergy_("K", mesh), diffusivity_(mesh.cells.size(), 0.0), source_(mesh.cells.size(), 0.0),
      additionalFaceFlux_(mesh.faces.size(), 0.0), destruction_(mesh.cells.size(), 0.0),
      constrainedCells_(mesh.cells.size(), 0), constrainedValues_(mesh.cells.size(), 0.0),
      interfaceTemp_(mesh.faces.size(), temperature_[0]), hasInterfaceTemp_(mesh.faces.size(), 0),
      interfaceFlux_(mesh.faces.size(), 0.0), hasInterfaceFlux_(mesh.faces.size(), 0),
      energySystem_(static_cast<int>(mesh.cells.size())) {
    if (relaxation_ <= 0.0 || relaxation_ > 1.0) throw std::runtime_error("energy_relaxation must be in (0, 1]");
    if (!(turbulentPrandtl_ > 0.0)) throw std::runtime_error("turbulent_prandtl must be positive");
    const std::string formulation = lowercase(config.get("energy_formulation", "total_enthalpy"));
    if (formulation == "total_enthalpy" || formulation == "total") {
        includeFormationEnthalpy_ = true;
    } else if (formulation == "sensible_enthalpy" || formulation == "sensible") {
        includeFormationEnthalpy_ = false;
    } else {
        throw std::runtime_error("Unknown energy_formulation: " + formulation);
    }
    applyInitialRegions();
    for (double value : temperature_.values()) {
        if (!(value > 0.0) || !std::isfinite(value)) throw std::runtime_error("initial_temperature must be positive");
    }
    for (const BoundaryPatch& patch : mesh.patches) boundaries_.push_back(readBoundary(patch.name));
}

void EnergyModel::applyInitialRegions() {
    if (!config_.has("ignition_temperature")) return;
    const double ignitedTemp = config_.number("ignition_temperature", 300.0);
    if (!(ignitedTemp > 0.0) || !std::isfinite(ignitedTemp)) {
        throw std::runtime_error("ignition_temperature must be positive");
    }
    if (config_.has("ignition_box")) {
        std::istringstream input(config_.require("ignition_box"));
        double xMin = 0.0, yMin = 0.0, xMax = 0.0, yMax = 0.0;
        input >> xMin >> yMin >> xMax >> yMax;
        if (!input || !(xMax >= xMin) || !(yMax >= yMin)) {
            throw std::runtime_error("Invalid ignition_box: expected xMin yMin xMax yMax");
        }
        for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
            const Vector2& c = mesh_.cells[cell].centre;
            if (c.x >= xMin && c.x <= xMax && c.y >= yMin && c.y <= yMax) {
                temperature_[cell] = ignitedTemp;
            }
        }
        return;
    }
    if (config_.has("ignition_x")) {
        const double x0 = config_.number("ignition_x", 0.0);
        const double width = config_.number("ignition_width", 0.0);
        for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
            const double x = mesh_.cells[cell].centre.x;
            const double weight = width > 0.0 ? 0.5 * (1.0 + std::tanh((x - x0) / width)) : (x >= x0 ? 1.0 : 0.0);
            temperature_[cell] = (1.0 - weight) * temperature_[cell] + weight * ignitedTemp;
        }
    }
}

EnergyBoundaryCondition EnergyModel::readBoundary(const std::string& patch) const {
    const std::string key = "boundary." + patch + ".temperature";
    std::istringstream input(config_.require(key));
    std::string typeName;
    input >> typeName;
    const std::string type = lowercase(typeName);
    EnergyBoundaryCondition condition;
    if (type == "fixedvalue") {
        condition.type = EnergyBoundaryType::FixedValue;
        input >> condition.value;
        if (!(condition.value > 0.0)) throw std::runtime_error("Fixed temperature must be positive for " + key);
    } else if (type == "totaltemperature" || type == "stagnationtemperature" ||
               type == "total" || type == "stagnation") {
        if (!compressible_) {
            throw std::runtime_error("totalTemperature boundary requires compressible flow for " + key);
        }
        condition.type = EnergyBoundaryType::TotalTemperature;
        input >> condition.value;
        if (!(condition.value > 0.0)) throw std::runtime_error("Total temperature must be positive for " + key);
    } else if (type == "zerogradient" || type == "adiabatic" || type == "coupled" || type == "interface") {
        condition.type = EnergyBoundaryType::ZeroGradient;
        condition.value = 0.0;
    } else if (type == "fixedheatflux" || type == "heatflux") {
        condition.type = EnergyBoundaryType::FixedHeatFlux;
        input >> condition.value;
    } else {
        throw std::runtime_error("Unknown temperature boundary condition for " + key);
    }
    if (!input || !(input >> std::ws).eof()) throw std::runtime_error("Invalid temperature boundary data for " + key);
    return condition;
}

void EnergyModel::initialize(const VectorField& velocity, const std::vector<double>& heatCapacity,
                             const MaterialModel* material, const MultiSpeciesModel* species) {
    if (initialized_) return;
    updateKineticEnergy(velocity);
    const bool mixture = compressible_ && material && species && material->kind() == MaterialKind::IdealGasMixture;
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        if (!(heatCapacity[cell] > 0.0)) throw std::runtime_error("Energy transport requires positive heat capacity");
        if (mixture) {
            totalEnthalpy_[cell] = material->mixtureEnthalpy(
                temperature_[cell], species->cellMassFractions(cell), includeFormationEnthalpy_) + kineticEnergy_[cell];
        } else {
            totalEnthalpy_[cell] = heatCapacity[cell] * temperature_[cell] + kineticEnergy_[cell];
        }
    }
    updateBoundaries(velocity, heatCapacity, material, species);
    previousTemperature_.values() = temperature_.values();
    oldTemperature_.values() = temperature_.values();
    oldOldTemperature_.values() = temperature_.values();
    previousEnthalpy_.values() = totalEnthalpy_.values();
    oldEnthalpy_.values() = totalEnthalpy_.values();
    oldOldEnthalpy_.values() = totalEnthalpy_.values();
    initialized_ = true;
}

void EnergyModel::updateKineticEnergy(const VectorField& velocity) {
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        kineticEnergy_[cell] = 0.5 * normSquared(velocity[cell]);
    }
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        kineticEnergy_.boundary(face) = 0.5 * normSquared(velocity.boundary(face));
        kineticEnergy_.boundaryDirichlet(face) = true;
    }
}

bool EnergyModel::isTotalTemperature(std::size_t faceIndex) const {
    return boundaries_[mesh_.faces[faceIndex].patch].type == EnergyBoundaryType::TotalTemperature;
}

double EnergyModel::boundaryValue(std::size_t faceIndex) const {
    return boundaries_[mesh_.faces[faceIndex].patch].value;
}

void EnergyModel::updateBoundaries(const VectorField& velocity, const std::vector<double>& heatCapacity,
                                   const MaterialModel* material, const MultiSpeciesModel* species) {
    updateKineticEnergy(velocity);
    const bool mixture = compressible_ && material && species && material->kind() == MaterialKind::IdealGasMixture;
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const int owner = mesh_.faces[face].owner;
        if (hasInterfaceTemp_[face]) {
            temperature_.boundaryDirichlet(face) = true;
            temperature_.boundary(face) = interfaceTemp_[face];
            if (compressible_) {
                if (mixture) {
                    const std::vector<double> yFace = species->boundaryMassFractions(face);
                    totalEnthalpy_.boundary(face) = material->mixtureEnthalpy(
                        temperature_.boundary(face), yFace, includeFormationEnthalpy_) + kineticEnergy_.boundary(face);
                } else {
                    totalEnthalpy_.boundary(face) = heatCapacity[owner] * temperature_.boundary(face) +
                        kineticEnergy_.boundary(face);
                }
                totalEnthalpy_.boundaryDirichlet(face) = true;
            }
            continue;
        }
        if (hasInterfaceFlux_[face]) {
            temperature_.boundaryDirichlet(face) = false;
            temperature_.boundary(face) = temperature_[owner];
            if (compressible_) {
                if (mixture) {
                    const std::vector<double> yFace = species->boundaryMassFractions(face);
                    totalEnthalpy_.boundary(face) = material->mixtureEnthalpy(
                        temperature_.boundary(face), yFace, includeFormationEnthalpy_) + kineticEnergy_.boundary(face);
                } else {
                    totalEnthalpy_.boundary(face) = heatCapacity[owner] * temperature_.boundary(face) +
                        kineticEnergy_.boundary(face);
                }
                totalEnthalpy_.boundaryDirichlet(face) = false;
            }
            continue;
        }
        const EnergyBoundaryCondition& condition = boundaries_[mesh_.faces[face].patch];
        if (condition.type == EnergyBoundaryType::TotalTemperature) {
            if (mixture) {
                const std::vector<double> yFace = species->boundaryMassFractions(face);
                const double h0 = material->mixtureEnthalpy(condition.value, yFace, includeFormationEnthalpy_);
                const double staticTemperature = material->temperatureFromEnthalpy(
                    h0 - kineticEnergy_.boundary(face), yFace, condition.value, includeFormationEnthalpy_);
                temperature_.boundary(face) = std::max(1.0, staticTemperature);
                temperature_.boundaryDirichlet(face) = true;
                totalEnthalpy_.boundary(face) = h0;
                totalEnthalpy_.boundaryDirichlet(face) = true;
            } else {
                const double staticTemperature = condition.value - kineticEnergy_.boundary(face) / heatCapacity[owner];
                temperature_.boundary(face) = std::max(1.0, staticTemperature);
                temperature_.boundaryDirichlet(face) = true;
                totalEnthalpy_.boundary(face) = heatCapacity[owner] * condition.value;
                totalEnthalpy_.boundaryDirichlet(face) = true;
            }
            continue;
        }
        const bool fixedTemperature = condition.type == EnergyBoundaryType::FixedValue;
        temperature_.boundaryDirichlet(face) = fixedTemperature;
        temperature_.boundary(face) = fixedTemperature ? condition.value : temperature_[owner];
        if (compressible_) {
            if (mixture) {
                const std::vector<double> yFace = species->boundaryMassFractions(face);
                totalEnthalpy_.boundary(face) = material->mixtureEnthalpy(
                    temperature_.boundary(face), yFace, includeFormationEnthalpy_) + kineticEnergy_.boundary(face);
            } else {
                totalEnthalpy_.boundary(face) = heatCapacity[owner] * temperature_.boundary(face) +
                    kineticEnergy_.boundary(face);
            }
            totalEnthalpy_.boundaryDirichlet(face) = fixedTemperature;
        }
    }
}

void EnergyModel::beginIteration() {
    previousTemperature_.values() = temperature_.values();
    previousEnthalpy_.values() = totalEnthalpy_.values();
}

LinearSolveInfo EnergyModel::solve(double dt, bool hasOldOld, const std::vector<double>& massFlux,
                                   const GradientScheme& gradient, const std::vector<double>& density,
                                   const std::vector<double>& oldDensity, const std::vector<double>& oldOldDensity,
                                   const std::vector<double>& viscosity, const std::vector<double>& conductivity,
                                   const std::vector<double>& heatCapacity, const ScalarField* turbulentViscosity,
                                   const VectorField& velocity, const ScalarField& pressure,
                                   const ScalarField& oldPressure, const ScalarField& oldOldPressure,
                                   const Vector2& bodyForce, const MaterialModel* material,
                                   const MultiSpeciesModel* species, const ChemistryModel* chemistry,
                                   const std::vector<double>* oldVolumes,
                                   const std::vector<double>* oldOldVolumes) {
    initialize(velocity, heatCapacity, material, species);
    updateBoundaries(velocity, heatCapacity, material, species);
    const bool mixture = compressible_ && material && species && material->kind() == MaterialKind::IdealGasMixture;
    const auto velocityGradient = compressible_ && viscousDissipation_
        ? gradient.vector(velocity) : std::vector<VectorGradient>{};
    const auto kineticGradient = compressible_
        ? gradient.scalar(kineticEnergy_) : std::vector<ScalarGradient>{};
    const TimeCoefficients time = timeDerivative_.coefficients(dt, hasOldOld);
    std::fill(source_.begin(), source_.end(), 0.0);
    std::fill(destruction_.begin(), destruction_.end(), 0.0);
    std::fill(additionalFaceFlux_.begin(), additionalFaceFlux_.end(), 0.0);
    std::vector<std::array<Vector2, 2>> viscousStress(mesh_.cells.size());
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        const double cp = heatCapacity[cell];
        if (!(cp > 0.0) || !(density[cell] > 0.0) || conductivity[cell] < 0.0) {
            throw std::runtime_error("Energy transport requires positive density and heat capacity, and non-negative conductivity");
        }
        const double eddy = turbulentViscosity ? (*turbulentViscosity)[cell] : 0.0;
        diffusivity_[cell] = conductivity[cell] / cp + eddy / turbulentPrandtl_;
        double energySource = heatSource_ + (cell < cellHeatSource_.size() ? cellHeatSource_[cell] : 0.0);
        if (!compressible_ && volumetricSinkCoeff_ > 0.0) {
            destruction_[cell] = volumetricSinkCoeff_ / cp;
            energySource += volumetricSinkCoeff_ * volumetricSinkTemp_;
        }
        if (chemistry && (!compressible_ || !includeFormationEnthalpy_)) {
            energySource += chemistry->heatReleaseRate()[cell];
        }
        if (compressible_) {
            const double pressureRate = time.current * pressure[cell] - time.previous * oldPressure[cell]
                - time.previousPrevious * oldOldPressure[cell];
            energySource += pressureRate + density[cell] * dot(bodyForce, velocity[cell]);
            if (viscousDissipation_) {
                const VectorGradient& derivatives = velocityGradient[cell];
                const double divergence = derivatives[0].x + derivatives[1].y;
                const double shear = derivatives[0].y + derivatives[1].x;
                viscousStress[cell][0] = viscosity[cell] *
                    Vector2{2.0 * derivatives[0].x - (2.0 / 3.0) * divergence, shear};
                viscousStress[cell][1] = viscosity[cell] *
                    Vector2{shear, 2.0 * derivatives[1].y - (2.0 / 3.0) * divergence};
            }
        }
        source_[cell] = compressible_ ? energySource : energySource / cp;
    }
    for (std::size_t faceIndex = 0; faceIndex < mesh_.internalFaceCount() && compressible_; ++faceIndex) {
        const Face& face = mesh_.faces[faceIndex];
        const int owner = face.owner;
        const int neighbour = face.neighbour;
        const double faceDiffusivity = face.ownerWeight * diffusivity_[owner] +
            (1.0 - face.ownerWeight) * diffusivity_[neighbour];
        const ScalarGradient faceKineticGradient = face.ownerWeight * kineticGradient[owner] +
            (1.0 - face.ownerWeight) * kineticGradient[neighbour];
        double flux = faceDiffusivity * (face.area / face.delta * (kineticEnergy_[neighbour] - kineticEnergy_[owner]) +
            dot(nonOrthogonalVector(mesh_, faceIndex), faceKineticGradient));
        if (mixture) {
            const double faceTemp = face.ownerWeight * temperature_[owner] +
                (1.0 - face.ownerWeight) * temperature_[neighbour];
            const auto& diffusiveFluxes = species->diffusiveFaceFluxes();
            const auto& gradientFluxes = species->gradientFaceFluxes();
            for (std::size_t k = 0; k < species->count(); ++k) {
                const double hk = includeFormationEnthalpy_
                    ? material->speciesEnthalpy(k, faceTemp) : material->speciesSensibleEnthalpy(k, faceTemp);
                flux += hk * (diffusiveFluxes[k][faceIndex] + faceDiffusivity * gradientFluxes[k][faceIndex]);
            }
        }
        if (viscousDissipation_) {
            std::array<Vector2, 2> faceStress;
            for (int row = 0; row < 2; ++row) {
                faceStress[row] = face.ownerWeight * viscousStress[owner][row] +
                    (1.0 - face.ownerWeight) * viscousStress[neighbour][row];
            }
            const Vector2 faceVelocity = interpolate(mesh_, velocity, faceIndex);
            const Vector2 work{dot(faceStress[0], faceVelocity), dot(faceStress[1], faceVelocity)};
            flux -= dot(work, faceVector(mesh_, faceIndex));
        }
        additionalFaceFlux_[faceIndex] = flux;
    }
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const EnergyBoundaryCondition& condition = boundaries_[mesh_.faces[face].patch];
        const int owner = mesh_.faces[face].owner;
        if (hasInterfaceFlux_[face]) {
            source_[owner] += interfaceFlux_[face] * mesh_.faces[face].area / mesh_.cells[owner].volume /
                (compressible_ ? 1.0 : heatCapacity[owner]);
        } else if (!hasInterfaceTemp_[face] && condition.type == EnergyBoundaryType::FixedHeatFlux) {
            source_[owner] += condition.value * mesh_.faces[face].area / mesh_.cells[owner].volume /
                (compressible_ ? 1.0 : heatCapacity[owner]);
        }
        if (!compressible_) continue;
        const bool fixedTemp = hasInterfaceTemp_[face] ||
            condition.type == EnergyBoundaryType::FixedValue ||
            condition.type == EnergyBoundaryType::TotalTemperature;
        if (fixedTemp) {
            additionalFaceFlux_[face] = diffusivity_[owner] *
                (mesh_.faces[face].area / mesh_.faces[face].delta *
                    (kineticEnergy_.boundary(face) - kineticEnergy_[owner]) +
                 dot(nonOrthogonalVector(mesh_, face), kineticGradient[owner]));
        }
        if (mixture) {
            const double faceTemp = temperature_.boundary(face);
            const auto& diffusiveFluxes = species->diffusiveFaceFluxes();
            const auto& gradientFluxes = species->gradientFaceFluxes();
            for (std::size_t k = 0; k < species->count(); ++k) {
                const double hk = includeFormationEnthalpy_
                    ? material->speciesEnthalpy(k, faceTemp) : material->speciesSensibleEnthalpy(k, faceTemp);
                additionalFaceFlux_[face] += hk * (diffusiveFluxes[k][face] +
                    (fixedTemp ? diffusivity_[owner] * gradientFluxes[k][face] : 0.0));
            }
        }
        if (viscousDissipation_ && velocity.boundaryDirichlet(face)) {
            const Vector2 boundaryVelocity = velocity.boundary(face);
            const Vector2 work{dot(viscousStress[owner][0], boundaryVelocity),
                dot(viscousStress[owner][1], boundaryVelocity)};
            additionalFaceFlux_[face] -= dot(work, faceVector(mesh_, face));
        }
    }

    ScalarField& field = compressible_ ? totalEnthalpy_ : temperature_;
    const ScalarField& previous = compressible_ ? previousEnthalpy_ : previousTemperature_;
    const ScalarField& old = compressible_ ? oldEnthalpy_ : oldTemperature_;
    const ScalarField& oldOld = compressible_ ? oldOldEnthalpy_ : oldOldTemperature_;
    ScalarTransportEquation equation{field, previous, old, oldOld,
        massFlux, diffusivity_, source_, destruction_, constrainedCells_, constrainedValues_, 1.0, time,
        compressible_ ? 1.0 : relaxation_, linearRelativeTolerance_, linearAbsoluteTolerance_,
        maximumLinearIterations_, config_.get("energy_ksp", "bcgs"), config_.get("energy_pc", "ilu")};
    equation.gradientLimiter = readGradientLimiter(config_);
    equation.secondOrderConvection = config_.boolean("energy_second_order", true);
    equation.additionalFaceFlux = compressible_ ? &additionalFaceFlux_ : nullptr;
    equation.densityField = &density;
    equation.oldDensityField = &oldDensity;
    equation.oldOldDensityField = &oldOldDensity;
    equation.oldVolumeField = oldVolumes;
    equation.oldOldVolumeField = oldOldVolumes;
    const LinearSolveInfo info = solveScalarTransport(mesh_, gradient, energySystem_, equation);
    change_ = 0.0;
    temperatureLimited_ = false;
    for (std::size_t cell = 0; cell < mesh_.cells.size(); ++cell) {
        if (compressible_) {
            double recovered = 0.0;
            std::vector<double> yCell;
            if (mixture) {
                yCell = species->cellMassFractions(cell);
                recovered = material->temperatureFromEnthalpy(
                    totalEnthalpy_[cell] - kineticEnergy_[cell], yCell, previousTemperature_[cell],
                    includeFormationEnthalpy_);
            } else {
                recovered = (totalEnthalpy_[cell] - kineticEnergy_[cell]) / heatCapacity[cell];
            }
            if (!std::isfinite(recovered)) {
                throw std::runtime_error("Energy equation produced a non-finite temperature");
            }
            double relaxed = previousTemperature_[cell] + relaxation_ * (recovered - previousTemperature_[cell]);
            const double minimumTemperature = std::max(1.0, 0.5 * previousTemperature_[cell]);
            const double maximumTemperature = 1.5 * previousTemperature_[cell];
            const double bounded = std::clamp(relaxed, minimumTemperature, maximumTemperature);
            temperatureLimited_ = temperatureLimited_ || bounded != relaxed;
            relaxed = bounded;
            temperature_[cell] = relaxed;
            if (mixture) {
                totalEnthalpy_[cell] = material->mixtureEnthalpy(relaxed, yCell, includeFormationEnthalpy_) +
                    kineticEnergy_[cell];
            } else {
                totalEnthalpy_[cell] = heatCapacity[cell] * relaxed + kineticEnergy_[cell];
            }
        }
        if (!(temperature_[cell] > 0.0) || !std::isfinite(temperature_[cell])) {
            throw std::runtime_error("Energy equation produced a non-positive or non-finite temperature");
        }
        change_ = std::max(change_, std::abs(temperature_[cell] - previousTemperature_[cell]));
    }
    updateBoundaries(velocity, heatCapacity, material, species);
    linearIterations_ = info.iterations;
    linearResidual_ = info.residual;
    return info;
}

void EnergyModel::updateTimeHistory() {
    oldOldTemperature_.values() = oldTemperature_.values();
    oldTemperature_.values() = temperature_.values();
    oldOldEnthalpy_.values() = oldEnthalpy_.values();
    oldEnthalpy_.values() = totalEnthalpy_.values();
}

void EnergyModel::setInterfaceTemperature(int patchIndex, const std::vector<double>& faceTemperatures) {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    if (faceTemperatures.size() != patchFaces.size()) {
        throw std::runtime_error("EnergyModel::setInterfaceTemperature size mismatch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        interfaceTemp_[patchFaces[i]] = faceTemperatures[i];
        hasInterfaceTemp_[patchFaces[i]] = 1;
        hasInterfaceFlux_[patchFaces[i]] = 0;
    }
}

void EnergyModel::setInterfaceHeatFlux(int patchIndex, const std::vector<double>& inwardHeatFlux) {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    if (inwardHeatFlux.size() != patchFaces.size()) {
        throw std::runtime_error("EnergyModel::setInterfaceHeatFlux size mismatch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        interfaceFlux_[patchFaces[i]] = inwardHeatFlux[i];
        hasInterfaceFlux_[patchFaces[i]] = 1;
        hasInterfaceTemp_[patchFaces[i]] = 0;
    }
}

void EnergyModel::clearInterfaceOverrides() {
    std::fill(hasInterfaceTemp_.begin(), hasInterfaceTemp_.end(), 0);
    std::fill(hasInterfaceFlux_.begin(), hasInterfaceFlux_.end(), 0);
}

void EnergyModel::setCellHeatSource(const std::vector<double>& heatSource) {
    if (heatSource.size() != mesh_.cells.size()) {
        throw std::runtime_error("EnergyModel::setCellHeatSource size mismatch");
    }
    cellHeatSource_ = heatSource;
}

void EnergyModel::setVolumetricHeatSink(double gamma, double referenceTemp) {
    if (gamma < 0.0) throw std::runtime_error("Volumetric heat sink coefficient must be non-negative");
    volumetricSinkCoeff_ = gamma;
    volumetricSinkTemp_ = referenceTemp;
}

void EnergyModel::saveState() {
    savedTemp_ = temperature_.values();
    savedOldTemp_ = oldTemperature_.values();
    savedOldOldTemp_ = oldOldTemperature_.values();
    savedEnthalpy_ = totalEnthalpy_.values();
    savedOldEnthalpy_ = oldEnthalpy_.values();
    savedOldOldEnthalpy_ = oldOldEnthalpy_.values();
}

void EnergyModel::restoreState() {
    temperature_.values() = savedTemp_;
    oldTemperature_.values() = savedOldTemp_;
    oldOldTemperature_.values() = savedOldOldTemp_;
    totalEnthalpy_.values() = savedEnthalpy_;
    oldEnthalpy_.values() = savedOldEnthalpy_;
    oldOldEnthalpy_.values() = savedOldOldEnthalpy_;
}

} // namespace mp
