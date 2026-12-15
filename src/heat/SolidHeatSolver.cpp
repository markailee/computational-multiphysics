#include "heat/SolidHeatSolver.hpp"

#include "fvm/Operators.hpp"
#include "fvm/ScalarTransport.hpp"
#include "fvm/TecplotWriter.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace mp {

SolidHeatSolver::SolidHeatSolver(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory)
    : mesh_(mesh), config_(config), caseDirectory_(std::move(caseDirectory)),
      density_(config.number("density", 1.0)),
      heatCapacity_(config.number("heat_capacity", config.number("specific_heat", 1.0))),
      conductivity_(config.number("conductivity", config.number("thermal_conductivity", 1.0))),
      heatSource_(config.number("heat_source", 0.0)),
      cellConductivity_(mesh.cells.size(), conductivity_),
      cellHeatSource_(mesh.cells.size(), 0.0),
      relaxation_(config.number("temperature_relaxation", 0.95)),
      tolerance_(config.number("tolerance", 1.0e-9)),
      linearRelativeTolerance_(config.number("linear_tolerance", 1.0e-10)),
      linearAbsoluteTolerance_(config.number("linear_absolute_tolerance", 1.0e-13)),
      maximumLinearIterations_(config.integer("maximum_linear_iterations", 1000)),
      timeDerivative_(config.get("time_scheme", "steady")),
      gradient_(makeGradientScheme(config.get("gradient", "least_squares"))),
      temperature_("T", mesh, config.number("initial_temperature", config.number("temperature", 300.0))),
      previousTemperature_("previousT", mesh, temperature_[0]),
      oldTemperature_("oldT", mesh, temperature_[0]),
      oldOldTemperature_("oldOldT", mesh, temperature_[0]),
      interfaceTemp_(mesh.faces.size(), temperature_[0]),
      hasInterfaceTemp_(mesh.faces.size(), 0),
      interfaceFlux_(mesh.faces.size(), 0.0),
      hasInterfaceFlux_(mesh.faces.size(), 0),
      system_(static_cast<int>(mesh.cells.size())) {
    if (!(density_ > 0.0) || !(heatCapacity_ > 0.0) || !(conductivity_ > 0.0)) {
        throw std::runtime_error("Solid heat solver requires positive density, heat_capacity, and conductivity");
    }
    if (relaxation_ <= 0.0 || relaxation_ > 1.0) {
        throw std::runtime_error("Solid heat relaxation must be in (0, 1]");
    }
    for (const BoundaryPatch& patch : mesh.patches) {
        boundaries_.push_back(readBoundary(patch.name));
    }
    // Optional sub-region thermal conductivity overrides (e.g., cladding layer in a fuel-cladding slab)
    if (config.has("regions")) {
        std::istringstream rstream(config.get("regions", ""));
        std::string rname;
        while (rstream >> rname) {
            const std::string pfx = "region." + rname + ".";
            if (!config.has(pfx + "bounds") || !config.has(pfx + "conductivity")) continue;
            std::istringstream bstream(config.require(pfx + "bounds"));
            double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
            bstream >> x0 >> x1 >> y0 >> y1;
            const double rk = config.number(pfx + "conductivity", conductivity_);
            if (!(rk > 0.0)) throw std::runtime_error("Region solid conductivity must be positive");
            for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
                const Vector2& pt = mesh.cells[c].centre;
                if (pt.x >= x0 - 1.0e-12 && pt.x <= x1 + 1.0e-12 &&
                    pt.y >= y0 - 1.0e-12 && pt.y <= y1 + 1.0e-12) {
                    cellConductivity_[c] = rk;
                }
            }
        }
    }
}

SolidHeatBoundaryCondition SolidHeatSolver::readBoundary(const std::string& patch) const {
    const std::string key = "boundary." + patch + ".temperature";
    std::istringstream input(config_.require(key));
    std::string typeName;
    input >> typeName;
    const std::string type = lowercase(typeName);
    SolidHeatBoundaryCondition condition;
    if (type == "fixedvalue") {
        condition.type = SolidHeatBoundaryType::FixedValue;
        if (!(input >> condition.value)) throw std::runtime_error("Invalid fixedValue temperature on " + patch);
    } else if (type == "zerogradient" || type == "adiabatic" || type == "coupled" || type == "interface") {
        condition.type = SolidHeatBoundaryType::ZeroGradient;
        condition.value = 0.0;
    } else if (type == "fixedheatflux" || type == "heatflux") {
        condition.type = SolidHeatBoundaryType::FixedHeatFlux;
        if (!(input >> condition.value)) throw std::runtime_error("Invalid fixedHeatFlux on " + patch);
    } else if (type == "convection" || type == "robin") {
        condition.type = SolidHeatBoundaryType::Convection;
        if (!(input >> condition.coefficient >> condition.value) || condition.coefficient < 0.0) {
            throw std::runtime_error("Convection boundary requires h >= 0 and T_inf on " + patch);
        }
    } else {
        throw std::runtime_error("Unknown solid temperature boundary '" + type + "' on " + patch);
    }
    return condition;
}

void SolidHeatSolver::updateBoundaries() {
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const int owner = mesh_.faces[face].owner;
        if (hasInterfaceTemp_[face]) {
            temperature_.boundaryDirichlet(face) = true;
            temperature_.boundary(face) = interfaceTemp_[face];
            continue;
        }
        if (hasInterfaceFlux_[face]) {
            temperature_.boundaryDirichlet(face) = false;
            temperature_.boundary(face) = temperature_[owner] +
                interfaceFlux_[face] * mesh_.faces[face].delta / cellConductivity_[owner];
            continue;
        }
        const SolidHeatBoundaryCondition& cond = boundaries_[mesh_.faces[face].patch];
        if (cond.type == SolidHeatBoundaryType::FixedValue) {
            temperature_.boundaryDirichlet(face) = true;
            temperature_.boundary(face) = cond.value;
        } else if (cond.type == SolidHeatBoundaryType::Convection) {
            const double hFace = cellConductivity_[owner] / mesh_.faces[face].delta;
            const double tFace = (hFace * temperature_[owner] + cond.coefficient * cond.value) /
                (hFace + cond.coefficient);
            temperature_.boundaryDirichlet(face) = false;
            temperature_.boundary(face) = tFace;
        } else if (cond.type == SolidHeatBoundaryType::FixedHeatFlux) {
            temperature_.boundaryDirichlet(face) = false;
            temperature_.boundary(face) = temperature_[owner] +
                cond.value * mesh_.faces[face].delta / cellConductivity_[owner];
        } else {
            temperature_.boundaryDirichlet(face) = false;
            temperature_.boundary(face) = temperature_[owner];
        }
    }
}

void SolidHeatSolver::initialize() {
    if (initialized_) return;
    updateBoundaries();
    previousTemperature_.values() = temperature_.values();
    oldTemperature_.values() = temperature_.values();
    oldOldTemperature_.values() = temperature_.values();
    initialized_ = true;
}

double SolidHeatSolver::solveIteration(double dt) {
    initialize();
    previousTemperature_.values() = temperature_.values();
    updateBoundaries();

    const std::size_t nCells = mesh_.cells.size();
    const TimeCoefficients time = timeDerivative_.coefficients(dt, hasOldOld_);
    const std::vector<double> zeroMassFlux(mesh_.faces.size(), 0.0);
    std::vector<double> diffusivity(nCells, 0.0);
    std::vector<double> source(nCells, 0.0);
    for (std::size_t c = 0; c < nCells; ++c) {
        diffusivity[c] = cellConductivity_[c] / heatCapacity_;
        source[c] = (heatSource_ + cellHeatSource_[c]) / heatCapacity_;
    }
    const std::vector<double> destruction(nCells, 0.0);
    const std::vector<char> constrainedCells(nCells, 0);
    const std::vector<double> constrainedValues(nCells, 0.0);

    std::vector<double> robinCoeff(mesh_.faces.size(), 0.0);
    std::vector<double> robinAmb(mesh_.faces.size(), 0.0);
    bool hasRobin = false;
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const int owner = mesh_.faces[face].owner;
        if (hasInterfaceTemp_[face]) continue;
        if (hasInterfaceFlux_[face]) {
            source[owner] += interfaceFlux_[face] * mesh_.faces[face].area /
                (mesh_.cells[owner].volume * heatCapacity_);
            continue;
        }
        const SolidHeatBoundaryCondition& cond = boundaries_[mesh_.faces[face].patch];
        if (cond.type == SolidHeatBoundaryType::FixedHeatFlux) {
            source[owner] += cond.value * mesh_.faces[face].area /
                (mesh_.cells[owner].volume * heatCapacity_);
        } else if (cond.type == SolidHeatBoundaryType::Convection && cond.coefficient > 0.0) {
            robinCoeff[face] = cond.coefficient / heatCapacity_;
            robinAmb[face] = cond.value;
            hasRobin = true;
        }
    }

    ScalarTransportEquation eq{temperature_, previousTemperature_, oldTemperature_, oldOldTemperature_,
        zeroMassFlux, diffusivity, source, destruction, constrainedCells, constrainedValues,
        density_, time, relaxation_, linearRelativeTolerance_, linearAbsoluteTolerance_,
        maximumLinearIterations_, config_.get("heat_ksp", "bcgs"), config_.get("heat_pc", "ilu")};
    eq.secondOrderConvection = false;
    eq.harmonicDiffusivity = true;
    if (hasRobin) {
        eq.robinCoefficient = &robinCoeff;
        eq.robinAmbient = &robinAmb;
    }
    solveScalarTransport(mesh_, *gradient_, system_, eq);
    updateBoundaries();

    double maxDiff = 0.0;
    for (std::size_t c = 0; c < nCells; ++c) {
        maxDiff = std::max(maxDiff, std::abs(temperature_[c] - previousTemperature_[c]));
    }
    lastChange_ = maxDiff;
    return maxDiff;
}

void SolidHeatSolver::solveSteadyStep(int maxIterations) {
    initialize();
    for (int iter = 1; iter <= maxIterations; ++iter) {
        if (solveIteration(0.0) < tolerance_) break;
    }
}

void SolidHeatSolver::advanceCoupledStep(double dt, int maxIterations) {
    if (timeDerivative_.isSteady()) {
        throw std::runtime_error("SolidHeatSolver::advanceCoupledStep requires a transient time_scheme (euler or bdf2)");
    }
    initialize();
    for (int iter = 1; iter <= maxIterations; ++iter) {
        if (solveIteration(dt) < tolerance_) break;
    }
}

void SolidHeatSolver::advance(double dt) {
    if (timeDerivative_.isSteady()) {
        throw std::runtime_error("SolidHeatSolver::advance requires a transient time_scheme (euler or bdf2)");
    }
    advanceCoupledStep(dt, config_.integer("maximum_iterations", 50));
    commitTimeStep(dt);
}

void SolidHeatSolver::saveState() {
    savedTemp_ = temperature_.values();
    savedOldTemp_ = oldTemperature_.values();
    savedOldOldTemp_ = oldOldTemperature_.values();
    savedTime_ = currentTime_;
    savedHasOldOld_ = hasOldOld_;
}

void SolidHeatSolver::restoreState() {
    if (savedTemp_.empty()) return;
    temperature_.values() = savedTemp_;
    oldTemperature_.values() = savedOldTemp_;
    oldOldTemperature_.values() = savedOldOldTemp_;
    currentTime_ = savedTime_;
    hasOldOld_ = savedHasOldOld_;
    updateBoundaries();
}

void SolidHeatSolver::commitTimeStep(double dt) {
    currentTime_ += dt;
    oldOldTemperature_.values() = oldTemperature_.values();
    oldTemperature_.values() = temperature_.values();
    hasOldOld_ = true;
}

void SolidHeatSolver::updateMeshGeometry() {
    gradient_ = makeGradientScheme(config_.get("gradient", "least_squares"));
    updateBoundaries();
}

void SolidHeatSolver::setInterfaceTemperature(int patchIndex, const std::vector<double>& faceTemperatures) {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    if (faceTemperatures.size() != patchFaces.size()) {
        throw std::runtime_error("SolidHeatSolver::setInterfaceTemperature size mismatch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        interfaceTemp_[patchFaces[i]] = faceTemperatures[i];
        hasInterfaceTemp_[patchFaces[i]] = 1;
        hasInterfaceFlux_[patchFaces[i]] = 0;
    }
}

void SolidHeatSolver::setInterfaceHeatFlux(int patchIndex, const std::vector<double>& inwardHeatFlux) {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    if (inwardHeatFlux.size() != patchFaces.size()) {
        throw std::runtime_error("SolidHeatSolver::setInterfaceHeatFlux size mismatch");
    }
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        interfaceFlux_[patchFaces[i]] = inwardHeatFlux[i];
        hasInterfaceFlux_[patchFaces[i]] = 1;
        hasInterfaceTemp_[patchFaces[i]] = 0;
    }
}

void SolidHeatSolver::clearInterfaceOverrides() {
    std::fill(hasInterfaceTemp_.begin(), hasInterfaceTemp_.end(), 0);
    std::fill(hasInterfaceFlux_.begin(), hasInterfaceFlux_.end(), 0);
}

void SolidHeatSolver::setCellHeatSource(const std::vector<double>& heatSource) {
    if (heatSource.size() != mesh_.cells.size()) {
        throw std::runtime_error("SolidHeatSolver::setCellHeatSource size mismatch");
    }
    cellHeatSource_ = heatSource;
}

void SolidHeatSolver::setCellConductivity(const std::vector<double>& conductivity) {
    if (conductivity.size() != mesh_.cells.size()) {
        throw std::runtime_error("SolidHeatSolver::setCellConductivity size mismatch");
    }
    for (double k : conductivity) {
        if (!(k > 0.0) || !std::isfinite(k)) {
            throw std::runtime_error("SolidHeatSolver::setCellConductivity requires positive finite values");
        }
    }
    cellConductivity_ = conductivity;
}

double SolidHeatSolver::totalHeatSource() const {
    double sum = 0.0;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        sum += mesh_.cells[c].volume * (heatSource_ + cellHeatSource_[c]);
    }
    return sum;
}

std::vector<double> SolidHeatSolver::boundaryCellTemperatures(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    const auto gradT = gradient_->scalar(temperature_);
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const int faceIdx = patchFaces[i];
        const Face& f = mesh_.faces[faceIdx];
        // Orthogonalized effective cell temperature so h_s * (T_eff - T_face) == boundaryHeatFluxes identically
        const double nonOrth = dot(nonOrthogonalVector(mesh_, faceIdx), gradT[f.owner]) / f.area;
        result[i] = temperature_[f.owner] - f.delta * nonOrth;
    }
    return result;
}

std::vector<double> SolidHeatSolver::boundaryFaceTemperatures(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        result[i] = temperature_.boundary(patchFaces[i]);
    }
    return result;
}

std::vector<double> SolidHeatSolver::boundaryConductances(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const Face& f = mesh_.faces[patchFaces[i]];
        result[i] = cellConductivity_[f.owner] / f.delta;
    }
    return result;
}

std::vector<double> SolidHeatSolver::boundaryHeatFluxes(int patchIndex) const {
    const auto& patchFaces = mesh_.patches.at(patchIndex).faces;
    std::vector<double> result(patchFaces.size());
    const auto gradT = gradient_->scalar(temperature_);
    for (std::size_t i = 0; i < patchFaces.size(); ++i) {
        const int faceIdx = patchFaces[i];
        const Face& f = mesh_.faces[faceIdx];
        const double nonOrth = dot(nonOrthogonalVector(mesh_, faceIdx), gradT[f.owner]) / f.area;
        result[i] = cellConductivity_[f.owner] *
            ((temperature_[f.owner] - temperature_.boundary(faceIdx)) / f.delta - nonOrth);
    }
    return result;
}

std::vector<double> SolidHeatSolver::nodalTemperature() const {
    const std::size_t nNodes = mesh_.nodes.size();
    std::vector<double> sum(nNodes, 0.0);
    std::vector<double> weight(nNodes, 0.0);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        const Cell& cell = mesh_.cells[c];
        for (int node : cell.nodes) {
            const double w = 1.0 / std::max(norm(mesh_.nodes[node] - cell.centre), 1.0e-12);
            sum[node] += w * temperature_[c];
            weight[node] += w;
        }
    }
    std::vector<double> result(nNodes, 0.0);
    for (std::size_t n = 0; n < nNodes; ++n) {
        result[n] = weight[n] > 0.0 ? sum[n] / weight[n] : temperature_[0];
    }
    // Use boundary face temperatures on all boundary faces (Dirichlet/interface takes precedence at corners)
    std::vector<double> dSum(nNodes, 0.0), dWeight(nNodes, 0.0);
    std::vector<double> bSum(nNodes, 0.0), bWeight(nNodes, 0.0);
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const Face& f = mesh_.faces[face];
        const double val = temperature_.boundary(face);
        const bool isDir = temperature_.boundaryDirichlet(face) || hasInterfaceTemp_[face];
        for (int node : {f.node0, f.node1}) {
            if (isDir) {
                dSum[node] += f.area * val;
                dWeight[node] += f.area;
            } else {
                bSum[node] += f.area * val;
                bWeight[node] += f.area;
            }
        }
    }
    for (std::size_t n = 0; n < nNodes; ++n) {
        if (dWeight[n] > 0.0) result[n] = dSum[n] / dWeight[n];
        else if (bWeight[n] > 0.0) result[n] = bSum[n] / bWeight[n];
    }
    return result;
}

void SolidHeatSolver::write(const std::filesystem::path& file) const {
    std::map<std::string, const ScalarField*> scalars{{"T", &temperature_}};
    writeTecplot(file, mesh_, scalars, {}, name(), currentTime_);
}

void SolidHeatSolver::run() {
    initialize();
    const std::filesystem::path output = config_.get("output", "results/solid_heat.plt");
    const std::filesystem::path fullOutput = output.is_absolute() ? output : caseDirectory_ / output;
    if (timeDerivative_.isSteady()) {
        solveSteadyStep(config_.integer("maximum_iterations", 500));
        write(fullOutput);
        return;
    }
    const double endTime = config_.number("end_time", 1.0);
    const double dt = config_.number("dt", 0.01);
    if (!(endTime > 0.0) || !(dt > 0.0)) {
        throw std::runtime_error("Transient SolidHeatSolver requires positive end_time and dt");
    }
    const int steps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
    const double stepDt = endTime / steps;
    for (int s = 1; s <= steps; ++s) {
        advance(stepDt);
    }
    write(fullOutput);
}

} // namespace mp
