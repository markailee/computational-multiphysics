#include "flow/multiphase/MultiphaseModel.hpp"

#include "flow/multiphase/AlgebraicSlipModel.hpp"
#include "flow/multiphase/DpmModel.hpp"
#include "flow/multiphase/EulerEulerModel.hpp"
#include "flow/multiphase/VofModel.hpp"
#include "fvm/Operators.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace mp {
namespace {

constexpr double kPi = 3.14159265358979323846;

double schillerNaumannFactor(double reynolds) {
    if (reynolds <= 1.0e-12) return 1.0;
    if (reynolds < 1000.0) return 1.0 + 0.15 * std::pow(reynolds, 0.687);
    return 0.44 * reynolds / 24.0;
}

void readAlphaBoundaries(const Mesh& mesh, const Config& config, const std::string& fieldKey,
                         std::vector<bool>& dirichlet, std::vector<double>& values) {
    dirichlet.assign(mesh.patches.size(), false);
    values.assign(mesh.patches.size(), 0.0);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const std::string key = "boundary." + mesh.patches[p].name + "." + fieldKey;
        if (!config.has(key)) continue;
        std::istringstream ss(config.require(key));
        std::string kind;
        ss >> kind;
        kind = lowercase(kind);
        if (kind == "fixedvalue" || kind == "dirichlet") {
            double val = 0.0;
            if (!(ss >> val)) throw std::runtime_error("Invalid fixedValue for " + key);
            dirichlet[p] = true;
            values[p] = std::clamp(val, 0.0, 1.0);
        } else if (kind == "zerogradient" || kind == "neumann" || kind == "wall") {
            dirichlet[p] = false;
        } else {
            throw std::runtime_error("Unknown multiphase boundary condition for " + key + ": " + kind);
        }
    }
}

void applyAlphaRegions(const Mesh& mesh, const Config& config, ScalarField& field) {
    if (!config.has("alpha_regions")) return;
    std::istringstream rstream(config.require("alpha_regions"));
    std::string name;
    while (rstream >> name) {
        const std::string pfx = "alpha_region." + name + ".";
        const double val = std::clamp(config.number(pfx + "value", 1.0), 0.0, 1.0);
        if (config.has(pfx + "box")) {
            std::istringstream bs(config.require(pfx + "box"));
            double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
            if (!(bs >> x0 >> x1 >> y0 >> y1)) throw std::runtime_error("Invalid box in " + pfx + "box");
            for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
                const Vector2& pt = mesh.cells[c].centre;
                if (pt.x >= x0 - 1.0e-12 && pt.x <= x1 + 1.0e-12 &&
                    pt.y >= y0 - 1.0e-12 && pt.y <= y1 + 1.0e-12) {
                    field[c] = val;
                }
            }
        } else if (config.has(pfx + "circle")) {
            std::istringstream cs(config.require(pfx + "circle"));
            double cx = 0.0, cy = 0.0, r = 0.0;
            if (!(cs >> cx >> cy >> r) || !(r > 0.0)) throw std::runtime_error("Invalid circle in " + pfx + "circle");
            const Vector2 center{cx, cy};
            for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
                const Cell& cell = mesh.cells[c];
                // Sub-cell sampling for smooth, accurate circular volume fraction initialization
                const double h = std::sqrt(cell.volume);
                const double dist = norm(cell.centre - center);
                if (dist <= r - 1.5 * h) {
                    field[c] = val;
                } else if (dist >= r + 1.5 * h) {
                    continue;
                } else {
                    const int nSub = 8;
                    int inside = 0;
                    const int total = nSub * nSub;
                    if (cell.nodes.size() == 4) {
                        const Vector2& p0 = mesh.nodes[cell.nodes[0]];
                        const Vector2& p1 = mesh.nodes[cell.nodes[1]];
                        const Vector2& p2 = mesh.nodes[cell.nodes[2]];
                        const Vector2& p3 = mesh.nodes[cell.nodes[3]];
                        for (int i = 0; i < nSub; ++i) {
                            const double u = (i + 0.5) / nSub;
                            for (int j = 0; j < nSub; ++j) {
                                const double v = (j + 0.5) / nSub;
                                const Vector2 pt = (1.0 - u) * (1.0 - v) * p0 + u * (1.0 - v) * p1 +
                                                   u * v * p2 + (1.0 - u) * v * p3;
                                if (norm(pt - center) <= r) ++inside;
                            }
                        }
                    } else {
                        const Vector2& p0 = mesh.nodes[cell.nodes[0]];
                        const Vector2& p1 = mesh.nodes[cell.nodes[1]];
                        const Vector2& p2 = mesh.nodes[cell.nodes[2]];
                        for (int i = 0; i < nSub; ++i) {
                            for (int j = 0; j < nSub; ++j) {
                                double u = (i + 0.5) / nSub;
                                double v = (j + 0.5) / nSub;
                                if (u + v > 1.0) { u = 1.0 - u; v = 1.0 - v; }
                                const Vector2 pt = (1.0 - u - v) * p0 + u * p1 + v * p2;
                                if (norm(pt - center) <= r) ++inside;
                            }
                        }
                    }
                    const double frac = static_cast<double>(inside) / static_cast<double>(total);
                    field[c] = field[c] * (1.0 - frac) + val * frac;
                }
            }
        }
    }
}

void requireTwoPhaseMaterial(const MaterialModel& material, const std::string& modelName) {
    if (material.kind() != MaterialKind::VolumeFractionMixture || material.phaseCount() < 2) {
        throw std::runtime_error("Multiphase model '" + modelName +
            "' requires material_model = volume_fraction with at least 2 phases");
    }
}

} // namespace

// Base defaults
void MultiphaseModel::updateProperties(MaterialModel&, std::vector<double>&, std::vector<double>&) const {}
Vector2 MultiphaseModel::momentumSource(std::size_t) const { return {}; }
double MultiphaseModel::faceBodyForceJump(std::size_t) const { return 0.0; }
void MultiphaseModel::saveState() {}
void MultiphaseModel::restoreState() {}
void MultiphaseModel::appendOutputFields(std::map<std::string, const ScalarField*>&,
                                         std::map<std::string, const VectorField*>&) const {}

// ============================================================================
// 1. VOF Model (CICSAM compressive advection + Brackbill CSF surface tension)
// ============================================================================
VofModel::VofModel(const Mesh& mesh, const Config& config)
    : mesh_(mesh), config_(config),
      surfaceTensionCoeff_(config.number("surface_tension", 0.0)),
      cicsamK_(config.number("cicsam_k", 1.0)),
      curvatureSmoothingPasses_(config.integer("vof_smoothing_passes", 2)),
      maxCourantSubstep_(config.number("vof_max_courant", 0.25)),
      alpha_("alpha", mesh, std::clamp(config.number("initial_alpha", 0.0), 0.0, 1.0)),
      alphaSecondary_("alpha_secondary", mesh, 1.0 - alpha_[0]),
      previousAlpha_("prev_alpha", mesh, alpha_[0]),
      oldAlpha_("old_alpha", mesh, alpha_[0]),
      curvature_("kappa", mesh, 0.0),
      surfaceTension_("F_sigma", mesh),
      densityField_("rho_vof", mesh, 1.0),
      viscosityField_("mu_vof", mesh, 1.0) {
    readAlphaBoundaries(mesh_, config_, "alpha", boundaryDirichlet_, boundaryValues_);
}

void VofModel::applyInitialRegions() {
    applyAlphaRegions(mesh_, config_, alpha_);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        alpha_[c] = std::clamp(alpha_[c], 0.0, 1.0);
        alphaSecondary_[c] = 1.0 - alpha_[c];
    }
}

void VofModel::updateBoundaries(ScalarField& field) const {
    for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
        const Face& face = mesh_.faces[f];
        if (boundaryDirichlet_[face.patch]) {
            field.boundary(f) = boundaryValues_[face.patch];
            field.boundaryDirichlet(f) = true;
        } else {
            field.boundary(f) = field[face.owner];
            field.boundaryDirichlet(f) = false;
        }
    }
}

void VofModel::initialize(MaterialModel& material) {
    if (initialized_) return;
    requireTwoPhaseMaterial(material, name());
    applyInitialRegions();
    updateBoundaries(alpha_);
    previousAlpha_.values() = alpha_.values();
    oldAlpha_.values() = alpha_.values();
    std::vector<double> rho(mesh_.cells.size()), mu(mesh_.cells.size());
    updateProperties(material, rho, mu);
    densityField_.values() = rho;
    viscosityField_.values() = mu;
    const auto grad = makeGradientScheme(config_.get("gradient", "least_squares"));
    computeSurfaceTension(*grad);
    initialized_ = true;
}

void VofModel::beginOuterIteration() {
    previousAlpha_.values() = alpha_.values();
}

void VofModel::computeSurfaceTension(const GradientScheme& gradient) {
    const std::size_t nCells = mesh_.cells.size();
    std::fill(curvature_.values().begin(), curvature_.values().end(), 0.0);
    std::fill(surfaceTension_.values().begin(), surfaceTension_.values().end(), Vector2{});
    if (!(surfaceTensionCoeff_ > 0.0)) return;

    // Smooth alpha for accurate normal & curvature computation (reduces parasitic currents)
    ScalarField smooth("alpha_smooth", mesh_);
    smooth.values() = alpha_.values();
    updateBoundaries(smooth);
    for (int pass = 0; pass < curvatureSmoothingPasses_; ++pass) {
        std::vector<double> next(nCells, 0.0);
        std::vector<double> wSum(nCells, 0.0);
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            const double fVal = face.ownerWeight * smooth[face.owner] +
                (1.0 - face.ownerWeight) * smooth[face.neighbour];
            next[face.owner] += face.area * fVal;
            wSum[face.owner] += face.area;
            next[face.neighbour] += face.area * fVal;
            wSum[face.neighbour] += face.area;
        }
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            const Face& face = mesh_.faces[f];
            next[face.owner] += face.area * smooth.boundary(f);
            wSum[face.owner] += face.area;
        }
        for (std::size_t c = 0; c < nCells; ++c) {
            smooth[c] = wSum[c] > 0.0 ? next[c] / wSum[c] : smooth[c];
        }
        updateBoundaries(smooth);
    }

    const auto gradSmooth = gradient.scalar(smooth);
    const auto gradAlpha = gradient.scalar(alpha_);
    VectorField unitNormal("n_if", mesh_);
    for (std::size_t c = 0; c < nCells; ++c) {
        const double mag = norm(gradSmooth[c]);
        unitNormal[c] = mag > 1.0e-12 ? gradSmooth[c] / mag : Vector2{};
    }
    for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
        unitNormal.boundary(f) = unitNormal[mesh_.faces[f].owner];
    }

    // Curvature kappa = -div(n) via conservative Green-Gauss face integration
    for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
        const Face& face = mesh_.faces[f];
        const Vector2 nFace = face.ownerWeight * unitNormal[face.owner] +
            (1.0 - face.ownerWeight) * unitNormal[face.neighbour];
        const double flux = dot(nFace, face.normal) * face.area;
        curvature_[face.owner] -= flux;
        curvature_[face.neighbour] += flux;
    }
    for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
        const Face& face = mesh_.faces[f];
        const double flux = dot(unitNormal.boundary(f), face.normal) * face.area;
        curvature_[face.owner] -= flux;
    }
    for (std::size_t c = 0; c < nCells; ++c) {
        curvature_[c] /= mesh_.cells[c].volume;
    }
    // Balanced-force CSF (Francois et al. 2006): compute face normal surface-tension force
    // and reconstruct cell-center vector consistently via exact Green identity.
    std::vector<double> faceCurv(mesh_.internalFaceCount(), 0.0);
    for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
        const Face& face = mesh_.faces[f];
        const int o = face.owner, n = face.neighbour;
        const double gO = norm(gradSmooth[o]);
        const double gN = norm(gradSmooth[n]);
        if (gO + gN > 1.0e-12) {
            faceCurv[f] = (gO * curvature_[o] + gN * curvature_[n]) / (gO + gN);
        } else {
            faceCurv[f] = face.ownerWeight * curvature_[o] + (1.0 - face.ownerWeight) * curvature_[n];
        }
        const double fNorm = surfaceTensionCoeff_ * faceCurv[f] * (alpha_[n] - alpha_[o]) / face.delta;
        surfaceTension_[o] += (face.centre - mesh_.cells[o].centre) * (fNorm * face.area);
        surfaceTension_[n] -= (face.centre - mesh_.cells[n].centre) * (fNorm * face.area);
    }
    for (std::size_t c = 0; c < nCells; ++c) {
        surfaceTension_[c] /= mesh_.cells[c].volume;
    }
}

double VofModel::faceBodyForceJump(std::size_t faceIndex) const {
    if (!(surfaceTensionCoeff_ > 0.0) || faceIndex >= mesh_.internalFaceCount()) return 0.0;
    const Face& face = mesh_.faces[faceIndex];
    const int o = face.owner;
    const int n = face.neighbour;
    const double dAlpha = alpha_[n] - alpha_[o];
    const double kO = curvature_[o];
    const double kN = curvature_[n];
    const double mO = norm(surfaceTension_[o]);
    const double mN = norm(surfaceTension_[n]);
    const double kFace = (mO + mN > 1.0e-15)
        ? (mO * kO + mN * kN) / (mO + mN)
        : (face.ownerWeight * kO + (1.0 - face.ownerWeight) * kN);
    const double faceNormalForce = surfaceTensionCoeff_ * kFace * dAlpha / face.delta;
    const Vector2 interpForce = face.ownerWeight * surfaceTension_[o] +
        (1.0 - face.ownerWeight) * surfaceTension_[n];
    const Vector2 dVec = mesh_.cells[n].centre - mesh_.cells[o].centre;
    return faceNormalForce - dot(interpForce, dVec) / face.delta;
}

void VofModel::solve(MultiphaseContext& context) {
    initialize(context.material);
    const std::size_t nCells = mesh_.cells.size();
    const std::vector<double>& qFace = context.volumetricFlux;

    if (context.dt > 0.0) {
        // Compute max cell Courant number for bounded sub-stepping
        std::vector<double> outFlux(nCells, 0.0);
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            if (qFace[f] > 0.0) outFlux[face.owner] += qFace[f];
            else outFlux[face.neighbour] += -qFace[f];
        }
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            if (qFace[f] > 0.0) outFlux[mesh_.faces[f].owner] += qFace[f];
        }
        double maxCo = 0.0;
        for (std::size_t c = 0; c < nCells; ++c) {
            maxCo = std::max(maxCo, context.dt * outFlux[c] / mesh_.cells[c].volume);
        }
        const int nSub = std::clamp(static_cast<int>(std::ceil(maxCo / std::max(maxCourantSubstep_, 0.05))), 1, 200);
        const double subDt = context.dt / static_cast<double>(nSub);

        ScalarField work("alpha_work", mesh_);
        work.values() = oldAlpha_.values();
        updateBoundaries(work);

        for (int sub = 0; sub < nSub; ++sub) {
            const auto grad = context.gradient.scalar(work);
            std::vector<double> dAlpha(nCells, 0.0);

            for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
                const Face& face = mesh_.faces[f];
                const double q = qFace[f];
                if (std::abs(q) < 1.0e-30) continue;
                const int donor = q >= 0.0 ? face.owner : face.neighbour;
                const int acceptor = q >= 0.0 ? face.neighbour : face.owner;
                const double aD = work[donor];
                const double aA = work[acceptor];
                const Vector2 dVec = mesh_.cells[acceptor].centre - mesh_.cells[donor].centre;
                const double aU = std::clamp(aA - 2.0 * dot(grad[donor], dVec), 0.0, 1.0);
                double aFace = aD;
                const double span = aA - aU;
                if (std::abs(span) > 1.0e-12) {
                    const double aTildeD = (aD - aU) / span;
                    if (aTildeD > 0.0 && aTildeD < 1.0) {
                        const double coD = std::clamp(subDt * outFlux[donor] / mesh_.cells[donor].volume, 1.0e-6, 1.0);
                        const double aCbc = std::min(aTildeD / coD, 1.0);
                        const double aUq = std::min(
                            (8.0 * coD * aTildeD + (1.0 - coD) * (6.0 * aTildeD + 3.0)) / 8.0, aCbc);
                        const double gradMag = norm(grad[donor]);
                        const double dLen = norm(dVec);
                        double gammaF = 0.0;
                        if (gradMag > 1.0e-15 && dLen > 1.0e-15) {
                            const double cosTheta = std::abs(dot(grad[donor], dVec)) / (gradMag * dLen);
                            gammaF = std::min(cicsamK_ * cosTheta * cosTheta, 1.0);
                        }
                        const double aTildeF = gammaF * aCbc + (1.0 - gammaF) * aUq;
                        const double betaF = std::clamp((aTildeF - aTildeD) / (1.0 - aTildeD), 0.0, 1.0);
                        aFace = (1.0 - betaF) * aD + betaF * aA;
                    }
                }
                const double flux = q * aFace;
                dAlpha[face.owner] -= flux;
                dAlpha[face.neighbour] += flux;
            }
            for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
                const Face& face = mesh_.faces[f];
                const double q = qFace[f];
                const double aFace = q >= 0.0 ? work[face.owner] : work.boundary(f);
                dAlpha[face.owner] -= q * aFace;
            }
            for (std::size_t c = 0; c < nCells; ++c) {
                work[c] = std::clamp(work[c] + (subDt / mesh_.cells[c].volume) * dAlpha[c], 0.0, 1.0);
            }
            updateBoundaries(work);
        }
        alpha_.values() = work.values();
    }

    change_ = 0.0;
    for (std::size_t c = 0; c < nCells; ++c) {
        change_ = std::max(change_, std::abs(alpha_[c] - previousAlpha_[c]));
        alphaSecondary_[c] = 1.0 - alpha_[c];
    }
    updateBoundaries(alpha_);
    updateProperties(context.material, context.density, context.viscosity);
    densityField_.values() = context.density;
    viscosityField_.values() = context.viscosity;
    computeSurfaceTension(context.gradient);
}

void VofModel::updateProperties(MaterialModel& material, std::vector<double>& density,
                                std::vector<double>& viscosity) const {
    MaterialState state;
    state.volumeFractions.resize(2);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        const double a = std::clamp(alpha_[c], 0.0, 1.0);
        state.volumeFractions[0] = a;
        state.volumeFractions[1] = 1.0 - a;
        const MaterialProperties props = material.properties(state);
        density[c] = props.density;
        viscosity[c] = props.viscosity;
    }
}

Vector2 VofModel::momentumSource(std::size_t cell) const {
    return surfaceTension_[cell];
}

void VofModel::updateTimeHistory() {
    oldAlpha_.values() = alpha_.values();
}

void VofModel::saveState() {
    savedAlpha_ = alpha_.values();
    savedOldAlpha_ = oldAlpha_.values();
}

void VofModel::restoreState() {
    if (savedAlpha_.empty()) return;
    alpha_.values() = savedAlpha_;
    oldAlpha_.values() = savedOldAlpha_;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) alphaSecondary_[c] = 1.0 - alpha_[c];
    updateBoundaries(alpha_);
}

void VofModel::appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                                  std::map<std::string, const VectorField*>& vectors) const {
    scalars["alpha"] = &alpha_;
    scalars["kappa"] = &curvature_;
    scalars["rho_mix"] = &densityField_;
    scalars["mu_mix"] = &viscosityField_;
    vectors["F_sigma"] = &surfaceTension_;
}

const ScalarField& VofModel::volumeFraction(std::size_t phase) const {
    if (phase == 0) return alpha_;
    if (phase == 1) return alphaSecondary_;
    throw std::out_of_range("VofModel has 2 phases");
}

// ============================================================================
// 2. Algebraic Slip / Mixture Model (Manninen slip + drift-flux stress)
// ============================================================================
AlgebraicSlipModel::AlgebraicSlipModel(const Mesh& mesh, const Config& config)
    : mesh_(mesh), config_(config),
      particleDiameter_(config.number("particle_diameter", 1.0e-4)),
      maxPacking_(config.number("max_packing", 0.63)),
      hinderedExponent_(config.number("hindered_exponent", 0.0)),
      diffusivity_(config.number("slip_diffusivity", 0.0)),
      maxCourantSubstep_(config.number("asm_max_courant", 0.25)),
      alphaDispersed_("alpha_p", mesh, std::clamp(config.number("initial_alpha", 0.05), 0.0, 1.0)),
      alphaContinuous_("alpha_q", mesh, 1.0 - alphaDispersed_[0]),
      previousAlpha_("prev_alpha_p", mesh, alphaDispersed_[0]),
      oldAlpha_("old_alpha_p", mesh, alphaDispersed_[0]),
      slipVelocity_("U_slip", mesh),
      driftVelocityDispersed_("U_drift_p", mesh),
      driftVelocityContinuous_("U_drift_q", mesh),
      driftMomentumSource_("S_drift", mesh) {
    if (!(particleDiameter_ > 0.0)) throw std::runtime_error("particle_diameter must be positive");
    readAlphaBoundaries(mesh_, config_, "alpha", boundaryDirichlet_, boundaryValues_);
}

void AlgebraicSlipModel::applyInitialRegions() {
    applyAlphaRegions(mesh_, config_, alphaDispersed_);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        alphaDispersed_[c] = std::clamp(alphaDispersed_[c], 0.0, maxPacking_);
        alphaContinuous_[c] = 1.0 - alphaDispersed_[c];
    }
}

void AlgebraicSlipModel::updateBoundaries(ScalarField& field) const {
    for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
        const Face& face = mesh_.faces[f];
        if (boundaryDirichlet_[face.patch]) {
            field.boundary(f) = std::clamp(boundaryValues_[face.patch], 0.0, maxPacking_);
            field.boundaryDirichlet(f) = true;
        } else {
            field.boundary(f) = field[face.owner];
            field.boundaryDirichlet(f) = false;
        }
    }
}

void AlgebraicSlipModel::initialize(MaterialModel& material) {
    if (initialized_) return;
    requireTwoPhaseMaterial(material, name());
    applyInitialRegions();
    updateBoundaries(alphaDispersed_);
    previousAlpha_.values() = alphaDispersed_.values();
    oldAlpha_.values() = alphaDispersed_.values();
    initialized_ = true;
}

void AlgebraicSlipModel::beginOuterIteration() {
    previousAlpha_.values() = alphaDispersed_.values();
}

void AlgebraicSlipModel::computeSlipAndDrift(const MaterialModel& material, const Vector2& gravity,
                                             const std::vector<double>& mixDensity) {
    const auto* phases = material.phaseDefinitions();
    const double rhoQ = (*phases)[0].density;
    const double muQ = (*phases)[0].viscosity;
    const double rhoP = (*phases)[1].density;
    const double d2 = particleDiameter_ * particleDiameter_;

    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        const double aP = std::clamp(alphaDispersed_[c], 0.0, maxPacking_);
        const double rhoM = mixDensity[c];
        double hinder = 1.0;
        if (maxPacking_ < 1.0) {
            const double ratio = std::clamp(1.0 - aP / maxPacking_, 0.0, 1.0);
            hinder = hinderedExponent_ > 0.0 ? std::pow(ratio, hinderedExponent_) : ratio;
        } else if (hinderedExponent_ > 0.0) {
            hinder = std::pow(std::max(0.0, 1.0 - aP), hinderedExponent_);
        }
        // Manninen algebraic slip with Schiller-Naumann drag fixed-point
        const double coeff0 = d2 * (rhoP - rhoM) / std::max(18.0 * muQ, 1.0e-30);
        Vector2 uSlip = gravity * (coeff0 * hinder);
        for (int it = 0; it < 8; ++it) {
            const double reP = rhoQ * norm(uSlip) * particleDiameter_ / std::max(muQ, 1.0e-30);
            const double fDrag = schillerNaumannFactor(reP);
            uSlip = gravity * (coeff0 * hinder / fDrag);
        }
        slipVelocity_[c] = uSlip;
        const double cP = aP * rhoP / std::max(rhoM, 1.0e-30);
        driftVelocityDispersed_[c] = uSlip * (1.0 - cP);
        driftVelocityContinuous_[c] = uSlip * (-cP);
    }

    // Drift-flux momentum source: -div(alpha_p rho_p U_dp U_dp + alpha_q rho_q U_dq U_dq)
    std::fill(driftMomentumSource_.values().begin(), driftMomentumSource_.values().end(), Vector2{});
    for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
        const Face& face = mesh_.faces[f];
        const int o = face.owner;
        const int n = face.neighbour;
        const double w = face.ownerWeight;
        const double aP = w * alphaDispersed_[o] + (1.0 - w) * alphaDispersed_[n];
        const double aQ = 1.0 - aP;
        const Vector2 udp = w * driftVelocityDispersed_[o] + (1.0 - w) * driftVelocityDispersed_[n];
        const Vector2 udq = w * driftVelocityContinuous_[o] + (1.0 - w) * driftVelocityContinuous_[n];
        const Vector2 flux = udp * (aP * rhoP * dot(udp, face.normal) * face.area) +
                             udq * (aQ * rhoQ * dot(udq, face.normal) * face.area);
        driftMomentumSource_[o] -= flux;
        driftMomentumSource_[n] += flux;
    }
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        driftMomentumSource_[c] /= mesh_.cells[c].volume;
    }
}

void AlgebraicSlipModel::solve(MultiphaseContext& context) {
    initialize(context.material);
    const std::size_t nCells = mesh_.cells.size();
    updateProperties(context.material, context.density, context.viscosity);
    computeSlipAndDrift(context.material, context.gravity, context.density);

    if (context.dt > 0.0) {
        // Total dispersed-phase face volumetric flux: Q_m + U_dp . A_f (zero on impermeable walls)
        std::vector<double> qDisp(mesh_.faces.size(), 0.0);
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            const Vector2 uDriftFace = face.ownerWeight * driftVelocityDispersed_[face.owner] +
                (1.0 - face.ownerWeight) * driftVelocityDispersed_[face.neighbour];
            qDisp[f] = context.volumetricFlux[f] + dot(uDriftFace, face.normal) * face.area;
        }
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            const Face& face = mesh_.faces[f];
            if (std::abs(context.volumetricFlux[f]) > 1.0e-15 || boundaryDirichlet_[face.patch]) {
                qDisp[f] = context.volumetricFlux[f] + dot(driftVelocityDispersed_[face.owner], face.normal) * face.area;
            } else {
                qDisp[f] = 0.0; // Impermeable wall: particles cannot cross solid boundary
            }
        }

        std::vector<double> outFlux(nCells, 0.0);
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            if (qDisp[f] > 0.0) outFlux[face.owner] += qDisp[f];
            else outFlux[face.neighbour] += -qDisp[f];
        }
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            if (qDisp[f] > 0.0) outFlux[mesh_.faces[f].owner] += qDisp[f];
        }
        double maxRate = 0.0;
        for (std::size_t c = 0; c < nCells; ++c) {
            double rate = outFlux[c] / mesh_.cells[c].volume;
            if (diffusivity_ > 0.0) rate += 4.0 * diffusivity_ / mesh_.cells[c].volume;
            maxRate = std::max(maxRate, context.dt * rate);
        }
        const int nSub = std::max(1, static_cast<int>(std::ceil(maxRate / std::max(maxCourantSubstep_, 0.05))));
        const double subDt = context.dt / static_cast<double>(nSub);

        ScalarField work("alpha_p_work", mesh_);
        work.values() = oldAlpha_.values();
        updateBoundaries(work);

        for (int sub = 0; sub < nSub; ++sub) {
            std::vector<double> dAlpha(nCells, 0.0);
            for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
                const Face& face = mesh_.faces[f];
                const double q = qDisp[f];
                const int donor = q >= 0.0 ? face.owner : face.neighbour;
                const int acceptor = q >= 0.0 ? face.neighbour : face.owner;
                // Packing limiter: shut off drift flux into an already-packed cell
                double effQ = q;
                if (work[acceptor] >= maxPacking_ - 1.0e-12 &&
                    std::abs(context.volumetricFlux[f]) < 1.0e-12) {
                    effQ = 0.0;
                }
                double flux = effQ * work[donor];
                if (diffusivity_ > 0.0) {
                    flux -= diffusivity_ * face.area / face.delta * (work[face.neighbour] - work[face.owner]);
                }
                dAlpha[face.owner] -= flux;
                dAlpha[face.neighbour] += flux;
            }
            for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
                const Face& face = mesh_.faces[f];
                const double q = qDisp[f];
                const double aFace = q >= 0.0 ? work[face.owner] : work.boundary(f);
                dAlpha[face.owner] -= q * aFace;
            }
            for (std::size_t c = 0; c < nCells; ++c) {
                work[c] = std::clamp(work[c] + (subDt / mesh_.cells[c].volume) * dAlpha[c], 0.0, maxPacking_);
            }
            updateBoundaries(work);
        }
        alphaDispersed_.values() = work.values();
    }

    change_ = 0.0;
    for (std::size_t c = 0; c < nCells; ++c) {
        change_ = std::max(change_, std::abs(alphaDispersed_[c] - previousAlpha_[c]));
        alphaContinuous_[c] = 1.0 - alphaDispersed_[c];
    }
    updateBoundaries(alphaDispersed_);
    updateProperties(context.material, context.density, context.viscosity);
    computeSlipAndDrift(context.material, context.gravity, context.density);
}

void AlgebraicSlipModel::updateProperties(MaterialModel& material, std::vector<double>& density,
                                          std::vector<double>& viscosity) const {
    MaterialState state;
    state.volumeFractions.resize(2);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        const double aP = std::clamp(alphaDispersed_[c], 0.0, 1.0);
        state.volumeFractions[0] = 1.0 - aP;
        state.volumeFractions[1] = aP;
        const MaterialProperties props = material.properties(state);
        density[c] = props.density;
        viscosity[c] = props.viscosity;
    }
}

Vector2 AlgebraicSlipModel::momentumSource(std::size_t cell) const {
    return driftMomentumSource_[cell];
}

void AlgebraicSlipModel::updateTimeHistory() {
    oldAlpha_.values() = alphaDispersed_.values();
}

void AlgebraicSlipModel::saveState() {
    savedAlpha_ = alphaDispersed_.values();
    savedOldAlpha_ = oldAlpha_.values();
}

void AlgebraicSlipModel::restoreState() {
    if (savedAlpha_.empty()) return;
    alphaDispersed_.values() = savedAlpha_;
    oldAlpha_.values() = savedOldAlpha_;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) alphaContinuous_[c] = 1.0 - alphaDispersed_[c];
    updateBoundaries(alphaDispersed_);
}

void AlgebraicSlipModel::appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                                            std::map<std::string, const VectorField*>& vectors) const {
    scalars["alpha_p"] = &alphaDispersed_;
    scalars["alpha_q"] = &alphaContinuous_;
    vectors["U_slip"] = &slipVelocity_;
    vectors["U_drift_p"] = &driftVelocityDispersed_;
}

const ScalarField& AlgebraicSlipModel::phaseFraction(std::size_t phase) const {
    if (phase == 0) return alphaContinuous_;
    if (phase == 1) return alphaDispersed_;
    throw std::out_of_range("AlgebraicSlipModel has 2 phases");
}

const VectorField& AlgebraicSlipModel::slipVelocity(std::size_t phase) const {
    if (phase <= 1) return slipVelocity_;
    throw std::out_of_range("AlgebraicSlipModel has 2 phases");
}

// ============================================================================
// 3. Euler-Euler Two-Fluid Model (PEA implicit interphase drag coupling)
// ============================================================================
EulerEulerModel::EulerEulerModel(const Mesh& mesh, const Config& config)
    : mesh_(mesh), config_(config),
      particleDiameter_(config.number("particle_diameter", 1.0e-3)),
      maxPacking_(config.number("max_packing", 0.63)),
      phaseRelaxation_(config.number("phase_relaxation", 0.7)),
      maxCourantSubstep_(config.number("euler_max_courant", 0.25)),
      alphaContinuous_("alpha_0", mesh, 1.0 - std::clamp(config.number("initial_alpha", 0.05), 0.0, 1.0)),
      alphaDispersed_("alpha_1", mesh, std::clamp(config.number("initial_alpha", 0.05), 0.0, 1.0)),
      previousAlpha_("prev_alpha_1", mesh, alphaDispersed_[0]),
      oldAlpha_("old_alpha_1", mesh, alphaDispersed_[0]),
      velocityContinuous_("U_0", mesh, config.vector("initial_velocity", {})),
      velocityDispersed_("U_1", mesh, config.vector("initial_velocity", {})),
      oldVelocityContinuous_("oldU_0", mesh, config.vector("initial_velocity", {})),
      oldVelocityDispersed_("oldU_1", mesh, config.vector("initial_velocity", {})),
      interphaseTransferContinuous_("M_01", mesh),
      interphaseTransferDispersed_("M_10", mesh),
      driftMomentumSource_("S_ee_drift", mesh) {
    if (!(particleDiameter_ > 0.0)) throw std::runtime_error("particle_diameter must be positive");
    readAlphaBoundaries(mesh_, config_, "alpha", boundaryDirichlet_, boundaryValues_);
}

void EulerEulerModel::applyInitialRegions() {
    applyAlphaRegions(mesh_, config_, alphaDispersed_);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        alphaDispersed_[c] = std::clamp(alphaDispersed_[c], 0.0, maxPacking_);
        alphaContinuous_[c] = 1.0 - alphaDispersed_[c];
    }
}

void EulerEulerModel::updateAlphaBoundaries(ScalarField& field) const {
    for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
        const Face& face = mesh_.faces[f];
        if (boundaryDirichlet_[face.patch]) {
            field.boundary(f) = std::clamp(boundaryValues_[face.patch], 0.0, maxPacking_);
            field.boundaryDirichlet(f) = true;
        } else {
            field.boundary(f) = field[face.owner];
            field.boundaryDirichlet(f) = false;
        }
    }
}

void EulerEulerModel::initialize(MaterialModel& material) {
    if (initialized_) return;
    requireTwoPhaseMaterial(material, name());
    applyInitialRegions();
    updateAlphaBoundaries(alphaDispersed_);
    previousAlpha_.values() = alphaDispersed_.values();
    oldAlpha_.values() = alphaDispersed_.values();
    oldVelocityContinuous_.values() = velocityContinuous_.values();
    oldVelocityDispersed_.values() = velocityDispersed_.values();
    initialized_ = true;
}

void EulerEulerModel::beginOuterIteration() {
    previousAlpha_.values() = alphaDispersed_.values();
}

void EulerEulerModel::solve(MultiphaseContext& context) {
    initialize(context.material);
    const std::size_t nCells = mesh_.cells.size();
    const auto* phases = context.material.phaseDefinitions();
    const double rho0 = (*phases)[0].density;
    const double mu0 = (*phases)[0].viscosity;
    const double rho1 = (*phases)[1].density;
    const double mu1 = (*phases)[1].viscosity;
    const double d2 = particleDiameter_ * particleDiameter_;

    updateProperties(context.material, context.density, context.viscosity);
    const auto gradP = context.gradient.scalar(context.pressure);

    // Partial Elimination Algorithm (PEA) for implicit 2-phase momentum + Schiller-Naumann drag
    const double invDt = context.dt > 0.0 ? 1.0 / context.dt : 0.0;
    const int nSweeps = 4;
    for (int sweep = 0; sweep < nSweeps; ++sweep) {
        std::vector<Vector2> nextU0(nCells);
        std::vector<Vector2> nextU1(nCells);
        std::vector<double> diag0(nCells, 0.0), diag1(nCells, 0.0);
        std::vector<Vector2> rhs0(nCells), rhs1(nCells);

        for (std::size_t c = 0; c < nCells; ++c) {
            const double vol = mesh_.cells[c].volume;
            const double a0 = std::max(alphaContinuous_[c], 1.0e-6);
            const double a1 = std::max(alphaDispersed_[c], 1.0e-6);
            diag0[c] = a0 * rho0 * vol * invDt;
            diag1[c] = a1 * rho1 * vol * invDt;
            rhs0[c] = oldVelocityContinuous_[c] * (a0 * rho0 * vol * invDt) +
                      (context.gravity * rho0 - gradP[c]) * (a0 * vol);
            rhs1[c] = oldVelocityDispersed_[c] * (a1 * rho1 * vol * invDt) +
                      (context.gravity * rho1 - gradP[c]) * (a1 * vol);
        }

        // Viscous diffusion + upwind phase convection across internal faces
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            const int o = face.owner;
            const int n = face.neighbour;
            const double w = face.ownerWeight;
            const double a0f = w * alphaContinuous_[o] + (1.0 - w) * alphaContinuous_[n];
            const double a1f = w * alphaDispersed_[o] + (1.0 - w) * alphaDispersed_[n];
            const double diff0 = a0f * mu0 * face.area / face.delta;
            const double diff1 = a1f * mu1 * face.area / face.delta;
            diag0[o] += diff0; diag0[n] += diff0;
            rhs0[o] += velocityContinuous_[n] * diff0;
            rhs0[n] += velocityContinuous_[o] * diff0;
            diag1[o] += diff1; diag1[n] += diff1;
            rhs1[o] += velocityDispersed_[n] * diff1;
            rhs1[n] += velocityDispersed_[o] * diff1;

            const Vector2 u0f = w * velocityContinuous_[o] + (1.0 - w) * velocityContinuous_[n];
            const Vector2 u1f = w * velocityDispersed_[o] + (1.0 - w) * velocityDispersed_[n];
            const double m0 = a0f * rho0 * dot(u0f, face.normal) * face.area;
            const double m1 = a1f * rho1 * dot(u1f, face.normal) * face.area;
            // Non-conservative (phase-continuity-subtracted) upwind convection:
            // adds |m_k| to acceptor's diagonal & RHS equally -> bounded M-matrix even when alpha_k -> 0
            if (m0 >= 0.0) { diag0[n] += m0; rhs0[n] += velocityContinuous_[o] * m0; }
            else { diag0[o] += -m0; rhs0[o] += velocityContinuous_[n] * (-m0); }
            if (m1 >= 0.0) { diag1[n] += m1; rhs1[n] += velocityDispersed_[o] * m1; }
            else { diag1[o] += -m1; rhs1[o] += velocityDispersed_[n] * (-m1); }
        }
        // Wall / fixed-velocity boundaries
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            const Face& face = mesh_.faces[f];
            const int o = face.owner;
            if (context.velocity.boundaryDirichlet(f)) {
                const Vector2 ub = context.velocity.boundary(f);
                const double diff0 = std::max(alphaContinuous_[o], 1.0e-6) * mu0 * face.area / face.delta;
                const double diff1 = std::max(alphaDispersed_[o], 1.0e-6) * mu1 * face.area / face.delta;
                diag0[o] += diff0;
                rhs0[o] += ub * diff0;
                diag1[o] += diff1;
                rhs1[o] += ub * diff1;
            }
        }

        for (std::size_t c = 0; c < nCells; ++c) {
            const double vol = mesh_.cells[c].volume;
            const double a0 = std::max(alphaContinuous_[c], 1.0e-6);
            const double a1 = alphaDispersed_[c];
            const double a1Eff = std::max(a1, 1.0e-6);
            const Vector2 uRel = velocityDispersed_[c] - velocityContinuous_[c];
            const double reP = rho0 * norm(uRel) * particleDiameter_ / std::max(mu0, 1.0e-30);
            const double fDrag = schillerNaumannFactor(reP);
            const double kDrag = (18.0 * mu0 * a1Eff * fDrag / d2) * vol;

            // Cancellation-free exact PEA elimination:
            // det = (d0 + K)(d1 + K) - K^2 = d0*d1 + K*(d0 + d1)
            // u1 - u0 = (d0*r1 - d1*r0) / det
            const double d0 = diag0[c];
            const double d1 = diag1[c];
            const double det = d0 * d1 + kDrag * (d0 + d1);
            Vector2 uSlip{};
            if (det > 1.0e-30) {
                uSlip = (rhs1[c] * d0 - rhs0[c] * d1) / det;
            }
            // Enforce exact mass-averaged mixture velocity consistency with pressure-corrected U_m
            const double rhoM = a0 * rho0 + a1 * rho1;
            const double c1 = a1 * rho1 / std::max(rhoM, 1.0e-30);
            const Vector2 u0Cons = context.velocity[c] - uSlip * c1;
            const Vector2 u1Cons = context.velocity[c] + uSlip * (1.0 - c1);

            nextU0[c] = velocityContinuous_[c] * (1.0 - phaseRelaxation_) + u0Cons * phaseRelaxation_;
            nextU1[c] = velocityDispersed_[c] * (1.0 - phaseRelaxation_) + u1Cons * phaseRelaxation_;
            const Vector2 m01 = (nextU1[c] - nextU0[c]) * ((18.0 * mu0 * a1 * fDrag) / d2);
            interphaseTransferContinuous_[c] = m01;
            interphaseTransferDispersed_[c] = -m01;
        }
        velocityContinuous_.values() = nextU0;
        velocityDispersed_.values() = nextU1;
    }

    // Advect dispersed phase fraction conservatively with phase-1 velocity
    if (context.dt > 0.0) {
        std::vector<double> q1(mesh_.faces.size(), 0.0);
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            const Vector2 u1f = face.ownerWeight * velocityDispersed_[face.owner] +
                (1.0 - face.ownerWeight) * velocityDispersed_[face.neighbour];
            q1[f] = dot(u1f, face.normal) * face.area;
        }
        for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
            const Face& face = mesh_.faces[f];
            if (std::abs(context.volumetricFlux[f]) > 1.0e-15 || boundaryDirichlet_[face.patch]) {
                q1[f] = dot(velocityDispersed_[face.owner], face.normal) * face.area;
            } else {
                q1[f] = 0.0;
            }
        }
        std::vector<double> outFlux(nCells, 0.0);
        for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
            const Face& face = mesh_.faces[f];
            if (q1[f] > 0.0) outFlux[face.owner] += q1[f];
            else outFlux[face.neighbour] += -q1[f];
        }
        double maxCo = 0.0;
        for (std::size_t c = 0; c < nCells; ++c) maxCo = std::max(maxCo, context.dt * outFlux[c] / mesh_.cells[c].volume);
        const int nSub = std::clamp(static_cast<int>(std::ceil(maxCo / std::max(maxCourantSubstep_, 0.05))), 1, 200);
        const double subDt = context.dt / static_cast<double>(nSub);

        ScalarField work("alpha_1_work", mesh_);
        work.values() = oldAlpha_.values();
        updateAlphaBoundaries(work);
        for (int sub = 0; sub < nSub; ++sub) {
            std::vector<double> dAlpha(nCells, 0.0);
            for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
                const Face& face = mesh_.faces[f];
                const double q = q1[f];
                const int donor = q >= 0.0 ? face.owner : face.neighbour;
                const int acceptor = q >= 0.0 ? face.neighbour : face.owner;
                double effQ = q;
                if (work[acceptor] >= maxPacking_ - 1.0e-12 && std::abs(context.volumetricFlux[f]) < 1.0e-12) {
                    effQ = 0.0;
                }
                dAlpha[face.owner] -= effQ * work[donor];
                dAlpha[face.neighbour] += effQ * work[donor];
            }
            for (std::size_t f = mesh_.internalFaceCount(); f < mesh_.faces.size(); ++f) {
                const Face& face = mesh_.faces[f];
                const double q = q1[f];
                const double aFace = q >= 0.0 ? work[face.owner] : work.boundary(f);
                dAlpha[face.owner] -= q * aFace;
            }
            for (std::size_t c = 0; c < nCells; ++c) {
                work[c] = std::clamp(work[c] + (subDt / mesh_.cells[c].volume) * dAlpha[c], 0.0, maxPacking_);
            }
            updateAlphaBoundaries(work);
        }
        alphaDispersed_.values() = work.values();
    }

    change_ = 0.0;
    for (std::size_t c = 0; c < nCells; ++c) {
        change_ = std::max(change_, std::abs(alphaDispersed_[c] - previousAlpha_[c]));
        alphaContinuous_[c] = 1.0 - alphaDispersed_[c];
    }
    updateAlphaBoundaries(alphaDispersed_);
    updateProperties(context.material, context.density, context.viscosity);

    // Mixture drift stress source for SimpleSolver consistency
    std::fill(driftMomentumSource_.values().begin(), driftMomentumSource_.values().end(), Vector2{});
    for (std::size_t f = 0; f < mesh_.internalFaceCount(); ++f) {
        const Face& face = mesh_.faces[f];
        const int o = face.owner, n = face.neighbour;
        const double w = face.ownerWeight;
        const double a1 = w * alphaDispersed_[o] + (1.0 - w) * alphaDispersed_[n];
        const double a0 = 1.0 - a1;
        const Vector2 um = w * context.velocity[o] + (1.0 - w) * context.velocity[n];
        const Vector2 ud0 = (w * velocityContinuous_[o] + (1.0 - w) * velocityContinuous_[n]) - um;
        const Vector2 ud1 = (w * velocityDispersed_[o] + (1.0 - w) * velocityDispersed_[n]) - um;
        const Vector2 flux = ud0 * (a0 * rho0 * dot(ud0, face.normal) * face.area) +
                             ud1 * (a1 * rho1 * dot(ud1, face.normal) * face.area);
        driftMomentumSource_[o] -= flux;
        driftMomentumSource_[n] += flux;
    }
    for (std::size_t c = 0; c < nCells; ++c) driftMomentumSource_[c] /= mesh_.cells[c].volume;
}

void EulerEulerModel::updateProperties(MaterialModel& material, std::vector<double>& density,
                                       std::vector<double>& viscosity) const {
    MaterialState state;
    state.volumeFractions.resize(2);
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        const double a1 = std::clamp(alphaDispersed_[c], 0.0, 1.0);
        state.volumeFractions[0] = 1.0 - a1;
        state.volumeFractions[1] = a1;
        const MaterialProperties props = material.properties(state);
        density[c] = props.density;
        viscosity[c] = props.viscosity;
    }
}

Vector2 EulerEulerModel::momentumSource(std::size_t cell) const {
    return driftMomentumSource_[cell];
}

void EulerEulerModel::updateTimeHistory() {
    oldAlpha_.values() = alphaDispersed_.values();
    oldVelocityContinuous_.values() = velocityContinuous_.values();
    oldVelocityDispersed_.values() = velocityDispersed_.values();
}

void EulerEulerModel::saveState() {
    savedAlpha_ = alphaDispersed_.values();
    savedOldAlpha_ = oldAlpha_.values();
    savedVel0_ = velocityContinuous_.values();
    savedVel1_ = velocityDispersed_.values();
    savedOldVel0_ = oldVelocityContinuous_.values();
    savedOldVel1_ = oldVelocityDispersed_.values();
}

void EulerEulerModel::restoreState() {
    if (savedAlpha_.empty()) return;
    alphaDispersed_.values() = savedAlpha_;
    oldAlpha_.values() = savedOldAlpha_;
    velocityContinuous_.values() = savedVel0_;
    velocityDispersed_.values() = savedVel1_;
    oldVelocityContinuous_.values() = savedOldVel0_;
    oldVelocityDispersed_.values() = savedOldVel1_;
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) alphaContinuous_[c] = 1.0 - alphaDispersed_[c];
    updateAlphaBoundaries(alphaDispersed_);
}

void EulerEulerModel::appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                                         std::map<std::string, const VectorField*>& vectors) const {
    scalars["alpha_0"] = &alphaContinuous_;
    scalars["alpha_1"] = &alphaDispersed_;
    vectors["U_0"] = &velocityContinuous_;
    vectors["U_1"] = &velocityDispersed_;
    vectors["M_01"] = &interphaseTransferContinuous_;
}

const ScalarField& EulerEulerModel::phaseFraction(std::size_t phase) const {
    if (phase == 0) return alphaContinuous_;
    if (phase == 1) return alphaDispersed_;
    throw std::out_of_range("EulerEulerModel has 2 phases");
}

const VectorField& EulerEulerModel::phaseVelocity(std::size_t phase) const {
    if (phase == 0) return velocityContinuous_;
    if (phase == 1) return velocityDispersed_;
    throw std::out_of_range("EulerEulerModel has 2 phases");
}

const VectorField& EulerEulerModel::interphaseMomentumTransfer(std::size_t phase) const {
    if (phase == 0) return interphaseTransferContinuous_;
    if (phase == 1) return interphaseTransferDispersed_;
    throw std::out_of_range("EulerEulerModel has 2 phases");
}

// ============================================================================
// 4. Euler-Lagrange Discrete Phase Model (DPM)
// ============================================================================
DpmModel::DpmModel(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory)
    : mesh_(mesh), config_(config), caseDirectory_(std::move(caseDirectory)),
      twoWayCoupling_(config.boolean("dpm_two_way", false)),
      wallMode_(lowercase(config.get("dpm_wall_mode", "reflect"))),
      restitution_(std::clamp(config.number("dpm_restitution", 0.9), 0.0, 1.0)),
      substeps_(std::max(1, config.integer("dpm_substeps", 20))),
      stokesDragOnly_(config.boolean("dpm_stokes_drag", false)),
      concentration_("dpm_concentration", mesh, 0.0),
      momentumSourceField_("dpm_momentum_source", mesh) {
    const std::filesystem::path out = config.get("dpm_output", "results/dpm_trajectories.csv");
    trajectoryFile_ = out.is_absolute() ? out : caseDirectory_ / out;
    sources_.mass.assign(mesh.cells.size(), 0.0);
    sources_.energy.assign(mesh.cells.size(), 0.0);
    sources_.momentum.assign(mesh.cells.size(), {});
}

bool DpmModel::pointInCell(int cellIndex, const Vector2& point) const {
    const Cell& cell = mesh_.cells[cellIndex];
    const std::size_t n = cell.nodes.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Vector2& a = mesh_.nodes[cell.nodes[i]];
        const Vector2& b = mesh_.nodes[cell.nodes[(i + 1) % n]];
        if (cross(b - a, point - a) < -1.0e-12) return false;
    }
    return true;
}

int DpmModel::locateCell(const Vector2& point, int hint) const {
    if (hint >= 0 && hint < static_cast<int>(mesh_.cells.size())) {
        if (pointInCell(hint, point)) return hint;
        for (int faceIdx : mesh_.cells[hint].faces) {
            const Face& f = mesh_.faces[faceIdx];
            if (f.isBoundary()) continue;
            const int nb = (f.owner == hint) ? f.neighbour : f.owner;
            if (pointInCell(nb, point)) return nb;
        }
    }
    for (std::size_t c = 0; c < mesh_.cells.size(); ++c) {
        if (pointInCell(static_cast<int>(c), point)) return static_cast<int>(c);
    }
    return -1;
}

void DpmModel::loadConfiguredParcels() {
    if (!config_.has("dpm_parcels")) return;
    std::istringstream ps(config_.require("dpm_parcels"));
    std::string name;
    while (ps >> name) {
        const std::string pfx = "dpm." + name + ".";
        ParticleParcel p;
        p.position = config_.vector(pfx + "position", {});
        p.velocity = config_.vector(pfx + "velocity", {});
        p.diameter = config_.number(pfx + "diameter", 1.0e-4);
        p.density = config_.number(pfx + "density", 2500.0);
        p.temperature = config_.number(pfx + "temperature", 300.0);
        p.particleCount = static_cast<std::uint64_t>(std::max(1, config_.integer(pfx + "count", 1)));
        p.mass = (kPi / 6.0) * p.diameter * p.diameter * p.diameter * p.density;
        p.cell = locateCell(p.position, -1);
        p.active = (p.cell >= 0);
        parcels_.push_back(p);
    }
}

void DpmModel::inject(const ParticleParcel& parcel) {
    ParticleParcel p = parcel;
    if (p.mass <= 0.0 && p.diameter > 0.0 && p.density > 0.0) {
        p.mass = (kPi / 6.0) * p.diameter * p.diameter * p.diameter * p.density;
    }
    p.cell = locateCell(p.position, p.cell);
    p.active = (p.cell >= 0);
    parcels_.push_back(p);
    oldParcels_.push_back(p);
}

void DpmModel::writeTrajectorySnapshot(double time, bool append) const {
    if (parcels_.empty()) return;
    std::filesystem::create_directories(trajectoryFile_.parent_path());
    std::ofstream out(trajectoryFile_, append ? std::ios::app : std::ios::trunc);
    if (!out) return;
    out << std::setprecision(12) << std::scientific;
    if (!append) out << "time,parcel_id,x,y,vx,vy,active,cell\n";
    for (std::size_t i = 0; i < parcels_.size(); ++i) {
        const ParticleParcel& p = parcels_[i];
        out << time << ',' << i << ',' << p.position.x << ',' << p.position.y << ','
            << p.velocity.x << ',' << p.velocity.y << ',' << (p.active ? 1 : 0) << ',' << p.cell << '\n';
    }
}

void DpmModel::initialize(MaterialModel&) {
    if (initialized_) return;
    loadConfiguredParcels();
    oldParcels_ = parcels_;
    lastTime_ = 0.0;
    writeTrajectorySnapshot(0.0, false);
    trajectoryHeaderWritten_ = true;
    initialized_ = true;
}

void DpmModel::beginOuterIteration() {}

void DpmModel::solve(MultiphaseContext& context) {
    initialize(context.material);
    const std::size_t nCells = mesh_.cells.size();
    std::fill(sources_.momentum.begin(), sources_.momentum.end(), Vector2{});
    std::fill(concentration_.values().begin(), concentration_.values().end(), 0.0);

    if (context.dt <= 0.0 || oldParcels_.empty()) {
        std::fill(momentumSourceField_.values().begin(), momentumSourceField_.values().end(), Vector2{});
        change_ = 0.0;
        return;
    }

    const auto velGrad = context.gradient.vector(context.velocity);
    std::vector<ParticleParcel> work = oldParcels_;
    const double subDt = context.dt / static_cast<double>(substeps_);

    for (ParticleParcel& p : work) {
        if (!p.active || p.cell < 0) continue;
        for (int s = 0; s < substeps_; ++s) {
            if (!p.active || p.cell < 0) break;
            const int c = p.cell;
            const double rhoF = context.density[c];
            const double muF = std::max(context.viscosity[c], 1.0e-30);
            const Vector2 dr = p.position - mesh_.cells[c].centre;
            const Vector2 uFluid{
                context.velocity[c].x + dot(velGrad[c][0], dr),
                context.velocity[c].y + dot(velGrad[c][1], dr)
            };
            const double relSpeed = norm(uFluid - p.velocity);
            const double reP = rhoF * relSpeed * p.diameter / muF;
            const double fDrag = stokesDragOnly_ ? 1.0 : schillerNaumannFactor(reP);
            const double tauP = p.density * p.diameter * p.diameter / (18.0 * muF * fDrag);
            const Vector2 buoyAccel = context.gravity * ((p.density - rhoF) / p.density);
            const Vector2 uEq = uFluid + buoyAccel * tauP;

            const Vector2 prevVel = p.velocity;
            const double ratio = subDt / std::max(tauP, 1.0e-30);
            const double e = ratio > 50.0 ? 0.0 : std::exp(-ratio);
            const Vector2 nextVel = uEq + (p.velocity - uEq) * e;
            const Vector2 nextPos = p.position + uEq * subDt + (p.velocity - uEq) * (tauP * (1.0 - e));

            // Drag impulse transferred from fluid to parcel -> opposite sign to fluid
            if (twoWayCoupling_) {
                const Vector2 dragImpulse = ((nextVel - prevVel) - buoyAccel * subDt) *
                    (p.mass * static_cast<double>(p.particleCount));
                sources_.momentum[c] -= dragImpulse / (mesh_.cells[c].volume * context.dt);
            }

            int nextCell = locateCell(nextPos, c);
            if (nextCell < 0) {
                // Find nearest boundary face of current cell to reflect / trap / escape
                int hitFace = -1;
                double minDist = 1.0e300;
                for (int faceIdx : mesh_.cells[c].faces) {
                    const Face& face = mesh_.faces[faceIdx];
                    if (!face.isBoundary()) continue;
                    const double d = std::abs(dot(nextPos - face.centre, face.normal));
                    if (d < minDist) { minDist = d; hitFace = faceIdx; }
                }
                if (hitFace >= 0 && wallMode_ == "reflect") {
                    const Face& face = mesh_.faces[hitFace];
                    const double vn = dot(nextVel, face.normal);
                    p.velocity = nextVel - face.normal * ((1.0 + restitution_) * vn);
                    const double pen = dot(nextPos - face.centre, face.normal);
                    p.position = pen > 0.0 ? nextPos - face.normal * (2.0 * pen) : p.position;
                    p.cell = locateCell(p.position, c);
                    if (p.cell < 0) { p.position = mesh_.cells[c].centre; p.cell = c; }
                } else if (wallMode_ == "trap") {
                    p.velocity = {};
                    p.active = false;
                } else {
                    p.position = nextPos;
                    p.velocity = nextVel;
                    p.active = false;
                    p.cell = -1;
                }
            } else {
                p.position = nextPos;
                p.velocity = nextVel;
                p.cell = nextCell;
            }
        }
        if (p.active && p.cell >= 0) {
            concentration_[p.cell] += (p.mass * static_cast<double>(p.particleCount)) / mesh_.cells[p.cell].volume;
        }
    }

    change_ = 0.0;
    for (std::size_t i = 0; i < parcels_.size() && i < work.size(); ++i) {
        change_ = std::max(change_, norm(work[i].position - parcels_[i].position));
    }
    parcels_ = std::move(work);
    for (std::size_t c = 0; c < nCells; ++c) momentumSourceField_[c] = sources_.momentum[c];
    lastTime_ = context.time + context.dt;
}

Vector2 DpmModel::momentumSource(std::size_t cell) const {
    return twoWayCoupling_ ? sources_.momentum[cell] : Vector2{};
}

void DpmModel::updateTimeHistory() {
    oldParcels_ = parcels_;
    writeTrajectorySnapshot(lastTime_, trajectoryHeaderWritten_);
    trajectoryHeaderWritten_ = true;
}

void DpmModel::saveState() {
    savedParcels_ = parcels_;
    savedOldParcels_ = oldParcels_;
}

void DpmModel::restoreState() {
    if (savedParcels_.empty()) return;
    parcels_ = savedParcels_;
    oldParcels_ = savedOldParcels_;
}

void DpmModel::appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                                  std::map<std::string, const VectorField*>& vectors) const {
    scalars["dpm_concentration"] = &concentration_;
    vectors["dpm_momentum_source"] = &momentumSourceField_;
}

// ============================================================================
// Factory
// ============================================================================
std::unique_ptr<MultiphaseModel> makeMultiphaseModel(const Mesh& mesh, const Config& config,
                                                     const std::filesystem::path& caseDirectory) {
    const std::string model = lowercase(config.get("multiphase_model", "none"));
    if (model == "none" || model == "off") return nullptr;
    if (model == "vof") return std::make_unique<VofModel>(mesh, config);
    if (model == "dpm" || model == "euler_lagrange" || model == "euler-lagrange") {
        return std::make_unique<DpmModel>(mesh, config, caseDirectory);
    }
    if (model == "euler_euler" || model == "euler-euler" || model == "multi_fluid") {
        return std::make_unique<EulerEulerModel>(mesh, config);
    }
    if (model == "asm" || model == "algebraic_slip" || model == "algebraic-slip" || model == "mixture") {
        return std::make_unique<AlgebraicSlipModel>(mesh, config);
    }
    throw std::runtime_error("Unknown multiphase_model: " + model);
}

} // namespace mp
