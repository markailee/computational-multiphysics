#include "coupling/CoupledSolver.hpp"

#include "acoustic/AcousticSolver.hpp"
#include "coupling/CoupledPhysics.hpp"
#include "coupling/CouplingKernel.hpp"
#include "coupling/CouplingSchemes.hpp"
#include "coupling/InterfaceMapper.hpp"
#include "elastic/ElasticSolver.hpp"
#include "flow/SimpleSolver.hpp"
#include "heat/SolidHeatSolver.hpp"
#include "mesh/GmshReader.hpp"
#include "neutron/NeutronSolver.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace mp {
namespace {

std::vector<int> parsePatchList(const Mesh& mesh, const std::string& listStr,
                                const std::string& optionName = "fixed_patches") {
    std::vector<int> indices;
    std::istringstream input(listStr);
    std::string name;
    while (input >> name) {
        const int idx = mesh.patchIndex(name);
        if (idx < 0) throw std::runtime_error("Unknown patch in " + optionName + ": " + name);
        indices.push_back(idx);
    }
    return indices;
}

bool meshesCoincide(const Mesh& a, const Mesh& b, double tol = 1.0e-10) {
    if (a.nodes.size() != b.nodes.size() ||
        a.cells.size() != b.cells.size() ||
        a.faces.size() != b.faces.size()) {
        return false;
    }
    for (std::size_t n = 0; n < a.nodes.size(); ++n) {
        if (norm(a.nodes[n] - b.nodes[n]) > tol) return false;
    }
    return true;
}


Mesh loadMeshFromConfig(const Config& cfg, const std::filesystem::path& cfgDir) {
    // Sub-case files are stand-alone case.in files; these keys only matter when run alone.
    cfg.markUsed("physics");
    cfg.markUsed("output");
    std::filesystem::path m = cfg.require("mesh");
    if (m.is_relative()) m = cfgDir / m;
    return readGmsh(m);
}

} // namespace

CoupledSolver::CoupledSolver(const Config& config, std::filesystem::path caseDirectory)
    : config_(config), caseDirectory_(std::move(caseDirectory)),
      couplingType_(lowercase(config.require("coupling_type"))) {}

std::filesystem::path CoupledSolver::resolvePath(const std::string& pathStr) const {
    std::filesystem::path p(pathStr);
    return p.is_absolute() ? p : caseDirectory_ / p;
}

void CoupledSolver::run() {
    if (couplingType_ == "flow_heat" || couplingType_ == "cht") {
        runFlowHeat();
    } else if (couplingType_ == "flow_structure" || couplingType_ == "fsi") {
        runFlowStructure();
    } else if (couplingType_ == "flow_acoustic" || couplingType_ == "aeroacoustic") {
        runFlowAcoustic();
    } else if (couplingType_ == "structure_acoustic" || couplingType_ == "vibroacoustic") {
        runStructureAcoustic();
    } else if (couplingType_ == "flow_heat_structure" || couplingType_ == "ftsi") {
        runFlowHeatStructure();
    } else if (couplingType_ == "neutron_flow_heat_msr" || couplingType_ == "msr") {
        runNeutronFlowHeatMsr();
    } else if (couplingType_ == "neutron_flow_heat_pwr" || couplingType_ == "pwr") {
        runNeutronFlowHeatPwr();
    } else if (couplingType_ == "ale_gcl" || couplingType_ == "gcl") {
        runAleGclTest();
    } else {
        throw std::runtime_error("Unknown coupling_type: " + couplingType_);
    }
}

// ============================================================================
// 1. Flow-Heat (Conjugate Heat Transfer, CHT)
//    Segment-wise strictly conservative harmonic-conductance interface
//    temperature elimination (unconditionally stable for arbitrary k_s/k_f,
//    graded non-matching meshes, curved/closed interfaces, and R_c >= 0)
// ============================================================================
void CoupledSolver::runFlowHeat() {
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    const std::filesystem::path solidCfgPath = resolvePath(config_.require("solid_heat_case"));
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);
    Config solidCfg(solidCfgPath);
    ConfigAudit solidCfgAudit(solidCfg, std::cerr);

    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());
    Mesh solidMesh = loadMeshFromConfig(solidCfg, solidCfgPath.parent_path());

    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    SolidHeatSolver solid(solidMesh, solidCfg, solidCfgPath.parent_path());
    flow.initialize();
    solid.initialize();

    const int flowPatch = flowMesh.patchIndex(config_.require("flow_interface_patch"));
    const int solidPatch = solidMesh.patchIndex(config_.require("solid_interface_patch"));
    if (flowPatch < 0 || solidPatch < 0) {
        throw std::runtime_error("Invalid CHT interface patch name");
    }

    InterfaceMapper mapper(flowMesh, flowPatch, solidMesh, solidPatch);
    const int maxCouplingIters = config_.integer("max_coupling_iterations", 80);
    const double tol = config_.number("coupling_tolerance", 1.0e-7);
    const double relax = config_.number("coupling_relaxation", 0.8);
    const double contactResistance = config_.number("contact_resistance", 0.0);
    const int flowSubIters = config_.integer("flow_sub_iterations", 40);
    const int solidSubIters = config_.integer("solid_sub_iterations", 40);
    const bool isTransient = config_.boolean("transient", false);

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);
    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "step,time,iteration,interface_temp_change,fluid_heat_rate,solid_heat_rate,flux_imbalance_rel,mean_interface_temp\n";

    FlowPhysics flowPhysics(flow);
    SolidHeatPhysics solidPhysics(solid);
    ChtInterface cht(flow, solid, flowMesh, flowPatch, solidMesh, solidPatch, mapper, contactResistance);
    ChtScheme scheme(cht, flowPhysics, solidPhysics, {tol, flowSubIters, solidSubIters}, hist);
    CouplingKernel kernel({&flowPhysics, &solidPhysics}, std::vector<double>(cht.stateSize(), 300.0),
                          {maxCouplingIters, relax, 0.2, 2.5, false});

    if (!isTransient) {
        kernel.runStep(scheme, {0, 0.0, 0.0, false});
    } else {
        const TimeSchedule schedule = TimeSchedule::fromEndTime(config_.number("end_time", 1.0),
                                                                config_.number("dt", 0.05));
        for (int s = 1; s <= schedule.steps; ++s) {
            kernel.runStep(scheme, {s, s * schedule.dt, schedule.dt, true});
        }
    }

    flow.write(outDir / "flow.plt");
    solid.write(outDir / "solid_heat.plt");
    std::ofstream prof(outDir / "cht_interface_profile.csv");
    prof << std::setprecision(12) << std::scientific << "x,y,T_fluid_face,q_fluid,T_solid_mapped,q_solid_mapped\n";
    const std::vector<double> qFluid = flow.boundaryHeatFluxes(flowPatch);
    const std::vector<double> tSolidOnFluid = mapper.mapFaceToFaceReverse(solid.boundaryFaceTemperatures(solidPatch));
    const std::vector<double> qSolidOnFluid = mapper.mapFaceToFaceReverse(solid.boundaryHeatFluxes(solidPatch));
    const auto& fFaces = flowMesh.patches[flowPatch].faces;
    const std::vector<double>& tFlowFace = cht.flowFaceTemperatures();
    for (std::size_t i = 0; i < fFaces.size(); ++i) {
        const Vector2& c = flowMesh.faces[fFaces[i]].centre;
        prof << c.x << ',' << c.y << ',' << tFlowFace[i] << ',' << qFluid[i] << ','
             << tSolidOnFluid[i] << ',' << qSolidOnFluid[i] << '\n';
    }
}

// ============================================================================
// 2. Flow-Structure Interaction (FSI)
//    Partitioned tight Picard + Aitken dynamic relaxation + ALE/GCL mesh motion
//    + virtual-work-consistent (force & moment conserving) nodal load transfer
// ============================================================================
void CoupledSolver::runFlowStructure() {
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    const std::filesystem::path structCfgPath = resolvePath(config_.require("structure_case"));
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);
    Config structCfg(structCfgPath);
    ConfigAudit structCfgAudit(structCfg, std::cerr);

    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());
    Mesh structMesh = loadMeshFromConfig(structCfg, structCfgPath.parent_path());
    const std::vector<Vector2> flowRefNodes = flowMesh.nodes;

    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    ElasticSolver structure(structMesh, structCfg, structCfgPath.parent_path());
    flow.initialize();
    structure.initialize();

    const int flowPatch = flowMesh.patchIndex(config_.require("flow_interface_patch"));
    const int structPatch = structMesh.patchIndex(config_.require("structure_interface_patch"));
    if (flowPatch < 0 || structPatch < 0) throw std::runtime_error("Invalid FSI interface patch");

    FsiScheme::Settings settings;
    settings.fixedFlowPatches = parsePatchList(flowMesh, config_.get("flow_fixed_patches", ""), "flow_fixed_patches");
    settings.slideXFlowPatches = parsePatchList(flowMesh, config_.get("flow_slide_x_patches", ""), "flow_slide_x_patches");
    settings.slideYFlowPatches = parsePatchList(flowMesh, config_.get("flow_slide_y_patches", ""), "flow_slide_y_patches");
    settings.enableALE = config_.boolean("ale_mesh_motion", true);
    settings.useNodalTraction = config_.boolean("virtual_work_traction", true);
    const bool isTransient = config_.boolean("transient", false);
    settings.maxIterations = config_.integer("max_coupling_iterations", 40);
    settings.tolerance = config_.number("coupling_tolerance", 1.0e-7);
    const double initOmega = config_.number("coupling_relaxation", 0.5);
    settings.flowSubIterations = config_.integer("flow_sub_iterations", 150);
    settings.smoothIterations = config_.integer("ale_smooth_iterations", 250);
    const int outputInterval = config_.integer("output_interval", 0);

    InterfaceMapper flowToStruct(flowMesh, flowPatch, structMesh, structPatch);
    InterfaceMapper structToFlow(structMesh, structPatch, flowMesh, flowPatch);

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);
    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "step,time,iteration,disp_residual,aitken_omega,fluid_force_x,fluid_force_y,"
            "struct_force_x,struct_force_y,max_struct_disp,struct_energy,pressure_level\n";

    FlowPhysics flowPhysics(flow);
    ElasticPhysics structurePhysics(structure);
    FsiScheme scheme(flow, structure, flowPhysics, structurePhysics, flowMesh, flowRefNodes, structMesh,
                     flowPatch, structPatch, flowToStruct, structToFlow, settings, hist);
    CouplingKernel kernel({&flowPhysics, &structurePhysics}, std::vector<double>(scheme.stateSize(), 0.0),
                          {settings.maxIterations, initOmega, 0.05, 1.0, false});

    if (!isTransient) {
        kernel.runStep(scheme, {0, 0.0, 0.0, false});
    } else {
        const TimeSchedule schedule = TimeSchedule::fromEndTime(config_.number("end_time", 0.5),
                                                                config_.number("dt", 0.01));
        for (int s = 1; s <= schedule.steps; ++s) {
            kernel.runStep(scheme, {s, s * schedule.dt, schedule.dt, true});
            if (outputInterval > 0 && s % outputInterval == 0) {
                flow.write(outDir / ("flow_" + std::to_string(s) + ".plt"));
                structure.writeStepOutputs(outDir / ("structure_" + std::to_string(s) + ".plt"), false);
            }
        }
    }

    flow.write(outDir / "flow.plt");
    structure.writeStepOutputs(outDir / "structure.plt", false);
}

// ============================================================================
// 3. Flow-Acoustic (Multi-Region Aeroacoustics)
//    Direct in-memory transfer of background (rho, c(T), U) from flow region to
//    vertex-centered FVM acoustic region + optional exact second-derivative
//    pressure source (-1/(rho*c^2) d^2P/dt^2) and live in-memory Curle dipole
// ============================================================================
void CoupledSolver::runFlowAcoustic() {
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    const std::filesystem::path acCfgPath = resolvePath(config_.require("acoustic_case"));
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);
    Config acCfg(acCfgPath);
    ConfigAudit acCfgAudit(acCfg, std::cerr);

    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());
    Mesh acMesh = loadMeshFromConfig(acCfg, acCfgPath.parent_path());

    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    AcousticSolver acoustic(acMesh, acCfg, acCfgPath.parent_path());
    flow.initialize();

    const bool isTransientFlow = config_.boolean("transient_flow", false);
    const double soundSpeed = config_.number("sound_speed", acCfg.number("sound_speed", 1.0));
    const bool tempSoundSpeed = config_.boolean("temperature_sound_speed", flow.isCompressible());
    const bool updateBackground = config_.boolean("update_background", false);
    const int bgUpdateInterval = std::max(1, config_.integer("background_update_interval", 1));
    const double sourceScale = config_.number("pressure_rate_source_scale", 0.0);
    const std::string dipolePatchName = config_.get("dipole_patch", "");
    const int dipolePatch = dipolePatchName.empty() ? -1 : flowMesh.patchIndex(dipolePatchName);
    if (!dipolePatchName.empty() && dipolePatch < 0) {
        throw std::runtime_error("Unknown dipole_patch in flow_acoustic: " + dipolePatchName);
    }
    const double dipoleStartTime = config_.number("dipole_start_time", 0.0);
    const bool dipoleSubtractMean = config_.boolean("dipole_subtract_mean", true);
    const Vector2 fixedDipoleMean = config_.vector("dipole_mean_force", {});
    const bool hasFixedDipoleMean = config_.has("dipole_mean_force");

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);

    auto computeFlowSoundSpeed = [&]() -> std::vector<double> {
        std::vector<double> cFlow(flowMesh.cells.size(), soundSpeed);
        if (tempSoundSpeed && flow.energy()) {
            const auto& tVals = flow.energy()->temperature().values();
            const auto& cpVals = flow.heatCapacityField();
            const auto& rVals = flow.gasConstantField();
            const double cfgGamma = config_.number("gamma", 1.4);
            const double cfgR = config_.number("gas_constant", 287.05);
            for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
                double gasR = (c < rVals.size() && rVals[c] > 0.0) ? rVals[c] : cfgR;
                double gamma = cfgGamma;
                if (c < cpVals.size() && cpVals[c] > gasR * 1.01) {
                    gamma = cpVals[c] / (cpVals[c] - gasR);
                }
                cFlow[c] = std::sqrt(std::max(gamma * gasR * tVals[c], 1.0e-12));
            }
        }
        return cFlow;
    };

    double maxAcousticSpeed = soundSpeed;
    auto transferBackground = [&]() {
        const std::vector<double> mappedRho = InterfaceMapper::mapCellScalarVolume(
            flowMesh, flow.densityField(), acMesh, 1.0);
        const std::vector<Vector2> mappedVel = InterfaceMapper::mapCellVectorVolume(
            flowMesh, flow.velocity().values(), acMesh, {});
        const std::vector<double> cFlow = computeFlowSoundSpeed();
        const std::vector<double> mappedC = tempSoundSpeed
            ? InterfaceMapper::mapCellScalarVolume(flowMesh, cFlow, acMesh, soundSpeed)
            : std::vector<double>(acMesh.cells.size(), soundSpeed);
        maxAcousticSpeed = 0.0;
        for (std::size_t c = 0; c < acMesh.cells.size(); ++c) {
            maxAcousticSpeed = std::max(maxAcousticSpeed, mappedC[c] + norm(mappedVel[c]));
        }
        acoustic.setCellProperties(mappedRho, mappedC, mappedVel);
    };

    if (!isTransientFlow) {
        flow.solveSteadyStep(flowCfg.integer("maximum_iterations", 1500));
        transferBackground();
        acoustic.initialize();
        const double endTime = config_.number("end_time", acCfg.number("end_time", 1.0));
        const double dt = config_.number("dt", acCfg.number("dt", 0.005));
        const int steps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
        const double stepDt = endTime / steps;

        std::ofstream hist(outDir / "coupling_history.csv");
        hist << std::setprecision(12) << std::scientific
             << "step,time,max_abs_p,acoustic_energy,physical_energy\n";
        for (int s = 1; s <= steps; ++s) {
            acoustic.advance(stepDt);
            double maxP = 0.0;
            for (double p : acoustic.pressure()) maxP = std::max(maxP, std::abs(p));
            hist << s << ',' << acoustic.currentTime() << ',' << maxP << ','
                 << acoustic.acousticEnergy() << ',' << acoustic.physicalEnergy() << '\n';
        }
        flow.write(outDir / "flow.plt");
        acoustic.writeStepOutputs(outDir / "acoustic.plt", false,
                                  maxAcousticSpeed * stepDt / std::max(acoustic.minEdge(), 1.0e-15));
        return;
    }

    // Synchronized transient flow -> acoustic coupling
    transferBackground();
    acoustic.initialize();
    const double endTime = config_.number("end_time", 1.0);
    const double dt = config_.number("dt", 0.005);
    const int steps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
    const double stepDt = endTime / steps;
    const int flowSubIters = config_.integer("flow_sub_iterations", 50);

    std::vector<double> prevFlowP = flow.pressure().values();
    std::vector<double> prevPrevFlowP = prevFlowP;
    Vector2 runningForceMean;
    int runningForceCount = 0;

    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "step,time,max_abs_p,acoustic_energy,physical_energy,max_source,dipole_fx,dipole_fy\n";
    for (int s = 1; s <= steps; ++s) {
        flow.advanceCoupledStep(stepDt, flowSubIters);
        if (updateBackground && (s % bgUpdateInterval == 0)) {
            transferBackground();
        }
        double maxSrc = 0.0;
        if (sourceScale != 0.0) {
            const std::vector<double> cFlow = computeFlowSoundSpeed();
            std::vector<double> d2pdt2(flowMesh.cells.size(), 0.0);
            if (s >= 2) {
                const double invDt2 = 1.0 / (stepDt * stepDt);
                for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
                    const double rho = flow.densityField()[c];
                    const double cc = cFlow[c];
                    const double pdd = (flow.pressure()[c] - 2.0 * prevFlowP[c] + prevPrevFlowP[c]) * invDt2;
                    d2pdt2[c] = -sourceScale * pdd / (rho * cc * cc);
                }
            }
            const std::vector<double> nodalRate = InterfaceMapper::mapCellToNodeVolume(flowMesh, d2pdt2, acMesh);
            std::vector<double> nodalSource(acMesh.nodes.size(), 0.0);
            for (std::size_t n = 0; n < acMesh.nodes.size(); ++n) {
                nodalSource[n] = nodalRate[n] * acoustic.nodalArea()[n];
                maxSrc = std::max(maxSrc, std::abs(nodalSource[n]));
            }
            acoustic.setExternalNodalSource(nodalSource);
        }
        Vector2 dipoleF;
        if (dipolePatch >= 0) {
            const double tNow = s * stepDt;
            const Vector2 rawForce = flow.patchForce(dipolePatch).total;
            if (tNow >= dipoleStartTime) {
                ++runningForceCount;
                if (hasFixedDipoleMean) {
                    dipoleF = rawForce - fixedDipoleMean;
                } else if (dipoleSubtractMean) {
                    runningForceMean += (rawForce - runningForceMean) / static_cast<double>(runningForceCount);
                    dipoleF = rawForce - runningForceMean;
                } else {
                    dipoleF = rawForce;
                }
            }
            acoustic.setLiveFlowForce(dipoleF);
        }

        acoustic.advance(stepDt);
        prevPrevFlowP = prevFlowP;
        prevFlowP = flow.pressure().values();
        flow.commitTimeStep(stepDt);

        double maxP = 0.0;
        for (double p : acoustic.pressure()) maxP = std::max(maxP, std::abs(p));
        hist << s << ',' << acoustic.currentTime() << ',' << maxP << ','
             << acoustic.acousticEnergy() << ',' << acoustic.physicalEnergy() << ','
             << maxSrc << ',' << dipoleF.x << ',' << dipoleF.y << '\n';
    }
    flow.write(outDir / "flow.plt");
    acoustic.writeStepOutputs(outDir / "acoustic.plt", false,
                              maxAcousticSpeed * stepDt / std::max(acoustic.minEdge(), 1.0e-15));
}

// ============================================================================
// 4. Structure-Acoustic (Two-Way Vibroacoustics)
//    Implicit partitioned Newmark-Newmark with Aitken relaxation between
//    vertex-centered FVM ElasticSolver and vertex-centered FVM AcousticSolver
//    Uses virtual-work nodal pressure loads, curved-interface vector acceleration
//    projection, and tracks true physical acoustic energy E_a + E_s.
// ============================================================================
void CoupledSolver::runStructureAcoustic() {
    const std::filesystem::path structCfgPath = resolvePath(config_.require("structure_case"));
    const std::filesystem::path acCfgPath = resolvePath(config_.require("acoustic_case"));
    Config structCfg(structCfgPath);
    ConfigAudit structCfgAudit(structCfg, std::cerr);
    Config acCfg(acCfgPath);
    ConfigAudit acCfgAudit(acCfg, std::cerr);

    Mesh structMesh = loadMeshFromConfig(structCfg, structCfgPath.parent_path());
    Mesh acMesh = loadMeshFromConfig(acCfg, acCfgPath.parent_path());

    ElasticSolver structure(structMesh, structCfg, structCfgPath.parent_path());
    AcousticSolver acoustic(acMesh, acCfg, acCfgPath.parent_path());
    structure.initialize();
    acoustic.initialize();

    const int structPatch = structMesh.patchIndex(config_.require("structure_interface_patch"));
    const int acPatch = acMesh.patchIndex(config_.require("acoustic_interface_patch"));
    if (structPatch < 0 || acPatch < 0) throw std::runtime_error("Invalid structure-acoustic interface patch");

    InterfaceMapper acToStruct(acMesh, acPatch, structMesh, structPatch);
    InterfaceMapper structToAc(structMesh, structPatch, acMesh, acPatch);

    const TimeSchedule schedule = TimeSchedule::fromEndTime(config_.number("end_time", 1.0),
                                                            config_.number("dt", 0.005));
    const int maxCouplingIters = config_.integer("max_coupling_iterations", 25);
    StructureAcousticScheme::Settings settings;
    settings.tolerance = config_.number("coupling_tolerance", 1.0e-8);
    const double initOmega = config_.number("coupling_relaxation", 0.7);
    settings.useNodalPressure = config_.boolean("virtual_work_traction", true);
    settings.totalSteps = schedule.steps;

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);
    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "step,time,iterations,pressure_residual,interface_disp_x,interface_disp_y,interface_pressure,"
            "struct_energy,acoustic_energy,total_energy,struct_energy_plus_work,interface_power,work_transferred\n";

    ElasticPhysics structurePhysics(structure);
    AcousticPhysics acousticPhysics(acoustic);
    StructureAcousticScheme scheme(structure, acoustic, structurePhysics, acousticPhysics, structMesh, acMesh,
                                   structPatch, acPatch, acToStruct, structToAc, settings, hist);
    // The structural and acoustic trial steps commit internally; each pass therefore starts
    // from a restored snapshot, including the first one.
    CouplingKernel kernel({&structurePhysics, &acousticPhysics}, std::vector<double>(scheme.stateSize(), 0.0),
                          {maxCouplingIters, initOmega, 0.05, 1.0, true});

    for (int s = 1; s <= schedule.steps; ++s) {
        kernel.runStep(scheme, {s, s * schedule.dt, schedule.dt, true});
    }

    structure.writeStepOutputs(outDir / "structure.plt", false);
    acoustic.writeStepOutputs(outDir / "acoustic.plt", false, 0.0);
}

// ============================================================================
// 5. Flow-Heat-Structure (3-Field Multi-Region FTSI)
//    Fluid (SIMPLE+Energy) <-> SolidHeat (conservative CHT) -> Structure
//    (Thermoelastic + virtual-work fluid tractions) -> simultaneous ALE update
//    of BOTH fluid mesh and solid-heat mesh (eliminating interface gap!)
// ============================================================================
void CoupledSolver::runFlowHeatStructure() {
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    const std::filesystem::path heatCfgPath = resolvePath(config_.require("solid_heat_case"));
    const std::filesystem::path structCfgPath = resolvePath(config_.require("structure_case"));
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);
    Config heatCfg(heatCfgPath);
    ConfigAudit heatCfgAudit(heatCfg, std::cerr);
    Config structCfg(structCfgPath);
    ConfigAudit structCfgAudit(structCfg, std::cerr);

    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());
    Mesh solidHeatMesh = loadMeshFromConfig(heatCfg, heatCfgPath.parent_path());
    Mesh structMesh = loadMeshFromConfig(structCfg, structCfgPath.parent_path());
    const std::vector<Vector2> flowRefNodes = flowMesh.nodes;
    const std::vector<Vector2> solidHeatRefNodes = solidHeatMesh.nodes;
    const bool sameSolidMesh = meshesCoincide(solidHeatMesh, structMesh);

    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    SolidHeatSolver solidHeat(solidHeatMesh, heatCfg, heatCfgPath.parent_path());
    ElasticSolver structure(structMesh, structCfg, structCfgPath.parent_path());
    flow.initialize();
    solidHeat.initialize();
    structure.initialize();

    const int flowPatch = flowMesh.patchIndex(config_.require("flow_interface_patch"));
    const int heatPatch = solidHeatMesh.patchIndex(config_.require("solid_heat_interface_patch"));
    const int structPatch = structMesh.patchIndex(config_.require("structure_interface_patch"));
    if (flowPatch < 0 || heatPatch < 0 || structPatch < 0) {
        throw std::runtime_error("Invalid FTSI interface patch");
    }

    const std::vector<int> fixedFlowPatches = parsePatchList(flowMesh, config_.get("flow_fixed_patches", ""), "flow_fixed_patches");
    const std::vector<int> slideXFlowPatches = parsePatchList(flowMesh, config_.get("flow_slide_x_patches", ""), "flow_slide_x_patches");
    const std::vector<int> slideYFlowPatches = parsePatchList(flowMesh, config_.get("flow_slide_y_patches", ""), "flow_slide_y_patches");
    const std::vector<int> fixedHeatPatches = parsePatchList(solidHeatMesh, config_.get("solid_heat_fixed_patches", ""), "solid_heat_fixed_patches");
    const bool enableALE = config_.boolean("ale_mesh_motion", true);
    const bool deformSolidHeat = config_.boolean("deform_solid_heat_mesh", true);
    const bool useNodalTraction = config_.boolean("virtual_work_traction", true);
    const double contactResistance = config_.number("contact_resistance", 0.0);
    const int maxOuterIters = config_.integer("max_outer_iterations", 15);
    const int maxChtIters = config_.integer("max_cht_iterations", 60);
    const double chtTol = config_.number("cht_tolerance", 1.0e-7);
    const double dispTol = config_.number("coupling_tolerance", 1.0e-7);
    const double chtRelax = config_.number("cht_relaxation", 0.8);
    const double dispRelax = config_.number("coupling_relaxation", 0.5);
    const int flowSubIters = config_.integer("flow_sub_iterations", 60);
    const int solidSubIters = config_.integer("solid_sub_iterations", 40);
    const int smoothIters = config_.integer("ale_smooth_iterations", 250);
    const double hThick = structure.thickness();

    InterfaceMapper flowToHeat(flowMesh, flowPatch, solidHeatMesh, heatPatch);
    InterfaceMapper flowToStruct(flowMesh, flowPatch, structMesh, structPatch);
    InterfaceMapper structToFlow(structMesh, structPatch, flowMesh, flowPatch);
    std::unique_ptr<InterfaceMapper> structToHeat;
    if (!sameSolidMesh) {
        structToHeat = std::make_unique<InterfaceMapper>(structMesh, structPatch, solidHeatMesh, heatPatch);
    }

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);
    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "outer_iter,cht_iters,temp_residual,flux_imbalance_rel,disp_residual,"
            "max_struct_disp,mean_interface_temp,fluid_force_x,fluid_force_y,struct_force_x,struct_force_y\n";

    // The inner conductive-heat-transfer iteration is the same algorithm as the stand-alone
    // CHT coupling (see ChtInterface). `flowToHeat` is re-assigned after every ALE update.
    ChtInterface cht(flow, solidHeat, flowMesh, flowPatch, solidHeatMesh, heatPatch, flowToHeat, contactResistance);
    std::vector<double> tCombined(cht.stateSize(), 300.0);
    AitkenRelaxation chtAitken(chtRelax, 0.2, 2.5);

    std::vector<Vector2> zeroStruct(structMesh.nodes.size());
    const auto initNodes = structToFlow.mapNodesToTargetPatchNodes(zeroStruct);
    const std::size_t nIfNodes = initNodes.size();
    std::vector<double> relaxedDisp(2 * nIfNodes, 0.0);
    std::vector<Vector2> relaxedStructNodes(structMesh.nodes.size());
    AitkenRelaxation aitken(dispRelax, 0.05, 1.0);
    ClosedVolumeConstraint volume(flow, flowMesh, flowPatch, structMesh, structPatch, flowToStruct, structToFlow,
                                  enableALE);

    for (int outer = 1; outer <= maxOuterIters; ++outer) {
        // Stage 1: Tight conservative CHT loop between Fluid and SolidHeat with Aitken acceleration
        chtAitken.reset();
        int chtUsed = 0;
        double chtChange = 0.0;
        double fluxImbal = 0.0;
        double meanT = 0.0;
        for (int iter = 1; iter <= maxChtIters; ++iter) {
            chtUsed = iter;
            const std::vector<double> tPred = cht.predict();
            chtChange = cht.relaxAndApply(tCombined, tPred, chtAitken);
            flow.solveSteadyStep(flowSubIters);
            solidHeat.solveSteadyStep(solidSubIters);

            const ChtInterface::Measurement measured = cht.measure();
            fluxImbal = measured.relImbalance;
            meanT = measured.meanT;
            if (iter >= 3 && chtChange < chtTol && fluxImbal < 1.0e-5) break;
        }

        // Stage 2: Transfer solid temperature + fluid Cauchy tractions to thermoelastic structure
        std::vector<double> structNodalT;
        if (sameSolidMesh) {
            structNodalT = solidHeat.nodalTemperature();
        } else {
            structNodalT = InterfaceMapper::mapCellToNodeVolume(
                solidHeatMesh, solidHeat.temperature().values(), structMesh);
        }
        structure.setNodalTemperature(structNodalT);

        const std::vector<Vector2> fluidTractions = flow.boundaryTractions(flowPatch);
        const Vector2 totalFf = patchVectorIntegral(flowMesh, flowPatch, fluidTractions) * hThick;
        Vector2 totalFs;
        if (useNodalTraction) {
            const std::vector<Vector2> nodalForces = flowToStruct.mapTractionToTargetNodes(
                flowMesh, flowPatch, structMesh, structPatch, fluidTractions);
            totalFs = sumVector(nodalForces) * hThick;
            structure.clearCouplingLoads();
            structure.setExternalNodalForces(nodalForces);
        } else {
            const std::vector<Vector2> structTractions = flowToStruct.mapFaceToFaceConservative(
                flowMesh, flowPatch, structMesh, structPatch, fluidTractions);
            totalFs = patchVectorIntegral(structMesh, structPatch, structTractions) * hThick;
            structure.clearCouplingLoads();
            structure.setBoundaryTraction(structPatch, structTractions);
        }
        volume.constrain(structure, relaxedDisp);
        structure.solveSteadyStep();
        const Vector2 levelForce = volume.levelForce(structure);

        // Stage 3: Consistent ALE update of BOTH fluid mesh AND solidHeat mesh
        std::vector<Vector2> structDisp(structMesh.nodes.size());
        for (std::size_t n = 0; n < structMesh.nodes.size(); ++n) {
            structDisp[n] = structure.nodalDisplacement(static_cast<int>(n));
        }
        const auto predNodes = structToFlow.mapNodesToTargetPatchNodes(structDisp);
        std::vector<double> predVec(2 * nIfNodes, 0.0);
        for (std::size_t k = 0; k < nIfNodes; ++k) {
            predVec[2 * k] = predNodes[k].second.x;
            predVec[2 * k + 1] = predNodes[k].second.y;
        }
        const double resNorm = aitken.update(relaxedDisp, predVec);
        const double relDispRes = resNorm / std::max(vecNorm(predVec), 1.0e-12);
        const double om = aitken.omega();
        for (std::size_t n = 0; n < structMesh.nodes.size(); ++n) {
            relaxedStructNodes[n] = relaxedStructNodes[n] * (1.0 - om) + structDisp[n] * om;
        }

        if (enableALE) {
            std::vector<std::pair<int, Vector2>> ifDisp(nIfNodes);
            for (std::size_t k = 0; k < nIfNodes; ++k) {
                ifDisp[k] = {predNodes[k].first, {relaxedDisp[2 * k], relaxedDisp[2 * k + 1]}};
            }
            const auto updatedFlowNodes = InterfaceMapper::smoothMeshNodes(
                flowMesh, flowRefNodes, ifDisp, fixedFlowPatches, smoothIters,
                slideXFlowPatches, slideYFlowPatches);
            flow.setMeshMotion(updatedFlowNodes, 0.0);

            if (deformSolidHeat) {
                if (sameSolidMesh) {
                    for (std::size_t n = 0; n < solidHeatMesh.nodes.size(); ++n) {
                        solidHeatMesh.nodes[n] = solidHeatRefNodes[n] + relaxedStructNodes[n];
                    }
                } else {
                    const auto heatIfDisp = structToHeat->mapNodesToTargetPatchNodes(relaxedStructNodes);
                    solidHeatMesh.nodes = InterfaceMapper::smoothMeshNodes(
                        solidHeatMesh, solidHeatRefNodes, heatIfDisp, fixedHeatPatches, smoothIters);
                }
                solidHeatMesh.recomputeGeometry();
                solidHeat.updateMeshGeometry();
            }
            // Refresh CHT overlap weights on the co-deformed interface
            flowToHeat = InterfaceMapper(flowMesh, flowPatch, solidHeatMesh, heatPatch);
        }

        hist << outer << ',' << chtUsed << ',' << chtChange << ',' << fluxImbal << ','
             << relDispRes << ',' << structure.maxDisplacement() << ',' << meanT << ','
             << totalFf.x + levelForce.x << ',' << totalFf.y + levelForce.y << ','
             << totalFs.x + levelForce.x << ',' << totalFs.y + levelForce.y << '\n';

        std::cout << "[FTSI outer " << outer << "] chtIters=" << chtUsed << " fluxImbal=" << fluxImbal
                  << " meanT=" << meanT << " relDispRes=" << relDispRes
                  << " max|u|=" << structure.maxDisplacement() << '\n';

        if (!enableALE || (outer >= 2 && relDispRes < dispTol && chtChange < chtTol && fluxImbal < 5.0e-4)) break;
    }

    flow.write(outDir / "flow.plt");
    solidHeat.write(outDir / "solid_heat.plt");
    structure.writeStepOutputs(outDir / "structure.plt", false);
}

// ============================================================================
// 6. Neutron-Flow-Heat Coupling for Liquid-Fuel Reactor (CNRS 2D MSR Benchmark)
//    Volume source-term coupling + thermal/density cross-section feedback +
//    advected delayed neutron precursor (DNP) transport + buoyancy flow
// ============================================================================
void CoupledSolver::runNeutronFlowHeatMsr() {
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    const std::filesystem::path neutCfgPath = resolvePath(config_.require("neutron_case"));
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);
    Config neutCfg(neutCfgPath);
    ConfigAudit neutCfgAudit(neutCfg, std::cerr);

    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());
    Mesh neutMesh = loadMeshFromConfig(neutCfg, neutCfgPath.parent_path());

    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    NeutronSolver neutron(neutMesh, neutCfg, neutCfgPath.parent_path());
    flow.initialize();
    neutron.initialize();

    if (config_.has("target_power")) {
        neutron.setTargetPower(config_.number("target_power", neutron.targetPower()));
    }
    const double baseSinkCoeff = config_.number("volumetric_heat_sink",
        flow.energy() ? flow.energy()->volumetricHeatSinkCoeff() : 0.0);
    const double baseSinkTemp = config_.number("volumetric_heat_sink_temperature",
        flow.energy() ? flow.energy()->volumetricHeatSinkTemp() : flow.referenceTemperature());
    if (flow.energy() && config_.has("volumetric_heat_sink")) {
        flow.setVolumetricHeatSink(baseSinkCoeff, baseSinkTemp);
    }

    const bool advectPrecursors = config_.boolean("advect_precursors", true);
    const bool thermalFeedback = config_.boolean("thermal_feedback", true);
    const bool coupledFlow = config_.boolean("coupled_flow", true);
    const bool solveTemperature = config_.boolean("solve_temperature", true);
    const bool isTransient = config_.boolean("transient", false);
    const int maxIters = config_.integer("max_coupling_iterations", 60);
    const double tol = config_.number("coupling_tolerance", 1.0e-7);
    const double relax = config_.number("coupling_relaxation", 0.7);
    const int flowSubIters = config_.integer("flow_sub_iterations", 80);
    const int initFlowIters = config_.integer("initial_flow_iterations", 400);
    const double schmidt = config_.number("precursor_schmidt", 0.85);
    const double basePrecDiff = config_.number("precursor_diffusivity", 0.0);

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);

    const bool sameMesh = meshesCoincide(flowMesh, neutMesh);

    auto mapPowerToFlow = [&](const std::vector<double>& qNeut) -> std::vector<double> {
        if (sameMesh) return qNeut;
        return InterfaceMapper::mapCellPowerConservative(neutMesh, qNeut, flowMesh);
    };

    auto updateNeutronFromFlow = [&]() {
        if (advectPrecursors) {
            if (!sameMesh) {
                throw std::runtime_error("Advected DNP transport requires matching flow and neutronics meshes");
            }
            const std::vector<double> volFlux = flow.volumetricFlux();
            const std::vector<double> nuT = flow.effectiveEddyViscosity();
            std::vector<double> dPrec(neutMesh.cells.size(), basePrecDiff);
            for (std::size_t c = 0; c < neutMesh.cells.size(); ++c) {
                dPrec[c] += nuT[c] / std::max(schmidt, 1.0e-6);
            }
            neutron.setFluidTransport(volFlux, dPrec, true);
        }
        if (thermalFeedback && flow.energy()) {
            const std::vector<double>& tFlow = flow.energy()->temperature().values();
            const std::vector<double> rhoFlow = flow.effectiveDensityField();
            std::vector<double> rhoRatioFlow(rhoFlow.size(), 1.0);
            const double rho0 = std::max(flow.referenceDensity(), 1.0e-30);
            for (std::size_t c = 0; c < rhoFlow.size(); ++c) rhoRatioFlow[c] = rhoFlow[c] / rho0;
            const std::vector<double> tNeut = sameMesh ? tFlow
                : InterfaceMapper::mapCellAverageVolume(flowMesh, tFlow, neutMesh, flow.referenceTemperature());
            const std::vector<double> rNeut = sameMesh ? rhoRatioFlow
                : InterfaceMapper::mapCellAverageVolume(flowMesh, rhoRatioFlow, neutMesh, 1.0);
            neutron.setCellThermalState(tNeut, tNeut, rNeut);
        }
    };

    auto solveFlowSpinup = [&](int maxFlowIters) {
        if (isTransient) {
            flow.advanceCoupledStep(1.0e6, maxFlowIters);
            flow.commitTimeStep(0.0);
        } else {
            flow.solveSteadyStep(maxFlowIters);
        }
    };

    if (initFlowIters > 0) {
        solveFlowSpinup(initFlowIters);
    }

    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "iteration,k_eff,reactivity_pcm,delta_k,rel_power_res,rel_temp_res,"
            "total_power,heat_removed,energy_imbal_rel,mean_temp,max_temp,max_vel\n";

    std::vector<double> qRelaxed(neutMesh.cells.size(), 0.0);
    AitkenRelaxation powerAitken(relax, 0.15, 1.2);
    double prevK = 1.0;
    std::vector<double> prevT = flow.energy() ? flow.energy()->temperature().values()
                                              : std::vector<double>(flowMesh.cells.size(), flow.referenceTemperature());

    for (int iter = 1; iter <= maxIters; ++iter) {
        updateNeutronFromFlow();
        const double kEff = neutron.solveCoupledEigenvalue();
        const std::vector<double> qPred = neutron.powerDensity();
        double relPowerRes = 0.0;
        if (iter == 1) {
            qRelaxed = qPred;
            relPowerRes = 1.0;
        } else {
            const double res = powerAitken.update(qRelaxed, qPred);
            relPowerRes = res / std::max(vecNorm(qPred), 1.0e-30);
        }

        if (solveTemperature && flow.energy()) {
            flow.setCellHeatSource(mapPowerToFlow(qRelaxed));
            if (coupledFlow || thermalFeedback || iter == 1) {
                solveFlowSpinup(flowSubIters);
            }
        }

        const double totalPower = neutron.totalPower();
        double heatRemoved = 0.0;
        double meanT = flow.referenceTemperature();
        double maxT = flow.referenceTemperature();
        double totVol = 0.0;
        double maxVel = 0.0;
        double relTempRes = 0.0;
        if (flow.energy()) {
            const auto& tVals = flow.energy()->temperature().values();
            double diff2 = 0.0, norm2 = 0.0;
            meanT = 0.0;
            maxT = 0.0;
            for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
                const double vol = flowMesh.cells[c].volume;
                totVol += vol;
                meanT += vol * tVals[c];
                maxT = std::max(maxT, tVals[c]);
                heatRemoved += vol * baseSinkCoeff * (tVals[c] - baseSinkTemp);
                diff2 += (tVals[c] - prevT[c]) * (tVals[c] - prevT[c]);
                norm2 += tVals[c] * tVals[c];
                maxVel = std::max(maxVel, norm(flow.velocity()[c]));
            }
            meanT /= std::max(totVol, 1.0e-30);
            relTempRes = std::sqrt(diff2) / std::max(std::sqrt(norm2), 1.0e-30);
            prevT = tVals;
        }
        const double energyImbal = (totalPower > 0.0 && baseSinkCoeff > 0.0)
            ? std::abs(totalPower - heatRemoved) / totalPower : 0.0;
        const double deltaK = std::abs(kEff - prevK);
        prevK = kEff;
        const double rhoPcm = 1.0e5 * (kEff - 1.0) / kEff;

        hist << iter << ',' << kEff << ',' << rhoPcm << ',' << deltaK << ','
             << relPowerRes << ',' << relTempRes << ',' << totalPower << ','
             << heatRemoved << ',' << energyImbal << ',' << meanT << ',' << maxT << ',' << maxVel << '\n';

        std::cout << "[MSR N-TH iter " << iter << "] k_eff=" << std::setprecision(8) << kEff
                  << " (" << std::setprecision(5) << rhoPcm << " pcm), relP=" << relPowerRes
                  << ", relT=" << relTempRes << ", meanT=" << meanT << " K, E_imbal=" << energyImbal << '\n';

        if (!thermalFeedback && !coupledFlow) break;
        if (iter >= 2 && deltaK < tol && relPowerRes < tol && relTempRes < tol && energyImbal < 1.0e-4) break;
    }

    if (!isTransient) {
        flow.write(outDir / "flow.plt");
        neutron.writeCoupledOutputs(outDir / "neutron.plt");
        return;
    }

    // Transient MSR N-TH (e.g. CNRS Step 2.1 heat-transfer coefficient perturbation)
    flow.resetTimeHistoryForTransient();
    const double dt = config_.number("dt", 0.05);
    const double endTime = config_.number("end_time", 2.0);
    const int nSteps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
    const double stepDt = endTime / nSteps;
    const double pertAmp = config_.number("sink_perturbation_amplitude", 0.0);
    const double pertFreq = config_.number("sink_perturbation_frequency", 0.0);
    const std::string pertType = lowercase(config_.get("sink_perturbation_type", "sine"));
    const int maxSubIters = config_.integer("max_transient_coupling_iterations", 15);
    const double transTol = config_.number("transient_coupling_tolerance", 1.0e-6);

    neutron.initializeCoupledTransient(true);
    const double p0 = neutron.totalPower();

    std::ofstream thist(outDir / "transient_history.csv");
    thist << std::setprecision(12) << std::scientific
          << "step,time,total_power,relative_power,heat_removed,mean_temp,max_temp,sink_coeff,sub_iters\n";

    auto computeTempStats = [&](double sinkGamma, double& heatRem, double& meanT, double& maxT) {
        heatRem = 0.0;
        meanT = 0.0;
        maxT = 0.0;
        double totVol = 0.0;
        const auto& tVals = flow.energy()->temperature().values();
        for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
            const double vol = flowMesh.cells[c].volume;
            totVol += vol;
            meanT += vol * tVals[c];
            maxT = std::max(maxT, tVals[c]);
            heatRem += vol * sinkGamma * (tVals[c] - baseSinkTemp);
        }
        meanT /= std::max(totVol, 1.0e-30);
    };

    double hRem0 = 0.0, mT0 = 0.0, xT0 = 0.0;
    computeTempStats(baseSinkCoeff, hRem0, mT0, xT0);
    thist << 0 << ',' << 0.0 << ',' << p0 << ',' << 1.0 << ',' << hRem0 << ',' << mT0 << ',' << xT0 << ',' << baseSinkCoeff << ',' << 0 << '\n';

    FlowPhysics flowPhysics(flow);
    NeutronPhysics neutronPhysics(neutron);
    MsrTransientScheme msrScheme(neutron, flow, flowPhysics, neutronPhysics, updateNeutronFromFlow, mapPowerToFlow,
                                 flowSubIters, transTol);
    CouplingKernel kernel({&flowPhysics, &neutronPhysics}, {}, {maxSubIters, 1.0, 1.0, 1.0, false});

    const double pi = std::acos(-1.0);
    for (int step = 1; step <= nSteps; ++step) {
        const double t = step * stepDt;
        double gammaT = baseSinkCoeff;
        if (pertType == "step") {
            gammaT = baseSinkCoeff * (1.0 + pertAmp);
        } else if (pertFreq > 0.0) {
            gammaT = baseSinkCoeff * (1.0 + pertAmp * std::sin(2.0 * pi * pertFreq * t));
        }
        flow.setVolumetricHeatSink(gammaT, baseSinkTemp);
        const int usedSub = kernel.runStep(msrScheme, {step, t, stepDt, true});

        const double pNow = neutron.totalPower();
        double hRem = 0.0, mT = 0.0, xT = 0.0;
        computeTempStats(gammaT, hRem, mT, xT);
        thist << step << ',' << t << ',' << pNow << ',' << (pNow / p0) << ','
              << hRem << ',' << mT << ',' << xT << ',' << gammaT << ',' << usedSub << '\n';
        if (step == 1 || step % std::max(1, nSteps / 10) == 0 || step == nSteps) {
            std::cout << "[MSR transient step " << step << "/" << nSteps << " t=" << t
                      << "s] P/P0=" << std::setprecision(6) << (pNow / p0)
                      << ", meanT=" << mT << " K, subIters=" << usedSub << '\n';
        }
    }

    flow.write(outDir / "flow.plt");
    neutron.writeCoupledOutputs(outDir / "neutron.plt");
}

// ============================================================================
// 7. Neutron-Flow-Heat Hybrid Coupling for Solid-Fuel Reactor (2D PWR Slab Channel)
//    Volume coupling (Neutronics <-> Fuel Heat & Coolant) +
//    Segment-wise conservative Interface CHT coupling (Fuel/Cladding <-> Coolant)
// ============================================================================
void CoupledSolver::runNeutronFlowHeatPwr() {
    const std::filesystem::path neutCfgPath = resolvePath(config_.require("neutron_case"));
    const std::filesystem::path solidCfgPath = resolvePath(config_.require("solid_heat_case"));
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    Config neutCfg(neutCfgPath);
    ConfigAudit neutCfgAudit(neutCfg, std::cerr);
    Config solidCfg(solidCfgPath);
    ConfigAudit solidCfgAudit(solidCfg, std::cerr);
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);

    Mesh neutMesh = loadMeshFromConfig(neutCfg, neutCfgPath.parent_path());
    Mesh solidMesh = loadMeshFromConfig(solidCfg, solidCfgPath.parent_path());
    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());

    NeutronSolver neutron(neutMesh, neutCfg, neutCfgPath.parent_path());
    SolidHeatSolver solidHeat(solidMesh, solidCfg, solidCfgPath.parent_path());
    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    neutron.initialize();
    solidHeat.initialize();
    flow.initialize();

    if (!flow.energy()) {
        throw std::runtime_error("PWR N-TH coupling requires energy equation enabled in flow_case");
    }

    if (config_.has("target_power")) {
        neutron.setTargetPower(config_.number("target_power", neutron.targetPower()));
    }

    const int flowPatch = flowMesh.patchIndex(config_.require("flow_interface_patch"));
    const int solidPatch = solidMesh.patchIndex(config_.require("solid_interface_patch"));
    if (flowPatch < 0 || solidPatch < 0) {
        throw std::runtime_error("Invalid PWR CHT interface patch name");
    }
    const int inletPatch = flowMesh.patchIndex(config_.get("flow_inlet_patch", "inlet"));
    const int outletPatch = flowMesh.patchIndex(config_.get("flow_outlet_patch", "outlet"));

    InterfaceMapper chtMapper(flowMesh, flowPatch, solidMesh, solidPatch);

    const bool thermalFeedback = config_.boolean("thermal_feedback", true);
    const double directModFrac = config_.number("direct_moderator_heating_fraction", 0.0);
    const int maxOuterIters = config_.integer("max_outer_iterations", 40);
    const int maxChtIters = config_.integer("max_cht_iterations", 120);
    const double outerTol = config_.number("coupling_tolerance", 1.0e-7);
    const double chtTol = config_.number("cht_tolerance", 1.0e-8);
    const double outerRelax = config_.number("coupling_relaxation", 0.7);
    const double chtRelax = config_.number("cht_relaxation", 0.8);
    const double contactResistance = config_.number("contact_resistance", 0.0);
    const int flowSubIters = config_.integer("flow_sub_iterations", 40);
    const int solidSubIters = config_.integer("solid_sub_iterations", 40);
    const double refFuelTemp = config_.number("reference_fuel_temperature", 600.0);
    const double refModTemp = config_.number("reference_moderator_temperature", 580.0);

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);

    flow.solveSteadyStep(config_.integer("initial_flow_iterations", 200));

    std::ofstream hist(outDir / "coupling_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "outer_iter,cht_iters,k_eff,reactivity_pcm,delta_k,rel_power_res,flux_imbal_rel,"
            "power_fission,power_solid,q_cht_solid,q_cht_fluid,q_coolant_enthalpy,"
            "mean_fuel_temp,max_fuel_temp,mean_mod_temp,outlet_mod_temp,axial_offset\n";

    ChtInterface cht(flow, solidHeat, flowMesh, flowPatch, solidMesh, solidPatch, chtMapper, contactResistance,
                     refModTemp);
    std::vector<double> tChtCombined(cht.stateSize(), refModTemp);
    std::vector<double> qRelaxed(neutMesh.cells.size(), 0.0);
    AitkenRelaxation powerAitken(outerRelax, 0.15, 1.2);
    double prevK = 1.0;

    double yMin = 1.0e30, yMax = -1.0e30;
    for (const Vector2& nd : neutMesh.nodes) {
        yMin = std::min(yMin, nd.y);
        yMax = std::max(yMax, nd.y);
    }
    const double yMid = 0.5 * (yMin + yMax);
    const double ySpan = std::max(yMax - yMin, 1.0e-12);
    const int nAxialBins = 40;

    for (int outer = 1; outer <= maxOuterIters; ++outer) {
        // Stage 1: Map thermal fields (T_f, T_m, rho_m/rho_0) onto overlapping neutronics mesh
        if (thermalFeedback) {
            const std::vector<double>& tSolid = solidHeat.temperature().values();
            const std::vector<double>& tFluid = flow.energy()->temperature().values();
            const std::vector<double> rhoFluid = flow.effectiveDensityField();
            std::vector<double> rhoRatioFluid(rhoFluid.size(), 1.0);
            const double rho0 = std::max(flow.referenceDensity(), 1.0e-30);
            for (std::size_t c = 0; c < rhoFluid.size(); ++c) rhoRatioFluid[c] = rhoFluid[c] / rho0;

            const std::vector<double> tfOnN = InterfaceMapper::mapCellAverageVolume(solidMesh, tSolid, neutMesh, refFuelTemp);
            const std::vector<double> tmOnN = InterfaceMapper::mapCellAverageVolume(flowMesh, tFluid, neutMesh, refModTemp);
            const std::vector<double> rmOnN = InterfaceMapper::mapCellAverageVolume(flowMesh, rhoRatioFluid, neutMesh, 1.0);
            neutron.setCellThermalState(tfOnN, tmOnN, rmOnN);
        }

        // Stage 2: Solve neutronics eigenvalue problem (normalized to targetPower)
        const double kEff = neutron.solveCoupledEigenvalue();
        const std::vector<double> qPred = neutron.powerDensity();
        double relPowerRes = 0.0;
        if (outer == 1) {
            qRelaxed = qPred;
            relPowerRes = 1.0;
        } else {
            const double res = powerAitken.update(qRelaxed, qPred);
            relPowerRes = res / std::max(vecNorm(qPred), 1.0e-30);
        }

        // Compute total relaxed fission power consistently with qRelaxed
        double pRelaxed = 0.0;
        for (std::size_t c = 0; c < neutMesh.cells.size(); ++c) {
            pRelaxed += neutMesh.cells[c].volume * qRelaxed[c];
        }
        const double pFission = neutron.totalPower();

        // Stage 3: Conservative volume power projection into solid fuel + axial-profile-weighted direct moderator heating
        std::vector<double> qFuelOnN(qRelaxed.size(), 0.0);
        for (std::size_t c = 0; c < qRelaxed.size(); ++c) {
            qFuelOnN[c] = (1.0 - directModFrac) * qRelaxed[c];
        }
        std::vector<double> qSolid = InterfaceMapper::mapCellPowerConservative(neutMesh, qFuelOnN, solidMesh);
        double pSolidRaw = 0.0;
        for (std::size_t c = 0; c < solidMesh.cells.size(); ++c) pSolidRaw += solidMesh.cells[c].volume * qSolid[c];
        if (pSolidRaw > 0.0 && pRelaxed > 0.0) {
            const double scale = ((1.0 - directModFrac) * pRelaxed) / pSolidRaw;
            for (double& v : qSolid) v *= scale;
        }
        solidHeat.setCellHeatSource(qSolid);

        if (directModFrac > 0.0) {
            // Weight direct gamma/neutron moderator heating proportionally to local axial fission power P'(y)
            std::vector<double> axialPower(nAxialBins, 0.0);
            for (std::size_t c = 0; c < neutMesh.cells.size(); ++c) {
                const int bin = std::clamp(
                    static_cast<int>(nAxialBins * (neutMesh.cells[c].centre.y - yMin) / ySpan),
                    0, nAxialBins - 1);
                axialPower[bin] += neutMesh.cells[c].volume * qRelaxed[c];
            }
            std::vector<double> qCool(flowMesh.cells.size(), 0.0);
            double qCoolInt = 0.0;
            for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
                const int bin = std::clamp(
                    static_cast<int>(nAxialBins * (flowMesh.cells[c].centre.y - yMin) / ySpan),
                    0, nAxialBins - 1);
                qCool[c] = std::max(axialPower[bin], 0.0);
                qCoolInt += flowMesh.cells[c].volume * qCool[c];
            }
            if (qCoolInt > 0.0) {
                const double scale = (directModFrac * pRelaxed) / qCoolInt;
                for (double& v : qCool) v *= scale;
            }
            flow.setCellHeatSource(qCool);
        }

        // Stage 4: Inner conservative CHT loop across cladding-coolant interface
        AitkenRelaxation chtAitken(chtRelax, 0.2, 2.5);
        int chtUsed = 0;
        double fluxImbal = 0.0;
        double qChtSolid = 0.0;
        double qChtFluid = 0.0;
        for (int cIter = 1; cIter <= maxChtIters; ++cIter) {
            chtUsed = cIter;
            const std::vector<double> tPred = cht.predict();
            const double maxChange = cht.relaxAndApply(tChtCombined, tPred, chtAitken,
                                                       ChtInterface::FirstPassChange::Unity);
            flow.solveSteadyStep(flowSubIters);
            solidHeat.solveSteadyStep(solidSubIters);

            const ChtInterface::Measurement measured = cht.measure();
            qChtFluid = measured.qFluid;
            qChtSolid = measured.qSolid;
            fluxImbal = measured.relImbalance;
            if (cIter >= 3 && maxChange < chtTol && fluxImbal < 1.0e-4) break;
        }

        // Stage 5: Compute global thermal & neutronic diagnostics
        double meanFuelT = 0.0, maxFuelT = 0.0, fuelVol = 0.0;
        for (std::size_t c = 0; c < solidMesh.cells.size(); ++c) {
            const double vol = solidMesh.cells[c].volume;
            const double t = solidHeat.temperature()[c];
            meanFuelT += vol * t;
            fuelVol += vol;
            maxFuelT = std::max(maxFuelT, t);
        }
        meanFuelT /= std::max(fuelVol, 1.0e-30);

        double meanModT = 0.0, modVol = 0.0;
        for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
            const double vol = flowMesh.cells[c].volume;
            meanModT += vol * flow.energy()->temperature()[c];
            modVol += vol;
        }
        meanModT /= std::max(modVol, 1.0e-30);

        double qCoolantEnthalpy = 0.0;
        double outletModT = meanModT;
        if (inletPatch >= 0 && outletPatch >= 0) {
            const auto& mf = flow.massFlux();
            const auto& cp = flow.heatCapacityField();
            double hIn = 0.0, hOut = 0.0, mOut = 0.0, tOutWeighted = 0.0;
            for (int f : flowMesh.patches[inletPatch].faces) {
                const int o = flowMesh.faces[f].owner;
                hIn += (-mf[f]) * cp[o] * flow.energy()->temperature().boundary(f);
            }
            for (int f : flowMesh.patches[outletPatch].faces) {
                const int o = flowMesh.faces[f].owner;
                const double tB = flow.energy()->temperature().boundary(f);
                hOut += mf[f] * cp[o] * tB;
                mOut += mf[f];
                tOutWeighted += mf[f] * tB;
            }
            qCoolantEnthalpy = hOut - hIn;
            if (mOut > 1.0e-30) outletModT = tOutWeighted / mOut;
        }

        double pTop = 0.0, pBot = 0.0;
        for (std::size_t c = 0; c < neutMesh.cells.size(); ++c) {
            const double pCell = neutMesh.cells[c].volume * qPred[c];
            if (neutMesh.cells[c].centre.y >= yMid) pTop += pCell;
            else pBot += pCell;
        }
        const double axialOffset = (pTop - pBot) / std::max(pTop + pBot, 1.0e-30);
        const double deltaK = std::abs(kEff - prevK);
        prevK = kEff;
        const double rhoPcm = 1.0e5 * (kEff - 1.0) / kEff;
        const double pSolid = solidHeat.totalHeatSource();

        hist << outer << ',' << chtUsed << ',' << kEff << ',' << rhoPcm << ',' << deltaK << ','
             << relPowerRes << ',' << fluxImbal << ',' << pFission << ',' << pSolid << ','
             << qChtSolid << ',' << -qChtFluid << ',' << qCoolantEnthalpy << ','
             << meanFuelT << ',' << maxFuelT << ',' << meanModT << ',' << outletModT << ','
             << axialOffset << '\n';

        std::cout << "[PWR N-TH outer " << outer << "] chtIters=" << chtUsed
                  << " k_eff=" << std::setprecision(8) << kEff << " (" << std::setprecision(5) << rhoPcm << " pcm)"
                  << " relP=" << relPowerRes << " fluxImbal=" << fluxImbal
                  << " T_f(max)=" << maxFuelT << " K, T_out=" << outletModT << " K, AO=" << axialOffset << '\n';

        if (!thermalFeedback) break;
        if (outer >= 2 && deltaK < outerTol && relPowerRes < outerTol) break;
    }

    {
        std::ofstream prof(outDir / "cht_interface_profile.csv");
        prof << std::setprecision(12) << std::scientific
             << "x,y,T_fluid_face,q_fluid,T_solid_mapped,q_solid_mapped\n";
        const auto& fFaces = flowMesh.patches[flowPatch].faces;
        const auto qF = flow.boundaryHeatFluxes(flowPatch);
        const auto tS = chtMapper.mapFaceToFaceReverse(solidHeat.boundaryFaceTemperatures(solidPatch));
        const auto qS = chtMapper.mapFaceToFaceReverse(solidHeat.boundaryHeatFluxes(solidPatch));
        for (std::size_t i = 0; i < fFaces.size(); ++i) {
            const Vector2& c = flowMesh.faces[fFaces[i]].centre;
            prof << c.x << ',' << c.y << ',' << cht.flowFaceTemperatures()[i] << ',' << qF[i] << ',' << tS[i] << ',' << qS[i] << '\n';
        }
    }

    neutron.writeCoupledOutputs(outDir / "neutron.plt");
    solidHeat.write(outDir / "solid_heat.plt");
    flow.write(outDir / "flow.plt");
}

// ============================================================================
// 8. ALE Geometric Conservation Law (GCL) Free-Stream Preservation Test
//    Oscillates interior mesh nodes smoothly while solving uniform free-stream
//    flow; verifies exact discrete GCL identity and free-stream preservation.
// ============================================================================
void CoupledSolver::runAleGclTest() {
    const std::filesystem::path flowCfgPath = resolvePath(config_.require("flow_case"));
    Config flowCfg(flowCfgPath);
    ConfigAudit flowCfgAudit(flowCfg, std::cerr);
    Mesh flowMesh = loadMeshFromConfig(flowCfg, flowCfgPath.parent_path());
    const std::vector<Vector2> refNodes = flowMesh.nodes;

    SimpleSolver flow(flowMesh, flowCfg, flowCfgPath.parent_path());
    flow.initialize();

    const Vector2 uInf = config_.vector("freestream_velocity", flowCfg.vector("initial_velocity", {1.0, 0.0}));
    const double pInf = config_.number("freestream_pressure", flowCfg.number("initial_pressure", 0.0));
    const double ampX = config_.number("mesh_amplitude_x", 0.08);
    const double ampY = config_.number("mesh_amplitude_y", 0.08);
    const double freq = config_.number("mesh_frequency", 1.0);
    const double dt = config_.number("dt", 0.02);
    const double endTime = config_.number("end_time", 1.0);
    const int flowSubIters = config_.integer("flow_sub_iterations", 80);

    double xMin = 1.0e30, xMax = -1.0e30, yMin = 1.0e30, yMax = -1.0e30;
    for (const Vector2& p : refNodes) {
        xMin = std::min(xMin, p.x); xMax = std::max(xMax, p.x);
        yMin = std::min(yMin, p.y); yMax = std::max(yMax, p.y);
    }
    const double lx = std::max(xMax - xMin, 1.0e-12);
    const double ly = std::max(yMax - yMin, 1.0e-12);

    const std::filesystem::path outDir = resolvePath(config_.get("output_dir", "results"));
    std::filesystem::create_directories(outDir);
    std::ofstream hist(outDir / "gcl_history.csv");
    hist << std::setprecision(12) << std::scientific
         << "step,time,max_vel_err,max_p_err,max_imbalance,max_mesh_disp\n";

    const double pi = std::acos(-1.0);
    const int steps = static_cast<int>(std::ceil(endTime / dt - 1.0e-12));
    const double stepDt = endTime / steps;

    for (int s = 1; s <= steps; ++s) {
        const double t = s * stepDt;
        const double phase = std::sin(2.0 * pi * freq * t);
        std::vector<Vector2> movedNodes = refNodes;
        double maxDisp = 0.0;
        for (std::size_t n = 0; n < refNodes.size(); ++n) {
            const double sx = std::sin(pi * (refNodes[n].x - xMin) / lx);
            const double sy = std::sin(pi * (refNodes[n].y - yMin) / ly);
            const Vector2 d{ampX * sx * sy * phase, ampY * sx * sy * phase};
            movedNodes[n] = refNodes[n] + d;
            maxDisp = std::max(maxDisp, norm(d));
        }
        flow.setMeshMotion(movedNodes, stepDt);
        const FlowDiagnostics diag = flow.advanceCoupledStep(stepDt, flowSubIters);
        flow.commitTimeStep(stepDt);

        double maxVelErr = 0.0;
        double maxPErr = 0.0;
        for (std::size_t c = 0; c < flowMesh.cells.size(); ++c) {
            maxVelErr = std::max(maxVelErr, norm(flow.velocity()[c] - uInf));
            maxPErr = std::max(maxPErr, std::abs(flow.pressure()[c] - pInf));
        }
        hist << s << ',' << t << ',' << maxVelErr << ',' << maxPErr << ','
             << diag.maxCellImbalance << ',' << maxDisp << '\n';
        if (s == 1 || s == steps || s % std::max(1, steps / 5) == 0) {
            std::cout << "[ALE-GCL step " << s << "/" << steps << "] max|U-Uinf|=" << maxVelErr
                      << " max|p-pinf|=" << maxPErr << " imbal=" << diag.maxCellImbalance
                      << " maxDisp=" << maxDisp << '\n';
        }
    }
    flow.write(outDir / "flow.plt");
}

} // namespace mp
