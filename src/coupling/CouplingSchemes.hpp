#pragma once

// Coupling algorithms expressed against CouplingKernel (see CouplingKernel.hpp).
// Header-only; each scheme is the physics-specific part of one coupling mode of the textbook
// (Chap. 7-9): what is exchanged across the interface, in which order, and when the partitioned
// iteration is judged converged.

#include "coupling/CoupledPhysics.hpp"
#include "coupling/CouplingKernel.hpp"
#include "acoustic/AcousticSolver.hpp"
#include "coupling/InterfaceMapper.hpp"
#include "elastic/ElasticSolver.hpp"
#include "flow/SimpleSolver.hpp"
#include "heat/SolidHeatSolver.hpp"
#include "neutron/NeutronSolver.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <ostream>
#include <utility>
#include <vector>

namespace mp {

// ---- small helpers shared by the schemes and the drivers -------------------------------------
inline double vecNorm(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

inline double patchIntegral(const Mesh& mesh, int patchIdx, const std::vector<double>& faceValues) {
    const auto& faces = mesh.patches.at(patchIdx).faces;
    double sum = 0.0;
    for (std::size_t i = 0; i < faces.size(); ++i) {
        sum += faceValues[i] * mesh.faces[faces[i]].area;
    }
    return sum;
}

inline Vector2 patchVectorIntegral(const Mesh& mesh, int patchIdx, const std::vector<Vector2>& faceValues) {
    const auto& faces = mesh.patches.at(patchIdx).faces;
    Vector2 sum;
    for (std::size_t i = 0; i < faces.size(); ++i) {
        sum += faceValues[i] * mesh.faces[faces[i]].area;
    }
    return sum;
}

inline Vector2 sumVector(const std::vector<Vector2>& values) {
    Vector2 total;
    for (const Vector2& v : values) total += v;
    return total;
}

// ----------------------------------------------------------------------------
// Conservative CHT interface (shared by the CHT coupling and the FTSI inner loop):
// predicts segment-wise conservative interface temperatures from the cell temperatures and
// conductances of both sides, relaxes them (first pass unrelaxed, then Aitken) and imposes
// them as Dirichlet data. State vector layout: [fluid faces..., solid faces...].
// ----------------------------------------------------------------------------
class ChtInterface {
public:
    // What a "first pass" reports as its change: the measured max|T~ - T| (CHT, FTSI) or 1
    // (PWR, where the first sweep of the whole run seeds the interface unconditionally).
    enum class FirstPassChange { Measured, Unity };

    struct Measurement {
        double qFluid = 0.0;
        double qSolid = 0.0;
        double relImbalance = 0.0;
        double meanT = 0.0;
    };

    ChtInterface(SimpleSolver& flow, SolidHeatSolver& solid, const Mesh& flowMesh, int flowPatch,
                 const Mesh& solidMesh, int solidPatch, InterfaceMapper& mapper, double contactResistance,
                 double initialTemperature = 300.0)
        : flow_(flow), solid_(solid), flowMesh_(flowMesh), flowPatch_(flowPatch), solidMesh_(solidMesh),
          solidPatch_(solidPatch), mapper_(mapper), contactResistance_(contactResistance),
          tFlowFace_(flowMesh.patches[flowPatch].faces.size(), initialTemperature),
          tSolidFace_(solidMesh.patches[solidPatch].faces.size(), initialTemperature) {}

    std::size_t stateSize() const { return tFlowFace_.size() + tSolidFace_.size(); }
    const std::vector<double>& flowFaceTemperatures() const { return tFlowFace_; }

    std::vector<double> predict() {
        const std::vector<double> tFluidCell = flow_.boundaryCellTemperatures(flowPatch_);
        const std::vector<double> hFluid = flow_.boundaryConductances(flowPatch_);
        const std::vector<double> tSolidCell = solid_.boundaryCellTemperatures(solidPatch_);
        const std::vector<double> hSolid = solid_.boundaryConductances(solidPatch_);

        std::vector<double> tPredFlow;
        std::vector<double> tPredSolid;
        mapper_.computeConservativeChtTemperatures(
            flowMesh_, flowPatch_, tFluidCell, hFluid,
            solidMesh_, solidPatch_, tSolidCell, hSolid,
            contactResistance_, tPredFlow, tPredSolid);

        std::vector<double> tPred(tFlowFace_.size() + tSolidFace_.size(), 0.0);
        for (std::size_t i = 0; i < tFlowFace_.size(); ++i) tPred[i] = tPredFlow[i];
        for (std::size_t i = 0; i < tSolidFace_.size(); ++i) tPred[tFlowFace_.size() + i] = tPredSolid[i];
        return tPred;
    }

    // Returns the largest change max|T~ - T_prev|; imposes the relaxed temperatures.
    double relaxAndApply(std::vector<double>& tCombined, const std::vector<double>& tPred,
                         AitkenRelaxation& aitken, FirstPassChange firstPassChange = FirstPassChange::Measured) {
        double maxChange = 0.0;
        if (firstPass_) {
            for (std::size_t k = 0; k < tCombined.size(); ++k) {
                maxChange = std::max(maxChange, std::abs(tPred[k] - tCombined[k]));
                tCombined[k] = tPred[k];
            }
            if (firstPassChange == FirstPassChange::Unity) maxChange = 1.0;
            firstPass_ = false;
        } else {
            const std::vector<double> prev = tCombined;
            aitken.update(tCombined, tPred);
            for (std::size_t k = 0; k < tCombined.size(); ++k) {
                maxChange = std::max(maxChange, std::abs(tPred[k] - prev[k]));
            }
        }
        for (std::size_t i = 0; i < tFlowFace_.size(); ++i) tFlowFace_[i] = tCombined[i];
        for (std::size_t i = 0; i < tSolidFace_.size(); ++i) tSolidFace_[i] = tCombined[tFlowFace_.size() + i];

        flow_.setInterfaceTemperature(flowPatch_, tFlowFace_);
        solid_.setInterfaceTemperature(solidPatch_, tSolidFace_);
        return maxChange;
    }

    Measurement measure() const {
        Measurement m;
        const std::vector<double> qFluid = flow_.boundaryHeatFluxes(flowPatch_);
        const std::vector<double> qSolid = solid_.boundaryHeatFluxes(solidPatch_);
        m.qFluid = patchIntegral(flowMesh_, flowPatch_, qFluid);
        m.qSolid = patchIntegral(solidMesh_, solidPatch_, qSolid);
        const double qScale = std::max(std::abs(m.qFluid), std::max(std::abs(m.qSolid), 1.0e-12));
        m.relImbalance = std::abs(m.qFluid + m.qSolid) / qScale;
        double totArea = 0.0;
        const auto& fFaces = flowMesh_.patches[flowPatch_].faces;
        for (std::size_t i = 0; i < fFaces.size(); ++i) {
            const double a = flowMesh_.faces[fFaces[i]].area;
            m.meanT += a * tFlowFace_[i];
            totArea += a;
        }
        m.meanT /= std::max(totArea, 1.0e-30);
        return m;
    }

private:
    SimpleSolver& flow_;
    SolidHeatSolver& solid_;
    const Mesh& flowMesh_;
    int flowPatch_;
    const Mesh& solidMesh_;
    int solidPatch_;
    InterfaceMapper& mapper_;
    double contactResistance_;
    std::vector<double> tFlowFace_;
    std::vector<double> tSolidFace_;
    bool firstPass_ = true;
};

// ----------------------------------------------------------------------------
// 1. CHT: Dirichlet-Dirichlet exchange of conservative interface temperatures
// ----------------------------------------------------------------------------
class ChtScheme final : public CouplingScheme {
public:
    struct Settings {
        double tolerance = 1.0e-7;
        int flowSubIterations = 40;
        int solidSubIterations = 40;
    };

    ChtScheme(ChtInterface& cht, FlowPhysics& flow, SolidHeatPhysics& solid, const Settings& settings,
              std::ostream& history)
        : cht_(cht), flow_(flow), solid_(solid), settings_(settings), hist_(history) {}

    bool iterate(const StepInfo& info, int iter, std::vector<double>& tCombined,
                 AitkenRelaxation& aitken) override {
        const std::vector<double> tPred = cht_.predict();
        const double maxChange = cht_.relaxAndApply(tCombined, tPred, aitken);

        if (info.transient) {
            flow_.trialStep(info.dt, settings_.flowSubIterations);
            solid_.trialStep(info.dt, settings_.solidSubIterations);
        } else {
            flow_.steadyStep(settings_.flowSubIterations);
            solid_.steadyStep(settings_.solidSubIterations);
        }

        const ChtInterface::Measurement m = cht_.measure();
        hist_ << info.step << ',' << info.time << ',' << iter << ',' << maxChange << ','
              << m.qFluid << ',' << m.qSolid << ',' << m.relImbalance << ',' << m.meanT << '\n';
        lastTempChange_ = maxChange;
        lastImbalance_ = m.relImbalance;

        if (iter == 1 || iter % 10 == 0 || (maxChange < settings_.tolerance && m.relImbalance < 1.0e-5)) {
            std::cout << "[CHT step " << info.step << " iter " << iter << "] dT=" << maxChange
                      << " Qf=" << m.qFluid << " Qs=" << m.qSolid
                      << " imbal=" << m.relImbalance << " meanT=" << m.meanT << '\n';
        }
        return iter >= 3 && maxChange < settings_.tolerance && m.relImbalance < 1.0e-5;
    }

    void endStep(const StepInfo& info, int, std::vector<double>&) override {
        std::cout << "CHT step " << info.step << " finished: dT=" << lastTempChange_
                  << ", flux_imbal=" << lastImbalance_ << '\n';
    }

private:
    ChtInterface& cht_;
    FlowPhysics& flow_;
    SolidHeatPhysics& solid_;
    Settings settings_;
    std::ostream& hist_;
    double lastTempChange_ = 0.0;
    double lastImbalance_ = 0.0;
};

// ----------------------------------------------------------------------------
// 2. FSI: Dirichlet (displacement/velocity) <- Neumann (traction), ALE mesh motion
// ----------------------------------------------------------------------------
// A fluid domain without any fixed-pressure boundary is closed: incompressibility requires the interface
// motion to preserve its area, and the pressure level (which the flow equations cannot determine) is the
// multiplier enforcing this on the structure (the "incompressibility dilemma" of partitioned FSI,
// Kuettler, Foerster & Wall 2006). Inactive for open domains.
class ClosedVolumeConstraint {
public:
    ClosedVolumeConstraint(const SimpleSolver& flow, const Mesh& flowMesh, int flowPatch, const Mesh& structMesh,
                           int structPatch, const InterfaceMapper& flowToStruct, const InterfaceMapper& structToFlow,
                           bool meshMoves)
        : flowMesh_(flowMesh), structMesh_(structMesh), flowPatch_(flowPatch), structPatch_(structPatch),
          flowToStruct_(flowToStruct), structToFlow_(structToFlow), active_(flow.hasUndeterminedPressureLevel()),
          meshMoves_(meshMoves), referenceArea_(fluidArea()) {}

    bool active() const { return active_; }

    // Call after the coupling loads are set and before the structure solve. `applied` holds the interface
    // displacements (x, y pairs in the order of structToFlow) carried by the fluid mesh during the flow solve.
    void constrain(ElasticSolver& structure, const std::vector<double>& applied) {
        if (!active_) return;
        std::vector<Vector2> flowGradient(flowMesh_.nodes.size());
        std::vector<Vector2> unitPressure;
        for (int f : flowMesh_.patches.at(flowPatch_).faces) {
            const Face& face = flowMesh_.faces[f];
            // d(area)/d(node) of the fluid polygon: half of each adjacent outward edge vector
            flowGradient[face.node0] += face.normal * (0.5 * face.area);
            flowGradient[face.node1] += face.normal * (0.5 * face.area);
            unitPressure.push_back(face.normal);
        }
        const auto nodes =
            structToFlow_.mapNodesToTargetPatchNodes(std::vector<Vector2>(structMesh_.nodes.size()));
        std::vector<Vector2> interfaceGradient(nodes.size());
        double linearPart = 0.0;
        for (std::size_t k = 0; k < nodes.size(); ++k) {
            interfaceGradient[k] = flowGradient[nodes[k].first];
            linearPart += dot(interfaceGradient[k], Vector2{applied[2 * k], applied[2 * k + 1]});
        }
        // Newton step on the exact polygon area about the applied state; without mesh motion the
        // constraint is its linearisation about the reference shape.
        const double target = meshMoves_ ? linearPart - (fluidArea() - referenceArea_) : 0.0;
        const std::vector<Vector2> unitLoad = flowToStruct_.mapTractionToTargetNodes(
            flowMesh_, flowPatch_, structMesh_, structPatch_, unitPressure);
        unitForce_ = sumVector(unitLoad) * structure.thickness();
        structure.setVolumeConstraint(
            structToFlow_.mapNodalSensitivityToSource(interfaceGradient, structMesh_.nodes.size()), unitLoad,
            target);
    }

    // Resultant of the pressure level found by the last structure solve
    Vector2 levelForce(const ElasticSolver& structure) const {
        return active_ ? unitForce_ * structure.pressureLevel() : Vector2{};
    }

private:
    double fluidArea() const {
        double area = 0.0;
        for (const Cell& cell : flowMesh_.cells) area += cell.volume;
        return area;
    }

    const Mesh& flowMesh_;
    const Mesh& structMesh_;
    int flowPatch_;
    int structPatch_;
    const InterfaceMapper& flowToStruct_;
    const InterfaceMapper& structToFlow_;
    bool active_;
    bool meshMoves_;
    double referenceArea_;
    Vector2 unitForce_;
};

class FsiScheme final : public CouplingScheme {
public:
    struct Settings {
        bool enableALE = true;
        bool useNodalTraction = true;
        double tolerance = 1.0e-7;
        int maxIterations = 40;
        int flowSubIterations = 150;
        int smoothIterations = 250;
        std::vector<int> fixedFlowPatches;
        std::vector<int> slideXFlowPatches;
        std::vector<int> slideYFlowPatches;
    };

    FsiScheme(SimpleSolver& flow, ElasticSolver& structure, FlowPhysics& flowPhysics,
              ElasticPhysics& structurePhysics, Mesh& flowMesh, const std::vector<Vector2>& flowRefNodes,
              const Mesh& structMesh, int flowPatch, int structPatch, InterfaceMapper& flowToStruct,
              InterfaceMapper& structToFlow, const Settings& settings, std::ostream& history)
        : flow_(flow), structure_(structure), flowPhysics_(flowPhysics), structurePhysics_(structurePhysics),
          flowMesh_(flowMesh), flowRefNodes_(flowRefNodes), structMesh_(structMesh), flowPatch_(flowPatch),
          structPatch_(structPatch), flowToStruct_(flowToStruct), structToFlow_(structToFlow),
          settings_(settings), hist_(history), hThick_(structure.thickness()),
          volume_(flow, flowMesh, flowPatch, structMesh, structPatch, flowToStruct, structToFlow,
                  settings.enableALE) {
        const std::vector<Vector2> zeroStructNodes(structMesh.nodes.size());
        initialMap_ = structToFlow_.mapNodesToTargetPatchNodes(zeroStructNodes);
        nIfNodes_ = initialMap_.size();
        relaxedFaceVel_.assign(flowMesh.patches[flowPatch].faces.size(), Vector2{});
    }

    std::size_t stateSize() const { return 2 * nIfNodes_; }

    bool iterate(const StepInfo& info, int iter, std::vector<double>& relaxedDisp,
                 AitkenRelaxation& aitken) override {
        const bool isTransient = info.transient;
        // Apply current ALE mesh displacement & GCL swept volume BEFORE solving fluid
        if (settings_.enableALE && (isTransient || iter > 1)) {
            const auto updatedNodes = InterfaceMapper::smoothMeshNodes(
                flowMesh_, flowRefNodes_, interfaceDisplacements(relaxedDisp),
                settings_.fixedFlowPatches, settings_.smoothIterations,
                settings_.slideXFlowPatches, settings_.slideYFlowPatches);
            flow_.setMeshMotion(updatedNodes, isTransient ? info.dt : 0.0);
        }
        if (isTransient) {
            flow_.setInterfaceVelocity(flowPatch_, relaxedFaceVel_);
        }

        if (isTransient) {
            flowPhysics_.trialStep(info.dt, settings_.flowSubIterations);
        } else {
            flowPhysics_.steadyStep(settings_.flowSubIterations);
        }

        // Transfer fluid tractions -> structure (virtual-work-consistent nodal loads by default)
        const std::vector<Vector2> fluidTractions = flow_.boundaryTractions(flowPatch_);
        const Vector2 totalFluidForce = patchVectorIntegral(flowMesh_, flowPatch_, fluidTractions) * hThick_;
        Vector2 totalStructForce;
        if (settings_.useNodalTraction) {
            const std::vector<Vector2> nodalForces = flowToStruct_.mapTractionToTargetNodes(
                flowMesh_, flowPatch_, structMesh_, structPatch_, fluidTractions);
            totalStructForce = sumVector(nodalForces) * hThick_;
            structure_.clearCouplingLoads();
            structure_.setExternalNodalForces(nodalForces);
        } else {
            const std::vector<Vector2> structTractions = flowToStruct_.mapFaceToFaceConservative(
                flowMesh_, flowPatch_, structMesh_, structPatch_, fluidTractions);
            totalStructForce = patchVectorIntegral(structMesh_, structPatch_, structTractions) * hThick_;
            structure_.clearCouplingLoads();
            structure_.setBoundaryTraction(structPatch_, structTractions);
        }
        volume_.constrain(structure_, relaxedDisp);

        if (isTransient) {
            structurePhysics_.trialStep(info.dt, 0);
        } else {
            structurePhysics_.steadyStep(0);
        }
        const Vector2 levelForce = volume_.levelForce(structure_);

        std::vector<Vector2> structDisp(structMesh_.nodes.size());
        std::vector<Vector2> structVel(structMesh_.nodes.size());
        for (std::size_t n = 0; n < structMesh_.nodes.size(); ++n) {
            structDisp[n] = structure_.nodalDisplacement(static_cast<int>(n));
            structVel[n] = structure_.nodalVelocity(static_cast<int>(n));
        }
        const auto predNodes = structToFlow_.mapNodesToTargetPatchNodes(structDisp);
        std::vector<double> predVec(2 * nIfNodes_, 0.0);
        for (std::size_t k = 0; k < nIfNodes_; ++k) {
            predVec[2 * k] = predNodes[k].second.x;
            predVec[2 * k + 1] = predNodes[k].second.y;
        }
        const double resNorm = aitken.update(relaxedDisp, predVec);
        const double refScale = std::max(vecNorm(predVec), 1.0e-12);
        const double relRes = resNorm / refScale;

        if (isTransient) {
            const std::vector<Vector2> predFaceVel = structToFlow_.mapNodesToTargetPatchFaces(structVel);
            const double om = aitken.omega();
            for (std::size_t i = 0; i < relaxedFaceVel_.size(); ++i) {
                relaxedFaceVel_[i] = relaxedFaceVel_[i] * (1.0 - om) + predFaceVel[i] * om;
            }
        }

        hist_ << info.step << ',' << info.time << ',' << iter << ',' << relRes << ',' << aitken.omega() << ','
              << totalFluidForce.x + levelForce.x << ',' << totalFluidForce.y + levelForce.y << ','
              << totalStructForce.x + levelForce.x << ',' << totalStructForce.y + levelForce.y << ','
              << structure_.maxDisplacement() << ',' << structure_.totalEnergy() << ','
              << structure_.pressureLevel() << '\n';

        if (!isTransient || iter == 1 || (iter >= 2 && relRes < settings_.tolerance) ||
            iter == settings_.maxIterations) {
            std::cout << "[FSI step " << info.step << " iter " << iter << "] relDispRes=" << relRes
                      << " omega=" << aitken.omega() << " Ff=(" << totalFluidForce.x + levelForce.x << ","
                      << totalFluidForce.y + levelForce.y << ") max|u|=" << structure_.maxDisplacement();
            if (volume_.active()) std::cout << " p0=" << structure_.pressureLevel();
            std::cout << '\n';
        }
        return iter >= 2 && relRes < settings_.tolerance;
    }

    void endStep(const StepInfo& info, int, std::vector<double>& relaxedDisp) override {
        // Keep final steady ALE mesh synchronized with converged structural displacement
        if (!info.transient && settings_.enableALE) {
            const auto finalNodes = InterfaceMapper::smoothMeshNodes(
                flowMesh_, flowRefNodes_, interfaceDisplacements(relaxedDisp),
                settings_.fixedFlowPatches, settings_.smoothIterations,
                settings_.slideXFlowPatches, settings_.slideYFlowPatches);
            flow_.setMeshMotion(finalNodes, 0.0);
        }
    }

private:
    std::vector<std::pair<int, Vector2>> interfaceDisplacements(const std::vector<double>& dispVec) const {
        std::vector<std::pair<int, Vector2>> ifDisp(nIfNodes_);
        for (std::size_t k = 0; k < nIfNodes_; ++k) {
            ifDisp[k] = {initialMap_[k].first, {dispVec[2 * k], dispVec[2 * k + 1]}};
        }
        return ifDisp;
    }

    SimpleSolver& flow_;
    ElasticSolver& structure_;
    FlowPhysics& flowPhysics_;
    ElasticPhysics& structurePhysics_;
    Mesh& flowMesh_;
    const std::vector<Vector2>& flowRefNodes_;
    const Mesh& structMesh_;
    int flowPatch_;
    int structPatch_;
    InterfaceMapper& flowToStruct_;
    InterfaceMapper& structToFlow_;
    Settings settings_;
    std::ostream& hist_;
    double hThick_;
    ClosedVolumeConstraint volume_;
    std::vector<std::pair<int, Vector2>> initialMap_;
    std::size_t nIfNodes_ = 0;
    std::vector<Vector2> relaxedFaceVel_;
};

// ----------------------------------------------------------------------------
// 4. Structure-acoustic: acoustic pressure -> structural load, structural acceleration ->
//    acoustic wall motion, relaxed on the interface pressure
// ----------------------------------------------------------------------------
class StructureAcousticScheme final : public CouplingScheme {
public:
    struct Settings {
        bool useNodalPressure = true;
        double tolerance = 1.0e-8;
        int totalSteps = 0;
    };

    StructureAcousticScheme(ElasticSolver& structure, AcousticSolver& acoustic, ElasticPhysics& structurePhysics,
                            AcousticPhysics& acousticPhysics, const Mesh& structMesh, const Mesh& acMesh,
                            int structPatch, int acPatch, InterfaceMapper& acToStruct,
                            InterfaceMapper& structToAc, const Settings& settings, std::ostream& history)
        : structure_(structure), acoustic_(acoustic), structurePhysics_(structurePhysics),
          acousticPhysics_(acousticPhysics), structMesh_(structMesh), acMesh_(acMesh),
          structPatch_(structPatch), acPatch_(acPatch), acToStruct_(acToStruct), structToAc_(structToAc),
          settings_(settings), hist_(history), hThick_(structure.thickness()),
          acFaces_(acMesh.patches[acPatch].faces), sFaces_(structMesh.patches[structPatch].faces),
          predP_(acFaces_.size(), 0.0) {}

    std::size_t stateSize() const { return acFaces_.size(); }

    void beginStep(const StepInfo&, std::vector<double>& relaxedP) override {
        for (std::size_t i = 0; i < acFaces_.size(); ++i) {
            const Face& f = acMesh_.faces[acFaces_[i]];
            relaxedP[i] = 0.5 * (acoustic_.pressure()[f.node0] + acoustic_.pressure()[f.node1]);
        }
    }

    bool iterate(const StepInfo& info, int iter, std::vector<double>& relaxedP,
                 AitkenRelaxation& aitken) override {
        usedIters_ = iter;
        // 1. Acoustic pressure -> Structure load (t_s = +p' * n_a = -p' * n_s)
        if (settings_.useNodalPressure) {
            std::vector<Vector2> acTraction(acFaces_.size());
            for (std::size_t i = 0; i < acFaces_.size(); ++i) {
                acTraction[i] = acMesh_.faces[acFaces_[i]].normal * relaxedP[i];
            }
            const std::vector<Vector2> nodalForces = acToStruct_.mapTractionToTargetNodes(
                acMesh_, acPatch_, structMesh_, structPatch_, acTraction);
            structure_.clearCouplingLoads();
            structure_.setExternalNodalForces(nodalForces);
        } else {
            const std::vector<double> pOnStruct = acToStruct_.mapFaceToFace(relaxedP);
            structure_.clearCouplingLoads();
            structure_.setBoundaryPressure(structPatch_, pOnStruct);
        }
        structurePhysics_.trialStep(info.dt, 0);

        // 2. Curved-interface vector acceleration transfer: a_s -> -a_s . n_a (inward to acoustics)
        std::vector<Vector2> structAccelNodes(structMesh_.nodes.size());
        for (std::size_t n = 0; n < structMesh_.nodes.size(); ++n) {
            structAccelNodes[n] = structure_.nodalAcceleration(static_cast<int>(n));
        }
        const std::vector<Vector2> aVecOnAc = structToAc_.mapNodesToTargetPatchFaces(structAccelNodes);
        std::vector<double> aOnAcoustic(acFaces_.size(), 0.0);
        for (std::size_t i = 0; i < acFaces_.size(); ++i) {
            aOnAcoustic[i] = -dot(aVecOnAc[i], acMesh_.faces[acFaces_[i]].normal);
        }
        acoustic_.setBoundaryNormalAcceleration(acPatch_, aOnAcoustic);
        acousticPhysics_.trialStep(info.dt, 0);

        // 3. Extract predicted acoustic pressure on interface & relax
        for (std::size_t i = 0; i < acFaces_.size(); ++i) {
            const Face& f = acMesh_.faces[acFaces_[i]];
            predP_[i] = 0.5 * (acoustic_.pressure()[f.node0] + acoustic_.pressure()[f.node1]);
        }
        const double res = aitken.update(relaxedP, predP_);
        const double scale = std::max(vecNorm(predP_), 1.0e-10);
        lastRes_ = res / scale;
        return iter >= 2 && lastRes_ < settings_.tolerance;
    }

    void endStep(const StepInfo& info, int, std::vector<double>&) override {
        // Evaluate interface diagnostics using converged acoustic pressure predP
        double meanUx = 0.0, meanUy = 0.0, meanP = 0.0, power = 0.0, sLen = 0.0;
        const std::vector<double> pOnStruct = acToStruct_.mapFaceToFace(predP_);
        for (std::size_t i = 0; i < sFaces_.size(); ++i) {
            const Face& f = structMesh_.faces[sFaces_[i]];
            const Vector2 uMid = 0.5 * (structure_.nodalDisplacement(f.node0) + structure_.nodalDisplacement(f.node1));
            const Vector2 vMid = 0.5 * (structure_.nodalVelocity(f.node0) + structure_.nodalVelocity(f.node1));
            meanUx += uMid.x * f.area;
            meanUy += uMid.y * f.area;
            meanP += pOnStruct[i] * f.area;
            power += hThick_ * pOnStruct[i] * dot(vMid, f.normal) * f.area;
            sLen += f.area;
        }
        meanUx /= std::max(sLen, 1.0e-30);
        meanUy /= std::max(sLen, 1.0e-30);
        meanP /= std::max(sLen, 1.0e-30);
        const double eS = structure_.totalEnergy();
        const double eA = hThick_ * acoustic_.physicalEnergy();
        const double eTotPhysical = eS + eA;
        cumulativeWork_ += 0.5 * (prevPower_ + power) * info.dt;
        prevPower_ = power;

        const int s = info.step;
        const int steps = settings_.totalSteps;
        hist_ << s << ',' << structure_.currentTime() << ',' << usedIters_ << ',' << lastRes_ << ','
              << meanUx << ',' << meanUy << ',' << meanP << ',' << eS << ',' << eA << ','
              << eTotPhysical << ',' << (eS + cumulativeWork_) << ',' << power << ',' << cumulativeWork_ << '\n';
        if (s == 1 || s == steps || s % std::max(steps / 10, 1) == 0) {
            std::cout << "[Vibro step " << s << "/" << steps << "] t=" << structure_.currentTime()
                      << " iters=" << usedIters_ << " u=(" << meanUx << "," << meanUy << ") p=" << meanP
                      << " Es+Ea=" << eTotPhysical << " Es+W=" << (eS + cumulativeWork_) << '\n';
        }
    }

private:
    ElasticSolver& structure_;
    AcousticSolver& acoustic_;
    ElasticPhysics& structurePhysics_;
    AcousticPhysics& acousticPhysics_;
    const Mesh& structMesh_;
    const Mesh& acMesh_;
    int structPatch_;
    int acPatch_;
    InterfaceMapper& acToStruct_;
    InterfaceMapper& structToAc_;
    Settings settings_;
    std::ostream& hist_;
    double hThick_;
    const std::vector<int>& acFaces_;
    const std::vector<int>& sFaces_;
    std::vector<double> predP_;
    double cumulativeWork_ = 0.0;
    double prevPower_ = 0.0;
    int usedIters_ = 0;
    double lastRes_ = 0.0;
};

// ----------------------------------------------------------------------------
// 6. MSR neutronics <-> thermal-hydraulics, one transient step: both solvers are re-solved from
//    the step-start snapshot until the fission power stops changing (plain fixed point).
// ----------------------------------------------------------------------------
class MsrTransientScheme final : public CouplingScheme {
public:
    MsrTransientScheme(NeutronSolver& neutron, SimpleSolver& flow, FlowPhysics& flowPhysics,
                       NeutronPhysics& neutronPhysics, std::function<void()> updateNeutronFromFlow,
                       std::function<std::vector<double>(const std::vector<double>&)> mapPowerToFlow,
                       int flowSubIterations, double tolerance)
        : neutron_(neutron), flow_(flow), flowPhysics_(flowPhysics), neutronPhysics_(neutronPhysics),
          updateNeutronFromFlow_(std::move(updateNeutronFromFlow)), mapPowerToFlow_(std::move(mapPowerToFlow)),
          flowSubIterations_(flowSubIterations), tolerance_(tolerance) {}

    void beginStep(const StepInfo&, std::vector<double>&) override { prevIterQ_ = neutron_.powerDensity(); }

    // The predicted (U, T) of pass k-1 must reach the neutronics BEFORE the flow is rolled back.
    void beforeRestore(const StepInfo&, int) override { updateNeutronFromFlow_(); }

    bool iterate(const StepInfo& info, int sub, std::vector<double>&, AitkenRelaxation&) override {
        if (sub == 1) updateNeutronFromFlow_();
        neutronPhysics_.trialStep(info.dt, 0);
        const std::vector<double> qNow = neutron_.powerDensity();
        flow_.setCellHeatSource(mapPowerToFlow_(qNow));
        flowPhysics_.trialStep(info.dt, flowSubIterations_);

        double diff2 = 0.0, norm2 = 0.0;
        for (std::size_t c = 0; c < qNow.size(); ++c) {
            diff2 += (qNow[c] - prevIterQ_[c]) * (qNow[c] - prevIterQ_[c]);
            norm2 += qNow[c] * qNow[c];
        }
        const double qRes = std::sqrt(diff2) / std::max(std::sqrt(norm2), 1.0e-30);
        prevIterQ_ = qNow;
        return sub >= 2 && qRes < tolerance_;
    }

private:
    NeutronSolver& neutron_;
    SimpleSolver& flow_;
    FlowPhysics& flowPhysics_;
    NeutronPhysics& neutronPhysics_;
    std::function<void()> updateNeutronFromFlow_;
    std::function<std::vector<double>(const std::vector<double>&)> mapPowerToFlow_;
    int flowSubIterations_;
    double tolerance_;
    std::vector<double> prevIterQ_;
};

} // namespace mp
