#pragma once

#include "mesh/Mesh.hpp"

#include <utility>
#include <vector>

namespace mp {

// Geometric conservative mapper between two boundary patches (supporting conforming,
// non-conforming, sloped, curved, two-sided baffle, and closed-loop 1D curves in 2D)
// and between overlapping 2D regions.
class InterfaceMapper {
public:
    InterfaceMapper() = default;
    InterfaceMapper(const Mesh& sourceMesh, int sourcePatch,
                    const Mesh& targetMesh, int targetPatch);

    // Conservative face-to-face transfer using exact local overlap segments L_ij:
    // target[i] = (1 / sum_j L_ij) * sum_j L_ij * source[j]
    std::vector<double> mapFaceToFace(const std::vector<double>& sourceValues) const;
    std::vector<Vector2> mapFaceToFace(const std::vector<Vector2>& sourceValues) const;

    // Area-weighted conservative flux/traction transfer preserving sum_i A_tgt[i] * q_tgt[i] == sum_j A_src[j] * q_src[j]
    std::vector<Vector2> mapFaceToFaceConservative(const Mesh& sourceMesh, int sourcePatch,
                                                   const Mesh& targetMesh, int targetPatch,
                                                   const std::vector<Vector2>& sourceValues) const;

    // Virtual-work-consistent (force + moment conserving) nodal force assembly on targetMesh
    // from piecewise-constant tractions on sourceMesh[sourcePatch]
    std::vector<Vector2> mapTractionToTargetNodes(const Mesh& sourceMesh, int sourcePatch,
                                                  const Mesh& targetMesh, int targetPatch,
                                                  const std::vector<Vector2>& sourceTractions) const;

    // Segment-wise strictly conservative CHT harmonic-conductance interface temperature elimination
    // Guarantees sum_i A_src[i] h_src[i] (T_src[i] - T_if_src[i]) + sum_j A_tgt[j] h_tgt[j] (T_tgt[j] - T_if_tgt[j]) == 0
    // even for graded non-matching meshes and spatially varying conductivities/contact resistance.
    void computeConservativeChtTemperatures(const Mesh& sourceMesh, int sourcePatch,
                                            const std::vector<double>& tSourceCell,
                                            const std::vector<double>& hSource,
                                            const Mesh& targetMesh, int targetPatch,
                                            const std::vector<double>& tTargetCell,
                                            const std::vector<double>& hTarget,
                                            double contactResistance,
                                            std::vector<double>& tSourceFaceOut,
                                            std::vector<double>& tTargetFaceOut) const;

    // Reverse conservative mapping (target -> source) using the same overlap table L_ij
    std::vector<double> mapFaceToFaceReverse(const std::vector<double>& targetValues) const;
    std::vector<Vector2> mapFaceToFaceReverse(const std::vector<Vector2>& targetValues) const;

    // Linear interpolation from source patch nodal field to target patch nodes
    std::vector<std::pair<int, Vector2>> mapNodesToTargetPatchNodes(
        const std::vector<Vector2>& sourceNodalField) const;

    // Transpose of mapNodesToTargetPatchNodes: distributes a sensitivity given per target patch node
    // (same order) onto the source nodes, so that dot(result, u_source) == dot(values, H u_source).
    std::vector<Vector2> mapNodalSensitivityToSource(const std::vector<Vector2>& targetNodeValues,
                                                     std::size_t sourceNodeCount) const;

    // Linear interpolation from source patch nodal field to target patch face centres
    std::vector<Vector2> mapNodesToTargetPatchFaces(
        const std::vector<Vector2>& sourceNodalField) const;

    // Volume-to-volume point-in-cell + IDW mapping between overlapping 2D meshes (uses fallback outside source)
    static std::vector<double> mapCellScalarVolume(const Mesh& sourceMesh, const std::vector<double>& sourceCells,
                                                   const Mesh& targetMesh, double fallback = 0.0);
    static std::vector<Vector2> mapCellVectorVolume(const Mesh& sourceMesh, const std::vector<Vector2>& sourceCells,
                                                    const Mesh& targetMesh, const Vector2& fallback = {});
    static std::vector<double> mapCellToNodeVolume(const Mesh& sourceMesh, const std::vector<double>& sourceCells,
                                                   const Mesh& targetMesh, double fallback = 0.0);

    // Power-conserving 2D volume projection (preserves integral q''' dV over overlapping regions)
    static std::vector<double> mapCellPowerConservative(const Mesh& sourceMesh,
                                                        const std::vector<double>& sourcePowerDensity,
                                                        const Mesh& targetMesh);

    // Volume-weighted average of source scalar onto target cells (returns fallback if target cell has no overlap)
    static std::vector<double> mapCellAverageVolume(const Mesh& sourceMesh,
                                                    const std::vector<double>& sourceScalar,
                                                    const Mesh& targetMesh,
                                                    double fallback = 0.0);

    // Inverse-distance-weighted Laplacian mesh smoother for 2D ALE fluid/solid mesh motion
    // Supports fully clamped patches, slide-in-x (fixed y), and slide-in-y (fixed x) boundaries
    static std::vector<Vector2> smoothMeshNodes(const Mesh& mesh,
                                                const std::vector<Vector2>& referenceNodes,
                                                const std::vector<std::pair<int, Vector2>>& interfaceDisplacements,
                                                const std::vector<int>& fixedPatches,
                                                int iterations = 300,
                                                const std::vector<int>& slideXPatches = {},
                                                const std::vector<int>& slideYPatches = {});

private:
    struct FaceWeight {
        int index = -1;
        double weight = 0.0;
    };

    struct OverlapSegment {
        int srcLocal = -1;
        int tgtLocal = -1;
        double length = 0.0;
        double tgtXiMid = 0.5;
    };

    struct NodeInterp {
        int targetNode = -1;
        int srcNode0 = -1;
        int srcNode1 = -1;
        double xi = 0.0;
    };

    struct FaceInterp {
        int srcNode0 = -1;
        int srcNode1 = -1;
        double xi = 0.0;
    };

    std::vector<OverlapSegment> overlaps_;
    std::vector<std::vector<FaceWeight>> forwardWeights_;
    std::vector<std::vector<FaceWeight>> reverseWeights_;
    std::vector<NodeInterp> nodeInterps_;
    std::vector<FaceInterp> faceInterps_;
};

// Aitken dynamic under-relaxation accelerator for partitioned multiphysics coupling
class AitkenRelaxation {
public:
    explicit AitkenRelaxation(double initialOmega = 0.5, double minOmega = 0.05, double maxOmega = 1.0)
        : omega_(initialOmega), initialOmega_(initialOmega), minOmega_(minOmega), maxOmega_(maxOmega) {}

    void reset() {
        omega_ = initialOmega_;
        previousResidual_.clear();
    }

    double update(std::vector<double>& current, const std::vector<double>& predicted);
    double omega() const { return omega_; }

private:
    double omega_ = 0.5;
    double initialOmega_ = 0.5;
    double minOmega_ = 0.05;
    double maxOmega_ = 1.0;
    std::vector<double> previousResidual_;
};

} // namespace mp
