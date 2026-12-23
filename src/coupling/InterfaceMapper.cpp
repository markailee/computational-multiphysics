#include "coupling/InterfaceMapper.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace mp {
namespace {

struct CellBBox {
    double xMin = 0.0, xMax = 0.0, yMin = 0.0, yMax = 0.0;
};

std::vector<CellBBox> buildCellBBoxes(const Mesh& mesh) {
    std::vector<CellBBox> boxes(mesh.cells.size());
    for (std::size_t c = 0; c < mesh.cells.size(); ++c) {
        double x0 = std::numeric_limits<double>::max(), x1 = std::numeric_limits<double>::lowest();
        double y0 = std::numeric_limits<double>::max(), y1 = std::numeric_limits<double>::lowest();
        for (int n : mesh.cells[c].nodes) {
            x0 = std::min(x0, mesh.nodes[n].x);
            x1 = std::max(x1, mesh.nodes[n].x);
            y0 = std::min(y0, mesh.nodes[n].y);
            y1 = std::max(y1, mesh.nodes[n].y);
        }
        boxes[c] = {x0, x1, y0, y1};
    }
    return boxes;
}

bool bboxesOverlap(const CellBBox& a, const CellBBox& b, double tol = 1.0e-12) {
    return !(a.xMax < b.xMin - tol || b.xMax < a.xMin - tol ||
             a.yMax < b.yMin - tol || b.yMax < a.yMin - tol);
}

bool pointInCellBox(const CellBBox& box, const Vector2& pt, double tol = 1.0e-10) {
    return pt.x >= box.xMin - tol && pt.x <= box.xMax + tol &&
           pt.y >= box.yMin - tol && pt.y <= box.yMax + tol;
}

bool pointInConvexCell(const Mesh& mesh, int cellIndex, const Vector2& pt, double tol = 1.0e-10) {
    const Cell& cell = mesh.cells[cellIndex];
    const std::size_t n = cell.nodes.size();
    const double h = std::sqrt(std::max(cell.volume, 1.0e-30));
    for (std::size_t i = 0; i < n; ++i) {
        const Vector2& a = mesh.nodes[cell.nodes[i]];
        const Vector2& b = mesh.nodes[cell.nodes[(i + 1) % n]];
        if (cross(b - a, pt - a) < -tol * h) return false;
    }
    return true;
}

// Project a point onto the closest face of a patch, optionally favoring faces whose outward normal
// is opposite to preferredNormal (crucial on thin two-sided baffles or closed loops)
std::pair<int, double> projectToPatchFace(const Mesh& mesh, int patchIndex, const Vector2& pt,
                                          const Vector2* preferredNormal = nullptr) {
    const auto& faces = mesh.patches.at(patchIndex).faces;
    int bestFace = -1;
    double bestXi = 0.0;
    double bestScore = std::numeric_limits<double>::max();
    for (int f : faces) {
        const Face& face = mesh.faces[f];
        if (preferredNormal && dot(*preferredNormal, face.normal) > 0.25) continue;
        const Vector2& a = mesh.nodes[face.node0];
        const Vector2& b = mesh.nodes[face.node1];
        const Vector2 ab = b - a;
        const double len2 = normSquared(ab);
        double xi = len2 > 0.0 ? dot(pt - a, ab) / len2 : 0.0;
        xi = std::clamp(xi, 0.0, 1.0);
        const Vector2 proj = a + ab * xi;
        const double d2 = normSquared(pt - proj);
        if (d2 < bestScore) {
            bestScore = d2;
            bestFace = f;
            bestXi = xi;
        }
    }
    if (bestFace < 0 && preferredNormal) {
        return projectToPatchFace(mesh, patchIndex, pt, nullptr);
    }
    return {bestFace, bestXi};
}

// Exact Sutherland-Hodgman convex polygon intersection area in 2D
double convexOverlapArea(const Mesh& meshA, int cellA, const Mesh& meshB, int cellB) {
    const auto& nA = meshA.cells[cellA].nodes;
    const auto& nB = meshB.cells[cellB].nodes;
    std::vector<Vector2> poly;
    poly.reserve(nA.size() + nB.size());
    for (int id : nA) poly.push_back(meshA.nodes[id]);

    std::vector<Vector2> nextPoly;
    nextPoly.reserve(nA.size() + nB.size());
    const std::size_t m = nB.size();
    for (std::size_t i = 0; i < m; ++i) {
        if (poly.empty()) return 0.0;
        const Vector2& a = meshB.nodes[nB[i]];
        const Vector2& b = meshB.nodes[nB[(i + 1) % m]];
        const Vector2 edge = b - a;
        auto inside = [&](const Vector2& p) {
            return edge.x * (p.y - a.y) - edge.y * (p.x - a.x) >= -1.0e-14;
        };
        auto intersect = [&](const Vector2& s, const Vector2& e) {
            const Vector2 d = e - s;
            const double denom = edge.x * d.y - edge.y * d.x;
            if (std::abs(denom) < 1.0e-24) return s;
            const double t = (edge.x * (a.y - s.y) - edge.y * (a.x - s.x)) / denom;
            return s + d * std::clamp(t, 0.0, 1.0);
        };
        nextPoly.clear();
        Vector2 prev = poly.back();
        bool prevIn = inside(prev);
        for (const Vector2& curr : poly) {
            const bool currIn = inside(curr);
            if (currIn) {
                if (!prevIn) nextPoly.push_back(intersect(prev, curr));
                nextPoly.push_back(curr);
            } else if (prevIn) {
                nextPoly.push_back(intersect(prev, curr));
            }
            prev = curr;
            prevIn = currIn;
        }
        poly.swap(nextPoly);
    }
    if (poly.size() < 3) return 0.0;
    double area2 = 0.0;
    for (std::size_t i = 0; i < poly.size(); ++i) {
        const Vector2& p = poly[i];
        const Vector2& q = poly[(i + 1) % poly.size()];
        area2 += p.x * q.y - q.x * p.y;
    }
    return 0.5 * std::abs(area2);
}

} // namespace

InterfaceMapper::InterfaceMapper(const Mesh& sourceMesh, int sourcePatch,
                                 const Mesh& targetMesh, int targetPatch) {
    const auto& srcFaces = sourceMesh.patches.at(sourcePatch).faces;
    const auto& tgtFaces = targetMesh.patches.at(targetPatch).faces;
    if (srcFaces.empty() || tgtFaces.empty()) {
        throw std::runtime_error("Empty coupling patch in InterfaceMapper");
    }

    // Determine whether the two interface patches meet with opposite outward normals (standard two-domain case)
    int oppositeCount = 0;
    int parallelCount = 0;
    for (std::size_t i = 0; i < tgtFaces.size(); ++i) {
        const Face& tf = targetMesh.faces[tgtFaces[i]];
        int bestJ = -1;
        double bestD2 = std::numeric_limits<double>::max();
        for (std::size_t j = 0; j < srcFaces.size(); ++j) {
            const double d2 = normSquared(tf.centre - sourceMesh.faces[srcFaces[j]].centre);
            if (d2 < bestD2) { bestD2 = d2; bestJ = static_cast<int>(j); }
        }
        if (bestJ >= 0) {
            const double dn = dot(tf.normal, sourceMesh.faces[srcFaces[bestJ]].normal);
            if (dn < -0.3) ++oppositeCount;
            else if (dn > 0.3) ++parallelCount;
        }
    }
    const bool expectOppositeNormals = (oppositeCount >= parallelCount);

    // Local tangent projection per target face: handles straight, sloped, curved, two-sided baffles,
    // and closed circular interfaces without any global axis-aligned bounding-box assumption.
    overlaps_.clear();
    forwardWeights_.assign(tgtFaces.size(), {});
    reverseWeights_.assign(srcFaces.size(), {});
    std::vector<double> tgtSum(tgtFaces.size(), 0.0);
    std::vector<double> srcSum(srcFaces.size(), 0.0);

    for (std::size_t i = 0; i < tgtFaces.size(); ++i) {
        const Face& tf = targetMesh.faces[tgtFaces[i]];
        const Vector2& p0 = targetMesh.nodes[tf.node0];
        const Vector2& p1 = targetMesh.nodes[tf.node1];
        const Vector2 edgeT = p1 - p0;
        const double lenT = norm(edgeT);
        if (!(lenT > 1.0e-15)) continue;
        const Vector2 tanT = edgeT / lenT;

        for (std::size_t j = 0; j < srcFaces.size(); ++j) {
            const Face& sf = sourceMesh.faces[srcFaces[j]];
            const double dn = dot(tf.normal, sf.normal);
            if (expectOppositeNormals) {
                if (dn > -0.25) continue;
            } else {
                if (dn < 0.25) continue;
            }
            const Vector2& q0 = sourceMesh.nodes[sf.node0];
            const Vector2& q1 = sourceMesh.nodes[sf.node1];

            // Reject faces on the opposite side of a closed cylinder or thin baffle using normal offset
            const double s0 = dot(q0 - p0, tanT);
            const double s1 = dot(q1 - p0, tanT);
            const double lo = std::max(0.0, std::min(s0, s1));
            const double hi = std::min(lenT, std::max(s0, s1));
            const double overlap = hi - lo;
            if (!(overlap > 1.0e-12 * lenT)) continue;

            // Evaluate perpendicular gap at overlap midpoint
            const double xiMidT = 0.5 * (lo + hi) / lenT;
            const Vector2 ptT = p0 + edgeT * xiMidT;
            const Vector2 qs = q1 - q0;
            const double qLen2 = normSquared(qs);
            const double xiMidS = qLen2 > 0.0 ? std::clamp(dot(ptT - q0, qs) / qLen2, 0.0, 1.0) : 0.5;
            const Vector2 ptS = q0 + qs * xiMidS;
            const double gap = norm(ptT - ptS);
            const double maxAllowedGap = std::max(0.45 * std::max(lenT, sf.area), 1.0e-4);
            if (gap > maxAllowedGap) continue;

            overlaps_.push_back({static_cast<int>(j), static_cast<int>(i), overlap, xiMidT});
            forwardWeights_[i].push_back({static_cast<int>(j), overlap});
            reverseWeights_[j].push_back({static_cast<int>(i), overlap});
            tgtSum[i] += overlap;
            srcSum[j] += overlap;
        }
    }

    // Normalize forward & reverse weights; fallback to closest compatible face if a face had no overlap
    for (std::size_t i = 0; i < tgtFaces.size(); ++i) {
        if (tgtSum[i] > 1.0e-15) {
            for (auto& w : forwardWeights_[i]) w.weight /= tgtSum[i];
        } else {
            const Face& tf = targetMesh.faces[tgtFaces[i]];
            int best = 0;
            double bestD2 = std::numeric_limits<double>::max();
            for (std::size_t j = 0; j < srcFaces.size(); ++j) {
                const Face& sf = sourceMesh.faces[srcFaces[j]];
                if (expectOppositeNormals && dot(tf.normal, sf.normal) > 0.25) continue;
                const double d2 = normSquared(tf.centre - sf.centre);
                if (d2 < bestD2) { bestD2 = d2; best = static_cast<int>(j); }
            }
            forwardWeights_[i].push_back({best, 1.0});
            overlaps_.push_back({best, static_cast<int>(i), tf.area, 0.5});
        }
    }
    for (std::size_t j = 0; j < srcFaces.size(); ++j) {
        if (srcSum[j] > 1.0e-15) {
            for (auto& w : reverseWeights_[j]) w.weight /= srcSum[j];
        } else {
            const Face& sf = sourceMesh.faces[srcFaces[j]];
            int best = 0;
            double bestD2 = std::numeric_limits<double>::max();
            for (std::size_t i = 0; i < tgtFaces.size(); ++i) {
                const Face& tf = targetMesh.faces[tgtFaces[i]];
                if (expectOppositeNormals && dot(tf.normal, sf.normal) > 0.25) continue;
                const double d2 = normSquared(sf.centre - tf.centre);
                if (d2 < bestD2) { bestD2 = d2; best = static_cast<int>(i); }
            }
            reverseWeights_[j].push_back({best, 1.0});
        }
    }

    // Build source-node -> target-patch-node interpolation (normal-aware for curved/two-sided patches)
    std::map<int, Vector2> tgtNodeNormal;
    for (int f : tgtFaces) {
        const Face& face = targetMesh.faces[f];
        tgtNodeNormal[face.node0] += face.normal * face.area;
        tgtNodeNormal[face.node1] += face.normal * face.area;
    }
    for (const auto& [tn, nSum] : tgtNodeNormal) {
        const double nLen = norm(nSum);
        const Vector2 nUnit = nLen > 1.0e-15 ? nSum / nLen : Vector2{};
        const auto [sf, xi] = projectToPatchFace(sourceMesh, sourcePatch, targetMesh.nodes[tn],
                                                 (expectOppositeNormals && nLen > 1.0e-15) ? &nUnit : nullptr);
        nodeInterps_.push_back({tn, sourceMesh.faces[sf].node0, sourceMesh.faces[sf].node1, xi});
    }

    // Build source-node -> target-patch-face-centre interpolation
    faceInterps_.resize(tgtFaces.size());
    for (std::size_t i = 0; i < tgtFaces.size(); ++i) {
        const Face& tf = targetMesh.faces[tgtFaces[i]];
        const auto [sf, xi] = projectToPatchFace(sourceMesh, sourcePatch, tf.centre,
                                                 expectOppositeNormals ? &tf.normal : nullptr);
        faceInterps_[i] = {sourceMesh.faces[sf].node0, sourceMesh.faces[sf].node1, xi};
    }
}

std::vector<double> InterfaceMapper::mapFaceToFace(const std::vector<double>& sourceValues) const {
    std::vector<double> result(forwardWeights_.size(), 0.0);
    for (std::size_t i = 0; i < forwardWeights_.size(); ++i) {
        for (const auto& w : forwardWeights_[i]) result[i] += w.weight * sourceValues.at(w.index);
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapFaceToFace(const std::vector<Vector2>& sourceValues) const {
    std::vector<Vector2> result(forwardWeights_.size());
    for (std::size_t i = 0; i < forwardWeights_.size(); ++i) {
        for (const auto& w : forwardWeights_[i]) result[i] += sourceValues.at(w.index) * w.weight;
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapFaceToFaceConservative(const Mesh& sourceMesh, int sourcePatch,
                                                                const Mesh& targetMesh, int targetPatch,
                                                                const std::vector<Vector2>& sourceValues) const {
    const auto& srcFaces = sourceMesh.patches.at(sourcePatch).faces;
    const auto& tgtFaces = targetMesh.patches.at(targetPatch).faces;
    std::vector<Vector2> targetForce(tgtFaces.size());
    for (std::size_t j = 0; j < reverseWeights_.size(); ++j) {
        const Vector2 srcForce = sourceValues.at(j) * sourceMesh.faces[srcFaces[j]].area;
        for (const auto& w : reverseWeights_[j]) {
            targetForce[w.index] += srcForce * w.weight;
        }
    }
    std::vector<Vector2> result(tgtFaces.size());
    for (std::size_t i = 0; i < tgtFaces.size(); ++i) {
        result[i] = targetForce[i] / targetMesh.faces[tgtFaces[i]].area;
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapTractionToTargetNodes(
    const Mesh& sourceMesh, int sourcePatch,
    const Mesh& targetMesh, int targetPatch,
    const std::vector<Vector2>& sourceTractions) const {
    const auto& srcFaces = sourceMesh.patches.at(sourcePatch).faces;
    const auto& tgtFaces = targetMesh.patches.at(targetPatch).faces;
    std::vector<Vector2> nodalForces(targetMesh.nodes.size());

    // Normalize overlap lengths per source face so total force on each source face equals A_src[j] * t_src[j]
    std::vector<double> srcOverlapSum(srcFaces.size(), 0.0);
    for (const OverlapSegment& seg : overlaps_) {
        srcOverlapSum[seg.srcLocal] += seg.length;
    }
    for (const OverlapSegment& seg : overlaps_) {
        const double denom = srcOverlapSum[seg.srcLocal];
        if (!(denom > 1.0e-15)) continue;
        const double effLen = sourceMesh.faces[srcFaces[seg.srcLocal]].area * (seg.length / denom);
        const Vector2 segForce = sourceTractions.at(seg.srcLocal) * effLen;
        const Face& tf = targetMesh.faces[tgtFaces[seg.tgtLocal]];
        // Linear shape function integration over overlap sub-segment: conserves force, moment, and virtual work
        nodalForces[tf.node0] += segForce * (1.0 - seg.tgtXiMid);
        nodalForces[tf.node1] += segForce * seg.tgtXiMid;
    }
    return nodalForces;
}

void InterfaceMapper::computeConservativeChtTemperatures(
    const Mesh& sourceMesh, int sourcePatch,
    const std::vector<double>& tSourceCell, const std::vector<double>& hSource,
    const Mesh& targetMesh, int targetPatch,
    const std::vector<double>& tTargetCell, const std::vector<double>& hTarget,
    double contactResistance,
    std::vector<double>& tSourceFaceOut, std::vector<double>& tTargetFaceOut) const {
    const auto& srcFaces = sourceMesh.patches.at(sourcePatch).faces;
    const auto& tgtFaces = targetMesh.patches.at(targetPatch).faces;
    const std::size_t nSrc = srcFaces.size();
    const std::size_t nTgt = tgtFaces.size();

    std::vector<double> qSrcRate(nSrc, 0.0);
    std::vector<double> qTgtRate(nTgt, 0.0);
    for (const OverlapSegment& seg : overlaps_) {
        const int j = seg.srcLocal;
        const int i = seg.tgtLocal;
        const double hEff = 1.0 / (1.0 / hSource[j] + 1.0 / hTarget[i] + contactResistance);
        const double qSeg = seg.length * hEff * (tSourceCell[j] - tTargetCell[i]);
        // Identical heat rate exits source and enters target -> exact global conservation
        qSrcRate[j] += qSeg;
        qTgtRate[i] -= qSeg;
    }

    tSourceFaceOut.resize(nSrc);
    tTargetFaceOut.resize(nTgt);
    for (std::size_t j = 0; j < nSrc; ++j) {
        const double area = sourceMesh.faces[srcFaces[j]].area;
        tSourceFaceOut[j] = tSourceCell[j] - qSrcRate[j] / std::max(area * hSource[j], 1.0e-30);
    }
    for (std::size_t i = 0; i < nTgt; ++i) {
        const double area = targetMesh.faces[tgtFaces[i]].area;
        tTargetFaceOut[i] = tTargetCell[i] - qTgtRate[i] / std::max(area * hTarget[i], 1.0e-30);
    }
}

std::vector<double> InterfaceMapper::mapFaceToFaceReverse(const std::vector<double>& targetValues) const {
    std::vector<double> result(reverseWeights_.size(), 0.0);
    for (std::size_t j = 0; j < reverseWeights_.size(); ++j) {
        for (const auto& w : reverseWeights_[j]) result[j] += w.weight * targetValues.at(w.index);
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapFaceToFaceReverse(const std::vector<Vector2>& targetValues) const {
    std::vector<Vector2> result(reverseWeights_.size());
    for (std::size_t j = 0; j < reverseWeights_.size(); ++j) {
        for (const auto& w : reverseWeights_[j]) result[j] += targetValues.at(w.index) * w.weight;
    }
    return result;
}

std::vector<std::pair<int, Vector2>> InterfaceMapper::mapNodesToTargetPatchNodes(
    const std::vector<Vector2>& sourceNodalField) const {
    std::vector<std::pair<int, Vector2>> result;
    result.reserve(nodeInterps_.size());
    for (const auto& interp : nodeInterps_) {
        const Vector2 val = sourceNodalField.at(interp.srcNode0) * (1.0 - interp.xi) +
                            sourceNodalField.at(interp.srcNode1) * interp.xi;
        result.emplace_back(interp.targetNode, val);
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapNodalSensitivityToSource(const std::vector<Vector2>& targetNodeValues,
                                                                  std::size_t sourceNodeCount) const {
    if (targetNodeValues.size() != nodeInterps_.size()) {
        throw std::runtime_error("InterfaceMapper::mapNodalSensitivityToSource size mismatch");
    }
    std::vector<Vector2> result(sourceNodeCount);
    for (std::size_t k = 0; k < nodeInterps_.size(); ++k) {
        const NodeInterp& interp = nodeInterps_[k];
        result.at(interp.srcNode0) += targetNodeValues[k] * (1.0 - interp.xi);
        result.at(interp.srcNode1) += targetNodeValues[k] * interp.xi;
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapNodesToTargetPatchFaces(
    const std::vector<Vector2>& sourceNodalField) const {
    std::vector<Vector2> result(faceInterps_.size());
    for (std::size_t i = 0; i < faceInterps_.size(); ++i) {
        const auto& interp = faceInterps_[i];
        result[i] = sourceNodalField.at(interp.srcNode0) * (1.0 - interp.xi) +
                    sourceNodalField.at(interp.srcNode1) * interp.xi;
    }
    return result;
}

std::vector<double> InterfaceMapper::mapCellScalarVolume(const Mesh& sourceMesh,
                                                         const std::vector<double>& sourceCells,
                                                         const Mesh& targetMesh,
                                                         double fallback) {
    std::vector<double> result(targetMesh.cells.size(), fallback);
    if (sourceMesh.cells.empty()) return result;
    const std::vector<CellBBox> srcBoxes = buildCellBBoxes(sourceMesh);
    for (std::size_t tc = 0; tc < targetMesh.cells.size(); ++tc) {
        const Vector2& pt = targetMesh.cells[tc].centre;
        int host = -1;
        for (std::size_t sc = 0; sc < sourceMesh.cells.size(); ++sc) {
            if (!pointInCellBox(srcBoxes[sc], pt)) continue;
            if (pointInConvexCell(sourceMesh, static_cast<int>(sc), pt)) {
                host = static_cast<int>(sc);
                break;
            }
        }
        if (host < 0) continue; // Outside source domain -> keep fallback!
        // Inverse-distance interpolation over host cell and its immediate neighbours
        double wSum = 0.0, vSum = 0.0;
        const double d0 = norm(pt - sourceMesh.cells[host].centre);
        if (d0 < 1.0e-12) {
            result[tc] = sourceCells[host];
            continue;
        }
        const double w0 = 1.0 / d0;
        wSum += w0;
        vSum += w0 * sourceCells[host];
        for (int faceIdx : sourceMesh.cells[host].faces) {
            const Face& f = sourceMesh.faces[faceIdx];
            if (f.isBoundary()) continue;
            const int nb = (f.owner == host) ? f.neighbour : f.owner;
            const double dn = std::max(norm(pt - sourceMesh.cells[nb].centre), 1.0e-12);
            const double wn = 1.0 / dn;
            wSum += wn;
            vSum += wn * sourceCells[nb];
        }
        result[tc] = vSum / wSum;
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::mapCellVectorVolume(const Mesh& sourceMesh,
                                                          const std::vector<Vector2>& sourceCells,
                                                          const Mesh& targetMesh,
                                                          const Vector2& fallback) {
    std::vector<Vector2> result(targetMesh.cells.size(), fallback);
    if (sourceMesh.cells.empty()) return result;
    const std::vector<CellBBox> srcBoxes = buildCellBBoxes(sourceMesh);
    for (std::size_t tc = 0; tc < targetMesh.cells.size(); ++tc) {
        const Vector2& pt = targetMesh.cells[tc].centre;
        int host = -1;
        for (std::size_t sc = 0; sc < sourceMesh.cells.size(); ++sc) {
            if (!pointInCellBox(srcBoxes[sc], pt)) continue;
            if (pointInConvexCell(sourceMesh, static_cast<int>(sc), pt)) {
                host = static_cast<int>(sc);
                break;
            }
        }
        if (host < 0) continue; // Outside source domain -> keep fallback!
        const double d0 = norm(pt - sourceMesh.cells[host].centre);
        if (d0 < 1.0e-12) {
            result[tc] = sourceCells[host];
            continue;
        }
        double wSum = 1.0 / d0;
        Vector2 vSum = sourceCells[host] * wSum;
        for (int faceIdx : sourceMesh.cells[host].faces) {
            const Face& f = sourceMesh.faces[faceIdx];
            if (f.isBoundary()) continue;
            const int nb = (f.owner == host) ? f.neighbour : f.owner;
            const double dn = std::max(norm(pt - sourceMesh.cells[nb].centre), 1.0e-12);
            const double wn = 1.0 / dn;
            wSum += wn;
            vSum += sourceCells[nb] * wn;
        }
        result[tc] = vSum / wSum;
    }
    return result;
}

std::vector<double> InterfaceMapper::mapCellToNodeVolume(const Mesh& sourceMesh,
                                                         const std::vector<double>& sourceCells,
                                                         const Mesh& targetMesh,
                                                         double fallback) {
    std::vector<double> result(targetMesh.nodes.size(), fallback);
    if (sourceMesh.cells.empty()) return result;
    const std::vector<CellBBox> srcBoxes = buildCellBBoxes(sourceMesh);
    for (std::size_t n = 0; n < targetMesh.nodes.size(); ++n) {
        const Vector2& pt = targetMesh.nodes[n];
        double wSum = 0.0, vSum = 0.0;
        bool insideAny = false;
        for (std::size_t sc = 0; sc < sourceMesh.cells.size(); ++sc) {
            if (!pointInCellBox(srcBoxes[sc], pt, 1.0e-8)) continue;
            if (pointInConvexCell(sourceMesh, static_cast<int>(sc), pt, 1.0e-6)) {
                const double d = std::max(norm(pt - sourceMesh.cells[sc].centre), 1.0e-12);
                const double w = 1.0 / d;
                wSum += w;
                vSum += w * sourceCells[sc];
                insideAny = true;
            }
        }
        if (insideAny && wSum > 0.0) {
            result[n] = vSum / wSum;
        }
    }
    return result;
}

std::vector<double> InterfaceMapper::mapCellPowerConservative(const Mesh& sourceMesh,
                                                              const std::vector<double>& sourcePowerDensity,
                                                              const Mesh& targetMesh) {
    std::vector<double> targetPower(targetMesh.cells.size(), 0.0);
    if (sourceMesh.cells.empty() || targetMesh.cells.empty()) return targetPower;
    const std::vector<CellBBox> srcBoxes = buildCellBBoxes(sourceMesh);
    const std::vector<CellBBox> tgtBoxes = buildCellBBoxes(targetMesh);
    for (std::size_t sc = 0; sc < sourceMesh.cells.size(); ++sc) {
        const double q = sourcePowerDensity[sc];
        if (std::abs(q) == 0.0) continue;
        for (std::size_t tc = 0; tc < targetMesh.cells.size(); ++tc) {
            if (!bboxesOverlap(srcBoxes[sc], tgtBoxes[tc])) continue;
            const double area = convexOverlapArea(sourceMesh, static_cast<int>(sc),
                                                  targetMesh, static_cast<int>(tc));
            if (area > 0.0) targetPower[tc] += q * area;
        }
    }
    std::vector<double> result(targetMesh.cells.size(), 0.0);
    for (std::size_t tc = 0; tc < targetMesh.cells.size(); ++tc) {
        result[tc] = targetPower[tc] / std::max(targetMesh.cells[tc].volume, 1.0e-30);
    }
    return result;
}

std::vector<double> InterfaceMapper::mapCellAverageVolume(const Mesh& sourceMesh,
                                                          const std::vector<double>& sourceScalar,
                                                          const Mesh& targetMesh,
                                                          double fallback) {
    std::vector<double> result(targetMesh.cells.size(), fallback);
    if (sourceMesh.cells.empty() || targetMesh.cells.empty()) return result;
    const std::vector<CellBBox> srcBoxes = buildCellBBoxes(sourceMesh);
    const std::vector<CellBBox> tgtBoxes = buildCellBBoxes(targetMesh);
    for (std::size_t tc = 0; tc < targetMesh.cells.size(); ++tc) {
        double num = 0.0;
        double den = 0.0;
        for (std::size_t sc = 0; sc < sourceMesh.cells.size(); ++sc) {
            if (!bboxesOverlap(srcBoxes[sc], tgtBoxes[tc])) continue;
            const double area = convexOverlapArea(sourceMesh, static_cast<int>(sc),
                                                  targetMesh, static_cast<int>(tc));
            if (area > 0.0) {
                num += area * sourceScalar[sc];
                den += area;
            }
        }
        if (den > 1.0e-18) result[tc] = num / den;
    }
    return result;
}

std::vector<Vector2> InterfaceMapper::smoothMeshNodes(
    const Mesh& mesh,
    const std::vector<Vector2>& referenceNodes,
    const std::vector<std::pair<int, Vector2>>& interfaceDisplacements,
    const std::vector<int>& fixedPatches,
    int iterations,
    const std::vector<int>& slideXPatches,
    const std::vector<int>& slideYPatches) {
    const std::size_t nNodes = mesh.nodes.size();
    std::vector<Vector2> disp(nNodes);
    std::vector<char> fixedX(nNodes, 0);
    std::vector<char> fixedY(nNodes, 0);

    for (int patchIdx : fixedPatches) {
        if (patchIdx < 0 || patchIdx >= static_cast<int>(mesh.patches.size())) continue;
        for (int f : mesh.patches[patchIdx].faces) {
            fixedX[mesh.faces[f].node0] = 1; fixedY[mesh.faces[f].node0] = 1;
            fixedX[mesh.faces[f].node1] = 1; fixedY[mesh.faces[f].node1] = 1;
        }
    }
    for (int patchIdx : slideXPatches) {
        if (patchIdx < 0 || patchIdx >= static_cast<int>(mesh.patches.size())) continue;
        for (int f : mesh.patches[patchIdx].faces) {
            fixedY[mesh.faces[f].node0] = 1;
            fixedY[mesh.faces[f].node1] = 1;
        }
    }
    for (int patchIdx : slideYPatches) {
        if (patchIdx < 0 || patchIdx >= static_cast<int>(mesh.patches.size())) continue;
        for (int f : mesh.patches[patchIdx].faces) {
            fixedX[mesh.faces[f].node0] = 1;
            fixedX[mesh.faces[f].node1] = 1;
        }
    }
    for (const auto& [node, d] : interfaceDisplacements) {
        disp[node] = d;
        fixedX[node] = 1;
        fixedY[node] = 1;
    }

    // Inverse-square edge-length weighted nodal Laplacian (stiffens small near-wall cells)
    struct WeightedEdge { int nb; double w; };
    std::vector<std::vector<WeightedEdge>> neighbours(nNodes);
    std::vector<double> weightSum(nNodes, 0.0);
    for (const Face& face : mesh.faces) {
        const double len2 = std::max(normSquared(referenceNodes[face.node1] - referenceNodes[face.node0]), 1.0e-18);
        const double w = 1.0 / len2;
        neighbours[face.node0].push_back({face.node1, w});
        neighbours[face.node1].push_back({face.node0, w});
        weightSum[face.node0] += w;
        weightSum[face.node1] += w;
    }

    const int maxIt = std::max(iterations, 500);
    for (int iter = 0; iter < maxIt; ++iter) {
        double maxChange = 0.0;
        for (std::size_t n = 0; n < nNodes; ++n) {
            if ((fixedX[n] && fixedY[n]) || !(weightSum[n] > 0.0)) continue;
            Vector2 avg;
            for (const auto& e : neighbours[n]) avg += disp[e.nb] * e.w;
            avg /= weightSum[n];
            Vector2 next = disp[n];
            if (!fixedX[n]) next.x = disp[n].x + 1.4 * (avg.x - disp[n].x);
            if (!fixedY[n]) next.y = disp[n].y + 1.4 * (avg.y - disp[n].y);
            maxChange = std::max(maxChange, norm(next - disp[n]));
            disp[n] = next;
        }
        if (maxChange < 1.0e-12) break;
    }

    std::vector<Vector2> updated(nNodes);
    for (std::size_t n = 0; n < nNodes; ++n) {
        updated[n] = referenceNodes[n] + disp[n];
    }
    return updated;
}

double AitkenRelaxation::update(std::vector<double>& current, const std::vector<double>& predicted) {
    if (current.size() != predicted.size()) {
        throw std::runtime_error("AitkenRelaxation vector size mismatch");
    }
    std::vector<double> residual(current.size(), 0.0);
    double resNorm2 = 0.0;
    for (std::size_t i = 0; i < current.size(); ++i) {
        residual[i] = predicted[i] - current[i];
        resNorm2 += residual[i] * residual[i];
    }
    if (!previousResidual_.empty()) {
        double num = 0.0;
        double den = 0.0;
        for (std::size_t i = 0; i < residual.size(); ++i) {
            const double diff = residual[i] - previousResidual_[i];
            num += previousResidual_[i] * diff;
            den += diff * diff;
        }
        if (den > 1.0e-30) {
            const double nextOmega = -omega_ * (num / den);
            omega_ = std::clamp(nextOmega, minOmega_, maxOmega_);
        }
    }
    for (std::size_t i = 0; i < current.size(); ++i) {
        current[i] += omega_ * residual[i];
    }
    previousResidual_ = std::move(residual);
    return std::sqrt(resNorm2);
}

} // namespace mp
