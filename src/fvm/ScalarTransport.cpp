#include "fvm/ScalarTransport.hpp"

#include "fvm/Operators.hpp"

#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <algorithm>
#include <stdexcept>

namespace mp {

LinearSolveInfo solveScalarTransport(const Mesh& mesh, const GradientScheme& gradientScheme,
                                     PetscLinearSystem& system, ScalarTransportEquation& equation) {
    const int cellCount = static_cast<int>(mesh.cells.size());
    if (equation.additionalFaceFlux && equation.additionalFaceFlux->size() != mesh.faces.size()) {
        throw std::runtime_error("Additional scalar face-flux size does not match the mesh");
    }
    if ((equation.densityField && equation.densityField->size() != mesh.cells.size()) ||
        (equation.oldDensityField && equation.oldDensityField->size() != mesh.cells.size()) ||
        (equation.oldOldDensityField && equation.oldOldDensityField->size() != mesh.cells.size())) {
        throw std::runtime_error("Scalar-transport density-field size does not match the mesh");
    }
    if ((equation.oldVolumeField && equation.oldVolumeField->size() != mesh.cells.size()) ||
        (equation.oldOldVolumeField && equation.oldOldVolumeField->size() != mesh.cells.size())) {
        throw std::runtime_error("Scalar-transport volume-field size does not match the mesh");
    }
    if ((equation.robinCoefficient && equation.robinCoefficient->size() != mesh.faces.size()) ||
        (equation.robinAmbient && equation.robinAmbient->size() != mesh.faces.size())) {
        throw std::runtime_error("Scalar-transport Robin boundary array size does not match the mesh");
    }
    const auto gradient = gradientScheme.scalar(equation.field);
    std::vector<ScalarGradient> limitedGradient;
    const std::vector<ScalarGradient>* convectionGradient = &gradient;
    const GradientLimiter activeLimiter = equation.gradientLimiter != GradientLimiter::None
        ? equation.gradientLimiter
        : (equation.barthJespersen ? GradientLimiter::BarthJespersen : GradientLimiter::None);
    if (activeLimiter != GradientLimiter::None) {
        limitedGradient = applyGradientLimiter(equation.field, gradient, activeLimiter);
        convectionGradient = &limitedGradient;
    }
    std::vector<Hessian2> hessian;
    if (equation.skewCorrection) hessian = estimateHessian(equation.field);
    SparseMatrix matrix(cellCount);
    std::vector<double> rhs(cellCount);
    for (int cell = 0; cell < cellCount; ++cell) {
        const double volume = mesh.cells[cell].volume;
        const double oldVolume = equation.oldVolumeField ? (*equation.oldVolumeField)[cell] : volume;
        const double oldOldVolume = equation.oldOldVolumeField ? (*equation.oldOldVolumeField)[cell] : oldVolume;
        const double currentDensity = equation.densityField ? (*equation.densityField)[cell] : equation.density;
        const double oldDensity = equation.oldDensityField ? (*equation.oldDensityField)[cell] : currentDensity;
        const double oldOldDensity = equation.oldOldDensityField ? (*equation.oldOldDensityField)[cell] : oldDensity;
        matrix.add(cell, cell, currentDensity * volume * equation.time.current +
                               volume * equation.destruction[cell]);
        rhs[cell] = volume * equation.source[cell] +
                    oldDensity * oldVolume * equation.time.previous * equation.old[cell] +
                    oldOldDensity * oldOldVolume * equation.time.previousPrevious * equation.oldOld[cell];
    }

    for (std::size_t faceIndex = 0; faceIndex < mesh.internalFaceCount(); ++faceIndex) {
        const Face& face = mesh.faces[faceIndex];
        const int owner = face.owner;
        const int neighbour = face.neighbour;
        double faceDiffusivity = 0.0;
        if (equation.harmonicDiffusivity) {
            const double dO = equation.diffusivity[owner];
            const double dN = equation.diffusivity[neighbour];
            if (dO > 0.0 && dN > 0.0) {
                faceDiffusivity = 1.0 / ((1.0 - face.ownerWeight) / dO + face.ownerWeight / dN);
            }
        } else {
            faceDiffusivity = face.ownerWeight * equation.diffusivity[owner] +
                (1.0 - face.ownerWeight) * equation.diffusivity[neighbour];
        }
        const double diffusion = diffusionConductance(mesh, faceIndex, faceDiffusivity);
        matrix.add(owner, owner, diffusion);
        matrix.add(owner, neighbour, -diffusion);
        matrix.add(neighbour, neighbour, diffusion);
        matrix.add(neighbour, owner, -diffusion);

        const Vector2 correctionVector = nonOrthogonalVector(mesh, faceIndex);
        const Vector2 faceGradient = face.ownerWeight * gradient[owner] +
            (1.0 - face.ownerWeight) * gradient[neighbour];
        double skewTerm = hessian.empty() ? 0.0 : skewDiffusionCorrection(mesh, faceIndex, hessian);
        {
            // The Hessian term is explicit and has no sign guarantee: bound it by the two-point diffusive
            // flux so that under-resolved fronts (flames, shocks) fall back to the plain TPFA stencil.
            const double bound = std::abs(equation.field[neighbour] - equation.field[owner]) * diffusion /
                std::max(faceDiffusivity, 1.0e-300);
            skewTerm = saturateCorrection(skewTerm, bound);
        }
        const double correction = faceDiffusivity * (dot(correctionVector, faceGradient) + skewTerm);
        rhs[owner] += correction;
        rhs[neighbour] -= correction;

        const double flux = equation.massFlux[faceIndex];
        const ConvectionCoefficients convection = upwindConvection(flux);
        matrix.add(owner, owner, convection.ownerDiagonal);
        matrix.add(owner, neighbour, convection.ownerToNeighbour);
        matrix.add(neighbour, neighbour, convection.neighbourDiagonal);
        matrix.add(neighbour, owner, convection.neighbourToOwner);
        const double upwind = flux >= 0.0 ? equation.field[owner] : equation.field[neighbour];
        const double reconstructed = equation.secondOrderConvection
            ? secondOrderUpwindFaceValue(mesh, equation.field, *convectionGradient, faceIndex, flux, equation.gradientLimiter) : upwind;
        const double deferred = flux * (reconstructed - upwind);
        rhs[owner] -= deferred;
        rhs[neighbour] += deferred;
        if (equation.additionalFaceFlux) {
            rhs[owner] -= (*equation.additionalFaceFlux)[faceIndex];
            rhs[neighbour] += (*equation.additionalFaceFlux)[faceIndex];
        }
    }

    for (std::size_t faceIndex = mesh.internalFaceCount(); faceIndex < mesh.faces.size(); ++faceIndex) {
        const Face& face = mesh.faces[faceIndex];
        const int owner = face.owner;
        const double hRobin = (equation.robinCoefficient && equation.robinAmbient)
            ? (*equation.robinCoefficient)[faceIndex] : 0.0;
        if (hRobin > 0.0) {
            const double gamma = equation.diffusivity[owner];
            const double gDiff = gamma / face.delta;
            const double denom = gDiff + hRobin;
            if (denom > 0.0) {
                const double hEff = (gDiff * hRobin / denom) * face.area;
                matrix.add(owner, owner, hEff);
                rhs[owner] += hEff * (*equation.robinAmbient)[faceIndex] +
                    (hRobin / denom) * gamma * dot(nonOrthogonalVector(mesh, faceIndex), gradient[owner]);
            }
        } else if (equation.field.boundaryDirichlet(faceIndex)) {
            const double diffusion = diffusionConductance(mesh, faceIndex, equation.diffusivity[owner]);
            matrix.add(owner, owner, diffusion);
            rhs[owner] += diffusion * equation.field.boundary(faceIndex) +
                equation.diffusivity[owner] * dot(nonOrthogonalVector(mesh, faceIndex), gradient[owner]);
        }

        const double flux = equation.massFlux[faceIndex];
        const double upwind = flux >= 0.0 ? equation.field[owner] : equation.field.boundary(faceIndex);
        const double reconstructed = equation.secondOrderConvection
            ? secondOrderUpwindFaceValue(mesh, equation.field, *convectionGradient, faceIndex, flux, equation.gradientLimiter) : upwind;
        if (flux >= 0.0) matrix.add(owner, owner, flux);
        else rhs[owner] -= flux * upwind;
        rhs[owner] -= flux * (reconstructed - upwind);
        if (equation.additionalFaceFlux) rhs[owner] -= (*equation.additionalFaceFlux)[faceIndex];
    }

    for (int cell = 0; cell < cellCount; ++cell) {
        if (equation.constrainedCells[cell]) continue;
        const Cell& controlVolume = mesh.cells[cell];
        const double volume = controlVolume.volume;
        const double oldVolume = equation.oldVolumeField ? (*equation.oldVolumeField)[cell] : volume;
        const double oldOldVolume = equation.oldOldVolumeField ? (*equation.oldOldVolumeField)[cell] : oldVolume;
        const double currentDensity = equation.densityField ? (*equation.densityField)[cell] : equation.density;
        const double oldDensity = equation.oldDensityField ? (*equation.oldDensityField)[cell] : currentDensity;
        const double oldOldDensity = equation.oldOldDensityField ? (*equation.oldOldDensityField)[cell] : oldDensity;
        double imbalance = equation.time.current * currentDensity * volume -
            equation.time.previous * oldDensity * oldVolume -
            equation.time.previousPrevious * oldOldDensity * oldOldVolume;
        for (std::size_t i = 0; i < controlVolume.faces.size(); ++i) {
            imbalance += controlVolume.faceSigns[i] * equation.massFlux[controlVolume.faces[i]];
        }
        if (imbalance < 0.0) {
            matrix.add(cell, cell, -imbalance);
        } else if (imbalance > 0.0) {
            rhs[cell] += imbalance * equation.previous[cell];
        }
    }

    for (int cell = 0; cell < cellCount; ++cell) {
        if (equation.constrainedCells[cell]) {
            // Only face neighbours can couple to this cell: move their known contribution to
            // the right-hand side, then replace the row/column by the identity.
            std::vector<int> neighbours;
            for (const int faceIndex : mesh.cells[cell].faces) {
                const Face& face = mesh.faces[faceIndex];
                if (face.isBoundary()) continue;
                neighbours.push_back(face.owner == cell ? face.neighbour : face.owner);
            }
            for (const int other : neighbours) {
                const auto& entries = matrix.row(other);
                const auto coefficient = entries.find(cell);
                if (coefficient != entries.end()) rhs[other] -= coefficient->second * equation.constrainedValues[cell];
            }
            matrix.pinZero(cell, neighbours);
            rhs[cell] = equation.constrainedValues[cell];
            continue;
        }
        const double diagonal = matrix.diagonal(cell);
        if (!(diagonal > 0.0)) throw std::runtime_error("Non-positive scalar-transport diagonal");
        const double relaxation = diagonal * (1.0 / equation.relaxation - 1.0);
        matrix.add(cell, cell, relaxation);
        rhs[cell] += relaxation * equation.previous[cell];
    }

    system.setMatrix(matrix);
    return system.solve(rhs, equation.field.values(), equation.linearSolver, equation.preconditioner,
                        equation.linearRelativeTolerance, equation.linearAbsoluteTolerance,
                        equation.maximumLinearIterations);
}

} // namespace mp
