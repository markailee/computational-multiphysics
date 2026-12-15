#pragma once

#include "fvm/Config.hpp"
#include "mesh/Mesh.hpp"

#include <array>
#include <vector>

namespace mp {

struct ElasticBoundaryCondition {
    std::array<bool, 2> fixed{false, false};
    Vector2 displacement;
    Vector2 traction;
    double pressure = 0.0;
    double kirschTension = 0.0;
    double kirschRadius = 1.0;
    Vector2 kirschCenter;
    double parabolicLoad = 0.0;
    double parabolicYMin = 0.0;
    double parabolicYMax = 1.0;
    bool usePressure = false;
    bool useKirsch = false;
    bool useParabolicY = false;
};

class ElasticBoundaryConditions {
public:
    ElasticBoundaryConditions(const Mesh& mesh, const Config& config);

    const ElasticBoundaryCondition& face(int faceIndex) const { return conditions_[faceIndex]; }

private:
    std::vector<ElasticBoundaryCondition> conditions_;
};

} // namespace mp
