#include "elastic/ElasticBoundaryConditions.hpp"

#include <sstream>
#include <stdexcept>
#include <string>

namespace mp {
namespace {

ElasticBoundaryCondition parseDisplacement(const std::string& patch, const std::string& text) {
    std::istringstream input(text);
    std::string name;
    input >> name;
    name = lowercase(name);
    ElasticBoundaryCondition result;
    if (name == "free" || name == "tractionfree" || name == "zerotraction") {
    } else if (name == "clamped" || name == "fixed") {
        result.fixed = {true, true};
    } else if (name == "fixedvalue" || name == "fixeddisplacement") {
        result.fixed = {true, true};
        if (!(input >> result.displacement)) {
            throw std::runtime_error("Elastic fixedValue requires two displacement components on patch: " + patch);
        }
    } else if (name == "rollerx" || name == "symmetryx" || name == "fixedx") {
        result.fixed[0] = true;
    } else if (name == "rollery" || name == "symmetryy" || name == "fixedy") {
        result.fixed[1] = true;
    } else {
        throw std::runtime_error("Unknown elastic displacement boundary '" + name + "' on patch: " + patch);
    }
    std::string extra;
    if (input >> extra) throw std::runtime_error("Unexpected elastic displacement data on patch: " + patch);
    return result;
}

void parseTraction(const std::string& patch, const std::string& text, ElasticBoundaryCondition& condition) {
    std::istringstream input(text);
    std::string name;
    input >> name;
    name = lowercase(name);
    if (name == "constant" || name == "fixedvalue") {
        if (!(input >> condition.traction)) {
            throw std::runtime_error("Elastic traction requires two components on patch: " + patch);
        }
    } else if (name == "kirsch" || name == "kirschx") {
        condition.useKirsch = true;
        if (!(input >> condition.kirschTension >> condition.kirschRadius)) {
            throw std::runtime_error("Elastic Kirsch traction requires tension and hole radius on patch: " + patch);
        }
        double cx = 0.0;
        if (input >> cx) {
            double cy = 0.0;
            if (!(input >> cy)) {
                throw std::runtime_error("Elastic Kirsch traction requires both cx and cy center coordinates on patch: " + patch);
            }
            condition.kirschCenter = {cx, cy};
        } else {
            input.clear();
        }
        if (!(condition.kirschRadius > 0.0)) {
            throw std::runtime_error("Elastic Kirsch hole radius must be positive on patch: " + patch);
        }
    } else if (name == "parabolic_y" || name == "parabolicy") {
        condition.useParabolicY = true;
        if (!(input >> condition.parabolicLoad >> condition.parabolicYMin >> condition.parabolicYMax)) {
            throw std::runtime_error("Elastic parabolic_y traction requires totalLoad yMin yMax on patch: " + patch);
        }
        if (!(condition.parabolicYMax > condition.parabolicYMin)) {
            throw std::runtime_error("Elastic parabolic_y requires yMax > yMin on patch: " + patch);
        }
    } else {
        try {
            const double x = std::stod(name);
            double y = 0.0;
            if (!(input >> y)) throw std::runtime_error("Elastic traction requires two components on patch: " + patch);
            condition.traction = {x, y};
        } catch (const std::invalid_argument&) {
            throw std::runtime_error("Unknown elastic traction boundary on patch: " + patch);
        }
    }
    std::string extra;
    if (input >> extra) throw std::runtime_error("Unexpected elastic traction data on patch: " + patch);
}

} // namespace

ElasticBoundaryConditions::ElasticBoundaryConditions(const Mesh& mesh, const Config& config)
    : conditions_(mesh.faces.size()) {
    for (std::size_t patch = 0; patch < mesh.patches.size(); ++patch) {
        const std::string& name = mesh.patches[patch].name;
        const std::string prefix = "boundary." + name + ".";
        ElasticBoundaryCondition condition = parseDisplacement(name, config.require(prefix + "displacement"));
        const bool hasTraction = config.has(prefix + "traction");
        const bool hasPressure = config.has(prefix + "pressure");
        if (hasTraction && hasPressure) {
            throw std::runtime_error("Specify only one of traction and pressure on elastic patch: " + name);
        }
        if (hasTraction) parseTraction(name, config.require(prefix + "traction"), condition);
        if (hasPressure) {
            condition.pressure = config.number(prefix + "pressure", 0.0);
            condition.usePressure = true;
        }
        for (int face : mesh.patches[patch].faces) conditions_[face] = condition;
    }
}

} // namespace mp
