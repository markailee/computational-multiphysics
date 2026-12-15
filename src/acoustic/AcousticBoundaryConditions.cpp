#include "acoustic/AcousticBoundaryConditions.hpp"

#include <sstream>
#include <stdexcept>
#include <string>

namespace mp {
namespace {

AcousticBoundaryCondition parseCondition(const std::string& patch, const std::string& text) {
    std::istringstream input(text);
    std::string name;
    input >> name;
    name = lowercase(name);
    AcousticBoundaryCondition result;
    if (name == "rigid" || name == "hardwall" || name == "wall" || name == "zerogradient") {
        result.kind = AcousticBoundaryKind::Rigid;
    } else if (name == "absorbing" || name == "nonreflecting") {
        result.kind = AcousticBoundaryKind::Absorbing;
    } else if (name == "impedance") {
        double zValue = 0.0;
        if (input >> zValue) {
            if (!(zValue > 0.0)) {
                throw std::runtime_error("Acoustic impedance Z must be positive on patch: " + patch);
            }
            result.kind = AcousticBoundaryKind::Impedance;
            result.impedance = zValue;
        } else {
            input.clear();
            result.kind = AcousticBoundaryKind::Absorbing;
        }
    } else if (name == "vibrating" || name == "vibratingwall" || name == "normalacceleration" || name == "piston") {
        result.kind = AcousticBoundaryKind::VibratingWall;
        double amp = 0.0;
        if (input >> amp) {
            double freq = 0.0;
            if (!(input >> freq)) {
                throw std::runtime_error("Acoustic vibrating boundary requires both amplitude and frequency on patch: " + patch);
            }
            result.accelerationAmplitude = amp;
            result.accelerationFrequency = freq;
            if (input >> result.accelerationPhase) {
                if (input >> result.accelerationRampTime) {
                } else {
                    input.clear();
                }
            } else {
                input.clear();
            }
        } else {
            input.clear();
            result.accelerationAmplitude = 0.0;
            result.accelerationFrequency = 1.0;
        }
    } else if (name == "fixedvalue") {
        result.kind = AcousticBoundaryKind::FixedValue;
        if (!(input >> result.value)) {
            throw std::runtime_error("Acoustic fixedValue requires a pressure on patch: " + patch);
        }
    } else if (name == "planewave") {
        result.kind = AcousticBoundaryKind::PlaneWave;
    } else {
        throw std::runtime_error("Unknown acoustic pressure boundary '" + name + "' on patch: " + patch);
    }
    std::string extra;
    if (input >> extra) throw std::runtime_error("Unexpected acoustic boundary data on patch: " + patch);
    return result;
}

} // namespace

AcousticBoundaryConditions::AcousticBoundaryConditions(const Mesh& mesh, const Config& config)
    : conditions_(mesh.faces.size()) {
    for (std::size_t patch = 0; patch < mesh.patches.size(); ++patch) {
        const std::string& name = mesh.patches[patch].name;
        const AcousticBoundaryCondition condition = parseCondition(name, config.require("boundary." + name + ".pressure"));
        for (int face : mesh.patches[patch].faces) conditions_[face] = condition;
    }
}

} // namespace mp
