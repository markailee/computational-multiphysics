#pragma once

#include "fvm/Config.hpp"

#include <filesystem>
#include <string>

namespace mp {

class CoupledSolver {
public:
    CoupledSolver(const Config& config, std::filesystem::path caseDirectory);
    void run();

private:
    void runFlowHeat();
    void runFlowStructure();
    void runFlowAcoustic();
    void runStructureAcoustic();
    void runFlowHeatStructure();
    void runNeutronFlowHeatMsr();
    void runNeutronFlowHeatPwr();
    void runAleGclTest();

    std::filesystem::path resolvePath(const std::string& pathStr) const;

    const Config& config_;
    std::filesystem::path caseDirectory_;
    std::string couplingType_;
};

} // namespace mp
