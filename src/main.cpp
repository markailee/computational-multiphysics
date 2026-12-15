#include "acoustic/AcousticSolver.hpp"
#include "coupling/CoupledSolver.hpp"
#include "elastic/ElasticSolver.hpp"
#include "flow/SimpleSolver.hpp"
#include "heat/SolidHeatSolver.hpp"
#include "neutron/NeutronSolver.hpp"
#include "mesh/GmshReader.hpp"

#include <petsc.h>

#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    PetscErrorCode status = PetscInitialize(&argc, &argv, nullptr,
        "2D unstructured finite-volume multiphysics solver\n"
        "Usage: multiphysics <case-directory-or-case.in> [PETSc options]\n");
    if (status != PETSC_SUCCESS) return static_cast<int>(status);
    int result = 0;
    try {
        int ranks = 1;
        MPI_Comm_size(PETSC_COMM_WORLD, &ranks);
        if (ranks != 1) throw std::runtime_error("This build currently supports serial execution; run without mpirun");
        if (argc < 2) throw std::runtime_error("Usage: multiphysics <case-directory-or-case.in> [PETSc options]");
        std::filesystem::path input = std::filesystem::absolute(argv[1]);
        const std::filesystem::path caseFile = std::filesystem::is_directory(input) ? input / "case.in" : input;
        const std::filesystem::path caseDirectory = caseFile.parent_path();
        mp::Config config(caseFile);
        mp::ConfigAudit configAudit(config, std::cerr);
        const std::string physics = mp::lowercase(config.get("physics", "flow"));
        if (physics == "coupled" || physics == "multiphysics") {
            mp::CoupledSolver solver(config, caseDirectory);
            solver.run();
        } else {
            std::filesystem::path meshFile = config.require("mesh");
            if (meshFile.is_relative()) meshFile = caseDirectory / meshFile;
            mp::Mesh mesh = mp::readGmsh(meshFile);
            if (physics == "acoustic") {
                mp::AcousticSolver solver(mesh, config, caseDirectory);
                solver.run();
            } else if (physics == "elastic" || physics == "elasticity" || physics == "solid") {
                mp::ElasticSolver solver(mesh, config, caseDirectory);
                solver.run();
            } else if (physics == "heat" || physics == "solid_heat" || physics == "conduction") {
                mp::SolidHeatSolver solver(mesh, config, caseDirectory);
                solver.run();
            } else if (physics == "neutron" || physics == "neutronics") {
                mp::NeutronSolver solver(mesh, config, caseDirectory);
                solver.run();
            } else if (physics == "flow" || physics == "incompressible") {
                mp::SimpleSolver solver(mesh, config, caseDirectory);
                solver.run();
            } else {
                throw std::runtime_error("Unknown physics module: " + physics);
            }
        }
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        result = 1;
    }
    status = PetscFinalize();
    return result != 0 ? result : static_cast<int>(status);
}
