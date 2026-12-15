#pragma once

#include "fvm/Config.hpp"
#include "fvm/Field.hpp"
#include "fvm/Gradient.hpp"
#include "material/MaterialModel.hpp"

#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace mp {

class MultiSpeciesModel;

struct MultiphaseContext {
    const Mesh& mesh;
    VectorField& velocity;
    ScalarField& pressure;
    const std::vector<double>& massFlux;
    const std::vector<double>& volumetricFlux;
    std::vector<double>& density;
    std::vector<double>& viscosity;
    const GradientScheme& gradient;
    MaterialModel& material;
    MultiSpeciesModel* species = nullptr;
    Vector2 gravity;
    double dt = 0.0;
    double time = 0.0;
    bool hasOldOld = false;
};

class MultiphaseModel {
public:
    virtual ~MultiphaseModel() = default;
    virtual std::string name() const = 0;

    virtual void initialize(MaterialModel& material) = 0;
    virtual void beginOuterIteration() = 0;
    virtual void solve(MultiphaseContext& context) = 0;
    virtual void updateProperties(MaterialModel& material,
                                  std::vector<double>& density,
                                  std::vector<double>& viscosity) const;
    virtual Vector2 momentumSource(std::size_t cell) const;
    virtual double faceBodyForceJump(std::size_t faceIndex) const;
    virtual void updateTimeHistory() = 0;
    virtual void saveState();
    virtual void restoreState();
    virtual double change() const = 0;
    virtual void appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                                    std::map<std::string, const VectorField*>& vectors) const;
};

std::unique_ptr<MultiphaseModel> makeMultiphaseModel(const Mesh& mesh, const Config& config,
                                                     const std::filesystem::path& caseDirectory = {});

} // namespace mp
