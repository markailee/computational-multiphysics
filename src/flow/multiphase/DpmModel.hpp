#pragma once

#include "flow/multiphase/MultiphaseModel.hpp"

#include <cstdint>

namespace mp {

struct ParticleParcel {
    Vector2 position;
    Vector2 velocity;
    double diameter = 1.0e-4;
    double density = 2500.0;
    double temperature = 300.0;
    double mass = 0.0;
    std::uint64_t particleCount = 1;
    std::size_t materialIndex = 0;
    int cell = -1;
    bool active = true;
};

struct DiscretePhaseSources {
    std::vector<double> mass;
    std::vector<double> energy;
    std::vector<double> speciesMass;
    std::vector<Vector2> momentum;
};

class DpmModel final : public MultiphaseModel {
public:
    DpmModel(const Mesh& mesh, const Config& config, std::filesystem::path caseDirectory);

    std::string name() const override { return "dpm"; }
    void initialize(MaterialModel& material) override;
    void beginOuterIteration() override;
    void solve(MultiphaseContext& context) override;
    Vector2 momentumSource(std::size_t cell) const override;
    void updateTimeHistory() override;
    void saveState() override;
    void restoreState() override;
    double change() const override { return change_; }
    void appendOutputFields(std::map<std::string, const ScalarField*>& scalars,
                            std::map<std::string, const VectorField*>& vectors) const override;

    void inject(const ParticleParcel& parcel);
    const DiscretePhaseSources& continuousPhaseSources() const { return sources_; }
    const std::vector<ParticleParcel>& parcels() const { return parcels_; }

private:
    int locateCell(const Vector2& point, int hint) const;
    bool pointInCell(int cellIndex, const Vector2& point) const;
    void loadConfiguredParcels();
    void writeTrajectorySnapshot(double time, bool append) const;

    const Mesh& mesh_;
    const Config& config_;
    std::filesystem::path caseDirectory_;
    bool twoWayCoupling_ = false;
    std::string wallMode_ = "reflect";
    double restitution_ = 0.9;
    int substeps_ = 20;
    bool stokesDragOnly_ = false;
    std::filesystem::path trajectoryFile_;

    std::vector<ParticleParcel> parcels_;
    std::vector<ParticleParcel> oldParcels_;
    std::vector<ParticleParcel> savedParcels_;
    std::vector<ParticleParcel> savedOldParcels_;
    DiscretePhaseSources sources_;
    ScalarField concentration_;
    VectorField momentumSourceField_;
    double lastTime_ = 0.0;
    double change_ = 0.0;
    bool initialized_ = false;
    bool trajectoryHeaderWritten_ = false;
};

} // namespace mp
