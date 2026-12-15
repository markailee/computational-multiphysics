#pragma once

#include "material/MaterialModel.hpp"

namespace mp {

class IdealGasMixture final : public MaterialModel {
public:
    explicit IdealGasMixture(const Config& config);

    std::string name() const override { return "ideal-gas-mixture"; }
    MaterialKind kind() const override { return MaterialKind::IdealGasMixture; }
    MaterialProperties properties(const MaterialState& state) const override;
    const std::vector<SpeciesProperties>* speciesDefinitions() const override { return &species_; }
    double enthalpyReferenceTemperature() const override { return enthalpyReferenceTemperature_; }
    double speciesSpecificHeat(std::size_t species, double temperature) const override;
    double speciesSensibleEnthalpy(std::size_t species, double temperature) const override;
    double speciesEnthalpy(std::size_t species, double temperature) const override;
    double mixtureEnthalpy(double temperature, const std::vector<double>& massFractions,
                           bool includeFormation = true) const override;
    double temperatureFromEnthalpy(double enthalpy, const std::vector<double>& massFractions,
                                   double initialGuess, bool includeFormation = true) const override;

private:
    std::vector<SpeciesProperties> species_;
    std::vector<std::vector<double>> binaryDiffusivities_;
    double enthalpyReferenceTemperature_ = 0.0;
    bool hasVariableCp_ = false;
    bool mixtureAveragedDiffusion_ = false;
};

} // namespace mp
