#include "material/IdealGasMixture.hpp"

#include "material/MaterialParsing.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace mp {

IdealGasMixture::IdealGasMixture(const Config& config) {
    const std::vector<std::string> names = material::names(config, "species");
    bool hasFormationEnthalpy = false;
    for (const std::string& name : names) {
        const std::string prefix = "species." + name + ".";
        SpeciesProperties properties;
        properties.name = name;
        properties.molarMass = material::number(config, prefix + "molar_mass");
        properties.viscosity = material::number(config, prefix + "viscosity", false);
        properties.thermalConductivity = material::number(config, prefix + "thermal_conductivity", false);
        properties.specificHeatCapacity = material::number(config, prefix + "specific_heat");
        if (config.has(prefix + "specific_heat_slope")) {
            properties.specificHeatSlope = config.number(prefix + "specific_heat_slope", 0.0);
            if (!std::isfinite(properties.specificHeatSlope)) {
                throw std::runtime_error("Invalid specific_heat_slope for species " + name);
            }
            if (properties.specificHeatSlope != 0.0) hasVariableCp_ = true;
        }
        if (config.has(prefix + "formation_enthalpy")) {
            properties.formationEnthalpy = config.number(prefix + "formation_enthalpy", 0.0);
            if (!std::isfinite(properties.formationEnthalpy)) {
                throw std::runtime_error("Invalid formation_enthalpy for species " + name);
            }
            hasFormationEnthalpy = true;
        }
        properties.diffusivity = material::number(config, prefix + "diffusivity", false);
        species_.push_back(properties);
    }
    if (config.has("enthalpy_reference_temperature")) {
        enthalpyReferenceTemperature_ = config.number("enthalpy_reference_temperature", 298.15);
        if (!std::isfinite(enthalpyReferenceTemperature_) || enthalpyReferenceTemperature_ < 0.0) {
            throw std::runtime_error("enthalpy_reference_temperature must be non-negative");
        }
    } else {
        enthalpyReferenceTemperature_ = hasFormationEnthalpy ? 298.15 : 0.0;
    }

    const std::string diffusion = lowercase(config.get("diffusion_model", "constant"));
    if (diffusion == "constant" || diffusion == "fick") {
        mixtureAveragedDiffusion_ = false;
    } else if (diffusion == "mixture_averaged" || diffusion == "wilke") {
        mixtureAveragedDiffusion_ = true;
    } else {
        throw std::runtime_error("Unknown diffusion_model: " + diffusion);
    }

    const std::size_t count = species_.size();
    binaryDiffusivities_.assign(count, std::vector<double>(count, 0.0));
    for (std::size_t k = 0; k < count; ++k) binaryDiffusivities_[k][k] = species_[k].diffusivity;
    if (!mixtureAveragedDiffusion_ || count < 2) return;
    for (std::size_t k = 0; k < count; ++k) {
        for (std::size_t l = k + 1; l < count; ++l) {
            const std::string key = "binary_diffusion." + species_[k].name + "." + species_[l].name;
            const std::string revKey = "binary_diffusion." + species_[l].name + "." + species_[k].name;
            const double value = config.has(key) ? material::number(config, key) : material::number(config, revKey);
            binaryDiffusivities_[k][l] = value;
            binaryDiffusivities_[l][k] = value;
        }
    }
}

double IdealGasMixture::speciesSpecificHeat(std::size_t species, double temperature) const {
    const SpeciesProperties& sp = species_.at(species);
    return std::max(1.0, sp.specificHeatCapacity + sp.specificHeatSlope * (temperature - enthalpyReferenceTemperature_));
}

double IdealGasMixture::speciesSensibleEnthalpy(std::size_t species, double temperature) const {
    const SpeciesProperties& sp = species_.at(species);
    const double dT = temperature - enthalpyReferenceTemperature_;
    return sp.specificHeatCapacity * dT + 0.5 * sp.specificHeatSlope * dT * dT;
}

double IdealGasMixture::speciesEnthalpy(std::size_t species, double temperature) const {
    return species_.at(species).formationEnthalpy + speciesSensibleEnthalpy(species, temperature);
}

double IdealGasMixture::mixtureEnthalpy(double temperature, const std::vector<double>& massFractions,
                                        bool includeFormation) const {
    if (massFractions.size() != species_.size()) {
        throw std::runtime_error("Mass-fraction size does not match species count");
    }
    double enthalpy = 0.0;
    for (std::size_t k = 0; k < species_.size(); ++k) {
        const double hk = includeFormation ? speciesEnthalpy(k, temperature) : speciesSensibleEnthalpy(k, temperature);
        enthalpy += massFractions[k] * hk;
    }
    return enthalpy;
}

double IdealGasMixture::temperatureFromEnthalpy(double enthalpy, const std::vector<double>& massFractions,
                                                double initialGuess, bool includeFormation) const {
    if (massFractions.size() != species_.size()) {
        throw std::runtime_error("Mass-fraction size does not match species count");
    }
    if (!hasVariableCp_) {
        double formation = 0.0;
        double cpMix = 0.0;
        for (std::size_t k = 0; k < species_.size(); ++k) {
            if (includeFormation) formation += massFractions[k] * species_[k].formationEnthalpy;
            cpMix += massFractions[k] * species_[k].specificHeatCapacity;
        }
        if (!(cpMix > 0.0)) throw std::runtime_error("Non-positive mixture specific heat");
        return enthalpyReferenceTemperature_ + (enthalpy - formation) / cpMix;
    }
    double temperature = std::max(1.0, initialGuess);
    for (int iter = 0; iter < 30; ++iter) {
        const double currentEnthalpy = mixtureEnthalpy(temperature, massFractions, includeFormation);
        double cpMix = 0.0;
        for (std::size_t k = 0; k < species_.size(); ++k) {
            cpMix += massFractions[k] * speciesSpecificHeat(k, temperature);
        }
        if (!(cpMix > 0.0)) throw std::runtime_error("Non-positive mixture specific heat in Newton iteration");
        const double delta = (enthalpy - currentEnthalpy) / cpMix;
        temperature = std::max(1.0, temperature + delta);
        if (std::abs(delta) <= 1.0e-11 * std::max(1.0, temperature)) break;
    }
    return temperature;
}

MaterialProperties IdealGasMixture::properties(const MaterialState& state) const {
    if (!(state.temperature > 0.0) || !(state.pressure > 0.0)) {
        throw std::runtime_error("Ideal-gas temperature and thermodynamic pressure must be positive");
    }
    if (state.massFractions.size() != species_.size()) {
        throw std::runtime_error("Ideal-gas composition size does not match species count");
    }
    std::vector<double> massFractions(species_.size(), 0.0);
    double sum = 0.0;
    for (std::size_t k = 0; k < species_.size(); ++k) {
        const double y = state.massFractions[k];
        if (!std::isfinite(y) || y < -0.25 || y > 1.25) {
            throw std::runtime_error("Ideal-gas composition mass fraction is out of physical range");
        }
        massFractions[k] = std::clamp(y, 0.0, 1.0);
        sum += massFractions[k];
    }
    if (!(sum > 0.0) || !std::isfinite(sum)) {
        throw std::runtime_error("Ideal-gas composition has non-positive mass-fraction sum");
    }
    if (std::abs(sum - 1.0) > 1.0e-15) {
        for (double& y : massFractions) y /= sum;
    }
    const std::vector<double> moleFractions = massToMoleFractions(massFractions, species_);
    const std::size_t count = species_.size();
    MaterialProperties result;
    result.specificHeatCapacity = 0.0;
    for (std::size_t k = 0; k < count; ++k) {
        result.specificHeatCapacity += massFractions[k] * speciesSpecificHeat(k, state.temperature);
    }
    const double meanMolarMass = mixtureMolarMass(massFractions, species_);
    result.gasConstant = universalGasConstant / meanMolarMass;
    result.density = state.pressure / (result.gasConstant * state.temperature);

    bool allPositiveViscosity = true;
    bool allPositiveConductivity = true;
    for (std::size_t k = 0; k < count; ++k) {
        if (!(species_[k].viscosity > 0.0)) allPositiveViscosity = false;
        if (!(species_[k].thermalConductivity > 0.0)) allPositiveConductivity = false;
    }

    if (allPositiveViscosity) {
        for (std::size_t k = 0; k < count; ++k) {
            double denominator = 0.0;
            for (std::size_t l = 0; l < count; ++l) {
                const double viscosityRatio = species_[k].viscosity / species_[l].viscosity;
                const double molarRatio = species_[l].molarMass / species_[k].molarMass;
                const double numerator = 1.0 + std::sqrt(viscosityRatio) * std::pow(molarRatio, 0.25);
                const double phi = numerator * numerator /
                    std::sqrt(8.0 * (1.0 + species_[k].molarMass / species_[l].molarMass));
                denominator += moleFractions[l] * phi;
            }
            if (!(denominator > 0.0)) throw std::runtime_error("Invalid Wilke viscosity denominator");
            result.viscosity += moleFractions[k] * species_[k].viscosity / denominator;
        }
    } else {
        result.viscosity = 0.0;
        for (std::size_t k = 0; k < count; ++k) result.viscosity += moleFractions[k] * species_[k].viscosity;
    }

    if (allPositiveConductivity) {
        double arithmeticConductivity = 0.0;
        double harmonicConductivity = 0.0;
        for (std::size_t k = 0; k < count; ++k) {
            arithmeticConductivity += moleFractions[k] * species_[k].thermalConductivity;
            harmonicConductivity += moleFractions[k] / species_[k].thermalConductivity;
        }
        result.thermalConductivity = 0.5 * (arithmeticConductivity + 1.0 / harmonicConductivity);
    } else {
        result.thermalConductivity = 0.0;
        for (std::size_t k = 0; k < count; ++k) {
            result.thermalConductivity += moleFractions[k] * species_[k].thermalConductivity;
        }
    }

    result.speciesDiffusivities.assign(count, 0.0);
    for (std::size_t k = 0; k < count; ++k) {
        double denominator = 0.0;
        if (mixtureAveragedDiffusion_ && count > 1) {
            for (std::size_t l = 0; l < count; ++l) {
                if (l != k) denominator += moleFractions[l] / binaryDiffusivities_[k][l];
            }
        }
        const double numerator = 1.0 - moleFractions[k];
        if (mixtureAveragedDiffusion_ && denominator > 0.0 && numerator > 1.0e-14) {
            result.speciesDiffusivities[k] = numerator / denominator;
        } else if (species_[k].diffusivity > 0.0) {
            result.speciesDiffusivities[k] = species_[k].diffusivity;
        } else if (mixtureAveragedDiffusion_ && count > 1) {
            // Pure-species limit: use harmonic mean of binary diffusivities with other species
            double invSum = 0.0;
            int valid = 0;
            for (std::size_t l = 0; l < count; ++l) {
                if (l != k && binaryDiffusivities_[k][l] > 0.0) {
                    invSum += 1.0 / binaryDiffusivities_[k][l];
                    ++valid;
                }
            }
            result.speciesDiffusivities[k] = (valid > 0 && invSum > 0.0) ? static_cast<double>(valid) / invSum : 0.0;
        } else {
            result.speciesDiffusivities[k] = species_[k].diffusivity;
        }
        if (result.speciesDiffusivities[k] < 0.0 || !std::isfinite(result.speciesDiffusivities[k])) {
            throw std::runtime_error("Invalid effective diffusivity for species " + species_[k].name);
        }
    }
    return result;
}

} // namespace mp
