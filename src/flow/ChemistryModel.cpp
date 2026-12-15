#include "flow/ChemistryModel.hpp"

#include "material/MaterialParsing.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace mp {
namespace {

std::vector<std::pair<std::string, double>> parseSpeciesPairs(const std::string& text, const std::string& context) {
    std::istringstream input(text);
    std::vector<std::pair<std::string, double>> pairs;
    std::string token;
    while (input >> token) {
        const std::size_t colon = token.find(':');
        if (colon == std::string::npos || colon == 0 || colon + 1 >= token.size()) {
            throw std::runtime_error("Expected species:value pair in " + context + ", got: " + token);
        }
        const std::string name = token.substr(0, colon);
        std::istringstream numberStream(token.substr(colon + 1));
        double value = 0.0;
        numberStream >> value;
        if (!numberStream || !numberStream.eof() || !std::isfinite(value)) {
            throw std::runtime_error("Invalid numeric value for " + name + " in " + context);
        }
        pairs.emplace_back(name, value);
    }
    return pairs;
}

std::size_t findSpecies(const std::vector<SpeciesProperties>& species, const std::string& name,
                        const std::string& context) {
    for (std::size_t k = 0; k < species.size(); ++k) {
        if (species[k].name == name) return k;
    }
    throw std::runtime_error("Unknown species '" + name + "' in " + context);
}

double arrheniusRate(double preExponential, double temperatureExponent, double activationEnergy, double temperature) {
    if (preExponential <= 0.0) return 0.0;
    const double t = std::max(temperature, 1.0);
    const double exponent = -activationEnergy / (universalGasConstant * t);
    if (exponent < -700.0) return 0.0;
    return preExponential * std::pow(t, temperatureExponent) * std::exp(std::min(exponent, 700.0));
}

} // namespace

ChemistryModel::ChemistryModel(const Mesh& mesh, const Config& config, std::shared_ptr<MaterialModel> material,
                               ChemistryModelKind kind)
    : mesh_(mesh), config_(config), material_(std::move(material)), kind_(kind),
      minimumTemperature_(config.number("minimum_reaction_temperature", 0.0)),
      edcCxi_(config.number("edc_c_xi", 2.1377)),
      edcCtau_(config.number("edc_c_tau", 0.4082)),
      pasrCmix_(config.number("pasr_c_mix", 1.0)),
      sourceRelaxation_(config.number("chemistry_relaxation", 1.0)),
      useOdeSplitting_(config.boolean("chemistry_ode", false)),
      odeConstantVolume_(lowercase(config.get("chemistry_ode_mode", "constant_pressure")) == "constant_volume"),
      outputReactionRates_(config.boolean("output_reaction_rates", true)),
      heatReleaseField_("heat_release_rate", mesh, 0.0) {
    const auto* definitions = material_->speciesDefinitions();
    if (!definitions || definitions->size() < 2) {
        throw std::runtime_error("Chemistry requires an ideal-gas mixture material with at least two species");
    }
    species_ = *definitions;
    speciesCount_ = species_.size();
    if (minimumTemperature_ < 0.0 || !std::isfinite(minimumTemperature_)) {
        throw std::runtime_error("minimum_reaction_temperature must be non-negative");
    }
    if (!(edcCxi_ > 0.0) || !(edcCtau_ > 0.0) || !(pasrCmix_ > 0.0)) {
        throw std::runtime_error("EDC/PaSR constants must be positive");
    }
    if (sourceRelaxation_ <= 0.0 || sourceRelaxation_ > 1.0) {
        throw std::runtime_error("chemistry_relaxation must be in (0, 1]");
    }

    const std::vector<std::string> reactionNames = material::names(config, "reactions");
    reactions_.reserve(reactionNames.size());
    for (const std::string& reactionName : reactionNames) {
        reactions_.push_back(readReaction(reactionName, species_));
    }

    source_.assign(speciesCount_, std::vector<double>(mesh.cells.size(), 0.0));
    destruction_.assign(speciesCount_, std::vector<double>(mesh.cells.size(), 0.0));
    netRateFields_.reserve(speciesCount_);
    for (std::size_t k = 0; k < speciesCount_; ++k) {
        netRateFields_.emplace_back("omega_" + species_[k].name, mesh, 0.0);
    }
}

std::string ChemistryModel::name() const {
    switch (kind_) {
    case ChemistryModelKind::FiniteRate: return "finite-rate-arrhenius";
    case ChemistryModelKind::EddyDissipation: return "eddy-dissipation-model";
    case ChemistryModelKind::FiniteRateEddyDissipation: return "finite-rate-eddy-dissipation";
    case ChemistryModelKind::EDC: return "eddy-dissipation-concept";
    case ChemistryModelKind::PaSR: return "partially-stirred-reactor";
    }
    return "chemistry";
}

ReactionDefinition ChemistryModel::readReaction(const std::string& reactionName,
                                                const std::vector<SpeciesProperties>& species) const {
    const std::string prefix = "reaction." + reactionName + ".";
    ReactionDefinition reaction;
    reaction.name = reactionName;

    const auto reactantPairs = parseSpeciesPairs(config_.require(prefix + "reactants"), prefix + "reactants");
    const auto productPairs = parseSpeciesPairs(config_.require(prefix + "products"), prefix + "products");
    if (reactantPairs.empty() || productPairs.empty()) {
        throw std::runtime_error("Reaction " + reactionName + " requires both reactants and products");
    }

    std::unordered_map<std::size_t, double> customOrders;
    if (config_.has(prefix + "orders")) {
        for (const auto& [spName, order] : parseSpeciesPairs(config_.require(prefix + "orders"), prefix + "orders")) {
            if (order < 0.0) throw std::runtime_error("Reaction order must be non-negative in " + reactionName);
            customOrders[findSpecies(species, spName, prefix + "orders")] = order;
        }
    }

    double reactantMass = 0.0;
    for (const auto& [spName, stoich] : reactantPairs) {
        if (!(stoich > 0.0)) throw std::runtime_error("Stoichiometric coefficient must be positive in " + reactionName);
        const std::size_t index = findSpecies(species, spName, prefix + "reactants");
        const auto orderIt = customOrders.find(index);
        const double order = orderIt != customOrders.end() ? orderIt->second : stoich;
        reaction.reactants.push_back(ReactionTerm{index, stoich, order});
        reactantMass += stoich * species[index].molarMass;
    }

    double productMass = 0.0;
    for (const auto& [spName, stoich] : productPairs) {
        if (!(stoich > 0.0)) throw std::runtime_error("Stoichiometric coefficient must be positive in " + reactionName);
        const std::size_t index = findSpecies(species, spName, prefix + "products");
        reaction.products.push_back(ReactionTerm{index, stoich, stoich});
        productMass += stoich * species[index].molarMass;
    }

    if (std::abs(productMass - reactantMass) > 1.0e-5 * std::max(reactantMass, productMass)) {
        throw std::runtime_error("Reaction " + reactionName + " violates stoichiometric mass conservation");
    }

    reaction.reversible = config_.boolean(prefix + "reversible", false);
    if (kind_ != ChemistryModelKind::EddyDissipation) {
        reaction.preExponential = config_.number(prefix + "A", -1.0);
        if (reaction.preExponential < 0.0) {
            throw std::runtime_error("Reaction " + reactionName + " requires non-negative Arrhenius A");
        }
        reaction.temperatureExponent = config_.number(prefix + "b", 0.0);
        reaction.activationEnergy = config_.number(prefix + "Ea", 0.0);
        if (reaction.reversible) {
            reaction.reversePreExponential = config_.number(prefix + "Ar", -1.0);
            if (reaction.reversePreExponential < 0.0) {
                throw std::runtime_error("Reversible reaction " + reactionName + " requires non-negative Ar");
            }
            reaction.reverseTemperatureExponent = config_.number(prefix + "br", 0.0);
            reaction.reverseActivationEnergy = config_.number(prefix + "Ear", 0.0);
        }
    }

    reaction.hasThirdBody = config_.boolean(prefix + "third_body", false);
    if (reaction.hasThirdBody) {
        reaction.thirdBodyEfficiencies.assign(species.size(), 1.0);
        if (config_.has(prefix + "efficiencies")) {
            for (const auto& [spName, eff] :
                 parseSpeciesPairs(config_.require(prefix + "efficiencies"), prefix + "efficiencies")) {
                if (eff < 0.0) throw std::runtime_error("Third-body efficiency must be non-negative in " + reactionName);
                reaction.thirdBodyEfficiencies[findSpecies(species, spName, prefix + "efficiencies")] = eff;
            }
        }
    }

    reaction.edmA = config_.number(prefix + "edm_A", config_.number("edm_A", 4.0));
    reaction.edmB = config_.number(prefix + "edm_B", config_.number("edm_B", 0.5));
    if (reaction.edmA < 0.0 || reaction.edmB < 0.0) {
        throw std::runtime_error("EDM constants edm_A and edm_B must be non-negative in " + reactionName);
    }
    return reaction;
}

void ChemistryModel::evaluateFiniteRateCell(const std::vector<double>& y, double rho, double temperature,
                                            std::vector<double>& production, std::vector<double>& consumption,
                                            std::vector<double>& diagonalSlope) const {
    std::fill(production.begin(), production.end(), 0.0);
    std::fill(consumption.begin(), consumption.end(), 0.0);
    std::fill(diagonalSlope.begin(), diagonalSlope.end(), 0.0);
    if (temperature < minimumTemperature_) return;

    std::vector<double> conc(speciesCount_, 0.0);
    for (std::size_t k = 0; k < speciesCount_; ++k) {
        conc[k] = std::max(0.0, rho * y[k] / species_[k].molarMass);
    }

    for (const ReactionDefinition& reaction : reactions_) {
        double thirdBody = 1.0;
        if (reaction.hasThirdBody) {
            thirdBody = 0.0;
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                thirdBody += reaction.thirdBodyEfficiencies[k] * conc[k];
            }
        }

        double kf = arrheniusRate(reaction.preExponential, reaction.temperatureExponent,
                                  reaction.activationEnergy, temperature);
        double qf = kf * thirdBody;
        for (const ReactionTerm& term : reaction.reactants) {
            if (term.order == 0.0) continue;
            if (conc[term.species] <= 0.0) {
                qf = 0.0;
                break;
            }
            qf *= std::pow(conc[term.species], term.order);
        }

        double qr = 0.0;
        if (reaction.reversible) {
            const double kr = arrheniusRate(reaction.reversePreExponential, reaction.reverseTemperatureExponent,
                                            reaction.reverseActivationEnergy, temperature);
            qr = kr * thirdBody;
            for (const ReactionTerm& term : reaction.products) {
                if (term.order == 0.0) continue;
                if (conc[term.species] <= 0.0) {
                    qr = 0.0;
                    break;
                }
                qr *= std::pow(conc[term.species], term.order);
            }
        }

        for (const ReactionTerm& term : reaction.reactants) {
            const double factor = species_[term.species].molarMass * term.stoichiometry;
            consumption[term.species] += factor * qf;
            production[term.species] += factor * qr;
            if (qf > 0.0 && y[term.species] > 1.0e-15) {
                diagonalSlope[term.species] += factor * qf * std::max(1.0, term.order) / y[term.species];
            }
        }
        for (const ReactionTerm& term : reaction.products) {
            const double factor = species_[term.species].molarMass * term.stoichiometry;
            production[term.species] += factor * qf;
            consumption[term.species] += factor * qr;
            if (qr > 0.0 && y[term.species] > 1.0e-15) {
                diagonalSlope[term.species] += factor * qr * std::max(1.0, term.order) / y[term.species];
            }
        }
    }
}

void ChemistryModel::evaluateEdmCell(const std::vector<double>& y, double rho, double mixingRate,
                                     std::vector<double>& production, std::vector<double>& consumption) const {
    std::fill(production.begin(), production.end(), 0.0);
    std::fill(consumption.begin(), consumption.end(), 0.0);
    if (!(mixingRate > 0.0)) return;

    for (const ReactionDefinition& reaction : reactions_) {
        double reactantLimit = 1.0e300;
        for (const ReactionTerm& term : reaction.reactants) {
            const double yClamped = std::max(0.0, y[term.species]);
            const double ratio = yClamped / (term.stoichiometry * species_[term.species].molarMass);
            reactantLimit = std::min(reactantLimit, ratio);
        }
        double limit = reactantLimit;
        if (reaction.edmB > 0.0) {
            double productMassFractionSum = 0.0;
            double productStoichMassSum = 0.0;
            for (const ReactionTerm& term : reaction.products) {
                productMassFractionSum += std::max(0.0, y[term.species]);
                productStoichMassSum += term.stoichiometry * species_[term.species].molarMass;
            }
            const double productLimit = reaction.edmB * productMassFractionSum / std::max(productStoichMassSum, 1.0e-30);
            limit = std::min(limit, productLimit);
        }
        const double rate = reaction.edmA * rho * mixingRate * std::max(0.0, limit);
        for (const ReactionTerm& term : reaction.reactants) {
            consumption[term.species] += species_[term.species].molarMass * term.stoichiometry * rate;
        }
        for (const ReactionTerm& term : reaction.products) {
            production[term.species] += species_[term.species].molarMass * term.stoichiometry * rate;
        }
    }
}

void ChemistryModel::integrateFineStructure(const std::vector<double>& y0, double pressure, double temperature0,
                                            double residenceTime, std::vector<double>& yStar,
                                            bool constantVolume, double fixedDensity) const {
    yStar = y0;
    if (!(residenceTime > 0.0)) return;
    const double h0 = material_->mixtureEnthalpy(temperature0, y0, true);
    const double rMix0 = universalGasConstant / mixtureMolarMass(y0, species_);
    const double e0 = h0 - rMix0 * temperature0;
    double temperature = temperature0;
    double elapsed = 0.0;
    std::vector<double> production(speciesCount_, 0.0);
    std::vector<double> consumption(speciesCount_, 0.0);
    std::vector<double> slope(speciesCount_, 0.0);
    MaterialState state;
    state.pressure = pressure;

    const auto computeTemperature = [&](const std::vector<double>& yComp, double tGuess) {
        if (constantVolume) {
            const double rMixNew = universalGasConstant / mixtureMolarMass(yComp, species_);
            double tCur = tGuess;
            for (int iter = 0; iter < 15; ++iter) {
                const double eCur = material_->mixtureEnthalpy(tCur, yComp, true) - rMixNew * tCur;
                double cpCur = 0.0;
                for (std::size_t k = 0; k < speciesCount_; ++k) {
                    cpCur += yComp[k] * material_->speciesSpecificHeat(k, tCur);
                }
                const double cvCur = std::max(1.0, cpCur - rMixNew);
                const double dT = (e0 - eCur) / cvCur;
                tCur = std::clamp(tCur + dT, 100.0, 6000.0);
                if (std::abs(dT) < 1.0e-10 * tCur) break;
            }
            return tCur;
        }
        return std::clamp(material_->temperatureFromEnthalpy(h0, yComp, tGuess, true), 100.0, 6000.0);
    };

    const auto normalizeY = [](std::vector<double>& yComp) {
        double sum = 0.0;
        for (double& val : yComp) {
            val = std::max(0.0, val);
            sum += val;
        }
        if (sum > 0.0 && std::abs(sum - 1.0) > 1.0e-14) {
            for (double& val : yComp) val /= sum;
        }
    };

    std::vector<double> yMid(speciesCount_, 0.0);
    std::vector<double> dy(speciesCount_, 0.0);
    const int maxSubsteps = constantVolume ? 20000 : 400;
    for (int step = 0; step < maxSubsteps && elapsed < residenceTime - 1.0e-15 * residenceTime; ++step) {
        state.temperature = temperature;
        state.massFractions = yStar;
        const double rho = constantVolume && fixedDensity > 0.0 ? fixedDensity : material_->properties(state).density;
        evaluateFiniteRateCell(yStar, rho, temperature, production, consumption, slope);

        double maxRate = 0.0;
        double heatRate = 0.0;
        double cpMix = 0.0;
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            const double net = (production[k] - consumption[k]) / rho;
            maxRate = std::max(maxRate, std::abs(net) / std::max(yStar[k], 1.0e-3));
            heatRate -= species_[k].formationEnthalpy * (production[k] - consumption[k]);
            cpMix += yStar[k] * material_->speciesSpecificHeat(k, temperature);
        }
        const double rMix = universalGasConstant / mixtureMolarMass(yStar, species_);
        const double cvOrCp = constantVolume ? std::max(1.0, cpMix - rMix) : std::max(1.0, cpMix);
        const double dTdt = std::abs(heatRate) / (rho * cvOrCp);

        double subDt = residenceTime - elapsed;
        if (maxRate > 0.0) subDt = std::min(subDt, (constantVolume ? 0.01 : 0.1) / maxRate);
        if (dTdt > 0.0) subDt = std::min(subDt, (constantVolume ? 1.0 : 20.0) / dTdt);
        if (constantVolume) {
            subDt = std::max(subDt, 1.0e-15 * residenceTime);
        } else {
            subDt = std::max(subDt, (residenceTime - elapsed) / static_cast<double>(maxSubsteps - step));
        }

        // Explicit RK2 midpoint step with stoichiometric positivity capping and consistent midpoint re-eval
        double scale = 1.0;
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            dy[k] = subDt * (production[k] - consumption[k]) / rho;
            if (yStar[k] > 1.0e-9 && dy[k] < 0.0 && yStar[k] + 0.5 * dy[k] < 0.0) {
                scale = std::min(scale, 0.5 * yStar[k] / (-0.5 * dy[k]));
            }
        }
        if (scale < 1.0) subDt *= std::max(scale, 1.0e-4);

        const std::vector<double> prodStart = production;
        const std::vector<double> consStart = consumption;
        double tMid = temperature;
        for (int attempt = 0; attempt < 6; ++attempt) {
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                yMid[k] = yStar[k] + 0.5 * subDt * (prodStart[k] - consStart[k]) / rho;
            }
            normalizeY(yMid);
            tMid = computeTemperature(yMid, temperature);
            state.temperature = tMid;
            state.massFractions = yMid;
            const double rhoMid = constantVolume && fixedDensity > 0.0 ? fixedDensity : material_->properties(state).density;
            evaluateFiniteRateCell(yMid, rhoMid, tMid, production, consumption, slope);

            double scale2 = 1.0;
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                dy[k] = subDt * (production[k] - consumption[k]) / rhoMid;
                if (yStar[k] > 1.0e-9 && dy[k] < 0.0 && yStar[k] + dy[k] < 0.0) {
                    scale2 = std::min(scale2, 0.5 * yStar[k] / (-dy[k]));
                }
            }
            if (scale2 < 1.0 && attempt < 5) {
                subDt *= std::max(scale2, 1.0e-4);
                continue;
            }
            if (scale2 < 1.0) {
                subDt *= std::max(scale2, 1.0e-4);
                for (std::size_t k = 0; k < speciesCount_; ++k) {
                    dy[k] = subDt * (production[k] - consumption[k]) / rhoMid;
                }
            }
            break;
        }
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            yStar[k] += dy[k];
        }
        normalizeY(yStar);
        temperature = computeTemperature(yStar, tMid);
        elapsed += subDt;
    }
}

void ChemistryModel::evaluateOdeStep(double dt, const std::vector<double>& oldDensity,
                                     const ScalarField& oldPressure, const ScalarField& oldTemperature,
                                     const std::vector<ScalarField>& oldMassFractions) {
    if (!(dt > 0.0)) return;
    const std::size_t cellCount = mesh_.cells.size();
    std::vector<double> y0(speciesCount_, 0.0), yStar(speciesCount_, 0.0);
    maxMassBalanceError_ = 0.0;
    totalHeatRelease_ = 0.0;
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        for (std::size_t k = 0; k < speciesCount_; ++k) y0[k] = std::clamp(oldMassFractions[k][cell], 0.0, 1.0);
        integrateFineStructure(y0, oldPressure[cell], oldTemperature[cell], dt, yStar,
                               odeConstantVolume_, oldDensity[cell]);
        double massBalance = 0.0;
        double heatRelease = 0.0;
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            const double rate = oldDensity[cell] * (yStar[k] - y0[k]) / dt;
            netRateFields_[k][cell] = rate;
            source_[k][cell] = rate;
            destruction_[k][cell] = 0.0;
            massBalance += rate;
            heatRelease -= species_[k].formationEnthalpy * rate;
        }
        heatReleaseField_[cell] = heatRelease;
        maxMassBalanceError_ = std::max(maxMassBalanceError_, std::abs(massBalance));
        totalHeatRelease_ += heatRelease * mesh_.cells[cell].volume;
    }
    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const int owner = mesh_.faces[face].owner;
        heatReleaseField_.boundary(face) = heatReleaseField_[owner];
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            netRateFields_[k].boundary(face) = netRateFields_[k][owner];
        }
    }
}

void ChemistryModel::evaluate(const std::vector<double>& density, const std::vector<double>& pressure,
                              const ScalarField& temperature, const std::vector<ScalarField>& massFractions,
                              const std::vector<double>& viscosity, const TurbulenceModel* turbulence) {
    if (requiresTurbulence() && !turbulence) {
        throw std::runtime_error("Chemistry model '" + name() + "' requires an active turbulence model");
    }
    const std::size_t cellCount = mesh_.cells.size();
    std::vector<double> y(speciesCount_, 0.0);
    std::vector<double> prodArr(speciesCount_, 0.0), consArr(speciesCount_, 0.0), slopeArr(speciesCount_, 0.0);
    std::vector<double> prodEdm(speciesCount_, 0.0), consEdm(speciesCount_, 0.0);
    std::vector<double> yStar(speciesCount_, 0.0);
    maxMassBalanceError_ = 0.0;
    totalHeatRelease_ = 0.0;

    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        for (std::size_t k = 0; k < speciesCount_; ++k) y[k] = std::clamp(massFractions[k][cell], 0.0, 1.0);
        const double rho = density[cell];
        const double T = temperature[cell];

        std::vector<double> cellSource(speciesCount_, 0.0);
        std::vector<double> cellDestruction(speciesCount_, 0.0);
        std::vector<double> cellNet(speciesCount_, 0.0);

        if (kind_ == ChemistryModelKind::FiniteRate) {
            evaluateFiniteRateCell(y, rho, T, prodArr, consArr, slopeArr);
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                cellNet[k] = prodArr[k] - consArr[k];
                const double baseDest = y[k] > 1.0e-15 ? consArr[k] / y[k] : 0.0;
                const double prodGuard = prodArr[k] / 0.1;
                cellDestruction[k] = std::max({baseDest, slopeArr[k], prodGuard});
                cellSource[k] = std::max(0.0, cellNet[k] + cellDestruction[k] * y[k]);
            }
        } else if (kind_ == ChemistryModelKind::EddyDissipation) {
            const double mixingRate = turbulence->mixingRate(cell);
            evaluateEdmCell(y, rho, mixingRate, prodEdm, consEdm);
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                cellNet[k] = prodEdm[k] - consEdm[k];
                const double baseDest = y[k] > 1.0e-15 ? consEdm[k] / y[k] : 0.0;
                const double prodGuard = prodEdm[k] / 0.1;
                cellDestruction[k] = std::max(baseDest, prodGuard);
                cellSource[k] = std::max(0.0, cellNet[k] + cellDestruction[k] * y[k]);
            }
        } else if (kind_ == ChemistryModelKind::FiniteRateEddyDissipation) {
            const double mixingRate = turbulence->mixingRate(cell);
            std::vector<double> conc(speciesCount_, 0.0);
            for (std::size_t k = 0; k < speciesCount_; ++k) conc[k] = std::max(0.0, rho * y[k] / species_[k].molarMass);
            std::fill(prodArr.begin(), prodArr.end(), 0.0);
            std::fill(consArr.begin(), consArr.end(), 0.0);
            for (const ReactionDefinition& reaction : reactions_) {
                double qf = 0.0;
                double qr = 0.0;
                if (T >= minimumTemperature_) {
                    double thirdBody = 1.0;
                    if (reaction.hasThirdBody) {
                        thirdBody = 0.0;
                        for (std::size_t k = 0; k < speciesCount_; ++k) {
                            thirdBody += reaction.thirdBodyEfficiencies[k] * conc[k];
                        }
                    }
                    qf = arrheniusRate(reaction.preExponential, reaction.temperatureExponent,
                                       reaction.activationEnergy, T) * thirdBody;
                    for (const ReactionTerm& term : reaction.reactants) {
                        if (term.order == 0.0) continue;
                        if (conc[term.species] <= 0.0) {
                            qf = 0.0;
                            break;
                        }
                        qf *= std::pow(conc[term.species], term.order);
                    }
                    if (reaction.reversible) {
                        qr = arrheniusRate(reaction.reversePreExponential, reaction.reverseTemperatureExponent,
                                           reaction.reverseActivationEnergy, T) * thirdBody;
                        for (const ReactionTerm& term : reaction.products) {
                            if (term.order == 0.0) continue;
                            if (conc[term.species] <= 0.0) {
                                qr = 0.0;
                                break;
                            }
                            qr *= std::pow(conc[term.species], term.order);
                        }
                    }
                }
                double reactantLimit = 1.0e300;
                for (const ReactionTerm& term : reaction.reactants) {
                    reactantLimit = std::min(reactantLimit, y[term.species] / (term.stoichiometry * species_[term.species].molarMass));
                }
                double limit = reactantLimit;
                if (reaction.edmB > 0.0) {
                    double pSum = 0.0, pStoich = 0.0;
                    for (const ReactionTerm& term : reaction.products) {
                        pSum += y[term.species];
                        pStoich += term.stoichiometry * species_[term.species].molarMass;
                    }
                    limit = std::min(limit, reaction.edmB * pSum / std::max(pStoich, 1.0e-30));
                }
                const double qEdmFwd = reaction.edmA * rho * mixingRate * std::max(0.0, limit);
                double qEff = 0.0;
                if (qf >= qr) {
                    qEff = std::min(qf - qr, qEdmFwd);
                } else {
                    double productLimit = 1.0e300;
                    for (const ReactionTerm& term : reaction.products) {
                        productLimit = std::min(productLimit, y[term.species] / (term.stoichiometry * species_[term.species].molarMass));
                    }
                    const double qEdmRev = reaction.edmA * rho * mixingRate * std::max(0.0, productLimit);
                    qEff = -std::min(qr - qf, qEdmRev);
                }
                if (qEff >= 0.0) {
                    for (const ReactionTerm& term : reaction.reactants) {
                        consArr[term.species] += species_[term.species].molarMass * term.stoichiometry * qEff;
                    }
                    for (const ReactionTerm& term : reaction.products) {
                        prodArr[term.species] += species_[term.species].molarMass * term.stoichiometry * qEff;
                    }
                } else {
                    const double qRev = -qEff;
                    for (const ReactionTerm& term : reaction.reactants) {
                        prodArr[term.species] += species_[term.species].molarMass * term.stoichiometry * qRev;
                    }
                    for (const ReactionTerm& term : reaction.products) {
                        consArr[term.species] += species_[term.species].molarMass * term.stoichiometry * qRev;
                    }
                }
            }
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                cellNet[k] = prodArr[k] - consArr[k];
                const double baseDest = y[k] > 1.0e-15 ? consArr[k] / y[k] : 0.0;
                const double prodGuard = prodArr[k] / 0.1;
                cellDestruction[k] = std::max(baseDest, prodGuard);
                cellSource[k] = std::max(0.0, cellNet[k] + cellDestruction[k] * y[k]);
            }
        } else {
            const double kTurb = std::max(turbulence->kineticEnergy(cell), 1.0e-12);
            const double epsTurb = std::max(turbulence->dissipationRate(cell), 1.0e-12);
            const double nu = std::max(viscosity[cell] / rho, 1.0e-12);
            double kappa = 0.0;
            double tauStar = 0.0;
            if (kind_ == ChemistryModelKind::EDC) {
                const double xiStar = std::min(edcCxi_ * std::pow(nu * epsTurb / (kTurb * kTurb), 0.25), 0.99);
                const double xiSq = xiStar * xiStar;
                kappa = std::min(xiSq / std::max(1.0 - xiSq, 1.0e-6), 1.0);
                tauStar = edcCtau_ * std::sqrt(nu / epsTurb);
            } else {
                const double tMix = pasrCmix_ * kTurb / epsTurb;
                evaluateFiniteRateCell(y, rho, T, prodArr, consArr, slopeArr);
                double maxInvTc = 0.0;
                for (std::size_t k = 0; k < speciesCount_; ++k) {
                    if (y[k] > 1.0e-12) maxInvTc = std::max(maxInvTc, consArr[k] / (rho * y[k]));
                }
                const double tChem = maxInvTc > 1.0e-12 ? 1.0 / maxInvTc : 1.0e12;
                kappa = tChem / (tChem + tMix);
                tauStar = std::min(tChem, tMix);
            }
            integrateFineStructure(y, pressure[cell], T, tauStar, yStar);
            const double factor = tauStar > 1.0e-15 ? rho * kappa / tauStar : 0.0;
            for (std::size_t k = 0; k < speciesCount_; ++k) {
                cellNet[k] = factor * (yStar[k] - y[k]);
                cellDestruction[k] = factor;
                cellSource[k] = factor * yStar[k];
            }
        }

        double massBalance = 0.0;
        double heatRelease = 0.0;
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            source_[k][cell] = (1.0 - sourceRelaxation_) * source_[k][cell] + sourceRelaxation_ * cellSource[k];
            destruction_[k][cell] = (1.0 - sourceRelaxation_) * destruction_[k][cell] + sourceRelaxation_ * cellDestruction[k];
            const double relaxedNet = (1.0 - sourceRelaxation_) * netRateFields_[k][cell] + sourceRelaxation_ * cellNet[k];
            netRateFields_[k][cell] = relaxedNet;
            massBalance += relaxedNet;
            heatRelease -= species_[k].formationEnthalpy * relaxedNet;
        }
        heatReleaseField_[cell] = heatRelease;
        maxMassBalanceError_ = std::max(maxMassBalanceError_, std::abs(massBalance));
        totalHeatRelease_ += heatRelease * mesh_.cells[cell].volume;
    }

    for (std::size_t face = mesh_.internalFaceCount(); face < mesh_.faces.size(); ++face) {
        const int owner = mesh_.faces[face].owner;
        heatReleaseField_.boundary(face) = heatReleaseField_[owner];
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            netRateFields_[k].boundary(face) = netRateFields_[k][owner];
        }
    }
}

void ChemistryModel::appendOutputFields(std::map<std::string, const ScalarField*>& scalars) const {
    scalars["heat_release_rate"] = &heatReleaseField_;
    if (outputReactionRates_) {
        for (std::size_t k = 0; k < speciesCount_; ++k) {
            scalars[netRateFields_[k].name()] = &netRateFields_[k];
        }
    }
}

std::unique_ptr<ChemistryModel> makeChemistryModel(const Mesh& mesh, const Config& config,
                                                   std::shared_ptr<MaterialModel> material) {
    const std::string model = lowercase(config.get("chemistry_model", "none"));
    if (model == "none" || model == "off" || model == "inert") return nullptr;
    if (model == "finite_rate" || model == "arrhenius" || model == "laminar" || model == "elementary") {
        return std::make_unique<ChemistryModel>(mesh, config, std::move(material), ChemistryModelKind::FiniteRate);
    }
    if (model == "edm" || model == "eddy_dissipation" || model == "magnussen") {
        return std::make_unique<ChemistryModel>(mesh, config, std::move(material), ChemistryModelKind::EddyDissipation);
    }
    if (model == "finite_rate_edm" || model == "fr_ed" || model == "combined" || model == "arrhenius_edm") {
        return std::make_unique<ChemistryModel>(mesh, config, std::move(material),
                                                ChemistryModelKind::FiniteRateEddyDissipation);
    }
    if (model == "edc" || model == "eddy_dissipation_concept") {
        return std::make_unique<ChemistryModel>(mesh, config, std::move(material), ChemistryModelKind::EDC);
    }
    if (model == "pasr" || model == "partially_stirred_reactor") {
        return std::make_unique<ChemistryModel>(mesh, config, std::move(material), ChemistryModelKind::PaSR);
    }
    throw std::runtime_error("Unknown chemistry_model: " + model);
}

} // namespace mp
