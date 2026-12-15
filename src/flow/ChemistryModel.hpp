#pragma once

#include "flow/TurbulenceModel.hpp"
#include "fvm/Config.hpp"
#include "fvm/Field.hpp"
#include "material/MaterialModel.hpp"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace mp {

enum class ChemistryModelKind { FiniteRate, EddyDissipation, FiniteRateEddyDissipation, EDC, PaSR };

struct ReactionTerm {
    std::size_t species = 0;
    double stoichiometry = 0.0;
    double order = 0.0;
};

struct ReactionDefinition {
    std::string name;
    std::vector<ReactionTerm> reactants;
    std::vector<ReactionTerm> products;
    bool reversible = false;
    double preExponential = 0.0;
    double temperatureExponent = 0.0;
    double activationEnergy = 0.0;
    double reversePreExponential = 0.0;
    double reverseTemperatureExponent = 0.0;
    double reverseActivationEnergy = 0.0;
    bool hasThirdBody = false;
    std::vector<double> thirdBodyEfficiencies;
    double edmA = 4.0;
    double edmB = 0.5;
};

class ChemistryModel final {
public:
    ChemistryModel(const Mesh& mesh, const Config& config, std::shared_ptr<MaterialModel> material,
                   ChemistryModelKind kind);

    std::string name() const;
    ChemistryModelKind kind() const { return kind_; }
    bool requiresTurbulence() const {
        return kind_ == ChemistryModelKind::EddyDissipation ||
               kind_ == ChemistryModelKind::FiniteRateEddyDissipation ||
               kind_ == ChemistryModelKind::EDC || kind_ == ChemistryModelKind::PaSR;
    }
    bool usesOdeSplitting() const { return useOdeSplitting_; }

    void evaluate(const std::vector<double>& density, const std::vector<double>& pressure,
                  const ScalarField& temperature, const std::vector<ScalarField>& massFractions,
                  const std::vector<double>& viscosity, const TurbulenceModel* turbulence);
    void evaluateOdeStep(double dt, const std::vector<double>& oldDensity, const ScalarField& oldPressure,
                         const ScalarField& oldTemperature, const std::vector<ScalarField>& oldMassFractions);

    const std::vector<double>& source(std::size_t species) const { return source_.at(species); }
    const std::vector<double>& destruction(std::size_t species) const { return destruction_.at(species); }
    const std::vector<double>& netRate(std::size_t species) const { return netRateFields_.at(species).values(); }
    const std::vector<double>& heatReleaseRate() const { return heatReleaseField_.values(); }
    double maxMassBalanceError() const { return maxMassBalanceError_; }
    double totalHeatRelease() const { return totalHeatRelease_; }

    void appendOutputFields(std::map<std::string, const ScalarField*>& scalars) const;

private:
    ReactionDefinition readReaction(const std::string& reactionName,
                                    const std::vector<SpeciesProperties>& species) const;
    void evaluateFiniteRateCell(const std::vector<double>& y, double rho, double temperature,
                                std::vector<double>& production, std::vector<double>& consumption,
                                std::vector<double>& diagonalSlope) const;
    void evaluateEdmCell(const std::vector<double>& y, double rho, double mixingRate,
                         std::vector<double>& production, std::vector<double>& consumption) const;
    void integrateFineStructure(const std::vector<double>& y0, double pressure, double temperature0,
                                double residenceTime, std::vector<double>& yStar,
                                bool constantVolume = false, double fixedDensity = 0.0) const;

    const Mesh& mesh_;
    const Config& config_;
    std::shared_ptr<MaterialModel> material_;
    ChemistryModelKind kind_;
    std::size_t speciesCount_ = 0;
    std::vector<SpeciesProperties> species_;
    std::vector<ReactionDefinition> reactions_;
    double minimumTemperature_ = 0.0;
    double edcCxi_ = 2.1377;
    double edcCtau_ = 0.4082;
    double pasrCmix_ = 1.0;
    double sourceRelaxation_ = 1.0;
    bool useOdeSplitting_ = false;
    bool odeConstantVolume_ = false;
    bool outputReactionRates_ = true;

    std::vector<std::vector<double>> source_;
    std::vector<std::vector<double>> destruction_;
    std::vector<ScalarField> netRateFields_;
    ScalarField heatReleaseField_;
    double maxMassBalanceError_ = 0.0;
    double totalHeatRelease_ = 0.0;
};

std::unique_ptr<ChemistryModel> makeChemistryModel(const Mesh& mesh, const Config& config,
                                                   std::shared_ptr<MaterialModel> material);

} // namespace mp
