/*!
 * \file CFluidCantera.cpp
 * \brief Defines the multicomponent incompressible Ideal Gas model for reacting flows.
 * \author T. Economon, Cristopher Morales Ubal
 * \version 8.5.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */

#include "../../include/fluid/CFluidCantera.hpp"

#include <algorithm>
#include <numeric>
#include <cmath>

#ifdef HAVE_CANTERA
#include <cantera/core.h>
#include <cantera/kinetics/Reaction.h>

using namespace Cantera;

namespace {
std::shared_ptr<Solution> LoadSolution(const CConfig* config) {
  try {
    return newSolution(config->GetChemicalMechanismFile(), config->GetPhaseName(), config->GetTransportModel());
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error during initialization: ") + error.what(), CURRENT_FUNCTION);
    return nullptr;
  }
}

std::vector<double> GetMolarMasses(Solution& solution) {
  std::vector<double> molarMasses(solution.thermo()->nSpecies());
  solution.thermo()->getMolecularWeights(molarMasses.data());
  return molarMasses;
}
}  // namespace

CFluidCantera::CFluidCantera(su2double valOperatingPressure, const CConfig* config)
    : CFluidModel(),
      nSpeciesMixture(config->GetnSpecies() + 1),
      pressureThermodynamic(valOperatingPressure),
      prandtlTurbNumber(config->GetPrandtlTurb()),
      schmidtTurbNumber(config->GetSchmidtNumberTurbulent()),
      transportModel(config->GetTransportModel()),
      chemicalMechanismFile(config->GetChemicalMechanismFile()),
      phaseName(config->GetPhaseName()),
      combustion(config->GetCanteraCombustion()),
      chemistryMinTemperature(config->GetCanteraDCMinTemp()),
      correctionVelocity(config->GetCanteraCorrectionVelocity()),
      sol(LoadSolution(config)),
      molarMasses(GetMolarMasses(*sol)) {
  try {
    const auto& thermo = *sol->thermo();
    const size_t nSpeciesMechanism = thermo.nSpecies();

    massFractions.assign(nSpeciesMechanism, 0.0);
    massDiffusivity.assign(nSpeciesMechanism, 0.0);
    netProductionRates.assign(nSpeciesMechanism, 0.0);
    destructionRates.assign(nSpeciesMechanism, 0.0);
    enthalpiesSpecies.assign(nSpeciesMechanism, 0.0);
    specificHeatSpecies.assign(nSpeciesMechanism, 0.0);
    /*--- Moderate extrapolation of the thermodynamic polynomials is allowed beyond the range of the data. ---*/
    minTemperature = 0.5 * thermo.minTemp();
    maxTemperature = 2.0 * thermo.maxTemp();

    speciesIndices.resize(nSpeciesMixture);
    if (config->GetnCanteraSpeciesNames() == 0) {
      if (nSpeciesMixture != nSpeciesMechanism) {
        SU2_MPI::Error("Without CANTERA_SPECIES_NAMES all " + to_string(nSpeciesMechanism) + " species of phase '" +
                           phaseName + "' in " + chemicalMechanismFile + " are transported, which requires " +
                           to_string(nSpeciesMechanism - 1) + " entries in SPECIES_INIT.",
                       CURRENT_FUNCTION);
      }
      std::iota(speciesIndices.begin(), speciesIndices.end(), size_t(0));
    }
    for (size_t iVar = 0; iVar < config->GetnCanteraSpeciesNames(); iVar++) {
      const string name = config->GetChemicalGasComposition(iVar);
      const size_t index = thermo.speciesIndex(name);
      if (index == npos) {
        SU2_MPI::Error("Species '" + name + "' of CANTERA_SPECIES_NAMES is not part of phase '" + phaseName + "' in " +
                           chemicalMechanismFile + ".",
                       CURRENT_FUNCTION);
      }
      if (std::find(speciesIndices.begin(), speciesIndices.begin() + iVar, index) != speciesIndices.begin() + iVar) {
        SU2_MPI::Error("Species '" + name + "' appears more than once in CANTERA_SPECIES_NAMES.", CURRENT_FUNCTION);
      }
      speciesIndices[iVar] = index;
    }

    if (SU2_MPI::GetRank() == MASTER_NODE && nSpeciesMixture < nSpeciesMechanism) {
      std::vector<bool> transported(nSpeciesMechanism, false);
      for (const auto k : speciesIndices) transported[k] = true;
      string excluded;
      for (size_t k = 0; k < nSpeciesMechanism; k++) {
        if (!transported[k]) excluded += (excluded.empty() ? "" : ", ") + thermo.speciesName(k);
      }
      cout << "WARNING: " << nSpeciesMechanism - nSpeciesMixture << " species of phase '" << phaseName
           << "' are not in CANTERA_SPECIES_NAMES and are not transported (zero mass fraction, no source terms): "
           << excluded << "." << endl;
    }

    chemicalSourceTerm.assign(nSpeciesMixture, 0.0);
    chemicalSourceJacobian.assign(nSpeciesMixture, 0.0);
    enthalpyFormation.assign(nSpeciesMixture, 0.0);
    if (combustion) SetEnthalpyFormation();
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error during initialization: ") + error.what(), CURRENT_FUNCTION);
  }
}

void CFluidCantera::SetEnthalpyFormation() {
  sol->thermo()->setState_TP(STD_REF_TEMP, SU2_TYPE::GetValue(pressureThermodynamic));
  sol->thermo()->getEnthalpy_RT_ref(enthalpiesSpecies.data());
  for (size_t iVar = 0; iVar < nSpeciesMixture; iVar++) {
    const size_t k = speciesIndices[iVar];
    enthalpyFormation[iVar] = GasConstant * STD_REF_TEMP * enthalpiesSpecies[k] / molarMasses[k];
  }
}

void CFluidCantera::ComputeChemicalSourceTerm() {
  if (temperature < chemistryMinTemperature) {
    std::fill(chemicalSourceTerm.begin(), chemicalSourceTerm.end(), 0.0);
    std::fill(chemicalSourceJacobian.begin(), chemicalSourceJacobian.end(), 0.0);
    heatRelease = 0.0;
    return;
  }
  try {
    sol->kinetics()->getNetProductionRates(netProductionRates.data());
    sol->kinetics()->getDestructionRates(destructionRates.data());
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in the kinetics evaluation: ") + error.what(), CURRENT_FUNCTION);
  }
  heatRelease = 0.0;
  for (size_t iVar = 0; iVar < nSpeciesMixture; iVar++) {
    const size_t k = speciesIndices[iVar];
    chemicalSourceTerm[iVar] = molarMasses[k] * netProductionRates[k];
    /*--- The destruction rate is taken proportional to the mass fraction; the derivative is w.r.t. rho*Y. ---*/
    chemicalSourceJacobian[iVar] =
        -molarMasses[k] * destructionRates[k] / (density * std::max(massFractions[k], 1e-10));
    heatRelease -= enthalpyFormation[iVar] * chemicalSourceTerm[iVar];
  }
}

void CFluidCantera::GetEnthalpyDiffusivity(su2double* enthalpyDiffusions) const {
  UpdateDiffusivity();
  sol->thermo()->getEnthalpy_RT_ref(enthalpiesSpecies.data());
  const su2double rT = GasConstant * temperature;
  const size_t last = speciesIndices[nSpeciesMixture - 1];
  /*--- With the correction velocity every species enthalpy is taken relative to the mixture enthalpy. ---*/
  const su2double hRef = correctionVelocity ? enthalpy : su2double(0.0);
  const su2double hLast = rT * enthalpiesSpecies[last] / molarMasses[last] - hRef;
  for (size_t iVar = 0; iVar < nSpeciesMixture - 1; iVar++) {
    const size_t k = speciesIndices[iVar];
    const su2double hK = rT * enthalpiesSpecies[k] / molarMasses[k] - hRef;
    enthalpyDiffusions[iVar] =
        density * (hK * massDiffusivity[k] - hLast * massDiffusivity[last]) + muTurb * (hK - hLast) / schmidtTurbNumber;
  }
}

void CFluidCantera::GetGradEnthalpyDiffusivity(su2double* gradEnthalpyDiffusions) const {
  UpdateDiffusivity();
  sol->thermo()->getCp_R_ref(specificHeatSpecies.data());
  const size_t last = speciesIndices[nSpeciesMixture - 1];
  const su2double cpRef = correctionVelocity ? cp : su2double(0.0);
  const su2double cpLast = GasConstant * specificHeatSpecies[last] / molarMasses[last] - cpRef;
  for (size_t iVar = 0; iVar < nSpeciesMixture - 1; iVar++) {
    const size_t k = speciesIndices[iVar];
    const su2double cpK = GasConstant * specificHeatSpecies[k] / molarMasses[k] - cpRef;
    gradEnthalpyDiffusions[iVar] = density * (cpK * massDiffusivity[k] - cpLast * massDiffusivity[last]) +
                                   muTurb * (cpK - cpLast) / schmidtTurbNumber;
  }
}

void CFluidCantera::SetMassFractions(const su2double* scalars) {
  double scalarsSum = 0.0;
  std::fill(massFractions.begin(), massFractions.end(), 0.0);
  for (size_t iScalar = 0; iScalar < nSpeciesMixture - 1; iScalar++) {
    const double value = SU2_TYPE::GetValue(scalars[iScalar]);
    massFractions[speciesIndices[iScalar]] = value;
    scalarsSum += value;
  }
  massFractions[speciesIndices[nSpeciesMixture - 1]] = 1.0 - scalarsSum;
}

void CFluidCantera::SetThermoState(double valTemperature) {
  auto& thermo = *sol->thermo();
  thermo.setState_TP(valTemperature, SU2_TYPE::GetValue(pressureThermodynamic));
  temperature = valTemperature;
  density = thermo.density();
  enthalpy = thermo.enthalpy_mass();
  cp = thermo.cp_mass();
  cv = thermo.cv_mass();
  transportValid = false;
  diffusivityValid = false;
}

void CFluidCantera::UpdateTransport() const {
  if (transportValid) return;
  try {
    laminarViscosity = sol->transport()->viscosity();
    laminarConductivity = sol->transport()->thermalConductivity();
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in the transport evaluation: ") + error.what(), CURRENT_FUNCTION);
  }
  transportValid = true;
}

void CFluidCantera::UpdateDiffusivity() const {
  if (diffusivityValid) return;
  try {
    sol->transport()->getMixDiffCoeffsMass(massDiffusivity.data());
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in the diffusivity evaluation: ") + error.what(), CURRENT_FUNCTION);
  }
  diffusivityValid = true;
}

void CFluidCantera::SetTDStateT(const su2double valTemperature, const su2double* scalars) {
  SetMassFractions(scalars);
  try {
    sol->thermo()->setMassFractions(massFractions.data());
    SetThermoState(SU2_TYPE::GetValue(valTemperature));
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in SetTDStateT: ") + error.what(), CURRENT_FUNCTION);
  }
  temperatureIterationFailed = false;
}

void CFluidCantera::SetTDStateH(const su2double valEnthalpy, const su2double* scalars) {
  /*--- Temperature tolerance in [K], high accuracy needed for restarts. ---*/
  constexpr double tolerance = 1e-5;
  constexpr int maxIterations = 20;

  SetMassFractions(scalars);
  const double targetEnthalpy = SU2_TYPE::GetValue(valEnthalpy);
  double newTemperature = temperatureGuess;
  temperatureGuess = 0.0;
  bool converged = false;

  try {
    sol->thermo()->setMassFractions(massFractions.data());

    /*--- Without a guess, start from a single Newton step at the reference temperature. ---*/
    if (!(newTemperature > 0.0)) {
      sol->thermo()->setState_TP(STD_REF_TEMP, SU2_TYPE::GetValue(pressureThermodynamic));
      newTemperature = STD_REF_TEMP + (targetEnthalpy - sol->thermo()->enthalpy_mass()) / sol->thermo()->cp_mass();
    }
    newTemperature = std::clamp(newTemperature, minTemperature, maxTemperature);

    /*--- Newton-Raphson on temperature, kept inside the temperature bounds. ---*/
    for (int iter = 0; iter < maxIterations; iter++) {
      sol->thermo()->setState_TP(newTemperature, SU2_TYPE::GetValue(pressureThermodynamic));
      const double delta = (targetEnthalpy - sol->thermo()->enthalpy_mass()) / sol->thermo()->cp_mass();
      if (!std::isfinite(delta)) break;

      const double next = std::clamp(newTemperature + delta, minTemperature, maxTemperature);
      const bool inRange = (next == newTemperature + delta);
      newTemperature = next;
      if (!inRange) break;
      if (std::abs(delta) <= tolerance) {
        converged = true;
        break;
      }
    }
    SetThermoState(newTemperature);
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in SetTDStateH: ") + error.what(), CURRENT_FUNCTION);
  }
  temperatureIterationFailed = !converged;
}

#else
CFluidCantera::CFluidCantera(su2double valOperatingPressure, const CConfig* config) {
  SU2_MPI::Error(
      "FLUID_CANTERA requires SU2 to be compiled with Cantera (-Denable-cantera=true). "
      "Automatic differentiation builds do not support Cantera.",
      CURRENT_FUNCTION);
}
#endif
