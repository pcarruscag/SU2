/*!
 * \file CFluidScalar.cpp
 * \brief Defines the multicomponent incompressible Ideal Gas model for mixtures.
 * \author T. Economon, Mark Heimgartner, Cristopher Morales Ubal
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

#include "../../include/fluid/CFluidScalar.hpp"

#include <cmath>

#include <numeric>

#include "../../include/fluid/CConstantConductivity.hpp"
#include "../../include/fluid/CConstantConductivityRANS.hpp"
#include "../../include/fluid/CConstantPrandtl.hpp"
#include "../../include/fluid/CConstantPrandtlRANS.hpp"
#include "../../include/fluid/CConstantViscosity.hpp"
#include "../../include/fluid/CPolynomialConductivity.hpp"
#include "../../include/fluid/CPolynomialConductivityRANS.hpp"
#include "../../include/fluid/CPolynomialViscosity.hpp"
#include "../../include/fluid/CSutherland.hpp"

CFluidScalar::CFluidScalar(su2double valuePressureOperating, const CConfig* config)
    : CFluidModel(),
      nSpeciesMixture(config->GetnSpecies() + 1),
      gasConstantRef(config->GetGasConstantRef()),
      stdRefTempND(STD_REF_TEMP / config->GetTemperatureRef()),
      prandtlTurbNumber(config->GetPrandtlTurb()),
      schmidtTurbNumber(config->GetSchmidtNumberTurbulent()),
      wilke(config->GetKindMixingViscosityModel() == MIXINGVISCOSITYMODEL::WILKE),
      davidson(config->GetKindMixingViscosityModel() == MIXINGVISCOSITYMODEL::DAVIDSON) {
  pressure = valuePressureOperating;

  if (nSpeciesMixture > ARRAYSIZE) {
    SU2_MPI::Error("Too many species, increase ARRAYSIZE", CURRENT_FUNCTION);
  }

  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    molarMasses[iVar] = config->GetMolecularWeight(iVar);
    specificHeat[iVar] = config->GetSpecificHeatCpND(iVar);
  }

  SetLaminarViscosityModel(config);
  SetThermalConductivityModel(config);
  SetMassDiffusivityModel(config);
}

void CFluidScalar::SetLaminarViscosityModel(const CConfig* config) {
  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    laminarViscosityPointers[iVar] = MakeLaminarViscosityModel(config, iVar);
  }
}

void CFluidScalar::SetThermalConductivityModel(const CConfig* config) {
  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    thermalConductivityPointers[iVar] = MakeThermalConductivityModel(config, iVar);
  }
}

void CFluidScalar::SetMassDiffusivityModel(const CConfig* config) {
  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    massDiffusivityPointers[iVar] = MakeMassDiffusivityModel(config, iVar);
  }
}

void CFluidScalar::ComputeMassDiffusivity() {
  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    massDiffusivityPointers[iVar]->SetDiffusivity(density, mu, cp, kt);
    massDiffusivity[iVar] = massDiffusivityPointers[iVar]->GetDiffusivity();
  }
}

void CFluidScalar::MassToMoleFractions(const su2double* scalars) {

  su2double valScalarsSum{0.0};
  for (int iScalar = 0; iScalar < nSpeciesMixture - 1; iScalar++) {
    massFractions[iScalar] = scalars[iScalar];
    valScalarsSum += scalars[iScalar];
  }
  massFractions[nSpeciesMixture - 1] = 1 - valScalarsSum;

  su2double mixtureMolarMass{0.0};
  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    mixtureMolarMass += massFractions[iVar] / molarMasses[iVar];
  }

  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    moleFractions[iVar] = (massFractions[iVar] / molarMasses[iVar]) / mixtureMolarMass;
  }
}

su2double CFluidScalar::WilkeViscosity(const su2double* scalars) {

  /* Fill laminarViscosity with n_species_mixture viscosity values. */
  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    laminarViscosityPointers[iVar]->SetViscosity(temperature, density);
    laminarViscosity[iVar] = laminarViscosityPointers[iVar]->GetViscosity();
  }

  su2double viscosityMixture = 0.0;

  for (int i = 0; i < nSpeciesMixture; i++) {
    su2double wilkeDenumerator = 0.0;
    for (int j = 0; j < nSpeciesMixture; j++) {
      if (j != i) {
        const su2double phi =
            pow(1 + sqrt(laminarViscosity[i] / laminarViscosity[j]) * pow(molarMasses[j] / molarMasses[i], 0.25), 2) /
            sqrt(8 * (1 + molarMasses[i] / molarMasses[j]));
        wilkeDenumerator += moleFractions[j] * phi;
      } else {
        wilkeDenumerator += moleFractions[j];
      }
    }
    const su2double wilkeNumerator = moleFractions[i] * laminarViscosity[i];
    viscosityMixture += wilkeNumerator / wilkeDenumerator;
  }
  return viscosityMixture;
}

su2double CFluidScalar::DavidsonViscosity(const su2double* scalars) {
  const su2double a = 0.375;

  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    laminarViscosityPointers[iVar]->SetViscosity(temperature, density);
    laminarViscosity[iVar] = laminarViscosityPointers[iVar]->GetViscosity();
  }

  su2double mixtureFractionDenumerator = 0.0;
  for (int i = 0; i < nSpeciesMixture; i++) {
    mixtureFractionDenumerator += moleFractions[i] * sqrt(molarMasses[i]);
  }

  std::array<su2double, ARRAYSIZE> mixtureFractions;
  for (int j = 0; j < nSpeciesMixture; j++) {
    mixtureFractions[j] = (moleFractions[j] * sqrt(molarMasses[j])) / mixtureFractionDenumerator;
  }

  su2double fluidity = 0.0;
  for (int i = 0; i < nSpeciesMixture; i++) {
    for (int j = 0; j < nSpeciesMixture; j++) {
      const su2double e = (2 * sqrt(molarMasses[i]) * sqrt(molarMasses[j])) / (molarMasses[i] + molarMasses[j]);
      fluidity +=
          ((mixtureFractions[i] * mixtureFractions[j]) / (sqrt(laminarViscosity[i]) * sqrt(laminarViscosity[j]))) *
          pow(e, a);
    }
  }
  return 1.0 / fluidity;
}

su2double CFluidScalar::WilkeConductivity(const su2double* scalars) {

  for (int iVar = 0; iVar < nSpeciesMixture; iVar++) {
    thermalConductivityPointers[iVar]->SetConductivity(temperature, density, mu, 0.0, cp, 0.0, 0.0);
    laminarThermalConductivity[iVar] = thermalConductivityPointers[iVar]->GetConductivity();
  }

  su2double conductivityMixture = 0.0;

  for (int i = 0; i < nSpeciesMixture; i++) {
    su2double wilkeDenumerator = 0.0;
    for (int j = 0; j < nSpeciesMixture; j++) {
      if (j != i) {
        const su2double phi =
            pow(1 + sqrt(laminarViscosity[i] / laminarViscosity[j]) * pow(molarMasses[j] / molarMasses[i], 0.25), 2) /
            sqrt(8 * (1 + molarMasses[i] / molarMasses[j]));
        wilkeDenumerator += moleFractions[j] * phi;
      } else {
        wilkeDenumerator += moleFractions[j];
      }
    }
    const su2double wilkeNumerator = moleFractions[i] * laminarThermalConductivity[i];
    conductivityMixture += wilkeNumerator / wilkeDenumerator;
  }
  return conductivityMixture;
}

su2double CFluidScalar::ComputeGasConstant() {
  su2double meanMolecularWeight = 0.0;

  for (int i = 0; i < nSpeciesMixture; i++) {
    meanMolecularWeight += moleFractions[i] * molarMasses[i] / 1000;
  }
  gasConstant = UNIVERSAL_GAS_CONSTANT / (gasConstantRef * meanMolecularWeight);

  return gasConstant;
}

su2double CFluidScalar::ComputeMeanSpecificHeatCp(const su2double* scalars) {
  su2double meanCp = 0.0;

  for (int iScalar = 0; iScalar < nSpeciesMixture; iScalar++) {
    meanCp += specificHeat[iScalar] * massFractions[iScalar];
  }
  return meanCp;
}

su2double CFluidScalar::ComputeEnthalpyFromT(const su2double valTemperature, const su2double* scalars){
  /* In future implementations, enthalpy should be computed using numerical integration. For now, as Cp does not
   * depend on temperature, but it does depend on mixture composition, enthalpy is directly computed from
   * the expression h_s = Cp(T - T_ref).
   */
  su2double valEnthalpy = cp * (valTemperature - stdRefTempND);
  return valEnthalpy;
}

void CFluidScalar::GetEnthalpyDiffusivity(su2double* enthalpyDiffusions) const {
  const su2double enthalpySpeciesN = specificHeat[nSpeciesMixture - 1] * (temperature - stdRefTempND);
  for (int iVar = 0; iVar < nSpeciesMixture - 1; iVar++) {
    const su2double enthalpySpeciesI = specificHeat[iVar] * (temperature - stdRefTempND);
    enthalpyDiffusions[iVar] = density * (enthalpySpeciesI * massDiffusivity[iVar] -
                                           enthalpySpeciesN * massDiffusivity[nSpeciesMixture - 1]);
    enthalpyDiffusions[iVar] += muTurb * (enthalpySpeciesI - enthalpySpeciesN) / schmidtTurbNumber;
  }
}

void CFluidScalar::GetGradEnthalpyDiffusivity(su2double* gradEnthalpyDiffusions) const {
  for (int iVar = 0; iVar < nSpeciesMixture - 1; iVar++) {
    gradEnthalpyDiffusions[iVar] = density *
                               (specificHeat[iVar] * massDiffusivity[iVar] -
                                specificHeat[nSpeciesMixture - 1] * massDiffusivity[nSpeciesMixture - 1]);
    gradEnthalpyDiffusions[iVar] +=
        muTurb * (specificHeat[iVar] - specificHeat[nSpeciesMixture - 1]) / schmidtTurbNumber;
  }
}

void CFluidScalar::SetTDStateT(const su2double valTemperature, const su2double* scalars) {
  MassToMoleFractions(scalars);
  ComputeGasConstant();
  temperature = valTemperature;
  density = pressure / (temperature * gasConstant);
  cp = ComputeMeanSpecificHeatCp(scalars);
  cv = cp - gasConstant;
  enthalpy = ComputeEnthalpyFromT(temperature, scalars);

  if (wilke) {
    mu = WilkeViscosity(scalars);
  } else if (davidson) {
    mu = DavidsonViscosity(scalars);
  }

  kt = WilkeConductivity(scalars);
  ComputeMassDiffusivity();
}

void CFluidScalar::SetTDStateH(const su2double valEnthalpy, const su2double* scalars) {
  MassToMoleFractions(scalars);
  ComputeGasConstant();
  enthalpy = valEnthalpy;
  cp = ComputeMeanSpecificHeatCp(scalars);
  /* In future implementations, temperature should be computed using Newton-Raphson. For now, as Cp does not
   * depend on temperature, but it does depend on mixture composition, temperature is directly solved from the
   * expression h_s = Cp(T - T_ref).
   */
  temperature = valEnthalpy / cp + stdRefTempND;
  density = pressure / (temperature * gasConstant);
  cv = cp - gasConstant;

  if (wilke) {
    mu = WilkeViscosity(scalars);
  } else if (davidson) {
    mu = DavidsonViscosity(scalars);
  }

  kt = WilkeConductivity(scalars);
  ComputeMassDiffusivity();
}
