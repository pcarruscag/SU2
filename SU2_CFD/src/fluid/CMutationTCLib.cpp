/*!
 * \file CMutationTCLib.cpp
 * \brief Source of the Mutation++ 2T nonequilibrium gas model.
 * \author C. Garbacz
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

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

#include "../../include/fluid/CMutationTCLib.hpp"

CMutationTCLib::CMutationTCLib(const CConfig* config, unsigned short valNDim) : CNEMOGas(config, valNDim) {
  Mutation::MixtureOptions opt(gasModel);
  string transportModel;

  /* Allocating memory*/
  cvKs.resize(nEnergyEq * nSpecies, 0.0);
  es.resize(nEnergyEq * nSpecies, 0.0);
  omegaVec.resize(1, 0.0);
  catRecombTable.resize(nSpecies, 2) = 0;

  /*--- Set up inputs to define type of mixture in the Mutation++ library ---*/

  /*--- Define transport model ---*/
  if (kindTransCoeffModel == TRANSCOEFFMODEL::WILKE)
    transportModel = "Wilke";
  else if (kindTransCoeffModel == TRANSCOEFFMODEL::GUPTAYOS)
    transportModel = "Gupta-Yos";
  else if (kindTransCoeffModel == TRANSCOEFFMODEL::CHAPMANN_ENSKOG)
    transportModel = "Chapmann-Enskog_LDLT";

  opt.setStateModel("ChemNonEqTTv");
  if (frozen) opt.setMechanism("none");
  opt.setViscosityAlgorithm(transportModel);
  opt.setThermalConductivityAlgorithm(transportModel);

  /* Initialize mixture object */
  mix.reset(new Mutation::Mixture(opt));

  // x1000 to have Molar Mass in kg/kmol
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) molarMass[iSpecies] = 1000 * mix->speciesMw(iSpecies);

  if (mix->hasElectrons()) {
    nHeavy = nSpecies - 1;
    nEl = 1;
  } else {
    nHeavy = nSpecies;
    nEl = 0;
  }

  /*--- Set up catalytic recombination table. ---*/
  // Creation/Destruction (+1/-1), Index of monoatomic reactants
  // Monoatomic species (N,O) recombine into diaatomic (N2, O2) species
  if (gasModel == "N2") {
    catRecombTable(0, 0) = 1;
    catRecombTable(0, 1) = 1;  // N2
    catRecombTable(1, 0) = -1;
    catRecombTable(1, 1) = 1;  // N

  } else if (gasModel == "air_5") {
    catRecombTable(0, 0) = -1;
    catRecombTable(0, 1) = 0;  // N
    catRecombTable(1, 0) = -1;
    catRecombTable(1, 1) = 1;  // O
    catRecombTable(2, 0) = 0;
    catRecombTable(2, 1) = 4;  // NO
    catRecombTable(3, 0) = 1;
    catRecombTable(3, 1) = 0;  // N2
    catRecombTable(4, 0) = 1;
    catRecombTable(4, 1) = 1;  // O2

  } else if (gasModel == "air_6") {
    catRecombTable(0, 0) = -1;
    catRecombTable(0, 1) = 0;  // N
    catRecombTable(1, 0) = -1;
    catRecombTable(1, 1) = 1;  // O
    catRecombTable(2, 0) = 0;
    catRecombTable(2, 1) = 4;  // NO
    catRecombTable(3, 0) = 1;
    catRecombTable(3, 1) = 0;  // N2
    catRecombTable(4, 0) = 1;
    catRecombTable(4, 1) = 1;  // O2
    catRecombTable(5, 0) = 0;
    catRecombTable(5, 1) = 4;  // Ar

  } else {
    if (config->GetCatalytic())
      SU2_MPI::Error("Catalytic wall recombination not implemented for specified Mutation gas model.",
                     CURRENT_FUNCTION);
  }
}

CMutationTCLib::~CMutationTCLib() {}

void CMutationTCLib::SetTDStateRhosTTv(vector<su2double>& valRhos, su2double valTemperature, su2double temperatureVe) {
  temperatures[0] = valTemperature;
  temperatures[1] = temperatureVe;

  t = temperatures[0];
  tve = temperatures[1];

  rhos = valRhos;

  density = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) density += rhos[iSpecies];

  pressure = ComputePressure();

  mix->setState(rhos.data(), temperatures.data(), 1);
}

vector<su2double>& CMutationTCLib::GetSpeciesMolarMass() {
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    molarMass[iSpecies] = 1000 * mix->speciesMw(iSpecies);  // x1000 to have Molar Mass in kg/kmol

  return molarMass;
}

vector<su2double>& CMutationTCLib::GetSpeciesCvTraRot() {
  mix->getCvsMass(cvKs.data());

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) cvtrs[iSpecies] = cvKs[iSpecies];

  return cvtrs;
}

vector<su2double>& CMutationTCLib::ComputeSpeciesCvVibEle(su2double valT) {
  mix->getCvsMass(cvKs.data());

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) cvves[iSpecies] = cvKs[nSpecies + iSpecies];

  return cvves;
}

vector<su2double>& CMutationTCLib::ComputeMixtureEnergies() {
  SetTDStateRhosTTv(rhos, t, tve);

  mix->mixtureEnergies(energies.data());

  return energies;
}

vector<su2double>& CMutationTCLib::ComputeSpeciesEve(su2double valT, bool vibeOnly) {
  SetTDStateRhosTTv(rhos, t, valT);

  mix->getEnergiesMass(es.data());

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) eves[iSpecies] = es[nSpecies + iSpecies];

  return eves;
}

vector<su2double>& CMutationTCLib::ComputeNetProductionRates(bool implicit, const su2double* v, const su2double* eve,
                                                             const su2double* cvve, const su2double* dTdU,
                                                             const su2double* dTvedU, su2double** jacobian) {
  mix->netProductionRates(ws.data());

  return ws;
}

su2double CMutationTCLib::ComputeEveSourceTerm() {
  mix->energyTransferSource(omegaVec.data());

  omega = omegaVec[0];

  return omega;
}

vector<su2double>& CMutationTCLib::ComputeSpeciesEnthalpy(su2double valT, su2double valTve, su2double* valEves) {
  mix->getEnthalpiesMass(hs.data());

  return hs;
}

vector<su2double>& CMutationTCLib::GetDiffusionCoeff() {
  mix->averageDiffusionCoeffs(diffusionCoeff.data());

  return diffusionCoeff;
}

su2double CMutationTCLib::GetViscosity() {
  mu = mix->viscosity();

  return mu;
}

vector<su2double>& CMutationTCLib::GetThermalConductivities() {
  mix->frozenThermalConductivityVector(thermalConductivities.data());

  return thermalConductivities;
}

vector<su2double>& CMutationTCLib::ComputeTemperatures(vector<su2double>& valRhos, su2double rhoE, su2double rhoEve,
                                                       su2double rhoEvel, su2double tveOld) {
  rhos = valRhos;

  energies[0] = rhoE - rhoEvel;
  energies[1] = rhoEve;

  mix->setState(rhos.data(), energies.data(), 0);

  mix->getTemperatures(temperatures.data());

  t = temperatures[0];
  tve = temperatures[1];

  return temperatures;
}

vector<su2double>& CMutationTCLib::GetRefTemperature() {
  tref = mix->standardStateT();

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) refTemperature[iSpecies] = tref;

  return refTemperature;
}

vector<su2double>& CMutationTCLib::GetSpeciesFormationEnthalpy() {
  vector<su2double> hfRT;
  hfRT.resize(nSpecies, 0.0);

  tref = mix->standardStateT();

  mix->speciesHOverRT(tref, tref, tref, tref, tref, NULL, NULL, NULL, NULL, NULL, hfRT.data());

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    enthalpyFormation[iSpecies] = hfRT[iSpecies] * (ruSI * tref * 1000.0) / molarMass[iSpecies];

  return enthalpyFormation;
}
#endif
