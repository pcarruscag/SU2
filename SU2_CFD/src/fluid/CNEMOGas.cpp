/*!
 * \file CNEMOGas.cpp
 * \brief Source of the nonequilibrium gas model.
 * \author C. Garbacz, W. Maier, S. R. Copeland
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

#include "../../include/fluid/CNEMOGas.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

CNEMOGas::CNEMOGas(const CConfig* config, unsigned short valNDim): CFluidModel(){

  nSpecies = config->GetnSpecies();
  nDim     = valNDim;

  massFrac.resize(nSpecies,0.0);
  molarMass.resize(nSpecies,0.0);
  molarFractions.resize(nSpecies,0.0);
  rhos.resize(nSpecies,0.0);
  cvtrs.resize(nSpecies,0.0);
  cvves.resize(nSpecies,0.0);
  eves.resize(nSpecies,0.0);
  hs.resize(2*nSpecies,0.0);
  ws.resize(nSpecies,0.0);
  diffusionCoeff.resize(nSpecies,0.0);
  enthalpyFormation.resize(nSpecies,0.0);
  refTemperature.resize(nSpecies,0.0);
  temperatures.resize(nEnergyEq,0.0);
  energies.resize(nEnergyEq,0.0);
  thermalConductivities.resize(nEnergyEq,0.0);

  gasModel            = config->GetGasModel();
  kindTransCoeffModel = config->GetKindTransCoeffModel();

  frozen               = config->GetFrozen();
  ionization           = config->GetIonization();
}

void CNEMOGas::SetTDStatePTTv(su2double valPressure, const su2double *massfrac,
                              su2double valTemperature, su2double temperatureVe){

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    massFrac[iSpecies] = massfrac[iSpecies];
  pressure = valPressure;
  t        = valTemperature;
  tve      = temperatureVe;

  su2double denom = 0.0;

  /*--- Calculate mixture density from supplied primitive quantities ---*/
  for (iSpecies = 0; iSpecies < nEl; iSpecies++)
    denom += massFrac[iSpecies] * (ru/molarMass[iSpecies]) * tve;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++)
    denom += massFrac[iSpecies] * (ru/molarMass[iSpecies]) * t;
  density = pressure / denom;

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++){
    rhos[iSpecies]     = massFrac[iSpecies]*density;
    massFrac[iSpecies] = rhos[iSpecies]/density;
  }
}

su2double CNEMOGas::ComputeSoundSpeed(){

  su2double conc    = 0.0;
  su2double rhoCvtr = 0.0;
  density = 0.0;

  auto& valCvtrs = GetSpeciesCvTraRot();

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    density+=rhos[iSpecies];

  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++){
    conc += rhos[iSpecies]/molarMass[iSpecies];
    rhoCvtr += rhos[iSpecies] * valCvtrs[iSpecies];
  }
  soundSpeed2 = (1.0 + ru/rhoCvtr*conc) * pressure/density;

 return(sqrt(soundSpeed2));
}

su2double CNEMOGas::ComputePressure(){

  su2double p = 0.0;

  for (iSpecies = 0; iSpecies < nEl; iSpecies++)
    p += rhos[iSpecies] * ru/molarMass[iSpecies] * tve;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++)
    p += rhos[iSpecies] * ru/molarMass[iSpecies] * t;

  pressure = p;

  return p;

}

su2double CNEMOGas::ComputeGasConstant(){

  su2double mass = 0.0;

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    mass += massFrac[iSpecies] * molarMass[iSpecies];
  gasConstant = ru / mass;

  return gasConstant;
}

su2double CNEMOGas::ComputeGamma(){

  /*--- Extract Values ---*/
  rhoCvtr = ComputerhoCvtr();

  /*--- Gamma Computation ---*/
  su2double rhoR = 0.0;
  for(iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    rhoR += rhos[iSpecies]*ru/molarMass[iSpecies];

  gamma = rhoR/rhoCvtr+1;

  return gamma;

}

su2double CNEMOGas::ComputerhoCvve() {

    cvves = ComputeSpeciesCvVibEle(tve);

    rhoCvve = 0.0;
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
      rhoCvve += rhos[iSpecies]*cvves[iSpecies];

    return rhoCvve;
}

void CNEMOGas::ComputedPdU(const su2double *v, const vector<su2double>& valEves, su2double *dPdU){

  // Note: Electron energy not included properly.

  if (dPdU == nullptr) {
    SU2_MPI::Error("Array dPdU not allocated!", CURRENT_FUNCTION);
  }

  /*--- Determine the electron density (if ionized) ---*/
  su2double rhoEl = 0.0;
  if (ionization) { rhoEl = rhos[0]; }

  /*--- Necessary indexes to assess primitive variables ---*/
  unsigned long rhosIndex    = 0;
  unsigned long tIndex       = nSpecies;
  unsigned long velIndex     = nSpecies+2;
  unsigned long rhocvtrIndex = nSpecies+nDim+6;
  unsigned long rhocvveIndex = nSpecies+nDim+7;

  /*--- Extract variables ---*/
  for(iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    rhos[iSpecies] = v[rhosIndex+iSpecies];

  cvtrs              = GetSpeciesCvTraRot();
  enthalpyFormation = GetSpeciesFormationEnthalpy();
  refTemperature    = GetRefTemperature();

  /*--- Rename for convenience ---*/
  su2double rhoCvtr = v[rhocvtrIndex];
  su2double rhoCvve = v[rhocvveIndex];
  t = v[tIndex];

  /*--- Pre-compute useful quantities ---*/
  su2double cvtrBAR = 0.0;
  su2double sqvel   = 0.0;
  su2double conc    = 0.0;
  for (iDim = 0; iDim < nDim; iDim++)
    sqvel += v[velIndex+iDim] * v[velIndex+iDim];
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    cvtrBAR += rhos[iSpecies]*cvtrs[iSpecies];
    conc    += rhos[iSpecies]/molarMass[iSpecies];
  }

  /*--- Species density derivatives ---*/
  su2double ef = 0.0;
  for (iSpecies = nEl; iSpecies < nHeavy; iSpecies++) {
    ef = enthalpyFormation[iSpecies] - ru/molarMass[iSpecies]*refTemperature[iSpecies];
    dPdU[iSpecies] = t*ru/molarMass[iSpecies] + ru*conc/rhoCvtr *
                         (-cvtrs[iSpecies]*(t-refTemperature[iSpecies]) -
                         ef + 0.5*sqvel);
  }

  if (ionization) {
    for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
      //      evibs = Ru/MolarMass[iSpecies] * thetav[iSpecies]/(exp(thetav[iSpecies]/Tve)-1.0);
      //      num = 0.0;
      //      denom = g[iSpecies][0] * exp(-thetae[iSpecies][0]/Tve);
      //      for (iEl = 1; iEl < nElStates[iSpecies]; iEl++) {
      //        num   += g[iSpecies][iEl] * thetae[iSpecies][iEl] * exp(-thetae[iSpecies][iEl]/Tve);
      //        denom += g[iSpecies][iEl] * exp(-thetae[iSpecies][iEl]/Tve);
      //      }
      //      eels = Ru/MolarMass[iSpecies] * (num/denom);

      dPdU[iSpecies] -= rhoEl * ru/molarMass[0] * (valEves[iSpecies])/rhoCvve;
    }
    ef = enthalpyFormation[0] - ru/molarMass[0]*refTemperature[0];
    dPdU[0] = ru*conc/rhoCvtr * (-ef + 0.5*sqvel) + ru/molarMass[0]*tve
                - rhoEl*ru/molarMass[0] * (-3.0/2.0*ru/molarMass[0]*tve)/rhoCvve;
  }

  /*--- Momentum derivatives ---*/
  for (iDim = 0; iDim < nDim; iDim++)
    dPdU[nSpecies+iDim] = -conc*ru*v[velIndex+iDim]/rhoCvtr;

  /*--- Total energy derivative ---*/
  dPdU[nSpecies+nDim]   = conc*ru / rhoCvtr;

  /*--- Vib.-el energy derivative ---*/
  dPdU[nSpecies+nDim+1] = -dPdU[nSpecies+nDim] +
                               rhoEl*ru/molarMass[0]*1.0/rhoCvve;

}

void CNEMOGas::ComputedTdU(const su2double *v, su2double *dTdU){

  /*--- Necessary indexes to assess primitive variables ---*/
  const unsigned long tIndex       = nSpecies;
  const unsigned long velIndex     = nSpecies+2;
  const unsigned long rhocvtrIndex = nSpecies+nDim+6;

  /*--- Rename for convenience ---*/
  t                 = v[tIndex];
  su2double rhoCvtr = v[rhocvtrIndex];

  cvtrs              = GetSpeciesCvTraRot();
  enthalpyFormation = GetSpeciesFormationEnthalpy();
  refTemperature    = GetRefTemperature();

  /*--- Calculate supporting quantities ---*/
  const su2double v2 = GeometryToolbox::SquaredNorm(nDim, &v[velIndex]);

  /*--- Species density derivatives ---*/
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
    su2double ef    = enthalpyFormation[iSpecies] - ru/molarMass[iSpecies]*refTemperature[iSpecies];
    dTdU[iSpecies]   = (-ef + 0.5*v2 + cvtrs[iSpecies]*(refTemperature[iSpecies]-t)) / rhoCvtr;
  }

  /*--- Momentum derivatives ---*/
  for (iDim = 0; iDim < nDim; iDim++)
    dTdU[nSpecies+iDim] = -v[velIndex+iDim] / v[rhocvtrIndex];

  /*--- Energy derivatives ---*/
  dTdU[nSpecies+nDim]   =  1.0 / v[rhocvtrIndex];
  dTdU[nSpecies+nDim+1] = -1.0 / v[rhocvtrIndex];

}

void CNEMOGas::ComputedTvedU(const su2double *v, const vector<su2double>& valEves, su2double *dTvedU){

  /*--- Necessary indexes to assess primitive variables ---*/
  unsigned long rhocvveIndex = nSpecies+nDim+7;

  /*--- Rename for convenience ---*/
  su2double rhoCvve = v[rhocvveIndex];

  /*--- Species density derivatives ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    dTvedU[iSpecies] = -valEves[iSpecies]/rhoCvve;
  }
  /*--- Momentum derivatives ---*/
  for (iDim = 0; iDim < nDim; iDim++)
    dTvedU[nSpecies+iDim] = 0.0;

  /*--- Energy derivatives ---*/
  dTvedU[nSpecies+nDim]   = 0.0;
  dTvedU[nSpecies+nDim+1] = 1.0 / rhoCvve;

}
