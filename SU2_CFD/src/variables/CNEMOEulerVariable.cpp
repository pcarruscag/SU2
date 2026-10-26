/*!
 * \file CNEMOEulerVariable.cpp
 * \brief Definition of the solution fields.
 * \author C. Garbacz, W. Maier, S.R. Copeland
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

#include "../../include/variables/CNEMOEulerVariable.hpp"
#include <cmath>

CNEMOEulerVariable::CNEMOEulerVariable(su2double pressure,
                                       const su2double *massfrac,
                                       const su2double *mach,
                                       su2double temperature,
                                       su2double temperatureVe,
                                       unsigned long npoint,
                                       unsigned long ndim,
                                       unsigned long nvar,
                                       unsigned long nvarprim,
                                       unsigned long nvarprimgrad,
                                       const CConfig *config,
                                       CNEMOGas *fluidmodel)
  : CFlowVariable(npoint, ndim, nvar, nvarprim, nvarprimgrad, config),
    indices(ndim, config->GetnSpecies()),
    implicit(config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT) {

  unsigned short iDim, iSpecies;

  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                         (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool classicalRk4 = (config->GetKindTimeIntSchemeFlow() == CLASSICAL_RK4_EXPLICIT);

  /*--- Setting variable amounts ---*/

  nSpecies        = config->GetnSpecies();
  rhosIndex      = 0;
  tIndex         = nSpecies;
  tveIndex       = nSpecies+1;
  velIndex       = nSpecies+2;
  pIndex         = nSpecies+nDim+2;
  rhoIndex       = nSpecies+nDim+3;
  hIndex         = nSpecies+nDim+4;
  aIndex         = nSpecies+nDim+5;
  rhocvtrIndex   = nSpecies+nDim+6;
  rhocvveIndex   = nSpecies+nDim+7;
  lamViscIndex  = nSpecies+nDim+8;
  eddyViscIndex = nSpecies+nDim+9;

  /*--- Set monoatomic flag ---*/
  if (config->GetMonoatomic()) {
    monoatomic = true;
    tveFreestream = config->GetTemperatureVeFreeStream();
  }

  /*--- Size Grad_AuxVar for axiysmmetric ---*/
  if (config->GetAxisymmetric()){
    nAuxVar = 3;
    gradAuxVar.resize(nPoint,nAuxVar,nDim,0.0);
    auxVar.resize(nPoint,nAuxVar) = su2double(0.0);
  }

  /*--- Primitive and secondary variables ---*/
  primitiveAux.resize(nPoint,nPrimVar) = su2double(0.0);
  secondary.resize(nPoint,nPrimVar) = su2double(0.0);

  dPdU.resize(nPoint, nVar)      = su2double(0.0);
  dTdU.resize(nPoint, nVar)      = su2double(0.0);
  dTvedU.resize(nPoint, nVar)    = su2double(0.0);
  cvves.resize(nPoint, nSpecies) = su2double(0.0);
  eves.resize(nPoint, nSpecies)  = su2double(0.0);
  gamma.resize(nPoint)           = su2double(0.0);

  /*--- Set mixture state ---*/
  fluidmodel->SetTDStatePTTv(pressure, massfrac, temperature, temperatureVe);

  /*--- Compute necessary quantities ---*/
  const su2double rho = fluidmodel->GetDensity();
  const su2double soundspeed = fluidmodel->ComputeSoundSpeed();
  const su2double sqvel = GeometryToolbox::SquaredNorm(nDim, mach) * pow(soundspeed,2);
  const auto& energies = fluidmodel->ComputeMixtureEnergies();

  /*--- Loop over all points --*/
  for(unsigned long iPoint = 0; iPoint < nPoint; ++iPoint){

    /*--- Initialize Solution & Solution_Old vectors ---*/
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
      solution(iPoint,iSpecies)     = rho*massfrac[iSpecies];
    for (iDim = 0; iDim < nDim; iDim++)
      solution(iPoint,nSpecies+iDim)     = rho*mach[iDim]*soundspeed;

    solution(iPoint,nSpecies+nDim)       = rho*(energies[0]+0.5*sqvel);
    solution(iPoint,nSpecies+nDim+1)     = rho*(energies[1]);
  }

  solutionOld = solution;

  if (classicalRk4) solutionNew = solution;

  /*--- Allocate and initializate solution for dual time strategy ---*/

  if (dualTime) {
    solutionTimeN = solution;
    solutionTimeN1 = solution;
  }

}

void CNEMOEulerVariable::SetVelocity2(unsigned long iPoint) {

  unsigned short iDim;

  velocity2(iPoint) = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    primitive(iPoint,velIndex+iDim) = solution(iPoint,nSpecies+iDim) / primitive(iPoint,rhoIndex);
    velocity2(iPoint) +=  solution(iPoint,nSpecies+iDim)*solution(iPoint,nSpecies+iDim)
        / (primitive(iPoint,rhoIndex)*primitive(iPoint,rhoIndex));
  }
}

bool CNEMOEulerVariable::SetPrimVar(unsigned long iPoint, CFluidModel *fluidModel) {

  unsigned short iVar;

  fluidmodel = static_cast<CNEMOGas*>(fluidModel);

  /*--- Convert conserved to primitive variables ---*/
  bool nonPhys = Cons2PrimVar(solution[iPoint], primitive[iPoint],
                              dPdU[iPoint], dTdU[iPoint], dTvedU[iPoint], eves[iPoint], cvves[iPoint]);

  /*--- Reset solution to previous one, if nonphys ---*/
  if (nonPhys) {
    for (iVar = 0; iVar < nVar; iVar++)
      solution(iPoint,iVar) = solutionOld(iPoint,iVar);

    /*--- Recompute Primitive from previous solution ---*/
    Cons2PrimVar(solution[iPoint], primitive[iPoint],
                   dPdU[iPoint], dTdU[iPoint], dTvedU[iPoint], eves[iPoint], cvves[iPoint]);
  }

  /*--- Set additional point quantities ---*/
  gamma(iPoint) = fluidmodel->ComputeGamma();

  SetVelocity2(iPoint);

  return nonPhys;
}

bool CNEMOEulerVariable::Cons2PrimVar(su2double *u, su2double *v,
                                      su2double *valDPdU, su2double *valDTdU,
                                      su2double *valDTvedU, su2double *valEves,
                                      su2double *valCvves) {

  unsigned short iDim, iSpecies;
  su2double tmin, tmax, tvemin, tvemax;
  vector<su2double> rhos;

  rhos.resize(nSpecies,0.0);

  /*--- Conserved & primitive vector layout ---*/
  // u:  [rho1, ..., rhoNs, rhou, rhov, rhow, rhoe, rhoeve]^t
  // v: [rho1, ..., rhoNs, t, Tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^t

  /*--- Set booleans ---*/
  bool nonPhys = false;

  /*--- Set temperature clipping values ---*/
  tmin   = 50.0; tmax   = 8E4;
  tvemin = 50.0; tvemax = 8E4;

  /*--- Rename variables for convenience ---*/
  su2double rhoE   = u[nSpecies+nDim];     // Density * energy [J/m3]
  su2double rhoEve = u[nSpecies+nDim+1];   // Density * energy_ve [J/m3]

  /*--- Assign species & mixture density ---*/
  // Note: if any species densities are < 0, these values are re-assigned
  //       in the primitive AND conserved vectors to ensure positive density
  v[rhoIndex] = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    if (u[iSpecies] < 0.0) {
      u[iSpecies]            = 1E-20;
      v[rhosIndex+iSpecies] = 1E-20;
      rhos[iSpecies]         = 1E-20;
    //nonPhys                = true;
    } else {
      v[rhosIndex+iSpecies] = u[iSpecies];
      rhos[iSpecies]         = u[iSpecies];
    }
    v[rhoIndex]            += u[iSpecies];
  }

  // Rename for convenience
  su2double rho = v[rhoIndex];

  /*--- Assign velocity^2 ---*/
  su2double sqvel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    v[velIndex+iDim] = u[nSpecies+iDim]/v[rhoIndex];
    sqvel            += v[velIndex+iDim]*v[velIndex+iDim];
  }

  /*--- Assign temperatures ---*/
  const su2double tveOld = v[tveIndex];
  const auto& t = fluidmodel->ComputeTemperatures(rhos, rhoE, rhoEve, 0.5*rho*sqvel, tveOld);

  /*--- Temperatures ---*/
  v[tIndex]   = t[0];
  v[tveIndex] = t[1];

  // Determine if the temperature lies within the acceptable range
  if (v[tIndex] <= tmin)      { nonPhys = true; return nonPhys;}
  if (v[tIndex] >= tmax) { nonPhys = true; return nonPhys;}
  else if (v[tIndex] != v[tIndex]){ nonPhys = true; return nonPhys;}

  if (!monoatomic){
    if (v[tveIndex] <= tvemin)      { nonPhys = true; return nonPhys;}
    if (v[tveIndex] >= tvemax) { nonPhys = true; return nonPhys;}
    else if (v[tveIndex] != v[tveIndex]){ nonPhys = true; return nonPhys;}
  }
  else {v[tveIndex] = tveFreestream;}

  // Determine other properties of the mixture at the current state
  fluidmodel->SetTDStateRhosTTv(rhos, v[tIndex], v[tveIndex]);

  const auto& valCvves2 = fluidmodel->ComputeSpeciesCvVibEle(v[tveIndex]);
  vector<su2double> eves  = fluidmodel->ComputeSpeciesEve(v[tveIndex]);

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    valEves[iSpecies]  = eves[iSpecies];
    valCvves[iSpecies] = valCvves2[iSpecies];
  }

  v[rhocvtrIndex] = fluidmodel->ComputerhoCvtr();
  v[rhocvveIndex] = fluidmodel->ComputerhoCvve();

  /*--- Pressure ---*/
  v[pIndex] = fluidmodel->ComputePressure();

  if (v[pIndex] < 0.0) {
    v[pIndex] = 1E-20;
    nonPhys = true;
  }

  /*--- Partial derivatives of pressure and temperature ---*/
  if(implicit){
    fluidmodel->ComputedPdU  (v, eves, valDPdU  );
    fluidmodel->ComputedTdU  (v, valDTdU );
    fluidmodel->ComputedTvedU(v, eves, valDTvedU);
  }

  /*--- Sound speed ---*/
  v[aIndex] = fluidmodel->ComputeSoundSpeed();

  /*--- Enthalpy ---*/
  v[hIndex] = (u[nSpecies+nDim] + v[pIndex])/v[rhoIndex];

  return nonPhys;
}
