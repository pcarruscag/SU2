/*!
 * \file CNEMONSVariable.cpp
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

#include "../../include/variables/CNEMONSVariable.hpp"
#include <cmath>

CNEMONSVariable::CNEMONSVariable(su2double valDensity,
                                 const su2double *massfrac,
                                 const su2double *valMach,
                                 su2double temperature,
                                 su2double temperatureVe,
                                 unsigned long npoint,
                                 unsigned long valNDim,
                                 unsigned long valNVar,
                                 unsigned long valNPrimVar,
                                 unsigned long valNPrimVarGrad,
                                 const CConfig *config,
                                 CNEMOGas *fluidmodel) : CNEMOEulerVariable(valDensity,
                                                                       massfrac,
                                                                       valMach,
                                                                       temperature,
                                                                       temperatureVe,
                                                                       npoint,
                                                                       valNDim,
                                                                       valNVar,
                                                                       valNPrimVar,
                                                                       valNPrimVarGrad,
                                                                       config,
                                                                       fluidmodel) {

  temperatureRef = config->GetTemperatureRef();
  viscosityRef   = config->GetViscosityRef();
  viscosityInf   = config->GetViscosityFreeStreamND();
  prandtlLam     = config->GetPrandtlLam();

  diffusionCoeff.resize(nPoint, nSpecies)  = su2double(0.0);
  laminarViscosity.resize(nPoint)          = su2double(0.0);
  thermalCond.resize(nPoint)               = su2double(0.0);
  thermalCondVe.resize(nPoint)            = su2double(0.0);
  enthalpys.resize(nPoint, nSpecies)       = su2double(0.0);

  maxLambdaVisc.resize(nPoint) = su2double(0.0);
  invTimeScale = config->GetModVelFreeStream() / config->GetRefLength();

  vorticity.resize(nPoint,3)     = su2double(0.0);
  strainMag.resize(nPoint)       = su2double(0.0);
  tauWall.resize(nPoint)        = su2double(-1.0);
  desLengthScale.resize(nPoint) = su2double(0.0);
  lesMode.resize(nPoint)        = su2double(0.0);
  roeDissipation.resize(nPoint) = su2double(0.0);
  vortexTilting.resize(nPoint)  = su2double(0.0);
  maxLambdaVisc.resize(nPoint) = su2double(0.0);

}

bool CNEMONSVariable::SetPrimVar(unsigned long iPoint, CFluidModel *fluidModel) {

  fluidmodel = static_cast<CNEMOGas*>(fluidModel);

  /*--- Convert conserved to primitive variables ---*/
  bool nonPhys = Cons2PrimVar(solution[iPoint], primitive[iPoint], dPdU[iPoint], dTdU[iPoint], dTvedU[iPoint], eves[iPoint], cvves[iPoint]);

  /*--- Reset solution to previous one, if nonphys ---*/
  if (nonPhys) {
    for (auto iVar = 0u; iVar < nVar; iVar++)
      solution(iPoint,iVar) = solutionOld(iPoint,iVar);

    /*--- Recompute Primitive from previous solution ---*/
    Cons2PrimVar(solution[iPoint], primitive[iPoint], dPdU[iPoint], dTdU[iPoint], dTvedU[iPoint], eves[iPoint], cvves[iPoint]);
  }

  /*--- Set additional point quantities ---*/
  gamma(iPoint) = fluidmodel->ComputeGamma();

  SetVelocity2(iPoint);

  const auto& ds = fluidmodel->GetDiffusionCoeff();
  for (auto iSpecies = 0u; iSpecies < nSpecies; iSpecies++)
    diffusionCoeff(iPoint, iSpecies) = ds[iSpecies];

  su2double t   =  primitive(iPoint,nSpecies);
  su2double tve =  primitive(iPoint,nSpecies+1);

  su2double* valEves = GetEve(iPoint);
  const auto& hs = fluidmodel->ComputeSpeciesEnthalpy(t, tve, valEves);
  for (auto iSpecies = 0u; iSpecies < nSpecies; iSpecies++)
    enthalpys(iPoint, iSpecies) = hs[iSpecies];

  laminarViscosity(iPoint) = fluidmodel->GetViscosity();

  const auto& thermalconductivities = fluidmodel->GetThermalConductivities();
  thermalCond(iPoint)      = thermalconductivities[0];
  thermalCondVe(iPoint)   = thermalconductivities[1];

  primitive(iPoint, lamViscIndex) = laminarViscosity(iPoint);

  return nonPhys;
}
