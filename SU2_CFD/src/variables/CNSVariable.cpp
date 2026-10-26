/*!
 * \file CNSVariable.cpp
 * \brief Definition of the solution fields.
 * \author F. Palacios, T. Economon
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

#include "../../include/variables/CNSVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../include/fluid/CFluidModel.hpp"

CNSVariable::CNSVariable(su2double density, const su2double *velocity, su2double energy,
                         unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig *config) :
                         CEulerVariable(density,velocity,energy,npoint,ndim,nvar,config) {

  invTimeScale = config->GetModVelFreeStream() / config->GetRefLength();

  vorticity.resize(nPoint,3) = su2double(0.0);
  strainMag.resize(nPoint) = su2double(0.0);
  tauWall.resize(nPoint) = su2double(-1.0);
  desLengthScale.resize(nPoint) = su2double(0.0);
  lesMode.resize(nPoint) = su2double(0.0);
  roeDissipation.resize(nPoint) = su2double(0.0);
  vortexTilting.resize(nPoint) = su2double(0.0);
  maxLambdaVisc.resize(nPoint) = su2double(0.0);

}

void CNSVariable::SetRoeDissipationNTS(unsigned long iPoint,
                                         su2double delta,
                                         su2double constDES){

  const su2double cnu = pow(0.09, 1.5),
                  ch1 = 3.0,
                  ch2 = 1.0,
                  ch3 = 2.0,
                  sigmaMax = 1.0;

  unsigned long iDim;
  su2double omega, omega2 = 0.0, baux, gaux, lturb, kaux, aaux;

  AD::StartPreacc();
  AD::SetPreaccIn(vorticity[iPoint], 3);
  AD::SetPreaccIn(strainMag(iPoint));
  AD::SetPreaccIn(delta);
  AD::SetPreaccIn(constDES);
  /*--- Density ---*/
  AD::SetPreaccIn(solution(iPoint,0));
  /*--- Laminar viscosity --- */
  AD::SetPreaccIn(primitive(iPoint, indices.LaminarViscosity()));
  /*--- Eddy viscosity ---*/
  AD::SetPreaccIn(primitive(iPoint, indices.EddyViscosity()));

  /*--- Central/upwind blending based on:
   * Zhixiang Xiao, Jian Liu, Jingbo Huang, and Song Fu.  "Numerical
   * Dissipation Effects on Massive Separation Around Tandem Cylinders",
   * AIAA Journal, Vol. 50, No. 5 (2012), pp. 1119-1136.
   * https://doi.org/10.2514/1.J051299
   * ---*/

  for (iDim = 0; iDim < 3; iDim++){
    omega2 += pow(vorticity(iPoint,iDim),2);
  }
  omega = sqrt(omega2);

  baux = (ch3 * omega * max(strainMag(iPoint), omega)) /
      max((pow(strainMag(iPoint),2)+omega2)*0.5, 1E-20);
  gaux = tanh(pow(baux,4.0));

  kaux = max(sqrt((omega2 + pow(strainMag(iPoint), 2))*0.5), 0.1 * invTimeScale);

  const su2double nu = GetLaminarViscosity(iPoint)/GetDensity(iPoint);
  const su2double nuT = GetEddyViscosity(iPoint)/GetDensity(iPoint);
  lturb = sqrt((nu + nuT)/(cnu*kaux));

  aaux = ch2*max((constDES*delta/lturb)/gaux -  0.5, 0.0);

  roeDissipation(iPoint) = sigmaMax * tanh(pow(aaux, ch1));

  AD::SetPreaccOut(roeDissipation(iPoint));
  AD::EndPreacc();

}

void CNSVariable::SetRoeDissipationFD(unsigned long iPoint, su2double valWallDist){

  /*--- Constants for Roe Dissipation ---*/

  const passivedouble k2 = pow(0.41,2.0);

  AD::StartPreacc();
  AD::SetPreaccIn(gradientPrimitive[iPoint], nVar, nDim);
  AD::SetPreaccIn(valWallDist);
  /*--- Eddy viscosity ---*/
  AD::SetPreaccIn(primitive(iPoint, indices.EddyViscosity()));
  /*--- Laminar viscosity --- */
  AD::SetPreaccIn(primitive(iPoint, indices.LaminarViscosity()));
  /*--- Density; GetDensity reads from Solution (not Primitive) at index 0 ---*/
  AD::SetPreaccIn(solution(iPoint, 0));

  su2double uijuij = 0.0;

  for(unsigned long iDim = 0; iDim < nDim; ++iDim)
    for(unsigned long jDim = 0; jDim < nDim; ++jDim)
      uijuij += pow(gradientPrimitive(iPoint, indices.Velocity()+iDim, jDim),2);

  uijuij = max(sqrt(uijuij),1e-10);

  const su2double nu = GetLaminarViscosity(iPoint)/GetDensity(iPoint);
  const su2double nuT = GetEddyViscosity(iPoint)/GetDensity(iPoint);
  const su2double rD = (nu + nuT)/(uijuij*k2*pow(valWallDist,2));

  roeDissipation(iPoint) = 1.0-tanh(pow(8.0*rD,3.0));

  AD::SetPreaccOut(roeDissipation(iPoint));
  AD::EndPreacc();
}

bool CNSVariable::SetPrimVar(unsigned long iPoint, su2double eddyVisc, su2double turbKe, CFluidModel *fluidModel) {

  bool rightVol = true;

  SetVelocity(iPoint); // Computes velocity and velocity^2
  su2double density      = GetDensity(iPoint);
  su2double staticEnergy = GetEnergy(iPoint)-0.5*velocity2(iPoint) - turbKe;

  /*--- Check will be moved inside fluid model plus error description strings ---*/

  fluidModel->SetTDStateRhoe(density, staticEnergy);

  bool checkDens  = SetDensity(iPoint);
  bool checkPress = SetPressure(iPoint, fluidModel->GetPressure());
  bool checkSos   = SetSoundSpeed(iPoint, fluidModel->GetSoundSpeed2());
  bool checkTemp  = SetTemperature(iPoint, fluidModel->GetTemperature());

  /*--- Check that the solution has a physical meaning ---*/

  if (checkDens || checkPress || checkSos  || checkTemp) {

    /*--- Copy the old solution ---*/

    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      solution(iPoint,iVar) = solutionOld(iPoint,iVar);

    /*--- Recompute the primitive variables ---*/

    SetVelocity(iPoint); // Computes velocity and velocity^2
    density      = GetDensity(iPoint);
    staticEnergy = GetEnergy(iPoint)-0.5*velocity2(iPoint) - turbKe;

    /*--- Check will be moved inside fluid model plus error description strings ---*/

    fluidModel->SetTDStateRhoe(density, staticEnergy);

    SetDensity(iPoint);
    SetPressure(iPoint, fluidModel->GetPressure());
    SetSoundSpeed(iPoint, fluidModel->GetSoundSpeed2());
    SetTemperature(iPoint, fluidModel->GetTemperature());

    rightVol = false;

  }

  /*--- Set enthalpy ---*/

  SetEnthalpy(iPoint); // Requires pressure computation.

  /*--- Set laminar viscosity ---*/

  SetLaminarViscosity(iPoint, fluidModel->GetLaminarViscosity());

  /*--- Set eddy viscosity ---*/

  SetEddyViscosity(iPoint, eddyVisc);

  /*--- Set thermal conductivity ---*/

  SetThermalConductivity(iPoint, fluidModel->GetThermalConductivity());

  /*--- Set specific heat ---*/

  SetSpecificHeatCp(iPoint, fluidModel->GetCp());

  /*--- Set look-up variables in case of data-driven fluid model ---*/
  if (dataDrivenFluid) {
    SetDataExtrapolation(iPoint, fluidModel->GetExtrapolation());
    SetEntropy(iPoint, fluidModel->GetEntropy());
  }

  return rightVol;
}

void CNSVariable::SetSecondaryVar(unsigned long iPoint, CFluidModel *fluidModel) {
  if (nSecondaryVar == 0) return;

  /*--- Compute secondary thermodynamic properties (partial derivatives...) ---*/

  SetdPdrhoE( iPoint, fluidModel->GetdPdrhoE() );
  SetdPdeRho( iPoint, fluidModel->GetdPdeRho() );

  SetdTdrhoE( iPoint, fluidModel->GetdTdrhoE() );
  SetdTdeRho( iPoint, fluidModel->GetdTdeRho() );

  /*--- Compute secondary thermo-physical properties (partial derivatives...) ---*/

  SetdmudrhoT( iPoint, fluidModel->GetdmudrhoT() );
  SetdmudTRho( iPoint, fluidModel->GetdmudTRho() );

  SetdktdrhoT( iPoint, fluidModel->GetdktdrhoT() );
  SetdktdTRho( iPoint, fluidModel->GetdktdTRho() );

}
