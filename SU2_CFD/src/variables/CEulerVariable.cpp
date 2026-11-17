/*!
 * \file CEulerVariable.cpp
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

#include "../../include/variables/CEulerVariable.hpp"
#include "../../include/fluid/CFluidModel.hpp"

bool EulerUpwindImplemented(const CConfig* config) {
  const bool idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;
  if (!idealGas) {
    return config->GetKindUpwindFlow() == UPWIND::ROE || config->GetKindUpwindFlow() == UPWIND::HLLC;
  }
  switch (config->GetKindUpwindFlow()) {
    case UPWIND::ROE:
    case UPWIND::L2ROE:
    case UPWIND::LMROE:
    case UPWIND::HLLC:
    case UPWIND::MSW:
    case UPWIND::AUSM:
    case UPWIND::AUSMPLUSUP:
    case UPWIND::AUSMPLUSUP2:
    case UPWIND::SLAU:
    case UPWIND::SLAU2:
      return true;
    default:
      return false;
  }
}

unsigned long EulerNPrimVarGrad(const CConfig* config, unsigned long ndim) {
  if (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED) return ndim + 1;

  /*--- The ideal gas schemes reconstruct temperature, velocity and pressure (see CUpwindBase), the real gas ones
   * also density and enthalpy (see CRealGasUpwindBase). ---*/
  const bool idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;
  return idealGas ? ndim + 2 : ndim + 4;
}

unsigned long EulerNSecVar(const CConfig* config) {
  const bool idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;
  if (idealGas) return 0;
  return config->GetViscous() ? 8 : 2;
}

CEulerVariable::CEulerVariable(su2double density, const su2double* velocity, su2double energy, unsigned long npoint,
                               unsigned long ndim, unsigned long nvar, const CConfig* config)
    : CFlowVariable(npoint, ndim, nvar, ndim + 9, EulerNPrimVarGrad(config, ndim), config), indices(ndim, 0) {
  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool classicalRk4 = (config->GetKindTimeIntSchemeFlow() == CLASSICAL_RK4_EXPLICIT);

  nSecondaryVar = EulerNSecVar(config);

  /*--- Solution initialization ---*/

  su2double valSolution[5] = {su2double(1.0), velocity[0], velocity[1], energy, energy};
  if (nDim == 3) valSolution[3] = velocity[2];

  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint)
    for (unsigned long iVar = 0; iVar < nVar; ++iVar) solution(iPoint, iVar) = density * valSolution[iVar];

  solutionOld = solution;

  if (classicalRk4) solutionNew = solution;

  /*--- Allocate and initializate solution for dual time strategy ---*/

  if (dualTime) {
    solutionTimeN = solution;
    solutionTimeN1 = solution;
  }

  secondary.resize(nPoint, nSecondaryVar) = su2double(0.0);

  if (config->GetAxisymmetric()) {
    nAuxVar = 3;
    gradAuxVar.resize(nPoint, nAuxVar, nDim, 0.0);
    auxVar.resize(nPoint, nAuxVar) = su2double(0.0);
  }

  if (config->GetWindGust()) {
    windGust.resize(nPoint, nDim);
  }

  if (config->GetVorticityConfinement()) {
    nAuxVar = 1;
    gradAuxVar.resize(nPoint, nAuxVar, nDim, 0.0);
    auxVar.resize(nPoint, nAuxVar) = su2double(0.0);
  }

  if (config->GetKindFluidModel() == EnumFluidmodel::DATADRIVEN_FLUID) {
    dataDrivenFluid = true;
    datasetExtrapolation.resize(nPoint) = 0;
    nIterNewtonsolver.resize(nPoint) = 0;
    fluidEntropy.resize(nPoint) = su2double(0.0);
  }

  outlierMitigation.resize(nPoint) = 0;
}

bool CEulerVariable::SetPrimVar(unsigned long iPoint, CFluidModel* fluidModel) {
  bool rightVol = true;

  SetVelocity(iPoint);  // Computes velocity and velocity^2
  su2double density = GetDensity(iPoint);
  su2double staticEnergy = GetEnergy(iPoint) - 0.5 * velocity2(iPoint);

  /*--- Check will be moved inside fluid model plus error description strings ---*/

  fluidModel->SetTDStateRhoe(density, staticEnergy);

  bool checkDens = SetDensity(iPoint);
  bool checkPress = SetPressure(iPoint, fluidModel->GetPressure());
  bool checkSos = SetSoundSpeed(iPoint, fluidModel->GetSoundSpeed2());
  bool checkTemp = SetTemperature(iPoint, fluidModel->GetTemperature());

  /*--- Check that the solution has a physical meaning ---*/

  if (checkDens || checkPress || checkSos || checkTemp) {
    /*--- Copy the old solution ---*/

    for (unsigned long iVar = 0; iVar < nVar; iVar++) solution(iPoint, iVar) = solutionOld(iPoint, iVar);

    /*--- Recompute the primitive variables ---*/

    SetVelocity(iPoint);  // Computes velocity and velocity^2
    su2double density = GetDensity(iPoint);
    su2double staticEnergy = GetEnergy(iPoint) - 0.5 * velocity2(iPoint);
    /* check will be moved inside fluid model plus error description strings*/
    fluidModel->SetTDStateRhoe(density, staticEnergy);

    SetDensity(iPoint);
    SetPressure(iPoint, fluidModel->GetPressure());
    SetSoundSpeed(iPoint, fluidModel->GetSoundSpeed2());
    SetTemperature(iPoint, fluidModel->GetTemperature());

    rightVol = false;
  }

  SetEnthalpy(iPoint);  // Requires pressure computation.

  /*--- Set look-up variables in case of data-driven fluid model ---*/
  if (dataDrivenFluid) {
    SetDataExtrapolation(iPoint, fluidModel->GetExtrapolation());
    SetEntropy(iPoint, fluidModel->GetEntropy());
  }

  return rightVol;
}

void CEulerVariable::SetSecondaryVar(unsigned long iPoint, CFluidModel* fluidModel) {
  if (nSecondaryVar == 0) return;

  /*--- Compute secondary thermo-physical properties (partial derivatives...) ---*/

  SetdPdrhoE(iPoint, fluidModel->GetdPdrhoE());
  SetdPdeRho(iPoint, fluidModel->GetdPdeRho());
}
