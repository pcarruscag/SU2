/*!
 * \file CIncNSVariable.cpp
 * \brief Definition of the variable classes for incompressible flow.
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

#include "../../include/variables/CIncNSVariable.hpp"
#include "../../include/fluid/CFluidModel.hpp"

CIncNSVariable::CIncNSVariable(su2double pressure, const su2double *velocity, su2double enthalpy,
                               unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig *config) :
                               CIncEulerVariable(pressure, velocity, enthalpy, npoint, ndim, nvar, config),
                               energy(config->GetEnergyEquation()) {

  vorticity.resize(nPoint,3);
  strainMag.resize(nPoint);
  tauWall.resize(nPoint) = su2double(-1.0);
  desLengthScale.resize(nPoint) = su2double(0.0);
  lesMode.resize(nPoint) = su2double(0.0);
  maxLambdaVisc.resize(nPoint);
  if (config->GetKindFluidModel() == FLUID_CANTERA) massDiffusivity.resize(nPoint, config->GetnSpecies() + 1) = su2double(0.0);
  /*--- Allocate memory for the AuxVar and its gradient. See e.g. CIncEulerSolver::Source_Residual:
   * Axisymmetric: total-viscosity * y-vel / y-coord
   * Streamwise Periodic: eddy viscosity (mu_t) ---*/
  if (config->GetAxisymmetric() ||
      (config->GetStreamwisePeriodicTemperature() && (config->GetKindTurbModel() != TurbModel::NONE))) {
    nAuxVar = 1;
    auxVar.resize(nPoint,nAuxVar) = su2double(0.0);
    gradAuxVar.resize(nPoint,nAuxVar,nDim);
  }
}

bool CIncNSVariable::SetPrimVar(unsigned long iPoint, su2double eddyVisc, su2double turbKe, CFluidModel *fluidModel, const su2double *scalar) {

  bool physical = true;

  /*--- Set the value of the pressure ---*/

  SetPressure(iPoint);

  su2double enthalpy = solution(iPoint, nDim + 1);
  fluidModel->SetTemperatureGuess(GetTemperature(iPoint));
  fluidModel->SetTDStateH(enthalpy, scalar);
  su2double temperature = fluidModel->GetTemperature();
  const bool temperatureFailed = fluidModel->GetTemperatureIterationFailed();

  auto checkTemp = SetTemperature(iPoint, temperature, temperatureLimits);

  /*--- Use the fluid model to compute the new value of density.
  Note that the thermodynamic pressure is constant and decoupled
  from the dynamic pressure being iterated. ---*/

  /*--- Set the value of the density ---*/

  const auto checkDens = checkTemp ? true: SetDensity(iPoint, fluidModel->GetDensity());

  /*--- Non-physical solution found. Revert to old values. ---*/

  if (checkDens || checkTemp || temperatureFailed) {

    /*--- Copy the old solution ---*/

    for (auto iVar = 0ul; iVar < nVar; iVar++)
      solution(iPoint,iVar) = solutionOld(iPoint,iVar);

    /*--- Recompute the primitive variables ---*/

    enthalpy = solution(iPoint, nDim + 1);
    fluidModel->SetTDStateH(enthalpy, scalar);
    SetTemperature(iPoint, fluidModel->GetTemperature(), temperatureLimits);
    SetDensity(iPoint, fluidModel->GetDensity());

    /*--- Flag this point as non-physical. ---*/

    physical = false;

  }

  /*--- Set the value of the velocity and velocity^2 (requires density) ---*/

  SetVelocity(iPoint);

  /*--- Set laminar viscosity ---*/

  SetLaminarViscosity(iPoint, fluidModel->GetLaminarViscosity());

  /*--- Set eddy viscosity locally and in the fluid model. ---*/

  SetEddyViscosity(iPoint, eddyVisc);
  fluidModel->SetEddyViscosity(eddyVisc);

  /*--- Set thermal conductivity (effective value if RANS). ---*/

  SetThermalConductivity(iPoint, fluidModel->GetThermalConductivity());

  /*--- Set specific heats ---*/

  SetSpecificHeatCp(iPoint, fluidModel->GetCp());
  SetSpecificHeatCv(iPoint, fluidModel->GetCv());

  /*--- Set enthalpy ---*/

  SetEnthalpy(iPoint, fluidModel->GetEnthalpy());

  return physical;

}
