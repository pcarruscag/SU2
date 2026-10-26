/*!
 * \file CCoolProp.cpp
 * \brief Source of the fluid model from CoolProp.
 * \author P. Yan, G. Gori, A. Guardone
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

#include "../../include/fluid/CCoolProp.hpp"

#ifdef USE_COOLPROP
#include "AbstractState.h"
#include "CoolProp.h"

CCoolProp::CCoolProp(const string& fluidname) : CFluidModel() {
  fluidEntity = std::unique_ptr<CoolProp::AbstractState>(CoolProp::AbstractState::factory("HEOS", fluidname));
  gasConstant = fluidEntity->gas_constant() / fluidEntity->molar_mass();
  pressureCritical = fluidEntity->p_critical();
  temperatureCritical = fluidEntity->T_critical();
  acentricFactor = fluidEntity->acentric_factor();
}

CCoolProp::~CCoolProp() {}

void CCoolProp::SetTDStateRhoe(su2double rho, su2double e) {
  density = rho;
  staticEnergy = e;
  fluidEntity->update(CoolProp::DmassUmass_INPUTS, density, staticEnergy);
  cp = fluidEntity->cpmass();
  cv = fluidEntity->cvmass();
  gamma = cp / cv;
  pressure = fluidEntity->p();
  temperature = fluidEntity->T();
  entropy = fluidEntity->smass();
  dPdrhoE = fluidEntity->first_partial_deriv(CoolProp::iP, CoolProp::iDmass, CoolProp::iUmass);
  dPdeRho = fluidEntity->first_partial_deriv(CoolProp::iP, CoolProp::iUmass, CoolProp::iDmass);
  dTdrhoE = fluidEntity->first_partial_deriv(CoolProp::iT, CoolProp::iDmass, CoolProp::iUmass);
  dTdeRho = fluidEntity->first_partial_deriv(CoolProp::iT, CoolProp::iUmass, CoolProp::iDmass);
  if (fluidEntity->phase() == CoolProp::iphase_twophase) {
    // impose gas phase
    temperature = temperature + 0.1;
    CheckPressure(pressure);
    CheckTemperature(temperature);
    fluidEntity->update(CoolProp::PT_INPUTS, pressure, temperature);
    soundSpeed2 = pow(fluidEntity->speed_sound(), 2);
  } else {
    soundSpeed2 = pow(fluidEntity->speed_sound(), 2);
  }
}

void CCoolProp::SetTDStatePT(su2double p, su2double t) {
  CheckPressure(p);
  CheckTemperature(t);
  fluidEntity->update(CoolProp::PT_INPUTS, p, t);
  su2double rho = fluidEntity->rhomass();
  su2double e = fluidEntity->umass();
  SetTDStateRhoe(rho, e);
}

void CCoolProp::SetTDStatePrho(su2double p, su2double rho) {
  CheckPressure(p);
  fluidEntity->update(CoolProp::DmassP_INPUTS, rho, p);
  su2double e = fluidEntity->umass();
  SetTDStateRhoe(rho, e);
}

void CCoolProp::SetEnergyPrho(su2double p, su2double rho) {
  CheckPressure(p);
  fluidEntity->update(CoolProp::DmassP_INPUTS, rho, p);
  staticEnergy = fluidEntity->umass();
}

void CCoolProp::SetTDStateHs(su2double h, su2double s) {
  fluidEntity->update(CoolProp::HmassSmass_INPUTS, h, s);
  su2double rho = fluidEntity->rhomass();
  su2double e = fluidEntity->umass();
  SetTDStateRhoe(rho, e);
}

void CCoolProp::SetTDStatePs(su2double p, su2double s) {
  CheckPressure(p);
  fluidEntity->update(CoolProp::PSmass_INPUTS, p, s);
  su2double rho = fluidEntity->rhomass();
  su2double e = fluidEntity->umass();
  SetTDStateRhoe(rho, e);
}

void CCoolProp::SetTDStateRhoT(su2double rho, su2double t) {
  fluidEntity->update(CoolProp::DmassT_INPUTS, rho, t);
  su2double e = fluidEntity->umass();
  SetTDStateRhoe(rho, e);
}

void CCoolProp::ComputeDerivativeNRBCPrho(su2double p, su2double rho) {
  SetTDStatePrho(p, rho);
  dhdrhoP = fluidEntity->first_partial_deriv(CoolProp::iHmass, CoolProp::iDmass, CoolProp::iP);
  dhdPRho = fluidEntity->first_partial_deriv(CoolProp::iHmass, CoolProp::iP, CoolProp::iDmass);
  dsdPRho = fluidEntity->first_partial_deriv(CoolProp::iSmass, CoolProp::iP, CoolProp::iDmass);
  dsdrhoP = fluidEntity->first_partial_deriv(CoolProp::iSmass, CoolProp::iDmass, CoolProp::iP);
}

#else
CCoolProp::CCoolProp(const string& fluidname) {
  SU2_MPI::Error(
      "SU2 was not compiled with CoolProp (-Denable-coolprop=true). Note that CoolProp cannot be used with directdiff "
      "or autodiff",
      CURRENT_FUNCTION);
}
#endif
