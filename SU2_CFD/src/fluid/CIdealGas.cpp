/*!
 * \file CIdealGas.cpp
 * \brief Source of the ideal gas model.
 * \author S. Vitale, G. Gori, M. Pini, A. Guardone, P. Colonna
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

#include "../../include/fluid/CIdealGas.hpp"

CIdealGas::CIdealGas(su2double valGamma, su2double r, bool compEntropy) : CFluidModel() {
  gamma = valGamma;
  gammaMinusOne = gamma - 1.0;
  gasConstant = r;
  cp = gamma / gammaMinusOne * gasConstant;
  cv = cp - r;

  dTdrhoE = 0.0;
  dTdeRho = gammaMinusOne / gasConstant;

  computeEntropy = compEntropy;
}

void CIdealGas::SetTDStateRhoe(su2double rho, su2double e) {
  density = rho;
  staticEnergy = e;
  dPdrhoE = gammaMinusOne * staticEnergy;
  dPdeRho = gammaMinusOne * density;
  pressure = dPdeRho * staticEnergy;
  temperature = dTdeRho * staticEnergy;
  soundSpeed2 = gamma * gasConstant * temperature;

  if (computeEntropy) entropy = cv * log(temperature) - gasConstant * log(density);
}

void CIdealGas::SetTDStatePT(su2double p, su2double t) {
  su2double e = t * gasConstant / gammaMinusOne;
  su2double rho = p / (t * gasConstant);
  SetTDStateRhoe(rho, e);
}

void CIdealGas::SetTDStatePrho(su2double p, su2double rho) {
  su2double e = p / (gammaMinusOne * rho);
  SetTDStateRhoe(rho, e);
}

void CIdealGas::SetEnergyPrho(su2double p, su2double rho) { staticEnergy = p / (rho * gammaMinusOne); }

void CIdealGas::SetTDStateHs(su2double h, su2double s) {
  su2double t = h * gammaMinusOne / gasConstant / gamma;
  su2double e = h / gamma;
  su2double v = exp(-1 / gammaMinusOne * log(t) + s / gasConstant);

  SetTDStateRhoe(1 / v, e);
}

void CIdealGas::SetTDStatePs(su2double p, su2double s) {
  su2double t = exp(gammaMinusOne / gamma * (s / gasConstant + log(p) - log(gasConstant)));
  su2double rho = p / (t * gasConstant);

  SetTDStatePrho(p, rho);
}

void CIdealGas::SetTDStateRhoT(su2double rho, su2double t) {
  su2double e = t * gasConstant / gammaMinusOne;
  SetTDStateRhoe(rho, e);
}

void CIdealGas::ComputeDerivativeNRBCPrho(su2double p, su2double rho) {
  su2double dPdTRho, dPdrhoT, dPdsRho;

  SetTDStatePrho(p, rho);

  dPdTRho = gasConstant * rho;
  dPdrhoT = gasConstant * temperature;

  dhdrhoP = -dPdrhoE / dPdeRho - p / rho / rho;
  dhdPRho = 1.0 / dPdeRho + 1.0 / rho;
  dPdsRho = rho * rho * (soundSpeed2 - dPdrhoT) / dPdTRho;
  dsdPRho = 1.0 / dPdsRho;
  dsdrhoP = -soundSpeed2 / dPdsRho;
}
