/*!
 * \file CNumerics.cpp
 * \brief Implementation of the base for all numerics classes.
 *        Contains methods for common tasks, e.g. compute flux
 *        Jacobians.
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

#include "../../include/numerics/CNumerics.hpp"
#include "../../include/fluid/CFluidModel.hpp"

CNumerics::CNumerics() {
  projFluxTensor = nullptr;

  tau = nullptr;

  nemo = false;
}

CNumerics::CNumerics(unsigned short valNDim, unsigned short valNVar, const CConfig* config) {
  unsigned short iDim;

  nDim = valNDim;
  nVar = valNVar;

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;
  prandtlTurb = config->GetPrandtlTurb();
  gasConstant = config->GetGasConstantND();
  energyMulticomponent = config->GetMulticomponentFluid() && config->GetEnergyEquation();

  tau = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) tau[iDim] = new su2double[nDim]();

  projFluxTensor = new su2double[nVar]();

  turbKeI = 0.0;
  turbKeJ = 0.0;

  /* --- Initializing variables for the UQ methodology --- */
  sstParsedOptions = config->GetSSTParsedOptions();
  eigValComp = config->GetEigValComp();
  uqDeltaB = config->GetUQDeltaB();
  uqUrlx = config->GetUQURLX();
  uqPermute = config->GetUQPermute();
}

CNumerics::~CNumerics() {
  // visc
  delete[] projFluxTensor;

  if (tau) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) delete[] tau[iDim];
    delete[] tau;
  }
}

void CNumerics::CreateBasis(const su2double* valNormal, su2double* l, su2double* m) {
  unsigned short iDim;
  su2double modm, modl;

  if (nDim == 2) {
    /*--- Multiply Normal by [0 -1; 1 0] rotation matrix ---*/
    l[0] = -valNormal[1];
    l[1] = valNormal[0];

    /*--- Set m matrix to zero ---*/
    m[0] = 0.0;
    m[1] = 0.0;

    /*--- Normalize ---*/
    modl = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) modl += l[iDim] * l[iDim];
    modl = sqrt(modl);
    for (iDim = 0; iDim < nDim; iDim++) l[iDim] = l[iDim] / modl;

  } else {
    /*--- Define l as a vector in the plane normal to the supplied vector ---*/
    l[0] = 0.0;
    l[1] = -valNormal[2];
    l[2] = valNormal[1];

    /*--- Check for the zero vector and re-assign if needed ---*/
    if (l[0] == 0.0 && l[1] == 0.0 && l[2] == 0.0) {
      l[0] = -valNormal[2];
      l[1] = 0.0;
      l[2] = valNormal[0];
    }

    /*--- Take vector product of n * l to make m ---*/
    m[0] = valNormal[1] * l[2] - valNormal[2] * l[1];
    m[1] = valNormal[2] * l[0] - valNormal[0] * l[2];
    m[2] = valNormal[0] * l[1] - valNormal[1] * l[0];

    /*--- Normalize ---*/
    modm = 0;
    modl = 0;
    for (iDim = 0; iDim < nDim; iDim++) {
      modm += m[iDim] * m[iDim];
      modl += l[iDim] * l[iDim];
    }
    modm = sqrt(modm);
    modl = sqrt(modl);
    for (iDim = 0; iDim < nDim; iDim++) {
      l[iDim] = l[iDim] / modl;
      m[iDim] = m[iDim] / modm;
    }
  }
}
