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

void CNumerics::GetInviscidIncProjFlux(const su2double* density, const su2double* velocity, const su2double* pressure,
                                       const su2double* betainc2, const su2double* enthalpy, const su2double* valNormal,
                                       su2double* projFlux) const {
  su2double rhou, rhov, rhow;

  if (nDim == 2) {
    rhou = (*density) * velocity[0];
    rhov = (*density) * velocity[1];

    projFlux[0] = rhou * valNormal[0] + rhov * valNormal[1];
    projFlux[1] = (rhou * velocity[0] + (*pressure)) * valNormal[0] + rhou * velocity[1] * valNormal[1];
    projFlux[2] = rhov * velocity[0] * valNormal[0] + (rhov * velocity[1] + (*pressure)) * valNormal[1];
    projFlux[3] = (rhou * valNormal[0] + rhov * valNormal[1]) * (*enthalpy);
  } else {
    rhou = (*density) * velocity[0];
    rhov = (*density) * velocity[1];
    rhow = (*density) * velocity[2];

    projFlux[0] = rhou * valNormal[0] + rhov * valNormal[1] + rhow * valNormal[2];
    projFlux[1] = (rhou * velocity[0] + (*pressure)) * valNormal[0] + rhou * velocity[1] * valNormal[1] +
                  rhou * velocity[2] * valNormal[2];
    projFlux[2] = rhov * velocity[0] * valNormal[0] + (rhov * velocity[1] + (*pressure)) * valNormal[1] +
                  rhov * velocity[2] * valNormal[2];
    projFlux[3] = rhow * velocity[0] * valNormal[0] + rhow * velocity[1] * valNormal[1] +
                  (rhow * velocity[2] + (*pressure)) * valNormal[2];
    projFlux[4] = (rhou * valNormal[0] + rhov * valNormal[1] + rhow * valNormal[2]) * (*enthalpy);
  }
}

void CNumerics::GetInviscidIncProjJac(const su2double* density, const su2double* velocity, const su2double* betainc2,
                                      const su2double* enthalpy, const su2double* dRhodh, const su2double* valNormal,
                                      su2double scale, su2double** projJacTensor) const {
  const bool wasActive = AD::BeginPassive();
  unsigned short iDim;
  su2double projVel;

  projVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) projVel += velocity[iDim] * valNormal[iDim];

  if (nDim == 2) {
    projJacTensor[0][0] = scale * (projVel / (*betainc2));
    projJacTensor[0][1] = scale * (valNormal[0] * (*density));
    projJacTensor[0][2] = scale * (valNormal[1] * (*density));
    projJacTensor[0][3] = scale * ((*dRhodh) * projVel);

    projJacTensor[1][0] = scale * (valNormal[0] + velocity[0] * projVel / (*betainc2));
    projJacTensor[1][1] = scale * ((*density) * (valNormal[0] * velocity[0] + projVel));
    projJacTensor[1][2] = scale * (valNormal[1] * (*density) * velocity[0]);
    projJacTensor[1][3] = scale * ((*dRhodh) * velocity[0] * projVel);

    projJacTensor[2][0] = scale * (valNormal[1] + velocity[1] * projVel / (*betainc2));
    projJacTensor[2][1] = scale * (valNormal[0] * (*density) * velocity[1]);
    projJacTensor[2][2] = scale * ((*density) * (projVel + valNormal[1] * velocity[1]));
    projJacTensor[2][3] = scale * ((*dRhodh) * velocity[1] * projVel);

    projJacTensor[3][0] = scale * ((*enthalpy) * projVel / (*betainc2));
    projJacTensor[3][1] = scale * ((*enthalpy) * valNormal[0] * (*density));
    projJacTensor[3][2] = scale * ((*enthalpy) * valNormal[1] * (*density));
    projJacTensor[3][3] = scale * (((*enthalpy) * (*dRhodh) + (*density)) * projVel);

  } else {
    projJacTensor[0][0] = scale * (projVel / (*betainc2));
    projJacTensor[0][1] = scale * (valNormal[0] * (*density));
    projJacTensor[0][2] = scale * (valNormal[1] * (*density));
    projJacTensor[0][3] = scale * (valNormal[2] * (*density));
    projJacTensor[0][4] = scale * ((*dRhodh) * projVel);

    projJacTensor[1][0] = scale * (valNormal[0] + velocity[0] * projVel / (*betainc2));
    projJacTensor[1][1] = scale * ((*density) * (valNormal[0] * velocity[0] + projVel));
    projJacTensor[1][2] = scale * (valNormal[1] * (*density) * velocity[0]);
    projJacTensor[1][3] = scale * (valNormal[2] * (*density) * velocity[0]);
    projJacTensor[1][4] = scale * ((*dRhodh) * velocity[0] * projVel);

    projJacTensor[2][0] = scale * (valNormal[1] + velocity[1] * projVel / (*betainc2));
    projJacTensor[2][1] = scale * (valNormal[0] * (*density) * velocity[1]);
    projJacTensor[2][2] = scale * ((*density) * (projVel + valNormal[1] * velocity[1]));
    projJacTensor[2][3] = scale * (valNormal[2] * (*density) * velocity[1]);
    projJacTensor[2][4] = scale * ((*dRhodh) * velocity[1] * projVel);

    projJacTensor[3][0] = scale * (valNormal[2] + velocity[2] * projVel / (*betainc2));
    projJacTensor[3][1] = scale * (valNormal[0] * (*density) * velocity[2]);
    projJacTensor[3][2] = scale * (valNormal[1] * (*density) * velocity[2]);
    projJacTensor[3][3] = scale * ((*density) * (projVel + valNormal[2] * velocity[2]));
    projJacTensor[3][4] = scale * ((*dRhodh) * velocity[2] * projVel);

    projJacTensor[4][0] = scale * ((*enthalpy) * projVel / (*betainc2));
    projJacTensor[4][1] = scale * ((*enthalpy) * valNormal[0] * (*density));
    projJacTensor[4][2] = scale * ((*enthalpy) * valNormal[1] * (*density));
    projJacTensor[4][3] = scale * ((*enthalpy) * valNormal[2] * (*density));
    projJacTensor[4][4] = scale * (((*enthalpy) * (*dRhodh) + (*density)) * projVel);
  }
  AD::EndPassive(wasActive);
}

void CNumerics::GetPreconditioner(const su2double* density, const su2double* velocity, const su2double* betainc2,
                                  const su2double* enthalpy, const su2double* drhodh, su2double** precon) const {
  unsigned short iDim, jDim;

  precon[0][0] = 1.0 / (*betainc2);
  for (iDim = 0; iDim < nDim; iDim++) precon[iDim + 1][0] = velocity[iDim] / (*betainc2);
  precon[nDim + 1][0] = *enthalpy / (*betainc2);

  for (jDim = 0; jDim < nDim; jDim++) {
    precon[0][jDim + 1] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      if (iDim == jDim)
        precon[iDim + 1][jDim + 1] = (*density);
      else
        precon[iDim + 1][jDim + 1] = 0.0;
    }
    precon[nDim + 1][jDim + 1] = 0.0;
  }

  precon[0][nDim + 1] = (*drhodh);
  for (iDim = 0; iDim < nDim; iDim++) precon[iDim + 1][nDim + 1] = velocity[iDim] * (*drhodh);
  precon[nDim + 1][nDim + 1] = (*drhodh) * (*enthalpy) + (*density);
}

void CNumerics::GetPreconditionedProjJac(const su2double* density, const su2double* valLambda,
                                         const su2double* betainc2, const su2double* valNormal,
                                         su2double** valInvPreconA) const {
  unsigned short iDim, jDim, kDim;

  valInvPreconA[0][0] = valLambda[nDim] / 2.0 + valLambda[nDim + 1] / 2.0;
  for (iDim = 0; iDim < nDim; iDim++)
    valInvPreconA[iDim + 1][0] =
        valNormal[iDim] * (-valLambda[nDim] + valLambda[nDim + 1]) / (2.0 * sqrt((*betainc2)) * (*density));
  valInvPreconA[nDim + 1][0] = 0.0;

  for (jDim = 0; jDim < nDim; jDim++) {
    valInvPreconA[0][jDim + 1] =
        sqrt((*betainc2)) * valNormal[jDim] * (*density) * (-valLambda[nDim] + valLambda[nDim + 1]) / (2.0);
    for (iDim = 0; iDim < nDim; iDim++) {
      if (iDim == jDim) {
        valInvPreconA[iDim + 1][jDim + 1] =
            (valLambda[nDim] + valLambda[nDim + 1]) * valNormal[iDim] * valNormal[iDim] / 2.0;
        for (kDim = 0; kDim < nDim; kDim++) {
          if (kDim != iDim) valInvPreconA[iDim + 1][jDim + 1] += 2.0 * valLambda[0] * valNormal[kDim] * valNormal[kDim];
        }
      } else {
        valInvPreconA[iDim + 1][jDim + 1] =
            valNormal[iDim] * valNormal[jDim] * (-2.0 * valLambda[0] + valLambda[nDim] + valLambda[nDim + 1]) / (2.0);
      }
    }
    valInvPreconA[nDim + 1][jDim + 1] = 0.0;
  }

  valInvPreconA[0][nDim + 1] = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) valInvPreconA[iDim + 1][nDim + 1] = 0.0;
  valInvPreconA[nDim + 1][nDim + 1] = valLambda[nDim - 1];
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
