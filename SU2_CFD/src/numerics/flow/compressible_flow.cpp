/*!
 * \file compressible_flow.cpp
 * \brief Implementation of the compressible flow functions of compressible_flow.hpp.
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

#include "../../../include/numerics/flow/compressible_flow.hpp"

#include <cmath>

#include "../../../include/fluid/CFluidModel.hpp"

namespace {

void InvMatrix3D(su2double** matrix, su2double** invMatrix) {
  su2double invDet;

  invDet = 1 / (-matrix[0][2] * matrix[1][1] * matrix[2][0] + matrix[0][1] * matrix[1][2] * matrix[2][0] +
                matrix[0][2] * matrix[1][0] * matrix[2][1] - matrix[0][0] * matrix[1][2] * matrix[2][1] -
                matrix[0][1] * matrix[1][0] * matrix[2][2] + matrix[0][0] * matrix[1][1] * matrix[2][2]);

  invMatrix[0][0] = invDet * (-matrix[1][2] * matrix[2][1] + matrix[1][1] * matrix[2][2]);
  invMatrix[0][1] = invDet * (+matrix[0][2] * matrix[2][1] - matrix[0][1] * matrix[2][2]);
  invMatrix[0][2] = invDet * (-matrix[0][2] * matrix[1][1] + matrix[0][1] * matrix[1][2]);

  invMatrix[1][0] = invDet * (+matrix[1][2] * matrix[2][0] - matrix[1][0] * matrix[2][2]);
  invMatrix[1][1] = invDet * (-matrix[0][2] * matrix[2][0] + matrix[0][0] * matrix[2][2]);
  invMatrix[1][2] = invDet * (+matrix[0][2] * matrix[1][0] - matrix[0][0] * matrix[1][2]);

  invMatrix[2][0] = invDet * (-matrix[1][1] * matrix[2][0] + matrix[1][0] * matrix[2][1]);
  invMatrix[2][1] = invDet * (+matrix[0][1] * matrix[2][0] - matrix[0][0] * matrix[2][1]);
  invMatrix[2][2] = invDet * (-matrix[0][1] * matrix[1][0] + matrix[0][0] * matrix[1][1]);
}

void InvMatrix4D(su2double** matrix, su2double** invMatrix) {
  su2double invDet;

  invDet = 1 / (matrix[0][3] * matrix[1][2] * matrix[2][1] * matrix[3][0] -
                matrix[0][2] * matrix[1][3] * matrix[2][1] * matrix[3][0] -
                matrix[0][3] * matrix[1][1] * matrix[2][2] * matrix[3][0] +
                matrix[0][1] * matrix[1][3] * matrix[2][2] * matrix[3][0] +
                matrix[0][2] * matrix[1][1] * matrix[2][3] * matrix[3][0] -
                matrix[0][1] * matrix[1][2] * matrix[2][3] * matrix[3][0] -
                matrix[0][3] * matrix[1][2] * matrix[2][0] * matrix[3][1] +
                matrix[0][2] * matrix[1][3] * matrix[2][0] * matrix[3][1] +
                matrix[0][3] * matrix[1][0] * matrix[2][2] * matrix[3][1] -
                matrix[0][0] * matrix[1][3] * matrix[2][2] * matrix[3][1] -
                matrix[0][2] * matrix[1][0] * matrix[2][3] * matrix[3][1] +
                matrix[0][0] * matrix[1][2] * matrix[2][3] * matrix[3][1] +
                matrix[0][3] * matrix[1][1] * matrix[2][0] * matrix[3][2] -
                matrix[0][1] * matrix[1][3] * matrix[2][0] * matrix[3][2] -
                matrix[0][3] * matrix[1][0] * matrix[2][1] * matrix[3][2] +
                matrix[0][0] * matrix[1][3] * matrix[2][1] * matrix[3][2] +
                matrix[0][1] * matrix[1][0] * matrix[2][3] * matrix[3][2] -
                matrix[0][0] * matrix[1][1] * matrix[2][3] * matrix[3][2] -
                matrix[0][2] * matrix[1][1] * matrix[2][0] * matrix[3][3] +
                matrix[0][1] * matrix[1][2] * matrix[2][0] * matrix[3][3] +
                matrix[0][2] * matrix[1][0] * matrix[2][1] * matrix[3][3] -
                matrix[0][0] * matrix[1][2] * matrix[2][1] * matrix[3][3] -
                matrix[0][1] * matrix[1][0] * matrix[2][2] * matrix[3][3] +
                matrix[0][0] * matrix[1][1] * matrix[2][2] * matrix[3][3]);

  invMatrix[0][0] = invDet * (-matrix[1][3] * matrix[2][2] * matrix[3][1] + matrix[1][2] * matrix[2][3] * matrix[3][1] +
                              matrix[1][3] * matrix[2][1] * matrix[3][2] - matrix[1][1] * matrix[2][3] * matrix[3][2] -
                              matrix[1][2] * matrix[2][1] * matrix[3][3] + matrix[1][1] * matrix[2][2] * matrix[3][3]);
  invMatrix[0][1] = invDet * (matrix[0][3] * matrix[2][2] * matrix[3][1] - matrix[0][2] * matrix[2][3] * matrix[3][1] -
                              matrix[0][3] * matrix[2][1] * matrix[3][2] + matrix[0][1] * matrix[2][3] * matrix[3][2] +
                              matrix[0][2] * matrix[2][1] * matrix[3][3] - matrix[0][1] * matrix[2][2] * matrix[3][3]);
  invMatrix[0][2] = invDet * (-matrix[0][3] * matrix[1][2] * matrix[3][1] + matrix[0][2] * matrix[1][3] * matrix[3][1] +
                              matrix[0][3] * matrix[1][1] * matrix[3][2] - matrix[0][1] * matrix[1][3] * matrix[3][2] -
                              matrix[0][2] * matrix[1][1] * matrix[3][3] + matrix[0][1] * matrix[1][2] * matrix[3][3]);
  invMatrix[0][3] = invDet * (matrix[0][3] * matrix[1][2] * matrix[2][1] - matrix[0][2] * matrix[1][3] * matrix[2][1] -
                              matrix[0][3] * matrix[1][1] * matrix[2][2] + matrix[0][1] * matrix[1][3] * matrix[2][2] +
                              matrix[0][2] * matrix[1][1] * matrix[2][3] - matrix[0][1] * matrix[1][2] * matrix[2][3]);

  invMatrix[1][0] = invDet * (matrix[1][3] * matrix[2][2] * matrix[3][0] - matrix[1][2] * matrix[2][3] * matrix[3][0] -
                              matrix[1][3] * matrix[2][0] * matrix[3][2] + matrix[1][0] * matrix[2][3] * matrix[3][2] +
                              matrix[1][2] * matrix[2][0] * matrix[3][3] - matrix[1][0] * matrix[2][2] * matrix[3][3]);
  invMatrix[1][1] = invDet * (-matrix[0][3] * matrix[2][2] * matrix[3][0] + matrix[0][2] * matrix[2][3] * matrix[3][0] +
                              matrix[0][3] * matrix[2][0] * matrix[3][2] - matrix[0][0] * matrix[2][3] * matrix[3][2] -
                              matrix[0][2] * matrix[2][0] * matrix[3][3] + matrix[0][0] * matrix[2][2] * matrix[3][3]);
  invMatrix[1][2] = invDet * (matrix[0][3] * matrix[1][2] * matrix[3][0] - matrix[0][2] * matrix[1][3] * matrix[3][0] -
                              matrix[0][3] * matrix[1][0] * matrix[3][2] + matrix[0][0] * matrix[1][3] * matrix[3][2] +
                              matrix[0][2] * matrix[1][0] * matrix[3][3] - matrix[0][0] * matrix[1][2] * matrix[3][3]);
  invMatrix[1][3] = invDet * (-matrix[0][3] * matrix[1][2] * matrix[2][0] + matrix[0][2] * matrix[1][3] * matrix[2][0] +
                              matrix[0][3] * matrix[1][0] * matrix[2][2] - matrix[0][0] * matrix[1][3] * matrix[2][2] -
                              matrix[0][2] * matrix[1][0] * matrix[2][3] + matrix[0][0] * matrix[1][2] * matrix[2][3]);

  invMatrix[2][0] = invDet * (-matrix[1][3] * matrix[2][1] * matrix[3][0] + matrix[1][1] * matrix[2][3] * matrix[3][0] +
                              matrix[1][3] * matrix[2][0] * matrix[3][1] - matrix[1][0] * matrix[2][3] * matrix[3][1] -
                              matrix[1][1] * matrix[2][0] * matrix[3][3] + matrix[1][0] * matrix[2][1] * matrix[3][3]);
  invMatrix[2][1] = invDet * (matrix[0][3] * matrix[2][1] * matrix[3][0] - matrix[0][1] * matrix[2][3] * matrix[3][0] -
                              matrix[0][3] * matrix[2][0] * matrix[3][1] + matrix[0][0] * matrix[2][3] * matrix[3][1] +
                              matrix[0][1] * matrix[2][0] * matrix[3][3] - matrix[0][0] * matrix[2][1] * matrix[3][3]);
  invMatrix[2][2] = invDet * (-matrix[0][3] * matrix[1][1] * matrix[3][0] + matrix[0][1] * matrix[1][3] * matrix[3][0] +
                              matrix[0][3] * matrix[1][0] * matrix[3][1] - matrix[0][0] * matrix[1][3] * matrix[3][1] -
                              matrix[0][1] * matrix[1][0] * matrix[3][3] + matrix[0][0] * matrix[1][1] * matrix[3][3]);
  invMatrix[2][3] = invDet * (matrix[0][3] * matrix[1][1] * matrix[2][0] - matrix[0][1] * matrix[1][3] * matrix[2][0] -
                              matrix[0][3] * matrix[1][0] * matrix[2][1] + matrix[0][0] * matrix[1][3] * matrix[2][1] +
                              matrix[0][1] * matrix[1][0] * matrix[2][3] - matrix[0][0] * matrix[1][1] * matrix[2][3]);

  invMatrix[3][0] = invDet * (matrix[1][2] * matrix[2][1] * matrix[3][0] - matrix[1][1] * matrix[2][2] * matrix[3][0] -
                              matrix[1][2] * matrix[2][0] * matrix[3][1] + matrix[1][0] * matrix[2][2] * matrix[3][1] +
                              matrix[1][1] * matrix[2][0] * matrix[3][2] - matrix[1][0] * matrix[2][1] * matrix[3][2]);
  invMatrix[3][1] = invDet * (-matrix[0][2] * matrix[2][1] * matrix[3][0] + matrix[0][1] * matrix[2][2] * matrix[3][0] +
                              matrix[0][2] * matrix[2][0] * matrix[3][1] - matrix[0][0] * matrix[2][2] * matrix[3][1] -
                              matrix[0][1] * matrix[2][0] * matrix[3][2] + matrix[0][0] * matrix[2][1] * matrix[3][2]);
  invMatrix[3][2] = invDet * (matrix[0][2] * matrix[1][1] * matrix[3][0] - matrix[0][1] * matrix[1][2] * matrix[3][0] -
                              matrix[0][2] * matrix[1][0] * matrix[3][1] + matrix[0][0] * matrix[1][2] * matrix[3][1] +
                              matrix[0][1] * matrix[1][0] * matrix[3][2] - matrix[0][0] * matrix[1][1] * matrix[3][2]);
  invMatrix[3][3] = invDet * (-matrix[0][2] * matrix[1][1] * matrix[2][0] + matrix[0][1] * matrix[1][2] * matrix[2][0] +
                              matrix[0][2] * matrix[1][0] * matrix[2][1] - matrix[0][0] * matrix[1][2] * matrix[2][1] -
                              matrix[0][1] * matrix[1][0] * matrix[2][2] + matrix[0][0] * matrix[1][1] * matrix[2][2]);
}

}  // namespace

namespace CompressibleFlow {

void GetInviscidProjFlux(unsigned short nDim, const su2double* density, const su2double* velocity,
                         const su2double* pressure, const su2double* enthalpy, const su2double* valNormal,
                         su2double* projFlux) {
  su2double rhou, rhov, rhow;

  if (nDim == 2) {
    rhou = (*density) * velocity[0];
    rhov = (*density) * velocity[1];

    projFlux[0] = rhou * valNormal[0];
    projFlux[1] = (rhou * velocity[0] + (*pressure)) * valNormal[0];
    projFlux[2] = rhou * velocity[1] * valNormal[0];
    projFlux[3] = rhou * (*enthalpy) * valNormal[0];

    projFlux[0] += rhov * valNormal[1];
    projFlux[1] += rhov * velocity[0] * valNormal[1];
    projFlux[2] += (rhov * velocity[1] + (*pressure)) * valNormal[1];
    projFlux[3] += rhov * (*enthalpy) * valNormal[1];

  } else {
    rhou = (*density) * velocity[0];
    rhov = (*density) * velocity[1];
    rhow = (*density) * velocity[2];

    projFlux[0] = rhou * valNormal[0];
    projFlux[1] = (rhou * velocity[0] + (*pressure)) * valNormal[0];
    projFlux[2] = rhou * velocity[1] * valNormal[0];
    projFlux[3] = rhou * velocity[2] * valNormal[0];
    projFlux[4] = rhou * (*enthalpy) * valNormal[0];

    projFlux[0] += rhov * valNormal[1];
    projFlux[1] += rhov * velocity[0] * valNormal[1];
    projFlux[2] += (rhov * velocity[1] + (*pressure)) * valNormal[1];
    projFlux[3] += rhov * velocity[2] * valNormal[1];
    projFlux[4] += rhov * (*enthalpy) * valNormal[1];

    projFlux[0] += rhow * valNormal[2];
    projFlux[1] += rhow * velocity[0] * valNormal[2];
    projFlux[2] += rhow * velocity[1] * valNormal[2];
    projFlux[3] += (rhow * velocity[2] + (*pressure)) * valNormal[2];
    projFlux[4] += rhow * (*enthalpy) * valNormal[2];
  }
}

void GetInviscidProjJac(unsigned short nDim, const su2double* velocity, const su2double* valEnthalphy,
                        const su2double* chi, const su2double* kappa, const su2double* valNormal, su2double scale,
                        su2double** projJacTensor) {
  const bool wasActive = AD::BeginPassive();
  unsigned short iDim, jDim;
  su2double sqvel, projVel, phi, a1, a2;

  sqvel = 0.0;
  projVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    sqvel += velocity[iDim] * velocity[iDim];
    projVel += velocity[iDim] * valNormal[iDim];
  }

  phi = *chi + 0.5 * sqvel * (*kappa);
  a1 = *valEnthalphy;
  a2 = *kappa;

  projJacTensor[0][0] = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) projJacTensor[0][iDim + 1] = scale * valNormal[iDim];
  projJacTensor[0][nDim + 1] = 0.0;

  for (iDim = 0; iDim < nDim; iDim++) {
    projJacTensor[iDim + 1][0] = scale * (valNormal[iDim] * phi - velocity[iDim] * projVel);
    for (jDim = 0; jDim < nDim; jDim++)
      projJacTensor[iDim + 1][jDim + 1] =
          scale * (valNormal[jDim] * velocity[iDim] - a2 * valNormal[iDim] * velocity[jDim]);
    projJacTensor[iDim + 1][iDim + 1] += scale * projVel;
    projJacTensor[iDim + 1][nDim + 1] = scale * a2 * valNormal[iDim];
  }

  projJacTensor[nDim + 1][0] = scale * projVel * (phi - a1);
  for (iDim = 0; iDim < nDim; iDim++)
    projJacTensor[nDim + 1][iDim + 1] = scale * (valNormal[iDim] * a1 - a2 * velocity[iDim] * projVel);
  projJacTensor[nDim + 1][nDim + 1] = scale * (a2 + 1) * projVel;
  AD::EndPassive(wasActive);
}

void GetPMatrix(unsigned short nDim, const su2double* density, const su2double* velocity, const su2double* soundspeed,
                const su2double* enthalpy, const su2double* chi, const su2double* kappa, const su2double* valNormal,
                su2double** pTensor) {
  su2double sqvel, rhooc, zeta;
  // su2double rhoxc, c2;

  rhooc = *density / *soundspeed;
  // rhoxc = *density * *soundspeed;
  // c2 = *soundspeed * *soundspeed;

  if (nDim == 2) {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1];
    zeta = sqvel - (*kappa * 0.5 * sqvel + *chi) / (*kappa);

    pTensor[0][0] = 1.0;
    pTensor[0][1] = 0.0;
    pTensor[0][2] = 0.5 * rhooc;
    pTensor[0][3] = 0.5 * rhooc;

    pTensor[1][0] = velocity[0];
    pTensor[1][1] = *density * valNormal[1];
    pTensor[1][2] = 0.5 * (velocity[0] * rhooc + valNormal[0] * *density);
    pTensor[1][3] = 0.5 * (velocity[0] * rhooc - valNormal[0] * *density);

    pTensor[2][0] = velocity[1];
    pTensor[2][1] = -*density * valNormal[0];
    pTensor[2][2] = 0.5 * (velocity[1] * rhooc + valNormal[1] * *density);
    pTensor[2][3] = 0.5 * (velocity[1] * rhooc - valNormal[1] * *density);

    pTensor[3][0] = zeta;
    pTensor[3][1] = *density * velocity[0] * valNormal[1] - *density * velocity[1] * valNormal[0];
    pTensor[3][2] =
        0.5 * (*enthalpy * rhooc + *density * velocity[0] * valNormal[0] + *density * velocity[1] * valNormal[1]);
    pTensor[3][3] =
        0.5 * (*enthalpy * rhooc - *density * velocity[0] * valNormal[0] - *density * velocity[1] * valNormal[1]);
  } else {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2];
    zeta = sqvel - (*kappa * 0.5 * sqvel + *chi) / (*kappa);

    pTensor[0][0] = valNormal[0];
    pTensor[0][1] = valNormal[1];
    pTensor[0][2] = valNormal[2];
    pTensor[0][3] = 0.5 * rhooc;
    pTensor[0][4] = 0.5 * rhooc;

    pTensor[1][0] = velocity[0] * valNormal[0];
    pTensor[1][1] = velocity[0] * valNormal[1] - *density * valNormal[2];
    pTensor[1][2] = velocity[0] * valNormal[2] + *density * valNormal[1];
    pTensor[1][3] = 0.5 * (velocity[0] * rhooc + *density * valNormal[0]);
    pTensor[1][4] = 0.5 * (velocity[0] * rhooc - *density * valNormal[0]);

    pTensor[2][0] = velocity[1] * valNormal[0] + *density * valNormal[2];
    pTensor[2][1] = velocity[1] * valNormal[1];
    pTensor[2][2] = velocity[1] * valNormal[2] - *density * valNormal[0];
    pTensor[2][3] = 0.5 * (velocity[1] * rhooc + *density * valNormal[1]);
    pTensor[2][4] = 0.5 * (velocity[1] * rhooc - *density * valNormal[1]);

    pTensor[3][0] = velocity[2] * valNormal[0] - *density * valNormal[1];
    pTensor[3][1] = velocity[2] * valNormal[1] + *density * valNormal[0];
    pTensor[3][2] = velocity[2] * valNormal[2];
    pTensor[3][3] = 0.5 * (velocity[2] * rhooc + *density * valNormal[2]);
    pTensor[3][4] = 0.5 * (velocity[2] * rhooc - *density * valNormal[2]);

    pTensor[4][0] = zeta * valNormal[0] + *density * velocity[1] * valNormal[2] - *density * velocity[2] * valNormal[1];
    pTensor[4][1] = zeta * valNormal[1] - *density * velocity[0] * valNormal[2] + *density * velocity[2] * valNormal[0];
    pTensor[4][2] = zeta * valNormal[2] + *density * velocity[0] * valNormal[1] - *density * velocity[1] * valNormal[0];
    pTensor[4][3] = 0.5 * (*enthalpy * rhooc + *density * (velocity[0] * valNormal[0] + velocity[1] * valNormal[1] +
                                                           velocity[2] * valNormal[2]));
    pTensor[4][4] = 0.5 * (*enthalpy * rhooc - *density * (velocity[0] * valNormal[0] + velocity[1] * valNormal[1] +
                                                           velocity[2] * valNormal[2]));
  }
}

void GetPMatrixInv(unsigned short nDim, su2double** invpTensor, const su2double* density, const su2double* velocity,
                   const su2double* soundspeed, const su2double* chi, const su2double* kappa,
                   const su2double* valNormal) {
  su2double rhoxc, c2, k0orho, k1orho, sqvel, kOC2, kORhoxc, dpDrho;

  rhoxc = *density * *soundspeed;
  c2 = *soundspeed * *soundspeed;
  k0orho = valNormal[0] / *density;
  k1orho = valNormal[1] / *density;
  kOC2 = (*kappa) / c2;
  kORhoxc = (*kappa) / rhoxc;

  if (nDim == 3) {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2];
    dpDrho = *chi + 0.5 * sqvel * (*kappa);

    invpTensor[0][0] = valNormal[0] - valNormal[2] * velocity[1] / *density + valNormal[1] * velocity[2] / *density -
                       valNormal[0] * dpDrho / c2;
    invpTensor[0][1] = valNormal[0] * velocity[0] * kOC2;
    invpTensor[0][2] = valNormal[2] / *density + valNormal[0] * velocity[1] * kOC2;
    invpTensor[0][3] = -valNormal[1] / *density + valNormal[0] * velocity[2] * kOC2;
    invpTensor[0][4] = -valNormal[0] * kOC2;

    invpTensor[1][0] = valNormal[1] + valNormal[2] * velocity[0] / *density - valNormal[0] * velocity[2] / *density -
                       valNormal[1] * dpDrho / c2;
    invpTensor[1][1] = -valNormal[2] / *density + valNormal[1] * velocity[0] * kOC2;
    invpTensor[1][2] = valNormal[1] * velocity[1] * kOC2;
    invpTensor[1][3] = valNormal[0] / *density + valNormal[1] * velocity[2] * kOC2;
    invpTensor[1][4] = -valNormal[1] * kOC2;

    invpTensor[2][0] = valNormal[2] - valNormal[1] * velocity[0] / *density + valNormal[0] * velocity[1] / *density -
                       valNormal[2] * dpDrho / c2;
    invpTensor[2][1] = valNormal[1] / *density + valNormal[2] * velocity[0] * kOC2;
    invpTensor[2][2] = -valNormal[0] / *density + valNormal[2] * velocity[1] * kOC2;
    invpTensor[2][3] = valNormal[2] * velocity[2] * kOC2;
    invpTensor[2][4] = -valNormal[2] * kOC2;

    invpTensor[3][0] =
        -(valNormal[0] * velocity[0] + valNormal[1] * velocity[1] + valNormal[2] * velocity[2]) / *density +
        dpDrho / rhoxc;
    invpTensor[3][1] = valNormal[0] / *density - velocity[0] * kORhoxc;
    invpTensor[3][2] = valNormal[1] / *density - velocity[1] * kORhoxc;
    invpTensor[3][3] = valNormal[2] / *density - velocity[2] * kORhoxc;
    invpTensor[3][4] = kORhoxc;

    invpTensor[4][0] =
        (valNormal[0] * velocity[0] + valNormal[1] * velocity[1] + valNormal[2] * velocity[2]) / *density +
        dpDrho / rhoxc;
    invpTensor[4][1] = -valNormal[0] / *density - velocity[0] * kORhoxc;
    invpTensor[4][2] = -valNormal[1] / *density - velocity[1] * kORhoxc;
    invpTensor[4][3] = -valNormal[2] / *density - velocity[2] * kORhoxc;
    invpTensor[4][4] = kORhoxc;
  } else {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1];
    dpDrho = *chi + 0.5 * sqvel * (*kappa);

    invpTensor[0][0] = 1.0 - dpDrho / c2;
    invpTensor[0][1] = kOC2 * velocity[0];
    invpTensor[0][2] = kOC2 * velocity[1];
    invpTensor[0][3] = -kOC2;

    invpTensor[1][0] = -k1orho * velocity[0] + k0orho * velocity[1];
    invpTensor[1][1] = k1orho;
    invpTensor[1][2] = -k0orho;
    invpTensor[1][3] = 0.0;

    invpTensor[2][0] = -k0orho * velocity[0] - k1orho * velocity[1] + dpDrho / rhoxc;
    invpTensor[2][1] = k0orho - kORhoxc * velocity[0];
    invpTensor[2][2] = k1orho - kORhoxc * velocity[1];
    invpTensor[2][3] = kORhoxc;

    invpTensor[3][0] = k0orho * velocity[0] + k1orho * velocity[1] + dpDrho / rhoxc;
    invpTensor[3][1] = -k0orho - kORhoxc * velocity[0];
    invpTensor[3][2] = -k1orho - kORhoxc * velocity[1];
    invpTensor[3][3] = kORhoxc;
  }
}

void GetRMatrix(unsigned short nDim, su2double soundspeed, su2double density, su2double** rMatrix) {
  su2double cc, rhoc;
  cc = soundspeed * soundspeed;
  rhoc = density * soundspeed;

  if (nDim == 2) {
    rMatrix[0][0] = -1.0 / cc;
    rMatrix[0][1] = 0.0;
    rMatrix[0][2] = 0.5 / cc;
    rMatrix[0][3] = 0.5 / cc;

    rMatrix[1][0] = 0.0;
    rMatrix[1][1] = 0.0;
    rMatrix[1][2] = 0.5 / rhoc;
    rMatrix[1][3] = -0.5 / rhoc;

    rMatrix[2][0] = 0.0;
    rMatrix[2][1] = 1.0 / rhoc;
    rMatrix[2][2] = 0.0;
    rMatrix[2][3] = 0.0;

    rMatrix[3][0] = 0.0;
    rMatrix[3][1] = 0.0;
    rMatrix[3][2] = 0.5;
    rMatrix[3][3] = 0.5;

  } else {
    rMatrix[0][0] = -1.0 / cc;
    rMatrix[0][1] = 0.0;
    rMatrix[0][2] = 0.0;
    rMatrix[0][3] = 0.5 / cc;
    rMatrix[0][4] = 0.5 / cc;

    rMatrix[1][0] = 0.0;
    rMatrix[1][1] = 0.0;
    rMatrix[1][2] = 0.0;
    rMatrix[1][3] = 0.5 / rhoc;
    rMatrix[1][4] = -0.5 / rhoc;

    rMatrix[2][0] = 0.0;
    rMatrix[2][1] = 1.0 / rhoc;
    rMatrix[2][2] = 0.0;
    rMatrix[2][3] = 0.0;
    rMatrix[2][4] = 0.0;

    rMatrix[3][0] = 0.0;
    rMatrix[3][1] = 0.0;
    rMatrix[3][2] = 1.0 / rhoc;
    rMatrix[3][3] = 0.0;
    rMatrix[3][4] = 0.0;

    rMatrix[4][0] = 0.0;
    rMatrix[4][1] = 0.0;
    rMatrix[4][2] = 0.0;
    rMatrix[4][3] = 0.5;
    rMatrix[4][4] = 0.5;
  }
}

void ComputeResJacobianGiles(unsigned short nDim, CFluidModel* fluidModel, su2double pressure, su2double density,
                             const su2double* turboVel, su2double alphaInBC, su2double gammaInBC, su2double** rC,
                             su2double** rCInv) {
  su2double rhoc, cc;
  su2double dhdrhoP, dhdPRho, dsdrhoP, dsdPRho;

  fluidModel->ComputeDerivativeNRBCPrho(pressure, density);
  cc = fluidModel->GetSoundSpeed2();
  rhoc = density * sqrt(cc);

  dhdrhoP = fluidModel->GetdhdrhoP();
  dhdPRho = fluidModel->GetdhdPRho();
  dsdrhoP = fluidModel->GetdsdrhoP();
  dsdPRho = fluidModel->GetdsdPRho();

  if (nDim == 2) {
    rC[0][0] = -1 / cc * dsdrhoP;                   // a11
    rC[0][1] = 0.0;                                 // a12
    rC[0][2] = 0.5 / cc * dsdrhoP + 0.5 * dsdPRho;  // a13

    rC[1][0] = 0.0;                           // a21
    rC[1][1] = 1 / rhoc;                      // a22
    rC[1][2] = -0.5 / rhoc * tan(alphaInBC);  // a23

    rC[2][0] = -1 / cc * dhdrhoP;                                              // a31
    rC[2][1] = turboVel[1] / rhoc;                                             // a32
    rC[2][2] = 0.5 / cc * dhdrhoP + 0.5 * turboVel[0] / rhoc + 0.5 * dhdPRho;  // a33

    InvMatrix3D(rC, rCInv);
  } else {
    rC[0][0] = -1 / cc * dsdrhoP;                   // a11
    rC[0][1] = 0.0;                                 // a12
    rC[0][2] = 0.0;                                 // a13
    rC[0][3] = 0.5 / cc * dsdrhoP + 0.5 * dsdPRho;  // a14

    rC[1][0] = 0.0;                           // a21
    rC[1][1] = 1 / rhoc;                      // a22
    rC[1][2] = 0.0;                           // a23
    rC[1][3] = -0.5 / rhoc * tan(alphaInBC);  // a24

    rC[2][0] = 0.0;                           // a31
    rC[2][1] = 0.0;                           // a32
    rC[2][2] = 1 / rhoc;                      // a33
    rC[2][3] = -0.5 / rhoc * tan(gammaInBC);  // a34

    rC[3][0] = -1 / cc * dhdrhoP;                                              // a41
    rC[3][1] = turboVel[1] / rhoc;                                             // a42
    rC[3][2] = turboVel[2] / rhoc;                                             // a43
    rC[3][3] = 0.5 / cc * dhdrhoP + 0.5 * turboVel[0] / rhoc + 0.5 * dhdPRho;  // a44

    InvMatrix4D(rC, rCInv);
  }
}

void GetCharJump(unsigned short nDim, su2double soundspeed, su2double density, const su2double* deltaPrim,
                 su2double* deltaChar) {
  su2double cc, rhoc;
  cc = soundspeed * soundspeed;
  rhoc = density * soundspeed;
  if (nDim == 2) {
    deltaChar[0] = -cc * deltaPrim[0] + deltaPrim[3];
    deltaChar[1] = rhoc * deltaPrim[2];
    deltaChar[2] = rhoc * deltaPrim[1] + deltaPrim[3];
    ;
    deltaChar[3] = -rhoc * deltaPrim[1] + deltaPrim[3];
  } else {
    deltaChar[0] = -cc * deltaPrim[0] + deltaPrim[4];
    deltaChar[1] = rhoc * deltaPrim[2];
    deltaChar[2] = rhoc * deltaPrim[3];
    deltaChar[3] = rhoc * deltaPrim[1] + deltaPrim[4];
    deltaChar[4] = -rhoc * deltaPrim[1] + deltaPrim[4];
  }
}

}  // namespace CompressibleFlow
