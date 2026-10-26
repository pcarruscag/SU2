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

  dissipationIj = 1.0;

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

void CNumerics::GetInviscidProjFlux(const su2double* density, const su2double* velocity, const su2double* pressure,
                                    const su2double* enthalpy, const su2double* valNormal, su2double* projFlux) const {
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

void CNumerics::GetInviscidProjJac(const su2double* velocity, const su2double* energy, const su2double* valNormal,
                                   su2double scale, su2double** projJacTensor) const {
  const bool wasActive = AD::BeginPassive();
  unsigned short iDim, jDim;
  su2double sqvel, projVel, phi, a1, a2;

  sqvel = 0.0;
  projVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    sqvel += velocity[iDim] * velocity[iDim];
    projVel += velocity[iDim] * valNormal[iDim];
  }

  phi = 0.5 * gammaMinusOne * sqvel;
  a1 = gamma * (*energy) - phi;
  a2 = gamma - 1.0;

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
  projJacTensor[nDim + 1][nDim + 1] = scale * gamma * projVel;
  AD::EndPassive(wasActive);
}

void CNumerics::GetInviscidProjJac(const su2double* velocity, const su2double* valEnthalphy, const su2double* chi,
                                   const su2double* kappa, const su2double* valNormal, su2double scale,
                                   su2double** projJacTensor) const {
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

void CNumerics::GetPMatrix(const su2double* density, const su2double* velocity, const su2double* soundspeed,
                           const su2double* enthalpy, const su2double* chi, const su2double* kappa,
                           const su2double* valNormal, su2double** pTensor) const {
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

void CNumerics::GetPMatrixInv(su2double** invpTensor, const su2double* density, const su2double* velocity,
                              const su2double* soundspeed, const su2double* chi, const su2double* kappa,
                              const su2double* valNormal) const {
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

void CNumerics::GetinvRinvPe(su2double beta2, su2double enthalpy, su2double soundspeed, su2double density,
                             const su2double* velocity, su2double** valInvRInvPe) const {
  su2double sqvel;
  su2double factor = 1.0 / (soundspeed * soundspeed * beta2);

  if (nDim == 2) {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1];

    valInvRInvPe[0][0] = factor;
    valInvRInvPe[0][1] = 0.0;
    valInvRInvPe[0][2] = 0.0;
    valInvRInvPe[0][3] = -density / gamma;

    valInvRInvPe[1][0] = velocity[0] * factor;
    valInvRInvPe[1][1] = density;
    valInvRInvPe[1][2] = 0.0;
    valInvRInvPe[1][3] = -density * velocity[0] / gamma;

    valInvRInvPe[2][0] = velocity[1] * factor;
    valInvRInvPe[2][1] = 0;
    valInvRInvPe[2][2] = density;
    valInvRInvPe[2][3] = -density * velocity[1] / gamma;

    valInvRInvPe[3][0] = enthalpy * factor;
    valInvRInvPe[3][1] = density * velocity[0];
    valInvRInvPe[3][2] = density * velocity[1];
    valInvRInvPe[3][3] = -density * sqvel / (2.0 * gamma);
  } else {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2];

    valInvRInvPe[0][0] = factor;
    valInvRInvPe[0][1] = 0.0;
    valInvRInvPe[0][2] = 0.0;
    valInvRInvPe[0][3] = 0.0;
    valInvRInvPe[0][4] = -density / gamma;

    valInvRInvPe[1][0] = velocity[0] * factor;
    valInvRInvPe[1][1] = density;
    valInvRInvPe[1][2] = 0.0;
    valInvRInvPe[1][3] = 0.0;
    valInvRInvPe[1][4] = -density * velocity[0] / gamma;

    valInvRInvPe[2][0] = velocity[1] * factor;
    valInvRInvPe[2][1] = 0;
    valInvRInvPe[2][2] = density;
    valInvRInvPe[2][3] = 0.0;
    valInvRInvPe[2][4] = -density * velocity[1] / gamma;

    valInvRInvPe[3][0] = velocity[2] * factor;
    valInvRInvPe[3][1] = 0;
    valInvRInvPe[3][2] = 0;
    valInvRInvPe[3][3] = density;
    valInvRInvPe[3][4] = -density * velocity[2] / gamma;

    valInvRInvPe[4][0] = enthalpy * factor;
    valInvRInvPe[4][1] = density * velocity[0];
    valInvRInvPe[4][2] = density * velocity[1];
    valInvRInvPe[4][3] = density * velocity[2];
    valInvRInvPe[4][4] = -density * sqvel / (2.0 * gamma);
  }
}

void CNumerics::GetRMatrix(su2double pressure, su2double soundspeed, su2double density, const su2double* velocity,
                           su2double** rMatrix) const {
  su2double sqvel;
  // su2double factor = 1.0/(soundspeed*soundspeed*1);
  su2double gm1 = gamma - 1.0;

  if (nDim == 2) {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1];

    rMatrix[0][0] = 0.5 * gm1 * sqvel;
    rMatrix[0][1] = -velocity[0] * gm1;
    rMatrix[0][2] = -velocity[1] * gm1;
    rMatrix[0][3] = gm1;

    rMatrix[1][0] = -velocity[0] / density;
    rMatrix[1][1] = 1.0 / density;
    rMatrix[1][2] = 0.0;
    rMatrix[1][3] = 0.0;

    rMatrix[2][0] = -velocity[1] / density;
    rMatrix[2][1] = 0.0;
    rMatrix[2][2] = 1.0 / density;
    rMatrix[2][3] = 0.0;

    rMatrix[3][0] = 0.5 * gm1 * sqvel / pressure - gamma / density;
    rMatrix[3][1] = -gm1 * velocity[0] / pressure;
    rMatrix[3][2] = -gm1 * velocity[1] / pressure;
    rMatrix[3][3] = gm1 / pressure;
  } else {
    sqvel = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2];

    rMatrix[0][0] = 0.5 * gm1 * sqvel;
    rMatrix[0][1] = -velocity[0] * gm1;
    rMatrix[0][2] = -velocity[1] * gm1;
    rMatrix[0][3] = -velocity[2] * gm1;
    rMatrix[0][4] = gm1;

    rMatrix[1][0] = -velocity[0] / density;
    rMatrix[1][1] = 1.0 / density;
    rMatrix[1][2] = 0.0;
    rMatrix[1][3] = 0.0;
    rMatrix[1][4] = 0.0;

    rMatrix[2][0] = -velocity[1] / density;
    rMatrix[2][1] = 0.0;
    rMatrix[2][2] = 1.0 / density;
    rMatrix[2][3] = 0.0;
    rMatrix[2][4] = 0.0;

    rMatrix[3][0] = -velocity[2] / density;
    rMatrix[3][1] = 0.0;
    rMatrix[3][2] = 0.0;
    rMatrix[3][3] = 1.0 / density;
    rMatrix[3][4] = 0.0;

    rMatrix[4][0] = 0.5 * gm1 * sqvel / pressure - gamma / density;
    rMatrix[4][1] = -gm1 * velocity[0] / pressure;
    rMatrix[4][2] = -gm1 * velocity[1] / pressure;
    rMatrix[4][3] = -gm1 * velocity[2] / pressure;
    rMatrix[4][4] = gm1 / pressure;
  }
}

void CNumerics::GetRMatrix(su2double soundspeed, su2double density, su2double** rMatrix) const {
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

void CNumerics::GetLMatrix(su2double soundspeed, su2double density, su2double** lMatrix) const {
  su2double cc, rhoc;
  cc = soundspeed * soundspeed;
  rhoc = density * soundspeed;
  if (nDim == 2) {
    lMatrix[0][0] = -cc;
    lMatrix[0][1] = 0.0;
    lMatrix[0][2] = 0.0;
    lMatrix[0][3] = 1.0;

    lMatrix[1][0] = 0.0;
    lMatrix[1][1] = 0.0;
    lMatrix[1][2] = rhoc;
    lMatrix[1][3] = 0.0;

    lMatrix[2][0] = 0.0;
    lMatrix[2][1] = rhoc;
    lMatrix[2][2] = 0.0;
    lMatrix[2][3] = 1.0;

    lMatrix[3][0] = 0.0;
    lMatrix[3][1] = -rhoc;
    lMatrix[3][2] = 0.0;
    lMatrix[3][3] = 1.0;
  } else {
    lMatrix[0][0] = -cc;
    lMatrix[0][1] = 0.0;
    lMatrix[0][2] = 0.0;
    lMatrix[0][3] = 0.0;
    lMatrix[0][4] = 1.0;

    lMatrix[1][0] = 0.0;
    lMatrix[1][1] = 0.0;
    lMatrix[1][2] = rhoc;
    lMatrix[1][3] = 0.0;
    lMatrix[1][4] = 0.0;

    lMatrix[2][0] = 0.0;
    lMatrix[2][1] = 0.0;
    lMatrix[2][2] = 0.0;
    lMatrix[2][3] = rhoc;
    lMatrix[2][4] = 0.0;

    lMatrix[3][0] = 0.0;
    lMatrix[3][1] = rhoc;
    lMatrix[3][2] = 0.0;
    lMatrix[3][3] = 0.0;
    lMatrix[3][4] = 1.0;

    lMatrix[4][0] = 0.0;
    lMatrix[4][1] = -rhoc;
    lMatrix[4][2] = 0.0;
    lMatrix[4][3] = 0.0;
    lMatrix[4][4] = 1.0;
  }
}

void CNumerics::ComputeResJacobianGiles(CFluidModel* fluidModel, su2double pressure, su2double density,
                                        const su2double* turboVel, su2double alphaInBC, su2double gammaInBC,
                                        su2double** rC, su2double** rCInv) {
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

void CNumerics::InvMatrix3D(su2double** matrix, su2double** invMatrix) {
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

void CNumerics::InvMatrix4D(su2double** matrix, su2double** invMatrix) {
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

void CNumerics::GetCharJump(su2double soundspeed, su2double density, const su2double* deltaPrim,
                            su2double* deltaChar) const {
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

void CNumerics::GetPrecondJacobian(su2double beta2, su2double rHat, su2double sHat, su2double tHat, su2double rB2a2,
                                   const su2double* lambda, const su2double* valNormal, su2double** absPeJac) const {
  su2double lam1, lam2, lam3, lam4;
  lam1 = lambda[0];
  lam2 = lambda[1];
  lam3 = lambda[2];
  lam4 = lambda[3];

  if (nDim == 2) {
    absPeJac[0][0] = lam3 * sHat / (2.0 * tHat) - lam4 * rHat / (2.0 * tHat);
    absPeJac[0][1] = -lam3 * rB2a2 * valNormal[0] / (2.0 * tHat) + lam4 * rB2a2 * valNormal[0] / (2.0 * tHat);
    absPeJac[0][2] = -lam3 * rB2a2 * valNormal[1] / (2.0 * tHat) + lam4 * rB2a2 * valNormal[1] / (2.0 * tHat);
    absPeJac[0][3] = 0.0;

    absPeJac[1][0] = rHat * valNormal[0] * lam3 * sHat / (2.0 * tHat * rB2a2) +
                     sHat * valNormal[0] * lam4 * (-rHat) / (2.0 * tHat * rB2a2);
    absPeJac[1][1] = lam2 * (valNormal[1] * valNormal[1]) - lam3 * rHat * valNormal[0] * valNormal[0] / (2.0 * tHat) +
                     lam4 * sHat * valNormal[0] * valNormal[0] / (2.0 * tHat);
    absPeJac[1][2] = -lam2 * valNormal[0] * valNormal[1] - lam3 * rHat * valNormal[0] * valNormal[1] / (2.0 * tHat) +
                     lam4 * sHat * valNormal[0] * valNormal[1] / (2.0 * tHat);
    absPeJac[1][3] = 0.0;

    absPeJac[2][0] = lam3 * rHat * valNormal[1] * sHat / (2.0 * tHat * rB2a2) -
                     sHat * valNormal[1] * lam4 * rHat / (2.0 * tHat * rB2a2);
    absPeJac[2][1] = -valNormal[0] * valNormal[1] * lam2 - rHat * valNormal[1] * valNormal[0] * lam3 / (2.0 * tHat) +
                     sHat * valNormal[0] * valNormal[1] * lam4 / (2.0 * tHat);
    absPeJac[2][2] = valNormal[0] * valNormal[0] * lam2 - rHat * valNormal[1] * valNormal[1] * lam3 / (2.0 * tHat) +
                     sHat * valNormal[1] * valNormal[1] * lam4 / (2.0 * tHat);
    absPeJac[2][3] = 0.0;

    absPeJac[3][0] = 0.0;
    absPeJac[3][1] = 0.0;
    absPeJac[3][2] = 0.0;
    absPeJac[3][3] = lam1;

  } else {
    su2double lam5 = lambda[4];

    absPeJac[0][0] = lam4 * sHat / (2.0 * tHat) - lam5 * rHat / (2.0 * tHat);
    absPeJac[0][1] = -lam4 * rB2a2 * valNormal[0] / (2.0 * tHat) + lam5 * rB2a2 * valNormal[0] / (2.0 * tHat);
    absPeJac[0][2] = -lam4 * rB2a2 * valNormal[1] / (2.0 * tHat) + lam5 * rB2a2 * valNormal[1] / (2.0 * tHat);
    absPeJac[0][3] = -lam4 * rB2a2 * valNormal[2] / (2.0 * tHat) + lam5 * rB2a2 * valNormal[2] / (2.0 * tHat);
    absPeJac[0][4] = 0.0;

    absPeJac[1][0] = rHat * valNormal[0] * lam4 * sHat / (2.0 * tHat * rB2a2) +
                     sHat * valNormal[0] * lam5 * (-rHat) / (2.0 * tHat * rB2a2);
    absPeJac[1][1] = lam2 * (valNormal[2] * valNormal[2] + valNormal[1] * valNormal[1]) -
                     lam4 * rHat * valNormal[0] * valNormal[0] / (2.0 * tHat) +
                     lam5 * sHat * valNormal[0] * valNormal[0] / (2.0 * tHat);
    absPeJac[1][2] = -lam2 * valNormal[0] * valNormal[1] - lam4 * rHat * valNormal[0] * valNormal[1] / (2.0 * tHat) +
                     lam5 * sHat * valNormal[0] * valNormal[1] / (2.0 * tHat);
    absPeJac[1][3] = -lam2 * valNormal[0] * valNormal[2] - lam4 * rHat * valNormal[0] * valNormal[2] / (2.0 * tHat) +
                     lam5 * sHat * valNormal[0] * valNormal[2] / (2.0 * tHat);
    absPeJac[1][4] = 0.0;

    absPeJac[2][0] = lam4 * rHat * valNormal[1] * sHat / (2.0 * tHat * rB2a2) -
                     sHat * valNormal[1] * lam5 * rHat / (2.0 * tHat * rB2a2);
    absPeJac[2][1] = -valNormal[0] * valNormal[1] * lam2 - rHat * valNormal[1] * valNormal[0] * lam4 / (2.0 * tHat) +
                     sHat * valNormal[0] * valNormal[1] * lam5 / (2.0 * tHat);
    absPeJac[2][2] = valNormal[0] * valNormal[0] * lam2 + valNormal[2] * valNormal[2] * lam3 -
                     rHat * valNormal[1] * valNormal[1] * lam4 / (2.0 * tHat) +
                     sHat * valNormal[1] * valNormal[1] * lam5 / (2.0 * tHat);
    absPeJac[2][3] = -valNormal[2] * valNormal[1] * lam2 - rHat * valNormal[2] * valNormal[1] * lam4 / (2.0 * tHat) +
                     sHat * lam5 * valNormal[1] * valNormal[2] / (2.0 * tHat);
    absPeJac[2][4] = 0.0;

    absPeJac[3][0] = rHat * sHat * valNormal[2] * lam4 / (2.0 * tHat * rB2a2) -
                     rHat * sHat * valNormal[2] * lam5 / (2.0 * tHat * rB2a2);
    absPeJac[3][1] = -valNormal[0] * valNormal[2] * lam3 - lam4 * valNormal[0] * valNormal[2] * rHat / (2.0 * tHat) +
                     lam5 * valNormal[0] * valNormal[2] * sHat / (2.0 * tHat);
    absPeJac[3][2] = -valNormal[1] * valNormal[2] * lam3 - lam4 * valNormal[1] * valNormal[2] * rHat / (2.0 * tHat) +
                     lam5 * valNormal[1] * valNormal[2] * sHat / (2.0 * tHat);
    absPeJac[3][3] = (valNormal[1] * valNormal[1] + valNormal[0] * valNormal[0]) * lam3 -
                     lam4 * valNormal[2] * valNormal[2] * rHat / (2.0 * tHat) +
                     lam5 * valNormal[2] * valNormal[2] * sHat / (2.0 * tHat);
    absPeJac[3][4] = 0.0;

    absPeJac[4][0] = 0.0;
    absPeJac[4][1] = 0.0;
    absPeJac[4][2] = 0.0;
    absPeJac[4][3] = 0.0;
    absPeJac[4][4] = lam1;
  }
}

void CNumerics::GetJacInviscidLambdaFabs(const su2double* velocity, su2double soundspeed, const su2double* valNormal,
                                         su2double* lambdaVector) const {
  su2double projVelocity = 0;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) projVelocity += velocity[iDim] * valNormal[iDim];

  if (nDim == 3) {
    lambdaVector[0] = fabs(projVelocity);
    lambdaVector[1] = fabs(projVelocity);
    lambdaVector[2] = fabs(projVelocity);
    lambdaVector[3] = fabs(projVelocity + soundspeed);
    lambdaVector[4] = fabs(projVelocity - soundspeed);
  } else {
    lambdaVector[0] = fabs(projVelocity);
    lambdaVector[1] = fabs(projVelocity);
    lambdaVector[2] = fabs(projVelocity + soundspeed);
    lambdaVector[3] = fabs(projVelocity - soundspeed);
  }
}

void CNumerics::GetAdjViscousFluxJac(su2double valPressureI, su2double valPressureJ, su2double valDensityI,
                                     su2double valDensityJ, su2double viscDensI, su2double viscDensJ,
                                     const su2double* velocityI, const su2double* velocityJ, su2double sqVelI,
                                     su2double sqVelJ, su2double xiDensI, su2double xiDensJ, su2double** meanGradPhi,
                                     const su2double* meanGradPsiE, su2double dPhiEDn, const su2double* valNormal,
                                     const su2double* edgeVector, su2double distIj2, su2double* residualI,
                                     su2double* residualJ, su2double** jacobianIi, su2double** jacobianIj,
                                     su2double** jacobianJi, su2double** jacobianJj, bool implicit) const {
  su2double sigmaXx, sigmaYy, sigmaZz, sigmaXy, sigmaXz, sigmaYz, sigmaXx5, sigmaYy5, sigmaZz5, sigmaXy5, sigmaXz5,
      sigmaYz5, sigma5, etaXx, etaYy, etaZz, etaXy, etaXz, etaYz;
  su2double dSigmaxxPhi1, dSigmayyPhi1, dSigmazzPhi1, dSigmaxyPhi1, dSigmaxzPhi1, dSigmayzPhi1;
  su2double dSigmaxxPhi2, dSigmayyPhi2, dSigmazzPhi2, dSigmaxyPhi2, dSigmaxzPhi2, dSigmayzPhi2;
  su2double dSigmaxxPhi3, dSigmayyPhi3, dSigmazzPhi3, dSigmaxyPhi3, dSigmaxzPhi3, dSigmayzPhi3;
  su2double dSigma5Psi5;
  unsigned short iVar, jVar;

  if (nDim == 3) {
    /*--- Residual at iPoint ---*/

    sigmaXx = viscDensI * (FOUR3 * meanGradPhi[0][0] - TWO3 * meanGradPhi[1][1] - TWO3 * meanGradPhi[2][2]);
    sigmaYy = viscDensI * (-TWO3 * meanGradPhi[0][0] + FOUR3 * meanGradPhi[1][1] - TWO3 * meanGradPhi[2][2]);
    sigmaZz = viscDensI * (-TWO3 * meanGradPhi[0][0] - TWO3 * meanGradPhi[1][1] + FOUR3 * meanGradPhi[2][2]);
    sigmaXy = viscDensI * (meanGradPhi[1][0] + meanGradPhi[0][1]);
    sigmaXz = viscDensI * (meanGradPhi[2][0] + meanGradPhi[0][2]);
    sigmaYz = viscDensI * (meanGradPhi[2][1] + meanGradPhi[1][2]);
    sigmaXx5 = viscDensI * (FOUR3 * velocityI[0] * meanGradPsiE[0] - TWO3 * velocityI[1] * meanGradPsiE[1] -
                            TWO3 * velocityI[2] * meanGradPsiE[2]);
    sigmaYy5 = viscDensI * (-TWO3 * velocityI[0] * meanGradPsiE[0] + FOUR3 * velocityI[1] * meanGradPsiE[1] -
                            TWO3 * velocityI[2] * meanGradPsiE[2]);
    sigmaZz5 = viscDensI * (-TWO3 * velocityI[0] * meanGradPsiE[0] - TWO3 * velocityI[1] * meanGradPsiE[1] +
                            FOUR3 * velocityI[2] * meanGradPsiE[2]);
    sigmaXy5 = viscDensI * (velocityI[0] * meanGradPsiE[1] + velocityI[1] * meanGradPsiE[0]);
    sigmaXz5 = viscDensI * (velocityI[0] * meanGradPsiE[2] + velocityI[2] * meanGradPsiE[0]);
    sigmaYz5 = viscDensI * (velocityI[1] * meanGradPsiE[2] + velocityI[2] * meanGradPsiE[1]);
    sigma5 = xiDensI * dPhiEDn;
    etaXx = sigmaXx + sigmaXx5;
    etaYy = sigmaYy + sigmaYy5;
    etaZz = sigmaZz + sigmaZz5;
    etaXy = sigmaXy + sigmaXy5;
    etaXz = sigmaXz + sigmaXz5;
    etaYz = sigmaYz + sigmaYz5;

    residualI[0] =
        -(velocityI[0] * valNormal[0] * etaXx + velocityI[1] * valNormal[1] * etaYy +
          velocityI[2] * valNormal[2] * etaZz + (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * etaXy +
          (velocityI[0] * valNormal[2] + velocityI[2] * valNormal[0]) * etaXz +
          (velocityI[2] * valNormal[1] + velocityI[1] * valNormal[2]) * etaYz -
          (sqVelI - valPressureI / (valDensityI * gammaMinusOne)) * sigma5);

    residualI[1] = (etaXx * valNormal[0] + etaXy * valNormal[1] + etaXz * valNormal[2] - velocityI[0] * sigma5);
    residualI[2] = (etaXy * valNormal[0] + etaYy * valNormal[1] + etaYz * valNormal[2] - velocityI[1] * sigma5);
    residualI[3] = (etaXz * valNormal[0] + etaYz * valNormal[1] + etaZz * valNormal[2] - velocityI[2] * sigma5);
    residualI[4] = (sigma5);

    /*--- Computation of the Jacobians at Point i---*/

    if (implicit) {
      dSigmaxxPhi1 = -FOUR3 * viscDensI * edgeVector[0] / distIj2;
      dSigmaxxPhi2 = TWO3 * viscDensI * edgeVector[1] / distIj2;
      dSigmaxxPhi3 = TWO3 * viscDensI * edgeVector[2] / distIj2;
      dSigmayyPhi1 = TWO3 * viscDensI * edgeVector[0] / distIj2;
      dSigmayyPhi2 = -FOUR3 * viscDensI * edgeVector[1] / distIj2;
      dSigmayyPhi3 = TWO3 * viscDensI * edgeVector[2] / distIj2;
      dSigmazzPhi1 = TWO3 * viscDensI * edgeVector[0] / distIj2;
      dSigmazzPhi2 = TWO3 * viscDensI * edgeVector[1] / distIj2;
      dSigmazzPhi3 = -FOUR3 * viscDensI * edgeVector[2] / distIj2;
      dSigmaxyPhi1 = -viscDensI * edgeVector[1] / distIj2;
      dSigmaxyPhi2 = -viscDensI * edgeVector[0] / distIj2;
      dSigmaxyPhi3 = 0;
      dSigmaxzPhi1 = -viscDensI * edgeVector[2] / distIj2;
      dSigmaxzPhi2 = 0;
      dSigmaxzPhi3 = -viscDensI * edgeVector[0] / distIj2;
      dSigmayzPhi1 = 0;
      dSigmayzPhi2 = -viscDensI * edgeVector[2] / distIj2;
      dSigmayzPhi3 = -viscDensI * edgeVector[1] / distIj2;

      //      dSigmaxx5_psi5 = -viscDensI * ( FOUR3*velocityI[0]*edgeVector[0] -  TWO3*velocityI[1]*edgeVector[1] -
      //      TWO3*velocityI[2]*edgeVector[2])/distIj2; dSigmayy5_psi5 = -viscDensI * (- TWO3*velocityI[0]*edgeVector[0]
      //      + FOUR3*velocityI[1]*edgeVector[1] -  TWO3*velocityI[2]*edgeVector[2])/distIj2; dSigmazz5_psi5 =
      //      -viscDensI * (- TWO3*velocityI[0]*edgeVector[0] -  TWO3*velocityI[1]*edgeVector[1] +
      //      FOUR3*velocityI[2]*edgeVector[2])/distIj2; dSigmaxy5_psi5 = -viscDensI * ( velocityI[0]*edgeVector[1] +
      //      velocityI[1]*edgeVector[0] )/distIj2; dSigmaxz5_psi5 = -viscDensI * ( velocityI[0]*edgeVector[2] +
      //      velocityI[2]*edgeVector[0] )/distIj2; dSigmayz5_psi5 = -viscDensI * ( velocityI[1]*edgeVector[2] +
      //      velocityI[2]*edgeVector[1] )/distIj2;
      dSigma5Psi5 = -xiDensI *
                    (edgeVector[0] * valNormal[0] + edgeVector[1] * valNormal[1] + edgeVector[2] * valNormal[2]) /
                    distIj2;

      jacobianIi[0][0] = 0;
      jacobianIi[0][1] = -(velocityI[0] * valNormal[0] * dSigmaxxPhi1 + velocityI[1] * valNormal[1] * dSigmayyPhi1 +
                           velocityI[2] * valNormal[2] * dSigmazzPhi1 +
                           (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * dSigmaxyPhi1 +
                           (velocityI[0] * valNormal[2] + velocityI[2] * valNormal[0]) * dSigmaxzPhi1 +
                           (velocityI[2] * valNormal[1] + velocityI[1] * valNormal[2]) * dSigmayzPhi1);
      jacobianIi[0][2] = -(velocityI[0] * valNormal[0] * dSigmaxxPhi2 + velocityI[1] * valNormal[1] * dSigmayyPhi2 +
                           velocityI[2] * valNormal[2] * dSigmazzPhi2 +
                           (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * dSigmaxyPhi2 +
                           (velocityI[0] * valNormal[2] + velocityI[2] * valNormal[0]) * dSigmaxzPhi2 +
                           (velocityI[2] * valNormal[1] + velocityI[1] * valNormal[2]) * dSigmayzPhi2);
      jacobianIi[0][3] = -(velocityI[0] * valNormal[0] * dSigmaxxPhi3 + velocityI[1] * valNormal[1] * dSigmayyPhi3 +
                           velocityI[2] * valNormal[2] * dSigmazzPhi3 +
                           (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * dSigmaxyPhi3 +
                           (velocityI[0] * valNormal[2] + velocityI[2] * valNormal[0]) * dSigmaxzPhi3 +
                           (velocityI[2] * valNormal[1] + velocityI[1] * valNormal[2]) * dSigmayzPhi3);
      jacobianIi[0][4] = (sqVelI - valPressureI / (valDensityI * gammaMinusOne)) * dSigma5Psi5;

      jacobianIi[1][0] = 0;
      jacobianIi[1][1] = valNormal[0] * dSigmaxxPhi1 + valNormal[1] * dSigmaxyPhi1 + valNormal[2] * dSigmaxzPhi1;
      jacobianIi[1][2] = valNormal[0] * dSigmaxxPhi2 + valNormal[1] * dSigmaxyPhi2 + valNormal[2] * dSigmaxzPhi2;
      jacobianIi[1][3] = valNormal[0] * dSigmaxxPhi3 + valNormal[1] * dSigmaxyPhi3 + valNormal[2] * dSigmaxzPhi3;
      jacobianIi[1][4] = -velocityI[0] * dSigma5Psi5;

      jacobianIi[2][0] = 0;
      jacobianIi[2][1] = valNormal[0] * dSigmaxyPhi1 + valNormal[1] * dSigmayyPhi1 + valNormal[2] * dSigmayzPhi1;
      jacobianIi[2][2] = valNormal[0] * dSigmaxyPhi2 + valNormal[1] * dSigmayyPhi2 + valNormal[2] * dSigmayzPhi2;
      jacobianIi[2][3] = valNormal[0] * dSigmaxyPhi3 + valNormal[1] * dSigmayyPhi3 + valNormal[2] * dSigmayzPhi3;
      jacobianIi[2][4] = -velocityI[1] * dSigma5Psi5;

      jacobianIi[3][0] = 0;
      jacobianIi[3][1] = valNormal[0] * dSigmaxzPhi1 + valNormal[1] * dSigmayzPhi1 + valNormal[2] * dSigmazzPhi1;
      jacobianIi[3][2] = valNormal[0] * dSigmaxzPhi2 + valNormal[1] * dSigmayzPhi2 + valNormal[2] * dSigmazzPhi2;
      jacobianIi[3][3] = valNormal[0] * dSigmaxzPhi3 + valNormal[1] * dSigmayzPhi3 + valNormal[2] * dSigmazzPhi3;
      jacobianIi[3][4] = -velocityI[2] * dSigma5Psi5;

      jacobianIi[4][0] = 0;
      jacobianIi[4][1] = 0;
      jacobianIi[4][2] = 0;
      jacobianIi[4][3] = 0;
      jacobianIi[4][4] = dSigma5Psi5;

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++) jacobianIj[iVar][jVar] = -jacobianIi[iVar][jVar];
    }

    /*--- Residual at jPoint ---*/

    sigmaXx = viscDensJ * (FOUR3 * meanGradPhi[0][0] - TWO3 * meanGradPhi[1][1] - TWO3 * meanGradPhi[2][2]);
    sigmaYy = viscDensJ * (-TWO3 * meanGradPhi[0][0] + FOUR3 * meanGradPhi[1][1] - TWO3 * meanGradPhi[2][2]);
    sigmaZz = viscDensJ * (-TWO3 * meanGradPhi[0][0] - TWO3 * meanGradPhi[1][1] + FOUR3 * meanGradPhi[2][2]);
    sigmaXy = viscDensJ * (meanGradPhi[1][0] + meanGradPhi[0][1]);
    sigmaXz = viscDensJ * (meanGradPhi[2][0] + meanGradPhi[0][2]);
    sigmaYz = viscDensJ * (meanGradPhi[2][1] + meanGradPhi[1][2]);
    sigmaXx5 = viscDensJ * (FOUR3 * velocityJ[0] * meanGradPsiE[0] - TWO3 * velocityJ[1] * meanGradPsiE[1] -
                            TWO3 * velocityJ[2] * meanGradPsiE[2]);
    sigmaYy5 = viscDensJ * (-TWO3 * velocityJ[0] * meanGradPsiE[0] + FOUR3 * velocityJ[1] * meanGradPsiE[1] -
                            TWO3 * velocityJ[2] * meanGradPsiE[2]);
    sigmaZz5 = viscDensJ * (-TWO3 * velocityJ[0] * meanGradPsiE[0] - TWO3 * velocityJ[1] * meanGradPsiE[1] +
                            FOUR3 * velocityJ[2] * meanGradPsiE[2]);
    sigmaXy5 = viscDensJ * (velocityJ[0] * meanGradPsiE[1] + velocityJ[1] * meanGradPsiE[0]);
    sigmaXz5 = viscDensJ * (velocityJ[0] * meanGradPsiE[2] + velocityJ[2] * meanGradPsiE[0]);
    sigmaYz5 = viscDensJ * (velocityJ[1] * meanGradPsiE[2] + velocityJ[2] * meanGradPsiE[1]);
    sigma5 = xiDensJ * dPhiEDn;
    etaXx = sigmaXx + sigmaXx5;
    etaYy = sigmaYy + sigmaYy5;
    etaZz = sigmaZz + sigmaZz5;
    etaXy = sigmaXy + sigmaXy5;
    etaXz = sigmaXz + sigmaXz5;
    etaYz = sigmaYz + sigmaYz5;

    residualJ[0] =
        -(velocityJ[0] * valNormal[0] * etaXx + velocityJ[1] * valNormal[1] * etaYy +
          velocityJ[2] * valNormal[2] * etaZz + (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * etaXy +
          (velocityJ[0] * valNormal[2] + velocityJ[2] * valNormal[0]) * etaXz +
          (velocityJ[2] * valNormal[1] + velocityJ[1] * valNormal[2]) * etaYz -
          (sqVelJ - valPressureJ / (valDensityJ * gammaMinusOne)) * sigma5);
    residualJ[1] = (etaXx * valNormal[0] + etaXy * valNormal[1] + etaXz * valNormal[2] - velocityJ[0] * sigma5);
    residualJ[2] = (etaXy * valNormal[0] + etaYy * valNormal[1] + etaYz * valNormal[2] - velocityJ[1] * sigma5);
    residualJ[3] = (etaXz * valNormal[0] + etaYz * valNormal[1] + etaZz * valNormal[2] - velocityJ[2] * sigma5);
    residualJ[4] = (sigma5);

    /*--- Computation of the Jacobians at Point j---*/

    if (implicit) {
      dSigmaxxPhi1 = FOUR3 * viscDensJ * edgeVector[0] / distIj2;
      dSigmaxxPhi2 = -TWO3 * viscDensJ * edgeVector[1] / distIj2;
      dSigmaxxPhi3 = -TWO3 * viscDensJ * edgeVector[2] / distIj2;
      dSigmayyPhi1 = -TWO3 * viscDensJ * edgeVector[0] / distIj2;
      dSigmayyPhi2 = FOUR3 * viscDensJ * edgeVector[1] / distIj2;
      dSigmayyPhi3 = -TWO3 * viscDensJ * edgeVector[2] / distIj2;
      dSigmazzPhi1 = -TWO3 * viscDensJ * edgeVector[0] / distIj2;
      dSigmazzPhi2 = -TWO3 * viscDensJ * edgeVector[1] / distIj2;
      dSigmazzPhi3 = FOUR3 * viscDensJ * edgeVector[2] / distIj2;
      dSigmaxyPhi1 = viscDensJ * edgeVector[1] / distIj2;
      dSigmaxyPhi2 = viscDensJ * edgeVector[0] / distIj2;
      dSigmaxyPhi3 = 0;
      dSigmaxzPhi1 = viscDensJ * edgeVector[2] / distIj2;
      dSigmaxzPhi2 = 0;
      dSigmaxzPhi3 = viscDensJ * edgeVector[0] / distIj2;
      dSigmayzPhi1 = 0;
      dSigmayzPhi2 = viscDensJ * edgeVector[2] / distIj2;
      dSigmayzPhi3 = viscDensJ * edgeVector[1] / distIj2;

      //      dSigmaxx5_psi5 = viscDensJ * ( FOUR3*velocityJ[0]*edgeVector[0] -  TWO3*velocityJ[1]*edgeVector[1] -
      //      TWO3*velocityJ[2]*edgeVector[2])/distIj2; dSigmayy5_psi5 = viscDensJ * (- TWO3*velocityJ[0]*edgeVector[0]
      //      + FOUR3*velocityJ[1]*edgeVector[1] -  TWO3*velocityJ[2]*edgeVector[2])/distIj2; dSigmazz5_psi5 = viscDensJ
      //      * (- TWO3*velocityJ[0]*edgeVector[0] -  TWO3*velocityJ[1]*edgeVector[1] +
      //      FOUR3*velocityJ[2]*edgeVector[2])/distIj2; dSigmaxy5_psi5 = viscDensJ * ( velocityJ[0]*edgeVector[1] +
      //      velocityJ[1]*edgeVector[0] )/distIj2; dSigmaxz5_psi5 = viscDensJ * ( velocityJ[0]*edgeVector[2] +
      //      velocityJ[2]*edgeVector[0] )/distIj2; dSigmayz5_psi5 = viscDensJ * ( velocityJ[1]*edgeVector[2] +
      //      velocityJ[2]*edgeVector[1] )/distIj2;
      dSigma5Psi5 = xiDensJ *
                    (edgeVector[0] * valNormal[0] + edgeVector[1] * valNormal[1] + edgeVector[2] * valNormal[2]) /
                    distIj2;

      jacobianJj[0][0] = 0;
      jacobianJj[0][1] = -(velocityJ[0] * valNormal[0] * dSigmaxxPhi1 + velocityJ[1] * valNormal[1] * dSigmayyPhi1 +
                           velocityJ[2] * valNormal[2] * dSigmazzPhi1 +
                           (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * dSigmaxyPhi1 +
                           (velocityJ[0] * valNormal[2] + velocityJ[2] * valNormal[0]) * dSigmaxzPhi1 +
                           (velocityJ[2] * valNormal[1] + velocityJ[1] * valNormal[2]) * dSigmayzPhi1);
      jacobianJj[0][2] = -(velocityJ[0] * valNormal[0] * dSigmaxxPhi2 + velocityJ[1] * valNormal[1] * dSigmayyPhi2 +
                           velocityJ[2] * valNormal[2] * dSigmazzPhi2 +
                           (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * dSigmaxyPhi2 +
                           (velocityJ[0] * valNormal[2] + velocityJ[2] * valNormal[0]) * dSigmaxzPhi2 +
                           (velocityJ[2] * valNormal[1] + velocityJ[1] * valNormal[2]) * dSigmayzPhi2);
      jacobianJj[0][3] = -(velocityJ[0] * valNormal[0] * dSigmaxxPhi3 + velocityJ[1] * valNormal[1] * dSigmayyPhi3 +
                           velocityJ[2] * valNormal[2] * dSigmazzPhi3 +
                           (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * dSigmaxyPhi3 +
                           (velocityJ[0] * valNormal[2] + velocityJ[2] * valNormal[0]) * dSigmaxzPhi3 +
                           (velocityJ[2] * valNormal[1] + velocityJ[1] * valNormal[2]) * dSigmayzPhi3);
      jacobianJj[0][4] = (sqVelJ - valPressureJ / (valDensityJ * gammaMinusOne)) * dSigma5Psi5;

      jacobianJj[1][0] = 0;
      jacobianJj[1][1] = valNormal[0] * dSigmaxxPhi1 + valNormal[1] * dSigmaxyPhi1 + valNormal[2] * dSigmaxzPhi1;
      jacobianJj[1][2] = valNormal[0] * dSigmaxxPhi2 + valNormal[1] * dSigmaxyPhi2 + valNormal[2] * dSigmaxzPhi2;
      jacobianJj[1][3] = valNormal[0] * dSigmaxxPhi3 + valNormal[1] * dSigmaxyPhi3 + valNormal[2] * dSigmaxzPhi3;
      jacobianJj[1][4] = -velocityJ[0] * dSigma5Psi5;

      jacobianJj[2][0] = 0;
      jacobianJj[2][1] = valNormal[0] * dSigmaxyPhi1 + valNormal[1] * dSigmayyPhi1 + valNormal[2] * dSigmayzPhi1;
      jacobianJj[2][2] = valNormal[0] * dSigmaxyPhi2 + valNormal[1] * dSigmayyPhi2 + valNormal[2] * dSigmayzPhi2;
      jacobianJj[2][3] = valNormal[0] * dSigmaxyPhi3 + valNormal[1] * dSigmayyPhi3 + valNormal[2] * dSigmayzPhi3;
      jacobianJj[2][4] = -velocityJ[1] * dSigma5Psi5;

      jacobianJj[3][0] = 0;
      jacobianJj[3][1] = valNormal[0] * dSigmaxzPhi1 + valNormal[1] * dSigmayzPhi1 + valNormal[2] * dSigmazzPhi1;
      jacobianJj[3][2] = valNormal[0] * dSigmaxzPhi2 + valNormal[1] * dSigmayzPhi2 + valNormal[2] * dSigmazzPhi2;
      jacobianJj[3][3] = valNormal[0] * dSigmaxzPhi3 + valNormal[1] * dSigmayzPhi3 + valNormal[2] * dSigmazzPhi3;
      jacobianJj[3][4] = -velocityJ[2] * dSigma5Psi5;

      jacobianJj[4][0] = 0;
      jacobianJj[4][1] = 0;
      jacobianJj[4][2] = 0;
      jacobianJj[4][3] = 0;
      jacobianJj[4][4] = dSigma5Psi5;

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++) jacobianJi[iVar][jVar] = -jacobianJj[iVar][jVar];
    }

  } else if (nDim == 2) {
    /*--- Residual at iPoint ---*/

    sigmaXx = viscDensI * (FOUR3 * meanGradPhi[0][0] - TWO3 * meanGradPhi[1][1]);
    sigmaYy = viscDensI * (-TWO3 * meanGradPhi[0][0] + FOUR3 * meanGradPhi[1][1]);
    sigmaXy = viscDensI * (meanGradPhi[1][0] + meanGradPhi[0][1]);
    sigmaXx5 = viscDensI * (FOUR3 * velocityI[0] * meanGradPsiE[0] - TWO3 * velocityI[1] * meanGradPsiE[1]);
    sigmaYy5 = viscDensI * (-TWO3 * velocityI[0] * meanGradPsiE[0] + FOUR3 * velocityI[1] * meanGradPsiE[1]);
    sigmaXy5 = viscDensI * (velocityI[0] * meanGradPsiE[1] + velocityI[1] * meanGradPsiE[0]);
    sigma5 = xiDensI * dPhiEDn;
    etaXx = sigmaXx + sigmaXx5;
    etaYy = sigmaYy + sigmaYy5;
    etaXy = sigmaXy + sigmaXy5;

    residualI[0] = -(velocityI[0] * valNormal[0] * etaXx + velocityI[1] * valNormal[1] * etaYy +
                     (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * etaXy -
                     (sqVelI - valPressureI / (valDensityI * gammaMinusOne)) * sigma5);
    residualI[1] = (etaXx * valNormal[0] + etaXy * valNormal[1] - velocityI[0] * sigma5);
    residualI[2] = (etaXy * valNormal[0] + etaYy * valNormal[1] - velocityI[1] * sigma5);
    residualI[3] = (sigma5);

    /*--- Computation of the Jacobians at Point i---*/

    if (implicit) {
      dSigmaxxPhi1 = -FOUR3 * viscDensI * edgeVector[0] / distIj2;
      dSigmaxxPhi2 = TWO3 * viscDensI * edgeVector[1] / distIj2;
      dSigmayyPhi1 = TWO3 * viscDensI * edgeVector[0] / distIj2;
      dSigmayyPhi2 = -FOUR3 * viscDensI * edgeVector[1] / distIj2;
      dSigmaxyPhi1 = -viscDensI * edgeVector[1] / distIj2;
      dSigmaxyPhi2 = -viscDensI * edgeVector[0] / distIj2;

      //      dSigmaxx5_psi5 = -viscDensI * ( FOUR3*velocityI[0]*edgeVector[0] -  TWO3*velocityI[1]*edgeVector[1]
      //      )/distIj2; dSigmayy5_psi5 = -viscDensI * (- TWO3*velocityI[0]*edgeVector[0] +
      //      FOUR3*velocityI[1]*edgeVector[1] )/distIj2; dSigmaxy5_psi5 = -viscDensI * ( velocityI[0]*edgeVector[1] +
      //      velocityI[1]*edgeVector[0] )/distIj2;
      dSigma5Psi5 = -xiDensI * (edgeVector[0] * valNormal[0] + edgeVector[1] * valNormal[1]) / distIj2;

      jacobianIi[0][0] = 0;

      jacobianIi[0][1] = -(velocityI[0] * valNormal[0] * dSigmaxxPhi1 + velocityI[1] * valNormal[1] * dSigmayyPhi1 +
                           (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * dSigmaxyPhi1);
      jacobianIi[0][2] = -(velocityI[0] * valNormal[0] * dSigmaxxPhi2 + velocityI[1] * valNormal[1] * dSigmayyPhi2 +
                           (velocityI[0] * valNormal[1] + velocityI[1] * valNormal[0]) * dSigmaxyPhi2);
      jacobianIi[0][3] = (sqVelI - valPressureI / (valDensityI * gammaMinusOne)) * dSigma5Psi5;

      jacobianIi[1][0] = 0;
      jacobianIi[1][1] = valNormal[0] * dSigmaxxPhi1 + valNormal[1] * dSigmaxyPhi1;
      jacobianIi[1][2] = valNormal[0] * dSigmaxxPhi2 + valNormal[1] * dSigmaxyPhi2;
      jacobianIi[1][3] = -velocityI[0] * dSigma5Psi5;

      jacobianIi[2][0] = 0;
      jacobianIi[2][1] = valNormal[0] * dSigmaxyPhi1 + valNormal[1] * dSigmayyPhi1;
      jacobianIi[2][2] = valNormal[0] * dSigmaxyPhi2 + valNormal[1] * dSigmayyPhi2;
      jacobianIi[2][3] = -velocityI[1] * dSigma5Psi5;

      jacobianIi[3][0] = 0;
      jacobianIi[3][1] = 0;
      jacobianIi[3][2] = 0;
      jacobianIi[3][3] = dSigma5Psi5;

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++) jacobianIj[iVar][jVar] = -jacobianIi[iVar][jVar];
    }

    /*--- Residual at jPoint ---*/
    sigmaXx = viscDensJ * (FOUR3 * meanGradPhi[0][0] - TWO3 * meanGradPhi[1][1]);
    sigmaYy = viscDensJ * (-TWO3 * meanGradPhi[0][0] + FOUR3 * meanGradPhi[1][1]);
    sigmaXy = viscDensJ * (meanGradPhi[1][0] + meanGradPhi[0][1]);
    sigmaXx5 = viscDensJ * (FOUR3 * velocityJ[0] * meanGradPsiE[0] - TWO3 * velocityJ[1] * meanGradPsiE[1]);
    sigmaYy5 = viscDensJ * (-TWO3 * velocityJ[0] * meanGradPsiE[0] + FOUR3 * velocityJ[1] * meanGradPsiE[1]);
    sigmaXy5 = viscDensJ * (velocityJ[0] * meanGradPsiE[1] + velocityJ[1] * meanGradPsiE[0]);
    sigma5 = xiDensJ * dPhiEDn;
    etaXx = sigmaXx + sigmaXx5;
    etaYy = sigmaYy + sigmaYy5;
    etaXy = sigmaXy + sigmaXy5;

    residualJ[0] = -(velocityJ[0] * valNormal[0] * etaXx + velocityJ[1] * valNormal[1] * etaYy +
                     (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * etaXy -
                     (sqVelJ - valPressureJ / (valDensityJ * gammaMinusOne)) * sigma5);
    residualJ[1] = (etaXx * valNormal[0] + etaXy * valNormal[1] - velocityJ[0] * sigma5);
    residualJ[2] = (etaXy * valNormal[0] + etaYy * valNormal[1] - velocityJ[1] * sigma5);
    residualJ[3] = (sigma5);

    /*--- Computation of the Jacobians at Point j---*/
    if (implicit) {
      dSigmaxxPhi1 = FOUR3 * viscDensJ * edgeVector[0] / distIj2;
      dSigmaxxPhi2 = -TWO3 * viscDensJ * edgeVector[1] / distIj2;
      dSigmayyPhi1 = -TWO3 * viscDensJ * edgeVector[0] / distIj2;
      dSigmayyPhi2 = FOUR3 * viscDensJ * edgeVector[1] / distIj2;
      dSigmaxyPhi1 = viscDensJ * edgeVector[1] / distIj2;
      dSigmaxyPhi2 = viscDensJ * edgeVector[0] / distIj2;

      //      dSigmaxx5_psi5 = viscDensJ * ( FOUR3*velocityJ[0]*edgeVector[0] -  TWO3*velocityJ[1]*edgeVector[1]
      //      )/distIj2; dSigmayy5_psi5 = viscDensJ * (- TWO3*velocityJ[0]*edgeVector[0] +
      //      FOUR3*velocityJ[1]*edgeVector[1] )/distIj2; dSigmaxy5_psi5 = viscDensJ * ( velocityJ[0]*edgeVector[1] +
      //      velocityJ[1]*edgeVector[0] )/distIj2;
      dSigma5Psi5 = xiDensJ * (edgeVector[0] * valNormal[0] + edgeVector[1] * valNormal[1]) / distIj2;

      jacobianJj[0][0] = 0;
      jacobianJj[0][1] = -(velocityJ[0] * valNormal[0] * dSigmaxxPhi1 + velocityJ[1] * valNormal[1] * dSigmayyPhi1 +
                           (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * dSigmaxyPhi1);
      jacobianJj[0][2] = -(velocityJ[0] * valNormal[0] * dSigmaxxPhi2 + velocityJ[1] * valNormal[1] * dSigmayyPhi2 +
                           (velocityJ[0] * valNormal[1] + velocityJ[1] * valNormal[0]) * dSigmaxyPhi2);
      jacobianJj[0][3] = (sqVelJ - valPressureJ / (valDensityJ * gammaMinusOne)) * dSigma5Psi5;

      jacobianJj[1][0] = 0;
      jacobianJj[1][1] = valNormal[0] * dSigmaxxPhi1 + valNormal[1] * dSigmaxyPhi1;
      jacobianJj[1][2] = valNormal[0] * dSigmaxxPhi2 + valNormal[1] * dSigmaxyPhi2;
      jacobianJj[1][3] = -velocityJ[0] * dSigma5Psi5;

      jacobianJj[2][0] = 0;
      jacobianJj[2][1] = valNormal[0] * dSigmaxyPhi1 + valNormal[1] * dSigmayyPhi1;
      jacobianJj[2][2] = valNormal[0] * dSigmaxyPhi2 + valNormal[1] * dSigmayyPhi2;
      jacobianJj[2][3] = -velocityJ[1] * dSigma5Psi5;

      jacobianJj[3][0] = 0;
      jacobianJj[3][1] = 0;
      jacobianJj[3][2] = 0;
      jacobianJj[3][3] = dSigma5Psi5;

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++) jacobianJi[iVar][jVar] = -jacobianJj[iVar][jVar];
    }
  }
}

void CNumerics::GetPrimitive2Conservative(const su2double* meanPrimVar, const su2double* meanSecVar,
                                          su2double** jacPC) const {
  unsigned short iVar, jVar, iDim;

  // order of primitives: T, vx, vy, vz, p, rho, h, c, MuLam, MuEddy, kt, Cp
  // order of secondary: dPdrho_e, dPde_rho, dTdrhoE, dTdeRho, dmudrho_T, dmudT_rho, dktdrho_T, dktdT_rho

  su2double vx = meanPrimVar[1];
  su2double vy = meanPrimVar[2];
  su2double vz = meanPrimVar[3];
  su2double rho = meanPrimVar[nDim + 2];
  su2double p = meanPrimVar[nDim + 1];
  su2double e = meanPrimVar[nDim + 3] - p / rho;
  su2double dTdrhoE = meanSecVar[2];
  su2double dTdeRho = meanSecVar[3];

  su2double sqvel = 0.0;

  for (iDim = 0; iDim < nDim; iDim++) {
    sqvel += meanPrimVar[iDim + 1] * meanPrimVar[iDim + 1];
  }

  /*--- Initialize the Jacobian matrix ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      jacPC[iVar][jVar] = 0.0;
    }
  }

  /*--- Primitives to conservatives Jacobian matrix : (T, vx, vy, vz, rho) --> (u1, u2, u3, u4, u5) ---*/
  if (nDim == 2) {
    jacPC[0][0] = dTdrhoE - e / rho * dTdeRho + 0.5 * dTdeRho * sqvel / rho;
    jacPC[0][1] = -1 / rho * dTdeRho * vx;
    jacPC[0][2] = -1 / rho * dTdeRho * vy;
    jacPC[0][3] = 1 / rho * dTdeRho;

    jacPC[1][0] = -vx / rho;
    jacPC[1][1] = 1 / rho;
    jacPC[1][2] = 0.0;
    jacPC[1][3] = 0.0;

    jacPC[2][0] = -vy / rho;
    jacPC[2][1] = 0.0;
    jacPC[2][2] = 1 / rho;
    jacPC[2][3] = 0.0;

    jacPC[3][0] = 1.0;
    jacPC[3][1] = 0.0;
    jacPC[3][2] = 0.0;
    jacPC[3][3] = 0.0;

  } else {
    jacPC[0][0] = dTdrhoE - e / rho * dTdeRho + 0.5 * dTdeRho * sqvel / rho;
    jacPC[0][1] = -1 / rho * dTdeRho * vx;
    jacPC[0][2] = -1 / rho * dTdeRho * vy;
    jacPC[0][3] = -1 / rho * dTdeRho * vz;
    jacPC[0][4] = 1 / rho * dTdeRho;

    jacPC[1][0] = -vx / rho;
    jacPC[1][1] = 1 / rho;
    jacPC[1][2] = 0.0;
    jacPC[1][3] = 0.0;
    jacPC[1][4] = 0.0;

    jacPC[2][0] = -vy / rho;
    jacPC[2][1] = 0.0;
    jacPC[2][2] = 1 / rho;
    jacPC[2][3] = 0.0;
    jacPC[2][4] = 0.0;

    jacPC[3][0] = -vz / rho;
    jacPC[3][1] = 0.0;
    jacPC[3][2] = 0.0;
    jacPC[3][3] = 1 / rho;
    jacPC[3][4] = 0.0;

    jacPC[4][0] = 1.0;
    jacPC[4][1] = 0.0;
    jacPC[4][2] = 0.0;
    jacPC[4][3] = 0.0;
    jacPC[4][4] = 0.0;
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

su2double CNumerics::GetRoeDissipation(const su2double valDissipationI, const su2double valDissipationJ,
                                       const su2double valSensorI, const su2double valSensorJ,
                                       const CConfig* config) const {
  /*--- Check for valid input ---*/

  unsigned short roeLowDiss = config->GetKindRoeLowDiss();

  su2double valDissipationIj = 0.0;

  assert((valDissipationI >= 0) && (valDissipationI <= 1));
  assert((valDissipationJ >= 0) && (valDissipationJ <= 1));
  if (roeLowDiss == FD_DUCROS || roeLowDiss == NTS_DUCROS) {
    assert((valSensorI >= 0) && (valSensorI <= 1));
    assert((valSensorJ >= 0) && (valSensorJ <= 1));
  }

  /*--- A minimum level of upwinding is used to enhance stability ---*/

  const su2double minDissipation = 0.05;

  const su2double meanDissipation = 0.5 * (valDissipationI + valDissipationJ);
  const su2double meanSensor = 0.5 * (valSensorI + valSensorJ);

  if (roeLowDiss == FD || roeLowDiss == FD_DUCROS) {
    valDissipationIj = max(0.05, 1.0 - (0.5 * (valDissipationI + valDissipationJ)));

    if (roeLowDiss == FD_DUCROS) {
      /*--- See Jonhsen et al. JCP 229 (2010) pag. 1234 ---*/

      su2double ducrosIj;

      if (0.5 * (valSensorI + valSensorJ) > 0.65)
        ducrosIj = 1.0;
      else
        ducrosIj = 0.05;

      valDissipationIj = max(ducrosIj, valDissipationIj);
    }

  } else if (roeLowDiss == NTS) {
    valDissipationIj = max(minDissipation, meanDissipation);

  } else if (roeLowDiss == NTS_DUCROS) {
    /*--- See Xiao et al. INT J HEAT FLUID FL 51 (2015) pag. 141
     * https://doi.org/10.1016/j.ijheatfluidflow.2014.10.007 ---*/

    const su2double phi1 = meanSensor;
    const su2double phi2 = meanDissipation;

    valDissipationIj = max(minDissipation, phi1 + phi2 - (phi1 * phi2));

  } else {
    SU2_MPI::Error("Unrecognized upwind/central blending scheme!", CURRENT_FUNCTION);
  }
  return valDissipationIj;
}
