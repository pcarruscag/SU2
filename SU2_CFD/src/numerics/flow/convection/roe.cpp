/*!
 * \file roe.cpp
 * \brief Implementations of Roe-type schemes.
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

#include "../../../../include/numerics/flow/convection/roe.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwRoeBaseFlow::CUpwRoeBaseFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config,
                                 bool lowDissipation)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();
  kappa = config->GetRoeKappa();

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  roeLowDissipation = lowDissipation;

  flux = new su2double[nVar];
  diffU = new su2double[nVar];
  projFluxI = new su2double[nVar];
  projFluxJ = new su2double[nVar];
  conservativesI = new su2double[nVar];
  conservativesJ = new su2double[nVar];
  lambda = new su2double[nVar];
  pTensor = new su2double*[nVar];
  invPTensor = new su2double*[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    pTensor[iVar] = new su2double[nVar];
    invPTensor[iVar] = new su2double[nVar];
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CUpwRoeBaseFlow::~CUpwRoeBaseFlow() {
  delete[] flux;
  delete[] diffU;
  delete[] projFluxI;
  delete[] projFluxJ;
  delete[] conservativesI;
  delete[] conservativesJ;
  delete[] lambda;
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    delete[] pTensor[iVar];
    delete[] invPTensor[iVar];
    delete[] jacobianI[iVar];
    delete[] jacobianJ[iVar];
  }
  delete[] pTensor;
  delete[] invPTensor;
  delete[] jacobianI;
  delete[] jacobianJ;
}

void CUpwRoeBaseFlow::FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                                       const CConfig* config) {
  /*---
   CUpwRoeBase_Flow::ComputeResidual initializes the residual (flux) and its Jacobians with the standard Roe averaging
   fc_{1/2} = kappa*(fc_i+fc_j)*Normal. It then calls this method, which derived classes specialize, to account for
   the dissipation part.
  ---*/
}

CNumerics::ResidualType<> CUpwRoeBaseFlow::ComputeResidual(const CConfig* config) {
  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  unsigned short iVar, jVar, iDim;
  su2double projGridVel = 0.0, energyI, energyJ;

  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim + 4);
  AD::SetPreaccIn(vJ, nDim + 4);
  AD::SetPreaccIn(normal, nDim);
  if (dynamicGrid) {
    AD::SetPreaccIn(gridVelI, nDim);
    AD::SetPreaccIn(gridVelJ, nDim);
  }
  if (roeLowDissipation) {
    AD::SetPreaccIn(sensorI);
    AD::SetPreaccIn(sensorJ);
    AD::SetPreaccIn(dissipationI);
    AD::SetPreaccIn(dissipationJ);
  }

  /*--- Face area (norm of the normal vector) and unit normal ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

  /*--- Primitive variables at point i ---*/

  for (iDim = 0; iDim < nDim; iDim++) velocityI[iDim] = vI[iDim + 1];
  pressureI = vI[nDim + 1];
  densityI = vI[nDim + 2];
  enthalpyI = vI[nDim + 3];
  energyI = enthalpyI - pressureI / densityI;

  /*--- Primitive variables at point j ---*/

  for (iDim = 0; iDim < nDim; iDim++) velocityJ[iDim] = vJ[iDim + 1];
  pressureJ = vJ[nDim + 1];
  densityJ = vJ[nDim + 2];
  enthalpyJ = vJ[nDim + 3];
  energyJ = enthalpyJ - pressureJ / densityJ;

  /*--- Compute variables that are common to the derived schemes ---*/

  /*--- Roe-averaged variables at interface between i & j ---*/

  su2double r = sqrt(fabs(densityJ / densityI));
  roeDensity = r * densityI;
  su2double sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    roeVelocity[iDim] = (r * velocityJ[iDim] + velocityI[iDim]) / (r + 1);
    sqVel += roeVelocity[iDim] * roeVelocity[iDim];
  }
  roeEnthalpy = (r * enthalpyJ + enthalpyI) / (r + 1);
  roeSoundSpeed2 = (gamma - 1) * (roeEnthalpy - 0.5 * sqVel);

  /*--- Negative RoeSoundSpeed^2, the jump variables is too large, clear fluxes and exit. ---*/

  if (roeSoundSpeed2 <= 0.0) {
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] = 0.0;
      if (implicit) {
        for (jVar = 0; jVar < nVar; jVar++) {
          jacobianI[iVar][jVar] = 0.0;
          jacobianJ[iVar][jVar] = 0.0;
        }
      }
    }
    AD::SetPreaccOut(flux, nVar);
    AD::EndPreacc();

    return ResidualType<>(flux, jacobianI, jacobianJ);
  }

  roeSoundSpeed = sqrt(roeSoundSpeed2);

  /*--- P tensor ---*/

  GetPMatrix(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, pTensor);

  /*--- Projected velocity adjusted for mesh motion ---*/

  projVelocity = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) projVelocity += roeVelocity[iDim] * unitNormal[iDim];

  if (dynamicGrid) {
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * unitNormal[iDim];
    projVelocity -= projGridVel;
  }

  /*--- Flow eigenvalues ---*/

  for (iDim = 0; iDim < nDim; iDim++) lambda[iDim] = projVelocity;

  lambda[nVar - 2] = projVelocity + roeSoundSpeed;
  lambda[nVar - 1] = projVelocity - roeSoundSpeed;

  /*--- Apply Mavriplis' entropy correction to eigenvalues ---*/

  su2double maxLambda = fabs(projVelocity) + roeSoundSpeed;

  for (iVar = 0; iVar < nVar; iVar++) lambda[iVar] = max(fabs(lambda[iVar]), config->GetEntropyFixCoeff() * maxLambda);

  /*--- Reconstruct conservative variables ---*/

  conservativesI[0] = densityI;
  conservativesJ[0] = densityJ;

  for (iDim = 0; iDim < nDim; iDim++) {
    conservativesI[iDim + 1] = densityI * velocityI[iDim];
    conservativesJ[iDim + 1] = densityJ * velocityJ[iDim];
  }
  conservativesI[nDim + 1] = densityI * energyI;
  conservativesJ[nDim + 1] = densityJ * energyJ;

  /*--- Compute left and right fluxes ---*/

  GetInviscidProjFlux(&densityI, velocityI, &pressureI, &enthalpyI, normal, projFluxI);
  GetInviscidProjFlux(&densityJ, velocityJ, &pressureJ, &enthalpyJ, normal, projFluxJ);

  /*--- Initialize residual (flux) and Jacobians ---*/

  for (iVar = 0; iVar < nVar; iVar++) flux[iVar] = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);

  if (implicit) {
    GetInviscidProjJac(velocityI, &energyI, normal, 0.5, jacobianI);
    GetInviscidProjJac(velocityJ, &energyJ, normal, 0.5, jacobianJ);
  }

  /*--- Finalize in children class ---*/

  FinalizeResidual(flux, jacobianI, jacobianJ, config);

  /*--- Correct for grid motion ---*/

  if (dynamicGrid) {
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] -= projGridVel * area * 0.5 * (conservativesI[iVar] + conservativesJ[iVar]);

      if (implicit) {
        jacobianI[iVar][iVar] -= 0.5 * projGridVel * area;
        jacobianJ[iVar][iVar] -= 0.5 * projGridVel * area;
      }
    }
  }

  AD::SetPreaccOut(flux, nVar);
  AD::SetPreaccOut(jacobianI, nVar, nVar);
  AD::SetPreaccOut(jacobianJ, nVar, nVar);
  AD::EndPreacc();

  return ResidualType<>(flux, jacobianI, jacobianJ);
}

CUpwRoeFlow::CUpwRoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation)
    : CUpwRoeBaseFlow(valNDim, valNVar, config, lowDissipation) {}

void CUpwRoeFlow::FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                                   const CConfig* config) {
  unsigned short iVar, jVar, kVar;

  /*--- Compute inverse P tensor ---*/
  GetPMatrixInv(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, invPTensor);

  /*--- Diference between conservative variables at jPoint and iPoint ---*/
  for (iVar = 0; iVar < nVar; iVar++) diffU[iVar] = conservativesJ[iVar] - conservativesI[iVar];

  /*--- Low dissipation formulation ---*/
  if (roeLowDissipation)
    dissipationIj = GetRoeDissipation(dissipationI, dissipationJ, sensorI, sensorJ, config);
  else
    dissipationIj = 1.0;

  /*--- Standard Roe "dissipation" ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/
      su2double projModJacTensorIj = 0.0;
      for (kVar = 0; kVar < nVar; kVar++)
        projModJacTensorIj += pTensor[iVar][kVar] * lambda[kVar] * invPTensor[kVar][jVar];

      /*--- Update residual and Jacobians ---*/
      residual[iVar] -= (1.0 - kappa) * projModJacTensorIj * diffU[jVar] * area * dissipationIj;

      if (implicit) {
        valJacobianI[iVar][jVar] += (1.0 - kappa) * projModJacTensorIj * area;
        valJacobianJ[iVar][jVar] -= (1.0 - kappa) * projModJacTensorIj * area;
      }
    }
  }
}

CUpwL2RoeFlow::CUpwL2RoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CUpwRoeBaseFlow(valNDim, valNVar, config, false) {}

void CUpwL2RoeFlow::FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                                     const CConfig* config) {
  /*--- L2Roe: a low dissipation version of Roe's approximate Riemann solver for low Mach numbers. IJNMF 2015 ---*/

  unsigned short iVar, jVar, kVar, iDim;

  /*--- Clamped Mach number ---*/

  su2double mI = 0.0, mJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    mI += velocityI[iDim] * velocityI[iDim];
    mJ += velocityJ[iDim] * velocityJ[iDim];
  }
  mI = sqrt(mI / fabs(pressureI * gamma / densityI));
  mJ = sqrt(mJ / fabs(pressureJ * gamma / densityJ));

  su2double zeta = max(0.05, min(max(mI, mJ), 1.0));

  /*--- Compute wave amplitudes (characteristics) ---*/

  su2double projDeltaVel = 0.0, deltaVel[3] = {0.0};
  for (iDim = 0; iDim < nDim; iDim++) {
    deltaVel[iDim] = velocityJ[iDim] - velocityI[iDim];
    projDeltaVel += deltaVel[iDim] * unitNormal[iDim];
  }
  projDeltaVel *= zeta;
  su2double deltaP = pressureJ - pressureI;
  su2double deltaRho = densityJ - densityI;

  su2double deltaWave[5] = {0.0};
  if (nDim == 2) {
    deltaWave[0] = deltaRho - deltaP / roeSoundSpeed2;
    deltaWave[1] = (unitNormal[1] * deltaVel[0] - unitNormal[0] * deltaVel[1]) * zeta;
    deltaWave[2] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
    deltaWave[3] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
  } else {
    deltaWave[0] = deltaRho - deltaP / roeSoundSpeed2;
    deltaWave[1] = (unitNormal[0] * deltaVel[2] - unitNormal[2] * deltaVel[0]) * zeta;
    deltaWave[2] = (unitNormal[1] * deltaVel[0] - unitNormal[0] * deltaVel[1]) * zeta;
    deltaWave[3] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
    deltaWave[4] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
  }

  /*--- Update residual ---*/

  for (iVar = 0; iVar < nVar; iVar++)
    for (kVar = 0; kVar < nVar; kVar++)
      residual[iVar] -= (1.0 - kappa) * lambda[kVar] * deltaWave[kVar] * pTensor[iVar][kVar] * area;

  if (!implicit) return;

  /*--- If implicit use the Jacobians of the standard Roe scheme as an approximation ---*/

  GetPMatrixInv(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, invPTensor);

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/
      su2double projModJacTensorIj = 0.0;
      for (kVar = 0; kVar < nVar; kVar++)
        projModJacTensorIj += pTensor[iVar][kVar] * lambda[kVar] * invPTensor[kVar][jVar];

      valJacobianI[iVar][jVar] += (1.0 - kappa) * projModJacTensorIj * area;
      valJacobianJ[iVar][jVar] -= (1.0 - kappa) * projModJacTensorIj * area;
    }
  }
}

CUpwLMRoeFlow::CUpwLMRoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CUpwRoeBaseFlow(valNDim, valNVar, config, false) {}

void CUpwLMRoeFlow::FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                                     const CConfig* config) {
  /*--- Rieper, A low-Mach number fix for Roe's approximate Riemman Solver, JCP 2011 ---*/

  unsigned short iVar, jVar, kVar, iDim;

  /*--- Clamped Mach number ---*/

  su2double mI = 0.0, mJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    mI += velocityI[iDim] * velocityI[iDim];
    mJ += velocityJ[iDim] * velocityJ[iDim];
  }
  mI = sqrt(mI / fabs(pressureI * gamma / densityI));
  mJ = sqrt(mJ / fabs(pressureJ * gamma / densityJ));

  su2double zeta = max(0.05, min(max(mI, mJ), 1.0));

  /*--- Compute wave amplitudes (characteristics) ---*/

  su2double projDeltaVel = 0.0, deltaVel[3] = {0.0};
  for (iDim = 0; iDim < nDim; iDim++) {
    deltaVel[iDim] = velocityJ[iDim] - velocityI[iDim];
    projDeltaVel += deltaVel[iDim] * unitNormal[iDim];
  }
  projDeltaVel *= zeta;
  su2double deltaP = pressureJ - pressureI;
  su2double deltaRho = densityJ - densityI;

  su2double deltaWave[5] = {0.0};
  if (nDim == 2) {
    deltaWave[0] = deltaRho - deltaP / roeSoundSpeed2;
    deltaWave[1] = (unitNormal[1] * deltaVel[0] - unitNormal[0] * deltaVel[1]);
    deltaWave[2] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
    deltaWave[3] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
  } else {
    deltaWave[0] = deltaRho - deltaP / roeSoundSpeed2;
    deltaWave[1] = (unitNormal[0] * deltaVel[2] - unitNormal[2] * deltaVel[0]);
    deltaWave[2] = (unitNormal[1] * deltaVel[0] - unitNormal[0] * deltaVel[1]);
    deltaWave[3] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
    deltaWave[4] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
  }

  /*--- Update residual ---*/

  for (iVar = 0; iVar < nVar; iVar++)
    for (kVar = 0; kVar < nVar; kVar++)
      residual[iVar] -= (1.0 - kappa) * lambda[kVar] * deltaWave[kVar] * pTensor[iVar][kVar] * area;

  if (!implicit) return;

  /*--- If implicit use the Jacobians of the standard Roe scheme as an approximation ---*/

  GetPMatrixInv(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, invPTensor);

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/
      su2double projModJacTensorIj = 0.0;
      for (kVar = 0; kVar < nVar; kVar++)
        projModJacTensorIj += pTensor[iVar][kVar] * lambda[kVar] * invPTensor[kVar][jVar];

      valJacobianI[iVar][jVar] += (1.0 - kappa) * projModJacTensorIj * area;
      valJacobianJ[iVar][jVar] -= (1.0 - kappa) * projModJacTensorIj * area;
    }
  }
}

CUpwTurkelFlow::CUpwTurkelFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  betaMin = config->GetminTurkelBeta();
  betaMax = config->GetmaxTurkelBeta();

  flux = new su2double[nVar];
  diffU = new su2double[nVar];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  roeVelocity = new su2double[nDim];
  projFluxI = new su2double[nVar];
  projFluxJ = new su2double[nVar];
  lambda = new su2double[nVar];
  epsilon = new su2double[nVar];
  absPeJac = new su2double*[nVar];
  invRinvPe = new su2double*[nVar];
  rTensor = new su2double*[nVar];
  matrix = new su2double*[nVar];
  artVisc = new su2double*[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    absPeJac[iVar] = new su2double[nVar];
    invRinvPe[iVar] = new su2double[nVar];
    matrix[iVar] = new su2double[nVar];
    artVisc[iVar] = new su2double[nVar];
    rTensor[iVar] = new su2double[nVar];
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CUpwTurkelFlow::~CUpwTurkelFlow() {
  delete[] flux;
  delete[] diffU;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] roeVelocity;
  delete[] projFluxI;
  delete[] projFluxJ;
  delete[] lambda;
  delete[] epsilon;
  for (iVar = 0; iVar < nVar; iVar++) {
    delete[] absPeJac[iVar];
    delete[] invRinvPe[iVar];
    delete[] matrix[iVar];
    delete[] artVisc[iVar];
    delete[] rTensor[iVar];
    delete[] jacobianI[iVar];
    delete[] jacobianJ[iVar];
  }
  delete[] matrix;
  delete[] artVisc;
  delete[] absPeJac;
  delete[] invRinvPe;
  delete[] rTensor;
  delete[] jacobianI;
  delete[] jacobianJ;
}

CNumerics::ResidualType<> CUpwTurkelFlow::ComputeResidual(const CConfig* config) {
  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  su2double valUI[5] = {0.0}, valUJ[5] = {0.0};

  /*--- Face area (norm or the normal vector) ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  /*-- Unit Normal ---*/

  for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

  /*--- Primitive variables at point i ---*/

  for (iDim = 0; iDim < nDim; iDim++) velocityI[iDim] = vI[iDim + 1];
  pressureI = vI[nDim + 1];
  densityI = vI[nDim + 2];
  enthalpyI = vI[nDim + 3];
  energyI = enthalpyI - pressureI / densityI;
  soundSpeedI = sqrt(fabs(pressureI * gamma / densityI));

  /*--- Primitive variables at point j ---*/

  for (iDim = 0; iDim < nDim; iDim++) velocityJ[iDim] = vJ[iDim + 1];
  pressureJ = vJ[nDim + 1];
  densityJ = vJ[nDim + 2];
  enthalpyJ = vJ[nDim + 3];
  energyJ = enthalpyJ - pressureJ / densityJ;
  soundSpeedJ = sqrt(fabs(pressureJ * gamma / densityJ));

  /*--- Recompute conservative variables ---*/

  valUI[0] = densityI;
  valUJ[0] = densityJ;
  for (iDim = 0; iDim < nDim; iDim++) {
    valUI[iDim + 1] = densityI * velocityI[iDim];
    valUJ[iDim + 1] = densityJ * velocityJ[iDim];
  }
  valUI[nDim + 1] = densityI * energyI;
  valUJ[nDim + 1] = densityJ * energyJ;

  /*--- Roe-averaged variables at interface between i & j ---*/

  r = sqrt(fabs(densityJ / densityI));
  roeDensity = r * densityI;
  sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    roeVelocity[iDim] = (r * velocityJ[iDim] + velocityI[iDim]) / (r + 1);
    sqVel += roeVelocity[iDim] * roeVelocity[iDim];
  }
  roeEnthalpy = (r * enthalpyJ + enthalpyI) / (r + 1);
  roeSoundSpeed = sqrt(fabs((gamma - 1) * (roeEnthalpy - 0.5 * sqVel)));
  roePressure = roeDensity / gamma * roeSoundSpeed * roeSoundSpeed;

  /*--- Compute ProjFlux_i ---*/
  GetInviscidProjFlux(&densityI, velocityI, &pressureI, &enthalpyI, normal, projFluxI);

  /*--- Compute ProjFlux_j ---*/
  GetInviscidProjFlux(&densityJ, velocityJ, &pressureJ, &enthalpyJ, normal, projFluxJ);

  projVelocity = 0.0;
  projVelocityI = 0.0;
  projVelocityJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    projVelocity += roeVelocity[iDim] * unitNormal[iDim];
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];
  }

  /*--- Projected velocity adjustment due to mesh motion ---*/
  if (dynamicGrid) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * unitNormal[iDim];
    }
    projVelocity -= projGridVel;
    projVelocityI -= projGridVel;
    projVelocityJ -= projGridVel;
  }

  /*--- First few flow eigenvalues of A.Normal with the normal---*/
  for (iDim = 0; iDim < nDim; iDim++) lambda[iDim] = projVelocity;

  localMach = sqrt(sqVel) / roeSoundSpeed;
  beta = max(betaMin, min(localMach, betaMax));
  beta2 = beta * beta;

  oneMBetasqr = 1.0 - beta2;                                    // 1-Beta*Beta
  onePBetasqr = 1.0 + beta2;                                    // 1+Beta*Beta
  sqrOneMBetasqrLam1 = pow((oneMBetasqr * lambda[0]), 2);       // [(1-Beta^2)*Lambda[0]]^2
  sqrTwoBetaCArea = pow(2.0 * beta * roeSoundSpeed * area, 2);  // [2*Beta*c*Area]^2

  /*--- The rest of the flow eigenvalues of preconditioned matrix---*/
  lambda[nVar - 2] = 0.5 * (onePBetasqr * lambda[0] + sqrt(sqrOneMBetasqrLam1 + sqrTwoBetaCArea));
  lambda[nVar - 1] = 0.5 * (onePBetasqr * lambda[0] - sqrt(sqrOneMBetasqrLam1 + sqrTwoBetaCArea));

  sHat = 1.0 / area * (lambda[nVar - 1] - lambda[0] * beta2);
  rHat = 1.0 / area * (lambda[nVar - 2] - lambda[0] * beta2);
  tHat = 0.5 / area * (lambda[nVar - 1] - lambda[nVar - 2]);
  rhoB2a2 = roeDensity * beta2 * roeSoundSpeed * roeSoundSpeed;

  /*--- Diference variables iPoint and jPoint and absolute value of the eigen values---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    diffU[iVar] = valUJ[iVar] - valUI[iVar];
    lambda[iVar] = fabs(lambda[iVar]);
  }

  /*--- Compute the absolute Preconditioned Jacobian in entropic Variables (do it with the Unitary Normal) ---*/
  GetPrecondJacobian(beta2, rHat, sHat, tHat, rhoB2a2, lambda, unitNormal, absPeJac);

  /*--- Compute the matrix from entropic variables to conserved variables ---*/
  GetinvRinvPe(beta2, roeEnthalpy, roeSoundSpeed, roeDensity, roeVelocity, invRinvPe);

  /*--- Compute the matrix from entropic variables to conserved variables ---*/
  GetRMatrix(roePressure, roeSoundSpeed, roeDensity, roeVelocity, rTensor);

  if (implicit) {
    /*--- Jacobians of the inviscid flux, scaled by
     0.5 because Flux ~ 0.5*(fc_i+fc_j)*Normal ---*/
    GetInviscidProjJac(velocityI, &energyI, normal, 0.5, jacobianI);
    GetInviscidProjJac(velocityJ, &energyJ, normal, 0.5, jacobianJ);
  }

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      matrix[iVar][jVar] = 0.0;
      for (kVar = 0; kVar < nVar; kVar++) matrix[iVar][jVar] += absPeJac[iVar][kVar] * rTensor[kVar][jVar];
    }
  }

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      artVisc[iVar][jVar] = 0.0;
      for (kVar = 0; kVar < nVar; kVar++) artVisc[iVar][jVar] += invRinvPe[iVar][kVar] * matrix[kVar][jVar];
    }
  }

  /*--- Roe's Flux approximation ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    flux[iVar] = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
    for (jVar = 0; jVar < nVar; jVar++) {
      flux[iVar] -= 0.5 * artVisc[iVar][jVar] * diffU[jVar];
      if (implicit) {
        jacobianI[iVar][jVar] += 0.5 * artVisc[iVar][jVar];
        jacobianJ[iVar][jVar] -= 0.5 * artVisc[iVar][jVar];
      }
    }
  }

  /*--- Contributions due to mesh motion---*/
  if (dynamicGrid) {
    projVelocity = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projVelocity += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * unitNormal[iDim];
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] -= projVelocity * 0.5 * (valUI[iVar] + valUJ[iVar]);
      /*--- Implicit terms ---*/
      if (implicit) {
        jacobianI[iVar][iVar] -= 0.5 * projVelocity;
        jacobianJ[iVar][iVar] -= 0.5 * projVelocity;
      }
    }
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);
}

CUpwGeneralRoeFlow::CUpwGeneralRoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();
  kappa = config->GetRoeKappa();

  flux = new su2double[nVar];
  diffU = new su2double[nVar];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  roeVelocity = new su2double[nDim];
  deltaVel = new su2double[nDim];
  deltaWave = new su2double[nVar];
  projFluxI = new su2double[nVar];
  projFluxJ = new su2double[nVar];
  lambda = new su2double[nVar];
  epsilon = new su2double[nVar];
  pTensor = new su2double*[nVar];
  invPTensor = new su2double*[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    pTensor[iVar] = new su2double[nVar];
    invPTensor[iVar] = new su2double[nVar];
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CUpwGeneralRoeFlow::~CUpwGeneralRoeFlow() {
  delete[] flux;
  delete[] diffU;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] roeVelocity;
  delete[] deltaVel;
  delete[] deltaWave;
  delete[] projFluxI;
  delete[] projFluxJ;
  delete[] lambda;
  delete[] epsilon;
  for (iVar = 0; iVar < nVar; iVar++) {
    delete[] pTensor[iVar];
    delete[] invPTensor[iVar];
    delete[] jacobianI[iVar];
    delete[] jacobianJ[iVar];
  }
  delete[] pTensor;
  delete[] invPTensor;
  delete[] jacobianI;
  delete[] jacobianJ;
}

CNumerics::ResidualType<> CUpwGeneralRoeFlow::ComputeResidual(const CConfig* config) {
  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim + 4);
  AD::SetPreaccIn(vJ, nDim + 4);
  AD::SetPreaccIn(normal, nDim);
  AD::SetPreaccIn(sI, 2);
  AD::SetPreaccIn(sJ, 2);
  if (dynamicGrid) {
    AD::SetPreaccIn(gridVelI, nDim);
    AD::SetPreaccIn(gridVelJ, nDim);
  }
  su2double valUI[5] = {0.0, 0.0, 0.0, 0.0, 0.0}, valUJ[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

  /*--- Face area (norm or the normal vector) ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  /*-- Unit Normal ---*/

  for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

  /*--- Primitive variables at point i ---*/

  velocity2I = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim + 1];
    velocity2I += velocityI[iDim] * velocityI[iDim];
  }

  pressureI = vI[nDim + 1];
  densityI = vI[nDim + 2];
  enthalpyI = vI[nDim + 3];
  energyI = enthalpyI - pressureI / densityI;
  staticEnthalpyI = enthalpyI - 0.5 * velocity2I;
  staticEnergyI = staticEnthalpyI - pressureI / densityI;

  kappaI = sI[1] / densityI;
  chiI = sI[0] - kappaI * staticEnergyI;
  soundSpeedI = sqrt(chiI + staticEnthalpyI * kappaI);

  /*--- Primitive variables at point j ---*/

  velocity2J = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityJ[iDim] = vJ[iDim + 1];
    velocity2J += velocityJ[iDim] * velocityJ[iDim];
  }

  pressureJ = vJ[nDim + 1];
  densityJ = vJ[nDim + 2];
  enthalpyJ = vJ[nDim + 3];
  energyJ = enthalpyJ - pressureJ / densityJ;

  staticEnthalpyJ = enthalpyJ - 0.5 * velocity2J;
  staticEnergyJ = staticEnthalpyJ - pressureJ / densityJ;

  kappaJ = sJ[1] / densityJ;
  chiJ = sJ[0] - kappaJ * staticEnergyJ;
  soundSpeedJ = sqrt(chiJ + staticEnthalpyJ * kappaJ);

  /*--- Recompute conservative variables ---*/

  valUI[0] = densityI;
  valUJ[0] = densityJ;
  for (iDim = 0; iDim < nDim; iDim++) {
    valUI[iDim + 1] = densityI * velocityI[iDim];
    valUJ[iDim + 1] = densityJ * velocityJ[iDim];
  }
  valUI[nDim + 1] = densityI * energyI;
  valUJ[nDim + 1] = densityJ * energyJ;

  /*--- Roe-averaged variables at interface between i & j ---*/

  ComputeRoeAverage();

  if (roeSoundSpeed2 <= 0.0) {
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] = 0.0;
      for (jVar = 0; jVar < nVar; jVar++) {
        jacobianI[iVar][iVar] = 0.0;
        jacobianJ[iVar][iVar] = 0.0;
      }
    }
    AD::SetPreaccOut(flux, nVar);
    AD::EndPreacc();

    return ResidualType<>(flux, jacobianI, jacobianJ);
  }

  roeSoundSpeed = sqrt(roeSoundSpeed2);

  /*--- Compute ProjFlux_i ---*/
  GetInviscidProjFlux(&densityI, velocityI, &pressureI, &enthalpyI, normal, projFluxI);

  /*--- Compute ProjFlux_j ---*/
  GetInviscidProjFlux(&densityJ, velocityJ, &pressureJ, &enthalpyJ, normal, projFluxJ);

  /*--- Compute P and Lambda (do it with the Normal) ---*/

  GetPMatrix(&roeDensity, roeVelocity, &roeSoundSpeed, &roeEnthalpy, &roeChi, &roeKappa, unitNormal, pTensor);

  projVelocity = 0.0;
  projVelocityI = 0.0;
  projVelocityJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    projVelocity += roeVelocity[iDim] * unitNormal[iDim];
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];
  }

  /*--- Projected velocity adjustment due to mesh motion ---*/
  if (dynamicGrid) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * unitNormal[iDim];
    }
    projVelocity -= projGridVel;
    projVelocityI -= projGridVel;
    projVelocityJ -= projGridVel;
  }

  /*--- Flow eigenvalues and entropy correctors ---*/
  for (iDim = 0; iDim < nDim; iDim++) lambda[iDim] = projVelocity;

  lambda[nVar - 2] = projVelocity + roeSoundSpeed;
  lambda[nVar - 1] = projVelocity - roeSoundSpeed;

  /*--- Compute absolute value with Mavriplis' entropy correction ---*/

  maxLambda = fabs(projVelocity) + roeSoundSpeed;
  entropyFixCoeff = config->GetEntropyFixCoeff();

  for (iVar = 0; iVar < nVar; iVar++) {
    lambda[iVar] = max(fabs(lambda[iVar]), entropyFixCoeff * maxLambda);
  }

  //  /*--- Harten and Hyman (1983) entropy correction ---*/
  //  for (iDim = 0; iDim < nDim; iDim++)
  //    Epsilon[iDim] = 4.0*max(0.0, max(Lambda[iDim]-ProjVelocity_i, ProjVelocity_j-Lambda[iDim]));
  //
  //  Epsilon[nVar-2] = 4.0*max(0.0,
  //  max(Lambda[nVar-2]-(ProjVelocity_i+SoundSpeed_i),(ProjVelocity_j+SoundSpeed_j)-Lambda[nVar-2])); Epsilon[nVar-1]
  //  = 4.0*max(0.0, max(Lambda[nVar-1]-(ProjVelocity_i-SoundSpeed_i),(ProjVelocity_j-SoundSpeed_j)-Lambda[nVar-1]));
  //
  //  for (iVar = 0; iVar < nVar; iVar++)
  //    if ( fabs(Lambda[iVar]) < Epsilon[iVar] )
  //      Lambda[iVar] = (Lambda[iVar]*Lambda[iVar] + Epsilon[iVar]*Epsilon[iVar])/(2.0*Epsilon[iVar]);
  //    else
  //      Lambda[iVar] = fabs(Lambda[iVar]);

  //  for (iVar = 0; iVar < nVar; iVar++)
  //    Lambda[iVar] = fabs(Lambda[iVar]);

  if (!implicit) {
    /*--- Compute wave amplitudes (characteristics) ---*/
    projDeltaVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      deltaVel[iDim] = velocityJ[iDim] - velocityI[iDim];
      projDeltaVel += deltaVel[iDim] * normal[iDim];
    }
    deltaP = pressureJ - pressureI;
    deltaRho = densityJ - densityI;
    projDeltaVel = projDeltaVel / area;

    if (nDim == 2) {
      deltaWave[0] = deltaRho - deltaP / (roeSoundSpeed * roeSoundSpeed);
      deltaWave[1] = unitNormal[1] * deltaVel[0] - unitNormal[0] * deltaVel[1];
      deltaWave[2] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
      deltaWave[3] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
    } else {
      deltaWave[0] = deltaRho - deltaP / (roeSoundSpeed * roeSoundSpeed);
      deltaWave[1] = unitNormal[0] * deltaVel[2] - unitNormal[2] * deltaVel[0];
      deltaWave[2] = unitNormal[1] * deltaVel[0] - unitNormal[0] * deltaVel[1];
      deltaWave[3] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
      deltaWave[4] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
    }

    /*--- Roe's Flux approximation ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
      for (jVar = 0; jVar < nVar; jVar++)
        flux[iVar] -= 0.5 * lambda[jVar] * deltaWave[jVar] * pTensor[iVar][jVar] * area;
    }

    /*--- Flux contribution due to grid motion ---*/
    if (dynamicGrid) {
      projVelocity = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projVelocity += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        flux[iVar] -= projVelocity * 0.5 * (valUI[iVar] + valUJ[iVar]);
      }
    }
  } else {
    /*--- Compute inverse P ---*/

    GetPMatrixInv(invPTensor, &roeDensity, roeVelocity, &roeSoundSpeed, &roeChi, &roeKappa, unitNormal);

    /*--- Jacobians of the inviscid flux, scaled by
     0.5 because val_resconv ~ 0.5*(fc_i+fc_j)*Normal ---*/

    GetInviscidProjJac(velocityI, &enthalpyI, &chiI, &kappaI, normal, 0.5, jacobianI);

    GetInviscidProjJac(velocityJ, &enthalpyJ, &chiJ, &kappaJ, normal, 0.5, jacobianJ);

    /*--- Diference variables iPoint and jPoint ---*/
    for (iVar = 0; iVar < nVar; iVar++) diffU[iVar] = valUJ[iVar] - valUI[iVar];

    /*--- Roe's Flux approximation ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
      for (jVar = 0; jVar < nVar; jVar++) {
        projModJacTensorIj = 0.0;

        /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/

        for (kVar = 0; kVar < nVar; kVar++)
          projModJacTensorIj += pTensor[iVar][kVar] * lambda[kVar] * invPTensor[kVar][jVar];

        flux[iVar] -= (1.0 - kappa) * projModJacTensorIj * diffU[jVar] * area;
        jacobianI[iVar][jVar] += (1.0 - kappa) * projModJacTensorIj * area;
        jacobianJ[iVar][jVar] -= (1.0 - kappa) * projModJacTensorIj * area;
      }
    }

    /*--- Jacobian contributions due to grid motion ---*/
    if (dynamicGrid) {
      projVelocity = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projVelocity += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        flux[iVar] -= projVelocity * 0.5 * (valUI[iVar] + valUJ[iVar]);
        /*--- Implicit terms ---*/
        jacobianI[iVar][iVar] -= 0.5 * projVelocity;
        jacobianJ[iVar][iVar] -= 0.5 * projVelocity;
      }
    }
  }

  AD::SetPreaccOut(flux, nVar);
  AD::EndPreacc();

  return ResidualType<>(flux, jacobianI, jacobianJ);
}

void CUpwGeneralRoeFlow::ComputeRoeAverage() {
  // su2double delta_rhoStaticEnergy, err_P, s, D;
  //  su2double tol = 10-6;

  r = sqrt(fabs(densityJ / densityI));
  roeDensity = r * densityI;
  sqVel = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    roeVelocity[iDim] = (r * velocityJ[iDim] + velocityI[iDim]) / (r + 1);
    sqVel += roeVelocity[iDim] * roeVelocity[iDim];
  }

  roeEnthalpy = (r * enthalpyJ + enthalpyI) / (r + 1);
  deltaRho = densityJ - densityI;
  deltaP = pressureJ - pressureI;
  roeKappa = 0.5 * (kappaI + kappaJ);
  roeKappa = (kappaI + kappaJ + 4 * roeKappa) / 6;
  roeChi = 0.5 * (chiI + chiJ);
  roeChi = (chiI + chiJ + 4 * roeChi) / 6;

  //  RoeKappaStaticEnthalpy = 0.5*(StaticEnthalpy_i*Kappa_i + StaticEnthalpy_j*Kappa_j);
  //  RoeKappaStaticEnthalpy = (StaticEnthalpy_i*Kappa_i + StaticEnthalpy_j*Kappa_j + 4*RoeKappaStaticEnthalpy)/6;
  //  s = RoeChi + RoeKappaStaticEnthalpy;
  //  D = s*s*delta_rho*delta_rho + delta_p*delta_p;
  //  delta_rhoStaticEnergy = Density_j*StaticEnergy_j - Density_i*StaticEnergy_i;
  //  err_P = delta_p - RoeChi*delta_rho - RoeKappa*delta_rhoStaticEnergy;
  //
  //
  //  if (abs((D - delta_p*err_P)/Density_i)>1e-3 && abs(delta_rho/Density_i)>1e-3 && s/Density_i > 1e-3) {
  //
  //    RoeKappa = (D*RoeKappa)/(D - delta_p*err_P);
  //    RoeChi = (D*RoeChi+ s*s*delta_rho*err_P)/(D - delta_p*err_P);
  //
  //  }

  roeSoundSpeed2 = roeChi + roeKappa * (roeEnthalpy - 0.5 * sqVel);
}
