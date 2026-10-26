/*!
 * \file adj_convection.cpp
 * \brief Implementation of adjoint convection numerics classes.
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

#include "../../../include/numerics/continuous_adjoint/adj_convection.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CCentLaxAdjFlow::CCentLaxAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  diffPsi = new su2double[nVar];
  meanPhi = new su2double[nDim];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];

  implicit = (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);

  gridMovement = config->GetGridMovement();

  paramP = 0.3;
  paramKappa0 = config->GetKappa1stAdjFlow();
}

CCentLaxAdjFlow::~CCentLaxAdjFlow() {
  delete[] diffPsi;
  delete[] meanPhi;
  delete[] velocityI;
  delete[] velocityJ;
}

void CCentLaxAdjFlow::ComputeResidual(su2double* resconvI, su2double* resviscI, su2double* resconvJ,
                                      su2double* resviscJ, su2double** jacobianIi, su2double** jacobianIj,
                                      su2double** jacobianJi, su2double** jacobianJj, CConfig* config) {
  /*--- Mean value of the adjoint variables ---*/
  meanPsiRho = 0.5 * (psiI[0] + psiJ[0]);
  for (iDim = 0; iDim < nDim; iDim++) meanPhi[iDim] = 0.5 * (psiI[iDim + 1] + psiJ[iDim + 1]);
  meanPsiE = 0.5 * (psiI[nVar - 1] + psiJ[nVar - 1]);

  /*--- Evaluation at point i ---*/
  projVelocityI = 0;
  projPhi = 0;
  projPhiVel = 0;
  sqVel = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = uI[iDim + 1] / uI[0];
    projVelocityI += velocityI[iDim] * normal[iDim];
    projPhi += meanPhi[iDim] * normal[iDim];
    projPhiVel += meanPhi[iDim] * velocityI[iDim];
    sqVel += 0.5 * velocityI[iDim] * velocityI[iDim];
  }
  area = GeometryToolbox::Norm(nDim, normal);

  phis1 = projPhi + projVelocityI * meanPsiE;
  phis2 = meanPsiRho + projPhiVel + enthalpyI * meanPsiE;

  /*--- Compute inviscid residual at point i ---*/
  resconvI[0] = projVelocityI * meanPsiRho - phis2 * projVelocityI + gammaMinusOne * phis1 * sqVel;
  for (iDim = 0; iDim < nDim; iDim++)
    resconvI[iDim + 1] = projVelocityI * meanPhi[iDim] + phis2 * normal[iDim] - gammaMinusOne * phis1 * velocityI[iDim];
  resconvI[nVar - 1] = projVelocityI * meanPsiE + gammaMinusOne * phis1;

  /*--- Flux contributions due to grid motion at point i ---*/
  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    resconvI[0] -= projGridVel * meanPsiRho;
    for (iDim = 0; iDim < nDim; iDim++) resconvI[iDim + 1] -= projGridVel * meanPhi[iDim];
    resconvI[nVar - 1] -= projGridVel * meanPsiE;
  }

  /*--- Inviscid contribution to the implicit part ---*/
  if (implicit) {
    jacobianIi[0][0] = 0.0;
    for (jDim = 0; jDim < nDim; jDim++)
      jacobianIi[0][jDim + 1] = -0.5 * projVelocityI * velocityI[jDim] + gammaMinusOne * sqVel * 0.5 * normal[jDim];
    jacobianIi[0][nVar - 1] = 0.5 * projVelocityI * (gammaMinusOne * sqVel - enthalpyI);
    for (iDim = 0; iDim < nDim; iDim++) {
      jacobianIi[iDim + 1][0] = 0.5 * normal[iDim];
      for (jDim = 0; jDim < nDim; jDim++)
        jacobianIi[iDim + 1][jDim + 1] =
            0.5 * normal[iDim] * velocityI[jDim] - 0.5 * gammaMinusOne * velocityI[iDim] * normal[jDim];
      jacobianIi[iDim + 1][iDim + 1] += 0.5 * projVelocityI;
      jacobianIi[iDim + 1][nVar - 1] =
          0.5 * enthalpyI * normal[iDim] - 0.5 * gammaMinusOne * velocityI[iDim] * projVelocityI;
    }
    jacobianIi[nVar - 1][0] = 0;
    for (jDim = 0; jDim < nDim; jDim++) jacobianIi[nVar - 1][jDim + 1] = 0.5 * gammaMinusOne * normal[jDim];
    jacobianIi[nVar - 1][nVar - 1] = 0.5 * gamma * projVelocityI;

    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++) jacobianIj[iVar][jVar] = jacobianIi[iVar][jVar];

    /*--- Jacobian contributions due to grid motion at point i ---*/
    if (gridMovement) {
      su2double projGridVel = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianIi[iVar][iVar] -= 0.5 * projGridVel;
        jacobianIj[iVar][iVar] -= 0.5 * projGridVel;
      }
    }
  }

  /*--- Evaluation at point j ---*/
  projVelocityJ = 0;
  projPhiVel = 0;
  sqVel = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityJ[iDim] = uJ[iDim + 1] / uJ[0];
    projVelocityJ += velocityJ[iDim] * normal[iDim];
    projPhiVel += meanPhi[iDim] * velocityJ[iDim];
    sqVel += 0.5 * velocityJ[iDim] * velocityJ[iDim];
  }

  phis1 = projPhi + projVelocityJ * meanPsiE;
  phis2 = meanPsiRho + projPhiVel + enthalpyJ * meanPsiE;

  /*--- Compute inviscid residual at point j ---*/
  resconvJ[0] = -(projVelocityJ * meanPsiRho - phis2 * projVelocityJ + gammaMinusOne * phis1 * sqVel);
  for (iDim = 0; iDim < nDim; iDim++)
    resconvJ[iDim + 1] =
        -(projVelocityJ * meanPhi[iDim] + phis2 * normal[iDim] - gammaMinusOne * phis1 * velocityJ[iDim]);
  resconvJ[nVar - 1] = -(projVelocityJ * meanPsiE + gammaMinusOne * phis1);

  /*--- Flux contributions due to grid movement at point j ---*/
  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    resconvJ[0] += projGridVel * meanPsiRho;
    for (iDim = 0; iDim < nDim; iDim++) resconvJ[iDim + 1] += projGridVel * meanPhi[iDim];
    resconvJ[nVar - 1] += projGridVel * meanPsiE;
  }

  /*--- Inviscid contribution to the implicit part ---*/
  if (implicit) {
    jacobianJj[0][0] = 0.0;
    for (jDim = 0; jDim < nDim; jDim++)
      jacobianJj[0][jDim + 1] = 0.5 * projVelocityJ * velocityJ[jDim] - gammaMinusOne * sqVel * 0.5 * normal[jDim];
    jacobianJj[0][nVar - 1] = -0.5 * projVelocityJ * (gammaMinusOne * sqVel - enthalpyJ);
    for (iDim = 0; iDim < nDim; iDim++) {
      jacobianJj[iDim + 1][0] = -0.5 * normal[iDim];
      for (jDim = 0; jDim < nDim; jDim++)
        jacobianJj[iDim + 1][jDim + 1] =
            -0.5 * normal[iDim] * velocityJ[jDim] + 0.5 * gammaMinusOne * velocityJ[iDim] * normal[jDim];
      jacobianJj[iDim + 1][iDim + 1] -= 0.5 * projVelocityJ;
      jacobianJj[iDim + 1][nVar - 1] =
          -0.5 * enthalpyJ * normal[iDim] + 0.5 * gammaMinusOne * velocityJ[iDim] * projVelocityJ;
    }
    jacobianJj[nVar - 1][0] = 0;
    for (jDim = 0; jDim < nDim; jDim++) jacobianJj[nVar - 1][jDim + 1] = -0.5 * gammaMinusOne * normal[jDim];
    jacobianJj[nVar - 1][nVar - 1] = -0.5 * gamma * projVelocityJ;

    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++) jacobianJi[iVar][jVar] = jacobianJj[iVar][jVar];

    /*--- Jacobian contributions due to grid movement at point j ---*/
    if (gridMovement) {
      su2double projGridVel = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianJj[iVar][iVar] += 0.5 * projGridVel;
        jacobianJi[iVar][iVar] += 0.5 * projGridVel;
      }
    }
  }

  /*--- Computes differences btw. variables ---*/
  for (iVar = 0; iVar < nVar; iVar++) diffPsi[iVar] = psiI[iVar] - psiJ[iVar];

  /*--- Adjustment to projected velocity due to grid motion ---*/
  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    projVelocityI -= projGridVel;
    projVelocityJ += projGridVel;
  }

  /*--- Compute spectral radius ---*/
  localLambdaI = (fabs(projVelocityI) + soundSpeedI * area);
  localLambdaJ = (fabs(projVelocityJ) + soundSpeedJ * area);
  meanLambda = 0.5 * (localLambdaI + localLambdaJ);

  /*--- Compute streching factor ---*/
  phiI = pow(lambdaI / (4.0 * meanLambda), paramP);
  phiJ = pow(lambdaJ / (4.0 * meanLambda), paramP);
  stretchingFactor = 4.0 * phiI * phiJ / (phiI + phiJ);

  sc2 = 3.0 * (su2double(neighborI) + su2double(neighborJ)) / (su2double(neighborI) * su2double(neighborJ));
  epsilon0 = paramKappa0 * sc2 * su2double(nDim) / 3.0;

  /*--- Artifical dissipation evaluation ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    residual = epsilon0 * stretchingFactor * meanLambda * diffPsi[iVar];
    resviscI[iVar] = -residual;
    resviscJ[iVar] = residual;
  }

  /*--- Contribution to implicit part ---*/
  if (implicit) {
    for (iVar = 0; iVar < nVar; iVar++) {
      jacobianIi[iVar][iVar] -= epsilon0 * stretchingFactor * meanLambda;
      jacobianIj[iVar][iVar] += epsilon0 * stretchingFactor * meanLambda;
      jacobianJi[iVar][iVar] += epsilon0 * stretchingFactor * meanLambda;
      jacobianJj[iVar][iVar] -= epsilon0 * stretchingFactor * meanLambda;
    }
  }
}

CCentJSTAdjFlow::CCentJSTAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  gridMovement = config->GetGridMovement();

  diffPsi = new su2double[nVar];
  diffLapl = new su2double[nVar];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  meanPhi = new su2double[nDim];

  paramP = 0.3;
  paramKappa2 = config->GetKappa2ndAdjFlow();
  paramKappa4 = config->GetKappa4thAdjFlow();
  implicit = (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);
}

CCentJSTAdjFlow::~CCentJSTAdjFlow() {
  delete[] diffPsi;
  delete[] diffLapl;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] meanPhi;
}

void CCentJSTAdjFlow::ComputeResidual(su2double* resconvI, su2double* resviscI, su2double* resconvJ,
                                      su2double* resviscJ, su2double** jacobianIi, su2double** jacobianIj,
                                      su2double** jacobianJi, su2double** jacobianJj, CConfig* config) {
  /*--- Mean Values ---*/

  meanPsiRho = 0.5 * (psiI[0] + psiJ[0]);
  for (iDim = 0; iDim < nDim; iDim++) meanPhi[iDim] = 0.5 * (psiI[iDim + 1] + psiJ[iDim + 1]);
  meanPsiE = 0.5 * (psiI[nVar - 1] + psiJ[nVar - 1]);

  /*--- Point i convective residual evaluation ---*/

  projVelocityI = 0;
  projPhi = 0;
  projPhiVel = 0;
  sqVel = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = uI[iDim + 1] / uI[0];
    projVelocityI += velocityI[iDim] * normal[iDim];
    projPhi += meanPhi[iDim] * normal[iDim];
    projPhiVel += meanPhi[iDim] * velocityI[iDim];
    sqVel += 0.5 * velocityI[iDim] * velocityI[iDim];
  }
  area = GeometryToolbox::Norm(nDim, normal);
  phis1 = projPhi + projVelocityI * meanPsiE;
  phis2 = meanPsiRho + projPhiVel + enthalpyI * meanPsiE;

  resconvI[0] = projVelocityI * meanPsiRho - phis2 * projVelocityI + gammaMinusOne * phis1 * sqVel;
  for (iDim = 0; iDim < nDim; iDim++)
    resconvI[iDim + 1] = projVelocityI * meanPhi[iDim] + phis2 * normal[iDim] - gammaMinusOne * phis1 * velocityI[iDim];
  resconvI[nVar - 1] = projVelocityI * meanPsiE + gammaMinusOne * phis1;

  /*--- Flux contributions due to grid movement at point i ---*/

  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    resconvI[0] -= projGridVel * meanPsiRho;
    for (iDim = 0; iDim < nDim; iDim++) resconvI[iDim + 1] -= projGridVel * meanPhi[iDim];
    resconvI[nVar - 1] -= projGridVel * meanPsiE;
  }

  /*--- Jacobians of the inviscid flux ---*/

  if (implicit) {
    jacobianIi[0][0] = 0.0;
    for (jDim = 0; jDim < nDim; jDim++)
      jacobianIi[0][jDim + 1] = -0.5 * projVelocityI * velocityI[jDim] + gammaMinusOne * sqVel * 0.5 * normal[jDim];
    jacobianIi[0][nVar - 1] = 0.5 * projVelocityI * (gammaMinusOne * sqVel - enthalpyI);
    for (iDim = 0; iDim < nDim; iDim++) {
      jacobianIi[iDim + 1][0] = 0.5 * normal[iDim];
      for (jDim = 0; jDim < nDim; jDim++)
        jacobianIi[iDim + 1][jDim + 1] =
            0.5 * normal[iDim] * velocityI[jDim] - 0.5 * gammaMinusOne * velocityI[iDim] * normal[jDim];
      jacobianIi[iDim + 1][iDim + 1] += 0.5 * projVelocityI;
      jacobianIi[iDim + 1][nVar - 1] =
          0.5 * enthalpyI * normal[iDim] - 0.5 * gammaMinusOne * velocityI[iDim] * projVelocityI;
    }
    jacobianIi[nVar - 1][0] = 0;
    for (jDim = 0; jDim < nDim; jDim++) jacobianIi[nVar - 1][jDim + 1] = 0.5 * gammaMinusOne * normal[jDim];
    jacobianIi[nVar - 1][nVar - 1] = 0.5 * gamma * projVelocityI;

    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++) jacobianIj[iVar][jVar] = jacobianIi[iVar][jVar];

    /*--- Jacobian contributions due to grid movement at point i ---*/

    if (gridMovement) {
      su2double projGridVel = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianIi[iVar][iVar] -= 0.5 * projGridVel;
        jacobianIj[iVar][iVar] -= 0.5 * projGridVel;
      }
    }
  }

  /*--- Point j convective residual evaluation ---*/

  projVelocityJ = 0;
  projPhiVel = 0;
  sqVel = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityJ[iDim] = uJ[iDim + 1] / uJ[0];
    projVelocityJ += velocityJ[iDim] * normal[iDim];
    projPhiVel += meanPhi[iDim] * velocityJ[iDim];
    sqVel += 0.5 * velocityJ[iDim] * velocityJ[iDim];
  }

  phis1 = projPhi + projVelocityJ * meanPsiE;
  phis2 = meanPsiRho + projPhiVel + enthalpyJ * meanPsiE;

  resconvJ[0] = -(projVelocityJ * meanPsiRho - phis2 * projVelocityJ + gammaMinusOne * phis1 * sqVel);
  for (iDim = 0; iDim < nDim; iDim++)
    resconvJ[iDim + 1] =
        -(projVelocityJ * meanPhi[iDim] + phis2 * normal[iDim] - gammaMinusOne * phis1 * velocityJ[iDim]);
  resconvJ[nVar - 1] = -(projVelocityJ * meanPsiE + gammaMinusOne * phis1);

  /*--- Flux contributions due to grid motion at point j ---*/

  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    resconvJ[0] += projGridVel * meanPsiRho;
    for (iDim = 0; iDim < nDim; iDim++) resconvJ[iDim + 1] += projGridVel * meanPhi[iDim];
    resconvJ[nVar - 1] += projGridVel * meanPsiE;
  }

  /*--- Jacobians of the inviscid flux ---*/

  if (implicit) {
    jacobianJj[0][0] = 0.0;
    for (jDim = 0; jDim < nDim; jDim++)
      jacobianJj[0][jDim + 1] = 0.5 * projVelocityJ * velocityJ[jDim] - gammaMinusOne * sqVel * 0.5 * normal[jDim];
    jacobianJj[0][nVar - 1] = -0.5 * projVelocityJ * (gammaMinusOne * sqVel - enthalpyJ);
    for (iDim = 0; iDim < nDim; iDim++) {
      jacobianJj[iDim + 1][0] = -0.5 * normal[iDim];
      for (jDim = 0; jDim < nDim; jDim++)
        jacobianJj[iDim + 1][jDim + 1] =
            -0.5 * normal[iDim] * velocityJ[jDim] + 0.5 * gammaMinusOne * velocityJ[iDim] * normal[jDim];
      jacobianJj[iDim + 1][iDim + 1] -= 0.5 * projVelocityJ;
      jacobianJj[iDim + 1][nVar - 1] =
          -0.5 * enthalpyJ * normal[iDim] + 0.5 * gammaMinusOne * velocityJ[iDim] * projVelocityJ;
    }
    jacobianJj[nVar - 1][0] = 0;
    for (jDim = 0; jDim < nDim; jDim++) jacobianJj[nVar - 1][jDim + 1] = -0.5 * gammaMinusOne * normal[jDim];
    jacobianJj[nVar - 1][nVar - 1] = -0.5 * gamma * projVelocityJ;

    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++) jacobianJi[iVar][jVar] = jacobianJj[iVar][jVar];

    /*--- Jacobian contributions due to grid motion at point j ---*/

    if (gridMovement) {
      su2double projGridVel = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianJj[iVar][iVar] += 0.5 * projGridVel;
        jacobianJi[iVar][iVar] += 0.5 * projGridVel;
      }
    }
  }

  /*--- Computes differences btw. variables and Laplacians ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    diffLapl[iVar] = undLaplI[iVar] - undLaplJ[iVar];
    diffPsi[iVar] = psiI[iVar] - psiJ[iVar];
  }

  /*--- Adjustment to projected velocity due to grid motion ---*/

  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    }
    projVelocityI -= projGridVel;
    projVelocityJ += projGridVel;
  }

  /*--- Compute the spectral radius and stretching factor ---*/

  localLambdaI = (fabs(projVelocityI) + soundSpeedI * area);
  localLambdaJ = (fabs(projVelocityJ) + soundSpeedJ * area);
  meanLambda = 0.5 * (localLambdaI + localLambdaJ);

  phiI = pow(lambdaI / (4.0 * meanLambda), paramP);
  phiJ = pow(lambdaJ / (4.0 * meanLambda), paramP);
  stretchingFactor = 4.0 * phiI * phiJ / (phiI + phiJ);

  su2double sc2 = 3.0 * (su2double(neighborI) + su2double(neighborJ)) / (su2double(neighborI) * su2double(neighborJ));
  sc4 = sc2 * sc2 / 4.0;
  epsilon2 = paramKappa2 * 0.5 * (sensorI + sensorJ) * sc2;
  epsilon4 = max(0.0, paramKappa4 - epsilon2) * sc4;

  /*--- Compute viscous residual 1st- & 3rd-order dissipation ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    residual = (epsilon2 * diffPsi[iVar] - epsilon4 * diffLapl[iVar]) * stretchingFactor * meanLambda;
    resviscI[iVar] = -residual;
    resviscJ[iVar] = residual;
    if (implicit) {
      jacobianIi[iVar][iVar] -= epsilon2 + su2double(neighborI + 1) * epsilon4 * stretchingFactor * meanLambda;
      jacobianIj[iVar][iVar] += epsilon2 + su2double(neighborJ + 1) * epsilon4 * stretchingFactor * meanLambda;
      jacobianJi[iVar][iVar] += epsilon2 + su2double(neighborI + 1) * epsilon4 * stretchingFactor * meanLambda;
      jacobianJj[iVar][iVar] -= epsilon2 + su2double(neighborJ + 1) * epsilon4 * stretchingFactor * meanLambda;
    }
  }
}

CUpwRoeAdjFlow::CUpwRoeAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);
  gridMovement = config->GetGridMovement();

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  residualRoe = new su2double[nVar];
  roeVelocity = new su2double[nDim];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  lambda = new su2double[nVar];
  pTensor = new su2double*[nVar];
  invPTensor = new su2double*[nVar];
  projFluxI = new su2double*[nVar];
  projFluxJ = new su2double*[nVar];
  projModJacTensor = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    pTensor[iVar] = new su2double[nVar];
    invPTensor[iVar] = new su2double[nVar];
    projFluxI[iVar] = new su2double[nVar];
    projFluxJ[iVar] = new su2double[nVar];
    projModJacTensor[iVar] = new su2double[nVar];
  }
}

CUpwRoeAdjFlow::~CUpwRoeAdjFlow() {
  delete[] residualRoe;
  delete[] roeVelocity;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] lambda;
  for (iVar = 0; iVar < nVar; iVar++) {
    delete[] pTensor[iVar];
    delete[] invPTensor[iVar];
    delete[] projFluxI[iVar];
    delete[] projFluxJ[iVar];
    delete[] projModJacTensor[iVar];
  }
  delete[] pTensor;
  delete[] invPTensor;
  delete[] projFluxI;
  delete[] projFluxJ;
  delete[] projModJacTensor;
}

void CUpwRoeAdjFlow::ComputeResidual(su2double* residualI, su2double* residualJ, su2double** jacobianIi,
                                     su2double** jacobianIj, su2double** jacobianJi, su2double** jacobianJj,
                                     CConfig* config) {
  /*--- Compute the area ---*/

  area = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) area += normal[iDim] * normal[iDim];
  area = sqrt(area);
  rarea = 1.0 / area;

  /*--- Components of the normal & unit normal vector of the current face ---*/

  sx = normal[0];
  sy = normal[1];
  sz = 0.0;
  if (nDim == 3) sz = normal[2];
  nx = sx * rarea;
  ny = sy * rarea;
  nz = sz * rarea;

  /*--- Flow variable states at point i (left, _l) and j (right, _r)---*/

  rhoL = vI[nDim + 2];
  rhoR = vJ[nDim + 2];
  uL = vI[1];
  vL = vI[2];
  wL = 0.0;
  if (nDim == 3) wL = vI[3];
  uR = vJ[1];
  vR = vJ[2];
  wR = 0.0;
  if (nDim == 3) wR = vJ[3];
  hL = vI[nDim + 3];
  hR = vJ[nDim + 3];

  /*--- One-half speed squared ---*/

  qL = ONE2 * ((uL * uL) + (vL * vL) + (wL * wL));
  qR = ONE2 * ((uR * uR) + (vR * vR) + (wR * wR));

  /*--- Projected velocity ---*/

  projVelL = (uL * sx) + (vL * sy) + (wL * sz);
  projVelR = (uR * sx) + (vR * sy) + (wR * sz);

  /*--- Mean adjoint variables ---*/

  psi1 = ONE2 * (psiI[0] + psiJ[0]);
  psi2 = ONE2 * (psiI[1] + psiJ[1]);
  psi3 = ONE2 * (psiI[2] + psiJ[2]);
  psi4 = 0.0;
  if (nDim == 3) psi4 = ONE2 * (psiI[3] + psiJ[3]);
  psi5 = ONE2 * (psiI[nVar - 1] + psiJ[nVar - 1]);

  /*--- Left state ---*/

  l1psi = (sx * psi2) + (sy * psi3) + (sz * psi4) + (projVelL * psi5);
  l2psi = psi1 + (uL * psi2) + (vL * psi3) + (wL * psi4) + (hL * psi5);

  residualI[0] = projVelL * psi1 - l2psi * projVelL + l1psi * gammaMinusOne * qL;
  residualI[1] = projVelL * psi2 + l2psi * sx - l1psi * gammaMinusOne * uL;
  residualI[2] = projVelL * psi3 + l2psi * sy - l1psi * gammaMinusOne * vL;
  if (nDim == 3) residualI[3] = projVelL * psi4 + l2psi * sz - l1psi * gammaMinusOne * wL;
  residualI[nVar - 1] = projVelL * psi5 + l1psi * gammaMinusOne;

  /*--- Right state ---*/

  l1psi = (sx * psi2) + (sy * psi3) + (sz * psi4) + (projVelR * psi5);
  l2psi = psi1 + (uR * psi2) + (vR * psi3) + (wR * psi4) + (hR * psi5);

  residualJ[0] = -(projVelR * psi1 - l2psi * projVelR + l1psi * gammaMinusOne * qR);
  residualJ[1] = -(projVelR * psi2 + l2psi * sx - l1psi * gammaMinusOne * uR);
  residualJ[2] = -(projVelR * psi3 + l2psi * sy - l1psi * gammaMinusOne * vR);
  if (nDim == 3) residualJ[3] = -(projVelR * psi4 + l2psi * sz - l1psi * gammaMinusOne * wR);
  residualJ[nVar - 1] = -(projVelR * psi5 + l1psi * gammaMinusOne);

  /*--- f_{roe} = P^{-T} |lambda| P^T \delta \psi ---*/

  psi1L = psiI[0];
  psi2L = psiI[1];
  psi3L = psiI[2];
  psi4L = 0.0;
  if (nDim == 3) psi4L = psiI[3];
  psi5L = psiI[nVar - 1];

  psi1R = psiJ[0];
  psi2R = psiJ[1];
  psi3R = psiJ[2];
  psi4R = 0.0;
  if (nDim == 3) psi4R = psiJ[3];
  psi5R = psiJ[nVar - 1];

  /*--- Roe averaging ---*/

  rrhoL = 1.0 / rhoL;
  weight = sqrt(rhoR * rrhoL);
  rweight1 = 1.0 / (1.0 + weight);
  weight *= rweight1;

  h = hL * rweight1 + weight * hR;
  u = uL * rweight1 + weight * uR;
  v = vL * rweight1 + weight * vR;
  w = wL * rweight1 + weight * wR;

  psi1 = ONE2 * (psi1R - psi1L);
  psi2 = ONE2 * (psi2R - psi2L);
  psi3 = ONE2 * (psi3R - psi3L);
  psi4 = ONE2 * (psi4R - psi4L);
  psi5 = ONE2 * (psi5R - psi5L);

  q2 = (u * u) + (v * v) + (w * w);
  q = (u * sx) + (v * sy) + (w * sz);
  vn = nx * u + ny * v + nz * w;
  cc = gammaMinusOne * h - 0.5 * gammaMinusOne * q2;
  c = sqrt(cc);

  /*--- Contribution to velocity projection due to grid movement ---*/

  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    q -= projGridVel;
  }

  /*--- Eigenvalues from the primal solution ---*/

  absQ = fabs(q);
  absQp = fabs(q + c * area);
  absQm = fabs(q - c * area);

  alpha = ONE2 * gammaMinusOne * q2 / cc;
  betaU = psi2 + u * psi5;
  betaV = psi3 + v * psi5;
  betaW = psi4 + w * psi5;
  eta = gammaMinusOne / cc;
  l1psi = (nx * psi2) + (ny * psi3) + (nz * psi4) + (vn * psi5);
  l2psi = psi1 + (u * psi2) + (v * psi3) + (w * psi4) + (h * psi5);
  l1l2p = (l2psi + c * l1psi) * absQp;
  l1l2m = (l2psi - c * l1psi) * absQm;

  /*--- adjoint flux computation in the x, y and z coordinate system ---*/

  residualRoe[0] = ((1.0 - alpha) * l2psi - (1.0 - alpha) * cc / gammaMinusOne * psi5 - u * betaU * (1.0 - (nx * nx)) -
                    v * betaV * (1.0 - (ny * ny)) - w * betaW * (1.0 - (nz * nz)) + ny * nz * (w * betaV + v * betaW) +
                    nx * nz * (w * betaU + u * betaW) + ny * nx * (v * betaU + u * betaV)) *
                       absQ -
                   ONE2 / c * vn * (l1l2p - l1l2m) + ONE2 * alpha * (l1l2p + l1l2m);

  residualRoe[1] = (l2psi * u * eta - u * psi5 + betaU * (1.0 - (nx * nx)) - nx * (betaV * ny + betaW * nz)) * absQ +
                   ONE2 * nx / c * (l1l2p - l1l2m) - ONE2 * eta * u * (l1l2p + l1l2m);

  residualRoe[2] = (l2psi * v * eta - v * psi5 + betaV * (1.0 - (ny * ny)) - ny * (betaW * nz + betaU * nx)) * absQ +
                   ONE2 * ny / c * (l1l2p - l1l2m) - ONE2 * eta * v * (l1l2p + l1l2m);

  if (nDim == 3)
    residualRoe[3] = (l2psi * w * eta - w * psi5 + betaW * (1.0 - (nz * nz)) - nz * (betaU * nx + betaV * ny)) * absQ +
                     ONE2 * nz / c * (l1l2p - l1l2m) - ONE2 * eta * w * (l1l2p + l1l2m);

  residualRoe[nVar - 1] = (psi5 - l2psi * eta) * absQ + ONE2 * eta * (l1l2p + l1l2m);

  for (iVar = 0; iVar < nVar; iVar++) {
    residualI[iVar] += residualRoe[iVar];
    residualJ[iVar] -= residualRoe[iVar];
  }

  /*--- Flux contribution due to grid movement ---*/

  if (gridMovement) {
    su2double projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    for (iVar = 0; iVar < nVar; iVar++) {
      residualI[iVar] -= projGridVel * 0.5 * (psiI[iVar] + psiJ[iVar]);
      residualJ[iVar] += projGridVel * 0.5 * (psiI[iVar] + psiJ[iVar]);
    }
  }

  /*--- Implicit Contributions ---*/

  if (implicit) {
    /*--- Prepare variables for use in matrix routines ---*/

    roeDensity = vI[nDim + 2] * sqrt(vJ[nDim + 2] / vI[nDim + 2]);
    roeSoundSpeed = c;
    unitNormal[0] = nx;
    unitNormal[1] = ny;
    if (nDim == 3) unitNormal[2] = nz;
    roeVelocity[0] = u;
    roeVelocity[1] = v;
    if (nDim == 3) roeVelocity[2] = w;
    velocityI[0] = uL;
    velocityI[1] = vL;
    if (nDim == 3) velocityI[2] = wL;
    velocityJ[0] = uR;
    velocityJ[1] = vR;
    if (nDim == 3) velocityJ[2] = wR;

    pressureI = vI[nDim + 1];
    densityI = vI[nDim + 2];
    enthalpyI = vI[nDim + 3];
    energyI = enthalpyI - pressureI / densityI;

    pressureJ = vI[nDim + 1];
    densityJ = vI[nDim + 2];
    enthalpyJ = vI[nDim + 3];
    energyJ = enthalpyJ - pressureJ / densityJ;

    /*--- Jacobians of the inviscid flux, scaled by
     0.5 because val_resconv ~ 0.5*(fc_i+fc_j)*Normal ---*/

    GetInviscidProjJac(velocityI, &energyI, normal, 0.5, projFluxI);
    GetInviscidProjJac(velocityJ, &energyJ, normal, 0.5, projFluxJ);

    /*--- Compute P, inverse P, and store eigenvalues ---*/

    GetPMatrixInv(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, invPTensor);
    GetPMatrix(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, pTensor);

    /*--- Flow eigenvalues ---*/

    for (iDim = 0; iDim < nDim; iDim++) lambda[iDim] = absQ;
    lambda[nVar - 2] = absQp;
    lambda[nVar - 1] = absQm;

    /*--- Roe's Flux approximation ---*/

    for (iVar = 0; iVar < nVar; iVar++) {
      for (jVar = 0; jVar < nVar; jVar++) {
        projModJacTensorIj = 0.0;

        /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/

        for (kVar = 0; kVar < nVar; kVar++)
          projModJacTensorIj += pTensor[iVar][kVar] * lambda[kVar] * invPTensor[kVar][jVar];
        projModJacTensor[iVar][jVar] = 0.5 * projModJacTensorIj * area;
      }
    }

    /*--- Transpose the matrices and store the Jacobians. Note the negative
     sign for the ji and jj Jacobians bc the normal direction is flipped. ---*/

    for (iVar = 0; iVar < nVar; iVar++) {
      for (jVar = 0; jVar < nVar; jVar++) {
        jacobianIi[jVar][iVar] = projFluxI[iVar][jVar] - projModJacTensor[iVar][jVar];
        jacobianIj[jVar][iVar] = projFluxI[iVar][jVar] + projModJacTensor[iVar][jVar];
        jacobianJi[jVar][iVar] = -(projFluxJ[iVar][jVar] - projModJacTensor[iVar][jVar]);
        jacobianJj[jVar][iVar] = -(projFluxJ[iVar][jVar] + projModJacTensor[iVar][jVar]);
      }
    }

    /*--- Jacobian contribution due to grid movement ---*/

    if (gridMovement) {
      su2double projGridVel = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
      for (iVar = 0; iVar < nVar; iVar++) {
        /*--- Adjust Jacobian main diagonal ---*/

        jacobianIi[iVar][iVar] -= 0.5 * projGridVel;
        jacobianIj[iVar][iVar] -= 0.5 * projGridVel;
        jacobianJi[iVar][iVar] += 0.5 * projGridVel;
        jacobianJj[iVar][iVar] += 0.5 * projGridVel;
      }
    }
  }
}

CUpwLinAdjTurb::CUpwLinAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocityI = new su2double[nDim];
}

CUpwLinAdjTurb::~CUpwLinAdjTurb() { delete[] velocityI; }

void CUpwLinAdjTurb::ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ,
                                     CConfig* config) {
  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  /*--- Non-conservative term  -->  -\nabla \psi_\mu  B^{cv}
   B^{cv} = -v ---*/

  unsigned short iDim;
  su2double projConvFlux = 0;

  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = uI[iDim + 1] / uI[0];
    projConvFlux += velocityI[iDim] * normal[iDim];  // projection of convective flux at iPoint
  }
  su2double psinu0 = turbPsiI[0];
  su2double psinu1;
  if (projConvFlux > 0)
    psinu1 = psinu0 + projConvFlux;
  else
    psinu1 = psinu0;

  residual[0] = 0.5 * (projConvFlux * (psinu0 + psinu1) - fabs(projConvFlux) * (psinu1 - psinu0));
  if (implicit) {
    jacobianI[0][0] = 0.5 * (projConvFlux + fabs(projConvFlux));
  }
}

CUpwScaAdjTurb::CUpwScaAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
}

CUpwScaAdjTurb::~CUpwScaAdjTurb() {
  delete[] velocityI;
  delete[] velocityJ;
}

void CUpwScaAdjTurb::ComputeResidual(su2double* residualI, su2double* residualJ, su2double** jacobianIi,
                                     su2double** jacobianIj, su2double** jacobianJi, su2double** jacobianJj,
                                     CConfig* config) {
  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  /*--- Non-conservative term  -->  -\nabla \psi_\mu  B^{cv}
   B^{cv} = -\nabla \hat{nu}/\sigma + v ---*/

  unsigned short iDim;
  su2double projConvFluxI = 0, projConvFluxJ = 0, projConvFluxIj = 0;
  su2double sigma = 2. / 3.;

  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = uI[iDim + 1] / uI[0];
    velocityJ[iDim] = uJ[iDim + 1] / uJ[0];
    projConvFluxI +=
        (scalarVarGradI[0][iDim] / sigma - velocityI[iDim]) * normal[iDim];  // projection of convective flux at iPoint
    projConvFluxJ +=
        (scalarVarGradJ[0][iDim] / sigma - velocityJ[iDim]) * normal[iDim];  // projection of convective flux at jPoint
  }
  projConvFluxIj = 0.5 * fabs(projConvFluxI + projConvFluxJ);  // projection of average convective flux

  residualI[0] = 0.5 * (projConvFluxI * (turbPsiI[0] + turbPsiJ[0]) - projConvFluxIj * (turbPsiJ[0] - turbPsiI[0]));
  residualJ[0] = 0.5 * (-projConvFluxJ * (turbPsiJ[0] + turbPsiI[0]) - projConvFluxIj * (turbPsiI[0] - turbPsiJ[0]));
  if (implicit) {
    jacobianIi[0][0] = 0.5 * (projConvFluxI + projConvFluxIj);
    jacobianIj[0][0] = 0.5 * (projConvFluxI - projConvFluxIj);
    jacobianJi[0][0] = 0.5 * (-projConvFluxJ - projConvFluxIj);
    jacobianJj[0][0] = 0.5 * (-projConvFluxJ + projConvFluxIj);
  }
}
