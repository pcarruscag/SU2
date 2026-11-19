/*!
 * \file fds.cpp
 * \brief Implementation of Flux-Difference-Splitting schemes.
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

#include "../../../../include/numerics/flow/convection/fds.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwFDSIncFlow::CUpwFDSIncFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  variableDensity = (config->GetVariableDensityModel());
  energy = config->GetEnergyEquation();
  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();

  flux = new su2double[nVar];
  diffV = new su2double[nVar];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  meanVelocity = new su2double[nDim];
  projFluxI = new su2double[nVar];
  projFluxJ = new su2double[nVar];
  lambda = new su2double[nVar];
  epsilon = new su2double[nVar];
  precon = new su2double*[nVar];
  invPreconA = new su2double*[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    precon[iVar] = new su2double[nVar];
    invPreconA[iVar] = new su2double[nVar];
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CUpwFDSIncFlow::~CUpwFDSIncFlow() {
  delete[] flux;
  delete[] diffV;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] meanVelocity;
  delete[] projFluxI;
  delete[] projFluxJ;
  delete[] lambda;
  delete[] epsilon;

  for (iVar = 0; iVar < nVar; iVar++) {
    delete[] precon[iVar];
    delete[] invPreconA[iVar];
  }
  delete[] precon;
  delete[] invPreconA;

  if (jacobianI != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++) {
      delete[] jacobianI[iVar];
      delete[] jacobianJ[iVar];
    }
    delete[] jacobianI;
    delete[] jacobianJ;
  }
}

CNumerics::ResidualType<> CUpwFDSIncFlow::ComputeResidual(const CConfig* config) {
  su2double valUI[5] = {0.0, 0.0, 0.0, 0.0, 0.0}, valUJ[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  su2double projGridVel = 0.0;

  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim + 10);
  AD::SetPreaccIn(vJ, nDim + 10);
  AD::SetPreaccIn(normal, nDim);
  if (dynamicGrid) {
    AD::SetPreaccIn(gridVelI, nDim);
    AD::SetPreaccIn(gridVelJ, nDim);
  }

  /*--- Face area (norm or the normal vector) ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  /*--- Compute the unit normal vector ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    unitNormal[iDim] = normal[iDim] / area;
  }

  /*--- Set primitive variables at points iPoint and jPoint ---*/

  pressureI = vI[0];
  pressureJ = vJ[0];
  temperatureI = vI[nDim + 1];
  temperatureJ = vJ[nDim + 1];
  densityIncI = vI[nDim + 2];
  densityIncJ = vJ[nDim + 2];
  betaInc2I = vI[nDim + 4];
  betaInc2J = vJ[nDim + 4];
  cpI = vI[nDim + 8];
  cpJ = vJ[nDim + 8];
  enthalpyI = vI[nDim + 3];
  enthalpyJ = vJ[nDim + 3];

  projVelocity = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim + 1];
    velocityJ[iDim] = vJ[iDim + 1];
    meanVelocity[iDim] = 0.5 * (velocityI[iDim] + velocityJ[iDim]);
    projVelocity += meanVelocity[iDim] * normal[iDim];
  }

  /*--- Projected velocity adjustment due to mesh motion ---*/

  if (dynamicGrid) {
    projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    }
    projVelocity -= projGridVel;
  }

  /*--- Mean variables at points iPoint and jPoint ---*/

  meanDensity = 0.5 * (densityIncI + densityIncJ);
  meanPressure = 0.5 * (pressureI + pressureJ);
  meanBetaInc2 = 0.5 * (betaInc2I + betaInc2J);
  meanEnthalpy = 0.5 * (enthalpyI + enthalpyJ);
  meanCp = 0.5 * (cpI + cpJ);
  meanTemperature = 0.5 * (temperatureI + temperatureJ);

  /*--- Artificial sound speed based on eigs of preconditioned system ---*/

  meanSoundSpeed = sqrt(meanBetaInc2 * area * area);

  /*--- We need the derivative of the equation of state to build the
   preconditioning matrix. For now, the only option is the ideal gas
   law, but in the future, dRhodT should be in the fluid model. ---*/

  meandRhodh = 0.0;
  dRhodhI = 0.0;
  dRhodhJ = 0.0;
  if (variableDensity) {
    meandRhodh = -meanDensity / (meanTemperature * meanCp);
    dRhodhI = -densityIncI / (temperatureI * cpI);
    dRhodhJ = -densityIncJ / (temperatureJ * cpJ);
  }

  /*--- Compute ProjFlux_i ---*/

  GetInviscidIncProjFlux(&densityIncI, velocityI, &pressureI, &betaInc2I, &enthalpyI, normal, projFluxI);

  /*--- Compute ProjFlux_j ---*/

  GetInviscidIncProjFlux(&densityIncJ, velocityJ, &pressureJ, &betaInc2J, &enthalpyJ, normal, projFluxJ);

  /*--- Eigenvalues of the preconditioned system ---*/

  if (nDim == 2) {
    lambda[0] = projVelocity;
    lambda[1] = projVelocity;
    lambda[2] = projVelocity - meanSoundSpeed;
    lambda[3] = projVelocity + meanSoundSpeed;
  }
  if (nDim == 3) {
    lambda[0] = projVelocity;
    lambda[1] = projVelocity;
    lambda[2] = projVelocity;
    lambda[3] = projVelocity - meanSoundSpeed;
    lambda[4] = projVelocity + meanSoundSpeed;
  }

  /*--- Absolute value of the eigenvalues ---*/

  for (iVar = 0; iVar < nVar; iVar++) lambda[iVar] = fabs(lambda[iVar]);

  /*--- Build the preconditioning matrix using mean values ---*/
  GetPreconditioner(&meanDensity, meanVelocity, &meanBetaInc2, &meanEnthalpy, &meandRhodh, precon);

  /*--- Build the absolute value of the preconditioned Jacobian, i.e.,
   |A_precon| = P x |Lambda| x inv(P), where P diagonalizes the matrix
   inv(Precon) x dF/dV and Lambda is the diag. matrix of its eigenvalues. ---*/

  GetPreconditionedProjJac(&meanDensity, lambda, &meanBetaInc2, unitNormal, invPreconA);

  /*--- Difference of primitive variables at iPoint and jPoint ---*/

  diffV[0] = pressureJ - pressureI;
  for (iDim = 0; iDim < nDim; iDim++) diffV[iDim + 1] = velocityJ[iDim] - velocityI[iDim];
  diffV[nDim + 1] = enthalpyJ - enthalpyI;

  /*--- Build the inviscid Jacobian w.r.t. the primitive variables ---*/

  if (implicit) {
    GetInviscidIncProjJac(&densityIncI, velocityI, &betaInc2I, &enthalpyI, &dRhodhI, normal, 0.5, jacobianI);
    GetInviscidIncProjJac(&densityIncJ, velocityJ, &betaInc2J, &enthalpyJ, &dRhodhJ, normal, 0.5, jacobianJ);
  }

  /*--- Compute dissipation as Precon x |A_precon| x dV. If implicit,
   store Precon x |A_precon| from dissipation term. ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    flux[iVar] = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
    for (jVar = 0; jVar < nVar; jVar++) {
      projModJacTensorIj = 0.0;
      for (kVar = 0; kVar < nVar; kVar++) projModJacTensorIj += precon[iVar][kVar] * invPreconA[kVar][jVar];
      flux[iVar] -= 0.5 * projModJacTensorIj * diffV[jVar];
      if (implicit) {
        jacobianI[iVar][jVar] += 0.5 * projModJacTensorIj;
        jacobianJ[iVar][jVar] -= 0.5 * projModJacTensorIj;
      }
    }
  }

  /*--- Corrections due to grid motion ---*/
  if (dynamicGrid) {
    /*--- Recompute conservative variables ---*/

    valUI[0] = densityIncI;
    valUJ[0] = densityIncJ;
    for (iDim = 0; iDim < nDim; iDim++) {
      valUI[iDim + 1] = densityIncI * velocityI[iDim];
      valUJ[iDim + 1] = densityIncJ * velocityJ[iDim];
    }
    valUI[nDim + 1] = densityIncI * enthalpyI;
    valUJ[nDim + 1] = densityIncJ * enthalpyJ;

    projVelocity = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projVelocity += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];

    /*--- Residual contributions ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      flux[iVar] -= projVelocity * 0.5 * (valUI[iVar] + valUJ[iVar]);
    }

    /*--- Jacobian contributions w.r.t. (p, u, h) ---*/
    if (implicit) {
      jacobianI[0][nDim + 1] -= 0.5 * projVelocity * dRhodhI;
      jacobianJ[0][nDim + 1] -= 0.5 * projVelocity * dRhodhJ;
      for (iDim = 0; iDim < nDim; iDim++) {
        jacobianI[iDim + 1][iDim + 1] -= 0.5 * projVelocity * densityIncI;
        jacobianJ[iDim + 1][iDim + 1] -= 0.5 * projVelocity * densityIncJ;
        jacobianI[iDim + 1][nDim + 1] -= 0.5 * projVelocity * dRhodhI * velocityI[iDim];
        jacobianJ[iDim + 1][nDim + 1] -= 0.5 * projVelocity * dRhodhJ * velocityJ[iDim];
      }
      jacobianI[nDim + 1][nDim + 1] -= 0.5 * projVelocity * (densityIncI + dRhodhI * enthalpyI);
      jacobianJ[nDim + 1][nDim + 1] -= 0.5 * projVelocity * (densityIncJ + dRhodhJ * enthalpyJ);
    }
  }

  if (!energy) {
    flux[nDim + 1] = 0.0;
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianI[iVar][nDim + 1] = 0.0;
        jacobianJ[iVar][nDim + 1] = 0.0;

        jacobianI[nDim + 1][iVar] = 0.0;
        jacobianJ[nDim + 1][iVar] = 0.0;
      }
    }
  }

  AD::SetPreaccOut(flux, nVar);
  AD::EndPreacc();

  return ResidualType<>(flux, jacobianI, jacobianJ);
}
