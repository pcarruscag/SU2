/*!
 * \file centered.cpp
 * \brief Implementations of centered schemes.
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

#include "../../../../include/numerics/flow/convection/centered.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CCentLaxIncFlow::CCentLaxIncFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  variableDensity = ((config->GetKindDensityModel() == IncDensitymodel::VARIABLE) ||
                     (config->GetKindDensityModel() == IncDensitymodel::FLAMELET));
  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();
  fixFactor = config->GetCentIncJacFixFactor();
  energy = config->GetEnergyEquation();

  /*--- Artificial dissipation part ---*/

  paramP = 0.3;
  paramKappa0 = config->GetKappa1stFlow();

  /*--- Allocate some structures ---*/

  diffV = new su2double[nVar];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  meanVelocity = new su2double[nDim];
  projFlux = new su2double[nVar];
  precon = new su2double*[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    precon[iVar] = new su2double[nVar];
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CCentLaxIncFlow::~CCentLaxIncFlow() {
  delete[] diffV;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] meanVelocity;
  delete[] projFlux;

  for (iVar = 0; iVar < nVar; iVar++) delete[] precon[iVar];
  delete[] precon;

  if (jacobianI != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++) {
      delete[] jacobianI[iVar];
      delete[] jacobianJ[iVar];
    }
    delete[] jacobianI;
    delete[] jacobianJ;
  }
}

CNumerics::ResidualType<> CCentLaxIncFlow::ComputeResidual(const CConfig* config) {
  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  su2double valUI[5] = {0.0}, valUJ[5] = {0.0};
  su2double projGridVel = 0.0, projVelocity = 0.0;

  /*--- Primitive variables at point i and j ---*/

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

  area = 0.0;
  sqVelI = 0.0;
  sqVelJ = 0.0;
  projVelocityI = 0.0;
  projVelocityJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim + 1];
    velocityJ[iDim] = vJ[iDim + 1];
    meanVelocity[iDim] = 0.5 * (velocityI[iDim] + velocityJ[iDim]);
    sqVelI += 0.5 * velocityI[iDim] * velocityI[iDim];
    sqVelJ += 0.5 * velocityJ[iDim] * velocityJ[iDim];
    projVelocityI += velocityI[iDim] * normal[iDim];
    projVelocityJ += velocityJ[iDim] * normal[iDim];
    area += normal[iDim] * normal[iDim];
  }
  area = sqrt(area);

  /*--- Compute mean values of the variables ---*/

  meanDensity = 0.5 * (densityIncI + densityIncJ);
  meanPressure = 0.5 * (pressureI + pressureJ);
  meanBetaInc2 = 0.5 * (betaInc2I + betaInc2J);
  meanEnthalpy = 0.5 * (enthalpyI + enthalpyJ);
  meanCp = 0.5 * (cpI + cpJ);
  meanTemperature = 0.5 * (temperatureI + temperatureJ);

  /*--- We need the derivative of the equation of state to build the
   preconditioning matrix. For now, the only option is the ideal gas
   law, but in the future, dRhodT should be in the fluid model. ---*/

  meandRhodh = 0.0;
  if (variableDensity) {
    meandRhodh = -meanDensity / (meanTemperature * meanCp);
  }

  /*--- Get projected flux tensor ---*/

  GetInviscidIncProjFlux(&meanDensity, meanVelocity, &meanPressure, &meanBetaInc2, &meanEnthalpy, normal, projFlux);

  /*--- Jacobians of the inviscid flux ---*/

  if (implicit) {
    GetInviscidIncProjJac(&meanDensity, meanVelocity, &meanBetaInc2, &meanEnthalpy, &meandRhodh, normal, 0.5,
                          jacobianI);
    for (iVar = 0; iVar < nVar; iVar++) {
      for (jVar = 0; jVar < nVar; jVar++) {
        jacobianJ[iVar][jVar] = jacobianI[iVar][jVar];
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

    for (iDim = 0; iDim < nDim; iDim++) projVelocity += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];

    /*--- Residual contributions ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      projFlux[iVar] -= projVelocity * 0.5 * (valUI[iVar] + valUJ[iVar]);
    }

    /*--- Jacobian contributions w.r.t. (p, u, h) ---*/
    if (implicit) {
      su2double dRhodhI = 0.0, dRhodhJ = 0.0;
      if (variableDensity) {
        dRhodhI = -densityIncI / (temperatureI * cpI);
        dRhodhJ = -densityIncJ / (temperatureJ * cpJ);
      }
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

  /*--- Computes differences btw. conservative variables ---*/

  for (iVar = 0; iVar < nVar - 1; iVar++) diffV[iVar] = vI[iVar] - vJ[iVar];
  diffV[nVar - 1] = enthalpyI - enthalpyJ;

  /*--- Build the preconditioning matrix using mean values ---*/

  GetPreconditioner(&meanDensity, meanVelocity, &meanBetaInc2, &meanEnthalpy, &meandRhodh, precon);

  /*--- Compute the local espectral radius of the preconditioned system
   and the stretching factor. ---*/

  soundSpeedI = sqrt(betaInc2I * area * area);
  soundSpeedJ = sqrt(betaInc2J * area * area);

  /*--- Projected velocity adjustment due to mesh motion ---*/

  if (dynamicGrid) {
    projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    }
    projVelocityI -= projGridVel;
    projVelocityJ -= projGridVel;
  }

  localLambdaI = fabs(projVelocityI) + soundSpeedI;
  localLambdaJ = fabs(projVelocityJ) + soundSpeedJ;

  meanLambda = 0.5 * (localLambdaI + localLambdaJ);

  phiI = pow(lambdaI / (4.0 * meanLambda), paramP);
  phiJ = pow(lambdaJ / (4.0 * meanLambda), paramP);

  stretchingFactor = 4.0 * phiI * phiJ / (phiI + phiJ);

  sc0 = 3.0 * (su2double(neighborI) + su2double(neighborJ)) / (su2double(neighborI) * su2double(neighborJ));
  epsilon0 = paramKappa0 * sc0 * su2double(nDim) / 3.0;

  /*--- Compute viscous part of the residual ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      projFlux[iVar] += precon[iVar][jVar] * epsilon0 * diffV[jVar] * stretchingFactor * meanLambda;
      if (implicit) {
        jacobianI[iVar][jVar] += fixFactor * precon[iVar][jVar] * epsilon0 * stretchingFactor * meanLambda;
        jacobianJ[iVar][jVar] -= fixFactor * precon[iVar][jVar] * epsilon0 * stretchingFactor * meanLambda;
      }
    }
  }

  /*--- Remove energy contributions if we aren't solving the energy equation. ---*/

  if (!energy) {
    projFlux[nDim + 1] = 0.0;
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianI[iVar][nDim + 1] = 0.0;
        jacobianJ[iVar][nDim + 1] = 0.0;

        jacobianI[nDim + 1][iVar] = 0.0;
        jacobianJ[nDim + 1][iVar] = 0.0;
      }
    }
  }

  return ResidualType<>(projFlux, jacobianI, jacobianJ);
}

CCentJSTIncFlow::CCentJSTIncFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  variableDensity = (config->GetVariableDensityModel());
  energy = config->GetEnergyEquation();
  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();
  fixFactor = config->GetCentIncJacFixFactor();

  /*--- Artifical dissipation part ---*/

  paramP = 0.3;
  paramKappa2 = config->GetKappa2ndFlow();
  paramKappa4 = config->GetKappa4thFlow();

  /*--- Allocate some structures ---*/

  diffV = new su2double[nVar];
  diffLapl = new su2double[nVar];
  velocityI = new su2double[nDim];
  velocityJ = new su2double[nDim];
  meanVelocity = new su2double[nDim];
  projFlux = new su2double[nVar];
  precon = new su2double*[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    precon[iVar] = new su2double[nVar];
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CCentJSTIncFlow::~CCentJSTIncFlow() {
  delete[] diffV;
  delete[] diffLapl;
  delete[] velocityI;
  delete[] velocityJ;
  delete[] meanVelocity;
  delete[] projFlux;

  for (iVar = 0; iVar < nVar; iVar++) delete[] precon[iVar];
  delete[] precon;

  if (jacobianI != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++) {
      delete[] jacobianI[iVar];
      delete[] jacobianJ[iVar];
    }
    delete[] jacobianI;
    delete[] jacobianJ;
  }
}

CNumerics::ResidualType<> CCentJSTIncFlow::ComputeResidual(const CConfig* config) {
  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  su2double valUI[5] = {0.0}, valUJ[5] = {0.0};
  su2double projGridVel = 0.0;
  bool ld2Scheme = (config->GetKindCenteredFlow() == CENTERED::LD2);
  const su2double alphaLD2 = 0.36;

  /*--- Primitive variables at point i and j ---*/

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

  area = 0.0;
  sqVelI = 0.0;
  sqVelJ = 0.0;
  projVelocityI = 0.0;
  projVelocityJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim + 1];
    velocityJ[iDim] = vJ[iDim + 1];
    meanVelocity[iDim] = 0.5 * (velocityI[iDim] + velocityJ[iDim]);
    sqVelI += 0.5 * velocityI[iDim] * velocityI[iDim];
    sqVelJ += 0.5 * velocityJ[iDim] * velocityJ[iDim];
    projVelocityI += velocityI[iDim] * normal[iDim];
    projVelocityJ += velocityJ[iDim] * normal[iDim];
    area += normal[iDim] * normal[iDim];
  }
  area = sqrt(area);

  /*--- Compute mean values of the variables ---*/

  meanDensity = 0.5 * (densityIncI + densityIncJ);
  meanPressure = 0.5 * (pressureI + pressureJ);
  meanBetaInc2 = 0.5 * (betaInc2I + betaInc2J);
  meanEnthalpy = 0.5 * (enthalpyI + enthalpyJ);
  meanCp = 0.5 * (cpI + cpJ);
  meanTemperature = 0.5 * (temperatureI + temperatureJ);

  if (ld2Scheme) {
    su2double dIj[3] = {0.0};
    GeometryToolbox::Distance(nDim, coordJ, coordI, dIj);
    su2double diffPresGrad[3] = {0.0};
    for (iDim = 0; iDim < nDim; iDim++) {
      diffPresGrad[iDim] = primVarGradI[0][iDim] - primVarGradJ[0][iDim];
      su2double diffVelGrad[3];
      for (unsigned short jDim = 0; jDim < nDim; jDim++) {
        diffVelGrad[jDim] = primVarGradI[iDim + 1][jDim] - primVarGradJ[iDim + 1][jDim];
      }
      meanVelocity[iDim] += 0.5 * alphaLD2 * GeometryToolbox::DotProduct(nDim, diffVelGrad, dIj);
    }
    meanPressure += 0.5 * alphaLD2 * GeometryToolbox::DotProduct(nDim, diffPresGrad, dIj);
  }

  /*--- We need the derivative of the equation of state to build the
   preconditioning matrix. For now, the only option is the ideal gas
   law, but in the future, dRhodT should be in the fluid model. ---*/

  meandRhodh = 0.0;
  if (variableDensity) {
    meandRhodh = -meanDensity / (meanTemperature * meanCp);
  }

  /*--- Get projected flux tensor ---*/

  GetInviscidIncProjFlux(&meanDensity, meanVelocity, &meanPressure, &meanBetaInc2, &meanEnthalpy, normal, projFlux);

  /*--- Jacobians of the inviscid flux ---*/

  if (implicit) {
    GetInviscidIncProjJac(&meanDensity, meanVelocity, &meanBetaInc2, &meanEnthalpy, &meandRhodh, normal, 0.5,
                          jacobianI);
    for (iVar = 0; iVar < nVar; iVar++) {
      for (jVar = 0; jVar < nVar; jVar++) {
        jacobianJ[iVar][jVar] = jacobianI[iVar][jVar];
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

    su2double projVelocity = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) projVelocity += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];

    /*--- Residual contributions ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      projFlux[iVar] -= projVelocity * 0.5 * (valUI[iVar] + valUJ[iVar]);
    }

    /*--- Jacobian contributions w.r.t. (p, u, h) ---*/
    if (implicit) {
      su2double dRhodhI = 0.0, dRhodhJ = 0.0;
      if (variableDensity) {
        dRhodhI = -densityIncI / (temperatureI * cpI);
        dRhodhJ = -densityIncJ / (temperatureJ * cpJ);
      }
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

  /*--- Computes differences between Laplacians and conservative variables ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    diffLapl[iVar] = undLaplI[iVar] - undLaplJ[iVar];
    if (iVar == nVar - 1) {
      diffV[iVar] = enthalpyI - enthalpyJ;
    } else {
      diffV[iVar] = vI[iVar] - vJ[iVar];
    }
  }

  /*--- Build the preconditioning matrix using mean values ---*/

  GetPreconditioner(&meanDensity, meanVelocity, &meanBetaInc2, &meanEnthalpy, &meandRhodh, precon);

  /*--- Compute the local spectral radius of the preconditioned system
   and the stretching factor. ---*/

  /*--- Projected velocity adjustment due to mesh motion ---*/

  if (dynamicGrid) {
    projGridVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projGridVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
    }
    projVelocityI -= projGridVel;
    projVelocityJ -= projGridVel;
  }

  soundSpeedI = sqrt(betaInc2I * area * area);
  soundSpeedJ = sqrt(betaInc2J * area * area);

  localLambdaI = fabs(projVelocityI) + soundSpeedI;
  localLambdaJ = fabs(projVelocityJ) + soundSpeedJ;

  meanLambda = 0.5 * (localLambdaI + localLambdaJ);

  phiI = pow(lambdaI / (4.0 * meanLambda), paramP);
  phiJ = pow(lambdaJ / (4.0 * meanLambda), paramP);

  stretchingFactor = 4.0 * phiI * phiJ / (phiI + phiJ);

  sc2 = 3.0 * (su2double(neighborI) + su2double(neighborJ)) / (su2double(neighborI) * su2double(neighborJ));
  sc4 = sc2 * sc2 / 4.0;

  epsilon2 = paramKappa2 * 0.5 * (sensorI + sensorJ) * sc2;
  epsilon4 = max(0.0, paramKappa4 - epsilon2) * sc4;

  /*--- Compute viscous part of the residual ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      projFlux[iVar] +=
          precon[iVar][jVar] * (epsilon2 * diffV[jVar] - epsilon4 * diffLapl[jVar]) * stretchingFactor * meanLambda;
      if (implicit) {
        jacobianI[iVar][jVar] += fixFactor * precon[iVar][jVar] * (epsilon2 + epsilon4 * su2double(neighborI + 1)) *
                                 stretchingFactor * meanLambda;
        jacobianJ[iVar][jVar] -= fixFactor * precon[iVar][jVar] * (epsilon2 + epsilon4 * su2double(neighborJ + 1)) *
                                 stretchingFactor * meanLambda;
      }
    }
  }

  /*--- Remove energy contributions if not solving the energy equation. ---*/

  if (!energy) {
    projFlux[nDim + 1] = 0.0;
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianI[iVar][nDim + 1] = 0.0;
        jacobianJ[iVar][nDim + 1] = 0.0;

        jacobianI[nDim + 1][iVar] = 0.0;
        jacobianJ[nDim + 1][iVar] = 0.0;
      }
    }
  }

  return ResidualType<>(projFlux, jacobianI, jacobianJ);
}
