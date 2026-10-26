/*!
 * \file adj_diffusion.cpp
 * \brief Implementation of adjoint diffusion numerics classes.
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

#include "../../../include/numerics/continuous_adjoint/adj_diffusion.hpp"

CAvgGradAdjFlow::CAvgGradAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config) : CNumerics(valNDim, valNVar, config) {
  unsigned short iDim;

  implicit = (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocityI = new su2double [nDim];
  velocityJ = new su2double [nDim];
  meanVelocity = new su2double [nDim];
  meanGradPhi = new su2double* [nDim];
  for (iDim = 0; iDim < nDim; iDim++)
    meanGradPhi[iDim] = new su2double [nDim];
  meanGradPsiE = new su2double [nDim];
  edgeVector = new su2double [nDim];

}

CAvgGradAdjFlow::~CAvgGradAdjFlow() {
  delete [] velocityI;
  delete [] velocityJ;
  delete [] meanVelocity;
  delete [] edgeVector;
  delete [] meanGradPsiE;
  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    delete [] meanGradPhi[iDim];
  delete [] meanGradPhi;
}

void CAvgGradAdjFlow::ComputeResidual(su2double *residualI, su2double *residualJ,
                                   su2double **jacobianIi, su2double **jacobianIj,
                                   su2double **jacobianJi, su2double **jacobianJj, CConfig *config) {
  unsigned short iDim, jDim;
  su2double sqVelI, viscDensI, xiDensI;
  su2double sqVelJ, viscDensJ, xiDensJ;
  su2double distIj2, dPhiEDn;

  su2double valPrandtlTurb     = config->GetPrandtlTurb();

  /*--- States in point i ---*/

  sqVelI = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim+1];
    sqVelI += 0.5*velocityI[iDim]*velocityI[iDim];
  }
  pressureI = vI[nDim+1];
  densityI = vI[nDim+2];
  enthalpyI = vI[nDim+3];
  soundSpeedI = sqrt(fabs(pressureI*gamma/densityI));

  /*--- Laminar and Eddy viscosity ---*/

  laminarViscosityI = vI[nDim+5];
  eddyViscosityI = vI[nDim+6];
  thermalConductivityI = vI[nDim+7];
  cpI = vI[nDim+8];

  viscDensI = (laminarViscosityI + eddyViscosityI) / densityI;
  xiDensI = gamma*(thermalConductivityI/cpI + eddyViscosityI/valPrandtlTurb) / densityI;

  /*--- States in point j ---*/

  sqVelJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityJ[iDim] = vJ[iDim+1];
    sqVelJ += 0.5*velocityJ[iDim]*velocityJ[iDim];
  }
  pressureJ = vJ[nDim+1];
  densityJ = vJ[nDim+2];
  enthalpyJ = vJ[nDim+3];
  soundSpeedJ = sqrt(fabs(pressureJ*gamma/densityJ));

  /*--- Laminar and Eddy viscosity ---*/

  laminarViscosityJ = vJ[nDim+5];
  eddyViscosityJ = vJ[nDim+6];
  thermalConductivityJ = vJ[nDim+7];
  cpJ = vJ[nDim+8];

  viscDensJ = (laminarViscosityJ + eddyViscosityJ) / densityJ;
  xiDensJ = gamma*(thermalConductivityJ/cpJ + eddyViscosityJ/valPrandtlTurb) / densityJ;

  /*--- Compute vector going from iPoint to jPoint ---*/

  distIj2 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
  }

  /*--- Average of the derivatives of the adjoint variables ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    meanGradPsiE[iDim] =  0.5*(psiVarGradI[nVar-1][iDim]+psiVarGradJ[nVar-1][iDim]);
    for (jDim = 0; jDim < nDim; jDim++)
      meanGradPhi[iDim][jDim] =  0.5*(psiVarGradI[iDim+1][jDim]+psiVarGradJ[iDim+1][jDim]);
  }

  dPhiEDn = 0;
  for (iDim = 0; iDim < nDim; iDim++)
    dPhiEDn += meanGradPsiE[iDim]*normal[iDim];

  /*--- Compute the viscous residual and jacobian ---*/

  GetAdjViscousFluxJac(pressureI, pressureJ, densityI, densityJ,
                        viscDensI, viscDensJ, velocityI, velocityJ, sqVelI, sqVelJ,
                        xiDensI, xiDensJ, meanGradPhi, meanGradPsiE,
                        dPhiEDn, normal, edgeVector, distIj2, residualI, residualJ,
                        jacobianIi, jacobianIj, jacobianJi, jacobianJj,
                        implicit);

}


CAvgGradCorrectedAdjFlow::CAvgGradCorrectedAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config) : CNumerics(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocityI = new su2double [nDim];
  velocityJ = new su2double [nDim];
  meanVelocity = new su2double [nDim];

  meanGradPsiVar = new su2double* [nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    meanGradPsiVar[iVar] = new su2double [nDim];

  edgeVector = new su2double [nDim];
  projMeanGradPsiVarEdge = new su2double [nVar];

  meanGradPhi = new su2double* [nDim];
  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    meanGradPhi[iDim] = new su2double [nDim];
  meanGradPsiE = new su2double [nDim];

}

CAvgGradCorrectedAdjFlow::~CAvgGradCorrectedAdjFlow() {

  delete [] velocityI;
  delete [] velocityJ;
  delete [] meanVelocity;
  delete [] edgeVector;
  delete [] projMeanGradPsiVarEdge;

  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    delete [] meanGradPsiVar[iVar];
  delete [] meanGradPsiVar;

  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    delete [] meanGradPhi[iDim];
  delete [] meanGradPhi;
  delete [] meanGradPsiE;

}

void CAvgGradCorrectedAdjFlow::ComputeResidual(su2double *residualI,
                                                su2double *residualJ,
                                                su2double **jacobianIi,
                                                su2double **jacobianIj,
                                                su2double **jacobianJi,
                                                su2double **jacobianJj,
                                                CConfig *config) {

  unsigned short iVar, iDim, jDim;
  su2double valDensityI, sqVelI, valPressureI, viscDensI, xiDensI;
  su2double valDensityJ, sqVelJ, valPressureJ, viscDensJ, xiDensJ;
  su2double distIj2, dPhiEDn;

  su2double valPrandtlTurb = config->GetPrandtlTurb();

  /*--- States in point i ---*/

  sqVelI = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim+1];
    sqVelI += 0.5*velocityI[iDim]*velocityI[iDim];
  }
  valPressureI = vI[nDim+1];
  valDensityI  = vI[nDim+2];
  enthalpyI = vI[nDim+3];

  /*--- Laminar and Eddy viscosity ---*/

  laminarViscosityI = vI[nDim+5];
  eddyViscosityI    = vI[nDim+6];
  thermalConductivityI = vI[nDim+7];
  cpI = vI[nDim+8];

  viscDensI = (laminarViscosityI + eddyViscosityI) / valDensityI;
  xiDensI   = gamma*(thermalConductivityI/cpI +
                      eddyViscosityI/valPrandtlTurb) / valDensityI;

  /*--- States in point j ---*/

  sqVelJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityJ[iDim] = vJ[iDim+1];
    sqVelJ += 0.5*velocityJ[iDim]*velocityJ[iDim];
  }
  valPressureJ = vJ[nDim+1];
  valDensityJ  = vJ[nDim+2];
  enthalpyJ = vJ[nDim+3];

  /*--- Laminar and Eddy viscosity ---*/

  laminarViscosityJ = vJ[nDim+5];
  eddyViscosityJ    = vJ[nDim+6];
  thermalConductivityJ = vJ[nDim+7];
  cpJ = vJ[nDim+8];

  viscDensJ = (laminarViscosityJ + eddyViscosityJ) / valDensityJ;
  xiDensJ   = gamma*(thermalConductivityJ/cpJ +
                      eddyViscosityJ/valPrandtlTurb) / valDensityJ;

  /*--- Compute vector going from iPoint to jPoint ---*/

  distIj2 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    meanVelocity[iDim] = 0.5*(velocityI[iDim]+velocityJ[iDim]);
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
  }

  /*--- Mean gradient approximation. Projection of the mean gradient in the direction of the edge, weiss correction ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    projMeanGradPsiVarEdge[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradPsiVar[iVar][iDim] = 0.5*(psiVarGradI[iVar][iDim] + psiVarGradJ[iVar][iDim]);
      projMeanGradPsiVarEdge[iVar] += meanGradPsiVar[iVar][iDim]*edgeVector[iDim];
    }
    for (iDim = 0; iDim < nDim; iDim++)
      meanGradPsiVar[iVar][iDim] -= (projMeanGradPsiVarEdge[iVar] -
                                      (psiJ[iVar]-psiI[iVar]))*edgeVector[iDim]/distIj2;
  }

  /*--- Average of the derivatives of the adjoint variables ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    meanGradPsiE[iDim] = meanGradPsiVar[nVar-1][iDim];
    for (jDim = 0; jDim < nDim; jDim++)
      meanGradPhi[iDim][jDim] = meanGradPsiVar[iDim+1][jDim];
  }

  dPhiEDn = 0;
  for (iDim = 0; iDim < nDim; iDim++)
    dPhiEDn += meanGradPsiE[iDim]*normal[iDim];

  /*--- Compute the viscous residual and jacobian ---*/

  GetAdjViscousFluxJac(valPressureI, valPressureJ, valDensityI, valDensityJ,
                        viscDensI, viscDensJ, velocityI, velocityJ, sqVelI, sqVelJ,
                        xiDensI, xiDensJ, meanGradPhi, meanGradPsiE,
                        dPhiEDn, normal, edgeVector, distIj2, residualI, residualJ,
                        jacobianIi, jacobianIj, jacobianJi, jacobianJj,
                        implicit);

}


CAvgGradAdjTurb::CAvgGradAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig *config) : CNumerics(valNDim, valNVar, config) {

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;
  edgeVector = new su2double [nDim];
  meanGradTurbPsi = new su2double* [nVar];
  projMeanGradTurbPsiKappa = new su2double [nVar];
  projMeanGradTurbPsiEdge = new su2double [nVar];
  projMeanGradTurbPsiCorrected = new su2double [nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    meanGradTurbPsi[iVar] = new su2double [nDim];
}

CAvgGradAdjTurb::~CAvgGradAdjTurb() {
  delete [] edgeVector;
  delete [] projMeanGradTurbPsiKappa;
  delete [] projMeanGradTurbPsiEdge;
  delete [] projMeanGradTurbPsiCorrected;
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    delete [] meanGradTurbPsi[iVar];
  }
  delete [] meanGradTurbPsi;
}

void CAvgGradAdjTurb::ComputeResidual(su2double *residual, su2double **jacobianI,
                                                su2double **jacobianJ, CConfig *config) {

  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  su2double sigma = 2./3.;
  su2double nuI, nuJ, nuE;
  su2double distIj2 = 0;
  su2double projVectorIj = 0;
  unsigned short iVar, iDim;

  /*--- Compute mean effective viscosity ---*/
  nuI = laminarViscosityI/uI[0];
  nuJ = laminarViscosityJ/uJ[0];
  nuE = 0.5*(nuI+nuJ+scalarVarI[0]+scalarVarJ[0])/sigma;

  /*--- Compute vector going from iPoint to jPoint ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
    projVectorIj += edgeVector[iDim]*normal[iDim];
  }
  projVectorIj = projVectorIj/distIj2;

  /*--- Mean gradient approximation ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    projMeanGradTurbPsiEdge[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradTurbPsi[iVar][iDim] = 0.5*(turbPsiGradI[iVar][iDim] + turbPsiGradJ[iVar][iDim]);
    }

    /*--- Projection of the corrected gradient ---*/
    projMeanGradTurbPsiCorrected[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++)
      projMeanGradTurbPsiCorrected[iVar] += meanGradTurbPsi[iVar][iDim]*normal[iDim];
  }

  residual[0] = -nuE*projMeanGradTurbPsiCorrected[0];

  if (implicit) {
    jacobianI[0][0] =  nuE*projVectorIj;
    jacobianJ[0][0] = -nuE*projVectorIj;
  }

}

void CAvgGradAdjTurb::ComputeResidual(su2double *residualI, su2double *residualJ,
                                                su2double **jacobianIi, su2double **jacobianIj,
                                                su2double **jacobianJi, su2double **jacobianJj, CConfig *config) {

  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  su2double sigma = 2./3.;
  su2double nuI, nuJ, nuEI, nuEJ;
  su2double distIj2 = 0;
  su2double projVectorIj = 0;
  unsigned short iVar, iDim;

  /*--- Compute mean effective viscosity ---*/
  nuI = laminarViscosityI/uI[0];
  nuJ = laminarViscosityJ/uJ[0];
  nuEI = (nuI+scalarVarI[0])/sigma;
  nuEJ = (nuJ+scalarVarJ[0])/sigma;

  /*--- Compute vector going from iPoint to jPoint ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
    projVectorIj += edgeVector[iDim]*normal[iDim];
  }
  projVectorIj = projVectorIj/distIj2; // to normalize vectors

  /*--- Mean gradient approximation ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    projMeanGradTurbPsiEdge[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradTurbPsi[iVar][iDim] = 0.5*(turbPsiGradI[iVar][iDim] + turbPsiGradJ[iVar][iDim]);
    }

    /*--- Projection of the corrected gradient ---*/
    projMeanGradTurbPsiCorrected[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++)
      projMeanGradTurbPsiCorrected[iVar] += meanGradTurbPsi[iVar][iDim]*normal[iDim];
  }

  residualI[0] = -nuEI*projMeanGradTurbPsiCorrected[0];
  residualJ[0] =  nuEJ*projMeanGradTurbPsiCorrected[0];

  if (implicit) {
    jacobianIi[0][0] =  nuEI*projVectorIj;
    jacobianIj[0][0] = -nuEI*projVectorIj;
    jacobianJi[0][0] = -nuEJ*projVectorIj;
    jacobianJj[0][0] =  nuEJ*projVectorIj;
  }

}

CAvgGradCorrectedAdjTurb::CAvgGradCorrectedAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig *config) : CNumerics(valNDim, valNVar, config) {

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;
  edgeVector = new su2double [nDim];
  meanGradTurbPsi = new su2double* [nVar];
  projMeanGradTurbPsiKappa = new su2double [nVar];
  projMeanGradTurbPsiEdge = new su2double [nVar];
  projMeanGradTurbPsiCorrected = new su2double [nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    meanGradTurbPsi[iVar] = new su2double [nDim];
}

CAvgGradCorrectedAdjTurb::~CAvgGradCorrectedAdjTurb() {
  delete [] edgeVector;
  delete [] projMeanGradTurbPsiKappa;
  delete [] projMeanGradTurbPsiEdge;
  delete [] projMeanGradTurbPsiCorrected;
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    delete [] meanGradTurbPsi[iVar];
  }
  delete [] meanGradTurbPsi;
}

void CAvgGradCorrectedAdjTurb::ComputeResidual(su2double *residual, su2double **jacobianI,
                                                 su2double **jacobianJ, CConfig *config) {

  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  su2double sigma = 2./3.;
  su2double nuI, nuJ, nuE;
  su2double distIj2 = 0;
  su2double projVectorIj = 0;
  unsigned short iVar, iDim;

  /*--- Compute mean effective viscosity ---*/
  nuI = laminarViscosityI/uI[0];
  nuJ = laminarViscosityJ/uJ[0];
  nuE = 0.5*(nuI+nuJ+scalarVarI[0]+scalarVarJ[0])/sigma;

  /*--- Compute vector going from iPoint to jPoint ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
    projVectorIj += edgeVector[iDim]*normal[iDim];
  }
  projVectorIj = projVectorIj/distIj2;

  /*--- Mean gradient approximation ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    projMeanGradTurbPsiEdge[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradTurbPsi[iVar][iDim] = 0.5*(turbPsiGradI[iVar][iDim] + turbPsiGradJ[iVar][iDim]);
      projMeanGradTurbPsiEdge[iVar] += meanGradTurbPsi[iVar][iDim]*edgeVector[iDim];
    }

    for (iDim = 0; iDim < nDim; iDim++)
      meanGradTurbPsi[iVar][iDim] -= (projMeanGradTurbPsiEdge[iVar] - (turbPsiJ[iVar]-turbPsiI[iVar]))*edgeVector[iDim]/distIj2;

    /*--- Projection of the corrected gradient ---*/
    projMeanGradTurbPsiCorrected[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++)
      projMeanGradTurbPsiCorrected[iVar] += meanGradTurbPsi[iVar][iDim]*normal[iDim];
  }

  residual[0] = -nuE*projMeanGradTurbPsiCorrected[0];

  if (implicit) {
    jacobianI[0][0] =  nuE*projVectorIj;
    jacobianJ[0][0] = -nuE*projVectorIj;
  }

}

void CAvgGradCorrectedAdjTurb::ComputeResidual(su2double *residualI, su2double *residualJ,
                                                su2double **jacobianIi, su2double **jacobianIj,
                                                su2double **jacobianJi, su2double **jacobianJj, CConfig *config) {

  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  su2double sigma = 2./3.;
  su2double nuI, nuJ, nuEI, nuEJ;
  su2double distIj2 = 0;
  su2double projVectorIj = 0;
  unsigned short iVar, iDim;

  /*--- Compute mean effective viscosity ---*/
  nuI = laminarViscosityI/uI[0];
  nuJ = laminarViscosityJ/uJ[0];
  nuEI = (nuI+scalarVarI[0])/sigma;
  nuEJ = (nuJ+scalarVarJ[0])/sigma;

  /*--- Compute vector going from iPoint to jPoint ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
    projVectorIj += edgeVector[iDim]*normal[iDim];
  }
  projVectorIj = projVectorIj/distIj2; // to normalize vectors

  /*--- Mean gradient approximation ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    projMeanGradTurbPsiEdge[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradTurbPsi[iVar][iDim] = 0.5*(turbPsiGradI[iVar][iDim] + turbPsiGradJ[iVar][iDim]);
      projMeanGradTurbPsiEdge[iVar] += meanGradTurbPsi[iVar][iDim]*edgeVector[iDim];
    }

    for (iDim = 0; iDim < nDim; iDim++)
      meanGradTurbPsi[iVar][iDim] -= (projMeanGradTurbPsiEdge[iVar] -
                                       (turbPsiJ[iVar]-turbPsiI[iVar]))*edgeVector[iDim]/distIj2;

    /*--- Projection of the corrected gradient ---*/
    projMeanGradTurbPsiCorrected[iVar] = 0.0;
    for (iDim = 0; iDim < nDim; iDim++)
      projMeanGradTurbPsiCorrected[iVar] += meanGradTurbPsi[iVar][iDim]*normal[iDim];
  }

  residualI[0] = -nuEI*projMeanGradTurbPsiCorrected[0];
  residualJ[0] =  nuEJ*projMeanGradTurbPsiCorrected[0];

  if (implicit) {
    jacobianIi[0][0] =  nuEI*projVectorIj;
    jacobianIj[0][0] = -nuEI*projVectorIj;
    jacobianJi[0][0] = -nuEJ*projVectorIj;
    jacobianJj[0][0] =  nuEJ*projVectorIj;
  }

}
