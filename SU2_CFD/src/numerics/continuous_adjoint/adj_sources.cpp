/*!
 * \file adj_sources.cpp
 * \brief Implementation of adjoint source numerics classes.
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

#include "../../../include/numerics/continuous_adjoint/adj_sources.hpp"

CSourceAxisymmetricAdjFlow::CSourceAxisymmetricAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {}

CSourceAxisymmetricAdjFlow::~CSourceAxisymmetricAdjFlow() = default;

void CSourceAxisymmetricAdjFlow::ComputeResidual(su2double* residual, su2double** jacobianIi, CConfig* config) {
  su2double yinv;
  su2double jacobianAxisymmetric[4][4];

  if (coordI[1] > 0.0)
    yinv = 1.0 / coordI[1];
  else
    yinv = 0.0;

  jacobianAxisymmetric[0][0] = 0;
  jacobianAxisymmetric[0][1] = 0;
  jacobianAxisymmetric[0][2] = 1.;
  jacobianAxisymmetric[0][3] = 0;

  jacobianAxisymmetric[1][0] = -uI[1] * uI[2] / (uI[0] * uI[0]);
  jacobianAxisymmetric[1][1] = uI[2] / uI[0];
  jacobianAxisymmetric[1][2] = uI[1] / uI[0];
  jacobianAxisymmetric[1][3] = 0;

  jacobianAxisymmetric[2][0] = -uI[2] * uI[2] / (uI[0] * uI[0]);
  jacobianAxisymmetric[2][1] = 0;
  jacobianAxisymmetric[2][2] = 2 * uI[2] / uI[0];
  jacobianAxisymmetric[2][3] = 0;

  jacobianAxisymmetric[3][0] = -gamma * uI[2] * uI[3] / (uI[0] * uI[0]) +
                               (gamma - 1) * uI[2] * (uI[1] * uI[1] + uI[2] * uI[2]) / (uI[0] * uI[0] * uI[0]);
  jacobianAxisymmetric[3][1] = -(gamma - 1) * uI[2] * uI[1] / (uI[0] * uI[0]);
  jacobianAxisymmetric[3][2] =
      gamma * uI[3] / uI[0] -
      1 / 2 * (gamma - 1) * ((uI[1] * uI[1] + uI[2] * uI[2]) / (uI[0] * uI[0]) + 2 * uI[2] * uI[2] / (uI[0] * uI[0]));
  jacobianAxisymmetric[3][3] = gamma * uI[2] / uI[0];

  for (int iVar = 0; iVar < 4; iVar++)
    for (int jVar = 0; jVar < 4; jVar++) jacobianAxisymmetric[iVar][jVar] *= yinv * volume;

  /* -- Residual = transpose(Jacobian) * psi --*/
  for (int iVar = 0; iVar < nVar; iVar++) {
    residual[iVar] = 0.0;
    for (int jVar = 0; jVar < nVar; jVar++) {
      residual[iVar] += jacobianAxisymmetric[jVar][iVar] * psiI[jVar];
      jacobianIi[iVar][jVar] = jacobianAxisymmetric[jVar][iVar];
    }
  }
}

CSourceConservativeAdjFlow::CSourceConservativeAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocity = new su2double[nDim];
  residualI = new su2double[nVar];
  residualJ = new su2double[nVar];
  meanResidual = new su2double[nVar];

  meanPrimVarGrad = new su2double*[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) meanPrimVarGrad[iVar] = new su2double[nDim];
}

CSourceConservativeAdjFlow::~CSourceConservativeAdjFlow() {
  delete[] meanResidual;
  delete[] residualJ;
  delete[] residualI;
  delete[] velocity;

  for (unsigned short iVar = 0; iVar < nVar; iVar++) delete[] meanPrimVarGrad[iVar];
  delete[] meanPrimVarGrad;
}

void CSourceConservativeAdjFlow::ComputeResidual(su2double* residual, CConfig* config) {
  unsigned short iDim, jDim, iVar;
  su2double rho, nu, ji, fv1, fv2, omega, shat, distSq, ji2, ji3, oneOOneplusJifv1;
  su2double r, g, g6, glim, dfwG, dgR, drNuhat, drShat, msCoeff, invOmega;

  su2double cv13 = 7.1 * 7.1 * 7.1;
  su2double k2 = 0.41 * 0.41;
  su2double cb1 = 0.1355;
  su2double cw2 = 0.3;
  su2double cw36 = pow(2.0, 6.0);
  su2double sigma = 2. / 3.;
  su2double cb2 = 0.622;
  su2double cw1 = cb1 / k2 + (1 + cb2) / sigma;

  for (iVar = 0; iVar < nVar; iVar++) {
    residualI[iVar] = 0.0;
    residualJ[iVar] = 0.0;
  }

  /*--- iPoint ---*/

  /*--- Density and velocities ---*/

  rho = uI[0];
  for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = uI[iDim + 1] / rho;

  /*--- Vorticity ---*/

  omega = (primVarGradI[1][1] - primVarGradI[2][0]) * (primVarGradI[1][1] - primVarGradI[2][0]);
  if (nDim == 3)
    omega += (primVarGradI[1][2] - primVarGradI[3][0]) * (primVarGradI[1][2] - primVarGradI[3][0]) +
             (primVarGradI[2][2] - primVarGradI[3][1]) * (primVarGradI[2][2] - primVarGradI[3][1]);
  omega = sqrt(omega);
  invOmega = 1.0 / (omega + TURB_EPS);

  /*--- Compute msCoeff -> coming from partial derivatives ---*/

  msCoeff = 0.0;
  if (distI > 0) {
    distSq = distI * distI;
    nu = laminarViscosityI / rho;
    ji = scalarVarI[0] / nu;
    ji2 = ji * ji;
    ji3 = ji2 * ji;
    fv1 = ji3 / (ji3 + cv13);
    oneOOneplusJifv1 = 1.0 / (1.0 + ji * fv1);
    fv2 = 1.0 - ji * oneOOneplusJifv1;
    shat = max(omega + scalarVarI[0] * fv2 / (k2 * distSq), TURB_EPS);

    r = min(scalarVarI[0] / (shat * k2 * distSq), 10.);
    g = r + cw2 * (pow(r, 6.) - r);
    g6 = pow(g, 6.);
    glim = pow((1 + cw36) / (g6 + cw36), 1. / 6.);

    dfwG = glim * cw36 / (g6 + cw36);
    dgR = 1.0 + cw2 * (6.0 * pow(r, 5.0) - 1.0);
    drNuhat = 1.0 / (shat * k2 * distSq);
    drShat = -drNuhat * scalarVarI[0] / shat;

    msCoeff = (cb1 * scalarVarI[0] - cw1 * scalarVarI[0] * scalarVarI[0] / distSq * dfwG * dgR * drShat);
  }
  msCoeff *= turbPsiI[0] * invOmega / rho;

  /*--- Compute residual of iPoint ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    for (jDim = 0; jDim < nDim; jDim++) {
      residualI[0] -= msCoeff * (velocity[jDim] * primVarGradI[jDim + 1][iDim] * normal[iDim] -
                                 velocity[jDim] * primVarGradI[iDim + 1][jDim] * normal[iDim]);
      residualI[iDim + 1] +=
          msCoeff * (primVarGradI[iDim + 1][jDim] * normal[jDim] - primVarGradI[jDim + 1][iDim] * normal[jDim]);
    }
  }

  /*--- jPoint ---*/

  /*--- Density and velocities ---*/

  rho = uJ[0];
  for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = uJ[iDim + 1] / rho;

  /*--- Vorticity ---*/

  omega = (primVarGradJ[1][1] - primVarGradJ[2][0]) * (primVarGradJ[1][1] - primVarGradJ[2][0]);
  if (nDim == 3)
    omega += (primVarGradJ[1][2] - primVarGradJ[3][0]) * (primVarGradJ[1][2] - primVarGradJ[3][0]) +
             (primVarGradJ[2][2] - primVarGradJ[3][1]) * (primVarGradJ[2][2] - primVarGradJ[3][1]);
  omega = sqrt(omega);
  invOmega = 1.0 / (omega + TURB_EPS);

  /*--- Compute msCoeff -> coming from partial derivatives ---*/

  msCoeff = 0.0;
  if (distJ > 0) {
    distSq = distJ * distJ;
    nu = laminarViscosityJ / rho;
    ji = scalarVarJ[0] / nu;
    ji2 = ji * ji;
    ji3 = ji2 * ji;
    fv1 = ji3 / (ji3 + cv13);
    oneOOneplusJifv1 = 1.0 / (1.0 + ji * fv1);
    fv2 = 1.0 - ji * oneOOneplusJifv1;
    shat = max(omega + scalarVarJ[0] * fv2 / (k2 * distSq), TURB_EPS);

    r = min(scalarVarJ[0] / (shat * k2 * distSq), 10.);
    g = r + cw2 * (pow(r, 6.) - r);
    g6 = pow(g, 6.);
    glim = pow((1 + cw36) / (g6 + cw36), 1. / 6.);

    dfwG = glim * cw36 / (g6 + cw36);
    dgR = 1.0 + cw2 * (6.0 * pow(r, 5.0) - 1.0);
    drNuhat = 1.0 / (shat * k2 * distSq);
    drShat = -drNuhat * scalarVarJ[0] / shat;

    msCoeff = (cb1 * scalarVarJ[0] - cw1 * scalarVarJ[0] * scalarVarJ[0] / distSq * dfwG * dgR * drShat);
  }
  msCoeff *= turbPsiJ[0] * invOmega / rho;

  /*--- Compute residual of jPoint ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    for (jDim = 0; jDim < nDim; jDim++) {
      residualJ[0] -= msCoeff * (velocity[jDim] * primVarGradJ[jDim + 1][iDim] * normal[iDim] -
                                 velocity[jDim] * primVarGradJ[iDim + 1][jDim] * normal[iDim]);
      residualJ[iDim + 1] +=
          msCoeff * (primVarGradJ[iDim + 1][jDim] * normal[jDim] - primVarGradJ[jDim + 1][iDim] * normal[jDim]);
    }
  }

  /*--- Compute the mean residual ---*/

  for (iVar = 0; iVar < nVar; iVar++) residual[iVar] = 0.5 * (residualI[iVar] + residualJ[iVar]);
}

CSourceRotatingFrameAdjFlow::CSourceRotatingFrameAdjFlow(unsigned short valNDim, unsigned short valNVar,
                                                         CConfig* config)
    : CNumerics(valNDim, valNVar, config) {}

CSourceRotatingFrameAdjFlow::~CSourceRotatingFrameAdjFlow() = default;

void CSourceRotatingFrameAdjFlow::ComputeResidual(su2double* residual, su2double** jacobianI, CConfig* config) {
  unsigned short iDim, iVar, jVar;
  su2double omega[3] = {0, 0, 0}, phi[3] = {0, 0, 0};
  bool implicit = (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);

  /*--- Retrieve the angular velocity vector from config. ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    omega[iDim] = config->GetRotationRate(iDim) / config->GetOmegaRef();
  }

  /*--- Get the adjoint velocity vector at the current node. ---*/

  for (iDim = 0; iDim < nDim; iDim++) phi[iDim] = psiI[iDim + 1];

  /*--- Compute the source term as the Jacobian of the rotating frame
   source term multiplied by the adjoint state and the dual cell volume. ---*/

  if (nDim == 2) {
    residual[0] = 0.0;
    residual[1] = omega[2] * phi[1] * volume;
    residual[2] = -omega[2] * phi[0] * volume;
    residual[3] = 0.0;
  } else {
    residual[0] = 0.0;
    residual[1] = (omega[2] * phi[1] - omega[1] * phi[2]) * volume;
    residual[2] = (omega[0] * phi[2] - omega[2] * phi[0]) * volume;
    residual[3] = (omega[1] * phi[0] - omega[0] * phi[1]) * volume;
    residual[4] = 0.0;
  }

  /*--- Calculate the source term Jacobian ---*/

  if (implicit) {
    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;
    if (nDim == 2) {
      jacobianI[1][2] = omega[2] * volume;
      jacobianI[2][1] = -omega[2] * volume;
    } else {
      jacobianI[1][2] = omega[2] * volume;
      jacobianI[1][3] = -omega[1] * volume;
      jacobianI[2][1] = -omega[2] * volume;
      jacobianI[2][3] = omega[0] * volume;
      jacobianI[3][1] = omega[1] * volume;
      jacobianI[3][2] = -omega[0] * volume;
    }
  }
}

CSourceViscousAdjFlow::CSourceViscousAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  unsigned short iDim;

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocity = new su2double[nVar];
  gradDensity = new su2double[nDim];
  gradInvDensity = new su2double[nDim];
  dPoDensity2 = new su2double[nDim];
  alpha = new su2double[nDim];
  beta = new su2double[nDim];
  sigma5Vec = new su2double[nDim];

  gradVelORho = new su2double*[nDim];
  sigma = new su2double*[nDim];
  sigmaPhi = new su2double*[nDim];
  sigma5Tensor = new su2double*[nDim];
  sigmaAdj = new su2double*[nDim];

  for (iDim = 0; iDim < nDim; iDim++) {
    gradVelORho[iDim] = new su2double[nDim];
    sigma[iDim] = new su2double[nDim];
    sigmaPhi[iDim] = new su2double[nDim];
    sigma5Tensor[iDim] = new su2double[nDim];
    sigmaAdj[iDim] = new su2double[nDim];
  }
}

CSourceViscousAdjFlow::~CSourceViscousAdjFlow() {
  unsigned short iDim;

  for (iDim = 0; iDim < nDim; iDim++) {
    delete[] gradVelORho[iDim];
    delete[] sigma[iDim];
    delete[] sigmaPhi[iDim];
    delete[] sigma5Tensor[iDim];
    delete[] sigmaAdj[iDim];
  }

  delete[] gradVelORho;
  delete[] sigma;
  delete[] sigmaPhi;
  delete[] sigma5Tensor;
  delete[] sigmaAdj;

  delete[] velocity;
  delete[] gradDensity;
  delete[] gradInvDensity;
  delete[] dPoDensity2;
  delete[] alpha;
  delete[] beta;
  delete[] sigma5Vec;
}

void CSourceViscousAdjFlow::ComputeResidual(su2double* residual, CConfig* config) {
  unsigned short iDim, jDim;

  //  su2double Temperature = V_i[0];
  su2double pressure = vI[nDim + 1];
  su2double density = vI[nDim + 2];
  //  su2double Enthalpy = V_i[nDim+3];
  su2double laminarViscosity = vI[nDim + 5];
  su2double eddyViscosity = vI[nDim + 6];
  su2double thermalConductivity = vI[nDim + 7];
  su2double cp = vI[nDim + 8];

  //  su2double Energy = Enthalpy - pressure/density;
  su2double invDensity = 1.0 / density;
  su2double invDensitysq = invDensity * invDensity;
  su2double invDensitycube = invDensitysq * invDensity;
  su2double valPrandtlTurb = config->GetPrandtlTurb();
  su2double muTot1 = laminarViscosity + eddyViscosity;
  su2double muTot2 = thermalConductivity / cp + eddyViscosity / valPrandtlTurb;
  //  su2double Gas_Constant = config->GetGas_ConstantND();

  /*--- Required gradients of the flow variables, point j ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    /*--- Gradient density ---*/

    gradDensity[iDim] = primVarGradI[nDim + 2][iDim];

    /*--- Gradient (1/rho) ---*/

    gradInvDensity[iDim] = -gradDensity[iDim] * invDensitysq;

    /*--- Computation of the derivatives of P/(density^2) ---*/

    dPoDensity2[iDim] = (primVarGradI[nVar - 1][iDim] * density - 2.0 * gradDensity[iDim] * pressure) * invDensitycube;

    /*--- Abbreviations: alpha, beta, sigma_5_vec ---*/

    alpha[iDim] = gamma * muTot2 * gradInvDensity[iDim];
    beta[iDim] = gamma * muTot2 * dPoDensity2[iDim] / gammaMinusOne;
    sigma5Vec[iDim] = gamma * muTot2 * psiVarGradI[nVar - 1][iDim];
  }

  /*--- Definition of tensors and derivatives of velocity over density ---*/

  su2double divVel = 0.0, divPhi = 0.0, velGradpsi5 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    divVel += primVarGradI[iDim + 1][iDim];
    divPhi += psiVarGradI[iDim + 1][iDim];
    velGradpsi5 += vI[iDim + 1] * psiVarGradI[nVar - 1][iDim];
    for (jDim = 0; jDim < nDim; jDim++) {
      sigma[iDim][jDim] = muTot1 * (primVarGradI[iDim + 1][jDim] + primVarGradI[jDim + 1][iDim]);
      sigmaPhi[iDim][jDim] = muTot1 * (psiVarGradI[iDim + 1][jDim] + psiVarGradI[jDim + 1][iDim]);
      sigma5Tensor[iDim][jDim] =
          muTot1 * (vI[jDim + 1] * psiVarGradI[nVar - 1][iDim] + vI[iDim + 1] * psiVarGradI[nVar - 1][jDim]);
      gradVelORho[iDim][jDim] =
          (primVarGradI[iDim + 1][jDim] * density - vI[iDim + 1] * gradDensity[jDim]) * invDensitysq;
    }
  }

  for (iDim = 0; iDim < nDim; iDim++) {
    sigma[iDim][iDim] -= TWO3 * muTot1 * divVel;
    sigmaPhi[iDim][iDim] -= TWO3 * muTot1 * divPhi;
    sigma5Tensor[iDim][iDim] -= TWO3 * muTot1 * velGradpsi5;
  }

  for (iDim = 0; iDim < nDim; iDim++) {
    for (jDim = 0; jDim < nDim; jDim++) {
      sigmaAdj[iDim][jDim] = sigmaPhi[iDim][jDim] + sigma5Tensor[iDim][jDim];
    }
  }

  /*--- Vector-Tensors products ---*/

  su2double gradTGradpsi5 = 0.0, sigmaGradpsi = 0.0, velSigmaGradpsi5 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    gradTGradpsi5 += primVarGradI[0][iDim] * psiVarGradI[nVar - 1][iDim];
    for (jDim = 0; jDim < nDim; jDim++) {
      sigmaGradpsi += sigma[iDim][jDim] * psiVarGradI[jDim + 1][iDim];
      velSigmaGradpsi5 += vI[iDim + 1] * sigma[iDim][jDim] * psiVarGradI[nVar - 1][jDim];
    }
  }

  /*--- Residuals ---*/

  su2double alphaGradpsi5 = 0.0, betaGradpsi5 = 0.0, sigmaGradvelORho = 0.0, sigma5VelGradvel = 0.0, sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    alphaGradpsi5 += alpha[iDim] * psiVarGradI[nVar - 1][iDim];
    betaGradpsi5 += beta[iDim] * psiVarGradI[nVar - 1][iDim];
    for (jDim = 0; jDim < nDim; jDim++) {
      sigmaGradvelORho += sigmaAdj[iDim][jDim] * gradVelORho[iDim][jDim];
      sigma5VelGradvel += sigma5Vec[iDim] * (vI[jDim + 1] * primVarGradI[jDim + 1][iDim]);
    }
    sqVel += vI[iDim + 1] * vI[iDim + 1];
  }

  residual[0] = (-velSigmaGradpsi5 * invDensity + 0.5 * sqVel * alphaGradpsi5 - betaGradpsi5) * volume;
  for (iDim = 0; iDim < nDim; iDim++) {
    residual[iDim + 1] = 0.0;
    for (jDim = 0; jDim < nDim; jDim++) {
      residual[iDim + 1] += (sigma[iDim][jDim] * psiVarGradI[nVar - 1][jDim] * invDensity -
                             vI[iDim + 1] * alpha[jDim] * psiVarGradI[nVar - 1][jDim]) *
                            volume;
    }
  }
  residual[nVar - 1] = alphaGradpsi5 * volume;

  //  residual[0] += (sigma5VelGradvel*invDensity - sigmaGradvelORho) * Volume;
  //  for (iDim = 0; iDim < nDim; iDim++) {
  //    for (jDim = 0; jDim < nDim; jDim++) {
  //      residual[iDim+1] += (Sigma[iDim][jDim]*GradInvDensity[jDim] -
  //                              Sigma_5_vec[jDim]*PrimVar_Grad_i[iDim+1][jDim]*invDensity) * Volume;
  //    }
  //  }

  /*--- Laminar viscosity sensitivity for NS ---*/

  if (config->GetKindSolver() != MainSolver::ADJ_RANS) {
    //    su2double Temperature_Ref = config->GetTemperature_Ref();
    //    su2double Temperature_Dim = Temperature*Temperature_Ref;
    //
    //    su2double S = 0.0;
    //    if (config->GetSystemMeasurements() == SI) { S = 110.4; }
    //    if (config->GetSystemMeasurements() == US) { S = 198.72; }
    //    su2double dVisc_T = ((laminarViscosity)/(2.0*Temperature_Dim*(Temperature_Dim + S)))*(Temperature_Dim
    //    + 3.0*S)*Temperature_Ref;
    //
    //    su2double cp = (Gamma/Gamma_Minus_One)*Gas_Constant;
    //    su2double kappa_psi = (sigmaGradpsi + velSigmaGradpsi5)/muTot1;
    //    su2double theta = (kappa_psi + cp/Prandtl_Lam*gradTGradpsi5)*dVisc_T*Gamma_Minus_One/(Gas_Constant*density);
    //
    //    residual[0] += (theta*(sqVel-Energy))*Volume;
    //    for (iDim = 0; iDim < nDim; iDim++)
    //      residual[iDim+1] -= theta*V_i[iDim+1]*Volume;
    //    residual[nVar-1] += theta*Volume;
  }

  //  /*--- Coupling terms coming from the continuous adjoint turbulent equations ---*/
  //
  //  if ((config->GetKind_Solver() == MAIN_SOLVER::ADJ_RANS) && (!config->GetFrozen_Visc_Cont())) {
  //
  //    /*--- Closure constants ---*/
  //
  //    su2double cv1_3 = 7.1*7.1*7.1;
  //    su2double k2 = 0.41*0.41;
  //    su2double cb1 = 0.1355;
  //    su2double cw2 = 0.3;
  //    su2double cw3_6 = pow(2.0,6.0);
  //    su2double sigma = 2./3.;
  //    su2double cb2 = 0.622;
  //    su2double cw1 = cb1/k2+(1+cb2)/sigma;
  //
  //    su2double nu, Ji, Ji_2, Ji_3, fv1;
  //    nu = laminarViscosity/density;
  //    Ji = ScalarVar_i[0]/nu;
  //    Ji_2 = Ji*Ji;
  //    Ji_3 = Ji_2*Ji;
  //    fv1 = Ji_3/(Ji_3+cv1_3);
  //
  //    /*--- Contributions due to variation of viscosities ---*/
  //
  //    su2double Temperature_Ref = config->GetTemperature_Ref();
  //    su2double Temperature_Dim = Temperature*Temperature_Ref;
  //
  //    su2double S = 0.0;
  //    if (config->GetSystemMeasurements() == SI) { S = 110.4; }
  //    if (config->GetSystemMeasurements() == US) { S = 198.72; }
  //    su2double dVisc_T = ((laminarViscosity)/(2.0*Temperature_Dim*(Temperature_Dim + S)))*(Temperature_Dim
  //    + 3.0*S)*Temperature_Ref;
  //
  //    su2double cp = (Gamma/Gamma_Minus_One)*Gas_Constant;
  //    su2double kappa_psi = (sigmaGradpsi + velSigmaGradpsi5)/muTot1 + cp/valPrandtlTurb*gradTGradpsi5;
  //    su2double cv1_const = 3.0*cv1_3/(Ji_3+cv1_3);
  //    su2double theta = (kappa_psi*(1.0-eddyViscosity/laminarViscosity*cv1_const) -
  //                    cp/valPrandtlTurb*gradTGradpsi5*(1.0-valPrandtlTurb/Prandtl_Lam))*dVisc_T*Gamma_Minus_One/(Gas_Constant*density);
  //    su2double xi = kappa_psi*(1.0+cv1_const)*eddyViscosity/density;
  //
  //    residual[0] += (theta*(sqVel-Energy) + xi)*Volume;
  //    for (iDim = 0; iDim < nDim; iDim++)
  //      residual[iDim+1] -= theta*V_i[iDim+1]*Volume;
  //    residual[nVar-1] += theta*Volume;
  //
  //    /*--- Coupling residuals ---*/
  //
  //    if (dist_i > 0.0) {
  //      su2double fv2, Omega, Shat, dist_0_2, one_o_oneplusJifv1;
  //      su2double r, g, g_6, glim, fw;
  //      su2double dfw_g, dg_r, dr_nuhat, dr_Shat;
  //      su2double dShat_fv2, dfv2_fv1, dfv1_Ji, dJi_nu, dJi_nuhat, dfv2_Ji;
  //
  //      /*--- Vorticity ---*/
  //      Omega = (PrimVar_Grad_i[1][1]-PrimVar_Grad_i[2][0])*(PrimVar_Grad_i[1][1]-PrimVar_Grad_i[2][0]);
  //      if (nDim == 3) Omega +=
  //      (PrimVar_Grad_i[1][2]-PrimVar_Grad_i[3][0])*(PrimVar_Grad_i[1][2]-PrimVar_Grad_i[3][0]) +
  //        (PrimVar_Grad_i[2][2]-PrimVar_Grad_i[3][1])*(PrimVar_Grad_i[2][2]-PrimVar_Grad_i[3][1]);
  //      Omega = sqrt(Omega);
  //
  //      dist_0_2 = dist_i*dist_i;
  //      one_o_oneplusJifv1 = 1.0/(1.0+Ji*fv1);
  //      fv2 = 1.0 - Ji*one_o_oneplusJifv1;
  //      Shat = max(Omega + ScalarVar_i[0]*fv2/(k2*dist_0_2), TURB_EPS);
  //
  //      r = min(ScalarVar_i[0]/(Shat*k2*dist_0_2), 10.);
  //      g = r + cw2*(pow(r,6.)-r);
  //      g_6 = pow(g,6.);
  //      glim = pow((1+cw3_6)/(g_6+cw3_6),1./6.);
  //      fw = g*glim;
  //
  //      dfw_g  = glim*cw3_6/(g_6+cw3_6);
  //      dg_r = 1.0 + cw2*(6.0*pow(r,5.0)-1.0);
  //      dr_nuhat = 1.0/(Shat*k2*dist_0_2);
  //      dr_Shat = -dr_nuhat*ScalarVar_i[0]/Shat;
  //
  //      dShat_fv2 = ScalarVar_i[0]/(k2*dist_0_2);
  //      dfv2_fv1 = Ji_2*one_o_oneplusJifv1*one_o_oneplusJifv1;
  //      dfv1_Ji = 3.0*cv1_3*Ji_2/((Ji_3+cv1_3)*(Ji_3+cv1_3));
  //      dJi_nuhat = 1.0/nu;
  //      dJi_nu = -Ji/nu;
  //      dfv2_Ji = -one_o_oneplusJifv1*one_o_oneplusJifv1;
  //
  //      /*--- Terms 1 & 2: -Fcv\B7nabla(TurbPsi_i) - Fs\B7TurbPsi_i ---*/
  //
  //      su2double gradTurbVar_gradTurbPsi = 0, vel_gradTurbPsi = 0;
  //      for (iDim = 0; iDim < nDim; iDim++) {
  //        gradTurbVar_gradTurbPsi += ScalarVar_Grad_i[0][iDim]*TurbPsi_Grad_i[0][iDim];
  //        vel_gradTurbPsi += V_i[iDim+1]*TurbPsi_Grad_i[0][iDim];
  //      }
  //
  //      su2double alpha_coeff = Gamma_Minus_One/(Gas_Constant*density)*dVisc_T;
  //      su2double beta_coeff = alpha_coeff*(sqVel-Energy)-Laminar_Viscosity_i/density;
  //      su2double Fs_coeff =
  //      TurbPsi_i[0]*(cb1*ScalarVar_i[0]-cw1*ScalarVar_i[0]*ScalarVar_i[0]/dist_0_2*dfw_g*dg_r*dr_Shat)*
  //      dShat_fv2*(dfv2_Ji+dfv2_fv1*dfv1_Ji)*dJi_nu;
  //      su2double Gamma = Fs_coeff - gradTurbVar_gradTurbPsi/sigma;
  //
  //      residual[0] -= (Gamma*beta_coeff - ScalarVar_i[0]*vel_gradTurbPsi)/density*Volume;
  //      for (iDim = 0; iDim < nDim; iDim++)
  //        residual[iDim+1] += (Gamma*alpha_coeff*V_i[iDim+1] - ScalarVar_i[0]*TurbPsi_Grad_i[0][iDim])/density*Volume;
  //      residual[nVar-1] -= (Gamma*alpha_coeff)/density*Volume;
  //
  //      // this should improve stability (when commented):
  //      /*--- Terms 3: -partial{T^s}_GradVel x GradN ---*/
  //      //      su2double Ms_coeff =
  //      (cb1*ScalarVar_i[0]-cw1*ScalarVar_i[0]*ScalarVar_i[0]/dist_0_2*dfw_g*dg_r*dr_Shat);
  //      //      Ms_coeff *= TurbPsi_i[0]/(Omega + TURB_EPS);
  //      //
  //      //      for (iDim = 0; iDim < nDim; iDim++) {
  //      //        for (jDim = 0; jDim < nDim; jDim++) {
  //      //          residual[0] += Ms_coeff*(PrimVar_Grad_i[iDim+1][jDim]-PrimVar_Grad_i[jDim+1][iDim])*
  //      //          GradVel_o_Rho[iDim][jDim]*dV;
  //      //          residual[iDim+1] -= Ms_coeff*(PrimVar_Grad_i[iDim+1][jDim]-PrimVar_Grad_i[jDim+1][iDim])*
  //      //          GradInvDensity[jDim]*dV;
  //      //        }
  //      //      }
  //
  //    }
  //  }
}

CSourceConservativeAdjTurb::CSourceConservativeAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;
}

CSourceConservativeAdjTurb::~CSourceConservativeAdjTurb() = default;

void CSourceConservativeAdjTurb::ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ,
                                                 CConfig* config) {
  /*--- SOURCE term  -->  \nabla ( \psi_\mu \B7 E^{s} )
   E^{s} = 2 c_{b2}/\sigma \nabla \hat{nu} ---*/

  unsigned short iDim;
  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);

  su2double cb2 = 0.622;
  su2double sigma = 2. / 3.;
  su2double coeff = 2.0 * cb2 / sigma;
  su2double eIj, projTurbVarGradI, projTurbVarGradJ;

  eIj = 0.0;
  projTurbVarGradI = 0.0;
  projTurbVarGradJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    projTurbVarGradI += coeff * scalarVarGradI[0][iDim] * normal[iDim];
    projTurbVarGradJ += coeff * scalarVarGradJ[0][iDim] * normal[iDim];
    eIj += 0.5 * (turbPsiI[0] * projTurbVarGradI + turbPsiJ[0] * projTurbVarGradJ);
  }

  residual[0] = eIj;

  if (implicit) {
    jacobianI[0][0] = 0.5 * projTurbVarGradI;
    jacobianJ[0][0] = 0.5 * projTurbVarGradJ;
  }
}

CSourcePieceWiseAdjTurb::CSourcePieceWiseAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  velocity = new su2double[nDim];
  tau = new su2double*[nDim];
  for (unsigned short iDim = 0; iDim < nDim; iDim++) tau[iDim] = new su2double[nDim];
}

CSourcePieceWiseAdjTurb::~CSourcePieceWiseAdjTurb() {
  delete[] velocity;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) delete[] tau[iDim];
  delete[] tau;
}

void CSourcePieceWiseAdjTurb::ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ,
                                              CConfig* config) {
  unsigned short iDim, jDim;

  bool implicit = (config->GetKindTimeIntSchemeAdjTurb() == EULER_IMPLICIT);
  su2double valPrandtlTurb = config->GetPrandtlTurb();

  residual[0] = 0.0;
  if (implicit) jacobianI[0][0] = 0.0;

  if (distI > 0.0) {
    /*--- Computation of vorticity and Divergence of velocity ---*/
    su2double divVel = 0;
    for (iDim = 0; iDim < nDim; iDim++) {
      velocity[iDim] = uI[iDim + 1] / uI[0];
      divVel += primVarGradI[iDim + 1][iDim];
    }

    su2double vorticity = (primVarGradI[2][0] - primVarGradI[1][1]) * (primVarGradI[2][0] - primVarGradI[1][1]);
    if (nDim == 3)
      vorticity += ((primVarGradI[3][1] - primVarGradI[2][2]) * (primVarGradI[3][1] - primVarGradI[2][2]) +
                    (primVarGradI[1][2] - primVarGradI[3][0]) * (primVarGradI[1][2] - primVarGradI[3][0]));
    vorticity = sqrt(vorticity);

    /*--- FIRST PART: -bs*TurbPsi_i ---*/
    /*--- CLOUSURE CONSTANTS ---*/
    su2double cv1 = 7.1;
    su2double cv13 = cv1 * cv1 * cv1;
    su2double k = 0.41;
    su2double k2 = k * k;
    su2double cb1 = 0.1355;
    su2double cw2 = 0.3;
    su2double cw36 = pow(2.0, 6.0);
    su2double sigma = 2. / 3.;
    su2double cb2 = 0.622;
    su2double cw1 = cb1 / k2 + (1 + cb2) / sigma;

    su2double nu, ji, fv1, fv2, shat, dist02, ji2, ji3, oneOOneplusJifv1;
    su2double r, g, g6, glim, fw;
    su2double dTsNuhat, dTsShat, dShatNuhat, dTsFw, dfwG, dgR, drNuhat, drShat;
    su2double dShatFv2, dfv2Fv1, dfv1Ji, dJiNuhat, dfv2Ji;
    su2double bs;

    dist02 = distI * distI;
    nu = laminarViscosityI / uI[0];
    ji = scalarVarI[0] / nu;
    ji2 = ji * ji;
    ji3 = ji2 * ji;
    fv1 = ji3 / (ji3 + cv13);
    oneOOneplusJifv1 = 1.0 / (1.0 + ji * fv1);
    fv2 = 1.0 - ji * oneOOneplusJifv1;
    shat = max(vorticity + scalarVarI[0] * fv2 / (k2 * dist02), TURB_EPS);

    //    r = ScalarVar_i[0]/(shat*k2*dist_0_2);
    r = min(scalarVarI[0] / (shat * k2 * dist02), 10.);
    g = r + cw2 * (pow(r, 6.) - r);
    g6 = pow(g, 6.);
    glim = pow((1 + cw36) / (g6 + cw36), 1. / 6.);
    fw = g * glim;

    dTsNuhat = cb1 * shat - 2.0 * cw1 * fw * scalarVarI[0] / dist02;
    dTsShat = cb1 * scalarVarI[0];
    dTsFw = -cw1 * scalarVarI[0] * scalarVarI[0] / dist02;
    dfwG = glim * cw36 / (g6 + cw36);
    dgR = 1.0 + cw2 * (6.0 * pow(r, 5.0) - 1.0);
    drNuhat = 1.0 / (shat * k2 * dist02);
    drShat = -drNuhat * scalarVarI[0] / shat;

    dShatNuhat = fv2 / (k2 * dist02);
    dShatFv2 = scalarVarI[0] / (k2 * dist02);
    dfv2Fv1 = ji2 * oneOOneplusJifv1 * oneOOneplusJifv1;
    dfv1Ji = 3.0 * cv13 * ji2 / ((ji3 + cv13) * (ji3 + cv13));
    dJiNuhat = 1.0 / nu;
    dfv2Ji = -oneOOneplusJifv1 * oneOOneplusJifv1;
    dShatNuhat += dShatFv2 * (dfv2Fv1 * dfv1Ji + dfv2Ji) * dJiNuhat;

    bs = dTsNuhat;                                               // nu_hat term
    bs += dTsShat * dShatNuhat;                                  // S_hat term
    bs += dTsFw * dfwG * dgR * (drNuhat + drShat * dShatNuhat);  // fw terms

    residual[0] = -bs * turbPsiI[0] * volume;

    if (implicit) jacobianI[0][0] = -bs * volume;

    /*---SECOND PART: \partial_nu_hat mu^k F^{vk} cdot \grad Psi ---*/
    su2double dEddyViscNuhat;
    if (!config->GetFrozenViscCont())
      dEddyViscNuhat = uI[0] * fv1 * (1.0 + 3.0 * cv13 / (ji3 + cv13));
    else
      dEddyViscNuhat = 0;

    for (iDim = 0; iDim < nDim; iDim++) {
      for (jDim = 0; jDim < nDim; jDim++) tau[iDim][jDim] = primVarGradI[iDim + 1][jDim] + primVarGradI[jDim + 1][iDim];
      tau[iDim][iDim] -= TWO3 * divVel;
    }

    su2double valGasConstant = config->GetGasConstantND();
    su2double cp = (gamma / gammaMinusOne) * valGasConstant;
    su2double tauGradphi = 0.0, velTauGradpsi5 = 0.0, gradTGradpsi5 = 0.0;

    for (iDim = 0; iDim < nDim; iDim++) {
      gradTGradpsi5 += primVarGradI[0][iDim] * psiVarGradI[nVar - 1][iDim];
      for (jDim = 0; jDim < nDim; jDim++) {
        tauGradphi += tau[iDim][jDim] * psiVarGradI[iDim + 1][jDim];
        velTauGradpsi5 += velocity[iDim] * tau[iDim][jDim] * psiVarGradI[nVar - 1][jDim];
      }
    }
    residual[0] += (tauGradphi + velTauGradpsi5 + cp / valPrandtlTurb * gradTGradpsi5) * dEddyViscNuhat * volume;
  }
}
