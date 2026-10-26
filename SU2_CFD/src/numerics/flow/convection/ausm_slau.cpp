/*!
 * \file ausm_slau.cpp
 * \brief Implementations of the AUSM-family of schemes.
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

#include "../../../../include/numerics/flow/convection/ausm_slau.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwAUSMPLUSSLAUBaseFlow::CUpwAUSMPLUSSLAUBaseFlow(unsigned short valNDim, unsigned short valNVar,
                                                   const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  if (config->GetDynamicGrid() && (SU2_MPI::GetRank() == MASTER_NODE))
    cout << "WARNING: Grid velocities are NOT yet considered in AUSM-type schemes." << endl;

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  useAccurateJacobian = config->GetUseAccurateJacobians();
  hasAnalyticalDerivatives = false;
  finDiffStep = 1e-4;

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  psiConvI = new su2double[nVar];
  psiConvJ = new su2double[nVar];

  flux = new su2double[nVar];
  lambda = new su2double[nVar];
  epsilon = new su2double[nVar];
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

CUpwAUSMPLUSSLAUBaseFlow::~CUpwAUSMPLUSSLAUBaseFlow() {
  delete[] psiConvI;
  delete[] psiConvJ;

  delete[] flux;
  delete[] lambda;
  delete[] epsilon;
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

void CUpwAUSMPLUSSLAUBaseFlow::ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot,
                                                            su2double& valPressure) {
  /*--- For schemes that fit in the general form of AUSM+up and SLAU schemes you can inherit from this class
   and implement only the specifics, which should be the face mass flux (per unit area) and the face valPressure.
     For implicit solution methods this class can either approximate the flux Jacobians (using those of the Roe
   scheme) or compute accurate ones. This is done either numerically, differentiating "mdot" and "pressure"
   using 1st order finite differences, or analytically if you use this function to set the values of
   "dmdot_dVi/j", "dpres_dVi/j" and set "HasAnalyticalDerivatives" to true in the ctor of the derived class.
     For accurate numerical differentiation "mdot" and "pressure" can be functions of, at most, the velocities,
   pressures, densities, and enthalpies at nodes i/j. This is also the order expected for the partial derivatives
   of "mdot" and "pressure" in "d?_dVi/j" (in case they are known analytically, see the AUSM+up implementation).
  ---*/
}

void CUpwAUSMPLUSSLAUBaseFlow::ApproximateJacobian(su2double** valJacobianI, su2double** valJacobianJ) {
  unsigned short iDim, iVar, jVar, kVar;
  su2double r, roeDensity, roeEnthalpy, roeSoundSpeed, projVelocity, sqVel, energyI, energyJ;

  energyI = enthalpyI - pressureI / densityI;
  energyJ = enthalpyJ - pressureJ / densityJ;

  /*--- Mean Roe variables iPoint and jPoint ---*/

  r = sqrt(fabs(densityJ / densityI));
  roeDensity = r * densityI;
  projVelocity = 0.0;
  sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    roeVelocity[iDim] = (r * velocityJ[iDim] + velocityI[iDim]) / (r + 1);
    projVelocity += roeVelocity[iDim] * unitNormal[iDim];
    sqVel += roeVelocity[iDim] * roeVelocity[iDim];
  }
  roeEnthalpy = (r * enthalpyJ + enthalpyI) / (r + 1);
  roeSoundSpeed = sqrt(fabs((gamma - 1) * (roeEnthalpy - 0.5 * sqVel)));

  /*--- Compute P and Lambda (do it with the Normal) ---*/

  GetPMatrix(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, pTensor);

  /*--- Flow eigenvalues and Entropy correctors ---*/

  for (iDim = 0; iDim < nDim; iDim++) lambda[iDim] = projVelocity;
  lambda[nVar - 2] = projVelocity + roeSoundSpeed;
  lambda[nVar - 1] = projVelocity - roeSoundSpeed;

  /*--- Compute inverse P ---*/
  GetPMatrixInv(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, invPTensor);

  /*--- Jacobians of the inviscid flux, scale = 0.5 because val_residual ~ 0.5*(fc_i+fc_j)*Normal ---*/
  GetInviscidProjJac(velocityI, &energyI, normal, 0.5, valJacobianI);
  GetInviscidProjJac(velocityJ, &energyJ, normal, 0.5, valJacobianJ);

  /*--- Roe's Flux approximation ---*/

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      su2double projModJacTensorIj = 0.0;
      /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/
      for (kVar = 0; kVar < nVar; kVar++)
        projModJacTensorIj += pTensor[iVar][kVar] * fabs(lambda[kVar]) * invPTensor[kVar][jVar];
      valJacobianI[iVar][jVar] += 0.5 * projModJacTensorIj * area;
      valJacobianJ[iVar][jVar] -= 0.5 * projModJacTensorIj * area;
    }
  }
}

void CUpwAUSMPLUSSLAUBaseFlow::AccurateJacobian(const CConfig* config, su2double** valJacobianI,
                                                su2double** valJacobianJ) {
  /*--- Compute Jacobians using a mixed (numerical/analytical) formulation ---*/

  unsigned short iDim, iVar, jVar;

  /*--- If not computed analytically, numerically differentiate the fluxes wrt primitives ---*/

  if (!hasAnalyticalDerivatives) {
    /*--- Create arrays of pointers to the primitive variables so
     we can loop through and perturb them in a general way. ---*/

    su2double *primitivesI[6], *primitivesJ[6];

    for (iDim = 0; iDim < nDim; ++iDim) {
      primitivesI[iDim] = &velocityI[iDim];
      primitivesJ[iDim] = &velocityJ[iDim];
    }
    primitivesI[nDim] = &pressureI;
    primitivesJ[nDim] = &pressureJ;
    primitivesI[nDim + 1] = &densityI;
    primitivesJ[nDim + 1] = &densityJ;
    primitivesI[nDim + 2] = &enthalpyI;
    primitivesJ[nDim + 2] = &enthalpyJ;

    /*--- Initialize the gradient arrays with the negative of the quantity,
     then for forward finite differences we add to it and divide. ---*/

    for (iVar = 0; iVar < 6; ++iVar) {
      dmdotDVi[iVar] = -massFlux;
      dpresDVi[iVar] = -pressure;
      dmdotDVj[iVar] = -massFlux;
      dpresDVj[iVar] = -pressure;
    }

    for (iVar = 0; iVar < nDim + 3; ++iVar) {
      /*--- Perturb side i ---*/
      su2double valEpsilon = finDiffStep * max(1.0, fabs(*primitivesI[iVar]));
      *primitivesI[iVar] += valEpsilon;
      ComputeMassAndPressureFluxes(config, massFlux, pressure);
      dmdotDVi[iVar] += massFlux;
      dpresDVi[iVar] += pressure;
      dmdotDVi[iVar] /= valEpsilon;
      dpresDVi[iVar] /= valEpsilon;
      *primitivesI[iVar] -= valEpsilon;

      /*--- Perturb side j ---*/
      valEpsilon = finDiffStep * max(1.0, fabs(*primitivesJ[iVar]));
      *primitivesJ[iVar] += valEpsilon;
      ComputeMassAndPressureFluxes(config, massFlux, pressure);
      dmdotDVj[iVar] += massFlux;
      dpresDVj[iVar] += pressure;
      dmdotDVj[iVar] /= valEpsilon;
      dpresDVj[iVar] /= valEpsilon;
      *primitivesJ[iVar] -= valEpsilon;
    }
  }

  /*--- Differentiation of fluxes wrt conservatives assuming ideal gas ---*/

  su2double dmdotDUi[5], dmdotDUj[5], dpresDUi[5], dpresDUj[5];
  su2double sqVeli = 0.0, sqVelj = 0.0, dHiDrhoi = 0.0, dHjDrhoj = 0.0;
  su2double oneOnRhoi = 1.0 / densityI, oneOnRhoj = 1.0 / densityJ;

  for (jVar = 0; jVar < nVar; ++jVar) {
    /*--- Partial derivatives of the primitives wrt conservative "jVar" ---*/
    su2double dViDUi[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    su2double dVjDUj[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    if (jVar == 0) {  // Density
      for (iDim = 0; iDim < nDim; ++iDim) {
        // -u,v,w / rho
        dViDUi[iDim] = -velocityI[iDim] * oneOnRhoi;
        dVjDUj[iDim] = -velocityJ[iDim] * oneOnRhoj;
        // ||V||^2
        sqVeli += velocityI[iDim] * velocityI[iDim];
        sqVelj += velocityJ[iDim] * velocityJ[iDim];
      }
      dViDUi[nDim] = 0.5 * gammaMinusOne * sqVeli;
      dVjDUj[nDim] = 0.5 * gammaMinusOne * sqVelj;

      dViDUi[nDim + 1] = dVjDUj[nDim + 1] = 1.0;

      dHiDrhoi = 0.5 * (gamma - 2.0) * sqVeli - gamma * pressureI / ((gamma - 1.0) * densityI);
      dHjDrhoj = 0.5 * (gamma - 2.0) * sqVelj - gamma * pressureJ / ((gamma - 1.0) * densityJ);
      dViDUi[nDim + 2] = dHiDrhoi * oneOnRhoi;
      dVjDUj[nDim + 2] = dHjDrhoj * oneOnRhoj;
    } else if (jVar == nVar - 1) {  // rho*Energy
      dViDUi[nDim] = dVjDUj[nDim] = gammaMinusOne;
      dViDUi[nDim + 2] = gamma * oneOnRhoi;
      dVjDUj[nDim + 2] = gamma * oneOnRhoj;
    } else {  // Momentum
      dViDUi[jVar - 1] = oneOnRhoi;
      dVjDUj[jVar - 1] = oneOnRhoj;

      dViDUi[nDim] = -gammaMinusOne * velocityI[jVar - 1];
      dVjDUj[nDim] = -gammaMinusOne * velocityJ[jVar - 1];

      dViDUi[nDim + 2] = dViDUi[nDim] * oneOnRhoi;
      dVjDUj[nDim + 2] = dVjDUj[nDim] * oneOnRhoj;
    }

    /*--- Dot product to complete chain rule ---*/
    dmdotDUi[jVar] = 0.0;
    dpresDUi[jVar] = 0.0;
    dmdotDUj[jVar] = 0.0;
    dpresDUj[jVar] = 0.0;
    for (iVar = 0; iVar < 6; ++iVar) {
      dmdotDUi[jVar] += dmdotDVi[iVar] * dViDUi[iVar];
      dpresDUi[jVar] += dpresDVi[iVar] * dViDUi[iVar];
      dmdotDUj[jVar] += dmdotDVj[iVar] * dVjDUj[iVar];
      dpresDUj[jVar] += dpresDVj[iVar] * dVjDUj[iVar];
    }
  }

  /*--- Assemble final Jacobians (assuming phi = |mdot|) ---*/

  su2double mdotHat, psiHat[5];

  if (massFlux > 0.0) {
    mdotHat = area * massFlux * oneOnRhoi;
    for (iVar = 0; iVar < nVar; ++iVar) psiHat[iVar] = area * psiConvI[iVar];
  } else {
    mdotHat = area * massFlux * oneOnRhoj;
    for (iVar = 0; iVar < nVar; ++iVar) psiHat[iVar] = area * psiConvJ[iVar];
  }

  /*--- Contribution from the mass flux derivatives ---*/
  for (iVar = 0; iVar < nVar; ++iVar) {
    for (jVar = 0; jVar < nVar; ++jVar) {
      valJacobianI[iVar][jVar] = psiHat[iVar] * dmdotDUi[jVar];
      valJacobianJ[iVar][jVar] = psiHat[iVar] * dmdotDUj[jVar];
    }
  }

  /*--- Contribution from the pressure derivatives ---*/
  for (iDim = 0; iDim < nDim; ++iDim) {
    for (jVar = 0; jVar < nVar; ++jVar) {
      valJacobianI[iDim + 1][jVar] += normal[iDim] * dpresDUi[jVar];
      valJacobianJ[iDim + 1][jVar] += normal[iDim] * dpresDUj[jVar];
    }
  }

  /*--- Contributions from the derivatives of PSI wrt the conservatives ---*/
  if (massFlux > 0.0) {
    /*--- Velocity terms ---*/
    for (iDim = 0; iDim < nDim; ++iDim) {
      valJacobianI[iDim + 1][0] -= mdotHat * velocityI[iDim];
      valJacobianI[iDim + 1][iDim + 1] += mdotHat;
      valJacobianI[nVar - 1][iDim + 1] -= mdotHat * gammaMinusOne * velocityI[iDim];
    }
    /*--- Energy terms ---*/
    valJacobianI[nVar - 1][0] += mdotHat * dHiDrhoi;
    valJacobianI[nVar - 1][nVar - 1] += mdotHat * gamma;
  } else {
    /*--- Velocity terms ---*/
    for (iDim = 0; iDim < nDim; ++iDim) {
      valJacobianJ[iDim + 1][0] -= mdotHat * velocityJ[iDim];
      valJacobianJ[iDim + 1][iDim + 1] += mdotHat;
      valJacobianJ[nVar - 1][iDim + 1] -= mdotHat * gammaMinusOne * velocityJ[iDim];
    }
    /*--- Energy terms ---*/
    valJacobianJ[nVar - 1][0] += mdotHat * dHjDrhoj;
    valJacobianJ[nVar - 1][nVar - 1] += mdotHat * gamma;
  }
}

CNumerics::ResidualType<> CUpwAUSMPLUSSLAUBaseFlow::ComputeResidual(const CConfig* config) {
  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  unsigned short iDim, iVar;

  /*--- Space to start preaccumulation ---*/

  AD::StartPreacc();
  AD::SetPreaccIn(normal, nDim);
  AD::SetPreaccIn(vI, nDim + 4);
  AD::SetPreaccIn(vJ, nDim + 4);

  /*--- Variables for the general form and primitives for mass flux and pressure calculation.  ---*/
  /*--- F_{1/2} = ||A|| ( 0.5 * mdot * (psi_i+psi_j) - 0.5 * |mdot| * (psi_i-psi_j) + N * pf ) ---*/

  psiConvI[0] = 1.0;
  psiConvJ[0] = 1.0;

  for (iDim = 0; iDim < nDim; iDim++) {
    /*--- Velocities ---*/
    velocityI[iDim] = psiConvI[iDim + 1] = vI[iDim + 1];
    velocityJ[iDim] = psiConvJ[iDim + 1] = vJ[iDim + 1];
  }

  /*--- Pressure and Density ---*/
  pressureI = vI[nDim + 1];
  pressureJ = vJ[nDim + 1];
  densityI = vI[nDim + 2];
  densityJ = vJ[nDim + 2];

  /*--- Enthalpy ---*/
  enthalpyI = psiConvI[nVar - 1] = vI[nDim + 3];
  enthalpyJ = psiConvJ[nVar - 1] = vJ[nDim + 3];

  /*--- Face area (norm or the normal vector) ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  /*-- Unit Normal ---*/
  for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

  /*--- Mass and pressure fluxes defined by derived classes ---*/

  ComputeMassAndPressureFluxes(config, massFlux, pressure);
  dissFlux = fabs(massFlux);

  flux[0] = massFlux;

  for (iDim = 0; iDim < nDim; iDim++)
    flux[iDim + 1] = 0.5 * massFlux * (psiConvI[iDim + 1] + psiConvJ[iDim + 1]) +
                     0.5 * dissFlux * (psiConvI[iDim + 1] - psiConvJ[iDim + 1]) + unitNormal[iDim] * pressure;

  flux[nVar - 1] = 0.5 * massFlux * (psiConvI[nVar - 1] + psiConvJ[nVar - 1]) +
                   0.5 * dissFlux * (psiConvI[nVar - 1] - psiConvJ[nVar - 1]);

  for (iVar = 0; iVar < nVar; iVar++) flux[iVar] *= area;

  /*--- Space to end preaccumulation ---*/

  AD::SetPreaccOut(flux, nVar);
  AD::EndPreacc();

  /*--- If required, compute Jacobians, either approximately (Roe) or numerically ---*/

  if (implicit) {
    if (useAccurateJacobian)
      AccurateJacobian(config, jacobianI, jacobianJ);
    else
      ApproximateJacobian(jacobianI, jacobianJ);
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);
}

CUpwAUSMPLUSUPFlow::CUpwAUSMPLUSUPFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CUpwAUSMPLUSSLAUBaseFlow(valNDim, valNVar, config) {
  hasAnalyticalDerivatives = true;
  minf = config->GetMach();
  kp = 0.25;
  ku = 0.75;
  sigma = 1.0;

  if (minf < EPS)
    SU2_MPI::Error("AUSM+Up requires a reference Mach number (\"MACH_NUMBER\") greater than 0.", CURRENT_FUNCTION);
}

void CUpwAUSMPLUSUPFlow::ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& valPressure) {
  /*--- Projected velocities ---*/

  su2double projVelocityI = 0.0, projVelocityJ = 0.0;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];
  }

  /*--- Compute interface speed of sound (aF) ---*/

  su2double astarL = sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * enthalpyI);
  su2double astarR = sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * enthalpyJ);

  su2double ahatL = astarL * astarL / max(astarL, projVelocityI);
  su2double ahatR = astarR * astarR / max(astarR, -projVelocityJ);

  su2double aF = min(ahatL, ahatR);

  /*--- Left and right pressures and Mach numbers ---*/

  su2double mLP, betaLP, mRM, betaRM;

  su2double mL = projVelocityI / aF;
  su2double mR = projVelocityJ / aF;

  su2double mFsq = 0.5 * (mL * mL + mR * mR);
  su2double param1 = max(mFsq, minf * minf);
  su2double mrefsq = min(1.0, param1);

  su2double fa = 2.0 * sqrt(mrefsq) - mrefsq;

  su2double alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);
  su2double beta = 1.0 / 8.0;

  if (fabs(mL) <= 1.0) {
    su2double p1 = 0.25 * (mL + 1.0) * (mL + 1.0);
    su2double p2 = (mL * mL - 1.0) * (mL * mL - 1.0);

    mLP = p1 + beta * p2;
    betaLP = p1 * (2.0 - mL) + alpha * mL * p2;
  } else {
    mLP = 0.5 * (mL + fabs(mL));
    betaLP = mLP / mL;
  }

  if (fabs(mR) <= 1.0) {
    su2double p1 = 0.25 * (mR - 1.0) * (mR - 1.0);
    su2double p2 = (mR * mR - 1.0) * (mR * mR - 1.0);

    mRM = -p1 - beta * p2;
    betaRM = p1 * (2.0 + mR) - alpha * mR * p2;
  } else {
    mRM = 0.5 * (mR - fabs(mR));
    betaRM = mRM / mR;
  }

  /*--- Pressure and velocity diffusion terms ---*/

  su2double rhoF = 0.5 * (densityI + densityJ);
  su2double mp = -(kp / fa) * max((1.0 - sigma * mFsq), 0.0) * (pressureJ - pressureI) / (rhoF * aF * aF);

  su2double pu = -ku * fa * betaLP * betaRM * 2.0 * rhoF * aF * (projVelocityJ - projVelocityI);

  /*--- Finally the fluxes ---*/

  su2double mF = mLP + mRM + mp;
  mdot = aF * (max(mF, 0.0) * densityI + min(mF, 0.0) * densityJ);

  valPressure = betaLP * pressureI + betaRM * pressureJ + pu;

  if (!implicit || !useAccurateJacobian) return;

  /*--- Analytical differentiation of the face mass flux and
   valPressure (in reverse mode, "?_b" denotes dmot_d?). ---*/

  /*--- limited mean Mach number (used in division...) ---*/
  su2double mf = max(numeric_limits<passivedouble>::epsilon(), sqrt(mFsq));

  for (int outVar = 0; outVar < 2; ++outVar) {
    su2double aFB = 0.0, mFB = 0.0, mfB = 0.0, rhoFB = 0.0, faB = 0.0, alphaB = 0.0, rhoIB = 0.0, rhoJB = 0.0,
              pIB = 0.0, pJB = 0.0, vnIB = 0.0, vnJB = 0.0, mRB = 0.0, mLB = 0.0, betaLPB = 0.0, betaRMB = 0.0,
              tmp = 0.0;

    if (outVar == 0) {
      /*--- mdot = ... ---*/
      if (mF > 0.0) {
        aFB += mF * densityI;
        mFB += aF * densityI;
        rhoIB += mF * aF;
      } else {
        aFB += mF * densityJ;
        mFB += aF * densityJ;
        rhoJB += mF * aF;
      }

      /*--- mp = ... ---*/
      if (sigma * mFsq < 1.0) {
        rhoFB -= mp / rhoF * mFB;
        faB -= mp / fa * mFB;
        aFB -= 2.0 * mp / aF * mFB;
        mfB += 2.0 * sigma * mf * (kp / fa) * (pressureJ - pressureI) / (rhoF * aF * aF) * mFB;
        tmp = -(kp / fa) * (1.0 - sigma * mFsq) / (rhoF * aF * aF);
        pIB -= tmp * mFB;
        pJB += tmp * mFB;
      }

      /*--- rhoF = ... ---*/
      rhoIB += 0.5 * rhoFB;
      rhoJB += 0.5 * rhoFB;

      /*--- mRM = ... ---*/
      if (fabs(mR) < 1.0)
        mRB += (1.0 - mR) * (0.5 + 4.0 * beta * mR * (mR + 1.0)) * mFB;
      else if (mR <= -1.0)
        mRB += mFB;

      /*--- mLP = ... ---*/
      if (fabs(mL) < 1.0)
        mLB += (1.0 + mL) * (0.5 + 4.0 * beta * mL * (mL - 1.0)) * mFB;
      else if (mL >= 1.0)
        mLB += mFB;
    } else {
      /*--- valPressure = ... ---*/
      pIB += betaLP;
      betaLPB += pressureI;
      pJB += betaRM;
      betaRMB += pressureJ;

      /*--- pu = ... ---*/
      rhoFB += pu / rhoF;
      faB += pu / fa;
      aFB += pu / aF;
      tmp = -ku * fa * 2.0 * rhoF * aF * (projVelocityJ - projVelocityI);
      betaLPB += tmp * betaRM;
      betaRMB += tmp * betaLP;
      tmp = -ku * fa * betaLP * betaRM * 2.0 * rhoF * aF;
      vnIB -= tmp;
      vnJB += tmp;

      /*--- rhoF = ... ---*/
      rhoIB += 0.5 * rhoFB;
      rhoJB += 0.5 * rhoFB;

      /*--- betaRM = ... ---*/
      if (fabs(mR) < 1.0) {
        tmp = mR * mR - 1.0;
        mRB += tmp * (0.75 - alpha * (5.0 * tmp + 4.0)) * betaRMB;
        alphaB -= mR * tmp * tmp * betaRMB;
      }

      /*--- betaLP = ... ---*/
      if (fabs(mL) < 1.0) {
        tmp = mL * mL - 1.0;
        mLB -= tmp * (0.75 - alpha * (5.0 * tmp + 4.0)) * betaLPB;
        alphaB += mL * tmp * tmp * betaLPB;
      }

      /*--- alpha = ... ---*/
      faB += 1.875 * fa * alphaB;
    }

    /*--- steps shared by both ---*/
    /*--- fa = ... ---*/
    su2double mrefB = 2.0 * (1.0 - sqrt(mrefsq)) * faB;

    /*--- mrefsq = ... ---*/
    if (mf < 1.0 && mf > minf) mfB += mrefB;

    /*--- mFsq = ... ---*/
    mLB += 0.5 * mL / mf * mfB;
    mRB += 0.5 * mR / mf * mfB;

    /*--- mL/R = ... ---*/
    vnIB += mLB / aF;
    vnJB += mRB / aF;
    aFB -= (mL * mLB + mR * mRB) / aF;

    /*--- aF,ahat,astar = f(H_i,H_j) ---*/
    su2double astarB = aFB, hIB, hJB;

    if (ahatL < ahatR) {
      if (astarL <= projVelocityI) {
        tmp = astarL / projVelocityI;
        astarB *= 2.0 * tmp;
        vnIB -= tmp * tmp * aFB;
      }
      hIB = sqrt(0.5 * (gamma - 1.0) / ((gamma + 1.0) * enthalpyI)) * astarB;
      hJB = 0.0;
    } else {
      if (astarR <= -projVelocityJ) {
        tmp = -astarR / projVelocityJ;
        astarB *= 2.0 * tmp;
        vnJB += tmp * tmp * aFB;
      }
      hJB = sqrt(0.5 * (gamma - 1.0) / ((gamma + 1.0) * enthalpyJ)) * astarB;
      hIB = 0.0;
    }

    /*--- store derivatives ---*/
    su2double *targetI = (outVar == 0 ? dmdotDVi : dpresDVi), *targetJ = (outVar == 0 ? dmdotDVj : dpresDVj);
    targetI[5] = targetJ[5] = 0.0;

    /*--- ProjVelocity = ... ---*/
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      targetI[iDim] = unitNormal[iDim] * vnIB;
      targetJ[iDim] = unitNormal[iDim] * vnJB;
    }
    targetI[nDim] = pIB;
    targetJ[nDim] = pJB;
    targetI[nDim + 1] = rhoIB;
    targetJ[nDim + 1] = rhoJB;
    targetI[nDim + 2] = hIB;
    targetJ[nDim + 2] = hJB;
  }
}

CUpwAUSMPLUSUP2Flow::CUpwAUSMPLUSUP2Flow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CUpwAUSMPLUSSLAUBaseFlow(valNDim, valNVar, config) {
  minf = config->GetMach();
  kp = 0.25;
  sigma = 1.0;

  if (minf < EPS)
    SU2_MPI::Error("AUSM+Up2 requires a reference Mach number (\"MACH_NUMBER\") greater than 0.", CURRENT_FUNCTION);
}

void CUpwAUSMPLUSUP2Flow::ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& valPressure) {
  /*--- Projected velocities and squared magnitude ---*/

  su2double projVelocityI = 0.0, projVelocityJ = 0.0, sqVel = 0.0;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];

    sqVel += 0.5 * (velocityI[iDim] * velocityI[iDim] + velocityJ[iDim] * velocityJ[iDim]);
  }

  /*--- Compute interface speed of sound (aF) ---*/

  su2double astarL = sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * enthalpyI);
  su2double astarR = sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * enthalpyJ);

  su2double ahatL = astarL * astarL / max(astarL, projVelocityI);
  su2double ahatR = astarR * astarR / max(astarR, -projVelocityJ);

  su2double aF = min(ahatL, ahatR);

  /*--- Left and right valPressure functions and Mach numbers ---*/

  su2double mLP, pLP, mRM, pRM;

  su2double mL = projVelocityI / aF;
  su2double mR = projVelocityJ / aF;

  su2double mFsq = 0.5 * (mL * mL + mR * mR);
  su2double param1 = max(mFsq, minf * minf);
  su2double mrefsq = min(1.0, param1);

  su2double fa = 2.0 * sqrt(mrefsq) - mrefsq;

  su2double alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);
  su2double beta = 1.0 / 8.0;

  if (fabs(mL) <= 1.0) {
    su2double p1 = 0.25 * (mL + 1.0) * (mL + 1.0);
    su2double p2 = (mL * mL - 1.0) * (mL * mL - 1.0);

    mLP = p1 + beta * p2;
    pLP = p1 * (2.0 - mL) + alpha * mL * p2;
  } else {
    mLP = 0.5 * (mL + fabs(mL));
    pLP = mLP / mL;
  }

  if (fabs(mR) <= 1.0) {
    su2double p1 = 0.25 * (mR - 1.0) * (mR - 1.0);
    su2double p2 = (mR * mR - 1.0) * (mR * mR - 1.0);

    mRM = -p1 - beta * p2;
    pRM = p1 * (2.0 + mR) - alpha * mR * p2;
  } else {
    mRM = 0.5 * (mR - fabs(mR));
    pRM = mRM / mR;
  }

  /*--- Mass flux with valPressure diffusion term ---*/

  su2double rhoF = 0.5 * (densityI + densityJ);
  su2double mp = -(kp / fa) * max((1.0 - sigma * mFsq), 0.0) * (pressureJ - pressureI) / (rhoF * aF * aF);

  su2double mF = mLP + mRM + mp;
  mdot = aF * (max(mF, 0.0) * densityI + min(mF, 0.0) * densityJ);

  /*--- Modified valPressure flux ---*/

  valPressure = 0.5 * (pressureJ + pressureI) + 0.5 * (pLP - pRM) * (pressureI - pressureJ) +
                sqrt(sqVel) * (pLP + pRM - 1.0) * rhoF * aF;
}

CUpwSLAUFlow::CUpwSLAUFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation)
    : CUpwAUSMPLUSSLAUBaseFlow(valNDim, valNVar, config) {
  slauLowDiss = lowDissipation;
  slau2 = false;
}

CUpwSLAU2Flow::CUpwSLAU2Flow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation)
    : CUpwSLAUFlow(valNDim, valNVar, config, lowDissipation) {
  /*--- The difference between SLAU and SLAU2 is minimal, so we derive from SLAU and set this flag
   so that the ComputeMassAndPressureFluxes function modifies the pressure according to SLAU2.
   This is safe since this constructor is guaranteed to execute after SLAU's one. ---*/
  slau2 = true;
}

void CUpwSLAUFlow::ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& valPressure) {
  /*--- Project velocities and speed of sound ---*/

  su2double projVelocityI = 0.0, projVelocityJ = 0.0, sqVeli = 0.0, sqVelj = 0.0;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];

    sqVeli += velocityI[iDim] * velocityI[iDim];
    sqVelj += velocityJ[iDim] * velocityJ[iDim];
  }

  su2double energyI = enthalpyI - pressureI / densityI;
  soundSpeedI = sqrt(fabs(gamma * gammaMinusOne * (energyI - 0.5 * sqVeli)));

  su2double energyJ = enthalpyJ - pressureJ / densityJ;
  soundSpeedJ = sqrt(fabs(gamma * gammaMinusOne * (energyJ - 0.5 * sqVelj)));

  /*--- Compute interface speed of sound (aF), and left/right Mach number ---*/

  su2double aF = 0.5 * (soundSpeedI + soundSpeedJ);
  su2double mL = projVelocityI / aF;
  su2double mR = projVelocityJ / aF;

  /*--- Smooth function of the local Mach number---*/

  su2double machTilde = min(1.0, (1.0 / aF) * sqrt(0.5 * (sqVeli + sqVelj)));
  su2double chi = pow((1.0 - machTilde), 2.0);
  su2double fRho = -max(min(mL, 0.0), -1.0) * min(max(mR, 0.0), 1.0);

  /*--- Mean normal velocity with density weighting ---*/

  su2double vnMag = (densityI * fabs(projVelocityI) + densityJ * fabs(projVelocityJ)) / (densityI + densityJ);
  su2double vnMagL = (1.0 - fRho) * vnMag + fRho * fabs(projVelocityI);
  su2double vnMagR = (1.0 - fRho) * vnMag + fRho * fabs(projVelocityJ);

  /*--- Mass flux function ---*/

  mdot = 0.5 * (densityI * (projVelocityI + vnMagL) + densityJ * (projVelocityJ - vnMagR) -
                (chi / aF) * (pressureJ - pressureI));

  /*--- Pressure function ---*/

  su2double betaL, betaR, valDissipationIj;

  if (fabs(mL) < 1.0)
    betaL = 0.25 * (2.0 - mL) * pow((mL + 1.0), 2.0);
  else if (mL >= 0)
    betaL = 1.0;
  else
    betaL = 0.0;

  if (fabs(mR) < 1.0)
    betaR = 0.25 * (2.0 + mR) * pow((mR - 1.0), 2.0);
  else if (mR >= 0)
    betaR = 0.0;
  else
    betaR = 1.0;

  if (slauLowDiss)
    valDissipationIj = GetRoeDissipation(dissipationI, dissipationJ, sensorI, sensorJ, config);
  else
    valDissipationIj = 1.0;

  valPressure = 0.5 * (pressureI + pressureJ) + 0.5 * (betaL - betaR) * (pressureI - pressureJ);

  if (!slau2)
    valPressure += valDissipationIj * (1.0 - chi) * (betaL + betaR - 1.0) * 0.5 * (pressureI + pressureJ);
  else
    valPressure +=
        valDissipationIj * sqrt(0.5 * (sqVeli + sqVelj)) * (betaL + betaR - 1.0) * aF * 0.5 * (densityI + densityJ);
}

CUpwAUSMFlow::CUpwAUSMFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  if (config->GetDynamicGrid() && (SU2_MPI::GetRank() == MASTER_NODE))
    cout << "WARNING: Grid velocities are NOT yet considered in AUSM-type schemes." << endl;

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  flux = new su2double[nVar];
  diffU = new su2double[nVar];
  deltaWave = new su2double[nVar];
  projFluxI = new su2double[nVar];
  projFluxJ = new su2double[nVar];
  lambda = new su2double[nVar];
  epsilon = new su2double[nVar];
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

CUpwAUSMFlow::~CUpwAUSMFlow() {
  delete[] flux;
  delete[] diffU;
  delete[] deltaWave;
  delete[] projFluxI;
  delete[] projFluxJ;
  delete[] lambda;
  delete[] epsilon;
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

CNumerics::ResidualType<> CUpwAUSMFlow::ComputeResidual(const CConfig* config) {
  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  AD::StartPreacc();
  AD::SetPreaccIn(normal, nDim);
  AD::SetPreaccIn(vI, nDim + 4);
  AD::SetPreaccIn(vJ, nDim + 4);

  /*--- Face area (norm or the normal vector) ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  /*-- Unit Normal ---*/
  for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

  /*--- Primitive variables at point i ---*/
  sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim + 1];
    sqVel += velocityI[iDim] * velocityI[iDim];
  }
  pressureI = vI[nDim + 1];
  densityI = vI[nDim + 2];
  enthalpyI = vI[nDim + 3];
  energyI = enthalpyI - pressureI / densityI;
  soundSpeedI = sqrt(fabs(gamma * gammaMinusOne * (energyI - 0.5 * sqVel)));

  /*--- Primitive variables at point j ---*/
  sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityJ[iDim] = vJ[iDim + 1];
    sqVel += velocityJ[iDim] * velocityJ[iDim];
  }
  pressureJ = vJ[nDim + 1];
  densityJ = vJ[nDim + 2];
  enthalpyJ = vJ[nDim + 3];
  energyJ = enthalpyJ - pressureJ / densityJ;
  soundSpeedJ = sqrt(fabs(gamma * gammaMinusOne * (energyJ - 0.5 * sqVel)));

  /*--- Projected velocities ---*/
  projVelocityI = 0.0;
  projVelocityJ = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];
  }

  mL = projVelocityI / soundSpeedI;
  mR = projVelocityJ / soundSpeedJ;

  if (fabs(mL) <= 1.0)
    mLP = 0.25 * (mL + 1.0) * (mL + 1.0);
  else
    mLP = 0.5 * (mL + fabs(mL));

  if (fabs(mR) <= 1.0)
    mRM = -0.25 * (mR - 1.0) * (mR - 1.0);
  else
    mRM = 0.5 * (mR - fabs(mR));

  mF = mLP + mRM;

  if (fabs(mL) <= 1.0)
    pLP = 0.25 * pressureI * (mL + 1.0) * (mL + 1.0) * (2.0 - mL);
  else
    pLP = 0.5 * pressureI * (mL + fabs(mL)) / mL;

  if (fabs(mR) <= 1.0)
    pRM = 0.25 * pressureJ * (mR - 1.0) * (mR - 1.0) * (2.0 + mR);
  else
    pRM = 0.5 * pressureJ * (mR - fabs(mR)) / mR;

  pF = pLP + pRM;
  phi = fabs(mF);

  flux[0] = 0.5 * (mF * ((densityI * soundSpeedI) + (densityJ * soundSpeedJ)) -
                   phi * ((densityJ * soundSpeedJ) - (densityI * soundSpeedI)));
  for (iDim = 0; iDim < nDim; iDim++)
    flux[iDim + 1] =
        0.5 * (mF * ((densityI * soundSpeedI * velocityI[iDim]) + (densityJ * soundSpeedJ * velocityJ[iDim])) -
               phi * ((densityJ * soundSpeedJ * velocityJ[iDim]) - (densityI * soundSpeedI * velocityI[iDim]))) +
        unitNormal[iDim] * pF;
  flux[nVar - 1] = 0.5 * (mF * ((densityI * soundSpeedI * enthalpyI) + (densityJ * soundSpeedJ * enthalpyJ)) -
                          phi * ((densityJ * soundSpeedJ * enthalpyJ) - (densityI * soundSpeedI * enthalpyI)));

  for (iVar = 0; iVar < nVar; iVar++) flux[iVar] *= area;

  AD::SetPreaccOut(flux, nVar);
  AD::EndPreacc();

  /*--- Roe's Jacobian for AUSM (this must be fixed) ---*/
  if (implicit) {
    /*--- Mean Roe variables iPoint and jPoint ---*/
    r = sqrt(fabs(densityJ / densityI));
    roeDensity = r * densityI;
    sqVel = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      roeVelocity[iDim] = (r * velocityJ[iDim] + velocityI[iDim]) / (r + 1);
      sqVel += roeVelocity[iDim] * roeVelocity[iDim];
    }
    roeEnthalpy = (r * enthalpyJ + enthalpyI) / (r + 1);
    roeSoundSpeed = sqrt(fabs((gamma - 1) * (roeEnthalpy - 0.5 * sqVel)));

    /*--- Compute P and Lambda (do it with the Normal) ---*/
    GetPMatrix(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, pTensor);

    projVelocity = 0.0;
    projVelocityI = 0.0;
    projVelocityJ = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      projVelocity += roeVelocity[iDim] * unitNormal[iDim];
      projVelocityI += velocityI[iDim] * unitNormal[iDim];
      projVelocityJ += velocityJ[iDim] * unitNormal[iDim];
    }

    /*--- Flow eigenvalues and Entropy correctors ---*/
    for (iDim = 0; iDim < nDim; iDim++) lambda[iDim] = projVelocity;
    lambda[nVar - 2] = projVelocity + roeSoundSpeed;
    lambda[nVar - 1] = projVelocity - roeSoundSpeed;

    /*--- Compute inverse P ---*/
    GetPMatrixInv(roeDensity, roeVelocity, roeSoundSpeed, unitNormal, invPTensor);

    /*--- Jacobias of the inviscid flux, scale = 0.5 because val_residual ~ 0.5*(fc_i+fc_j)*Normal ---*/
    GetInviscidProjJac(velocityI, &energyI, normal, 0.5, jacobianI);
    GetInviscidProjJac(velocityJ, &energyJ, normal, 0.5, jacobianJ);

    /*--- Roe's Flux approximation ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      for (jVar = 0; jVar < nVar; jVar++) {
        projModJacTensorIj = 0.0;
        /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/
        for (kVar = 0; kVar < nVar; kVar++)
          projModJacTensorIj += pTensor[iVar][kVar] * fabs(lambda[kVar]) * invPTensor[kVar][jVar];
        jacobianI[iVar][jVar] += 0.5 * projModJacTensorIj * area;
        jacobianJ[iVar][jVar] -= 0.5 * projModJacTensorIj * area;
      }
    }
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);
}
