/*!
 * \file flow_diffusion.cpp
 * \brief Implementation of numerics classes for discretization
 *        of viscous fluxes in fluid flow problems.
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

#include "../../../include/numerics/flow/flow_diffusion.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CAvgGradBase::CAvgGradBase(unsigned short valNDim,
                             unsigned short valNVar,
                             unsigned short valNPrimVar,
                             bool correctGrad,
                             const CConfig* config)
    : CNumerics(valNDim, valNVar, config),
      nPrimVar(valNPrimVar),
      correctGradient(correctGrad) {

  unsigned short iVar, iDim;

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  tauWallI = 0; tauWallJ = 0;

  meanPrimVar = new su2double [nPrimVar];

  meanGradPrimVar = new su2double* [nPrimVar];
  for (iVar = 0; iVar < nPrimVar; iVar++)
    meanGradPrimVar[iVar] = new su2double [nDim];


  tauJacobianI = new su2double* [nDim];
  for (iDim = 0; iDim < nDim; iDim++) {
    tauJacobianI[iDim] = new su2double [nVar];
  }

  heatFluxJacI = new su2double[nVar];

  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }

}

CAvgGradBase::~CAvgGradBase() {

  delete [] meanPrimVar;

  if (meanGradPrimVar != nullptr) {
    for (unsigned short iVar = 0; iVar < nPrimVar; iVar++)
      delete [] meanGradPrimVar[iVar];
    delete [] meanGradPrimVar;
  }


  if (tauJacobianI != nullptr) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      delete [] tauJacobianI[iDim];
    }
    delete [] tauJacobianI;
  }

  delete [] heatFluxJacI;

  if (jacobianI != nullptr) {
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      delete [] jacobianI[iVar];
      delete [] jacobianJ[iVar];
    }
    delete [] jacobianI;
    delete [] jacobianJ;
  }

}

void CAvgGradBase::CorrectGradient(su2double** gradPrimVar,
                                    const su2double* valPrimVarI,
                                    const su2double* valPrimVarJ,
                                    const su2double* valEdgeVector,
                                    const su2double valDistIj2,
                                    const unsigned short valNPrimVar) {
  for (unsigned short iVar = 0; iVar < valNPrimVar; iVar++) {
    su2double projMeanGradPrimVarEdge = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      projMeanGradPrimVarEdge += gradPrimVar[iVar][iDim]*valEdgeVector[iDim];
    }
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      gradPrimVar[iVar][iDim] -= (projMeanGradPrimVarEdge -
                                 (valPrimVarJ[iVar]-valPrimVarI[iVar]))*valEdgeVector[iDim] / valDistIj2;
    }
  }
}

void CAvgGradBase::SetStressTensor(const su2double *primvar,
                           const su2double* const *gradprimvar,
                           const su2double turbKe,
                           const su2double laminarViscosity,
                           const su2double eddyViscosity,
                           const CConfig* config) {

  const su2double density = primvar[nDim+2];

  /* --- If UQ methodology is used, use the perturbed Reynolds stress tensor
   * for the turbulent part of tau. Otherwise both the laminar and turbulent
   * parts of tau can be computed with the total viscosity. --- */

  if (sstParsedOptions.uq) {
    // laminar part
    ComputeStressTensor(nDim, tau, gradprimvar+1, laminarViscosity);
    // add turbulent part which was perturbed
    for (unsigned short iDim = 0 ; iDim < nDim; iDim++)
      for (unsigned short jDim = 0 ; jDim < nDim; jDim++)
        tau[iDim][jDim] += (-density) * meanPerturbedRSM[iDim][jDim];
  } else {
    const su2double totalViscosity = laminarViscosity + eddyViscosity;
    // turb_ke is not considered in the stress tensor, see #797
    ComputeStressTensor(nDim, tau, gradprimvar+1, totalViscosity, density, su2double(0.0));
  }

  /* --- If the Stochastic Backscatter Model is active, add random contribution to stress tensor ---*/

  if (config->GetSBSParam().stochasticBackscatter) {
    for (unsigned short iDim = 0 ; iDim < nDim; iDim++)
      for (unsigned short jDim = 0 ; jDim < nDim; jDim++) {
        tau[iDim][jDim] += stochReynStress[iDim][jDim];
      }
  }

}

void CAvgGradBase::SetStochReynStress(const CConfig* config) {
  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    meanStochVar[iDim] = 0.5*(stochVarI[iDim] + stochVarJ[iDim]);
  su2double tkeEstimI = 0.0, tkeEstimJ = 0.0;
  if (max(lesModeI, lesModeJ) > config->GetSBSParam().stochFdThreshold) {
    tkeEstimI = pow(eddyViscosityI/distI, 2);
    tkeEstimJ = pow(eddyViscosityJ/distJ, 2);
  }
  su2double meanTurbKeEstim = 0.5*(tkeEstimI + tkeEstimJ);
  su2double intensityCoeff = ComputeStochRelaxFactor(config);
  ComputeStochReynStress(meanPrimVar[nDim+2], meanTurbKeEstim,
                         meanStochVar, intensityCoeff, stochReynStress);
}

void CAvgGradBase::SetHeatFluxVector(const su2double* const* gradprimvar, const su2double eddyViscosity,
                                      const su2double thermalConductivity, const su2double heatCapacityCp) {
  const su2double heatFluxFactor =
      thermalConductivity + heatCapacityCp * eddyViscosity / prandtlTurb;

  /*--- Gradient of primitive variables -> [Temp vel_x vel_y vel_z Pressure] ---*/
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    heatFluxVector[iDim] = heatFluxFactor * gradprimvar[0][iDim];
  }
}

void CAvgGradBase::AddTauWall(const su2double *valUnitNormal,
                               const su2double tauWall) {

  /*--- Compute the wall shear stress as the magnitude of the
   tangential projection of the shear stress tensor. ---*/

  su2double tauTangent[MAXNDIM];
  GeometryToolbox::TangentProjection(nDim, tau, valUnitNormal, tauTangent);

  su2double wallShearStress = GeometryToolbox::Norm(nDim, tauTangent);
  su2double scale = tauWall / fmax(wallShearStress, EPS);

  /*--- scale the stress tensor by the ratio of the wall shear stress
   (from wall functions) to the one computed above. ---*/

  for (auto iDim = 0u; iDim < nDim; iDim++)
    for (auto jDim = 0u; jDim < nDim; jDim++)
      tau[iDim][jDim] *= scale;
}

void CAvgGradBase::SetTauJacobian(const su2double *valMeanPrimVar,
                                   const su2double laminarViscosity,
                                   const su2double eddyViscosity,
                                   const su2double distIj,
                                   const su2double *valNormal) {

  /*--- QCR and wall functions are **not** accounted for here ---*/

  const su2double density = valMeanPrimVar[nDim+2];
  const su2double totalViscosity = laminarViscosity + eddyViscosity;
  const su2double xi = totalViscosity/(density*distIj);

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    for (unsigned short jDim = 0; jDim < nDim; jDim++) {
      // Jacobian w.r.t. momentum
      tauJacobianI[iDim][jDim+1] = -xi*(delta[iDim][jDim] + valNormal[iDim]*valNormal[jDim]/3.0);
    }
    // Jacobian w.r.t. density
    tauJacobianI[iDim][0] = 0;
    for (unsigned short jDim = 0; jDim < nDim; jDim++) {
       tauJacobianI[iDim][0] -= tauJacobianI[iDim][jDim+1]*valMeanPrimVar[jDim+1];
    }
    // Jacobian w.r.t. energy
    tauJacobianI[iDim][nDim+1] = 0;
  }
}

void CAvgGradBase::SetIncTauJacobian(const su2double laminarViscosity,
                                      const su2double eddyViscosity,
                                      const su2double distIj,
                                      const su2double *valNormal) {

  const su2double totalViscosity = laminarViscosity + eddyViscosity;
  const su2double xi = totalViscosity/distIj;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    tauJacobianI[iDim][0] = 0;
    for (unsigned short jDim = 0; jDim < nDim; jDim++) {
      tauJacobianI[iDim][jDim+1] = -xi*(delta[iDim][jDim] + valNormal[iDim]*valNormal[jDim]/3.0);
    }
    tauJacobianI[iDim][nDim+1] = 0;
  }
}

void CAvgGradBase::GetViscousProjFlux(const su2double *primvar,
                                       const su2double *valNormal) {

  /*--- Primitive variables -> [Temp vel_x vel_y vel_z Pressure] ---*/

  su2double fluxTensor[5][3];

  if (nDim == 2) {
    fluxTensor[0][0] = 0.0;
    fluxTensor[1][0] = tau[0][0];
    fluxTensor[2][0] = tau[0][1];
    fluxTensor[3][0] = tau[0][0]*primvar[1] + tau[0][1]*primvar[2]+
        heatFluxVector[0];
    fluxTensor[0][1] = 0.0;
    fluxTensor[1][1] = tau[1][0];
    fluxTensor[2][1] = tau[1][1];
    fluxTensor[3][1] = tau[1][0]*primvar[1] + tau[1][1]*primvar[2]+
        heatFluxVector[1];
  } else {
    fluxTensor[0][0] = 0.0;
    fluxTensor[1][0] = tau[0][0];
    fluxTensor[2][0] = tau[0][1];
    fluxTensor[3][0] = tau[0][2];
    fluxTensor[4][0] = tau[0][0]*primvar[1] + tau[0][1]*primvar[2] + tau[0][2]*primvar[3] +
        heatFluxVector[0];
    fluxTensor[0][1] = 0.0;
    fluxTensor[1][1] = tau[1][0];
    fluxTensor[2][1] = tau[1][1];
    fluxTensor[3][1] = tau[1][2];
    fluxTensor[4][1] = tau[1][0]*primvar[1] + tau[1][1]*primvar[2] + tau[1][2]*primvar[3] +
        heatFluxVector[1];
    fluxTensor[0][2] = 0.0;
    fluxTensor[1][2] = tau[2][0];
    fluxTensor[2][2] = tau[2][1];
    fluxTensor[3][2] = tau[2][2];
    fluxTensor[4][2] = tau[2][0]*primvar[1] + tau[2][1]*primvar[2] + tau[2][2]*primvar[3] +
        heatFluxVector[2];
  }

  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    projFluxTensor[iVar] = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      projFluxTensor[iVar] += fluxTensor[iVar][iDim] * valNormal[iDim];
  }

}

void CAvgGradBase::GetViscousProjJacs(const su2double *valMeanPrimVar,
                                       const su2double dS,
                                       const su2double *projViscFlux,
                                       su2double **projJacTensorI,
                                       su2double **projJacTensorJ) {

  const su2double density = valMeanPrimVar[nDim+2];
  const su2double factor = 0.5/density;

  if (nDim == 2) {

    projJacTensorI[0][0] = 0.0;
    projJacTensorI[0][1] = 0.0;
    projJacTensorI[0][2] = 0.0;
    projJacTensorI[0][3] = 0.0;
    projJacTensorI[1][0] = dS*tauJacobianI[0][0];
    projJacTensorI[1][1] = dS*tauJacobianI[0][1];
    projJacTensorI[1][2] = dS*tauJacobianI[0][2];
    projJacTensorI[1][3] = dS*tauJacobianI[0][3];
    projJacTensorI[2][0] = dS*tauJacobianI[1][0];
    projJacTensorI[2][1] = dS*tauJacobianI[1][1];
    projJacTensorI[2][2] = dS*tauJacobianI[1][2];
    projJacTensorI[2][3] = dS*tauJacobianI[1][3];
    const su2double contraction = tauJacobianI[0][0]*valMeanPrimVar[1] +
                                  tauJacobianI[1][0]*valMeanPrimVar[2];
    projJacTensorI[3][0] = dS*(contraction - heatFluxJacI[0]);
    projJacTensorI[3][1] = -dS*(tauJacobianI[0][0] + heatFluxJacI[1]);
    projJacTensorI[3][2] = -dS*(tauJacobianI[1][0] + heatFluxJacI[2]);
    projJacTensorI[3][3] = -dS*heatFluxJacI[3];

    for (unsigned short iVar = 0; iVar < nVar; iVar++)
      for (unsigned short jVar = 0; jVar < nVar; jVar++)
        projJacTensorJ[iVar][jVar] = -projJacTensorI[iVar][jVar];

    const su2double projViscousfluxVel= projViscFlux[1]*valMeanPrimVar[1] +
                                          projViscFlux[2]*valMeanPrimVar[2];
    projJacTensorI[3][0] -= factor*projViscousfluxVel;
    projJacTensorJ[3][0] -= factor*projViscousfluxVel;
    projJacTensorI[3][1] += factor*projViscFlux[1];
    projJacTensorJ[3][1] += factor*projViscFlux[1];
    projJacTensorI[3][2] += factor*projViscFlux[2];
    projJacTensorJ[3][2] += factor*projViscFlux[2];


  } else {

    projJacTensorI[0][0] = 0.0;
    projJacTensorI[0][1] = 0.0;
    projJacTensorI[0][2] = 0.0;
    projJacTensorI[0][3] = 0.0;
    projJacTensorI[0][4] = 0.0;
    projJacTensorI[1][0] = dS*tauJacobianI[0][0];
    projJacTensorI[1][1] = dS*tauJacobianI[0][1];
    projJacTensorI[1][2] = dS*tauJacobianI[0][2];
    projJacTensorI[1][3] = dS*tauJacobianI[0][3];
    projJacTensorI[1][4] = dS*tauJacobianI[0][4];
    projJacTensorI[2][0] = dS*tauJacobianI[1][0];
    projJacTensorI[2][1] = dS*tauJacobianI[1][1];
    projJacTensorI[2][2] = dS*tauJacobianI[1][2];
    projJacTensorI[2][3] = dS*tauJacobianI[1][3];
    projJacTensorI[2][4] = dS*tauJacobianI[1][4];
    projJacTensorI[3][0] = dS*tauJacobianI[2][0];
    projJacTensorI[3][1] = dS*tauJacobianI[2][1];
    projJacTensorI[3][2] = dS*tauJacobianI[2][2];
    projJacTensorI[3][3] = dS*tauJacobianI[2][3];
    projJacTensorI[3][4] = dS*tauJacobianI[2][4];
    const su2double contraction = tauJacobianI[0][0]*valMeanPrimVar[1] +
                                  tauJacobianI[1][0]*valMeanPrimVar[2] +
                                  tauJacobianI[2][0]*valMeanPrimVar[3];
    projJacTensorI[4][0] = dS*(contraction - heatFluxJacI[0]);
    projJacTensorI[4][1] = -dS*(tauJacobianI[0][0] + heatFluxJacI[1]);
    projJacTensorI[4][2] = -dS*(tauJacobianI[1][0] + heatFluxJacI[2]);
    projJacTensorI[4][3] = -dS*(tauJacobianI[2][0] + heatFluxJacI[3]);
    projJacTensorI[4][4] = -dS*heatFluxJacI[4];

    for (unsigned short iVar = 0; iVar < nVar; iVar++)
      for (unsigned short jVar = 0; jVar < nVar; jVar++)
        projJacTensorJ[iVar][jVar] = -projJacTensorI[iVar][jVar];

    const su2double projViscousfluxVel= projViscFlux[1]*valMeanPrimVar[1] +
                                          projViscFlux[2]*valMeanPrimVar[2] +
                                          projViscFlux[3]*valMeanPrimVar[3];
    projJacTensorI[4][0] -= factor*projViscousfluxVel;
    projJacTensorJ[4][0] -= factor*projViscousfluxVel;
    projJacTensorI[4][1] += factor*projViscFlux[1];
    projJacTensorJ[4][1] += factor*projViscFlux[1];
    projJacTensorI[4][2] += factor*projViscFlux[2];
    projJacTensorJ[4][2] += factor*projViscFlux[2];
    projJacTensorI[4][3] += factor*projViscFlux[3];
    projJacTensorJ[4][3] += factor*projViscFlux[3];

  }

}

CAvgGradFlow::CAvgGradFlow(unsigned short valNDim,
                             unsigned short valNVar,
                             bool correctGrad,
                             const CConfig* config)
    : CAvgGradBase(valNDim, valNVar, valNDim+3, correctGrad, config) { }

CNumerics::ResidualType<> CAvgGradFlow::ComputeResidual(const CConfig* config) {

  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim+9);   AD::SetPreaccIn(vJ, nDim+9);
  AD::SetPreaccIn(coordI, nDim); AD::SetPreaccIn(coordJ, nDim);
  AD::SetPreaccIn(primVarGradI, nDim+1, nDim);
  AD::SetPreaccIn(primVarGradJ, nDim+1, nDim);
  AD::SetPreaccIn(turbKeI); AD::SetPreaccIn(turbKeJ);
  AD::SetPreaccIn(tauWallI); AD::SetPreaccIn(tauWallJ);
  AD::SetPreaccIn(normal, nDim);

  unsigned short iVar, jVar, iDim;

  /*--- Normalized normal vector ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  for (iDim = 0; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  primVarI = vI;
  primVarJ = vJ;

  for (iVar = 0; iVar < nPrimVar; iVar++) {
    meanPrimVar[iVar] = 0.5*(primVarI[iVar]+primVarJ[iVar]);
  }

  /*--- Compute vector going from iPoint to jPoint ---*/

  distIj2 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
  }

  /*--- Laminar and Eddy viscosity ---*/

  laminarViscosityI = vI[nDim+5]; laminarViscosityJ = vJ[nDim+5];
  eddyViscosityI = vI[nDim+6]; eddyViscosityJ = vJ[nDim+6];
  thermalConductivityI = vI[nDim+7]; thermalConductivityJ = vJ[nDim+7];
  cpI = vI[nDim + 8]; cpJ = vJ[nDim + 8];

  /*--- Mean Viscosities and turbulent kinetic energy---*/

  meanLaminarViscosity = 0.5*(laminarViscosityI + laminarViscosityJ);
  meanEddyViscosity = 0.5*(eddyViscosityI + eddyViscosityJ);
  meanThermalConductivity = 0.5*(thermalConductivityI + thermalConductivityJ);
  meanTurbKe = 0.5*(turbKeI + turbKeJ);
  meanCp = 0.5 * (cpI + cpJ);

  /*--- Mean gradient approximation ---*/

  for (iVar = 0; iVar < nDim+1; iVar++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradPrimVar[iVar][iDim] = 0.5*(primVarGradI[iVar][iDim] + primVarGradJ[iVar][iDim]);
    }
  }

  /*--- Projection of the mean gradient in the direction of the edge ---*/

  if (correctGradient && distIj2 != 0.0) {
    CorrectGradient(meanGradPrimVar, primVarI, primVarJ, edgeVector,
                    distIj2, nDim+1);
  }

  /*--- Wall shear stress values (wall functions) only used if present for one but not both points (xor) ---*/

  const int scale = (tauWallI > 0.0) ^ (tauWallJ > 0.0);
  meanTauWall = (max(tauWallI,0.0) + max(tauWallJ,0.0)) * scale;

  /*--- If using UQ methodology, set Reynolds Stress tensor and perform perturbation ---*/

  if (sstParsedOptions.uq) {
    ComputePerturbedRSM(nDim, eigValComp, uqPermute, uqDeltaB, uqUrlx,
                        meanGradPrimVar+1, meanPrimVar[nDim+2], meanEddyViscosity,
                        meanTurbKe, meanPerturbedRSM);
  }

  /* --- If the Stochastic Backscatter Model is active, add random contribution to stress tensor ---*/

  if (config->GetSBSParam().stochasticBackscatter) SetStochReynStress(config);

  /*--- Get projected flux tensor (viscous residual) ---*/

  SetStressTensor(meanPrimVar, meanGradPrimVar, meanTurbKe,
                  meanLaminarViscosity, meanEddyViscosity, config);
  if (config->GetSAParsedOptions().qcr2000) {
    const su2double totalViscosity = meanLaminarViscosity + meanEddyViscosity;
    const su2double turbFraction = meanEddyViscosity / fmax(totalViscosity, EPS);
    AddQCR(nDim, &meanGradPrimVar[1], tau, turbFraction);
  }
  if (meanTauWall > 0) AddTauWall(unitNormal, meanTauWall);

  SetHeatFluxVector(meanGradPrimVar, meanEddyViscosity, meanThermalConductivity, meanCp);

  GetViscousProjFlux(meanPrimVar, normal);

  /*--- Compute the implicit part ---*/

  if (implicit) {

    if (distIj2 == 0.0) {
      for (iVar = 0; iVar < nVar; iVar++) {
        for (jVar = 0; jVar < nVar; jVar++) {
          jacobianI[iVar][jVar] = 0.0;
          jacobianJ[iVar][jVar] = 0.0;
        }
      }
    } else {
      const su2double distIj = sqrt(distIj2);
      SetTauJacobian(meanPrimVar, meanLaminarViscosity, meanEddyViscosity, distIj, unitNormal);

      SetHeatFluxJacobian(meanPrimVar, meanCp, meanThermalConductivity, meanEddyViscosity, distIj, unitNormal);

      GetViscousProjJacs(meanPrimVar, area, projFluxTensor, jacobianI, jacobianJ);
    }

  }

  AD::SetPreaccOut(projFluxTensor, nVar);
  AD::SetPreaccOut(jacobianI, nVar, nVar);
  AD::SetPreaccOut(jacobianJ, nVar, nVar);
  AD::EndPreacc();

  return ResidualType<>(projFluxTensor, jacobianI, jacobianJ);

}


void CAvgGradFlow::SetHeatFluxJacobian(const su2double *valMeanPrimVar,
                                        const su2double heatCapacityCp,
                                        const su2double thermalConductivity,
                                        const su2double eddyViscosity,
                                        const su2double distIj,
                                        const su2double *valNormal) {
  su2double sqvel = 0.0;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    sqvel += valMeanPrimVar[iDim+1]*valMeanPrimVar[iDim+1];
  }

  const su2double density = valMeanPrimVar[nDim+2];
  const su2double pressure = valMeanPrimVar[nDim+1];
  const su2double phi = gammaMinusOne/density;

  /*--- R times partial derivatives of temp. ---*/

  const su2double rDTdu0 = -pressure/(density*density) + 0.5*sqvel*phi;
  const su2double rDTdu1 = -phi*valMeanPrimVar[1];
  const su2double rDTdu2 = -phi*valMeanPrimVar[2];

  const su2double heatFluxFactor = thermalConductivity/heatCapacityCp + eddyViscosity/prandtlTurb;
  const su2double cpoR = gamma/gammaMinusOne; // cp over R
  const su2double conductivityOverRd = cpoR*heatFluxFactor/distIj;

  heatFluxJacI[0] = conductivityOverRd * rDTdu0;
  heatFluxJacI[1] = conductivityOverRd * rDTdu1;
  heatFluxJacI[2] = conductivityOverRd * rDTdu2;

  if (nDim == 2) {

    const su2double rDTdu3 = phi;
    heatFluxJacI[3] = conductivityOverRd * rDTdu3;

  } else {

    const su2double rDTdu3 = -phi*valMeanPrimVar[3];
    const su2double rDTdu4 = phi;
    heatFluxJacI[3] = conductivityOverRd * rDTdu3;
    heatFluxJacI[4] = conductivityOverRd * rDTdu4;

  }
}

CAvgGradIncFlow::CAvgGradIncFlow(unsigned short valNDim,
                                   unsigned short valNVar,
                                   bool correctGrad, const CConfig* config)
    : CAvgGradBase(valNDim, valNVar, valNDim+3, correctGrad, config) {

  energy   = config->GetEnergyEquation();

}

CNumerics::ResidualType<> CAvgGradIncFlow::ComputeResidual(const CConfig* config) {

  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim+10);   AD::SetPreaccIn(vJ, nDim+10);
  AD::SetPreaccIn(coordI, nDim); AD::SetPreaccIn(coordJ, nDim);
  AD::SetPreaccIn(primVarGradI, nVar, nDim);
  AD::SetPreaccIn(primVarGradJ, nVar, nDim);
  AD::SetPreaccIn(turbKeI); AD::SetPreaccIn(turbKeJ);
  AD::SetPreaccIn(tauWallI); AD::SetPreaccIn(tauWallJ);
  AD::SetPreaccIn(normal, nDim);
  if (energyMulticomponent) {
    AD::SetPreaccIn(heatFluxDiffusion);
  }

  unsigned short iVar, jVar, iDim;

  /*--- Normalized normal vector ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  for (iDim = 0; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  primVarI = vI;
  primVarJ = vJ;

  for (iVar = 0; iVar < nPrimVar; iVar++) {
    meanPrimVar[iVar] = 0.5*(primVarI[iVar]+primVarJ[iVar]);
  }

  /*--- Compute vector going from iPoint to jPoint ---*/

  distIj2 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
  }

  /*--- Density and transport properties ---*/

  laminarViscosityI    = vI[nDim+5];  laminarViscosityJ    = vJ[nDim+5];
  eddyViscosityI       = vI[nDim+6];  eddyViscosityJ       = vJ[nDim+6];
  thermalConductivityI = vI[nDim+7];  thermalConductivityJ = vJ[nDim+7];

  /*--- Mean transport properties ---*/

  meanLaminarViscosity    = 0.5*(laminarViscosityI + laminarViscosityJ);
  meanEddyViscosity       = 0.5*(eddyViscosityI + eddyViscosityJ);
  meanTurbKe              = 0.5*(turbKeI + turbKeJ);
  meanThermalConductivity = 0.5*(thermalConductivityI + thermalConductivityJ);

  /*--- Mean gradient approximation ---*/

  for (iVar = 0; iVar < nVar; iVar++)
    for (iDim = 0; iDim < nDim; iDim++)
      meanGradPrimVar[iVar][iDim] = 0.5*(primVarGradI[iVar][iDim] + primVarGradJ[iVar][iDim]);

  /*--- Projection of the mean gradient in the direction of the edge ---*/

  if (correctGradient && distIj2 != 0.0) {
    CorrectGradient(meanGradPrimVar, primVarI, primVarJ, edgeVector,
                    distIj2, nVar);
  }

  /*--- Wall shear stress values (wall functions) only used if present for one but not both points (xor) ---*/

  const int scale = (tauWallI > 0.0) ^ (tauWallJ > 0.0);
  meanTauWall = (max(tauWallI,0.0) + max(tauWallJ,0.0)) * scale;

  /*--- If using UQ methodology, set Reynolds Stress tensor and perform perturbation ---*/

  if (sstParsedOptions.uq) {
    ComputePerturbedRSM(nDim, eigValComp, uqPermute, uqDeltaB, uqUrlx,
                        meanGradPrimVar+1, meanPrimVar[nDim+2], meanEddyViscosity,
                        meanTurbKe, meanPerturbedRSM);
  }

  /* --- If the Stochastic Backscatter Model is active, add random contribution to stress tensor ---*/

  if (config->GetSBSParam().stochasticBackscatter) SetStochReynStress(config);

  /*--- Get projected flux tensor (viscous residual) ---*/

  SetStressTensor(meanPrimVar, meanGradPrimVar, meanTurbKe,
                  meanLaminarViscosity, meanEddyViscosity, config);
  if (config->GetSAParsedOptions().qcr2000) {
    const su2double totalViscosity = meanLaminarViscosity + meanEddyViscosity;
    const su2double turbFraction = meanEddyViscosity / fmax(totalViscosity, EPS);
    AddQCR(nDim, &meanGradPrimVar[1], tau, turbFraction);
  }
  if (meanTauWall > 0) AddTauWall(unitNormal, meanTauWall);

  GetViscousIncProjFlux(meanGradPrimVar, normal, meanThermalConductivity);

  if (energyMulticomponent) {
    projFluxTensor[nVar - 1] += heatFluxDiffusion;
  }

  /*--- Implicit part ---*/

  if (implicit) {

    if (distIj2 == 0.0) {
      for (iVar = 0; iVar < nVar; iVar++) {
        for (jVar = 0; jVar < nVar; jVar++) {
          jacobianI[iVar][jVar] = 0.0;
          jacobianJ[iVar][jVar] = 0.0;
        }
      }
    } else {

      const su2double distIj = sqrt(distIj2);
      SetIncTauJacobian(meanLaminarViscosity, meanEddyViscosity, distIj, unitNormal);

      GetViscousIncProjJacs(area, jacobianI, jacobianJ);

      /*--- Include the temperature equation Jacobian. ---*/
      su2double projVectorIj = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        projVectorIj += (coordJ[iDim]-coordI[iDim])*normal[iDim];
      }
      projVectorIj = projVectorIj/distIj2;
      meanCp = 0.5 * (vI[nDim + 8] + vJ[nDim + 8]);
      jacobianI[nDim + 1][nDim + 1] = -meanThermalConductivity * projVectorIj / meanCp;
      jacobianJ[nDim + 1][nDim + 1] = meanThermalConductivity * projVectorIj / meanCp;
      if (energyMulticomponent){
        jacobianI[nDim + 1][nDim + 1] -= jacHeatFluxDiffusion / meanCp;
        jacobianJ[nDim + 1][nDim + 1] += jacHeatFluxDiffusion / meanCp;
      }
    }

  }

  if (!energy) {
    projFluxTensor[nDim+1] = 0.0;
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianI[iVar][nDim+1] = 0.0;
        jacobianJ[iVar][nDim+1] = 0.0;

        jacobianI[nDim+1][iVar] = 0.0;
        jacobianJ[nDim+1][iVar] = 0.0;
      }
    }
  }

  AD::SetPreaccOut(projFluxTensor, nVar);
  AD::EndPreacc();

  return ResidualType<>(projFluxTensor, jacobianI, jacobianJ);

}

void CAvgGradIncFlow::GetViscousIncProjFlux(const su2double* const *gradprimvar,
                                             const su2double *valNormal,
                                             su2double thermalConductivity) {

  /*--- Gradient of primitive variables -> [Pressure vel_x vel_y vel_z Temperature] ---*/

  su2double fluxTensor[5][3];

  if (nDim == 2) {
    fluxTensor[0][0] = 0.0;
    fluxTensor[1][0] = tau[0][0];
    fluxTensor[2][0] = tau[0][1];
    fluxTensor[3][0] = thermalConductivity*gradprimvar[nDim+1][0];

    fluxTensor[0][1] = 0.0;
    fluxTensor[1][1] = tau[1][0];
    fluxTensor[2][1] = tau[1][1];
    fluxTensor[3][1] = thermalConductivity*gradprimvar[nDim+1][1];

  } else {

    fluxTensor[0][0] = 0.0;
    fluxTensor[1][0] = tau[0][0];
    fluxTensor[2][0] = tau[0][1];
    fluxTensor[3][0] = tau[0][2];
    fluxTensor[4][0] = thermalConductivity*gradprimvar[nDim+1][0];

    fluxTensor[0][1] = 0.0;
    fluxTensor[1][1] = tau[1][0];
    fluxTensor[2][1] = tau[1][1];
    fluxTensor[3][1] = tau[1][2];
    fluxTensor[4][1] = thermalConductivity*gradprimvar[nDim+1][1];

    fluxTensor[0][2] = 0.0;
    fluxTensor[1][2] = tau[2][0];
    fluxTensor[2][2] = tau[2][1];
    fluxTensor[3][2] = tau[2][2];
    fluxTensor[4][2] = thermalConductivity*gradprimvar[nDim+1][2];

  }

  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    projFluxTensor[iVar] = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      projFluxTensor[iVar] += fluxTensor[iVar][iDim] * valNormal[iDim];
  }

}

void CAvgGradIncFlow::GetViscousIncProjJacs(su2double dS,
                                             su2double **projJacTensorI,
                                             su2double **projJacTensorJ) {
  if (nDim == 2) {

    projJacTensorI[0][0] = 0.0;
    projJacTensorI[0][1] = 0.0;
    projJacTensorI[0][2] = 0.0;
    projJacTensorI[0][3] = 0.0;

    projJacTensorI[1][0] = dS*tauJacobianI[0][0];
    projJacTensorI[1][1] = dS*tauJacobianI[0][1];
    projJacTensorI[1][2] = dS*tauJacobianI[0][2];
    projJacTensorI[1][3] = dS*tauJacobianI[0][3];

    projJacTensorI[2][0] = dS*tauJacobianI[1][0];
    projJacTensorI[2][1] = dS*tauJacobianI[1][1];
    projJacTensorI[2][2] = dS*tauJacobianI[1][2];
    projJacTensorI[2][3] = dS*tauJacobianI[1][3];

    projJacTensorI[3][0] = 0.0;
    projJacTensorI[3][1] = 0.0;
    projJacTensorI[3][2] = 0.0;
    projJacTensorI[3][3] = 0.0;

  } else {

    projJacTensorI[0][0] = 0.0;
    projJacTensorI[0][1] = 0.0;
    projJacTensorI[0][2] = 0.0;
    projJacTensorI[0][3] = 0.0;
    projJacTensorI[0][4] = 0.0;

    projJacTensorI[1][0] = dS*tauJacobianI[0][0];
    projJacTensorI[1][1] = dS*tauJacobianI[0][1];
    projJacTensorI[1][2] = dS*tauJacobianI[0][2];
    projJacTensorI[1][3] = dS*tauJacobianI[0][3];
    projJacTensorI[1][4] = dS*tauJacobianI[0][4];

    projJacTensorI[2][0] = dS*tauJacobianI[1][0];
    projJacTensorI[2][1] = dS*tauJacobianI[1][1];
    projJacTensorI[2][2] = dS*tauJacobianI[1][2];
    projJacTensorI[2][3] = dS*tauJacobianI[1][3];
    projJacTensorI[2][4] = dS*tauJacobianI[1][4];

    projJacTensorI[3][0] = dS*tauJacobianI[2][0];
    projJacTensorI[3][1] = dS*tauJacobianI[2][1];
    projJacTensorI[3][2] = dS*tauJacobianI[2][2];
    projJacTensorI[3][3] = dS*tauJacobianI[2][3];
    projJacTensorI[3][4] = dS*tauJacobianI[2][4];

    projJacTensorI[4][0] = 0.0;
    projJacTensorI[4][1] = 0.0;
    projJacTensorI[4][2] = 0.0;
    projJacTensorI[4][3] = 0.0;
    projJacTensorI[4][4] = 0.0;

  }

  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    for (unsigned short jVar = 0; jVar < nVar; jVar++)
      projJacTensorJ[iVar][jVar] = -projJacTensorI[iVar][jVar];

}

CGeneralAvgGradFlow::CGeneralAvgGradFlow(unsigned short valNDim,
                                           unsigned short valNVar,
                                           bool correctGrad,
                                           const CConfig* config)
    : CAvgGradBase(valNDim, valNVar, valNDim+4, correctGrad, config) { }

void CGeneralAvgGradFlow::SetHeatFluxJacobian(const su2double *valMeanPrimVar,
                                               const su2double *valMeanSecVar,
                                               const su2double eddyViscosity,
                                               const su2double thermalConductivity,
                                               const su2double heatCapacityCp,
                                               const su2double distIj) {
  /* Viscous flux Jacobians for arbitrary equations of state */

  //order of val_mean_primitives: T, vx, vy, vz, p, rho, ht
  //order of secondary:dTdrhoE, dTdeRho

  su2double sqvel = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    sqvel += valMeanPrimVar[iDim+1]*valMeanPrimVar[iDim+1];
  }

  su2double rho = valMeanPrimVar[nDim+2];
  su2double p= valMeanPrimVar[nDim+1];
  su2double h= valMeanPrimVar[nDim+3];
  su2double dTdrhoE= valMeanSecVar[0];
  su2double dTdeRho= valMeanSecVar[1];

  su2double dTdu0= dTdrhoE + dTdeRho*(-(h-p/rho) + sqvel)*(1/rho);
  su2double dTdu1= dTdeRho*(-valMeanPrimVar[1])*(1/rho);
  su2double dTdu2= dTdeRho*(-valMeanPrimVar[2])*(1/rho);

  su2double totalConductivity = thermalConductivity + heatCapacityCp*eddyViscosity/prandtlTurb;
  su2double factor2 = totalConductivity/distIj;

  heatFluxJacI[0] = factor2*dTdu0;
  heatFluxJacI[1] = factor2*dTdu1;
  heatFluxJacI[2] = factor2*dTdu2;

  if (nDim == 2) {

    su2double dTdu3= dTdeRho*(1/rho);
    heatFluxJacI[3] = factor2*dTdu3;

  } else {

    su2double dTdu3= dTdeRho*(-valMeanPrimVar[3])*(1/rho);
    su2double dTdu4= dTdeRho*(1/rho);
    heatFluxJacI[3] = factor2*dTdu3;
    heatFluxJacI[4] = factor2*dTdu4;

  }

}

CNumerics::ResidualType<> CGeneralAvgGradFlow::ComputeResidual(const CConfig* config) {

  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim+9);   AD::SetPreaccIn(vJ, nDim+9);
  AD::SetPreaccIn(coordI, nDim); AD::SetPreaccIn(coordJ, nDim);
  AD::SetPreaccIn(sI, 4); AD::SetPreaccIn(sJ, 4);
  AD::SetPreaccIn(primVarGradI, nDim+1, nDim);
  AD::SetPreaccIn(primVarGradJ, nDim+1, nDim);
  AD::SetPreaccIn(turbKeI); AD::SetPreaccIn(turbKeJ);
  AD::SetPreaccIn(tauWallI); AD::SetPreaccIn(tauWallJ);
  AD::SetPreaccIn(normal, nDim);

  unsigned short iVar, jVar, iDim;

  /*--- Normalized normal vector ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  for (iDim = 0; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  /*--- Mean primitive variables ---*/

  primVarI = vI;
  primVarJ = vJ;

  for (iVar = 0; iVar < nPrimVar; iVar++) {
    meanPrimVar[iVar] = 0.5*(primVarI[iVar]+primVarJ[iVar]);
  }

  /*--- Compute vector going from iPoint to jPoint ---*/

  distIj2 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
    distIj2 += edgeVector[iDim]*edgeVector[iDim];
  }

  /*--- Laminar and Eddy viscosity ---*/

  laminarViscosityI = vI[nDim+5];    laminarViscosityJ = vJ[nDim+5];
  eddyViscosityI = vI[nDim+6];       eddyViscosityJ = vJ[nDim+6];
  thermalConductivityI = vI[nDim+7]; thermalConductivityJ = vJ[nDim+7];
  cpI = vI[nDim+8]; cpJ = vJ[nDim+8];

  /*--- Mean secondary variables ---*/

  for (iVar = 0; iVar < 2; iVar++) {
    meanSecVar[iVar] = 0.5*(sI[iVar+2]+sJ[iVar+2]);
  }

  /*--- Mean Viscosities and turbulent kinetic energy---*/

  meanLaminarViscosity    = 0.5*(laminarViscosityI + laminarViscosityJ);
  meanEddyViscosity       = 0.5*(eddyViscosityI + eddyViscosityJ);
  meanTurbKe              = 0.5*(turbKeI + turbKeJ);
  meanThermalConductivity = 0.5*(thermalConductivityI + thermalConductivityJ);
  meanCp                   = 0.5*(cpI + cpJ);

  /*--- Mean gradient approximation ---*/

  for (iVar = 0; iVar < nDim+1; iVar++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      meanGradPrimVar[iVar][iDim] = 0.5*(primVarGradI[iVar][iDim] + primVarGradJ[iVar][iDim]);
    }
  }

  /*--- Projection of the mean gradient in the direction of the edge ---*/

  if (correctGradient && distIj2 != 0.0) {
    CorrectGradient(meanGradPrimVar, primVarI, primVarJ, edgeVector,
                    distIj2, nDim+1);
  }

  /*--- Wall shear stress values (wall functions) only used if present for one but not both points (xor) ---*/

  const int scale = (tauWallI > 0.0) ^ (tauWallJ > 0.0);
  meanTauWall = (max(tauWallI,0.0) + max(tauWallJ,0.0)) * scale;

  /*--- If using UQ methodology, set Reynolds Stress tensor and perform perturbation ---*/

  if (sstParsedOptions.uq) {
    ComputePerturbedRSM(nDim, eigValComp, uqPermute, uqDeltaB, uqUrlx,
                        meanGradPrimVar+1, meanPrimVar[nDim+2], meanEddyViscosity,
                        meanTurbKe, meanPerturbedRSM);
  }

  /* --- If the Stochastic Backscatter Model is active, add random contribution to stress tensor ---*/

  if (config->GetSBSParam().stochasticBackscatter) SetStochReynStress(config);

  /*--- Get projected flux tensor (viscous residual) ---*/

  SetStressTensor(meanPrimVar, meanGradPrimVar, meanTurbKe,
                  meanLaminarViscosity, meanEddyViscosity, config);
  if (config->GetSAParsedOptions().qcr2000) {
    const su2double totalViscosity = meanLaminarViscosity + meanEddyViscosity;
    const su2double turbFraction = meanEddyViscosity / fmax(totalViscosity, EPS);
    AddQCR(nDim, &meanGradPrimVar[1], tau, turbFraction);
  }
  if (meanTauWall > 0) AddTauWall(unitNormal, meanTauWall);

  SetHeatFluxVector(meanGradPrimVar, meanEddyViscosity, meanThermalConductivity, meanCp);

  GetViscousProjFlux(meanPrimVar, normal);

  /*--- Compute the implicit part ---*/

  if (implicit) {

    if (distIj2 == 0.0) {
      for (iVar = 0; iVar < nVar; iVar++) {
        for (jVar = 0; jVar < nVar; jVar++) {
          jacobianI[iVar][jVar] = 0.0;
          jacobianJ[iVar][jVar] = 0.0;
        }
      }
    } else {
      const su2double distIj = sqrt(distIj2);

      SetTauJacobian(meanPrimVar, meanLaminarViscosity, meanEddyViscosity, distIj, unitNormal);

      SetHeatFluxJacobian(meanPrimVar, meanSecVar, meanEddyViscosity,
                          meanThermalConductivity, meanCp, distIj);

      GetViscousProjJacs(meanPrimVar, area, projFluxTensor, jacobianI, jacobianJ);
    }

  }

  AD::SetPreaccOut(projFluxTensor, nVar);
  AD::EndPreacc();

  return ResidualType<>(projFluxTensor, jacobianI, jacobianJ);

}
