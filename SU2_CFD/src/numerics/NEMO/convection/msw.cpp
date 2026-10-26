/*!
 * \file msw.cpp
 * \brief Implementations of the modified Steger-Warming scheme.
 * \author ADL Stanford, S.R. Copeland, W. Maier, C. Garbacz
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

#include "../../../../include/numerics/NEMO/convection/msw.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwMSWNEMO::CUpwMSWNEMO(unsigned short valNDim, unsigned short valNVar,
                           unsigned short valNPrimVar, unsigned short valNPrimVarGrad,
                           CConfig *config) :
  CNEMONumerics(valNDim, valNVar, valNPrimVar, valNPrimVarGrad, config),
  alpha(config->GetMSWAlpha()) {

  /*--- Allocate arrays ---*/
  diffU   = new su2double [nVar];
  fcI     = new su2double [nVar];
  fcJ     = new su2double [nVar];
  lambdaI = new su2double [nVar];
  lambdaJ = new su2double [nVar];

  rhosI   = new su2double [nSpecies];
  rhosJ   = new su2double [nSpecies];
  rhosstI = new su2double [nSpecies];
  rhosstJ = new su2double [nSpecies];
  velStI    = new su2double [nDim];
  velStJ    = new su2double [nDim];
  vstI    = new su2double [nPrimVar];
  vstJ    = new su2double [nPrimVar];
  ustI    = new su2double [nVar];
  ustJ    = new su2double [nVar];
  dPdUstI = new su2double [nVar];
  dPdUstJ = new su2double [nVar];

  pTensor    = new su2double* [nVar];
  invPTensor = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    pTensor[iVar]    = new su2double [nVar];
    invPTensor[iVar] = new su2double [nVar];
  }

  flux   = new su2double[nVar];
  flux   = new su2double[nVar];
  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }
}

CUpwMSWNEMO::~CUpwMSWNEMO() {

  delete [] diffU;
  delete [] fcI;
  delete [] fcJ;
  delete [] lambdaI;
  delete [] lambdaJ;

  delete [] rhosI;
  delete [] rhosJ;
  delete [] rhosstI;
  delete [] rhosstJ;
  delete [] velStI;
  delete [] velStJ;
  delete [] ustI;
  delete [] vstI;
  delete [] ustJ;
  delete [] vstJ;
  delete [] dPdUstI;
  delete [] dPdUstJ;

  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] pTensor[iVar];
    delete [] invPTensor[iVar];
  }
  delete [] pTensor;
  delete [] invPTensor;
  delete [] flux;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] jacobianI[iVar];
    delete [] jacobianJ[iVar];
  }
  delete [] jacobianI;
  delete [] jacobianJ;
}

CNumerics::ResidualType<> CUpwMSWNEMO::ComputeResidual(const CConfig *config) {

  /*--- Set parameters in the numerical method ---*/
  const su2double epsilon = 0.0;

  /*--- Calculate supporting geometry parameters ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  for (auto iDim = 0ul; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  /*--- Initialize flux & Jacobian vectors ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    fcI[iVar] = 0.0;
    fcJ[iVar] = 0.0;
  }
  if (implicit) {
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        jacobianI[iVar][jVar] = 0.0;
        jacobianJ[iVar][jVar] = 0.0;
      }
    }
  }

  /*--- Load variables from nodes i & j ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    rhosI[iSpecies] = vI[rhosIndex+iSpecies];
    rhosJ[iSpecies] = vJ[rhosIndex+iSpecies];
  }
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[velIndex+iDim];
    velocityJ[iDim] = vJ[velIndex+iDim];
  }
  pressureI = vI[pIndex];
  pressureJ = vJ[pIndex];

  /*--- Calculate velocity quantities ---*/
  projVelocityI = GeometryToolbox::DotProduct(nDim, velocityI, unitNormal);
  projVelocityJ = GeometryToolbox::DotProduct(nDim, velocityJ, unitNormal);

  /*--- Calculate the state weighting function ---*/
  const su2double dp = fabs(pressureJ-pressureI) / min(pressureJ, pressureI);
  const su2double w = 0.5 * (1.0/(pow(alpha*dp,2.0) +1.0));
  const su2double onemw = 1.0 - w;

  /*--- Calculate weighted state vector (*) for i & j ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    ustI[iVar] = onemw*uI[iVar] + w*uJ[iVar];
    ustJ[iVar] = onemw*uJ[iVar] + w*uI[iVar];
  }
  for (auto iVar = 0ul; iVar < nPrimVar; iVar++) {
    vstI[iVar] = onemw*vI[iVar] + w*vJ[iVar];
    vstJ[iVar] = onemw*vJ[iVar] + w*vI[iVar];
  }
  const su2double projVelstI = onemw*projVelocityI + w*projVelocityJ;
  const su2double projVelstJ = onemw*projVelocityJ + w*projVelocityI;

  const auto& evesStI = fluidmodel->ComputeSpeciesEve(vstI[tveIndex]);
  const auto& evesStJ = fluidmodel->ComputeSpeciesEve(vstJ[tveIndex]);

  fluidmodel->ComputedPdU(vstI, evesStI, dPdUstI);
  fluidmodel->ComputedPdU(vstJ, evesStJ, dPdUstJ);

  /*--- Flow eigenvalues at i (Lambda+) ---*/
  for (auto iVar = 0; iVar < nSpecies+nDim-1; iVar++)
    lambdaI[iVar]          = 0.5*(projVelstI + sqrt(projVelstI*projVelstI +
                                                      epsilon*epsilon));
  lambdaI[nSpecies+nDim-1] = 0.5*(projVelstI + vstI[aIndex] +
                             sqrt((projVelstI + vstI[aIndex])*
                                  (projVelstI + vstI[aIndex])+
                                               epsilon*epsilon));
  lambdaI[nSpecies+nDim]   = 0.5*(projVelstI - vstI[aIndex] +
                             sqrt((projVelstI - vstI[aIndex])*
                                  (projVelstI - vstI[aIndex])+
                                               epsilon*epsilon));
  lambdaI[nSpecies+nDim+1] = 0.5*(projVelstI + sqrt(projVelstI*projVelstI +
                                                      epsilon*epsilon));

  /*--- Compute projected P, invP, and Lambda ---*/
  su2double l[MAXNDIM], m[MAXNDIM];
  CreateBasis(unitNormal,l,m);
  GetPMatrix(ustI, vstI, dPdUstI, unitNormal, l, m, pTensor);
  GetPMatrix_inv(ustI, vstI, dPdUstI, unitNormal, l, m, invPTensor);

  /*--- Projected flux (f+) at i ---*/
  su2double projModJacTensorI;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      projModJacTensorI = 0.0;

      /*--- Compute Proj_ModJac_Tensor = P x Lambda+ x inverse P ---*/
      for (auto kVar = 0ul; kVar < nVar; kVar++)
        projModJacTensorI += pTensor[iVar][kVar]*lambdaI[kVar]*invPTensor[kVar][jVar];
      fcI[iVar] += projModJacTensorI*uI[jVar]*area;
      if (implicit)
        jacobianI[iVar][jVar] += projModJacTensorI*area;
    }
  }

  /*--- Flow eigenvalues at j (Lambda-) ---*/
  for (auto iVar = 0; iVar < nSpecies+nDim-1; iVar++)
    lambdaJ[iVar]          = 0.5*(projVelstJ - sqrt(projVelstJ*projVelstJ +
                                                      epsilon*epsilon));
  lambdaJ[nSpecies+nDim-1] = 0.5*(projVelstJ + vstJ[aIndex] -
                             sqrt((projVelstJ + vstJ[aIndex])*
                                  (projVelstJ + vstJ[aIndex])+
                                               epsilon*epsilon));
  lambdaJ[nSpecies+nDim]   = 0.5*(projVelstJ - vstJ[aIndex] -
                             sqrt((projVelstJ - vstJ[aIndex])*
                                  (projVelstJ - vstJ[aIndex])+
                                                epsilon*epsilon)                 );
  lambdaJ[nSpecies+nDim+1] = 0.5*(projVelstJ - sqrt(projVelstJ*projVelstJ+
                                                      epsilon*epsilon));

  /*--- Compute projected P, invP, and Lambda ---*/
  CreateBasis(unitNormal,l,m);
  GetPMatrix(ustJ, vstJ, dPdUstJ, unitNormal, l, m, pTensor);
  GetPMatrix_inv(ustJ, vstJ, dPdUstJ, unitNormal, l, m, invPTensor);

  /*--- Projected flux (f-) ---*/
  su2double projModJacTensorJ;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      projModJacTensorJ = 0.0;

      /*--- Compute Proj_ModJac_Tensor = P x Lambda- x inverse P ---*/
      for (auto kVar = 0ul; kVar < nVar; kVar++)
        projModJacTensorJ += pTensor[iVar][kVar]*lambdaJ[kVar]*invPTensor[kVar][jVar];
      fcJ[iVar] += projModJacTensorJ*uJ[jVar]*area;
      if (implicit)
        jacobianJ[iVar][jVar] += projModJacTensorJ*area;
    }
  }

  /*--- Flux splitting ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    flux[iVar] = fcI[iVar]+fcJ[iVar];
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);
}
