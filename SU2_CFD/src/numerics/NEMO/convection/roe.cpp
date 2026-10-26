/*!
 * \file roe.cpp
 * \brief Implementations of Roe-type schemes in NEMO.
 * \author S. R. Copeland, W. Maier, C. Garbacz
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

#include "../../../../include/numerics/NEMO/convection/roe.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwRoeNEMO::CUpwRoeNEMO(unsigned short valNDim, unsigned short valNVar,
                           unsigned short valNPrimVar,
                           unsigned short valNPrimVarGrad,
                           CConfig *config) : CNEMONumerics(valNDim, valNVar, valNPrimVar, valNPrimVarGrad,
                                                          config) {

  /*--- Allocate arrays ---*/
  diffU      = new su2double  [nVar];
  roeU        = new su2double  [nVar];
  roeV        = new su2double  [nPrimVar];
  roedPdU     = new su2double  [nVar];
  lambda      = new su2double  [nVar];
  epsilon     = new su2double  [nVar];

  pTensor    = new su2double* [nVar];
  invPTensor = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    pTensor[iVar]    = new su2double [nVar];
    invPTensor[iVar] = new su2double [nVar];
  }

  projFluxI = new su2double [nVar];
  projFluxJ = new su2double [nVar];

  flux   = new su2double[nVar];

  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }
}

CUpwRoeNEMO::~CUpwRoeNEMO() {

  delete [] diffU;
  delete [] roeU;
  delete [] roeV;
  delete [] roedPdU;
  delete [] lambda;
  delete [] epsilon;

  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] pTensor[iVar];
    delete [] invPTensor[iVar];
  }

  delete [] pTensor;
  delete [] invPTensor;
  delete [] projFluxI;
  delete [] projFluxJ;
  delete [] flux;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] jacobianI[iVar];
    delete [] jacobianJ[iVar];
  }
  delete [] jacobianI;
  delete [] jacobianJ;
}

CNumerics::ResidualType<> CUpwRoeNEMO::ComputeResidual(const CConfig *config) {

  /*--- Face area (norm or the normal vector) ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  /*--- Unit Normal ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  /*--- Calculate Roe averaged variables ---*/
  const su2double r = sqrt(abs(vJ[rhoIndex]/vI[rhoIndex]));

  for (auto iVar = 0ul; iVar < nVar; iVar++)
    roeU[iVar] = (r*uJ[iVar] + uI[iVar])/(r+1);

  for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
    roeV[iVar] = (r*vJ[iVar] + vI[iVar])/(r+1);

  const auto& roeEves = fluidmodel->ComputeSpeciesEve(roeV[tveIndex]);

  /*--- Calculate derivatives of pressure ---*/
  fluidmodel->ComputedPdU(roeV, roeEves, roedPdU);

  /*--- Calculate dual grid tangent vectors for P & invP ---*/
  su2double l[MAXNDIM], m[MAXNDIM];
  CreateBasis(unitNormal,l,m);

  /*--- Compute the inviscid projected fluxes ---*/
  GetInviscidProjFlux(uI, vI, normal, projFluxI);
  GetInviscidProjFlux(uJ, vJ, normal, projFluxJ);

  /*--- Compute projected P, invP, and Lambda ---*/
  GetPMatrix    (roeU, roeV, roedPdU, unitNormal, l, m, pTensor);
  GetPMatrix_inv(roeU, roeV, roedPdU, unitNormal, l, m, invPTensor);

  /*--- Compute projected velocities ---*/
  const su2double projVelocity   = GeometryToolbox::DotProduct(nDim, &roeV[velIndex], unitNormal);
  const su2double valProjVelocityI = GeometryToolbox::DotProduct(nDim, &vI[velIndex], unitNormal);
  const su2double valProjVelocityJ = GeometryToolbox::DotProduct(nDim, &vJ[velIndex], unitNormal);

  const su2double roeSoundSpeed = sqrt((1.0+roedPdU[nSpecies+nDim])*
                                  roeV[pIndex]/roeV[rhoIndex]);

  /*--- Calculate eigenvalues ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    lambda[iSpecies] = projVelocity;

  for (auto iDim = 0; iDim < nDim-1; iDim++)
    lambda[nSpecies+iDim] = projVelocity;

  lambda[nSpecies+nDim-1] = projVelocity + roeSoundSpeed;
  lambda[nSpecies+nDim]   = projVelocity - roeSoundSpeed;
  lambda[nSpecies+nDim+1] = projVelocity;

  /*--- Harten and Hyman (1983) entropy correction ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    epsilon[iSpecies] = 4.0*max(0.0, max(lambda[iSpecies]-valProjVelocityI,
                                         valProjVelocityJ-lambda[iSpecies] ));
  for (auto iDim = 0; iDim < nDim-1; iDim++)
    epsilon[nSpecies+iDim] = 4.0*max(0.0, max(lambda[iDim]-valProjVelocityI,
                                              valProjVelocityJ-lambda[iDim] ));
  epsilon[nSpecies+nDim-1] = 4.0*max(0.0, max(lambda[nSpecies+nDim-1]-(valProjVelocityI+vI[aIndex]),
                                     (valProjVelocityJ+vJ[aIndex])-lambda[nSpecies+nDim-1]));
  epsilon[nSpecies+nDim]   = 4.0*max(0.0, max(lambda[nSpecies+nDim]-(valProjVelocityI-vI[aIndex]),
                                     (valProjVelocityJ-vJ[aIndex])-lambda[nSpecies+nDim]));
  epsilon[nSpecies+nDim+1] = 4.0*max(0.0, max(lambda[nSpecies+nDim+1]-valProjVelocityI,
                                              valProjVelocityJ-lambda[nSpecies+nDim+1] ));
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    if ( fabs(lambda[iVar]) < epsilon[iVar] )
      lambda[iVar] = (lambda[iVar]*lambda[iVar] + epsilon[iVar]*epsilon[iVar])/(2.0*epsilon[iVar]);
    else
      lambda[iVar] = fabs(lambda[iVar]);

  for (auto iVar = 0ul; iVar < nVar; iVar++)
    lambda[iVar] = fabs(lambda[iVar]);

  /*--- Calculate inviscid projected Jacobians ---*/
  // Note: Scaling value is 0.5 because inviscid flux is based on 0.5*(Fc_i+Fc_j)
  if (implicit){
    GetInviscidProjJac(uI, vI, dPdUI, normal, 0.5, jacobianI);
    GetInviscidProjJac(uJ, vJ, dPdUJ, normal, 0.5, jacobianJ);
  }

  /*--- Difference of conserved variables at iPoint and jPoint ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    diffU[iVar] = uJ[iVar]-uI[iVar];

  /*--- Roe's Flux approximation ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    flux[iVar] = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
    for (auto jVar = 0ul; jVar < nVar; jVar++) {

      /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P ---*/
      projModJacTensorIj = 0.0;
      for (auto kVar = 0ul; kVar < nVar; kVar++)
        projModJacTensorIj += pTensor[iVar][kVar]*lambda[kVar]*invPTensor[kVar][jVar];

      flux[iVar] -= 0.5*projModJacTensorIj*diffU[jVar]*area;
      if (implicit){
        jacobianI[iVar][jVar] += 0.5*projModJacTensorIj*area;
        jacobianJ[iVar][jVar] -= 0.5*projModJacTensorIj*area;
      }
    }
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);
}
