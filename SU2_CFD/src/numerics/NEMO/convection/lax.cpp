/*!
 * \file lax.cpp
 * \brief Implementations of Lax centered scheme.
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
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

#include "../../../../include/numerics/NEMO/convection/lax.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CCentLaxNEMO::CCentLaxNEMO(unsigned short valNDim,
                             unsigned short valNVar,
                             unsigned short valNPrimVar,
                             unsigned short valNPrimVarGrad,
                             CConfig *config) : CNEMONumerics(valNDim, valNVar,
                                                              valNPrimVar,
                                                              valNPrimVarGrad,
                                                              config) {

  /*--- Artifical dissipation part ---*/
  paramP = 0.3;
  paramKappa0 = config->GetKappa1stFlow();

  /*--- Allocate some structures ---*/
  diffU   = new su2double[nVar];
  meanU    = new su2double[nVar];
  meanV    = new su2double[nPrimVar];
  meandPdU = new su2double[nVar];
  projFlux = new su2double[nVar];
  flux     = new su2double[nVar];

  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }
}

CCentLaxNEMO::~CCentLaxNEMO() {

  delete [] diffU;
  delete [] meanU;
  delete [] meanV;
  delete [] meandPdU;
  delete [] projFlux;
  delete [] flux;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] jacobianI[iVar];
    delete [] jacobianJ[iVar];
  }
  delete [] jacobianI;
  delete [] jacobianJ;
}

CNumerics::ResidualType<> CCentLaxNEMO::ComputeResidual(const CConfig *config) {

  /*--- Calculate geometrical quantities ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  for (auto iDim = 0ul; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  /*--- Rename for convenience ---*/
  densityI = vI[rhoIndex]; densityJ = vJ[rhoIndex];
  enthalpyI = vI[hIndex]; enthalpyJ = vJ[hIndex];
  soundSpeedI = vI[aIndex]; soundSpeedJ = vJ[aIndex];

  /*--- Compute mean quantities for the variables ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    meanU[iVar] = 0.5*(uI[iVar]+uJ[iVar]);
  for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
    meanV[iVar] = 0.5*(vI[iVar]+vJ[iVar]);

  /*--- Compute NonEq specific variables ---*/
  const auto& meanEves = fluidmodel->ComputeSpeciesEve(meanV[tveIndex]);
  fluidmodel->ComputedPdU(meanV, meanEves, meandPdU);

  /*--- Get projected flux tensor ---*/
  GetInviscidProjFlux(meanU, meanV, normal, projFlux);

  /*--- Jacobians of the inviscid flux, scale = 0.5 because val_res ~ 0.5*(fc_i+fc_j)*Normal ---*/
  if (implicit) {
    GetInviscidProjJac(meanU, meanV, meandPdU, normal, 0.5, jacobianI);

    for (auto iVar = 0ul; iVar < nVar; iVar++)
      for (auto jVar = 0ul; jVar < nVar; jVar++)
        jacobianJ[iVar][jVar] = jacobianI[iVar][jVar];
  }

  /*--- Compute the local spectral radius and the stretching factor ---*/
  projVelocityI = GeometryToolbox::DotProduct(nDim, &vI[velIndex],normal);
  projVelocityJ = GeometryToolbox::DotProduct(nDim, &vJ[velIndex],normal);

  /*--- Dissipation --*/
  localLambdaI = (fabs(projVelocityI)+soundSpeedI*area);
  localLambdaJ = (fabs(projVelocityJ)+soundSpeedJ*area);
  meanLambda = 0.5*(localLambdaI+localLambdaJ);

  phiI = pow(lambdaI/(4.0*meanLambda+EPS),paramP);
  phiJ = pow(lambdaJ/(4.0*meanLambda+EPS),paramP);
  stretchingFactor = 4.0*phiI*phiJ/(phiI+phiJ+EPS);

  /*--- Computes differences btw. conservative variables ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    diffU[iVar] = uI[iVar] - uJ[iVar];
  diffU[nSpecies+nDim] = densityI*enthalpyI - densityJ*enthalpyJ;

  /*--- Compute dissipation coefficient ---*/
  sc0 = 3.0*(su2double(neighborI)+su2double(neighborJ))/(su2double(neighborI)*su2double(neighborJ));
  epsilon0 = paramKappa0*sc0*su2double(nDim)/3.0;

  /*--- Compute viscous part of the residual ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    flux[iVar] = projFlux[iVar]+epsilon0*diffU[iVar]*stretchingFactor*meanLambda;
  }

  if (implicit) {

    cte = epsilon0*stretchingFactor*meanLambda;

    for (auto iVar = 0u; iVar < nSpecies+nDim; iVar++) {
      jacobianI[iVar][iVar] += cte;
      jacobianJ[iVar][iVar] -= cte;
    }

    /*--- Last rows: CAREFUL!! You have differences of \rho_Enthalpy, not differences of \rho_Energy ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      jacobianI[nSpecies+nDim][iSpecies] += cte*dPdUI[iSpecies];
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      jacobianI[nSpecies+nDim][nSpecies+iDim]   += cte*dPdUI[nSpecies+iDim];
    jacobianI[nSpecies+nDim][nSpecies+nDim]     += cte*(1+dPdUI[nSpecies+nDim]);
    jacobianI[nSpecies+nDim][nSpecies+nDim+1]   += cte*dPdUI[nSpecies+nDim+1];
    jacobianI[nSpecies+nDim+1][nSpecies+nDim+1] += cte;

    /*--- Last row of Jacobian_j ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      jacobianJ[nSpecies+nDim][iSpecies] -= cte*dPdUJ[iSpecies];
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      jacobianJ[nSpecies+nDim][nSpecies+iDim]   -= cte*dPdUJ[nSpecies+nDim];
    jacobianJ[nSpecies+nDim][nSpecies+nDim]     -= cte*(1+dPdUJ[nSpecies+nDim]);
    jacobianJ[nSpecies+nDim][nSpecies+nDim+1]   -= cte*dPdUJ[nSpecies+nDim+1];
    jacobianJ[nSpecies+nDim+1][nSpecies+nDim+1] -= cte;
  }
  return ResidualType<>(flux, jacobianI, jacobianJ);

}
