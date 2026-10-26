/*!
 * \file CNEMONumerics.cpp
 * \brief Implementation of the base for NEMO numerics classes.
 *        Contains methods for common tasks, e.g. compute flux
 *        Jacobians.
 * \author S.R. Copeland, W. Maier, C. Garbacz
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

#include "../../../include/numerics/NEMO/CNEMONumerics.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"
CNEMONumerics::CNEMONumerics(unsigned short valNDim, unsigned short valNVar,
                             unsigned short valNPrimVar,
                             unsigned short valNPrimVarGrad,
                             const CConfig* config) :
                             CNumerics(valNDim, valNVar, config) {

    nSpecies     = nVar - nDim - 2;
    nPrimVar     = valNPrimVar;
    nPrimVarGrad = valNPrimVarGrad;

    rhosIndex      = 0;
    tIndex         = nSpecies;
    tveIndex       = nSpecies+1;
    velIndex       = nSpecies+2;
    pIndex         = nSpecies+nDim+2;
    rhoIndex       = nSpecies+nDim+3;
    hIndex         = nSpecies+nDim+4;
    aIndex         = nSpecies+nDim+5;
    rhocvtrIndex   = nSpecies+nDim+6;
    rhocvveIndex   = nSpecies+nDim+7;
    lamViscIndex  = nSpecies+nDim+8;
    eddyViscIndex = nSpecies+nDim+9;

    /*--- Read from CConfig ---*/
    implicit   = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

    ionization = config->GetIonization();
    if (ionization) { nHeavy = nSpecies-1; nEl = 1; }
    else            { nHeavy = nSpecies;   nEl = 0; }

    /*--- Instatiate the correct fluid model ---*/
    switch (config->GetKindFluidModel()) {
      case MUTATIONPP:
        #if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)
          fluidmodel = new CMutationTCLib(config, nDim);
        #else
          SU2_MPI::Error(string("Mutation++ has not been configured/compiled. Add 1) '-Denable-mpp=true' to your meson string or 2) '-DHAVE_MPP' to the CXX FLAGS of your configure string, and recompile."),
          CURRENT_FUNCTION);
        #endif
      break;
      case SU2_NONEQ:
        fluidmodel = new CSU2TCLib(config, nDim, false);
      break;
    }
}

CNEMONumerics::~CNEMONumerics() {

  delete fluidmodel;
}

void CNEMONumerics::GetInviscidProjFlux(const su2double *valU,
                                        const su2double *valV,
                                        const su2double *valNormal,
                                        su2double *projFlux) {

  const su2double *rhos;

  /*--- Initialize vectors ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    projFlux[iVar] = 0.0;

  /*--- Rename for convienience ---*/
  const su2double rho = valV[rhoIndex];
  const su2double u = valV[velIndex];
  const su2double v = valV[velIndex+1];
  const su2double w = valV[velIndex+2];
  const su2double p = valV[pIndex];
  const su2double h = valV[hIndex];
  const su2double rhoEve = valU[nSpecies+nDim+1];
  rhos   = &valV[rhosIndex];

  if (nDim == 2) {

    /*--- iDim = 0 (x-direction) ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      projFlux[iSpecies]  = (rhos[iSpecies]*u) * valNormal[0];
    projFlux[nSpecies]    = (rho*u*u + p)      * valNormal[0];
    projFlux[nSpecies+1]  = (rho*u*v)          * valNormal[0];
    projFlux[nSpecies+2]  = (rho*u*h)          * valNormal[0];
    projFlux[nSpecies+3]  = (rhoEve*u)         * valNormal[0];

    /*---- iDim = 1 (y-direction) ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      projFlux[iSpecies] += (rhos[iSpecies]*v) * valNormal[1];
    projFlux[nSpecies]   += (rho*v*u)          * valNormal[1];
    projFlux[nSpecies+1] += (rho*v*v + p)      * valNormal[1];
    projFlux[nSpecies+2] += (rho*v*h)          * valNormal[1];
    projFlux[nSpecies+3] += (rhoEve*v)         * valNormal[1];
  }
  else {

    /*--- iDim = 0 (x-direction) ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      projFlux[iSpecies]  = (rhos[iSpecies]*u) * valNormal[0];
    projFlux[nSpecies]    = (rho*u*u + p)      * valNormal[0];
    projFlux[nSpecies+1]  = (rho*u*v)          * valNormal[0];
    projFlux[nSpecies+2]  = (rho*u*w)          * valNormal[0];
    projFlux[nSpecies+3]  = (rho*u*h)          * valNormal[0];
    projFlux[nSpecies+4]  = (rhoEve*u)         * valNormal[0];

    /*--- iDim = 0 (y-direction) ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      projFlux[iSpecies] += (rhos[iSpecies]*v) * valNormal[1];
    projFlux[nSpecies]   += (rho*v*u)          * valNormal[1];
    projFlux[nSpecies+1] += (rho*v*v + p)      * valNormal[1];
    projFlux[nSpecies+2] += (rho*v*w)          * valNormal[1];
    projFlux[nSpecies+3] += (rho*v*h)          * valNormal[1];
    projFlux[nSpecies+4] += (rhoEve*v)         * valNormal[1];

    /*--- iDim = 0 (z-direction) ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      projFlux[iSpecies] += (rhos[iSpecies]*w) * valNormal[2];
    projFlux[nSpecies]   += (rho*w*u)          * valNormal[2];
    projFlux[nSpecies+1] += (rho*w*v)          * valNormal[2];
    projFlux[nSpecies+2] += (rho*w*w + p)      * valNormal[2];
    projFlux[nSpecies+3] += (rho*w*h)          * valNormal[2];
    projFlux[nSpecies+4] += (rhoEve*w)         * valNormal[2];
  }
}

void CNEMONumerics::GetInviscidProjJac(const su2double *valU,    const su2double *v,
                                       const su2double *dPdU, const su2double *valNormal,
                                       const su2double scale,
                                       su2double **projJacTensor) {

  const su2double *rhos;
  rhos = &v[rhosIndex];

  /*--- Initialize the Jacobian tensor ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    for (auto jVar = 0ul; jVar < nVar; jVar++)
      projJacTensor[iVar][jVar] = 0.0;

  /*--- Rename for convenience ---*/
  const su2double rho = v[rhoIndex];
  const su2double h = v[hIndex];
  const su2double rhoEve = valU[nSpecies+nDim+1];

  su2double u[MAXNDIM];
  for (auto iDim = 0ul; iDim < nDim; iDim++)
    u[iDim] = v[velIndex+iDim];

  /*--- Calculate projected velocity ---*/
  su2double projVel = GeometryToolbox::DotProduct(nDim, u, valNormal);

  /*--- Species density rows ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
      projJacTensor[iSpecies][jSpecies] += -(rhos[iSpecies]/rho) * projVel;
    }
    projJacTensor[iSpecies][iSpecies]   += projVel;
    for (auto iDim  = 0ul; iDim < nDim; iDim++) {
      projJacTensor[iSpecies][nSpecies+iDim] += (rhos[iSpecies]/rho) * valNormal[iDim];
      projJacTensor[nSpecies+iDim][iSpecies] += dPdU[iSpecies]*valNormal[iDim] - projVel*u[iDim];
    }
    projJacTensor[nSpecies+nDim][iSpecies]   += (dPdU[iSpecies]-h) * projVel;
    projJacTensor[nSpecies+nDim+1][iSpecies] += -projVel * rhoEve/rho;
  }

  /*--- Momentum rows ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    for (auto jDim = 0ul; jDim < nDim; jDim++) {
      projJacTensor[nSpecies+iDim][nSpecies+jDim] += dPdU[nSpecies+jDim]*valNormal[iDim] + u[iDim]*valNormal[jDim];
    }
    projJacTensor[nSpecies+iDim][nSpecies+iDim]   += projVel;
    projJacTensor[nSpecies+iDim][nSpecies+nDim]   += dPdU[nSpecies+nDim]*valNormal[iDim];
    projJacTensor[nSpecies+iDim][nSpecies+nDim+1] += dPdU[nSpecies+nDim+1]*valNormal[iDim];
  }

  /*--- Total energy row ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++)
    projJacTensor[nSpecies+nDim][nSpecies+iDim] += dPdU[nSpecies+iDim]*projVel + h*valNormal[iDim];
  projJacTensor[nSpecies+nDim][nSpecies+nDim]   += (1+dPdU[nSpecies+nDim])*projVel;
  projJacTensor[nSpecies+nDim][nSpecies+nDim+1] +=  dPdU[nSpecies+nDim+1] *projVel;

  /*--- Vib.-el. energy row ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++)
    projJacTensor[nSpecies+nDim+1][nSpecies+iDim] = rhoEve/rho*valNormal[iDim];
  projJacTensor[nSpecies+nDim+1][nSpecies+nDim+1] = projVel;

  for (auto iVar = 0ul; iVar < nVar; iVar++)
    for (auto jVar = 0ul; jVar < nVar; jVar++)
      projJacTensor[iVar][jVar] = scale * projJacTensor[iVar][jVar];
}

void CNEMONumerics::GetViscousProjFlux(const su2double *primvar,
                                       const su2double* const* gradprimvar,
                                       su2double *eve,
                                       const su2double *valNormal,
                                       const su2double *diffusioncoeff,
                                       su2double lamViscosity,
                                       su2double eddyViscosity,
                                       su2double thermConductivity,
                                       su2double thermConductivityVe,
                                       const CConfig *config) {

  // Requires a slightly non-standard primitive vector:
  // Assumes -     v = [Y1, ... , Yn, t, tve, ... ]
  // and gradient gv = [GY1, ... , GYn, GT, GTve, ... ]
  // rather than the standard v = [r1, ... , rn, t, tve, ... ]

  su2activematrix fluxTensor(nVar,nDim);

  /*--- Initialize ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    projFluxTensor[iVar] = 0.0;
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      fluxTensor[iVar][iDim] = 0.0;
  }

  /*--- Rename variables for convenience ---*/
  const auto& ds  = diffusioncoeff;
  const su2double mu  = lamViscosity+eddyViscosity;
  const su2double ktr = thermConductivity;
  const su2double kve = thermConductivityVe;
  const su2double rho = primvar[rhoIndex];
  const su2double t = primvar[tIndex];
  const su2double tve = primvar[tveIndex];
  const auto& v   = primvar;
  const auto& gv  = gradprimvar;
  const auto& hs = fluidmodel->ComputeSpeciesEnthalpy(t, tve, eve);

  /*--- Pre-compute mixture quantities ---*/  //TODO
  su2double auxVector[MAXNDIM] = {0.0};
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    for (auto iSpecies = 0ul; iSpecies < nHeavy; iSpecies++) {
      auxVector[iDim] += rho*ds[iSpecies]*gv[rhosIndex+iSpecies][iDim];
    }
  }

  /*--- Compute the viscous stress tensor ---*/
  ComputeStressTensor(nDim,tau,gradprimvar+velIndex, mu);

  /*--- Populate entries in the viscous flux vector ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++) {

    /*--- Species diffusion velocity ---*/
    for (auto iSpecies = 0ul; iSpecies < nHeavy; iSpecies++) {
      fluxTensor[iSpecies][iDim] = rho*ds[iSpecies]*gv[rhosIndex+iSpecies][iDim]
          - v[rhosIndex+iSpecies]*auxVector[iDim];
    }

    /*--- Shear-stress/momentum related terms ---*/
    fluxTensor[nSpecies+nDim][iDim] = 0.0;
    for (auto jDim = 0ul; jDim < nDim; jDim++) {
      fluxTensor[nSpecies+jDim][iDim]  = tau[iDim][jDim];
      fluxTensor[nSpecies+nDim][iDim] += tau[iDim][jDim]*primvar[velIndex+jDim];
    }

    /*--- Diffusion terms ---*/
    for (auto iSpecies = 0ul; iSpecies < nHeavy; iSpecies++) {
      fluxTensor[nSpecies+nDim][iDim]   += fluxTensor[iSpecies][iDim] * hs[iSpecies];
      fluxTensor[nSpecies+nDim+1][iDim] += fluxTensor[iSpecies][iDim] * eve[iSpecies];
    }

    /*--- Heat transfer terms ---*/
    fluxTensor[nSpecies+nDim][iDim] += ktr*gv[tIndex][iDim] + kve*gv[tveIndex][iDim];
    fluxTensor[nSpecies+nDim+1][iDim] += kve*gv[tveIndex][iDim];
  }

  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      projFluxTensor[iVar] += fluxTensor[iVar][iDim]*valNormal[iDim];
    }
  }
}

#define COMPUTE_VISCOUS_JACS(NVAR, NSPECIES) \
ComputeViscousJacsImpl<NVAR, NSPECIES>(valMeanPrimVar, \
                                        valMeanEve, valMeanCvve, valDiffusionCoeff, \
                                        valLaminarViscosity, valEddyViscosity, \
                                        valThermalConductivity, valThermalConductivityVe, \
                                        valDistIj, valNormal, valDS, valFv, \
                                        valJacI, valJacJ, config);


void CNEMONumerics::GetViscousProjJacs(const su2double *valMeanPrimVar,
                                       su2double *valMeanEve, const su2double *valMeanCvve,
                                       const su2double *valDiffusionCoeff, su2double valLaminarViscosity,
                                       su2double valEddyViscosity, su2double valThermalConductivity,
                                       su2double valThermalConductivityVe,
                                       su2double valDistIj,
                                       const su2double *valNormal,
                                       su2double valDS, const su2double *valFv,
                                       su2double **valJacI, su2double **valJacJ,
                                       const CConfig *config){

  switch (nVar) {
    case 5:
      return COMPUTE_VISCOUS_JACS(5, 1);

    case 6:
      switch (nSpecies) {
        case 1: return COMPUTE_VISCOUS_JACS(6, 1);

        case 2: return COMPUTE_VISCOUS_JACS(6, 2);

        default: SU2_MPI::Error("nVar and nSpecies mismatch.", CURRENT_FUNCTION);
      }
    break;
    case 7:
      return COMPUTE_VISCOUS_JACS(7, 2);

     case 9:
      return COMPUTE_VISCOUS_JACS(9, 5);

    case 10:
      return COMPUTE_VISCOUS_JACS(10, 5);

    case 11:
      return COMPUTE_VISCOUS_JACS(11, 7);

    case 12:
      return COMPUTE_VISCOUS_JACS(12, 7);

    default:
      return COMPUTE_VISCOUS_JACS(DYNAMIC_SIZE,DYNAMIC_SIZE);

  }
}
#undef COMPUTE_VISCOUS_JACS

void CNEMONumerics::GetPMatrix(const su2double *u, const su2double *v, const su2double *dPdU,
                               const su2double *valNormal, const su2double *l, const su2double *m,
                               su2double **pTensor) const {

  /*--- Initialize the P matrix to zero ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    for (auto jVar = 0ul; jVar < nVar; jVar++)
      pTensor[iVar][jVar] = 0.0;

  /*--- Pre-compute useful quantities ---*/
  su2double sqvel = 0.0;
  const su2double rho = v[rhoIndex];
  const su2double eve = u[nSpecies+nDim+1]/rho;
  su2double vU, vV, vW;
  vU = vV = vW = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    vU    += v[velIndex+iDim] * valNormal[iDim];
    vV    += v[velIndex+iDim] * l[iDim];
    vW    += v[velIndex+iDim] * m[iDim];
    sqvel += v[velIndex+iDim] * v[velIndex+iDim];
  }
  const su2double a  = v[aIndex];
  const su2double a2 = v[aIndex]*v[aIndex];

  if(nDim == 2) {
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      pTensor[iSpecies][iSpecies]   += 1.0/a2;
      pTensor[iSpecies][nSpecies]   += 0.0;
      pTensor[iSpecies][nSpecies+1] += v[rhosIndex+iSpecies] / (2.0*rho*a2);
      pTensor[iSpecies][nSpecies+2] += v[rhosIndex+iSpecies] / (2.0*rho*a2);
      pTensor[iSpecies][nSpecies+3] += 0.0;

      pTensor[nSpecies][iSpecies]   += v[velIndex]   / a2;
      pTensor[nSpecies+1][iSpecies] += v[velIndex+1] / a2;
      pTensor[nSpecies+2][iSpecies] += (dPdU[nSpecies+nDim]*sqvel-dPdU[iSpecies]) /
                                            (dPdU[nSpecies+nDim]*a2);
      pTensor[nSpecies+3][iSpecies] += 0.0;
    }

    for (auto iDim = 0ul; iDim < nDim; iDim++){
      pTensor[nSpecies+iDim][nSpecies]     += l[iDim];
      pTensor[nSpecies+iDim][nSpecies+1]   += (v[velIndex+iDim]+a*valNormal[iDim]) / (2.0*a2);
      pTensor[nSpecies+iDim][nSpecies+2]   += (v[velIndex+iDim]-a*valNormal[iDim]) / (2.0*a2);
      pTensor[nSpecies+iDim][nSpecies+3]   += 0.0;
    }

    pTensor[nSpecies+2][nSpecies]   += vV;
    pTensor[nSpecies+2][nSpecies+1] += ((v[hIndex])+a*vU) / (2.0*a2);
    pTensor[nSpecies+2][nSpecies+2] += ((v[hIndex])-a*vU) / (2.0*a2);
    pTensor[nSpecies+2][nSpecies+3] += -dPdU[nSpecies+nDim+1] / (dPdU[nSpecies+nDim]*a2);

    pTensor[nSpecies+3][nSpecies]   += 0.0;
    pTensor[nSpecies+3][nSpecies+1] += eve / (2.0*a2);
    pTensor[nSpecies+3][nSpecies+2] += eve / (2.0*a2);
    pTensor[nSpecies+3][nSpecies+3] += 1.0 / a2;

  } else {

    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      pTensor[iSpecies][iSpecies]   = 1.0/a2;
      pTensor[iSpecies][nSpecies]   = 0.0;
      pTensor[iSpecies][nSpecies+1] = 0.0;
      pTensor[iSpecies][nSpecies+2] = v[rhosIndex+iSpecies] / (2.0*rho*a2);
      pTensor[iSpecies][nSpecies+3] = v[rhosIndex+iSpecies] / (2.0*rho*a2);
      pTensor[iSpecies][nSpecies+4] = 0.0;

      pTensor[nSpecies][iSpecies]   = v[velIndex]   / a2;
      pTensor[nSpecies+1][iSpecies] = v[velIndex+1] / a2;
      pTensor[nSpecies+2][iSpecies] = v[velIndex+2] / a2;
      pTensor[nSpecies+3][iSpecies] = (dPdU[nSpecies+3]*sqvel-dPdU[iSpecies])
          / (dPdU[nSpecies+3]*a2);
      pTensor[nSpecies+4][iSpecies] = 0.0;
    }

    for (auto iDim = 0ul; iDim < nDim; iDim++){
      pTensor[nSpecies+iDim][nSpecies]     = l[iDim];
      pTensor[nSpecies+iDim][nSpecies+1]   = m[iDim];
      pTensor[nSpecies+iDim][nSpecies+2]   = (v[velIndex+iDim]+a*valNormal[iDim]) / (2.0*a2);
      pTensor[nSpecies+iDim][nSpecies+3]   = (v[velIndex+iDim]-a*valNormal[iDim]) / (2.0*a2);
      pTensor[nSpecies+iDim][nSpecies+4]   = 0.0;
    }

    pTensor[nSpecies+3][nSpecies]   = vV;
    pTensor[nSpecies+3][nSpecies+1] = vW;
    pTensor[nSpecies+3][nSpecies+2] = ((v[hIndex])+a*vU) / (2.0*a2);
    pTensor[nSpecies+3][nSpecies+3] = ((v[hIndex])-a*vU) / (2.0*a2);
    pTensor[nSpecies+3][nSpecies+4] = -dPdU[nSpecies+nDim+1] / (dPdU[nSpecies+nDim]*a2);

    pTensor[nSpecies+4][nSpecies]   = 0.0;
    pTensor[nSpecies+4][nSpecies+1] = 0.0;
    pTensor[nSpecies+4][nSpecies+2] = eve / (2.0*a2);
    pTensor[nSpecies+4][nSpecies+3] = eve / (2.0*a2);
    pTensor[nSpecies+4][nSpecies+4] = 1.0 / a2;
  }
}

void CNEMONumerics::GetPMatrix_inv(const su2double *u, const su2double *v, const su2double *dPdU,
                                   const su2double *valNormal, const su2double *l, const su2double *m,
                                   su2double **invpTensor) const {

  for (auto iVar = 0ul; iVar < nVar; iVar++)
    for (auto jVar = 0ul; jVar < nVar; jVar++)
      invpTensor[iVar][jVar] = 0.0;

  /*--- Pre-compute useful quantities ---*/
  const su2double rho = v[rhoIndex];
  const su2double eve = u[nSpecies+nDim+1]/rho;
  su2double vU, vV, vW;
  vU = vV = vW = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    vU += v[velIndex+iDim] * valNormal[iDim];
    vV += v[velIndex+iDim] * l[iDim];
    vW += v[velIndex+iDim] * m[iDim];
  }
  const su2double a  = v[aIndex];
  const su2double a2 = v[aIndex]*v[aIndex];

  if (nDim == 2) {

    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
        invpTensor[iSpecies][jSpecies] += -(v[rhosIndex+iSpecies]/rho) * dPdU[jSpecies];
      }
      invpTensor[iSpecies][iSpecies]   += a2;
      invpTensor[iSpecies][nSpecies]   += dPdU[nSpecies+nDim] * v[velIndex] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+1] += dPdU[nSpecies+nDim] * v[velIndex+1] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+2] += -dPdU[nSpecies+nDim] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+3] += -dPdU[nSpecies+nDim+1] * (v[rhosIndex+iSpecies]/rho);

      invpTensor[nSpecies][iSpecies]   += -vV;
      invpTensor[nSpecies+1][iSpecies] += dPdU[iSpecies] - vU*a;
      invpTensor[nSpecies+2][iSpecies] += dPdU[iSpecies] + vU*a;
      invpTensor[nSpecies+3][iSpecies] += -eve * dPdU[iSpecies];
    }

    invpTensor[nSpecies][nSpecies]     += l[0];
    invpTensor[nSpecies][nSpecies+1]   += l[1];
    invpTensor[nSpecies][nSpecies+2]   += 0.0;
    invpTensor[nSpecies][nSpecies+3]   += 0.0;

    invpTensor[nSpecies+1][nSpecies]   += a*valNormal[0] - dPdU[nSpecies+nDim]*v[velIndex];
    invpTensor[nSpecies+1][nSpecies+1] += a*valNormal[1] - dPdU[nSpecies+nDim]*v[velIndex+1];
    invpTensor[nSpecies+1][nSpecies+2] += dPdU[nSpecies+nDim];
    invpTensor[nSpecies+1][nSpecies+3] += dPdU[nSpecies+nDim+1];

    invpTensor[nSpecies+2][nSpecies]   += -a*valNormal[0] - dPdU[nSpecies+nDim]*v[velIndex];
    invpTensor[nSpecies+2][nSpecies+1] += -a*valNormal[1] - dPdU[nSpecies+nDim]*v[velIndex+1];
    invpTensor[nSpecies+2][nSpecies+2] += dPdU[nSpecies+nDim];
    invpTensor[nSpecies+2][nSpecies+3] += dPdU[nSpecies+nDim+1];

    invpTensor[nSpecies+3][nSpecies]   += dPdU[nSpecies+nDim] * v[velIndex] * eve;
    invpTensor[nSpecies+3][nSpecies+1] += dPdU[nSpecies+nDim] * v[velIndex+1] * eve;
    invpTensor[nSpecies+3][nSpecies+2] += -dPdU[nSpecies+nDim] * eve;
    invpTensor[nSpecies+3][nSpecies+3] += a2 - dPdU[nSpecies+nDim+1]*eve;

  } else {

    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
        invpTensor[iSpecies][jSpecies] += -(v[rhosIndex+iSpecies]/rho) * dPdU[jSpecies];
      }
      invpTensor[iSpecies][iSpecies]   += a2;
      invpTensor[iSpecies][nSpecies]   += dPdU[nSpecies+nDim] * v[velIndex] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+1] += dPdU[nSpecies+nDim] * v[velIndex+1] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+2] += dPdU[nSpecies+nDim] * v[velIndex+2] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+3] += -dPdU[nSpecies+nDim] * (v[rhosIndex+iSpecies]/rho);
      invpTensor[iSpecies][nSpecies+4] += -dPdU[nSpecies+nDim+1] * (v[rhosIndex+iSpecies]/rho);

      invpTensor[nSpecies][iSpecies]   += -vV;
      invpTensor[nSpecies+1][iSpecies] += -vW;
      invpTensor[nSpecies+2][iSpecies] += dPdU[iSpecies] - vU*a;
      invpTensor[nSpecies+3][iSpecies] += dPdU[iSpecies] + vU*a;
      invpTensor[nSpecies+4][iSpecies] += -eve * dPdU[iSpecies];
    }

    invpTensor[nSpecies][nSpecies]     += l[0];
    invpTensor[nSpecies][nSpecies+1]   += l[1];
    invpTensor[nSpecies][nSpecies+2]   += l[2];
    invpTensor[nSpecies][nSpecies+3]   += 0.0;
    invpTensor[nSpecies][nSpecies+4]   += 0.0;

    invpTensor[nSpecies+1][nSpecies]   += m[0];
    invpTensor[nSpecies+1][nSpecies+1] += m[1];
    invpTensor[nSpecies+1][nSpecies+2] += m[2];
    invpTensor[nSpecies+1][nSpecies+3] += 0.0;
    invpTensor[nSpecies+1][nSpecies+4] += 0.0;

    invpTensor[nSpecies+2][nSpecies]   += a*valNormal[0] - dPdU[nSpecies+nDim]*v[velIndex];
    invpTensor[nSpecies+2][nSpecies+1] += a*valNormal[1] - dPdU[nSpecies+nDim]*v[velIndex+1];
    invpTensor[nSpecies+2][nSpecies+2] += a*valNormal[2] - dPdU[nSpecies+nDim]*v[velIndex+2];
    invpTensor[nSpecies+2][nSpecies+3] += dPdU[nSpecies+nDim];
    invpTensor[nSpecies+2][nSpecies+4] += dPdU[nSpecies+nDim+1];

    invpTensor[nSpecies+3][nSpecies]   += -a*valNormal[0] - dPdU[nSpecies+nDim]*v[velIndex];
    invpTensor[nSpecies+3][nSpecies+1] += -a*valNormal[1] - dPdU[nSpecies+nDim]*v[velIndex+1];
    invpTensor[nSpecies+3][nSpecies+2] += -a*valNormal[2] - dPdU[nSpecies+nDim]*v[velIndex+2];
    invpTensor[nSpecies+3][nSpecies+3] += dPdU[nSpecies+nDim];
    invpTensor[nSpecies+3][nSpecies+4] += dPdU[nSpecies+nDim+1];

    invpTensor[nSpecies+4][nSpecies]   += dPdU[nSpecies+nDim] * v[velIndex] * eve;
    invpTensor[nSpecies+4][nSpecies+1] += dPdU[nSpecies+nDim] * v[velIndex+1] * eve;
    invpTensor[nSpecies+4][nSpecies+2] += dPdU[nSpecies+nDim] * v[velIndex+2] * eve;
    invpTensor[nSpecies+4][nSpecies+3] += -dPdU[nSpecies+nDim] * eve;
    invpTensor[nSpecies+4][nSpecies+4] += a2 - dPdU[nSpecies+nDim+1]*eve;
  }
}
