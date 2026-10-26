/*!
 * \file pressure_based.cpp
 * \brief Implementations of fluxes for pressure-based solvers.
 * \author T. Aalbers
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

#include "../../../../include/numerics/flow/convection/pressure_based.hpp"

CPBConvectionBase::CPBConvectionBase(unsigned short valNDim, unsigned short valNVar, CConfig *config) : CNumerics(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  dynamicGrid = config->GetDynamicGrid();
  energy = config->GetEnergyEquation();
  variableDensity = (config->GetVariableDensityModel());
  
  advectedVelocity = new su2double [MAXNDIM];
  flux = new su2double [nVar];
  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  
  for (iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }
}

CPBConvectionBase::~CPBConvectionBase(void) {

  delete [] advectedVelocity;
  delete [] flux;
    
  for (iVar = 0; iVar < nVar; iVar++) {
    delete [] jacobianI[iVar];
    delete [] jacobianJ[iVar];
  }

  delete [] jacobianI;
  delete [] jacobianJ;
  
}

CNumerics::ResidualType<> CPBConvectionBase::ComputeResidual(const CConfig *config) {

  /*--- Primitive variables at point i and j ---*/

  pressureI    = vI[0];             pressureJ    = vJ[0];
  densityIncI  = vI[nDim+2];        densityIncJ  = vJ[nDim+2];
  enthalpyI    = vI[nDim+3];        enthalpyJ    = vJ[nDim+3];
  meanDensity = 0.5 * (densityIncI + densityIncJ);

  /*--- Find the velocity that is advected ---*/

  ComputeAdvectedQuantities();

  /*--- Set the flux vector. ---*/

  flux[0] = massFlux;
  for (iDim = 0; iDim < nDim; ++iDim) 
    flux[1+iDim] = massFlux * advectedVelocity[iDim];
  flux[nDim+1] = massFlux * advectedEnthalpy;

  /*--- Find Jacobian ---*/

  if (implicit) {

    for (jVar = 0; jVar < nVar; jVar++)
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianI[iVar][jVar] = 0.0;
        jacobianJ[iVar][jVar] = 0.0;
      }

    /*--- We need the derivative of the equation of state to build the
    preconditioning matrix. For now, the only option is the ideal gas
    law, but in the future, dRhodT should be in the fluid model. ---*/

    dRhodhI = 0.0; dRhodhJ = 0.0;
    if (variableDensity) {
      temperatureI = vI[nDim+1];        temperatureJ = vJ[nDim+1];
      cpI          = vI[nDim+8];        cpJ          = vJ[nDim+8];

      dRhodhI = -densityIncI / (temperatureI * cpI);
      dRhodhJ = -densityIncJ / (temperatureJ * cpJ);
    }

    ComputeJacobianWeights();
    ComputeJacobian(densityIncI, &vI[1], enthalpyI, dRhodhI, weightJacobianI, jacobianI);
    ComputeJacobian(densityIncJ, &vJ[1], enthalpyJ, dRhodhJ, weightJacobianJ, jacobianJ);

  }

  /*--- Remove energy contributions if we aren't solving the energy equation. ---*/

  if (!energy) {
    flux[nDim+1] = 0.0;
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobianI[iVar][nDim+1] = 0.0;
        jacobianJ[iVar][nDim+1] = 0.0;

        jacobianI[nDim+1][iVar] = 0.0;
        jacobianJ[nDim+1][iVar] = 0.0;
      }
    }
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);
}


void CPBConvectionBase::ComputeJacobian(su2double density, const su2double *velocity,
                                         su2double enthalpy, su2double dRhodh,
                                         su2double scale, su2double **projJacTensor) {

  su2double projVel = massFlux / meanDensity;

  /*--- Continuity row is discarded by PrepareImplicitIteration, which deletes row 0 under
  PRESSURE_BASED because continuity is solved by the Poisson correction instead. ---*/

  projJacTensor[0][0] = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    projJacTensor[0][iDim+1] = scale*(normal[iDim] * (density));
  }

  /*--- MassFlux is frozen here: it comes from the previous Rhie-Chow interpolation, not from the
  state being solved for. The only derivative left is d(m_f*v_adv)/du, and scale carries the
  advection scheme's weight since v_adv is what the scheme upwinds or averages. The Jacobian is per
  unit velocity (A_p = J/rho in CPoissonSolver::SetMomCoeff), so no density appears here. ---*/

  for (jDim = 0; jDim < nDim; jDim++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      projJacTensor[iDim+1][jDim+1] = scale * massFlux * delta[iDim][jDim];
    }
  }

  /*--- With m_f frozen, Flux[nDim+1] = m_f*h_adv depends only on enthalpy and Flux[1+iDim] =
  m_f*v_adv only on velocity, so the velocity<->enthalpy cross terms are exactly zero and the
  enthalpy diagonal is the same as the velocity one. ---*/

  projJacTensor[nDim+1][0] = 0.0;
  projJacTensor[0][nDim+1] = scale * ((dRhodh) * projVel);
  projJacTensor[nDim+1][nDim+1] = scale * massFlux;
  for (iDim = 0; iDim < nDim; iDim++) {
    projJacTensor[nDim+1][iDim+1] = 0.0;
    projJacTensor[iDim+1][nDim+1] = 0.0;
  }

}

void CPBConvectionCentral::ComputeAdvectedQuantities() {

  for (iDim = 0; iDim < nDim; iDim++) 
    advectedVelocity[iDim] = 0.5 * (vI[iDim+1] + vJ[iDim+1]);

  advectedEnthalpy = 0.5 * (enthalpyI + enthalpyJ);
  
}

void CPBConvectionCentral::ComputeJacobianWeights() {

  weightJacobianI = weightJacobianJ = 0.5;

}

void CPBConvectionUpwind::ComputeAdvectedQuantities() {

  bool upwI = (massFlux>0);

  for (iDim = 0; iDim < nDim; iDim++)
    advectedVelocity[iDim] = upwI ? vI[iDim+1] : vJ[iDim+1];

  advectedEnthalpy = (upwI) ? enthalpyI : enthalpyJ;

}

void CPBConvectionUpwind::ComputeJacobianWeights() {

  bool upwI = (massFlux>0);

  weightJacobianI = static_cast<su2double>(upwI);
  weightJacobianJ = static_cast<su2double>(!upwI);

}
