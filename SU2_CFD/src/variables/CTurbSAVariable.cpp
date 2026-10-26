/*!
 * \file CTurbSAVariable.cpp
 * \brief Definition of the solution fields.
 * \author F. Palacios, A. Bueno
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

#include "../../include/variables/CTurbSAVariable.hpp"

CTurbSAVariable::CTurbSAVariable(su2double nuTilde, su2double valMuT, unsigned long npoint, unsigned long ndim,
                                 unsigned long nvar, CConfig* config)
    : CTurbVariable(npoint, ndim, nvar, config) {
  /*--- Initialize solution (check if the Stochastic Backscatter Model is active) ---*/
  bool backscatter = config->GetSBSParam().stochasticBackscatter;
  if (!(backscatter && config->GetSBSParam().sbsCtau > 0.0)) {
    solutionOld = solution = nuTilde;
  } else {
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
      solutionOld(iPoint, 0) = solution(iPoint, 0) = nuTilde;
      for (unsigned long iVar = 1; iVar < nVar; iVar++) {
        solutionOld(iPoint, iVar) = solution(iPoint, iVar) = 0.0;
      }
    }
  }

  muT.resize(nPoint) = valMuT;

  /*--- Allocate and initialize solution for the dual time strategy ---*/
  bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                   (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));

  if (dualTime) {
    solutionTimeN = solution;
    solutionTimeN1 = solution;
  }

  desLengthScale.resize(nPoint) = su2double(0.0);
  vortexTilting.resize(nPoint);

  if (config->GetKindHybridRANSLES() != NO_HYBRIDRANSLES) {
    lesMode.resize(nPoint) = su2double(0.0);
    if (backscatter) {
      sbsInBox.resize(nPoint) = 1;
      stochSource.resize(nPoint, nDim) = su2double(0.0);
      stochSourceOld.resize(nPoint, nDim) = su2double(0.0);
      besselIntegral.resize(nPoint) = su2double(0.0);
    }
  }
}

void CTurbSAVariable::SetVortexTilting(unsigned long iPoint, CMatrixView<const su2double> primGradFlow,
                                       const su2double* vorticity, su2double laminarViscosity) {
  su2double strain[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, omega, strainDotVort[3], numVecVort[3];
  su2double numerator, trace0, trace1, denominator;

  AD::StartPreacc();
  AD::SetPreaccIn(primGradFlow, nDim + 1, nDim);
  AD::SetPreaccIn(vorticity, 3);
  /*--- Eddy viscosity ---*/
  AD::SetPreaccIn(muT(iPoint));
  /*--- Laminar viscosity --- */
  AD::SetPreaccIn(laminarViscosity);

  strain[0][0] = primGradFlow[1][0];
  strain[1][0] = 0.5 * (primGradFlow[2][0] + primGradFlow[1][1]);
  strain[0][1] = 0.5 * (primGradFlow[1][1] + primGradFlow[2][0]);
  strain[1][1] = primGradFlow[2][1];
  if (nDim == 3) {
    strain[0][2] = 0.5 * (primGradFlow[3][0] + primGradFlow[1][2]);
    strain[1][2] = 0.5 * (primGradFlow[3][1] + primGradFlow[2][2]);
    strain[2][0] = 0.5 * (primGradFlow[1][2] + primGradFlow[3][0]);
    strain[2][1] = 0.5 * (primGradFlow[2][2] + primGradFlow[3][1]);
    strain[2][2] = primGradFlow[3][2];
  }

  omega = sqrt(vorticity[0] * vorticity[0] + vorticity[1] * vorticity[1] + vorticity[2] * vorticity[2]);

  strainDotVort[0] = strain[0][0] * vorticity[0] + strain[0][1] * vorticity[1] + strain[0][2] * vorticity[2];
  strainDotVort[1] = strain[1][0] * vorticity[0] + strain[1][1] * vorticity[1] + strain[1][2] * vorticity[2];
  strainDotVort[2] = strain[2][0] * vorticity[0] + strain[2][1] * vorticity[1] + strain[2][2] * vorticity[2];

  numVecVort[0] = strainDotVort[1] * vorticity[2] - strainDotVort[2] * vorticity[1];
  numVecVort[1] = strainDotVort[2] * vorticity[0] - strainDotVort[0] * vorticity[2];
  numVecVort[2] = strainDotVort[0] * vorticity[1] - strainDotVort[1] * vorticity[0];

  numerator =
      sqrt(6.0) * sqrt(numVecVort[0] * numVecVort[0] + numVecVort[1] * numVecVort[1] + numVecVort[2] * numVecVort[2]);
  trace0 = 3.0 * (pow(strain[0][0], 2.0) + pow(strain[1][1], 2.0) + pow(strain[2][2], 2.0));
  trace1 = pow(strain[0][0] + strain[1][1] + strain[2][2], 2.0);
  denominator = pow(omega, 2.0) * sqrt(trace0 - trace1);

  vortexTilting(iPoint) = (numerator / denominator) * max(1.0, 0.2 * laminarViscosity / muT(iPoint));

  AD::SetPreaccOut(vortexTilting(iPoint));
  AD::EndPreacc();
}
