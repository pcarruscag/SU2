/*!
 * \file fvs.cpp
 * \brief Implementations of Flux-Vector-Splitting schemes.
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

#include "../../../../include/numerics/flow/convection/fvs.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwMSWFlow::CUpwMSWFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
  CNumerics(valNDim, valNVar, config),
  alpha(config->GetMSWAlpha()),
  dynamicGrid(config->GetDynamicGrid()) {

  /*--- Allocate arrays ---*/
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = &bufJacobianI[iVar * MAXNVAR];
    jacobianJ[iVar] = &bufJacobianJ[iVar * MAXNVAR];
  }
}

CNumerics::ResidualType<> CUpwMSWFlow::ComputeResidual(const CConfig* config) {

  AD::StartPreacc();
  AD::SetPreaccIn(vI, nDim + 4);
  AD::SetPreaccIn(vJ, nDim + 4);
  AD::SetPreaccIn(sensorI, sensorJ);
  AD::SetPreaccIn(normal, nDim);
  if (dynamicGrid) {
    AD::SetPreaccIn(gridVelI, nDim);
    AD::SetPreaccIn(gridVelJ, nDim);
  }

  /*--- Calculate supporting geometry parameters ---*/

  const su2double Area = GeometryToolbox::Norm(nDim, normal);

  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    unitNormal[iDim] = normal[iDim] / Area;
  }

  /*--- Load variables from nodes i & j ---*/

  const su2double pI = vI[nDim + 1];
  const su2double pJ = vJ[nDim + 1];
  const su2double rhoI = vI[nDim + 2];
  const su2double rhoJ = vJ[nDim + 2];
  const su2double hI = vI[nDim + 3];
  const su2double hJ = vJ[nDim + 3];
  /*--- Recompute the speed of sound because it is not MUSCL-reconstructed. ---*/
  const su2double sqvelI = GeometryToolbox::SquaredNorm(nDim, vI + 1);
  const su2double sqvelJ = GeometryToolbox::SquaredNorm(nDim, vJ + 1);
  const su2double cI = sqrt(fmax((gamma - 1) * (hI - 0.5 * sqvelI), EPS));
  const su2double cJ = sqrt(fmax((gamma - 1) * (hJ - 0.5 * sqvelJ), EPS));

  /*--- Recompute conservatives ---*/

  su2double valUI[MAXNVAR] = {}, valUJ[MAXNVAR] = {};
  valUI[0] = rhoI;
  valUJ[0] = rhoJ;
  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    valUI[iDim + 1] = rhoI * vI[iDim + 1];
    valUJ[iDim + 1] = rhoJ * vJ[iDim + 1];
  }
  valUI[nDim + 1] = rhoI * hI - pI;
  valUJ[nDim + 1] = rhoJ * hJ - pJ;

  /*--- Calculate the state weighting function ---*/

  /*--- For completeness, the original formulation for the switch to unmodified Steger-Warming is:
   * dp = fabs(pJ - pI) / fmin(pJ, pI)
   * w = 0.5 * (1 / (pow(alpha * dp, 2) + 1))
   * where alpha is a tuning constant to make the scheme switch sooner (large alpha).
   * We're using a version of the switch based on the maximum "dp" over neighbors, from
   * "Development of an Unstructured Navier-Stokes Solver For Hypersonic Nonequilibrium
   * Aerothermodynamics". The 0.06 constant is to match our default alpha (5) to the threshold
   * of 0.3 in the paper. ---*/
  const su2double dp = fmax(sensorI, sensorJ) - alpha * 0.06;
  const su2double w = 0.25 * (1 - (dp > 0 ? 1 : -1) * (1 - exp(-100 *fabs(dp))));
  const su2double onemw = 1 - w;

  /*--- Calculate weighted state vector (*) for i & j ---*/

  su2double vstI[MAXNDIM + 5] = {}, vstJ[MAXNDIM + 5] = {};
  for (auto iVar = 0; iVar < nDim + 4; ++iVar) {
    vstI[iVar] = onemw * vI[iVar] + w * vJ[iVar];
    vstJ[iVar] = onemw * vJ[iVar] + w * vI[iVar];
  }
  vstI[nDim + 4] = onemw * cI + w * cJ;
  vstJ[nDim + 4] = onemw * cJ + w * cI;

  su2double velstI[MAXNDIM] = {}, velstJ[MAXNDIM] = {};
  su2double projVelstI{}, projVelstJ{};
  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    velstI[iDim] = vstI[iDim + 1];
    velstJ[iDim] = vstJ[iDim + 1];

    projVelstI += (velstI[iDim] - (dynamicGrid ? gridVelI[iDim] : 0)) * unitNormal[iDim];
    projVelstJ += (velstJ[iDim] - (dynamicGrid ? gridVelJ[iDim] : 0)) * unitNormal[iDim];
  }

  /*--- Flow eigenvalues at i (lambda+) ---*/

  su2double lambda[MAXNVAR] = {};
  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    lambda[iDim] = fmax(projVelstI, 0);
  }
  lambda[nDim] = fmax(projVelstI + vstI[nDim + 4], 0);
  lambda[nDim + 1] = fmax(projVelstI - vstI[nDim + 4], 0);

  /*--- Compute projected P, invP, and lambda ---*/

  su2double P_Tensor[MAXNVAR][MAXNVAR], invP_Tensor[MAXNVAR][MAXNVAR];
  GetPMatrix(vstI[nDim + 2], velstI, vstI[nDim + 4], unitNormal, P_Tensor);
  GetPMatrixInv(vstI[nDim + 2], velstI, vstI[nDim + 4], unitNormal, invP_Tensor);

  /*--- Projected flux (f+) at i ---*/

  for (auto iVar = 0u; iVar < MAXNVAR; ++iVar) {
    fc[iVar] = 0;
  }
  auto updateFlux = [&](const auto* u, auto* jacobian) {
    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      for (auto jVar = 0u; jVar < nVar; ++jVar) {
        su2double projModJacTensorI = 0.0;

        /*--- Compute Proj_ModJac_Tensor = P x lambda+ x inverse P ---*/

        for (auto kVar = 0u; kVar < nVar; ++kVar) {
          projModJacTensorI += P_Tensor[iVar][kVar] * lambda[kVar] * invP_Tensor[kVar][jVar];
        }
        fc[iVar] += projModJacTensorI * Area * u[jVar];
        jacobian[iVar][jVar] = projModJacTensorI * Area;
      }
    }
  };
  updateFlux(valUI, jacobianI);

  /*--- Flow eigenvalues at j (lambda-) ---*/

  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    lambda[iDim] = fmin(projVelstJ, 0);
  }
  lambda[nDim] = fmin(projVelstJ + vstJ[nDim + 4], 0);
  lambda[nDim + 1] = fmin(projVelstJ - vstJ[nDim + 4], 0);

  /*--- Compute projected P, invP, and lambda ---*/

  GetPMatrix(vstJ[nDim + 2], velstJ, vstJ[nDim + 4], unitNormal, P_Tensor);
  GetPMatrixInv(vstJ[nDim + 2], velstJ, vstJ[nDim + 4], unitNormal, invP_Tensor);

  /*--- Projected flux (f-) ---*/

  updateFlux(valUJ, jacobianJ);

  AD::SetPreaccOut(fc, nVar);
  AD::EndPreacc();

  return ResidualType<>(fc, jacobianI, jacobianJ);

}
