/*!
 * \file CAdjEulerVariable.cpp
 * \brief Definition of the solution fields.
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


#include "../../include/variables/CAdjEulerVariable.hpp"

CAdjEulerVariable::CAdjEulerVariable(su2double psirho, const su2double *phi, su2double psie, unsigned long npoint, unsigned long ndim,
                                     unsigned long nvar, CConfig *config) : CVariable(npoint, ndim, nvar, config),
                                     gradientReconstruction(config->GetReconstructionGradientRequired() ? gradientAux : gradient) {

  bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                   (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  /*--- Allocate residual structures ---*/
  resTruncError.resize(nPoint,nVar) = su2double(0.0);

  /*--- Only for residual smoothing (multigrid) ---*/
  for (unsigned long iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
    if (config->GetMGOptions().mgCorrecSmooth[iMesh] > 0) {
      residualSum.resize(nPoint,nVar);
      residualOld.resize(nPoint,nVar);
      break;
    }
  }

  gradient.resize(nPoint,nVar,nDim,0.0);

  if (config->GetReconstructionGradientRequired()) {
    gradientAux.resize(nPoint,nVar,nDim,0.0);
  }

  if (config->GetLeastSquaresRequired()) {
    rmatrix.resize(nPoint,nDim,nDim,0.0);
  }

  /*--- Allocate undivided laplacian (centered) and limiter (upwind)---*/
  if (config->GetKindConvNumSchemeAdjFlow() == SPACE_CENTERED)
    undividedLaplacian.resize(nPoint,nVar);

  /*--- Always allocate the slope limiter,
   and the auxiliar variables (check the logic - JST with 2nd order Turb model - ) ---*/
  limiter.resize(nPoint,nVar) = su2double(0.0);
  solutionMax.resize(nPoint,nVar) = su2double(0.0);
  solutionMin.resize(nPoint,nVar) = su2double(0.0);

  /*--- Solution initialization ---*/
  su2double valSolution[5] = {psirho, phi[0], phi[1], psie, psie};
  if(nDim==3) valSolution[3] = phi[2];

  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint)
    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      solution(iPoint,iVar) = valSolution[iVar];

  solutionOld = solution;

  /*--- Allocate and initializate solution for dual time strategy ---*/
  if (dualTime) {
    solutionTimeN = solution;
    solutionTimeN1 = solution;
  }

  /*--- Allocate auxiliar vector for sensitivity computation ---*/
  nAuxVar = 1;
  auxVar.resize(nPoint, nAuxVar) = su2double(0.0);
  gradAuxVar.resize(nPoint, nAuxVar, nDim);

  /*--- Allocate and initializate projection vector for wall boundary condition ---*/
  forceProjVector.resize(nPoint,nDim) = su2double(0.0);

  /*--- Allocate space for the harmonic balance source terms ---*/
  if (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE)
    hbSource.resize(nPoint,nVar) = su2double(0.0);

  /*--- Allocate LocalCFL for multigrid support ---*/
  localCFL.resize(nPoint) = su2double(0.0);

  if (config->GetMultizoneProblem())
    SetBGSSolutionK();

  sensor.resize(nPoint);

  /* Non-physical point (first-order) initialization. */
  nonPhysical.resize(nPoint) = false;
  nonPhysicalCounter.resize(nPoint) = 0;

}

bool CAdjEulerVariable::SetPrimVar(unsigned long iPoint, su2double sharpEdgeDistance, bool check, CConfig *config) {

  bool rightVol = true;

  su2double adjLimit = config->GetAdjointLimit();

  bool checkDens = (fabs(solution(iPoint,0)) > adjLimit);

  /*--- Check that the adjoint solution is bounded ---*/

  if (checkDens) {

    /*--- Copy the old solution ---*/

    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      solution(iPoint,iVar) = solutionOld(iPoint,iVar);

    rightVol = false;

  }

  return rightVol;
}
