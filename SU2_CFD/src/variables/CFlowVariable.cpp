/*!
 * \file CFlowVariable.cpp
 * \brief Definition of common solution fields for flow solvers.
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

#include "../../include/variables/CFlowVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

CFlowVariable::CFlowVariable(unsigned long npoint, unsigned long ndim, unsigned long nvar, unsigned long nprimvar,
                             unsigned long nprimvargrad, const CConfig* config)
    : CVariable(npoint, ndim, nvar, config),
      gradientReconstruction(config->GetReconstructionGradientRequired() ? gradientAux : gradientPrimitive) {
  nPrimVar = nprimvar;
  nPrimVarGrad = nprimvargrad;

  /*--- Allocate residual structures for multigrid. ---*/

  resTruncError.resize(nPoint, nVar) = su2double(0.0);

  for (unsigned long iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
    if (config->GetMGOptions().mgCorrecSmooth[iMesh] > 0) {
      residualSum.resize(nPoint, nVar);
      residualOld.resize(nPoint, nVar);
      break;
    }
  }

  /*--- Primitive variables and gradients (see derived classes for what is stored each column) ---*/

  primitive.resize(nPoint, nPrimVar) = su2double(0.0);

  if (config->GetMUSCLFlow() || config->GetViscous() || config->GetContinuousAdjoint() ||
      config->GetKindIncompSystem() == IncompSystem::PRESSURE_BASED) {
    gradientPrimitive.resize(nPoint, nPrimVarGrad, nDim, 0.0);
  }

  if (config->GetReconstructionGradientRequired() && config->GetKindConvNumSchemeFlow() != SPACE_CENTERED) {
    gradientAux.resize(nPoint, nPrimVarGrad, nDim, 0.0);
  }

  if (config->GetLeastSquaresRequired()) {
    rmatrix.resize(nPoint, nDim, nDim, 0.0);
  }

  /*--- Allocate undivided laplacian (centered) ---*/

  if (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED) {
    undividedLaplacian.resize(nPoint, nVar);
  }

  /*--- Allocate the slope limiter (MUSCL upwind) ---*/

  if (config->GetKindSlopeLimitFlow() != LIMITER::NONE && config->GetKindSlopeLimitFlow() != LIMITER::VAN_ALBADA_EDGE) {
    limiterPrimitive.resize(nPoint, nPrimVarGrad) = su2double(0.0);
    solutionMax.resize(nPoint, nPrimVarGrad) = su2double(0.0);
    solutionMin.resize(nPoint, nPrimVarGrad) = su2double(0.0);
  }

  velocity2.resize(nPoint) = su2double(0.0);
  maxLambdaInv.resize(nPoint) = su2double(0.0);
  deltaTime.resize(nPoint) = su2double(0.0);
  lambda.resize(nPoint) = su2double(0.0);
  sensor.resize(nPoint) = su2double(0.0);

  /* Under-relaxation parameter. */
  underRelaxation.resize(nPoint) = su2double(1.0);
  localCFL.resize(nPoint) = su2double(0.0);

  /* Non-physical point (first-order) initialization. */
  nonPhysical.resize(nPoint) = false;
  nonPhysicalCounter.resize(nPoint) = 0;

  if (config->GetMultizoneProblem()) {
    SetBGSSolutionK();
  }

  if (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE) {
    hbSource.resize(nPoint, nVar) = su2double(0.0);
  }
}

void CFlowVariable::SetSolutionNew() {
  assert(solutionNew.size() == solution.size());
  ParallelCopy(solution.size(), solution.data(), solutionNew.data());
}
