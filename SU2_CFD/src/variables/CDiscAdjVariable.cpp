/*!
 * \file CDiscAdjVariable.cpp
 * \brief Main subroutines for the discrete adjoint variable structure.
 * \author T. Albring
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

#include "../../include/variables/CDiscAdjVariable.hpp"

CDiscAdjVariable::CDiscAdjVariable(const su2double* sol, unsigned long npoint, unsigned long ndim,
                                   unsigned long nvar, CConfig *config) :
  CVariable(npoint, ndim, nvar, config, true) {

  if (config->GetTimeDomain())
    dualTimeDerivative.resize(nPoint,nVar) = su2double(0.0);

  if (config->GetTimeMarching() != TimeMarching::STEADY)
    dualTimeDerivativeN.resize(nPoint,nVar) = su2double(0.0);

  solutionDirect.resize(nPoint,nVar);
  sensitivity.resize(nPoint,nDim) = su2double(0.0);

  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint)
    for (unsigned long iVar = 0; iVar < nVar; ++iVar)
      solution(iPoint,iVar) = sol[iVar];
}

void CDiscAdjVariable::SetExternalToDualTimeDer() {
  assert(external.size() == dualTimeDerivative.size());
  ParallelCopy(external.size(), dualTimeDerivative.data(), external.data());
}

void CDiscAdjVariable::AllocateAdjointSolutionExtra(unsigned long nVarExtra) {
  if (nVarExtra == 0) return;
  solutionExtra.resize(nVarExtra) = su2double(1e-16);
  /*--- These are only for multizone, but since nVarExtra is small we allocate by default. ---*/
  solutionExtraBGSK.resize(nVarExtra) = su2double(1e-16);
  externalExtra.resize(nVarExtra) = su2double(0.0);
}
