/*!
 * \file CVariable.cpp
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

#include "../../include/variables/CVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

namespace {
/*!
 * \brief Variable containers are allocated once, by one thread. Some constructors down the
 *        hierarchy use OpenMP work-sharing loops (e.g. CFlowVariable seeds the BGS solution of a
 *        multizone problem), whose barrier, if this ran in a master or single region, would take
 *        an arrival of the team barrier the other threads are waiting on and leave them out of
 *        step.
 */
void CheckNotInParallelRegion() {
  if (omp_in_parallel()) {
    assert(false);
    SU2_MPI::Error("Variables cannot be constructed inside a parallel region.", CURRENT_FUNCTION);
  }
}
}  // namespace

CVariable::CVariable(unsigned long npoint, unsigned long nvar, const CConfig *config) {

  CheckNotInParallelRegion();

  /*--- Initialize the number of solution variables. This version
   of the constructor will be used primarily for converting the
   restart files into solution files (SU2_SOL). ---*/
  nPoint = npoint;
  nVar = nvar;

  /*--- Allocate the solution array. ---*/
  solution.resize(nPoint,nVar) = su2double(0.0);

  if (config->GetMultizoneProblem())
    solutionBGSK.resize(nPoint,nVar) = su2double(0.0);

}

CVariable::CVariable(unsigned long npoint, unsigned long ndim, unsigned long nvar,
                     const CConfig *config, bool adjoint) {

  CheckNotInParallelRegion();

  /*--- Initializate the number of dimension and number of variables ---*/
  nPoint = npoint;
  nDim = ndim;
  nVar = nvar;

  /*--- Allocate fields common to all problems. Do not allocate fields
   that are specific to one solver, i.e. not common, in this class. ---*/
  solution.resize(nPoint,nVar) = su2double(0.0);

  solutionOld.resize(nPoint,nVar) = su2double(0.0);

  if (config->GetTimeDomain())
    solutionTimeN.resize(nPoint,nVar) = su2double(0.0);

  if (config->GetTimeMarching() != TimeMarching::STEADY)
    solutionTimeN1.resize(nPoint,nVar) = su2double(0.0);

  /*--- User defined source terms ---*/
  if (config->GetPyCustomSource()) userDefinedSource.resize(nPoint,nVar) = su2double(0.0);

  if (config->GetDiscreteAdjoint()) {
    if (adjoint && config->GetMultizoneProblem())
      external.resize(nPoint,nVar) = su2double(0.0);

    if (!adjoint) {
      adInputIndex.resize(nPoint,nVar) = AD::GetPassiveIndex();
      adOutputIndex.resize(nPoint,nVar) = AD::GetPassiveIndex();
    }
  }

  if (config->GetMultizoneProblem())
    solutionBGSK.resize(nPoint,nVar) = su2double(0.0);
}

void CVariable::SetOldSolution() {
  assert(solutionOld.size() == solution.size());
  ParallelCopy(solution.size(), solution.data(), solutionOld.data());
}

void CVariable::SetSolutionFromOld() {
  assert(solution.size() == solutionOld.size());
  ParallelCopy(solutionOld.size(), solutionOld.data(), solution.data());
}

void CVariable::SetSolutionTimeN() {
  assert(solutionTimeN.size() == solution.size());
  ParallelCopy(solution.size(), solution.data(), solutionTimeN.data());
}

void CVariable::SetSolutionTimeN1() {
  assert(solutionTimeN1.size() == solutionTimeN.size());
  ParallelCopy(solutionTimeN.size(), solutionTimeN.data(), solutionTimeN1.data());
}

void CVariable::SetBGSSolutionK() {
  assert(solutionBGSK.size() == solution.size());
  ParallelCopy(solution.size(), solution.data(), solutionBGSK.data());

  assert(solutionExtraBGSK.size() == solutionExtra.size());
  ParallelCopy(solutionExtra.size(), solutionExtra.data(), solutionExtraBGSK.data());
}

void CVariable::RestoreBGSSolutionK() {
  assert(solution.size() == solutionBGSK.size());
  ParallelCopy(solutionBGSK.size(), solutionBGSK.data(), solution.data());

  assert(solutionExtra.size() == solutionExtraBGSK.size());
  ParallelCopy(solutionExtraBGSK.size(), solutionExtraBGSK.data(), solutionExtra.data());
}

void CVariable::SetExternalZero() { ParallelSet(external.size(), 0.0, external.data()); }

void CVariable::RegisterSolution(bool input) {
  RegisterContainer(input, solution, input? adInputIndex : adOutputIndex);
}

void CVariable::RegisterSolutionTimeN() {
  RegisterContainer(true, solutionTimeN);
}

void CVariable::RegisterSolutionTimeN1() {
  RegisterContainer(true, solutionTimeN1);
}
void CVariable::RegisterUserDefinedSource() {
  RegisterContainer(true, userDefinedSource);
}
