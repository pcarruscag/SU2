/*!
 * \file CVerificationSolution.cpp
 * \brief Implementations of the member functions of CVerificationSolution.
 * \author T. Economon, E. van der Weide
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

#include "../../../include/toolboxes/MMS/CVerificationSolution.hpp"

CVerificationSolution::CVerificationSolution() {
  /*--- Initialize the pointers to NULL. ---*/
  errorRMS = nullptr;
  errorMax = nullptr;
  errorPointMax = nullptr;
  errorPointMaxCoord = nullptr;
}

CVerificationSolution::CVerificationSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh,
                                             CConfig* config) {
  /*--- Store the kind of solver ---*/

  kindSolver = config->GetKindSolver();

  /*--- Store the rank and size for the calculation. ---*/

  size = SU2_MPI::GetSize();
  rank = SU2_MPI::GetRank();

  /*--- Store the dimension and number of variables. ---*/

  nDim = valNDim;
  nVar = valNvar;

  /*--- Allocate space for global error metrics for verification. ---*/
  errorRMS = new su2double[nVar];
  errorMax = new su2double[nVar];

  errorPointMax = new unsigned long[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) errorPointMax[iVar] = 0;

  errorPointMaxCoord = new su2double*[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    errorPointMaxCoord[iVar] = new su2double[nDim];
    for (unsigned short iDim = 0; iDim < nDim; iDim++) errorPointMaxCoord[iVar][iDim] = 0.0;
  }
}

CVerificationSolution::~CVerificationSolution() {
  /*--- Release the memory of the pointers, if allocated. ---*/
  delete[] errorRMS;
  delete[] errorMax;

  delete[] errorPointMax;

  if (errorPointMaxCoord != nullptr) {
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      delete[] errorPointMaxCoord[iVar];
    }
    delete[] errorPointMaxCoord;
  }
}

void CVerificationSolution::GetSolution(const su2double* coords, const su2double t, su2double* solution) const {
  SU2_MPI::Error("Function must be overwritten by the derived class", CURRENT_FUNCTION);
}

void CVerificationSolution::GetInitialCondition(const su2double* coords, su2double* solution) const {
  /*--- Initial conditions call the GetSolution() method at t = 0. ---*/
  GetSolution(coords, 0.0, solution);
}

void CVerificationSolution::GetBCState(const su2double* coords, const su2double t, su2double* solution) const {
  SU2_MPI::Error("Function must be overwritten by the derived class", CURRENT_FUNCTION);
}

void CVerificationSolution::GetMMSSourceTerm(const su2double* coords, const su2double t, su2double* source) const {
  /* Default implementation of the source terms for the method of manufactured
     solutions. Simply set them to zero. */
  for (unsigned short iVar = 0; iVar < nVar; ++iVar) source[iVar] = 0.0;
}

bool CVerificationSolution::IsManufacturedSolution() const { return false; }

bool CVerificationSolution::ExactSolutionKnown() const { return true; }

void CVerificationSolution::GetLocalError(const su2double* coords, const su2double t, const su2double* valSolution,
                                          su2double* error) const {
  /*--- Get the value of the verification solution first.
        Use error to store this solution. ---*/

  GetSolution(coords, t, error);

  /*--- Compute the local error as the difference between the current
   numerical solution and the verification solution. ---*/

  for (unsigned short iVar = 0; iVar < nVar; ++iVar) error[iVar] = valSolution[iVar] - error[iVar];
}

void CVerificationSolution::SetVerificationError(unsigned long nDOFsGlobal, CConfig* config) {
  /* Disable the reduce for the error to avoid overhead if requested. */
  if (config->GetCommLevel() == COMM_FULL) {
    /*--- Get the number of ranks and the MPI communicator. ---*/
    int size = SU2_MPI::GetSize();
    SU2_MPI::Comm comm = SU2_MPI::GetComm();

    /*--- The local L2 norms must be added to obtain the global value. ---*/
    vector<su2double> rbufError(nVar, 0.0);
    SU2_MPI::Allreduce(errorRMS, rbufError.data(), nVar, MPI_DOUBLE, MPI_SUM, comm);

    for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
      SetErrorRMS(iVar, max(EPS * EPS, sqrt(rbufError[iVar] / nDOFsGlobal)));
    }

    /*--- The global maximum norms must be obtained. ---*/
    rbufError.resize(nVar * size, 0.0);
    SU2_MPI::Allgather(errorMax, nVar, MPI_DOUBLE, rbufError.data(), nVar, MPI_DOUBLE, comm);

    vector<unsigned long> rbufPoint(nVar * size);
    SU2_MPI::Allgather(errorPointMax, nVar, MPI_UNSIGNED_LONG, rbufPoint.data(), nVar, MPI_UNSIGNED_LONG, comm);

    vector<su2double> sbufCoor(nDim * nVar, 0.0);
    for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) sbufCoor[iVar * nDim + iDim] = errorPointMaxCoord[iVar][iDim];
    }

    vector<su2double> rbufCoor(nDim * nVar * size, 0.0);
    SU2_MPI::Allgather(sbufCoor.data(), nVar * nDim, MPI_DOUBLE, rbufCoor.data(), nVar * nDim, MPI_DOUBLE, comm);

    for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
      for (int proc = 0; proc < size; ++proc)
        AddErrorMax(iVar, rbufError[proc * nVar + iVar], rbufPoint[proc * nVar + iVar],
                    &rbufCoor[proc * nVar * nDim + iVar * nDim]);
    }
  }
}
