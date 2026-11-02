/*!
 * \file CSquareMatrixCM.cpp
 * \brief Implementation of dense matrix helper class in Column Major order (see hpp).
 * \author Edwin van der Weide, Pedro Gomes.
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

#include "../../include/toolboxes/CSquareMatrixCM.hpp"
#include "../../include/parallelization/mpi_structure.hpp"
#include "../../include/linear_algebra/blas_structure.hpp"

using namespace std;

#if defined(HAVE_MKL)
#include "mkl.h"
#ifndef HAVE_LAPACK
#define HAVE_LAPACK
#endif
#elif defined(HAVE_LAPACK)
/*--- Lapack / Blas routines used in CSquareMatrixCM. ---*/
#ifdef USE_SINGLE_PRECISION
#define GEMM_IMPL sgemm_
#define GETRF_IMPL sgetrf_
#define GETRI_IMPL sgetri_
#else
#define GEMM_IMPL dgemm_
#define GETRF_IMPL dgetrf_
#define GETRI_IMPL dgetri_
#endif
extern "C" void GETRF_IMPL(const int*, const int*, passivedouble*, const int*, int*, int*);
extern "C" void GETRI_IMPL(const int*, passivedouble*, const int*, int*, passivedouble*, const int*, int*);
extern "C" void GEMM_IMPL(char*, char*, const int*, const int*, const int*, const passivedouble*, const passivedouble*,
                          const int*, const passivedouble*, const int*, const passivedouble*, passivedouble*,
                          const int*);
#endif

void CSquareMatrixCM::Transpose() {
  for (int j = 1; j < Size(); ++j)
    for (int i = 0; i < j; ++i) swap(mat(i, j), mat(j, i));
}

void CSquareMatrixCM::Invert() {
#ifdef HAVE_LAPACK

  /*--- Computation of the inverse using the Lapack routines. ---*/
  int sz = Size();
  int info;
  vector<int> ipiv(sz);
  vector<passivedouble> work(sz);

  GETRF_IMPL(&sz, &sz, mat.data(), &sz, ipiv.data(), &info);
  if (info != 0) SU2_MPI::Error(string("Matrix is singular"), CURRENT_FUNCTION);

  GETRI_IMPL(&sz, mat.data(), &sz, ipiv.data(), work.data(), &sz, &info);
  if (info != 0) SU2_MPI::Error(string("Matrix inversion failed"), CURRENT_FUNCTION);

#else
  CBlasStructure::Inverse(Size(), mat);
#endif
}
