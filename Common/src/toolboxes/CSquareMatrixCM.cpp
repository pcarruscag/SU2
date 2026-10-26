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

void CSquareMatrixCM::MatMatMult(const char side, const ColMajorMatrix<passivedouble>& matIn,
                                 ColMajorMatrix<passivedouble>& matOut) const {
  /*--- Check the type of multiplication to be carried out. ---*/
  if (side == 'L' || side == 'l') {
    /*--- Left side: matOut = this * matIn. Set some sizes
          and allocate the memory for matOut. ---*/
    const int m = Size(), n = matIn.cols();
    assert(m == static_cast<int>(matIn.rows()));

    matOut.resize(m, n);

#ifdef HAVE_LAPACK

    /*--- The Lapack/blas function dgemm is used to carry out
          the matrix matrix multiplication. ---*/
    passivedouble alpha = 1.0, beta = 0.0;
    char trans = 'N';

    GEMM_IMPL(&trans, &trans, &m, &n, &m, &alpha, mat.data(), &m, matIn.data(), &m, &beta, matOut.data(), &m);
#else
    /*--- Naive product. ---*/
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < n; ++j) {
        matOut(i, j) = 0.0;
        for (int k = 0; k < m; ++k) matOut(i, j) += mat(i, k) * matIn(k, j);
      }
    }
#endif

  } else {
    /*--- Right_side: matOut = matIn * this. Set some sizes
          and allocate the memory for matOut. ---*/
    const int m = matIn.rows(), n = Size();
    assert(n == static_cast<int>(matIn.cols()));

    matOut.resize(m, n);

#ifdef HAVE_LAPACK

    /*--- The Lapack/blas function dgemm is used to carry out
          the matrix matrix multiplication. ---*/
    passivedouble alpha = 1.0, beta = 0.0;
    char trans = 'N';

    GEMM_IMPL(&trans, &trans, &m, &n, &n, &alpha, matIn.data(), &m, mat.data(), &n, &beta, matOut.data(), &m);
#else
    /*--- Naive product. ---*/
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < n; ++j) {
        matOut(i, j) = 0.0;
        for (int k = 0; k < n; ++k) matOut(i, j) += matIn(i, k) * mat(k, j);
      }
    }
#endif
  }
}
