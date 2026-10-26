/*!
 * \file CSymmetricMatrix.cpp
 * \brief Implementation of dense symmetric matrix helper class (see hpp).
 * \author Joel Ho, P. Gomes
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

#include "../../include/toolboxes/CSymmetricMatrix.hpp"
#include "../../include/parallelization/mpi_structure.hpp"
#include "../../include/linear_algebra/blas_structure.hpp"

using namespace std;

#if defined(HAVE_MKL)
#include "mkl.h"
#ifndef HAVE_LAPACK
#define HAVE_LAPACK
#endif
#elif defined(HAVE_LAPACK)
/*--- Lapack / Blas routines used in CSymmetricMatrix. ---*/
#ifdef USE_SINGLE_PRECISION
#define SYTRF_IMPL ssytrf_
#define SYTRI_IMPL ssytri_
#define POTRF_IMPL spotrf_
#define POTRI_IMPL spotri_
#define SYMM_IMPL ssymm_
#else
#define SYTRF_IMPL dsytrf_
#define SYTRI_IMPL dsytri_
#define POTRF_IMPL dpotrf_
#define POTRI_IMPL dpotri_
#define SYMM_IMPL dsymm_
#endif
extern "C" void SYTRF_IMPL(const char*, const int*, passivedouble*, const int*, int*, passivedouble*, const int*, int*);
extern "C" void SYTRI_IMPL(const char*, const int*, passivedouble*, const int*, const int*, passivedouble*, int*);
extern "C" void POTRF_IMPL(const char*, const int*, passivedouble*, const int*, int*);
extern "C" void POTRI_IMPL(const char*, const int*, passivedouble*, const int*, int*);
extern "C" void SYMM_IMPL(const char*, const char*, const int*, const int*, const passivedouble*, const passivedouble*,
                          const int*, const passivedouble*, const int*, const passivedouble*, passivedouble*,
                          const int*);
#endif

void CSymmetricMatrix::Initialize(int n) { mat.resize(n, n); }

void CSymmetricMatrix::CholeskyDecompose() {
#ifndef HAVE_LAPACK
  int j;
  for (j = 0; j < Size(); ++j) {
    passivedouble sum = 0.0;
    for (int k = 0; k < j; ++k) sum -= pow(Get(j, k), 2);
    sum += Get(j, j);
    if (sum < 0.0) break;  // not SPD
    Set(j, j, sqrt(sum));

    for (int i = j + 1; i < Size(); ++i) {
      passivedouble sum = 0.0;
      for (int k = 0; k < j; ++k) sum -= Get(i, k) * Get(j, k);
      sum += Get(i, j);
      Set(i, j, sum / Get(j, j));
    }
  }
  if (j != Size()) SU2_MPI::Error("LLT factorization failed.", CURRENT_FUNCTION);
#endif
}

void CSymmetricMatrix::CalcInv(bool isSpd) {
#ifndef HAVE_LAPACK
  const int sz = Size();

  /*--- Compute inverse from decomposed matrices. ---*/
  if (isSpd) {
    CholeskyDecompose();

    /*--- Initialize inverse matrix. ---*/
    CSymmetricMatrix inv(sz);

    /*--- Compute L inverse. ---*/
    /*--- Solve smaller and smaller systems. ---*/
    for (int j = 0; j < sz; ++j) {
      /*--- Forward substitution. ---*/
      inv(j, j) = 1.0 / Get(j, j);

      for (int i = j + 1; i < sz; ++i) {
        passivedouble sum = 0.0;
        for (int k = j; k < i; ++k) sum -= Get(i, k) * inv(k, j);
        inv(i, j) = sum / Get(i, i);
      }
    }  // L inverse in inv

    /*--- Multiply inversed matrices overwrite mat. ---*/
    for (int j = 0; j < sz; ++j)
      for (int i = j; i < sz; ++i) {
        passivedouble sum = 0.0;
        for (int k = i; k < sz; ++k) sum += inv(k, i) * inv(k, j);
        Set(i, j, sum);
      }
  } else {
    auto inv = StealData();
    CBlasStructure::Inverse(sz, inv);
    mat = move(inv);
  }
#endif
}

void CSymmetricMatrix::CalcInvSytri() {
#ifdef HAVE_LAPACK
  const char uplo = 'L';
  const int sz = Size();
  int info;
  vector<int> ipiv(sz);

  /*--- Query the optimum work size. ---*/
  int query = -1;
  passivedouble tmp;
  SYTRF_IMPL(&uplo, &sz, mat.data(), &sz, ipiv.data(), &tmp, &query, &info);
  query = static_cast<int>(tmp);
  vector<passivedouble> work(query);

  /*--- Factorize and invert. ---*/
  SYTRF_IMPL(&uplo, &sz, mat.data(), &sz, ipiv.data(), work.data(), &query, &info);
  if (info != 0) SU2_MPI::Error("LDLT factorization failed.", CURRENT_FUNCTION);
  SYTRI_IMPL(&uplo, &sz, mat.data(), &sz, ipiv.data(), work.data(), &info);
  if (info != 0) SU2_MPI::Error("Inversion with LDLT factorization failed.", CURRENT_FUNCTION);
#endif
}

void CSymmetricMatrix::CalcInvPotri() {
#ifdef HAVE_LAPACK
  const char uplo = 'L';
  const int sz = Size();
  int info;

  POTRF_IMPL(&uplo, &sz, mat.data(), &sz, &info);
  if (info != 0) SU2_MPI::Error("LLT factorization failed.", CURRENT_FUNCTION);
  POTRI_IMPL(&uplo, &sz, mat.data(), &sz, &info);
  if (info != 0) SU2_MPI::Error("Inversion with LLT factorization failed.", CURRENT_FUNCTION);
#endif
}

void CSymmetricMatrix::Invert(const bool isSpd) {
#ifdef HAVE_LAPACK
  if (isSpd)
    CalcInvPotri();
  else
    CalcInvSytri();
#else
  CalcInv(isSpd);
#endif
}

void CSymmetricMatrix::MatMatMult(const char side, const su2passivematrix& matIn, su2passivematrix& matOut) const {
  /*--- Left side: matOut = this * matIn. ---*/
  if (side == 'L' || side == 'l') {
    const int m = Size(), n = matIn.cols();
    assert(m == static_cast<int>(matIn.rows()));

    matOut.resize(m, n);

#ifdef HAVE_LAPACK
    /*--- Right and lower because matrices are in row major order. ---*/
    const char side = 'R', uplo = 'L';
    const passivedouble alpha = 1.0, beta = 0.0;
    SYMM_IMPL(&side, &uplo, &n, &m, &alpha, mat.data(), &m, matIn.data(), &n, &beta, matOut.data(), &n);
#else  // Naive product
    for (int i = 0; i < m; ++i)
      for (int j = 0; j < n; ++j) {
        matOut(i, j) = 0.0;
        for (int k = 0; k < m; ++k) matOut(i, j) += Get(i, k) * matIn(k, j);
      }
#endif
  }
  /*--- Right_side: matOut = matIn * this. ---*/
  else {
    const int m = matIn.rows(), n = Size();
    assert(n == static_cast<int>(matIn.cols()));

    matOut.resize(m, n);

#ifdef HAVE_LAPACK
    /*--- Left and lower because matrices are in row major order. ---*/
    const char side = 'L', uplo = 'L';
    const passivedouble alpha = 1.0, beta = 0.0;
    SYMM_IMPL(&side, &uplo, &n, &m, &alpha, mat.data(), &n, matIn.data(), &n, &beta, matOut.data(), &n);
#else  // Naive product
    for (int i = 0; i < m; ++i)
      for (int j = 0; j < n; ++j) {
        matOut(i, j) = 0.0;
        for (int k = 0; k < n; ++k) matOut(i, j) += matIn(i, k) * Get(k, j);
      }
#endif
  }
}

su2passivematrix CSymmetricMatrix::StealData() {
  /*--- Fill lower triangular part. ---*/
  for (int i = 1; i < Size(); ++i)
    for (int j = 0; j < i; ++j) mat(i, j) = mat(j, i);

  return move(mat);
}
