/*!
 * \file CSysSolve.cpp
 * \brief Main classes required for solving linear systems of equations
 * \author J. Hicken, F. Palacios, T. Economon, P. Gomes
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

#include "../../include/linear_algebra/CSysSolve.hpp"
#include "../../include/linear_algebra/CSysSolve_b.hpp"
#include "../../include/parallelization/omp_structure.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/linear_algebra/CSysMatrix.hpp"
#include "../../include/linear_algebra/CMatrixVectorProduct.hpp"
#include "../../include/linear_algebra/CPreconditioner.hpp"

SU2_IGNORE_WARNING("-Wmaybe-uninitialized")
#include "Eigen/Eigenvalues"
SU2_RESTORE_WARNING

#include <complex>
#include <iostream>
#include <limits>
#include <type_traits>
#include <memory>

namespace {
/*!
 * \brief Epsilon used in CSysSolve depending on datatype to
 * decide if the linear system is already solved.
 */
template <class T>
constexpr T LinSolEpsilon() {
  return numeric_limits<passivedouble>::epsilon();
}
template <>
constexpr float LinSolEpsilon<float>() {
  return 1e-14;
}

/*--- Computes v = vs * ws or v += vs * ws with unrolling of up to 4 iterations. ---*/
template <class ScalarType, class Weights, class Vectors>
void LinearCombinationImpl(const unsigned long n, const Vectors& vs, const Weights& ws, CSysVector<ScalarType>& v,
                           bool inc = false) {
  SU2_ZONE_SCOPED

  if (n == 0) {
    if (!inc) v = ScalarType{};
    return;
  }
  for (unsigned long i = 0; i < n; i += 4) {
    switch (n - i) {
      case 1: {
        if (inc) {
          v += vs(i) * ws(i);
        } else {
          v = vs(i) * ws(i);
        }
      } break;
      case 2: {
        if (inc) {
          v += vs(i) * ws(i) + vs(i + 1) * ws(i + 1);
        } else {
          v = vs(i) * ws(i) + vs(i + 1) * ws(i + 1);
        }
      } break;
      case 3: {
        if (inc) {
          v += vs(i) * ws(i) + vs(i + 1) * ws(i + 1) + vs(i + 2) * ws(i + 2);
        } else {
          v = vs(i) * ws(i) + vs(i + 1) * ws(i + 1) + vs(i + 2) * ws(i + 2);
        }
      } break;
      default: {
        if (inc) {
          v += vs(i) * ws(i) + vs(i + 1) * ws(i + 1) + vs(i + 2) * ws(i + 2) + vs(i + 3) * ws(i + 3);
        } else {
          v = vs(i) * ws(i) + vs(i + 1) * ws(i + 1) + vs(i + 2) * ws(i + 2) + vs(i + 3) * ws(i + 3);
        }
      }
    }
    inc = true;
  }
}

/*--- Overload to handle a vector of CSysVector directly. ---*/
template <class ScalarType, class Weights>
void LinearCombinationImpl(const unsigned long n, const std::vector<CSysVector<ScalarType>>& vs, const Weights& ws,
                           CSysVector<ScalarType>& v, bool inc = false) {
  LinearCombinationImpl(
      n, [&vs](auto i) -> auto& { return vs[i]; }, ws, v, inc);
}

/*--- Overload to handle a std::vector<T> of weights directly. ---*/
template <class ScalarType, class Vectors>
void LinearCombinationImpl(const unsigned long n, const Vectors& vs, const std::vector<ScalarType>& ws,
                           CSysVector<ScalarType>& v, bool inc = false) {
  LinearCombinationImpl(
      n, vs, [&ws](auto i) { return ws[i]; }, v, inc);
}

/*--- Wrapper around LinearCombinationImpl. ---*/
template <class... Ts>
void LinearCombination(bool parallel, Ts&&... args) {
  if (parallel) {
    SU2_OMP_PARALLEL
    LinearCombinationImpl(std::forward<Ts>(args)...);
    END_SU2_OMP_PARALLEL
  } else {
    LinearCombinationImpl(std::forward<Ts>(args)...);
  }
}

}  // namespace

template <class ScalarType>
CSysSolve<ScalarType>::CSysSolve(LinearSolverMode linear_solver_mode)
    : eps(LinSolEpsilon<ScalarType>()),
      linSolMode(linear_solver_mode),
      cgReady(false),
      bcgReady(false),
      smoothReady(false),
      linSysSolPtr(nullptr),
      linSysResPtr(nullptr) {}

template <class ScalarType>
void CSysSolve<ScalarType>::ApplyGivens(ScalarType s, ScalarType c, ScalarType& h1, ScalarType& h2) const {
  ScalarType temp = c * h1 + s * h2;
  h2 = c * h2 - s * h1;
  h1 = temp;
}

template <class ScalarType>
void CSysSolve<ScalarType>::GenerateGivens(ScalarType& dx, ScalarType& dy, ScalarType& s, ScalarType& c) const {
  if ((dx == 0.0) && (dy == 0.0)) {
    c = 1.0;
    s = 0.0;
  } else if (fabs(dy) > fabs(dx)) {
    ScalarType tmp = dx / dy;
    dx = sqrt(1.0 + tmp * tmp);
    s = Sign(1.0 / dx, dy);
    c = tmp * s;
  } else if (fabs(dy) <= fabs(dx)) {
    ScalarType tmp = dy / dx;
    dy = sqrt(1.0 + tmp * tmp);
    c = Sign(1.0 / dy, dx);
    s = tmp * c;
  } else {
    // dx and/or dy must be invalid
    dx = 0.0;
    dy = 0.0;
    c = 1.0;
    s = 0.0;
  }
  dx = fabs(dx * dy);
  dy = 0.0;
}

template <class ScalarType>
void CSysSolve<ScalarType>::SolveReduced(int n, const su2matrix<ScalarType>& Hsbg, const su2vector<ScalarType>& rhs,
                                         su2vector<ScalarType>& x) const {
  // initialize...
  for (int i = 0; i < n; i++) x[i] = rhs[i];
  // ... and backsolve
  for (int i = n - 1; i >= 0; i--) {
    x[i] /= Hsbg(i, i);
    for (int j = i - 1; j >= 0; j--) {
      x[j] -= Hsbg(j, i) * x[i];
    }
  }
}

template <class ScalarType>
bool CSysSolve<ScalarType>::ModGramSchmidt(bool shared_hsbg, int i, su2matrix<ScalarType>& Hsbg,
                                           vector<CSysVector<ScalarType>>& valW) const {
  SU2_ZONE_SCOPED
  const auto thread = omp_get_thread_num();

  /*--- If Hsbg is shared by multiple threads calling this function, only one
   * thread can write into it. If Hsbg is private, all threads need to write. ---*/

  auto setHsbg = [&](int row, int col, const ScalarType& value) {
    if (!shared_hsbg || thread == 0) {
      Hsbg(row, col) = value;
    }
  };

  /*--- Classical Gram Schmidt twice is faster and at least as accurate
   * as Modified Gram Schmidt. ---*/

  /*--- ModGramSchmidt is always called in parallel, so LinearCombination never
   * needs to start its own parallel region here. ---*/
  const auto hI = CSysVector<ScalarType>::MultiDot(valW, i + 1, 1, valW, i + 1);
  LinearCombination(
      false, i + 1, valW, [&hI](int k) { return -hI(0, k); }, valW[i + 1], true);
  if (i < 5) {
    for (int k = 0; k < i + 1; k++) setHsbg(k, i, hI(0, k));
  } else {
    const auto& dhI = CSysVector<ScalarType>::MultiDot(valW, i + 1, 1, valW, i + 1);
    LinearCombination(
        false, i + 1, valW, [&dhI](int k) { return -dhI(0, k); }, valW[i + 1], true);
    for (int k = 0; k < i + 1; k++) setHsbg(k, i, hI(0, k) + dhI(0, k));
  }

  /*--- The norm of valW[i+1] is 0 or NaN: the input vector from mat_vec is
   * zero or contains NaN. Cannot proceed with orthogonalization. ---*/

  ScalarType nrm = valW[i + 1].norm();

  if (nrm <= 0.0 || nrm != nrm) {
    /*--- nrm is the result of a dot product, communications are implicitly handled. ---*/
    setHsbg(i + 1, i, ScalarType(0));
    return false;
  }

  /*--- Normalize the resulting vector. ---*/
  setHsbg(i + 1, i, nrm);
  valW[i + 1] /= nrm;

  return true;
}

template <class ScalarType>
void CSysSolve<ScalarType>::WriteHeader(const string& solver, ScalarType restol, ScalarType resinit) const {
  cout << "\n# " << solver << " residual history\n";
  cout << "# Residual tolerance target = " << restol << "\n";
  cout << "# Initial residual norm     = " << resinit << endl;
}

template <class ScalarType>
void CSysSolve<ScalarType>::WriteHistory(unsigned long iter, ScalarType res) const {
  cout << "     " << iter << "     " << res << endl;
}

template <class ScalarType>
void CSysSolve<ScalarType>::WriteFinalResidual(const string& solver, unsigned long iter, ScalarType res) const {
  cout << "# " << solver << " final (true) residual:\n";
  cout << "# Iteration = " << iter << ": |res|/|res0| = " << res << ".\n" << endl;
}

template <class ScalarType>
void CSysSolve<ScalarType>::WriteWarning(ScalarType res_calc, ScalarType res_true, ScalarType tol) const {
  cout << "# WARNING:\n";
  cout << "# true residual norm and calculated residual norm do not agree.\n";
  cout << "# true_res = " << res_true << ", calc_res = " << res_calc << ", tol = " << tol * 10 << ".\n";
  cout << "# true_res - calc_res = " << res_true - res_calc << endl;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::CGLinSolver(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                 const CMatrixVectorProduct<ScalarType>& mat_vec,
                                                 const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                 unsigned long m, ScalarType& valResidual, bool monitoring,
                                                 const CConfig* config) const {
  SU2_ZONE_SCOPED

  const bool masterRank = (SU2_MPI::GetRank() == MASTER_NODE);
  ScalarType normR = 0.0, norm0 = 0.0;
  unsigned long i = 0;

  /*--- Check the subspace size ---*/

  if (m < 1) {
    SU2_MPI::Error("Number of linear solver iterations must be greater than 0.", CURRENT_FUNCTION);
  }

  /*--- Allocate if not allocated yet, only one thread can
   *    do this since the working vectors are shared. ---*/

  if (!cgReady) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      auto nVar = b.GetNVar();
      auto nBlk = b.GetNBlk();
      auto nBlkDomain = b.GetNBlkDomain();

      aX.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      r.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      z.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      p.Initialize(nBlk, nBlkDomain, nVar, nullptr);

      cgReady = true;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Calculate the initial valResidual, compute norm, and check if system is already solved ---*/

  if (!xIsZero) {
    mat_vec(x, aX);
    r = b - aX;
  } else {
    r = b;
  }

  /*--- Only compute the residuals in full communication mode. ---*/

  if (config->GetCommLevel() == COMM_FULL) {
    norm0 = b.norm();
    normR = xIsZero ? norm0 : r.norm();

    /*--- Set the norm to the initial initial valResidual value ---*/

    if (tolType == LinearToleranceType::RELATIVE) norm0 = normR;

    if ((normR < tol * norm0) || (normR < eps)) {
      if (masterRank && (linSolMode != LinearSolverMode::MESH_DEFORM)) {
        SU2_OMP_MASTER
        cout << "CSysSolve::ConjugateGradient(): system solved by initial guess." << endl;
        END_SU2_OMP_MASTER
      }
      return 0;
    }

    /*--- Output header information including initial valResidual ---*/

    if (monitoring && masterRank) {
      SU2_OMP_MASTER {
        WriteHeader("CG", tol, normR);
        WriteHistory(i, normR / norm0);
      }
      END_SU2_OMP_MASTER
    }
  }

  precond(r, z);
  p = z;
  ScalarType rDotZ = r.dot(z);

  /*---  Loop over all search directions ---*/

  for (i = 0; i < m; i++) {
    /*--- Apply matrix to p to build Krylov subspace ---*/

    mat_vec(p, aX);

    /*--- Calculate step-length alpha ---*/

    ScalarType alpha = rDotZ / aX.dot(p);

    /*--- Update solution and valResidual: ---*/

    x += alpha * p;
    r -= alpha * aX;

    /*--- Only compute the residuals in full communication mode. ---*/

    if (config->GetCommLevel() == COMM_FULL) {
      /*--- Check if solution has converged, else output the relative valResidual if necessary ---*/

      normR = r.norm();
      if (normR < tol * norm0) break;
      if (((monitoring) && (masterRank)) && ((i + 1) % monitorFreq == 0)) {
        SU2_OMP_MASTER
        WriteHistory(i + 1, normR / norm0);
        END_SU2_OMP_MASTER
      }
    }

    precond(r, z);

    /*--- Calculate Gram-Schmidt coefficient, beta = (r_{i+1}, z_{i+1}) / (r_{i}, z_{i}) ---*/

    ScalarType beta = rDotZ;
    rDotZ = r.dot(z);
    beta = rDotZ / beta;

    /*--- Gram-Schmidt orthogonalization. ---*/

    p = beta * p + z;
  }

  /*--- Recalculate final valResidual (this should be optional) ---*/

  if ((monitoring) && (config->GetCommLevel() == COMM_FULL)) {
    if (masterRank) {
      SU2_OMP_MASTER
      WriteFinalResidual("CG", i, normR / norm0);
      END_SU2_OMP_MASTER
    }

    if (recomputeRes) {
      mat_vec(x, aX);
      r = b - aX;
      ScalarType trueRes = r.norm();

      if (fabs(trueRes - normR) > tol * 10.0) {
        if (masterRank) {
          SU2_OMP_MASTER
          WriteWarning(normR, trueRes, tol);
          END_SU2_OMP_MASTER
        }
      }
    }
  }

  valResidual = normR / norm0;
  return i;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::FGMRESLinSolver(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                     const CMatrixVectorProduct<ScalarType>& mat_vec,
                                                     const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                     unsigned long m, ScalarType& valResidual, bool monitoring,
                                                     const CConfig* config) const {
  SU2_ZONE_SCOPED

  const bool masterRank = (SU2_MPI::GetRank() == MASTER_NODE);
  const bool flexible = !precond.IsIdentity();
  /*--- If we call the solver outside of a parallel region, but the number of threads allows,
   * we still want to parallelize some of the expensive operations. ---*/
  const bool nestedParallel = !omp_in_parallel() && omp_get_max_threads() > 1 && !VecExpr::UseDeviceExpressions();

  /*---  Check the subspace size ---*/

  if (m < 1) {
    SU2_MPI::Error("Number of linear solver iterations must be greater than 0.", CURRENT_FUNCTION);
  }

  if (m > 1000) {
    SU2_MPI::Error("FGMRES subspace is too large (>1000).", CURRENT_FUNCTION);
  }

  /*--- Allocate if not allocated yet ---*/

  if (vBasis.size() <= m || (flexible && zBasis.size() <= m)) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      vBasis.resize(m + 1);
      for (auto& valW : vBasis) valW.Initialize(x.GetNBlk(), x.GetNBlkDomain(), x.GetNVar(), nullptr);
      if (flexible) {
        zBasis.resize(m + 1);
        for (auto& z : zBasis) z.Initialize(x.GetNBlk(), x.GetNBlkDomain(), x.GetNVar(), nullptr);
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Define various arrays. In parallel, each thread of each rank has and works
   on its own thread, since calculations on these arrays are based on dot products
   (reduced across all threads and ranks) all threads do the same computations. ---*/

  su2vector<ScalarType> g(m + 1), sn(m + 1), cs(m + 1), y(m);
  g = ScalarType(0);
  sn = ScalarType(0);
  cs = ScalarType(0);
  y = ScalarType(0);
  su2matrix<ScalarType> h(m + 1, m);
  h = ScalarType(0);

  /*--- Calculate the norm of the rhs vector. ---*/

  ScalarType norm0 = b.norm();

  /*--- Calculate the initial valResidual (actually the negative valResidual) and compute its norm. ---*/

  if (!xIsZero) {
    mat_vec(x, vBasis[0]);
    vBasis[0] -= b;
  } else {
    vBasis[0] = -b;
  }

  ScalarType beta = xIsZero ? norm0 : vBasis[0].norm();

  /*--- FGMRES shares V and Z with FGCRODR, reset deflation because we're breaking
   * relations between subspaces that FGCRODR relies on for recycling. ---*/

  SU2_OMP_MASTER
  ResetDeflation();
  END_SU2_OMP_MASTER

  /*--- Set the norm to the initial initial valResidual value ---*/

  if (tolType == LinearToleranceType::RELATIVE) norm0 = beta;

  if (beta < tol * norm0 || beta < eps) {
    /*--- System is already solved ---*/

    if (masterRank) {
      SU2_OMP_MASTER
      cout << "CSysSolve::FGMRES(): system solved by initial guess." << endl;
      END_SU2_OMP_MASTER
    }
    valResidual = beta;
    return 0;
  }

  /*--- Normalize valResidual to get w_{0} (the negative sign is because valW[0]
        holds the negative valResidual, as mentioned above). ---*/

  vBasis[0] /= -beta;

  /*--- Initialize the RHS of the reduced system ---*/

  g[0] = beta;

  /*--- Output header information including initial valResidual ---*/

  unsigned long i = 0;
  if (monitoring && masterRank) {
    SU2_OMP_MASTER {
      WriteHeader("FGMRES", tol, beta);
      WriteHistory(i, beta / norm0);
    }
    END_SU2_OMP_MASTER
  }

  /*---  Loop over all search directions ---*/

  for (i = 0; i < m; i++) {
    /*---  Check if solution has converged ---*/

    if (beta < tol * norm0) break;

    if (flexible) {
      /*---  Precondition the CSysVector v[i] and store result in z[i] ---*/

      precond(vBasis[i], zBasis[i]);

      /*---  Add to Krylov subspace ---*/

      mat_vec(zBasis[i], vBasis[i + 1]);
    } else {
      mat_vec(vBasis[i], vBasis[i + 1]);
    }

    /*---  Modified Gram-Schmidt orthogonalization ---*/

    bool orthogOk;
    if (nestedParallel) {
      /*--- "omp parallel if" does not work well here ---*/
      SU2_OMP_PARALLEL
      /*--- Atomic write into a shared variable to avoid sanitizer errors. ---*/
      SU2_OMP_ATOMIC_WRITE
      orthogOk = ModGramSchmidt(true, i, h, vBasis);
      END_SU2_OMP_PARALLEL
    } else {
      orthogOk = ModGramSchmidt(false, i, h, vBasis);
    }

    if (!orthogOk) {
      if (masterRank) {
        SU2_OMP_MASTER
        cout << "WARNING: FGMRES orthogonalization failed, linear solver diverged." << endl;
        END_SU2_OMP_MASTER
      }
      break;
    }

    /*---  Apply old Givens rotations to new column of the Hessenberg matrix then generate the
     new Givens rotation matrix and apply it to the last two elements of h[:][i] and g ---*/

    for (unsigned long k = 0; k < i; k++) ApplyGivens(sn[k], cs[k], h(k, i), h(k + 1, i));
    GenerateGivens(h(i, i), h(i + 1, i), sn[i], cs[i]);
    ApplyGivens(sn[i], cs[i], g[i], g[i + 1]);

    /*---  Set L2 norm of valResidual and check if solution has converged ---*/

    beta = fabs(g[i + 1]);

    /*---  Output the relative valResidual if necessary ---*/

    if (monitoring && masterRank && ((i + 1) % monitorFreq == 0)) {
      SU2_OMP_MASTER
      WriteHistory(i + 1, beta / norm0);
      END_SU2_OMP_MASTER
    }
  }

  /*---  Solve the least-squares system and update solution ---*/

  SolveReduced(i, h, g, y);

  const auto& basis = flexible ? zBasis : vBasis;

  LinearCombination(nestedParallel, i, basis, y, x, true);

  /*---  Recalculate final (neg.) valResidual (this should be optional) ---*/

  if (monitoring && config->GetCommLevel() == COMM_FULL) {
    if (masterRank) {
      SU2_OMP_MASTER
      WriteFinalResidual("FGMRES", i, beta / norm0);
      END_SU2_OMP_MASTER
    }

    if (recomputeRes) {
      mat_vec(x, vBasis[0]);
      vBasis[0] -= b;
      ScalarType res = vBasis[0].norm();

      if (fabs(res - beta) > tol * 10) {
        if (masterRank) {
          SU2_OMP_MASTER
          WriteWarning(beta, res, tol);
          END_SU2_OMP_MASTER
        }
      }
    }
  }

  valResidual = beta / norm0;
  return i;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::RFGMRESLinSolver(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                      const CMatrixVectorProduct<ScalarType>& mat_vec,
                                                      const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                      unsigned long maxIter, ScalarType& valResidual, bool monitoring,
                                                      const CConfig* config) const {
  const auto restartIter = config->GetLinearSolverRestartFrequency();

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    xIsZero = false;
    tolType = LinearToleranceType::ABSOLUTE;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  auto totalIter = 0ul;
  while (totalIter < maxIter) {
    /*--- Enforce a hard limit on total number of iterations ---*/
    auto iterLimit = min(restartIter, maxIter - totalIter);
    auto iter = FGMRESLinSolver(b, x, mat_vec, precond, tol, iterLimit, valResidual, monitoring, config);
    totalIter += iter;
    if (valResidual <= tol || iter < iterLimit) break;
  }
  return totalIter;
}

template <class ScalarType>
template <class Dummy>
unsigned long CSysSolve<ScalarType>::FGCRODRLinSolverImpl(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                          const CMatrixVectorProduct<ScalarType>& mat_vec,
                                                          const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                          unsigned long max_iter, ScalarType& valResidual,
                                                          bool monitoring, const CConfig* config, FgcrodrMode mode,
                                                          unsigned long custom_m) const {
  SU2_ZONE_SCOPED
  using EigenMatrix = Eigen::Matrix<ScalarType, Eigen::Dynamic, Eigen::Dynamic>;
  using EigenVector = Eigen::Matrix<ScalarType, Eigen::Dynamic, 1>;

  auto m = min(custom_m != 0 ? custom_m : config->GetLinearSolverRestartFrequency(), max_iter);
  const auto deflation = min(config->GetLinearSolverRestartDeflation(), m - 1);

  const bool flexible = !precond.IsIdentity();
  const bool sameMat = mode == FgcrodrMode::SAME_MAT;
  const bool masterRank = SU2_MPI::GetRank() == MASTER_NODE;
  /*--- If we call the solver outside of a parallel region, but the number of threads allows,
   * we still want to parallelize some of the expensive operations. ---*/
  const bool nestedParallel = !omp_in_parallel() && omp_get_max_threads() > 1 && !VecExpr::UseDeviceExpressions();

  /*--- Check the subspace size. ---*/

  if (m < 1) {
    SU2_MPI::Error("Number of linear solver restart iterations must be greater than 0.", CURRENT_FUNCTION);
  }
  if (m > 200) {
    SU2_MPI::Error("FGCRODR subspace is too large (> 200).", CURRENT_FUNCTION);
  }

  /*--- Allocate if not allocated yet. ---*/

  if (vBasis.size() < m + 1 || w.size() < deflation + 1) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      const auto nVar = b.GetNVar();
      const auto nBlk = b.GetNBlk();
      const auto nBlkDomain = b.GetNBlkDomain();

      r.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      vBasis.resize(m + 1);
      for (auto& v : vBasis) v.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      if (flexible) {
        zBasis.resize(m);
        for (auto& z : zBasis) z.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      }
      w.resize(deflation + 1);
      for (auto& valW : w) valW.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      t.resize(deflation + 1);
      for (auto& valT : t) valT.Initialize(nBlk, nBlkDomain, nVar, nullptr);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Hessenberg matrix. See FGMRES for parallelization notes. ---*/

  su2matrix<ScalarType> h(m + 1, m);
  EigenMatrix heigen(m + 1, m);

  /*--- Calculate the norm of the rhs vector. ---*/

  ScalarType norm0 = b.norm();

  /*--- Calculate the initial valResidual and compute its norm. ---*/

  if (!xIsZero) {
    mat_vec(x, t[0]);
    r = b - t[0];
  } else {
    r = b;
  }

  /*--- We don'valT store the part of W that is equal to V explicitly, W(:, k:m) = V(:, k:m). ---*/
  auto getW = [&](auto i) -> auto& { return i < k ? w[i] : vBasis[i]; };

  /*--- With an identity preconditioner Z = W. ---*/
  auto getZ = [&](auto i) -> auto& {
    if (flexible) return zBasis[i];
    return getW(i);
  };

  /*--- Rebuild Z, V, and W for the new matrix if necessary.
   * Q * valR2 = A * Z
   * V = Q = A * (Z * valR2^-1)
   * Such that the first part of the Arnoldi remains:
   * A * (Zk * valR2^-1) = Vk * I ---*/
  if (k > 0) {
    EigenMatrix valR2 = EigenMatrix::Zero(k, k);
    EigenVector vr = EigenVector::Zero(k);
    for (auto j = 0ul; j < k; ++j) {
      if (!sameMat) {
        /*--- When k = 0, Z = M(W), we could keep that property but it is not
         * critical and so we choose to save the cost of precond(W[j], Z[j]); ---*/
        mat_vec(getZ(j), vBasis[j]);

        for (auto i = 0ul; i < j; ++i) {
          valR2(i, j) = vBasis[i].dot(vBasis[j]);
          vBasis[j] -= valR2(i, j) * vBasis[i];
        }
        valR2(j, j) = vBasis[j].norm();
        vBasis[j] /= valR2(j, j);
      }
      /*--- Make r orthogonal to the rebuilt V so we can proceed with the usual Arnoldi process. ---*/
      vr(j) = r.dot(vBasis[j]);
    }
    LinearCombination(nestedParallel, k, vBasis, -vr, r, true);

    /*--- Apply valR2^-1 to Z and W and update x accordingly. R is uppper triangular,
     * so we loop backwards to compute the products in-place. ---*/
    if (!sameMat) {
      EigenMatrix invR = valR2.template triangularView<Eigen::Upper>().solve(EigenMatrix::Identity(k, k));
      for (auto j = k - 1;; --j) {
        for (auto* basis : {&w, &zBasis}) {
          auto reversed = [&](auto i) -> const auto& { return (*basis)[j - i]; };
          LinearCombination(
              nestedParallel, j + 1, reversed, [&](auto i) { return invR(j - i, j); }, (*basis)[j]);
          if (!flexible) break;  // skip Z.
        }
        if (j == 0) break;  // j is unsigned, avoid underflow.
      }
    }
    LinearCombination(nestedParallel, k, getZ, vr, x, true);
  }
  ScalarType rNorm = r.norm();
  auto iter = k;

  /*--- Set the norm to the initial initial valResidual value for relative tolerance. ---*/

  if (tolType == LinearToleranceType::RELATIVE) norm0 = rNorm;
  valResidual = rNorm / norm0;

  if (valResidual < tol || rNorm < eps) {
    /*--- The system is already solved. ---*/
    if (masterRank) {
      SU2_OMP_MASTER
      cout << "CSysSolve::FGCRODR(): system solved by initial guess." << endl;
      END_SU2_OMP_MASTER
    }
    return iter;
  }

  /*--- Output header information including initial valResidual. ---*/

  if (monitoring && masterRank) {
    SU2_OMP_MASTER {
      WriteHeader("FGCRODR", tol, rNorm);
      WriteHistory(iter, valResidual);
    }
    END_SU2_OMP_MASTER
  }

  while (iter < max_iter) {
    /*--- Initial direction. ---*/
    vBasis[k] = r / rNorm;

    /*--- Initialize the h matrix and RHS of the reduced system. ---*/
    h = ScalarType(0);
    heigen = EigenMatrix::Zero(m + 1, m);
    for (auto j = 0ul; j < k; ++j) {
      heigen(j, j) = h(j, j) = 1;
    }
    EigenVector c = EigenVector::Zero(m + 1), rls = EigenVector::Zero(m + 1), y;
    /*--- c = r_norm * e1 when k=0 is a special case of c = V' * r. ---*/
    c(k) = rNorm;

    /*--- Inner loop to build the generalized Arnoldi relation, AZ = VH. ---*/
    bool converged = false;
    for (auto j = k; j < m; ++j) {
      ++iter;
      if (flexible) {
        precond(vBasis[j], zBasis[j]);
        mat_vec(zBasis[j], vBasis[j + 1]);
      } else {
        mat_vec(vBasis[j], vBasis[j + 1]);
      }

      bool orthogOk;
      if (nestedParallel) {
        /*--- "omp parallel if" does not work well here ---*/
        SU2_OMP_PARALLEL
        /*--- Atomic write into a shared variable to avoid sanitizer errors. ---*/
        SU2_OMP_ATOMIC_WRITE
        orthogOk = ModGramSchmidt(true, j, h, vBasis);
        END_SU2_OMP_PARALLEL
      } else {
        orthogOk = ModGramSchmidt(false, j, h, vBasis);
      }

      if (!orthogOk) {
        if (masterRank) {
          SU2_OMP_MASTER
          cout << "WARNING: FGCRODR orthogonalization failed, linear solver diverged." << endl;
          END_SU2_OMP_MASTER
        }
        converged = true; /*--- Force exit from inner and outer loops. ---*/
        m = j;            /*--- Only use iterations that completed successfully. ---*/
        break;
      }

      /*--- Solve the reduced system. We do not use Given's rotations to factor h in place
       * because we need the Arnoldi relation to hold to compute the Ritz values. ---*/
      const auto mj = j + 1;
      auto hj = heigen.leftCols(mj);

      for (auto i = 0ul; i <= mj; ++i) {
        hj(i, j) = h(i, j);
      }
      y = hj.colPivHouseholderQr().solve(c);

      /*--- Residual of the least squares problem, its norm is equivalent to ||b - Ax||. ---*/
      rls = c - hj * y;
      rNorm = rls.norm();

      valResidual = rNorm / norm0;

      if (monitoring && masterRank) {
        SU2_OMP_MASTER
        WriteHistory(iter, valResidual);
        END_SU2_OMP_MASTER
      }
      if ((iter >= max_iter || valResidual < tol) && j >= deflation) {
        /*--- Adjust m if we stop early. ---*/
        converged = true;
        m = mj;
        break;
      }
    }

    /*--- Update the solution and valResidual. The latter is only required if we restart. ---*/

    LinearCombination(nestedParallel, m, getZ, y, x, true);
    if (!converged) LinearCombination(nestedParallel, m + 1, vBasis, rls, r);

    /*--- Update deflation vectors. ---*/

    if (deflation == 0) {
      if (converged) break;
      continue;
    }

    /*--- Compute Ritz values and keep the ones with the smallest real part. ---*/

    EigenMatrix VW = EigenMatrix::Identity(m + 1, m);
    {
      /*--- Part of VW known from previous cycle. See notes near the end of the outer loop. ---*/
      if (sameMat && k > 0) VW.topLeftCorner(k, k) = vkWk;

      /*--- Rest of VW. Either V[k] * Wk or the entire V * Wk depending on the mode.
       * When the matrix stays constant, V[k+1:m+1] are orthogonal to Wk, but when it changes,
       * we need to compute that part of the product. Since m >> k, there is less benefit in
       * avoiding the cost of V[0:k] * Wk and we opt to make the code a little simpler. ---*/
      const su2matrix<ScalarType>* vWk = nullptr;
      const auto i0 = sameMat ? k : 0;
      const auto n = sameMat ? 1 : m + 1;
      if (nestedParallel) {
        SU2_OMP_PARALLEL
        /*--- Atomic write into a shared variable to avoid sanitizer errors. ---*/
        SU2_OMP_ATOMIC_WRITE
        vWk = &CSysVector<ScalarType>::MultiDot(vBasis, i0, n, w, k);
        END_SU2_OMP_PARALLEL
      } else {
        vWk = &CSysVector<ScalarType>::MultiDot(vBasis, i0, n, w, k);
      }
      for (auto i = 0ul; i < n; ++i) {
        for (auto j = 0ul; j < k; ++j) {
          VW(i0 + i, j) = (*vWk)(i, j);
        }
      }
    }

    auto ritzValues = [&]() {
      SU2_ZONE_SCOPED_N("RitzValues")
      ritzFailed = false;
      const auto hm = heigen.topLeftCorner(m + 1, m);
      EigenMatrix htvw = hm.transpose() * VW;

      /*--- If the "B" matrix in the generalized eigenvalue problem is not invertible we reset. ---*/
      if (Eigen::ColPivHouseholderQR<EigenMatrix> qr(htvw); !qr.isInvertible()) {
        if (masterRank) cout << "WARNING: (VH)^T W in FGCRODR is not invertible.\n";
        ResetDeflation();
        ritzFailed = true;
        return;
      }
      EigenMatrix hth = hm.transpose() * hm;
      Eigen::GeneralizedEigenSolver<EigenMatrix> ges(hth, htvw);
      const auto& lambda = ges.eigenvalues();

      std::vector<int> order(m);
      std::iota(order.begin(), order.end(), 0);
      std::sort(order.begin(), order.end(),
                [&lambda](int i, int j) { return fabs(std::real(lambda(i))) < fabs(std::real(lambda(j))); });

      EigenMatrix valP(m, deflation + 1);
      kNew = 0;
      for (auto i = 0ul; i < m; ++i) {
        const auto j = order[i];

        /*--- Skip conjugate pairs because we split complex vectors into real and imag. ---*/
        if (i > 0 && abs(lambda(j) - std::conj(lambda(order[i - 1]))) / abs(lambda(j)) < 1e-3) {
          continue;
        }
        if (monitoring && masterRank && config->GetCommLevel() == COMM_FULL) {
          cout << "     FGCRODR Ritz value #" << i << ": " << lambda(j) << "\n";
        }
        valP.col(kNew++) = ges.eigenvectors().col(j).real();

        if (fabs(std::imag(lambda(j))) > 1e-2 * fabs(std::real(lambda(j)))) {
          valP.col(kNew++) = ges.eigenvectors().col(j).imag();
        }
        if (kNew >= deflation) break;
      }
      valP.conservativeResize(m, kNew);

      /*--- Modify the Krylov basis vectors using valP.
       * A Z valP = V h valP <=> A Z valP = V Q valR2 <=> A Z valP valR2^-1 = V Q <=> A Zk = Vk.
       * W is updated the same way as Z since Z = M(W). ---*/

      EigenMatrix hp = hm * valP;
      Eigen::HouseholderQR<EigenMatrix> qr(hp);
      q = qr.householderQ() * EigenMatrix::Identity(m + 1, kNew);
      auto valR2 = qr.matrixQR().topRows(kNew).template triangularView<Eigen::Upper>();

      pinvR = valP * valR2.solve(EigenMatrix::Identity(kNew, kNew));
    };
    SU2_OMP_SAFE_GLOBAL_ACCESS(ritzValues();)
    if (ritzFailed) {
      if (converged) break;
      continue;
    }

    auto modify = [&](const EigenMatrix& mod, const auto& basis) {
      for (auto j = 0ul; j < kNew; ++j) {
        LinearCombination(nestedParallel, mod.rows(), basis, mod.col(j), t[j]);
      }
    };
    modify(pinvR, getW);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      /*--- Apply the V and W modifications to the left and right of the current VW, respectively. ---*/
      if (sameMat) vkWk.noalias() = q.transpose() * (VW * pinvR);

      /*--- T and W are the same size, so we can swap them. ---*/
      std::swap(t, w);
      k = kNew;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    /*--- For other basis we need to swap vectors one by one. ---*/
    auto update = [&](auto& basis) {
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        for (auto j = 0ul; j < kNew; ++j) t[j].swap(basis[j]);
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    };

    if (flexible) {
      modify(pinvR, zBasis);
      update(zBasis);
    }

    /*--- Update V only if necessary. ---*/
    if (!converged || sameMat) {
      modify(q, vBasis);
      update(vBasis);
    }
    if (converged) break;
  }

  /*--- Recalculate final (neg.) valResidual (this should be optional). ---*/

  if (monitoring && config->GetCommLevel() == COMM_FULL) {
    if (masterRank) {
      SU2_OMP_MASTER
      WriteFinalResidual("FGCRODR", iter, valResidual);
      END_SU2_OMP_MASTER
    }
    if (recomputeRes) {
      mat_vec(x, t[0]);
      t[0] -= b;
      ScalarType res = t[0].norm();

      if (fabs(res - rNorm) > tol * 10) {
        if (masterRank) {
          SU2_OMP_MASTER
          WriteWarning(rNorm, res, tol);
          END_SU2_OMP_MASTER
        }
      }
    }
  }
  return iter;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::FGCRODRLinSolver(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                      const CMatrixVectorProduct<ScalarType>& matVec,
                                                      const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                      unsigned long maxIter, ScalarType& valResidual, bool monitoring,
                                                      const CConfig* config, [[maybe_unused]] FgcrodrMode mode,
                                                      [[maybe_unused]] unsigned long custom_m) const {
  if constexpr (std::is_same_v<ScalarType, float> || std::is_same_v<ScalarType, double>) {
    return FGCRODRLinSolverImpl<>(b, x, matVec, precond, tol, maxIter, valResidual, monitoring, config, mode, custom_m);
  } else {
    return RFGMRESLinSolver(b, x, matVec, precond, tol, maxIter, valResidual, monitoring, config);
  }
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::BCGSTABLinSolver(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                      const CMatrixVectorProduct<ScalarType>& mat_vec,
                                                      const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                      unsigned long m, ScalarType& valResidual, bool monitoring,
                                                      const CConfig* config) const {
  SU2_ZONE_SCOPED

  const bool masterRank = (SU2_MPI::GetRank() == MASTER_NODE);
  ScalarType normR = 0.0, norm0 = 0.0;
  unsigned long i = 0;

  /*--- Check the subspace size ---*/

  if (m < 1) {
    SU2_MPI::Error("Number of linear solver iterations must be greater than 0.", CURRENT_FUNCTION);
  }

  /*--- Allocate if not allocated yet ---*/

  if (!bcgReady) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      auto nVar = b.GetNVar();
      auto nBlk = b.GetNBlk();
      auto nBlkDomain = b.GetNBlkDomain();

      aX.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      r0.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      r.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      p.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      v.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      z.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      if (config->GetCommLevel() == COMM_FULL) xBest.Initialize(nBlk, nBlkDomain, nVar, nullptr);

      bcgReady = true;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Calculate the initial valResidual, compute norm, and check if system is already solved ---*/

  if (!xIsZero) {
    mat_vec(x, aX);
    r = b - aX;
  } else {
    r = b;
  }

  /*--- Only compute the residuals in full communication mode. ---*/

  if (config->GetCommLevel() == COMM_FULL) {
    norm0 = b.norm();
    normR = xIsZero ? norm0 : r.norm();

    /*--- Set the norm to the initial initial valResidual value ---*/

    if (tolType == LinearToleranceType::RELATIVE) norm0 = normR;

    if ((normR < tol * norm0) || (normR < eps)) {
      if (masterRank) {
        SU2_OMP_MASTER
        cout << "CSysSolve::BCGSTAB(): system solved by initial guess." << endl;
        END_SU2_OMP_MASTER
      }
      return 0;
    }

    /*--- Output header information including initial valResidual ---*/

    if ((monitoring) && (masterRank)) {
      SU2_OMP_MASTER {
        WriteHeader("BCGSTAB", tol, normR);
        WriteHistory(i, normR / norm0);
      }
      END_SU2_OMP_MASTER
    }
  }

  /*--- Initialization ---*/

  ScalarType alpha = 1.0, omega = 1.0, rho = 1.0, rhoPrime = 1.0;
  ScalarType normBest = normR;
  if (config->GetCommLevel() == COMM_FULL) xBest = x;
  p = ScalarType(0.0);
  v = ScalarType(0.0);
  r0 = r;

  /*--- Loop over all search directions ---*/

  for (i = 0; i < m; i++) {
    /*--- Compute rhoPrime ---*/

    rhoPrime = rho;

    /*--- Compute rho_i ---*/

    rho = r.dot(r0);

    /*--- Compute beta ---*/

    ScalarType beta = (rho / rhoPrime) * (alpha / omega);

    /*--- Update p ---*/

    p = beta * (p - omega * v) + r;

    /*--- Preconditioning step ---*/

    precond(p, z);
    mat_vec(z, v);

    /*--- Calculate step-length alpha ---*/

    ScalarType r0V = r0.dot(v);
    alpha = rho / r0V;

    /*--- Update solution and valResidual ---*/

    x += alpha * z;
    r -= alpha * v;

    /*--- Preconditioning step ---*/

    precond(r, z);
    mat_vec(z, aX);

    /*--- Calculate step-length omega, avoid division by 0. ---*/

    omega = aX.squaredNorm();
    if (omega == ScalarType(0)) break;
    omega = aX.dot(r) / omega;

    /*--- Update solution and valResidual ---*/

    x += omega * z;
    r -= omega * aX;

    /*--- Only compute the residuals in full communication mode. ---*/

    if (config->GetCommLevel() == COMM_FULL) {
      /*--- Check if solution has converged, else output the relative valResidual if necessary ---*/

      normR = r.norm();
      if (normR < normBest) {
        normBest = normR;
        xBest = x;
      }
      if (normR < tol * norm0) break;
      if (((monitoring) && (masterRank)) && ((i + 1) % monitorFreq == 0)) {
        SU2_OMP_MASTER
        WriteHistory(i + 1, normR / norm0);
        END_SU2_OMP_MASTER
      }
    }
  }

  /*--- BCGSTAB does not reduce the valResidual monotonically, return the best iterate. ---*/

  if ((config->GetCommLevel() == COMM_FULL) && (normR > normBest)) {
    x = xBest;
    normR = normBest;
  }

  /*--- Recalculate final valResidual (this should be optional) ---*/

  if ((monitoring) && (config->GetCommLevel() == COMM_FULL)) {
    if (masterRank) {
      SU2_OMP_MASTER
      WriteFinalResidual("BCGSTAB", i, normR / norm0);
      END_SU2_OMP_MASTER
    }

    if (recomputeRes) {
      mat_vec(x, aX);
      r = b - aX;
      ScalarType trueRes = r.norm();

      if ((fabs(trueRes - normR) > tol * 10.0) && (masterRank)) {
        SU2_OMP_MASTER
        WriteWarning(normR, trueRes, tol);
        END_SU2_OMP_MASTER
      }
    }
  }

  valResidual = normR / norm0;
  return i;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::SmootherLinSolver(const CSysVector<ScalarType>& b, CSysVector<ScalarType>& x,
                                                       const CMatrixVectorProduct<ScalarType>& mat_vec,
                                                       const CPreconditioner<ScalarType>& precond, ScalarType tol,
                                                       unsigned long m, ScalarType& valResidual, bool monitoring,
                                                       const CConfig* config) const {
  SU2_ZONE_SCOPED

  const bool masterRank = (SU2_MPI::GetRank() == MASTER_NODE);
  const bool fixIterMode = tol < eps;
  ScalarType normR = 0.0, norm0 = 0.0;
  unsigned long i = 0;

  /*--- Relaxation factor, see comments inside the loop over the smoothing iterations. ---*/
  const ScalarType omega = SU2_TYPE::GetValue(config->GetLinearSolverSmootherRelaxation());

  if (m < 1) {
    SU2_MPI::Error("Number of linear solver iterations must be greater than 0.", CURRENT_FUNCTION);
  }

  /*--- Allocate vectors for valResidual (r), solution increment (z), and matrix-vector
   product (A_x), for the latter two this is done only on the first call to the method. ---*/

  if (!smoothReady) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      auto nVar = b.GetNVar();
      auto nBlk = b.GetNBlk();
      auto nBlkDomain = b.GetNBlkDomain();

      aX.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      r.Initialize(nBlk, nBlkDomain, nVar, nullptr);
      z.Initialize(nBlk, nBlkDomain, nVar, nullptr);

      smoothReady = true;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Compute the initial valResidual and check if the system is already solved (if in COMM_FULL mode). ---*/

  if (!xIsZero) {
    mat_vec(x, aX);
    r = b - aX;
  } else {
    r = b;
  }

  /*--- Only compute the residuals in full communication mode. ---*/

  if (config->GetCommLevel() == COMM_FULL) {
    norm0 = b.norm();
    normR = xIsZero ? norm0 : r.norm();

    /*--- Set the norm to the initial initial valResidual value ---*/

    if (tolType == LinearToleranceType::RELATIVE) norm0 = normR;

    if ((normR < tol * norm0) || (normR < eps)) {
      if (masterRank) {
        SU2_OMP_MASTER
        cout << "CSysSolve::Smoother_LinSolver(): system solved by initial guess." << endl;
        END_SU2_OMP_MASTER
      }
      return 0;
    }

    /*--- Output header information including initial valResidual. ---*/

    if ((monitoring) && (masterRank)) {
      SU2_OMP_MASTER {
        WriteHeader("Smoother", tol, normR);
        WriteHistory(i, normR / norm0);
      }
      END_SU2_OMP_MASTER
    }
  }

  /*--- Smoothing Iterations ---*/

  for (i = 0; i < m; i++) {
    /*--- Compute the solution increment (z), or "search" direction, by applying
     the preconditioner to the valResidual, i.e. z = M^{-1} * r. ---*/

    precond(r, z);

    /*--- The increment will be added to the solution (with relaxation omega)
     to update the valResidual, needed to compute the next increment, we get the
     product of the matrix with the direction (into A_x) and subtract from the
     current valResidual, the system is linear so this saves some computation
     compared to re-evaluating r = b-A*x. ---*/

    if (!fixIterMode || i != m - 1) {
      mat_vec(z, aX);
    }

    /*--- Update solution and valResidual with relaxation omega. Mathematically this
     is a modified Richardson iteration for the left-preconditioned system
     M^{-1}(b-A*x) which converges if ||I-w*M^{-1}*A|| < 1. Combining this method
     with a Gauss-Seidel preconditioner and w>1 is NOT equivalent to SOR. ---*/

    x += omega * z;
    if (!fixIterMode || i != m - 1) {
      r -= omega * aX;
    }

    /*--- Only compute the residuals in full communication mode. ---*/
    /*--- Check if solution has converged, else output the relative valResidual if necessary. ---*/

    if (!fixIterMode && config->GetCommLevel() == COMM_FULL) {
      normR = r.norm();
      if (normR < tol * norm0) break;
      if (((monitoring) && (masterRank)) && ((i + 1) % monitorFreq == 0)) {
        SU2_OMP_MASTER
        WriteHistory(i + 1, normR / norm0);
        END_SU2_OMP_MASTER
      }
    }
  }

  if (fixIterMode) normR = r.norm();

  if ((monitoring) && (masterRank) && (config->GetCommLevel() == COMM_FULL)) {
    SU2_OMP_MASTER
    WriteFinalResidual("Smoother", i, normR / norm0);
    END_SU2_OMP_MASTER
  }

  valResidual = normR / norm0;
  return i;
}

template <class ScalarType>
bool CSysSolve<ScalarType>::SetupInnerSolver(unsigned short kind_solver, const CConfig* config) {
  bool flexible = false;
  switch (kind_solver) {
    case FGMRES:
    case FGCRODR:
    case RESTARTED_FGMRES:
    case SMOOTHER:
      flexible = true;
      break;
    default:
      flexible = false;
  }
  const bool isLinear = config->GetKindLinearSolverInner() == LinearSolverInner::SMOOTHER;

  if (config->GetKindLinearSolverInner() != LinearSolverInner::NONE && (flexible || isLinear)) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    if (!innerSolver) {
      innerSolver = std::make_unique<CSysSolve<ScalarType>>(LinearSolverMode::STANDARD);
      innerSolver->SetxIsZero(true);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
    return true;
  }
  return false;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::Solve(CSysMatrix<ScalarType>& Jacobian, const CSysVector<su2double>& LinSysRes,
                                           CSysVector<su2double>& LinSysSol, CGeometry* geometry,
                                           const CConfig* config) {
  SU2_ZONE_SCOPED
  /*---
   A word about the templated types. It is assumed that the valResidual and solution vectors are always of su2doubles,
   meaning that they are active in the discrete adjoint. The same assumption is made in SetExternalSolve.
   When the Jacobian is passive (and therefore not compatible with the vectors) we go through the "HandleTemporaries"
   mechanisms. Note that CG, BCGSTAB, and FGMRES, all expect the vector to be compatible with the Product and
   Preconditioner (and therefore with the Matrix). Likewise for Solve_b (which is used by CSysSolve_b).
   There are no provisions here for active Matrix and passive Vectors as that makes no sense since we only handle the
   derivatives of the valResidual in CSysSolve_b.
  ---*/

  unsigned short KindSolver, KindPrecond;
  unsigned long MaxIter;
  ScalarType SolverTol;
  bool screenOutput;

  switch (linSolMode) {
    /*--- Mesh Deformation mode ---*/
    case LinearSolverMode::MESH_DEFORM: {
      KindSolver = config->GetKindDeformLinearSolver();
      KindPrecond = config->GetKindDeformLinearSolverPrec();
      MaxIter = config->GetDeformLinearSolverIter();
      SolverTol = SU2_TYPE::GetValue(config->GetDeformLinearSolverError());
      screenOutput = config->GetDeformOutput();
      break;
    }

    /*--- Gradient Smoothing mode ---*/
    case LinearSolverMode::GRADIENT_MODE: {
      KindSolver = config->GetKindGradLinearSolver();
      KindPrecond = config->GetKindGradLinearSolverPrec();
      MaxIter = config->GetGradLinearSolverIter();
      SolverTol = SU2_TYPE::GetValue(config->GetGradLinearSolverError());
      screenOutput = true;
      break;
    }

    /*--- Poisson solver mode ---*/
    case LinearSolverMode::POISSON: {
      KindSolver = config->GetKindPoissonLinearSolver();
      KindPrecond = config->GetKindPoissonLinearSolverPrec();
      MaxIter = config->GetPoissonLinearSolverIter();
      SolverTol = SU2_TYPE::GetValue(config->GetPoissonLinearSolverError());
      screenOutput = false;
      break;
    }

    /*--- Normal mode assumes that 'lin_sol_mode==LINEAR_SOLVER_MODE::STANDARD',
     * but does not enforce it to avoid compiler warning.  ---*/
    default: {
      KindSolver = config->GetKindLinearSolver();
      KindPrecond = config->GetKindLinearSolverPrec();
      MaxIter = config->GetLinearSolverIter();
      SolverTol = SU2_TYPE::GetValue(config->GetLinearSolverError());
      screenOutput = false;
      break;
    }
  }

  const bool nested = SetupInnerSolver(KindSolver, config);

  /*--- Stop the recording for the linear solver ---*/
  bool TapeActive = NO;

  if (config->GetDiscreteAdjoint()) {
#ifdef CODI_REVERSE_TYPE

    TapeActive = AD::TapeActive();

    /*--- Declare external function inputs, outputs, and data ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      AD::SetExtFuncIn(&LinSysRes[0], LinSysRes.GetLocSize());
      AD::SetExtFuncOut(&LinSysSol[0], LinSysSol.GetLocSize());
      AD::funcHelper.addUserData(&linSysResTmp);
      AD::funcHelper.addUserData(&linSysSolTmp);
      AD::funcHelper.addUserData(&Jacobian);
      AD::funcHelper.addUserData(geometry);
      AD::funcHelper.addUserData(config);
      AD::funcHelper.addUserData(this);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
#endif
  }

  unsigned long IterLinSol = 0;

  /*--- Declaration of the external function ---*/
  auto externalFunction = [&]() {
    /*--- Create matrix-vector product, preconditioner, and solve the linear system ---*/

    HandleTemporariesIn(LinSysRes, LinSysSol, config->GetCUDA());

    auto mat_vec = CSysMatrixVectorProduct<ScalarType>(Jacobian, geometry, config);

    /*--- Build preconditioner. ---*/

    const auto kindPrec = static_cast<EnumLinearSolverPrec>(KindPrecond);
    auto* normal_prec = CPreconditioner<ScalarType>::Create(kindPrec, Jacobian, geometry, config);
    normal_prec->Build();

    CPreconditioner<ScalarType>* nestedPrec = nullptr;
    if (nested) {
      auto f = [&](const CSysVector<ScalarType>& u, CSysVector<ScalarType>& v) {
        /*--- Initialize to 0 to be safe. ---*/
        v = ScalarType{};
        ScalarType res{};
        /*--- Handle other types here if desired but do not call Solve because
         * that will create issues with the AD external function. ---*/
        if (config->GetKindLinearSolverInner() == LinearSolverInner::BCGSTAB) {
          innerSolver->BCGSTABLinSolver(u, v, mat_vec, *normal_prec, sqrt(SolverTol), MaxIter, res, false, config);
        } else {
          const auto smoothIter = static_cast<unsigned long>(std::round(fmax(2, sqrt(MaxIter))));
          innerSolver->SmootherLinSolver(u, v, mat_vec, *normal_prec, 0, smoothIter, res, false, config);
        }
      };
      nestedPrec = new CAbstractPreconditioner<ScalarType>(f);
    }
    const auto* precond = nested ? nestedPrec : normal_prec;

    /*--- Solve system. ---*/

    ScalarType valResidual = 0.0;

    switch (KindSolver) {
      case BCGSTAB:
        IterLinSol = BCGSTABLinSolver(*linSysResPtr, *linSysSolPtr, mat_vec, *precond, SolverTol, MaxIter, valResidual,
                                      screenOutput, config);
        break;
      case FGMRES:
        IterLinSol = FGMRESLinSolver(*linSysResPtr, *linSysSolPtr, mat_vec, *precond, SolverTol, MaxIter, valResidual,
                                     screenOutput, config);
        break;
      case FGCRODR:
        IterLinSol = FGCRODRLinSolver(*linSysResPtr, *linSysSolPtr, mat_vec, *precond, SolverTol, MaxIter, valResidual,
                                      screenOutput, config);
        break;
      case RESTARTED_FGMRES:
        IterLinSol = RFGMRESLinSolver(*linSysResPtr, *linSysSolPtr, mat_vec, *precond, SolverTol, MaxIter, valResidual,
                                      screenOutput, config);
        break;
      case CONJUGATE_GRADIENT:
        IterLinSol = CGLinSolver(*linSysResPtr, *linSysSolPtr, mat_vec, *precond, SolverTol, MaxIter, valResidual,
                                 screenOutput, config);
        break;
      case SMOOTHER:
        IterLinSol = SmootherLinSolver(*linSysResPtr, *linSysSolPtr, mat_vec, *precond, SolverTol, MaxIter, valResidual,
                                       screenOutput, config);
        break;
      case PASTIX_LDLT:
      case PASTIX_LU:
        Jacobian.BuildPastixPreconditioner(geometry, config, KindSolver);
        Jacobian.ComputePastixPreconditioner(*linSysResPtr, *linSysSolPtr, geometry, config);
        IterLinSol = 1;
        valResidual = 1e-20;
        break;
      default:
        SU2_MPI::Error("Unknown type of linear solver.", CURRENT_FUNCTION);
    }

    SU2_OMP_MASTER {
      residual = valResidual;
      iterations = IterLinSol;
    }
    END_SU2_OMP_MASTER

    HandleTemporariesOut(LinSysSol, config->GetCUDA());

    delete normal_prec;
    delete nestedPrec;

    if (TapeActive) {
      /*--- To keep the behavior of SU2_DOT, but not strictly required since jacobian is symmetric(?). ---*/
      const bool requiresTranspose =
          ((linSolMode != LinearSolverMode::MESH_DEFORM) || (config->GetKindSU2() == Su2Component::SU2_DOT));

      if (linSolMode == LinearSolverMode::MESH_DEFORM)
        KindPrecond = config->GetKindDeformLinearSolverPrec();
      else if (linSolMode == LinearSolverMode::GRADIENT_MODE)
        KindPrecond = config->GetKindGradLinearSolverPrec();
      else
        KindPrecond = config->GetKindDiscAdjLinearPrec();

      /*--- Build preconditioner for the transposed Jacobian ---*/

      if (requiresTranspose) Jacobian.TransposeInPlace();

      switch (KindPrecond) {
        case ILU:
          if (requiresTranspose) Jacobian.BuildILUPreconditioner();
          break;
        case JACOBI:
        case LINELET:
        case Q_JACOBI:
          /*--- BuildJacobiPreconditioner() quantizes the diagonal itself when needed. ---*/
          if (requiresTranspose) Jacobian.BuildJacobiPreconditioner();
          break;
        case LU_SGS:
        case Q_LU_SGS:
          /*--- Nothing to build on the host, but the device keeps the inverted diagonal blocks
           * and those have to follow the transpose (no-op without CUDA). Transpose path not
           * supported for Q_LU_SGS, see CSysMatrix::Initialize. ---*/
          if (requiresTranspose) Jacobian.BuildLUSGSPreconditioner();
          break;
        case PASTIX_ILU:
        case PASTIX_LU_P:
        case PASTIX_LDLT_P:
          /*--- It was already built. ---*/
          break;
        default:
          SU2_MPI::Error("The specified preconditioner is not yet implemented for the discrete adjoint method.",
                         CURRENT_FUNCTION);
          break;
      }
    }
  }; /*--- Finish declaration of the external function ---*/

#ifdef CODI_REVERSE_TYPE
  /*--- Call the external function with appropriate AD handling ---*/
  AD::funcHelper.callPrimalFuncWithADType(externalFunction);

  AD::funcHelper.addToTape(CSysSolveB<ScalarType>::SolveB);
#else
  /*--- Without reverse AD, call the external function directly ---*/
  externalFunction();
#endif

  return IterLinSol;
}

template <class ScalarType>
unsigned long CSysSolve<ScalarType>::SolveB(CSysMatrix<ScalarType>& Jacobian, const CSysVector<ScalarType>& LinSysRes,
                                            CSysVector<ScalarType>& LinSysSol, CGeometry* geometry,
                                            const CConfig* config, const bool directCall) {
  SU2_ZONE_SCOPED

  unsigned short kindSolver, kindPrecond;
  unsigned long MaxIter, iterLinSol = 0;
  ScalarType solverTol;
  bool screenOutput;

  switch (linSolMode) {
    /*--- Mesh Deformation mode ---*/
    case LinearSolverMode::MESH_DEFORM: {
      kindSolver = config->GetKindDeformLinearSolver();
      kindPrecond = config->GetKindDeformLinearSolverPrec();
      MaxIter = config->GetDeformLinearSolverIter();
      solverTol = SU2_TYPE::GetValue(config->GetDeformLinearSolverError());
      screenOutput = config->GetDeformOutput();
      break;
    }

    /*--- Gradient Smoothing mode ---*/
    case LinearSolverMode::GRADIENT_MODE: {
      kindSolver = config->GetKindGradLinearSolver();
      kindPrecond = config->GetKindGradLinearSolverPrec();
      MaxIter = config->GetGradLinearSolverIter();
      solverTol = SU2_TYPE::GetValue(config->GetGradLinearSolverError());
      screenOutput = true;
      break;
    }

    /*--- Poisson solver mode ---*/
    case LinearSolverMode::POISSON: {
      kindSolver = config->GetKindPoissonLinearSolver();
      kindPrecond = config->GetKindPoissonLinearSolverPrec();
      MaxIter = config->GetPoissonLinearSolverIter();
      solverTol = SU2_TYPE::GetValue(config->GetPoissonLinearSolverError());
      screenOutput = false;
      break;
    }

    /*--- Normal mode assumes that 'lin_sol_mode==LINEAR_SOLVER_MODE::STANDARD',
     * but does not enforce it to avoid compiler warning. ---*/
    default: {
      kindSolver = config->GetKindLinearSolver();
      kindPrecond = config->GetKindLinearSolverPrec();
      MaxIter = config->GetLinearSolverIter();
      solverTol = SU2_TYPE::GetValue(config->GetLinearSolverError());
      screenOutput = false;
      break;
    }
  }

  const bool nested = SetupInnerSolver(kindSolver, config);

  /*--- Set up preconditioner and matrix-vector product ---*/

  auto mat_vec = CSysMatrixVectorProduct<ScalarType>(Jacobian, geometry, config);

  const auto kindPrec = static_cast<EnumLinearSolverPrec>(kindPrecond);
  auto* normal_prec = CPreconditioner<ScalarType>::Create(kindPrec, Jacobian, geometry, config);

  /*--- If there was no call to solve first the preconditioner needs to be built here. ---*/
  if (directCall) {
    Jacobian.TransposeInPlace();
    normal_prec->Build();
  }

  /*--- The vectors are already of the solver type here, but they still have to cross the
   * bus: the matrix and preconditioner operations dispatch to the device on their own. ---*/
  HandleTemporariesIn(LinSysRes, LinSysSol, config->GetCUDA());

  CPreconditioner<ScalarType>* nestedPrec = nullptr;
  if (nested) {
    auto f = [&](const CSysVector<ScalarType>& u, CSysVector<ScalarType>& v) {
      /*--- See "Solve". ---*/
      v = ScalarType{};
      ScalarType res{};
      if (config->GetKindLinearSolverInner() == LinearSolverInner::BCGSTAB) {
        innerSolver->BCGSTABLinSolver(u, v, mat_vec, *normal_prec, sqrt(solverTol), MaxIter, res, false, config);
      } else {
        const auto smoothIter = static_cast<unsigned long>(std::round(fmax(2, sqrt(MaxIter))));
        innerSolver->SmootherLinSolver(u, v, mat_vec, *normal_prec, 0, smoothIter, res, false, config);
      }
    };
    nestedPrec = new CAbstractPreconditioner<ScalarType>(f);
  }
  const auto* precond = nested ? nestedPrec : normal_prec;

  /*--- Solve the system ---*/

  /*--- Local variable to prevent all threads from writing to a shared location (this->Residual). ---*/
  ScalarType valResidual = 0.0;

  switch (kindSolver) {
    case FGMRES:
      iterLinSol = FGMRESLinSolver(LinSysRes, LinSysSol, mat_vec, *precond, solverTol, MaxIter, valResidual,
                                   screenOutput, config);
      break;
    case FGCRODR:
      iterLinSol = FGCRODRLinSolver(LinSysRes, LinSysSol, mat_vec, *precond, solverTol, MaxIter, valResidual,
                                    screenOutput, config);
      break;
    case RESTARTED_FGMRES:
      iterLinSol = RFGMRESLinSolver(LinSysRes, LinSysSol, mat_vec, *precond, solverTol, MaxIter, valResidual,
                                    screenOutput, config);
      break;
    case BCGSTAB:
      iterLinSol = BCGSTABLinSolver(LinSysRes, LinSysSol, mat_vec, *precond, solverTol, MaxIter, valResidual,
                                    screenOutput, config);
      break;
    case CONJUGATE_GRADIENT:
      iterLinSol =
          CGLinSolver(LinSysRes, LinSysSol, mat_vec, *precond, solverTol, MaxIter, valResidual, screenOutput, config);
      break;
    case SMOOTHER:
      iterLinSol = SmootherLinSolver(LinSysRes, LinSysSol, mat_vec, *precond, solverTol, MaxIter, valResidual,
                                     screenOutput, config);
      break;
    case PASTIX_LDLT:
    case PASTIX_LU:
      if (directCall) Jacobian.BuildPastixPreconditioner(geometry, config, kindSolver);
      Jacobian.ComputePastixPreconditioner(LinSysRes, LinSysSol, geometry, config);
      iterLinSol = 1;
      valResidual = 1e-20;
      break;
    default:
      SU2_MPI::Error("Unknown type of linear solver.", CURRENT_FUNCTION);
      break;
  }

  HandleTemporariesOut(LinSysSol, config->GetCUDA());

  delete normal_prec;
  delete nestedPrec;

  SU2_OMP_MASTER {
    residual = valResidual;
    iterations = iterLinSol;
  }
  END_SU2_OMP_MASTER

  return iterLinSol;
}

/*--- Explicit instantiations ---*/

template class CSysSolve<su2mixedfloat>;
#if defined(USE_MIXED_PRECISION) && !defined(USE_SINGLE_PRECISION)
template class CSysSolve<passivedouble>;
#endif
