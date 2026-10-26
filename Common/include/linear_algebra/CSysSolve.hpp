/*!
 * \file CSysSolve.hpp
 * \brief Headers for the classes related to linear solvers (CG, FGMRES, etc)
 *        The subroutines and functions are in the <i>CSysSolve.cpp</i> file.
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

#pragma once

#include "../containers/C2DContainer.hpp"

#include <cmath>
#include <memory>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <string>

#include "CSysVector.hpp"
#include "../option_structure.hpp"

SU2_IGNORE_WARNING("-Wmaybe-uninitialized")
#include "Eigen/Core"
#include "Eigen/Dense"
SU2_RESTORE_WARNING

class CConfig;
class CGeometry;
template <class T>
class CSysMatrix;
template <class T>
class CMatrixVectorProduct;
template <class T>
class CPreconditioner;

/*--- Relative tolerance, target residual is tol*||b-Ax||,
 *    Absolute tolerance, target residual is tol*||b||. ---*/
enum class LinearToleranceType { RELATIVE, ABSOLUTE };

/*!
 * \brief Modes of using FGCRODR.
 * \ingroup SpLinSys
 */
enum class FgcrodrMode {
  NORMAL,   /*!< \brief Solve the linear system. */
  SAME_MAT, /*!< \brief "NORMAL" but knowing the matrix did not change. */
};

/*!
 * \class CSysSolve
 * \ingroup SpLinSys
 * \brief Class for solving linear systems using classical and Krylov-subspace iterative methods
 *
 * The individual solvers could be stand-alone subroutines, but by
 * creating CSysSolve objects we can more easily assign different
 * matrix-vector products and preconditioners to different problems
 * that may arise in a hierarchical solver (i.e. multigrid).
 *
 * The methods of this class are designed to be called by multiple OpenMP threads.
 * Beware of writes to class member variables, for example "Residual" should only
 * be modified by one thread.
 */
template <class ScalarType>
class CSysSolve {
 public:
  /*--- Some aliases for simplicity. ---*/
  using Scalar = ScalarType;
  using VectorType = CSysVector<ScalarType>;
  using MatrixType = CSysMatrix<ScalarType>;
  using ProductType = CMatrixVectorProduct<ScalarType>;
  using PrecondType = CPreconditioner<ScalarType>;

 private:
  const ScalarType eps;         /*!< \brief Machine epsilon used in this class. */
  ScalarType residual = 1e-20;  /*!< \brief Residual at the end of a call to Solve or Solve_b. */
  unsigned long iterations = 0; /*!< \brief Iterations done in Solve or Solve_b. */

  /*!< \brief Type of operation for the linear system solver, changes the source of solver options. */
  LinearSolverMode linSolMode;

  mutable bool cgReady;     /*!< \brief Indicate if memory used by CG is allocated. */
  mutable bool bcgReady;    /*!< \brief Indicate if memory used by BCGSTAB is allocated. */
  mutable bool smoothReady; /*!< \brief Indicate if memory used by SMOOTHER is allocated. */

  mutable VectorType r;  /*!< \brief Residual in CG and BCGSTAB. */
  mutable VectorType aX; /*!< \brief Result of matrix-vector product in CG and BCGSTAB. */
  mutable VectorType p;  /*!< \brief Direction in CG and BCGSTAB. */
  mutable VectorType z;  /*!< \brief Preconditioned residual/direction in CG/BCGSTAB. */

  mutable VectorType r0;    /*!< \brief The "arbitrary" vector in BCGSTAB. */
  mutable VectorType v;     /*!< \brief BCGSTAB "v" vector (v = A * M^-1 * p). */
  mutable VectorType xBest; /*!< \brief BCGSTAB iterate with the smallest residual. */

  mutable bool ritzFailed = false;
  mutable unsigned long k = 0, kNew = 0;
  mutable std::vector<VectorType> zBasis, vBasis; /*!< \brief Large matrices used by FGMRES, v^i+1 = A * z^i. */
  mutable std::vector<VectorType> w, t;           /*!< \brief Large matrices used by FGCRODR for deflation vectors. */
  mutable Eigen::Matrix<ScalarType, Eigen::Dynamic, Eigen::Dynamic> vkWk, q, pinvR;

  /*!< \brief Temporary used when it is necessary to interface between active and passive types. */
  VectorType linSysSolTmp;
  /*!< \brief Temporary used when it is necessary to interface between active and passive types. */
  VectorType linSysResTmp;
  /*!< \brief Pointer to appropriate LinSysSol (set to original or temporary in call to Solve). */
  VectorType* linSysSolPtr;
  /*!< \brief Pointer to appropriate LinSysRes (set to original or temporary in call to Solve). */
  const VectorType* linSysResPtr;

  /*!< \brief How the linear solvers interpret the tolerance. */
  mutable LinearToleranceType tolType = LinearToleranceType::ABSOLUTE;
  mutable bool xIsZero = false;   /*!< \brief If true assume the initial solution is always 0. */
  bool recomputeRes = false;      /*!< \brief Recompute the residual after inner iterations, if monitoring. */
  unsigned long monitorFreq = 10; /*!< \brief Monitoring frequency. */

  /*!< \brief Inner solver for nested preconditioning. */
  std::unique_ptr<CSysSolve<ScalarType>> innerSolver;

  /*!
   * \brief sign transfer function
   * \param[in] x - value having sign prescribed
   * \param[in] y - value that defined the sign
   *
   * this may already be defined as a global function somewhere, if
   * so, feel free to delete this and replace it as needed with the
   * appropriate global function
   */
  static inline ScalarType Sign(ScalarType x, ScalarType y) {
    if (y == 0.0) return 0.0;
    return fabs(x) * (y < 0.0 ? -1.0 : 1.0);
  }

  /*!
   * \brief applys a Givens rotation to a 2-vector
   * \param[in] s - sine of the Givens rotation angle
   * \param[in] c - cosine of the Givens rotation angle
   * \param[in,out] h1 - first element of 2x1 vector being transformed
   * \param[in,out] h2 - second element of 2x1 vector being transformed
   */
  void ApplyGivens(ScalarType s, ScalarType c, ScalarType& h1, ScalarType& h2) const;

  /*!
   * \brief generates the Givens rotation matrix for a given 2-vector
   * \param[in,out] dx - element of 2x1 vector being transformed
   * \param[in,out] dy - element of 2x1 vector being set to zero
   * \param[in,out] s - sine of the Givens rotation angle
   * \param[in,out] c - cosine of the Givens rotation angle
   *
   * Based on givens() of SPARSKIT, which is based on p.202 of
   * "Matrix Computations" by Golub and van Loan.
   */
  void GenerateGivens(ScalarType& dx, ScalarType& dy, ScalarType& s, ScalarType& c) const;

  /*!
   * \brief finds the solution of the upper triangular system Hsbg*x = rhs
   *
   * \param[in] n - size of the reduced system
   * \param[in] hsbg - upper triangular matrix
   * \param[in] rhs - right-hand side of the reduced system
   * \param[out] x - solution of the reduced system
   *
   * \pre the upper Hessenberg matrix has been transformed into a
   * triangular matrix.
   */
  void SolveReduced(int n, const su2matrix<ScalarType>& hsbg, const su2vector<ScalarType>& rhs,
                    su2vector<ScalarType>& x) const;

  /*!
   * \brief Modified Gram-Schmidt orthogonalization
   * \author Based on Kesheng John Wu's mgsro subroutine in Saad's SPARSKIT
   *
   * \param[in] sharedHsbg - if the Hessenberg matrix is shared by multiple threads
   * \param[in] i - index indicating which vector in w is being orthogonalized
   * \param[in,out] hsbg - the upper Hessenberg begin updated
   * \param[in,out] w - the (i+1)th vector of w is orthogonalized against the
   *                    previous vectors in w
   *
   * \pre the vectors w[0:i] are orthonormal
   * \post the vectors w[0:i+1] are orthonormal
   *
   * Reothogonalization is performed if the cosine of the angle between
   * w[i+1] and w[k], k < i+1, is greater than 0.98.  The norm of the "new"
   * vector is kept in nrm0 and updated after operating with each vector
   *
   */
  bool ModGramSchmidt(bool sharedHsbg, int i, su2matrix<ScalarType>& hsbg, std::vector<VectorType>& w) const;

  /*!
   * \brief writes header information for a CSysSolve residual history
   * \param[in] solver - string describing the solver
   * \param[in] restol - the target tolerance to solve to
   * \param[in] resinit - the initial residual norm (absolute)
   *
   * \pre the ostream object os should be open
   */
  void WriteHeader(const std::string& solver, ScalarType restol, ScalarType resinit) const;

  /*!
   * \brief writes residual convergence data for one iteration to a stream
   * \param[in] iter - current iteration
   * \param[in] res - the residual norm to display
   *
   * \pre the ostream object os should be open
   */
  void WriteHistory(unsigned long iter, ScalarType res) const;

  /*!
   * \brief writes final residual convergence information
   * \param[in] solver - string describing the solver
   * \param[in] iter - current iteration
   * \param[in] res - the residual norm
   */
  void WriteFinalResidual(const std::string& solver, unsigned long iter, ScalarType res) const;

  /*!
   * \brief writes the convergence warning
   * \param[in] resCalc - the residual norm computed iteratively
   * \param[in] resTrue - the recomputed residual norm
   * \param[in] tol - the residual norm
   */
  void WriteWarning(ScalarType resCalc, ScalarType resTrue, ScalarType tol) const;

  /*!
   * \brief Moves the linear system to the device, if the GPU path is in use.
   * \note This and DownloadSolution are the only places where b and x cross the bus. The
   * work vectors of the solvers never do, they are allocated on the device and read back
   * only through the reductions.
   */
  void UploadSystem(bool useCuda) const {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      if (!useCuda) return;
      BEGIN_SU2_DEVICE_REGION {
        LinSysRes_ptr->HtDTransfer();
        LinSysSol_ptr->HtDTransfer();
        VecExpr::SetUseDeviceExpressions(true);
      }
      END_SU2_DEVICE_REGION
    }
#endif
  }

  /*!
   * \brief Brings the solution back from the device and returns to host evaluation.
   */
  void DownloadSolution(bool useCuda) const {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      if (!useCuda) return;
      BEGIN_SU2_DEVICE_REGION {
        LinSysSol_ptr->DtHTransfer();
        VecExpr::SetUseDeviceExpressions(false);
      }
      END_SU2_DEVICE_REGION
    }
#endif
  }

  /*!
   * \brief Used by Solve for compatibility between passive and active CSysVector.
   * \param[in] linSysRes - Linear system residual
   * \param[in,out] linSysSol - Linear system solution
   * \param[in] useCuda - Whether to move the system to the device for the solve.
   */
  template <class OtherType>
  void HandleTemporariesIn(const CSysVector<OtherType>& linSysRes, CSysVector<OtherType>& linSysSol, bool useCuda) {
    SU2_ZONE_SCOPED
    if constexpr (std::is_same_v<ScalarType, OtherType>) {
      /*--- Same type specialization, temporary variables are not required. ---*/
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        linSysResPtr = &linSysRes;
        linSysSolPtr = &linSysSol;
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
      UploadSystem(useCuda);
    } else {
      /*--- Copy data, the solution is also copied as it serves as initial condition. ---*/
      linSysResTmp.PassiveCopy(linSysRes);
      linSysSolTmp.PassiveCopy(linSysSol);

      /*--- Set the pointers. ---*/
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        linSysResPtr = &linSysResTmp;
        linSysSolPtr = &linSysSolTmp;
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
      UploadSystem(useCuda);
    }
  }

  /*!
   * \brief Used by Solve for compatibility between passive and active CSysVector.
   * \param[out] linSysSol - Linear system solution
   * \param[in] useCuda - Whether the system was solved on the device.
   */
  template <class OtherType>
  void HandleTemporariesOut(CSysVector<OtherType>& linSysSol, bool useCuda) {
    SU2_ZONE_SCOPED
    DownloadSolution(useCuda);
    if constexpr (std::is_same_v<ScalarType, OtherType>) {
      /*--- Same type specialization, temporary variables are not required. ---*/
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        linSysResPtr = nullptr;
        linSysSolPtr = nullptr;
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    } else {
      /*--- Copy data, only the temporary solution needs to be copied. ---*/
      linSysSol.PassiveCopy(linSysSolTmp);

      /*--- Reset the pointers. ---*/
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        linSysResPtr = nullptr;
        linSysSolPtr = nullptr;
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    }
  }

  /*--- TODO(pedro): The deflation part using Eigen does not compile in forward AD mode.
   * So we need a dummy template to avoid instantiating this function for directdiff. ---*/
  template <class Dummy = int>
  unsigned long FGCRODRLinSolverImpl(const VectorType& b, VectorType& x, const ProductType& matVec,
                                     const PrecondType& precond, ScalarType tol, unsigned long maxIter,
                                     ScalarType& residual, bool monitoring, const CConfig* config, FgcrodrMode mode,
                                     unsigned long customM) const;

  /*!
   * \brief Creates the inner solver for nested preconditioning if the settings allow it.
   * \returns True if the inner solver can be used.
   */
  bool SetupInnerSolver(unsigned short kindSolver, const CConfig* config);

 public:
  /*!
   * \brief default constructor of the class.
   * \param[in] linearSolverMode - enum, to let CSysSolve know in what context it is
   */
  CSysSolve(LinearSolverMode linearSolverMode = LinearSolverMode::STANDARD);

  /*! \brief Conjugate Gradient method
   * \param[in] b - the right hand size vector
   * \param[in,out] x - on entry the intial guess, on exit the solution
   * \param[in] matVec - object that defines matrix-vector product
   * \param[in] precond - object that defines preconditioner
   * \param[in] tol - tolerance with which to solve the system
   * \param[in] m - maximum size of the search subspace
   * \param[out] residual - final normalized residual
   * \param[in] monitoring - turn on priting residuals from solver to screen
   * \param[in] config - Definition of the particular problem.
   */
  unsigned long CGLinSolver(const VectorType& b, VectorType& x, const ProductType& matVec, const PrecondType& precond,
                            ScalarType tol, unsigned long m, ScalarType& residual, bool monitoring,
                            const CConfig* config) const;

  /*!
   * \brief Flexible Generalized Minimal Residual method
   * \param[in] b - the right hand size vector
   * \param[in,out] x - on entry the intial guess, on exit the solution
   * \param[in] matVec - object that defines matrix-vector product
   * \param[in] precond - object that defines preconditioner
   * \param[in] tol - tolerance with which to solve the system
   * \param[in] m - maximum size of the search subspace
   * \param[out] residual - final normalized residual
   * \param[in] monitoring - turn on priting residuals from solver to screen
   * \param[in] config - Definition of the particular problem.
   */
  unsigned long FGMRESLinSolver(const VectorType& b, VectorType& x, const ProductType& matVec,
                                const PrecondType& precond, ScalarType tol, unsigned long m, ScalarType& residual,
                                bool monitoring, const CConfig* config) const;

  /*!
   * \brief Flexible Generalized Minimal Residual method with restarts (frequency comes from config).
   */
  unsigned long RFGMRESLinSolver(const VectorType& b, VectorType& x, const ProductType& matVec,
                                 const PrecondType& precond, ScalarType tol, unsigned long m, ScalarType& residual,
                                 bool monitoring, const CConfig* config) const;

  /*!
   * \brief Flexible Generalized Conjugate Residual Method with Inner Orthogonalization and Deflated Restarting.
   * \param[in] b - the right hand size vector
   * \param[in,out] x - on entry the intial guess, on exit the solution
   * \param[in] matVec - object that defines matrix-vector product
   * \param[in] precond - object that defines preconditioner
   * \param[in] tol - tolerance with which to solve the system
   * \param[in] maxIter - maximum number of iterations
   * \param[out] residual - final normalized residual
   * \param[in] monitoring - turn on priting residuals from solver to screen
   * \param[in] config - Definition of the particular problem.
   * \param[in] mode - See FgcrodrMode.
   * \param[in] customM - alternative maximum size of the search subspace, overrides the config value if != 0.
   */
  unsigned long FGCRODRLinSolver(const VectorType& b, VectorType& x, const ProductType& matVec,
                                 const PrecondType& precond, ScalarType tol, unsigned long maxIter,
                                 ScalarType& residual, bool monitoring, const CConfig* config,
                                 FgcrodrMode mode = FgcrodrMode::NORMAL, unsigned long customM = 0) const;

  /*!
   * \brief Biconjugate Gradient Stabilized Method (BCGSTAB)
   * \param[in] b - the right hand size vector
   * \param[in,out] x - on entry the intial guess, on exit the solution
   * \param[in] matVec - object that defines matrix-vector product
   * \param[in] precond - object that defines preconditioner
   * \param[in] tol - tolerance with which to solve the system
   * \param[in] m - maximum size of the search subspace
   * \param[out] residual - final normalized residual
   * \param[in] monitoring - turn on priting residuals from solver to screen
   * \param[in] config - Definition of the particular problem.
   */
  unsigned long BCGSTABLinSolver(const VectorType& b, VectorType& x, const ProductType& matVec,
                                 const PrecondType& precond, ScalarType tol, unsigned long m, ScalarType& residual,
                                 bool monitoring, const CConfig* config) const;

  /*!
   * \brief Generic smoother (modified Richardson iteration with preconditioner)
   * \param[in] b - the right hand size vector
   * \param[in,out] x - on entry the intial guess, on exit the solution
   * \param[in] matVec - object that defines matrix-vector product
   * \param[in] precond - object that defines preconditioner
   * \param[in] tol - tolerance with which to solve the system
   * \param[in] m - maximum number of iterations
   * \param[out] residual - final normalized residual
   * \param[in] monitoring - turn on priting residuals from solver to screen
   * \param[in] config - Definition of the particular problem.
   */
  unsigned long SmootherLinSolver(const VectorType& b, VectorType& x, const ProductType& matVec,
                                  const PrecondType& precond, ScalarType tol, unsigned long m, ScalarType& residual,
                                  bool monitoring, const CConfig* config) const;

  /*!
   * \brief Solve the linear system using a Krylov subspace method
   * \param[in] jacobian - Jacobian Matrix for the linear system
   * \param[in] linSysRes - Linear system residual
   * \param[in,out] linSysSol - Linear system solution
   * \param[in] geometry -  Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  unsigned long Solve(MatrixType& jacobian, const CSysVector<su2double>& linSysRes, CSysVector<su2double>& linSysSol,
                      CGeometry* geometry, const CConfig* config);

  /*!
   * \brief Solve the adjoint linear system using a Krylov subspace method
   * \param[in] jacobian - Jacobian Matrix for the linear system
   * \param[in] linSysRes - Linear system residual
   * \param[in,out] linSysSol - Linear system solution
   * \param[in] geometry -  Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] directCall - If this method is called directly, or in AD context.
   */
  unsigned long SolveB(MatrixType& jacobian, const VectorType& linSysRes, VectorType& linSysSol, CGeometry* geometry,
                       const CConfig* config, bool directCall = true);

  template <class OtherType, su2enable_if<!std::is_same_v<ScalarType, OtherType>> = 0>
  unsigned long SolveB(MatrixType& jacobian, const CSysVector<OtherType>& linSysRes, CSysVector<OtherType>& linSysSol,
                       CGeometry* geometry, const CConfig* config, bool directCall = true) {
    HandleTemporariesIn(linSysRes, linSysSol, false);
    auto iter = SolveB(jacobian, *linSysResPtr, *linSysSolPtr, geometry, config, directCall);
    HandleTemporariesOut(linSysSol, false);
    return iter;
  }

  /*!
   * \brief Get the number of iterations.
   * \return The number of iterations done by Solve or Solve_b
   */
  inline unsigned long GetIterations() const { return iterations; }

  /*!
   * \brief Get the final residual.
   * \return The residual at the end of Solve or Solve_b
   */
  inline ScalarType GetResidual() const { return residual; }

  /*!
   * \brief Set the type of the tolerance for stoping the linear solvers (RELATIVE or ABSOLUTE).
   */
  inline void SetToleranceType(LinearToleranceType type) { tolType = type; }

  /*!
   * \brief Assume the initial solution is 0 to save one product, or don't.
   */
  inline void SetxIsZero(bool isZero) { xIsZero = isZero; }

  /*!
   * \brief Set whether to recompute residuals at the end (while monitoring only).
   */
  inline void SetRecomputeResidual(bool recompRes) { recomputeRes = recompRes; }

  /*!
   * \brief Set the screen output frequency during monitoring.
   */
  inline void SetMonitoringFrequency(bool frequency) { monitorFreq = frequency; }

  /*!
   * \brief Discard FGCRODR's deflation vectors for the next solve.
   */
  inline void ResetDeflation() const { k = 0; }
};
