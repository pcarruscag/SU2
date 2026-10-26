/*!
 * \file CSysMatrix.cpp
 * \brief Implementation of the sparse matrix class.
 * \author F. Palacios, A. Bueno, T. Economon, P. Gomes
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

#include "../../include/linear_algebra/CSysMatrix.inl"

#include "../../include/geometry/CGeometry.hpp"
#include "../../include/linear_algebra/CMatrixInverse.hpp"
#include "../../include/toolboxes/allocation_toolbox.hpp"

#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

namespace {
/*--- Helper function to regularize small pivots ---*/
template <class ScalarType>
FORCEINLINE void RegularizePivot(ScalarType& pivot, unsigned long row, unsigned long col, const char* context) {
  const float eps = 1e-12;
  if (std::abs(pivot) < eps) {
    pivot = std::copysign(eps, SU2_TYPE::GetValue(pivot));
#ifndef NDEBUG
    std::cout << context << ": Regularized small pivot A(" << row << "," << col << ") to " << pivot << std::endl;
#endif
  }
}

/*--- Common failure path for a device dispatch that is not available in this build/scalar type
 * combination, called with CURRENT_FUNCTION so the error names the right caller. ---*/
void GPUNotAvailable(const char* caller) {
#if defined(SU2_ENABLE_CUDA_KERNELS)
  SU2_MPI::Error("GPU acceleration is not supported for AD scalar types.", caller);
#elif defined(HAVE_CUDA)
  /*--- AD build, the kernels are compiled out; normally rejected by CConfig::SetPostprocessing. ---*/
  SU2_MPI::Error("GPU acceleration is not available in the AD and direct differentiation solvers.", caller);
#else
  SU2_MPI::Error(
      "ENABLE_CUDA is set to YES but SU2 was not compiled with CUDA support; "
      "recompile with CUDA enabled in Meson to use GPU functions.",
      caller);
#endif
}
}  // namespace

template <class ScalarType>
CSysMatrix<ScalarType>::CSysMatrix() : rank(SU2_MPI::GetRank()), size(SU2_MPI::GetSize()) {
  SU2_ZONE_SCOPED

  nPoint = nPointDomain = nVar = nEqn = 0;
  mat.nnzL = mat.nnzU = 0;
  gpu.nnzL = gpu.nnzU = 0;
  ilu.nnzL = ilu.nnzU = 0;
  iluFillIn = 0;

  ompPartitions = nullptr;

  mat.rowPtrL = nullptr;
  mat.colIndL = nullptr;
  mat.rowPtrU = nullptr;
  mat.colIndU = nullptr;
  lToUTransp = nullptr;
  uToLTransp = nullptr;
  edgePtrL = nullptr;

  mat.d = nullptr;
  mat.l = nullptr;
  mat.u = nullptr;

  gpu.d = nullptr;
  gpu.l = nullptr;
  gpu.u = nullptr;
  gpu.rowPtrL = nullptr;
  gpu.colIndL = nullptr;
  gpu.rowPtrU = nullptr;
  gpu.colIndU = nullptr;

  ilu.l = nullptr;
  ilu.d = nullptr;
  ilu.u = nullptr;

  q_scale = {};
  q_blocks = {};

  invM = nullptr;
  dInvM = nullptr;

#ifdef USE_MKL
  MatrixMatrixProductJitter = nullptr;
  MatrixVectorProductJitterBetaOne = nullptr;
  MatrixVectorProductJitterBetaZero = nullptr;
  MatrixVectorProductJitterAlphaMinusOne = nullptr;
#endif
}

template <class ScalarType>
CSysMatrix<ScalarType>::~CSysMatrix() {
  SU2_ZONE_SCOPED

  delete[] ompPartitions;
  auto freeHostLDU = [](auto& m) {
    MemoryAllocation::AlignedFree(m.d);
    MemoryAllocation::AlignedFree(m.l);
    MemoryAllocation::AlignedFree(m.u);
  };
  freeHostLDU(mat);
  freeHostLDU(ilu);
  MemoryAllocation::AlignedFree(invM);

  /*--- q_scale/q_blocks' .l/.u are pinned (cudaMallocHost) rather than aligned_alloc when
   * useCuda, .d never is; see the comment in Initialize(). Free each with its matching
   * deallocator. ---*/
  auto freeQuantLDU = [this](auto& m) {
    MemoryAllocation::AlignedFree(m.d);
    if (useCuda) {
      GPUMemoryAllocation::PinnedFree(m.l);
      GPUMemoryAllocation::PinnedFree(m.u);
    } else {
      MemoryAllocation::AlignedFree(m.l);
      MemoryAllocation::AlignedFree(m.u);
    }
  };
  freeQuantLDU(q_scale);
  freeQuantLDU(q_blocks);

  if (useCuda) {
    auto freeLDU = [](auto& m) {
      GPUMemoryAllocation::GpuFree(m.d);
      GPUMemoryAllocation::GpuFree(m.l);
      GPUMemoryAllocation::GpuFree(m.u);
      GPUMemoryAllocation::GpuFree(m.rowPtrL);
      GPUMemoryAllocation::GpuFree(m.colIndL);
      GPUMemoryAllocation::GpuFree(m.rowPtrU);
      GPUMemoryAllocation::GpuFree(m.colIndU);
    };
    freeLDU(gpu);
    freeLDU(gpuIlu);
    freeLDU(dQScale);
    freeLDU(dQBlocks);
    GPUMemoryAllocation::GpuFree(dInvM);
    GPUMemoryAllocation::GpuFree(dIluColorIdx);
    GPUMemoryAllocation::GpuFree(dPrecondLevelIdx);
#ifdef SU2_ENABLE_CUDA_KERNELS
    if (ilu_build_graph_exec != nullptr) cudaGraphExecDestroy(ilu_build_graph_exec);
    if (precond_fwd_graph_exec != nullptr) cudaGraphExecDestroy(precond_fwd_graph_exec);
    if (precond_bwd_graph_exec != nullptr) cudaGraphExecDestroy(precond_bwd_graph_exec);
    if (aux_stream != nullptr) cudaStreamDestroy(aux_stream);
    if (htd_event != nullptr) cudaEventDestroy(htd_event);
#endif
  }

#ifdef USE_MKL
  mkl_jit_destroy(MatrixMatrixProductJitter);
  mkl_jit_destroy(MatrixVectorProductJitterBetaZero);
  mkl_jit_destroy(MatrixVectorProductJitterBetaOne);
  mkl_jit_destroy(MatrixVectorProductJitterAlphaMinusOne);
#endif
}

template <class ScalarType>
void CSysMatrix<ScalarType>::Initialize(unsigned long npoint, unsigned long npointdomain, unsigned short nvar,
                                        unsigned short neqn, bool EdgeConnect, CGeometry* geometry,
                                        const CConfig* config, bool needTranspPtr, bool allow_quant,
                                        std::optional<unsigned short> override_prec) {
  SU2_ZONE_SCOPED
  assert(omp_get_thread_num() == 0 && "Only the master thread is allowed to initialize the matrix.");

  if (npoint == 0) return;

  if (mat.d != nullptr) {
    SU2_MPI::Error("CSysMatrix can only be initialized once.", CURRENT_FUNCTION);
  }

  if (nvar > MAXNVAR) {
    SU2_MPI::Error("nVar larger than expected, increase MAXNVAR.", CURRENT_FUNCTION);
  }

  /*--- Application of this matrix, FVM or FEM. ---*/
  const auto type = EdgeConnect ? ConnectivityType::FINITE_VOLUME : ConnectivityType::FINITE_ELEMENT;

  /*--- Type of preconditioner the matrix will be asked to build. ---*/
  auto prec = config->GetKindLinearSolverPrec();

  if ((!EdgeConnect && !config->GetStructuralProblem()) || (config->GetKindSU2() == Su2Component::SU2_DEF) ||
      (config->GetKindSU2() == Su2Component::SU2_DOT)) {
    /*--- FEM-type connectivity in non-structural context implies mesh deformation. ---*/
    prec = config->GetKindDeformLinearSolverPrec();
  } else if (config->GetDiscreteAdjoint() && (prec != ILU)) {
    /*--- Else "upgrade" primal solver settings. ---*/
    prec = config->GetKindDiscAdjLinearPrec();
  }

  /*--- No else if, but separate if case! ---*/
  if (override_prec) {
    prec = *override_prec;
  }

  useCuda = config->GetCUDA();

  const bool iluNeeded = (prec == ILU);
  const bool diagNeeded = (prec == JACOBI) || (prec == Q_JACOBI) || (prec == LINELET);
  const bool luSgsOnDevice = useCuda && (prec == LU_SGS || prec == Q_LU_SGS);

  /*--- Linelet also builds the Jacobi preconditioner but reads the inverse diagonal blocks on
   * the host, so only plain (or quantized) Jacobi can keep them exclusively on the device. ---*/
  jacobiOnDevice = useCuda && (prec == JACOBI || prec == Q_JACOBI);
#ifndef CODI_REVERSE_TYPE
  const bool quantized_offdiag_needed = allow_quant && (prec == Q_JACOBI || prec == Q_IDENTITY || prec == Q_LU_SGS);
#else
  /*--- No quantization in adjoint mode for now because TransposeInPlace would get complicated. ---*/
  const bool quantized_offdiag_needed = false;
#endif

  /*--- Basic dimensions. ---*/
  nVar = nvar;
  nEqn = neqn;
  nPoint = npoint;
  nPointDomain = npointdomain;

  /*--- Allocate host data. ---*/
  auto allocAndInit = [](ScalarType*& ptr, unsigned long num) {
    ptr = MemoryAllocation::AlignedAlloc<ScalarType, true>(64, num * sizeof(ScalarType));
  };

  /*--- L/D/U index structures and value arrays. ---*/
  {
    const auto& pat = geometry->GetSparsePattern(type, 0);
    mat.rowPtrL = pat.l.OuterPtr();
    mat.colIndL = pat.l.InnerIdx();
    mat.nnzL = pat.l.GetNumNonZeros();
    mat.rowPtrU = pat.u.OuterPtr();
    mat.colIndU = pat.u.InnerIdx();
    mat.nnzU = pat.u.GetNumNonZeros();
  }
  allocAndInit(mat.d, nPoint * nVar * nEqn);

  if (quantized_offdiag_needed) {
    /*--- Q_LU_SGS / Q_JACOBI / Q_IDENTITY: no full-precision L/U; off-diagonal blocks live in quantized storage.
     *    L/U are quantized on-the-fly during assembly; diagonal is quantized in the Build step. ---*/
#ifndef CODI_REVERSE_TYPE
    quantized_mode = true;
#endif
    /*--- .l/.u are pinned (page-locked) when useCuda because HtDTransfer() uploads them with
     * cudaMemcpyAsync, which is only genuinely asynchronous from pinned host memory. ---*/
    auto allocQ = [](auto*& ptr, unsigned long n) {
      using T = std::remove_reference_t<decltype(*ptr)>;
      ptr = MemoryAllocation::AlignedAlloc<T, true>(64, n * sizeof(T));
    };
    auto allocPinnedIfCuda = [useCuda = this->useCuda](auto*& ptr, unsigned long n) {
      using T = std::remove_reference_t<decltype(*ptr)>;
      if (useCuda) {
        ptr = GPUMemoryAllocation::PinnedAlloc<T, true>(n * sizeof(T));
      } else {
        ptr = MemoryAllocation::AlignedAlloc<T, true>(64, n * sizeof(T));
      }
    };
    allocPinnedIfCuda(q_scale.l, mat.nnzL * nVar);
    allocPinnedIfCuda(q_blocks.l, mat.nnzL * nVar * nEqn);
    allocPinnedIfCuda(q_scale.u, mat.nnzU * nVar);
    allocPinnedIfCuda(q_blocks.u, mat.nnzU * nVar * nEqn);
    allocQ(q_scale.d, nPoint * nVar);
    allocQ(q_blocks.d, nPoint * nVar * nEqn);
  } else {
    allocAndInit(mat.l, mat.nnzL * nVar * nEqn);
    allocAndInit(mat.u, mat.nnzU * nVar * nEqn);
  }

  auto gpuAllocAndInit = [](ScalarType*& ptr, unsigned long num) {
    ptr = GPUMemoryAllocation::GpuAlloc<ScalarType, true>(num * sizeof(ScalarType));
  };
  auto gpuAllocAndCopy = [](const su2uint*& ptr, const su2uint* srcPtr, unsigned long num) {
    ptr = GPUMemoryAllocation::GpuAllocCpy<su2uint>(srcPtr, num * sizeof(su2uint));
  };

  if (useCuda) {
    if (nVar != nEqn) {
      SU2_MPI::Error("CUDA CSysMatrix block-LDU SpMV requires square blocks.", CURRENT_FUNCTION);
    }
    gpuAllocAndInit(gpu.d, nPoint * nVar * nEqn);
    gpuAllocAndCopy(gpu.rowPtrL, mat.rowPtrL, nPointDomain + 1);
    gpuAllocAndCopy(gpu.colIndL, mat.colIndL, mat.nnzL);
    gpuAllocAndCopy(gpu.rowPtrU, mat.rowPtrU, nPointDomain + 1);
    gpuAllocAndCopy(gpu.colIndU, mat.colIndU, mat.nnzU);

    if (quantized_mode) {
      /*--- Device mirrors of the host quantized storage; gpu.l/gpu.u are not allocated (nothing
       * would ever read them). d_q_scale.d/d_q_blocks.d are uploaded from the host result once
       * QuantizeDiagonalBlocks() has computed it, see the comment on those members. ---*/
      auto gpuAllocQ = [](auto*& ptr, unsigned long n) {
        using T = std::remove_reference_t<decltype(*ptr)>;
        ptr = GPUMemoryAllocation::GpuAlloc<T, true>(n * sizeof(T));
      };
      gpuAllocQ(dQScale.l, mat.nnzL * nVar);
      gpuAllocQ(dQBlocks.l, mat.nnzL * nVar * nEqn);
      gpuAllocQ(dQScale.u, mat.nnzU * nVar);
      gpuAllocQ(dQBlocks.u, mat.nnzU * nVar * nEqn);
      gpuAllocQ(dQScale.d, nPoint * nVar);
      gpuAllocQ(dQBlocks.d, nPoint * nVar * nEqn);
    } else {
      gpuAllocAndInit(gpu.l, mat.nnzL * nVar * nEqn);
      gpuAllocAndInit(gpu.u, mat.nnzU * nVar * nEqn);
    }
  }

  if (type == ConnectivityType::FINITE_VOLUME) {
    edgePtrL = geometry->GetUToLTransposeSparsePatternMap(type).data();
  }
  if (needTranspPtr) {
    lToUTransp = geometry->GetLToUTransposeSparsePatternMap(type).data();
    uToLTransp = geometry->GetUToLTransposeSparsePatternMap(type).data();
  }

  /*--- Get ILU sparse pattern, if fill is 0 no new data is allocated. --*/

  if (iluNeeded) {
    iluFillIn = config->GetIluOptions().fillIn;
    iluGpuSweeps = config->GetIluOptions().gpuSweeps;

    const auto& patIlu = geometry->GetSparsePattern(type, iluFillIn);
    ilu.rowPtrL = patIlu.l.OuterPtr();
    ilu.colIndL = patIlu.l.InnerIdx();
    ilu.nnzL = patIlu.l.GetNumNonZeros();
    ilu.rowPtrU = patIlu.u.OuterPtr();
    ilu.colIndU = patIlu.u.InnerIdx();
    ilu.nnzU = patIlu.u.GetNumNonZeros();

    /*--- The GPU triangular solves are level-scheduled (exact, one pass per level), so they need
     * levels_ilu unconditionally; the host/OMP path only needs it when both multi-threaded and
     * requested via config. ---*/
    if (useCuda || (omp_get_max_threads() > 1 && config->GetIluOptions().levelScheduling)) {
      levelsIlu = ComputeLevels(patIlu.l);
    }

    /*--- Coloring for the GPU iterative factorization, see IluFactorColorKernel. Colors are
     * true independent sets of the (domain-only, symmetric) dependency graph, computed the same
     * way SU2 already colors edges/elements for OMP loops, just applied to the ILU pattern
     * instead. This does not change the elimination order/pattern (nothing here affects L/U
     * membership), only how the build is scheduled on the device. ---*/
    if (useCuda) {
      std::vector<su2uint> adjPtr(nPointDomain + 1, 0);
      std::vector<su2uint> adjIdx;
      adjIdx.reserve(ilu.nnzL + ilu.nnzU);
      for (auto i = 0ul; i < nPointDomain; ++i) {
        adjPtr[i] = static_cast<su2uint>(adjIdx.size());
        for (auto k = ilu.rowPtrL[i]; k < ilu.rowPtrL[i + 1]; ++k) adjIdx.push_back(ilu.colIndL[k]);
        for (auto k = ilu.rowPtrU[i]; k < ilu.rowPtrU[i + 1]; ++k) {
          const auto j = ilu.colIndU[k];
          if (j < nPointDomain) adjIdx.push_back(static_cast<su2uint>(j));
        }
      }
      adjPtr[nPointDomain] = static_cast<su2uint>(adjIdx.size());
      colorIlu = ColorSparsePattern(CCompressedSparsePatternUL(adjPtr, adjIdx), 1, true, false);

      /*--- Report, across ranks, how many colors/levels the GPU ILU ends up scheduled over and how
       * wide those groups are on average. Few, wide colors/levels use the GPU efficiently; many
       * narrow ones (small average size) serialize into many small kernel launches instead. ---*/
      const auto nColorsLocal = static_cast<unsigned long>(colorIlu.GetOuterSize());
      const auto nLevelsLocal = static_cast<unsigned long>(levelsIlu.GetOuterSize());
      unsigned long nColorsMax = 0, nLevelsMax = 0;
      SU2_MPI::Reduce(&nColorsLocal, &nColorsMax, 1, MPI_UNSIGNED_LONG, MPI_MAX, MASTER_NODE, SU2_MPI::GetComm());
      SU2_MPI::Reduce(&nLevelsLocal, &nLevelsMax, 1, MPI_UNSIGNED_LONG, MPI_MAX, MASTER_NODE, SU2_MPI::GetComm());

      const auto avgColorSizeLocal = static_cast<unsigned long>(std::lround(double(nPointDomain) / nColorsLocal));
      const auto avgLevelSizeLocal = static_cast<unsigned long>(std::lround(double(nPointDomain) / nLevelsLocal));
      unsigned long minAvgColorSize = 0, minAvgLevelSize = 0;
      SU2_MPI::Reduce(&avgColorSizeLocal, &minAvgColorSize, 1, MPI_UNSIGNED_LONG, MPI_MIN, MASTER_NODE,
                      SU2_MPI::GetComm());
      SU2_MPI::Reduce(&avgLevelSizeLocal, &minAvgLevelSize, 1, MPI_UNSIGNED_LONG, MPI_MIN, MASTER_NODE,
                      SU2_MPI::GetComm());

      static bool printed = false;
      if (rank == MASTER_NODE && !printed) {
        cout << "GPU ILU scheduling (worst rank):\n      " << nColorsMax << " colors for the factorization (~"
             << minAvgColorSize << " points/color on average),\n"
             << "      " << nLevelsMax << " levels for the triangular solves (~" << minAvgLevelSize
             << " points/level on average)." << endl;
        printed = true;
      }
    }
  }

  /*--- Preconditioners. ---*/

  if (iluNeeded) {
    allocAndInit(ilu.l, ilu.nnzL * nVar * nEqn);
    allocAndInit(ilu.d, nPointDomain * nVar * nEqn);
    allocAndInit(ilu.u, ilu.nnzU * nVar * nEqn);
  }

  if (diagNeeded) allocAndInit(invM, nPointDomain * nVar * nEqn);

  const bool anyPrecondOnDevice = useCuda && (jacobiOnDevice || luSgsOnDevice || iluNeeded);

  if (anyPrecondOnDevice) {
    if (nVar != nEqn) {
      SU2_MPI::Error("CUDA preconditioners require square blocks.", CURRENT_FUNCTION);
    }
    if (nVar * nVar > 1024) {
      SU2_MPI::Error("CUDA preconditioners use one thread per block entry, nVar is too large.", CURRENT_FUNCTION);
    }

    if (jacobiOnDevice || luSgsOnDevice) {
      dInvM = GPUMemoryAllocation::GpuAlloc<ScalarType, true>(nPointDomain * nVar * nEqn * sizeof(ScalarType));
    }

    /*--- Flattens a grouped sparse pattern (levels, colors) into a host ptr and device index arrays.
     * Used in ILU levels and colors, and LU-SGS levels---*/
    auto flattenGroupToDevice = [](const auto& grouped, std::vector<su2uint>& groupPtr, unsigned long reserveHint,
                                   unsigned long bound = ~0ul) {
      std::vector<su2uint> flatIdx;
      flatIdx.reserve(reserveHint);
      groupPtr.clear();
      groupPtr.push_back(0);
      for (auto group = 0ul; group < grouped.GetOuterSize(); ++group) {
        for (auto k = 0ul; k < grouped.GetNumNonZeros(group); ++k) {
          auto idx = grouped.GetInnerIdx(group, k);
          if (static_cast<unsigned long>(idx) >= bound)
            continue;  // prevent out of bounds in LU-SGS kernels if more than 1 mpi task
          flatIdx.push_back(static_cast<su2uint>(idx));
        }
        groupPtr.push_back(static_cast<su2uint>(flatIdx.size()));
      }
      return GPUMemoryAllocation::GpuAllocCpy(flatIdx.data(), flatIdx.size() * sizeof(su2uint));
    };

    if (luSgsOnDevice) {
      // get the zero-filled sparse pattern for the LU-SGS
      const auto& patLusgs = geometry->GetSparsePattern(type, 0);

      /*--- Compute the levels using the lower pattern for the forward pass and
       * reverse the levels for the backward pass. This works if L and U are symmetric, to be verified ---*/
      auto levelsLusgs = ComputeLevels(patLusgs.l);

      /*--- Flatten levelsLusgs. It drives both triangular solves on the device. ---*/
      dPrecondLevelIdx = flattenGroupToDevice(levelsLusgs, precondLevelPtr, nPointDomain, nPointDomain);
    }

    if (iluNeeded) {
      /*--- The factors are built and used on the device, only the pattern and the level table
       * are uploaded (once, here) because they do not change. ---*/
      gpuIlu.nnzL = ilu.nnzL;
      gpuIlu.nnzU = ilu.nnzU;
      gpuAllocAndInit(gpuIlu.d, nPointDomain * nVar * nEqn);
      gpuAllocAndInit(gpuIlu.l, ilu.nnzL * nVar * nEqn);
      gpuAllocAndInit(gpuIlu.u, ilu.nnzU * nVar * nEqn);
      gpuAllocAndCopy(gpuIlu.rowPtrL, ilu.rowPtrL, nPointDomain + 1);
      gpuAllocAndCopy(gpuIlu.colIndL, ilu.colIndL, ilu.nnzL);
      gpuAllocAndCopy(gpuIlu.rowPtrU, ilu.rowPtrU, nPointDomain + 1);
      gpuAllocAndCopy(gpuIlu.colIndU, ilu.colIndU, ilu.nnzU);

      /*--- Flatten the coloring, the index type differs from the one of the pattern. It drives
       * the factorization on the device. ---*/
      dIluColorIdx = flattenGroupToDevice(colorIlu, iluColorPtr, nPointDomain);

      /*--- Flatten levels_ilu the same way. It drives both triangular solves on the device. ---*/
      dPrecondLevelIdx = flattenGroupToDevice(levelsIlu, precondLevelPtr, nPointDomain);
    }
  }

  /*--- Thread parallel initialization. ---*/

  int numThreads = omp_get_max_threads();

  /*--- Set suitable chunk sizes for light static for loops, and heavy
   dynamic ones, such that threads are approximately evenly loaded. ---*/
  ompLightSize = ComputeStaticChunkSize(nPoint * nVar * nEqn, numThreads, OMP_MAX_SIZE_L);
  ompHeavySize = ComputeStaticChunkSize(nPointDomain, numThreads, OMP_MAX_SIZE_H);

  ompNumParts = config->GetLinearSolverPrecThreads();
  if (ompNumParts == 0) ompNumParts = numThreads;

  /*--- This is akin to the row_ptr. ---*/
  ompPartitions = new unsigned long[ompNumParts + 1];
  for (unsigned long i = 0; i <= ompNumParts; ++i) ompPartitions[i] = nPointDomain;

  /*--- Work estimate based on non-zeros to produce balanced partitions. ---*/

  /*--- Cumulative nnz up to row iPoint for the preconditioner's LDU pattern. ---*/
  auto nnzUpTo = [&](unsigned long iPoint) -> unsigned long {
    if (iluNeeded) return ilu.rowPtrL[iPoint] + iPoint + ilu.rowPtrU[iPoint];
    return mat.rowPtrL[iPoint] + iPoint + mat.rowPtrU[iPoint];
  };
  const auto nnzPrec = nnzUpTo(nPointDomain);
  const auto nnzPerPart = roundUpDiv(nnzPrec, ompNumParts);

  for (auto iPoint = 0ul, part = 0ul; iPoint < nPointDomain; ++iPoint) {
    if (nnzUpTo(iPoint) >= part * nnzPerPart) ompPartitions[part++] = iPoint;
  }

  for (unsigned long thread = 0; thread < ompNumParts; ++thread) {
    const auto begin = ompPartitions[thread];
    const auto end = ompPartitions[thread + 1];
    if (begin == end) {
      cout << "WARNING: Redundant thread has been detected. Performance could be impacted due to low number of nodes "
              "per thread."
           << endl;
      break;
    }
  }

  /*--- Generate MKL Kernels ---*/

#ifdef USE_MKL
  using mkl = mkl_jit_wrapper<ScalarType>;
  mkl::create_gemm(&MatrixMatrixProductJitter, MKL_ROW_MAJOR, MKL_NOTRANS, MKL_NOTRANS, nVar, nVar, nVar, 1.0, nVar,
                   nVar, 0.0, nVar);
  MatrixMatrixProductKernel = mkl::get_gemm(MatrixMatrixProductJitter);

  mkl::create_gemm(&MatrixVectorProductJitterBetaZero, MKL_COL_MAJOR, MKL_NOTRANS, MKL_NOTRANS, 1, nVar, nEqn, 1.0, 1,
                   nEqn, 0.0, 1);
  MatrixVectorProductKernelBetaZero = mkl::get_gemm(MatrixVectorProductJitterBetaZero);

  mkl::create_gemm(&MatrixVectorProductJitterBetaOne, MKL_COL_MAJOR, MKL_NOTRANS, MKL_NOTRANS, 1, nVar, nEqn, 1.0, 1,
                   nEqn, 1.0, 1);
  MatrixVectorProductKernelBetaOne = mkl::get_gemm(MatrixVectorProductJitterBetaOne);

  mkl::create_gemm(&MatrixVectorProductJitterAlphaMinusOne, MKL_COL_MAJOR, MKL_NOTRANS, MKL_NOTRANS, 1, nVar, nEqn,
                   -1.0, 1, nEqn, 1.0, 1);
  MatrixVectorProductKernelAlphaMinusOne = mkl::get_gemm(MatrixVectorProductJitterAlphaMinusOne);
#endif
}

template <class T>
void CSysMatrixComms::Initiate(const CSysVector<T>& x, CGeometry* geometry, const CConfig* config,
                               MpiQuantities commType) {
  SU2_ZONE_SCOPED
  if (geometry->nP2PSend == 0) return;

  /*--- Local variables ---*/

  const unsigned short countPerPoint = x.GetNVar();
  const auto mpiType = geometry->GetCommType<T>();

  /*--- Create a boolean for reversing the order of comms. ---*/

  const bool reverse = (commType == MpiQuantities::SOLUTION_MATRIXTRANS);

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  switch (commType) {
    case MpiQuantities::SOLUTION_MATRIX:
    case MpiQuantities::SOLUTION_MATRIXTRANS:
      break;
    default:
      SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.", CURRENT_FUNCTION);
      break;
  }

  /*--- Check to make sure we have created a large enough buffer
   for these comms during preprocessing. This is only for the su2double
   buffer. It will be reallocated whenever we find a larger count
   per point. After the first cycle of comms, this should be inactive. ---*/

  geometry->AllocateP2PComms(countPerPoint);

  /*--- Load the specified quantity from the solver into the generic
   communication buffer in the geometry class. ---*/

  /*--- Post all non-blocking recvs first before sends. ---*/

  geometry->PostP2PRecvs(geometry, config, mpiType, countPerPoint, reverse);

  for (auto iMessage = 0; iMessage < geometry->nP2PSend; iMessage++) {
    switch (commType) {
      case MpiQuantities::SOLUTION_MATRIX: {
        auto* bufDSend = geometry->GetP2PSendBuf<T>();

        /*--- Get the offset for the start of this message. ---*/

        const auto msgOffset = geometry->nPointP2PSend[iMessage];

        /*--- Total count can include multiple pieces of data per point. ---*/

        const auto nSend = (geometry->nPointP2PSend[iMessage + 1] - geometry->nPointP2PSend[iMessage]);

        SU2_OMP_FOR_STAT(CSysMatrix<T>::OMP_MIN_SIZE)
        for (auto iSend = 0; iSend < nSend; iSend++) {
          /*--- Get the local index for this communicated data. ---*/

          const auto iPoint = geometry->localPointP2PSend[msgOffset + iSend];

          /*--- Compute the offset in the recv buffer for this point. ---*/

          const auto bufOffset = (msgOffset + iSend) * countPerPoint;

          /*--- Load the buffer with the data to be sent. ---*/

          for (auto iVar = 0ul; iVar < x.GetNVar(); iVar++) bufDSend[bufOffset + iVar] = x(iPoint, iVar);
        }
        END_SU2_OMP_FOR
        break;
      }

      case MpiQuantities::SOLUTION_MATRIXTRANS: {
        /*--- We are going to communicate in reverse, so we use the
         recv buffer for the send instead. Also, all of the offsets
         and counts are derived from the recv data structures. ---*/
        auto* bufDSend = geometry->GetP2PRecvBuf<T>();

        /*--- Get the offset for the start of this message. ---*/

        const auto msgOffset = geometry->nPointP2PRecv[iMessage];

        /*--- Total count can include multiple pieces of data per point. ---*/

        const auto nSend = (geometry->nPointP2PRecv[iMessage + 1] - geometry->nPointP2PRecv[iMessage]);

        SU2_OMP_FOR_STAT(CSysMatrix<T>::OMP_MIN_SIZE)
        for (auto iSend = 0; iSend < nSend; iSend++) {
          /*--- Get the local index for this communicated data. Here we
           again use the recv structure to find the send point, since
           the usual recv points are now the senders in reverse mode. ---*/

          const auto iPoint = geometry->localPointP2PRecv[msgOffset + iSend];

          /*--- Compute the offset in the recv buffer for this point. ---*/

          const auto bufOffset = (msgOffset + iSend) * countPerPoint;

          /*--- Load the buffer with the data to be sent. ---*/

          for (auto iVar = 0ul; iVar < x.GetNVar(); iVar++) bufDSend[bufOffset + iVar] = x(iPoint, iVar);
        }
        END_SU2_OMP_FOR
        break;
      }

      default:
        SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.", CURRENT_FUNCTION);
        break;
    }

    /*--- Launch the point-to-point MPI send for this message. ---*/

    geometry->PostP2PSends(geometry, config, mpiType, countPerPoint, iMessage, reverse);
  }
}

template <class T>
void CSysMatrixComms::Complete(CSysVector<T>& x, CGeometry* geometry, const CConfig* config, MpiQuantities commType) {
  SU2_ZONE_SCOPED
  if (geometry->nP2PRecv == 0) return;

  /*--- Local variables ---*/

  const unsigned short countPerPoint = x.GetNVar();

  /*--- Global status so all threads can see the result of Waitany. ---*/
  static typename SelectMPIWrapper<T>::W::Status status;
  int ind;

  /*--- Store the data that was communicated into the appropriate
   location within the local class data structures. ---*/

  for (auto iMessage = 0; iMessage < geometry->nP2PRecv; iMessage++) {
    /*--- For efficiency, recv the messages dynamically based on
     the order they arrive. ---*/

    SU2_OMP_SAFE_GLOBAL_ACCESS(
        SelectMPIWrapper<T>::W::Waitany(geometry->nP2PRecv, geometry->GetP2PRecvReq<T>(), &ind, &status);)

    /*--- Once we have recv'd a message, get the source rank. ---*/

    const auto source = status.MPI_SOURCE;

    switch (commType) {
      case MpiQuantities::SOLUTION_MATRIX: {
        const auto* bufDRecv = geometry->GetP2PRecvBuf<T>();

        /*--- We know the offsets based on the source rank. ---*/

        const auto jRecv = geometry->p2PRecv2Neighbor[source];

        /*--- Get the offset for the start of this message. ---*/

        const auto msgOffset = geometry->nPointP2PRecv[jRecv];

        /*--- Get the number of packets to be received in this message. ---*/

        const auto nRecv = (geometry->nPointP2PRecv[jRecv + 1] - geometry->nPointP2PRecv[jRecv]);

        SU2_OMP_FOR_STAT(CSysMatrix<T>::OMP_MIN_SIZE)
        for (auto iRecv = 0; iRecv < nRecv; iRecv++) {
          /*--- Get the local index for this communicated data. ---*/

          const auto iPoint = geometry->localPointP2PRecv[msgOffset + iRecv];

          /*--- Compute the offset in the recv buffer for this point. ---*/

          const auto bufOffset = (msgOffset + iRecv) * countPerPoint;

          /*--- Store the data correctly depending on the quantity. ---*/

          for (auto iVar = 0ul; iVar < x.GetNVar(); iVar++)
            x(iPoint, iVar) = CSysMatrix<T>::template ActiveAssign<T>(bufDRecv[bufOffset + iVar]);
        }
        END_SU2_OMP_FOR
        break;
      }

      case MpiQuantities::SOLUTION_MATRIXTRANS: {
        /*--- We are going to communicate in reverse, so we use the
         send buffer for the recv instead. Also, all of the offsets
         and counts are derived from the send data structures. ---*/

        const auto* bufDRecv = geometry->GetP2PSendBuf<T>();

        /*--- We know the offsets based on the source rank. ---*/

        const auto jRecv = geometry->p2PSend2Neighbor[source];

        /*--- Get the offset for the start of this message. ---*/

        const auto msgOffset = geometry->nPointP2PSend[jRecv];

        /*--- Get the number of packets to be received in this message. ---*/

        const auto nRecv = (geometry->nPointP2PSend[jRecv + 1] - geometry->nPointP2PSend[jRecv]);

        SU2_OMP_FOR_STAT(CSysMatrix<T>::OMP_MIN_SIZE)
        for (auto iRecv = 0; iRecv < nRecv; iRecv++) {
          /*--- Get the local index for this communicated data. ---*/

          const auto iPoint = geometry->localPointP2PSend[msgOffset + iRecv];

          /*--- Compute the offset in the recv buffer for this point. ---*/

          const auto bufOffset = (msgOffset + iRecv) * countPerPoint;

          /*--- Update receiving point. ---*/

          for (auto iVar = 0ul; iVar < x.GetNVar(); iVar++)
            x(iPoint, iVar) += CSysMatrix<T>::template ActiveAssign<T>(bufDRecv[bufOffset + iVar]);
        }
        END_SU2_OMP_FOR
        break;
      }

      default:
        SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.", CURRENT_FUNCTION);
        break;
    }
  }

  /*--- Verify that all non-blocking point-to-point sends have finished.
   Note that this should be satisfied, as we have received all of the
   data in the loop above at this point. ---*/

#ifdef HAVE_MPI
  SU2_OMP_SAFE_GLOBAL_ACCESS(
      SelectMPIWrapper<T>::W::Waitall(geometry->nP2PSend, geometry->GetP2PSendReq<T>(), MPI_STATUS_IGNORE);)
#endif
}

template <class ScalarType>
void CSysMatrix<ScalarType>::QuantizeDiagonalBlocks() {
  SU2_ZONE_SCOPED

  if (!quantized_mode) return;

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      /*--- gpu.d is already on the device - HtDTransfer() uploads it unconditionally, since
       * Jacobi's own build needs the full precision diagonal regardless of quantization - so
       * quantize straight from it here instead of quantizing on the host and uploading the
       * result. ---*/
      SU2_DEVICE_REGION(QuantizeDiagonalBlocksGPU();)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- Q_LU_SGS / Q_JACOBI / Q_IDENTITY: L/U were quantized during assembly; only the diagonal needs quantization
   * now. ---*/
  SU2_OMP_FOR_DYN(ompHeavySize)
  for (auto i = 0ul; i < nPointDomain; ++i)
    QuantizeBlock(&mat.d[i * nVar * nVar], &q_scale.d[i * nVar], &q_blocks.d[i * nVar * nVar]);
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::SetValZero() {
  SU2_ZONE_SCOPED
  const auto nThreads = static_cast<unsigned long>(omp_get_num_threads());
  const auto iThread = static_cast<unsigned long>(omp_get_thread_num());

  auto zeroChunk = [&](auto* arr, unsigned long n) {
    if (n == 0) return;
    const auto chunk = roundUpDiv(n, nThreads);
    const auto begin = min<size_t>(chunk * iThread, n);
    const auto mySize = min<size_t>(chunk, n - begin) * sizeof(std::remove_pointer_t<decltype(arr)>);
    if (mySize) memset(&arr[begin], 0, mySize);
  };
  zeroChunk(mat.d, nPoint * nVar * nEqn);
  if (!quantized_mode) {
    zeroChunk(mat.l, mat.nnzL * nVar * nEqn);
    zeroChunk(mat.u, mat.nnzU * nVar * nEqn);
  } else {
    zeroChunk(q_scale.l, mat.nnzL * nVar);
    zeroChunk(q_scale.u, mat.nnzL * nVar);
    zeroChunk(q_blocks.l, mat.nnzL * nVar * nEqn);
    zeroChunk(q_blocks.u, mat.nnzU * nVar * nEqn);
  }
  SU2_OMP_BARRIER
}

template <class ScalarType>
void CSysMatrix<ScalarType>::SetValDiagonalZero() {
  SU2_ZONE_SCOPED
  SU2_OMP_FOR_STAT(ompHeavySize)
  for (auto iVar = 0ul; iVar < nPointDomain * nVar * nEqn; ++iVar) mat.d[iVar] = 0;
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::GaussElimination(ScalarType* matrix, ScalarType* vec) const {
#ifdef USE_MKL_LAPACK
  // With MKL_DIRECT_CALL enabled, this is significantly faster than native code on Intel Architectures.
  lapack_int ipiv[MAXNVAR];
  if constexpr (std::is_same_v<ScalarType, double>) {
    LAPACKE_dgetrf(LAPACK_ROW_MAJOR, nVar, nVar, matrix, nVar, ipiv);
    LAPACKE_dgetrs(LAPACK_ROW_MAJOR, 'N', nVar, 1, matrix, nVar, ipiv, vec, 1);
  } else {
    static_assert(std::is_same_v<ScalarType, float>, "ScalarType not handled");
    LAPACKE_sgetrf(LAPACK_ROW_MAJOR, nVar, nVar, matrix, nVar, ipiv);
    LAPACKE_sgetrs(LAPACK_ROW_MAJOR, 'N', nVar, 1, matrix, nVar, ipiv, vec, 1);
  }
#else
#define A(I, J) matrix[(I)*nVar + (J)]

  /*--- Transform system in Upper Matrix ---*/

  for (auto iVar = 1ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < iVar; jVar++) {
      /*--- Regularize pivot if too small to prevent divide-by-zero ---*/
      RegularizePivot(A(jVar, jVar), jVar, jVar, "DEBUG GaussElimination");

      ScalarType weight = A(iVar, jVar) / A(jVar, jVar);

      for (auto kVar = jVar; kVar < nVar; kVar++) A(iVar, kVar) -= weight * A(jVar, kVar);
      vec[iVar] -= weight * vec[jVar];
    }
  }

  /*--- Backwards substitution ---*/
  for (auto iVar = nVar; iVar > 0ul;) {
    iVar--;  // unsigned type
    for (auto jVar = iVar + 1; jVar < nVar; jVar++) vec[iVar] -= A(iVar, jVar) * vec[jVar];

    /*--- Regularize diagonal if too small ---*/
    RegularizePivot(A(iVar, iVar), iVar, iVar, "DEBUG GaussElimination backsubst");

    vec[iVar] /= A(iVar, iVar);
  }
#undef A
#endif
}

template <class ScalarType>
void CSysMatrix<ScalarType>::MatrixInverse(ScalarType* matrix, ScalarType* inverse) const {
  /*--- This is a generalization of Gaussian elimination for multiple rhs' (the basis vectors).
   We could call "GaussElimination" multiple times or fully generalize it for multiple rhs,
   the performance of both routines would suffer in both cases without the use of exotic templating.
   And so it feels reasonable to have some duplication here. ---*/

  assert((matrix != inverse) && "Output cannot be the same as the input.");

  /*--- Inversion ---*/
#ifdef USE_MKL_LAPACK
  // With MKL_DIRECT_CALL enabled, this is significantly faster than native code on Intel Architectures.
#define M(I, J) inverse[(I)*nVar + (J)]

  /*--- Initialize the inverse with the identity, LAPACKE_?getrs solves for it as the rhs. ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    for (auto jVar = 0ul; jVar < nVar; jVar++) M(iVar, jVar) = ScalarType(iVar == jVar);
#undef M

  lapack_int ipiv[MAXNVAR];
  if constexpr (std::is_same_v<ScalarType, double>) {
    LAPACKE_dgetrf(LAPACK_ROW_MAJOR, nVar, nVar, matrix, nVar, ipiv);
    LAPACKE_dgetrs(LAPACK_ROW_MAJOR, 'N', nVar, nVar, matrix, nVar, ipiv, inverse, nVar);
  } else {
    static_assert(std::is_same_v<ScalarType, float>, "ScalarType not handled");
    LAPACKE_sgetrf(LAPACK_ROW_MAJOR, nVar, nVar, matrix, nVar, ipiv);
    LAPACKE_sgetrs(LAPACK_ROW_MAJOR, 'N', nVar, nVar, matrix, nVar, ipiv, inverse, nVar);
  }
#else
  /*--- Shared with the device implementation, see CMatrixInverse.hpp. ---*/
  SU2_LinAlg::MatrixInverse(nVar, matrix, inverse);
#endif
}

template <class ScalarType>
void CSysMatrix<ScalarType>::DeleteValsRowi(unsigned long block_i, unsigned long row) {
  SU2_ZONE_SCOPED
  const auto blkSz = nVar * nEqn;

  auto* d = &mat.d[block_i * blkSz];
  for (auto iVar = 0u; iVar < nEqn; iVar++) d[row * nEqn + iVar] = 0.0;
  d[row * nEqn + row] = 1.0;

  if (quantized_mode) {
    for (auto k = mat.rowPtrL[block_i]; k < mat.rowPtrL[block_i + 1]; ++k) {
      for (auto iVar = 0u; iVar < nEqn; iVar++) q_blocks.l[k * blkSz + row * nEqn + iVar] = 0;
    }
    for (auto k = mat.rowPtrU[block_i]; k < mat.rowPtrU[block_i + 1]; ++k) {
      for (auto iVar = 0u; iVar < nEqn; iVar++) q_blocks.u[k * blkSz + row * nEqn + iVar] = 0;
    }
  } else {
    for (auto k = mat.rowPtrL[block_i]; k < mat.rowPtrL[block_i + 1]; ++k) {
      for (auto iVar = 0u; iVar < nEqn; iVar++) mat.l[k * blkSz + row * nEqn + iVar] = 0;
    }
    for (auto k = mat.rowPtrU[block_i]; k < mat.rowPtrU[block_i + 1]; ++k) {
      for (auto iVar = 0u; iVar < nEqn; iVar++) mat.u[k * blkSz + row * nEqn + iVar] = 0;
    }
  }
}

template <class ScalarType>
void CSysMatrix<ScalarType>::MatrixVectorProduct(const CSysVector<ScalarType>& vec, CSysVector<ScalarType>& prod,
                                                 CGeometry* geometry, const CConfig* config) const {
  SU2_ZONE_SCOPED

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      BEGIN_SU2_DEVICE_REGION
      MatrixVectorProductGPU(vec, prod, geometry, config);
      END_SU2_DEVICE_REGION
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- Some checks for consistency between CSysMatrix and the CSysVector<ScalarType>s ---*/
#ifndef NDEBUG
  if ((nEqn != vec.GetNVar()) || (nVar != prod.GetNVar())) {
    SU2_MPI::Error("nVar values incompatible.", CURRENT_FUNCTION);
  }
  if (nPoint != prod.GetNBlk()) {
    SU2_MPI::Error("nPoint and nBlk values incompatible.", CURRENT_FUNCTION);
  }
#endif

  /*--- OpenMP parallelization. First need to make view of vectors
   *    consistent, a barrier is implicit at the end of FOR section
   *    (and it is required before master thread communicates). ---*/

  SU2_OMP_BARRIER

  if (quantized_mode) {
    SU2_OMP_FOR_DYN(ompHeavySize)
    for (auto rowI = 0ul; rowI < nPointDomain; rowI++) {
      QuantizedRowProduct(vec, rowI, &prod[rowI * nVar]);
    }
    END_SU2_OMP_FOR
  } else {
    SU2_OMP_FOR_DYN(ompHeavySize)
    for (auto rowI = 0ul; rowI < nPointDomain; rowI++) {
      RowProduct(vec, rowI, &prod[rowI * nVar]);
    }
    END_SU2_OMP_FOR
  }

  /*--- MPI Parallelization. ---*/

  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);
}

template <class ScalarType>
void CSysMatrix<ScalarType>::BuildJacobiPreconditioner() {
  SU2_ZONE_SCOPED

  /*--- Independent of invM (reads/quantizes mat.d, a no-op unless quantized_mode); done first,
   * unconditionally, so it runs whichever branch below builds invM (in particular the
   * jacobi_on_device one, which returns early). ---*/
  QuantizeDiagonalBlocks();

  if (jacobiOnDevice) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(BuildJacobiPreconditionerGPU();)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- Build Jacobi preconditioner (M = D), compute and store the inverses of the diagonal blocks. ---*/
  SU2_OMP_FOR_DYN(ompHeavySize)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++)
    InverseDiagonalBlock(iPoint, &(invM[iPoint * nVar * nVar]));
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeJacobiPreconditioner(const CSysVector<ScalarType>& vec,
                                                         CSysVector<ScalarType>& prod, CGeometry* geometry,
                                                         const CConfig* config) const {
  SU2_ZONE_SCOPED

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(ComputeJacobiPreconditionerGPU(vec, prod, geometry, config);)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- Apply Jacobi preconditioner, y = D^{-1} * x, the inverse of the diagonal is already known. ---*/
  SU2_OMP_BARRIER
  SU2_OMP_FOR_DYN(ompHeavySize)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++)
    MatrixVectorProduct(&(invM[iPoint * nVar * nVar]), &vec[iPoint * nVar], &prod[iPoint * nVar]);
  END_SU2_OMP_FOR

  /*--- MPI Parallelization ---*/
  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);
}

template <class ScalarType>
void CSysMatrix<ScalarType>::BuildILUPreconditioner() {
  SU2_ZONE_SCOPED

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(BuildILUPreconditionerGPU();)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  const auto blockSize = nVar * nVar;
  ScalarType Lij[MAXNVAR * MAXNVAR], lijUjk[MAXNVAR * MAXNVAR];

  /*--- Helper to copy block matrix to compute factorization in-place. ---*/
  auto initIluRow = [&](const auto iPoint) {
    MatrixCopy(&mat.d[iPoint * blockSize], &ilu.d[iPoint * blockSize]);

    if (iluFillIn == 0) {
      /*--- ILU0: Same sparse pattern, copy L and U blocks directly. ---*/
      auto copy = [&](const su2uint* rowPtr, const ScalarType* mat, ScalarType* ilu) {
        const unsigned long begin = rowPtr[iPoint] * blockSize;
        const unsigned long end = rowPtr[iPoint + 1] * blockSize;
        SU2_OMP_SIMD
        for (auto k = begin; k < end; ++k) ilu[k] = mat[k];
      };
      copy(ilu.rowPtrL, mat.l, ilu.l);
      copy(ilu.rowPtrU, mat.u, ilu.u);
      return;
    }
    /*--- ILUn: Merge-scan L and U via shared lambda. ---*/
    auto scatterPart = [&](const su2uint* matRowPtr, const su2uint* matColInd, const ScalarType* matVals,
                           const su2uint* iluRowPtr, const su2uint* iluColInd, ScalarType* iluVals) {
      auto km = matRowPtr[iPoint], kmEnd = matRowPtr[iPoint + 1];
      for (auto k = iluRowPtr[iPoint]; k < iluRowPtr[iPoint + 1]; ++k) {
        const auto jPoint = iluColInd[k];
        while (km < kmEnd && matColInd[km] < jPoint) ++km;
        if (km < kmEnd && matColInd[km] == jPoint) {
          MatrixCopy(&matVals[km * blockSize], &iluVals[k * blockSize]);
        } else {
          ZeroMatrix(&iluVals[k * blockSize]);
        }
      }
    };
    scatterPart(mat.rowPtrL, mat.colIndL, mat.l, ilu.rowPtrL, ilu.colIndL, ilu.l);
    scatterPart(mat.rowPtrU, mat.colIndU, mat.u, ilu.rowPtrU, ilu.colIndU, ilu.u);
  };

  /*--- Update one row of the LU matrix. ---*/
  auto buildIluRow = [&](const auto iPoint, const auto begin, const auto end) {
    /*--- For this row (unknown), loop over its lower diagonal entries. ---*/

    for (auto kl = ilu.rowPtrL[iPoint]; kl < ilu.rowPtrL[iPoint + 1]; ++kl) {
      /*--- jPoint is the column index (jPoint < iPoint). ---*/

      const auto jPoint = ilu.colIndL[kl];

      /*--- We only care about the sub matrix within "begin" and "end-1". ---*/

      if (jPoint < begin) continue;

      /*--- Multiply the block by the inverse of the corresponding diagonal block. ---*/

      auto* blockIj = &ilu.l[kl * blockSize];
      const auto* invUjj = &ilu.d[jPoint * blockSize];
      MatrixMatrixProduct(blockIj, invUjj, Lij);

      /*--- Lij holds Aij*inv(Ujj). Jump to the upper part of the jPoint row. ---*/

      for (auto ku = ilu.rowPtrU[jPoint]; ku < ilu.rowPtrU[jPoint + 1]; ++ku) {
        /*--- Get the column index (kPoint > jPoint). ---*/

        const auto kPoint = ilu.colIndU[ku];
        if (kPoint >= end) break;

        /*--- If Aik exists, update it: Aik -= Lij * ujk ---*/

        auto* blockIk = GetBlockILUMatrix(iPoint, kPoint);
        if (blockIk == nullptr) continue;

        const auto* ujk = &ilu.u[ku * blockSize];
        MatrixMatrixProduct(Lij, ujk, lijUjk);
        MatrixSubtraction(blockIk, lijUjk, blockIk);
      }

      /*--- Store Lij in the lower triangular part. ---*/
      MatrixCopy(Lij, blockIj);
    }

    /*--- Invert the diagonal entry, Uii, for the next rows. ---*/
    InvertDiagonalBlockILUMatrix(iPoint);
  };

  if (levelsIlu.empty()) {
    /*--- Each OMP thread will work on the submatrix defined from
     * row/col "begin" to row/col "end-1" (i.e. the range [begin,end[).
     * Which is exactly what the MPI-only implementation does. ---*/
    SU2_OMP_FOR_STAT(1)
    for (unsigned long thread = 0; thread < ompNumParts; ++thread) {
      const auto begin = ompPartitions[thread];
      const auto end = ompPartitions[thread + 1];
      if (begin == end) continue;

      initIluRow(begin);
      InvertDiagonalBlockILUMatrix(begin);

      for (auto iPoint = begin + 1; iPoint < end; iPoint++) {
        initIluRow(iPoint);
        buildIluRow(iPoint, begin, end);
      }
    }
    END_SU2_OMP_FOR
  } else {
    /*--- OMP threads work on each level together before moving to the next.
     * Levels are determined such that rows in a level only depend on rows
     * from previous levels. ---*/

    SU2_OMP_FOR_(schedule(static))
    for (auto k = 0ul; k < levelsIlu.GetNumNonZeros(0); ++k) {
      const auto iPoint = levelsIlu.GetInnerIdx(0, k);
      initIluRow(iPoint);
      InvertDiagonalBlockILUMatrix(iPoint);
    }
    END_SU2_OMP_FOR

    for (auto level = 1ul; level < levelsIlu.GetOuterSize(); ++level) {
      SU2_OMP_FOR_(schedule(static))
      for (auto k = 0ul; k < levelsIlu.GetNumNonZeros(level); ++k) {
        const auto iPoint = levelsIlu.GetInnerIdx(level, k);
        initIluRow(iPoint);
        buildIluRow(iPoint, 0ul, nPointDomain);
      }
      END_SU2_OMP_FOR
    }
  }
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeILUPreconditioner(const CSysVector<ScalarType>& vec, CSysVector<ScalarType>& prod,
                                                      CGeometry* geometry, const CConfig* config) const {
  SU2_ZONE_SCOPED

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(ComputeILUPreconditionerGPU(vec, prod);)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- Coherent view of vectors. ---*/
  SU2_OMP_BARRIER

  const auto blockSize = nVar * nVar;

  /*--- Forward solve the system using the lower matrix entries
   * that were computed and stored during the ILU preprocessing.
   * Note that we are overwriting the prod vector as we go. ---*/

  auto forwardSolve = [&](const auto iPoint, const auto begin) {
    for (auto iVar = 0ul; iVar < nVar; ++iVar) prod(iPoint, iVar) = vec(iPoint, iVar);

    for (auto kl = ilu.rowPtrL[iPoint]; kl < ilu.rowPtrL[iPoint + 1]; ++kl) {
      const auto jPoint = ilu.colIndL[kl];
      if (jPoint < begin) continue;
      MatrixVectorProductSub(&ilu.l[kl * blockSize], &prod[jPoint * nVar], &prod[iPoint * nVar]);
    }
  };

  auto backwardSolve = [&](const auto iPoint, const auto end) {
    ScalarType auxVec[MAXNVAR];
    for (auto iVar = 0ul; iVar < nVar; ++iVar) auxVec[iVar] = prod(iPoint, iVar);

    const auto* invUii = &ilu.d[iPoint * blockSize];

    for (auto ku = ilu.rowPtrU[iPoint]; ku < ilu.rowPtrU[iPoint + 1]; ++ku) {
      const auto jPoint = ilu.colIndU[ku];
      if (jPoint >= end) break;
      const auto* blockIj = &ilu.u[ku * blockSize];
      MatrixVectorProductSub(blockIj, &prod[jPoint * nVar], auxVec);
    }

    MatrixVectorProduct(invUii, auxVec, &prod[iPoint * nVar]);
  };

  if (levelsIlu.empty()) {
    SU2_OMP_FOR_STAT(1)
    for (unsigned long thread = 0; thread < ompNumParts; ++thread) {
      const auto begin = ompPartitions[thread];
      const auto end = ompPartitions[thread + 1];
      if (begin == end) continue;

      for (auto iPoint = begin; iPoint < end; ++iPoint) {
        forwardSolve(iPoint, begin);
      }
      for (auto iPoint = end; iPoint > begin;) {
        --iPoint;  // unsigned type
        backwardSolve(iPoint, end);
      }
    }
    END_SU2_OMP_FOR
  } else {
    for (auto level = 0ul; level < levelsIlu.GetOuterSize(); ++level) {
      SU2_OMP_FOR_(schedule(static))
      for (auto k = 0ul; k < levelsIlu.GetNumNonZeros(level); ++k) {
        const auto iPoint = levelsIlu.GetInnerIdx(level, k);
        forwardSolve(iPoint, 0ul);
      }
      END_SU2_OMP_FOR
    }
    for (auto level = levelsIlu.GetOuterSize(); level > 0;) {
      --level;  // unsigned type
      SU2_OMP_FOR_(schedule(static))
      for (auto k = 0ul; k < levelsIlu.GetNumNonZeros(level); ++k) {
        const auto iPoint = levelsIlu.GetInnerIdx(level, k);
        backwardSolve(iPoint, nPointDomain);
      }
      END_SU2_OMP_FOR
    }
  }

  /*--- MPI Parallelization ---*/

  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);
}

template <class ScalarType>
void CSysMatrix<ScalarType>::BuildLUSGSPreconditioner() {
  SU2_ZONE_SCOPED

  /*--- Quantize diagonal blocks if mode is active ---*/
  QuantizeDiagonalBlocks();

  /*--- if on GPU, precompute the inverse of the diagonal D. Otherwise, this is a no-op ---*/
  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(BuildLU_SGSPreconditionerGPU();)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeLUSGSPreconditioner(const CSysVector<ScalarType>& vec, CSysVector<ScalarType>& prod,
                                                        CGeometry* geometry, const CConfig* config) const {
  SU2_ZONE_SCOPED

  /*--- First part of the symmetric iteration: (D+L).x* = b ---*/
  ComputeLUSGSPreconditionerForward(vec, prod);

  /*--- MPI Parallelization ---*/

  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);

  /*--- Second part of the symmetric iteration: (D+U).x_(1) = D.x* ---*/
  ComputeLUSGSPreconditionerBackward(prod);

  /*--- MPI Parallelization ---*/

  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeLUSGSPreconditionerForward(const CSysVector<ScalarType>& vec,
                                                               CSysVector<ScalarType>& prod) const {
  SU2_ZONE_SCOPED

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(ComputeLU_SGSForwardGPU(vec, prod);)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- First part of the symmetric iteration: (D+L).x* = b ---*/

  /*--- Coherent view of vectors. ---*/
  SU2_OMP_BARRIER

  /*--- OpenMP Parallelization ---*/
  SU2_OMP_FOR_STAT(1)
  for (unsigned long thread = 0; thread < ompNumParts; ++thread) {
    const auto begin = ompPartitions[thread];
    const auto end = ompPartitions[thread + 1];
    if (begin == end) continue;

    /*--- Each thread will work on the submatrix defined from row/col "begin"
     *    to row/col "end-1", except the last thread that also considers halos.
     *    This is NOT exactly equivalent to the MPI implementation on the same
     *    number of domains, for that we would need to define "thread-halos". ---*/

    ScalarType lowProd[MAXNVAR];

    if (quantized_mode) {
      for (auto iPoint = begin; iPoint < end; ++iPoint) {
        auto idx = iPoint * nVar;
        QuantizedLowerProduct(prod, iPoint, begin, lowProd);
        VectorSubtraction(&vec[idx], lowProd, &prod[idx]);
        QuantizedGaussElimination(iPoint, &prod[idx]);
      }
    } else {
      for (auto iPoint = begin; iPoint < end; ++iPoint) {
        auto idx = iPoint * nVar;
        LowerProduct(prod, iPoint, begin, lowProd);         // Compute L.x*
        VectorSubtraction(&vec[idx], lowProd, &prod[idx]);  // Compute y = b - L.x*
        GaussElimination(iPoint, &prod[idx]);               // Solve D.x* = y
      }
    }
  }
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeLUSGSPreconditionerBackward(CSysVector<ScalarType>& prod) const {
  SU2_ZONE_SCOPED

  /*--- Second part of the symmetric iteration: (D+U).x_(1) = D.x* ---*/

  if (useCuda) {
#ifdef SU2_ENABLE_CUDA_KERNELS
    if constexpr (su2_gpu_capable_v<ScalarType>) {
      SU2_DEVICE_REGION(ComputeLU_SGSBackwardGPU(prod);)
      return;
    } else {
      GPUNotAvailable(CURRENT_FUNCTION);
    }
#else
    GPUNotAvailable(CURRENT_FUNCTION);
#endif
  }

  /*--- OpenMP Parallelization ---*/
  SU2_OMP_FOR_STAT(1)
  for (unsigned long thread = 0; thread < ompNumParts; ++thread) {
    const auto begin = ompPartitions[thread];
    const auto rowEnd = ompPartitions[thread + 1];
    if (begin == rowEnd) continue;

    ScalarType upProd[MAXNVAR], diaProd[MAXNVAR];

    if (quantized_mode) {
      for (auto iPoint = rowEnd; iPoint > begin;) {
        iPoint--;
        auto idx = iPoint * nVar;
        QuantizedDiagonalProduct(prod, iPoint, diaProd);
        QuantizedUpperProduct(prod, iPoint, rowEnd, upProd);
        VectorSubtraction(diaProd, upProd, &prod[idx]);
        QuantizedGaussElimination(iPoint, &prod[idx]);
      }
    } else {
      for (auto iPoint = rowEnd; iPoint > begin;) {
        iPoint--;  // because of unsigned type
        auto idx = iPoint * nVar;
        DiagonalProduct(prod, iPoint, diaProd);          // Compute D.x*
        UpperProduct(prod, iPoint, rowEnd, upProd);      // Compute U.x_(n+1)
        VectorSubtraction(diaProd, upProd, &prod[idx]);  // Compute y = D.x*-U.x_(n+1)
        GaussElimination(iPoint, &prod[idx]);            // Solve D.x* = y
      }
    }
  }
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::BuildLineletPreconditioner(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  BuildJacobiPreconditioner();

  /*--- Allocate working vectors if not done yet. ---*/
  if (!lineletUpper.empty()) return;

  const auto nThreads = omp_get_max_threads();

  /*--- The linelet info must be computed on all ranks (it is collective), and the working vectors
   * must be allocated even if this rank has no linelets (e.g. partitions away from walls). ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    geometry->GetLineletInfo(config);
    lineletUpper.resize(nThreads);
    lineletVector.resize(nThreads);
    lineletInvDiag.resize(nThreads);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  SU2_OMP_FOR_STAT(1)
  for (int iThread = 0; iThread < nThreads; ++iThread) {
    const auto size = CGeometry::CLineletInfo::MAX_LINELET_POINTS;
    lineletUpper[iThread].resize(size, nullptr);
    lineletVector[iThread].resize(size * nVar, 0.0);
    lineletInvDiag[iThread].resize(size * nVar * nVar, 0.0);
  }
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeLineletPreconditioner(const CSysVector<ScalarType>& vec,
                                                          CSysVector<ScalarType>& prod, CGeometry* geometry,
                                                          const CConfig* config) const {
  SU2_ZONE_SCOPED
  /*--- Coherent view of vectors. ---*/
  SU2_OMP_BARRIER

  const auto& li = geometry->GetLineletInfo(config);

  /*--- Jacobi preconditioning where there are no linelets. ---*/

  SU2_OMP_FOR_(schedule(dynamic, ompHeavySize) SU2_NOWAIT)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++)
    if (li.lineletIdx[iPoint] == CGeometry::CLineletInfo::NO_LINELET)
      MatrixVectorProduct(&(invM[iPoint * nVar * nVar]), &vec[iPoint * nVar], &prod[iPoint * nVar]);
  END_SU2_OMP_FOR

  /*--- Solve the tridiagonal systems for the linelets. ---*/

  SU2_OMP_FOR_DYN(1)
  for (auto iLinelet = 0ul; iLinelet < li.linelets.size(); iLinelet++) {
    /*--- Get references to the working vectors allocated for this thread. ---*/

    const int thread = omp_get_thread_num();
    auto& valLineletUpper = lineletUpper[thread];
    auto& valLineletInvDiag = lineletInvDiag[thread];
    auto& valLineletVector = lineletVector[thread];

    /*--- Initialize the solution vector with the rhs ---*/

    const auto nElem = li.linelets[iLinelet].size();

    for (auto iElem = 0ul; iElem < nElem; iElem++) {
      const auto iPoint = li.linelets[iLinelet][iElem];
      for (auto iVar = 0ul; iVar < nVar; iVar++) valLineletVector[iElem * nVar + iVar] = vec[iPoint * nVar + iVar];
    }

    /*--- Forward pass, eliminate lower entries, modify diagonal and rhs. ---*/

    /*--- Small temporaries. ---*/
    ScalarType auxBlock[MAXNVAR * MAXNVAR], auxVector[MAXNVAR];

    /*--- Copy diagonal block for first point in this linelet. ---*/
    MatrixCopy(&mat.d[li.linelets[iLinelet][0] * nVar * nEqn], valLineletInvDiag.data());

    for (auto iElem = 1ul; iElem < nElem; iElem++) {
      /*--- Setup pointers to required matrices and vectors ---*/
      const auto im1Point = li.linelets[iLinelet][iElem - 1];
      const auto iPoint = li.linelets[iLinelet][iElem];

      const auto* d = GetBlock(iPoint, iPoint);
      const auto* l = GetBlock(iPoint, im1Point);
      const auto* u = GetBlock(im1Point, iPoint);

      auto* invDm1 = &valLineletInvDiag[(iElem - 1) * nVar * nVar];
      auto* dPrime = &valLineletInvDiag[iElem * nVar * nVar];
      auto* bPrime = &valLineletVector[iElem * nVar];

      /*--- Invert previous modified diagonal ---*/
      MatrixCopy(invDm1, auxBlock);
      MatrixInverse(auxBlock, invDm1);

      /*--- Left-multiply by lower block to obtain the weight ---*/
      MatrixMatrixProduct(l, invDm1, auxBlock);

      /*--- Multiply weight by upper block to modify current diagonal ---*/
      MatrixMatrixProduct(auxBlock, u, dPrime);
      MatrixSubtraction(d, dPrime, dPrime);

      /*--- Update the rhs ---*/
      MatrixVectorProduct(auxBlock, &valLineletVector[(iElem - 1) * nVar], auxVector);
      VectorSubtraction(bPrime, auxVector, bPrime);

      /*--- Cache upper block pointer for the backward substitution phase ---*/
      valLineletUpper[iElem - 1] = u;
    }

    /*--- Backwards substitution, LineletVector becomes the solution ---*/

    /*--- x_n = d_n^{-1} * b_n ---*/
    GaussElimination(&valLineletInvDiag[(nElem - 1) * nVar * nVar], &valLineletVector[(nElem - 1) * nVar]);

    /*--- x_i = d_i^{-1}*(b_i - u_i*x_{i+1}) ---*/
    for (auto iElem = nElem - 1; iElem > 0; --iElem) {
      const auto* invDm1 = &valLineletInvDiag[(iElem - 1) * nVar * nVar];
      MatrixVectorProduct(valLineletUpper[iElem - 1], &valLineletVector[iElem * nVar], auxVector);
      VectorSubtraction(&valLineletVector[(iElem - 1) * nVar], auxVector, auxVector);
      MatrixVectorProduct(invDm1, auxVector, &valLineletVector[(iElem - 1) * nVar]);
    }

    /*--- Copy results to product vector ---*/

    for (auto iElem = 0ul; iElem < nElem; iElem++) {
      const auto iPoint = li.linelets[iLinelet][iElem];
      for (auto iVar = 0ul; iVar < nVar; iVar++) prod[iPoint * nVar + iVar] = valLineletVector[iElem * nVar + iVar];
    }
  }
  END_SU2_OMP_FOR

  /*--- MPI Parallelization ---*/

  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputeResidual(const CSysVector<ScalarType>& sol, const CSysVector<ScalarType>& f,
                                             CSysVector<ScalarType>& res) const {
  SU2_ZONE_SCOPED
  SU2_OMP_BARRIER
  SU2_OMP_FOR_DYN(ompHeavySize)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    ScalarType auxVec[MAXNVAR];
    RowProduct(sol, iPoint, auxVec);
    VectorSubtraction(auxVec, &f[iPoint * nVar], &res[iPoint * nVar]);
  }
  END_SU2_OMP_FOR
}

template <class ScalarType>
template <class OtherType>
void CSysMatrix<ScalarType>::EnforceSolutionAtNode(const unsigned long node_i, const OtherType* x_i,
                                                   CSysVector<OtherType>& b) {
  SU2_ZONE_SCOPED
  /*--- Eliminate the row associated with node i (Block_ii = I and all other Block_ij = 0).
   *    To preserve eventual symmetry, also attempt to eliminate the column, if the sparse pattern is not
   *    symmetric the entire column may not be eliminated, the result (matrix and vector) is still correct.
   *    The vector is updated with the product of column i by the known (enforced) solution at node i. ---*/

  /*--- Visit off-diagonal columns (L then U; diagonal is handled by SetVal2Diag outside). ---*/
  auto processOffDiag = [&](unsigned long nodeJ) {
    auto bij = GetBlock(node_i, nodeJ);
    auto bji = GetBlock(nodeJ, node_i);
    if (bji == nullptr) {
      nodeJ = node_i;
      bji = bij;
    }
    for (auto iVar = 0ul; iVar < nVar; ++iVar) {
      for (auto jVar = 0ul; jVar < nVar; ++jVar) {
        b[nodeJ * nVar + iVar] -= bji[iVar * nVar + jVar] * x_i[jVar];
        bij[iVar * nVar + jVar] = bji[iVar * nVar + jVar] = 0.0;
      }
    }
  };
  for (auto k = mat.rowPtrL[node_i]; k < mat.rowPtrL[node_i + 1]; ++k) processOffDiag(mat.colIndL[k]);
  for (auto k = mat.rowPtrU[node_i]; k < mat.rowPtrU[node_i + 1]; ++k) processOffDiag(mat.colIndU[k]);

  /*--- Set the diagonal block to the identity. ---*/
  SetVal2Diag(node_i, 1.0);

  /*--- Set known solution in rhs vector. ---*/
  b.SetBlock(node_i, x_i);
}

template <class ScalarType>
template <class OtherType>
void CSysMatrix<ScalarType>::EnforceZeroProjection(unsigned long node_i, const OtherType* n, CSysVector<OtherType>& b) {
  SU2_ZONE_SCOPED

  /*--- Visit all columns (L, diagonal, U) of row node_i. ---*/
  auto processCol = [&](unsigned long nodeJ, bool isDiag) {
    auto bij = GetBlock(node_i, nodeJ);
    auto bji = GetBlock(nodeJ, node_i);
    ScalarType nbn{};
    if (bji != nullptr) {
      for (auto iVar = 0ul; iVar < nVar; ++iVar) {
        ScalarType proj{};
        for (auto jVar = 0ul; jVar < nVar; ++jVar) proj += bji[iVar * nVar + jVar] * PassiveAssign(n[jVar]);
        for (auto jVar = 0ul; jVar < nVar; ++jVar) bji[iVar * nVar + jVar] -= proj * PassiveAssign(n[jVar]);
        nbn += proj * PassiveAssign(n[iVar]);
      }
    }
    for (auto jVar = 0ul; jVar < nVar; ++jVar) {
      ScalarType proj{};
      for (auto iVar = 0ul; iVar < nVar; ++iVar) proj += bij[iVar * nVar + jVar] * PassiveAssign(n[iVar]);
      for (auto iVar = 0ul; iVar < nVar; ++iVar) bij[iVar * nVar + jVar] -= proj * PassiveAssign(n[iVar]);
    }
    if (isDiag) {
      for (auto iVar = 0ul; iVar < nVar; ++iVar)
        for (auto jVar = 0ul; jVar < nVar; ++jVar)
          bij[iVar * nVar + jVar] += PassiveAssign(n[iVar]) * nbn * PassiveAssign(n[jVar]);
    }
  };
  for (auto k = mat.rowPtrL[node_i]; k < mat.rowPtrL[node_i + 1]; ++k) processCol(mat.colIndL[k], false);
  processCol(node_i, true);
  for (auto k = mat.rowPtrU[node_i]; k < mat.rowPtrU[node_i + 1]; ++k) processCol(mat.colIndU[k], false);

  OtherType proj{};
  for (auto iVar = 0ul; iVar < nVar; ++iVar) proj += b(node_i, iVar) * n[iVar];
  for (auto iVar = 0ul; iVar < nVar; ++iVar) b(node_i, iVar) -= proj * n[iVar];
}

template <class ScalarType>
void CSysMatrix<ScalarType>::SetDiagonalAsColumnSum() {
  SU2_ZONE_SCOPED
  const auto blkSz = nVar * nEqn;

  SU2_OMP_FOR_DYN(ompHeavySize)
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    auto* dI = &mat.d[iPoint * blkSz];
    for (auto k = 0ul; k < blkSz; ++k) dI[k] = 0.0;

    if (!quantized_mode) {
      /*--- For each L entry (iPoint, j): subtract its U-transpose (j, iPoint). ---*/
      for (auto kL = mat.rowPtrL[iPoint]; kL < mat.rowPtrL[iPoint + 1]; ++kL)
        MatrixSubtraction(dI, &mat.u[lToUTransp[kL] * blkSz], dI);

      /*--- For each U entry (iPoint, j): subtract its L-transpose (j, iPoint). ---*/
      for (auto kU = mat.rowPtrU[iPoint]; kU < mat.rowPtrU[iPoint + 1]; ++kU)
        MatrixSubtraction(dI, &mat.l[uToLTransp[kU] * blkSz], dI);
    } else {
      auto subtractTransp = [&](su2uint kTransp, const QuantScaleType* qs, const QuantType* qv) {
        const CBlockView<const ScalarType> view{nullptr, &qs[kTransp * nVar], &qv[kTransp * blkSz], nVar};
        for (auto i = 0ul; i < nVar; ++i)
          for (auto j = 0ul; j < nEqn; ++j) dI[i * nEqn + j] -= view(i, j);
      };
      for (auto kL = mat.rowPtrL[iPoint]; kL < mat.rowPtrL[iPoint + 1]; ++kL)
        subtractTransp(lToUTransp[kL], q_scale.u, q_blocks.u);
      for (auto kU = mat.rowPtrU[iPoint]; kU < mat.rowPtrU[iPoint + 1]; ++kU)
        subtractTransp(uToLTransp[kU], q_scale.l, q_blocks.l);
    }
  }
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::TransposeInPlace() {
  SU2_ZONE_SCOPED
  assert(nVar == nEqn && "Cannot transpose with nVar != nEqn.");

  auto swapAndTransp = [](unsigned long n, ScalarType* a, ScalarType* b) {
    assert(a != b);
    /*--- a=b', b=a' ---*/
    for (auto i = 0ul; i < n; ++i) {
      for (auto j = 0ul; j < i; ++j) {
        const auto lo = i * n + j;
        const auto up = j * n + i;
        std::swap(a[lo], b[up]);
        std::swap(a[up], b[lo]);
      }
      std::swap(a[i * n + i], b[i * n + i]);
    }
  };

  /*--- Swap ij with ji and transpose them. ---*/

  if (edgePtrL) {
    /*--- FV path: each edge maps to one U and one L block. ---*/
    SU2_OMP_FOR_DYN(ompHeavySize * 2)
    for (auto iEdge = 0ul; iEdge < mat.nnzL; ++iEdge) {
      auto* bijU = &mat.u[iEdge * nVar * nVar];
      auto* bjiL = &mat.l[edgePtrL[iEdge] * nVar * nVar];
      swapAndTransp(nVar, bijU, bjiL);
    }
    END_SU2_OMP_FOR
  } else if (lToUTransp) {
    /*--- FEM/general path: use the L→U transpose map (one L entry per pair). ---*/
    SU2_OMP_FOR_DYN(ompHeavySize)
    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      for (auto kL = mat.rowPtrL[iPoint]; kL < mat.rowPtrL[iPoint + 1]; ++kL) {
        const auto kU = lToUTransp[kL];
        swapAndTransp(nVar, &mat.u[kU * nVar * nVar], &mat.l[kL * nVar * nVar]);
      }
    }
    END_SU2_OMP_FOR
  } else {
    /*--- Slow fallback: search for each U entry's L partner via GetBlock. ---*/
    SU2_OMP_FOR_DYN(ompHeavySize)
    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      for (auto kU = mat.rowPtrU[iPoint]; kU < mat.rowPtrU[iPoint + 1]; ++kU) {
        const auto jPoint = mat.colIndU[kU];
        auto* bij = &mat.u[kU * nVar * nVar];
        auto* bji = GetBlock(jPoint, iPoint);
        assert(bji && "Pattern is not symmetric.");
        swapAndTransp(nVar, bij, bji);
      }
    }
    END_SU2_OMP_FOR
  }

  /*--- Transpose the diagonal blocks. ---*/

  SU2_OMP_FOR_STAT(ompHeavySize)
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    auto bii = &mat.d[iPoint * nVar * nVar];
    for (auto i = 0ul; i < nVar; ++i)
      for (auto j = 0ul; j < i; ++j) std::swap(bii[i * nVar + j], bii[j * nVar + i]);
  }
  END_SU2_OMP_FOR

#ifdef HAVE_PASTIX
  SU2_OMP_MASTER
  pastix_wrapper.SetTransposedSolve();
  END_SU2_OMP_MASTER
#endif

#ifdef SU2_ENABLE_CUDA_KERNELS
  if constexpr (su2_gpu_capable_v<ScalarType>) {
    if (useCuda) {
      BEGIN_SU2_DEVICE_REGION {
        HtDTransfer();
        /*--- The factors of one orientation are not a starting point for the other. ---*/
        ilu_can_refine = false;
      }
      END_SU2_DEVICE_REGION
    }
  }
#endif
}

template <class ScalarType>
void CSysMatrix<ScalarType>::MatrixMatrixAddition(ScalarType alpha, const CSysMatrix<ScalarType>& B) {
  SU2_ZONE_SCOPED
  /*--- Check that the LDU structure is shared (pointer equality since both come from CGeometry). ---*/
  const bool ok = (mat.rowPtrL == B.mat.rowPtrL) && (mat.colIndL == B.mat.colIndL) && (mat.rowPtrU == B.mat.rowPtrU) &&
                  (mat.colIndU == B.mat.colIndU) && (nVar == B.nVar) && (nEqn == B.nEqn) && (nPoint == B.nPoint) &&
                  (mat.nnzL == B.mat.nnzL) && (mat.nnzU == B.mat.nnzU);
  if (!ok) SU2_MPI::Error("Matrices do not have compatible sparsity.", CURRENT_FUNCTION);

  SU2_OMP_FOR_STAT(ompLightSize)
  for (auto i = 0ul; i < nPoint * nVar * nEqn; ++i) mat.d[i] += alpha * B.mat.d[i];
  END_SU2_OMP_FOR
  SU2_OMP_FOR_STAT(ompLightSize)
  for (auto i = 0ul; i < mat.nnzL * nVar * nEqn; ++i) mat.l[i] += alpha * B.mat.l[i];
  END_SU2_OMP_FOR
  SU2_OMP_FOR_STAT(ompLightSize)
  for (auto i = 0ul; i < mat.nnzU * nVar * nEqn; ++i) mat.u[i] += alpha * B.mat.u[i];
  END_SU2_OMP_FOR
}

template <class ScalarType>
void CSysMatrix<ScalarType>::BuildPastixPreconditioner(CGeometry* geometry, const CConfig* config,
                                                       unsigned short kindFact) {
  SU2_ZONE_SCOPED
#ifdef HAVE_PASTIX
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    pastix_wrapper.SetLDU(nVar, nPoint, nPointDomain, mat.row_ptr_l, mat.col_ind_l, mat.row_ptr_u, mat.col_ind_u, mat.d,
                          mat.l, mat.u);
    pastix_wrapper.Factorize(geometry, config, kindFact);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
#else
  SU2_MPI::Error("SU2 was not compiled with -DHAVE_PASTIX", CURRENT_FUNCTION);
#endif
}

template <class ScalarType>
void CSysMatrix<ScalarType>::ComputePastixPreconditioner(const CSysVector<ScalarType>& vec,
                                                         CSysVector<ScalarType>& prod, CGeometry* geometry,
                                                         const CConfig* config) const {
  SU2_ZONE_SCOPED
#ifdef HAVE_PASTIX
  SU2_OMP_SAFE_GLOBAL_ACCESS(pastix_wrapper.Solve(vec, prod);)

  CSysMatrixComms::Initiate(prod, geometry, config);
  CSysMatrixComms::Complete(prod, geometry, config);
#else
  SU2_MPI::Error("SU2 was not compiled with -DHAVE_PASTIX", CURRENT_FUNCTION);
#endif
}

/*--- Explicit instantiations ---*/

#define INSTANTIATE_COMMS(TYPE)                                                                                      \
  template void CSysMatrixComms::Initiate<TYPE>(const CSysVector<TYPE>&, CGeometry*, const CConfig*, MpiQuantities); \
  template void CSysMatrixComms::Complete<TYPE>(CSysVector<TYPE>&, CGeometry*, const CConfig*, MpiQuantities);

#define INSTANTIATE_MATRIX(TYPE)                                                                                  \
  template class CSysMatrix<TYPE>;                                                                                \
  template void CSysMatrix<TYPE>::EnforceSolutionAtNode(unsigned long, const su2double*, CSysVector<su2double>&); \
  template void CSysMatrix<TYPE>::EnforceZeroProjection(unsigned long, const su2double*, CSysVector<su2double>&); \
  INSTANTIATE_COMMS(TYPE)

INSTANTIATE_MATRIX(su2mixedfloat)

#if defined(USE_MIXED_PRECISION) && !defined(USE_SINGLE_PRECISION)
INSTANTIATE_MATRIX(passivedouble)
#endif
#ifdef CODI_REVERSE_TYPE
INSTANTIATE_COMMS(su2double)
#endif
