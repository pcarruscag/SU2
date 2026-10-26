/*!
 * \file CRadialBasisFunction.cpp
 * \brief Implementation of RBF interpolation.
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

#include "../../include/interface_interpolation/CRadialBasisFunction.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/toolboxes/CSymmetricMatrix.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"

#if defined(HAVE_MKL)
#include "mkl.h"
#ifndef HAVE_LAPACK
#define HAVE_LAPACK
#endif
#elif defined(HAVE_LAPACK)
#ifdef USE_SINGLE_PRECISION
#define GEMM_IMPL sgemm_
#else
#define GEMM_IMPL dgemm_
#endif
// dgemm(opA, opB, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc)
extern "C" void GEMM_IMPL(const char*, const char*, const int*, const int*, const int*, const passivedouble*,
                          const passivedouble*, const int*, const passivedouble*, const int*, const passivedouble*,
                          passivedouble*, const int*);
#endif

CRadialBasisFunction::CRadialBasisFunction(CGeometry**** geometryContainer, const CConfig* const* config,
                                           unsigned int iZone, unsigned int jZone)
    : CInterpolator(geometryContainer, config, iZone, jZone) {
  SetTransferCoeff(geometryContainer, config);
}

void CRadialBasisFunction::PrintStatistics() const {
  if (rank != MASTER_NODE) return;
  cout.precision(3);
  cout << "  Min/avg/max number of RBF donors per target point: " << minDonors << "/" << avgDonors << "/" << maxDonors
       << "\n"
       << "  Avg/max correction factor after pruning: " << avgCorrection << "/" << maxCorrection;
  if (maxCorrection < 1.1 || avgCorrection < 1.02)
    cout << " (ok)\n";
  else if (maxCorrection < 2.0 && avgCorrection < 1.05)
    cout << " (warning)\n";
  else
    cout << " <<< WARNING >>>\n";
  cout << "  Interpolation matrix is " << density << "% dense." << endl;
  cout.unsetf(ios::floatfield);
}

su2double CRadialBasisFunction::GetRadialBasisValue(RadialBasis type, const su2double radius, const su2double dist) {
  su2double rbf = dist / radius;

  switch (type) {
    case RadialBasis::WENDLAND_C2:
      if (rbf < 1)
        rbf = pow(pow((1 - rbf), 2), 2) * (4 * rbf + 1);  // double use of pow(x,2) for optimization
      else
        rbf = 0.0;
      break;

    case RadialBasis::GAUSSIAN:
      rbf = exp(-rbf * rbf);
      break;

    case RadialBasis::THIN_PLATE_SPLINE:
      if (rbf < numeric_limits<float>::min())
        rbf = 0.0;
      else
        rbf *= rbf * log(rbf);
      break;

    case RadialBasis::MULTI_QUADRIC:
    case RadialBasis::INV_MULTI_QUADRIC:
      rbf = sqrt(1.0 + rbf * rbf);
      if (type == RadialBasis::INV_MULTI_QUADRIC) rbf = 1.0 / rbf;
      break;
  }

  return rbf;
}

void CRadialBasisFunction::SetTransferCoeff(CGeometry**** valGeometry, const CConfig* const* config) {
  /*--- RBF options. ---*/
  const auto kindRBF = config[donorZone]->GetKindRadialBasisFunction();
  const bool usePolynomial = config[donorZone]->GetRadialBasisFunctionPolynomialOption();
  const su2double paramRBF = config[donorZone]->GetRadialBasisFunctionParameter();
  const su2double pruneTol = config[donorZone]->GetRadialBasisFunctionPruneTol();

  const auto nMarkerInt = config[donorZone]->GetMarkerNZoneInterface() / 2;
  const int nDim = donorGeometry->GetnDim();

  const int nProcessor = size;
  bufferReceiveNVertexDonor = new unsigned long[nProcessor];

  targetVertices.resize(config[targetZone]->GetnMarkerAll());

  /*--- Process interface patches in parallel, fetch all donor point coordinates,
   *    then distribute interpolation matrix computation over ranks and threads.
   *    To avoid repeating calls to Collect_VertexInfo we also save the global
   *    indices of the donor points and the mpi rank index that owns them. ---*/

  vector<su2activematrix> donorCoordinates(nMarkerInt);
  vector<vector<long> > donorGlobalPoint(nMarkerInt);
  vector<vector<int> > donorProcessor(nMarkerInt);
  vector<int> assignedProcessor(nMarkerInt, -1);
  vector<unsigned long> totalWork(nProcessor, 0);

  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; ++iMarkerInt) {
    /*--- On the donor side: find the tag of the boundary sharing the interface. ---*/
    const auto markDonor = config[donorZone]->FindInterfaceMarker(iMarkerInt);

    /*--- On the target side: find the tag of the boundary sharing the interface. ---*/
    const auto markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);

    /*--- If the zone does not contain the interface continue to the next pair of markers. ---*/
    if (!CheckInterfaceBoundary(markDonor, markTarget)) continue;

    unsigned long nVertexDonor = 0;
    if (markDonor != -1) nVertexDonor = donorGeometry->GetnVertex(markDonor);

    /*--- Sets MaxLocalVertex_Donor, Buffer_Receive_nVertex_Donor. ---*/
    DetermineArraySize(markDonor, markTarget, nVertexDonor, nDim);

    /*--- Compute total number of donor vertices. ---*/
    const auto valNGlobalVertexDonor =
        accumulate(bufferReceiveNVertexDonor, bufferReceiveNVertexDonor + nProcessor, 0ul);

    /*--- Gather coordinates and global point indices. ---*/
    bufferSendCoord.resize(maxLocalVertexDonor, nDim);
    bufferSendGlobalPoint.resize(maxLocalVertexDonor);
    bufferReceiveCoord.resize(nProcessor * maxLocalVertexDonor, nDim);
    bufferReceiveGlobalPoint.resize(nProcessor * maxLocalVertexDonor);

    CollectVertexInfo(markDonor, markTarget, nVertexDonor, nDim);

    /*--- Compresses the gathered donor point information to simplify computations. ---*/
    auto& donorCoord = donorCoordinates[iMarkerInt];
    auto& donorPoint = donorGlobalPoint[iMarkerInt];
    auto& donorProc = donorProcessor[iMarkerInt];
    donorCoord.resize(valNGlobalVertexDonor, nDim);
    donorPoint.resize(valNGlobalVertexDonor);
    donorProc.resize(valNGlobalVertexDonor);

    auto iCount = 0ul;
    for (int iProcessor = 0; iProcessor < nProcessor; ++iProcessor) {
      auto offset = iProcessor * maxLocalVertexDonor;
      for (auto iVertex = 0ul; iVertex < bufferReceiveNVertexDonor[iProcessor]; ++iVertex) {
        for (int iDim = 0; iDim < nDim; ++iDim) donorCoord(iCount, iDim) = bufferReceiveCoord(offset + iVertex, iDim);
        donorPoint[iCount] = bufferReceiveGlobalPoint[offset + iVertex];
        donorProc[iCount] = iProcessor;
        ++iCount;
      }
    }
    assert((iCount == valNGlobalVertexDonor) && "Global donor point count mismatch.");

    /*--- Give an MPI-independent order to the points (required due to high condition
     *    number of the RBF matrix, avoids diff results with diff number of ranks. ---*/
    vector<int> order(valNGlobalVertexDonor);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&donorPoint](int i, int j) { return donorPoint[i] < donorPoint[j]; });

    for (int i = 0; i < int(valNGlobalVertexDonor); ++i) {
      int j = order[i];
      while (j < i) j = order[j];
      if (i == j) continue;
      swap(donorProc[i], donorProc[j]);
      swap(donorPoint[i], donorPoint[j]);
      for (int iDim = 0; iDim < nDim; ++iDim) swap(donorCoord(i, iDim), donorCoord(j, iDim));
    }

    /*--- Static work scheduling over ranks based on which one has less work currently. ---*/
    int iProcessor = 0;
    for (int i = 1; i < nProcessor; ++i)
      if (totalWork[i] < totalWork[iProcessor]) iProcessor = i;

    totalWork[iProcessor] += pow(valNGlobalVertexDonor, 3);  // based on matrix inversion.

    assignedProcessor[iMarkerInt] = iProcessor;
  }
  delete[] bufferReceiveNVertexDonor;

  /*--- Compute the interpolation matrices for each patch of coordinates
   *    assigned to the rank. Subdivide work further by threads. ---*/
  vector<int> nPolynomialVec(nMarkerInt, -1);
  vector<vector<int> > keepPolynomialRowVec(nMarkerInt, vector<int>(nDim, 1));
  vector<su2passivematrix> cinvTrucVec(nMarkerInt);

  SU2_OMP_PARALLEL_(for schedule(dynamic,1))
  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; ++iMarkerInt) {
    if (rank == assignedProcessor[iMarkerInt]) {
      ComputeGeneratorMatrix(kindRBF, usePolynomial, paramRBF, donorCoordinates[iMarkerInt], nPolynomialVec[iMarkerInt],
                             keepPolynomialRowVec[iMarkerInt], cinvTrucVec[iMarkerInt]);
    }
  }
  END_SU2_OMP_PARALLEL

  /*--- Final loop over interface markers to compute the interpolation coefficients. ---*/

  /*--- Initialize variables for interpolation statistics. ---*/
  unsigned long totalTargetPoints = 0, totalDonorPoints = 0, denseSize = 0;
  minDonors = 1 << 30;
  maxDonors = 0;
  maxCorrection = 0.0;
  avgCorrection = 0.0;

  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
    /*--- Identify the rank that computed the interpolation matrix for this marker. ---*/
    const int iProcessor = assignedProcessor[iMarkerInt];
    /*--- If no processor was assigned to work, the zone does not contain the interface. ---*/
    if (iProcessor < 0) continue;

    /*--- Setup target information. ---*/
    const auto markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);
    unsigned long nVertexTarget = 0;
    if (markTarget != -1) nVertexTarget = targetGeometry->GetnVertex(markTarget);

    /*--- Set references to donor information. ---*/
    auto& donorCoord = donorCoordinates[iMarkerInt];
    auto& donorPoint = donorGlobalPoint[iMarkerInt];
    auto& donorProc = donorProcessor[iMarkerInt];

    auto& cInvTrunc = cinvTrucVec[iMarkerInt];
    auto& nPolynomial = nPolynomialVec[iMarkerInt];
    auto& keepPolynomialRow = keepPolynomialRowVec[iMarkerInt];

    const auto valNGlobalVertexDonor = donorCoord.rows();

#ifdef HAVE_MPI
    /*--- For simplicity, broadcast small information about the interpolation matrix. ---*/
    SU2_MPI::Bcast(&nPolynomial, 1, MPI_INT, iProcessor, SU2_MPI::GetComm());
    SU2_MPI::Bcast(keepPolynomialRow.data(), nDim, MPI_INT, iProcessor, SU2_MPI::GetComm());

    /*--- Send cInvTrunc only to the ranks that need it (those with target points),
     *    partial broadcast. MPI wrapper not used due to passive double. ---*/
    vector<unsigned long> allNumVertex(nProcessor);
    SU2_MPI::Allgather(&nVertexTarget, 1, MPI_UNSIGNED_LONG, allNumVertex.data(), 1, MPI_UNSIGNED_LONG,
                       SU2_MPI::GetComm());

    if (rank == iProcessor) {
      for (int jProcessor = 0; jProcessor < nProcessor; ++jProcessor)
        if ((jProcessor != iProcessor) && (allNumVertex[jProcessor] != 0))
          MPI_Send(cInvTrunc.data(), cInvTrunc.size(), MPI_DOUBLE, jProcessor, 0, SU2_MPI::GetComm());
    } else if (nVertexTarget != 0) {
      cInvTrunc.resize(1 + nPolynomial + valNGlobalVertexDonor, valNGlobalVertexDonor);
      MPI_Recv(cInvTrunc.data(), cInvTrunc.size(), MPI_DOUBLE, iProcessor, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
    }
#endif

    /*--- Compute interpolation matrix (H). This is a large matrix-matrix product with
     *    the generator matrix (cInvTrunc) on the right. We avoid instantiation
     *    of the entire function matrix (A) and of the result (H), but work
     *    on a slab (set of rows) of A/H to amortize accesses to cInvTrunc. ---*/

    /*--- Fetch target vertex coordinates. ---*/

    if (nVertexTarget) targetVertices[markTarget].resize(nVertexTarget);
    vector<const su2double*> targetCoord(nVertexTarget);

    for (auto iVertexTarget = 0ul; iVertexTarget < nVertexTarget; ++iVertexTarget) {
      const auto pointTarget = targetGeometry->vertex[markTarget][iVertexTarget]->GetNode();
      targetCoord[iVertexTarget] = targetGeometry->nodes->GetCoord(pointTarget);
    }
    totalTargetPoints += nVertexTarget;
    denseSize += nVertexTarget * valNGlobalVertexDonor;

    /*--- Distribute target slabs over the threads in the rank for processing. ---*/

    SU2_OMP_PARALLEL
    if (nVertexTarget > 0) {
      constexpr unsigned long targetSlabSize = 32;

      su2passivematrix funcMat(targetSlabSize, 1 + nPolynomial + valNGlobalVertexDonor);
      su2passivematrix interpMat(targetSlabSize, valNGlobalVertexDonor);

      /*--- Thread-local variables for statistics. ---*/
      unsigned long valMinDonors = 1 << 30, valMaxDonors = 0, totalDonors = 0;
      passivedouble sumCorr = 0.0, maxCorr = 0.0;

      SU2_OMP_FOR_DYN(1)
      for (auto iVertexTarget = 0ul; iVertexTarget < nVertexTarget; iVertexTarget += targetSlabSize) {
        const auto iLastVertex = min(nVertexTarget, iVertexTarget + targetSlabSize);
        const auto slabSize = iLastVertex - iVertexTarget;

        /*--- Prepare matrix of functions A (the targets to donors matrix). ---*/

        /*--- Polynominal part: ---*/
        if (usePolynomial) {
          /*--- Constant term. ---*/
          for (auto k = 0ul; k < slabSize; ++k) funcMat(k, 0) = 1.0;

          /*--- Linear terms. ---*/
          for (int iDim = 0, idx = 1; iDim < nDim; ++iDim) {
            /*--- Of which one may have been excluded. ---*/
            if (!keepPolynomialRow[iDim]) continue;
            for (auto k = 0ul; k < slabSize; ++k)
              funcMat(k, idx) = SU2_TYPE::GetValue(targetCoord[iVertexTarget + k][iDim]);
            idx += 1;
          }
        }
        /*--- RBF terms: ---*/
        for (auto iVertexDonor = 0ul; iVertexDonor < valNGlobalVertexDonor; ++iVertexDonor) {
          for (auto k = 0ul; k < slabSize; ++k) {
            auto dist = GeometryToolbox::Distance(nDim, targetCoord[iVertexTarget + k], donorCoord[iVertexDonor]);
            auto rbf = GetRadialBasisValue(kindRBF, paramRBF, dist);
            funcMat(k, 1 + nPolynomial + iVertexDonor) = SU2_TYPE::GetValue(rbf);
          }
        }

        /*--- Compute slab of the interpolation matrix. ---*/
#ifdef HAVE_LAPACK
        /*--- interpMat = funcMat * cInvTrunc, but order of gemm arguments
         *    is swapped due to row-major storage of su2passivematrix. ---*/
        const char op = 'N';
        const int capM = interpMat.cols(), capN = slabSize, capK = funcMat.cols();
        // lda = cInvTrunc.cols() = M; ldb = funcMat.cols() = K; ldc = interpMat.cols() = M;
        const passivedouble alpha = 1.0, beta = 0.0;
        GEMM_IMPL(&op, &op, &capM, &capN, &capK, &alpha, cInvTrunc[0], &capM, funcMat[0], &capK, &beta, interpMat[0],
                  &capM);
#else
        /*--- Naive product, loop order considers short-wide
         *    nature of funcMat and interpMat. ---*/
        interpMat = 0.0;
        for (auto k = 0ul; k < funcMat.cols(); ++k)
          for (auto i = 0ul; i < slabSize; ++i)
            for (auto j = 0ul; j < interpMat.cols(); ++j) interpMat(i, j) += funcMat(i, k) * cInvTrunc(k, j);
#endif
        /*--- Set interpolation coefficients. ---*/

        for (auto k = 0ul; k < slabSize; ++k) {
          auto& targetVertex = targetVertices[markTarget][iVertexTarget + k];

          /*--- Prune small coefficients. ---*/
          auto info = PruneSmallCoefficients(SU2_TYPE::GetValue(pruneTol), interpMat.cols(), interpMat[k]);
          auto nnz = info.first;
          totalDonors += nnz;
          valMinDonors = min(valMinDonors, nnz);
          valMaxDonors = max(valMaxDonors, nnz);
          auto corr = fabs(info.second - 1.0);  // far from 1 either way is bad;
          sumCorr += corr;
          maxCorr = max(maxCorr, corr);

          /*--- Allocate and set donor information for this target point. ---*/
          targetVertex.resize(nnz);

          for (unsigned long iVertex = 0, iSet = 0; iVertex < valNGlobalVertexDonor; ++iVertex) {
            auto coeff = interpMat(k, iVertex);
            if (fabs(coeff) > 0.0) {
              targetVertex.processor[iSet] = donorProc[iVertex];
              targetVertex.globalPoint[iSet] = donorPoint[iVertex];
              targetVertex.coefficient[iSet] = coeff;
              ++iSet;
            }
          }
        }
      }  // end target vertex loop
      END_SU2_OMP_FOR
      AtomicAdd(totalDonors, totalDonorPoints);
      AtomicMin(valMinDonors, minDonors);
      AtomicMax(valMaxDonors, maxDonors);
      AtomicAdd(sumCorr, avgCorrection);
      AtomicMax(maxCorr, maxCorrection);
    }
    END_SU2_OMP_PARALLEL

    /*--- Free global data that will no longer be used. ---*/
    donorCoord.resize(0, 0);
    vector<long>().swap(donorPoint);
    vector<int>().swap(donorProc);
    cInvTrunc.resize(0, 0);

  }  // end loop over interface markers

  /*--- Final reduction of interpolation statistics and basic sanity checks. ---*/
  auto reduce = [](SU2_MPI::Op op, unsigned long& val) {
    auto tmp = val;
    SU2_MPI::Allreduce(&tmp, &val, 1, MPI_UNSIGNED_LONG, op, SU2_MPI::GetComm());
  };
  reduce(MPI_SUM, totalTargetPoints);
  reduce(MPI_SUM, totalDonorPoints);
  reduce(MPI_SUM, denseSize);
  reduce(MPI_MIN, minDonors);
  reduce(MPI_MAX, maxDonors);
#ifdef HAVE_MPI
  passivedouble tmp1 = avgCorrection, tmp2 = maxCorrection;
  MPI_Allreduce(&tmp1, &avgCorrection, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  MPI_Allreduce(&tmp2, &maxCorrection, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
#endif
  if (totalTargetPoints == 0) SU2_MPI::Error("Somehow there are no target interpolation points.", CURRENT_FUNCTION);

  if (minDonors == 0)
    SU2_MPI::Error(
        "One or more target points have no donors, either:\n"
        " - The interface surfaces are not in contact.\n"
        " - The RBF radius is too small.\n"
        " - The pruning tolerance is too aggressive.",
        CURRENT_FUNCTION);

  maxCorrection += 1.0;  // put back the reference "1"
  avgCorrection = avgCorrection / totalTargetPoints + 1.0;
  avgDonors = totalDonorPoints / totalTargetPoints;
  density = totalDonorPoints / (0.01 * denseSize);
}

void CRadialBasisFunction::ComputeGeneratorMatrix(RadialBasis type, bool usePolynomial, su2double radius,
                                                  const su2activematrix& coords, int& nPolynomial,
                                                  vector<int>& keepPolynomialRow, su2passivematrix& cInvTrunc) {
  const su2double interfaceCoordTol = 1e6 * numeric_limits<passivedouble>::epsilon();

  const int nVertexDonor = coords.rows();
  const int nDim = coords.cols();

  /*--- Populate interpolation kernel. ---*/
  CSymmetricMatrix globalM(nVertexDonor);

  for (int iVertex = 0; iVertex < nVertexDonor; ++iVertex)
    for (int jVertex = iVertex; jVertex < nVertexDonor; ++jVertex)
      globalM(iVertex, jVertex) = SU2_TYPE::GetValue(
          GetRadialBasisValue(type, radius, GeometryToolbox::Distance(nDim, coords[iVertex], coords[jVertex])));

  /*--- Invert capM matrix (operation is in-place). ---*/
  const bool kernelIsSPD =
      (type == RadialBasis::WENDLAND_C2) || (type == RadialBasis::GAUSSIAN) || (type == RadialBasis::INV_MULTI_QUADRIC);
  globalM.Invert(kernelIsSPD);

  /*--- Compute cInvTrunc. ---*/
  if (usePolynomial) {
    /*--- Fill p matrix (p for points, with an extra top row of ones). ---*/
    su2passivematrix p(1 + nDim, nVertexDonor);

    for (int iVertex = 0; iVertex < nVertexDonor; iVertex++) {
      p(0, iVertex) = 1.0;
      for (int iDim = 0; iDim < nDim; ++iDim) p(1 + iDim, iVertex) = SU2_TYPE::GetValue(coords(iVertex, iDim));
    }

    /*--- Check if points lie on a plane and remove one coordinate from p if so. ---*/
    nPolynomial = CheckPolynomialTerms(interfaceCoordTol, keepPolynomialRow, p);

    /*--- Compute q = p * capM^-1 ---*/
    su2passivematrix q;
    globalM.MatMatMult('R', p, q);

    /*--- Compute mp = (q * p^T)^-1 ---*/
    CSymmetricMatrix mp(nPolynomial + 1);

    for (int i = 0; i <= nPolynomial; ++i)
      for (int j = i; j <= nPolynomial; ++j) {
        mp(i, j) = 0.0;
        for (int k = 0; k < nVertexDonor; ++k) mp(i, j) += q(i, k) * p(j, k);
      }
    mp.Invert(false);

    /*--- Compute M_p * q, the top part of cInvTrunc. ---*/
    su2passivematrix cInvTop;
    mp.MatMatMult('L', q, cInvTop);

    /*--- Compute capM^-1 - q^T * cInvTop, the bottom (main) part of cInvTrunc. ---*/
    su2passivematrix cInvBot = globalM.StealData();
#ifdef HAVE_LAPACK
    /*--- Order of gemm arguments swapped due to row-major storage. ---*/
    const char opa = 'N', opb = 'T';
    const int capM = nVertexDonor, capN = nVertexDonor, capK = nPolynomial + 1;
    // lda = cInvTop.cols() = M; ldb = q.cols() = M; ldc = cInvBot.cols() = M;
    const passivedouble alpha = -1.0, beta = 1.0;
    GEMM_IMPL(&opa, &opb, &capM, &capN, &capK, &alpha, cInvTop[0], &capM, q[0], &capM, &beta, cInvBot[0], &capM);
#else  // naive product
    for (int i = 0; i < nVertexDonor; ++i)
      for (int j = 0; j < nVertexDonor; ++j)
        for (int k = 0; k <= nPolynomial; ++k) cInvBot(i, j) -= q(k, i) * cInvTop(k, j);
#endif

    /*--- Merge top and bottom of cInvTrunc. More intrusive memory
     *    management, or separate handling of top and bottom, would
     *    avoid these copies (and associated temporary vars). ---*/
    cInvTrunc.resize(1 + nPolynomial + nVertexDonor, nVertexDonor);
    memcpy(cInvTrunc[0], cInvTop.data(), cInvTop.size() * sizeof(passivedouble));
    memcpy(cInvTrunc[1 + nPolynomial], cInvBot.data(), cInvBot.size() * sizeof(passivedouble));
  } else {
    /*--- No polynomial term used in the interpolation, cInvTrunc = capM^-1. ---*/

    cInvTrunc = globalM.StealData();

  }  // end usePolynomial
}

int CRadialBasisFunction::CheckPolynomialTerms(su2double maxDiffTol, vector<int>& keepRow, su2passivematrix& p) {
  const int m = p.rows();
  const int n = p.cols();

  /*--- The first row of p is all ones and we do not care about it for this analysis. ---*/
  const int nRows = m - 1;
  keepRow.resize(nRows);

  /*--- By default assume points are not on a plane (all rows kept). ---*/
  int nPolynomial = nRows;
  keepRow.resize(nRows);
  for (int i = 0; i < nRows; ++i) keepRow[i] = 1;

  /*--- Fit a plane through the points in p. ---*/

  /*--- Compute p times its transpose and invert. ---*/
  CSymmetricMatrix ppt(nRows);

  for (int i = 0; i < nRows; ++i)
    for (int j = i; j < nRows; ++j) {
      ppt(i, j) = 0.0;
      for (int k = 0; k < n; ++k) ppt(i, j) += p(i + 1, k) * p(j + 1, k);
    }
  ppt.Invert(true);

  /*--- RHS for the least squares fit (vector of ones times p). ---*/
  vector<passivedouble> rhs(nRows, 0.0), coeff(nRows);

  for (int i = 0; i < nRows; ++i)
    for (int j = 0; j < n; ++j) rhs[i] += p(i + 1, j);

  /*--- Multiply the RHS by the inverse thus obtaining the coefficients. ---*/
  ppt.MatVecMult(rhs.begin(), coeff.begin());

  /*--- Determine the maximum deviation of the points from the fitted plane. ---*/
  passivedouble maxDiff = 0.0;

  for (int j = 0; j < n; ++j) {
    passivedouble sum = 0.0;
    for (int i = 0; i < nRows; ++i) sum += coeff[i] * p(i + 1, j);

    /*--- 1.0 is the arbitrary constant we are assuming when fitting
     the plane, i.e. the vector of ones used to generate the RHS. ---*/
    maxDiff = max(abs(1.0 - sum), maxDiff);
  }

  /*--- If points lie on plane remove row associated with the maximum coefficient. ---*/
  if (maxDiff < maxDiffTol) {
    /*--- Find the max coeff and mark the corresponding row for removal. ---*/
    int removeRow = 0;
    for (int i = 1; i < nRows; ++i)
      if (abs(coeff[i]) > abs(coeff[removeRow])) removeRow = i;

    /*--- Mark row as removed and adjust number of polynomial terms. ---*/
    nPolynomial = nRows - 1;
    keepRow[removeRow] = 0;

    /*--- Truncated p by shifting rows "up". ---*/
    for (auto i = removeRow + 1; i < m - 1; ++i)
      for (int j = 0; j < n; ++j) p(i, j) = p(i + 1, j);
  }

  return nPolynomial;
}
