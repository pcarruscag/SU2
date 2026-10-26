/*!
 * \file CIsoparametric.cpp
 * \brief Implementation isoparametric interpolation (using FE shape functions).
 * \author P. Gomes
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

#include "../../include/interface_interpolation/CIsoparametric.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/geometry/elements/CElement.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"
#include <unordered_map>

using namespace GeometryToolbox;

CIsoparametric::CIsoparametric(CGeometry**** geometryContainer, const CConfig* const* config, unsigned int iZone,
                               unsigned int jZone)
    : CInterpolator(geometryContainer, config, iZone, jZone) {
  SetTransferCoeff(geometryContainer, config);
}

void CIsoparametric::PrintStatistics() const {
  if (rank != MASTER_NODE) return;
  cout << "  Maximum distance to closest donor element: " << maxDistance << ".\n"
       << "  Interpolation clipped for " << errorCounter << " (" << errorRate << "%) target vertices." << endl;
}

void CIsoparametric::SetTransferCoeff(CGeometry**** valGeometry, const CConfig* const* config) {
  const su2double matchingVertexTol = 1e-12;  // 1um^2

  const int nProcessor = size;
  const auto nMarkerInt = config[donorZone]->GetMarkerNZoneInterface() / 2;
  const auto nDim = donorGeometry->GetnDim();

  bufferReceiveNVertexDonor = new unsigned long[nProcessor];

  /*--- Make space for donor info. ---*/

  targetVertices.resize(config[targetZone]->GetnMarkerAll());

  /*--- Init stats. ---*/
  maxDistance = 0.0;
  errorCounter = 0;
  unsigned long valNGlobalVertexTarget = 0;

  /*--- Cycle over nMarkersInt interface to determine communication pattern. ---*/

  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
    /* High level procedure:
     * - Loop through vertices of the target grid;
     * - Find nearest element;
     * - Compute and set the transfer coefficients.
     */

    /*--- On the donor side: find the tag of the boundary sharing the interface. ---*/
    const auto markDonor = config[donorZone]->FindInterfaceMarker(iMarkerInt);

    /*--- On the target side: find the tag of the boundary sharing the interface. ---*/
    const auto markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);

    /*--- Checks if the zone contains the interface, if not continue to the next step. ---*/
    if (!CheckInterfaceBoundary(markDonor, markTarget)) continue;

    unsigned long nVertexDonor = 0, nVertexTarget = 0;
    if (markDonor != -1) nVertexDonor = donorGeometry->GetnVertex(markDonor);
    if (markTarget != -1) nVertexTarget = targetGeometry->GetnVertex(markTarget);

    /*--- Sets MaxLocalVertex_Donor, Buffer_Receive_nVertex_Donor. ---*/
    DetermineArraySize(markDonor, markTarget, nVertexDonor, nDim);

    const auto valNGlobalVertexDonor =
        accumulate(bufferReceiveNVertexDonor, bufferReceiveNVertexDonor + nProcessor, 0ul);

    bufferSendCoord.resize(maxLocalVertexDonor, nDim);
    bufferSendGlobalPoint.resize(maxLocalVertexDonor);
    bufferReceiveCoord.resize(nProcessor * maxLocalVertexDonor, nDim);
    bufferReceiveGlobalPoint.resize(nProcessor * maxLocalVertexDonor);

    /*--- Collect coordinates and global point indices. ---*/
    CollectVertexInfo(markDonor, markTarget, nVertexDonor, nDim);
    if (nVertexTarget) targetVertices[markTarget].resize(nVertexTarget);

    /*--- Compress the vertex information, and build a map of global point to "compressed
     *    index" to then reconstruct the donor elements in local index space. ---*/

    su2activematrix donorCoord(valNGlobalVertexDonor, nDim);
    vector<long> donorPoint(valNGlobalVertexDonor);
    vector<int> donorProc(valNGlobalVertexDonor);
    unordered_map<long, unsigned long> globalToLocalMap;

    auto iCount = 0ul;
    for (int iProcessor = 0; iProcessor < nProcessor; ++iProcessor) {
      auto offset = iProcessor * maxLocalVertexDonor;
      for (auto iVertex = 0ul; iVertex < bufferReceiveNVertexDonor[iProcessor]; ++iVertex) {
        for (int iDim = 0; iDim < nDim; ++iDim) donorCoord(iCount, iDim) = bufferReceiveCoord(offset + iVertex, iDim);
        donorPoint[iCount] = bufferReceiveGlobalPoint[offset + iVertex];
        donorProc[iCount] = iProcessor;
        assert((globalToLocalMap.count(donorPoint[iCount]) == 0) && "Duplicate donor point found.");
        globalToLocalMap[donorPoint[iCount]] = iCount;
        ++iCount;
      }
    }
    assert((iCount == valNGlobalVertexDonor) && "Global donor point count mismatch.");

    /*--- Collect donor element (face) information. ---*/

    vector<unsigned long> allNumElem;
    vector<unsigned short> elemNumNodes;
    su2matrix<long> elemIdxNodes;

    const auto nGlobalElemDonor = CollectElementInfo(markDonor, nDim, true, allNumElem, elemNumNodes, elemIdxNodes);

    /*--- Map the node to "local" indices and create a list of connected elements for each vertex. ---*/

    vector<vector<unsigned> > vertexElements(valNGlobalVertexDonor);

    for (auto iElem = 0u; iElem < nGlobalElemDonor; ++iElem) {
      const auto nNode = elemNumNodes[iElem];

      for (auto iNode = 0u; iNode < nNode; ++iNode) {
        assert(globalToLocalMap.count(elemIdxNodes(iElem, iNode)) &&
               "Unknown donor point referenced by donor element.");
        const auto iVertex = globalToLocalMap.at(elemIdxNodes(iElem, iNode));
        elemIdxNodes(iElem, iNode) = iVertex;

        vertexElements[iVertex].push_back(iElem);
      }
    }

    /*--- Compute transfer coefficients for each target point. ---*/
    SU2_OMP_PARALLEL {
      su2double maxDist = 0.0;
      unsigned long errorCount = 0, totalCount = 0;

      SU2_OMP_FOR_DYN(roundUpDiv(nVertexTarget, 2 * omp_get_max_threads()))
      for (auto iVertexTarget = 0u; iVertexTarget < nVertexTarget; ++iVertexTarget) {
        auto& targetVertex = targetVertices[markTarget][iVertexTarget];
        const auto iPoint = targetGeometry->vertex[markTarget][iVertexTarget]->GetNode();

        if (!targetGeometry->nodes->GetDomain(iPoint)) continue;
        totalCount += 1;

        /*--- Coordinates of the target point. ---*/
        const su2double* coordI = targetGeometry->nodes->GetCoord(iPoint);

        /*--- Find the closest donor vertex. ---*/
        su2double minDist = 1e9;
        unsigned iClosestVertex = 0;
        for (auto iVertexDonor = 0u; iVertexDonor < valNGlobalVertexDonor; ++iVertexDonor) {
          su2double d = SquaredDistance(nDim, coordI, donorCoord[iVertexDonor]);
          if (d < minDist) {
            minDist = d;
            iClosestVertex = iVertexDonor;
          }
        }

        if (minDist < matchingVertexTol) {
          /*--- Perfect match. ---*/
          targetVertex.resize(1);
          targetVertex.coefficient[0] = 1.0;
          targetVertex.globalPoint[0] = donorPoint[iClosestVertex];
          targetVertex.processor[0] = donorProc[iClosestVertex];
          continue;
        }

        /*--- Evaluate interpolation for the elements connected to the closest vertex. ---*/
        DonorInfo donor;
        donor.error = 2;
        donor.distance = 1e9;
        for (auto iElem : vertexElements[iClosestVertex]) {
          /*--- Fetch element info. ---*/
          DonorInfo candidate;
          candidate.iElem = iElem;
          const auto nNode = elemNumNodes[iElem];
          su2double coords[4][3] = {{0.0}};

          for (auto iNode = 0u; iNode < nNode; ++iNode) {
            const auto iVertex = elemIdxNodes(iElem, iNode);
            for (auto iDim = 0u; iDim < nDim; ++iDim) coords[iNode][iDim] = donorCoord(iVertex, iDim);
          }

          /*--- Compute the interpolation coefficients. ---*/
          switch (nNode) {
            case 2:
              candidate.error = LineIsoparameters(coords, coordI, candidate.isoparams);
              break;
            case 3:
              candidate.error = TriangleIsoparameters(coords, coordI, candidate.isoparams);
              break;
            case 4:
              candidate.error = QuadrilateralIsoparameters(coords, coordI, candidate.isoparams);
              break;
          }

          /*--- Evaluate distance from target to final mapped point. ---*/
          su2double finalCoord[3] = {0.0};
          for (auto iDim = 0u; iDim < nDim; ++iDim)
            for (auto iNode = 0u; iNode < nNode; ++iNode)
              finalCoord[iDim] += coords[iNode][iDim] * candidate.isoparams[iNode];

          candidate.distance = Distance(nDim, coordI, finalCoord);

          /*--- Detect a very bad candidate (NaN). ---*/
          if (candidate.distance != candidate.distance) continue;

          /*--- Check if the candidate is an improvement, update donor if so. ---*/
          if (candidate < donor) donor = candidate;
        }

        if (donor.error > 1) SU2_MPI::Error("Isoparametric interpolation failed, NaN detected.", CURRENT_FUNCTION);

        errorCount += donor.error;
        maxDist = max(maxDist, donor.distance);

        const auto nNode = elemNumNodes[donor.iElem];

        targetVertex.resize(nNode);

        for (auto iNode = 0u; iNode < nNode; ++iNode) {
          const auto iVertex = elemIdxNodes(donor.iElem, iNode);
          targetVertex.coefficient[iNode] = donor.isoparams[iNode];
          targetVertex.globalPoint[iNode] = donorPoint[iVertex];
          targetVertex.processor[iNode] = donorProc[iVertex];
        }
      }
      END_SU2_OMP_FOR
      AtomicMax(maxDist, maxDistance);
      AtomicAdd(errorCount, errorCounter);
      AtomicAdd(totalCount, valNGlobalVertexTarget);
    }
    END_SU2_OMP_PARALLEL

  }  // end nMarkerInt loop

  /*--- Final reduction of statistics. ---*/
  su2double tmp = maxDistance;
  unsigned long tmp1 = errorCounter, tmp2 = valNGlobalVertexTarget;
  SU2_MPI::Allreduce(&tmp, &maxDistance, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&tmp1, &errorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&tmp2, &valNGlobalVertexTarget, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  errorRate = 100 * su2double(errorCounter) / valNGlobalVertexTarget;
}

int CIsoparametric::LineIsoparameters(const su2double x[][3], const su2double* xj, su2double* isoparams) {
  /*--- Project the target point onto the line. ---*/

  su2double normal[2] = {0.0};
  LineNormal(x, normal);
  su2double xprj[2] = {0.0};
  PointPlaneProjection<su2double, 2>(xj, x[0], normal, xprj);

  su2double l01 = Distance(2, x[0], x[1]);
  su2double l0j = Distance(2, x[0], xprj);
  su2double lj1 = Distance(2, xprj, x[1]);

  /*--- Detect out of bounds point. ---*/

  const int outOfBounds = (l0j + lj1) > (2 * l01);

  isoparams[0] = max(-0.5, min(lj1 / l01, 1.5));
  isoparams[1] = 1.0 - isoparams[0];

  return outOfBounds;
}

int CIsoparametric::TriangleIsoparameters(const su2double x[][3], const su2double* xj, su2double* isoparams) {
  /*--- The isoparameters are the solution to the determined system x^T * isoparams = xj.
   *    For which we solve the normal equations to avoid divisions by zero.
   *    This is consistent with the shape functions of the linear triangular element. ---*/

  const su2double extrapTol = -0.5;

  /*--- Project the target point onto the triangle. ---*/

  su2double normal[3] = {0.0}, xproj[3] = {0.0};
  TriangleNormal(x, normal);
  PointPlaneProjection<su2double, 3>(xj, x[0], normal, xproj);

  su2double a[3][3] = {{0.0}};  // = x*x^T
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k) a[i][j] += x[i][k] * x[j][k];

    isoparams[i] = 0.0;  // use isoparams as rhs
    for (int k = 0; k < 3; ++k) isoparams[i] += x[i][k] * xproj[k];
  }

  /*--- Solve system by in-place Gaussian elimination without pivoting. ---*/

  /*--- Transform system in Upper Matrix. ---*/
  for (int i = 1; i < 3; ++i) {
    for (int j = 0; j < i; ++j) {
      su2double w = a[i][j] / a[j][j];
      for (int k = j; k < 3; ++k) a[i][k] -= w * a[j][k];
      isoparams[i] -= w * isoparams[j];
    }
  }
  /*--- Backwards substitution. ---*/
  for (int i = 2; i >= 0; --i) {
    for (int j = i + 1; j < 3; ++j) isoparams[i] -= a[i][j] * isoparams[j];
    isoparams[i] /= a[i][i];
  }

  /*--- Detect out of bounds point. ---*/
  const int outOfBounds = (isoparams[0] < extrapTol) || (isoparams[1] < extrapTol) || (isoparams[2] < extrapTol);

  /*--- Mitigation. ---*/
  if (outOfBounds) {
    /*--- Clamp. ---*/
    su2double sum = 0.0;
    for (int i = 0; i < 3; ++i) {
      isoparams[i] = max(isoparams[i], extrapTol);
      sum += isoparams[i];
    }
    /*--- Enforce unit sum. ---*/
    for (int i = 0; i < 3; ++i) isoparams[i] /= sum;
  }

  return outOfBounds;
}

int CIsoparametric::QuadrilateralIsoparameters(const su2double x[][3], const su2double* xj, su2double* isoparams) {
  /*--- The isoparameters are the shape functions (ni) evaluated at xj, for that we need
   *    the corresponding xi and eta, which are obtained by solving the overdetermined
   *    nonlinear system r = xj - x^T * ni(xi,eta) = 0 via the modified Marquardt method.
   *    It is not necessary to project the point as minimizing ||r|| is equivalent. ---*/

  const su2double extrapTol = 3.0;

  constexpr int niter = 20;
  const su2double tol = 1e-10, lambda = 0.05;

  su2double xi = 0.0, eta = 0.0, eps;

  /*--- Finding xi and eta is a "third order" effect that we do not
   *    differentiate (also because we need to iterate). ---*/

  const bool wasActive = AD::BeginPassive();

  for (int iter = 0; iter < niter; ++iter) {
    /*--- Evaluate the residual. ---*/
    su2double r[3] = {xj[0], xj[1], xj[2]};
    su2double ni[4] = {0.0};
    CQUAD4::ShapeFunctions(xi, eta, ni);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 4; ++j) r[i] -= x[j][i] * ni[j];

    /*--- Evaluate the residual Jacobian. ---*/
    su2double dNi[4][2] = {{0.0}};
    CQUAD4::ShapeFunctionJacobian(xi, eta, dNi);

    su2double jac[3][2] = {{0.0}};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 2; ++j)
        for (int k = 0; k < 4; ++k) jac[i][j] -= x[k][i] * dNi[k][j];

    /*--- Compute the correction (normal equations and Cramer's rule). ---*/
    su2double a[2][2] = {{0.0}}, b[2] = {0.0};
    for (int i = 0; i < 2; ++i) {
      for (int j = i; j < 2; ++j)
        for (int k = 0; k < 3; ++k) a[i][j] += jac[k][i] * jac[k][j];

      a[i][i] *= (1.0 + lambda);

      for (int k = 0; k < 3; ++k) b[i] += jac[k][i] * r[k];
    }
    a[1][0] = a[0][1];

    su2double detA = 1.0 / (a[0][0] * a[1][1] - a[0][1] * a[1][0]);
    su2double dXi = (b[0] * a[1][1] - b[1] * a[0][1]) * detA;
    su2double dEta = (a[0][0] * b[1] - a[1][0] * b[0]) * detA;
    xi -= dXi;
    eta -= dEta;

    eps = fabs(dXi) + fabs(dEta);
    if (eps < tol) break;
  }

  AD::EndPassive(wasActive);

  int outOfBounds = 0;

  if (eps > 0.01) {
    /*--- Iteration diverged, hard fallback. ---*/
    xi = eta = 0.0;
    outOfBounds = 1;
  } else {
    /*--- Check bounds. ---*/
    outOfBounds = (fabs(xi) > extrapTol) || (fabs(eta) > extrapTol);

    /*--- Mitigate by clamping coordinates. ---*/
    if (outOfBounds) {
      xi = max(-extrapTol, min(xi, extrapTol));
      eta = max(-extrapTol, min(eta, extrapTol));
    }
  }

  /*--- Evaluate isoparameters at final xi and eta. ---*/
  CQUAD4::ShapeFunctions(xi, eta, isoparams);

  return outOfBounds;
}
