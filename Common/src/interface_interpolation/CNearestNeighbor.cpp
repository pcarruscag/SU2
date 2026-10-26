/*!
 * \file CNearestNeighbor.cpp
 * \brief Implementation of nearest neighbor interpolation.
 * \author H. Kline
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

#include "../../include/interface_interpolation/CNearestNeighbor.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"

CNearestNeighbor::CNearestNeighbor(CGeometry**** geometryContainer, const CConfig* const* config, unsigned int iZone,
                                   unsigned int jZone)
    : CInterpolator(geometryContainer, config, iZone, jZone) {
  SetTransferCoeff(geometryContainer, config);
}

void CNearestNeighbor::PrintStatistics() const {
  if (rank != MASTER_NODE) return;
  cout << "  Avg/max distance to closest donor point: " << avgDistance << "/" << maxDistance << endl;
}

void CNearestNeighbor::SetTransferCoeff(CGeometry**** valGeometry, const CConfig* const* config) {
  /*--- Desired number of donor points. ---*/
  const auto nDonor = max<unsigned long>(config[donorZone]->GetNumNearestNeighbors(), 1);

  /*--- Epsilon used to avoid division by zero. ---*/
  const su2double eps = numeric_limits<passivedouble>::epsilon();

  const int nProcessor = size;
  const auto nMarkerInt = config[donorZone]->GetMarkerNZoneInterface() / 2;
  const auto nDim = donorGeometry->GetnDim();

  bufferReceiveNVertexDonor = new unsigned long[nProcessor];

  targetVertices.resize(config[targetZone]->GetnMarkerAll());

  vector<vector<DonorInfo> > donorInfoVec(omp_get_max_threads());

  /*--- Cycle over nMarkersInt interface to determine communication pattern. ---*/

  avgDistance = maxDistance = 0.0;
  unsigned long totalTargetPoints = 0;

  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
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
    if (nVertexTarget) targetVertices[markTarget].resize(nVertexTarget);

    const auto nPossibleDonor = accumulate(bufferReceiveNVertexDonor, bufferReceiveNVertexDonor + nProcessor, 0ul);

    bufferSendCoord.resize(maxLocalVertexDonor, nDim);
    bufferSendGlobalPoint.resize(maxLocalVertexDonor);
    bufferReceiveCoord.resize(nProcessor * maxLocalVertexDonor, nDim);
    bufferReceiveGlobalPoint.resize(nProcessor * maxLocalVertexDonor);

    /*--- Collect coordinates and global point indices. ---*/
    CollectVertexInfo(markDonor, markTarget, nVertexDonor, nDim);

    /*--- Find the closest donor points to each target. ---*/
    SU2_OMP_PARALLEL {
      /*--- Working array for this thread. ---*/
      auto& donorInfo = donorInfoVec[omp_get_thread_num()];
      donorInfo.resize(nPossibleDonor);

      su2double avgDist = 0.0, maxDist = 0.0;
      unsigned long numTarget = 0;

      SU2_OMP_FOR_DYN(roundUpDiv(nVertexTarget, 2 * omp_get_max_threads()))
      for (auto iVertexTarget = 0ul; iVertexTarget < nVertexTarget; iVertexTarget++) {
        auto& targetVertex = targetVertices[markTarget][iVertexTarget];
        const auto pointTarget = targetGeometry->vertex[markTarget][iVertexTarget]->GetNode();

        if (!targetGeometry->nodes->GetDomain(pointTarget)) continue;

        /*--- Coordinates of the target point. ---*/
        const su2double* coordI = targetGeometry->nodes->GetCoord(pointTarget);

        /*--- If the relative-frame sliding plane is active, precompute (once per target vertex, not per
         *    donor candidate) the rotated target coordinate and the donor-zone rotation matrix: both are
         *    invariant across every donor candidate visited in the loop below. ---*/
        const bool relframeSp =
            config[targetZone]->GetBoolRelFrameSlidingPlane() || config[donorZone]->GetBoolRelFrameSlidingPlane();
        su2double rotCoordI[3] = {0.0, 0.0, 0.0};
        su2double donorRotMatrix[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        bool rotateDonor = false;
        const su2double zeros[3] = {0.0};

        if (relframeSp) {
          for (unsigned short iDim = 0; iDim < 3; iDim++) rotCoordI[iDim] = coordI[iDim];

          if (config[targetZone]->GetRotatingFrame() == YES) {
            su2double omegaI[3] = {0.0, 0.0, 0.0};
            su2double dt = config[targetZone]->GetDeltaUnstTimeND();
            unsigned long timeIter = config[targetZone]->GetTimeIter();
            for (unsigned short iDim = 0; iDim < 3; iDim++) {
              omegaI[iDim] = config[targetZone]->GetRotationRate(iDim) / config[targetZone]->GetOmegaRef();
            }

            /*--- Compute the rotation matrix. Note that the implicit
            ordering is rotation about the x-axis, y-axis, then z-axis. ---*/
            su2double theta = omegaI[0] * dt * timeIter;
            su2double phi = omegaI[1] * dt * timeIter;
            su2double psi = omegaI[2] * dt * timeIter;
            su2double rotMatrix[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            GeometryToolbox::RotationMatrix(theta, phi, psi, rotMatrix);

            /*--- Compute transformed point coordinates. ---*/
            GeometryToolbox::Rotate(rotMatrix, zeros, coordI, rotCoordI);
          }

          if (config[donorZone]->GetRotatingFrame() == YES) {
            rotateDonor = true;
            su2double omegaJ[3] = {0.0, 0.0, 0.0};
            su2double dt = config[donorZone]->GetDeltaUnstTimeND();
            unsigned long timeIter = config[donorZone]->GetTimeIter();
            for (unsigned short iDim = 0; iDim < 3; iDim++) {
              omegaJ[iDim] = config[donorZone]->GetRotationRate(iDim) / config[donorZone]->GetOmegaRef();
            }

            /*--- Compute the rotation matrix. Note that the implicit
            ordering is rotation about the x-axis, y-axis, then z-axis. ---*/
            su2double theta = omegaJ[0] * dt * timeIter;
            su2double phi = omegaJ[1] * dt * timeIter;
            su2double psi = omegaJ[2] * dt * timeIter;
            GeometryToolbox::RotationMatrix(theta, phi, psi, donorRotMatrix);
          }
        }

        /*--- Compute all distances. ---*/
        for (int iProcessor = 0, iDonor = 0; iProcessor < nProcessor; ++iProcessor) {
          for (auto jVertex = 0ul; jVertex < bufferReceiveNVertexDonor[iProcessor]; ++jVertex) {
            const auto idx = iProcessor * maxLocalVertexDonor + jVertex;
            const auto pGlobalPoint = bufferReceiveGlobalPoint[idx];
            const su2double* coordJ = bufferReceiveCoord[idx];

            /*--- Rotate the donor point before matching if sliding plane for relative frame is activated. ---*/
            if (relframeSp) {
              su2double rotCoordJ[3] = {coordJ[0], coordJ[1], coordJ[2]};
              if (rotateDonor) GeometryToolbox::Rotate(donorRotMatrix, zeros, coordJ, rotCoordJ);

              const auto dist2 = GeometryToolbox::SquaredDistance(nDim, rotCoordI, rotCoordJ);
              donorInfo[iDonor++] = DonorInfo(dist2, pGlobalPoint, iProcessor);
            } else {
              const auto dist2 = GeometryToolbox::SquaredDistance(nDim, coordI, coordJ);
              donorInfo[iDonor++] = DonorInfo(dist2, pGlobalPoint, iProcessor);
            }
          }
        }

        /*--- Find k closest points. ---*/
        partial_sort(donorInfo.begin(), donorInfo.begin() + nDonor, donorInfo.end(),
                     [](const DonorInfo& a, const DonorInfo& b) {
                       /*--- Global index is used as tie-breaker to make sorted order independent of initial. ---*/
                       return (a.dist != b.dist) ? (a.dist < b.dist) : (a.pidx < b.pidx);
                     });

        /*--- Update stats. ---*/
        numTarget += 1;
        su2double d = sqrt(donorInfo[0].dist);
        avgDist += d;
        maxDist = max(maxDist, d);

        /*--- Compute interpolation numerators and denominator. ---*/
        su2double denom = 0.0;
        for (auto iDonor = 0ul; iDonor < nDonor; ++iDonor) {
          donorInfo[iDonor].dist = 1.0 / (donorInfo[iDonor].dist + eps);
          denom += donorInfo[iDonor].dist;
        }

        /*--- Set interpolation coefficients. ---*/
        targetVertex.resize(nDonor);

        for (auto iDonor = 0ul; iDonor < nDonor; ++iDonor) {
          targetVertex.globalPoint[iDonor] = donorInfo[iDonor].pidx;
          targetVertex.processor[iDonor] = donorInfo[iDonor].proc;
          targetVertex.coefficient[iDonor] = donorInfo[iDonor].dist / denom;
        }
      }
      END_SU2_OMP_FOR
      AtomicAdd(numTarget, totalTargetPoints);
      AtomicAdd(avgDist, avgDistance);
      AtomicMax(maxDist, maxDistance);
    }
    END_SU2_OMP_PARALLEL
  }

  delete[] bufferReceiveNVertexDonor;

  unsigned long tmp = totalTargetPoints;
  SU2_MPI::Allreduce(&tmp, &totalTargetPoints, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  su2double tmp1 = avgDistance, tmp2 = maxDistance;
  SU2_MPI::Allreduce(&tmp1, &avgDistance, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&tmp2, &maxDistance, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  avgDistance /= totalTargetPoints;
}
