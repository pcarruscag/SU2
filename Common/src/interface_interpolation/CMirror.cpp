/*!
 * \file CMirror.cpp
 * \brief Implementation of mirror interpolation (conservative approach in FSI problems).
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

#include "../../include/interface_interpolation/CMirror.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/toolboxes/printing_toolbox.hpp"

CMirror::CMirror(CGeometry**** geometryContainer, const CConfig* const* config, const CInterpolator* interpolator,
                 unsigned int iZone, unsigned int jZone)
    : CInterpolator(geometryContainer, config, iZone, jZone), transpInterpolator(interpolator) {
  using PrintingToolbox::to_string;
  if (jZone < iZone) {
    SU2_MPI::Error(string("The order of the zones does not allow conservative interpolation to be setup.\n"
                          "Swap zones ") +
                       to_string(iZone) + string(" and ") + to_string(jZone) + string("."),
                   CURRENT_FUNCTION);
  }
  SetTransferCoeff(geometryContainer, config);
}

void CMirror::SetTransferCoeff(CGeometry**** valGeometry, const CConfig* const* config) {
  const int nProcessor = size;

  vector<unsigned long> allNumVertexTarget(nProcessor);
  vector<unsigned long> allNumVertexDonor(nProcessor);
  vector<unsigned long> allNumNodeDonor(nProcessor);

  /*--- The target vertex information of the transpose interpolator. ---*/
  const auto& donorVertices = transpInterpolator->targetVertices;

  targetVertices.resize(config[targetZone]->GetnMarkerAll());

  /*--- Number of markers on the interface ---*/
  const auto nMarkerInt = (config[targetZone]->GetMarkerNZoneInterface()) / 2;

  /*--- For the number of markers on the interface... ---*/
  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
    /* High level procedure:
     * - Gather the interpolation matrix of the donor valGeometry;
     * - Set the interpolation matrix of the target as the transpose.
     */

    /*--- On the donor side: find the tag of the boundary sharing the interface ---*/
    const auto markDonor = config[donorZone]->FindInterfaceMarker(iMarkerInt);

    /*--- On the target side: find the tag of the boundary sharing the interface ---*/
    const auto markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);

    /*--- Checks if the zone contains the interface, if not continue to the next step ---*/
    if (!CheckInterfaceBoundary(markDonor, markTarget)) continue;

    unsigned long nVertexDonor = 0, nVertexTarget = 0;
    if (markDonor != -1) nVertexDonor = donorGeometry->GetnVertex(markDonor);
    if (markTarget != -1) nVertexTarget = targetGeometry->GetnVertex(markTarget);

    /*--- Count the number of donor nodes on the donor valGeometry. ---*/
    unsigned long nVertexDonorLocal = 0;
    unsigned long nNodeDonorLocal = 0;
    for (auto iVertex = 0ul; iVertex < nVertexDonor; iVertex++) {
      const auto iPoint = donorGeometry->vertex[markDonor][iVertex]->GetNode();
      if (donorGeometry->nodes->GetDomain(iPoint)) {
        nNodeDonorLocal += donorVertices[markDonor][iVertex].NDonor();
        nVertexDonorLocal++;
      }
    }

    /*--- Communicate vertex and donor node counts. ---*/
    SU2_MPI::Allgather(&nVertexTarget, 1, MPI_UNSIGNED_LONG, allNumVertexTarget.data(), 1, MPI_UNSIGNED_LONG,
                       SU2_MPI::GetComm());
    SU2_MPI::Allgather(&nVertexDonorLocal, 1, MPI_UNSIGNED_LONG, allNumVertexDonor.data(), 1, MPI_UNSIGNED_LONG,
                       SU2_MPI::GetComm());
    SU2_MPI::Allgather(&nNodeDonorLocal, 1, MPI_UNSIGNED_LONG, allNumNodeDonor.data(), 1, MPI_UNSIGNED_LONG,
                       SU2_MPI::GetComm());

    /*--- Copy donor interpolation matrix (triplet format). ---*/
    vector<long> sendGlobalIndex(nNodeDonorLocal);
    vector<long> sendDonorIndex(nNodeDonorLocal);
    vector<su2double> sendDonorCoeff(nNodeDonorLocal);

    for (auto iVertex = 0ul, iDonor = 0ul; iVertex < nVertexDonor; ++iVertex) {
      auto& donorVertex = donorVertices[markDonor][iVertex];
      const auto iPoint = donorGeometry->vertex[markDonor][iVertex]->GetNode();

      if (!donorGeometry->nodes->GetDomain(iPoint)) continue;

      const auto nDonor = donorVertex.NDonor();
      const auto donorGlobalIndex = donorGeometry->nodes->GetGlobalIndex(iPoint);

      for (auto i = 0u; i < nDonor; ++i) {
        sendGlobalIndex[iDonor] = donorGlobalIndex;
        sendDonorIndex[iDonor] = donorVertex.globalPoint[i];
        sendDonorCoeff[iDonor] = donorVertex.coefficient[i];
        ++iDonor;
      }
    }

    /*--- Sort the matrix by donor index, effectively transposing the triplets. ---*/
    vector<int> order(nNodeDonorLocal);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&sendDonorIndex](int i, int j) { return sendDonorIndex[i] < sendDonorIndex[j]; });
    for (int i = 0; i < int(nNodeDonorLocal); ++i) {
      int j = order[i];
      while (j < i) j = order[j];
      if (i == j) continue;
      swap(sendGlobalIndex[i], sendGlobalIndex[j]);
      swap(sendDonorIndex[i], sendDonorIndex[j]);
      swap(sendDonorCoeff[i], sendDonorCoeff[j]);
    }
    vector<int>().swap(order);  // no longer needed

    /*--- Communicate donor interpolation matrix and info. We only gather the
     *    matrix in ranks that need it, i.e. have target vertices, to avoid
     *    potentially huge memory usage when running in parallel. This is an
     *    in-place Gatherv (done manually due to AD issues in the past). ---*/

    vector<int> iSendProcessor;
    for (int iProcessor = 0; iProcessor < nProcessor; ++iProcessor)
      if (allNumVertexDonor[iProcessor] != 0) iSendProcessor.push_back(iProcessor);

    const int nSend = iSendProcessor.size();

    vector<long*> globalIndex(nSend, nullptr), donorIndex(nSend, nullptr);
    vector<su2double*> donorCoeff(nSend, nullptr);

    /*--- For each "target processor" that needs the interpolation matrix. ---*/
    for (int iProcessor = 0; iProcessor < nProcessor; ++iProcessor) {
      if (allNumVertexTarget[iProcessor] == 0) continue;

      /*--- For each "donor processor that contain a part of the matrix. ---*/
      for (int iSend = 0; iSend < nSend; ++iSend) {
        const auto jProcessor = iSendProcessor[iSend];
        const auto numCoeff = allNumNodeDonor[jProcessor];

        if ((rank == iProcessor) && (rank == jProcessor)) {
          /*--- "Self" communication. ---*/
          globalIndex[iSend] = sendGlobalIndex.data();
          donorIndex[iSend] = sendDonorIndex.data();
          donorCoeff[iSend] = sendDonorCoeff.data();
        } else if (rank == iProcessor) {
          /*--- "I'm" the target, allocate and receive. ---*/
          globalIndex[iSend] = new long[numCoeff];
          donorIndex[iSend] = new long[numCoeff];
          donorCoeff[iSend] = new su2double[numCoeff];
          SU2_MPI::Recv(globalIndex[iSend], numCoeff, MPI_LONG, jProcessor, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
          SU2_MPI::Recv(donorIndex[iSend], numCoeff, MPI_LONG, jProcessor, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
          SU2_MPI::Recv(donorCoeff[iSend], numCoeff, MPI_DOUBLE, jProcessor, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
        } else if (rank == jProcessor) {
          /*--- "I'm" the donor, send. ---*/
          SU2_MPI::Send(sendGlobalIndex.data(), numCoeff, MPI_LONG, iProcessor, 0, SU2_MPI::GetComm());
          SU2_MPI::Send(sendDonorIndex.data(), numCoeff, MPI_LONG, iProcessor, 0, SU2_MPI::GetComm());
          SU2_MPI::Send(sendDonorCoeff.data(), numCoeff, MPI_DOUBLE, iProcessor, 0, SU2_MPI::GetComm());
        }
      }
    }

    if (nVertexTarget) targetVertices[markTarget].resize(nVertexTarget);

    /*--- Loop over the vertices on the target marker, define one row of the transpose matrix. ---*/

    SU2_OMP_PARALLEL {
      SU2_OMP_FOR_DYN(roundUpDiv(nVertexTarget, 2 * omp_get_max_threads()))
      for (auto iVertex = 0ul; iVertex < nVertexTarget; ++iVertex) {
        auto& targetVertex = targetVertices[markTarget][iVertex];
        const auto iPoint = targetGeometry->vertex[markTarget][iVertex]->GetNode();

        if (!targetGeometry->nodes->GetDomain(iPoint)) continue;

        /*--- Any point of the donor valGeometry, that has this target point as a donor, becomes a donor. ---*/
        const long targetGlobalIndex = targetGeometry->nodes->GetGlobalIndex(iPoint);

        /*--- Count donors and safe the binary search results (this is why we sorted the matrix). ---*/
        auto nDonor = 0ul;
        vector<pair<long*, long*> > ranges(nSend);
        for (int iSend = 0; iSend < nSend; ++iSend) {
          const auto iProcessor = iSendProcessor[iSend];
          const auto numCoeff = allNumNodeDonor[iProcessor];
          auto p = equal_range(donorIndex[iSend], donorIndex[iSend] + numCoeff, targetGlobalIndex);
          nDonor += (p.second - p.first);
          ranges[iSend] = p;
        }

        targetVertex.resize(nDonor);

        /*--- Use the search results to set the interpolation coefficients. ---*/
        for (int iSend = 0, iDonor = 0; iSend < nSend; ++iSend) {
          const auto iProcessor = iSendProcessor[iSend];

          const auto first = ranges[iSend].first - donorIndex[iSend];
          const auto last = ranges[iSend].second - donorIndex[iSend];

          for (auto iCoeff = first; iCoeff < last; ++iCoeff) {
            targetVertex.processor[iDonor] = iProcessor;
            targetVertex.coefficient[iDonor] = donorCoeff[iSend][iCoeff];
            targetVertex.globalPoint[iDonor] = globalIndex[iSend][iCoeff];
            ++iDonor;
          }
        }
      }
      END_SU2_OMP_FOR
    }
    END_SU2_OMP_PARALLEL

    /*--- Free the heap allocations. ---*/
    for (auto ptr : globalIndex)
      if (ptr != sendGlobalIndex.data()) delete[] ptr;
    for (auto ptr : donorIndex)
      if (ptr != sendDonorIndex.data()) delete[] ptr;
    for (auto ptr : donorCoeff)
      if (ptr != sendDonorCoeff.data()) delete[] ptr;

  }  // end marker loop
}
