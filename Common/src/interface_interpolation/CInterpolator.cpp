/*!
 * \file CInterpolator.cpp
 * \brief Definition of the base class for interface interpolation.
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

#include "../../include/interface_interpolation/CInterpolator.hpp"

#include <set>

#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"

CInterpolator::CInterpolator(CGeometry**** geometryContainer, const CConfig* const* config, unsigned int iZone,
                             unsigned int jZone)
    : rank(SU2_MPI::GetRank()),
      size(SU2_MPI::GetSize()),
      donorZone(iZone),
      targetZone(jZone),
      geometry(geometryContainer),
      donorGeometry(geometryContainer[iZone][INST_0][MESH_0]),
      targetGeometry(geometryContainer[jZone][INST_0][MESH_0]) {}

bool CInterpolator::CheckInterfaceBoundary(int markDonor, int markTarget) {
  /*--- Determine whether the boundary is not on the rank because of
   *    the partition or because it is not part of the zone. ---*/
  int donorCheck = -1, targetCheck = -1;
  SU2_MPI::Allreduce(&markDonor, &donorCheck, 1, MPI_INT, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&markTarget, &targetCheck, 1, MPI_INT, MPI_MAX, SU2_MPI::GetComm());
  return (donorCheck != -1) && (targetCheck != -1);
}

bool CInterpolator::CheckZonesInterface(const CConfig* donor, const CConfig* target) {
  /*--- Loop over all interface markers to find if the 2 zones share any interface boundary. ---*/
  for (auto iInter = 0; iInter < (donor->GetMarkerNZoneInterface() / 2); iInter++) {
    if (CheckInterfaceBoundary(donor->FindInterfaceMarker(iInter), target->FindInterfaceMarker(iInter))) return true;
  }
  return false;
}

void CInterpolator::DetermineArraySize(int markDonor, int markTarget, unsigned long nVertexDonor, unsigned short nDim) {
  /*--- Count donor vertices. ---*/
  auto valNLocalVertexDonor = 0ul;
  for (auto iVertex = 0ul; iVertex < nVertexDonor; iVertex++) {
    auto iPointDonor = donorGeometry->vertex[markDonor][iVertex]->GetNode();
    valNLocalVertexDonor += donorGeometry->nodes->GetDomain(iPointDonor);
  }

  bufferSendNVertexDonor[0] = valNLocalVertexDonor;

  /*--- Send Interface vertex information --*/
  SU2_MPI::Allreduce(&valNLocalVertexDonor, &maxLocalVertexDonor, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendNVertexDonor, 1, MPI_UNSIGNED_LONG, bufferReceiveNVertexDonor, 1, MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());
}

void CInterpolator::CollectVertexInfo(int markDonor, int markTarget, unsigned long nVertexDonor, unsigned short nDim) {
  bufferSendCoord.resize(maxLocalVertexDonor, nDim);
  bufferSendGlobalPoint.resize(maxLocalVertexDonor) = -1;

  /*--- Copy coordinates and point to the auxiliar vector --*/
  unsigned long iLocalVertexDonor = 0;

  for (unsigned long iVertex = 0; iVertex < nVertexDonor; iVertex++) {
    auto iPointDonor = donorGeometry->vertex[markDonor][iVertex]->GetNode();
    if (donorGeometry->nodes->GetDomain(iPointDonor)) {
      bufferSendGlobalPoint[iLocalVertexDonor] = donorGeometry->nodes->GetGlobalIndex(iPointDonor);
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        bufferSendCoord(iLocalVertexDonor, iDim) = donorGeometry->nodes->GetCoord(iPointDonor, iDim);
      iLocalVertexDonor++;
    }
  }

  SU2_MPI::Allgather(bufferSendCoord.data(), maxLocalVertexDonor * nDim, MPI_DOUBLE, bufferReceiveCoord.data(),
                     maxLocalVertexDonor * nDim, MPI_DOUBLE, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendGlobalPoint.data(), maxLocalVertexDonor, MPI_UNSIGNED_LONG,
                     bufferReceiveGlobalPoint.data(), maxLocalVertexDonor, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
}

unsigned long CInterpolator::CollectElementInfo(int markDonor, unsigned short nDim, bool compress,
                                                vector<unsigned long>& allNumElem, vector<unsigned short>& numNodes,
                                                su2matrix<long>& idxNodes) const {
  const auto maxElemNodes = (nDim == 2u) ? 2u : 4u;  // line and quad respectively

  unsigned long nElemDonor = 0;
  if (markDonor != -1) nElemDonor = donorGeometry->GetnElemBound(markDonor);

  allNumElem.resize(size);
  SU2_MPI::Allgather(&nElemDonor, 1, MPI_UNSIGNED_LONG, allNumElem.data(), 1, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

  auto nMaxElemDonor = *max_element(allNumElem.begin(), allNumElem.end());

  vector<unsigned short> bufferSendNum(nMaxElemDonor);
  su2matrix<long> bufferSendIdx(nMaxElemDonor, maxElemNodes);

  numNodes.resize(nMaxElemDonor * size);
  idxNodes.resize(nMaxElemDonor * size, maxElemNodes);

  for (auto iElem = 0ul; iElem < nElemDonor; ++iElem) {
    const auto nNode = donorGeometry->bound[markDonor][iElem]->GetnNodes();
    bufferSendNum[iElem] = nNode;
    assert(nNode <= maxElemNodes && "Donor element has too many nodes.");

    for (auto iNode = 0u; iNode < nNode; ++iNode) {
      auto iPoint = donorGeometry->bound[markDonor][iElem]->GetNode(iNode);
      auto iPointGlobal = donorGeometry->nodes->GetGlobalIndex(iPoint);
      bufferSendIdx(iElem, iNode) = iPointGlobal;
    }
  }

  SU2_MPI::Allgather(bufferSendNum.data(), bufferSendNum.size(), MPI_UNSIGNED_SHORT, numNodes.data(),
                     bufferSendNum.size(), MPI_UNSIGNED_SHORT, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendIdx.data(), bufferSendIdx.size(), MPI_LONG, idxNodes.data(), bufferSendIdx.size(),
                     MPI_LONG, SU2_MPI::GetComm());

  if (!compress) return accumulate(allNumElem.begin(), allNumElem.end(), 0ul);

  /*--- Compress the information (overlapping copy do not use memcpy). ---*/

  unsigned long dstIdx = 0;
  for (int iProcessor = 0; iProcessor < size; ++iProcessor) {
    auto srcOffset = iProcessor * nMaxElemDonor;
    for (auto idx = 0u; idx < allNumElem[iProcessor]; ++idx) {
      numNodes[dstIdx] = numNodes[srcOffset + idx];
      for (auto iNode = 0u; iNode < maxElemNodes; ++iNode) idxNodes(dstIdx, iNode) = idxNodes(srcOffset + idx, iNode);
      ++dstIdx;
    }
  }

  return dstIdx;
}

void CInterpolator::ReconstructBoundary(unsigned long zone, int marker) {
  const CGeometry* geom = geometry[zone][INST_0][MESH_0];
  const auto nDim = geom->GetnDim();

  /*--- If this zone has no parts of the marker, it will not participate
   * in the first part of this function (collection). ---*/
  unsigned long nVertex, nElems;
  if (marker != -1) {
    nVertex = geom->GetnVertex(marker);
    nElems = geom->GetnElemBound(marker);
  } else {
    nVertex = 0;
    nElems = 0;
  }

  /*--- Get the number of domain vertices on the marker, and a mapping
   * (iVertex) -> (iLocalVertex, non-domain points being ignored). ---*/
  su2vector<unsigned long> iVertexToILocalVertex(nVertex);
  unsigned long nLocalVertex = 0;
  for (unsigned long iVertex = 0; iVertex < nVertex; iVertex++) {
    const auto iPoint = geom->vertex[marker][iVertex]->GetNode();
    if (geom->nodes->GetDomain(iPoint)) {
      iVertexToILocalVertex[iVertex] = nLocalVertex;
      nLocalVertex++;
    } else {
      iVertexToILocalVertex[iVertex] = numeric_limits<unsigned long>::max();
    }
  }

  // coordinates of all domain vertices on the marker
  su2activematrix valBufferSendCoord(nLocalVertex, nDim);
  // global point IDs of all domain vertices on the marker
  su2vector<unsigned long> valBufferSendGlobalPoint(nVertex);

  /*--- Assign to each domain vertex on the marker, identified by local point ID,
   * a set of surface-neighbor vertices on the marker, identified by global point ID. ---*/
  unordered_map<unsigned long, set<unsigned long> > neighbors;

  /*--- Define or initialize them. ---*/
  for (unsigned long iVertex = 0; iVertex < nVertex; iVertex++) {
    const auto iPoint = geom->vertex[marker][iVertex]->GetNode();
    if (geom->nodes->GetDomain(iPoint)) {
      const auto iLocalVertex = iVertexToILocalVertex[iVertex];
      valBufferSendGlobalPoint[iLocalVertex] = geom->nodes->GetGlobalIndex(iPoint);
      for (unsigned long iDim = 0; iDim < nDim; iDim++)
        valBufferSendCoord(iLocalVertex, iDim) = geom->nodes->GetCoord(iPoint, iDim);
      neighbors.insert(pair<unsigned long, set<unsigned long> >(iPoint, set<unsigned long>()));
    }
  }

  /*--- Define the neighbors map. ---*/
  for (unsigned long iElem = 0; iElem < nElems; iElem++) {
    const CPrimalGrid* elem = geom->bound[marker][iElem];
    for (unsigned short iNode = 0; iNode < elem->GetnNodes(); iNode++) {
      const auto iPoint = elem->GetNode(iNode);
      if (geom->nodes->GetDomain(iPoint)) {
        set<unsigned long>& neighb = neighbors.at(iPoint);
        for (unsigned short iNeighbor = 0; iNeighbor < elem->GetnNeighborNodes(iNode); iNeighbor++) {
          unsigned long jPoint = elem->GetNode(elem->GetNeighborNodes(iNode, iNeighbor));
          unsigned long jPointGlobal = geom->nodes->GetGlobalIndex(jPoint);
          neighb.insert(jPointGlobal);
        }
      }
    }
  }

  // numbers of surface-neighbors of all domain vertices on the marker
  su2vector<unsigned long> bufferSendNLinkedNodes(nLocalVertex);
  // cumsum of bufferSendNLinkedNodes
  su2vector<unsigned long> bufferSendStartLinkedNodes(nLocalVertex);
  unsigned long nLocalLinkedNodes = 0;
  for (unsigned long iVertex = 0; iVertex < nVertex; iVertex++) {
    const auto iPoint = geom->vertex[marker][iVertex]->GetNode();
    if (geom->nodes->GetDomain(iPoint)) {
      const auto iLocalVertex = iVertexToILocalVertex[iVertex];
      bufferSendNLinkedNodes[iLocalVertex] = neighbors.at(iPoint).size();
      bufferSendStartLinkedNodes[iLocalVertex] = nLocalLinkedNodes;
      nLocalLinkedNodes += bufferSendNLinkedNodes[iLocalVertex];
    }
  }
  // global point IDs of surface-neighbors of all domain vertices on the marker
  su2vector<unsigned long> bufferSendLinkedNodes(nLocalLinkedNodes);
  unsigned long index = 0;
  for (unsigned long iVertex = 0; iVertex < nVertex; iVertex++) {
    const auto iPoint = geom->vertex[marker][iVertex]->GetNode();
    if (geom->nodes->GetDomain(iPoint)) {
      for (unsigned long jPointGlobal : neighbors.at(iPoint)) {
        bufferSendLinkedNodes[index] = jPointGlobal;
        index++;
      }
    }
  }

  /*--- Now these arrays of all processes must be joined to a single/global arrays. For this,
   * the entries of StartLinkedNodes must be shifted.
   * Furthermore, the global point IDs in LinkedNodes are replaced by global vertex IDs.
   * For this, the master process collects the data from all processes, joins them and broadcasts them again. ---*/

  /*--- Allocate global arrays. ---*/
  unsigned long nGlobalLinkedNodes;
  SU2_MPI::Allreduce(&nLocalVertex, &nGlobalVertex, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nLocalLinkedNodes, &nGlobalLinkedNodes, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  bufferReceiveCoord.resize(nGlobalVertex, nDim);
  bufferReceiveGlobalPoint.resize(nGlobalVertex);
  bufferReceiveProc.resize(nGlobalVertex);

  bufferReceiveNLinkedNodes.resize(nGlobalVertex);
  bufferReceiveLinkedNodes.resize(nGlobalLinkedNodes);
  bufferReceiveStartLinkedNodes.resize(nGlobalVertex);

  /*--- Master process gathers data from all ranks ---*/
#ifdef HAVE_MPI
  int nProcessor = size, iRank;
  unsigned long receivedNLocalLinkedNodes, receivedNLocalVertex;

  if (rank == MASTER_NODE) {
    /*--- "Receive" from master process, i.e. copy. ---*/
    for (unsigned long iVertex = 0; iVertex < nLocalVertex; iVertex++)
      for (unsigned long iDim = 0; iDim < nDim; iDim++)
        bufferReceiveCoord(iVertex, iDim) = valBufferSendCoord(iVertex, iDim);

    for (unsigned long iVertex = 0; iVertex < nLocalVertex; iVertex++) {
      bufferReceiveGlobalPoint[iVertex] = valBufferSendGlobalPoint[iVertex];
      bufferReceiveProc[iVertex] = MASTER_NODE;
      bufferReceiveNLinkedNodes[iVertex] = bufferSendNLinkedNodes[iVertex];
      bufferReceiveStartLinkedNodes[iVertex] = bufferSendStartLinkedNodes[iVertex];
    }

    for (unsigned long iVertex = 0; iVertex < nLocalLinkedNodes; iVertex++)
      bufferReceiveLinkedNodes[iVertex] = bufferSendLinkedNodes[iVertex];

    unsigned long receivedNLocalVertexSum = nLocalVertex;
    unsigned long receivedNLocalLinkedNodesSum = nLocalLinkedNodes;

    /*--- Receive from other processes to the appropriate position in the buffers and shift StartLinkedNodes indices.
     * ---*/
    for (iRank = 1; iRank < nProcessor; iRank++) {
      SU2_MPI::Recv(&receivedNLocalLinkedNodes, 1, MPI_UNSIGNED_LONG, iRank, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      SU2_MPI::Recv(&bufferReceiveLinkedNodes[receivedNLocalLinkedNodesSum], receivedNLocalLinkedNodes,
                    MPI_UNSIGNED_LONG, iRank, 1, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);

      SU2_MPI::Recv(&receivedNLocalVertex, 1, MPI_UNSIGNED_LONG, iRank, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      SU2_MPI::Recv(bufferReceiveCoord[receivedNLocalVertexSum], nDim * receivedNLocalVertex, MPI_DOUBLE, iRank, 1,
                    SU2_MPI::GetComm(), MPI_STATUS_IGNORE);

      SU2_MPI::Recv(&bufferReceiveGlobalPoint[receivedNLocalVertexSum], receivedNLocalVertex, MPI_UNSIGNED_LONG, iRank,
                    1, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      SU2_MPI::Recv(&bufferReceiveNLinkedNodes[receivedNLocalVertexSum], receivedNLocalVertex, MPI_UNSIGNED_LONG, iRank,
                    1, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      SU2_MPI::Recv(&bufferReceiveStartLinkedNodes[receivedNLocalVertexSum], receivedNLocalVertex, MPI_UNSIGNED_LONG,
                    iRank, 1, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);

      for (unsigned long iVertex = 0; iVertex < receivedNLocalVertex; iVertex++) {
        bufferReceiveProc[receivedNLocalVertexSum + iVertex] = iRank;
        bufferReceiveStartLinkedNodes[receivedNLocalVertexSum + iVertex] += receivedNLocalLinkedNodesSum;
      }

      receivedNLocalVertexSum += receivedNLocalVertex;
      receivedNLocalLinkedNodesSum += receivedNLocalLinkedNodes;
    }
  } else {
    SU2_MPI::Send(&nLocalLinkedNodes, 1, MPI_UNSIGNED_LONG, 0, 0, SU2_MPI::GetComm());
    SU2_MPI::Send(bufferSendLinkedNodes.data(), nLocalLinkedNodes, MPI_UNSIGNED_LONG, 0, 1, SU2_MPI::GetComm());

    SU2_MPI::Send(&nLocalVertex, 1, MPI_UNSIGNED_LONG, 0, 0, SU2_MPI::GetComm());
    SU2_MPI::Send(valBufferSendCoord.data(), valBufferSendCoord.size(), MPI_DOUBLE, 0, 1, SU2_MPI::GetComm());

    SU2_MPI::Send(valBufferSendGlobalPoint.data(), nLocalVertex, MPI_UNSIGNED_LONG, 0, 1, SU2_MPI::GetComm());
    SU2_MPI::Send(bufferSendNLinkedNodes.data(), nLocalVertex, MPI_UNSIGNED_LONG, 0, 1, SU2_MPI::GetComm());
    SU2_MPI::Send(bufferSendStartLinkedNodes.data(), nLocalVertex, MPI_UNSIGNED_LONG, 0, 1, SU2_MPI::GetComm());
  }
#else
  for (unsigned long iVertex = 0; iVertex < nLocalVertex; iVertex++)
    for (unsigned long iDim = 0; iDim < nDim; iDim++)
      bufferReceiveCoord(iVertex, iDim) = valBufferSendCoord(iVertex, iDim);

  for (unsigned long iVertex = 0; iVertex < nGlobalVertex; iVertex++) {
    bufferReceiveGlobalPoint[iVertex] = valBufferSendGlobalPoint[iVertex];
    bufferReceiveProc[iVertex] = MASTER_NODE;
    bufferReceiveNLinkedNodes[iVertex] = bufferSendNLinkedNodes[iVertex];
    bufferReceiveStartLinkedNodes[iVertex] = bufferSendStartLinkedNodes[iVertex];
  }

  for (unsigned long iVertex = 0; iVertex < nGlobalLinkedNodes; iVertex++)
    bufferReceiveLinkedNodes[iVertex] = bufferSendLinkedNodes[iVertex];
#endif

  /*--- Master process replaces global point indices in Buffer_Receive_LinkedNodes by their indices in
   * Buffer_Receive_GlobalPoint, Buffer_Receive_nLinkedNodes etc. ---*/
  if (rank == MASTER_NODE) {
    for (unsigned long iVertex = 0; iVertex < nGlobalVertex; iVertex++) {
      unsigned long* uptr = &bufferReceiveLinkedNodes[bufferReceiveStartLinkedNodes[iVertex]];

      for (unsigned long jLinkedNode = 0; jLinkedNode < bufferReceiveNLinkedNodes[iVertex]; jLinkedNode++) {
        const auto jPoint = uptr[jLinkedNode];
        bool found = false;  // Global point index has been found
        for (unsigned long kVertex = 0; kVertex < nGlobalVertex; kVertex++) {
          if (bufferReceiveGlobalPoint[kVertex] == jPoint) {
            uptr[jLinkedNode] = kVertex;
            found = true;
            break;
          }
        }

        if (!found) {  // remove from list
          for (unsigned long kVertex = jLinkedNode; kVertex < bufferReceiveNLinkedNodes[iVertex] - 1; kVertex++) {
            uptr[kVertex] = uptr[kVertex + 1];
          }
          bufferReceiveNLinkedNodes[iVertex]--;
          jLinkedNode--;
        }
      }
    }
  }

  SU2_MPI::Bcast(bufferReceiveGlobalPoint.data(), nGlobalVertex, MPI_UNSIGNED_LONG, 0, SU2_MPI::GetComm());
  SU2_MPI::Bcast(bufferReceiveCoord.data(), bufferReceiveCoord.size(), MPI_DOUBLE, 0, SU2_MPI::GetComm());
  SU2_MPI::Bcast(bufferReceiveProc.data(), nGlobalVertex, MPI_UNSIGNED_LONG, 0, SU2_MPI::GetComm());

  SU2_MPI::Bcast(bufferReceiveNLinkedNodes.data(), nGlobalVertex, MPI_UNSIGNED_LONG, 0, SU2_MPI::GetComm());
  SU2_MPI::Bcast(bufferReceiveStartLinkedNodes.data(), nGlobalVertex, MPI_UNSIGNED_LONG, 0, SU2_MPI::GetComm());
  SU2_MPI::Bcast(bufferReceiveLinkedNodes.data(), nGlobalLinkedNodes, MPI_UNSIGNED_LONG, 0, SU2_MPI::GetComm());
}
