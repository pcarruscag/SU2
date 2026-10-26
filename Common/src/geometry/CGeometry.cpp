/*!
 * \file CGeometry.cpp
 * \brief Implementation of the base geometry class.
 * \author F. Palacios, T. Economon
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

#include <unordered_set>

#include "../../include/geometry/CGeometry.hpp"
#include "../../include/geometry/elements/CElement.hpp"
#include "../../include/parallelization/omp_structure.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"
#include "../../include/toolboxes/ndflattener.hpp"

CGeometry::CGeometry() : size(SU2_MPI::GetSize()), rank(SU2_MPI::GetRank()) {}

CGeometry::~CGeometry() {
  unsigned long iElem, iElemBound, iVertex;
  unsigned short iMarker;

  if (elem != nullptr) {
    for (iElem = 0; iElem < nElem; iElem++) delete elem[iElem];
    delete[] elem;
  }

  if (bound != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
        delete bound[iMarker][iElemBound];
      }
      delete[] bound[iMarker];
    }
    delete[] bound;
  }

  delete nodes;

  delete edges;

  if (vertex != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        delete vertex[iMarker][iVertex];
      }
      delete[] vertex[iMarker];
    }
    delete[] vertex;
  }

  delete[] nElemBound;
  delete[] nVertex;
  delete[] markerAllSendRecv;
  delete[] tagToMarker;

  delete[] begNode;
  delete[] endNode;
  delete[] nPointLinear;
  delete[] nPointCumulative;

  if (customBoundaryHeatFlux != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      delete[] customBoundaryHeatFlux[iMarker];
    }
    delete[] customBoundaryHeatFlux;
  }

  if (customBoundaryTemperature != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      delete[] customBoundaryTemperature[iMarker];
    }
    delete[] customBoundaryTemperature;
  }

  /*--- Delete structures for MPI point-to-point communication. ---*/

  delete[] bufDP2PRecv;
  delete[] bufDP2PSend;
#ifdef CODI_REVERSE_TYPE
  delete[] bufPDP2PRecv;
  delete[] bufPDP2PSend;
#endif
#ifdef USE_MIXED_PRECISION
  delete[] bufF_P2PRecv;
  delete[] bufF_P2PSend;
#endif
  delete[] bufSP2PRecv;
  delete[] bufSP2PSend;

  delete[] reqP2PSend;
  delete[] reqP2PRecv;

  delete[] reqPP2PSend;
  delete[] reqPP2PRecv;

  delete[] nPointP2PRecv;
  delete[] nPointP2PSend;

  delete[] neighborsP2PSend;
  delete[] neighborsP2PRecv;

  delete[] localPointP2PSend;
  delete[] localPointP2PRecv;

  /*--- Delete structures for MPI periodic communication. ---*/

  delete[] bufDPeriodicRecv;
  delete[] bufDPeriodicSend;

  delete[] bufSPeriodicRecv;
  delete[] bufSPeriodicSend;

  delete[] reqPeriodicSend;
  delete[] reqPeriodicRecv;

  delete[] nPointPeriodicRecv;
  delete[] nPointPeriodicSend;

  delete[] neighborsPeriodicSend;
  delete[] neighborsPeriodicRecv;

  delete[] localPointPeriodicSend;
  delete[] localPointPeriodicRecv;

  delete[] localMarkerPeriodicSend;
  delete[] localMarkerPeriodicRecv;
}

void CGeometry::PreprocessP2PComms(CGeometry* geometry, CConfig* config) {
  /*--- We start with the send and receive lists already available in
   the form of SEND_RECEIVE boundary markers. We will loop through
   these markers and establish the neighboring ranks and number of
   send/recv points per pair. We will store this information and set
   up persistent data structures so that we can reuse them throughout
   the calculation for any point-to-point communications. The goal
   is to break the non-blocking comms into InitiateComms() and
   CompleteComms() in separate routines so that we can overlap the
   communication and computation to hide the communication latency. ---*/

  /*--- Local variables. ---*/

  unsigned short iMarker;
  unsigned long nVertexS, nVertexR, iVertex, markerS, markerR;

  int iRank, iSend, iRecv, count;

  /*--- Create some temporary structures for tracking sends/recvs. ---*/

  int* nPointSendAll = new int[size + 1];
  nPointSendAll[0] = 0;
  int* nPointRecvAll = new int[size + 1];
  nPointRecvAll[0] = 0;
  int* nPointFlag = new int[size];

  for (iRank = 0; iRank < size; iRank++) {
    nPointSendAll[iRank] = 0;
    nPointRecvAll[iRank] = 0;
    nPointFlag[iRank] = -1;
  }
  nPointSendAll[size] = 0;
  nPointRecvAll[size] = 0;

  /*--- Loop through all of our SEND_RECEIVE markers and track
   our sends with each rank. ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) && (config->GetMarkerAllSendRecv(iMarker) > 0)) {
      /*--- Get the destination rank and number of points to send. ---*/

      iRank = config->GetMarkerAllSendRecv(iMarker) - 1;
      nVertexS = geometry->nVertex[iMarker];

      /*--- If we have not visited this element yet, increment our
       number of elements that must be sent to a particular proc. ---*/

      if ((nPointFlag[iRank] != static_cast<int>(iMarker))) {
        nPointFlag[iRank] = static_cast<int>(iMarker);
        nPointSendAll[iRank + 1] += nVertexS;
      }
    }
  }

  delete[] nPointFlag;

  /*--- Communicate the number of points to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nPointSendAll[1]), 1, MPI_INT, &(nPointRecvAll[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  nP2PSend = 0;
  nP2PRecv = 0;

  for (iRank = 0; iRank < size; iRank++) {
    if ((iRank != rank) && (nPointSendAll[iRank + 1] > 0)) nP2PSend++;
    if ((iRank != rank) && (nPointRecvAll[iRank + 1] > 0)) nP2PRecv++;

    nPointSendAll[iRank + 1] += nPointSendAll[iRank];
    nPointRecvAll[iRank + 1] += nPointRecvAll[iRank];
  }

  /*--- Allocate only as much memory as we need for the P2P neighbors. ---*/

  nPointP2PSend = new int[nP2PSend + 1];
  nPointP2PSend[0] = 0;
  nPointP2PRecv = new int[nP2PRecv + 1];
  nPointP2PRecv[0] = 0;

  neighborsP2PSend = new int[nP2PSend];
  neighborsP2PRecv = new int[nP2PRecv];

  iSend = 0;
  iRecv = 0;
  for (iRank = 0; iRank < size; iRank++) {
    if ((nPointSendAll[iRank + 1] > nPointSendAll[iRank]) && (iRank != rank)) {
      neighborsP2PSend[iSend] = iRank;
      nPointP2PSend[iSend + 1] = nPointSendAll[iRank + 1];
      iSend++;
    }

    if ((nPointRecvAll[iRank + 1] > nPointRecvAll[iRank]) && (iRank != rank)) {
      neighborsP2PRecv[iRecv] = iRank;
      nPointP2PRecv[iRecv + 1] = nPointRecvAll[iRank + 1];
      iRecv++;
    }
  }

  /*--- Create a reverse mapping of the message to the rank so that we
   can quickly access the correct data in the buffers when receiving
   messages dynamically. ---*/

  p2PSend2Neighbor.clear();
  for (iSend = 0; iSend < nP2PSend; iSend++) p2PSend2Neighbor[neighborsP2PSend[iSend]] = iSend;

  p2PRecv2Neighbor.clear();
  for (iRecv = 0; iRecv < nP2PRecv; iRecv++) p2PRecv2Neighbor[neighborsP2PRecv[iRecv]] = iRecv;

  delete[] nPointSendAll;
  delete[] nPointRecvAll;

  /*--- Allocate the memory that we need for receiving the conn
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  localPointP2PSend = nullptr;
  localPointP2PSend = new unsigned long[nPointP2PSend[nP2PSend]];
  for (iSend = 0; iSend < nPointP2PSend[nP2PSend]; iSend++) localPointP2PSend[iSend] = 0;

  localPointP2PRecv = nullptr;
  localPointP2PRecv = new unsigned long[nPointP2PRecv[nP2PRecv]];
  for (iRecv = 0; iRecv < nPointP2PRecv[nP2PRecv]; iRecv++) localPointP2PRecv[iRecv] = 0;

  /*--- We allocate the memory for communicating values in a later step
   once we know the maximum packet size that we need to communicate. This
   memory is deallocated and reallocated automatically in the case that
   the previously allocated memory is not sufficient. ---*/

  bufDP2PSend = nullptr;
  bufDP2PRecv = nullptr;

  bufSP2PSend = nullptr;
  bufSP2PRecv = nullptr;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nP2PSend > 0) reqP2PSend = new SU2_MPI::Request[nP2PSend];
  if (nP2PRecv > 0) reqP2PRecv = new SU2_MPI::Request[nP2PRecv];

  if (nP2PSend > 0) reqPP2PSend = new PassiveRequest[nP2PSend];
  if (nP2PRecv > 0) reqPP2PRecv = new PassiveRequest[nP2PRecv];

  /*--- Build lists of local index values for send. ---*/

  count = 0;
  for (iSend = 0; iSend < nP2PSend; iSend++) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) && (config->GetMarkerAllSendRecv(iMarker) > 0)) {
        markerS = iMarker;
        nVertexS = geometry->nVertex[markerS];
        iRank = config->GetMarkerAllSendRecv(markerS) - 1;

        if (iRank == neighborsP2PSend[iSend]) {
          for (iVertex = 0; iVertex < nVertexS; iVertex++) {
            localPointP2PSend[count] = geometry->vertex[markerS][iVertex]->GetNode();
            count++;
          }
        }
      }
    }
  }

  /*--- Build lists of local index values for receive. ---*/

  count = 0;
  for (iRecv = 0; iRecv < nP2PRecv; iRecv++) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) && (config->GetMarkerAllSendRecv(iMarker) > 0)) {
        markerR = iMarker + 1;
        nVertexR = geometry->nVertex[markerR];
        iRank = abs(config->GetMarkerAllSendRecv(markerR)) - 1;

        if (iRank == neighborsP2PRecv[iRecv]) {
          for (iVertex = 0; iVertex < nVertexR; iVertex++) {
            localPointP2PRecv[count] = geometry->vertex[markerR][iVertex]->GetNode();
            count++;
          }
        }
      }
    }
  }

  /*--- In the future, some additional data structures could be created
   here to separate the interior and boundary nodes in order to help
   further overlap computation and communication. ---*/
}

void CGeometry::AllocateP2PComms(unsigned short countPerPoint) {
  /*--- This routine is activated whenever we attempt to perform
   a point-to-point MPI communication with our neighbors but the
   memory buffer allocated is not large enough for the packet size.
   Therefore, we deallocate the previously allocated space and
   reallocate a large enough array. Note that after the first set
   communications, this routine will not need to be called again. ---*/

  if (countPerPoint <= maxCountPerPoint) return;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Store the larger packet size to the class data. ---*/

    maxCountPerPoint = countPerPoint;
    const auto send_size = maxCountPerPoint * nPointP2PSend[nP2PSend];
    const auto recv_size = maxCountPerPoint * nPointP2PRecv[nP2PSend];

    /*-- Deallocate and reallocate our su2double cummunication memory. ---*/
#define SU2_ALLOC_COMM_BUFFERS(SEND, RECV, TYPE) \
  delete[] SEND;                                 \
  SEND = new TYPE[send_size]();                  \
  delete[] RECV;                                 \
  RECV = new TYPE[recv_size]();

    SU2_ALLOC_COMM_BUFFERS(bufDP2PSend, bufDP2PRecv, su2double)
    SU2_ALLOC_COMM_BUFFERS(bufSP2PSend, bufSP2PRecv, unsigned short)
#ifdef CODI_REVERSE_TYPE
    SU2_ALLOC_COMM_BUFFERS(bufPDP2PSend, bufPDP2PRecv, passivedouble)
#endif
#ifdef USE_MIXED_PRECISION
    SU2_ALLOC_COMM_BUFFERS(bufF_P2PSend, bufF_P2PRecv, su2mixedfloat)
#endif
#undef SU2_ALLOC_COMM_BUFFERS
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CGeometry::PostP2PRecvs(CGeometry* geometry, const CConfig* config, CommType commType,
                             unsigned short countPerPoint, bool reverse) const {
  /*--- Launch the non-blocking recv's first. Note that we have stored
   the counts and sources, so we can launch these before we even load
   the data and send from the neighbor ranks. ---*/

  SU2_OMP_MASTER
  for (int iRecv = 0; iRecv < nP2PRecv; iRecv++) {
    const auto iMessage = iRecv;

    /*--- In some instances related to the adjoint solver, we need
     to reverse the direction of communications such that the normal
     send nodes become the recv nodes and vice-versa. ---*/

    if (reverse) {
      /*--- Compute our location in the buffer using the send data
       structure since we are reversing the comms. ---*/

      auto offset = countPerPoint * nPointP2PSend[iRecv];

      /*--- Take advantage of cumulative storage format to get the number
       of elems that we need to recv. Note again that we select the send
       points here as the recv points. ---*/

      auto nPointP2P = nPointP2PSend[iRecv + 1] - nPointP2PSend[iRecv];

      /*--- Total count can include multiple pieces of data per element. ---*/

      auto count = countPerPoint * nPointP2P;

      /*--- Get the rank from which we receive the message. Note again
       that we use the send rank as the source instead of the recv rank. ---*/

      auto source = neighborsP2PSend[iRecv];
      auto tag = source + 1;

      /*--- Post non-blocking recv for this proc. Note that we use the
       send buffer here too. This is important to make sure the arrays
       are the correct size. ---*/

      switch (commType) {
        case CommType::DOUBLE:
          SU2_MPI::Irecv(&(bufDP2PSend[offset]), count, MPI_DOUBLE, source, tag, SU2_MPI::GetComm(),
                         &(reqP2PRecv[iRecv]));
          break;
#ifdef CODI_REVERSE_TYPE
        case CommType::PASSIVE_DOUBLE:
          SelectMPIWrapper<passivedouble>::W::Irecv(&(bufPDP2PSend[offset]), count, MPI_DOUBLE, source, tag,
                                                    SU2_MPI::GetComm(), &GetP2PRecvReq<passivedouble>()[iRecv]);
          break;
#endif
#ifdef USE_MIXED_PRECISION
        case COMM_TYPE::FLOAT:
          SelectMPIWrapper<su2mixedfloat>::W::Irecv(&(bufF_P2PSend[offset]), count, MPI_FLOAT, source, tag,
                                                    SU2_MPI::GetComm(), &GetP2PRecvReq<su2mixedfloat>()[iRecv]);
          break;
#endif
        case CommType::UNSIGNED_SHORT:
          SU2_MPI::Irecv(&(bufSP2PSend[offset]), count, MPI_UNSIGNED_SHORT, source, tag, SU2_MPI::GetComm(),
                         &(reqP2PRecv[iRecv]));
          break;
        default:
          SU2_MPI::Error("Unrecognized data type for point-to-point MPI comms.", CURRENT_FUNCTION);
          break;
      }

    } else {
      /*--- Compute our location in the recv buffer. ---*/

      auto offset = countPerPoint * nPointP2PRecv[iRecv];

      /*--- Take advantage of cumulative storage format to get the number
       of elems that we need to recv. ---*/

      auto nPointP2P = nPointP2PRecv[iRecv + 1] - nPointP2PRecv[iRecv];

      /*--- Total count can include multiple pieces of data per element. ---*/

      auto count = countPerPoint * nPointP2P;

      /*--- Get the rank from which we receive the message. ---*/

      auto source = neighborsP2PRecv[iRecv];
      auto tag = source + 1;

      /*--- Post non-blocking recv for this proc. ---*/

      switch (commType) {
        case CommType::DOUBLE:
          SU2_MPI::Irecv(&(bufDP2PRecv[offset]), count, MPI_DOUBLE, source, tag, SU2_MPI::GetComm(),
                         &(reqP2PRecv[iMessage]));
          break;
#ifdef CODI_REVERSE_TYPE
        case CommType::PASSIVE_DOUBLE:
          SelectMPIWrapper<passivedouble>::W::Irecv(&(bufPDP2PRecv[offset]), count, MPI_DOUBLE, source, tag,
                                                    SU2_MPI::GetComm(), &GetP2PRecvReq<passivedouble>()[iMessage]);
          break;
#endif
#ifdef USE_MIXED_PRECISION
        case COMM_TYPE::FLOAT:
          SelectMPIWrapper<su2mixedfloat>::W::Irecv(&(bufF_P2PRecv[offset]), count, MPI_FLOAT, source, tag,
                                                    SU2_MPI::GetComm(), &GetP2PRecvReq<su2mixedfloat>()[iMessage]);
          break;
#endif
        case CommType::UNSIGNED_SHORT:
          SU2_MPI::Irecv(&(bufSP2PRecv[offset]), count, MPI_UNSIGNED_SHORT, source, tag, SU2_MPI::GetComm(),
                         &(reqP2PRecv[iMessage]));
          break;
        default:
          SU2_MPI::Error("Unrecognized data type for point-to-point MPI comms.", CURRENT_FUNCTION);
          break;
      }
    }
  }
  END_SU2_OMP_MASTER
}

void CGeometry::PostP2PSends(CGeometry* geometry, const CConfig* config, CommType commType,
                             unsigned short countPerPoint, int valISend, bool reverse) const {
  /*--- Post the non-blocking send as soon as the buffer is loaded. ---*/

  /*--- In some instances related to the adjoint solver, we need
   to reverse the direction of communications such that the normal
   send nodes become the recv nodes and vice-versa. ---*/

  SU2_OMP_MASTER
  if (reverse) {
    /*--- Compute our location in the buffer using the recv data
     structure since we are reversing the comms. ---*/

    auto offset = countPerPoint * nPointP2PRecv[valISend];

    /*--- Take advantage of cumulative storage format to get the number
     of points that we need to send. Note again that we select the recv
     points here as the send points. ---*/

    auto nPointP2P = nPointP2PRecv[valISend + 1] - nPointP2PRecv[valISend];

    /*--- Total count can include multiple pieces of data per element. ---*/

    auto count = countPerPoint * nPointP2P;

    /*--- Get the rank to which we send the message. Note again
     that we use the recv rank as the dest instead of the send rank. ---*/

    auto dest = neighborsP2PRecv[valISend];
    auto tag = rank + 1;

    /*--- Post non-blocking send for this proc. Note that we use the
     send buffer here too. This is important to make sure the arrays
     are the correct size. ---*/

    switch (commType) {
      case CommType::DOUBLE:
        SU2_MPI::Isend(&(bufDP2PRecv[offset]), count, MPI_DOUBLE, dest, tag, SU2_MPI::GetComm(),
                       &(reqP2PSend[valISend]));
        break;
#ifdef CODI_REVERSE_TYPE
      case CommType::PASSIVE_DOUBLE:
        SelectMPIWrapper<passivedouble>::W::Isend(&(bufPDP2PRecv[offset]), count, MPI_DOUBLE, dest, tag,
                                                  SU2_MPI::GetComm(), &GetP2PSendReq<passivedouble>()[valISend]);
        break;
#endif
#ifdef USE_MIXED_PRECISION
      case COMM_TYPE::FLOAT:
        SelectMPIWrapper<su2mixedfloat>::W::Isend(&(bufF_P2PRecv[offset]), count, MPI_FLOAT, dest, tag,
                                                  SU2_MPI::GetComm(), &GetP2PSendReq<su2mixedfloat>()[valISend]);
        break;
#endif
      case CommType::UNSIGNED_SHORT:
        SU2_MPI::Isend(&(bufSP2PRecv[offset]), count, MPI_UNSIGNED_SHORT, dest, tag, SU2_MPI::GetComm(),
                       &(reqP2PSend[valISend]));
        break;
      default:
        SU2_MPI::Error("Unrecognized data type for point-to-point MPI comms.", CURRENT_FUNCTION);
        break;
    }

  } else {
    /*--- Compute our location in the send buffer. ---*/

    auto offset = countPerPoint * nPointP2PSend[valISend];

    /*--- Take advantage of cumulative storage format to get the number
     of points that we need to send. ---*/

    auto nPointP2P = nPointP2PSend[valISend + 1] - nPointP2PSend[valISend];

    /*--- Total count can include multiple pieces of data per element. ---*/

    auto count = countPerPoint * nPointP2P;

    /*--- Get the rank to which we send the message. ---*/

    auto dest = neighborsP2PSend[valISend];
    auto tag = rank + 1;

    /*--- Post non-blocking send for this proc. ---*/

    switch (commType) {
      case CommType::DOUBLE:
        SU2_MPI::Isend(&(bufDP2PSend[offset]), count, MPI_DOUBLE, dest, tag, SU2_MPI::GetComm(),
                       &(reqP2PSend[valISend]));
        break;
#ifdef CODI_REVERSE_TYPE
      case CommType::PASSIVE_DOUBLE:
        SelectMPIWrapper<passivedouble>::W::Isend(&(bufPDP2PSend[offset]), count, MPI_DOUBLE, dest, tag,
                                                  SU2_MPI::GetComm(), &GetP2PSendReq<passivedouble>()[valISend]);
        break;
#endif
#ifdef USE_MIXED_PRECISION
      case COMM_TYPE::FLOAT:
        SelectMPIWrapper<su2mixedfloat>::W::Isend(&(bufF_P2PSend[offset]), count, MPI_FLOAT, dest, tag,
                                                  SU2_MPI::GetComm(), &GetP2PSendReq<su2mixedfloat>()[valISend]);
        break;
#endif
      case CommType::UNSIGNED_SHORT:
        SU2_MPI::Isend(&(bufSP2PSend[offset]), count, MPI_UNSIGNED_SHORT, dest, tag, SU2_MPI::GetComm(),
                       &(reqP2PSend[valISend]));
        break;
      default:
        SU2_MPI::Error("Unrecognized data type for point-to-point MPI comms.", CURRENT_FUNCTION);
        break;
    }
  }
  END_SU2_OMP_MASTER
}

void CGeometry::GetCommCountAndType(const CConfig* config, MpiQuantities commType, unsigned short& countPerPoint,
                                    CommType& mpiType) const {
  switch (commType) {
    case MpiQuantities::COORDINATES:
      countPerPoint = nDim;
      mpiType = CommType::DOUBLE;
      break;
    case MpiQuantities::GRID_VELOCITY:
      countPerPoint = nDim;
      mpiType = CommType::DOUBLE;
      break;
    case MpiQuantities::COORDINATES_OLD:
      if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)
        countPerPoint = nDim * 2;
      else
        countPerPoint = nDim;
      mpiType = CommType::DOUBLE;
      break;
    case MpiQuantities::MAX_LENGTH:
      countPerPoint = 1;
      mpiType = CommType::DOUBLE;
      break;
    case MpiQuantities::NEIGHBORS:
      countPerPoint = 1;
      mpiType = CommType::UNSIGNED_SHORT;
      break;
    default:
      SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.", CURRENT_FUNCTION);
      break;
  }
}

void CGeometry::InitiateComms(CGeometry* geometry, const CConfig* config, MpiQuantities commType) const {
  if (nP2PSend == 0) return;

  /*--- Local variables ---*/

  unsigned short iDim;
  unsigned short countPerPoint = 0;
  CommType mpiType{};

  unsigned long iPoint, msgOffset, bufOffset;

  int iMessage, iSend, nSend;

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  GetCommCountAndType(config, commType, countPerPoint, mpiType);

  /*--- Check to make sure we have created a large enough buffer
   for these comms during preprocessing. This is only for the su2double
   buffer. It will be reallocated whenever we find a larger count
   per point. After the first cycle of comms, this should be inactive. ---*/

  geometry->AllocateP2PComms(countPerPoint);

  /*--- Set some local pointers to make access simpler. ---*/

  su2double* bufDSend = geometry->bufDP2PSend;
  unsigned short* bufSSend = geometry->bufSP2PSend;

  su2double* vector = nullptr;

  /*--- Load the specified quantity from the solver into the generic
   communication buffer in the geometry class. ---*/

  /*--- Post all non-blocking recvs first before sends. ---*/

  geometry->PostP2PRecvs(geometry, config, mpiType, countPerPoint, false);

  for (iMessage = 0; iMessage < nP2PSend; iMessage++) {
    /*--- Get the offset in the buffer for the start of this message. ---*/

    msgOffset = nPointP2PSend[iMessage];

    /*--- Total count can include multiple pieces of data per element. ---*/

    nSend = (nPointP2PSend[iMessage + 1] - nPointP2PSend[iMessage]);

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (iSend = 0; iSend < nSend; iSend++) {
      /*--- Get the local index for this communicated data. ---*/

      iPoint = geometry->localPointP2PSend[msgOffset + iSend];

      /*--- Compute the offset in the recv buffer for this point. ---*/

      bufOffset = (msgOffset + iSend) * countPerPoint;

      switch (commType) {
        case MpiQuantities::COORDINATES:
          vector = nodes->GetCoord(iPoint);
          for (iDim = 0; iDim < nDim; iDim++) bufDSend[bufOffset + iDim] = vector[iDim];
          break;
        case MpiQuantities::GRID_VELOCITY:
          vector = nodes->GetGridVel(iPoint);
          for (iDim = 0; iDim < nDim; iDim++) bufDSend[bufOffset + iDim] = vector[iDim];
          break;
        case MpiQuantities::COORDINATES_OLD:
          vector = nodes->GetCoordN(iPoint);
          for (iDim = 0; iDim < nDim; iDim++) {
            bufDSend[bufOffset + iDim] = vector[iDim];
          }
          if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) {
            vector = nodes->GetCoordN1(iPoint);
            for (iDim = 0; iDim < nDim; iDim++) {
              bufDSend[bufOffset + nDim + iDim] = vector[iDim];
            }
          }
          break;
        case MpiQuantities::MAX_LENGTH:
          bufDSend[bufOffset] = nodes->GetMaxLength(iPoint);
          break;
        case MpiQuantities::NEIGHBORS:
          bufSSend[bufOffset] = geometry->nodes->GetnNeighbor(iPoint);
          break;
        default:
          SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.", CURRENT_FUNCTION);
          break;
      }
    }
    END_SU2_OMP_FOR

    /*--- Launch the point-to-point MPI send for this message. ---*/

    geometry->PostP2PSends(geometry, config, mpiType, countPerPoint, iMessage, false);
  }
}

void CGeometry::CompleteComms(CGeometry* geometry, const CConfig* config, MpiQuantities commType) {
  if (nP2PRecv == 0) return;

  /*--- Local variables ---*/

  unsigned short iDim, countPerPoint = 0;
  CommType mpiType{};
  unsigned long iPoint, iRecv, nRecv, msgOffset, bufOffset;

  int ind, source, iMessage, jRecv;

  /*--- Global status so all threads can see the result of Waitany. ---*/
  static SU2_MPI::Status status;

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  GetCommCountAndType(config, commType, countPerPoint, mpiType);

  /*--- Set some local pointers to make access simpler. ---*/

  const su2double* bufDRecv = geometry->bufDP2PRecv;
  const unsigned short* bufSRecv = geometry->bufSP2PRecv;

  /*--- Store the data that was communicated into the appropriate
   location within the local class data structures. Note that we
   recv and store the data in any order to take advantage of the
   non-blocking comms. ---*/

  for (iMessage = 0; iMessage < nP2PRecv; iMessage++) {
    /*--- For efficiency, recv the messages dynamically based on
     the order they arrive. ---*/

    SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Waitany(nP2PRecv, reqP2PRecv, &ind, &status);)

    /*--- Once we have recv'd a message, get the source rank. ---*/

    source = status.MPI_SOURCE;

    /*--- We know the offsets based on the source rank. ---*/

    jRecv = p2PRecv2Neighbor[source];

    /*--- Get the offset in the buffer for the start of this message. ---*/

    msgOffset = nPointP2PRecv[jRecv];

    /*--- Get the number of packets to be received in this message. ---*/

    nRecv = nPointP2PRecv[jRecv + 1] - nPointP2PRecv[jRecv];

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (iRecv = 0; iRecv < nRecv; iRecv++) {
      /*--- Get the local index for this communicated data. ---*/

      iPoint = geometry->localPointP2PRecv[msgOffset + iRecv];

      /*--- Compute the total offset in the recv buffer for this point. ---*/

      bufOffset = (msgOffset + iRecv) * countPerPoint;

      /*--- Store the data correctly depending on the quantity. ---*/

      switch (commType) {
        case MpiQuantities::COORDINATES:
          for (iDim = 0; iDim < nDim; iDim++) nodes->SetCoord(iPoint, iDim, bufDRecv[bufOffset + iDim]);
          break;
        case MpiQuantities::GRID_VELOCITY:
          for (iDim = 0; iDim < nDim; iDim++) nodes->SetGridVel(iPoint, iDim, bufDRecv[bufOffset + iDim]);
          break;
        case MpiQuantities::COORDINATES_OLD:
          nodes->SetCoordN(iPoint, &bufDRecv[bufOffset]);
          if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)
            nodes->SetCoordN1(iPoint, &bufDRecv[bufOffset + nDim]);
          break;
        case MpiQuantities::MAX_LENGTH:
          nodes->SetMaxLength(iPoint, bufDRecv[bufOffset]);
          break;
        case MpiQuantities::NEIGHBORS:
          nodes->SetnNeighbor(iPoint, bufSRecv[bufOffset]);
          break;
        default:
          SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.", CURRENT_FUNCTION);
          break;
      }
    }
    END_SU2_OMP_FOR
  }

  /*--- Verify that all non-blocking point-to-point sends have finished.
   Note that this should be satisfied, as we have received all of the
   data in the loop above at this point. ---*/

#ifdef HAVE_MPI
  SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Waitall(nP2PSend, reqP2PSend, MPI_STATUS_IGNORE);)
#endif
}

void CGeometry::MatchPeriodic(const CConfig* config, unsigned short periodic) {
  unsigned short iMarker, iDim, jMarker, pMarker = 0;
  unsigned short iPeriodic, nPeriodic;

  unsigned long iVertex, iPoint, iPointGlobal, index;
  unsigned long jVertex, jVertex2, jPoint, jPointGlobal;
  unsigned long pVertex = 0, pPoint = 0, pPointGlobal = 0;
  unsigned long nLocalVertexPeriodic = 0, maxLocalVertexPeriodic = 0;
  unsigned long nPointMatch = 0;

  int iProcessor, pProcessor = 0, nProcessor = size;

  bool isBadMatch = false;

  string markerTag;

  su2double coordJ[3], dist, mindist, maxdistLocal, maxdistGlobal;
  const su2double *center, *angles, *trans;
  su2double translation[3] = {0.0, 0.0, 0.0}, dx, dy, dz;
  su2double rotMatrix[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
  su2double rotCoord[3] = {0.0, 0.0, 0.0};

  bool pointOnAxis = false;
  bool chkSamePoint = false;
  su2double distToAxis = 0.0;

  /*--- Tolerance for distance-based match to report warning. ---*/

  su2double epsilon = 1e-6;

  /*--- Evaluate the number of periodic boundary conditions ---*/

  nPeriodic = config->GetnMarkerPeriodic();

  /*--- Send an initial message to the console. ---*/

  if (rank == MASTER_NODE) {
    cout << "Matching the periodic boundary points for marker pair ";
    cout << periodic << "." << endl;
  }

  /*--- Compute the total number of vertices that sit on a periodic
   boundary on our local rank. We only include our "owned" nodes. ---*/

  nLocalVertexPeriodic = 0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) {
      iPeriodic = config->GetMarkerAllPerBound(iMarker);
      if ((iPeriodic == periodic) || (iPeriodic == periodic + nPeriodic / 2)) {
        for (iVertex = 0; iVertex < GetnVertex(iMarker); iVertex++) {
          iPoint = vertex[iMarker][iVertex]->GetNode();
          if (nodes->GetDomain(iPoint)) nLocalVertexPeriodic++;
        }
      }
    }
  }

  /*--- Communicate our local periodic point count globally
   and receive the counts of periodic points from all other ranks.---*/

  auto* bufferSendNVertex = new unsigned long[1];
  auto* bufferRecvNVertex = new unsigned long[nProcessor];

  bufferSendNVertex[0] = nLocalVertexPeriodic;

  /*--- Copy our own count in serial or use collective comms with MPI. ---*/

  SU2_MPI::Allreduce(&nLocalVertexPeriodic, &maxLocalVertexPeriodic, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendNVertex, 1, MPI_UNSIGNED_LONG, bufferRecvNVertex, 1, MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());

  /*--- Prepare buffers to send the information for each
   periodic point to all ranks so that we can match pairs. ---*/

  auto* bufferSendCoord = new su2double[maxLocalVertexPeriodic * nDim];
  auto* bufferSendPoint = new unsigned long[maxLocalVertexPeriodic];
  auto* bufferSendGlobalIndex = new unsigned long[maxLocalVertexPeriodic];
  auto* bufferSendVertex = new unsigned long[maxLocalVertexPeriodic];
  auto* bufferSendMarker = new unsigned long[maxLocalVertexPeriodic];

  auto* bufferRecvCoord = new su2double[nProcessor * maxLocalVertexPeriodic * nDim];
  auto* bufferRecvPoint = new unsigned long[nProcessor * maxLocalVertexPeriodic];
  auto* bufferRecvGlobalIndex = new unsigned long[nProcessor * maxLocalVertexPeriodic];
  auto* bufferRecvVertex = new unsigned long[nProcessor * maxLocalVertexPeriodic];
  auto* bufferRecvMarker = new unsigned long[nProcessor * maxLocalVertexPeriodic];

  unsigned long nBufferCoord = maxLocalVertexPeriodic * nDim;
  unsigned long nBufferPoint = maxLocalVertexPeriodic;
  unsigned long nBufferGlobalIndex = maxLocalVertexPeriodic;
  unsigned long nBufferVertex = maxLocalVertexPeriodic;
  unsigned long nBufferMarker = maxLocalVertexPeriodic;

  for (iVertex = 0; iVertex < maxLocalVertexPeriodic; iVertex++) {
    bufferSendPoint[iVertex] = 0;
    bufferSendGlobalIndex[iVertex] = 0;
    bufferSendVertex[iVertex] = 0;
    bufferSendMarker[iVertex] = 0;
    for (iDim = 0; iDim < nDim; iDim++) bufferSendCoord[iVertex * nDim + iDim] = 0.0;
  }

  /*--- Store the local index, global index, local boundary index,
   marker index, and point coordinates in the buffers for sending.
   Note again that this is only for the current pair of periodic
   markers and for only the "owned" points on each rank. ---*/

  nLocalVertexPeriodic = 0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) {
      iPeriodic = config->GetMarkerAllPerBound(iMarker);
      if ((iPeriodic == periodic) || (iPeriodic == periodic + nPeriodic / 2)) {
        for (iVertex = 0; iVertex < GetnVertex(iMarker); iVertex++) {
          iPoint = vertex[iMarker][iVertex]->GetNode();
          iPointGlobal = nodes->GetGlobalIndex(iPoint);
          if (nodes->GetDomain(iPoint)) {
            bufferSendPoint[nLocalVertexPeriodic] = iPoint;
            bufferSendGlobalIndex[nLocalVertexPeriodic] = iPointGlobal;
            bufferSendVertex[nLocalVertexPeriodic] = iVertex;
            bufferSendMarker[nLocalVertexPeriodic] = iMarker;
            for (iDim = 0; iDim < nDim; iDim++)
              bufferSendCoord[nLocalVertexPeriodic * nDim + iDim] = nodes->GetCoord(iPoint, iDim);
            nLocalVertexPeriodic++;
          }
        }
      }
    }
  }

  /*--- Gather the data for all points on each rank with MPI. ---*/

  SU2_MPI::Allgather(bufferSendCoord, nBufferCoord, MPI_DOUBLE, bufferRecvCoord, nBufferCoord, MPI_DOUBLE,
                     SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendPoint, nBufferPoint, MPI_UNSIGNED_LONG, bufferRecvPoint, nBufferPoint, MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendGlobalIndex, nBufferGlobalIndex, MPI_UNSIGNED_LONG, bufferRecvGlobalIndex,
                     nBufferGlobalIndex, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendVertex, nBufferVertex, MPI_UNSIGNED_LONG, bufferRecvVertex, nBufferVertex,
                     MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendMarker, nBufferMarker, MPI_UNSIGNED_LONG, bufferRecvMarker, nBufferMarker,
                     MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

  /*--- Now that all ranks have the data for all periodic points for
   this pair of periodic markers, we match the individual points
   based on the translation / rotation specified for the marker pair. ---*/

  maxdistLocal = 0.0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) {
      iPeriodic = config->GetMarkerAllPerBound(iMarker);
      if ((iPeriodic == periodic) || (iPeriodic == periodic + nPeriodic / 2)) {
        /*--- Retrieve the supplied periodic information. ---*/

        markerTag = config->GetMarkerAllTagBound(iMarker);
        center = config->GetPeriodicRotCenter(markerTag);
        angles = config->GetPeriodicRotAngles(markerTag);
        trans = config->GetPeriodicTranslation(markerTag);

        /*--- Store (center+trans) as it is constant and will be added. ---*/

        translation[0] = center[0] + trans[0];
        translation[1] = center[1] + trans[1];
        translation[2] = center[2] + trans[2];

        /*--- Store angles separately for clarity. Compute sines/cosines. ---*/

        const su2double theta = angles[0];
        const su2double phi = angles[1];
        const su2double psi = angles[2];
        const su2double cosTheta = cos(theta), sinTheta = sin(theta);
        const su2double cosPhi = cos(phi), sinPhi = sin(phi);
        const su2double cosPsi = cos(psi), sinPsi = sin(psi);

        /*--- Compute the rotation matrix. Note that the implicit
         ordering is rotation about the x-axis, y-axis, then z-axis. ---*/

        rotMatrix[0][0] = cosPhi * cosPsi;
        rotMatrix[1][0] = cosPhi * sinPsi;
        rotMatrix[2][0] = -sinPhi;

        rotMatrix[0][1] = sinTheta * sinPhi * cosPsi - cosTheta * sinPsi;
        rotMatrix[1][1] = sinTheta * sinPhi * sinPsi + cosTheta * cosPsi;
        rotMatrix[2][1] = sinTheta * cosPhi;

        rotMatrix[0][2] = cosTheta * sinPhi * cosPsi + sinTheta * sinPsi;
        rotMatrix[1][2] = cosTheta * sinPhi * sinPsi - sinTheta * cosPsi;
        rotMatrix[2][2] = cosTheta * cosPhi;

        /*--- Loop over each point on the periodic marker that this rank
         holds locally and find the matching point from the donor marker. ---*/

        for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
          iPoint = vertex[iMarker][iVertex]->GetNode();
          iPointGlobal = nodes->GetGlobalIndex(iPoint);

          if (nodes->GetDomain(iPoint)) {
            /*--- Coordinates of the current boundary point ---*/

            const su2double* coordI = nodes->GetCoord(iPoint);

            /*--- Get the position vector from rotation center to point. ---*/

            dx = coordI[0] - center[0];
            dy = coordI[1] - center[1];
            dz = su2double(0.0);
            if (nDim == 3) dz = coordI[2] - center[2];

            /*--- Compute transformed point coordinates. ---*/

            rotCoord[0] = rotMatrix[0][0] * dx + rotMatrix[0][1] * dy + rotMatrix[0][2] * dz + translation[0];
            rotCoord[1] = rotMatrix[1][0] * dx + rotMatrix[1][1] * dy + rotMatrix[1][2] * dz + translation[1];
            rotCoord[2] = rotMatrix[2][0] * dx + rotMatrix[2][1] * dy + rotMatrix[2][2] * dz + translation[2];

            /*--- Check if the point lies on the axis of rotation. ---*/

            pointOnAxis = false;
            distToAxis = 0.0;
            for (iDim = 0; iDim < nDim; iDim++)
              distToAxis += (rotCoord[iDim] - coordI[iDim]) * (rotCoord[iDim] - coordI[iDim]);
            distToAxis = sqrt(distToAxis);

            if (distToAxis < epsilon) pointOnAxis = true;

            /*--- Initialize the distance to a large value. ---*/

            mindist = 1E6;
            pProcessor = 0;
            pPoint = 0;

            /*--- Loop over all of the periodic data that was gathered from
             all ranks in order to find the matching periodic point. ---*/

            for (iProcessor = 0; iProcessor < nProcessor; iProcessor++)
              for (jVertex = 0; jVertex < bufferRecvNVertex[iProcessor]; jVertex++) {
                index = iProcessor * maxLocalVertexPeriodic + jVertex;

                jPoint = bufferRecvPoint[index];
                jPointGlobal = bufferRecvGlobalIndex[index];
                jVertex2 = bufferRecvVertex[index];
                jMarker = bufferRecvMarker[index];

                /*--- Avoid matching the point to itself. Use local point
                 index + processor rather than global index, because global
                 indices are not set on coarse multigrid levels. ---*/

                if ((iProcessor != rank || jPoint != iPoint) || (pointOnAxis)) {
                  dist = 0.0;
                  for (iDim = 0; iDim < nDim; iDim++) {
                    coordJ[iDim] = bufferRecvCoord[index * nDim + iDim];
                    dist += pow(coordJ[iDim] - rotCoord[iDim], 2.0);
                  }
                  dist = sqrt(dist);

                  chkSamePoint = (((dist < mindist) && (iProcessor != rank)) ||
                                  ((dist < mindist) && (iProcessor == rank) && (jPoint != iPoint)));

                  if (chkSamePoint || ((dist < mindist) && (pointOnAxis))) {
                    mindist = dist;
                    pProcessor = iProcessor;
                    pPoint = jPoint;
                    pPointGlobal = jPointGlobal;
                    pVertex = jVertex2;
                    pMarker = jMarker;
                  }
                }
              }

            /*--- Store the data for the best match found. ---*/

            vertex[iMarker][iVertex]->SetDonorPoint(pPoint, pPointGlobal, pVertex, pMarker, pProcessor);
            maxdistLocal = max(maxdistLocal, mindist);
            nPointMatch++;

            if (mindist > epsilon) {
              cout.precision(10);
              cout << endl;
              cout << "   Bad match for point " << iPointGlobal << ".\tNearest";
              cout << " donor distance: " << scientific << mindist << ".";
              maxdistLocal = min(maxdistLocal, 0.0);
              isBadMatch = true;
            }
          }
        }
      }
    }
  }

  /*--- Communicate the final count of matched points and max distance. ---*/

  unsigned long nPointMatchLocal = nPointMatch;
  SU2_MPI::Reduce(&nPointMatchLocal, &nPointMatch, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Reduce(&maxdistLocal, &maxdistGlobal, 1, MPI_DOUBLE, MPI_MAX, MASTER_NODE, SU2_MPI::GetComm());

  if (rank == MASTER_NODE) {
    if (nPointMatch > 0) {
      cout << " Matched " << nPointMatch << " points with a max distance of: ";
      cout << maxdistGlobal << "." << endl;
    } else {
      cout << " No matching points for periodic marker pair ";
      cout << periodic << " in current zone." << endl;
    }

    if (isBadMatch) {
      cout << endl;
      cout << "\n !!! Warning !!!" << endl;
      cout << "Bad matches found. Computation will continue, but be cautious.\n";
    }
  }

  /*--- Free local memory for communications. ---*/

  delete[] bufferSendCoord;
  delete[] bufferSendPoint;
  delete[] bufferRecvCoord;
  delete[] bufferRecvPoint;
  delete[] bufferSendNVertex;
  delete[] bufferRecvNVertex;
  delete[] bufferSendGlobalIndex;
  delete[] bufferSendVertex;
  delete[] bufferSendMarker;
  delete[] bufferRecvGlobalIndex;
  delete[] bufferRecvVertex;
  delete[] bufferRecvMarker;
}

void CGeometry::PreprocessPeriodicComms(CGeometry* geometry, CConfig* config) {
  /*--- We start with the send and receive lists already available in
   the form of stored periodic point-donor pairs. We will loop through
   these markers and establish the neighboring ranks and number of
   send/recv points per pair. We will store this information and set
   up persistent data structures so that we can reuse them throughout
   the calculation for any periodic boundary communications. The goal
   is to break the non-blocking comms into InitiatePeriodicComms() and
   CompletePeriodicComms() in separate routines so that we can overlap the
   communication and computation to hide the communication latency. ---*/

  /*--- Local variables. ---*/

  unsigned short iMarker;
  unsigned long iPoint, iVertex, iPeriodic;

  int iRank, iSend, iRecv, ii, jj;

  /*--- Create some temporary structures for tracking sends/recvs. ---*/

  int* nPointSendAll = new int[size + 1];
  nPointSendAll[0] = 0;
  int* nPointRecvAll = new int[size + 1];
  nPointRecvAll[0] = 0;

  /*--- Store a set of unique (point, marker) pairs per destination rank. ---*/
  using PointMarkerPair = std::pair<unsigned long, unsigned long>;

  auto pairHash = [](const PointMarkerPair& p) -> std::size_t {
    // Use the golden ratio constant and bit mixing to generate pair hash
    std::size_t h1 = std::hash<unsigned long>{}(p.first);
    std::size_t h2 = std::hash<unsigned long>{}(p.second);

    return h1 ^ (h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2));
  };

  using PointMarkerSet = std::unordered_set<PointMarkerPair, decltype(pairHash)>;
  std::vector<PointMarkerSet> pointsSendAll(size, PointMarkerSet(0, pairHash));

  /*--- Loop through all of our periodic markers and track
   our sends with each rank. ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) {
      iPeriodic = config->GetMarkerAllPerBound(iMarker);
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Get the current periodic point index. We only communicate
         the owned nodes on a rank, as the MPI comms will take care of
         the halos after completing the periodic comms. ---*/

        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          /*--- Get the rank that holds the matching periodic point
           on the other marker in the periodic pair. ---*/

          iRank = static_cast<int>(geometry->vertex[iMarker][iVertex]->GetDonorProcessor());

          /*--- Store the (point, marker) pair in the set for the destination rank. ---*/
          pointsSendAll[iRank].insert(std::make_pair(iPoint, static_cast<unsigned long>(iMarker)));
        }
      }
    }
  }

  for (iRank = 0; iRank < size; iRank++) {
    nPointSendAll[iRank + 1] = pointsSendAll[iRank].size();
    nPointRecvAll[iRank + 1] = 0;
  }

  /*--- Communicate the number of points to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many periodic points it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nPointSendAll[1]), 1, MPI_INT, &(nPointRecvAll[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Check how many messages we will be sending and receiving.
   Here we also put the counters into cumulative storage format to
   make the communications simpler. Note that we are allowing each
   rank to communicate to themselves in these counters, although
   it will not be done through MPI. ---*/

  nPeriodicSend = 0;
  nPeriodicRecv = 0;

  for (iRank = 0; iRank < size; iRank++) {
    if ((nPointSendAll[iRank + 1] > 0)) nPeriodicSend++;
    if ((nPointRecvAll[iRank + 1] > 0)) nPeriodicRecv++;

    nPointSendAll[iRank + 1] += nPointSendAll[iRank];
    nPointRecvAll[iRank + 1] += nPointRecvAll[iRank];
  }

  /*--- Allocate only as much memory as needed for the periodic neighbors. ---*/

  nPointPeriodicSend = new int[nPeriodicSend + 1];
  nPointPeriodicSend[0] = 0;
  nPointPeriodicRecv = new int[nPeriodicRecv + 1];
  nPointPeriodicRecv[0] = 0;

  neighborsPeriodicSend = new int[nPeriodicSend];
  neighborsPeriodicRecv = new int[nPeriodicRecv];

  iSend = 0;
  iRecv = 0;
  for (iRank = 0; iRank < size; iRank++) {
    if ((nPointSendAll[iRank + 1] > nPointSendAll[iRank])) {
      neighborsPeriodicSend[iSend] = iRank;
      nPointPeriodicSend[iSend + 1] = nPointSendAll[iRank + 1];
      iSend++;
    }
    if ((nPointRecvAll[iRank + 1] > nPointRecvAll[iRank])) {
      neighborsPeriodicRecv[iRecv] = iRank;
      nPointPeriodicRecv[iRecv + 1] = nPointRecvAll[iRank + 1];
      iRecv++;
    }
  }

  /*--- Create a reverse mapping of the message to the rank so that we
   can quickly access the correct data in the buffers when receiving
   messages dynamically later during the iterations. ---*/

  periodicSend2Neighbor.clear();
  for (iSend = 0; iSend < nPeriodicSend; iSend++) periodicSend2Neighbor[neighborsPeriodicSend[iSend]] = iSend;

  periodicRecv2Neighbor.clear();
  for (iRecv = 0; iRecv < nPeriodicRecv; iRecv++) periodicRecv2Neighbor[neighborsPeriodicRecv[iRecv]] = iRecv;

  delete[] nPointSendAll;
  delete[] nPointRecvAll;

  /*--- Allocate the memory to store the local index values for both
   the send and receive periodic points and periodic index. ---*/

  localPointPeriodicSend = nullptr;
  localPointPeriodicSend = new unsigned long[nPointPeriodicSend[nPeriodicSend]];
  for (iSend = 0; iSend < nPointPeriodicSend[nPeriodicSend]; iSend++) localPointPeriodicSend[iSend] = 0;

  localMarkerPeriodicSend = nullptr;
  localMarkerPeriodicSend = new unsigned long[nPointPeriodicSend[nPeriodicSend]];
  for (iSend = 0; iSend < nPointPeriodicSend[nPeriodicSend]; iSend++) localMarkerPeriodicSend[iSend] = 0;

  localPointPeriodicRecv = nullptr;
  localPointPeriodicRecv = new unsigned long[nPointPeriodicRecv[nPeriodicRecv]];
  for (iRecv = 0; iRecv < nPointPeriodicRecv[nPeriodicRecv]; iRecv++) localPointPeriodicRecv[iRecv] = 0;

  localMarkerPeriodicRecv = nullptr;
  localMarkerPeriodicRecv = new unsigned long[nPointPeriodicRecv[nPeriodicRecv]];
  for (iRecv = 0; iRecv < nPointPeriodicRecv[nPeriodicRecv]; iRecv++) localMarkerPeriodicRecv[iRecv] = 0;

  /*--- We allocate the buffers for communicating values in a later step
   once we know the maximum packet size that we need to communicate. This
   memory is deallocated and reallocated automatically in the case that
   the previously allocated memory is not sufficient. ---*/

  bufDPeriodicSend = nullptr;
  bufDPeriodicRecv = nullptr;

  bufSPeriodicSend = nullptr;
  bufSPeriodicRecv = nullptr;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nPeriodicSend > 0) {
    reqPeriodicSend = new SU2_MPI::Request[nPeriodicSend];
  }
  if (nPeriodicRecv > 0) {
    reqPeriodicRecv = new SU2_MPI::Request[nPeriodicRecv];
  }

  /*--- Allocate arrays for sending the periodic point index and marker
   index to the recv rank so that it can store the local values. Therefore,
   the recv rank can quickly loop through the buffers to unpack the data. ---*/

  unsigned short nPackets = 2;
  auto* idSend = new unsigned long[nPointPeriodicSend[nPeriodicSend] * nPackets];
  for (iSend = 0; iSend < nPointPeriodicSend[nPeriodicSend] * nPackets; iSend++) idSend[iSend] = 0;

  /*--- Re-use set of unique points per destination rank. ---*/
  for (iRank = 0; iRank < size; iRank++) pointsSendAll[iRank].clear();

  /*--- Build the lists of local index and periodic marker index values. ---*/

  ii = 0;
  jj = 0;
  for (iSend = 0; iSend < nPeriodicSend; iSend++) {
    int destRank = neighborsPeriodicSend[iSend];
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) {
        iPeriodic = config->GetMarkerAllPerBound(iMarker);
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          /*--- Get the current periodic point index. We only communicate
           the owned nodes on a rank, as the MPI comms will take care of
           the halos after completing the periodic comms. ---*/

          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (geometry->nodes->GetDomain(iPoint)) {
            /*--- Get the rank that holds the matching periodic point
             on the other marker in the periodic pair. ---*/

            iRank = static_cast<int>(geometry->vertex[iMarker][iVertex]->GetDonorProcessor());

            /*--- If the rank for the current periodic point matches the
             rank of the current send message, then store the local point
             index on the matching periodic point and the periodic marker
             index to be communicated to the recv rank. ---*/

            if (iRank == destRank) {
              /*--- Check if we have already added this (point, marker) pair
               for this destination rank. Use the result if insert(), which is
               a pair whose second element is success. ---*/
              const auto pointMarkerPair = std::make_pair(iPoint, static_cast<unsigned long>(iMarker));
              const auto insertResult = pointsSendAll[destRank].insert(pointMarkerPair);
              if (insertResult.second) {
                localPointPeriodicSend[ii] = iPoint;
                localMarkerPeriodicSend[ii] = static_cast<unsigned long>(iMarker);
                jj = ii * nPackets;
                idSend[jj] = geometry->vertex[iMarker][iVertex]->GetDonorPoint();
                jj++;
                idSend[jj] = static_cast<unsigned long>(iPeriodic);
                ii++;
              }
            }
          }
        }
      }
    }
  }

  /*--- Allocate arrays for receiving the periodic point index and marker
   index to the recv rank so that it can store the local values. ---*/

  auto* idRecv = new unsigned long[nPointPeriodicRecv[nPeriodicRecv] * nPackets];
  for (iRecv = 0; iRecv < nPointPeriodicRecv[nPeriodicRecv] * nPackets; iRecv++) idRecv[iRecv] = 0;

#ifdef HAVE_MPI

  int iMessage, offset, count, source, dest, tag;

  /*--- Launch the non-blocking recv's first. Note that we have stored
   the counts and sources, so we can launch these before we even load
   the data and send from the periodically matching ranks. ---*/

  iMessage = 0;
  for (iRecv = 0; iRecv < nPeriodicRecv; iRecv++) {
    /*--- Compute our location in the recv buffer. ---*/

    offset = nPackets * nPointPeriodicRecv[iRecv];

    /*--- Take advantage of cumulative storage format to get the number
     of elems that we need to recv. ---*/

    count = nPackets * (nPointPeriodicRecv[iRecv + 1] - nPointPeriodicRecv[iRecv]);

    /*--- Get the rank from which we receive the message. ---*/

    source = neighborsPeriodicRecv[iRecv];
    tag = source + 1;

    /*--- Post non-blocking recv for this proc. ---*/

    SU2_MPI::Irecv(&(static_cast<unsigned long*>(idRecv)[offset]), count, MPI_UNSIGNED_LONG, source, tag,
                   SU2_MPI::GetComm(), &(reqPeriodicRecv[iMessage]));

    /*--- Increment message counter. ---*/

    iMessage++;
  }

  /*--- Post the non-blocking sends. ---*/

  iMessage = 0;
  for (iSend = 0; iSend < nPeriodicSend; iSend++) {
    /*--- Compute our location in the send buffer. ---*/

    offset = nPackets * nPointPeriodicSend[iSend];

    /*--- Take advantage of cumulative storage format to get the number
     of points that we need to send. ---*/

    count = nPackets * (nPointPeriodicSend[iSend + 1] - nPointPeriodicSend[iSend]);

    /*--- Get the rank to which we send the message. ---*/

    dest = neighborsPeriodicSend[iSend];
    tag = rank + 1;

    /*--- Post non-blocking send for this proc. ---*/

    SU2_MPI::Isend(&(static_cast<unsigned long*>(idSend)[offset]), count, MPI_UNSIGNED_LONG, dest, tag,
                   SU2_MPI::GetComm(), &(reqPeriodicSend[iMessage]));

    /*--- Increment message counter. ---*/

    iMessage++;
  }

  /*--- Wait for the non-blocking comms to complete. ---*/

  SU2_MPI::Waitall(nPeriodicSend, reqPeriodicSend, MPI_STATUS_IGNORE);
  SU2_MPI::Waitall(nPeriodicRecv, reqPeriodicRecv, MPI_STATUS_IGNORE);

#else

  /*--- Copy my own rank's data into the recv buffer directly in serial. ---*/

  int myStart, myFinal;
  for (int valISend = 0; valISend < nPeriodicSend; valISend++) {
    iRank = geometry->periodicRecv2Neighbor[rank];
    iRecv = geometry->nPointPeriodicRecv[iRank] * nPackets;
    myStart = nPointPeriodicSend[valISend] * nPackets;
    myFinal = nPointPeriodicSend[valISend + 1] * nPackets;
    for (iSend = myStart; iSend < myFinal; iSend++) {
      idRecv[iRecv] = idSend[iSend];
      iRecv++;
    }
  }

#endif

  /*--- Store the local periodic point and marker index values in our
   data structures so we can quickly unpack data during the iterations. ---*/

  ii = 0;
  for (iRecv = 0; iRecv < nPointPeriodicRecv[nPeriodicRecv]; iRecv++) {
    localPointPeriodicRecv[iRecv] = idRecv[ii];
    ii++;
    localMarkerPeriodicRecv[iRecv] = idRecv[ii];
    ii++;
  }

  delete[] idSend;
  delete[] idRecv;
}

void CGeometry::AllocatePeriodicComms(unsigned short countPerPeriodicPoint) {
  /*--- This routine is activated whenever we attempt to perform
   a periodic MPI communication with our neighbors but the
   memory buffer allocated is not large enough for the packet size.
   Therefore, we deallocate the previously allocated arrays and
   reallocate a large enough array. Note that after the first set
   communications, this routine will not need to be called again. ---*/

  if (countPerPeriodicPoint <= maxCountPerPeriodicPoint) return;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Store the larger packet size to the class data. ---*/

    maxCountPerPeriodicPoint = countPerPeriodicPoint;

    /*--- Store the total size of the send/recv arrays for clarity. ---*/

    auto nSend = countPerPeriodicPoint * nPointPeriodicSend[nPeriodicSend];
    auto nRecv = countPerPeriodicPoint * nPointPeriodicRecv[nPeriodicRecv];

    /*-- Deallocate and reallocate our cummunication memory. ---*/

    delete[] bufDPeriodicSend;
    bufDPeriodicSend = new su2double[nSend]();

    delete[] bufDPeriodicRecv;
    bufDPeriodicRecv = new su2double[nRecv]();

    delete[] bufSPeriodicSend;
    bufSPeriodicSend = new unsigned short[nSend]();

    delete[] bufSPeriodicRecv;
    bufSPeriodicRecv = new unsigned short[nRecv]();
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CGeometry::PostPeriodicRecvs(CGeometry* geometry, const CConfig* config, CommType commType,
                                  unsigned short countPerPeriodicPoint) {
  /*--- In parallel, communicate the data with non-blocking send/recv. ---*/

#ifdef HAVE_MPI

  /*--- Launch the non-blocking recv's first. Note that we have stored
   the counts and sources, so we can launch these before we even load
   the data and send from the neighbor ranks. ---*/

  SU2_OMP_MASTER
  for (int iRecv = 0; iRecv < nPeriodicRecv; iRecv++) {
    /*--- Compute our location in the recv buffer. ---*/

    auto offset = countPerPeriodicPoint * nPointPeriodicRecv[iRecv];

    /*--- Take advantage of cumulative storage format to get the number
     of elems that we need to recv. ---*/

    auto nPointPeriodic = nPointPeriodicRecv[iRecv + 1] - nPointPeriodicRecv[iRecv];

    /*--- Total count can include multiple pieces of data per element. ---*/

    auto count = countPerPeriodicPoint * nPointPeriodic;

    /*--- Get the rank from which we receive the message. ---*/

    auto source = neighborsPeriodicRecv[iRecv];
    auto tag = source + 1;

    /*--- Post non-blocking recv for this proc. ---*/

    switch (commType) {
      case CommType::DOUBLE:
        SU2_MPI::Irecv(&(static_cast<su2double*>(bufDPeriodicRecv)[offset]), count, MPI_DOUBLE, source, tag,
                       SU2_MPI::GetComm(), &(reqPeriodicRecv[iRecv]));
        break;
      case CommType::UNSIGNED_SHORT:
        SU2_MPI::Irecv(&(static_cast<unsigned short*>(bufSPeriodicRecv)[offset]), count, MPI_UNSIGNED_SHORT, source,
                       tag, SU2_MPI::GetComm(), &(reqPeriodicRecv[iRecv]));
        break;
      default:
        SU2_MPI::Error("Unrecognized data type for periodic MPI comms.", CURRENT_FUNCTION);
        break;
    }
  }
  END_SU2_OMP_MASTER

#endif
}

void CGeometry::PostPeriodicSends(CGeometry* geometry, const CConfig* config, CommType commType,
                                  unsigned short countPerPeriodicPoint, int valISend) const {
  /*--- In parallel, communicate the data with non-blocking send/recv. ---*/

#ifdef HAVE_MPI
  SU2_OMP_MASTER {
    /*--- Post the non-blocking send as soon as the buffer is loaded. ---*/

    /*--- Compute our location in the send buffer. ---*/

    auto offset = countPerPeriodicPoint * nPointPeriodicSend[valISend];

    /*--- Take advantage of cumulative storage format to get the number
     of points that we need to send. ---*/

    auto nPointPeriodic = (nPointPeriodicSend[valISend + 1] - nPointPeriodicSend[valISend]);

    /*--- Total count can include multiple pieces of data per element. ---*/

    auto count = countPerPeriodicPoint * nPointPeriodic;

    /*--- Get the rank to which we send the message. ---*/

    auto dest = neighborsPeriodicSend[valISend];
    auto tag = rank + 1;

    /*--- Post non-blocking send for this proc. ---*/

    switch (commType) {
      case CommType::DOUBLE:
        SU2_MPI::Isend(&(static_cast<su2double*>(bufDPeriodicSend)[offset]), count, MPI_DOUBLE, dest, tag,
                       SU2_MPI::GetComm(), &(reqPeriodicSend[valISend]));
        break;
      case CommType::UNSIGNED_SHORT:
        SU2_MPI::Isend(&(static_cast<unsigned short*>(bufSPeriodicSend)[offset]), count, MPI_UNSIGNED_SHORT, dest, tag,
                       SU2_MPI::GetComm(), &(reqPeriodicSend[valISend]));
        break;
      default:
        SU2_MPI::Error("Unrecognized data type for periodic MPI comms.", CURRENT_FUNCTION);
        break;
    }
  }
  END_SU2_OMP_MASTER
#else

  /*--- Copy my own rank's data into the recv buffer directly in serial. ---*/

  int myStart, myFinal, iRecv, iRank;
  iRank = geometry->periodicRecv2Neighbor[rank];
  iRecv = geometry->nPointPeriodicRecv[iRank] * countPerPeriodicPoint;
  myStart = nPointPeriodicSend[valISend] * countPerPeriodicPoint;
  myFinal = nPointPeriodicSend[valISend + 1] * countPerPeriodicPoint;

  switch (commType) {
    case CommType::DOUBLE:
      ParallelCopy(myFinal - myStart, &bufDPeriodicSend[myStart], &bufDPeriodicRecv[iRecv]);
      break;
    case CommType::UNSIGNED_SHORT:
      ParallelCopy(myFinal - myStart, &bufSPeriodicSend[myStart], &bufSPeriodicRecv[iRecv]);
      break;
    default:
      SU2_MPI::Error("Unrecognized data type for periodic MPI comms.", CURRENT_FUNCTION);
      break;
  }

#endif
}

void CGeometry::SetEdges() {
  nEdge = 0;
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    for (auto iNode = 0u; iNode < nodes->GetnPoint(iPoint); iNode++) {
      auto jPoint = nodes->GetPoint(iPoint, iNode);
      for (auto jNode = 0u; jNode < nodes->GetnPoint(jPoint); jNode++) {
        if (nodes->GetPoint(jPoint, jNode) == iPoint) {
          auto testEdge = nodes->GetEdge(jPoint, jNode);
          if (testEdge == -1) {
            nodes->SetEdge(iPoint, nEdge, iNode);
            nodes->SetEdge(jPoint, nEdge, jNode);
            nEdge++;
          }
          break;
        }
      }
    }
  }

  edges = new CEdge(nEdge, nDim);

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    for (auto jPoint : nodes->GetPoints(iPoint)) {
      if (iPoint < jPoint) {
        auto iEdge = FindEdge(iPoint, jPoint);
        edges->SetNodes(iEdge, iPoint, jPoint);
      }
    }
  }
  edges->SetPaddingNodes();
}

void CGeometry::SetFaces() {
  //  unsigned long iPoint, jPoint, iFace;
  //  unsigned short jNode, iNode;
  //  long TestFace = 0;
  //
  //  nFace = 0;
  //  for (iPoint = 0; iPoint < nPoint; iPoint++)
  //    for (iNode = 0; iNode < nodes->GetnPoint(iPoint); iNode++) {
  //      jPoint = nodes->GetPoint(iPoint, iNode);
  //      for (jNode = 0; jNode < nodes->GetnPoint(jPoint); jNode++)
  //        if (nodes->GetPoint(jPoint, jNode) == iPoint) {
  //          TestFace = nodes->GetFace(jPoint, jNode);
  //          break;
  //        }
  //      if (TestFace == -1) {
  //        nodes->SetFace(iPoint, nFace, iNode);
  //        nodes->SetFace(jPoint, nFace, jNode);
  //        nFace++;
  //      }
  //    }
  //
  //  face = new CFace*[nFace];
  //
  //  for (iPoint = 0; iPoint < nPoint; iPoint++)
  //    for (iNode = 0; iNode < nodes->GetnPoint(iPoint); iNode++) {
  //      jPoint = nodes->GetPoint(iPoint, iNode);
  //      iFace = FindFace(iPoint, jPoint);
  //      if (iPoint < jPoint) face[iFace] = new CFace(iPoint, jPoint, nDim);
  //    }
}

void CGeometry::TestGeometry() const {
  ofstream paraFile;

  paraFile.open("test_geometry.dat", ios::out);

  auto* normal = new su2double[nDim];

  for (unsigned long iEdge = 0; iEdge < nEdge; iEdge++) {
    paraFile << "Edge index: " << iEdge << endl;
    paraFile << "   Point index: " << edges->GetNode(iEdge, 0) << "\t" << edges->GetNode(iEdge, 1) << endl;
    edges->GetNormal(iEdge, normal);
    paraFile << "      Face normal : ";
    for (unsigned short iDim = 0; iDim < nDim; iDim++) paraFile << normal[iDim] << "\t";
    paraFile << endl;
  }

  paraFile << endl;
  paraFile << endl;
  paraFile << endl;
  paraFile << endl;

  for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
    paraFile << "Marker index: " << iMarker << endl;
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      paraFile << "   Vertex index: " << iVertex << endl;
      paraFile << "      Point index: " << vertex[iMarker][iVertex]->GetNode() << endl;
      paraFile << "      Point coordinates : ";
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        paraFile << nodes->GetCoord(vertex[iMarker][iVertex]->GetNode(), iDim) << "\t";
      }
      paraFile << endl;
      vertex[iMarker][iVertex]->GetNormal(normal);
      paraFile << "         Face normal : ";
      for (unsigned short iDim = 0; iDim < nDim; iDim++) paraFile << normal[iDim] << "\t";
      paraFile << endl;
    }
  }

  delete[] normal;
}

bool CGeometry::SegmentIntersectsPlane(const su2double* segmentP0, const su2double* segmentP1, su2double variableP0,
                                       su2double variableP1, const su2double* planeP0, const su2double* planeNormal,
                                       su2double* intersection, su2double& variableInterp) {
  su2double u[3], v[3], denominator, numerator, aux, modU;
  su2double epsilon =
      1E-6;  // An epsilon is added to eliminate, as much as possible, the posibility of a line that intersects a point
  unsigned short iDim;

  for (iDim = 0; iDim < 3; iDim++) {
    u[iDim] = segmentP1[iDim] - segmentP0[iDim];
    v[iDim] = (planeP0[iDim] + epsilon) - segmentP0[iDim];
  }

  modU = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);

  numerator = (planeNormal[0] + epsilon) * v[0] + (planeNormal[1] + epsilon) * v[1] + (planeNormal[2] + epsilon) * v[2];
  denominator =
      (planeNormal[0] + epsilon) * u[0] + (planeNormal[1] + epsilon) * u[1] + (planeNormal[2] + epsilon) * u[2];

  if (fabs(denominator) <= 0.0) return (false);  // No intersection.

  aux = numerator / denominator;

  if (aux < 0.0 || aux > 1.0) return (false);  // No intersection.

  for (iDim = 0; iDim < 3; iDim++) intersection[iDim] = segmentP0[iDim] + aux * u[iDim];

  /*--- Check that the intersection is in the segment ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    u[iDim] = segmentP0[iDim] - intersection[iDim];
    v[iDim] = segmentP1[iDim] - intersection[iDim];
  }

  variableInterp = variableP0 + (variableP1 - variableP0) * sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) / modU;

  denominator =
      (planeNormal[0] + epsilon) * u[0] + (planeNormal[1] + epsilon) * u[1] + (planeNormal[2] + epsilon) * u[2];
  numerator = (planeNormal[0] + epsilon) * v[0] + (planeNormal[1] + epsilon) * v[1] + (planeNormal[2] + epsilon) * v[2];

  aux = numerator * denominator;

  if (aux > 0.0) return (false);  // intersection outside the segment.

  return (true);
}

bool CGeometry::RayIntersectsTriangle(const su2double orig[3], const su2double dir[3], const su2double vert0[3],
                                      const su2double vert1[3], const su2double vert2[3], su2double* intersect) {
  const passivedouble epsilon = 0.000001;
  su2double edge1[3], edge2[3], tvec[3], pvec[3], qvec[3];
  su2double det, invDet, t, u, v;

  /*--- Find vectors for two edges sharing vert0 ---*/

  GeometryToolbox::Distance(3, vert1, vert0, edge1);
  GeometryToolbox::Distance(3, vert2, vert0, edge2);

  /*--- Begin calculating determinant - also used to calculate U parameter ---*/

  GeometryToolbox::CrossProduct(dir, edge2, pvec);

  /*--- If determinant is near zero, ray lies in plane of triangle ---*/

  det = GeometryToolbox::DotProduct(3, edge1, pvec);

  if (fabs(det) < epsilon) return (false);

  invDet = 1.0 / det;

  /*--- Calculate distance from vert0 to ray origin ---*/

  GeometryToolbox::Distance(3, orig, vert0, tvec);

  /*--- Calculate U parameter and test bounds ---*/

  u = invDet * GeometryToolbox::DotProduct(3, tvec, pvec);

  if (u < 0.0 || u > 1.0) return (false);

  /*--- prepare to test V parameter ---*/

  GeometryToolbox::CrossProduct(tvec, edge1, qvec);

  /*--- Calculate V parameter and test bounds ---*/

  v = invDet * GeometryToolbox::DotProduct(3, dir, qvec);

  if (v < 0.0 || u + v > 1.0) return (false);

  /*--- Calculate t, ray intersects triangle ---*/

  t = invDet * GeometryToolbox::DotProduct(3, edge2, qvec);

  /*--- Compute the intersection point in cartesian coordinates ---*/

  intersect[0] = orig[0] + (t * dir[0]);
  intersect[1] = orig[1] + (t * dir[1]);
  intersect[2] = orig[2] + (t * dir[2]);

  return (true);
}

bool CGeometry::SegmentIntersectsLine(const su2double point0[2], const su2double point1[2], const su2double vert0[2],
                                      const su2double vert1[2]) {
  su2double det, diff0A, diff0B, diff1A, diff1B, intersect[2];

  diff0A = point0[0] - point1[0];
  diff1A = point0[1] - point1[1];

  diff0B = vert0[0] - vert1[0];
  diff1B = vert0[1] - vert1[1];

  det = (diff0A) * (diff1B) - (diff1A) * (diff0B);

  if (det == 0) return false;

  /*--- Compute point of intersection ---*/

  intersect[0] = ((point0[0] * point1[1] - point0[1] * point1[0]) * diff0B -
                  (vert0[0] * vert1[1] - vert0[1] * vert1[0]) * diff0A) /
                 det;

  intersect[1] = ((point0[0] * point1[1] - point0[1] * point1[0]) * diff1B -
                  (vert0[0] * vert1[1] - vert0[1] * vert1[0]) * diff1A) /
                 det;

  /*--- Check that the point is between the two surface points ---*/

  su2double dist0, dist1, length;

  dist0 =
      (intersect[0] - point0[0]) * (intersect[0] - point0[0]) + (intersect[1] - point0[1]) * (intersect[1] - point0[1]);

  dist1 =
      (intersect[0] - point1[0]) * (intersect[0] - point1[0]) + (intersect[1] - point1[1]) * (intersect[1] - point1[1]);

  length = diff0A * diff0A + diff1A * diff1A;

  return (dist0 <= length) && (dist1 <= length);
}

bool CGeometry::SegmentIntersectsTriangle(su2double point0[3], const su2double point1[3], su2double vert0[3],
                                          su2double vert1[3], su2double vert2[3]) {
  su2double dir[3], intersect[3], u[3], v[3], edge1[3], edge2[3], planeNormal[3], denominator, numerator, aux;

  GeometryToolbox::Distance(3, point1, point0, dir);

  if (RayIntersectsTriangle(point0, dir, vert0, vert1, vert2, intersect)) {
    /*--- Check that the intersection is in the segment ---*/

    GeometryToolbox::Distance(3, point0, intersect, u);
    GeometryToolbox::Distance(3, point1, intersect, v);

    GeometryToolbox::Distance(3, vert1, vert0, edge1);
    GeometryToolbox::Distance(3, vert2, vert0, edge2);
    GeometryToolbox::CrossProduct(edge1, edge2, planeNormal);

    denominator = GeometryToolbox::DotProduct(3, planeNormal, u);
    numerator = GeometryToolbox::DotProduct(3, planeNormal, v);

    aux = numerator * denominator;

    /*--- Intersection outside the segment ---*/

    if (aux > 0.0) return (false);

  } else {
    /*--- No intersection with the ray ---*/

    return (false);
  }

  /*--- Intersection inside the segment ---*/

  return (true);
}

void CGeometry::ComputeAirfoilSection(su2double* planeP0, su2double* planeNormal, su2double minXCoord,
                                      su2double maxXCoord, su2double minYCoord, su2double maxYCoord,
                                      su2double minZCoord, su2double maxZCoord, const su2double* flowVariable,
                                      vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                      vector<su2double>& zcoordAirfoil, vector<su2double>& variableAirfoil,
                                      bool originalSurface, CConfig* config) {
  const bool wasActive = AD::BeginPassive();

  unsigned short iMarker, iNode, jNode, iDim, index = 0;
  bool intersect;
  long nextEdge = 0;
  unsigned long iPoint, jPoint, iElem, trailingPoint, airfoilPoint, iVertex, iEdge, pointIndex, jEdge;
  su2double segmentP0[3] = {0.0, 0.0, 0.0}, segmentP1[3] = {0.0, 0.0, 0.0}, variableP0 = 0.0, variableP1 = 0.0,
            intersection[3] = {0.0, 0.0, 0.0}, trailingCoord, *varCoord = nullptr, variableInterp,
            v1[3] = {0.0, 0.0, 0.0}, v3[3] = {0.0, 0.0, 0.0}, crossProduct = 1.0;
  bool foundEdge2;
  passivedouble distValue;
  vector<su2double> xcoordIndex0, ycoordIndex0, zcoordIndex0, variableIndex0, xcoordIndex1, ycoordIndex1, zcoordIndex1,
      variableIndex1;
  vector<unsigned long> iGlobalIDIndex0, jGlobalIDIndex0, iGlobalIDIndex1, jGlobalIDIndex1, iGlobalIDAirfoil,
      jGlobalIDAirfoil;
  vector<unsigned short> conectionIndex0, conectionIndex1;
  vector<unsigned long> duplicate;
  su2double** coordVariation = nullptr;
  vector<su2double> xcoordExtra, ycoordExtra, zcoordExtra, variableExtra;
  vector<unsigned long> iGlobalIDExtra, jGlobalIDExtra;
  vector<bool> addExtra;
  unsigned long edgeDonor;
  bool foundEdge;

#ifdef HAVE_MPI
  unsigned long nLocalEdge, maxLocalEdge, *bufferSendNEdge, *bufferReceiveNEdge, nBufferCoord, nBufferVariable,
      nBufferGlobalID;
  int nProcessor, iProcessor;
  su2double *bufferSendCoord, *bufferReceiveCoord;
  su2double *bufferSendVariable, *bufferReceiveVariable;
  unsigned long *bufferSendGlobalID, *bufferReceiveGlobalID;
#endif

  xcoordAirfoil.clear();
  ycoordAirfoil.clear();
  zcoordAirfoil.clear();
  variableAirfoil.clear();
  iGlobalIDAirfoil.clear();
  jGlobalIDAirfoil.clear();

  /*--- Set the right plane in 2D (note the change in Y-Z plane) ---*/

  if (nDim == 2) {
    planeP0[0] = 0.0;
    planeP0[1] = 0.0;
    planeP0[2] = 0.0;
    planeNormal[0] = 0.0;
    planeNormal[1] = 1.0;
    planeNormal[2] = 0.0;
  }

  /*--- Grid movement is stored using a vertices information,
   we should go from vertex to points ---*/

  if (!originalSurface) {
    coordVariation = new su2double*[nPoint];
    for (iPoint = 0; iPoint < nPoint; iPoint++) coordVariation[iPoint] = new su2double[nDim];

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllGeoEval(iMarker) == YES) {
        for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
          varCoord = vertex[iMarker][iVertex]->GetVarCoord();
          iPoint = vertex[iMarker][iVertex]->GetNode();
          for (iDim = 0; iDim < nDim; iDim++) coordVariation[iPoint][iDim] = varCoord[iDim];
        }
      }
    }
  }

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllGeoEval(iMarker) == YES) {
      for (iElem = 0; iElem < nElemBound[iMarker]; iElem++) {
        pointIndex = 0;

        /*--- To decide if an element is going to be used or not should be done element based,
         The first step is to compute and average coordinate for the element ---*/

        su2double aveXCoord = 0.0;
        su2double aveYCoord = 0.0;
        su2double aveZCoord = 0.0;

        for (iNode = 0; iNode < bound[iMarker][iElem]->GetnNodes(); iNode++) {
          iPoint = bound[iMarker][iElem]->GetNode(iNode);
          aveXCoord += nodes->GetCoord(iPoint, 0);
          aveYCoord += nodes->GetCoord(iPoint, 1);
          if (nDim == 3) aveZCoord += nodes->GetCoord(iPoint, 2);
        }

        aveXCoord /= su2double(bound[iMarker][iElem]->GetnNodes());
        aveYCoord /= su2double(bound[iMarker][iElem]->GetnNodes());
        aveZCoord /= su2double(bound[iMarker][iElem]->GetnNodes());

        /*--- To only cut one part of the nacelle based on the cross product
         of the normal to the plane and a vector that connect the point
         with the center line ---*/

        crossProduct = 1.0;

        if (config->GetGeoDescription() == NACELLE) {
          su2double tiltAngle = config->GetNacelleLocation(3) * PI_NUMBER / 180;
          su2double toeAngle = config->GetNacelleLocation(4) * PI_NUMBER / 180;

          /*--- Translate to the origin ---*/

          su2double xCoordTrans = aveXCoord - config->GetNacelleLocation(0);
          su2double yCoordTrans = aveYCoord - config->GetNacelleLocation(1);
          su2double zCoordTrans = aveZCoord - config->GetNacelleLocation(2);

          /*--- Apply tilt angle ---*/

          su2double xCoordTransTilt = xCoordTrans * cos(tiltAngle) + zCoordTrans * sin(tiltAngle);
          su2double yCoordTransTilt = yCoordTrans;
          su2double zCoordTransTilt = zCoordTrans * cos(tiltAngle) - xCoordTrans * sin(tiltAngle);

          /*--- Apply toe angle ---*/

          su2double yCoordTransTiltToe = xCoordTransTilt * sin(toeAngle) + yCoordTransTilt * cos(toeAngle);
          su2double zCoordTransTiltToe = zCoordTransTilt;

          /*--- Undo plane rotation, we have already rotated the nacelle ---*/

          /*--- Undo tilt angle ---*/

          su2double xPlaneNormalTilt = planeNormal[0] * cos(-tiltAngle) + planeNormal[2] * sin(-tiltAngle);
          su2double yPlaneNormalTilt = planeNormal[1];
          su2double zPlaneNormalTilt = planeNormal[2] * cos(-tiltAngle) - planeNormal[0] * sin(-tiltAngle);

          /*--- Undo toe angle ---*/

          su2double yPlaneNormalTiltToe = xPlaneNormalTilt * sin(-toeAngle) + yPlaneNormalTilt * cos(-toeAngle);
          su2double zPlaneNormalTiltToe = zPlaneNormalTilt;

          v1[1] = yCoordTransTiltToe - 0.0;
          v1[2] = zCoordTransTiltToe - 0.0;
          v3[0] = v1[1] * zPlaneNormalTiltToe - v1[2] * yPlaneNormalTiltToe;
          crossProduct = v3[0] * 1.0;
        }

        for (unsigned short iFace = 0; iFace < bound[iMarker][iElem]->GetnFaces(); iFace++) {
          iNode = bound[iMarker][iElem]->GetFaces(iFace, 0);
          jNode = bound[iMarker][iElem]->GetFaces(iFace, 1);
          iPoint = bound[iMarker][iElem]->GetNode(iNode);
          jPoint = bound[iMarker][iElem]->GetNode(jNode);

          if ((crossProduct >= 0.0) && ((aveXCoord > minXCoord) && (aveXCoord < maxXCoord)) &&
              ((aveYCoord > minYCoord) && (aveYCoord < maxYCoord)) &&
              ((aveZCoord > minZCoord) && (aveZCoord < maxZCoord))) {
            segmentP0[0] = 0.0;
            segmentP0[1] = 0.0;
            segmentP0[2] = 0.0;
            variableP0 = 0.0;
            segmentP1[0] = 0.0;
            segmentP1[1] = 0.0;
            segmentP1[2] = 0.0;
            variableP1 = 0.0;

            for (iDim = 0; iDim < nDim; iDim++) {
              if (originalSurface) {
                segmentP0[iDim] = nodes->GetCoord(iPoint, iDim);
                segmentP1[iDim] = nodes->GetCoord(jPoint, iDim);
              } else {
                segmentP0[iDim] = nodes->GetCoord(iPoint, iDim) + coordVariation[iPoint][iDim];
                segmentP1[iDim] = nodes->GetCoord(jPoint, iDim) + coordVariation[jPoint][iDim];
              }
            }

            if (flowVariable != nullptr) {
              variableP0 = flowVariable[iPoint];
              variableP1 = flowVariable[jPoint];
            }

            /*--- In 2D add the points directly (note the change between Y and Z coordinate) ---*/

            if (nDim == 2) {
              xcoordIndex0.push_back(segmentP0[0]);
              xcoordIndex1.push_back(segmentP1[0]);
              ycoordIndex0.push_back(segmentP0[2]);
              ycoordIndex1.push_back(segmentP1[2]);
              zcoordIndex0.push_back(segmentP0[1]);
              zcoordIndex1.push_back(segmentP1[1]);
              variableIndex0.push_back(variableP0);
              variableIndex1.push_back(variableP1);
              iGlobalIDIndex0.push_back(nodes->GetGlobalIndex(iPoint));
              iGlobalIDIndex1.push_back(nodes->GetGlobalIndex(jPoint));
              jGlobalIDIndex0.push_back(nodes->GetGlobalIndex(iPoint));
              jGlobalIDIndex1.push_back(nodes->GetGlobalIndex(jPoint));
              pointIndex++;
            }

            /*--- In 3D compute the intersection ---*/

            else if (nDim == 3) {
              intersect = SegmentIntersectsPlane(segmentP0, segmentP1, variableP0, variableP1, planeP0, planeNormal,
                                                 intersection, variableInterp);
              if (intersect) {
                if (pointIndex == 0) {
                  xcoordIndex0.push_back(intersection[0]);
                  ycoordIndex0.push_back(intersection[1]);
                  zcoordIndex0.push_back(intersection[2]);
                  variableIndex0.push_back(variableInterp);
                  iGlobalIDIndex0.push_back(nodes->GetGlobalIndex(iPoint));
                  jGlobalIDIndex0.push_back(nodes->GetGlobalIndex(jPoint));
                }
                if (pointIndex == 1) {
                  xcoordIndex1.push_back(intersection[0]);
                  ycoordIndex1.push_back(intersection[1]);
                  zcoordIndex1.push_back(intersection[2]);
                  variableIndex1.push_back(variableInterp);
                  iGlobalIDIndex1.push_back(nodes->GetGlobalIndex(iPoint));
                  jGlobalIDIndex1.push_back(nodes->GetGlobalIndex(jPoint));
                }
                pointIndex++;
              }
            }
          }
        }
      }
    }
  }

  if (!originalSurface) {
    for (iPoint = 0; iPoint < nPoint; iPoint++) delete[] coordVariation[iPoint];
    delete[] coordVariation;
  }

#ifdef HAVE_MPI

  /*--- Copy the coordinates of all the points in the plane to the master node ---*/

  nLocalEdge = 0, maxLocalEdge = 0;
  nProcessor = size;

  bufferSendNEdge = new unsigned long[1];
  bufferReceiveNEdge = new unsigned long[nProcessor];

  nLocalEdge = xcoordIndex0.size();

  bufferSendNEdge[0] = nLocalEdge;

  SU2_MPI::Allreduce(&nLocalEdge, &maxLocalEdge, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendNEdge, 1, MPI_UNSIGNED_LONG, bufferReceiveNEdge, 1, MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());

  bufferSendCoord = new su2double[maxLocalEdge * 6];
  bufferReceiveCoord = new su2double[nProcessor * maxLocalEdge * 6];

  bufferSendVariable = new su2double[maxLocalEdge * 2];
  bufferReceiveVariable = new su2double[nProcessor * maxLocalEdge * 2];

  bufferSendGlobalID = new unsigned long[maxLocalEdge * 4];
  bufferReceiveGlobalID = new unsigned long[nProcessor * maxLocalEdge * 4];

  nBufferCoord = maxLocalEdge * 6;
  nBufferVariable = maxLocalEdge * 2;
  nBufferGlobalID = maxLocalEdge * 4;

  for (iEdge = 0; iEdge < nLocalEdge; iEdge++) {
    bufferSendCoord[iEdge * 6 + 0] = xcoordIndex0[iEdge];
    bufferSendCoord[iEdge * 6 + 1] = ycoordIndex0[iEdge];
    bufferSendCoord[iEdge * 6 + 2] = zcoordIndex0[iEdge];
    bufferSendCoord[iEdge * 6 + 3] = xcoordIndex1[iEdge];
    bufferSendCoord[iEdge * 6 + 4] = ycoordIndex1[iEdge];
    bufferSendCoord[iEdge * 6 + 5] = zcoordIndex1[iEdge];

    bufferSendVariable[iEdge * 2 + 0] = variableIndex0[iEdge];
    bufferSendVariable[iEdge * 2 + 1] = variableIndex1[iEdge];

    bufferSendGlobalID[iEdge * 4 + 0] = iGlobalIDIndex0[iEdge];
    bufferSendGlobalID[iEdge * 4 + 1] = jGlobalIDIndex0[iEdge];
    bufferSendGlobalID[iEdge * 4 + 2] = iGlobalIDIndex1[iEdge];
    bufferSendGlobalID[iEdge * 4 + 3] = jGlobalIDIndex1[iEdge];
  }

  SU2_MPI::Allgather(bufferSendCoord, nBufferCoord, MPI_DOUBLE, bufferReceiveCoord, nBufferCoord, MPI_DOUBLE,
                     SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendVariable, nBufferVariable, MPI_DOUBLE, bufferReceiveVariable, nBufferVariable,
                     MPI_DOUBLE, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendGlobalID, nBufferGlobalID, MPI_UNSIGNED_LONG, bufferReceiveGlobalID, nBufferGlobalID,
                     MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

  /*--- Clean the vectors before adding the new vertices only to the master node ---*/

  xcoordIndex0.clear();
  xcoordIndex1.clear();
  ycoordIndex0.clear();
  ycoordIndex1.clear();
  zcoordIndex0.clear();
  zcoordIndex1.clear();
  variableIndex0.clear();
  variableIndex1.clear();
  iGlobalIDIndex0.clear();
  iGlobalIDIndex1.clear();
  jGlobalIDIndex0.clear();
  jGlobalIDIndex1.clear();

  /*--- Copy the boundary to the master node vectors ---*/

  if (rank == MASTER_NODE) {
    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      for (iEdge = 0; iEdge < bufferReceiveNEdge[iProcessor]; iEdge++) {
        xcoordIndex0.push_back(bufferReceiveCoord[iProcessor * maxLocalEdge * 6 + iEdge * 6 + 0]);
        ycoordIndex0.push_back(bufferReceiveCoord[iProcessor * maxLocalEdge * 6 + iEdge * 6 + 1]);
        zcoordIndex0.push_back(bufferReceiveCoord[iProcessor * maxLocalEdge * 6 + iEdge * 6 + 2]);
        xcoordIndex1.push_back(bufferReceiveCoord[iProcessor * maxLocalEdge * 6 + iEdge * 6 + 3]);
        ycoordIndex1.push_back(bufferReceiveCoord[iProcessor * maxLocalEdge * 6 + iEdge * 6 + 4]);
        zcoordIndex1.push_back(bufferReceiveCoord[iProcessor * maxLocalEdge * 6 + iEdge * 6 + 5]);

        variableIndex0.push_back(bufferReceiveVariable[iProcessor * maxLocalEdge * 2 + iEdge * 2 + 0]);
        variableIndex1.push_back(bufferReceiveVariable[iProcessor * maxLocalEdge * 2 + iEdge * 2 + 1]);

        iGlobalIDIndex0.push_back(bufferReceiveGlobalID[iProcessor * maxLocalEdge * 4 + iEdge * 4 + 0]);
        jGlobalIDIndex0.push_back(bufferReceiveGlobalID[iProcessor * maxLocalEdge * 4 + iEdge * 4 + 1]);
        iGlobalIDIndex1.push_back(bufferReceiveGlobalID[iProcessor * maxLocalEdge * 4 + iEdge * 4 + 2]);
        jGlobalIDIndex1.push_back(bufferReceiveGlobalID[iProcessor * maxLocalEdge * 4 + iEdge * 4 + 3]);
      }
    }
  }

  delete[] bufferSendCoord;
  delete[] bufferReceiveCoord;
  delete[] bufferSendVariable;
  delete[] bufferReceiveVariable;
  delete[] bufferSendGlobalID;
  delete[] bufferReceiveGlobalID;
  delete[] bufferSendNEdge;
  delete[] bufferReceiveNEdge;

#endif

  if ((rank == MASTER_NODE) && (!xcoordIndex0.empty())) {
    /*--- remove singular edges ---*/

    bool remove;

    do {
      remove = false;
      for (iEdge = 0; iEdge < xcoordIndex0.size(); iEdge++) {
        if (((iGlobalIDIndex0[iEdge] == iGlobalIDIndex1[iEdge]) &&
             (jGlobalIDIndex0[iEdge] == jGlobalIDIndex1[iEdge])) ||
            ((iGlobalIDIndex0[iEdge] == jGlobalIDIndex1[iEdge]) &&
             (jGlobalIDIndex0[iEdge] == iGlobalIDIndex1[iEdge]))) {
          xcoordIndex0.erase(xcoordIndex0.begin() + iEdge);
          ycoordIndex0.erase(ycoordIndex0.begin() + iEdge);
          zcoordIndex0.erase(zcoordIndex0.begin() + iEdge);
          variableIndex0.erase(variableIndex0.begin() + iEdge);
          iGlobalIDIndex0.erase(iGlobalIDIndex0.begin() + iEdge);
          jGlobalIDIndex0.erase(jGlobalIDIndex0.begin() + iEdge);

          xcoordIndex1.erase(xcoordIndex1.begin() + iEdge);
          ycoordIndex1.erase(ycoordIndex1.begin() + iEdge);
          zcoordIndex1.erase(zcoordIndex1.begin() + iEdge);
          variableIndex1.erase(variableIndex1.begin() + iEdge);
          iGlobalIDIndex1.erase(iGlobalIDIndex1.begin() + iEdge);
          jGlobalIDIndex1.erase(jGlobalIDIndex1.begin() + iEdge);

          remove = true;
          break;
        }
        if (remove) break;
      }
    } while (remove);

    /*--- remove repeated edges computing distance, this could happend because the MPI ---*/

    do {
      remove = false;
      for (iEdge = 0; iEdge < xcoordIndex0.size() - 1; iEdge++) {
        for (jEdge = iEdge + 1; jEdge < xcoordIndex0.size(); jEdge++) {
          /*--- Edges with the same orientation ---*/

          if ((((iGlobalIDIndex0[iEdge] == iGlobalIDIndex0[jEdge]) &&
                (jGlobalIDIndex0[iEdge] == jGlobalIDIndex0[jEdge])) ||
               ((iGlobalIDIndex0[iEdge] == jGlobalIDIndex0[jEdge]) &&
                (jGlobalIDIndex0[iEdge] == iGlobalIDIndex0[jEdge]))) &&
              (((iGlobalIDIndex1[iEdge] == iGlobalIDIndex1[jEdge]) &&
                (jGlobalIDIndex1[iEdge] == jGlobalIDIndex1[jEdge])) ||
               ((iGlobalIDIndex1[iEdge] == jGlobalIDIndex1[jEdge]) &&
                (jGlobalIDIndex1[iEdge] == iGlobalIDIndex1[jEdge])))) {
            xcoordIndex0.erase(xcoordIndex0.begin() + jEdge);
            ycoordIndex0.erase(ycoordIndex0.begin() + jEdge);
            zcoordIndex0.erase(zcoordIndex0.begin() + jEdge);
            variableIndex0.erase(variableIndex0.begin() + jEdge);
            iGlobalIDIndex0.erase(iGlobalIDIndex0.begin() + jEdge);
            jGlobalIDIndex0.erase(jGlobalIDIndex0.begin() + jEdge);

            xcoordIndex1.erase(xcoordIndex1.begin() + jEdge);
            ycoordIndex1.erase(ycoordIndex1.begin() + jEdge);
            zcoordIndex1.erase(zcoordIndex1.begin() + jEdge);
            variableIndex1.erase(variableIndex1.begin() + jEdge);
            iGlobalIDIndex1.erase(iGlobalIDIndex1.begin() + jEdge);
            jGlobalIDIndex1.erase(jGlobalIDIndex1.begin() + jEdge);

            remove = true;
            break;
          }

          /*--- Edges with oposite orientation ---*/

          if ((((iGlobalIDIndex0[iEdge] == iGlobalIDIndex1[jEdge]) &&
                (jGlobalIDIndex0[iEdge] == jGlobalIDIndex1[jEdge])) ||
               ((iGlobalIDIndex0[iEdge] == jGlobalIDIndex1[jEdge]) &&
                (jGlobalIDIndex0[iEdge] == iGlobalIDIndex1[jEdge]))) &&
              (((iGlobalIDIndex1[iEdge] == iGlobalIDIndex0[jEdge]) &&
                (jGlobalIDIndex1[iEdge] == jGlobalIDIndex0[jEdge])) ||
               ((iGlobalIDIndex1[iEdge] == jGlobalIDIndex0[jEdge]) &&
                (jGlobalIDIndex1[iEdge] == iGlobalIDIndex0[jEdge])))) {
            xcoordIndex0.erase(xcoordIndex0.begin() + jEdge);
            ycoordIndex0.erase(ycoordIndex0.begin() + jEdge);
            zcoordIndex0.erase(zcoordIndex0.begin() + jEdge);
            variableIndex0.erase(variableIndex0.begin() + jEdge);
            iGlobalIDIndex0.erase(iGlobalIDIndex0.begin() + jEdge);
            jGlobalIDIndex0.erase(jGlobalIDIndex0.begin() + jEdge);

            xcoordIndex1.erase(xcoordIndex1.begin() + jEdge);
            ycoordIndex1.erase(ycoordIndex1.begin() + jEdge);
            zcoordIndex1.erase(zcoordIndex1.begin() + jEdge);
            variableIndex1.erase(variableIndex1.begin() + jEdge);
            iGlobalIDIndex1.erase(iGlobalIDIndex1.begin() + jEdge);
            jGlobalIDIndex1.erase(jGlobalIDIndex1.begin() + jEdge);

            remove = true;
            break;
          }
          if (remove) break;
        }
        if (remove) break;
      }

    } while (remove);

    if (xcoordIndex0.size() != 1) {
      /*--- Rotate from the Y-Z plane to the X-Z plane to reuse the rest of subroutines  ---*/

      if (config->GetGeoDescription() == FUSELAGE) {
        su2double angle = -0.5 * PI_NUMBER;
        for (iEdge = 0; iEdge < xcoordIndex0.size(); iEdge++) {
          su2double xCoord = xcoordIndex0[iEdge] * cos(angle) - ycoordIndex0[iEdge] * sin(angle);
          su2double yCoord = ycoordIndex0[iEdge] * cos(angle) + xcoordIndex0[iEdge] * sin(angle);
          su2double zCoord = zcoordIndex0[iEdge];
          xcoordIndex0[iEdge] = xCoord;
          ycoordIndex0[iEdge] = yCoord;
          zcoordIndex0[iEdge] = zCoord;
          xCoord = xcoordIndex1[iEdge] * cos(angle) - ycoordIndex1[iEdge] * sin(angle);
          yCoord = ycoordIndex1[iEdge] * cos(angle) + xcoordIndex1[iEdge] * sin(angle);
          zCoord = zcoordIndex1[iEdge];
          xcoordIndex1[iEdge] = xCoord;
          ycoordIndex1[iEdge] = yCoord;
          zcoordIndex1[iEdge] = zCoord;
        }
      }

      /*--- Rotate nacelle secction to a X-Z plane to reuse the rest of subroutines  ---*/

      if (config->GetGeoDescription() == NACELLE) {
        su2double tiltAngle = config->GetNacelleLocation(3) * PI_NUMBER / 180;
        su2double toeAngle = config->GetNacelleLocation(4) * PI_NUMBER / 180;
        su2double thetaDeg = atan2(planeNormal[1], -planeNormal[2]) / PI_NUMBER * 180 + 180;
        su2double rollAngle = 0.5 * PI_NUMBER - thetaDeg * PI_NUMBER / 180;

        su2double xCoordTrans, yCoordTrans, zCoordTrans, xCoordTransTilt, yCoordTransTilt, zCoordTransTilt,
            xCoordTransTiltToe, yCoordTransTiltToe, zCoordTransTiltToe, xCoord, yCoord, zCoord;

        for (iEdge = 0; iEdge < xcoordIndex0.size(); iEdge++) {
          /*--- First point of the edge ---*/

          /*--- Translate to the origin ---*/

          xCoordTrans = xcoordIndex0[iEdge] - config->GetNacelleLocation(0);
          yCoordTrans = ycoordIndex0[iEdge] - config->GetNacelleLocation(1);
          zCoordTrans = zcoordIndex0[iEdge] - config->GetNacelleLocation(2);

          /*--- Apply tilt angle ---*/

          xCoordTransTilt = xCoordTrans * cos(tiltAngle) + zCoordTrans * sin(tiltAngle);
          yCoordTransTilt = yCoordTrans;
          zCoordTransTilt = zCoordTrans * cos(tiltAngle) - xCoordTrans * sin(tiltAngle);

          /*--- Apply toe angle ---*/

          xCoordTransTiltToe = xCoordTransTilt * cos(toeAngle) - yCoordTransTilt * sin(toeAngle);
          yCoordTransTiltToe = xCoordTransTilt * sin(toeAngle) + yCoordTransTilt * cos(toeAngle);
          zCoordTransTiltToe = zCoordTransTilt;

          /*--- Rotate to X-Z plane (roll) ---*/

          xCoord = xCoordTransTiltToe;
          yCoord = yCoordTransTiltToe * cos(rollAngle) - zCoordTransTiltToe * sin(rollAngle);
          zCoord = yCoordTransTiltToe * sin(rollAngle) + zCoordTransTiltToe * cos(rollAngle);

          /*--- Update coordinates ---*/

          xcoordIndex0[iEdge] = xCoord;
          ycoordIndex0[iEdge] = yCoord;
          zcoordIndex0[iEdge] = zCoord;

          /*--- Second point of the edge ---*/

          /*--- Translate to the origin ---*/

          xCoordTrans = xcoordIndex1[iEdge] - config->GetNacelleLocation(0);
          yCoordTrans = ycoordIndex1[iEdge] - config->GetNacelleLocation(1);
          zCoordTrans = zcoordIndex1[iEdge] - config->GetNacelleLocation(2);

          /*--- Apply tilt angle ---*/

          xCoordTransTilt = xCoordTrans * cos(tiltAngle) + zCoordTrans * sin(tiltAngle);
          yCoordTransTilt = yCoordTrans;
          zCoordTransTilt = zCoordTrans * cos(tiltAngle) - xCoordTrans * sin(tiltAngle);

          /*--- Apply toe angle ---*/

          xCoordTransTiltToe = xCoordTransTilt * cos(toeAngle) - yCoordTransTilt * sin(toeAngle);
          yCoordTransTiltToe = xCoordTransTilt * sin(toeAngle) + yCoordTransTilt * cos(toeAngle);
          zCoordTransTiltToe = zCoordTransTilt;

          /*--- Rotate to X-Z plane (roll) ---*/

          xCoord = xCoordTransTiltToe;
          yCoord = yCoordTransTiltToe * cos(rollAngle) - zCoordTransTiltToe * sin(rollAngle);
          zCoord = yCoordTransTiltToe * sin(rollAngle) + zCoordTransTiltToe * cos(rollAngle);

          /*--- Update coordinates ---*/

          xcoordIndex1[iEdge] = xCoord;
          ycoordIndex1[iEdge] = yCoord;
          zcoordIndex1[iEdge] = zCoord;
        }
      }

      /*--- Identify the extreme of the curve and close it ---*/

      conectionIndex0.reserve(xcoordIndex0.size() + 1);
      conectionIndex1.reserve(xcoordIndex0.size() + 1);

      for (iEdge = 0; iEdge < xcoordIndex0.size(); iEdge++) {
        conectionIndex0[iEdge] = 0;
        conectionIndex1[iEdge] = 0;
      }

      for (iEdge = 0; iEdge < xcoordIndex0.size() - 1; iEdge++) {
        for (jEdge = iEdge + 1; jEdge < xcoordIndex0.size(); jEdge++) {
          if (((iGlobalIDIndex0[iEdge] == iGlobalIDIndex0[jEdge]) &&
               (jGlobalIDIndex0[iEdge] == jGlobalIDIndex0[jEdge])) ||
              ((iGlobalIDIndex0[iEdge] == jGlobalIDIndex0[jEdge]) &&
               (jGlobalIDIndex0[iEdge] == iGlobalIDIndex0[jEdge]))) {
            conectionIndex0[iEdge]++;
            conectionIndex0[jEdge]++;
          }

          if (((iGlobalIDIndex0[iEdge] == iGlobalIDIndex1[jEdge]) &&
               (jGlobalIDIndex0[iEdge] == jGlobalIDIndex1[jEdge])) ||
              ((iGlobalIDIndex0[iEdge] == jGlobalIDIndex1[jEdge]) &&
               (jGlobalIDIndex0[iEdge] == iGlobalIDIndex1[jEdge]))) {
            conectionIndex0[iEdge]++;
            conectionIndex1[jEdge]++;
          }

          if (((iGlobalIDIndex1[iEdge] == iGlobalIDIndex0[jEdge]) &&
               (jGlobalIDIndex1[iEdge] == jGlobalIDIndex0[jEdge])) ||
              ((iGlobalIDIndex1[iEdge] == jGlobalIDIndex0[jEdge]) &&
               (jGlobalIDIndex1[iEdge] == iGlobalIDIndex0[jEdge]))) {
            conectionIndex1[iEdge]++;
            conectionIndex0[jEdge]++;
          }

          if (((iGlobalIDIndex1[iEdge] == iGlobalIDIndex1[jEdge]) &&
               (jGlobalIDIndex1[iEdge] == jGlobalIDIndex1[jEdge])) ||
              ((iGlobalIDIndex1[iEdge] == jGlobalIDIndex1[jEdge]) &&
               (jGlobalIDIndex1[iEdge] == iGlobalIDIndex1[jEdge]))) {
            conectionIndex1[iEdge]++;
            conectionIndex1[jEdge]++;
          }
        }
      }

      /*--- Connect extremes of the curves ---*/

      /*--- First: Identify the extremes of the curve in the extra vector  ---*/

      for (iEdge = 0; iEdge < xcoordIndex0.size(); iEdge++) {
        if (conectionIndex0[iEdge] == 0) {
          xcoordExtra.push_back(xcoordIndex0[iEdge]);
          ycoordExtra.push_back(ycoordIndex0[iEdge]);
          zcoordExtra.push_back(zcoordIndex0[iEdge]);
          variableExtra.push_back(variableIndex0[iEdge]);
          iGlobalIDExtra.push_back(iGlobalIDIndex0[iEdge]);
          jGlobalIDExtra.push_back(jGlobalIDIndex0[iEdge]);
          addExtra.push_back(true);
        }
        if (conectionIndex1[iEdge] == 0) {
          xcoordExtra.push_back(xcoordIndex1[iEdge]);
          ycoordExtra.push_back(ycoordIndex1[iEdge]);
          zcoordExtra.push_back(zcoordIndex1[iEdge]);
          variableExtra.push_back(variableIndex1[iEdge]);
          iGlobalIDExtra.push_back(iGlobalIDIndex1[iEdge]);
          jGlobalIDExtra.push_back(jGlobalIDIndex1[iEdge]);
          addExtra.push_back(true);
        }
      }

      /*--- Second, if it is an open curve then find the closest point to an extreme to close it  ---*/

      if (xcoordExtra.size() > 1) {
        for (iEdge = 0; iEdge < xcoordExtra.size() - 1; iEdge++) {
          su2double minDist = 1E6;
          foundEdge = false;
          edgeDonor = 0;
          for (jEdge = iEdge + 1; jEdge < xcoordExtra.size(); jEdge++) {
            distValue = sqrt(pow(SU2_TYPE::GetValue(xcoordExtra[iEdge]) - SU2_TYPE::GetValue(xcoordExtra[jEdge]), 2.0));
            if ((distValue < minDist) && (addExtra[iEdge]) && (addExtra[jEdge])) {
              edgeDonor = jEdge;
              foundEdge = true;
            }
          }

          if (foundEdge) {
            /*--- Add first point of the new edge ---*/

            xcoordIndex0.push_back(xcoordExtra[iEdge]);
            ycoordIndex0.push_back(ycoordExtra[iEdge]);
            zcoordIndex0.push_back(zcoordExtra[iEdge]);
            variableIndex0.push_back(variableExtra[iEdge]);
            iGlobalIDIndex0.push_back(iGlobalIDExtra[iEdge]);
            jGlobalIDIndex0.push_back(jGlobalIDExtra[iEdge]);
            addExtra[iEdge] = false;

            /*--- Add second (closest)  point of the new edge ---*/

            xcoordIndex1.push_back(xcoordExtra[edgeDonor]);
            ycoordIndex1.push_back(ycoordExtra[edgeDonor]);
            zcoordIndex1.push_back(zcoordExtra[edgeDonor]);
            variableIndex1.push_back(variableExtra[edgeDonor]);
            iGlobalIDIndex1.push_back(iGlobalIDExtra[edgeDonor]);
            jGlobalIDIndex1.push_back(jGlobalIDExtra[edgeDonor]);
            addExtra[edgeDonor] = false;
          }
        }

      }

      else if (xcoordExtra.size() == 1) {
        cout << "There cutting system has failed, there is an incomplete curve (not used)." << endl;
      }

      /*--- Find and add the trailing edge to to the list
       and the contect the first point to the trailing edge ---*/

      trailingPoint = 0;
      trailingCoord = xcoordIndex0[0];
      for (iEdge = 1; iEdge < xcoordIndex0.size(); iEdge++) {
        if (xcoordIndex0[iEdge] > trailingCoord) {
          trailingPoint = iEdge;
          trailingCoord = xcoordIndex0[iEdge];
        }
      }

      xcoordAirfoil.push_back(xcoordIndex0[trailingPoint]);
      ycoordAirfoil.push_back(ycoordIndex0[trailingPoint]);
      zcoordAirfoil.push_back(zcoordIndex0[trailingPoint]);
      variableAirfoil.push_back(variableIndex0[trailingPoint]);
      iGlobalIDAirfoil.push_back(iGlobalIDIndex0[trailingPoint]);
      jGlobalIDAirfoil.push_back(jGlobalIDIndex0[trailingPoint]);

      xcoordAirfoil.push_back(xcoordIndex1[trailingPoint]);
      ycoordAirfoil.push_back(ycoordIndex1[trailingPoint]);
      zcoordAirfoil.push_back(zcoordIndex1[trailingPoint]);
      variableAirfoil.push_back(variableIndex1[trailingPoint]);
      iGlobalIDAirfoil.push_back(iGlobalIDIndex1[trailingPoint]);
      jGlobalIDAirfoil.push_back(jGlobalIDIndex1[trailingPoint]);

      xcoordIndex0.erase(xcoordIndex0.begin() + trailingPoint);
      ycoordIndex0.erase(ycoordIndex0.begin() + trailingPoint);
      zcoordIndex0.erase(zcoordIndex0.begin() + trailingPoint);
      variableIndex0.erase(variableIndex0.begin() + trailingPoint);
      iGlobalIDIndex0.erase(iGlobalIDIndex0.begin() + trailingPoint);
      jGlobalIDIndex0.erase(jGlobalIDIndex0.begin() + trailingPoint);

      xcoordIndex1.erase(xcoordIndex1.begin() + trailingPoint);
      ycoordIndex1.erase(ycoordIndex1.begin() + trailingPoint);
      zcoordIndex1.erase(zcoordIndex1.begin() + trailingPoint);
      variableIndex1.erase(variableIndex1.begin() + trailingPoint);
      iGlobalIDIndex1.erase(iGlobalIDIndex1.begin() + trailingPoint);
      jGlobalIDIndex1.erase(jGlobalIDIndex1.begin() + trailingPoint);

      /*--- Algorithm for adding the rest of the points ---*/

      do {
        /*--- Last added point in the list ---*/

        airfoilPoint = xcoordAirfoil.size() - 1;

        /*--- Find the closest point  ---*/

        foundEdge2 = false;

        for (iEdge = 0; iEdge < xcoordIndex0.size(); iEdge++) {
          if (((iGlobalIDIndex0[iEdge] == iGlobalIDAirfoil[airfoilPoint]) &&
               (jGlobalIDIndex0[iEdge] == jGlobalIDAirfoil[airfoilPoint])) ||
              ((iGlobalIDIndex0[iEdge] == jGlobalIDAirfoil[airfoilPoint]) &&
               (jGlobalIDIndex0[iEdge] == iGlobalIDAirfoil[airfoilPoint]))) {
            nextEdge = iEdge;
            foundEdge2 = true;
            index = 0;
            break;
          }

          if (((iGlobalIDIndex1[iEdge] == iGlobalIDAirfoil[airfoilPoint]) &&
               (jGlobalIDIndex1[iEdge] == jGlobalIDAirfoil[airfoilPoint])) ||
              ((iGlobalIDIndex1[iEdge] == jGlobalIDAirfoil[airfoilPoint]) &&
               (jGlobalIDIndex1[iEdge] == iGlobalIDAirfoil[airfoilPoint]))) {
            nextEdge = iEdge;
            foundEdge2 = true;
            index = 1;
            break;
          }
        }

        /*--- Add and remove the next point to the list and the next point in the edge ---*/

        if (foundEdge2) {
          if (index == 0) {
            xcoordAirfoil.push_back(xcoordIndex1[nextEdge]);
            ycoordAirfoil.push_back(ycoordIndex1[nextEdge]);
            zcoordAirfoil.push_back(zcoordIndex1[nextEdge]);
            variableAirfoil.push_back(variableIndex1[nextEdge]);
            iGlobalIDAirfoil.push_back(iGlobalIDIndex1[nextEdge]);
            jGlobalIDAirfoil.push_back(jGlobalIDIndex1[nextEdge]);
          }

          if (index == 1) {
            xcoordAirfoil.push_back(xcoordIndex0[nextEdge]);
            ycoordAirfoil.push_back(ycoordIndex0[nextEdge]);
            zcoordAirfoil.push_back(zcoordIndex0[nextEdge]);
            variableAirfoil.push_back(variableIndex0[nextEdge]);
            iGlobalIDAirfoil.push_back(iGlobalIDIndex0[nextEdge]);
            jGlobalIDAirfoil.push_back(jGlobalIDIndex0[nextEdge]);
          }

          xcoordIndex0.erase(xcoordIndex0.begin() + nextEdge);
          ycoordIndex0.erase(ycoordIndex0.begin() + nextEdge);
          zcoordIndex0.erase(zcoordIndex0.begin() + nextEdge);
          variableIndex0.erase(variableIndex0.begin() + nextEdge);
          iGlobalIDIndex0.erase(iGlobalIDIndex0.begin() + nextEdge);
          jGlobalIDIndex0.erase(jGlobalIDIndex0.begin() + nextEdge);

          xcoordIndex1.erase(xcoordIndex1.begin() + nextEdge);
          ycoordIndex1.erase(ycoordIndex1.begin() + nextEdge);
          zcoordIndex1.erase(zcoordIndex1.begin() + nextEdge);
          variableIndex1.erase(variableIndex1.begin() + nextEdge);
          iGlobalIDIndex1.erase(iGlobalIDIndex1.begin() + nextEdge);
          jGlobalIDIndex1.erase(jGlobalIDIndex1.begin() + nextEdge);

        } else {
          break;
        }

      } while (!xcoordIndex0.empty());

      /*--- Clean the vector before using them again for storing the upper or the lower side ---*/

      xcoordIndex0.clear();
      ycoordIndex0.clear();
      zcoordIndex0.clear();
      variableIndex0.clear();
      iGlobalIDIndex0.clear();
      jGlobalIDIndex0.clear();
      xcoordIndex1.clear();
      ycoordIndex1.clear();
      zcoordIndex1.clear();
      variableIndex1.clear();
      iGlobalIDIndex1.clear();
      jGlobalIDIndex1.clear();
    }
  }

  AD::EndPassive(wasActive);
}

void CGeometry::RegisterCoordinates() const {
  const bool input = true;

  SU2_OMP_FOR_STAT(roundUpDiv(nPoint, omp_get_num_threads()))
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    nodes->RegisterCoordinates(iPoint, input);
  }
  END_SU2_OMP_FOR
}

void CGeometry::UpdateGeometry(CGeometry** geometryContainer, CConfig* config) {
  geometryContainer[MESH_0]->InitiateComms(geometryContainer[MESH_0], config, MpiQuantities::COORDINATES);
  geometryContainer[MESH_0]->CompleteComms(geometryContainer[MESH_0], config, MpiQuantities::COORDINATES);

  geometryContainer[MESH_0]->SetControlVolume(config, UPDATE);
  geometryContainer[MESH_0]->SetBoundControlVolume(config, UPDATE);
  geometryContainer[MESH_0]->SetMaxLength(config);

  for (unsigned short iMesh = 1; iMesh <= config->GetnMGLevels(); iMesh++) {
    /*--- Update the control volume structures ---*/

    geometryContainer[iMesh]->SetControlVolume(geometryContainer[iMesh - 1], UPDATE);
    geometryContainer[iMesh]->SetBoundControlVolume(geometryContainer[iMesh - 1], config, UPDATE);
    geometryContainer[iMesh]->SetCoord(geometryContainer[iMesh - 1]);
  }

  /*--- Compute the global surface areas for all markers. ---*/
  geometryContainer[MESH_0]->ComputeSurfaceAreaCfgFile(config);
}

void CGeometry::SetCustomBoundary(CConfig* config) {
  unsigned short iMarker;
  unsigned long iVertex;
  string markerTag;

  /*--- Initialize quantities for customized boundary conditions.
   * Custom values are initialized with the default values specified in the config (avoiding non physical values) ---*/
  customBoundaryTemperature = new su2double*[nMarker];
  customBoundaryHeatFlux = new su2double*[nMarker];

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    markerTag = config->GetMarkerAllTagBound(iMarker);
    customBoundaryHeatFlux[iMarker] = nullptr;
    customBoundaryTemperature[iMarker] = nullptr;
    if (config->GetMarkerAllPyCustom(iMarker)) {
      switch (config->GetMarkerAllKindBC(iMarker)) {
        case HEAT_FLUX:
          customBoundaryHeatFlux[iMarker] = new su2double[nVertex[iMarker]];
          for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
            customBoundaryHeatFlux[iMarker][iVertex] = config->GetWallHeatFlux(markerTag);
          }
          break;
        case ISOTHERMAL:
          customBoundaryTemperature[iMarker] = new su2double[nVertex[iMarker]];
          for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
            customBoundaryTemperature[iMarker][iVertex] = config->GetIsothermalTemperature(markerTag);
          }
          break;
        case INLET_FLOW:
          // This case is handled in the solver class.
          break;
        default:
          cout << "WARNING: Marker " << markerTag << " is not customizable. Using default behavior." << endl;
          break;
      }
    }
  }
}

void CGeometry::UpdateCustomBoundaryConditions(CGeometry** geometryContainer, CConfig* config) {
  for (auto iMGlevel = 1u; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    const auto iMGfine = iMGlevel - 1;
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (!config->GetMarkerAllPyCustom(iMarker)) continue;
      switch (config->GetMarkerAllKindBC(iMarker)) {
        case HEAT_FLUX:
          geometryContainer[iMGlevel]->SetMultiGridWallHeatFlux(geometryContainer[iMGfine], iMarker);
          break;
        case ISOTHERMAL:
          geometryContainer[iMGlevel]->SetMultiGridWallTemperature(geometryContainer[iMGfine], iMarker);
          break;
        // Inlet flow handled in solver class.
        default:
          break;
      }
    }
  }
}

void CGeometry::ComputeSurfaceAreaCfgFile(const CConfig* config){
    SU2_OMP_MASTER{const auto nMarkerGlobal = config->GetnMarkerCfgFile();
surfaceAreaCfgFile.resize(nMarkerGlobal);
vector<su2double> localSurfaceArea(nMarkerGlobal, 0.0);

/*--- Loop over all local markers ---*/
for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
  const auto localTagBound = config->GetMarkerAllTagBound(iMarker);

  /*--- Loop over all global markers, and find the local-global pair via
        matching unique string tags. ---*/
  for (unsigned short iMarkerGlobal = 0; iMarkerGlobal < nMarkerGlobal; iMarkerGlobal++) {
    const auto globalTagBound = config->GetMarkerCfgFileTagBound(iMarkerGlobal);
    if (localTagBound == globalTagBound) {
      for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
        const auto iPoint = vertex[iMarker][iVertex]->GetNode();

        if (!nodes->GetDomain(iPoint)) continue;

        const auto areaNormal = vertex[iMarker][iVertex]->GetNormal();
        const auto area = GeometryToolbox::Norm(nDim, areaNormal);

        localSurfaceArea[iMarkerGlobal] += area;
      }  // for iVertex
    }    // if Local == Global
  }      // for iMarkerGlobal
}  // for iMarker

SU2_MPI::Allreduce(localSurfaceArea.data(), surfaceAreaCfgFile.data(), surfaceAreaCfgFile.size(), MPI_DOUBLE, MPI_SUM,
                   SU2_MPI::GetComm());
}
END_SU2_OMP_MASTER
}

su2double CGeometry::GetSurfaceArea(const CConfig* config, unsigned short marker) const {
  /*---Find the precomputed marker surface area by local-global string-matching. ---*/
  const auto markerTag = config->GetMarkerAllTagBound(marker);

  for (unsigned short iMarkerGlobal = 0; iMarkerGlobal < config->GetnMarkerCfgFile(); iMarkerGlobal++) {
    const auto globalTagBound = config->GetMarkerCfgFileTagBound(iMarkerGlobal);

    if (markerTag == globalTagBound) return surfaceAreaCfgFile[iMarkerGlobal];
  }

  SU2_MPI::Error("Unable to match local-marker with cfg-marker for Surface Area.", CURRENT_FUNCTION);
  return 0.0;
}

void CGeometry::ComputeModifiedSymmetryNormals(const CConfig* config) {
  const su2double minArea = 1e-12;            // minimum area to consider a normal valid
  const su2double parallelTolerance = 0.001;  // min. angle between symm. planes to consider them non-parallel.

  /* Check how many symmetry planes there are and use the first (lowest ID) as the basis to orthogonalize against.
   * All nodes that are shared by multiple symmetries have to get a corrected normal. */

  /*--- Compute if markers are straight lines or planes. ---*/
  ComputeSurfStraightness(config, false);

  symmetryNormals.clear();
  symmetryNormals.resize(nMarker);
  std::vector<unsigned short> symMarkers, curvedSymMarkers;

  /*--- Check which markers are symmetry or Euler wall and store in a list. ---*/
  for (auto iMarker = 0u; iMarker < nMarker; ++iMarker) {
    if ((config->GetMarkerAllKindBC(iMarker) == SYMMETRY_PLANE) ||
        (config->GetMarkerAllKindBC(iMarker) == EULER_WALL)) {
      symMarkers.push_back(iMarker);
      if (!boundIsStraight[iMarker]) curvedSymMarkers.push_back(iMarker);
    }
  }

  /*--- Merge the normals of curved markers to be independent of how surfaces are divided. ---*/

  std::unordered_map<unsigned long, std::array<su2double, MAXNDIM>> mergedNormals;

  for (const auto iMarker : curvedSymMarkers) {
    for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
      const auto iPoint = vertex[iMarker][iVertex]->GetNode();

      /*--- Determine if this point is shared with other curved symmetries. ---*/
      int count = 0;
      for (const auto jMarker : curvedSymMarkers) {
        count += static_cast<int>(nodes->GetVertex(iPoint, jMarker) >= 0);
      }
      if (count < 2) continue;

      std::array<su2double, MAXNDIM> normal = {};
      vertex[iMarker][iVertex]->GetNormal(normal.data());

      auto result = mergedNormals.emplace(iPoint, normal);
      const auto inserted = result.second;
      auto it = result.first;
      if (!inserted) {
        for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) {
          it->second[iDim] += normal[iDim];
        }
      }
    }
  }

  for (const auto& item : mergedNormals) {
    const auto iPoint = item.first;
    auto normal = item.second;
    const su2double area = GeometryToolbox::Norm(int(MAXNDIM), normal.data());
    for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) normal[iDim] /= area;

    for (const auto iMarker : curvedSymMarkers) {
      const auto iVertex = nodes->GetVertex(iPoint, iMarker);
      if (iVertex >= 0) symmetryNormals[iMarker][iVertex] = normal;
    }
  }

  /*--- Now do Gramm-Schmidt Process for symmetries that are not both curved lines or planes. ---*/

  /*--- Loop over all markers and find nodes on symmetry planes that are shared with other symmetries. ---*/
  /*--- The first symmetry does not need a corrected normal vector, hence start at 1. ---*/
  for (size_t i = 1; i < symMarkers.size(); ++i) {
    const auto iMarker = symMarkers[i];

    for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
      const auto iPoint = vertex[iMarker][iVertex]->GetNode();

      /*--- Halo points do not need to be considered. ---*/
      if (!nodes->GetDomain(iPoint)) continue;

      /*--- Get the vertex normal on the current symmetry, which may be a merged normal. ---*/
      auto getNormal = [&](unsigned long iMarker, unsigned long iVertex, std::array<su2double, MAXNDIM>& normal) {
        const auto it = symmetryNormals[iMarker].find(iVertex);
        if (it != symmetryNormals[iMarker].end()) {
          normal = it->second;
        } else {
          vertex[iMarker][iVertex]->GetNormal(normal.data());
          const su2double jarea = GeometryToolbox::Norm(int(MAXNDIM), normal.data());
          for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) normal[iDim] /= jarea;
        }
      };
      std::array<su2double, MAXNDIM> iNormal = {};
      getNormal(iMarker, iVertex, iNormal);

      /*--- Loop over previous symmetries and if this point shares them, make this normal orthogonal to them.
       * It's ok if we normalize merged normals against themselves, we get 0 area and this becomes a no-op. ---*/

      std::vector<size_t> parallelMarkers;  // Track markers with nearly-parallel normals

      for (size_t j = 0; j < i; ++j) {
        const auto jMarker = symMarkers[j];
        const auto jVertex = nodes->GetVertex(iPoint, jMarker);
        if (jVertex < 0) continue;

        std::array<su2double, MAXNDIM> jNormal = {};
        getNormal(jMarker, jVertex, jNormal);

        const su2double proj = GeometryToolbox::DotProduct(int(MAXNDIM), jNormal.data(), iNormal.data());
        const su2double angleDiff = std::abs(1.0 - std::abs(proj));

        // Check if normals are nearly parallel (within ~2.5 degrees)
        // cos(2.5°) ≈ 0.999, so (1 - cos(2.5°)) ≈ 0.001
        if (angleDiff < parallelTolerance) {
          // These normals are nearly parallel - average them instead of orthogonalizing
          parallelMarkers.push_back(j);
          for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) iNormal[iDim] += jNormal[iDim];
          continue;
        }

        for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) iNormal[iDim] -= proj * jNormal[iDim];
      }

      /*--- If we found parallel markers, average and store the result for all involved markers ---*/
      if (!parallelMarkers.empty()) {
        // Normalize the averaged normal
        const su2double avgArea = GeometryToolbox::Norm(int(MAXNDIM), iNormal.data());
        if (avgArea > minArea) {
          for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) iNormal[iDim] /= avgArea;

          // Store the averaged normal for the current marker
          symmetryNormals[iMarker][iVertex] = iNormal;

          // Also update all parallel markers with the same averaged normal
          for (const auto j : parallelMarkers) {
            const auto jMarker = symMarkers[j];
            const auto jVertex = nodes->GetVertex(iPoint, jMarker);
            if (jVertex >= 0) {
              symmetryNormals[jMarker][jVertex] = iNormal;
            }
          }
        }
        continue;  // Skip the normal orthogonalization path below
      }

      /*--- Normalize. If the norm is close to zero it means the normal is a linear combination of previous
       * normals, in this case we don't need to store the corrected normal, using the original in the gradient
       * correction will have no effect since previous corrections will remove components in this direction). ---*/
      const su2double area = GeometryToolbox::Norm(int(MAXNDIM), iNormal.data());

      if (area > minArea) {
        for (auto iDim = 0ul; iDim < MAXNDIM; ++iDim) iNormal[iDim] /= area;
        symmetryNormals[iMarker][iVertex] = iNormal;
      }
    }
  }
}

void CGeometry::ComputeSurfStraightness(const CConfig* config, bool printOnScreen) {
  bool refUnitNormalDefined;
  unsigned short iDim, iMarker, iMarkerGlobal, nMarkerGlobal = config->GetnMarkerCfgFile();
  unsigned long iVertex;
  constexpr passivedouble epsilon = 1.0e-6;
  su2double area;
  string localTagBound, globalTagBound;

  vector<su2double> normal(nDim), unitNormal(nDim), refUnitNormal(nDim);
  /*--- Assume now that this boundary marker is straight. As soon as one
        AreaElement is found that is not aligned with a Reference then it
        is certain that the boundary marker is not straight and one can
        stop searching. Another possibility is that this process doesn't own
        any nodes of that boundary, in that case we also have to assume the
        boundary is straight. Any boundary type other than SYMMETRY_PLANE or
        EULER_WALL gets the value false (or see cases specified in the
        conditional below) which could be wrong. ---*/
  boundIsStraight.resize(nMarker);
  fill(boundIsStraight.begin(), boundIsStraight.end(), true);

  /*--- Loop over all local markers ---*/
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    localTagBound = config->GetMarkerAllTagBound(iMarker);

    /*--- Marker has to be Symmetry or Euler. Additionally marker can't be a
          moving surface and Grid Movement Elasticity is forbidden as well. All
          other GridMovements are rigid. ---*/
    if ((config->GetMarkerAllKindBC(iMarker) == SYMMETRY_PLANE || config->GetMarkerAllKindBC(iMarker) == EULER_WALL) &&
        !config->GetMarkerMovingBool(localTagBound) && !config->GetMarkerDeformMeshBool(localTagBound)) {
      /*--- Loop over all global markers, and find the local-global pair via
            matching unique string tags. ---*/
      for (iMarkerGlobal = 0; iMarkerGlobal < nMarkerGlobal; iMarkerGlobal++) {
        globalTagBound = config->GetMarkerCfgFileTagBound(iMarkerGlobal);
        if (localTagBound == globalTagBound) {
          refUnitNormalDefined = false;
          iVertex = 0;

          while (boundIsStraight[iMarker] && iVertex < nVertex[iMarker]) {
            vertex[iMarker][iVertex]->GetNormal(normal.data());
            unitNormal = normal;

            /*--- Compute unit normal. ---*/
            area = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) area += normal[iDim] * normal[iDim];
            area = sqrt(area);

            /*--- Negate for outward convention. ---*/
            for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] /= -area;

            /*--- Check if unit normal is within tolerance of the Reference unit normal.
                  Reference unit normal = first unit normal found. ---*/
            if (refUnitNormalDefined) {
              for (iDim = 0; iDim < nDim; iDim++) {
                if (abs(refUnitNormal[iDim] - unitNormal[iDim]) > epsilon) {
                  boundIsStraight[iMarker] = false;
                  break;
                }
              }
            } else {
              refUnitNormal = unitNormal;  // deep copy of values
              refUnitNormalDefined = true;
            }

            iVertex++;
          }  // while iVertex
        }    // if Local == Global
      }      // for iMarkerGlobal
    } else {
      /*--- Enforce default value: false ---*/
      boundIsStraight[iMarker] = false;
    }  // if sym or euler ...
  }    // for iMarker

  /*--- Communicate results and print on screen. ---*/
  if (printOnScreen) {
    /*--- Additional vector which can later be MPI::Allreduce(d) to pring the results
          on screen as nMarker (local) can vary across ranks. Default 'true' as it can
          happen that a local rank does not contain an element of each surface marker.  ---*/
    vector<bool> boundIsStraightGlobal(nMarkerGlobal, true);
    /*--- Match local with global tag bound and fill a Global Marker vector. ---*/
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      localTagBound = config->GetMarkerAllTagBound(iMarker);
      for (iMarkerGlobal = 0; iMarkerGlobal < nMarkerGlobal; iMarkerGlobal++) {
        globalTagBound = config->GetMarkerCfgFileTagBound(iMarkerGlobal);

        if (localTagBound == globalTagBound) boundIsStraightGlobal[iMarkerGlobal] = boundIsStraight[iMarker];

      }  // for iMarkerGlobal
    }    // for iMarker

    vector<int> buffSendIsStraight(nMarkerGlobal), buffRecvIsStraight(nMarkerGlobal);

    /*--- Cast to int as std::vector<boolean> can be a special construct. MPI handling using <int>
          is more straight-forward. ---*/
    for (iMarkerGlobal = 0; iMarkerGlobal < nMarkerGlobal; iMarkerGlobal++)
      buffSendIsStraight[iMarkerGlobal] = static_cast<int>(boundIsStraightGlobal[iMarkerGlobal]);

    /*--- Product of type <int>(bool) is equivalnt to a 'logical and' ---*/
    SU2_MPI::Allreduce(buffSendIsStraight.data(), buffRecvIsStraight.data(), nMarkerGlobal, MPI_INT, MPI_PROD,
                       SU2_MPI::GetComm());

    /*--- Print results on screen. ---*/
    if (rank == MASTER_NODE) {
      for (iMarkerGlobal = 0; iMarkerGlobal < nMarkerGlobal; iMarkerGlobal++) {
        if (config->GetMarkerCfgFileKindBC(config->GetMarkerCfgFileTagBound(iMarkerGlobal)) == SYMMETRY_PLANE ||
            config->GetMarkerCfgFileKindBC(config->GetMarkerCfgFileTagBound(iMarkerGlobal)) == EULER_WALL) {
          cout << "Boundary marker " << config->GetMarkerCfgFileTagBound(iMarkerGlobal) << " is";
          if (!static_cast<bool>(buffRecvIsStraight[iMarkerGlobal])) cout << " NOT";
          if (nDim == 2) cout << " a single straight." << endl;
          if (nDim == 3) cout << " a single plane." << endl;
        }  // if sym or euler
      }    // for iMarkerGlobal
    }      // if rank==MASTER
  }        // if print_on_scren
}

void CGeometry::ComputeSurfCurvature(CConfig* config) {
  unsigned short iMarker, iNeighPoint, iDim, iNode, iNeighborNodes, neighborNode;
  unsigned long neighborPoint, iVertex, iPoint, jPoint, iElemBound, iEdge, nLocalVertex, maxLocalVertex,
      *bufferSendNVertex, *bufferReceiveNVertex, totalnPointDomain;
  vector<unsigned long> pointNeighborList, elemNeighborList, pointTriangle, pointEdge, pointCritical;
  su2double u[3] = {0.0}, v[3] = {0.0}, w[3] = {0.0}, lengthU, lengthV, lengthW, cosValue, angleValue, *k, *angleDefect,
            *areaVertex, *angleAlpha, *angleBeta, **normalMeanK, meanK, gaussK, maxPrinK, cotAlpha, cotBeta, delta, x1,
            x2, x3, y1, y2, y3, radius, *bufferSendCoord, *bufferReceiveCoord, *coord, dist, minDist, maxK, minK,
            sigmaK;
  bool* checkEdge;

  /*--- Allocate surface curvature ---*/
  k = new su2double[nPoint];
  for (iPoint = 0; iPoint < nPoint; iPoint++) k[iPoint] = 0.0;

  if (nDim == 2) {
    /*--- Loop over all the markers ---*/
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
        /*--- Loop through all marker vertices again, this time also
         finding the neighbors of each node.---*/
        for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
          iPoint = vertex[iMarker][iVertex]->GetNode();

          if (nodes->GetDomain(iPoint)) {
            /*--- Loop through neighbors. In 2-D, there should be 2 nodes on either
             side of this vertex that lie on the same surface. ---*/
            pointEdge.clear();

            for (iNeighPoint = 0; iNeighPoint < nodes->GetnPoint(iPoint); iNeighPoint++) {
              neighborPoint = nodes->GetPoint(iPoint, iNeighPoint);

              /*--- Check if this neighbor lies on the surface. If so,
               add to the list of neighbors. ---*/
              if (nodes->GetPhysicalBoundary(neighborPoint)) {
                pointEdge.push_back(neighborPoint);
              }
            }

            if (pointEdge.size() == 2) {
              /*--- Compute the curvature using three points ---*/
              x1 = nodes->GetCoord(iPoint, 0);
              x2 = nodes->GetCoord(pointEdge[0], 0);
              x3 = nodes->GetCoord(pointEdge[1], 0);
              y1 = nodes->GetCoord(iPoint, 1);
              y2 = nodes->GetCoord(pointEdge[0], 1);
              y3 = nodes->GetCoord(pointEdge[1], 1);

              radius = sqrt(((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1)) *
                            ((x2 - x3) * (x2 - x3) + (y2 - y3) * (y2 - y3)) *
                            ((x3 - x1) * (x3 - x1) + (y3 - y1) * (y3 - y1))) /
                       (2.0 * fabs(x1 * y2 + x2 * y3 + x3 * y1 - x1 * y3 - x2 * y1 - x3 * y2) + EPS);

              k[iPoint] = 1.0 / radius;
              nodes->SetCurvature(iPoint, k[iPoint]);
            }
          }
        }
      }
    }

  }

  else {
    angleDefect = new su2double[nPoint];
    areaVertex = new su2double[nPoint];
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      angleDefect[iPoint] = 2 * PI_NUMBER;
      areaVertex[iPoint] = 0.0;
    }

    angleAlpha = new su2double[nEdge];
    angleBeta = new su2double[nEdge];
    checkEdge = new bool[nEdge];
    for (iEdge = 0; iEdge < nEdge; iEdge++) {
      angleAlpha[iEdge] = 0.0;
      angleBeta[iEdge] = 0.0;
      checkEdge[iEdge] = true;
    }

    normalMeanK = new su2double*[nPoint];
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      normalMeanK[iPoint] = new su2double[nDim];
      for (iDim = 0; iDim < nDim; iDim++) {
        normalMeanK[iPoint][iDim] = 0.0;
      }
    }

    /*--- Loop over all the markers ---*/
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
        /*--- Loop over all the boundary elements ---*/
        for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
          /*--- Only triangles ---*/
          if (bound[iMarker][iElemBound]->GetVTKType() == TRIANGLE) {
            /*--- Loop over all the nodes of the boundary element ---*/
            for (iNode = 0; iNode < bound[iMarker][iElemBound]->GetnNodes(); iNode++) {
              iPoint = bound[iMarker][iElemBound]->GetNode(iNode);

              pointTriangle.clear();

              for (iNeighborNodes = 0; iNeighborNodes < bound[iMarker][iElemBound]->GetnNeighborNodes(iNode);
                   iNeighborNodes++) {
                neighborNode = bound[iMarker][iElemBound]->GetNeighborNodes(iNode, iNeighborNodes);
                neighborPoint = bound[iMarker][iElemBound]->GetNode(neighborNode);
                pointTriangle.push_back(neighborPoint);
              }

              iEdge = FindEdge(pointTriangle[0], pointTriangle[1]);

              for (iDim = 0; iDim < nDim; iDim++) {
                u[iDim] = nodes->GetCoord(pointTriangle[0], iDim) - nodes->GetCoord(iPoint, iDim);
                v[iDim] = nodes->GetCoord(pointTriangle[1], iDim) - nodes->GetCoord(iPoint, iDim);
              }

              w[0] = 0.5 * (u[1] * v[2] - u[2] * v[1]);
              w[1] = -0.5 * (u[0] * v[2] - u[2] * v[0]);
              w[2] = 0.5 * (u[0] * v[1] - u[1] * v[0]);

              lengthU = 0.0;
              lengthV = 0.0;
              lengthW = 0.0;
              cosValue = 0.0;
              for (iDim = 0; iDim < nDim; iDim++) {
                lengthU += u[iDim] * u[iDim];
                lengthV += v[iDim] * v[iDim];
                lengthW += w[iDim] * w[iDim];
              }
              lengthU = sqrt(lengthU);
              lengthV = sqrt(lengthV);
              lengthW = sqrt(lengthW);
              for (iDim = 0; iDim < nDim; iDim++) {
                u[iDim] /= lengthU;
                v[iDim] /= lengthV;
                cosValue += u[iDim] * v[iDim];
              }
              if (cosValue >= 1.0) cosValue = 1.0;
              if (cosValue <= -1.0) cosValue = -1.0;

              angleValue = acos(cosValue);
              areaVertex[iPoint] += lengthW;
              angleDefect[iPoint] -= angleValue;
              if (angleAlpha[iEdge] == 0.0)
                angleAlpha[iEdge] = angleValue;
              else
                angleBeta[iEdge] = angleValue;
            }
          }
        }
      }
    }

    /*--- Compute mean curvature ---*/
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
        for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
          if (bound[iMarker][iElemBound]->GetVTKType() == TRIANGLE) {
            for (iNode = 0; iNode < bound[iMarker][iElemBound]->GetnNodes(); iNode++) {
              iPoint = bound[iMarker][iElemBound]->GetNode(iNode);

              for (iNeighborNodes = 0; iNeighborNodes < bound[iMarker][iElemBound]->GetnNeighborNodes(iNode);
                   iNeighborNodes++) {
                neighborNode = bound[iMarker][iElemBound]->GetNeighborNodes(iNode, iNeighborNodes);
                jPoint = bound[iMarker][iElemBound]->GetNode(neighborNode);

                iEdge = FindEdge(iPoint, jPoint);

                if (checkEdge[iEdge]) {
                  checkEdge[iEdge] = false;

                  if (tan(angleAlpha[iEdge]) != 0.0)
                    cotAlpha = 1.0 / tan(angleAlpha[iEdge]);
                  else
                    cotAlpha = 0.0;
                  if (tan(angleBeta[iEdge]) != 0.0)
                    cotBeta = 1.0 / tan(angleBeta[iEdge]);
                  else
                    cotBeta = 0.0;

                  /*--- iPoint, and jPoint ---*/
                  for (iDim = 0; iDim < nDim; iDim++) {
                    if (areaVertex[iPoint] != 0.0)
                      normalMeanK[iPoint][iDim] += 3.0 * (cotAlpha + cotBeta) *
                                                   (nodes->GetCoord(iPoint, iDim) - nodes->GetCoord(jPoint, iDim)) /
                                                   areaVertex[iPoint];
                    if (areaVertex[jPoint] != 0.0)
                      normalMeanK[jPoint][iDim] += 3.0 * (cotAlpha + cotBeta) *
                                                   (nodes->GetCoord(jPoint, iDim) - nodes->GetCoord(iPoint, iDim)) /
                                                   areaVertex[jPoint];
                  }
                }
              }
            }
          }
        }
      }
    }

    /*--- Compute Gauss, mean, max and min principal curvature,
     and set the list of critical points ---*/

    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
        for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
          iPoint = vertex[iMarker][iVertex]->GetNode();

          if (nodes->GetDomain(iPoint)) {
            if (areaVertex[iPoint] != 0.0)
              gaussK = 3.0 * angleDefect[iPoint] / areaVertex[iPoint];
            else
              gaussK = 0.0;

            meanK = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) meanK += normalMeanK[iPoint][iDim] * normalMeanK[iPoint][iDim];
            meanK = sqrt(meanK);

            delta = max((meanK * meanK - gaussK), 0.0);

            maxPrinK = meanK + sqrt(delta);

            /*--- Store the curvature value ---*/
            k[iPoint] = maxPrinK;
            nodes->SetCurvature(iPoint, k[iPoint]);
          }
        }
      }
    }

    delete[] angleDefect;
    delete[] areaVertex;
    delete[] angleAlpha;
    delete[] angleBeta;
    delete[] checkEdge;

    for (iPoint = 0; iPoint < nPoint; iPoint++) delete[] normalMeanK[iPoint];
    delete[] normalMeanK;
  }

  /*--- Sharp edge detection is based in the statistical
   distribution of the curvature ---*/

  maxK = k[0];
  minK = k[0];
  meanK = 0.0;
  totalnPointDomain = 0;
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        iPoint = vertex[iMarker][iVertex]->GetNode();
        if (nodes->GetDomain(iPoint)) {
          maxK = max(maxK, fabs(k[iPoint]));
          minK = min(minK, fabs(k[iPoint]));
          meanK += fabs(k[iPoint]);
          totalnPointDomain++;
        }
      }
    }
  }

  su2double myMeanK = meanK;
  meanK = 0.0;
  su2double myMaxK = maxK;
  maxK = 0.0;
  unsigned long mynPointDomain = totalnPointDomain;
  totalnPointDomain = 0;
  SU2_MPI::Allreduce(&myMeanK, &meanK, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myMaxK, &maxK, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&mynPointDomain, &totalnPointDomain, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  /*--- Compute the mean ---*/
  meanK /= su2double(totalnPointDomain);

  /*--- Compute the standard deviation ---*/
  sigmaK = 0.0;
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        iPoint = vertex[iMarker][iVertex]->GetNode();
        if (nodes->GetDomain(iPoint)) {
          sigmaK += (fabs(k[iPoint]) - meanK) * (fabs(k[iPoint]) - meanK);
        }
      }
    }
  }

  su2double mySigmaK = sigmaK;
  sigmaK = 0.0;
  SU2_MPI::Allreduce(&mySigmaK, &sigmaK, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  sigmaK = sqrt(sigmaK / su2double(totalnPointDomain));

  if (rank == MASTER_NODE)
    cout << "Max K: " << maxK << ". Mean K: " << meanK << ". Standard deviation K: " << sigmaK << "." << endl;

  pointCritical.clear();

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        iPoint = vertex[iMarker][iVertex]->GetNode();
        if (nodes->GetDomain(iPoint)) {
          if (fabs(k[iPoint]) > meanK + config->GetRefSharpEdges() * sigmaK) {
            pointCritical.push_back(iPoint);
          }
        }
      }
    }
  }

  /*--- Variables and buffers needed for MPI ---*/

  bufferSendNVertex = new unsigned long[1];
  bufferReceiveNVertex = new unsigned long[size];

  /*--- Count the total number of critical edge nodes. ---*/

  nLocalVertex = pointCritical.size();
  bufferSendNVertex[0] = nLocalVertex;

  /*--- Communicate to all processors the total number of critical edge nodes. ---*/

  maxLocalVertex = 0;
  SU2_MPI::Allreduce(&nLocalVertex, &maxLocalVertex, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allgather(bufferSendNVertex, 1, MPI_UNSIGNED_LONG, bufferReceiveNVertex, 1, MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());

  /*--- Create and initialize to zero some buffers to hold the coordinates
   of the boundary nodes that are communicated from each partition (all-to-all). ---*/

  const unsigned long nBuffer = maxLocalVertex * nDim;
  bufferSendCoord = new su2double[nBuffer]();
  bufferReceiveCoord = new su2double[size * nBuffer];

  /*--- Retrieve and store the coordinates of the sharp edges boundary nodes on
   the local partition and broadcast them to all partitions. ---*/

  for (iVertex = 0; iVertex < pointCritical.size(); iVertex++) {
    iPoint = pointCritical[iVertex];
    for (iDim = 0; iDim < nDim; iDim++) bufferSendCoord[iVertex * nDim + iDim] = nodes->GetCoord(iPoint, iDim);
  }

  SU2_MPI::Allgather(bufferSendCoord, nBuffer, MPI_DOUBLE, bufferReceiveCoord, nBuffer, MPI_DOUBLE, SU2_MPI::GetComm());

  /*--- Loop over all interior mesh nodes on the local partition and compute
   the distances to each of the no-slip boundary nodes in the entire mesh.
   Store the minimum distance to the wall for each interior mesh node. ---*/

  for (iPoint = 0; iPoint < GetnPoint(); iPoint++) {
    coord = nodes->GetCoord(iPoint);

    minDist = 1E20;
    for (int iProcessor = 0; iProcessor < size; iProcessor++) {
      for (iVertex = 0; iVertex < bufferReceiveNVertex[iProcessor]; iVertex++) {
        dist = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          dist += (coord[iDim] - bufferReceiveCoord[(iProcessor * maxLocalVertex + iVertex) * nDim + iDim]) *
                  (coord[iDim] - bufferReceiveCoord[(iProcessor * maxLocalVertex + iVertex) * nDim + iDim]);
        }
        if (dist != 0.0)
          dist = sqrt(dist);
        else
          dist = 0.0;
        if (dist < minDist) minDist = dist;
      }
    }
    nodes->SetSharpEdgeDistance(iPoint, minDist);
  }

  /*--- Deallocate Max curvature ---*/
  delete[] k;

  /*--- Deallocate the buffers needed for the MPI communication. ---*/
  delete[] bufferSendCoord;
  delete[] bufferReceiveCoord;
  delete[] bufferSendNVertex;
  delete[] bufferReceiveNVertex;
}

void CGeometry::FilterValuesAtElementCG(const vector<su2double>& filterRadius,
                                        const vector<pair<EnumFilterKernel, su2double>>& kernels,
                                        const unsigned short searchLimit, su2double* values) const {
  /*--- Apply a filter to "input_values". The filter is an averaging process over the neighbourhood
  of each element, which is a circle in 2D and a sphere in 3D of radius "filter_radius".
  The filter is characterized by its kernel, i.e. how the weights are computed. Multiple kernels
  can be specified in which case they are applied sequentially (each one being applied to the
  output values of the previous filter. ---*/

  /*--- Check if we need to do any work. ---*/
  if (kernels.empty()) return;

  /*--- FIRST: Gather the adjacency matrix, element centroids, volumes, and values on every
  processor, this is required because the filter reaches far into adjacent partitions. ---*/

  /*--- Adjacency matrix ---*/
  vector<unsigned long> neighbourStart;
  long* neighbourIdx = nullptr;
  GetGlobalElementAdjacencyMatrix(neighbourStart, neighbourIdx);

  /*--- Element centroids and volumes. ---*/
  auto *cgElem = new su2double[globalNElemDomain * nDim], *volElem = new su2double[globalNElemDomain];
#ifdef HAVE_MPI
  /*--- Number of subdomain each point is part of. ---*/
  vector<char> haloDetect(globalNElemDomain);
#endif

  /*--- Inputs of a filter stage, like with CG and volumes, each processor needs to see everything. ---*/
  auto* workValues = new su2double[globalNElemDomain];

  /*--- When gathering the neighborhood of each element we use a vector of booleans to indicate
  whether an element is already added to the list of neighbors (one vector per thread). ---*/
  vector<vector<bool>> isNeighbor(omp_get_max_threads());

  /*--- Begin OpenMP parallel section, count total number of searches for which
  the recursion limit is reached and the full neighborhood is not considered. ---*/
  unsigned long limitedSearches = 0;

  SU2_OMP_PARALLEL_(reduction(+ : limitedSearches)) {
    /*--- Initialize ---*/
    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) {
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) cgElem[nDim * iElem + iDim] = 0.0;
      volElem[iElem] = 0.0;
    }
    END_SU2_OMP_FOR

    /*--- Populate ---*/
    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < nElem; ++iElem) {
      auto iElemGlobal = elem[iElem]->GetGlobalIndex();
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) cgElem[nDim * iElemGlobal + iDim] = elem[iElem]->GetCG(iDim);
      volElem[iElemGlobal] = elem[iElem]->GetVolume();
    }
    END_SU2_OMP_FOR

#ifdef HAVE_MPI
    /*--- Account for the duplication introduced by the halo elements and the
    reduction using MPI_SUM, which is required to maintain differentiabillity. ---*/
    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) haloDetect[iElem] = 0;
    END_SU2_OMP_FOR

    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < nElem; ++iElem) haloDetect[elem[iElem]->GetGlobalIndex()] = 1;
    END_SU2_OMP_FOR

    /*--- Share with all processors ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      auto* dblBuffer = new su2double[globalNElemDomain * nDim];
      SU2_MPI::Allreduce(cgElem, dblBuffer, globalNElemDomain * nDim, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      swap(dblBuffer, cgElem);
      delete[] dblBuffer;

      dblBuffer = new su2double[globalNElemDomain];
      SU2_MPI::Allreduce(volElem, dblBuffer, globalNElemDomain, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      swap(dblBuffer, volElem);
      delete[] dblBuffer;

      vector<char> charBuffer(globalNElemDomain);
      MPI_Allreduce(haloDetect.data(), charBuffer.data(), globalNElemDomain, MPI_CHAR, MPI_SUM, SU2_MPI::GetComm());
      haloDetect.swap(charBuffer);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) {
      su2double numRepeat = haloDetect[iElem];
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) cgElem[nDim * iElem + iDim] /= numRepeat;
      volElem[iElem] /= numRepeat;
    }
    END_SU2_OMP_FOR
#endif

    /*--- SECOND: Each processor performs the average for its elements. For each
    element we look for neighbours of neighbours of... until the distance to the
    closest newly found one is greater than the filter radius.  ---*/

    isNeighbor[omp_get_thread_num()].resize(globalNElemDomain, false);

    for (unsigned long iKernel = 0; iKernel < kernels.size(); ++iKernel) {
      auto kernelType = kernels[iKernel].first;
      su2double kernelParam = kernels[iKernel].second;
      su2double kernelRadius = filterRadius[iKernel];

      /*--- Synchronize work values ---*/
      /*--- Initialize ---*/
      SU2_OMP_FOR_STAT(256)
      for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) workValues[iElem] = 0.0;
      END_SU2_OMP_FOR

      /*--- Populate ---*/
      SU2_OMP_FOR_STAT(256)
      for (auto iElem = 0ul; iElem < nElem; ++iElem) workValues[elem[iElem]->GetGlobalIndex()] = values[iElem];
      END_SU2_OMP_FOR

#ifdef HAVE_MPI
      /*--- Share with all processors ---*/
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        auto* buffer = new su2double[globalNElemDomain];
        SU2_MPI::Allreduce(workValues, buffer, globalNElemDomain, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        swap(buffer, workValues);
        delete[] buffer;
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS

      /*--- Account for duplication ---*/
      SU2_OMP_FOR_STAT(256)
      for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) {
        su2double numRepeat = haloDetect[iElem];
        workValues[iElem] /= numRepeat;
      }
      END_SU2_OMP_FOR
#endif

      /*--- Filter ---*/
      SU2_OMP_FOR_DYN(128)
      for (auto iElem = 0ul; iElem < nElem; ++iElem) {
        int thread = omp_get_thread_num();

        /*--- Center of the search ---*/
        auto iElemGlobal = elem[iElem]->GetGlobalIndex();

        /*--- Find the neighbours of iElem ---*/
        vector<long> neighbours;
        limitedSearches +=
            !GetRadialNeighbourhood(iElemGlobal, SU2_TYPE::GetValue(kernelRadius), searchLimit, neighbourStart,
                                    neighbourIdx, cgElem, neighbours, isNeighbor[thread]);
        /*--- Apply the kernel ---*/
        su2double weight = 0.0, numerator = 0.0, denominator = 0.0;

        switch (kernelType) {
          /*--- distance-based kernels (weighted averages) ---*/
          case EnumFilterKernel::CONSTANT_WEIGHT:
          case EnumFilterKernel::CONICAL_WEIGHT:
          case EnumFilterKernel::GAUSSIAN_WEIGHT:

            for (auto idx : neighbours) {
              su2double distance = 0.0;
              for (unsigned short iDim = 0; iDim < nDim; ++iDim)
                distance += pow(cgElem[nDim * iElemGlobal + iDim] - cgElem[nDim * idx + iDim], 2);
              distance = sqrt(distance);

              switch (kernelType) {
                case EnumFilterKernel::CONSTANT_WEIGHT:
                  weight = 1.0;
                  break;
                case EnumFilterKernel::CONICAL_WEIGHT:
                  weight = kernelRadius - distance;
                  break;
                case EnumFilterKernel::GAUSSIAN_WEIGHT:
                  weight = exp(-0.5 * pow(distance / kernelParam, 2));
                  break;
                default:
                  break;
              }
              weight *= volElem[idx];
              numerator += weight * workValues[idx];
              denominator += weight;
            }
            values[iElem] = numerator / denominator;
            break;

          /*--- morphology kernels (image processing) ---*/
          case EnumFilterKernel::DILATE_MORPH:
          case EnumFilterKernel::ERODE_MORPH:

            for (auto idx : neighbours) {
              switch (kernelType) {
                case EnumFilterKernel::DILATE_MORPH:
                  numerator += exp(kernelParam * workValues[idx]);
                  break;
                case EnumFilterKernel::ERODE_MORPH:
                  numerator += exp(kernelParam * (1.0 - workValues[idx]));
                  break;
                default:
                  break;
              }
              denominator += 1.0;
            }
            values[iElem] = log(numerator / denominator) / kernelParam;
            if (kernelType == EnumFilterKernel::ERODE_MORPH) values[iElem] = 1.0 - values[iElem];
            break;

          default:
            SU2_MPI::Error("Unknown type of filter kernel", CURRENT_FUNCTION);
        }
      }
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL

  limitedSearches /= kernels.size();

  unsigned long tmp = limitedSearches;
  SU2_MPI::Reduce(&tmp, &limitedSearches, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());

  if (rank == MASTER_NODE && limitedSearches > 0)
    cout << "Warning: The filter radius was limited for " << limitedSearches << " elements ("
         << limitedSearches / (0.01 * globalNElemDomain) << "%).\n";

  delete[] neighbourIdx;
  delete[] cgElem;
  delete[] volElem;
  delete[] workValues;
}

void CGeometry::GetGlobalElementAdjacencyMatrix(vector<unsigned long>& neighbourStart, long*& neighbourIdx) const {
  if (neighbourIdx != nullptr)
    SU2_MPI::Error("neighbour_idx is expected to be NULL, stopping to avoid a potential memory leak", CURRENT_FUNCTION);

  /*--- Determine how much space we need for the adjacency matrix by counting the
  neighbours of each element, i.e. its number of faces---*/
  auto* nFacesElem = new unsigned short[globalNElemDomain];

  SU2_OMP_PARALLEL {
    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) nFacesElem[iElem] = 0;
    END_SU2_OMP_FOR

    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < nElem; ++iElem) {
      auto iElemGlobal = elem[iElem]->GetGlobalIndex();
      nFacesElem[iElemGlobal] = elem[iElem]->GetnFaces();
    }
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL
#ifdef HAVE_MPI
  /*--- Share with all processors ---*/
  {
    auto* buffer = new unsigned short[globalNElemDomain];
    MPI_Allreduce(nFacesElem, buffer, globalNElemDomain, MPI_UNSIGNED_SHORT, MPI_MAX, SU2_MPI::GetComm());
    /*--- swap pointers and delete old data to keep the same variable name after reduction ---*/
    swap(buffer, nFacesElem);
    delete[] buffer;
  }
#endif

  /*--- Vector with the addresses of the start of the neighbours of a given element.
  This is generated by a cumulative sum of the neighbour count. ---*/
  neighbourStart.resize(globalNElemDomain + 1);

  neighbourStart[0] = 0;
  for (auto iElem = 0ul; iElem < globalNElemDomain; ++iElem) {
    neighbourStart[iElem + 1] = neighbourStart[iElem] + nFacesElem[iElem];
  }
  delete[] nFacesElem;

  /*--- Allocate ---*/
  unsigned long matrixSize = neighbourStart[globalNElemDomain];
  neighbourIdx = new long[matrixSize];

  SU2_OMP_PARALLEL {
    /*--- Initialize ---*/
    SU2_OMP_FOR_STAT(256)
    for (auto iElem = 0ul; iElem < matrixSize; ++iElem) neighbourIdx[iElem] = -1;
    END_SU2_OMP_FOR

    /*--- Populate ---*/
    SU2_OMP_FOR_STAT(128)
    for (auto iElem = 0ul; iElem < nElem; ++iElem) {
      auto iElemGlobal = elem[iElem]->GetGlobalIndex();
      auto startPos = neighbourStart[iElemGlobal];

      for (unsigned short iFace = 0; iFace < elem[iElem]->GetnFaces(); ++iFace) {
        long neighbour = elem[iElem]->GetNeighborElements(iFace);

        if (neighbour >= 0) {
          neighbourIdx[startPos + iFace] = elem[neighbour]->GetGlobalIndex();
        }
      }
    }
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL
#ifdef HAVE_MPI
  /*--- Share with all processors ---*/
  {
    long* buffer = new long[matrixSize];
    MPI_Allreduce(neighbourIdx, buffer, matrixSize, MPI_LONG, MPI_MAX, SU2_MPI::GetComm());
    swap(buffer, neighbourIdx);
    delete[] buffer;
  }
#endif
}

bool CGeometry::GetRadialNeighbourhood(const unsigned long iElemGlobal, const passivedouble radius, size_t searchLimit,
                                       const vector<unsigned long>& neighbourStart, const long* neighbourIdx,
                                       const su2double* cgElem, vector<long>& neighbours,
                                       vector<bool>& isNeighbor) const {
  /*--- Validate inputs if we are debugging. ---*/
  assert(neighbourStart.size() == globalNElemDomain + 1 && neighbourIdx != nullptr && cgElem != nullptr &&
         isNeighbor.size() == globalNElemDomain && "invalid inputs");

  /*--- 0 searchLimit means "unlimited" (it will probably
   stop once it gathers the entire domain, probably). ---*/
  if (!searchLimit) searchLimit = numeric_limits<size_t>::max();

  /*--- Center of the search ---*/
  neighbours.clear();
  neighbours.push_back(iElemGlobal);
  isNeighbor[iElemGlobal] = true;

  passivedouble x0[3] = {0.0, 0.0, 0.0};
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) x0[iDim] = SU2_TYPE::GetValue(cgElem[nDim * iElemGlobal + iDim]);

  /*--- Loop stops when "neighbours" stops changing size, or degree reaches limit. ---*/
  bool finished = false;
  for (size_t degree = 0, start = 0; degree < searchLimit && !finished; ++degree) {
    /*--- For each element of the last degree added consider its immediate
     neighbours, that are not already neighbours, as candidates. ---*/
    vector<long> candidates;

    for (auto it = neighbours.begin() + start; it != neighbours.end(); ++it) {
      /*--- scan row of the adjacency matrix of element *it ---*/
      for (auto i = neighbourStart[*it]; i < neighbourStart[(*it) + 1]; ++i) {
        auto idx = neighbourIdx[i];
        if (idx >= 0)
          if (!isNeighbor[idx]) {
            candidates.push_back(idx);
            /*--- mark as neighbour for now to avoid duplicate candidates. ---*/
            isNeighbor[idx] = true;
          }
      }
    }
    /*--- update start position to fetch next degree candidates. ---*/
    start = neighbours.size();

    /*--- Add candidates within "radius" of x0, if none qualifies we are "finished". ---*/
    finished = true;
    for (auto idx : candidates) {
      /*--- passivedouble as we only need to compare "distance". ---*/
      passivedouble distance = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; ++iDim)
        distance += pow(x0[iDim] - SU2_TYPE::GetValue(cgElem[nDim * idx + iDim]), 2);

      if (distance < pow(radius, 2)) {
        neighbours.push_back(idx);
        finished = false;
      }
      /*--- not a neighbour in the end. ---*/
      else
        isNeighbor[idx] = false;
    }
  }
  /*--- Restore the state of the working vector for next call. ---*/
  for (auto idx : neighbours) isNeighbor[idx] = false;

  return finished;
}

void CGeometry::SetElemVolume() {
  SU2_OMP_PARALLEL {
    /*--- Create a bank of elements to avoid instantiating inside loop. ---*/
    CElement* elements[4] = {nullptr, nullptr, nullptr, nullptr};

    if (nDim == 2) {
      elements[0] = new CTRIA1();
      elements[1] = new CQUAD4();
    } else {
      elements[0] = new CTETRA1();
      elements[1] = new CPYRAM5();
      elements[2] = new CPRISM6();
      elements[3] = new CHEXA8();
    }

    /*--- Compute and store the volume of each "elem". ---*/
    SU2_OMP_FOR_DYN(128)
    for (unsigned long iElem = 0; iElem < nElem; ++iElem) {
      /*--- Get the appropriate type of element. ---*/
      CElement* element = nullptr;
      switch (elem[iElem]->GetVTKType()) {
        case TRIANGLE:
          element = elements[0];
          break;
        case QUADRILATERAL:
          element = elements[1];
          break;
        case TETRAHEDRON:
          element = elements[0];
          break;
        case PYRAMID:
          element = elements[1];
          break;
        case PRISM:
          element = elements[2];
          break;
        case HEXAHEDRON:
          element = elements[3];
          break;
        default:
          SU2_MPI::Error("Cannot compute the area/volume of a 1D element.", CURRENT_FUNCTION);
      }
      /*--- Set the nodal coordinates of the element. ---*/
      for (unsigned short iNode = 0; iNode < elem[iElem]->GetnNodes(); ++iNode) {
        unsigned long nodeIdx = elem[iElem]->GetNode(iNode);
        for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
          su2double coord = nodes->GetCoord(nodeIdx, iDim);
          element->SetRefCoord(iNode, iDim, coord);
        }
      }
      /*--- Compute ---*/
      if (nDim == 2)
        elem[iElem]->SetVolume(element->ComputeArea());
      else
        elem[iElem]->SetVolume(element->ComputeVolume());
    }
    END_SU2_OMP_FOR

    delete elements[0];
    delete elements[1];
    if (nDim == 3) {
      delete elements[2];
      delete elements[3];
    }
  }
  END_SU2_OMP_PARALLEL
}

void CGeometry::SetRotationalVelocity(const CConfig* config, bool print) {
  unsigned long iPoint;
  unsigned short iDim;

  su2double gridVel[3] = {0.0, 0.0, 0.0}, distance[3] = {0.0, 0.0, 0.0}, center[3] = {0.0, 0.0, 0.0},
            omega[3] = {0.0, 0.0, 0.0}, xDot[3] = {0.0, 0.0, 0.0};

  /*--- center of rotation & angular velocity vector from config ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim);
    omega[iDim] = config->GetRotationRate(iDim) / config->GetOmegaRef();
    xDot[iDim] = config->GetTranslationRate(iDim) / config->GetVelocityRef();
  }

  su2double lRef = config->GetLengthRef();

  /*--- Print some information to the console ---*/

  if (rank == MASTER_NODE && print) {
    cout << " Rotational origin (x, y, z): ( " << center[0] << ", " << center[1];
    cout << ", " << center[2] << " )\n";
    cout << " Angular velocity about x, y, z axes: ( " << omega[0] << ", ";
    cout << omega[1] << ", " << omega[2] << " ) rad/s" << endl;
    cout << " Translational velocity in x, y, z direction: (" << xDot[0] << ", " << xDot[1] << ", " << xDot[2] << ")."
         << endl;
  }

  /*--- Loop over all nodes and set the rotational and translational velocity ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Get the coordinates of the current node ---*/

    const su2double* coord = nodes->GetCoord(iPoint);

    /*--- Calculate the non-dim. distance from the rotation center ---*/

    for (iDim = 0; iDim < nDim; iDim++) distance[iDim] = (coord[iDim] - center[iDim]) / lRef;

    /*--- Calculate the angular velocity as omega X r and add translational velocity ---*/

    gridVel[0] = omega[1] * (distance[2]) - omega[2] * (distance[1]) + xDot[0];
    gridVel[1] = omega[2] * (distance[0]) - omega[0] * (distance[2]) + xDot[1];
    gridVel[2] = omega[0] * (distance[1]) - omega[1] * (distance[0]) + xDot[2];

    /*--- Store the grid velocity at this node ---*/

    nodes->SetGridVel(iPoint, gridVel);
  }
}

void CGeometry::SetShroudVelocity(const CConfig* config) {
  unsigned long iPoint, iVertex;
  unsigned short iMarker, iMarkerShroud;
  su2double rotVel[3] = {0.0, 0.0, 0.0};

  /*--- Loop over all vertex in the shroud marker and set the rotational velocity to 0.0 ---*/
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    for (iMarkerShroud = 0; iMarkerShroud < config->GetnMarkerShroud(); iMarkerShroud++) {
      if (config->GetMarkerShroud(iMarkerShroud) == config->GetMarkerAllTagBound(iMarker)) {
        for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
          iPoint = vertex[iMarker][iVertex]->GetNode();
          nodes->SetGridVel(iPoint, rotVel);
        }
      }
    }
  }
}

void CGeometry::SetTranslationalVelocity(const CConfig* config, bool print) {
  su2double xDot[3] = {0.0, 0.0, 0.0};

  /*--- Get the translational velocity vector from config ---*/

  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    xDot[iDim] = config->GetTranslationRate(iDim) / config->GetVelocityRef();

  /*--- Print some information to the console ---*/

  if (rank == MASTER_NODE && print) {
    cout << " Non-dim. translational velocity: (" << xDot[0] << ", " << xDot[1] << ", " << xDot[2] << ")." << endl;
  }

  /*--- Loop over all nodes and set the translational velocity ---*/

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) nodes->SetGridVel(iPoint, xDot);
}

void CGeometry::SetWallVelocity(const CConfig* config, bool print) {
  const su2double lRef = config->GetLengthRef();
  const su2double omegaRef = config->GetOmegaRef();
  const su2double velRef = config->GetVelocityRef();

  /*--- Store grid velocity for each node on the moving surface(s).
   Sum and store the x, y, & z velocities due to translation and rotation. ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllMoving(iMarker) != YES) continue;

    /*--- Identify iMarker from the list of those under MARKER_MOVING
     Get prescribed wall speed from config for this marker. ---*/

    const auto markerTag = config->GetMarkerAllTagBound(iMarker);
    const auto jMarker = config->GetMarkerMoving(markerTag);

    su2double xDot[MAXNDIM], center[MAXNDIM], omega[MAXNDIM];

    for (auto iDim = 0u; iDim < MAXNDIM; iDim++) {
      center[iDim] = config->GetMarkerMotionOrigin(jMarker, iDim);
      omega[iDim] = config->GetMarkerRotationRate(jMarker, iDim) / omegaRef;
      xDot[iDim] = config->GetMarkerTranslationRate(jMarker, iDim) / velRef;
    }

    if (rank == MASTER_NODE && print) {
      cout << " Storing grid velocity for marker: ";
      cout << markerTag << ".\n";
      cout << " Translational velocity: (" << xDot[0] * config->GetVelocityRef() << ", "
           << xDot[1] * config->GetVelocityRef();
      cout << ", " << xDot[2] * config->GetVelocityRef();
      if (config->GetSystemMeasurements() == SI)
        cout << ") m/s.\n";
      else
        cout << ") ft/s.\n";
      cout << " Angular velocity: (" << omega[0] << ", " << omega[1];
      cout << ", " << omega[2] << ") rad/s about origin: (" << center[0];
      cout << ", " << center[1] << ", " << center[2] << ")." << endl;
    }

    for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
      const auto iPoint = vertex[iMarker][iVertex]->GetNode();

      /*--- Calculate non-dim. position from rotation center ---*/
      su2double r[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++) r[iDim] = (nodes->GetCoord(iPoint, iDim) - center[iDim]) / lRef;

      /*--- Cross Product of angular velocity and distance from center to
       get the rotational velocity. Note that we are adding on the velocity
       due to pure translation as well. ---*/

      su2double gridVel[MAXNDIM];
      GeometryToolbox::CrossProduct(omega, r, gridVel);

      for (auto iDim = 0u; iDim < nDim; iDim++) nodes->SetGridVel(iPoint, iDim, xDot[iDim] + gridVel[iDim]);
    }
  }
}

void CGeometry::SetGridVelocity(const CConfig* config) {
  /*--- Get timestep and whether to use 1st or 2nd order backward finite differences ---*/

  bool firstOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  bool secondOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  su2double timeStep = config->GetDeltaUnstTimeND();

  /*--- Compute the velocity of each node in the volume mesh ---*/

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Coordinates of the current point at n+1, n, & n-1 time levels ---*/

    const su2double* coordNM1 = nodes->GetCoordN1(iPoint);
    const su2double* coordN = nodes->GetCoordN(iPoint);
    const su2double* coordNP1 = nodes->GetCoord(iPoint);

    /*--- Compute and store mesh velocity with 1st or 2nd-order approximation ---*/

    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      su2double gridVel = 0.0;

      if (firstOrder) gridVel = (coordNP1[iDim] - coordN[iDim]) / timeStep;

      if (secondOrder) gridVel = (1.5 * coordNP1[iDim] - 2.0 * coordN[iDim] + 0.5 * coordNM1[iDim]) / timeStep;

      nodes->SetGridVel(iPoint, iDim, gridVel);
    }
  }
}

const CGeometry::LDUSparsePattern& CGeometry::GetSparsePattern(ConnectivityType type, unsigned long fillLvl) {
  bool fvm = (type == ConnectivityType::FINITE_VOLUME);
  auto& grp = fillLvl == 0 ? (fvm ? finiteVolumePatternFill0 : finiteElementPatternFill0)
                           : (fvm ? finiteVolumePatternFillN : finiteElementPatternFillN);
  if (grp.empty()) {
    grp.csr = BuildCSRPattern(*this, type, static_cast<su2uint>(fillLvl));
    grp.csr.BuildDiagPtr();
    grp.l = BuildLowerPattern(grp.csr);
    grp.u = BuildUpperPattern(grp.csr);
  }
  return grp;
}

const su2vector<su2uint>& CGeometry::GetLToUTransposeSparsePatternMap(ConnectivityType type) {
  bool fvm = (type == ConnectivityType::FINITE_VOLUME);
  auto& lToU = fvm ? finiteVolumeLToUTranspMap : finiteElementLToUTranspMap;
  if (lToU.empty()) {
    auto& uToL = fvm ? finiteVolumeUToLTranspMap : finiteElementUToLTranspMap;
    const auto& pat = GetSparsePattern(type);
    BuildLUTransposeMaps(pat.l, pat.u, lToU, uToL);
  }
  return lToU;
}

const su2vector<su2uint>& CGeometry::GetUToLTransposeSparsePatternMap(ConnectivityType type) {
  bool fvm = (type == ConnectivityType::FINITE_VOLUME);
  auto& uToL = fvm ? finiteVolumeUToLTranspMap : finiteElementUToLTranspMap;
  if (uToL.empty()) {
    auto& lToU = fvm ? finiteVolumeLToUTranspMap : finiteElementLToUTranspMap;
    const auto& pat = GetSparsePattern(type);
    BuildLUTransposeMaps(pat.l, pat.u, lToU, uToL);
  }
  return uToL;
}

const CCompressedSparsePatternUL& CGeometry::GetEdgeColoring(su2double* efficiency, bool maximizeEdgeColorGroupSize) {
  /*--- Check for dry run mode with dummy geometry. ---*/
  if (nEdge == 0) return edgeColoring;

  /*--- Build if required. ---*/
  if (edgeColoring.empty()) {
    /*--- When not using threading use the natural coloring to reduce overhead. ---*/
    if (omp_get_max_threads() == 1) {
      SetNaturalEdgeColoring();
      if (efficiency != nullptr) *efficiency = 1.0;  // by definition
      return edgeColoring;
    }

    /*--- Create a temporary sparse pattern from the edges. ---*/
    su2vector<unsigned long> outerPtr(nEdge + 1);
    su2vector<unsigned long> innerIdx(nEdge * 2);

    for (unsigned long iEdge = 0; iEdge < nEdge; ++iEdge) {
      outerPtr(iEdge) = 2 * iEdge;
      innerIdx(iEdge * 2 + 0) = edges->GetNode(iEdge, 0);
      innerIdx(iEdge * 2 + 1) = edges->GetNode(iEdge, 1);
    }
    outerPtr(nEdge) = 2 * nEdge;

    CCompressedSparsePatternUL pattern(move(outerPtr), move(innerIdx));

    /*--- Color the edges. ---*/
    constexpr bool balanceColors = true;

    /*--- If requested, find an efficient coloring with maximum color group size (up to edgeColorGroupSize). ---*/
    if (maximizeEdgeColorGroupSize) {
      auto upperEdgeColorGroupSize = edgeColorGroupSize + 1; /* upper bound that is deemed too large */
      auto nextEdgeColorGroupSize = edgeColorGroupSize;      /* next value that we are going to try */
      auto lowerEdgeColorGroupSize = 1ul;                    /* lower bound that is known to work */

      bool admissibleColoring = false; /* keep track wether the last tested coloring is admissible */

      while (true) {
        edgeColoring = ColorSparsePattern(pattern, nextEdgeColorGroupSize, false, balanceColors);

        /*--- If the coloring fails, reduce the color group size. ---*/
        if (edgeColoring.empty()) {
          upperEdgeColorGroupSize = nextEdgeColorGroupSize;
          admissibleColoring = false;
        }
        /*--- If the coloring succeeds, check the efficiency. ---*/
        else {
          const su2double currentEfficiency =
              ColoringEfficiency(edgeColoring, omp_get_max_threads(), nextEdgeColorGroupSize);

          /*--- If the coloring is not efficient, reduce the color group size. ---*/
          if (currentEfficiency < COLORING_EFF_THRESH) {
            upperEdgeColorGroupSize = nextEdgeColorGroupSize;
            admissibleColoring = false;
          }
          /*--- Otherwise, enlarge the color group size. ---*/
          else {
            lowerEdgeColorGroupSize = nextEdgeColorGroupSize;
            admissibleColoring = true;
          }
        }

        const auto increment = (upperEdgeColorGroupSize - lowerEdgeColorGroupSize) / 2;
        nextEdgeColorGroupSize = lowerEdgeColorGroupSize + increment;

        /*--- Terminating condition. ---*/
        if (increment == 0) {
          break;
        }
      }

      edgeColorGroupSize = nextEdgeColorGroupSize;

      /*--- If the last tested coloring was not admissible, recompute the final coloring. ---*/
      if (!admissibleColoring) {
        edgeColoring = ColorSparsePattern(pattern, edgeColorGroupSize, false, balanceColors);
      }
    }
    /*--- No adaptivity. ---*/
    else {
      edgeColoring = ColorSparsePattern(pattern, edgeColorGroupSize, false, balanceColors);
    }

    /*--- If the coloring fails use the natural coloring. This is a
     *    "soft" failure as this "bad" coloring should be detected
     *    downstream and a fallback strategy put in place. ---*/
    if (edgeColoring.empty()) SetNaturalEdgeColoring();
  }

  if (efficiency != nullptr) {
    *efficiency = ColoringEfficiency(edgeColoring, omp_get_max_threads(), edgeColorGroupSize);
  }
  return edgeColoring;
}

void CGeometry::SetNaturalEdgeColoring() {
  if (nEdge == 0) return;
  edgeColoring = CreateNaturalColoring(nEdge);
  /*--- In parallel, set the group size to nEdge to protect client code. ---*/
  if (omp_get_max_threads() > 1) edgeColorGroupSize = nEdge;
}

const CCompressedSparsePatternUL& CGeometry::GetElementColoring(su2double* efficiency) {
  /*--- Check for dry run mode with dummy geometry. ---*/
  if (nElem == 0) return elemColoring;

  /*--- Build if required. ---*/
  if (elemColoring.empty()) {
    /*--- When not using threading use the natural coloring. ---*/
    if (omp_get_max_threads() == 1) {
      SetNaturalElementColoring();
      if (efficiency != nullptr) *efficiency = 1.0;  // by definition
      return elemColoring;
    }

    /*--- Create a temporary sparse pattern from the elements. ---*/
    vector<unsigned long> outerPtr(nElem + 1);
    vector<unsigned long> innerIdx;
    innerIdx.reserve(nElem);

    for (unsigned long iElem = 0; iElem < nElem; ++iElem) {
      outerPtr[iElem] = innerIdx.size();

      for (unsigned short iNode = 0; iNode < elem[iElem]->GetnNodes(); ++iNode) {
        innerIdx.push_back(elem[iElem]->GetNode(iNode));
      }
    }
    outerPtr[nElem] = innerIdx.size();

    CCompressedSparsePatternUL pattern(outerPtr, innerIdx);

    /*--- Color the elements. ---*/
    constexpr bool balanceColors = true;
    elemColoring = ColorSparsePattern(pattern, elemColorGroupSize, false, balanceColors);

    /*--- Same as for the edge coloring. ---*/
    if (elemColoring.empty()) SetNaturalElementColoring();
  }

  if (efficiency != nullptr) {
    *efficiency = ColoringEfficiency(elemColoring, omp_get_max_threads(), elemColorGroupSize);
  }
  return elemColoring;
}

void CGeometry::SetNaturalElementColoring() {
  if (nElem == 0) return;
  elemColoring = CreateNaturalColoring(nElem);
  /*--- In parallel, set the group size to nElem to protect client code. ---*/
  if (omp_get_max_threads() > 1) elemColorGroupSize = nElem;
}

void CGeometry::ColorMGLevels(unsigned short nMGLevels, const CGeometry* const* geometry) {
  using tColor = uint8_t;
  constexpr auto nColor = numeric_limits<tColor>::max();

  if (nMGLevels) coarseGridColorData.resize(nPoint, nMGLevels) = 0;

  for (auto iMesh = nMGLevels; iMesh >= 1; --iMesh) {
    /*--- Color the coarse points. ---*/
    vector<tColor> color;
    const auto& adjacency = geometry[iMesh]->nodes->GetPoints();
    if (ColorSparsePattern<tColor, nColor>(adjacency, 1, true, false, &color).empty()) continue;

    /*--- Propagate colors to fine mesh. ---*/
    for (auto step = 0u; step < iMesh; ++step) {
      auto coarseMesh = geometry[iMesh - 1 - step];
      if (step)
        for (auto iPoint = 0ul; iPoint < coarseMesh->GetnPoint(); ++iPoint) {
          coarseGridColorData(iPoint, step) = coarseGridColorData(coarseMesh->nodes->GetParentCV(iPoint), step - 1);
        }
      else
        for (auto iPoint = 0ul; iPoint < coarseMesh->GetnPoint(); ++iPoint) {
          coarseGridColorData(iPoint, step) = color[coarseMesh->nodes->GetParentCV(iPoint)];
        }
    }
  }
}

const CGeometry::CLineletInfo& CGeometry::GetLineletInfo(const CConfig* config) const {
  auto& li = lineletInfo;
  /*--- Do not use "linelets.empty()" as the check, some ranks may have no linelets, and this
   * function contains collective communication that all ranks must call the same number of times. ---*/
  if (li.computed) return li;
  li.computed = true;

  li.lineletIdx.resize(nPoint, CLineletInfo::NO_LINELET);

  /*--- Estimate number of linelets. ---*/

  unsigned long nLinelet = 0;
  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetSolidWall(iMarker) || config->GetMarkerAllKindBC(iMarker) == DISPLACEMENT_BOUNDARY) {
      nLinelet += nVertex[iMarker];
    }
  }

  /*--- If the domain contains well defined Linelets ---*/

  unsigned long maxNPoints = 0, sumNPoints = 0;

  if (nLinelet != 0) {
    /*--- Define the basic linelets, starting from each vertex, preventing duplication of points. ---*/

    li.linelets.resize(nLinelet);
    nLinelet = 0;
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetSolidWall(iMarker) || config->GetMarkerAllKindBC(iMarker) == DISPLACEMENT_BOUNDARY) {
        for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
          const auto iPoint = vertex[iMarker][iVertex]->GetNode();
          if (li.lineletIdx[iPoint] == CLineletInfo::NO_LINELET && nodes->GetDomain(iPoint)) {
            li.linelets[nLinelet].push_back(iPoint);
            li.lineletIdx[iPoint] = nLinelet;
            ++nLinelet;
          }
        }
      }
    }
    li.linelets.resize(nLinelet);

    /*--- Create the linelet structure. ---*/

    nLinelet = 0;
    for (auto& linelet : li.linelets) {
      while (linelet.size() < CLineletInfo::MAX_LINELET_POINTS) {
        const auto iPoint = linelet.back();

        /*--- Compute the value of the max and min weights to detect if this region is isotropic. ---*/

        su2double maxWeight = 0.0, minWeight = std::numeric_limits<su2double>::max();
        for (auto iNode = 0u; iNode < nodes->GetnPoint(iPoint); iNode++) {
          const auto jPoint = nodes->GetPoint(iPoint, iNode);
          const auto iEdge = nodes->GetEdge(iPoint, iNode);
          const auto* normal = edges->GetNormal(iEdge);
          const su2double area = GeometryToolbox::Norm(nDim, normal);
          const su2double volumeIPoint = nodes->GetVolume(iPoint);
          const su2double volumeJPoint = nodes->GetVolume(jPoint);
          const su2double weight = 0.5 * area * (1.0 / volumeIPoint + 1.0 / volumeJPoint);
          maxWeight = max(maxWeight, weight);
          minWeight = min(minWeight, weight);
        }

        /*--- Isotropic, stop this linelet. ---*/
        if (minWeight / maxWeight > CLineletInfo::AlphaIsotropic()) break;

        /*--- Otherwise, add the closest valid neighbor. ---*/

        su2double minDist2 = std::numeric_limits<su2double>::max();
        auto nextPoint = iPoint;
        const auto* iCoord = nodes->GetCoord(iPoint);

        for (const auto jPoint : nodes->GetPoints(iPoint)) {
          if (li.lineletIdx[jPoint] == CLineletInfo::NO_LINELET && nodes->GetDomain(jPoint)) {
            const auto* jCoord = nodes->GetCoord(jPoint);
            const su2double d2 = GeometryToolbox::SquaredDistance(nDim, iCoord, jCoord);
            su2double cosTheta = 1;
            if (linelet.size() > 1) {
              const auto* kCoord = nodes->GetCoord(linelet[linelet.size() - 2]);
              su2double dij[3] = {0.0}, dki[3] = {0.0};
              GeometryToolbox::Distance(nDim, iCoord, kCoord, dki);
              GeometryToolbox::Distance(nDim, jCoord, iCoord, dij);
              cosTheta = GeometryToolbox::DotProduct(3, dki, dij) / sqrt(d2 * GeometryToolbox::SquaredNorm(nDim, dki));
            }
            if (d2 < minDist2 && cosTheta > 0.7071) {
              nextPoint = jPoint;
              minDist2 = d2;
            }
          }
        }

        /*--- Did not find a suitable point. ---*/
        if (nextPoint == iPoint) break;

        linelet.push_back(nextPoint);
        li.lineletIdx[nextPoint] = nLinelet;
      }
      ++nLinelet;

      maxNPoints = max<unsigned long>(maxNPoints, linelet.size());
      sumNPoints += linelet.size();
    }
  }

  /*--- Average linelet size over all ranks. ---*/

  unsigned long globalNPoints, globalNLineLets;
  SU2_MPI::Allreduce(&sumNPoints, &globalNPoints, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nLinelet, &globalNLineLets, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  if (rank == MASTER_NODE && globalNLineLets > 0) {
    std::cout << "Computed linelet structure, "
              << static_cast<unsigned long>(passivedouble(globalNPoints) / globalNLineLets)
              << " points in each line (average)." << std::endl;
  }

  /*--- Color the linelets for OpenMP parallelization and visualization. ---*/

  /*--- Adjacency between lines, computed from point neighbors. ---*/
  std::vector<std::vector<unsigned long>> adjacency(nLinelet);
  for (auto iLine = 0ul; iLine < nLinelet; ++iLine) {
    std::unordered_set<unsigned long> neighbors;
    for (const auto iPoint : li.linelets[iLine]) {
      neighbors.insert(iPoint);
      for (const auto jPoint : nodes->GetPoints(iPoint)) {
        neighbors.insert(jPoint);
      }
    }
    adjacency[iLine].reserve(neighbors.size());
    for (const auto iPoint : neighbors) {
      adjacency[iLine].push_back(iPoint);
    }
  }

  const auto coloring = ColorSparsePattern<uint8_t, std::numeric_limits<uint8_t>::max()>(
      CCompressedSparsePatternUL(adjacency), 1, false, true);
  /*--- unsigned long because it is communicated as MPI_UNSIGNED_LONG below. ---*/
  const unsigned long nColors = coloring.GetOuterSize();

  /*--- Sort linelets by color. ---*/
  std::vector<std::vector<unsigned long>> sortedLinelets;
  sortedLinelets.reserve(nLinelet);
  li.colorOffsets.reserve(nColors + 1);
  li.colorOffsets.push_back(0);

  for (auto iColor = 0ul; iColor < nColors; ++iColor) {
    for (const auto iLine : coloring.GetInnerIter(iColor)) {
      /*--- Store the new linelet index for its points. ---*/
      for (const auto iPoint : li.linelets[iLine]) {
        li.lineletIdx[iPoint] = sortedLinelets.size();
      }
      sortedLinelets.push_back(std::move(li.linelets[iLine]));
    }
    li.colorOffsets.push_back(sortedLinelets.size());
  }
  li.linelets = std::move(sortedLinelets);

  /*--- For visualization, offset colors to avoid coloring across ranks. ---*/
  std::vector<unsigned long> allNColors(size);
  SU2_MPI::Allgather(&nColors, 1, MPI_UNSIGNED_LONG, allNColors.data(), 1, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
  unsigned long offset = 0;
  for (int i = 0; i < rank; ++i) offset += allNColors[i];

  /*--- Finally, transfer colors to points, using "0" as "no linelet". ---*/
  li.lineletColor.resize(nPoint, 0);
  for (auto iColor = 0ul; iColor < nColors; ++iColor) {
    for (auto iLine = li.colorOffsets[iColor]; iLine < li.colorOffsets[iColor + 1]; ++iLine) {
      for (const auto iPoint : li.linelets[iLine]) {
        li.lineletColor[iPoint] = 1 + offset + iColor;
      }
    }
  }

  return li;
}

namespace {
su2double NearestNeighborDistance(CGeometry* geometry, const CConfig* config, const unsigned long iPoint) {
  const su2double max = std::numeric_limits<su2double>::max();
  su2double distance = max;
  for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
    const su2double dist = geometry->nodes->GetViscousBoundary(jPoint) ? 0.0 : geometry->nodes->GetWallDistance(jPoint);
    if (dist > EPS) distance = fmin(distance, dist);
  }
  if (distance > 0 && distance < max) return distance;

  /*--- The point only has wall neighbors, which all have 0 wall distance.
   *    Compute an alternative distance based on volume and wall area. ---*/

  const auto nDim = geometry->GetnDim();
  su2double normal[3] = {};
  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (!config->GetViscousWall(iMarker)) continue;

    const auto iVertex = geometry->nodes->GetVertex(iPoint, iMarker);
    if (iVertex < 0) continue;

    for (auto iDim = 0u; iDim < nDim; iDim++) {
      normal[iDim] += geometry->vertex[iMarker][iVertex]->GetNormal(iDim);
    }
  }
  const su2double vol = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);
  return 2 * vol / GeometryToolbox::Norm(3, normal);
}
}  // namespace

void CGeometry::ComputeWallDistance(const CConfig* const* configContainer, CGeometry**** geometryContainer,
                                    const int recordZone) {
  int nZone = configContainer[ZONE_0]->GetnZone();
  bool allEmpty = true;
  vector<bool> wallDistanceNeeded(nZone, false);

  for (int iInst = 0; iInst < configContainer[ZONE_0]->GetnTimeInstances(); iInst++) {
    for (int iZone = 0; iZone < nZone; iZone++) {
      /*--- Check if a zone needs the wall distance and store a boolean ---*/

      MainSolver kindSolver = configContainer[iZone]->GetKindSolver();
      if (kindSolver == MainSolver::RANS || kindSolver == MainSolver::INC_RANS ||
          kindSolver == MainSolver::DISC_ADJ_RANS || kindSolver == MainSolver::DISC_ADJ_INC_RANS ||
          kindSolver == MainSolver::FEM_LES || kindSolver == MainSolver::FEM_RANS) {
        wallDistanceNeeded[iZone] = true;
      }

      /*--- Set the wall distances in all zones to the numerical limit.
       * This is necessary, because before a computed distance is set, it will be checked
       * whether the new distance is smaller than the currently stored one. ---*/
      CGeometry* geometry = geometryContainer[iZone][iInst][MESH_0];
      if (wallDistanceNeeded[iZone]) geometry->SetWallDistance(numeric_limits<su2double>::max());
    }

    /*--- Loop over all zones and compute the ADT based on the viscous walls in that zone ---*/
    for (int iZone = 0; iZone < nZone; iZone++) {
      unique_ptr<CADTElemClass> wallADT =
          geometryContainer[iZone][iInst][MESH_0]->ComputeViscousWallADT(configContainer[iZone]);
      if (wallADT && !wallADT->IsEmpty()) {
        allEmpty = false;
        /*--- Inner loop over all zones to update the wall distances.
         * It might happen that there is a closer viscous wall in zone iZone for points in zone jZone. ---*/
        for (int jZone = 0; jZone < nZone; jZone++) {
          if (wallDistanceNeeded[jZone])
            geometryContainer[jZone][iInst][MESH_0]->SetWallDistance(wallADT.get(), configContainer[jZone], iZone);
        }
      }
    }

    /*--- If there are no viscous walls in the entire domain, set distances to zero ---*/
    if (allEmpty) {
      for (int iZone = 0; iZone < nZone; iZone++) {
        CGeometry* geometry = geometryContainer[iZone][iInst][MESH_0];
        geometry->SetWallDistance(0.0);
      }
      continue;
    }

    /*--- Otherwise, set wall roughnesses, storing them in a common data structure. ---*/
    // [iZone][iMarker] -> roughness, for this rank
    auto roughnessF = make_pair(nZone, [configContainer, geometryContainer, iInst](unsigned long iZone) {
      const CConfig* config = configContainer[iZone];
      const auto nMarker = geometryContainer[iZone][iInst][MESH_0]->GetnMarker();

      return make_pair(nMarker, [config](unsigned long iMarker) {
        return config->GetWallRoughnessProperties(config->GetMarkerAllTagBound(iMarker)).second;
      });
    });
    NdFlattener<2> roughnessLocal(roughnessF);
    // [rank][iZone][iMarker] -> roughness
    NdFlattener<3> roughnessGlobal(NdMPIEnvironment(), roughnessLocal);
    // use it to update roughnesses
    for (int jZone = 0; jZone < nZone; jZone++) {
      if (wallDistanceNeeded[jZone] && configContainer[jZone]->GetnRoughWall() > 0) {
        geometryContainer[jZone][iInst][MESH_0]->nodes->SetWallRoughness(roughnessGlobal);
      }
    }

    for (int iZone = 0; iZone < nZone; iZone++) {
      /*--- When recording for a specific zone, only compute nearest-neighbor distances (which read vertex
       *    normals) for that zone. Reading normals from other zones at this tape position would create
       *    cross-zone AD dependencies before those zones have had their geometry updated. ---*/
      if (recordZone >= 0 && iZone != recordZone) continue;

      /*--- For the FEM solver, we use a different mesh structure ---*/
      MainSolver kindSolver = configContainer[iZone]->GetKindSolver();
      if (!wallDistanceNeeded[iZone] || kindSolver == MainSolver::FEM_LES || kindSolver == MainSolver::FEM_RANS) {
        continue;
      }
      const auto* config = configContainer[iZone];
      auto* geometry = geometryContainer[iZone][iInst][MESH_0];

      for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); ++iMarker) {
        const auto viscous = config->GetViscousWall(iMarker);

        SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
        for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          su2double dist = 0;
          if (viscous && geometry->nodes->GetDomain(iPoint)) {
            dist = NearestNeighborDistance(geometry, config, iPoint);
          } else {
            dist = geometry->nodes->GetWallDistance(iPoint);
          }
          geometry->vertex[iMarker][iVertex]->SetNearestNeighborDistance(dist);
        }
        END_SU2_OMP_FOR
      }
    }
  }
}
