/*!
 * \file CFVMDataSorter.cpp
 * \brief Datasorter class for FVM solvers.
 * \author T. Albring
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

#include "../../../include/output/filewriter/CFVMDataSorter.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include <numeric>

CFVMDataSorter::CFVMDataSorter(CConfig *config, CGeometry *geometry, const vector<string> &valFieldNames) :
  CParallelDataSorter(config, valFieldNames){

  nDim = geometry->GetnDim();

  std::vector<unsigned long> globalID;

  nGlobalPointBeforeSort = geometry->GetGlobalNPointDomain();
  nLocalPointsBeforeSort  = geometry->GetnPointDomain();

  localHalo.resize(geometry->GetnPoint());

  for (unsigned long iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++){

    /*--- Store the global IDs ---*/

    globalID.push_back(geometry->nodes->GetGlobalIndex(iPoint));

    localHalo[iPoint] = !geometry->nodes->GetDomain(iPoint);
  }


  /*--- Search all send/recv boundaries on this partition for halo cells. In
   particular, consider only the recv conditions (these are the true halo
   nodes). Check the ranks of the processors that are communicating and
   choose to keep only the halo cells from the higher rank processor. ---*/

  SetHaloPoints(geometry, config);

  /*--- Create the linear partitioner --- */

  linearPartitioner.Initialize(nGlobalPointBeforeSort, 0);

  /*--- Prepare the send buffers ---*/

  PrepareSendBuffers(globalID);

}

void CFVMDataSorter::SetHaloPoints(CGeometry *geometry, CConfig *config){

  unsigned long iPoint, iVertex;
  unsigned short iMarker;
  int sendRecv, recvFrom;
  bool notHalo;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) {
      sendRecv = config->GetMarkerAllSendRecv(iMarker);
      recvFrom = abs(sendRecv)-1;

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- We need to keep one copy of overlapping halo cells. ---*/

        notHalo = ((sendRecv < 0) && (rank > recvFrom));

        /*--- If we found either of these types of nodes, flag them to be kept. ---*/

        if (notHalo) {
          localHalo[iPoint] = false;
        }
      }
    }
  }
}

void CFVMDataSorter::SortConnectivity(CConfig *config, CGeometry *geometry, bool valSort) {

  /*--- Sort connectivity for each type of element (excluding halos). Note
   In these routines, we sort the connectivity into a linear partitioning
   across all processors based on the global index of the grid nodes. ---*/

  nElemPerType.fill(0);

  SortVolumetricConnectivity(config, geometry, TRIANGLE,      valSort);
  SortVolumetricConnectivity(config, geometry, QUADRILATERAL, valSort);
  SortVolumetricConnectivity(config, geometry, TETRAHEDRON,   valSort);
  SortVolumetricConnectivity(config, geometry, HEXAHEDRON,    valSort);
  SortVolumetricConnectivity(config, geometry, PRISM,         valSort);
  SortVolumetricConnectivity(config, geometry, PYRAMID,       valSort);

  SetTotalElements();

  connectivitySorted = true;

}

void CFVMDataSorter::SortVolumetricConnectivity(CConfig *config,
                                         CGeometry *geometry,
                                         unsigned short elemType,
                                         bool valSort) {

  unsigned long iProcessor;
  unsigned short nodesPerElement = 0;
  unsigned long iPoint, jPoint;
  unsigned long nElemTotal = 0, globalIndex;

  int *connElem  = nullptr;

#ifdef HAVE_MPI
  SU2_MPI::Request *sendReq, *recvReq;
  SU2_MPI::Status status;
  int ind;
#endif

  /*--- Store the local number of this element type and the number of nodes
   per this element type. In serial, this will be the total number of this
   element type in the entire mesh. In parallel, it is the number on only
   the current partition. ---*/

  switch (elemType) {
    case TRIANGLE:
      nodesPerElement = N_POINTS_TRIANGLE;
      break;
    case QUADRILATERAL:
      nodesPerElement = N_POINTS_QUADRILATERAL;
      break;
    case TETRAHEDRON:
      nodesPerElement = N_POINTS_TETRAHEDRON;
      break;
    case HEXAHEDRON:
      nodesPerElement = N_POINTS_HEXAHEDRON;
      break;
    case PRISM:
      nodesPerElement = N_POINTS_PRISM;
      break;
    case PYRAMID:
      nodesPerElement = N_POINTS_PYRAMID;
      break;
    default:
      SU2_MPI::Error("Unrecognized element type", CURRENT_FUNCTION);
  }

  /*--- We start with the connectivity distributed across all procs with
   no particular ordering assumed. We need to loop through our local partition
   and decide how many elements we must send to each other rank in order to
   have all elements sorted according to a linear partitioning of the grid
   nodes, i.e., rank 0 holds the first nPoint()/nProcessors nodes.
   First, initialize a counter and flag. ---*/

  int *nElemFlag = new int[size]();

  for (int ii=0; ii < size; ii++) {
    nElemSend[ii] = 0;
    nElemCum[ii] = 0;
    nElemFlag[ii]= -1;
  }
  nElemSend[size] = 0; nElemCum[size] = 0;

  for (int ii = 0; ii < (int)geometry->GetnElem(); ii++ ) {
    if (geometry->elem[ii]->GetVTKType() == elemType) {
      for ( int jj = 0; jj < nodesPerElement; jj++ ) {

        /*--- Get the valIndex of the current point. ---*/

        iPoint = geometry->elem[ii]->GetNode(jj);
        globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

        /*--- Search for the lowest global valIndex in this element. We
         send the element to the processor owning the range that includes
         the lowest global valIndex value. ---*/

        for (int kk = 0; kk < nodesPerElement; kk++) {
          jPoint = geometry->elem[ii]->GetNode(kk);
          unsigned long newID = geometry->nodes->GetGlobalIndex(jPoint);
          if (newID < globalIndex) globalIndex = newID;
        }

        /*--- Search for the processor that owns this point. If we are
         sorting the elements, we use the linear partitioning to find
         the rank, otherwise, we simply have the current rank load its
         own elements into the connectivity data structure. ---*/

        if (valSort) {
          iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);
        } else {
          iProcessor = rank;
        }


        /*--- If we have not visited this element yet, increment our
         number of elements that must be sent to a particular proc. ---*/

        if ((nElemFlag[iProcessor] != ii)) {
          nElemFlag[iProcessor] = ii;
          nElemSend[iProcessor+1]++;
        }

      }
    }
  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nElemSend[1]), 1, MPI_INT,
                    &(nElemCum[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (int ii=0; ii < size; ii++) nElemFlag[ii] = -1;

  for (int ii = 0; ii < size; ii++) {
    if ((ii != rank) && (nElemSend[ii+1] > 0)) nSends++;
    if ((ii != rank) && (nElemCum[ii+1] > 0)) nRecvs++;

    nElemSend[ii+1] += nElemSend[ii];
    nElemCum[ii+1] += nElemCum[ii];
  }

  /*--- Allocate memory to hold the connectivity that we are
   sending. ---*/

  auto connSend = new unsigned long[nodesPerElement*nElemSend[size]]();

  /*--- Allocate arrays for storing halo flags. ---*/

  auto haloSend = new unsigned short[nElemSend[size]]();

  /*--- Create an valIndex variable to keep track of our valIndex
   position as we load up the send buffer. ---*/

  auto *valIndex = new unsigned long[size]();
  for (int ii=0; ii < size; ii++) valIndex[ii] = nodesPerElement*nElemSend[ii];

  auto *haloIndex = new unsigned long[size]();
  for (int ii=0; ii < size; ii++) haloIndex[ii] = nElemSend[ii];

  /*--- Loop through our elements and load the elems and their
   additional data that we will send to the other procs. ---*/

  for (int ii = 0; ii < (int)geometry->GetnElem(); ii++) {
    if (geometry->elem[ii]->GetVTKType() == elemType) {
      for ( int jj = 0; jj < nodesPerElement; jj++ ) {

        /*--- Get the valIndex of the current point. ---*/

        iPoint = geometry->elem[ii]->GetNode(jj);
        globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

        /*--- Search for the lowest global valIndex in this element. We
         send the element to the processor owning the range that includes
         the lowest global valIndex value. ---*/

        for (int kk = 0; kk < nodesPerElement; kk++) {
          jPoint = geometry->elem[ii]->GetNode(kk);
          unsigned long newID = geometry->nodes->GetGlobalIndex(jPoint);
          if (newID < globalIndex) globalIndex = newID;
        }

        /*--- Search for the processor that owns this point. If we are
         sorting the elements, we use the linear partitioning to find
         the rank, otherwise, we simply have the current rank load its
         own elements into the connectivity data structure. ---*/

        if (valSort) {
          iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);
        } else {
          iProcessor = rank;
        }

        /*--- Load connectivity into the buffer for sending ---*/

        if (nElemFlag[iProcessor] != ii) {

          nElemFlag[iProcessor] = ii;
          unsigned long nn = valIndex[iProcessor];
          unsigned long mm = haloIndex[iProcessor];

          /*--- Load the connectivity values. ---*/

          for (int kk = 0; kk < nodesPerElement; kk++) {
            iPoint = geometry->elem[ii]->GetNode(kk);
            connSend[nn] = geometry->nodes->GetGlobalIndex(iPoint); nn++;

            /*--- Check if this is a halo node. If so, flag this element
             as a halo cell. We will use this later to sort and remove
             any duplicates from the connectivity list. Note that just checking
             whether the point is a halo point is not enough, since we want to keep
             elements on one side of the send receive boundary. ---*/

            if (localHalo[iPoint]) haloSend[mm] = true;
          }

          /*--- Increment the valIndex by the message length ---*/

          valIndex[iProcessor]    += nodesPerElement;
          haloIndex[iProcessor]++;

        }
      }
    }
  }

  /*--- Free memory after loading up the send buffer. ---*/

  delete [] valIndex;
  delete [] haloIndex;

  /*--- Allocate the memory that we need for receiving the conn
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  auto connRecv = new unsigned long[nodesPerElement*nElemCum[size]]();

  auto haloRecv = new unsigned short[nElemCum[size]]();

#ifdef HAVE_MPI

  sendReq = new SU2_MPI::Request[2*nSends];
  recvReq = new SU2_MPI::Request[2*nRecvs];

  /*--- Launch the non-blocking recv's for the connectivity. ---*/

  unsigned long iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemCum[ii+1] > nElemCum[ii])) {
      int ll     = nodesPerElement*nElemCum[ii];
      int kk     = nElemCum[ii+1] - nElemCum[ii];
      int count  = nodesPerElement*kk;
      int source = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(connRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the connectivity. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemSend[ii+1] > nElemSend[ii])) {
      int ll = nodesPerElement*nElemSend[ii];
      int kk = nElemSend[ii+1] - nElemSend[ii];
      int count  = nodesPerElement*kk;
      int dest = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(connSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Repeat the process to communicate the halo flags. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemCum[ii+1] > nElemCum[ii])) {
      int ll     = nElemCum[ii];
      int kk     = nElemCum[ii+1] - nElemCum[ii];
      int count  = kk;
      int source = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(haloRecv[ll]), count, MPI_UNSIGNED_SHORT, source, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage+nRecvs]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the halo flags. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemSend[ii+1] > nElemSend[ii])) {
      int ll = nElemSend[ii];
      int kk = nElemSend[ii+1] - nElemSend[ii];
      int count  = kk;
      int dest   = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(haloSend[ll]), count, MPI_UNSIGNED_SHORT, dest, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage+nSends]));
      iMessage++;
    }
  }
#endif

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  int mm = nodesPerElement*nElemCum[rank];
  int ll = nodesPerElement*nElemSend[rank];
  int kk = nodesPerElement*nElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) connRecv[mm] = connSend[nn];

  mm = nElemCum[rank];
  ll = nElemSend[rank];
  kk = nElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) haloRecv[mm] = haloSend[nn];

  /*--- Wait for the non-blocking sends and recvs to complete. ---*/

#ifdef HAVE_MPI
  int number = 2*nSends;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, sendReq, &ind, &status);

  number = 2*nRecvs;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, recvReq, &ind, &status);

  delete [] sendReq;
  delete [] recvReq;
#endif

  /*--- Store the connectivity for this rank in the proper data
   structure before post-processing below. Note that we add 1 here
   to the connectivity for vizualization packages. First, allocate
   appropriate amount of memory for this section. ---*/

  if (nElemCum[size] > 0) connElem = new int[nodesPerElement*nElemCum[size]]();
  int count = 0; nElemTotal = 0;
  for (int ii = 0; ii < nElemCum[size]; ii++) {
    if (!haloRecv[ii]) {
      nElemTotal++;
      for (int jj = 0; jj < nodesPerElement; jj++) {
        connElem[count] = (int)connRecv[ii*nodesPerElement+jj] + 1;
        count++;
      }
    }
  }

  nElemPerType[typeMap.at(elemType)] = nElemTotal;

  /*--- Store the particular global element count in the class data,
   and set the class data pointer to the connectivity array. ---*/

  switch (elemType) {
    case TRIANGLE:
      delete [] connTriaPar;
      connTriaPar = connElem;
      break;
    case QUADRILATERAL:
      delete [] connQuadPar;
      connQuadPar = connElem;
      break;
    case TETRAHEDRON:
      delete [] connTetrPar;
      connTetrPar = connElem;
      break;
    case HEXAHEDRON:
      delete [] connHexaPar;
      connHexaPar = connElem;
      break;
    case PRISM:
      delete [] connPrisPar;
      connPrisPar = connElem;
      break;
    case PYRAMID:
      delete [] connPyraPar;
      connPyraPar = connElem;
      break;
    default:
      SU2_MPI::Error("Unrecognized element type", CURRENT_FUNCTION);
      break;
  }

  /*--- Free temporary memory from communications ---*/

  delete [] connSend;
  delete [] connRecv;
  delete [] haloSend;
  delete [] haloRecv;
  delete [] nElemFlag;

}
