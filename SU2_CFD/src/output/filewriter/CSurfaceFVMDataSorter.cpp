/*!
 * \file CSurfaceFVMDataSorter.cpp
 * \brief Datasorter for FVM surfaces.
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

#include "../../../include/output/filewriter/CSurfaceFVMDataSorter.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include <numeric>

CSurfaceFVMDataSorter::CSurfaceFVMDataSorter(CConfig *config, CGeometry *geometry, const CFVMDataSorter* valVolumeSorter) :
  CParallelDataSorter(config, valVolumeSorter->GetFieldNames()){

  nDim = geometry->GetnDim();

  volumeSorter = valVolumeSorter;

  connectivitySorted = false;

  nGlobalPointBeforeSort = geometry->GetGlobalNPointDomain();
  nLocalPointsBeforeSort  = geometry->GetnPointDomain();

  /*--- Create the linear partitioner --- */

  linearPartitioner.Initialize(nGlobalPointBeforeSort, 0);

}

void CSurfaceFVMDataSorter::SortOutputData() {

  unsigned long iProcessor;
  unsigned long iPoint, iElem;
  unsigned long globalIndex;

  int varsPerPoint = globalFieldCounter;
  int *localHalo = nullptr;
  int iNode, count;

#ifdef HAVE_MPI
  SU2_MPI::Request *sendReq, *recvReq;
  SU2_MPI::Status status;
  int ind;
#endif

  const unsigned long nElemLine = GetnElem(LINE);
  const unsigned long nElemTria = GetnElem(TRIANGLE);
  const unsigned long nElemQuad = GetnElem(QUADRILATERAL);

  /*--- Prepare to check and communicate the nodes that each proc has
   locally from the surface connectivity. ---*/

  int *valNElemSend = new int[size+1](); valNElemSend[0] = 0;
  int *nElemRecv = new int[size+1](); nElemRecv[0] = 0;
  int *nElemFlag = new int[size]();

  for (int ii=0; ii < size; ii++) {
    valNElemSend[ii] = 0;
    nElemRecv[ii] = 0;
    nElemFlag[ii]= -1;
  }
  valNElemSend[size] = 0; nElemRecv[size] = 0;

  /*--- Loop through our local line elements and check where each
   of the grid nodes resides based on global valIndex. ---*/

  for (int ii = 0; ii < (int)nElemLine; ii++) {
    for ( int jj = 0; jj < N_POINTS_LINE; jj++ ) {

      /*--- Get global valIndex. Note the -1 since it was 1-based for viz. ---*/

      iNode = ii*N_POINTS_LINE+jj;
      globalIndex = connLinePar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- If we have not visited this element yet, increment our
       number of elements that must be sent to a particular proc. ---*/

      if ((nElemFlag[iProcessor] != iNode)) {
        nElemFlag[iProcessor] = iNode;
        valNElemSend[iProcessor+1]++;
      }

    }
  }

  /*--- Reset out flags and then loop through our local triangle surface
   elements performing the same check for where each grid node resides. ---*/

  for (int ii=0; ii < size; ii++) nElemFlag[ii]= -1;

  for (int ii = 0; ii < (int)nElemTria; ii++) {
    for ( int jj = 0; jj < N_POINTS_TRIANGLE; jj++ ) {

      /*--- Get global valIndex. Note the -1 since it was 1-based for viz. ---*/

      iNode = ii*N_POINTS_TRIANGLE + jj;
      globalIndex = connTriaPar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- If we have not visited this element yet, increment our
       number of elements that must be sent to a particular proc. ---*/

      if ((nElemFlag[iProcessor] != iNode)) {
        nElemFlag[iProcessor] = iNode;
        valNElemSend[iProcessor+1]++;
      }

    }
  }

  /*--- Reset out flags and then loop through our local quad surface
   elements performing the same check for where each grid node resides. ---*/

  for (int ii=0; ii < size; ii++) nElemFlag[ii]= -1;

  for (int ii = 0; ii < (int)nElemQuad; ii++) {
    for ( int jj = 0; jj < N_POINTS_QUADRILATERAL; jj++ ) {

      /*--- Get global valIndex. Note the -1 since it was 1-based for viz. ---*/

      iNode = ii*N_POINTS_QUADRILATERAL+jj;
      globalIndex = connQuadPar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- If we have not visited this element yet, increment our
       number of elements that must be sent to a particular proc. ---*/

      if ((nElemFlag[iProcessor] != iNode)) {
        nElemFlag[iProcessor] = iNode;
        valNElemSend[iProcessor+1]++;
      }

    }
  }

  /*--- Communicate the number of nodes to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many nodes it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(valNElemSend[1]), 1, MPI_INT,
                    &(nElemRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (int ii=0; ii < size; ii++) nElemFlag[ii] = -1;

  for (int ii = 0; ii < size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > 0)) nSends++;
    if ((ii != rank) && (nElemRecv[ii+1] > 0)) nRecvs++;

    valNElemSend[ii+1] += valNElemSend[ii];
    nElemRecv[ii+1] += nElemRecv[ii];
  }

  /*--- Allocate arrays for sending the global ID. ---*/

  auto *idSend = new unsigned long[valNElemSend[size]]();

  /*--- Create an valIndex variable to keep track of our valIndex
   positions as we load up the send buffer. ---*/

  auto *idIndex = new unsigned long[size]();
  for (int ii=0; ii < size; ii++) idIndex[ii] = valNElemSend[ii];

  /*--- Now loop back through the local connectivities for the surface
   elements and load up the global IDs for sending to their home proc. ---*/

  for (int ii = 0; ii < (int)nElemLine; ii++) {
    for ( int jj = 0; jj < N_POINTS_LINE; jj++ ) {

      /*--- Get global valIndex. Note the -1 since it was 1-based for viz. ---*/

      iNode = ii*N_POINTS_LINE+jj;
      globalIndex = connLinePar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- Load global ID into the buffer for sending ---*/

      if (nElemFlag[iProcessor] != iNode) {

        nElemFlag[iProcessor] = iNode;
        unsigned long nn = idIndex[iProcessor];

        /*--- Load the connectivity values. ---*/

        idSend[nn] = globalIndex; nn++;

        /*--- Increment the valIndex by the message length ---*/

        idIndex[iProcessor]++;

      }

    }
  }

  for (int ii=0; ii < size; ii++) nElemFlag[ii]= -1;

  for (int ii = 0; ii < (int)nElemTria; ii++) {
    for ( int jj = 0; jj < N_POINTS_TRIANGLE; jj++ ) {

      /*--- Get global valIndex. Note the -1 since it was 1-based for viz. ---*/

      iNode = ii*N_POINTS_TRIANGLE + jj;
      globalIndex = connTriaPar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- Load global ID into the buffer for sending ---*/

      if (nElemFlag[iProcessor] != iNode) {

        nElemFlag[iProcessor] = iNode;
        unsigned long nn = idIndex[iProcessor];

        /*--- Load the connectivity values. ---*/

        idSend[nn] = globalIndex; nn++;

        /*--- Increment the valIndex by the message length ---*/

        idIndex[iProcessor]++;

      }

    }
  }

  for (int ii=0; ii < size; ii++) nElemFlag[ii]= -1;

  for (int ii = 0; ii < (int)nElemQuad; ii++) {
    for ( int jj = 0; jj < N_POINTS_QUADRILATERAL; jj++ ) {

      /*--- Get global valIndex. Note the -1 since it was 1-based for viz. ---*/

      iNode = ii*N_POINTS_QUADRILATERAL+jj;
      globalIndex = connQuadPar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- Load global ID into the buffer for sending ---*/

      if (nElemFlag[iProcessor] != iNode) {

        nElemFlag[iProcessor] = iNode;
        unsigned long nn = idIndex[iProcessor];

        /*--- Load the connectivity values. ---*/

        idSend[nn] = globalIndex; nn++;

        /*--- Increment the valIndex by the message length ---*/

        idIndex[iProcessor]++;

      }

    }
  }

  /*--- Allocate the memory that we need for receiving the global IDs
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  auto *idRecv = new unsigned long[nElemRecv[size]]();

#ifdef HAVE_MPI
  /*--- We need double the number of messages to send both the conn.
   and the flags for the halo cells. ---*/

  sendReq = new SU2_MPI::Request[nSends];
  recvReq = new SU2_MPI::Request[nRecvs];

  /*--- Launch the non-blocking recv's for the global IDs. ---*/

  unsigned long iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
      int count  = kk;
      int source = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(idRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the global IDs. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
      int count  = kk;
      int dest = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(idSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage]));
      iMessage++;
    }
  }
#endif

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  int mm = nElemRecv[rank];
  int ll = valNElemSend[rank];
  int kk = valNElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) idRecv[mm] = idSend[nn];

  /*--- Wait for the non-blocking sends and recvs to complete. ---*/

#ifdef HAVE_MPI
  int number = nSends;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, sendReq, &ind, &status);

  number = nRecvs;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, recvReq, &ind, &status);

  delete [] sendReq;
  delete [] recvReq;
#endif

  /*--------------------------------------------------------------------------*/
  /*--- Step 2: Each proc now knows which is its local grid nodes from     ---*/
  /*---         the entire volume solution are part of the surface. We     ---*/
  /*---         now apply a mask to extract just those points on the       ---*/
  /*---         surface. We also need to perform a renumbering so that     ---*/
  /*---         the surface data (nodes and connectivity) have their       ---*/
  /*---         own global numbering. This is important for writing        ---*/
  /*---         output files in a later routine.                           ---*/
  /*--------------------------------------------------------------------------*/

  /*--- Create a local data structure that acts as a mask to extract the
   set of points within the local set that are on the surface. ---*/

  int *surfPoint = new int[volumeSorter->GetnPoints()];
  for (iPoint = 0; iPoint < volumeSorter->GetnPoints(); iPoint++) surfPoint[iPoint] = -1;

  for (int ii = 0; ii < nElemRecv[size]; ii++) {
    surfPoint[(int)idRecv[ii] - volumeSorter->GetNodeBegin(rank)] = (int)idRecv[ii];
  }

  /*--- First, add up the number of surface points I have on my rank. ---*/

  nPoints = 0;
  renumber2Global.clear();

  for (iPoint = 0; iPoint < volumeSorter->GetnPoints(); iPoint++) {
    if (surfPoint[iPoint] != -1) {

      /*--- Save the global valIndex values for CSV output. ---*/

      renumber2Global[nPoints] = surfPoint[iPoint];

      /*--- Increment total number of surface points found locally. ---*/

      nPoints++;

    }
  }

  /*--- Communicate this number of local surface points to all other
   processors so that it can be used to create offsets for the new
   global numbering for the surface points. ---*/

  nPointSend[0] = 0;
  nPointRecv[0] = 0;

  for (int ii=1; ii < size+1; ii++) nPointSend[ii]= (int)nPoints;

  SU2_MPI::Alltoall(&(nPointSend[1]), 1, MPI_INT,
                    &(nPointRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Go to cumulative storage format to compute the offsets. ---*/

  for (int ii = 0; ii < size; ii++) {
    nPointSend[ii+1] += nPointSend[ii];
    nPointRecv[ii+1] += nPointRecv[ii];
  }

  /*--- Now that we know the number of local surface points that we have,
   we can allocate the new data structure to hold these points alone. Here,
   we also copy the data for those points from our volume data structure. ---*/

  delete [] dataBuffer;
  dataBuffer = new passivedouble[nPoints*varsPerPoint];

  for (int jj = 0; jj < varsPerPoint; jj++) {
    count = 0;
    for (int ii = 0; ii < (int)volumeSorter->GetnPoints(); ii++) {
      if (surfPoint[ii] !=-1) {
        dataBuffer[count*varsPerPoint + jj] = volumeSorter->GetData(jj,ii);
        count++;
      }
    }
  }
  /*--- Reduce the total number of surf points we have. This will be
   needed for writing the surface solution files later. ---*/

  SU2_MPI::Allreduce(&nPoints, &nPointsGlobal, 1,
                     MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  /*--- Now that we know every proc's global offset for the number of
   surface points, we can create the new global numbering. Here, we
   create a new mapping using two arrays, which will need to be
   communicated. We use our mask again here.  ---*/

  auto *globalP = new unsigned long[nPoints]();
  auto *renumbP = new unsigned long[nPoints]();

  count = 0;
  for (iPoint = 0; iPoint < volumeSorter->GetnPoints(); iPoint++) {
    if (surfPoint[iPoint] != -1) {
      globalP[count] = surfPoint[iPoint];
      renumbP[count] = count + nPointRecv[rank];
      count++;
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Step 3: Communicate the arrays with the new global surface point   ---*/
  /*---         numbering to the procs that hold the connectivity for      ---*/
  /*---         each element. This will be done in two phases. First,      ---*/
  /*---         we send the arrays around to the other procs based on      ---*/
  /*---         the linear partitioning for the elems. This gets us        ---*/
  /*---         most of the way there, however, due to the type of         ---*/
  /*---         linear partitioning for the elements, there may exist      ---*/
  /*---         elements that have nodes outside of the linear part.       ---*/
  /*---         bounds. This is because the elems are distributed based    ---*/
  /*---         on the node with the smallest global ID.                   ---*/
  /*--------------------------------------------------------------------------*/

  /*--- Reset our flags and counters ---*/

  for (int ii=0; ii < size; ii++) {
    valNElemSend[ii] = 0;
    nElemRecv[ii] = 0;
    nElemFlag[ii]= -1;
  }
  valNElemSend[size] = 0; nElemRecv[size] = 0;

  /*--- Loop through my local surface nodes, find which proc the global
   value lives on, then communicate the global ID and remumbered value. ---*/

  for (int ii = 0; ii < (int)nPoints; ii++) {

    globalIndex = globalP[ii];

    /*--- Search for the processor that owns this point ---*/

    iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

    /*--- If we have not visited this element yet, increment our
     number of elements that must be sent to a particular proc. ---*/

    if ((nElemFlag[iProcessor] != ii)) {
      nElemFlag[iProcessor] = ii;
      valNElemSend[iProcessor+1]++;
    }

  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(valNElemSend[1]), 1, MPI_INT,
                    &(nElemRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  nSends = 0; nRecvs = 0;
  for (int ii=0; ii < size; ii++) nElemFlag[ii] = -1;

  for (int ii = 0; ii < size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > 0)) nSends++;
    if ((ii != rank) && (nElemRecv[ii+1] > 0)) nRecvs++;

    valNElemSend[ii+1] += valNElemSend[ii];
    nElemRecv[ii+1] += nElemRecv[ii];
  }

  /*--- Allocate memory to hold the globals that we are
   sending. ---*/

  auto globalSend = new unsigned long[valNElemSend[size]]();

  /*--- Allocate memory to hold the renumbering that we are
   sending. ---*/

  auto renumbSend = new unsigned long[valNElemSend[size]]();

  /*--- Create an valIndex variable to keep track of our valIndex
   position as we load up the send buffer. ---*/

  auto *valIndex = new unsigned long[size]();
  for (int ii=0; ii < size; ii++) valIndex[ii] = valNElemSend[ii];

  /*--- Loop back through and load up the buffers for the global IDs
   and their new renumbering values. ---*/

  for (int ii = 0; ii < (int)nPoints; ii++) {

    globalIndex = globalP[ii];

    /*--- Search for the processor that owns this point ---*/

    iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

    if (nElemFlag[iProcessor] != ii) {

      nElemFlag[iProcessor] = ii;
      unsigned long nn = valIndex[iProcessor];

      globalSend[nn] = globalIndex;
      renumbSend[nn] = renumbP[ii];

      /*--- Increment the valIndex by the message length ---*/

      valIndex[iProcessor]++;

    }
  }

  /*--- Free memory after loading up the send buffer. ---*/

  delete [] valIndex;

  /*--- Allocate the memory that we need for receiving the
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  auto globalRecv = new unsigned long[nElemRecv[size]]();
  auto renumbRecv = new unsigned long[nElemRecv[size]]();

#ifdef HAVE_MPI
  /*--- We need double the number of messages to send both the conn.
   and the flags for the halo cells. ---*/

  sendReq = new SU2_MPI::Request[2*nSends];
  recvReq = new SU2_MPI::Request[2*nRecvs];

  /*--- Launch the non-blocking recv's for the global ID. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
      int count  = kk;
      int source = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(globalRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the global ID. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
      int count  = kk;
      int dest = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(globalSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking recv's for the renumbered ID. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
      int count  = kk;
      int source = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(renumbRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage+nRecvs]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the renumbered ID. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
      int count  = kk;
      int dest = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(renumbSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage+nSends]));
      iMessage++;
    }
  }

#endif

  /*--- Load our own procs data into the buffers directly. ---*/

  mm = nElemRecv[rank];
  ll = valNElemSend[rank];
  kk = valNElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) globalRecv[mm] = globalSend[nn];

  mm = nElemRecv[rank];
  ll = valNElemSend[rank];
  kk = valNElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) renumbRecv[mm] = renumbSend[nn];

  /*--- Wait for the non-blocking sends and recvs to complete. ---*/

#ifdef HAVE_MPI
  number = 2*nSends;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, sendReq, &ind, &status);

  number = 2*nRecvs;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, recvReq, &ind, &status);

  delete [] sendReq;
  delete [] recvReq;
#endif

  /*-- Now update my local connectivitiy for the surface with the new
   numbering. Create a new mapping for global -> renumber for nodes. Note
   the adding of 1 back in here for the eventual viz. purposes. ---*/

  map<unsigned long,unsigned long> global2Renumber;
  for (int ii = 0; ii < nElemRecv[size]; ii++) {
    global2Renumber[globalRecv[ii]] = renumbRecv[ii] + 1;
  }


  /*--- The final step is one last pass over all elements to check
   for points outside of the linear partitions of the elements. Again,
   note that elems were distributed based on their smallest global ID,
   so some nodes of the elem may have global IDs lying outside of the
   linear partitioning. We need to recover the mapping for these
   outliers. We loop over all local surface elements to find these. ---*/

  vector<unsigned long>::iterator it;
  vector<unsigned long> outliers;

  for (int ii = 0; ii < (int)nElemLine; ii++) {
    for ( int jj = 0; jj < N_POINTS_LINE; jj++ ) {

      iNode = ii*N_POINTS_LINE+jj;
      globalIndex = connLinePar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- Store the global ID if it is outside our own linear partition. ---*/

      if ((iProcessor != (unsigned long)rank)) {
        outliers.push_back(globalIndex);
      }

    }
  }

  for (int ii=0; ii < size; ii++) nElemFlag[ii]= -1;

  for (int ii = 0; ii < (int)nElemTria; ii++) {
    for ( int jj = 0; jj < N_POINTS_TRIANGLE; jj++ ) {

      iNode = ii*N_POINTS_TRIANGLE + jj;
      globalIndex = connTriaPar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- Store the global ID if it is outside our own linear partition. ---*/

      if ((iProcessor != (unsigned long)rank)) {
        outliers.push_back(globalIndex);
      }

    }
  }

  for (int ii=0; ii < size; ii++) nElemFlag[ii]= -1;

  for (int ii = 0; ii < (int)nElemQuad; ii++) {
    for ( int jj = 0; jj < N_POINTS_QUADRILATERAL; jj++ ) {

      iNode = ii*N_POINTS_QUADRILATERAL+jj;
      globalIndex = connQuadPar[iNode]-1;

      /*--- Search for the processor that owns this point ---*/

      iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

      /*--- Store the global ID if it is outside our own linear partition. ---*/

      if ((iProcessor != (unsigned long)rank)) {
        outliers.push_back(globalIndex);
      }

    }
  }

  /*--- Create a unique list of global IDs that fall outside of our procs
   linear partition. ---*/

  sort(outliers.begin(), outliers.end());
  it = unique(outliers.begin(), outliers.end());
  outliers.resize(it - outliers.begin());

  /*--- Now loop over the outliers and communicate to those procs that
   hold the new numbering for our outlier points. We need to ask for the
   new numbering from these procs. ---*/

  for (int ii=0; ii < size; ii++) {
    valNElemSend[ii] = 0;
    nElemRecv[ii] = 0;
    nElemFlag[ii]= -1;
  }
  valNElemSend[size] = 0; nElemRecv[size] = 0;

  for (int ii = 0; ii < (int)outliers.size(); ii++) {

    globalIndex = outliers[ii];

    /*--- Search for the processor that owns this point ---*/

    iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

    /*--- If we have not visited this element yet, increment our
     number of elements that must be sent to a particular proc. ---*/

    if ((nElemFlag[iProcessor] != ii)) {
      nElemFlag[iProcessor] = ii;
      valNElemSend[iProcessor+1]++;
    }

  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(valNElemSend[1]), 1, MPI_INT,
                    &(nElemRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  nSends = 0; nRecvs = 0;
  for (int ii=0; ii < size; ii++) nElemFlag[ii] = -1;

  for (int ii = 0; ii < size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > 0)) nSends++;
    if ((ii != rank) && (nElemRecv[ii+1] > 0)) nRecvs++;

    valNElemSend[ii+1] += valNElemSend[ii];
    nElemRecv[ii+1] += nElemRecv[ii];
  }

  delete [] idSend;
  idSend = new unsigned long[valNElemSend[size]];
  for (int ii = 0; ii < valNElemSend[size]; ii++)
    idSend[ii] = 0;

  /*--- Reset our valIndex variable for reuse. ---*/

  for (int ii=0; ii < size; ii++) idIndex[ii] = valNElemSend[ii];

  /*--- Loop over the outliers again and load up the global IDs. ---*/

  for (int ii = 0; ii < (int)outliers.size(); ii++) {

    globalIndex = outliers[ii];

    /*--- Search for the processor that owns this point ---*/

    iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

    /*--- If we have not visited this element yet, increment our
     number of elements that must be sent to a particular proc. ---*/

    if ((nElemFlag[iProcessor] != ii)) {

      nElemFlag[iProcessor] = ii;
      unsigned long nn = idIndex[iProcessor];

      /*--- Load the global ID values. ---*/

      idSend[nn] = globalIndex; nn++;

      /*--- Increment the valIndex by the message length ---*/

      idIndex[iProcessor]++;

    }
  }

  /*--- Allocate the memory that we need for receiving the
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  delete [] idRecv;
  idRecv = new unsigned long[nElemRecv[size]]();

#ifdef HAVE_MPI
  /*--- We need double the number of messages to send both the conn.
   and the flags for the halo cells. ---*/

  sendReq = new SU2_MPI::Request[nSends];
  recvReq = new SU2_MPI::Request[nRecvs];

  /*--- Launch the non-blocking recv's for the connectivity. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
      int count  = kk;
      int source = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(idRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the connectivity. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
      int count  = kk;
      int dest = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(idSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage]));
      iMessage++;
    }
  }
#endif

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  mm = nElemRecv[rank];
  ll = valNElemSend[rank];
  kk = valNElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) idRecv[mm] = idSend[nn];

  /*--- Wait for the non-blocking sends and recvs to complete. ---*/

#ifdef HAVE_MPI
  number = nSends;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, sendReq, &ind, &status);

  number = nRecvs;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, recvReq, &ind, &status);

  delete [] sendReq;
  delete [] recvReq;
#endif

  /*--- The procs holding the outlier grid nodes now have the global IDs
   that they need to have their renumbering shared. ---*/

  for (int ii = 0; ii < nElemRecv[size]; ii++) {
    for (iPoint = 0; iPoint < nPoints; iPoint++) {
      if (idRecv[ii] == globalP[iPoint]) {
        idRecv[ii] = renumbP[iPoint];
      }
    }
  }

  /*--- Now simply reverse the last communication to give the renumbered IDs
   back to the owner of the outlier points. Note everything is flipped. ---*/

#ifdef HAVE_MPI
  /*--- We need double the number of messages to send both the conn.
   and the flags for the halo cells. ---*/

  sendReq = new SU2_MPI::Request[nRecvs];
  recvReq = new SU2_MPI::Request[nSends];

  /*--- Launch the non-blocking sends of the connectivity. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
      int count  = kk;
      int dest = ii;
      int tag    = ii + 1;
      SU2_MPI::Irecv(&(idSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                     SU2_MPI::GetComm(), &(recvReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking recv's for the connectivity. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
      int count  = kk;
      int source = ii;
      int tag    = rank + 1;
      SU2_MPI::Isend(&(idRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                     SU2_MPI::GetComm(), &(sendReq[iMessage]));
      iMessage++;
    }
  }
#endif

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  mm = valNElemSend[rank];
  ll = nElemRecv[rank];
  kk = nElemRecv[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) idSend[mm] = idRecv[nn];

  /*--- Wait for the non-blocking sends and recvs to complete. ---*/

#ifdef HAVE_MPI
  number = nRecvs;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, sendReq, &ind, &status);

  number = nSends;
  for (int ii = 0; ii < number; ii++)
    SU2_MPI::Waitany(number, recvReq, &ind, &status);

  delete [] sendReq;
  delete [] recvReq;
#endif

  /*--- Add the renumbering for the outliers to the map from before carrying
   the global -> renumber transformation. Note that by construction,
   valNElemSend[ii] == outliers.size(). We also add in the 1 for viz. here. ---*/

  for (int ii = 0; ii < valNElemSend[size]; ii++) {
    global2Renumber[outliers[ii]] = idSend[ii] + 1;
  }

  /*--- We can now overwrite the local connectivity for our surface elems
   using our completed map with the new global renumbering. Whew!! Note
   the -1 when accessing the conn from the map. ---*/

  for (iElem = 0; iElem < nElemLine; iElem++) {
    iNode = (int)iElem*N_POINTS_LINE;
    connLinePar[iNode+0] = (int)global2Renumber[connLinePar[iNode+0]-1];
    connLinePar[iNode+1] = (int)global2Renumber[connLinePar[iNode+1]-1];
  }

  for (iElem = 0; iElem < nElemTria; iElem++) {
    iNode = (int)iElem*N_POINTS_TRIANGLE;
    connTriaPar[iNode+0] = (int)global2Renumber[connTriaPar[iNode+0]-1];
    connTriaPar[iNode+1] = (int)global2Renumber[connTriaPar[iNode+1]-1];
    connTriaPar[iNode+2] = (int)global2Renumber[connTriaPar[iNode+2]-1];
  }

  for (iElem = 0; iElem < nElemQuad; iElem++) {
    iNode = (int)iElem*N_POINTS_QUADRILATERAL;
    connQuadPar[iNode+0] = (int)global2Renumber[connQuadPar[iNode+0]-1];
    connQuadPar[iNode+1] = (int)global2Renumber[connQuadPar[iNode+1]-1];
    connQuadPar[iNode+2] = (int)global2Renumber[connQuadPar[iNode+2]-1];
    connQuadPar[iNode+3] = (int)global2Renumber[connQuadPar[iNode+3]-1];
  }

  /*--- Free temporary memory ---*/

  delete [] idIndex;
  delete [] surfPoint;
  delete [] globalP;
  delete [] renumbP;

  delete [] idSend;
  delete [] idRecv;
  delete [] globalSend;
  delete [] globalRecv;
  delete [] renumbSend;
  delete [] renumbRecv;
  delete [] nElemRecv;
  delete [] valNElemSend;
  delete [] nElemFlag;
  delete [] localHalo;

}

void CSurfaceFVMDataSorter::SortConnectivity(CConfig *config, CGeometry *geometry, bool valSort) {

  std::vector<string> markerList;

  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++){
    if (config->GetMarkerAllPlotting(iMarker) == YES) {
      markerList.push_back(config->GetMarkerAllTagBound(iMarker));
    }
  }

  /*--- Call the sort connectivity routine ---*/

  SortConnectivity(config, geometry, markerList);

}

void CSurfaceFVMDataSorter::SortConnectivity(CConfig *config, CGeometry *geometry, const vector<string> &markerList) {

  /*--- Sort connectivity for each type of element (excluding halos). Note
   In these routines, we sort the connectivity into a linear partitioning
   across all processors based on the global index of the grid nodes. ---*/

  /*--- Sort volumetric grid connectivity. ---*/

  nElemPerType.fill(0);

  SortSurfaceConnectivity(config, geometry, LINE         , markerList);
  SortSurfaceConnectivity(config, geometry, TRIANGLE     , markerList);
  SortSurfaceConnectivity(config, geometry, QUADRILATERAL, markerList);

  SetTotalElements();

  connectivitySorted = true;

}

void CSurfaceFVMDataSorter::SortSurfaceConnectivity(CConfig *config, CGeometry *geometry, unsigned short elemType,
                                                    const vector<string> &markerList) {

  unsigned long iProcessor;
  unsigned short nodesPerElement;
  unsigned long iPoint, jPoint;
  unsigned long nElemTotal = 0, globalIndex;

  unsigned long iMarker;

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
    case LINE:
      nodesPerElement = N_POINTS_LINE;
      break;
    case TRIANGLE:
      nodesPerElement = N_POINTS_TRIANGLE;
      break;
    case QUADRILATERAL:
      nodesPerElement = N_POINTS_QUADRILATERAL;
      break;
    default:
      SU2_MPI::Error("Unrecognized element type", CURRENT_FUNCTION);
      nodesPerElement = 0;
      break;
  }

  /*--- We start with the connectivity distributed across all procs with
   no particular ordering assumed. We need to loop through our local partition
   and decide how many elements we must send to each other rank in order to
   have all elements sorted according to a linear partitioning of the grid
   nodes, i.e., rank 0 holds the first nPoint()/nProcessors nodes.
   First, initialize a counter and flag. ---*/

  int *valNElemSend = new int[size+1]; valNElemSend[0] = 0;
  int *nElemRecv = new int[size+1]; nElemRecv[0] = 0;
  int *nElemFlag = new int[size];

  for (int ii=0; ii < size; ii++) {
    valNElemSend[ii] = 0;
    nElemRecv[ii] = 0;
    nElemFlag[ii]= -1;
  }
  valNElemSend[size] = 0; nElemRecv[size] = 0;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {

    string markerTag = config->GetMarkerAllTagBound(iMarker);

    auto it = std::find(markerList.begin(), markerList.end(), markerTag);

    if (it != markerList.end()) {

      for (int ii = 0; ii < (int)geometry->GetnElemBound(iMarker); ii++) {

        if (geometry->bound[iMarker][ii]->GetVTKType() == elemType) {
          for ( int jj = 0; jj < nodesPerElement; jj++ ) {

            /*--- Get the valIndex of the current point. ---*/

            iPoint = geometry->bound[iMarker][ii]->GetNode(jj);
            globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

            /*--- Search for the lowest global valIndex in this element. We
             send the element to the processor owning the range that includes
             the lowest global valIndex value. ---*/

            for (int kk = 0; kk < nodesPerElement; kk++) {
              jPoint = geometry->bound[iMarker][ii]->GetNode(kk);
              unsigned long newID = geometry->nodes->GetGlobalIndex(jPoint);
              if (newID < globalIndex) globalIndex = newID;
            }

            /*--- Search for the processor that owns this point ---*/

            iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

            /*--- If we have not visited this element yet, increment our
             number of elements that must be sent to a particular proc. ---*/

            if ((nElemFlag[iProcessor] != ii)) {
              nElemFlag[iProcessor] = ii;
              valNElemSend[iProcessor+1]++;
            }

          }
        }
      }
    }
  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(valNElemSend[1]), 1, MPI_INT,
                    &(nElemRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (int ii=0; ii < size; ii++) nElemFlag[ii] = -1;

  for (int ii = 0; ii < size; ii++) {
    if ((ii != rank) && (valNElemSend[ii+1] > 0)) nSends++;
    if ((ii != rank) && (nElemRecv[ii+1] > 0)) nRecvs++;

    valNElemSend[ii+1] += valNElemSend[ii];
    nElemRecv[ii+1] += nElemRecv[ii];
  }

  /*--- Allocate memory to hold the connectivity that we are
   sending. ---*/

  auto connSend = new unsigned long[nodesPerElement*valNElemSend[size]] ();

  /*--- Allocate arrays for storing halo flags. ---*/

  auto haloSend = new unsigned short[valNElemSend[size]] ();

  /*--- Create an valIndex variable to keep track of our valIndex
   position as we load up the send buffer. ---*/

  auto *valIndex = new unsigned long[size];
  for (int ii=0; ii < size; ii++) valIndex[ii] = nodesPerElement*valNElemSend[ii];

  auto *haloIndex = new unsigned long[size];
  for (int ii=0; ii < size; ii++) haloIndex[ii] = valNElemSend[ii];

  /*--- Loop through our elements and load the elems and their
   additional data that we will send to the other procs. ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {

    string markerTag = config->GetMarkerAllTagBound(iMarker);

    auto it = std::find(markerList.begin(), markerList.end(), markerTag);

    if (it != markerList.end()) {

      for (int ii = 0; ii < (int)geometry->GetnElemBound(iMarker); ii++) {

        if (geometry->bound[iMarker][ii]->GetVTKType() == elemType) {
          for ( int jj = 0; jj < nodesPerElement; jj++ ) {

            /*--- Get the valIndex of the current point. ---*/

            iPoint = geometry->bound[iMarker][ii]->GetNode(jj);
            globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

            /*--- Search for the lowest global valIndex in this element. We
             send the element to the processor owning the range that includes
             the lowest global valIndex value. ---*/

            for (int kk = 0; kk < nodesPerElement; kk++) {
              jPoint = geometry->bound[iMarker][ii]->GetNode(kk);
              unsigned long newID = geometry->nodes->GetGlobalIndex(jPoint);
              if (newID < globalIndex) globalIndex = newID;
            }

            /*--- Search for the processor that owns this point ---*/

            iProcessor = linearPartitioner.GetRankContainingIndex(globalIndex);

            /*--- Load connectivity into the buffer for sending ---*/

            if (nElemFlag[iProcessor] != ii) {

              nElemFlag[iProcessor] = ii;
              unsigned long nn = valIndex[iProcessor];
              unsigned long mm = haloIndex[iProcessor];

              /*--- Load the connectivity values. ---*/

              for (int kk = 0; kk < nodesPerElement; kk++) {
                iPoint = geometry->bound[iMarker][ii]->GetNode(kk);
                connSend[nn] = geometry->nodes->GetGlobalIndex(iPoint); nn++;

                /*--- Check if this is a halo node. If so, flag this element
                 as a halo cell. We will use this later to sort and remove
                 any duplicates from the connectivity list. ---*/

                if (volumeSorter->GetHalo(iPoint)) haloSend[mm] = true;

              }

              /*--- Increment the valIndex by the message length ---*/

              valIndex[iProcessor]    += nodesPerElement;
              haloIndex[iProcessor]++;

            }
          }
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

  auto connRecv = new unsigned long[nodesPerElement*nElemRecv[size]] ();

  auto haloRecv = new unsigned short[nElemRecv[size]] ();

#ifdef HAVE_MPI
  /*--- We need double the number of messages to send both the conn.
   and the flags for the halo cells. ---*/

  sendReq = new SU2_MPI::Request[2*nSends];
  recvReq = new SU2_MPI::Request[2*nRecvs];

  /*--- Launch the non-blocking recv's for the connectivity. ---*/

  unsigned long iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nodesPerElement*nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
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
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = nodesPerElement*valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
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
    if ((ii != rank) && (nElemRecv[ii+1] > nElemRecv[ii])) {
      int ll     = nElemRecv[ii];
      int kk     = nElemRecv[ii+1] - nElemRecv[ii];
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
    if ((ii != rank) && (valNElemSend[ii+1] > valNElemSend[ii])) {
      int ll = valNElemSend[ii];
      int kk = valNElemSend[ii+1] - valNElemSend[ii];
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

  int mm = nodesPerElement*nElemRecv[rank];
  int ll = nodesPerElement*valNElemSend[rank];
  int kk = nodesPerElement*valNElemSend[rank+1];

  for (int nn=ll; nn<kk; nn++, mm++) connRecv[mm] = connSend[nn];

  mm = nElemRecv[rank];
  ll = valNElemSend[rank];
  kk = valNElemSend[rank+1];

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

  if (nElemRecv[size] > 0) connElem = new int[nodesPerElement*nElemRecv[size]];
  int count = 0; nElemTotal = 0;
  for (int ii = 0; ii < nElemRecv[size]; ii++) {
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
    case LINE:
      delete [] connLinePar;
      connLinePar = connElem;
      break;
    case TRIANGLE:
      delete [] connTriaPar;
      connTriaPar = connElem;
      break;
    case QUADRILATERAL:
      delete [] connQuadPar;
      connQuadPar = connElem;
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
  delete [] nElemRecv;
  delete [] valNElemSend;
  delete [] nElemFlag;

}
