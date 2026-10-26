/*!
 * \file CParallelDataSorter.cpp
 * \brief Datasorter base class.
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

#include "../../../include/output/filewriter/CParallelDataSorter.hpp"
#include <cassert>
#include <numeric>

CParallelDataSorter::CParallelDataSorter(CConfig *config, const vector<string> &valFieldNames) :
  rank(SU2_MPI::GetRank()),
  size(SU2_MPI::GetSize()),
  fieldNames(valFieldNames),
  requiredFieldNames(valFieldNames) {

  globalFieldCounter = fieldNames.size();

  connLinePar = nullptr;
  connHexaPar = nullptr;
  connPrisPar = nullptr;
  connQuadPar = nullptr;
  connTetrPar = nullptr;
  connTriaPar = nullptr;
  connPyraPar = nullptr;

  index        = nullptr;
  connSend     = nullptr;
  dataBuffer   = nullptr;
  idSend       = nullptr;
  nSends = 0;
  nRecvs = 0;

  nLocalPointsBeforeSort  = 0;
  nGlobalPointBeforeSort = 0;

  nPointSend = new int[size+1]();
  nPointRecv = new int[size+1]();
  nElemSend  = new int[size+1]();
  nElemCum  = new int[size+1]();
  nElemConnSend = new unsigned long[size+1]();
  nElemConnCum = new unsigned long[size+1]();

  nElemPerType.fill(0);
  nElemPerTypeGlobal.fill(0);

}

CParallelDataSorter::~CParallelDataSorter(){

  delete [] nPointSend;
  delete [] nPointRecv;
  delete [] nElemSend;
  delete [] nElemCum;
  delete [] nElemConnSend;
  delete [] nElemConnCum;

  /*--- Deallocate memory for connectivity data on each processor. ---*/

  delete [] connLinePar;
  delete [] connTriaPar;
  delete [] connQuadPar;
  delete [] connTetrPar;
  delete [] connHexaPar;
  delete [] connPrisPar;
  delete [] connPyraPar;

  delete [] connSend;
  delete [] dataBuffer;
  delete [] index;
  delete [] idSend;

}

void CParallelDataSorter::SortOutputData() {

  const size_t varsPerPoint = globalFieldCounter;

  /*--- Allocate the memory that we need for receiving the conn
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  vector<unsigned long> idRecv(nPointRecv[size], 0);

#ifdef HAVE_MPI
  /*--- NOTE: This function calls MPI routines directly, instead of via SU2_MPI::,
   * because it communicates passivedoubles and not AD types. This avoids some
   * creative C++ to communicate AD types and then convert to passive. ---*/

  /*--- The data of each point is sent as one element of a contiguous datatype, so that the MPI counts are numbers
   of points and do not overflow when a rank sends or receives more than INT_MAX values. ---*/

  MPI_Datatype pointType;
  MPI_Type_contiguous(globalFieldCounter, MPI_DOUBLE, &pointType);
  MPI_Type_commit(&pointType);

  /*--- We need double the number of messages to send both the conn. and the global IDs. ---*/

  auto sendReq = new MPI_Request[2*nSends];
  auto recvReq = new MPI_Request[2*nRecvs];

  unsigned long iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nPointRecv[ii+1] > nPointRecv[ii])) {
      size_t ll  = varsPerPoint*nPointRecv[ii];
      int count  = nPointRecv[ii+1] - nPointRecv[ii];
      int source = ii;
      int tag    = ii + 1;
      MPI_Irecv(&(dataBuffer[ll]), count, pointType, source, tag,
                SU2_MPI::GetComm(), &(recvReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the connectivity. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nPointSend[ii+1] > nPointSend[ii])) {
      size_t ll  = varsPerPoint*nPointSend[ii];
      int count  = nPointSend[ii+1] - nPointSend[ii];
      int dest   = ii;
      int tag    = rank + 1;
      MPI_Isend(&(connSend[ll]), count, pointType, dest, tag,
                SU2_MPI::GetComm(), &(sendReq[iMessage]));
      iMessage++;
    }
  }

  /*--- Repeat the process to communicate the global IDs. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nPointRecv[ii+1] > nPointRecv[ii])) {
      int ll     = nPointRecv[ii];
      int kk     = nPointRecv[ii+1] - nPointRecv[ii];
      int count  = kk;
      int source = ii;
      int tag    = ii + 1;
      MPI_Irecv(&(idRecv[ll]), count, MPI_UNSIGNED_LONG, source, tag,
                SU2_MPI::GetComm(), &(recvReq[iMessage+nRecvs]));
      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends of the global IDs. ---*/

  iMessage = 0;
  for (int ii=0; ii<size; ii++) {
    if ((ii != rank) && (nPointSend[ii+1] > nPointSend[ii])) {
      int ll = nPointSend[ii];
      int kk = nPointSend[ii+1] - nPointSend[ii];
      int count  = kk;
      int dest   = ii;
      int tag    = rank + 1;
      MPI_Isend(&(idSend[ll]), count, MPI_UNSIGNED_LONG, dest, tag,
                SU2_MPI::GetComm(), &(sendReq[iMessage+nSends]));
      iMessage++;
    }
  }
#endif

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  size_t mm = varsPerPoint*nPointRecv[rank];
  size_t ll = varsPerPoint*nPointSend[rank];
  size_t kk = varsPerPoint*nPointSend[rank+1];

  for (size_t nn=ll; nn<kk; nn++, mm++) dataBuffer[mm] = connSend[nn];

  mm = nPointRecv[rank];
  ll = nPointSend[rank];
  kk = nPointSend[rank+1];

  for (size_t nn=ll; nn<kk; nn++, mm++) idRecv[mm] = idSend[nn];

  /*--- Wait for the non-blocking sends and recvs to complete. ---*/

#ifdef HAVE_MPI
  MPI_Status status;
  int ind;

  int number = 2*nSends;
  for (int ii = 0; ii < number; ii++)
    MPI_Waitany(number, sendReq, &ind, &status);

  number = 2*nRecvs;
  for (int ii = 0; ii < number; ii++)
    MPI_Waitany(number, recvReq, &ind, &status);

  delete [] sendReq;
  delete [] recvReq;
  MPI_Type_free(&pointType);
#endif

  /*--- Reorder the data in the buffer. ---*/

  vector<passivedouble> tmpBuffer(nPointRecv[size]);

  for (size_t jj = 0; jj < varsPerPoint; jj++){
    for (size_t ii = 0; ii < static_cast<size_t>(nPointRecv[size]); ii++){
      tmpBuffer[idRecv[ii]] = dataBuffer[ii*varsPerPoint+jj];
    }
    for (size_t ii = 0; ii < static_cast<size_t>(nPointRecv[size]); ii++){
      dataBuffer[ii*varsPerPoint+jj] = tmpBuffer[ii];
    }
  }

  /*--- Store the total number of local points my rank has for
   the current section after completing the communications. ---*/

  nPoints = nPointRecv[size];

  /*--- Reduce the total number of points we will write in the output files. ---*/

  SU2_MPI::Allreduce(&nPoints, &nPointsGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

}

void CParallelDataSorter::PrepareSendBuffers(std::vector<unsigned long>& globalID){

  unsigned long iPoint;
  unsigned short iProcessor;

  const size_t varsPerPoint = globalFieldCounter;

  /*--- We start with the grid nodes distributed across all procs with
   no particular ordering assumed. We need to loop through our local partition
   and decide how many nodes we must send to each other rank in order to
   have all nodes sorted according to a linear partitioning of the grid
   nodes, i.e., rank 0 holds the first ~ nGlobalPoint()/nProcessors nodes.
   First, initialize a counter and flag. ---*/

  for (iPoint = 0; iPoint < nLocalPointsBeforeSort; iPoint++ ) {

    iProcessor = linearPartitioner.GetRankContainingIndex(globalID[iPoint]);

    /*--- If we have not visited this node yet, increment our
       number of elements that must be sent to a particular proc. ---*/

    nPointSend[iProcessor+1]++;
  }

  /*--- Communicate the number of nodes to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nPointSend[1]), 1, MPI_INT,
                    &(nPointRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send coordinates. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  nSends = 0; nRecvs = 0;

  for (int ii = 0; ii < size; ii++) {
    if ((ii != rank) && (nPointSend[ii+1] > 0)) nSends++;
    if ((ii != rank) && (nPointRecv[ii+1] > 0)) nRecvs++;

    nPointSend[ii+1] += nPointSend[ii];
    nPointRecv[ii+1] += nPointRecv[ii];
  }

  /*--- Allocate memory to hold the connectivity that we are
   sending. ---*/

  connSend = new passivedouble[varsPerPoint*nPointSend[size]] ();

  /*--- Allocate the data buffer to hold the sorted data. We have to make it large enough
   * to hold passivedoubles and su2doubles ---*/

  dataBuffer = new passivedouble[varsPerPoint*nPointRecv[size]] ();

  /*--- Allocate arrays for sending the global ID. ---*/

  idSend = new unsigned long[nPointSend[size]]();

  /*--- Create an valIndex variable to keep track of our valIndex
   positions as we load up the send buffer. ---*/

  vector<unsigned long> valIndex(size), idIndex(size);

  for (int ii=0; ii < size; ii++) {
    valIndex[ii] = varsPerPoint*nPointSend[ii];
    idIndex[ii] = nPointSend[ii];
  }

  index = new unsigned long[nLocalPointsBeforeSort]();

  /*--- Loop through our elements and load the elems and their
   additional data that we will send to the other procs. ---*/

  for (iPoint = 0; iPoint < nLocalPointsBeforeSort; iPoint++) {

    iProcessor = linearPartitioner.GetRankContainingIndex(globalID[iPoint]);

    /*--- Load the global ID (minus offset) for sorting the
         points once they all reach the correct processor. ---*/

    unsigned long nn = idIndex[iProcessor];
    idSend[nn] = globalID[iPoint] - linearPartitioner.GetFirstIndexOnRank(iProcessor);

    /*--- Store the valIndex this point has in the send buffer ---*/

    index[iPoint] = valIndex[iProcessor];

    /*--- Increment the valIndex by the message length ---*/

    valIndex[iProcessor]  += varsPerPoint;
    idIndex[iProcessor]++;

  }

}

unsigned long CParallelDataSorter::GetElemConnectivity(GeoType type, unsigned long iElem, unsigned long iNode) const {

  switch (type) {
    case LINE:
      return connLinePar[iElem*N_POINTS_LINE + iNode];
      break;
    case TRIANGLE:
      return connTriaPar[iElem*N_POINTS_TRIANGLE + iNode];
      break;
    case QUADRILATERAL:
      return connQuadPar[iElem*N_POINTS_QUADRILATERAL + iNode];
      break;
    case TETRAHEDRON:
      return connTetrPar[iElem*N_POINTS_TETRAHEDRON + iNode];
      break;
    case HEXAHEDRON:
      return connHexaPar[iElem*N_POINTS_HEXAHEDRON + iNode];
      break;
    case PRISM:
      return connPrisPar[iElem*N_POINTS_PRISM + iNode];
      break;
    case PYRAMID:
      return connPyraPar[iElem*N_POINTS_PYRAMID + iNode];
      break;
    default:
      break;
  }

  SU2_MPI::Error("GEO_TYPE not found", CURRENT_FUNCTION);

  return 0;
}

void CParallelDataSorter::SetTotalElements(){

  /*--- Reduce the total number of cells we will be writing in the output files. ---*/

  SU2_MPI::Allreduce(nElemPerType.data(), nElemPerTypeGlobal.data(), N_ELEM_TYPES, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  nElemGlobal = std::accumulate(nElemPerTypeGlobal.begin(), nElemPerTypeGlobal.end(), 0ul);
  nElem  = std::accumulate(nElemPerType.begin(), nElemPerType.end(), 0ul);

  nConn = 0;
  nConnGlobal   = 0;
  auto addConnectivitySize = [this](GeoType elem, unsigned short nPoints){
    nConn    += GetnElem(elem)*nPoints;
    nConnGlobal   += GetnElemGlobal(elem)*nPoints;
  };

  addConnectivitySize(LINE,          N_POINTS_LINE);
  addConnectivitySize(TRIANGLE,      N_POINTS_TRIANGLE);
  addConnectivitySize(QUADRILATERAL, N_POINTS_QUADRILATERAL);
  addConnectivitySize(TETRAHEDRON,   N_POINTS_TETRAHEDRON);
  addConnectivitySize(HEXAHEDRON,    N_POINTS_HEXAHEDRON);
  addConnectivitySize(PRISM,         N_POINTS_PRISM);
  addConnectivitySize(PYRAMID,       N_POINTS_PYRAMID);

  /*--- Communicate the number of total cells/storage that will be
   written by each rank. After this communication, each proc knows how
   many cells will be written before its location in the file and the
   offsets can be correctly set. ---*/

  nElemSend[0] = 0; nElemConnSend[0] = 0;
  nElemCum[0] = 0; nElemConnCum[0] = 0;
  for (int ii=1; ii <= size; ii++) {
    nElemSend[ii]     = int(nElem);
    nElemConnSend[ii] = nConn;
    nElemCum[ii] = 0;
    nElemConnCum[ii] = 0;
  }

  /*--- Communicate the local counts to all ranks for building offsets. ---*/

  SU2_MPI::Alltoall(&(nElemSend[1]), 1, MPI_INT,
                    &(nElemCum[1]), 1, MPI_INT, SU2_MPI::GetComm());

  SU2_MPI::Alltoall(&(nElemConnSend[1]), 1, MPI_UNSIGNED_LONG,
                    &(nElemConnCum[1]), 1, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

  /*--- Put the counters into cumulative storage format. ---*/

  for (int ii = 0; ii < size; ii++) {
    nElemCum[ii+1]     += nElemCum[ii];
    nElemConnCum[ii+1] += nElemConnCum[ii];
  }

}
