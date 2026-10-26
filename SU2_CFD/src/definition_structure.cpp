/*!
 * \file definition_structure.cpp
 * \brief Main subroutines used by SU2_CFD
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

#include "../include/definition_structure.hpp"

void PartitionAnalysis(CGeometry* geometry, CConfig* config) {
  /*--- This routine does a quick and dirty output of the total
   vertices, ghost vertices, total elements, ghost elements, etc.,
   so that we can analyze the partition quality. ---*/

  unsigned short nMarker = config->GetnMarkerAll();
  unsigned short iMarker, iNodes, markerS, markerR;
  unsigned long iElem, iPoint, nVertexS, nVertexR;
  unsigned long nNeighbors = 0, nSendTotal = 0, nRecvTotal = 0;
  unsigned long nPointTotal = 0, nPointGhost = 0, nElemTotal = 0;
  unsigned long nElemHalo = 0, nEdge = 0, nElemBound = 0;
  int iRank;
  int rank = MASTER_NODE;
  int size = SINGLE_NODE;

#ifdef HAVE_MPI
  SU2_MPI::CommRank(SU2_MPI::GetComm(), &rank);
  SU2_MPI::CommSize(SU2_MPI::GetComm(), &size);
#endif

  nPointTotal = geometry->GetnPoint();
  nPointGhost = geometry->GetnPoint() - geometry->GetnPointDomain();
  nElemTotal = geometry->GetnElem();
  nEdge = geometry->GetnEdge();

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    nElemBound += geometry->GetnElemBound(iMarker);
    if ((config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) && (config->GetMarkerAllSendRecv(iMarker) > 0)) {
      markerS = iMarker;
      markerR = iMarker + 1;
      nVertexS = geometry->nVertex[markerS];
      nVertexR = geometry->nVertex[markerR];
      nNeighbors++;
      nSendTotal += nVertexS;
      nRecvTotal += nVertexR;
    }
  }

  bool* isHalo = new bool[geometry->GetnElem()];
  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    isHalo[iElem] = false;
    for (iNodes = 0; iNodes < geometry->elem[iElem]->GetnNodes(); iNodes++) {
      iPoint = geometry->elem[iElem]->GetNode(iNodes);
      if (!geometry->nodes->GetDomain(iPoint)) isHalo[iElem] = true;
    }
  }

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    if (isHalo[iElem]) nElemHalo++;
  }

  unsigned long *rowPtr = nullptr, nnz;
  unsigned short* nNeigh = nullptr;
  vector<unsigned long> vneighs;

  /*--- Don't delete *rowPtr, *col_ind because they are
   asigned to the Jacobian structure. ---*/

  /*--- Compute the number of neighbors ---*/

  nNeigh = new unsigned short[geometry->GetnPoint()];
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    // +1 -> to include diagonal element
    nNeigh[iPoint] = (geometry->nodes->GetnPoint(iPoint) + 1);
  }

  /*--- Create rowPtr structure, using the number of neighbors ---*/

  rowPtr = new unsigned long[geometry->GetnPoint() + 1];
  rowPtr[0] = 0;
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) rowPtr[iPoint + 1] = rowPtr[iPoint] + nNeigh[iPoint];
  nnz = rowPtr[geometry->GetnPoint()];

  delete[] rowPtr;
  delete[] nNeigh;

  /*--- Now put this info into a CSV file for processing ---*/

  ofstream profileFile;
  profileFile.precision(15);

  if (rank == MASTER_NODE) {
    /*--- Prepare and open the file ---*/
    profileFile.open("partitioning.csv");
    /*--- Create the CSV header ---*/
    profileFile
        << R"("Rank", "nNeighbors", "nPointTotal", "nEdge", "nPointGhost", "nSendTotal", "nRecvTotal", "nElemTotal", "nElemBoundary", "nElemHalo", "nnz")"
        << endl;
    profileFile.close();
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Loop through the map and write the results to the file ---*/

  for (iRank = 0; iRank < size; iRank++) {
    if (rank == iRank) {
      profileFile.open("partitioning.csv", ios::out | ios::app);
      profileFile << rank << ", " << nNeighbors << ", " << nPointTotal << ", " << nEdge << "," << nPointGhost << ", "
                  << nSendTotal << ", " << nRecvTotal << ", " << nElemTotal << "," << nElemBound << ", " << nElemHalo
                  << ", " << nnz << endl;
      profileFile.close();
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());
  }

  delete[] isHalo;
}

void PartitionAnalysisFEM(CGeometry* geometry, CConfig* config) {
  /*--- This routine does a quick and dirty output of the total
   vertices, ghost vertices, total elements, ghost elements, etc.,
   so that we can analyze the partition quality. ---*/

  unsigned long nNeighSend = 0, nNeighRecv = 0;
  unsigned long nElemOwned = 0, nElemSendTotal = 0, nElemRecvTotal = 0;
  unsigned long nDOFOwned = 0, nDOFSendTotal = 0, nDOFRecvTotal = 0;

  int iRank;
  int rank = MASTER_NODE;
  int size = SINGLE_NODE;

#ifdef HAVE_MPI
  SU2_MPI::CommRank(SU2_MPI::GetComm(), &rank);
  SU2_MPI::CommSize(SU2_MPI::GetComm(), &size);
#endif

  /*--- Create an object of the class CMeshFEM_DG and retrieve the necessary
   geometrical information for the FEM DG solver. ---*/
  auto* dgGeometry = dynamic_cast<CMeshFEMDG*>(geometry);

  unsigned long nVolElemOwned = dgGeometry->GetNVolElemOwned();
  CVolumeElementFEM* volElem = dgGeometry->GetVolElem();

  /*--- Determine the number of owned elements and DOFs. ---*/
  nElemOwned = nVolElemOwned;
  for (unsigned long l = 0; l < nVolElemOwned; ++l) {
    nDOFOwned += volElem[l].nDOFsSol;
  }

  /*--- Get the communication information from DG_Geometry. Note that for a
   FEM DG discretization the communication entities of FEMGeometry contain
   the volume elements. ---*/
  const vector<int>& ranksSend = dgGeometry->GetRanksSend();
  const vector<int>& ranksRecv = dgGeometry->GetRanksRecv();
  const vector<vector<unsigned long> >& elementsSend = dgGeometry->GetEntitiesSend();
  const vector<vector<unsigned long> >& elementsRecv = dgGeometry->GetEntitiesRecv();

  nNeighSend = ranksSend.size();
  nNeighRecv = ranksRecv.size();

  /*--- Determine the total number of elements and DOFS to be send. ---*/
  for (unsigned long i = 0; i < ranksSend.size(); ++i) {
    const auto nElemSend = (unsigned int)elementsSend[i].size();

    nElemSendTotal += nElemSend;

    for (unsigned int j = 0; j < nElemSend; ++j) {
      const unsigned long jj = elementsSend[i][j];
      nDOFSendTotal += volElem[jj].nDOFsSol;
    }
  }

  /*--- Determine the total number of elements and DOFS to be received. ---*/
  for (unsigned long i = 0; i < ranksRecv.size(); ++i) {
    const auto nElemRecv = (unsigned int)elementsRecv[i].size();

    nElemRecvTotal += nElemRecv;

    for (unsigned int j = 0; j < nElemRecv; ++j) {
      const unsigned long jj = elementsRecv[i][j];
      nDOFRecvTotal += volElem[jj].nDOFsSol;
    }
  }

  /*--- Now put this info into a CSV file for processing ---*/

  ofstream profileFile;
  profileFile.precision(15);

  if (rank == MASTER_NODE) {
    /*--- Prepare and open the file ---*/
    profileFile.open("partitioning.csv");
    /*--- Create the CSV header ---*/
    profileFile
        << R"("Rank", "nNeighSend",  "nNeighRecv", "nElemOwned", "nElemSendTotal", "nElemRecvTotal", "nDOFOwned", "nDOFSendTotal", "nDOFRecvTotal")"
        << endl;
    profileFile.close();
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Loop through the map and write the results to the file ---*/

  for (iRank = 0; iRank < size; iRank++) {
    if (rank == iRank) {
      profileFile.open("partitioning.csv", ios::out | ios::app);
      profileFile << rank << ", " << nNeighSend << ", " << nNeighRecv << ", " << nElemOwned << ", " << nElemSendTotal
                  << ", " << nElemRecvTotal << ", " << nDOFOwned << ", " << nDOFSendTotal << ", " << nDOFRecvTotal
                  << endl;
      profileFile.close();
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());
  }
}
