/*!
 * \file CTecplotBinaryFileWriter.cpp
 * \brief Filewriter class for Tecplot binary format.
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

#include "../../../include/output/filewriter/CTecplotBinaryFileWriter.hpp"
#ifdef HAVE_TECIO
#include "TECIO.h"
#endif
#include <set>

#ifdef USE_SINGLE_PRECISION
#define TEC_ZONE_WRITE_VALUES tecZoneVarWriteFloatValues
#else
#define TEC_ZONE_WRITE_VALUES tecZoneVarWriteDoubleValues
#endif

const string CTecplotBinaryFileWriter::FILE_EXT = ".szplt";

CTecplotBinaryFileWriter::CTecplotBinaryFileWriter(CParallelDataSorter* valDataSorter, unsigned long valTimeIter,
                                                   su2double valTimeStep)
    : CFileWriter(valDataSorter, FILE_EXT), timeIter(valTimeIter), timeStep(valTimeStep) {}

CTecplotBinaryFileWriter::~CTecplotBinaryFileWriter() = default;

void CTecplotBinaryFileWriter::WriteData(string filename) {
  /*--- We append the pre-defined suffix (extension) to the filename (prefix) ---*/
  filename.append(FILE_EXT);

  if (!dataSorter->GetConnectivitySorted()) {
    SU2_MPI::Error("Connectivity must be sorted.", CURRENT_FUNCTION);
  }

  /*--- Set a timer for the binary file writing. ---*/

  startTime = SU2_MPI::Wtime();

#ifdef HAVE_TECIO

  const vector<string> fieldNames = dataSorter->GetFieldNames();

  /*--- Reduce the total number of each element. ---*/

  unsigned long nParallelTria = dataSorter->GetnElem(TRIANGLE), nParallelQuad = dataSorter->GetnElem(QUADRILATERAL),
                nParallelTetr = dataSorter->GetnElem(TETRAHEDRON), nParallelHexa = dataSorter->GetnElem(HEXAHEDRON),
                nParallelPris = dataSorter->GetnElem(PRISM), nParallelPyra = dataSorter->GetnElem(PYRAMID);

  unsigned long nTotLine = dataSorter->GetnElemGlobal(LINE), nTotTria = dataSorter->GetnElemGlobal(TRIANGLE),
                nTotQuad = dataSorter->GetnElemGlobal(QUADRILATERAL),
                nTotTetr = dataSorter->GetnElemGlobal(TETRAHEDRON), nTotHexa = dataSorter->GetnElemGlobal(HEXAHEDRON),
                nTotPris = dataSorter->GetnElemGlobal(PRISM), nTotPyra = dataSorter->GetnElemGlobal(PYRAMID);

  string dataSetTitle = "Visualization of the solution";

  ostringstream tecplotVariableNames;
  for (size_t iVar = 0; iVar < fieldNames.size() - 1; ++iVar) {
    tecplotVariableNames << fieldNames[iVar] << ",";
  }
  tecplotVariableNames << fieldNames[fieldNames.size() - 1];

  void* fileHandle = nullptr;
  int32_t err = tecFileWriterOpen(filename.c_str(), dataSetTitle.c_str(), tecplotVariableNames.str().c_str(),
                                  FILEFORMAT_SZL, FILETYPE_FULL, (int32_t)FieldDataType_Double, nullptr, &fileHandle);
  if (err) cout << "Error opening Tecplot file '" << filename << "'" << endl;

#ifdef HAVE_MPI
  err = tecMPIInitialize(fileHandle, SU2_MPI::GetComm(), MASTER_NODE);
  if (err) cout << "Error initializing Tecplot parallel output." << endl;
#endif

  /*--- Define the zone(s). For 2D, and for 3D surfaces, each rank outputs a separate zone. ---*/

  int64_t numNodes;
  int64_t numCells;
  int32_t zoneType;

  numNodes = static_cast<int64_t>(dataSorter->GetnPointsGlobal());
  numCells = static_cast<int64_t>(dataSorter->GetnElemGlobal());
  if (dataSorter->GetnDim() == 3) {
    if ((nTotQuad > 0 || nTotTria > 0) && (nTotHexa + nTotPris + nTotPyra + nTotTetr == 0)) {
      zoneType = ZONETYPE_FEQUADRILATERAL;
    } else {
      zoneType = ZONETYPE_FEBRICK;
    }
  } else {
    if (nTotLine > 0 && (nTotTria + nTotQuad == 0)) {
      zoneType = ZONETYPE_FELINESEG;

    } else {
      zoneType = ZONETYPE_FEQUADRILATERAL;
    }
  }

  bool isUnsteady = false;
  passivedouble solutionTime = 0.0;

  if (timeStep > 0.0) {
    isUnsteady = true;
    solutionTime = SU2_TYPE::GetValue(timeStep) * timeIter;
  }

  int32_t zone;
  vector<int32_t> valueLocations(fieldNames.size(), 1); /* Nodal variables. */
  err = tecZoneCreateFE(fileHandle, "Zone", zoneType, numNodes, numCells, nullptr, nullptr, valueLocations.data(),
                        nullptr, 0, 0, 0, &zone);
  if (err) cout << rank << ": Error creating Tecplot zone." << endl;
  if (isUnsteady) {
    err = tecZoneSetUnsteadyOptions(fileHandle, zone, solutionTime, timeIter + 1);
    if (err) cout << rank << ": Error setting Tecplot zone unsteady options." << std::endl;
  }

#ifdef HAVE_MPI

  unsigned long nParallelLine = dataSorter->GetnElem(LINE);

  unsigned short iVar;
  NodePartitioner nodePartitioner(numNodes, size);
  std::set<unsigned long> haloNodes;
  vector<unsigned long> sorted_halo_nodes;
  vector<passivedouble> haloVarData;
  vector<int> numNodesToReceive(size, 0);
  vector<int> valuesToReceiveDisplacements(size);

  if (zoneType == ZONETYPE_FEBRICK) {
    /* We output a single, partitioned zone where each rank outputs one partition. */
    vector<int32_t> partitionOwners;
    partitionOwners.reserve(size);
    for (int32_t iRank = 0; iRank < size; ++iRank) partitionOwners.push_back(iRank);
    err = tecZoneMapPartitionsToMPIRanks(fileHandle, zone, size, partitionOwners.data());
    if (err) cout << rank << ": Error assigning MPI ranks for Tecplot zone partitions." << endl;

    /* Gather a list of nodes we refer to but are not outputting. */

    for (unsigned long i = 0; i < nParallelTria * N_POINTS_TRIANGLE; ++i)
      if ((unsigned long)dataSorter->GetElemConnectivity(TRIANGLE, 0, i) <= dataSorter->GetNodeBegin(rank) ||
          dataSorter->GetNodeEnd(rank) < (unsigned long)dataSorter->GetElemConnectivity(TRIANGLE, 0, i))
        haloNodes.insert(dataSorter->GetElemConnectivity(TRIANGLE, 0, i));

    for (unsigned long i = 0; i < nParallelQuad * N_POINTS_QUADRILATERAL; ++i)
      if ((unsigned long)dataSorter->GetElemConnectivity(QUADRILATERAL, 0, i) <= dataSorter->GetNodeBegin(rank) ||
          dataSorter->GetNodeEnd(rank) < (unsigned long)dataSorter->GetElemConnectivity(QUADRILATERAL, 0, i))
        haloNodes.insert(dataSorter->GetElemConnectivity(QUADRILATERAL, 0, i));

    for (unsigned long i = 0; i < nParallelTetr * N_POINTS_TETRAHEDRON; ++i)
      if ((unsigned long)dataSorter->GetElemConnectivity(TETRAHEDRON, 0, i) <= dataSorter->GetNodeBegin(rank) ||
          dataSorter->GetNodeEnd(rank) < (unsigned long)dataSorter->GetElemConnectivity(TETRAHEDRON, 0, i))
        haloNodes.insert(dataSorter->GetElemConnectivity(TETRAHEDRON, 0, i));

    for (unsigned long i = 0; i < nParallelHexa * N_POINTS_HEXAHEDRON; ++i)
      if ((unsigned long)dataSorter->GetElemConnectivity(HEXAHEDRON, 0, i) <= dataSorter->GetNodeBegin(rank) ||
          dataSorter->GetNodeEnd(rank) < (unsigned long)dataSorter->GetElemConnectivity(HEXAHEDRON, 0, i))
        haloNodes.insert(dataSorter->GetElemConnectivity(HEXAHEDRON, 0, i));

    for (unsigned long i = 0; i < nParallelPris * N_POINTS_PRISM; ++i)
      if ((unsigned long)dataSorter->GetElemConnectivity(PRISM, 0, i) <= dataSorter->GetNodeBegin(rank) ||
          dataSorter->GetNodeEnd(rank) < (unsigned long)dataSorter->GetElemConnectivity(PRISM, 0, i))
        haloNodes.insert(dataSorter->GetElemConnectivity(PRISM, 0, i));

    for (unsigned long i = 0; i < nParallelPyra * N_POINTS_PYRAMID; ++i)
      if ((unsigned long)dataSorter->GetElemConnectivity(PYRAMID, 0, i) <= dataSorter->GetNodeBegin(rank) ||
          dataSorter->GetNodeEnd(rank) < (unsigned long)dataSorter->GetElemConnectivity(PYRAMID, 0, i))
        haloNodes.insert(dataSorter->GetElemConnectivity(PYRAMID, 0, i));

    /* Sorted list of halo nodes for this MPI rank. */
    sorted_halo_nodes.assign(haloNodes.begin(), haloNodes.end());

    /* Have to include all nodes our cells refer to or TecIO will barf, so add the halo node count to the number of
     * local nodes. */
    int64_t partitionNumNodes =
        dataSorter->GetNodeEnd(rank) - dataSorter->GetNodeBegin(rank) + static_cast<int64_t>(haloNodes.size());
    int64_t partitionNumCells = nParallelTetr + nParallelHexa + nParallelPris + nParallelPyra;

    /*--- We effectively tack the halo nodes onto the end of the node list for this partition.
      TecIO will later replace them with references to nodes in neighboring partitions. */
    size_t numHaloNodes = sorted_halo_nodes.size();
    vector<int64_t> haloNodeLocalNumbers(
        max((size_t)1, numHaloNodes)); /* Min size 1 to avoid crashes when we access these vectors below. */
    vector<int32_t> neighborPartitions(max((size_t)1, numHaloNodes));
    vector<int64_t> neighborNodes(max((size_t)1, numHaloNodes));
    for (int64_t i = 0; i < static_cast<int64_t>(numHaloNodes); ++i) {
      haloNodeLocalNumbers[i] = dataSorter->GetNodeEnd(rank) - dataSorter->GetNodeBegin(rank) + i + 1;
      int owningRank;
      unsigned long nodeNumber;
      nodePartitioner.GetOwningRankAndNodeNumber(sorted_halo_nodes[i], owningRank, nodeNumber);
      neighborPartitions[i] = owningRank + 1; /* Partition numbers are 1-based. */
      neighborNodes[i] = static_cast<int64_t>(nodeNumber);
    }
    err = tecFEPartitionCreate64(fileHandle, zone, rank + 1, partitionNumNodes, partitionNumCells,
                                 static_cast<int64_t>(numHaloNodes), haloNodeLocalNumbers.data(),
                                 neighborPartitions.data(), neighborNodes.data(), 0, nullptr);
    if (err) cout << rank << ": Error creating Tecplot zone partition." << endl;

    /* Gather halo node data. First, tell each rank how many nodes' worth of data we need from them. */
    for (size_t i = 0; i < numHaloNodes; ++i) ++numNodesToReceive[neighborPartitions[i] - 1];
    vector<int> numNodesToSend(size);
    SU2_MPI::Alltoall(numNodesToReceive.data(), 1, MPI_INT, numNodesToSend.data(), 1, MPI_INT, SU2_MPI::GetComm());

    /* Now send the global node numbers whose data we need,
       and receive the same from all other ranks.
       Each rank has globally consecutive node numbers,
       so we can just parcel out sorted_halo_nodes for send. */
    vector<int> nodesToSendDisplacements(size);
    vector<int> nodesToReceiveDisplacements(size);
    nodesToSendDisplacements[0] = 0;
    nodesToReceiveDisplacements[0] = 0;
    for (int iRank = 1; iRank < size; ++iRank) {
      nodesToSendDisplacements[iRank] = nodesToSendDisplacements[iRank - 1] + numNodesToSend[iRank - 1];
      nodesToReceiveDisplacements[iRank] = nodesToReceiveDisplacements[iRank - 1] + numNodesToReceive[iRank - 1];
    }
    int totalNumNodesToSend = nodesToSendDisplacements[size - 1] + numNodesToSend[size - 1];
    vector<unsigned long> nodesToSend(max(1, totalNumNodesToSend));

    /* The terminology gets a bit confusing here. We're sending the node numbers
       (sorted_halo_nodes) whose data we need to receive, and receiving
       lists of nodes whose data we need to send. */
    if (sorted_halo_nodes.empty()) sorted_halo_nodes.resize(1); /* Avoid crash. */
    SU2_MPI::Alltoallv(sorted_halo_nodes.data(), numNodesToReceive.data(), nodesToReceiveDisplacements.data(),
                       MPI_UNSIGNED_LONG, nodesToSend.data(), numNodesToSend.data(), nodesToSendDisplacements.data(),
                       MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

    /* Now actually send and receive the data */
    vector<passivedouble> dataToSend(max(1, totalNumNodesToSend * (int)fieldNames.size()));
    haloVarData.resize(max((size_t)1, fieldNames.size() * numHaloNodes));
    vector<int> numValuesToSend(size);
    vector<int> valuesToSendDisplacements(size);
    vector<int> numValuesToReceive(size);
    size_t index = 0;
    for (int iRank = 0; iRank < size; ++iRank) {
      /* We send and receive GlobalField_Counter values per node. */
      numValuesToSend[iRank] = numNodesToSend[iRank] * fieldNames.size();
      valuesToSendDisplacements[iRank] = nodesToSendDisplacements[iRank] * fieldNames.size();
      numValuesToReceive[iRank] = numNodesToReceive[iRank] * fieldNames.size();
      valuesToReceiveDisplacements[iRank] = nodesToReceiveDisplacements[iRank] * fieldNames.size();
      for (iVar = 0; iVar < fieldNames.size(); ++iVar)
        for (int iNode = 0; iNode < numNodesToSend[iRank]; ++iNode) {
          unsigned long nodeOffset =
              nodesToSend[nodesToSendDisplacements[iRank] + iNode] - dataSorter->GetNodeBegin(rank) - 1;
          dataToSend[index++] = dataSorter->GetData(iVar, nodeOffset);
        }
    }
    CBaseMPIWrapper::Alltoallv(dataToSend.data(), numValuesToSend.data(), valuesToSendDisplacements.data(), MPI_DOUBLE,
                               haloVarData.data(), numValuesToReceive.data(), valuesToReceiveDisplacements.data(),
                               MPI_DOUBLE, SU2_MPI::GetComm());
  } else {
    /* Zone will be gathered to and output by MASTER_NODE */
    int32_t partitionOwner = MASTER_NODE;
    err = tecZoneMapPartitionsToMPIRanks(fileHandle, zone, 1, &partitionOwner);
  }

  /*--- Write surface and volumetric solution data. ---*/

  if (zoneType == ZONETYPE_FEBRICK) {
    std::vector<passivedouble> valuesToWrite(dataSorter->GetnPoints());
    for (iVar = 0; err == 0 && iVar < fieldNames.size(); iVar++) {
      for (unsigned long i = 0; i < dataSorter->GetnPoints(); ++i) valuesToWrite[i] = dataSorter->GetData(iVar, i);
      err = TEC_ZONE_WRITE_VALUES(fileHandle, zone, iVar + 1, rank + 1, dataSorter->GetnPoints(), valuesToWrite.data());
      if (err) cout << rank << ": Error outputting Tecplot variable values." << endl;
      for (int iRank = 0; err == 0 && iRank < size; ++iRank) {
        if (numNodesToReceive[iRank] > 0) {
          int varDataOffset = valuesToReceiveDisplacements[iRank] + numNodesToReceive[iRank] * iVar;
          err = TEC_ZONE_WRITE_VALUES(fileHandle, zone, iVar + 1, rank + 1,
                                      static_cast<int64_t>(numNodesToReceive[iRank]), &haloVarData[varDataOffset]);
          if (err) cout << rank << ": Error outputting Tecplot halo values." << endl;
        }
      }
    }
  } else {
    if (rank == MASTER_NODE) {
      vector<passivedouble> varData;
      unsigned long nPoint = dataSorter->GetnPoints();
      vector<unsigned long> numPoints(size);
      SU2_MPI::Gather(&nPoint, 1, MPI_UNSIGNED_LONG, numPoints.data(), 1, MPI_UNSIGNED_LONG, MASTER_NODE,
                      SU2_MPI::GetComm());

      for (int iRank = 0; iRank < size; ++iRank) {
        int64_t rankNumPoints = numPoints[iRank];

        if (rankNumPoints > 0) {
          if (iRank == rank) { /* Output local data. */
            std::vector<passivedouble> valuesToWrite;
            for (iVar = 0; err == 0 && iVar < fieldNames.size(); iVar++) {
              valuesToWrite.resize(rankNumPoints);
              for (unsigned long i = 0; i < (unsigned long)rankNumPoints; ++i)
                valuesToWrite[i] = dataSorter->GetData(iVar, i);
              err = TEC_ZONE_WRITE_VALUES(fileHandle, zone, iVar + 1, 0, rankNumPoints, valuesToWrite.data());
              if (err) cout << rank << ": Error outputting Tecplot variable values." << endl;
            }
          } else { /* Receive data from other rank. */
            varData.resize(max((int64_t)1, (int64_t)fieldNames.size() * rankNumPoints));
            CBaseMPIWrapper::Recv(varData.data(), fieldNames.size() * rankNumPoints, MPI_DOUBLE, iRank, iRank,
                                  SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
            for (iVar = 0; err == 0 && iVar < fieldNames.size(); iVar++) {
              err = TEC_ZONE_WRITE_VALUES(fileHandle, zone, iVar + 1, 0, rankNumPoints, &varData[iVar * rankNumPoints]);
              if (err) cout << rank << ": Error outputting Tecplot surface variable values." << endl;
            }
          }
        }
      }
    } else { /* Send data to MASTER_NODE */
      unsigned long nPoint = dataSorter->GetnPoints();

      SU2_MPI::Gather(&nPoint, 1, MPI_UNSIGNED_LONG, nullptr, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());

      vector<passivedouble> varData;
      size_t varDataSize = fieldNames.size() * dataSorter->GetnPoints();
      varData.reserve(varDataSize);
      for (iVar = 0; err == 0 && iVar < fieldNames.size(); iVar++)
        for (unsigned long i = 0; i < dataSorter->GetnPoints(); ++i) varData.push_back(dataSorter->GetData(iVar, i));

      if (!varData.empty())
        CBaseMPIWrapper::Send(varData.data(), static_cast<int>(varData.size()), MPI_DOUBLE, MASTER_NODE, rank,
                              SU2_MPI::GetComm());
    }
  }

#else

  unsigned short iVar;

  vector<passivedouble> varData;
  size_t varDataSize = fieldNames.size() * dataSorter->GetnPoints();
  varData.reserve(varDataSize);

  for (iVar = 0; err == 0 && iVar < fieldNames.size(); iVar++) {
    for (unsigned long i = 0; i < dataSorter->GetnPoints(); ++i) varData.push_back(dataSorter->GetData(iVar, i));
    err = TEC_ZONE_WRITE_VALUES(fileHandle, zone, iVar + 1, 0, dataSorter->GetnPoints(),
                                &varData[iVar * dataSorter->GetnPoints()]);
    if (err) cout << rank << ": Error outputting Tecplot variable value." << endl;
  }

#endif /* HAVE_MPI */

  /*--- Write connectivity data. ---*/

  unsigned long iElem;

#ifdef HAVE_MPI
  if (zoneType == ZONETYPE_FEBRICK) {
    int64_t nodes[8];

    /**
     *  Each rank writes node numbers relative to the partition it is outputting (starting with node number 1).
     *  Ghost (halo) nodes identified above are numbered sequentially just beyond the end of the actual, local nodes.
     *  Note that beg_node and end_node refer to zero-based node numbering, but Conn_* contain one-based node numbers.
     */
#define MAKE_LOCAL(n)                                                                                   \
  dataSorter->GetNodeBegin(rank) < (unsigned long)n && (unsigned long)n <= dataSorter->GetNodeEnd(rank) \
      ? (int64_t)((unsigned long)n - dataSorter->GetNodeBegin(rank))                                    \
      : GetHaloNodeNumber(n, dataSorter->GetNodeEnd(rank) - dataSorter->GetNodeBegin(rank), sorted_halo_nodes)

    for (iElem = 0; err == 0 && iElem < nParallelTetr; iElem++) {
      nodes[0] = MAKE_LOCAL(dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 0));
      nodes[1] = MAKE_LOCAL(dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 1));
      nodes[2] = MAKE_LOCAL(dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 2));
      nodes[3] = nodes[2];
      nodes[4] = MAKE_LOCAL(dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3));
      nodes[5] = nodes[4];
      nodes[6] = nodes[4];
      nodes[7] = nodes[4];
      err = tecZoneNodeMapWrite64(fileHandle, zone, rank + 1, 1, 8, nodes);
      if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
    }

    for (iElem = 0; err == 0 && iElem < nParallelHexa; iElem++) {
      nodes[0] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 0));
      nodes[1] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 1));
      nodes[2] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 2));
      nodes[3] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 3));
      nodes[4] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 4));
      nodes[5] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 5));
      nodes[6] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 6));
      nodes[7] = MAKE_LOCAL(dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 7));
      err = tecZoneNodeMapWrite64(fileHandle, zone, rank + 1, 1, 8, nodes);
      if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
    }

    for (iElem = 0; err == 0 && iElem < nParallelPris; iElem++) {
      nodes[0] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PRISM, iElem, 0));
      nodes[1] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PRISM, iElem, 1));
      nodes[2] = nodes[1];
      nodes[3] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PRISM, iElem, 2));
      nodes[4] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PRISM, iElem, 3));
      nodes[5] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PRISM, iElem, 4));
      nodes[6] = nodes[5];
      nodes[7] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PRISM, iElem, 5));
      err = tecZoneNodeMapWrite64(fileHandle, zone, rank + 1, 1, 8, nodes);
      if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
    }

    for (iElem = 0; err == 0 && iElem < nParallelPyra; iElem++) {
      nodes[0] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PYRAMID, iElem, 0));
      nodes[1] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PYRAMID, iElem, 1));
      nodes[2] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PYRAMID, iElem, 2));
      nodes[3] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PYRAMID, iElem, 3));
      nodes[4] = MAKE_LOCAL(dataSorter->GetElemConnectivity(PYRAMID, iElem, 4));
      nodes[5] = nodes[4];
      nodes[6] = nodes[4];
      nodes[7] = nodes[4];
      err = tecZoneNodeMapWrite64(fileHandle, zone, rank + 1, 1, 8, nodes);
      if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
    }
  } else {
    if (rank == MASTER_NODE) {
      /* Non-hexahedral output by the master node. Output local data directly, and gather other data from the other
       * ranks. */

      int64_t nodes[4];

      vector<unsigned long> connectivitySizes(size);
      unsigned long unused = 0;
      SU2_MPI::Gather(&unused, 1, MPI_UNSIGNED_LONG, connectivitySizes.data(), 1, MPI_UNSIGNED_LONG, MASTER_NODE,
                      SU2_MPI::GetComm());
      vector<int64_t> connectivity;
      for (int iRank = 0; iRank < size; ++iRank) {
        if (iRank == rank) {
          for (iElem = 0; err == 0 && iElem < nParallelLine; iElem++) {
            nodes[0] = dataSorter->GetElemConnectivity(LINE, iElem, 0);
            nodes[1] = dataSorter->GetElemConnectivity(LINE, iElem, 1);
            err = tecZoneNodeMapWrite64(fileHandle, zone, 0, 1, 2, nodes);
            if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
          }

          for (iElem = 0; err == 0 && iElem < nParallelTria; iElem++) {
            nodes[0] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 0);
            nodes[1] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 1);
            nodes[2] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2);
            nodes[3] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2);
            err = tecZoneNodeMapWrite64(fileHandle, zone, 0, 1, 4, nodes);
            if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
          }

          for (iElem = 0; err == 0 && iElem < nParallelQuad; iElem++) {
            nodes[0] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 0);
            nodes[1] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 1);
            nodes[2] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 2);
            nodes[3] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 3);
            err = tecZoneNodeMapWrite64(fileHandle, zone, 0, 1, 4, nodes);
            if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
          }

        } else { /* Receive node map and write out. */
          connectivity.resize(max((unsigned long)1, connectivitySizes[iRank]));
          SU2_MPI::Recv(connectivity.data(), connectivitySizes[iRank], MPI_UNSIGNED_LONG, iRank, iRank,
                        SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
          err = tecZoneNodeMapWrite64(fileHandle, zone, 0, 1, connectivitySizes[iRank], connectivity.data());
          if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
        }
      }
    } else {
      /* Non-hexahedral output by non-master node. Send what we've got to the master node. */

      unsigned long connectivitySize;
      connectivitySize = 2 * nParallelLine + 4 * (nParallelTria + nParallelQuad);
      SU2_MPI::Gather(&connectivitySize, 1, MPI_UNSIGNED_LONG, nullptr, 1, MPI_UNSIGNED_LONG, MASTER_NODE,
                      SU2_MPI::GetComm());
      vector<int64_t> connectivity;
      connectivity.reserve(connectivitySize);
      for (iElem = 0; err == 0 && iElem < nParallelLine; iElem++) {
        connectivity.push_back(dataSorter->GetElemConnectivity(LINE, iElem, 0));
        connectivity.push_back(dataSorter->GetElemConnectivity(LINE, iElem, 0));
      }

      for (iElem = 0; err == 0 && iElem < nParallelTria; iElem++) {
        connectivity.push_back(dataSorter->GetElemConnectivity(TRIANGLE, iElem, 0));
        connectivity.push_back(dataSorter->GetElemConnectivity(TRIANGLE, iElem, 1));
        connectivity.push_back(dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2));
        connectivity.push_back(dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2));
      }

      for (iElem = 0; err == 0 && iElem < nParallelQuad; iElem++) {
        connectivity.push_back(dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 0));
        connectivity.push_back(dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 1));
        connectivity.push_back(dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 2));
        connectivity.push_back(dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 3));
      }

      if (connectivity.empty()) connectivity.resize(1); /* Avoid crash */
      SU2_MPI::Send(connectivity.data(), connectivitySize, MPI_UNSIGNED_LONG, MASTER_NODE, rank, SU2_MPI::GetComm());
    }
  }
#else

  int64_t nodes[8];

  for (iElem = 0; err == 0 && iElem < nParallelTria; iElem++) {
    nodes[0] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 0);
    nodes[1] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 1);
    nodes[2] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2);
    nodes[3] = dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2);
    err = tecZoneNodeMapWrite64(fileHandle, zone, rank, 1, 4, nodes);
    if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
  }

  for (iElem = 0; err == 0 && iElem < nParallelQuad; iElem++) {
    nodes[0] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 0);
    nodes[1] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 1);
    nodes[2] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 2);
    nodes[3] = dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 3);
    err = tecZoneNodeMapWrite64(fileHandle, zone, rank, 1, 4, nodes);
    if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
  }

  for (iElem = 0; err == 0 && iElem < nParallelTetr; iElem++) {
    nodes[0] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 0);
    nodes[1] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 1);
    nodes[2] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 2);
    nodes[3] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 2);
    nodes[4] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3);
    nodes[5] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3);
    nodes[6] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3);
    nodes[7] = dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3);
    err = tecZoneNodeMapWrite64(fileHandle, zone, rank, 1, 8, nodes);
    if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
  }

  for (iElem = 0; err == 0 && iElem < nParallelHexa; iElem++) {
    nodes[0] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 0);
    nodes[1] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 1);
    nodes[2] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 2);
    nodes[3] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 3);
    nodes[4] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 4);
    nodes[5] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 5);
    nodes[6] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 6);
    nodes[7] = dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 7);
    err = tecZoneNodeMapWrite64(fileHandle, zone, rank, 1, 8, nodes);
    if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
  }

  for (iElem = 0; err == 0 && iElem < nParallelPris; iElem++) {
    nodes[0] = dataSorter->GetElemConnectivity(PRISM, iElem, 0);
    nodes[1] = dataSorter->GetElemConnectivity(PRISM, iElem, 1);
    nodes[2] = dataSorter->GetElemConnectivity(PRISM, iElem, 1);
    nodes[3] = dataSorter->GetElemConnectivity(PRISM, iElem, 2);
    nodes[4] = dataSorter->GetElemConnectivity(PRISM, iElem, 3);
    nodes[5] = dataSorter->GetElemConnectivity(PRISM, iElem, 4);
    nodes[6] = dataSorter->GetElemConnectivity(PRISM, iElem, 4);
    nodes[7] = dataSorter->GetElemConnectivity(PRISM, iElem, 5);
    err = tecZoneNodeMapWrite64(fileHandle, zone, rank, 1, 8, nodes);
    if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
  }

  for (iElem = 0; err == 0 && iElem < nParallelPyra; iElem++) {
    nodes[0] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 0);
    nodes[1] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 1);
    nodes[2] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 2);
    nodes[3] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 3);
    nodes[4] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 4);
    nodes[5] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 4);
    nodes[6] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 4);
    nodes[7] = dataSorter->GetElemConnectivity(PYRAMID, iElem, 4);
    err = tecZoneNodeMapWrite64(fileHandle, zone, rank, 1, 8, nodes);
    if (err) cout << rank << ": Error outputting Tecplot node values." << endl;
  }

#endif

  err = tecFileWriterClose(&fileHandle);
  if (err) cout << rank << ": Error finishing Tecplot file output." << endl;

#endif /* HAVE_TECIO */

  /*--- Compute and store the write time. ---*/

  stopTime = SU2_MPI::Wtime();

  usedTime = stopTime - startTime;

  fileSize = DetermineFilesize(filename);

  /*--- Compute and store the bandwidth ---*/

  bandwidth = fileSize / (1.0e6) / usedTime;
}

int64_t CTecplotBinaryFileWriter::GetHaloNodeNumber(unsigned long globalNodeNumber, unsigned long lastLocalNode,
                                                    vector<unsigned long> const& haloNodeList) {
  auto it = lower_bound(haloNodeList.begin(), haloNodeList.end(), globalNodeNumber);
  assert(it != haloNodeList.end());
  assert(*it == globalNodeNumber);
  /* When C++11 is universally available, replace the following mouthful with "auto" */
  iterator_traits<vector<unsigned long>::const_iterator>::difference_type offset = distance(haloNodeList.begin(), it);
  assert(offset >= 0);
  return (int64_t)(lastLocalNode + offset + 1);
}
