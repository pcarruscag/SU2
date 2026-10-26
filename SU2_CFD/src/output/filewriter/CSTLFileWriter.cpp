/*!
 * \file CSTLFileWriter.cpp
 * \brief STL Writer output class
 * \author T. Kattmann, T. Albring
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

#include "../../../include/output/filewriter/CSTLFileWriter.hpp"
#include "../../../include/output/filewriter/CParallelDataSorter.hpp"
#include <iomanip> // used for ofstream.precision(int)
#include <algorithm> // used for sort(...)


const string CSTLFileWriter::FILE_EXT = ".stl";


CSTLFileWriter::CSTLFileWriter(CParallelDataSorter *valDataSorter) :
  CFileWriter(valDataSorter, FILE_EXT){}


CSTLFileWriter::~CSTLFileWriter()= default;


void CSTLFileWriter::WriteData(string filename){

  /*--- We append the pre-defined suffix (extension) to the filename (prefix) ---*/
  filename.append(FILE_EXT);

  /*--- This Write_Data routine has 3 major parts where the first two are transfered in external functions:
    1. Prerequisite info: The parallel data-sorter distributes nodes of the primal mesh onto the processes
    (i.e. this step is only important for parallel excecution) and not elements. For the STL file the connectivity
    of the elements is broken/lost especially on the node-borders between processes. This information is
    re-processed in this first (cumbersome) step.
    2. The coordinate data for each node in a Triangle is successively written into a local array.
    Quadrilateral surface elements are split into 2 triangles. All local arrays are gathered on the MASTER_NODE.
    3. The MASTER_NODE only writes the data into a .stl file.
  ---*/

  /*--- 1. Re-process the element connectivity information and store that appropriatly such that
    this information can be accessed in step 2. It is copied from CTecplotBinaryFileWriter.cpp:WriteData() l.162 and mildly modified. ---*/
  ReprocessElementConnectivity();

  /*--- 2. Load the coordinate data succesively in an array. 3coordinates*3nodes = 9 consecutive
    su2doubles form a triangle ---*/
  GatherCoordData();

  /*--- 3. The master rank alone writes the surface STL file. ---*/
  unsigned short iPoint, iVar;
  unsigned long iProcessor, nProcessor = size, iElem, index;
  ofstream surfFile;

  if (rank == MASTER_NODE) {

    /*--- For information how an ASCII .stl file is structured: https://en.wikipedia.org/wiki/STL_(file_format)  ---*/
    /*--- Open the STL file and write the header line. ---*/
    surfFile.precision(6);

    surfFile.open(filename.c_str(), ios::out);
    surfFile << "solid SU2_output" << endl;

    /*--- Loop through all of the collected data and write each node's coordinate values. ---*/
    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      for (iElem = 0; iElem < buffRecvTriaCount[iProcessor]; iElem++) { // loops over nLocalTriaAll

        /*--- Write the coordinate data for each node in a triangle. ---*/
        /*--- Every tested software recomputes the normal anyway,
              such that this arbitray face normal does not matter.  ---*/
        surfFile << "facet normal " << 1 << " " << 2 << " " << 3 << endl;
        surfFile << "    outer loop" << endl; // 4 leading whitespaces

        for(iPoint = 0; iPoint < N_POINTS_TRIANGLE; iPoint++) {
          surfFile << "        vertex"; // 8 leading whitespaces
          index = iProcessor*maxNLocalTriaAll*N_POINTS_TRIANGLE*3 + iElem*N_POINTS_TRIANGLE*3 + iPoint*3;

          for (iVar = 0; iVar < 3; iVar++) {
            surfFile << " " <<  buffRecvCoords[index + iVar];
          }
          surfFile << endl;
        }//iPoint
        surfFile << "    endloop" << endl; // 4 leading whitespaces
        surfFile << "endfacet" << endl;
      }//iElem
    }//iProcessor

    /*--- Close the file. ---*/
    surfFile << "endsolid SU2_output" << endl;
    surfFile.close();

  }

  /*--- Free temporary memory. ---*/
  delete [] buffRecvCoords;
  delete [] buffRecvTriaCount;
}


void CSTLFileWriter::ReprocessElementConnectivity(){


  const vector<string>& fieldNames = dataSorter->GetFieldNames();

  /*--- Re-process the element connectivity information and store that appropriatly such that
    this information can be accessed in step 2. It is copied from CTecplotBinaryFileWriter.cpp +162 and mildly modified. ---*/

  unsigned long nParallelTria = dataSorter->GetnElem(TRIANGLE),
                nParallelQuad = dataSorter->GetnElem(QUADRILATERAL);
  unsigned short iVar;

  numNodesToReceive.resize(size, 0);
  valuesToReceiveDisplacements.resize(size);
  haloNodes.clear();
  sortedHaloNodes.clear();

  /* Gather a list of nodes we refer to but are not outputting, because they are not present on this rank. */
  for (unsigned long i = 0; i < nParallelTria * N_POINTS_TRIANGLE; ++i)
    if (dataSorter->FindProcessor(dataSorter->GetElemConnectivity(TRIANGLE, 0, i)-1) != rank)
      haloNodes.push_back(dataSorter->GetElemConnectivity(TRIANGLE, 0, i)-1);

  for (unsigned long i = 0; i < nParallelQuad * N_POINTS_QUADRILATERAL; ++i)
    if (dataSorter->FindProcessor(dataSorter->GetElemConnectivity(QUADRILATERAL, 0, i)-1) != rank)
      haloNodes.push_back(dataSorter->GetElemConnectivity(QUADRILATERAL, 0, i)-1);

  /* Sorted list of halo nodes for this MPI rank. */
  sortedHaloNodes.assign(haloNodes.begin(), haloNodes.end());
  sort(sortedHaloNodes.begin(), sortedHaloNodes.end());

  /*--- We effectively tack the halo nodes onto the end of the node list for this partition.
    TecIO will later replace them with references to nodes in neighboring partitions. */
  numHaloNodes = sortedHaloNodes.size();
  vector<long> neighborPartitions(max<unsigned long>(1, numHaloNodes));
  vector<long>      neighborNodes(max<unsigned long>(1, numHaloNodes));

  for(unsigned long i = 0; i < numHaloNodes; ++i) {
    int owningRank = dataSorter->FindProcessor(sortedHaloNodes[i]);
    unsigned long nodeNumber = sortedHaloNodes[i] - dataSorter->GetNodeBegin(owningRank);
    neighborPartitions[i] = owningRank;
    neighborNodes[i] = static_cast<long>(nodeNumber);
  }

  /* Gather halo node data. First, tell each rank how many nodes' worth of data we need from them. */
  for (unsigned long i = 0; i < numHaloNodes; ++i)
    ++numNodesToReceive[neighborPartitions[i]];
  numNodesToSend.resize(size);
  SU2_MPI::Alltoall(numNodesToReceive.data(), 1, MPI_INT, numNodesToSend.data(), 1, MPI_INT, SU2_MPI::GetComm());

  /* Now send the global node numbers whose data we need,
     and receive the same from all other ranks.
     Each rank has globally consecutive node numbers,
     so we can just parcel out sorted_halo_nodes for send. */
  nodesToSendDisplacements.resize(size);
  nodesToReceiveDisplacements.resize(size);
  nodesToSendDisplacements[0] = 0;
  nodesToReceiveDisplacements[0] = 0;

  for(int iRank = 1; iRank < size; ++iRank) {
    nodesToSendDisplacements[iRank]    = nodesToSendDisplacements[iRank - 1]    + numNodesToSend[iRank - 1];
    nodesToReceiveDisplacements[iRank] = nodesToReceiveDisplacements[iRank - 1] + numNodesToReceive[iRank - 1];
  }

  int totalNumNodesToSend = nodesToSendDisplacements[size - 1] + numNodesToSend[size - 1];

  nodesToSend.resize(max<int>(1, totalNumNodesToSend));
  /* The terminology gets a bit confusing here. We're sending the node numbers
     (sorted_halo_nodes) whose data we need to receive, and receiving
     lists of nodes whose data we need to send. */
  if (sortedHaloNodes.empty()) sortedHaloNodes.resize(1); /* Avoid crash. */
  SU2_MPI::Alltoallv(sortedHaloNodes.data(), numNodesToReceive.data(), nodesToReceiveDisplacements.data(), MPI_UNSIGNED_LONG,
                     nodesToSend.data(),     numNodesToSend.data(),    nodesToSendDisplacements.data(),    MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());

  /* Now actually send and receive the data */
  dataToSend.resize(max<unsigned long>(1, totalNumNodesToSend * fieldNames.size()));
  haloVarData.resize(max<unsigned long>(1, fieldNames.size() * numHaloNodes));
  numValuesToSend.resize(size);
  valuesToSendDisplacements.resize(size);
  numValuesToReceive.resize(size);
  unsigned long index = 0;

  for(int iRank = 0; iRank < size; ++iRank) {

    /* We send and receive GlobalField_Counter values per node. */
    numValuesToSend[iRank]              = numNodesToSend[iRank] * fieldNames.size();
    valuesToSendDisplacements[iRank]    = nodesToSendDisplacements[iRank] * fieldNames.size();
    numValuesToReceive[iRank]           = numNodesToReceive[iRank] * fieldNames.size();
    valuesToReceiveDisplacements[iRank] = nodesToReceiveDisplacements[iRank] * fieldNames.size();

    for(iVar = 0; iVar < fieldNames.size(); ++iVar) {
      for(int iNode = 0; iNode < numNodesToSend[iRank]; ++iNode) {
        unsigned long nodeOffset = nodesToSend[nodesToSendDisplacements[iRank] + iNode] - dataSorter->GetNodeBegin(rank);
        dataToSend[index++] = SU2_TYPE::GetValue(dataSorter->GetData(iVar,nodeOffset));
      }
    }

  }

  SU2_MPI::Alltoallv(dataToSend.data(),  numValuesToSend.data(),    valuesToSendDisplacements.data(),    MPI_DOUBLE,
                     haloVarData.data(), numValuesToReceive.data(), valuesToReceiveDisplacements.data(), MPI_DOUBLE,
                     SU2_MPI::GetComm());
}


void CSTLFileWriter::GatherCoordData(){

  /*--- 2. Load the coordinate data succesively in an array. 3coordinates*3nodes = 9 consecutive
    su2doubles form a triangle ---*/

  /*--- Routine to write the surface STL files (ASCII). We
   assume here that, as an ASCII file, it is safer to merge the
   surface data onto the master rank for writing for 2 reasons:
   (a) as a surface file, the amount of data should be much less
   than the volume solution, and (b) writing ASCII files in parallel
   requires serializing the IO calls with barriers, which ruins
   the performance at moderate to high rank counts. ---*/

  unsigned long nProcessor = size;

  /*--- Find the max number of surface vertices among all
   partitions so we can set up buffers. The master node will handle
   the writing of the STL file after gathering all of the data. ---*/

  unsigned long nLocalTria = dataSorter->GetnElem(TRIANGLE),
                nLocalQuad = dataSorter->GetnElem(QUADRILATERAL),
                nLocalTriaAll = nLocalTria + nLocalQuad*2; // Quad splitted into 2 tris

  if (rank == MASTER_NODE) buffRecvTriaCount = new unsigned long[nProcessor];

  /*--- Communicate the maximum of local triangles on any process to each partition and the number of local vertices on each partition
   to the master node with collective calls. ---*/

  SU2_MPI::Allreduce(&nLocalTriaAll, &maxNLocalTriaAll, 1,
                     MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());


  SU2_MPI::Gather(&nLocalTriaAll   , 1, MPI_UNSIGNED_LONG,
                  buffRecvTriaCount, 1, MPI_UNSIGNED_LONG,
                  MASTER_NODE, SU2_MPI::GetComm());

  /*--- Allocate buffer for send/recv of the coordinate data. Only the master rank allocates buffers for the recv. ---*/
  buffSendCoords = new su2double[maxNLocalTriaAll*N_POINTS_TRIANGLE*3]; /* Triangle has 3 Points with 3 coords each */
  if (rank == MASTER_NODE)
    buffRecvCoords = new su2double[nProcessor*maxNLocalTriaAll*N_POINTS_TRIANGLE*3];

  StoreCoordData(TRIANGLE,      nLocalTria, 0ul);
  StoreCoordData(QUADRILATERAL, nLocalQuad, nLocalTria*N_POINTS_TRIANGLE*3);

  /*--- Collective comms of the solution data and global IDs. ---*/
  SU2_MPI::Gather(buffSendCoords, static_cast<int>(maxNLocalTriaAll*N_POINTS_TRIANGLE*3), MPI_DOUBLE,
                  buffRecvCoords, static_cast<int>(maxNLocalTriaAll*N_POINTS_TRIANGLE*3), MPI_DOUBLE,
                  MASTER_NODE, SU2_MPI::GetComm());

  /*--- Free temporary memory. ---*/
  delete [] buffSendCoords;
}


void CSTLFileWriter::StoreCoordData(enum GeoType elemType,
                                    unsigned long nLocalElements,
                                    unsigned long startIndex) {

  unsigned long globalNodeNumber, localNodeNumber, iElem, index = startIndex;

  /*--- Create a node list that defines in which order the element points form a triangle. ---*/
  vector<unsigned short> nodeList;
  switch (elemType) {
    case TRIANGLE:
      nodeList.insert(nodeList.end(), {0,1,2} ); break;
    case QUADRILATERAL:
      /*--- Quads split into two Triangles. Assumes either clock- or counterclockwise rotation ---*/
      nodeList.insert(nodeList.end(), {0,1,3, 1,2,3} ); break;
    default:
      SU2_MPI::Error("Unsupported element type for the STL writer." , CURRENT_FUNCTION); break;
  }

  /*--- Write Triangle-Point-Coordinates subsequently in a local send buffer. ---*/
  for (iElem = 0; iElem < nLocalElements; iElem++) {
    for (auto node : nodeList) {
      globalNodeNumber = dataSorter->GetElemConnectivity(elemType, iElem, node) - 1;
      localNodeNumber = globalNodeNumber - dataSorter->GetNodeBegin(rank);

      for (auto iVar = 0; iVar < 3; iVar++){
        if (dataSorter->FindProcessor(globalNodeNumber) == rank) {
          buffSendCoords[index] = dataSorter->GetData(iVar, localNodeNumber);
        } else {
          buffSendCoords[index] = GetHaloNodeValue(globalNodeNumber, iVar);
        }

        index++;
      }//iVar
    }//node
  }//iElem
}


passivedouble CSTLFileWriter::GetHaloNodeValue(unsigned long globalNodeNumber, unsigned short iVar) {

  auto it = lower_bound(sortedHaloNodes.begin(), sortedHaloNodes.end(), globalNodeNumber);
  int offset = distance(sortedHaloNodes.begin(), it);
  int id = 0;

  for (int iRank = 0; iRank < size; ++iRank) {
    for (int i = 0; i < numNodesToReceive[iRank]; i++){
      int displ = valuesToReceiveDisplacements[iRank] + numNodesToReceive[iRank]*iVar;
      if (id == offset)
        return haloVarData[displ+i];
      id++;
    }
  }

  SU2_MPI::Error("STL File-Writer: Halo node not found.", CURRENT_FUNCTION);
  return 0.0;
}
