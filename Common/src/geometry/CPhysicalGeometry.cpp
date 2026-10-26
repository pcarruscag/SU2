/*!
 * \file CPhysicalGeometry.cpp
 * \brief Implementation of the physical geometry class.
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

#include "../../include/geometry/CPhysicalGeometry.hpp"
#include "../../include/adt/CADTPointsOnlyClass.hpp"
#include "../../include/toolboxes/printing_toolbox.hpp"
#include "../../include/toolboxes/CLinearPartitioner.hpp"
#include "../../include/toolboxes/C1DInterpolation.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"
#include "../../include/geometry/meshreader/CSU2ASCIIMeshReaderFEM.hpp"
#include "../../include/geometry/meshreader/CSU2ASCIIMeshReaderFVM.hpp"
#include "../../include/geometry/meshreader/CSU2BinaryMeshReaderFEM.hpp"
#include "../../include/geometry/meshreader/CSU2BinaryMeshReaderFVM.hpp"
#include "../../include/geometry/meshreader/CCGNSMeshReaderFVM.hpp"
#include "../../include/geometry/meshreader/CCGNSMeshReaderFEM.hpp"
#include "../../include/geometry/meshreader/CRectangularMeshReaderFEM.hpp"
#include "../../include/geometry/meshreader/CRectangularMeshReaderFVM.hpp"
#include "../../include/geometry/meshreader/CBoxMeshReaderFEM.hpp"
#include "../../include/geometry/meshreader/CBoxMeshReaderFVM.hpp"

#include "../../include/geometry/primal_grid/CPrimalGrid.hpp"
#include "../../include/geometry/primal_grid/CLine.hpp"
#include "../../include/geometry/primal_grid/CTriangle.hpp"
#include "../../include/geometry/primal_grid/CQuadrilateral.hpp"
#include "../../include/geometry/primal_grid/CTetrahedron.hpp"
#include "../../include/geometry/primal_grid/CHexahedron.hpp"
#include "../../include/geometry/primal_grid/CPyramid.hpp"
#include "../../include/geometry/primal_grid/CPrism.hpp"
#include "../../include/geometry/primal_grid/CVertexMPI.hpp"

#include "../../../Common/include/tracy_structure.hpp"

#include <sys/types.h>
#include <sys/stat.h>
#include <iterator>
#include <unordered_set>
#include <queue>
#ifdef _MSC_VER
#include <direct.h>
#endif

CPhysicalGeometry::CPhysicalGeometry() : CGeometry() {}

CPhysicalGeometry::CPhysicalGeometry(CConfig* config, unsigned short iZone, unsigned short valNZone) : CGeometry() {
  edgeColorGroupSize = config->GetEdgeColoringGroupSize();

  string textLine, markerTag;
  ifstream meshFile;
  unsigned short iDim, iMarker, iNodes;
  unsigned long iPoint, iElemBound;
  nZone = valNZone;
  ofstream boundaryFile;
  string gridMarker;

  string valMeshFilename = config->GetMeshFileName();
  unsigned short valFormat = config->GetMeshFileFormat();

  /*--- Check for a valid mesh format ---*/

  switch (valFormat) {
    case SU2:
    case SU2_BIN:
    case CGNS_GRID:
    case RECTANGLE:
    case BOX:
      ReadMesh(config, valMeshFilename, iZone, valNZone);
      break;
    default:
      SU2_MPI::Error("Unrecognized mesh format specified!", CURRENT_FUNCTION);
      break;
  }

  /*--- After reading the mesh, assert that the dimension is equal to 2 or 3. ---*/

  assert(((nDim == 2) || (nDim == 3)) && "There shall be bugs.");

  /*--- Loop over the points element to re-scale the mesh, and plot it (only SU2_CFD) ---*/

  if (config->GetKindSU2() == Su2Component::SU2_CFD) {
    /*--- The US system uses feet, but SU2 assumes that the grid is in inches ---*/

    if (config->GetSystemMeasurements() == US) {
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        for (iDim = 0; iDim < nDim; iDim++) {
          nodes->SetCoord(iPoint, iDim, nodes->GetCoord(iPoint, iDim) / 12.0);
        }
      }
    }
  }

  /*--- If SU2_DEF then write a file with the boundary information ---*/

  if ((config->GetKindSU2() == Su2Component::SU2_DEF) && (rank == MASTER_NODE)) {
    string str = "boundary";

    str = config->GetMultizoneFileName(str, iZone, ".dat");

    /*--- Open .su2 grid file ---*/

    boundaryFile.open(str.c_str(), ios::out);

    /*--- Loop through and write the boundary info ---*/

    boundaryFile << "NMARK= " << nMarker << endl;

    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      gridMarker = config->GetMarkerAllTagBound(iMarker);
      boundaryFile << "MARKER_TAG= " << gridMarker << endl;
      boundaryFile << "MARKER_ELEMS= " << nElemBound[iMarker] << endl;
      boundaryFile << "SEND_TO= " << config->GetMarkerAllSendRecv(iMarker) << endl;
      if (nDim == 2) {
        for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
          boundaryFile << bound[iMarker][iElemBound]->GetVTKType() << "\t";
          for (iNodes = 0; iNodes < bound[iMarker][iElemBound]->GetnNodes(); iNodes++)
            boundaryFile << bound[iMarker][iElemBound]->GetNode(iNodes) << "\t";

          if (bound[iMarker][iElemBound]->GetVTKType() == VERTEX) {
            boundaryFile << bound[iMarker][iElemBound]->GetRotationType() << "\t";
          }
          boundaryFile << iElemBound << endl;
        }
      }

      if (nDim == 3) {
        for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
          boundaryFile << bound[iMarker][iElemBound]->GetVTKType() << "\t";
          for (iNodes = 0; iNodes < bound[iMarker][iElemBound]->GetnNodes(); iNodes++)
            boundaryFile << bound[iMarker][iElemBound]->GetNode(iNodes) << "\t";

          if (bound[iMarker][iElemBound]->GetVTKType() == VERTEX) {
            boundaryFile << bound[iMarker][iElemBound]->GetRotationType() << "\t";
          }
          boundaryFile << iElemBound << endl;
        }
      }
    }

    boundaryFile.close();
  }

  /*--- If the gradient smoothing solver is active, allocate space for the sensitivity and initialize. ---*/
  if (config->GetSmoothGradient()) {
    sensitivity.resize(nPoint, nDim) = su2double(0.0);
  }
}

CPhysicalGeometry::CPhysicalGeometry(CGeometry* geometry, CConfig* config) : CGeometry() {
  edgeColorGroupSize = config->GetEdgeColoringGroupSize();

  /*--- The new geometry class has the same problem dimension/zone. ---*/

  nDim = geometry->GetnDim();
  nZone = geometry->GetnZone();

  /*--- Recompute the linear partitioning offsets. ---*/

  PrepareOffsets(geometry->GetGlobalNPoint());

  /*--- Communicate the coloring data so that each rank has a complete set
   of colors for all points that reside on it, including repeats. ---*/

  if ((rank == MASTER_NODE) && (size != SINGLE_NODE)) cout << "Distributing ParMETIS coloring." << endl;

  DistributeColoring(config, geometry);

  /*--- Redistribute the points to all ranks based on the coloring. ---*/

  if ((rank == MASTER_NODE) && (size != SINGLE_NODE)) cout << "Rebalancing vertices." << endl;

  DistributePoints(config, geometry);

  /*--- Distribute the element information to all ranks based on coloring. ---*/

  if ((rank == MASTER_NODE) && (size != SINGLE_NODE)) cout << "Rebalancing volume element connectivity." << endl;

  DistributeVolumeConnectivity(config, geometry, TRIANGLE);
  DistributeVolumeConnectivity(config, geometry, QUADRILATERAL);
  DistributeVolumeConnectivity(config, geometry, TETRAHEDRON);
  DistributeVolumeConnectivity(config, geometry, HEXAHEDRON);
  DistributeVolumeConnectivity(config, geometry, PRISM);
  DistributeVolumeConnectivity(config, geometry, PYRAMID);

  /*--- Distribute the marker information to all ranks based on coloring. ---*/

  if ((rank == MASTER_NODE) && (size != SINGLE_NODE)) cout << "Rebalancing markers and surface elements." << endl;

  /*--- First, perform a linear partitioning of the marker information, as
   the grid readers currently store all boundary information on the master
   rank. In the future, this process can be moved directly into the grid
   reader to avoid reading the markers to the master rank alone at first. ---*/

  DistributeMarkerTags(config, geometry);
  PartitionSurfaceConnectivity(config, geometry, LINE);
  PartitionSurfaceConnectivity(config, geometry, TRIANGLE);
  PartitionSurfaceConnectivity(config, geometry, QUADRILATERAL);

  /*--- Once the markers are distributed according to the linear partitioning
   of the grid points, we can use similar techniques as above for distributing
   the surface element connectivity. ---*/

  DistributeSurfaceConnectivity(config, geometry, LINE);
  DistributeSurfaceConnectivity(config, geometry, TRIANGLE);
  DistributeSurfaceConnectivity(config, geometry, QUADRILATERAL);

  /*--- Reduce the total number of elements that we have on each rank. ---*/

  nLocalElem = (nLocalTria + nLocalQuad + nLocalTetr + nLocalHexa + nLocalPris + nLocalPyra);
  nLocalBoundElem = nLocalLine + nLocalBoundTria + nLocalBoundQuad;

  SU2_MPI::Allreduce(&nLocalElem, &nGlobalElem, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nLocalBoundElem, &nGlobalBoundElem, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  /*--- With the distribution of all points, elements, and markers based
   on the ParMETIS coloring complete, as a final step, load this data into
   our geometry class data structures. ---*/

  LoadPoints(config, geometry);
  LoadVolumeElements(config, geometry);
  LoadSurfaceElements(config, geometry);

  /*--- If the gradient smoothing solver is active, allocate space for the sensitivity and initialize. ---*/
  if (config->GetSmoothGradient()) {
    sensitivity.resize(nPoint, nDim) = su2double(0.0);
  }

  /*--- Free memory associated with the partitioning of points and elems. ---*/

  decltype(neighbors)().swap(neighbors);
  decltype(colorList)().swap(colorList);

  delete[] localPoints;
  delete[] localColors;
  delete[] localCoords;

  delete[] connLineLinear;
  delete[] connBoundTriaLinear;
  delete[] connBoundQuadLinear;

  delete[] connLine;
  delete[] connBoundTria;
  delete[] connBoundQuad;
  delete[] connTria;
  delete[] connQuad;
  delete[] connTetr;
  delete[] connHexa;
  delete[] connPris;
  delete[] connPyra;

  delete[] idLine;
  delete[] idBoundTria;
  delete[] idBoundQuad;
  delete[] idLineLinear;
  delete[] idBoundTriaLinear;
  delete[] idBoundQuadLinear;

  delete[] idTria;
  delete[] idQuad;
  delete[] idTetr;
  delete[] idHexa;
  delete[] idPris;
  delete[] idPyra;

  delete[] elemIDLine;
  delete[] elemIDBoundTria;
  delete[] elemIDBoundQuad;
  delete[] elemIDLineLinear;
  delete[] elemIDBoundTriaLinear;
  delete[] elemIDBoundQuadLinear;
}

CPhysicalGeometry::~CPhysicalGeometry() {
  delete[] localToGlobalPoint;

  /*--- Free up memory from turbomachinery performance computation  ---*/

  unsigned short iMarker;
  if (tangGridVelIn != nullptr) {
    for (iMarker = 0; iMarker < nTurboPerf; iMarker++)
      if (tangGridVelIn[iMarker] != nullptr) delete[] tangGridVelIn[iMarker];
    delete[] tangGridVelIn;
  }
  if (spanAreaIn != nullptr) {
    for (iMarker = 0; iMarker < nTurboPerf; iMarker++)
      if (spanAreaIn[iMarker] != nullptr) delete[] spanAreaIn[iMarker];
    delete[] spanAreaIn;
  }
  if (turboRadiusIn != nullptr) {
    for (iMarker = 0; iMarker < nTurboPerf; iMarker++)
      if (turboRadiusIn[iMarker] != nullptr) delete[] turboRadiusIn[iMarker];
    delete[] turboRadiusIn;
  }
  if (tangGridVelOut != nullptr) {
    for (iMarker = 0; iMarker < nTurboPerf; iMarker++)
      if (tangGridVelOut[iMarker] != nullptr) delete[] tangGridVelOut[iMarker];
    delete[] tangGridVelOut;
  }
  if (spanAreaOut != nullptr) {
    for (iMarker = 0; iMarker < nTurboPerf; iMarker++)
      if (spanAreaOut[iMarker] != nullptr) delete[] spanAreaOut[iMarker];
    delete[] spanAreaOut;
  }
  if (turboRadiusOut != nullptr) {
    for (iMarker = 0; iMarker < nTurboPerf; iMarker++)
      if (turboRadiusOut[iMarker] != nullptr) delete[] turboRadiusOut[iMarker];
    delete[] turboRadiusOut;
  }

  /*--- Free up memory from turbomachinery computations
   * If there are send/receive boundaries, nMarker isn't the same number
   * as in the constructor. There must be an explicit check to ensure
   * that iMarker doesn't point us to memory that was never allocated. ---*/

  unsigned short iSpan, iVertex;
  if (turbovertex != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (markerAllSendRecv[iMarker] == 0 && turbovertex[iMarker] != nullptr) {
        for (iSpan = 0; iSpan < nSpanSectionsByMarker[iMarker]; iSpan++) {
          if (turbovertex[iMarker][iSpan] != nullptr) {
            for (iVertex = 0; iVertex < nVertexSpan[iMarker][iSpan]; iVertex++)
              if (turbovertex[iMarker][iSpan][iVertex] != nullptr) delete turbovertex[iMarker][iSpan][iVertex];
            delete[] turbovertex[iMarker][iSpan];
          }
        }
        delete[] turbovertex[iMarker];
      }
    }
    delete[] turbovertex;
  }
  if (averageTurboNormal != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (markerAllSendRecv[iMarker] == 0 && averageTurboNormal[iMarker] != nullptr) {
        for (iSpan = 0; iSpan < nSpanSectionsByMarker[iMarker] + 1; iSpan++)
          delete[] averageTurboNormal[iMarker][iSpan];
        delete[] averageTurboNormal[iMarker];
      }
    }
    delete[] averageTurboNormal;
  }
  if (averageNormal != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (markerAllSendRecv[iMarker] == 0 && averageNormal[iMarker] != nullptr) {
        for (iSpan = 0; iSpan < nSpanSectionsByMarker[iMarker] + 1; iSpan++) delete[] averageNormal[iMarker][iSpan];
        delete[] averageNormal[iMarker];
      }
    }
    delete[] averageNormal;
  }
  if (averageGridVel != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (markerAllSendRecv[iMarker] == 0 && averageGridVel[iMarker] != nullptr) {
        for (iSpan = 0; iSpan < nSpanSectionsByMarker[iMarker] + 1; iSpan++) delete[] averageGridVel[iMarker][iSpan];
        delete[] averageGridVel[iMarker];
      }
    }
    delete[] averageGridVel;
  }

  if (averageTangGridVel != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && averageTangGridVel[iMarker] != nullptr)
        delete[] averageTangGridVel[iMarker];
    delete[] averageTangGridVel;
  }
  if (spanArea != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && spanArea[iMarker] != nullptr) delete[] spanArea[iMarker];
    delete[] spanArea;
  }
  if (turboRadius != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && turboRadius[iMarker] != nullptr) delete[] turboRadius[iMarker];
    delete[] turboRadius;
  }
  if (maxAngularCoord != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && maxAngularCoord[iMarker] != nullptr) delete[] maxAngularCoord[iMarker];
    delete[] maxAngularCoord;
  }
  if (minAngularCoord != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && minAngularCoord[iMarker] != nullptr) delete[] minAngularCoord[iMarker];
    delete[] minAngularCoord;
  }
  if (minRelAngularCoord != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && minRelAngularCoord[iMarker] != nullptr)
        delete[] minRelAngularCoord[iMarker];
    delete[] minRelAngularCoord;
  }

  delete[] nSpanWiseSections;
  delete[] nSpanSectionsByMarker;
  if (spanWiseValue != nullptr) {
    for (iMarker = 0; iMarker < 2; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && spanWiseValue[iMarker] != nullptr) delete[] spanWiseValue[iMarker];
    delete[] spanWiseValue;
  }
  if (nVertexSpan != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && nVertexSpan[iMarker] != nullptr) delete[] nVertexSpan[iMarker];
    delete[] nVertexSpan;
  }
  if (nTotVertexSpan != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++)
      if (markerAllSendRecv[iMarker] == 0 && nTotVertexSpan[iMarker] != nullptr) delete[] nTotVertexSpan[iMarker];
    delete[] nTotVertexSpan;
  }
}

void CPhysicalGeometry::SetGlobalToLocalPoint() {
  globalToLocalPoint.clear();
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    globalToLocalPoint[nodes->GetGlobalIndex(iPoint)] = iPoint;
  }
}

void CPhysicalGeometry::DistributeColoring(const CConfig* config, CGeometry* geometry) {
  /*--- To start, each linear partition carries the color only for the
   owned nodes (nPoint), but we have repeated elems on each linear partition.
   We need to complete the coloring information such that the repeated
   points on each rank also have their color values. ---*/

  unsigned short iNode, jNode;
  unsigned long iPoint, iNeighbor, jPoint, iElem, iProcessor;

  unordered_set<unsigned long> pointMap;

  SU2_MPI::Request *colorSendReq = nullptr, *idSendReq = nullptr;
  SU2_MPI::Request *colorRecvReq = nullptr, *idRecvReq = nullptr;
  int iProc, iSend, iRecv, myStart, myFinal;

  /*--- Get a linear partitioner to track the partition counts. ---*/

  CLinearPartitioner pointPartitioner(geometry->GetGlobalNPoint(), 0);

  /*--- First, create a complete map of the points on this rank (excluding
   repeats) and their neighbors so that we can efficiently loop through the
   points and decide how to distribute the colors. ---*/

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    for (iNode = 0; iNode < geometry->elem[iElem]->GetnNodes(); iNode++) {
      iPoint = geometry->elem[iElem]->GetNode(iNode);
      pointMap.insert(iPoint);
    }
  }

  /*--- Error check to ensure that the number of points found for this
   rank matches the number in the mesh file (in serial). ---*/

  if ((size == SINGLE_NODE) && (pointMap.size() < geometry->GetnPoint())) {
    SU2_MPI::Error(string("Mismatch between NPOIN and number of points") + string(" listed in mesh file.\n") +
                       string("Please check the mesh file for correctness.\n"),
                   CURRENT_FUNCTION);
  }

  /*--- Create a global to local mapping that includes the unowned points. ---*/

  unordered_map<unsigned long, unsigned long> global2Local;
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    global2Local[geometry->nodes->GetGlobalIndex(iPoint)] = iPoint;
  }

  /*--- Find extra points that carry an index higher than nPoint. ---*/

  jPoint = geometry->GetnPoint();
  for (auto iPoint : pointMap) {
    if ((iPoint < pointPartitioner.GetFirstIndexOnRank(rank)) ||
        (iPoint >= pointPartitioner.GetLastIndexOnRank(rank))) {
      global2Local[iPoint] = jPoint;
      jPoint++;
    }
  }

  /*--- Now create the neighbor list for each owned node (self-inclusive). ---*/

  neighbors.clear();
  neighbors.resize(pointMap.size());
  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    for (iNode = 0; iNode < geometry->elem[iElem]->GetnNodes(); iNode++) {
      iPoint = global2Local[geometry->elem[iElem]->GetNode(iNode)];
      for (jNode = 0; jNode < geometry->elem[iElem]->GetnNodes(); jNode++) {
        jPoint = geometry->elem[iElem]->GetNode(jNode);
        neighbors[iPoint].push_back(jPoint);
      }
    }
  }

  /*--- Post-process the neighbor lists. ---*/

  for (iPoint = 0; iPoint < pointMap.size(); iPoint++) {
    sort(neighbors[iPoint].begin(), neighbors[iPoint].end());
    auto it = unique(neighbors[iPoint].begin(), neighbors[iPoint].end());
    neighbors[iPoint].resize(it - neighbors[iPoint].begin());
  }

  /*--- Prepare structures for communication. ---*/

  int* nPointSend = new int[size + 1];
  nPointSend[0] = 0;
  int* nPointRecv = new int[size + 1];
  nPointRecv[0] = 0;
  int* nPointFlag = new int[size];

  for (iProc = 0; iProc < size; iProc++) {
    nPointSend[iProc] = 0;
    nPointRecv[iProc] = 0;
    nPointFlag[iProc] = -1;
  }
  nPointSend[size] = 0;
  nPointRecv[size] = 0;

  /*--- Loop over the owned points and check all the neighbors for unowned
   points. The colors of all owned points will be communicated to any ranks
   that will require them, which is due to the repeated points/elements
   that were needed to perform the coloring. ---*/

  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    for (iNeighbor = 0; iNeighbor < neighbors[iPoint].size(); iNeighbor++) {
      /*--- Global ID of the neighbor ---*/

      jPoint = neighbors[iPoint][iNeighbor];

      /*--- Search for the processor that owns this neighbor. ---*/

      iProcessor = pointPartitioner.GetRankContainingIndex(jPoint);

      /*--- If we have not visited this node yet, increment our
       number of points that must be sent to a particular proc. ---*/

      if (nPointFlag[iProcessor] != static_cast<int>(iPoint)) {
        nPointFlag[iProcessor] = static_cast<int>(iPoint);
        nPointSend[iProcessor + 1]++;
      }
    }
  }

  /*--- Communicate the number of nodes to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many points it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nPointSend[1]), 1, MPI_INT, &(nPointRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send colors. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (iProc = 0; iProc < size; iProc++) nPointFlag[iProc] = -1;

  for (iProc = 0; iProc < size; iProc++) {
    if ((iProc != rank) && (nPointSend[iProc + 1] > 0)) nSends++;
    if ((iProc != rank) && (nPointRecv[iProc + 1] > 0)) nRecvs++;

    nPointSend[iProc + 1] += nPointSend[iProc];
    nPointRecv[iProc + 1] += nPointRecv[iProc];
  }

  /*--- Allocate arrays for sending the global ID. ---*/

  auto* idSend = new unsigned long[nPointSend[size]];
  for (iSend = 0; iSend < nPointSend[size]; iSend++) idSend[iSend] = 0;

  /*--- Allocate memory to hold the colors that we are sending. ---*/

  auto* colorSend = new unsigned long[nPointSend[size]];
  for (iSend = 0; iSend < nPointSend[size]; iSend++) colorSend[iSend] = 0;

  /*--- Create an index variable to keep track of our index
   positions as we load up the send buffer. ---*/

  auto* index = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) index[iProc] = nPointSend[iProc];

  /*--- Now load up our buffers with the Global IDs and colors. ---*/

  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    for (iNeighbor = 0; iNeighbor < neighbors[iPoint].size(); iNeighbor++) {
      /*--- Global ID of the neighbor ---*/

      jPoint = neighbors[iPoint][iNeighbor];

      /*--- Search for the processor that owns this neighbor ---*/

      iProcessor = pointPartitioner.GetRankContainingIndex(jPoint);

      /*--- If we have not visited this node yet, increment our
       counters and load up the global ID and color. ---*/

      if (nPointFlag[iProcessor] != static_cast<int>(iPoint)) {
        nPointFlag[iProcessor] = static_cast<int>(iPoint);
        unsigned long nn = index[iProcessor];

        /*--- Load the data values. ---*/

        idSend[nn] = geometry->nodes->GetGlobalIndex(iPoint);
        colorSend[nn] = geometry->nodes->GetColor(iPoint);

        /*--- Increment the index by the message length ---*/

        index[iProcessor]++;
      }
    }
  }

  /*--- Free memory after loading up the send buffer. ---*/

  delete[] index;

  /*--- Allocate the memory that we need for receiving the conn
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  auto* colorRecv = new unsigned long[nPointRecv[size]];
  for (iRecv = 0; iRecv < nPointRecv[size]; iRecv++) colorRecv[iRecv] = 0;

  auto* idRecv = new unsigned long[nPointRecv[size]];
  for (iRecv = 0; iRecv < nPointRecv[size]; iRecv++) idRecv[iRecv] = 0;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nSends > 0) {
    colorSendReq = new SU2_MPI::Request[nSends];
    idSendReq = new SU2_MPI::Request[nSends];
  }
  if (nRecvs > 0) {
    colorRecvReq = new SU2_MPI::Request[nRecvs];
    idRecvReq = new SU2_MPI::Request[nRecvs];
  }

  /*--- Launch the non-blocking sends and receives. ---*/

  InitiateCommsAll(colorSend, nPointSend, colorSendReq, colorRecv, nPointRecv, colorRecvReq, 1,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(idSend, nPointSend, idSendReq, idRecv, nPointRecv, idRecvReq, 1, CommType::UNSIGNED_LONG);

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  iRecv = nPointRecv[rank];
  myStart = nPointSend[rank];
  myFinal = nPointSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    colorRecv[iRecv] = colorSend[iSend];
    idRecv[iRecv] = idSend[iSend];
    iRecv++;
  }

  /*--- Complete the non-blocking communications. ---*/

  CompleteCommsAll(nSends, colorSendReq, nRecvs, colorRecvReq);
  CompleteCommsAll(nSends, idSendReq, nRecvs, idRecvReq);

  /*--- Store the complete color map for this rank in class data. Now,
   each rank has a color value for all owned nodes as well as any repeated
   grid points on the rank. Note that there may be repeats that are
   communicated in the routine above, but since we are storing in a map,
   it will simply overwrite the same entries. ---*/

  for (iRecv = 0; iRecv < nPointRecv[size]; iRecv++) {
    colorList[idRecv[iRecv]] = colorRecv[iRecv];
  }

  /*--- Free temporary memory from communications ---*/

  delete[] colorSendReq;
  delete[] idSendReq;

  delete[] colorRecvReq;
  delete[] idRecvReq;

  delete[] colorSend;
  delete[] colorRecv;
  delete[] idSend;
  delete[] idRecv;
  delete[] nPointRecv;
  delete[] nPointSend;
  delete[] nPointFlag;
}

void CPhysicalGeometry::DistributeVolumeConnectivity(const CConfig* config, CGeometry* geometry,
                                                     unsigned short elemType) {
  unsigned short nodesPerElement = 0;

  unsigned long iProcessor;
  unsigned long iElem, iNode, jNode, nElemTotal = 0, globalIndex;
  unsigned long* connElem = nullptr;
  unsigned long* idElems = nullptr;

  SU2_MPI::Request *connSendReq = nullptr, *idSendReq = nullptr;
  SU2_MPI::Request *connRecvReq = nullptr, *idRecvReq = nullptr;
  int iProc, iSend, iRecv, myStart, myFinal;

  /*--- Store the number of nodes per this element type. ---*/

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
      nodesPerElement = 0;
      SU2_MPI::Error("Unrecognized element type.", CURRENT_FUNCTION);
      break;
  }

  /*--- Prepare a mapping for local to global element index. ---*/

  vector<unsigned long> local2GlobalElem(geometry->globalToLocalElem.size());

  for (auto p : geometry->globalToLocalElem) {
    local2GlobalElem[p.second] = p.first;
  }

  /*--- We start with the connectivity distributed across all procs in a
   linear partitioning. We need to loop through our local partition
   and decide how many elements we must send to each other rank in order to
   have all elements distributed according to the ParMETIS coloring. ---*/

  int* nElemSend = new int[size + 1];
  nElemSend[0] = 0;
  int* nElemRecv = new int[size + 1];
  nElemRecv[0] = 0;
  int* nElemFlag = new int[size];

  for (iProc = 0; iProc < size; iProc++) {
    nElemSend[iProc] = 0;
    nElemRecv[iProc] = 0;
    nElemFlag[iProc] = -1;
  }
  nElemSend[size] = 0;
  nElemRecv[size] = 0;

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    if (geometry->elem[iElem]->GetVTKType() == elemType) {
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        /*--- Get the index of the current point. ---*/

        globalIndex = geometry->elem[iElem]->GetNode(iNode);

        /*--- We have the color stored in a map for all local points. ---*/

        iProcessor = colorList[globalIndex];

        /*--- If we have not visited this element yet, increment our
         number of elements that must be sent to a particular proc. ---*/

        if ((nElemFlag[iProcessor] != static_cast<int>(iElem))) {
          nElemFlag[iProcessor] = static_cast<int>(iElem);
          nElemSend[iProcessor + 1]++;
        }
      }
    }
  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nElemSend[1]), 1, MPI_INT, &(nElemRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (iProc = 0; iProc < size; iProc++) nElemFlag[iProc] = -1;

  for (iProc = 0; iProc < size; iProc++) {
    if ((iProc != rank) && (nElemSend[iProc + 1] > 0)) nSends++;
    if ((iProc != rank) && (nElemRecv[iProc + 1] > 0)) nRecvs++;

    nElemSend[iProc + 1] += nElemSend[iProc];
    nElemRecv[iProc + 1] += nElemRecv[iProc];
  }

  /*--- Allocate memory to hold the connectivity and element IDs
   that we are sending. ---*/

  unsigned long* connSend = nullptr;
  connSend = new unsigned long[nodesPerElement * nElemSend[size]];
  for (iSend = 0; iSend < nodesPerElement * nElemSend[size]; iSend++) connSend[iSend] = 0;

  /*--- Allocate arrays for storing element global index. ---*/

  auto* idSend = new unsigned long[nElemSend[size]];
  for (iSend = 0; iSend < nElemSend[size]; iSend++) idSend[iSend] = 0;

  /*--- Create an index variable to keep track of our index
   position as we load up the send buffer. ---*/

  auto* index = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) index[iProc] = nodesPerElement * nElemSend[iProc];

  auto* idIndex = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) idIndex[iProc] = nElemSend[iProc];

  /*--- Loop through our elements and load the elems and their
   additional data that we will send to the other procs. ---*/

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    if (geometry->elem[iElem]->GetVTKType() == elemType) {
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        /*--- Get the index of the current point. ---*/

        globalIndex = geometry->elem[iElem]->GetNode(iNode);

        /*--- We have the color stored in a map for all local points. ---*/

        iProcessor = colorList[globalIndex];

        /*--- Load connectivity and IDs into the buffer for sending ---*/

        if (nElemFlag[iProcessor] != static_cast<int>(iElem)) {
          nElemFlag[iProcessor] = static_cast<int>(iElem);
          unsigned long nn = index[iProcessor];
          unsigned long mm = idIndex[iProcessor];

          /*--- Load the connectivity values. Note that elements are already
          stored directly based on their global index for the nodes.---*/

          for (jNode = 0; jNode < nodesPerElement; jNode++) {
            connSend[nn] = geometry->elem[iElem]->GetNode(jNode);
            nn++;
          }

          /*--- Global ID for this element. ---*/

          idSend[mm] = local2GlobalElem[iElem];

          /*--- Increment the index by the message length ---*/

          index[iProcessor] += nodesPerElement;
          idIndex[iProcessor]++;
        }
      }
    }
  }

  /*--- Free memory after loading up the send buffer. ---*/

  delete[] index;
  delete[] idIndex;

  /*--- Allocate the memory that we need for receiving the
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  unsigned long* connRecv = nullptr;
  connRecv = new unsigned long[nodesPerElement * nElemRecv[size]];
  for (iRecv = 0; iRecv < nodesPerElement * nElemRecv[size]; iRecv++) connRecv[iRecv] = 0;

  auto* idRecv = new unsigned long[nElemRecv[size]];
  for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) idRecv[iRecv] = 0;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nSends > 0) {
    connSendReq = new SU2_MPI::Request[nSends];
    idSendReq = new SU2_MPI::Request[nSends];
  }
  if (nRecvs > 0) {
    connRecvReq = new SU2_MPI::Request[nRecvs];
    idRecvReq = new SU2_MPI::Request[nRecvs];
  }

  /*--- Launch the non-blocking sends and receives. ---*/

  InitiateCommsAll(connSend, nElemSend, connSendReq, connRecv, nElemRecv, connRecvReq, nodesPerElement,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(idSend, nElemSend, idSendReq, idRecv, nElemRecv, idRecvReq, 1, CommType::UNSIGNED_LONG);

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  iRecv = nodesPerElement * nElemRecv[rank];
  myStart = nodesPerElement * nElemSend[rank];
  myFinal = nodesPerElement * nElemSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    connRecv[iRecv] = connSend[iSend];
    iRecv++;
  }

  iRecv = nElemRecv[rank];
  myStart = nElemSend[rank];
  myFinal = nElemSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    idRecv[iRecv] = idSend[iSend];
    iRecv++;
  }

  /*--- Complete the non-blocking communications. ---*/

  CompleteCommsAll(nSends, connSendReq, nRecvs, connRecvReq);
  CompleteCommsAll(nSends, idSendReq, nRecvs, idRecvReq);

  /*--- Store the connectivity for this rank in the proper structure
   It will be loaded into the geometry objects in a later step. ---*/

  if (nElemRecv[size] > 0) {
    connElem = new unsigned long[nodesPerElement * nElemRecv[size]];
    int count = 0;
    nElemTotal = 0;
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      nElemTotal++;
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        connElem[count] = connRecv[iRecv * nodesPerElement + iNode];
        count++;
      }
    }
  }

  /*--- Store the global element IDs too. ---*/

  if (nElemRecv[size] > 0) {
    idElems = new unsigned long[nElemRecv[size]];
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      idElems[iRecv] = idRecv[iRecv];
    }
  }

  /*--- Store the particular element count, IDs, & conn. in the class data,
   and set the class data pointer to the connectivity array. ---*/

  switch (elemType) {
    case TRIANGLE:
      nLocalTria = nElemTotal;
      if (nLocalTria > 0) {
        connTria = connElem;
        idTria = idElems;
      }
      break;
    case QUADRILATERAL:
      nLocalQuad = nElemTotal;
      if (nLocalQuad > 0) {
        connQuad = connElem;
        idQuad = idElems;
      }
      break;
    case TETRAHEDRON:
      nLocalTetr = nElemTotal;
      if (nLocalTetr > 0) {
        connTetr = connElem;
        idTetr = idElems;
      }
      break;
    case HEXAHEDRON:
      nLocalHexa = nElemTotal;
      if (nLocalHexa > 0) {
        connHexa = connElem;
        idHexa = idElems;
      }
      break;
    case PRISM:
      nLocalPris = nElemTotal;
      if (nLocalPris > 0) {
        connPris = connElem;
        idPris = idElems;
      }
      break;
    case PYRAMID:
      nLocalPyra = nElemTotal;
      if (nLocalPyra > 0) {
        connPyra = connElem;
        idPyra = idElems;
      }
      break;
    default:
      SU2_MPI::Error("Unrecognized element type.", CURRENT_FUNCTION);
      break;
  }

  /*--- Free temporary memory from communications ---*/

  delete[] connSendReq;
  delete[] idSendReq;

  delete[] connRecvReq;
  delete[] idRecvReq;

  delete[] connSend;
  delete[] connRecv;
  delete[] idSend;
  delete[] idRecv;
  delete[] nElemRecv;
  delete[] nElemSend;
  delete[] nElemFlag;
}

void CPhysicalGeometry::DistributePoints(const CConfig* config, CGeometry* geometry) {
  /*--- We now know all of the coloring for our local points and neighbors.
   From this, we can communicate the owned nodes in our linear partitioning
   to all other ranks, including coordinates and coloring info, so that the
   receivers will be able to sort the data. ---*/

  unsigned short iDim;
  unsigned long iPoint, iNeighbor, jPoint, iProcessor;

  SU2_MPI::Request *colorSendReq = nullptr, *idSendReq = nullptr, *coordSendReq = nullptr;
  SU2_MPI::Request *colorRecvReq = nullptr, *idRecvReq = nullptr, *coordRecvReq = nullptr;
  int iProc, iSend, iRecv, myStart, myFinal;

  /*--- Prepare structures for communication. ---*/

  int* nPointSend = new int[size + 1];
  nPointSend[0] = 0;
  int* nPointRecv = new int[size + 1];
  nPointRecv[0] = 0;
  int* nPointFlag = new int[size];

  for (iProc = 0; iProc < size; iProc++) {
    nPointSend[iProc] = 0;
    nPointRecv[iProc] = 0;
    nPointFlag[iProc] = -1;
  }
  nPointSend[size] = 0;
  nPointRecv[size] = 0;

  /*--- Loop over the owned points and check all the neighbors for unowned
   points. The colors of all owned points will be communicated to any ranks
   that will require them, which is due to the repeated points/elements
   that were needed to perform the coloring. ---*/

  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    for (iNeighbor = 0; iNeighbor < neighbors[iPoint].size(); iNeighbor++) {
      /*--- Global ID of the neighbor ---*/

      jPoint = neighbors[iPoint][iNeighbor];

      /*--- We have the color stored in a map for all local points. ---*/

      iProcessor = colorList[jPoint];

      /*--- If we have not visited this node yet, increment our
       number of points that must be sent to a particular proc. ---*/

      if (nPointFlag[iProcessor] != static_cast<int>(iPoint)) {
        nPointFlag[iProcessor] = static_cast<int>(iPoint);
        nPointSend[iProcessor + 1]++;
      }
    }
  }

  /*--- Communicate the number of nodes to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many points it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nPointSend[1]), 1, MPI_INT, &(nPointRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send colors, ids, and coords. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (iProc = 0; iProc < size; iProc++) nPointFlag[iProc] = -1;

  for (iProc = 0; iProc < size; iProc++) {
    if ((iProc != rank) && (nPointSend[iProc + 1] > 0)) nSends++;
    if ((iProc != rank) && (nPointRecv[iProc + 1] > 0)) nRecvs++;

    nPointSend[iProc + 1] += nPointSend[iProc];
    nPointRecv[iProc + 1] += nPointRecv[iProc];
  }

  /*--- Allocate arrays for sending the global ID. ---*/

  auto* idSend = new unsigned long[nPointSend[size]];
  for (iSend = 0; iSend < nPointSend[size]; iSend++) idSend[iSend] = 0;

  /*--- Allocate memory to hold the colors that we are sending. ---*/

  auto* colorSend = new unsigned long[nPointSend[size]];
  for (iSend = 0; iSend < nPointSend[size]; iSend++) colorSend[iSend] = 0;

  /*--- Allocate memory to hold the coordinates that we are sending. ---*/

  su2double* coordSend = nullptr;
  coordSend = new su2double[nDim * nPointSend[size]];
  for (iSend = 0; iSend < nDim * nPointSend[size]; iSend++) coordSend[iSend] = 0;

  /*--- Create index variables to keep track of our index
   positions as we load up the send buffer. ---*/

  auto* index = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) index[iProc] = nPointSend[iProc];

  auto* coordIndex = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) coordIndex[iProc] = nDim * nPointSend[iProc];

  /*--- Now load up our buffers with the colors, ids, and coords. ---*/

  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    for (iNeighbor = 0; iNeighbor < neighbors[iPoint].size(); iNeighbor++) {
      /*--- Global ID of the neighbor ---*/

      jPoint = neighbors[iPoint][iNeighbor];

      /*--- We have the color stored in a map for all local points. ---*/

      iProcessor = colorList[jPoint];

      /*--- If we have not visited this node yet, increment our
       counters and load up the colors, ids, and coords. ---*/

      if (nPointFlag[iProcessor] != static_cast<int>(iPoint)) {
        nPointFlag[iProcessor] = static_cast<int>(iPoint);
        unsigned long nn = index[iProcessor];

        /*--- Load the global ID, color, and coordinate values. ---*/

        idSend[nn] = geometry->nodes->GetGlobalIndex(iPoint);
        colorSend[nn] = geometry->nodes->GetColor(iPoint);

        nn = coordIndex[iProcessor];
        for (iDim = 0; iDim < nDim; iDim++) {
          coordSend[nn] = geometry->nodes->GetCoord(iPoint, iDim);
          nn++;
        }

        /*--- Increment the index by the message length ---*/

        coordIndex[iProcessor] += nDim;
        index[iProcessor]++;
      }
    }
  }

  /*--- Free memory after loading up the send buffer. ---*/

  delete[] index;
  delete[] coordIndex;

  /*--- Allocate the memory that we need for receiving the
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  auto* colorRecv = new unsigned long[nPointRecv[size]];
  for (iRecv = 0; iRecv < nPointRecv[size]; iRecv++) colorRecv[iRecv] = 0;

  auto* idRecv = new unsigned long[nPointRecv[size]];
  for (iRecv = 0; iRecv < nPointRecv[size]; iRecv++) idRecv[iRecv] = 0;

  su2double* coordRecv = nullptr;
  coordRecv = new su2double[nDim * nPointRecv[size]];
  for (iRecv = 0; iRecv < nDim * nPointRecv[size]; iRecv++) coordRecv[iRecv] = 0;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nSends > 0) {
    colorSendReq = new SU2_MPI::Request[nSends];
    idSendReq = new SU2_MPI::Request[nSends];
    coordSendReq = new SU2_MPI::Request[nSends];
  }
  if (nRecvs > 0) {
    colorRecvReq = new SU2_MPI::Request[nRecvs];
    idRecvReq = new SU2_MPI::Request[nRecvs];
    coordRecvReq = new SU2_MPI::Request[nRecvs];
  }

  /*--- Launch the non-blocking sends and receives. ---*/

  InitiateCommsAll(colorSend, nPointSend, colorSendReq, colorRecv, nPointRecv, colorRecvReq, 1,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(idSend, nPointSend, idSendReq, idRecv, nPointRecv, idRecvReq, 1, CommType::UNSIGNED_LONG);

  InitiateCommsAll(coordSend, nPointSend, coordSendReq, coordRecv, nPointRecv, coordRecvReq, nDim, CommType::DOUBLE);

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  iRecv = nPointRecv[rank];
  myStart = nPointSend[rank];
  myFinal = nPointSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    colorRecv[iRecv] = colorSend[iSend];
    idRecv[iRecv] = idSend[iSend];
    iRecv++;
  }

  iRecv = nDim * nPointRecv[rank];
  myStart = nDim * nPointSend[rank];
  myFinal = nDim * nPointSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    coordRecv[iRecv] = coordSend[iSend];
    iRecv++;
  }

  /*--- Complete the non-blocking communications. ---*/

  CompleteCommsAll(nSends, colorSendReq, nRecvs, colorRecvReq);
  CompleteCommsAll(nSends, idSendReq, nRecvs, idRecvReq);
  CompleteCommsAll(nSends, coordSendReq, nRecvs, coordRecvReq);

  /*--- Store the total number of local points my rank has for
   the current section after completing the communications. ---*/

  nLocalPoint = nPointRecv[size];

  /*--- Store the proper local IDs, colors, and coordinates. We will load
   all of this information into our geometry classes in a later step. ---*/

  localPoints = new unsigned long[nPointRecv[size]];
  localColors = new unsigned long[nPointRecv[size]];
  localCoords = new su2double[nDim * nPointRecv[size]];

  nLocalPointDomain = 0;
  nLocalPointGhost = 0;
  for (iRecv = 0; iRecv < nPointRecv[size]; iRecv++) {
    localPoints[iRecv] = idRecv[iRecv];
    localColors[iRecv] = colorRecv[iRecv];
    for (iDim = 0; iDim < nDim; iDim++) localCoords[iRecv * nDim + iDim] = coordRecv[iRecv * nDim + iDim];
    if (localColors[iRecv] == static_cast<unsigned long>(rank))
      nLocalPointDomain++;
    else
      nLocalPointGhost++;
  }

  /*--- Free temporary memory from communications ---*/

  delete[] colorSendReq;
  delete[] idSendReq;
  delete[] coordSendReq;

  delete[] colorRecvReq;
  delete[] idRecvReq;
  delete[] coordRecvReq;

  delete[] colorSend;
  delete[] colorRecv;
  delete[] idSend;
  delete[] idRecv;
  delete[] coordSend;
  delete[] coordRecv;
  delete[] nPointRecv;
  delete[] nPointSend;
  delete[] nPointFlag;
}

void CPhysicalGeometry::PartitionSurfaceConnectivity(CConfig* config, CGeometry* geometry, unsigned short elemType) {
  /*--- We begin with all marker information residing on the master rank,
   as the master currently stores all marker info when reading the grid.
   We first check and communicate basic information that each rank will
   need to hold its portion of the linearly partitioned markers. In a
   later step, we will distribute the markers according to the ParMETIS
   coloring. This intermediate step is necessary since we already have the
   correct coloring distributed by the linear partitions, which we would
   like to reuse when partitioning the markers. Plus, the markers should
   truly be linearly partitioned upon reading the mesh, which we will
   change eventually. ---*/

  unsigned short nodesPerElement = 0;

  unsigned long iMarker, iProcessor, iElem, iNode, jNode;
  unsigned long nElemTotal = 0, globalIndex, globalElemIndex;

  unsigned long* connElem = nullptr;
  unsigned long* linearMarkers = nullptr;
  unsigned long* idSurfElem = nullptr;

  SU2_MPI::Request *connSendReq = nullptr, *markerSendReq = nullptr, *idSendReq = nullptr;
  SU2_MPI::Request *connRecvReq = nullptr, *markerRecvReq = nullptr, *idRecvReq = nullptr;
  int iProc, iSend, iRecv, myStart, myFinal;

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
      SU2_MPI::Error("Unrecognized element type.", CURRENT_FUNCTION);
      break;
  }

  int* nElemSend = new int[size + 1];
  nElemSend[0] = 0;
  int* nElemRecv = new int[size + 1];
  nElemRecv[0] = 0;
  int* nElemFlag = new int[size];

  for (iProc = 0; iProc < size; iProc++) {
    nElemSend[iProc] = 0;
    nElemRecv[iProc] = 0;
    nElemFlag[iProc] = -1;
  }
  nElemSend[size] = 0;
  nElemRecv[size] = 0;

  /*--- We know that the master owns all of the info and will be the only
   rank sending anything, although all ranks might receive something. ---*/

  if (rank == MASTER_NODE) {
    for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      /*--- Reset the flag in between markers, just to ensure that we
       don't miss some elements on different markers with the same local
       index. ---*/

      for (iProc = 0; iProc < size; iProc++) nElemFlag[iProc] = -1;

      for (iElem = 0; iElem < geometry->GetnElemBound(iMarker); iElem++) {
        if (geometry->bound[iMarker][iElem]->GetVTKType() == elemType) {
          for (iNode = 0; iNode < nodesPerElement; iNode++) {
            /*--- Get the index of the current point (stored as global). ---*/

            globalIndex = geometry->bound[iMarker][iElem]->GetNode(iNode);

            /*--- Search for the processor that owns this point ---*/

            iProcessor = GetLinearPartition(globalIndex);

            /*--- If we have not visited this element yet, increment our
             number of elements that must be sent to a particular proc. ---*/

            if ((nElemFlag[iProcessor] != static_cast<int>(iElem))) {
              nElemFlag[iProcessor] = static_cast<int>(iElem);
              nElemSend[iProcessor + 1]++;
            }
          }
        }
      }
    }
  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Scatter(&(nElemSend[1]), 1, MPI_INT, &(nElemRecv[1]), 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (iProc = 0; iProc < size; iProc++) nElemFlag[iProc] = -1;

  for (iProc = 0; iProc < size; iProc++) {
    if ((iProc != rank) && (nElemSend[iProc + 1] > 0)) nSends++;
    if ((iProc != rank) && (nElemRecv[iProc + 1] > 0)) nRecvs++;

    nElemSend[iProc + 1] += nElemSend[iProc];
    nElemRecv[iProc + 1] += nElemRecv[iProc];
  }

  /*--- Allocate memory to hold the connectivity that we are sending. ---*/

  unsigned long* connSend = nullptr;
  unsigned long* markerSend = nullptr;
  unsigned long* idSend = nullptr;

  if (rank == MASTER_NODE) {
    connSend = new unsigned long[nodesPerElement * nElemSend[size]];
    for (iSend = 0; iSend < nodesPerElement * nElemSend[size]; iSend++) connSend[iSend] = 0;

    markerSend = new unsigned long[nElemSend[size]];
    for (iSend = 0; iSend < nElemSend[size]; iSend++) markerSend[iSend] = 0;

    idSend = new unsigned long[nElemSend[size]];
    for (iSend = 0; iSend < nElemSend[size]; iSend++) idSend[iSend] = 0;

    /*--- Create an index variable to keep track of our index
     position as we load up the send buffer. ---*/

    auto* index = new unsigned long[size];
    for (iProc = 0; iProc < size; iProc++) index[iProc] = nodesPerElement * nElemSend[iProc];

    auto* markerIndex = new unsigned long[size];
    for (iProc = 0; iProc < size; iProc++) markerIndex[iProc] = nElemSend[iProc];

    /*--- Loop through our elements and load the elems and their
     additional data that we will send to the other procs. ---*/

    globalElemIndex = 0;
    for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      /*--- Reset the flag in between markers, just to ensure that we
       don't miss some elements on different markers with the same local
       index. ---*/

      for (iProc = 0; iProc < size; iProc++) nElemFlag[iProc] = -1;

      for (iElem = 0; iElem < geometry->GetnElemBound(iMarker); iElem++) {
        if (geometry->bound[iMarker][iElem]->GetVTKType() == elemType) {
          for (iNode = 0; iNode < nodesPerElement; iNode++) {
            /*--- Get the index of the current point. ---*/

            globalIndex = geometry->bound[iMarker][iElem]->GetNode(iNode);

            /*--- Search for the processor that owns this point ---*/

            iProcessor = GetLinearPartition(globalIndex);

            /*--- Load connectivity into the buffer for sending ---*/

            if ((nElemFlag[iProcessor] != static_cast<int>(iElem))) {
              nElemFlag[iProcessor] = static_cast<int>(iElem);
              unsigned long nn = index[iProcessor];
              unsigned long mm = markerIndex[iProcessor];

              /*--- Load the connectivity values. ---*/

              for (jNode = 0; jNode < nodesPerElement; jNode++) {
                connSend[nn] = geometry->bound[iMarker][iElem]->GetNode(jNode);
                nn++;
              }

              /*--- Store the marker index and surface elem global ID ---*/

              markerSend[mm] = iMarker;
              idSend[mm] = globalElemIndex;

              /*--- Increment the index by the message length ---*/

              index[iProcessor] += nodesPerElement;
              markerIndex[iProcessor]++;
            }
          }
        }

        globalElemIndex++;
      }
    }

    /*--- Free memory after loading up the send buffer. ---*/

    delete[] index;
    delete[] markerIndex;
  }

  /*--- Allocate the memory that we need for receiving the conn
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  unsigned long* connRecv = nullptr;
  connRecv = new unsigned long[nodesPerElement * nElemRecv[size]];
  for (iRecv = 0; iRecv < nodesPerElement * nElemRecv[size]; iRecv++) connRecv[iRecv] = 0;

  auto* markerRecv = new unsigned long[nElemRecv[size]];
  for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) markerRecv[iRecv] = 0;

  auto* idRecv = new unsigned long[nElemRecv[size]];
  for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) idRecv[iRecv] = 0;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nSends > 0) {
    connSendReq = new SU2_MPI::Request[nSends];
    markerSendReq = new SU2_MPI::Request[nSends];
    idSendReq = new SU2_MPI::Request[nSends];
  }
  if (nRecvs > 0) {
    connRecvReq = new SU2_MPI::Request[nRecvs];
    markerRecvReq = new SU2_MPI::Request[nRecvs];
    idRecvReq = new SU2_MPI::Request[nRecvs];
  }

  /*--- Launch the non-blocking sends and receives. ---*/

  InitiateCommsAll(connSend, nElemSend, connSendReq, connRecv, nElemRecv, connRecvReq, nodesPerElement,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(markerSend, nElemSend, markerSendReq, markerRecv, nElemRecv, markerRecvReq, 1,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(idSend, nElemSend, idSendReq, idRecv, nElemRecv, idRecvReq, 1, CommType::UNSIGNED_LONG);

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  if (rank == MASTER_NODE) {
    iRecv = nodesPerElement * nElemRecv[rank];
    myStart = nodesPerElement * nElemSend[rank];
    myFinal = nodesPerElement * nElemSend[rank + 1];
    for (iSend = myStart; iSend < myFinal; iSend++) {
      connRecv[iRecv] = connSend[iSend];
      iRecv++;
    }

    iRecv = nElemRecv[rank];
    myStart = nElemSend[rank];
    myFinal = nElemSend[rank + 1];
    for (iSend = myStart; iSend < myFinal; iSend++) {
      markerRecv[iRecv] = markerSend[iSend];
      idRecv[iRecv] = idSend[iSend];
      iRecv++;
    }
  }

  /*--- Complete the non-blocking communications. ---*/

  CompleteCommsAll(nSends, connSendReq, nRecvs, connRecvReq);
  CompleteCommsAll(nSends, markerSendReq, nRecvs, markerRecvReq);
  CompleteCommsAll(nSends, idSendReq, nRecvs, idRecvReq);

  /*--- Store the connectivity for this rank in the proper data
   structure before post-processing below. First, allocate
   appropriate amount of memory for this section. ---*/

  if (nElemRecv[size] > 0) {
    connElem = new unsigned long[nodesPerElement * nElemRecv[size]];
    int count = 0;
    nElemTotal = 0;
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      nElemTotal++;
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        connElem[count] = connRecv[iRecv * nodesPerElement + iNode];
        count++;
      }
    }
  }

  /*--- Store the global marker ID for each element. ---*/

  if (nElemRecv[size] > 0) {
    linearMarkers = new unsigned long[nElemRecv[size]];
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      linearMarkers[iRecv] = markerRecv[iRecv];
    }
  }

  /*--- Store the global surface elem ID for each element. ---*/

  if (nElemRecv[size] > 0) {
    idSurfElem = new unsigned long[nElemRecv[size]];
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      idSurfElem[iRecv] = idRecv[iRecv];
    }
  }

  /*--- Store the particular global element count in the class data,
   and set the class data pointer to the connectivity array. ---*/

  switch (elemType) {
    case LINE:
      nLinearLine = nElemTotal;
      if (nLinearLine > 0) {
        connLineLinear = connElem;
        idLineLinear = linearMarkers;
        elemIDLineLinear = idSurfElem;
      }
      break;
    case TRIANGLE:
      nLinearBoundTria = nElemTotal;
      if (nLinearBoundTria > 0) {
        connBoundTriaLinear = connElem;
        idBoundTriaLinear = linearMarkers;
        elemIDBoundTriaLinear = idSurfElem;
      }
      break;
    case QUADRILATERAL:
      nLinearBoundQuad = nElemTotal;
      if (nLinearBoundQuad > 0) {
        connBoundQuadLinear = connElem;
        idBoundQuadLinear = linearMarkers;
        elemIDBoundQuadLinear = idSurfElem;
      }
      break;
    default:
      SU2_MPI::Error("Unrecognized element type.", CURRENT_FUNCTION);
      break;
  }

  /*--- Free temporary memory from communications ---*/

  delete[] connSendReq;
  delete[] markerSendReq;
  delete[] idSendReq;

  delete[] connRecvReq;
  delete[] markerRecvReq;
  delete[] idRecvReq;

  delete[] connSend;
  delete[] markerSend;
  delete[] idSend;

  delete[] connRecv;
  delete[] markerRecv;
  delete[] idRecv;

  delete[] nElemRecv;
  delete[] nElemSend;
  delete[] nElemFlag;
}

void CPhysicalGeometry::DistributeSurfaceConnectivity(CConfig* config, CGeometry* geometry, unsigned short elemType) {
  unsigned short nodesPerElement = 0;

  unsigned long iProcessor, nelem = 0;
  unsigned long iElem, iNode, jNode, nElemTotal = 0, globalIndex;

  unsigned long* connLinear = nullptr;
  unsigned long* connElem = nullptr;
  unsigned long* linearMarkers = nullptr;
  unsigned long* idSurfElemLinear = nullptr;
  unsigned long* localMarkers = nullptr;
  unsigned long* idSurfElem = nullptr;

  SU2_MPI::Request *connSendReq = nullptr, *markerSendReq = nullptr, *idSendReq = nullptr;
  SU2_MPI::Request *connRecvReq = nullptr, *markerRecvReq = nullptr, *idRecvReq = nullptr;
  int iProc, iSend, iRecv, myStart, myFinal;

  /*--- Store the local number of this element type and the number of nodes
   per this element type. In serial, this will be the total number of this
   element type in the entire mesh. In parallel, it is the number on only
   the current partition. ---*/

  switch (elemType) {
    case LINE:
      nelem = nLinearLine;
      nodesPerElement = N_POINTS_LINE;
      connLinear = connLineLinear;
      linearMarkers = idLineLinear;
      idSurfElemLinear = elemIDLineLinear;
      break;
    case TRIANGLE:
      nelem = nLinearBoundTria;
      nodesPerElement = N_POINTS_TRIANGLE;
      connLinear = connBoundTriaLinear;
      linearMarkers = idBoundTriaLinear;
      idSurfElemLinear = elemIDBoundTriaLinear;
      break;
    case QUADRILATERAL:
      nelem = nLinearBoundQuad;
      nodesPerElement = N_POINTS_QUADRILATERAL;
      connLinear = connBoundQuadLinear;
      linearMarkers = idBoundQuadLinear;
      idSurfElemLinear = elemIDBoundQuadLinear;
      break;
    default:
      SU2_MPI::Error("Unrecognized element type.", CURRENT_FUNCTION);
      break;
  }

  /*--- We start with the connectivity distributed across all procs in a
   linear partitioning. We need to loop through our local partition
   and decide how many elements we must send to each other rank in order to
   have all elements distributed according to the ParMETIS coloring. ---*/

  int* nElemSend = new int[size + 1];
  nElemSend[0] = 0;
  int* nElemRecv = new int[size + 1];
  nElemRecv[0] = 0;
  int* nElemFlag = new int[size];

  for (iProc = 0; iProc < size; iProc++) {
    nElemSend[iProc] = 0;
    nElemRecv[iProc] = 0;
    nElemFlag[iProc] = -1;
  }
  nElemSend[size] = 0;
  nElemRecv[size] = 0;

  for (iElem = 0; iElem < nelem; iElem++) {
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      /*--- Get the index of the current point. ---*/

      globalIndex = connLinear[iElem * nodesPerElement + iNode];

      /*--- We have the color stored in a map for all local points. ---*/

      iProcessor = colorList[globalIndex];

      /*--- If we have not visited this element yet, increment our
       number of elements that must be sent to a particular proc. ---*/

      if ((nElemFlag[iProcessor] != static_cast<int>(iElem))) {
        nElemFlag[iProcessor] = static_cast<int>(iElem);
        nElemSend[iProcessor + 1]++;
      }
    }
  }

  /*--- Communicate the number of cells to be sent/recv'd amongst
   all processors. After this communication, each proc knows how
   many cells it will receive from each other processor. ---*/

  SU2_MPI::Alltoall(&(nElemSend[1]), 1, MPI_INT, &(nElemRecv[1]), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Prepare to send connectivities. First check how many
   messages we will be sending and receiving. Here we also put
   the counters into cumulative storage format to make the
   communications simpler. ---*/

  int nSends = 0, nRecvs = 0;
  for (iProc = 0; iProc < size; iProc++) nElemFlag[iProc] = -1;

  for (iProc = 0; iProc < size; iProc++) {
    if ((iProc != rank) && (nElemSend[iProc + 1] > 0)) nSends++;
    if ((iProc != rank) && (nElemRecv[iProc + 1] > 0)) nRecvs++;

    nElemSend[iProc + 1] += nElemSend[iProc];
    nElemRecv[iProc + 1] += nElemRecv[iProc];
  }

  /*--- Allocate memory to hold the connectivity that we are
   sending. ---*/

  unsigned long* connSend = nullptr;
  connSend = new unsigned long[nodesPerElement * nElemSend[size]];
  for (iSend = 0; iSend < nodesPerElement * nElemSend[size]; iSend++) connSend[iSend] = 0;

  /*--- Allocate arrays for storing the marker global index. ---*/

  auto* markerSend = new unsigned long[nElemSend[size]];
  for (iSend = 0; iSend < nElemSend[size]; iSend++) markerSend[iSend] = 0;

  auto* idSend = new unsigned long[nElemSend[size]];
  for (iSend = 0; iSend < nElemSend[size]; iSend++) idSend[iSend] = 0;

  /*--- Create an index variable to keep track of our index
   position as we load up the send buffer. ---*/

  auto* index = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) index[iProc] = nodesPerElement * nElemSend[iProc];

  auto* markerIndex = new unsigned long[size];
  for (iProc = 0; iProc < size; iProc++) markerIndex[iProc] = nElemSend[iProc];

  /*--- Loop through our elements and load the elems and their
   additional data that we will send to the other procs. ---*/

  for (iElem = 0; iElem < nelem; iElem++) {
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      /*--- Get the index of the current point. ---*/

      globalIndex = connLinear[iElem * nodesPerElement + iNode];

      /*--- We have the color stored in a map for all local points. ---*/

      iProcessor = colorList[globalIndex];

      /*--- If we have not visited this element yet, load up the data
       for sending. ---*/

      if (nElemFlag[iProcessor] != static_cast<int>(iElem)) {
        nElemFlag[iProcessor] = static_cast<int>(iElem);
        unsigned long nn = index[iProcessor];
        unsigned long mm = markerIndex[iProcessor];

        /*--- Load the connectivity values. ---*/

        for (jNode = 0; jNode < nodesPerElement; jNode++) {
          /*--- Note that elements are already stored directly based on
           their global index for the nodes. ---*/

          connSend[nn] = connLinear[iElem * nodesPerElement + jNode];
          nn++;
        }

        /*--- Global marker ID for this element. ---*/

        markerSend[mm] = linearMarkers[iElem];
        idSend[mm] = idSurfElemLinear[iElem];

        /*--- Increment the index by the message length ---*/

        index[iProcessor] += nodesPerElement;
        markerIndex[iProcessor]++;
      }
    }
  }

  /*--- Free memory after loading up the send buffer. ---*/

  delete[] index;
  delete[] markerIndex;

  /*--- Allocate the memory that we need for receiving the conn
   values and then cue up the non-blocking receives. Note that
   we do not include our own rank in the communications. We will
   directly copy our own data later. ---*/

  unsigned long* connRecv = nullptr;
  connRecv = new unsigned long[nodesPerElement * nElemRecv[size]];
  for (iRecv = 0; iRecv < nodesPerElement * nElemRecv[size]; iRecv++) connRecv[iRecv] = 0;

  auto* markerRecv = new unsigned long[nElemRecv[size]];
  for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) markerRecv[iRecv] = 0;

  auto* idRecv = new unsigned long[nElemRecv[size]];
  for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) idRecv[iRecv] = 0;

  /*--- Allocate memory for the MPI requests if we need to communicate. ---*/

  if (nSends > 0) {
    connSendReq = new SU2_MPI::Request[nSends];
    markerSendReq = new SU2_MPI::Request[nSends];
    idSendReq = new SU2_MPI::Request[nSends];
  }
  if (nRecvs > 0) {
    connRecvReq = new SU2_MPI::Request[nRecvs];
    markerRecvReq = new SU2_MPI::Request[nRecvs];
    idRecvReq = new SU2_MPI::Request[nRecvs];
  }

  /*--- Launch the non-blocking sends and receives. ---*/

  InitiateCommsAll(connSend, nElemSend, connSendReq, connRecv, nElemRecv, connRecvReq, nodesPerElement,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(markerSend, nElemSend, markerSendReq, markerRecv, nElemRecv, markerRecvReq, 1,
                   CommType::UNSIGNED_LONG);

  InitiateCommsAll(idSend, nElemSend, idSendReq, idRecv, nElemRecv, idRecvReq, 1, CommType::UNSIGNED_LONG);

  /*--- Copy my own rank's data into the recv buffer directly. ---*/

  iRecv = nodesPerElement * nElemRecv[rank];
  myStart = nodesPerElement * nElemSend[rank];
  myFinal = nodesPerElement * nElemSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    connRecv[iRecv] = connSend[iSend];
    iRecv++;
  }

  iRecv = nElemRecv[rank];
  myStart = nElemSend[rank];
  myFinal = nElemSend[rank + 1];
  for (iSend = myStart; iSend < myFinal; iSend++) {
    markerRecv[iRecv] = markerSend[iSend];
    idRecv[iRecv] = idSend[iSend];
    iRecv++;
  }

  /*--- Complete the non-blocking communications. ---*/

  CompleteCommsAll(nSends, connSendReq, nRecvs, connRecvReq);
  CompleteCommsAll(nSends, markerSendReq, nRecvs, markerRecvReq);
  CompleteCommsAll(nSends, idSendReq, nRecvs, idRecvReq);

  /*--- Store the connectivity for this rank in the proper data
   structure. It will be loaded into the geometry objects in a later step. ---*/

  if (nElemRecv[size] > 0) {
    connElem = new unsigned long[nodesPerElement * nElemRecv[size]];
    int count = 0;
    nElemTotal = 0;
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      nElemTotal++;
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        connElem[count] = connRecv[iRecv * nodesPerElement + iNode];
        count++;
      }
    }
  }

  /*--- Store the global marker IDs too. ---*/

  if (nElemRecv[size] > 0) {
    localMarkers = new unsigned long[nElemRecv[size]];
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      localMarkers[iRecv] = markerRecv[iRecv];
    }
  }

  /*--- Store the global surface elem IDs too. ---*/

  if (nElemRecv[size] > 0) {
    idSurfElem = new unsigned long[nElemRecv[size]];
    for (iRecv = 0; iRecv < nElemRecv[size]; iRecv++) {
      idSurfElem[iRecv] = idRecv[iRecv];
    }
  }

  /*--- Store the particular global element count in the class data,
   and set the class data pointer to the connectivity array. ---*/

  switch (elemType) {
    case LINE:
      nLocalLine = nElemTotal;
      if (nLocalLine > 0) {
        connLine = connElem;
        idLine = localMarkers;
        elemIDLine = idSurfElem;
      }
      break;
    case TRIANGLE:
      nLocalBoundTria = nElemTotal;
      if (nLocalBoundTria > 0) {
        connBoundTria = connElem;
        idBoundTria = localMarkers;
        elemIDBoundTria = idSurfElem;
      }
      break;
    case QUADRILATERAL:
      nLocalBoundQuad = nElemTotal;
      if (nLocalBoundQuad > 0) {
        connBoundQuad = connElem;
        idBoundQuad = localMarkers;
        elemIDBoundQuad = idSurfElem;
      }
      break;
    default:
      SU2_MPI::Error("Unrecognized element type.", CURRENT_FUNCTION);
      break;
  }

  /*--- Free temporary memory from communications ---*/

  delete[] connSendReq;
  delete[] markerSendReq;
  delete[] idSendReq;

  delete[] connRecvReq;
  delete[] markerRecvReq;
  delete[] idRecvReq;

  delete[] connSend;
  delete[] connRecv;
  delete[] markerSend;
  delete[] markerRecv;
  delete[] idSend;
  delete[] idRecv;
  delete[] nElemRecv;
  delete[] nElemSend;
  delete[] nElemFlag;
}

void CPhysicalGeometry::DistributeMarkerTags(CConfig* config, CGeometry* geometry) {
  unsigned long iMarker, index, iChar;

  char strBuf[MAX_STRING_SIZE];

  /*--- The master node will communicate the entire list of marker tags
   (in global ordering) so that it will be simple for each rank to grab
   the string name for each marker. ---*/

  nMarkerGlobal = 0;
  if (rank == MASTER_NODE) nMarkerGlobal = config->GetnMarkerAll();

  /*--- Broadcast the global number of markers in the mesh. ---*/

  SU2_MPI::Bcast(&nMarkerGlobal, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());

  char* mpiStrBuf = new char[nMarkerGlobal * MAX_STRING_SIZE]();
  if (rank == MASTER_NODE) {
    for (iMarker = 0; iMarker < nMarkerGlobal; iMarker++) {
      SPRINTF(&mpiStrBuf[iMarker * MAX_STRING_SIZE], "%s", config->GetMarkerAllTagBound(iMarker).c_str());
    }
  }

  /*--- Broadcast the string names of the variables. ---*/

  SU2_MPI::Bcast(mpiStrBuf, static_cast<int>(nMarkerGlobal) * MAX_STRING_SIZE, MPI_CHAR, MASTER_NODE,
                 SU2_MPI::GetComm());

  /*--- Now parse the string names and load into our marker tag vector.
   We also need to set the values of all markers into the config. ---*/

  for (iMarker = 0; iMarker < nMarkerGlobal; iMarker++) {
    index = iMarker * MAX_STRING_SIZE;
    for (iChar = 0; iChar < MAX_STRING_SIZE; iChar++) {
      strBuf[iChar] = mpiStrBuf[index + iChar];
    }
    markerTags.emplace_back(strBuf);
    config->SetMarkerAllTagBound(iMarker, strBuf);
    config->SetMarkerAllSendRecv(iMarker, NO);
  }

  /*--- Free string buffer memory. ---*/

  delete[] mpiStrBuf;
}

void CPhysicalGeometry::LoadPoints(CConfig* config, CGeometry* geometry) {
  unsigned long iPoint, jPoint, iOwned, iPeriodic, iGhost;

  /*--- Create the basic point structures before storing the points. ---*/

  nPoint = nLocalPoint;
  nPointDomain = nLocalPointDomain;

  nodes = new CPoint(nPoint, nDim, MESH_0, config);

  localToGlobalPoint = new long[nPoint];

  /*--- Array initialization ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    localToGlobalPoint[iPoint] = -1;
  }

  /*--- Set our counters correctly based on the number of owned and ghost
   nodes that we counted during the partitioning. ---*/

  jPoint = 0;
  iOwned = 0;
  iPeriodic = nLocalPointDomain;
  iGhost = nLocalPointDomain + nLocalPointPeriodic;

  /*--- Loop over all of the points that we have recv'd and store the
   coordinates, global index, and colors ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Set the starting point to the correct counter for this point. ---*/

    if (localColors[iPoint] == static_cast<unsigned long>(rank)) {
      if (localPoints[iPoint] < geometry->GetGlobalNPointDomain())
        jPoint = iOwned;
      else
        jPoint = iPeriodic;
    } else {
      jPoint = iGhost;
    }

    /*--- Get the global index ---*/

    localToGlobalPoint[jPoint] = localPoints[iPoint];

    /*--- Allocating the Point object ---*/

    nodes->SetCoord(jPoint, &localCoords[iPoint * nDim]);
    nodes->SetGlobalIndex(jPoint, localToGlobalPoint[jPoint]);

    /*--- Set the color ---*/

    nodes->SetColor(jPoint, localColors[iPoint]);

    /*--- Increment the correct counter before moving to the next point. ---*/

    if (localColors[iPoint] == static_cast<unsigned long>(rank)) {
      if (localPoints[iPoint] < geometry->GetGlobalNPointDomain())
        iOwned++;
      else
        iPeriodic++;
    } else {
      iGhost++;
    }
  }

  /*--- Create the global to local mapping, which will be useful for loading
   the elements and boundaries in subsequent steps. ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) globalToLocalPoint[localToGlobalPoint[iPoint]] = iPoint;

  /*--- Set the value of Global_nPoint and Global_nPointDomain ---*/

  unsigned long localNPoint = nPoint;
  unsigned long localNPointDomain = nPointDomain;

#ifdef HAVE_MPI
  SU2_MPI::Allreduce(&localNPoint, &globalNPoint, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&localNPointDomain, &globalNPointDomain, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
#else
  globalNPoint = localNPoint;
  globalNPointDomain = localNPointDomain;
#endif

  if ((rank == MASTER_NODE) && (size > SINGLE_NODE))
    cout << globalNPoint << " vertices including ghost points. " << endl;
}

void CPhysicalGeometry::LoadVolumeElements(CConfig* config, CGeometry* geometry) {
  unsigned short nodesPerElement;

  unsigned long iElem, jElem, kElem, iNode, localElem, iGlobalIndex;
  unsigned long localNodes[N_POINTS_HEXAHEDRON];

  unsigned long iElemTria = 0;
  unsigned long iElemQuad = 0;
  unsigned long iElemTetr = 0;
  unsigned long iElemHexa = 0;
  unsigned long iElemPris = 0;
  unsigned long iElemPyra = 0;

  unsigned long nTria, nQuad, nTetr, nHexa, nPris, nPyra;

  map<unsigned long, unsigned long> triaList;
  map<unsigned long, unsigned long> quadList;
  map<unsigned long, unsigned long> tetrList;
  map<unsigned long, unsigned long> hexaList;
  map<unsigned long, unsigned long> prisList;
  map<unsigned long, unsigned long> pyraList;
  map<unsigned long, unsigned long>::iterator it;

  /*--- It is possible that we have repeated elements during the previous
   communications, as we mostly focus on the grid points and their colors.
   First, loop through our local elements and build a mapping by simply
   overwriting the duplicate entries. ---*/

  jElem = 0;
  for (iElem = 0; iElem < nLocalTria; iElem++) {
    triaList[idTria[iElem]] = iElem;
  }
  nTria = triaList.size();

  jElem = 0;
  for (iElem = 0; iElem < nLocalQuad; iElem++) {
    quadList[idQuad[iElem]] = iElem;
  }
  nQuad = quadList.size();

  jElem = 0;
  for (iElem = 0; iElem < nLocalTetr; iElem++) {
    tetrList[idTetr[iElem]] = iElem;
  }
  nTetr = tetrList.size();

  jElem = 0;
  for (iElem = 0; iElem < nLocalHexa; iElem++) {
    hexaList[idHexa[iElem]] = iElem;
  }
  nHexa = hexaList.size();

  jElem = 0;
  for (iElem = 0; iElem < nLocalPris; iElem++) {
    prisList[idPris[iElem]] = iElem;
  }
  nPris = prisList.size();

  jElem = 0;
  for (iElem = 0; iElem < nLocalPyra; iElem++) {
    pyraList[idPyra[iElem]] = iElem;
  }
  nPyra = pyraList.size();

  /*--- Reduce the final count of non-repeated elements on this rank. ---*/

  localElem = nTria + nQuad + nTetr + nHexa + nPris + nPyra;

  /*--- Create the basic structures for holding the grid elements. ---*/

  jElem = 0;
  nElem = localElem;
  elem = new CPrimalGrid*[nElem]();

  /*--- Store the elements of each type in the proper containers. ---*/

  for (it = triaList.begin(); it != triaList.end(); it++) {
    kElem = it->first;
    iElem = it->second;

    /*--- Transform the stored connectivity for this element from global
     to local values on this rank. ---*/

    nodesPerElement = N_POINTS_TRIANGLE;
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      iGlobalIndex = connTria[iElem * nodesPerElement + iNode];
      localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
    }

    /*--- Create the element object. ---*/

    elem[jElem] = new CTriangle(localNodes[0], localNodes[1], localNodes[2]);

    elem[jElem]->SetGlobalIndex(kElem);

    /*--- Increment our local counters. ---*/

    jElem++;
    iElemTria++;
  }

  /*--- Free memory as we go. ---*/

  triaList.clear();

  for (it = quadList.begin(); it != quadList.end(); it++) {
    kElem = it->first;
    iElem = it->second;

    /*--- Transform the stored connectivity for this element from global
     to local values on this rank. ---*/

    nodesPerElement = N_POINTS_QUADRILATERAL;
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      iGlobalIndex = connQuad[iElem * nodesPerElement + iNode];
      localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
    }

    /*--- Create the element object. ---*/

    elem[jElem] = new CQuadrilateral(localNodes[0], localNodes[1], localNodes[2], localNodes[3]);

    elem[jElem]->SetGlobalIndex(kElem);

    /*--- Increment our local counters. ---*/

    jElem++;
    iElemQuad++;
  }

  /*--- Free memory as we go. ---*/

  quadList.clear();

  for (it = tetrList.begin(); it != tetrList.end(); it++) {
    kElem = it->first;
    iElem = it->second;

    /*--- Transform the stored connectivity for this element from global
     to local values on this rank. ---*/

    nodesPerElement = N_POINTS_TETRAHEDRON;
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      iGlobalIndex = connTetr[iElem * nodesPerElement + iNode];
      localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
    }

    /*--- Create the element object. ---*/

    elem[jElem] = new CTetrahedron(localNodes[0], localNodes[1], localNodes[2], localNodes[3]);

    elem[jElem]->SetGlobalIndex(kElem);

    /*--- Increment our local counters. ---*/

    jElem++;
    iElemTetr++;
  }

  /*--- Free memory as we go. ---*/

  tetrList.clear();

  for (it = hexaList.begin(); it != hexaList.end(); it++) {
    kElem = it->first;
    iElem = it->second;

    /*--- Transform the stored connectivity for this element from global
     to local values on this rank. ---*/

    nodesPerElement = N_POINTS_HEXAHEDRON;
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      iGlobalIndex = connHexa[iElem * nodesPerElement + iNode];
      localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
    }

    /*--- Create the element object. ---*/

    elem[jElem] = new CHexahedron(localNodes[0], localNodes[1], localNodes[2], localNodes[3], localNodes[4],
                                  localNodes[5], localNodes[6], localNodes[7]);

    elem[jElem]->SetGlobalIndex(kElem);

    /*--- Increment our local counters. ---*/

    jElem++;
    iElemHexa++;
  }

  /*--- Free memory as we go. ---*/

  hexaList.clear();

  for (it = prisList.begin(); it != prisList.end(); it++) {
    kElem = it->first;
    iElem = it->second;

    /*--- Transform the stored connectivity for this element from global
     to local values on this rank. ---*/

    nodesPerElement = N_POINTS_PRISM;
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      iGlobalIndex = connPris[iElem * nodesPerElement + iNode];
      localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
    }

    /*--- Create the element object. ---*/

    elem[jElem] = new CPrism(localNodes[0], localNodes[1], localNodes[2], localNodes[3], localNodes[4], localNodes[5]);

    elem[jElem]->SetGlobalIndex(kElem);

    /*--- Increment our local counters. ---*/

    jElem++;
    iElemPris++;
  }

  /*--- Free memory as we go. ---*/

  prisList.clear();

  for (it = pyraList.begin(); it != pyraList.end(); it++) {
    kElem = it->first;
    iElem = it->second;

    /*--- Transform the stored connectivity for this element from global
     to local values on this rank. ---*/

    nodesPerElement = N_POINTS_PYRAMID;
    for (iNode = 0; iNode < nodesPerElement; iNode++) {
      iGlobalIndex = connPyra[iElem * nodesPerElement + iNode];
      localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
    }

    /*--- Create the element object. ---*/

    elem[jElem] = new CPyramid(localNodes[0], localNodes[1], localNodes[2], localNodes[3], localNodes[4]);

    elem[jElem]->SetGlobalIndex(kElem);

    /*--- Increment our local counters. ---*/

    jElem++;
    iElemPyra++;
  }

  /*--- Free memory as we go. ---*/

  pyraList.clear();

  /*--- Communicate the number of each element type to all processors. These
   values are important for merging and writing output later. ---*/

  SU2_MPI::Allreduce(&localElem, &globalNElem, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  if ((rank == MASTER_NODE) && (size > SINGLE_NODE))
    cout << globalNElem << " interior elements including halo cells. " << endl;

  /*--- Set the value of Global_nElemDomain (stored in the geometry
   container that is passed in). ---*/

  globalNElemDomain = geometry->GetGlobalNElemDomain();

  /*--- Store total number of each element type after incrementing the
   counters in the recv loop above (to make sure there aren't repeats). ---*/

  nelemTriangle = iElemTria;
  nelemQuad = iElemQuad;
  nelemTetra = iElemTetr;
  nelemHexa = iElemHexa;
  nelemPrism = iElemPris;
  nelemPyramid = iElemPyra;

#ifdef HAVE_MPI
  unsigned long localNElemTri = nelemTriangle;
  unsigned long localNElemQuad = nelemQuad;
  unsigned long localNElemTet = nelemTetra;
  unsigned long localNElemHex = nelemHexa;
  unsigned long localNElemPrism = nelemPrism;
  unsigned long localNElemPyramid = nelemPyramid;

  SU2_MPI::Allreduce(&localNElemTri, &globalNelemTriangle, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&localNElemQuad, &globalNelemQuad, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&localNElemTet, &globalNelemTetra, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&localNElemHex, &globalNelemHexa, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&localNElemPrism, &globalNelemPrism, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&localNElemPyramid, &globalNelemPyramid, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
#else
  globalNelemTriangle = nelemTriangle;
  globalNelemQuad = nelemQuad;
  globalNelemTetra = nelemTetra;
  globalNelemHexa = nelemHexa;
  globalNelemPrism = nelemPrism;
  globalNelemPyramid = nelemPyramid;
#endif

  /*--- Print information about the elements to the console ---*/

  if (rank == MASTER_NODE) {
    if (globalNelemTriangle > 0) cout << globalNelemTriangle << " triangles." << endl;
    if (globalNelemQuad > 0) cout << globalNelemQuad << " quadrilaterals." << endl;
    if (globalNelemTetra > 0) cout << globalNelemTetra << " tetrahedra." << endl;
    if (globalNelemHexa > 0) cout << globalNelemHexa << " hexahedra." << endl;
    if (globalNelemPrism > 0) cout << globalNelemPrism << " prisms." << endl;
    if (globalNelemPyramid > 0) cout << globalNelemPyramid << " pyramids." << endl;
  }
}

void CPhysicalGeometry::LoadSurfaceElements(CConfig* config, CGeometry* geometry) {
  unsigned short nodesPerElement;
  unsigned short iNode, nMarkerMax = config->GetnMarkerMax();

  unsigned long iElem, iMarker, globalMarker, iGlobalIndex;

  unsigned long iElemLine = 0;
  unsigned long iElemTria = 0;
  unsigned long iElemQuad = 0;

  unsigned long localNodes[N_POINTS_HEXAHEDRON];

  vector<vector<unsigned long> > lineList;
  vector<vector<unsigned long> > boundTriaList;
  vector<vector<unsigned long> > boundQuadList;

  vector<unsigned long> markerLocal;

  /*--- Compute how many markers we have local to this rank by looping
   through the global marker numbers of each local surface element and
   counting the unique set. ---*/

  for (iElem = 0; iElem < nLocalLine; iElem++) {
    if (find(markerLocal.begin(), markerLocal.end(), idLine[iElem]) == markerLocal.end()) {
      markerLocal.push_back(idLine[iElem]);
    }
  }

  for (iElem = 0; iElem < nLocalBoundTria; iElem++) {
    if (find(markerLocal.begin(), markerLocal.end(), idBoundTria[iElem]) == markerLocal.end()) {
      markerLocal.push_back(idBoundTria[iElem]);
    }
  }

  for (iElem = 0; iElem < nLocalBoundQuad; iElem++) {
    if (find(markerLocal.begin(), markerLocal.end(), idBoundQuad[iElem]) == markerLocal.end()) {
      markerLocal.push_back(idBoundQuad[iElem]);
    }
  }

  /*--- Create a mapping from global to local marker ID and v.v.
   *    (the latter being just an alias). ---*/

  unordered_map<unsigned long, unsigned long> markerGlobalToLocal;
  const vector<unsigned long>& markerLocalToGlobal = markerLocal;

  for (iMarker = 0; iMarker < markerLocal.size(); iMarker++) {
    markerGlobalToLocal[markerLocal[iMarker]] = iMarker;
  }

  /*--- Set up our element counters on each marker so that we can avoid
   duplicating any elements from the previous communications. ---*/

  lineList.resize(markerLocal.size());
  boundTriaList.resize(markerLocal.size());
  boundQuadList.resize(markerLocal.size());

  /*--- Count the number of elements on each marker and store in a
   vector by marker. ---*/

  vector<unsigned long> nElemBoundLocal;
  nElemBoundLocal.resize(markerLocal.size());
  for (iMarker = 0; iMarker < markerLocal.size(); iMarker++) nElemBoundLocal[iMarker] = 0;

  for (iElem = 0; iElem < nLocalLine; iElem++) {
    iMarker = markerGlobalToLocal[idLine[iElem]];
    if (find(lineList[iMarker].begin(), lineList[iMarker].end(), elemIDLine[iElem]) == lineList[iMarker].end()) {
      nElemBoundLocal[iMarker]++;
      lineList[iMarker].push_back(elemIDLine[iElem]);
    }
  }

  for (iElem = 0; iElem < nLocalBoundTria; iElem++) {
    iMarker = markerGlobalToLocal[idBoundTria[iElem]];
    if (find(boundTriaList[iMarker].begin(), boundTriaList[iMarker].end(), elemIDBoundTria[iElem]) ==
        boundTriaList[iMarker].end()) {
      nElemBoundLocal[iMarker]++;
      boundTriaList[iMarker].push_back(elemIDBoundTria[iElem]);
    }
  }

  for (iElem = 0; iElem < nLocalBoundQuad; iElem++) {
    iMarker = markerGlobalToLocal[idBoundQuad[iElem]];
    if (find(boundQuadList[iMarker].begin(), boundQuadList[iMarker].end(), elemIDBoundQuad[iElem]) ==
        boundQuadList[iMarker].end()) {
      nElemBoundLocal[iMarker]++;
      boundQuadList[iMarker].push_back(elemIDBoundQuad[iElem]);
    }
  }

  /*--- Create the domain structures for the boundaries. Initially, stick
   with nMarkerMax here, but come back and compute size we need. Same for
   OVERHEAD - this can precomputed. ---*/

  nMarker = markerLocal.size();
  nElemBound = new unsigned long[nMarkerMax];
  tagToMarker = new string[nMarkerMax];
  markerAllSendRecv = new short[nMarkerMax];

  /*--- Allocate space for the elements on each marker ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) nElemBound[iMarker] = nElemBoundLocal[iMarker];

  bound = new CPrimalGrid**[nMarker + (OVERHEAD * size)];
  for (iMarker = 0; iMarker < nMarker + (OVERHEAD * size); iMarker++) bound[iMarker] = nullptr;

  for (iMarker = 0; iMarker < nMarker; iMarker++) bound[iMarker] = new CPrimalGrid*[nElemBound[iMarker]];

  /*--- Initialize boundary element counters ---*/

  iElemLine = 0;
  iElemTria = 0;
  iElemQuad = 0;

  lineList.clear();
  lineList.resize(markerLocal.size());
  boundTriaList.clear();
  boundTriaList.resize(markerLocal.size());
  boundQuadList.clear();
  boundQuadList.resize(markerLocal.size());

  /*--- Reset our element counter on a marker-basis. ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) nElemBoundLocal[iMarker] = 0;

  /*--- Store the boundary element connectivity. Note here that we have
   communicated the global index values for the elements, so we need to
   convert this to the local index when instantiating the element. ---*/

  for (iElem = 0; iElem < nLocalLine; iElem++) {
    iMarker = markerGlobalToLocal[idLine[iElem]];

    /*--- Avoid duplicates on this marker. ---*/

    if (find(lineList[iMarker].begin(), lineList[iMarker].end(), elemIDLine[iElem]) == lineList[iMarker].end()) {
      /*--- Transform the stored connectivity for this element from global
       to local values on this rank. ---*/

      nodesPerElement = N_POINTS_LINE;
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        iGlobalIndex = connLine[iElem * nodesPerElement + iNode];
        localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
      }

      /*--- Create the geometry object for this element. ---*/

      bound[iMarker][nElemBoundLocal[iMarker]] = new CLine(localNodes[0], localNodes[1]);

      /*--- Increment our counters for this marker and element type. ---*/

      nElemBoundLocal[iMarker]++;
      iElemLine++;

      lineList[iMarker].push_back(elemIDLine[iElem]);
    }
  }

  for (iElem = 0; iElem < nLocalBoundTria; iElem++) {
    iMarker = markerGlobalToLocal[idBoundTria[iElem]];

    /*--- Avoid duplicates on this marker. ---*/

    if (find(boundTriaList[iMarker].begin(), boundTriaList[iMarker].end(), elemIDBoundTria[iElem]) ==
        boundTriaList[iMarker].end()) {
      /*--- Transform the stored connectivity for this element from global
       to local values on this rank. ---*/

      nodesPerElement = N_POINTS_TRIANGLE;
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        iGlobalIndex = connBoundTria[iElem * nodesPerElement + iNode];
        localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
      }

      /*--- Create the geometry object for this element. ---*/

      bound[iMarker][nElemBoundLocal[iMarker]] = new CTriangle(localNodes[0], localNodes[1], localNodes[2]);

      /*--- Increment our counters for this marker and element type. ---*/

      nElemBoundLocal[iMarker]++;
      iElemTria++;

      boundTriaList[iMarker].push_back(elemIDBoundTria[iElem]);
    }
  }

  for (iElem = 0; iElem < nLocalBoundQuad; iElem++) {
    iMarker = markerGlobalToLocal[idBoundQuad[iElem]];

    /*--- Avoid duplicates on this marker. ---*/

    if (find(boundQuadList[iMarker].begin(), boundQuadList[iMarker].end(), elemIDBoundQuad[iElem]) ==
        boundQuadList[iMarker].end()) {
      /*--- Transform the stored connectivity for this element from global
       to local values on this rank. ---*/

      nodesPerElement = N_POINTS_QUADRILATERAL;
      for (iNode = 0; iNode < nodesPerElement; iNode++) {
        iGlobalIndex = connBoundQuad[iElem * nodesPerElement + iNode];
        localNodes[iNode] = globalToLocalPoint[iGlobalIndex];
      }

      /*--- Create the geometry object for this element. ---*/

      bound[iMarker][nElemBoundLocal[iMarker]] =
          new CQuadrilateral(localNodes[0], localNodes[1], localNodes[2], localNodes[3]);

      /*--- Increment our counters for this marker and element type. ---*/

      nElemBoundLocal[iMarker]++;
      iElemQuad++;

      boundQuadList[iMarker].push_back(elemIDBoundQuad[iElem]);
    }
  }

  /*--- Store total number of each boundary element type ---*/

  nelemEdgeBound = iElemLine;
  nelemTriangleBound = iElemTria;
  nelemQuadBound = iElemQuad;

  /*--- Set some auxiliary information on a per-marker basis. ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    globalMarker = markerLocalToGlobal[iMarker];

    /*--- Now each domain has the right information ---*/

    string gridMarker = config->GetMarkerAllTagBound(globalMarker);
    short sendRecv = config->GetMarkerAllSendRecv(globalMarker);

    tagToMarker[iMarker] = markerTags[globalMarker];
    markerAllSendRecv[iMarker] = sendRecv;

    /*--- Set the marker tags correctly to match the values in config. ---*/

    config->SetMarkerAllTagBound(iMarker, tagToMarker[iMarker]);
    config->SetMarkerAllSendRecv(iMarker, markerAllSendRecv[iMarker]);
  }

  /*--- Initialize pointers for turbomachinery computations  ---*/

  nSpanWiseSections = new unsigned short[2]();
  spanWiseValue = new su2double*[2]();

  nSpanSectionsByMarker = new unsigned short[nMarker]();
  nVertexSpan = new long*[nMarker]();
  nTotVertexSpan = new unsigned long*[nMarker]();
  turbovertex = new CTurboVertex***[nMarker]();
  averageTurboNormal = new su2double**[nMarker]();
  averageNormal = new su2double**[nMarker]();
  averageGridVel = new su2double**[nMarker]();
  averageTangGridVel = new su2double*[nMarker]();
  spanArea = new su2double*[nMarker]();
  turboRadius = new su2double*[nMarker]();
  maxAngularCoord = new su2double*[nMarker]();
  minAngularCoord = new su2double*[nMarker]();
  minRelAngularCoord = new su2double*[nMarker]();

  /*--- Initialize pointers for turbomachinery performance computation  ---*/

  nTurboPerf = config->GetnMarkerTurboPerformance();
  tangGridVelIn = new su2double*[nTurboPerf]();
  spanAreaIn = new su2double*[nTurboPerf]();
  turboRadiusIn = new su2double*[nTurboPerf]();
  tangGridVelOut = new su2double*[nTurboPerf]();
  spanAreaOut = new su2double*[nTurboPerf]();
  turboRadiusOut = new su2double*[nTurboPerf]();
}

void CPhysicalGeometry::InitiateCommsAll(void* bufSend, const int* nElemSend, SU2_MPI::Request* sendReq, void* bufRecv,
                                         const int* nElemRecv, SU2_MPI::Request* recvReq, unsigned short countPerElem,
                                         CommType commType) {
  /*--- Local variables ---*/

  int iMessage, iProc, offset, nElem, count, source, dest, tag;

  /*--- Launch the non-blocking recv's first. ---*/

  iMessage = 0;
  for (iProc = 0; iProc < size; iProc++) {
    /*--- Post recv's only if another proc is sending us data. We do
     not communicate with ourselves or post recv's for zero length
     messages to keep overhead down. ---*/

    if ((nElemRecv[iProc + 1] > nElemRecv[iProc]) && (iProc != rank)) {
      /*--- Compute our location in the recv buffer. ---*/

      offset = countPerElem * nElemRecv[iProc];

      /*--- Take advantage of cumulative storage format to get the number
       of elems that we need to recv. ---*/

      nElem = nElemRecv[iProc + 1] - nElemRecv[iProc];

      /*--- Total count can include multiple pieces of data per element. ---*/

      count = countPerElem * nElem;

      /*--- Post non-blocking recv for this proc. ---*/

      source = iProc;
      tag = iProc + 1;

      switch (commType) {
        case CommType::DOUBLE:
          SU2_MPI::Irecv(&(static_cast<su2double*>(bufRecv)[offset]), count, MPI_DOUBLE, source, tag,
                         SU2_MPI::GetComm(), &(recvReq[iMessage]));
          break;
        case CommType::UNSIGNED_LONG:
          SU2_MPI::Irecv(&(static_cast<unsigned long*>(bufRecv)[offset]), count, MPI_UNSIGNED_LONG, source, tag,
                         SU2_MPI::GetComm(), &(recvReq[iMessage]));
          break;
        case CommType::LONG:
          SU2_MPI::Irecv(&(static_cast<long*>(bufRecv)[offset]), count, MPI_LONG, source, tag, SU2_MPI::GetComm(),
                         &(recvReq[iMessage]));
          break;
        case CommType::UNSIGNED_SHORT:
          SU2_MPI::Irecv(&(static_cast<unsigned short*>(bufRecv)[offset]), count, MPI_UNSIGNED_SHORT, source, tag,
                         SU2_MPI::GetComm(), &(recvReq[iMessage]));
          break;
        case CommType::CHAR:
          SU2_MPI::Irecv(&(static_cast<char*>(bufRecv)[offset]), count, MPI_CHAR, source, tag, SU2_MPI::GetComm(),
                         &(recvReq[iMessage]));
          break;
        case CommType::SHORT:
          SU2_MPI::Irecv(&(static_cast<short*>(bufRecv)[offset]), count, MPI_SHORT, source, tag, SU2_MPI::GetComm(),
                         &(recvReq[iMessage]));
          break;
        case CommType::INT:
          SU2_MPI::Irecv(&(static_cast<int*>(bufRecv)[offset]), count, MPI_INT, source, tag, SU2_MPI::GetComm(),
                         &(recvReq[iMessage]));
          break;
        default:
          break;
      }

      /*--- Increment message counter. ---*/

      iMessage++;
    }
  }

  /*--- Launch the non-blocking sends next. ---*/

  iMessage = 0;
  for (iProc = 0; iProc < size; iProc++) {
    /*--- Post sends only if we are sending another proc data. We do
     not communicate with ourselves or post sends for zero length
     messages to keep overhead down. ---*/

    if ((nElemSend[iProc + 1] > nElemSend[iProc]) && (iProc != rank)) {
      /*--- Compute our location in the send buffer. ---*/

      offset = countPerElem * nElemSend[iProc];

      /*--- Take advantage of cumulative storage format to get the number
       of elems that we need to send. ---*/

      nElem = nElemSend[iProc + 1] - nElemSend[iProc];

      /*--- Total count can include multiple pieces of data per element. ---*/

      count = countPerElem * nElem;

      /*--- Post non-blocking send for this proc. ---*/

      dest = iProc;
      tag = rank + 1;

      switch (commType) {
        case CommType::DOUBLE:
          SU2_MPI::Isend(&(static_cast<su2double*>(bufSend)[offset]), count, MPI_DOUBLE, dest, tag, SU2_MPI::GetComm(),
                         &(sendReq[iMessage]));
          break;
        case CommType::UNSIGNED_LONG:
          SU2_MPI::Isend(&(static_cast<unsigned long*>(bufSend)[offset]), count, MPI_UNSIGNED_LONG, dest, tag,
                         SU2_MPI::GetComm(), &(sendReq[iMessage]));
          break;
        case CommType::LONG:
          SU2_MPI::Isend(&(static_cast<long*>(bufSend)[offset]), count, MPI_LONG, dest, tag, SU2_MPI::GetComm(),
                         &(sendReq[iMessage]));
          break;
        case CommType::UNSIGNED_SHORT:
          SU2_MPI::Isend(&(static_cast<unsigned short*>(bufSend)[offset]), count, MPI_UNSIGNED_SHORT, dest, tag,
                         SU2_MPI::GetComm(), &(sendReq[iMessage]));
          break;
        case CommType::CHAR:
          SU2_MPI::Isend(&(static_cast<char*>(bufSend)[offset]), count, MPI_CHAR, dest, tag, SU2_MPI::GetComm(),
                         &(sendReq[iMessage]));
          break;
        case CommType::SHORT:
          SU2_MPI::Isend(&(static_cast<short*>(bufSend)[offset]), count, MPI_SHORT, dest, tag, SU2_MPI::GetComm(),
                         &(sendReq[iMessage]));
          break;
        case CommType::INT:
          SU2_MPI::Isend(&(static_cast<int*>(bufSend)[offset]), count, MPI_INT, dest, tag, SU2_MPI::GetComm(),
                         &(sendReq[iMessage]));
          break;
        default:
          break;
      }

      /*--- Increment message counter. ---*/

      iMessage++;
    }
  }
}

void CPhysicalGeometry::CompleteCommsAll(int nSends, SU2_MPI::Request* sendReq, int nRecvs, SU2_MPI::Request* recvReq) {
  /*--- Local variables ---*/

  int ind, iSend, iRecv;
  SU2_MPI::Status status;

  /*--- Wait for the non-blocking sends to complete. ---*/

  for (iSend = 0; iSend < nSends; iSend++) SU2_MPI::Waitany(nSends, sendReq, &ind, &status);

  /*--- Wait for the non-blocking recvs to complete. ---*/

  for (iRecv = 0; iRecv < nRecvs; iRecv++) SU2_MPI::Waitany(nRecvs, recvReq, &ind, &status);
}

void CPhysicalGeometry::PrepareOffsets(unsigned long npointGlobal) {
  /*--- Compute the number of points that will be on each processor.
   This is a linear partitioning with the addition of a simple load
   balancing for any remainder points. ---*/

  if (begNode == nullptr) begNode = new unsigned long[size];
  if (endNode == nullptr) endNode = new unsigned long[size];

  if (nPointLinear == nullptr) nPointLinear = new unsigned long[size];
  if (nPointCumulative == nullptr) nPointCumulative = new unsigned long[size + 1];

  unsigned long quotient = npointGlobal / size;
  int remainder = int(npointGlobal % size);
  for (int ii = 0; ii < size; ii++) {
    nPointLinear[ii] = quotient + int(ii < remainder);
  }

  /*--- Store the local number of nodes on each proc in the linear
   partitioning, the beginning/end index, and the linear partitioning
   within an array in cumulative storage format. ---*/

  begNode[0] = 0;
  endNode[0] = begNode[0] + nPointLinear[0];
  nPointCumulative[0] = 0;
  for (int iProc = 1; iProc < size; iProc++) {
    begNode[iProc] = endNode[iProc - 1];
    endNode[iProc] = begNode[iProc] + nPointLinear[iProc];
    nPointCumulative[iProc] = nPointCumulative[iProc - 1] + nPointLinear[iProc - 1];
  }
  nPointCumulative[size] = npointGlobal;
}

unsigned long CPhysicalGeometry::GetLinearPartition(unsigned long globalIndex) {
  unsigned long iProcessor = 0;

  /*--- Initial guess ---*/

  iProcessor = globalIndex / nPointLinear[0];

  /*--- Guard against going over size. ---*/

  if (iProcessor >= static_cast<unsigned long>(size)) iProcessor = static_cast<unsigned long>(size) - 1;

  /*--- Move up or down until we find the processor. ---*/

  if (globalIndex >= nPointCumulative[iProcessor])
    while (globalIndex >= nPointCumulative[iProcessor + 1]) iProcessor++;
  else
    while (globalIndex < nPointCumulative[iProcessor]) iProcessor--;

  return iProcessor;
}

void CPhysicalGeometry::SortAdjacency(const CConfig* config) {
#ifdef HAVE_MPI
#ifdef HAVE_PARMETIS

  if ((rank == MASTER_NODE) && (size > SINGLE_NODE)) cout << "Executing the partitioning functions." << endl;

  /*--- Post process the adjacency information in order to get it into the
   CSR format before sending the data to ParMETIS. We need to remove
   repeats and adjust the size of the array for each local node. ---*/

  if ((rank == MASTER_NODE) && (size > SINGLE_NODE)) cout << "Building the graph adjacency structure." << endl;

  /*--- Create a partitioner object so we can transform the global
   index values stored in the elements to a local index. ---*/

  CLinearPartitioner pointPartitioner(globalNPointDomain, 0);

  /*--- We can already create the array that indexes the adjacency. ---*/

  xadj.resize(pointPartitioner.GetSizeOnRank(rank) + 1);
  xadj[0] = 0;

  /*--- Here, we transfer the adjacency information from a multi-dim vector
   on a node-by-node basis into a single vector container. First, we sort
   the entries and remove the duplicates we find for each node, then we
   copy it into the single vect and clear memory from the multi-dim vec. ---*/

  unsigned long totalAdjSize = 0;
  for (auto& valNeighbors : adjNodes) {
    /*--- For each point, sort the adjacency in ascending order
     so that we can remove duplicates and complete the size for
     unique set of adjacent nodes for that point. ---*/

    sort(valNeighbors.begin(), valNeighbors.end());
    auto it = unique(valNeighbors.begin(), valNeighbors.end());
    const auto localSize = it - valNeighbors.begin();
    valNeighbors.resize(localSize);
    totalAdjSize += localSize;
  }

  /*--- Now that we know the size, create the final adjacency array. This
   is the array that we will feed to ParMETIS for partitioning. ---*/

  adjacency.resize(0);
  adjacency.reserve(totalAdjSize);

  unsigned long iPoint = 0;
  for (const auto& valNeighbors : adjNodes) {
    /*--- Move the sorted adjacency into a 1-D vector for all
     points for loading into ParMETIS for partitioning next. ---*/
    for (auto jPoint : valNeighbors) adjacency.push_back(jPoint);

    /*--- Increment the starting index for the next point (CSR). ---*/
    xadj[iPoint + 1] = xadj[iPoint] + valNeighbors.size();
    ++iPoint;
  }

  /*--- Force free the entire old multi-dim. adjacency vector. ---*/

  decltype(adjNodes)().swap(adjNodes);

#endif
#endif
}

void CPhysicalGeometry::SetSendReceive(const CConfig* config) {
  unsigned short counterSend, counterReceive, iMarkerSend, iMarkerReceive;
  unsigned long iVertex, localNode;
  unsigned short nMarkerMax = config->GetnMarkerMax();
  unsigned long iPoint, jPoint, iElem, nDomain, iDomain, jDomain;
  auto* nVertexDomain = new unsigned long[nMarkerMax];
  unsigned short iNode, jNode;
  vector<unsigned long>::iterator it;

  vector<vector<unsigned long> >
      sendTransfLocal; /*!< \brief Vector to store the type of transformation for this send point. */
  vector<vector<unsigned long> >
      receivedTransfLocal; /*!< \brief Vector to store the type of transformation for this received point. */
  vector<vector<unsigned long> > sendDomainLocal; /*!< \brief SendDomain[from domain][to domain] and return the point
                                                     index of the node that must me sended. */
  vector<vector<unsigned long> > receivedDomainLocal; /*!< \brief SendDomain[from domain][to domain] and return the
                                                         point index of the node that must me sended. */

  unordered_map<unsigned long, unsigned long>::const_iterator mi;

  if (rank == MASTER_NODE && size > SINGLE_NODE) cout << "Establishing MPI communication patterns." << endl;

  nDomain = size;

  sendTransfLocal.resize(nDomain);
  receivedTransfLocal.resize(nDomain);
  sendDomainLocal.resize(nDomain);
  receivedDomainLocal.resize(nDomain);

  /*--- Loop over the all the points of the elements on this rank in order
   to find the points with different colors. Create the send/received lists
   from this information. ---*/

  for (iElem = 0; iElem < nElem; iElem++) {
    for (iNode = 0; iNode < elem[iElem]->GetnNodes(); iNode++) {
      iPoint = elem[iElem]->GetNode(iNode);
      iDomain = nodes->GetColor(iPoint);

      if (iDomain == static_cast<unsigned long>(rank)) {
        for (jNode = 0; jNode < elem[iElem]->GetnNodes(); jNode++) {
          jPoint = elem[iElem]->GetNode(jNode);
          jDomain = nodes->GetColor(jPoint);

          /*--- If one of the neighbors is a different color and connected
           by an edge, then we add them to the list. ---*/

          if (iDomain != jDomain) {
            /*--- We send from iDomain to jDomain the value of iPoint,
             we save the global value becuase we need to sort the lists. ---*/

            sendDomainLocal[jDomain].push_back(localToGlobalPoint[iPoint]);

            /*--- We send from jDomain to iDomain the value of jPoint,
             we save the global value becuase we need to sort the lists. ---*/

            receivedDomainLocal[jDomain].push_back(localToGlobalPoint[jPoint]);
          }
        }
      }
    }
  }

  /*--- Sort the points that must be sent and delete repeated points, note
   that the sorting should be done with the global index (not the local). ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    sort(sendDomainLocal[iDomain].begin(), sendDomainLocal[iDomain].end());
    it = unique(sendDomainLocal[iDomain].begin(), sendDomainLocal[iDomain].end());
    sendDomainLocal[iDomain].resize(it - sendDomainLocal[iDomain].begin());
  }

  /*--- Sort the points that must be received and delete repeated points, note
   that the sorting should be done with the global point (not the local). ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    sort(receivedDomainLocal[iDomain].begin(), receivedDomainLocal[iDomain].end());
    it = unique(receivedDomainLocal[iDomain].begin(), receivedDomainLocal[iDomain].end());
    receivedDomainLocal[iDomain].resize(it - receivedDomainLocal[iDomain].begin());
  }

  /*--- Create Global to Local Point array, note that the array is smaller (Max_GlobalPoint) than the total
   number of points in the simulation  ---*/
  maxGlobalPoint = 0;
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    if (localToGlobalPoint[iPoint] > (long)maxGlobalPoint) maxGlobalPoint = localToGlobalPoint[iPoint];
  }

  /*--- Set the value of some of the points ---*/
  for (iPoint = 0; iPoint < nPoint; iPoint++) globalToLocalPoint[localToGlobalPoint[iPoint]] = iPoint;

  /*--- Add the new MPI send boundaries, reset the transformation,
   and save the local value. ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    if (!sendDomainLocal[iDomain].empty()) {
      nVertexDomain[nMarker] = sendDomainLocal[iDomain].size();
      for (iVertex = 0; iVertex < nVertexDomain[nMarker]; iVertex++) {
        mi = globalToLocalPoint.find(sendDomainLocal[iDomain][iVertex]);
        if (mi != globalToLocalPoint.end())
          iPoint = globalToLocalPoint[sendDomainLocal[iDomain][iVertex]];
        else
          iPoint = std::numeric_limits<unsigned long>::max();

        sendDomainLocal[iDomain][iVertex] = iPoint;
        sendTransfLocal[iDomain].push_back(0);
      }
      nElemBound[nMarker] = nVertexDomain[nMarker];
      bound[nMarker] = new CPrimalGrid*[nElemBound[nMarker]];
      nMarker++;
    }
  }

  /*--- Add the new MPI receive boundaries, reset the transformation, and save the local value ---*/
  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    if (!receivedDomainLocal[iDomain].empty()) {
      nVertexDomain[nMarker] = receivedDomainLocal[iDomain].size();
      for (iVertex = 0; iVertex < nVertexDomain[nMarker]; iVertex++) {
        mi = globalToLocalPoint.find(receivedDomainLocal[iDomain][iVertex]);
        if (mi != globalToLocalPoint.end())
          iPoint = globalToLocalPoint[receivedDomainLocal[iDomain][iVertex]];
        else
          iPoint = std::numeric_limits<unsigned long>::max();

        receivedDomainLocal[iDomain][iVertex] = iPoint;
        receivedTransfLocal[iDomain].push_back(0);
      }
      nElemBound[nMarker] = nVertexDomain[nMarker];
      bound[nMarker] = new CPrimalGrid*[nElemBound[nMarker]];
      nMarker++;
    }
  }

  /*--- First compute the Send/Receive boundaries ---*/
  counterSend = 0;
  counterReceive = 0;
  for (iDomain = 0; iDomain < nDomain; iDomain++)
    if (!sendDomainLocal[iDomain].empty()) counterSend++;

  for (iDomain = 0; iDomain < nDomain; iDomain++)
    if (!receivedDomainLocal[iDomain].empty()) counterReceive++;

  iMarkerSend = nMarker - counterSend - counterReceive;
  iMarkerReceive = nMarker - counterReceive;

  /*--- First we do the send ---*/
  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    if (!sendDomainLocal[iDomain].empty()) {
      for (iVertex = 0; iVertex < GetnElemBound(iMarkerSend); iVertex++) {
        localNode = sendDomainLocal[iDomain][iVertex];
        bound[iMarkerSend][iVertex] = new CVertexMPI(localNode);
        bound[iMarkerSend][iVertex]->SetRotationType(sendTransfLocal[iDomain][iVertex]);
      }
      markerAllSendRecv[iMarkerSend] = iDomain + 1;
      iMarkerSend++;
    }
  }

  /*--- Second we do the receive ---*/
  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    if (!receivedDomainLocal[iDomain].empty()) {
      for (iVertex = 0; iVertex < GetnElemBound(iMarkerReceive); iVertex++) {
        localNode = receivedDomainLocal[iDomain][iVertex];
        bound[iMarkerReceive][iVertex] = new CVertexMPI(localNode);
        bound[iMarkerReceive][iVertex]->SetRotationType(receivedTransfLocal[iDomain][iVertex]);
      }
      markerAllSendRecv[iMarkerReceive] = -(iDomain + 1);
      iMarkerReceive++;
    }
  }

  /*--- Free memory ---*/

  delete[] nVertexDomain;
}

void CPhysicalGeometry::SetBoundaries(CConfig* config) {
  unsigned long iElemBound, totalElem, *nElemBoundCopy, iVertex;
  string gridMarker;
  unsigned short iDomain, nDomain, iMarkersDomain, iLoop, *domainCount, nMarkerPhysical, duplicateSendReceive,
      *domainSendCount, **domainSendMarkers, *domainReceiveCount, **domainReceiveMarkers, nMarkerSendRecv, iMarker,
      iMarker2;
  CPrimalGrid*** boundCopy;
  short* markerAllSendRecvCopy;
  bool checkStart;

  nDomain = size + 1;

  /*--- Count the number of physical markers
   in the boundaries ---*/

  nMarkerPhysical = 0;
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (bound[iMarker][0]->GetVTKType() != VERTEX) {
      nMarkerPhysical++;
    }
  }

  /*--- Identify if there are markers that send/received with the same domain,
   they should be together---*/

  duplicateSendReceive = 0;
  for (iLoop = 0; iLoop < 2; iLoop++) {
    domainCount = new unsigned short[nDomain];

    for (iDomain = 0; iDomain < nDomain; iDomain++) domainCount[iDomain] = 0;

    if (iLoop == 0) {
      for (iDomain = 0; iDomain < nDomain; iDomain++)
        for (iMarker = 0; iMarker < nMarker; iMarker++)
          if (bound[iMarker][0]->GetVTKType() == VERTEX)
            if (markerAllSendRecv[iMarker] == iDomain) domainCount[iDomain]++;
    } else {
      for (iDomain = 0; iDomain < nDomain; iDomain++)
        for (iMarker = 0; iMarker < nMarker; iMarker++)
          if (bound[iMarker][0]->GetVTKType() == VERTEX)
            if (markerAllSendRecv[iMarker] == -iDomain) domainCount[iDomain]++;
    }

    for (iDomain = 0; iDomain < nDomain; iDomain++)
      if (domainCount[iDomain] > 1) duplicateSendReceive++;

    delete[] domainCount;
  }

  domainSendCount = new unsigned short[nDomain];
  domainSendMarkers = new unsigned short*[nDomain];
  domainReceiveCount = new unsigned short[nDomain];
  domainReceiveMarkers = new unsigned short*[nDomain];

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    domainSendCount[iDomain] = 0;
    domainSendMarkers[iDomain] = new unsigned short[nMarker];

    domainReceiveCount[iDomain] = 0;
    domainReceiveMarkers[iDomain] = new unsigned short[nMarker];
  }

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (bound[iMarker][0]->GetVTKType() == VERTEX) {
        if (markerAllSendRecv[iMarker] == iDomain) {
          domainSendMarkers[iDomain][domainSendCount[iDomain]] = iMarker;
          domainSendCount[iDomain]++;
        }
        if (markerAllSendRecv[iMarker] == -iDomain) {
          domainReceiveMarkers[iDomain][domainReceiveCount[iDomain]] = iMarker;
          domainReceiveCount[iDomain]++;
        }
      }
    }
  }

  /*--- Create an structure to store the Send/Receive
   boundaries, because they require some reorganization ---*/

  nMarkerSendRecv = nMarker - nMarkerPhysical - duplicateSendReceive;
  boundCopy = new CPrimalGrid**[nMarkerPhysical + nMarkerSendRecv];
  nElemBoundCopy = new unsigned long[nMarkerPhysical + nMarkerSendRecv];
  markerAllSendRecvCopy = new short[nMarkerPhysical + nMarkerSendRecv];
  iMarker2 = nMarkerPhysical;
  iVertex = 0;
  checkStart = false;

  /*--- Copy and allocate the physical markers in the data structure ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (bound[iMarker][0]->GetVTKType() != VERTEX) {
      nElemBoundCopy[iMarker] = nElemBound[iMarker];
      boundCopy[iMarker] = new CPrimalGrid*[nElemBound[iMarker]];

      for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
        if (bound[iMarker][iElemBound]->GetVTKType() == LINE)
          boundCopy[iMarker][iElemBound] =
              new CLine(bound[iMarker][iElemBound]->GetNode(0), bound[iMarker][iElemBound]->GetNode(1));
        if (bound[iMarker][iElemBound]->GetVTKType() == TRIANGLE)

          boundCopy[iMarker][iElemBound] =
              new CTriangle(bound[iMarker][iElemBound]->GetNode(0), bound[iMarker][iElemBound]->GetNode(1),
                            bound[iMarker][iElemBound]->GetNode(2));
        if (bound[iMarker][iElemBound]->GetVTKType() == QUADRILATERAL)
          boundCopy[iMarker][iElemBound] =
              new CQuadrilateral(bound[iMarker][iElemBound]->GetNode(0), bound[iMarker][iElemBound]->GetNode(1),
                                 bound[iMarker][iElemBound]->GetNode(2), bound[iMarker][iElemBound]->GetNode(3));
      }
    }
  }

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- Compute the total number of elements (adding all the
     boundaries with the same Send/Receive ---*/

    if (domainSendCount[iDomain] != 0) {
      totalElem = 0;
      for (iMarkersDomain = 0; iMarkersDomain < domainSendCount[iDomain]; iMarkersDomain++) {
        iMarker = domainSendMarkers[iDomain][iMarkersDomain];
        totalElem += nElemBound[iMarker];
      }
      if (checkStart) iMarker2++;
      checkStart = true;
      iVertex = 0;
      nElemBoundCopy[iMarker2] = totalElem;
      boundCopy[iMarker2] = new CPrimalGrid*[totalElem];
    }

    for (iMarkersDomain = 0; iMarkersDomain < domainSendCount[iDomain]; iMarkersDomain++) {
      iMarker = domainSendMarkers[iDomain][iMarkersDomain];
      markerAllSendRecvCopy[iMarker2] = markerAllSendRecv[iMarker];

      for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
        boundCopy[iMarker2][iVertex] = new CVertexMPI(bound[iMarker][iElemBound]->GetNode(0));
        boundCopy[iMarker2][iVertex]->SetRotationType(bound[iMarker][iElemBound]->GetRotationType());
        iVertex++;
      }
    }

    /*--- Compute the total number of elements (adding all the
     boundaries with the same Send/Receive ---*/

    if (domainReceiveCount[iDomain] != 0) {
      totalElem = 0;
      for (iMarkersDomain = 0; iMarkersDomain < domainReceiveCount[iDomain]; iMarkersDomain++) {
        iMarker = domainReceiveMarkers[iDomain][iMarkersDomain];
        totalElem += nElemBound[iMarker];
      }
      if (checkStart) iMarker2++;
      checkStart = true;
      iVertex = 0;
      nElemBoundCopy[iMarker2] = totalElem;
      boundCopy[iMarker2] = new CPrimalGrid*[totalElem];
    }

    for (iMarkersDomain = 0; iMarkersDomain < domainReceiveCount[iDomain]; iMarkersDomain++) {
      iMarker = domainReceiveMarkers[iDomain][iMarkersDomain];
      markerAllSendRecvCopy[iMarker2] = markerAllSendRecv[iMarker];

      for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
        boundCopy[iMarker2][iVertex] = new CVertexMPI(bound[iMarker][iElemBound]->GetNode(0));
        boundCopy[iMarker2][iVertex]->SetRotationType(bound[iMarker][iElemBound]->GetRotationType());
        iVertex++;
      }
    }
  }

  delete[] domainSendCount;
  for (iDomain = 0; iDomain < nDomain; iDomain++) delete[] domainSendMarkers[iDomain];
  delete[] domainSendMarkers;

  delete[] domainReceiveCount;
  for (iDomain = 0; iDomain < nDomain; iDomain++) delete[] domainReceiveMarkers[iDomain];
  delete[] domainReceiveMarkers;

  /*--- Deallocate the bound variables ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++)
      if (bound[iMarker][iElemBound] != nullptr) delete bound[iMarker][iElemBound];
    if (bound[iMarker] != nullptr) delete[] bound[iMarker];
  }
  delete[] bound;

  /*--- Allocate the new bound variables, and set the number of markers ---*/

  bound = boundCopy;
  nMarker = nMarkerPhysical + nMarkerSendRecv;

  config->SetnMarkerAll(nMarker);

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    nElemBound[iMarker] = nElemBoundCopy[iMarker];
  }

  for (iMarker = nMarkerPhysical; iMarker < nMarker; iMarker++) {
    markerAllSendRecv[iMarker] = markerAllSendRecvCopy[iMarker];
    config->SetMarkerAllSendRecv(iMarker, markerAllSendRecv[iMarker]);
    config->SetMarkerAllTagBound(iMarker, "SEND_RECEIVE");
  }

  /*--- Update config information storing the boundary information in the right place ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    string markerTag = config->GetMarkerAllTagBound(iMarker);

    if (markerTag != "SEND_RECEIVE") {
      /*--- Update config information storing the boundary information in the right place ---*/

      tagToMarker[config->GetMarkerCfgFileTagBound(markerTag)] = markerTag;
      config->SetMarkerAllKindBC(iMarker, config->GetMarkerCfgFileKindBC(markerTag));
      config->SetMarkerAllMonitoring(iMarker, config->GetMarkerCfgFileMonitoring(markerTag));
      config->SetMarkerAllGeoEval(iMarker, config->GetMarkerCfgFileGeoEval(markerTag));
      config->SetMarkerAllDesigning(iMarker, config->GetMarkerCfgFileDesigning(markerTag));
      config->SetMarkerAllPlotting(iMarker, config->GetMarkerCfgFilePlotting(markerTag));
      config->SetMarkerAllAnalyze(iMarker, config->GetMarkerCfgFileAnalyze(markerTag));
      config->SetMarkerAllZoneInterface(iMarker, config->GetMarkerCfgFileZoneInterface(markerTag));
      config->SetMarkerAllDV(iMarker, config->GetMarkerCfgFileDV(markerTag));
      config->SetMarkerAllMoving(iMarker, config->GetMarkerCfgFileMoving(markerTag));
      config->SetMarkerAllDeformMesh(iMarker, config->GetMarkerCfgFileDeformMesh(markerTag));
      config->SetMarkerAllDeformMeshSymPlane(iMarker, config->GetMarkerCfgFileDeformMeshSymPlane(markerTag));
      config->SetMarkerAllDeformMeshInternal(iMarker, config->GetMarkerCfgFileDeformMeshInternal(markerTag));
      config->SetMarkerAllFluidLoad(iMarker, config->GetMarkerCfgFileFluidLoad(markerTag));
      config->SetMarkerAllPyCustom(iMarker, config->GetMarkerCfgFilePyCustom(markerTag));
      config->SetMarkerAllPerBound(iMarker, config->GetMarkerCfgFilePerBound(markerTag));
      config->SetMarkerAllTurbomachinery(iMarker, config->GetMarkerCfgFileTurbomachinery(markerTag));
      config->SetMarkerAllTurbomachineryFlag(iMarker, config->GetMarkerCfgFileTurbomachineryFlag(markerTag));
      config->SetMarkerAllGiles(iMarker, config->GetMarkerCfgFileGiles(markerTag));
      config->SetMarkerAllMixingPlaneInterface(iMarker, config->GetMarkerCfgFileMixingPlaneInterface(markerTag));
      config->SetMarkerAllSobolevBC(iMarker, config->GetMarkerCfgFileSobolevBC(markerTag));

    }

    /*--- Send-Receive boundaries definition ---*/

    else {
      config->SetMarkerAllKindBC(iMarker, SEND_RECEIVE);
      config->SetMarkerAllMonitoring(iMarker, NO);
      config->SetMarkerAllGeoEval(iMarker, NO);
      config->SetMarkerAllDesigning(iMarker, NO);
      config->SetMarkerAllPlotting(iMarker, NO);
      config->SetMarkerAllAnalyze(iMarker, NO);
      config->SetMarkerAllZoneInterface(iMarker, NO);
      config->SetMarkerAllDV(iMarker, NO);
      config->SetMarkerAllMoving(iMarker, NO);
      config->SetMarkerAllDeformMesh(iMarker, NO);
      config->SetMarkerAllDeformMeshSymPlane(iMarker, NO);
      config->SetMarkerAllDeformMeshInternal(iMarker, NO);
      config->SetMarkerAllFluidLoad(iMarker, NO);
      config->SetMarkerAllPyCustom(iMarker, NO);
      config->SetMarkerAllPerBound(iMarker, NO);
      config->SetMarkerAllTurbomachinery(iMarker, NO);
      config->SetMarkerAllTurbomachineryFlag(iMarker, NO);
      config->SetMarkerAllGiles(iMarker, NO);
      config->SetMarkerAllMixingPlaneInterface(iMarker, NO);
      config->SetMarkerAllSobolevBC(iMarker, NO);

      for (iElemBound = 0; iElemBound < nElemBound[iMarker]; iElemBound++) {
        if (config->GetMarkerAllSendRecv(iMarker) < 0) nodes->SetDomain(bound[iMarker][iElemBound]->GetNode(0), false);
      }
    }

    /*--- Loop over the surface element to set the boundaries ---*/

    unsigned long pointSurface, iElemSurface;
    unsigned short iNodeSurface;

    for (iElemSurface = 0; iElemSurface < nElemBound[iMarker]; iElemSurface++) {
      for (iNodeSurface = 0; iNodeSurface < bound[iMarker][iElemSurface]->GetnNodes(); iNodeSurface++) {
        pointSurface = bound[iMarker][iElemSurface]->GetNode(iNodeSurface);
        nodes->SetBoundary(pointSurface, nMarker);
        if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE &&
            config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY &&
            config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY &&
            config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)
          nodes->SetPhysicalBoundary(pointSurface, true);

        if (config->GetSolidWall(iMarker)) nodes->SetSolidBoundary(pointSurface, true);

        if (config->GetViscousWall(iMarker)) nodes->SetViscousBoundary(pointSurface, true);

        if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) nodes->SetPeriodicBoundary(pointSurface, true);
      }
    }
  }

  delete[] markerAllSendRecvCopy;
  delete[] nElemBoundCopy;
}

void CPhysicalGeometry::ReadMesh(CConfig* config, const string& meshFilename, unsigned short iZone,
                                 unsigned short valNZone) {
  /*--- Initialize counters for local/global points & elements ---*/

  globalNPoint = 0;
  globalNPointDomain = 0;
  globalNElem = 0;
  globalNElemDomain = 0;
  nelemEdge = 0;
  globalNelemEdge = 0;
  nelemTriangle = 0;
  globalNelemTriangle = 0;
  nelemQuad = 0;
  globalNelemQuad = 0;
  nelemTetra = 0;
  globalNelemTetra = 0;
  nelemHexa = 0;
  globalNelemHexa = 0;
  nelemPrism = 0;
  globalNelemPrism = 0;
  nelemPyramid = 0;
  globalNelemPyramid = 0;

  /*--- Set the zone number from the input value. ---*/

  nZone = valNZone;

  /*--- Create a mesh reader to read a CGNS grid into linear partitions. ---*/

  unsigned short valFormat = config->GetMeshFileFormat();
  const bool femSolver = config->GetFEMSolver();

  CMeshReaderBase* mesh = nullptr;
  switch (valFormat) {
    case SU2:
      if (femSolver)
        mesh = new CSU2ASCIIMeshReaderFEM(config, iZone, valNZone);
      else
        mesh = new CSU2ASCIIMeshReaderFVM(config, iZone, valNZone);
      break;
    case SU2_BIN:
      if (femSolver)
        mesh = new CSU2BinaryMeshReaderFEM(config, iZone, valNZone);
      else
        mesh = new CSU2BinaryMeshReaderFVM(config, iZone, valNZone);
      break;
    case CGNS_GRID:
      if (femSolver)
        mesh = new CCGNSMeshReaderFEM(config, iZone, valNZone);
      else
        mesh = new CCGNSMeshReaderFVM(config, iZone, valNZone);
      break;
    case RECTANGLE:
      if (femSolver)
        mesh = new CRectangularMeshReaderFEM(config, iZone, valNZone);
      else
        mesh = new CRectangularMeshReaderFVM(config, iZone, valNZone);
      break;
    case BOX:
      if (femSolver)
        mesh = new CBoxMeshReaderFEM(config, iZone, valNZone);
      else
        mesh = new CBoxMeshReaderFVM(config, iZone, valNZone);
      break;
    default:
      SU2_MPI::Error("Unrecognized mesh format specified!", CURRENT_FUNCTION);
      break;
  }

  /*--- Store the dimension of the problem ---*/

  nDim = mesh->GetDimension();
  if (rank == MASTER_NODE) {
    if (nDim == 2) cout << "Two dimensional problem." << endl;
    if (nDim == 3) cout << "Three dimensional problem." << endl;
  }

  /*--- Store the local and global number of nodes for this rank. ---*/

  nPoint = mesh->GetNumberOfLocalPoints();
  nPointDomain = mesh->GetNumberOfLocalPoints();
  globalNPoint = mesh->GetNumberOfGlobalPoints();
  globalNPointDomain = mesh->GetNumberOfGlobalPoints();

  if ((rank == MASTER_NODE) && (size > SINGLE_NODE)) {
    cout << globalNPoint << " grid points before partitioning." << endl;
  } else if (rank == MASTER_NODE) {
    cout << globalNPoint << " grid points." << endl;
  }

  /*--- Store the local and global number of interior elements. ---*/

  nElem = mesh->GetNumberOfLocalElements();
  globalNElem = mesh->GetNumberOfGlobalElements();
  globalNElemDomain = mesh->GetNumberOfGlobalElements();

  if ((rank == MASTER_NODE) && (size > SINGLE_NODE)) {
    cout << globalNElem << " volume elements before partitioning." << endl;
  } else if (rank == MASTER_NODE) {
    cout << globalNElem << " volume elements." << endl;
  }

  /*--- Make a distinction between the FVM solver and FEM solver how to load
        the grid data in the member variables of CPhysicalGeometry. ---*/
  if (femSolver) {
    /*--- Load the grid points, volume elements, and surface elements
     from the mesh object into the proper SU2 data structures. ---*/

    LoadLinearlyPartitionedPointsFEM(config, mesh);
    LoadLinearlyPartitionedVolumeElementsFEM(config, mesh);
    LoadLinearlyPartitionedSurfaceElementsFEM(config, mesh);
  } else {
    /*--- Load the grid points, volume elements, and surface elements
     from the mesh object into the proper SU2 data structures. ---*/

    LoadLinearlyPartitionedPoints(config, mesh);
    LoadLinearlyPartitionedVolumeElements(config, mesh);
    LoadUnpartitionedSurfaceElements(config, mesh);

    /*--- Prepare the nodal adjacency structures for ParMETIS. ---*/

    PrepareAdjacency(config);
  }

  /*--- Now that we have loaded all information from the mesh,
   delete the mesh reader object. ---*/

  delete mesh;
}

void CPhysicalGeometry::LoadLinearlyPartitionedPoints(CConfig* config, CMeshReaderBase* mesh) {
  /*--- Get the linearly partitioned coordinates from the mesh object. ---*/

  const auto& gridCoords = mesh->GetLocalPointCoordinates();

  /*--- Initialize point counts and the grid node data structure. ---*/

  nodes = new CPoint(nPoint, nDim);

  /*--- Loop over the CGNS grid nodes and load into the SU2 data
   structure. Note that since we have performed a linear partitioning
   of the grid nodes, we can simply initialize the global index to
   the first node that lies on our rank and increment. ---*/

  CLinearPartitioner pointPartitioner(globalNPointDomain, 0);
  unsigned long globalIndex = pointPartitioner.GetFirstIndexOnRank(rank);
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) nodes->SetCoord(iPoint, iDim, gridCoords[iDim][iPoint]);
    nodes->SetGlobalIndex(iPoint, globalIndex);
    ++globalIndex;
  }
}

void CPhysicalGeometry::LoadLinearlyPartitionedVolumeElements(CConfig* config, CMeshReaderBase* mesh) {
  /*--- Reset the global to local element mapping. ---*/

  globalToLocalElem.clear();

  /*--- Get the volume connectivity from the mesh object. ---*/

  auto& connElems = mesh->GetLocalVolumeElementConnectivity();

  /*--- Allocate space for the CGNS interior elements in our SU2 data
   structure. Note that we only instantiate our rank's local set. ---*/

  elem = new CPrimalGrid*[nElem]();

  /*--- Loop over all of the internal, local volumetric elements. ---*/

  for (unsigned long iElem = 0; iElem < nElem; iElem++) {
    /*--- Get the global ID for this element. This is stored in
     the first entry of our connectivity stucture. ---*/

    const auto globalIndexElem = connElems[iElem * SU2_CONN_SIZE + 0];
    globalToLocalElem[globalIndexElem] = iElem;

    /*--- Get the VTK type for this element. This is stored in the
     second entry of the connectivity structure. ---*/

    const auto vtkType = static_cast<int>(connElems[iElem * SU2_CONN_SIZE + 1]);

    /*--- Instantiate this element in the proper SU2 data structure.
     During this loop, we also set the global to local element map
     for later use and increment the element counts for all types. ---*/

    auto connectivity = &connElems[iElem * SU2_CONN_SIZE + SU2_CONN_SKIP];

    switch (vtkType) {
      case TRIANGLE:
        elem[iElem] = new CTriangle(connectivity[0], connectivity[1], connectivity[2]);
        nelemTriangle++;
        break;

      case QUADRILATERAL:
        elem[iElem] = new CQuadrilateral(connectivity[0], connectivity[1], connectivity[2], connectivity[3]);
        nelemQuad++;
        break;

      case TETRAHEDRON:
        elem[iElem] = new CTetrahedron(connectivity[0], connectivity[1], connectivity[2], connectivity[3]);
        nelemTetra++;
        break;

      case HEXAHEDRON:
        elem[iElem] = new CHexahedron(connectivity[0], connectivity[1], connectivity[2], connectivity[3],
                                      connectivity[4], connectivity[5], connectivity[6], connectivity[7]);
        nelemHexa++;
        break;

      case PRISM:
        elem[iElem] = new CPrism(connectivity[0], connectivity[1], connectivity[2], connectivity[3], connectivity[4],
                                 connectivity[5]);
        nelemPrism++;
        break;

      case PYRAMID:
        elem[iElem] = new CPyramid(connectivity[0], connectivity[1], connectivity[2], connectivity[3], connectivity[4]);
        nelemPyramid++;
        break;

      default:
        SU2_MPI::Error("Element type not supported!", CURRENT_FUNCTION);
        break;
    }
  }

  /*--- Reduce the global counts of all element types found in
   the CGNS grid with all ranks. ---*/

  auto reduce = [](unsigned long p, unsigned long& t) {
    SU2_MPI::Allreduce(&p, &t, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  };
  reduce(nelemTriangle, globalNelemTriangle);
  reduce(nelemQuad, globalNelemQuad);
  reduce(nelemHexa, globalNelemHexa);
  reduce(nelemTetra, globalNelemTetra);
  reduce(nelemPrism, globalNelemPrism);
  reduce(nelemPyramid, globalNelemPyramid);
}

void CPhysicalGeometry::LoadUnpartitionedSurfaceElements(CConfig* config, CMeshReaderBase* mesh) {
  /*--- The master node takes care of loading all markers and
   surface elements from the file. This information is later
   put into linear partitions to make its redistribution easier
   after we call ParMETIS. ---*/

  if (rank == MASTER_NODE) {
    const vector<string>& sectionNames = mesh->GetMarkerNames();

    /*--- Store the number of markers and print to the screen. ---*/

    nMarker = mesh->GetNumberOfMarkers();
    config->SetnMarkerAll(nMarker);
    cout << nMarker << " surface markers." << endl;

    /*--- Create the data structure for boundary elements. ---*/

    bound = new CPrimalGrid**[nMarker];
    nElemBound = new unsigned long[nMarker];
    tagToMarker = new string[config->GetnMarkerMax()];

    /*--- Set some temporaries for the loop below. ---*/

    int npe, vtkType;
    unsigned long iElem = 0;
    vector<unsigned long> connectivity(N_POINTS_HEXAHEDRON);

    /*--- Loop over all sections that we extracted from the CGNS file
     that were identified as boundary element sections so that we can
     store those elements into our SU2 data structures. ---*/

    for (int iMarker = 0; iMarker < nMarker; iMarker++) {
      /*--- Initialize some counter variables ---*/

      nelemEdgeBound = 0;
      nelemTriangleBound = 0;
      nelemQuadBound = 0;
      iElem = 0;

      /*--- Get the string name for this marker. ---*/

      const string& markerTag = sectionNames[iMarker];

      /* Get the marker info and surface connectivity from the mesh object. */

      const unsigned long surfElems = mesh->GetNumberOfSurfaceElementsForMarker(iMarker);

      const vector<unsigned long>& connElems = mesh->GetSurfaceElementConnectivityForMarker(iMarker);

      /*--- Set the number of boundary elements in this marker. ---*/

      nElemBound[iMarker] = surfElems;

      /*--- Report the number and name of the marker to the console. ---*/

      cout << nElemBound[iMarker] << " boundary elements in index ";
      cout << iMarker << " (Marker = " << markerTag << ")." << endl;

      /*--- Instantiate the list of elements in the data structure. ---*/

      bound[iMarker] = new CPrimalGrid*[nElemBound[iMarker]];

      for (unsigned long jElem = 0; jElem < nElemBound[iMarker]; jElem++) {
        /*--- Not a mixed section. We already know the element type,
         which is stored ---*/

        vtkType = static_cast<int>(connElems[jElem * SU2_CONN_SIZE + 1]);

        /*--- Store the loop size more easily. ---*/

        npe = static_cast<int>(SU2_CONN_SIZE - SU2_CONN_SKIP);

        /*--- Store the nodes for this element more clearly. ---*/

        for (int j = 0; j < npe; j++) {
          unsigned long nn = jElem * SU2_CONN_SIZE + SU2_CONN_SKIP + j;
          connectivity[j] = connElems[nn];
        }

        /*--- Instantiate the boundary element object. ---*/

        switch (vtkType) {
          case LINE:
            bound[iMarker][iElem] = new CLine(connectivity[0], connectivity[1]);
            iElem++;
            nelemEdgeBound++;
            break;
          case TRIANGLE:
            bound[iMarker][iElem] = new CTriangle(connectivity[0], connectivity[1], connectivity[2]);
            iElem++;
            nelemTriangleBound++;
            break;
          case QUADRILATERAL:
            bound[iMarker][iElem] =
                new CQuadrilateral(connectivity[0], connectivity[1], connectivity[2], connectivity[3]);
            iElem++;
            nelemQuadBound++;
            break;
        }
      }

      /*--- Update config file lists in order to store the boundary
       information for this marker in the correct place. ---*/

      tagToMarker[config->GetMarkerCfgFileTagBound(markerTag)] = markerTag;
      config->SetMarkerAllTagBound(iMarker, markerTag);
      config->SetMarkerAllKindBC(iMarker, config->GetMarkerCfgFileKindBC(markerTag));
      config->SetMarkerAllMonitoring(iMarker, config->GetMarkerCfgFileMonitoring(markerTag));
      config->SetMarkerAllGeoEval(iMarker, config->GetMarkerCfgFileGeoEval(markerTag));
      config->SetMarkerAllDesigning(iMarker, config->GetMarkerCfgFileDesigning(markerTag));
      config->SetMarkerAllPlotting(iMarker, config->GetMarkerCfgFilePlotting(markerTag));
      config->SetMarkerAllAnalyze(iMarker, config->GetMarkerCfgFileAnalyze(markerTag));
      config->SetMarkerAllZoneInterface(iMarker, config->GetMarkerCfgFileZoneInterface(markerTag));
      config->SetMarkerAllDV(iMarker, config->GetMarkerCfgFileDV(markerTag));
      config->SetMarkerAllMoving(iMarker, config->GetMarkerCfgFileMoving(markerTag));
      config->SetMarkerAllDeformMesh(iMarker, config->GetMarkerCfgFileDeformMesh(markerTag));
      config->SetMarkerAllDeformMeshSymPlane(iMarker, config->GetMarkerCfgFileDeformMeshSymPlane(markerTag));
      config->SetMarkerAllDeformMeshInternal(iMarker, config->GetMarkerCfgFileDeformMeshInternal(markerTag));
      config->SetMarkerAllFluidLoad(iMarker, config->GetMarkerCfgFileFluidLoad(markerTag));
      config->SetMarkerAllPyCustom(iMarker, config->GetMarkerCfgFilePyCustom(markerTag));
      config->SetMarkerAllPerBound(iMarker, config->GetMarkerCfgFilePerBound(markerTag));
      config->SetMarkerAllSendRecv(iMarker, NONE);
      config->SetMarkerAllTurbomachinery(iMarker, config->GetMarkerCfgFileTurbomachinery(markerTag));
      config->SetMarkerAllTurbomachineryFlag(iMarker, config->GetMarkerCfgFileTurbomachineryFlag(markerTag));
      config->SetMarkerAllGiles(iMarker, config->GetMarkerCfgFileGiles(markerTag));
      config->SetMarkerAllMixingPlaneInterface(iMarker, config->GetMarkerCfgFileMixingPlaneInterface(markerTag));
      config->SetMarkerAllSobolevBC(iMarker, config->GetMarkerCfgFileSobolevBC(markerTag));
    }
  }
}

void CPhysicalGeometry::PrepareAdjacency(const CConfig* config) {
#ifdef HAVE_MPI
#ifdef HAVE_PARMETIS

  /*--- Resize the vector for the adjacency information (ParMETIS). ---*/

  adjNodes.clear();
  adjNodes.resize(nPoint);

  /*--- Create a partitioner object so we can transform the global
   index values stored in the elements to a local index. ---*/

  CLinearPartitioner pointPartitioner(globalNPointDomain, 0);
  const unsigned long firstIndex = pointPartitioner.GetFirstIndexOnRank(rank);

  /*--- Loop over all elements that are now loaded and store adjacency. ---*/

  for (unsigned long iElem = 0; iElem < nElem; iElem++) {
    /*--- Store the connectivity for this element more easily. ---*/
    unsigned long connectivity[8] = {0};
    for (unsigned long iNode = 0; iNode < elem[iElem]->GetnNodes(); iNode++) {
      connectivity[iNode] = elem[iElem]->GetNode(iNode);
    }

    /*--- Instantiate this element and build adjacency structure. ---*/

    switch (elem[iElem]->GetVTKType()) {
      case TRIANGLE:

        /*--- Decide whether we need to store the adjacency for any nodes
         in the current element, i.e., check if any of the nodes have a
         global index value within the range of our linear partitioning. ---*/

        for (unsigned long iNode = 0; iNode < N_POINTS_TRIANGLE; iNode++) {
          const long localIndex = connectivity[iNode] - firstIndex;

          if ((localIndex >= 0) && (localIndex < (long)nPoint)) {
            /*--- This node is within our linear partition.
             Add the neighboring nodes to this nodes' adjacency list. ---*/

            for (unsigned long jNode = 0; jNode < N_POINTS_TRIANGLE; jNode++) {
              /*--- Build adjacency assuming the VTK connectivity ---*/

              if (iNode != jNode) adjNodes[localIndex].push_back(connectivity[jNode]);
            }
          }
        }

        break;

      case QUADRILATERAL:

        /*--- Decide whether we need to store the adjacency for any nodes
         in the current element, i.e., check if any of the nodes have a
         global index value within the range of our linear partitioning. ---*/

        for (unsigned long iNode = 0; iNode < N_POINTS_QUADRILATERAL; iNode++) {
          const long localIndex = connectivity[iNode] - firstIndex;

          if ((localIndex >= 0) && (localIndex < (long)nPoint)) {
            /*--- This node is within our linear partition.
             Add the neighboring nodes to this nodes' adjacency list. ---*/

            /*--- Build adjacency assuming the VTK connectivity ---*/

            adjNodes[localIndex].push_back(connectivity[(iNode + 1) % 4]);
            adjNodes[localIndex].push_back(connectivity[(iNode + 3) % 4]);
          }
        }

        break;

      case TETRAHEDRON:

        /*--- Decide whether we need to store the adjacency for any nodes
         in the current element, i.e., check if any of the nodes have a
         global index value within the range of our linear partitioning. ---*/

        for (unsigned long iNode = 0; iNode < N_POINTS_TETRAHEDRON; iNode++) {
          const long localIndex = connectivity[iNode] - firstIndex;

          if ((localIndex >= 0) && (localIndex < (long)nPoint)) {
            /*--- This node is within our linear partition.
             Add the neighboring nodes to this nodes' adjacency list. ---*/

            for (unsigned long jNode = 0; jNode < N_POINTS_TETRAHEDRON; jNode++) {
              /*--- Build adjacency assuming the VTK connectivity ---*/

              if (iNode != jNode) adjNodes[localIndex].push_back(connectivity[jNode]);
            }
          }
        }

        break;

      case HEXAHEDRON:

        /*--- Decide whether we need to store the adjacency for any nodes
         in the current element, i.e., check if any of the nodes have a
         global index value within the range of our linear partitioning. ---*/

        for (unsigned long iNode = 0; iNode < N_POINTS_HEXAHEDRON; iNode++) {
          const long localIndex = connectivity[iNode] - firstIndex;

          if ((localIndex >= 0) && (localIndex < (long)nPoint)) {
            /*--- This node is within our linear partition.
             Add the neighboring nodes to this nodes' adjacency list. ---*/

            /*--- Build adjacency assuming the VTK connectivity ---*/

            if (iNode < 4) {
              adjNodes[localIndex].push_back(connectivity[(iNode + 1) % 4]);
              adjNodes[localIndex].push_back(connectivity[(iNode + 3) % 4]);
            } else {
              adjNodes[localIndex].push_back(connectivity[(iNode - 3) % 4 + 4]);
              adjNodes[localIndex].push_back(connectivity[(iNode - 1) % 4 + 4]);
            }
            adjNodes[localIndex].push_back(connectivity[(iNode + 4) % 8]);
          }
        }

        break;

      case PRISM:

        /*--- Decide whether we need to store the adjacency for any nodes
         in the current element, i.e., check if any of the nodes have a
         global index value within the range of our linear partitioning. ---*/

        for (unsigned long iNode = 0; iNode < N_POINTS_PRISM; iNode++) {
          const long localIndex = connectivity[iNode] - firstIndex;

          if ((localIndex >= 0) && (localIndex < (long)nPoint)) {
            /*--- This node is within our linear partition.
             Add the neighboring nodes to this nodes' adjacency list. ---*/

            /*--- Build adjacency assuming the VTK connectivity ---*/

            if (iNode < 3) {
              adjNodes[localIndex].push_back(connectivity[(iNode + 1) % 3]);
              adjNodes[localIndex].push_back(connectivity[(iNode + 2) % 3]);
            } else {
              adjNodes[localIndex].push_back(connectivity[(iNode - 2) % 3 + 3]);
              adjNodes[localIndex].push_back(connectivity[(iNode - 1) % 3 + 3]);
            }
            adjNodes[localIndex].push_back(connectivity[(iNode + 3) % 6]);
          }
        }

        break;

      case PYRAMID:

        /*--- Decide whether we need to store the adjacency for any nodes
         in the current element, i.e., check if any of the nodes have a
         global index value within the range of our linear partitioning. ---*/

        for (unsigned long iNode = 0; iNode < N_POINTS_PYRAMID; iNode++) {
          const long localIndex = connectivity[iNode] - firstIndex;

          if ((localIndex >= 0) && (localIndex < (long)nPoint)) {
            /*--- This node is within our linear partition.
             Add the neighboring nodes to this nodes' adjacency list. ---*/

            /*--- Build adjacency assuming the VTK connectivity ---*/

            if (iNode < 4) {
              adjNodes[localIndex].push_back(connectivity[(iNode + 1) % 4]);
              adjNodes[localIndex].push_back(connectivity[(iNode + 3) % 4]);
              adjNodes[localIndex].push_back(connectivity[4]);
            } else {
              adjNodes[localIndex].push_back(connectivity[0]);
              adjNodes[localIndex].push_back(connectivity[1]);
              adjNodes[localIndex].push_back(connectivity[2]);
              adjNodes[localIndex].push_back(connectivity[3]);
            }
          }
        }

        break;

      default:
        SU2_MPI::Error("Element type not supported!", CURRENT_FUNCTION);
        break;
    }
  }

  /*--- Prepare the adjacency information that ParMETIS will need for
   completing the graph partitioning in parallel. ---*/

  SortAdjacency(config);

#endif
#endif
}

void CPhysicalGeometry::CheckIntElemOrientation(const CConfig* config) {
  unsigned long triaFlip = 0, quadFlip = 0, tetFlip = 0, prismFlip = 0, hexaFlip = 0, pyramFlip = 0;
  unsigned long quadError = 0, prismError = 0, hexaError = 0, pyramError = 0;

  SU2_OMP_PARALLEL_(reduction(+ : triaFlip, quadFlip, tetFlip, prismFlip, hexaFlip, pyramFlip)) {
    /*--- Lambda to test triangles. Normal should be positive in the z direction (right hand rule). ---*/
    auto checkTria = [this](unsigned long iElem, int node1, int node2, int node3) {
      const auto coord1 = nodes->GetCoord(elem[iElem]->GetNode(node1));
      const auto coord2 = nodes->GetCoord(elem[iElem]->GetNode(node2));
      const auto coord3 = nodes->GetCoord(elem[iElem]->GetNode(node3));
      constexpr int nDim = 2;
      su2double a[nDim] = {0.0}, b[nDim] = {0.0};
      GeometryToolbox::Distance(nDim, coord2, coord1, a);
      GeometryToolbox::Distance(nDim, coord3, coord1, b);
      return a[0] * b[1] - a[1] * b[0] < 0.0;
    };

    /*--- Lambda to test tetrahedrons, volume must be positive,
     * the normal of any face must point towards the other point. ---*/
    auto checkTetra = [this](unsigned long iElem, int node1, int node2, int node3, int node4) {
      const auto coord1 = nodes->GetCoord(elem[iElem]->GetNode(node1));
      const auto coord2 = nodes->GetCoord(elem[iElem]->GetNode(node2));
      const auto coord3 = nodes->GetCoord(elem[iElem]->GetNode(node3));
      const auto coord4 = nodes->GetCoord(elem[iElem]->GetNode(node4));
      constexpr int nDim = 3;
      su2double a[nDim] = {0.0}, b[nDim] = {0.0}, c[nDim] = {0.0}, n[nDim] = {0.0};
      GeometryToolbox::Distance(nDim, coord2, coord1, a);
      GeometryToolbox::Distance(nDim, coord3, coord1, b);
      GeometryToolbox::Distance(nDim, coord4, coord1, c);
      GeometryToolbox::CrossProduct(a, b, n);
      return GeometryToolbox::DotProduct(nDim, n, c) < 0.0;
    };

    /*--- Loop over all the elements. ---*/

    SU2_OMP_FOR_DYN(roundUpDiv(nElem, 2 * omp_get_max_threads()))
    for (auto iElem = 0ul; iElem < nElem; iElem++) {
      /*--- 2D grid. ---*/

      if (elem[iElem]->GetVTKType() == TRIANGLE) {
        if (checkTria(iElem, 0, 1, 2)) {
          elem[iElem]->ChangeOrientation();
          triaFlip++;
        }
      }

      if (elem[iElem]->GetVTKType() == QUADRILATERAL) {
        /*--- Two triangles. ---*/
        bool test1 = checkTria(iElem, 0, 1, 2);
        bool test2 = checkTria(iElem, 0, 2, 3);

        if (test1 && test2) {
          elem[iElem]->ChangeOrientation();
          quadFlip++;
        } else if (test1 || test2) {
          /*--- If one test fails and the other passes the
           * element probably has serious problems. ---*/
          SU2_OMP_ATOMIC
          quadError++;
        }
      }

      /*--- 3D grid. ---*/

      if (elem[iElem]->GetVTKType() == TETRAHEDRON) {
        if (checkTetra(iElem, 0, 1, 2, 3)) {
          elem[iElem]->ChangeOrientation();
          tetFlip++;
        }
      }

      if (elem[iElem]->GetVTKType() == PYRAMID) {
        /*--- Slice across top vertex into 2 tets. ---*/
        bool test1 = checkTetra(iElem, 0, 1, 2, 4);
        bool test2 = checkTetra(iElem, 2, 3, 0, 4);

        if (test1 && test2) {
          elem[iElem]->ChangeOrientation();
          pyramFlip++;
        } else if (test1 || test2) {
          SU2_OMP_ATOMIC
          pyramError++;
        }
      }

      if (elem[iElem]->GetVTKType() == PRISM) {
        /*--- The triangular faces should point at each other. ---*/
        bool test1 = checkTetra(iElem, 0, 2, 1, 3);
        bool test2 = checkTetra(iElem, 3, 4, 5, 2);

        if (test1 && test2) {
          elem[iElem]->ChangeOrientation();
          prismFlip++;
        } else if (test1 || test2) {
          SU2_OMP_ATOMIC
          prismError++;
        }
      }

      if (elem[iElem]->GetVTKType() == HEXAHEDRON) {
        /*--- The base points at the top. ---*/
        bool test1 = checkTetra(iElem, 0, 1, 2, 5);
        bool test2 = checkTetra(iElem, 0, 2, 3, 7);
        /*--- The top points at the base. ---*/
        bool test3 = checkTetra(iElem, 4, 6, 5, 1);
        bool test4 = checkTetra(iElem, 4, 7, 6, 3);

        if (test1 && test2 && test3 && test4) {
          elem[iElem]->ChangeOrientation();
          hexaFlip++;
        } else if (test1 || test2 || test3 || test4) {
          SU2_OMP_ATOMIC
          hexaError++;
        }
      }
    }
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL

  auto reduce = [](unsigned long& val) {
    unsigned long tmp = val;
    SU2_MPI::Allreduce(&tmp, &val, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  };
  reduce(triaFlip);
  reduce(quadFlip);
  reduce(tetFlip);
  reduce(pyramFlip);
  reduce(prismFlip);
  reduce(hexaFlip);
  reduce(quadError);
  reduce(pyramError);
  reduce(prismError);
  reduce(hexaError);

  if (rank == MASTER_NODE) {
    string start("There has been a re-orientation of ");
    if (triaFlip) cout << start << triaFlip << " TRIANGLE volume elements." << endl;
    if (quadFlip) cout << start << quadFlip << " QUADRILATERAL volume elements." << endl;
    if (tetFlip) cout << start << tetFlip << " TETRAHEDRON volume elements." << endl;
    if (hexaFlip) cout << start << hexaFlip << " HEXAHEDRON volume elements." << endl;
    if (pyramFlip) cout << start << pyramFlip << " PYRAMID volume elements." << endl;
    if (prismFlip) cout << start << prismFlip << " PRISM volume elements." << endl;

    if (quadError + pyramError + prismError + hexaError) {
      cout << ">>> WARNING: ";
      if (quadError) cout << quadError << " QUADRILATERAL, ";
      if (pyramError) cout << pyramError << " PYRAMID, ";
      if (prismError) cout << prismError << " PRISM, ";
      if (hexaError) cout << hexaError << " HEXAHEDRON, ";
      cout << "volume elements are distorted.\n    It was not possible "
              "to determine if their orientation is correct."
           << endl;
    }

    if (triaFlip + quadFlip + tetFlip + hexaFlip + pyramFlip + prismFlip + quadError + pyramError + prismError +
            hexaError ==
        0) {
      cout << "All volume elements are correctly oriented." << endl;
    }
  }
}

void CPhysicalGeometry::CheckBoundElemOrientation(const CConfig* config) {
  unsigned long lineFlip = 0, triaFlip = 0, quadFlip = 0, quadError = 0;

  SU2_OMP_PARALLEL_(reduction(+ : lineFlip, triaFlip, quadFlip, quadError)) {
    /*--- Lambda to test tetrahedrons. ---*/
    auto checkTetra = [this](unsigned long point1, unsigned long point2, unsigned long point3, unsigned long point4) {
      const auto coord1 = nodes->GetCoord(point1);
      const auto coord2 = nodes->GetCoord(point2);
      const auto coord3 = nodes->GetCoord(point3);
      const auto coord4 = nodes->GetCoord(point4);
      constexpr int nDim = 3;
      su2double a[nDim] = {0.0}, b[nDim] = {0.0}, c[nDim] = {0.0}, n[nDim] = {0.0};
      GeometryToolbox::Distance(nDim, coord2, coord1, a);
      GeometryToolbox::Distance(nDim, coord3, coord1, b);
      GeometryToolbox::Distance(nDim, coord4, coord1, c);
      GeometryToolbox::CrossProduct(a, b, n);
      return GeometryToolbox::DotProduct(nDim, n, c) < 0.0;
    };

    for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) == INTERNAL_BOUNDARY) continue;

      SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
      for (auto iElemSurface = 0ul; iElemSurface < nElemBound[iMarker]; iElemSurface++) {
        /*--- Pick a reference point inside the domain that is not part of the surface element. ---*/
        const auto iElemDomain = bound[iMarker][iElemSurface]->GetDomainElement();
        unsigned long pointDomain = 0;

        for (auto iNodeDomain = 0u; iNodeDomain < elem[iElemDomain]->GetnNodes(); iNodeDomain++) {
          pointDomain = elem[iElemDomain]->GetNode(iNodeDomain);
          bool find = false;
          for (auto iNodeSurface = 0u; iNodeSurface < bound[iMarker][iElemSurface]->GetnNodes(); iNodeSurface++) {
            auto pointSurface = bound[iMarker][iElemSurface]->GetNode(iNodeSurface);
            if (pointSurface == pointDomain) {
              find = true;
              break;
            }
          }
          if (!find) break;
        }

        /*--- 2D grid. ---*/

        if (bound[iMarker][iElemSurface]->GetVTKType() == LINE) {
          auto point1Surface = bound[iMarker][iElemSurface]->GetNode(0);
          auto point2Surface = bound[iMarker][iElemSurface]->GetNode(1);
          const auto coord1 = nodes->GetCoord(point1Surface);
          const auto coord2 = nodes->GetCoord(point2Surface);
          const auto coord3 = nodes->GetCoord(pointDomain);

          /*--- The normal of the triangle formed by the line and domain
           * point should point in the positive z direction. ---*/
          constexpr int nDim = 2;
          su2double a[nDim] = {0.0}, b[nDim] = {0.0};
          GeometryToolbox::Distance(nDim, coord2, coord1, a);
          GeometryToolbox::Distance(nDim, coord3, coord1, b);
          bool test = a[0] * b[1] - a[1] * b[0] < 0.0;

          if (test) {
            bound[iMarker][iElemSurface]->ChangeOrientation();
            lineFlip++;
          }
        }

        /*--- 3D grid. ---*/

        if (bound[iMarker][iElemSurface]->GetVTKType() == TRIANGLE) {
          auto point1Surface = bound[iMarker][iElemSurface]->GetNode(0);
          auto point2Surface = bound[iMarker][iElemSurface]->GetNode(1);
          auto point3Surface = bound[iMarker][iElemSurface]->GetNode(2);

          /*--- The normal of the triangle should point into the domain,
           * resulting in a tetrahedron with positive volume. ---*/
          if (checkTetra(point1Surface, point2Surface, point3Surface, pointDomain)) {
            bound[iMarker][iElemSurface]->ChangeOrientation();
            triaFlip++;
          }
        }

        if (bound[iMarker][iElemSurface]->GetVTKType() == QUADRILATERAL) {
          auto point1Surface = bound[iMarker][iElemSurface]->GetNode(0);
          auto point2Surface = bound[iMarker][iElemSurface]->GetNode(1);
          auto point3Surface = bound[iMarker][iElemSurface]->GetNode(2);
          auto point4Surface = bound[iMarker][iElemSurface]->GetNode(3);

          /*--- Divide quadrilateral/pyramid into triangles/tetrahedrons. ---*/
          int test1 = checkTetra(point1Surface, point2Surface, point3Surface, pointDomain);
          int test2 = checkTetra(point2Surface, point3Surface, point4Surface, pointDomain);
          int test3 = checkTetra(point3Surface, point4Surface, point1Surface, pointDomain);
          int test4 = checkTetra(point4Surface, point1Surface, point2Surface, pointDomain);

          if (test1 + test2 + test3 + test4 >= 3) {
            /*--- If 3 or 4 tests fail there is > 75% chance flipping is the right choice. ---*/
            bound[iMarker][iElemSurface]->ChangeOrientation();
            quadFlip++;
          } else if (test1 + test2 + test3 + test4 == 2) {
            /*--- If 50/50 we cannot be sure of what to do -> report to user.
             * If only one test fails it is probably (75%) due to skewness or warping. ---*/
            quadError++;
          }
        }
      }
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL

  auto reduce = [](unsigned long& val) {
    unsigned long tmp = val;
    SU2_MPI::Allreduce(&tmp, &val, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  };
  reduce(lineFlip);
  reduce(triaFlip);
  reduce(quadFlip);
  reduce(quadError);

  if (rank == MASTER_NODE) {
    string start("There has been a re-orientation of ");
    if (lineFlip) cout << start << lineFlip << " LINE surface elements." << endl;
    if (triaFlip) cout << start << triaFlip << " TRIANGLE surface elements." << endl;
    if (quadFlip) cout << start << quadFlip << " QUADRILATERAL surface elements." << endl;

    if (quadError) {
      cout << ">>> WARNING: " << quadError
           << " QUADRILATERAL surface elements are distorted.\n"
              "    It was not possible to determine if their orientation is correct."
           << endl;
    }

    if (lineFlip + triaFlip + quadFlip + quadError == 0) {
      cout << "All surface elements are correctly oriented." << endl;
    }
  }
}

void CPhysicalGeometry::SetPositiveZArea(CConfig* config) {
  unsigned short iMarker, boundary, monitoring;
  unsigned long iVertex, iPoint;
  su2double *normal, positiveXArea, positiveYArea, positiveZArea, wettedArea,
      coordX = 0.0, coordY = 0.0, coordZ = 0.0, minCoordX = 1E10, minCoordY = 1E10, minCoordZ = 1E10, maxCoordX = -1E10,
      maxCoordY = -1E10, maxCoordZ = -1E10, totalMinCoordX = 1E10, totalMinCoordY = 1E10, totalMinCoordZ = 1E10,
      totalMaxCoordX = -1E10, totalMaxCoordY = -1E10, totalMaxCoordZ = -1E10;
  su2double totalPositiveXArea = 0.0, totalPositiveYArea = 0.0, totalPositiveZArea = 0.0, totalWettedArea = 0.0,
            axiFactor;

  const bool axisymmetric = config->GetAxisymmetric();
  const bool fea = config->GetStructuralProblem();

  positiveXArea = 0.0;
  positiveYArea = 0.0;
  positiveZArea = 0.0;
  wettedArea = 0.0;

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    boundary = config->GetMarkerAllKindBC(iMarker);
    monitoring = config->GetMarkerAllMonitoring(iMarker);

    if (((config->GetSolidWall(iMarker) || boundary == LOAD_BOUNDARY || boundary == DISPLACEMENT_BOUNDARY) &&
         monitoring == YES) ||
        fea) {
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        iPoint = vertex[iMarker][iVertex]->GetNode();

        if (nodes->GetDomain(iPoint)) {
          normal = vertex[iMarker][iVertex]->GetNormal();
          coordX = nodes->GetCoord(iPoint, 0);
          coordY = nodes->GetCoord(iPoint, 1);
          if (nDim == 3) coordZ = nodes->GetCoord(iPoint, 2);

          if (axisymmetric)
            axiFactor = 2.0 * PI_NUMBER * nodes->GetCoord(iPoint, 1);
          else
            axiFactor = 1.0;

          wettedArea += axiFactor * GeometryToolbox::Norm(nDim, normal);

          if (normal[0] < 0) positiveXArea -= normal[0];
          if (normal[1] < 0) positiveYArea -= normal[1];
          if ((nDim == 3) && (normal[2] < 0)) positiveZArea -= normal[2];

          if (coordX < minCoordX) minCoordX = coordX;
          if (coordX > maxCoordX) maxCoordX = coordX;

          if (coordY < minCoordY) minCoordY = coordY;
          if (coordY > maxCoordY) maxCoordY = coordY;

          if (nDim == 3) {
            if (coordZ < minCoordZ) minCoordZ = coordZ;
            if (coordZ > maxCoordZ) maxCoordZ = coordZ;
          }
        }
      }
    }
  }

  SU2_MPI::Allreduce(&positiveXArea, &totalPositiveXArea, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&positiveYArea, &totalPositiveYArea, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&positiveZArea, &totalPositiveZArea, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  SU2_MPI::Allreduce(&minCoordX, &totalMinCoordX, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&minCoordY, &totalMinCoordY, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&minCoordZ, &totalMinCoordZ, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());

  SU2_MPI::Allreduce(&maxCoordX, &totalMaxCoordX, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&maxCoordY, &totalMaxCoordY, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&maxCoordZ, &totalMaxCoordZ, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  SU2_MPI::Allreduce(&wettedArea, &totalWettedArea, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  /*--- Set a reference area if no value is provided ---*/

  const string l = (config->GetSystemMeasurements() == SI) ? " m" : " ft";
  const string a = (config->GetSystemMeasurements() == SI) ? " m^2" : " ft^2";
  const bool d3 = (nDim == 3);

  if (config->GetRefArea() == 0.0) {
    if (d3)
      config->SetRefArea(totalPositiveZArea);
    else
      config->SetRefArea(totalPositiveYArea);

    if (rank == MASTER_NODE) {
      if (d3)
        cout << "Reference area = " << totalPositiveZArea << a << ".\n";
      else
        cout << "Reference length = " << totalPositiveYArea << l << ".\n";
    }
  }

  /*--- Set a semi-span value if no value is provided ---*/

  if (config->GetSemiSpan() == 0.0) {
    if (d3)
      config->SetSemiSpan(fabs(totalMaxCoordY));
    else
      config->SetSemiSpan(1.0);

    if (d3 && (rank == MASTER_NODE)) {
      cout << "Semi-span length = " << totalMaxCoordY << l << ".\n";
    }
  }

  if (rank == MASTER_NODE) {
    if (fea)
      cout << "Surface area = " << totalWettedArea;
    else
      cout << "Wetted area = " << totalWettedArea;
    if (d3 || axisymmetric)
      cout << a << ".\n";
    else
      cout << l << ".\n";

    cout << "Area projection in the x-plane = " << totalPositiveXArea << (d3 ? a : l);
    cout << ", y-plane = " << totalPositiveYArea << (d3 ? a : l);
    if (d3) cout << ", z-plane = " << totalPositiveZArea << a;
    cout << ".\n";

    cout << "Max. coordinate in the x-direction = " << totalMaxCoordX << l;
    cout << ", y-direction = " << totalMaxCoordY << l;
    if (d3) cout << ", z-direction = " << totalMaxCoordZ << l;
    cout << ".\n";

    cout << "Min. coordinate in the x-direction = " << totalMinCoordX << l;
    cout << ", y-direction = " << totalMinCoordY << l;
    if (d3) cout << ", z-direction = " << totalMinCoordZ << l;
    cout << "." << endl;
  }
}

void CPhysicalGeometry::SetPointConnectivity() {
  vector<vector<unsigned long> > points(nPoint);

  SU2_OMP_PARALLEL {
    unsigned short nodeNeighbor, iNode, iNeighbor;
    unsigned long jElem, pointNeighbor, iPoint, iElem;

    /*--- Loop over all the elements ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      vector<vector<long> > elems(nPoint);

      for (iElem = 0; iElem < nElem; iElem++) {
        /*--- Loop over all the nodes of an element ---*/
        for (iNode = 0; iNode < elem[iElem]->GetnNodes(); iNode++) {
          iPoint = elem[iElem]->GetNode(iNode);
          elems[iPoint].push_back(iElem);
        }
      }
      nodes->SetElems(elems);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    /*--- Loop over all the points ---*/

    SU2_OMP_FOR_DYN(roundUpDiv(nPoint, 2 * omp_get_max_threads()))
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      /*--- Loop over all elements shared by the point ---*/

      for (iElem = 0; iElem < nodes->GetnElem(iPoint); iElem++) {
        jElem = nodes->GetElem(iPoint, iElem);

        /*--- If we find the point iPoint in the surrounding element ---*/

        for (iNode = 0; iNode < elem[jElem]->GetnNodes(); iNode++) {
          if (elem[jElem]->GetNode(iNode) != iPoint) continue;

          /*--- Localize the local index of the neighbor of iPoint in the element ---*/

          for (iNeighbor = 0; iNeighbor < elem[jElem]->GetnNeighborNodes(iNode); iNeighbor++) {
            nodeNeighbor = elem[jElem]->GetNeighborNodes(iNode, iNeighbor);
            pointNeighbor = elem[jElem]->GetNode(nodeNeighbor);

            /*--- Store the point into the point, if it is new ---*/
            auto end = points[iPoint].end();
            if (find(points[iPoint].begin(), end, pointNeighbor) == end) points[iPoint].push_back(pointNeighbor);
          }
        }
      }

      /*--- Sort the neighbors in ascending order so that the edge numbering done in
       *    SetEdges matches the upper-CSR ordering of the sparse pattern. This makes
       *    the edge->upper-block map the identity for the CSysMatrix LDU storage. ---*/
      sort(points[iPoint].begin(), points[iPoint].end());

      /*--- Set the number of neighbors variable, this is important for JST and multigrid in parallel. ---*/
      nodes->SetnNeighbor(iPoint, points[iPoint].size());
    }
    END_SU2_OMP_FOR

    SU2_OMP_MASTER
    nodes->SetPoints(points);
    END_SU2_OMP_MASTER
  }
  END_SU2_OMP_PARALLEL
}

void CPhysicalGeometry::SetRCMOrdering(CConfig* config) {
  /*--- The result is the RCM ordering, during the process it is also used as
   * the queue of new points considered by the algorithm. This is possible
   * because points move from the front of the queue to the back of the result,
   * which is equivalent to incrementing an integer marking the end of the
   * result and the start of the queue. ---*/
  vector<char> inQueue(nPoint, false);
  vector<unsigned long> result;
  result.reserve(nPoint);
  unsigned long queueStart = 0;

  /*--- Exclude halo nodes from the ordering process. ---*/
  for (auto iPoint = nPointDomain; iPoint < nPoint; iPoint++) {
    inQueue[iPoint] = true;
  }

  const auto numSeeds = std::max<unsigned short>(1, config->GetRCMNumSeeds());
  constexpr auto unreached = std::numeric_limits<unsigned long>::max();
  vector<unsigned long> dist;
  if (numSeeds > 1) dist.assign(nPoint, unreached);
  vector<unsigned long> component, bfsQueue;

  /*--- Repeat as many times as necessary to handle disconnected graphs. ---*/
  while (result.size() < nPointDomain) {
    /*--- Select the node with the lowest degree in the grid as the first seed. ---*/
    auto addPoint = nPoint;
    auto minDegree = std::numeric_limits<unsigned short>::max();
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      auto degree = nodes->GetnPoint(iPoint);
      if (!inQueue[iPoint] && degree < minDegree) {
        minDegree = degree;
        addPoint = iPoint;
      }
    }
    if (addPoint == nPoint) {
      SU2_MPI::Error("RCM ordering failed", CURRENT_FUNCTION);
    }

    /*--- Farthest-point sampling: grow the seed set with up to numSeeds-1 more points, each
     * the node with the largest BFS distance (within this connected component) from every
     * seed picked so far. Starting the RCM growth from several spread-out fronts instead of
     * one bounds the number of levels by the covering radius of the seed set rather than the
     * full component diameter, while keeping the RCM ordering local (and hence bandwidth and
     * ILU quality) around each front.
     * The distance from each point to its nearest seed is maintained incrementally: the first
     * seed does a full BFS of the component, each later seed only relaxes the points it is
     * strictly closer to than all previous seeds, keeping the total work close to a single
     * BFS instead of one BFS per seed. ---*/
    vector<unsigned long> seeds(1, addPoint);
    if (numSeeds > 1) {
      auto relaxFrom = [&](unsigned long seed) {
        dist[seed] = 0;
        bfsQueue.clear();
        bfsQueue.push_back(seed);
        for (auto iBfs = 0ul; iBfs < bfsQueue.size(); ++iBfs) {
          const auto iPoint = bfsQueue[iBfs];
          for (auto iNode = 0u; iNode < nodes->GetnPoint(iPoint); iNode++) {
            const auto jPoint = nodes->GetPoint(iPoint, iNode);
            if (!inQueue[jPoint] && dist[iPoint] + 1 < dist[jPoint]) {
              dist[jPoint] = dist[iPoint] + 1;
              bfsQueue.push_back(jPoint);
            }
          }
        }
      };
      relaxFrom(addPoint);
      /*--- The first BFS reaches exactly the connected component of the seed. ---*/
      component = bfsQueue;
      for (auto iSeed = 1u; iSeed < numSeeds; ++iSeed) {
        auto farthest = addPoint;
        for (const auto iPoint : component)
          if (dist[iPoint] > dist[farthest]) farthest = iPoint;
        /*--- The component is already fully covered by the existing seeds. ---*/
        if (dist[farthest] == 0) break;
        seeds.push_back(farthest);
        relaxFrom(farthest);
      }
    }

    /*--- Seed the queue with all selected fronts. ---*/
    for (auto seed : seeds) {
      result.push_back(seed);
      inQueue[seed] = true;
    }

    /*--- Loop until reorganizing all nodes connected to the seeds. This will
     * also terminate early once the ordering + queue include all points. ---*/
    while (queueStart < result.size() && result.size() < nPointDomain) {
      /*--- Move the start of the queue, equivalent to taking from the front of
       * the queue and inserting at the end of the result. ---*/
      addPoint = result[queueStart];
      ++queueStart;

      /*--- Add all adjacent nodes to the queue in increasing order of their
       degree, checking if the element is already in the queue. ---*/
      auto currEnd = result.end();
      for (auto iNode = 0u; iNode < nodes->GetnPoint(addPoint); iNode++) {
        const auto adjPoint = nodes->GetPoint(addPoint, iNode);
        if (!inQueue[adjPoint]) {
          result.push_back(adjPoint);
          inQueue[adjPoint] = true;
        }
      }

      /*--- Sort the new points based on the number of neighbors (degree). ---*/
      stable_sort(currEnd, result.end(), [&](unsigned long iPoint, unsigned long jPoint) {
        return nodes->GetnPoint(iPoint) < nodes->GetnPoint(jPoint);
      });
    }
  }
  reverse(result.begin(), result.end());

  /*--- Check that all the points have been added ---*/
  for (const auto status : inQueue) {
    if (!status) SU2_MPI::Error("RCM ordering failed", CURRENT_FUNCTION);
  }

  /*--- Add the MPI points ---*/
  for (auto iPoint = nPointDomain; iPoint < nPoint; iPoint++) {
    result.push_back(iPoint);
  }

  /*--- Reset old data structures ---*/

  nodes->ResetElems();
  nodes->ResetPoints();

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    nodes->ResetBoundary(iPoint);
    nodes->SetPhysicalBoundary(iPoint, false);
    nodes->SetSolidBoundary(iPoint, false);
    nodes->SetViscousBoundary(iPoint, false);
    nodes->SetPeriodicBoundary(iPoint, false);
    nodes->SetDomain(iPoint, true);
  }

  /*--- Set the new coordinates ---*/

  su2activematrix auxCoord(nPoint, nDim);
  vector<unsigned long> auxGlobalIndex(nPoint);

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    auxGlobalIndex[iPoint] = nodes->GetGlobalIndex(iPoint);
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      auxCoord(iPoint, iDim) = nodes->GetCoord(iPoint, iDim);
    }
  }

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    nodes->SetGlobalIndex(iPoint, auxGlobalIndex[result[iPoint]]);
    nodes->SetCoord(iPoint, auxCoord[result[iPoint]]);
  }

  /*--- Set the new conectivities ---*/

  auto& invResult = auxGlobalIndex;  // alias to re-use storage
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    invResult[result[iPoint]] = iPoint;
  }

  for (auto iElem = 0ul; iElem < nElem; iElem++) {
    for (auto iNode = 0u; iNode < elem[iElem]->GetnNodes(); iNode++) {
      auto iPoint = elem[iElem]->GetNode(iNode);
      elem[iElem]->SetNode(iNode, invResult[iPoint]);
    }
  }

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    for (auto iElem = 0ul; iElem < nElemBound[iMarker]; iElem++) {
      if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE && config->GetMarkerAllSendRecv(iMarker) < 0) {
        nodes->SetDomain(bound[iMarker][iElem]->GetNode(0), false);
      }

      for (auto iNode = 0u; iNode < bound[iMarker][iElem]->GetnNodes(); iNode++) {
        auto iPoint = bound[iMarker][iElem]->GetNode(iNode);
        bound[iMarker][iElem]->SetNode(iNode, invResult[iPoint]);
        nodes->SetBoundary(invResult[iPoint], nMarker);
        if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE &&
            config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY &&
            config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY &&
            config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)
          nodes->SetPhysicalBoundary(invResult[iPoint], true);

        if (config->GetSolidWall(iMarker)) nodes->SetSolidBoundary(invResult[iPoint], true);

        if (config->GetViscousWall(iMarker)) nodes->SetViscousBoundary(invResult[iPoint], true);

        if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY)
          nodes->SetPeriodicBoundary(invResult[iPoint], true);
      }
    }
  }
}

void CPhysicalGeometry::SetElementConnectivity() {
  unsigned short firstElemFace, secondElemFace, iFace, iNode, jElem;
  unsigned long facePoint, testElem, iElem;

  /*--- Loop over all the elements, faces and nodes ---*/

  for (iElem = 0; iElem < nElem; iElem++)
    for (iFace = 0; iFace < elem[iElem]->GetnFaces(); iFace++)
      for (iNode = 0; iNode < elem[iElem]->GetnNodesFace(iFace); iNode++) {
        facePoint = elem[iElem]->GetNode(elem[iElem]->GetFaces(iFace, iNode));

        /*--- Loop over all elements sharing the face point ---*/

        for (jElem = 0; jElem < nodes->GetnElem(facePoint); jElem++) {
          testElem = nodes->GetElem(facePoint, jElem);

          /*--- If it is a new element in this face ---*/

          if ((elem[iElem]->GetNeighborElements(iFace) == -1) && (iElem < testElem) &&
              FindFace(iElem, testElem, firstElemFace, secondElemFace)) {
            /*--- Localize which faces are sharing both elements ---*/

            elem[iElem]->SetNeighborElements(testElem, firstElemFace);

            /*--- Store the element for both elements ---*/

            elem[testElem]->SetNeighborElements(iElem, secondElemFace);
          }
        }
      }
}

void CPhysicalGeometry::SetBoundVolume() {
  unsigned short cont, iMarker, iElem, iNodeDomain, iNodeSurface;
  unsigned long pointDomain, pointSurface, point, iElemSurface, iElemDomain;
  bool checkVol;

  for (iMarker = 0; iMarker < nMarker; iMarker++)
    for (iElemSurface = 0; iElemSurface < nElemBound[iMarker]; iElemSurface++) {
      /*--- Choose and arbitrary point from the surface --*/
      point = bound[iMarker][iElemSurface]->GetNode(0);
      checkVol = false;

      for (iElem = 0; iElem < nodes->GetnElem(point); iElem++) {
        /*--- Look for elements surrounding that point --*/
        cont = 0;
        iElemDomain = nodes->GetElem(point, iElem);
        for (iNodeDomain = 0; iNodeDomain < elem[iElemDomain]->GetnNodes(); iNodeDomain++) {
          pointDomain = elem[iElemDomain]->GetNode(iNodeDomain);
          for (iNodeSurface = 0; iNodeSurface < bound[iMarker][iElemSurface]->GetnNodes(); iNodeSurface++) {
            pointSurface = bound[iMarker][iElemSurface]->GetNode(iNodeSurface);
            if (pointSurface == pointDomain) cont++;
            if (cont == bound[iMarker][iElemSurface]->GetnNodes()) break;
          }
          if (cont == bound[iMarker][iElemSurface]->GetnNodes()) break;
        }

        if (cont == bound[iMarker][iElemSurface]->GetnNodes()) {
          bound[iMarker][iElemSurface]->SetDomainElement(iElemDomain);
          checkVol = true;
          break;
        }
      }
      if (!checkVol) {
        char buf[100];
        SPRINTF(buf, "The surface element (%u, %lu) doesn't have an associated volume element", iMarker, iElemSurface);
        SU2_MPI::Error(buf, CURRENT_FUNCTION);
      }
    }
}

void CPhysicalGeometry::SetVertex(const CConfig* config) {
  unsigned long iPoint, iVertex, iElem;
  unsigned short iMarker, iNode;

  /*--- Initialize the Vertex vector for each node of the grid ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++)
    for (iMarker = 0; iMarker < nMarker; iMarker++) nodes->SetVertex(iPoint, -1, iMarker);

  /*--- Create and compute the vector with the number of vertex per marker ---*/

  nVertex = new unsigned long[nMarker];
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    /*--- Initialize the number of Bound Vertex for each Marker ---*/

    nVertex[iMarker] = 0;
    for (iElem = 0; iElem < nElemBound[iMarker]; iElem++)
      for (iNode = 0; iNode < bound[iMarker][iElem]->GetnNodes(); iNode++) {
        iPoint = bound[iMarker][iElem]->GetNode(iNode);

        /*--- Set the vertex in the node information ---*/

        if ((nodes->GetVertex(iPoint, iMarker) == -1) || (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE)) {
          nodes->SetVertex(iPoint, nVertex[iMarker], iMarker);
          nVertex[iMarker]++;
        }
      }
  }

  /*--- Initialize the Vertex vector for each node, the previous result is deleted ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++)
    for (iMarker = 0; iMarker < nMarker; iMarker++) nodes->SetVertex(iPoint, -1, iMarker);

  /*--- Create the bound vertex structure, note that the order
   is the same as in the input file, this is important for Send/Receive part ---*/

  vertex = new CVertex**[nMarker];
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    vertex[iMarker] = new CVertex*[nVertex[iMarker]];
    nVertex[iMarker] = 0;

    /*--- Initialize the number of Bound Vertex for each Marker ---*/

    for (iElem = 0; iElem < nElemBound[iMarker]; iElem++)
      for (iNode = 0; iNode < bound[iMarker][iElem]->GetnNodes(); iNode++) {
        iPoint = bound[iMarker][iElem]->GetNode(iNode);

        /*--- Set the vertex in the node information ---*/

        if ((nodes->GetVertex(iPoint, iMarker) == -1) || (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE)) {
          iVertex = nVertex[iMarker];
          vertex[iMarker][iVertex] = new CVertex(iPoint, nDim);

          if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) {
            vertex[iMarker][iVertex]->SetRotationType(bound[iMarker][iElem]->GetRotationType());
          }
          nodes->SetVertex(iPoint, nVertex[iMarker], iMarker);
          nVertex[iMarker]++;
        }
      }
  }
}

void CPhysicalGeometry::ComputeNSpan(CConfig* config, unsigned short iZone, unsigned short markerFlag, bool allocate) {
  unsigned short iMarker, jMarker, iMarkerTP, iSpan, jSpan;
  unsigned long iPoint, iVertex;
  long jVertex;
  int nSpan, nSpanLoc;
  su2double *coord, *valueSpan, min, max, radius, delta;
  short periodicBoundary;
  unsigned short spanWiseKind = config->GetKindSpanWise();

  unsigned short iSize;
  int nSpanMax;
  su2double myMin, myMax;

  nSpan = 0;
  nSpanLoc = 0;
  if (nDim == 2) {
    nSpanWiseSections[markerFlag - 1] = 1;
    // TODO (turbo) make it more general
    if (markerFlag == OUTFLOW) config->SetnSpanWiseSections(1);

    /*---Initialize the vector of span-wise values that will be ordered ---*/
    spanWiseValue[markerFlag - 1] = new su2double[1];
    for (iSpan = 0; iSpan < 1; iSpan++) {
      spanWiseValue[markerFlag - 1][iSpan] = 0;
    }
  } else {
    if (spanWiseKind == AUTOMATIC) {
      /*--- loop to find inflow of outflow marker---*/
      for (iMarker = 0; iMarker < nMarker; iMarker++) {
        for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
          if (config->GetMarkerAllTurbomachinery(iMarker) != iMarkerTP) continue;
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) != markerFlag) continue;

          /*--- loop to find the vertex that ar both of inflow or outflow marker and on the periodic
           * in order to count the number of Span ---*/
          for (jMarker = 0; jMarker < nMarker; jMarker++) {
            if (config->GetMarkerAllKindBC(jMarker) != PERIODIC_BOUNDARY) continue;

            for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
              iPoint = vertex[iMarker][iVertex]->GetNode();
              if (!nodes->GetDomain(iPoint)) continue;

              periodicBoundary = config->GetMarkerAllPerBound(jMarker);
              jVertex = nodes->GetVertex(iPoint, jMarker);

              if ((jVertex != -1) && (periodicBoundary == (iZone + 1))) {
                nSpan++;
              }
            }
          }
        }
      }

      /*--- storing the local number of span---*/
      nSpanLoc = nSpan;
      SU2_MPI::Allreduce(&nSpanLoc, &nSpan, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&nSpanLoc, &nSpanMax, 1, MPI_INT, MPI_MAX, SU2_MPI::GetComm());

      /*--- initialize the vector that will contain the disordered values span-wise ---*/
      nSpanWiseSections[markerFlag - 1] = nSpan;
      valueSpan = new su2double[nSpan];

      for (iSpan = 0; iSpan < nSpan; iSpan++) {
        valueSpan[iSpan] = -1001.0;
      }

      /*--- store the local span-wise value for each processor ---*/
      nSpanLoc = 0;
      for (iMarker = 0; iMarker < nMarker; iMarker++) {
        for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
          if (config->GetMarkerAllTurbomachinery(iMarker) != iMarkerTP) continue;
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) != markerFlag) continue;

          for (jMarker = 0; jMarker < nMarker; jMarker++) {
            if (config->GetMarkerAllKindBC(jMarker) != PERIODIC_BOUNDARY) continue;

            for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
              iPoint = vertex[iMarker][iVertex]->GetNode();
              if (!nodes->GetDomain(iPoint)) continue;

              periodicBoundary = config->GetMarkerAllPerBound(jMarker);
              jVertex = nodes->GetVertex(iPoint, jMarker);

              if ((jVertex != -1) && (periodicBoundary == (iZone + 1))) {
                coord = nodes->GetCoord(iPoint);
                radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                switch (config->GetKindTurboMachinery(iZone)) {
                  case TurbomachineryType::CENTRIFUGAL:
                    valueSpan[nSpanLoc] = coord[2];
                    break;
                  case TurbomachineryType::CENTRIPETAL:
                    valueSpan[nSpanLoc] = coord[2];
                    break;
                  case TurbomachineryType::AXIAL:
                    valueSpan[nSpanLoc] = radius;
                    break;
                  case TurbomachineryType::CENTRIPETAL_AXIAL:
                    if (markerFlag == OUTFLOW) {
                      valueSpan[nSpanLoc] = radius;
                    } else {
                      valueSpan[nSpanLoc] = coord[2];
                    }
                    break;
                  case TurbomachineryType::AXIAL_CENTRIFUGAL:
                    if (markerFlag == INFLOW) {
                      valueSpan[nSpanLoc] = radius;
                    } else {
                      valueSpan[nSpanLoc] = coord[2];
                    }
                    break;
                }
                nSpanLoc++;
              }
            }
          }
        }
      }

      /*--- Gather the span-wise values on all the processor ---*/

      vector<su2double> myTotValueSpan(nSpanMax * size, -1001.0);
      vector<su2double> myValueSpan(nSpanMax, -1001.0);
      vector<int> myNSpanLoc(size);

      for (iSpan = 0; iSpan < nSpanLoc; iSpan++) {
        myValueSpan[iSpan] = valueSpan[iSpan];
      }

      SU2_MPI::Allgather(myValueSpan.data(), nSpanMax, MPI_DOUBLE, myTotValueSpan.data(), nSpanMax, MPI_DOUBLE,
                         SU2_MPI::GetComm());
      SU2_MPI::Allgather(&nSpanLoc, 1, MPI_INT, myNSpanLoc.data(), 1, MPI_INT, SU2_MPI::GetComm());

      jSpan = 0;
      for (iSize = 0; iSize < size; iSize++) {
        for (iSpan = 0; iSpan < myNSpanLoc[iSize]; iSpan++) {
          valueSpan[jSpan] = myTotValueSpan[iSize * nSpanMax + iSpan];
          jSpan++;
        }
      }
      if (jSpan != nSpan) SU2_MPI::Error("Panic!", CURRENT_FUNCTION);

      /*--- Terrible stuff to do but so is this entire bloody function goodness me... ---*/
      spanWiseValue[markerFlag - 1] = valueSpan;

      sort(spanWiseValue[markerFlag - 1], spanWiseValue[markerFlag - 1] + nSpan);

      /*--- Find the minimum value among the span-wise values  ---*/
      min = spanWiseValue[markerFlag - 1][0];
    }
    /*--- Compute equispaced Span-wise sections using number of section specified by the User---*/
    else {
      /*--- Initialize number of span---*/
      nSpanWiseSections[markerFlag - 1] = config->GetNSpanWiseSectionsUser();
      spanWiseValue[markerFlag - 1] = new su2double[config->GetNSpanWiseSectionsUser()];
      for (iSpan = 0; iSpan < config->GetNSpanWiseSectionsUser(); iSpan++) {
        spanWiseValue[markerFlag - 1][iSpan] = 0;
      }
      /*--- Compute maximum and minimum value span-wise---*/
      min = 1E+07;
      max = -1E+07;
      for (iMarker = 0; iMarker < nMarker; iMarker++) {
        for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
          if (config->GetMarkerAllTurbomachinery(iMarker) != iMarkerTP) continue;
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) != markerFlag) continue;

          for (jMarker = 0; jMarker < nMarker; jMarker++) {
            if (config->GetMarkerAllKindBC(jMarker) != PERIODIC_BOUNDARY) continue;

            for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
              iPoint = vertex[iMarker][iVertex]->GetNode();
              if (!nodes->GetDomain(iPoint)) continue;

              periodicBoundary = config->GetMarkerAllPerBound(jMarker);
              jVertex = nodes->GetVertex(iPoint, jMarker);

              if ((jVertex != -1) && (periodicBoundary == (iZone + 1))) {
                coord = nodes->GetCoord(iPoint);
                radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                switch (config->GetKindTurboMachinery(iZone)) {
                  case TurbomachineryType::CENTRIFUGAL:
                  case TurbomachineryType::CENTRIPETAL:
                    if (coord[2] < min) min = coord[2];
                    if (coord[2] > max) max = coord[2];
                    break;
                  case TurbomachineryType::AXIAL:
                    if (radius < min) min = radius;
                    if (radius > max) max = radius;
                    break;
                  case TurbomachineryType::CENTRIPETAL_AXIAL:
                    if (markerFlag == OUTFLOW) {
                      if (radius < min) min = radius;
                      if (radius > max) max = radius;
                    } else {
                      if (coord[2] < min) min = coord[2];
                      if (coord[2] > max) max = coord[2];
                    }
                    break;
                  case TurbomachineryType::AXIAL_CENTRIFUGAL:
                    if (markerFlag == INFLOW) {
                      if (radius < min) min = radius;
                      if (radius > max) max = radius;
                    } else {
                      if (coord[2] < min) min = coord[2];
                      if (coord[2] > max) max = coord[2];
                    }
                    break;
                }
              }
            }
          }
        }
      }
      /*--- compute global minimum and maximum value on span-wise ---*/
      myMin = min;
      min = 0;
      myMax = max;
      max = 0;
      SU2_MPI::Allreduce(&myMin, &min, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&myMax, &max, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

      /*--- compute height value for each spanwise section---*/
      delta = (max - min) / (nSpanWiseSections[markerFlag - 1] - 1);
      for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
        spanWiseValue[markerFlag - 1][iSpan] = min + delta * iSpan;
      }
    }

    if (markerFlag == OUTFLOW) {
      if (nSpanWiseSections[INFLOW - 1] != nSpanWiseSections[OUTFLOW - 1]) {
        char buf[100];
        SPRINTF(buf, "nSpan inflow %u, nSpan outflow %u", nSpanWiseSections[INFLOW - 1],
                nSpanWiseSections[OUTFLOW - 1]);
        SU2_MPI::Error(
            string(" At the moment only turbomachinery with the same amount of span-wise section can be simulated\n") +
                buf,
            CURRENT_FUNCTION);
      } else {
        config->SetnSpanWiseSections(nSpanWiseSections[OUTFLOW - 1]);
      }
    }
  }
}

void CPhysicalGeometry::SetTurboVertex(CConfig* config, unsigned short iZone, unsigned short markerFlag,
                                       bool allocate) {
  unsigned long iPoint, **ordered, **disordered, **oldVertex3D, iInternalVertex;
  unsigned long nVert, nVertMax;
  unsigned short iMarker, iMarkerTP, iSpan, jSpan, iDim;
  su2double min, minInt, max, *coord, dist, normal2, *turboNormal, *normalArea, target = 0.0, **area, ***unitnormal,
                                                                                capArea = 0.0;
  bool** checkAssign;
  min = 10.0E+06;
  minInt = 10.0E+06;
  max = -10.0E+06;

  su2double radius;
  long iVertex, iSpanVertex, jSpanVertex, kSpanVertex = 0;
  int *nTotVertexGb, *nVertexSpanHalo;
  su2double **xLoc, **yLoc, **zLoc, **angCoordLoc, **deltaAngCoordLoc, **angPitch, **deltaAngPitch, *minIntAngPitch,
      *minAngPitch, *maxAngPitch;
  int** rankLoc;
#ifdef HAVE_MPI
  unsigned short iSize, kSize = 0, jSize;
  su2double myMin, myIntMin, myMax;
  su2double *xGb = nullptr, *yGb = nullptr, *zGb = nullptr, *angCoordGb = nullptr, *deltaAngCoordGb = nullptr;
  bool* checkAssignGb = nullptr;
  unsigned long myNVert;

#endif
  string multizoneFilename;

  xLoc = new su2double*[nSpanWiseSections[markerFlag - 1]];
  yLoc = new su2double*[nSpanWiseSections[markerFlag - 1]];
  zLoc = new su2double*[nSpanWiseSections[markerFlag - 1]];
  angCoordLoc = new su2double*[nSpanWiseSections[markerFlag - 1]];
  deltaAngCoordLoc = new su2double*[nSpanWiseSections[markerFlag - 1]];
  angPitch = new su2double*[nSpanWiseSections[markerFlag - 1]];
  deltaAngPitch = new su2double*[nSpanWiseSections[markerFlag - 1]];
  rankLoc = new int*[nSpanWiseSections[markerFlag - 1]];
  minAngPitch = new su2double[nSpanWiseSections[markerFlag - 1]];
  minIntAngPitch = new su2double[nSpanWiseSections[markerFlag - 1]];
  maxAngPitch = new su2double[nSpanWiseSections[markerFlag - 1]];

  nTotVertexGb = new int[nSpanWiseSections[markerFlag - 1]];
  nVertexSpanHalo = new int[nSpanWiseSections[markerFlag - 1]];
  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
    nTotVertexGb[iSpan] = -1;
    nVertexSpanHalo[iSpan] = 0;
    minAngPitch[iSpan] = 10.0E+06;
    minIntAngPitch[iSpan] = 10.0E+06;
    maxAngPitch[iSpan] = -10.0E+06;
  }

  /*--- Initialize auxiliary pointers ---*/
  turboNormal = new su2double[3];
  normalArea = new su2double[3];
  ordered = new unsigned long*[nSpanWiseSections[markerFlag - 1]];
  disordered = new unsigned long*[nSpanWiseSections[markerFlag - 1]];
  oldVertex3D = new unsigned long*[nSpanWiseSections[markerFlag - 1]];
  area = new su2double*[nSpanWiseSections[markerFlag - 1]];
  unitnormal = new su2double**[nSpanWiseSections[markerFlag - 1]];
  checkAssign = new bool*[nSpanWiseSections[markerFlag - 1]];

  /*--- Initialize the new Vertex structure. The if statement ensures that these vectors are initialized
   * only once even if the routine is called more than once.---*/

  if (allocate) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            nSpanSectionsByMarker[iMarker] = nSpanWiseSections[markerFlag - 1];
            nVertexSpan[iMarker] = new long[nSpanWiseSections[markerFlag - 1]];
            turbovertex[iMarker] = new CTurboVertex**[nSpanWiseSections[markerFlag - 1]];
            nTotVertexSpan[iMarker] = new unsigned long[nSpanWiseSections[markerFlag - 1] + 1];
            maxAngularCoord[iMarker] = new su2double[nSpanWiseSections[markerFlag - 1]];
            minAngularCoord[iMarker] = new su2double[nSpanWiseSections[markerFlag - 1]];
            minRelAngularCoord[iMarker] = new su2double[nSpanWiseSections[markerFlag - 1]];
            for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
              nVertexSpan[iMarker][iSpan] = 0;
              turbovertex[iMarker][iSpan] = nullptr;
              minAngularCoord[iMarker][iSpan] = 10.0E+06;
              maxAngularCoord[iMarker][iSpan] = -10.0E+06;
              minRelAngularCoord[iMarker][iSpan] = 10.0E+06;
            }
            for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1] + 1; iSpan++) {
              nTotVertexSpan[iMarker][iSpan] = 0;
            }
          }
        }
      }
    }
  }

  // this works only for turbomachinery rotating around the Z-Axes.
  //  the reordering algorithm pitch-wise assumes that X-coordinate of each boundary vertex is positive so that
  //  reordering can be based on the Y-coordinate.
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
          /*--- compute the amount of vertexes for each span-wise section to initialize the CTurboVertex pointers and
           * auxiliary pointers  ---*/
          for (iVertex = 0; static_cast<unsigned long>(iVertex) < nVertex[iMarker]; iVertex++) {
            iPoint = vertex[iMarker][iVertex]->GetNode();
            if (nDim == 3) {
              dist = 10E+06;
              jSpan = std::numeric_limits<unsigned short>::max();
              coord = nodes->GetCoord(iPoint);

              switch (config->GetKindTurboMachinery(iZone)) {
                case TurbomachineryType::CENTRIFUGAL:
                case TurbomachineryType::CENTRIPETAL:
                  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                    if (dist > (abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]))) {
                      dist = abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]);
                      jSpan = iSpan;
                    }
                  }
                  break;
                case TurbomachineryType::AXIAL:
                  radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                    if (dist > (abs(radius - spanWiseValue[markerFlag - 1][iSpan]))) {
                      dist = abs(radius - spanWiseValue[markerFlag - 1][iSpan]);
                      jSpan = iSpan;
                    }
                  }
                  break;
                case TurbomachineryType::CENTRIPETAL_AXIAL:
                  if (markerFlag == OUTFLOW) {
                    radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(radius - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(radius - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  } else {
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  }
                  break;

                case TurbomachineryType::AXIAL_CENTRIFUGAL:
                  if (markerFlag == INFLOW) {
                    radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(radius - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(radius - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  } else {
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  }
                  break;
              }
            }

            /*--- 2D problem do not need span-wise separation---*/
            else {
              jSpan = 0;
            }

            if (nodes->GetDomain(iPoint)) {
              nVertexSpan[iMarker][jSpan]++;
            }
            nVertexSpanHalo[jSpan]++;
          }

          /*--- initialize the CTurboVertex pointers and auxiliary pointers  ---*/
          for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
            if (allocate) {
              turbovertex[iMarker][iSpan] = new CTurboVertex*[nVertexSpan[iMarker][iSpan]];
              for (iVertex = 0; iVertex < nVertexSpan[iMarker][iSpan]; iVertex++) {
                turbovertex[iMarker][iSpan][iVertex] = nullptr;
              }
            }
            ordered[iSpan] = new unsigned long[nVertexSpanHalo[iSpan]];
            disordered[iSpan] = new unsigned long[nVertexSpanHalo[iSpan]];
            oldVertex3D[iSpan] = new unsigned long[nVertexSpanHalo[iSpan]];
            checkAssign[iSpan] = new bool[nVertexSpanHalo[iSpan]];
            area[iSpan] = new su2double[nVertexSpanHalo[iSpan]];
            unitnormal[iSpan] = new su2double*[nVertexSpanHalo[iSpan]];
            for (iVertex = 0; iVertex < nVertexSpanHalo[iSpan]; iVertex++) {
              unitnormal[iSpan][iVertex] = new su2double[nDim];
            }
            angPitch[iSpan] = new su2double[nVertexSpanHalo[iSpan]];
            deltaAngPitch[iSpan] = new su2double[nVertexSpanHalo[iSpan]];
            nVertexSpanHalo[iSpan] = 0;
          }

          /*--- store the vertexes in a ordered manner in span-wise directions but not yet ordered pitch-wise ---*/
          for (iVertex = 0; static_cast<unsigned long>(iVertex) < nVertex[iMarker]; iVertex++) {
            iPoint = vertex[iMarker][iVertex]->GetNode();
            if (nDim == 3) {
              dist = 10E+06;
              jSpan = std::numeric_limits<unsigned short>::max();

              coord = nodes->GetCoord(iPoint);
              switch (config->GetKindTurboMachinery(iZone)) {
                case TurbomachineryType::CENTRIFUGAL:
                case TurbomachineryType::CENTRIPETAL:
                  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                    if (dist > (abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]))) {
                      dist = abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]);
                      jSpan = iSpan;
                    }
                  }
                  break;
                case TurbomachineryType::AXIAL:
                  radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                    if (dist > (abs(radius - spanWiseValue[markerFlag - 1][iSpan]))) {
                      dist = abs(radius - spanWiseValue[markerFlag - 1][iSpan]);
                      jSpan = iSpan;
                    }
                  }
                  break;
                case TurbomachineryType::CENTRIPETAL_AXIAL:
                  if (markerFlag == OUTFLOW) {
                    radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(radius - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(radius - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  } else {
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  }
                  break;

                case TurbomachineryType::AXIAL_CENTRIFUGAL:
                  if (markerFlag == INFLOW) {
                    radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(radius - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(radius - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  } else {
                    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
                      if (dist > (abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]))) {
                        dist = abs(coord[2] - spanWiseValue[markerFlag - 1][iSpan]);
                        jSpan = iSpan;
                      }
                    }
                  }
                  break;
              }
            }
            /*--- 2D problem do not need span-wise separation---*/
            else {
              jSpan = 0;
            }
            /*--- compute the face area associated with the vertex ---*/
            vertex[iMarker][iVertex]->GetNormal(normalArea);
            for (iDim = 0; iDim < nDim; iDim++) normalArea[iDim] = -normalArea[iDim];
            capArea = GeometryToolbox::Norm(nDim, normalArea);

            for (iDim = 0; iDim < nDim; iDim++) normalArea[iDim] /= capArea;
            /*--- store all the all the info into the auxiliary containers ---*/
            disordered[jSpan][nVertexSpanHalo[jSpan]] = iPoint;
            oldVertex3D[jSpan][nVertexSpanHalo[jSpan]] = iVertex;
            area[jSpan][nVertexSpanHalo[jSpan]] = capArea;
            for (iDim = 0; iDim < nDim; iDim++) {
              unitnormal[jSpan][nVertexSpanHalo[jSpan]][iDim] = normalArea[iDim];
            }
            checkAssign[jSpan][nVertexSpanHalo[jSpan]] = false;
            nVertexSpanHalo[jSpan]++;
          }

          /*--- using the auxiliary container reordered the vertexes pitch-wise direction at each span ---*/
          // the reordering algorithm can be based on the Y-coordinate.
          for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
            /*--- find the local minimum and maximum pitch-wise for each processor---*/
            min = 10E+06;
            minInt = 10E+06;
            max = -10E+06;
            for (iSpanVertex = 0; iSpanVertex < nVertexSpanHalo[iSpan]; iSpanVertex++) {
              iPoint = disordered[iSpan][iSpanVertex];
              coord = nodes->GetCoord(iPoint);
              /*--- find nodes at minimum pitch among all nodes---*/
              if (coord[1] < min) {
                min = coord[1];
                if (nDim == 2 && config->GetKindTurboMachinery(iZone) == TurbomachineryType::AXIAL) {
                  minAngularCoord[iMarker][iSpan] = coord[1];
                } else {
                  minAngularCoord[iMarker][iSpan] = atan(coord[1] / coord[0]);
                }
                minAngPitch[iSpan] = minAngularCoord[iMarker][iSpan];
                kSpanVertex = iSpanVertex;
              }

              /*--- find nodes at minimum pitch among the internal nodes---*/
              if (coord[1] < minInt) {
                if (nodes->GetDomain(iPoint)) {
                  minInt = coord[1];
                  if (nDim == 2 && config->GetKindTurboMachinery(iZone) == TurbomachineryType::AXIAL) {
                    minIntAngPitch[iSpan] = coord[1];
                  } else {
                    minIntAngPitch[iSpan] = atan(coord[1] / coord[0]);
                  }
                }
              }

              /*--- find nodes at maximum pitch among the internal nodes---*/
              if (coord[1] > max) {
                if (nodes->GetDomain(iPoint)) {
                  max = coord[1];
                  if (nDim == 2 && config->GetKindTurboMachinery(iZone) == TurbomachineryType::AXIAL) {
                    maxAngularCoord[iMarker][iSpan] = coord[1];
                  } else {
                    maxAngularCoord[iMarker][iSpan] = atan(coord[1] / coord[0]);
                  }
                  maxAngPitch[iSpan] = maxAngularCoord[iMarker][iSpan];
                }
              }
            }

            iInternalVertex = 0;

            /*--- reordering the vertex pitch-wise, store the ordered vertexes span-wise and pitch-wise---*/
            for (iSpanVertex = 0; iSpanVertex < nVertexSpanHalo[iSpan]; iSpanVertex++) {
              dist = 10E+06;
              ordered[iSpan][iSpanVertex] = disordered[iSpan][kSpanVertex];
              checkAssign[iSpan][kSpanVertex] = true;
              coord = nodes->GetCoord(ordered[iSpan][iSpanVertex]);
              target = coord[1];
              if (nDim == 2 && config->GetKindTurboMachinery(iZone) == TurbomachineryType::AXIAL) {
                angPitch[iSpan][iSpanVertex] = coord[1];
              } else {
                angPitch[iSpan][iSpanVertex] = atan(coord[1] / coord[0]);
              }
              if (iSpanVertex == 0) {
                deltaAngPitch[iSpan][iSpanVertex] = 0.0;
              } else {
                deltaAngPitch[iSpan][iSpanVertex] = angPitch[iSpan][iSpanVertex] - angPitch[iSpan][iSpanVertex - 1];
              }
              /*---create turbovertex structure only for the internal nodes---*/
              if (nodes->GetDomain(ordered[iSpan][iSpanVertex])) {
                if (allocate) {
                  turbovertex[iMarker][iSpan][iInternalVertex] = new CTurboVertex(ordered[iSpan][iSpanVertex], nDim);
                }
                turbovertex[iMarker][iSpan][iInternalVertex]->SetArea(area[iSpan][kSpanVertex]);
                turbovertex[iMarker][iSpan][iInternalVertex]->SetNormal(unitnormal[iSpan][kSpanVertex]);
                turbovertex[iMarker][iSpan][iInternalVertex]->SetOldVertex(oldVertex3D[iSpan][kSpanVertex]);
                turbovertex[iMarker][iSpan][iInternalVertex]->SetAngularCoord(angPitch[iSpan][iSpanVertex]);
                turbovertex[iMarker][iSpan][iInternalVertex]->SetDeltaAngularCoord(deltaAngPitch[iSpan][iSpanVertex]);
                switch (config->GetKindTurboMachinery(iZone)) {
                  case TurbomachineryType::CENTRIFUGAL:
                    normal2 = 0.0;
                    for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                    if (markerFlag == INFLOW) {
                      turboNormal[0] = -coord[0] / sqrt(normal2);
                      turboNormal[1] = -coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    } else {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    }
                    break;
                  case TurbomachineryType::CENTRIPETAL:
                    normal2 = 0.0;
                    for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                    if (markerFlag == OUTFLOW) {
                      turboNormal[0] = -coord[0] / sqrt(normal2);
                      turboNormal[1] = -coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    } else {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    }
                    break;
                  case TurbomachineryType::AXIAL:
                    normal2 = 0.0;
                    for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                    if (nDim == 3) {
                      if (markerFlag == INFLOW) {
                        turboNormal[0] = coord[0] / sqrt(normal2);
                        turboNormal[1] = coord[1] / sqrt(normal2);
                        turboNormal[2] = 0.0;
                      } else {
                        turboNormal[0] = coord[0] / sqrt(normal2);
                        turboNormal[1] = coord[1] / sqrt(normal2);
                        turboNormal[2] = 0.0;
                      }
                    } else {
                      if (markerFlag == INFLOW) {
                        turboNormal[0] = -1.0;
                        turboNormal[1] = 0.0;
                        turboNormal[2] = 0.0;
                      } else {
                        turboNormal[0] = 1.0;
                        turboNormal[1] = 0.0;
                        turboNormal[2] = 0.0;
                      }
                    }

                    break;
                  case TurbomachineryType::CENTRIPETAL_AXIAL:
                    normal2 = 0.0;
                    for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                    if (markerFlag == INFLOW) {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    } else {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    }
                    break;

                  case TurbomachineryType::AXIAL_CENTRIFUGAL:
                    normal2 = 0.0;
                    for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                    if (markerFlag == INFLOW) {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    } else {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    }
                    break;
                }
                turbovertex[iMarker][iSpan][iInternalVertex]->SetTurboNormal(turboNormal);
                iInternalVertex++;
              }

              for (jSpanVertex = 0; jSpanVertex < nVertexSpanHalo[iSpan]; jSpanVertex++) {
                coord = nodes->GetCoord(disordered[iSpan][jSpanVertex]);
                if (dist >= (coord[1] - target) && !checkAssign[iSpan][jSpanVertex] && (coord[1] - target) >= 0.0) {
                  dist = coord[1] - target;
                  kSpanVertex = jSpanVertex;
                }
              }
            }
          }

          for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
            delete[] ordered[iSpan];
            delete[] disordered[iSpan];
            delete[] oldVertex3D[iSpan];
            delete[] checkAssign[iSpan];
            delete[] area[iSpan];
            delete[] angPitch[iSpan];
            delete[] deltaAngPitch[iSpan];

            for (iVertex = 0; iVertex < nVertexSpanHalo[iSpan]; iVertex++) {
              delete[] unitnormal[iSpan][iVertex];
            }
            delete[] unitnormal[iSpan];
          }
        }
      }
    }
  }

  /*--- to be set for all the processor to initialize an appropriate number of frequency for the NR BC ---*/
  nVertMax = 0;

  /*--- compute global max and min pitch per span ---*/
  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
    nVert = 0;

#ifdef HAVE_MPI
    myMin = minAngPitch[iSpan];
    minAngPitch[iSpan] = 10.0E+6;
    myIntMin = minIntAngPitch[iSpan];
    minIntAngPitch[iSpan] = 10.0E+6;
    myMax = maxAngPitch[iSpan];
    maxAngPitch[iSpan] = -10.0E+6;

    SU2_MPI::Allreduce(&myMin, &minAngPitch[iSpan], 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&myIntMin, &minIntAngPitch[iSpan], 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&myMax, &maxAngPitch[iSpan], 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
#endif

    /*--- compute the relative angular pitch with respect to the minimum value ---*/

    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            nVert = nVertexSpan[iMarker][iSpan];
            minAngularCoord[iMarker][iSpan] = minAngPitch[iSpan];
            maxAngularCoord[iMarker][iSpan] = maxAngPitch[iSpan];
            minRelAngularCoord[iMarker][iSpan] = minIntAngPitch[iSpan] - minAngPitch[iSpan];
            for (iSpanVertex = 0; iSpanVertex < nVertexSpan[iMarker][iSpan]; iSpanVertex++) {
              turbovertex[iMarker][iSpan][iSpanVertex]->SetRelAngularCoord(minAngularCoord[iMarker][iSpan]);
            }
          }
        }
      }
    }

#ifdef HAVE_MPI
    myNVert = nVert;
    nVert = 0;
    SU2_MPI::Allreduce(&myNVert, &nVert, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
#endif

    /*--- to be set for all the processor to initialize an appropriate number of frequency for the NR BC ---*/
    if (nVert > nVertMax) {
      SetnVertexSpanMax(markerFlag, nVert);
    }
    /*--- for all the processor should be known the amount of total turbovertex per span  ---*/
    nTotVertexGb[iSpan] = static_cast<int>(nVert);

    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            nTotVertexSpan[iMarker][iSpan] = nVert;
            nTotVertexSpan[iMarker][nSpanWiseSections[markerFlag - 1]] += nVert;
          }
        }
      }
    }
  }

  /*--- Printing Tec file to check the global ordering of the turbovertex pitch-wise ---*/
  /*--- Send all the info to the MASTERNODE ---*/

  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
    xLoc[iSpan] = new su2double[nTotVertexGb[iSpan]];
    yLoc[iSpan] = new su2double[nTotVertexGb[iSpan]];
    zLoc[iSpan] = new su2double[nTotVertexGb[iSpan]];
    angCoordLoc[iSpan] = new su2double[nTotVertexGb[iSpan]];
    deltaAngCoordLoc[iSpan] = new su2double[nTotVertexGb[iSpan]];
    rankLoc[iSpan] = new int[nTotVertexGb[iSpan]];
    for (iSpanVertex = 0; iSpanVertex < nTotVertexGb[iSpan]; iSpanVertex++) {
      xLoc[iSpan][iSpanVertex] = -1.0;
      yLoc[iSpan][iSpanVertex] = -1.0;
      zLoc[iSpan][iSpanVertex] = -1.0;
      angCoordLoc[iSpan][iSpanVertex] = -1.0;
      deltaAngCoordLoc[iSpan][iSpanVertex] = -1.0;
      rankLoc[iSpan][iSpanVertex] = -1;
    }
  }

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
          for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
            for (iSpanVertex = 0; iSpanVertex < nVertexSpan[iMarker][iSpan]; iSpanVertex++) {
              iPoint = turbovertex[iMarker][iSpan][iSpanVertex]->GetNode();
              coord = nodes->GetCoord(iPoint);
              xLoc[iSpan][iSpanVertex] = coord[0];
              yLoc[iSpan][iSpanVertex] = coord[1];
              if (nDim == 3) {
                zLoc[iSpan][iSpanVertex] = coord[2];
              } else {
                zLoc[iSpan][iSpanVertex] = 0.0;
              }
              angCoordLoc[iSpan][iSpanVertex] = turbovertex[iMarker][iSpan][iSpanVertex]->GetRelAngularCoord();
              deltaAngCoordLoc[iSpan][iSpanVertex] = turbovertex[iMarker][iSpan][iSpanVertex]->GetDeltaAngularCoord();
            }
          }
        }
      }
    }
  }

#ifdef HAVE_MPI

  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
    if (rank == MASTER_NODE) {
      xGb = new su2double[nTotVertexGb[iSpan] * size];
      yGb = new su2double[nTotVertexGb[iSpan] * size];
      zGb = new su2double[nTotVertexGb[iSpan] * size];
      angCoordGb = new su2double[nTotVertexGb[iSpan] * size];
      deltaAngCoordGb = new su2double[nTotVertexGb[iSpan] * size];
      checkAssignGb = new bool[nTotVertexGb[iSpan] * size];

      for (iSize = 0; iSize < size; iSize++) {
        for (iSpanVertex = 0; iSpanVertex < nTotVertexGb[iSpan]; iSpanVertex++) {
          checkAssignGb[iSize * nTotVertexGb[iSpan] + iSpanVertex] = false;
        }
      }
    }
    SU2_MPI::Gather(yLoc[iSpan], nTotVertexGb[iSpan], MPI_DOUBLE, yGb, nTotVertexGb[iSpan], MPI_DOUBLE, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Gather(xLoc[iSpan], nTotVertexGb[iSpan], MPI_DOUBLE, xGb, nTotVertexGb[iSpan], MPI_DOUBLE, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Gather(zLoc[iSpan], nTotVertexGb[iSpan], MPI_DOUBLE, zGb, nTotVertexGb[iSpan], MPI_DOUBLE, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Gather(angCoordLoc[iSpan], nTotVertexGb[iSpan], MPI_DOUBLE, angCoordGb, nTotVertexGb[iSpan], MPI_DOUBLE,
                    MASTER_NODE, SU2_MPI::GetComm());
    SU2_MPI::Gather(deltaAngCoordLoc[iSpan], nTotVertexGb[iSpan], MPI_DOUBLE, deltaAngCoordGb, nTotVertexGb[iSpan],
                    MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());

    if (rank == MASTER_NODE) {
      for (iSpanVertex = 0; iSpanVertex < nTotVertexGb[iSpan]; iSpanVertex++) {
        xLoc[iSpan][iSpanVertex] = -1.0;
        yLoc[iSpan][iSpanVertex] = -1.0;
        zLoc[iSpan][iSpanVertex] = -1.0;
        angCoordLoc[iSpan][iSpanVertex] = -1.0;
        deltaAngCoordLoc[iSpan][iSpanVertex] = -1.0;
      }

      min = 10.0E+06;
      for (iSize = 0; iSize < size; iSize++) {
        if (angCoordGb[iSize * nTotVertexGb[iSpan]] < min && angCoordGb[iSize * nTotVertexGb[iSpan]] >= 0.0) {
          kSize = iSize;
          min = angCoordGb[iSize * nTotVertexGb[iSpan]];
        }
      }

      kSpanVertex = 0;
      for (iSpanVertex = 0; iSpanVertex < nTotVertexGb[iSpan]; iSpanVertex++) {
        xLoc[iSpan][iSpanVertex] = xGb[kSize * nTotVertexGb[iSpan] + kSpanVertex];
        yLoc[iSpan][iSpanVertex] = yGb[kSize * nTotVertexGb[iSpan] + kSpanVertex];
        zLoc[iSpan][iSpanVertex] = zGb[kSize * nTotVertexGb[iSpan] + kSpanVertex];
        angCoordLoc[iSpan][iSpanVertex] = angCoordGb[kSize * nTotVertexGb[iSpan] + kSpanVertex];
        deltaAngCoordLoc[iSpan][iSpanVertex] = deltaAngCoordGb[kSize * nTotVertexGb[iSpan] + kSpanVertex];
        rankLoc[iSpan][iSpanVertex] = kSize;
        target = angCoordLoc[iSpan][iSpanVertex];
        checkAssignGb[kSize * nTotVertexGb[iSpan] + kSpanVertex] = true;
        min = 10.0E+06;
        for (jSize = 0; jSize < size; jSize++) {
          for (jSpanVertex = 0; jSpanVertex < nTotVertexGb[iSpan]; jSpanVertex++) {
            if ((angCoordGb[jSize * nTotVertexGb[iSpan] + jSpanVertex] < min) &&
                (angCoordGb[jSize * nTotVertexGb[iSpan] + jSpanVertex] >= target) &&
                !checkAssignGb[jSize * nTotVertexGb[iSpan] + jSpanVertex]) {
              kSize = jSize;
              kSpanVertex = jSpanVertex;
              min = angCoordGb[jSize * nTotVertexGb[iSpan] + jSpanVertex];
            }
          }
        }
      }

      delete[] xGb;
      delete[] yGb;
      delete[] zGb;
      delete[] angCoordGb;
      delete[] deltaAngCoordGb;
      delete[] checkAssignGb;
    }
  }

#endif

  if (rank == MASTER_NODE) {
    if (markerFlag == INFLOW && iZone == 0) {
      std::string sPath = "TURBOMACHINERY";
      int nError = 0;
#if defined(_WIN32)
#ifdef __MINGW32__
      nError = mkdir(sPath.c_str());  // MINGW on Windows
#else
      nError = _mkdir(sPath.c_str());  // can be used on Windows
#endif
#else
      mode_t nMode = 0733;                   // UNIX style permissions
      nError = mkdir(sPath.c_str(), nMode);  // can be used on non-Windows
#endif
      if (nError != 0) {
        cout << "TURBOMACHINERY folder creation failed." << endl;
      }
    }
    if (markerFlag == INFLOW) {
      multizoneFilename = "TURBOMACHINERY/spanwise_division_inflow";
    } else {
      multizoneFilename = "TURBOMACHINERY/spanwise_division_outflow";
    }
    char buffer[50];

    if (GetnZone() > 1) {
      SPRINTF(buffer, "_%d.dat", SU2_TYPE::Int(iZone));
      multizoneFilename.append(string(buffer));
    }

    // File to print the vector xLoc, yLoc, zLoc, globIdx_loc to check vertex ordering
    ofstream myfile;
    myfile.open(multizoneFilename.data(), ios::out | ios::trunc);
    myfile.setf(ios::uppercase | ios::scientific);
    myfile.precision(8);

    myfile << "TITLE = \"Global index visualization file\"" << endl;
    myfile << "VARIABLES =" << endl;
    myfile.width(10);
    myfile << "\"iSpan\"";
    myfile.width(20);
    myfile << "\"x_coord\"";
    myfile.width(20);
    myfile << "\"y_coord\"";
    myfile.width(20);
    myfile << "\"z_coord\"";
    myfile.width(20);
    myfile << "\"radius\"";
    myfile.width(20);
    myfile << "\"Relative Angular Coord \"";
    myfile.width(20);
    myfile << "\"Delta Angular Coord \"";
    myfile.width(20);
    myfile << "\"processor\"" << endl;
    for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
      for (iSpanVertex = 0; iSpanVertex < nTotVertexGb[iSpan]; iSpanVertex++) {
        radius = sqrt(xLoc[iSpan][iSpanVertex] * xLoc[iSpan][iSpanVertex] +
                      yLoc[iSpan][iSpanVertex] * yLoc[iSpan][iSpanVertex]);
        myfile.width(10);
        myfile << iSpan;
        myfile.width(20);
        myfile << xLoc[iSpan][iSpanVertex];
        myfile.width(20);
        myfile << yLoc[iSpan][iSpanVertex];
        myfile.width(20);
        myfile << zLoc[iSpan][iSpanVertex];
        myfile.width(20);
        myfile << radius;
        if (nDim == 2) {
          myfile.width(20);
          myfile << angCoordLoc[iSpan][iSpanVertex];
          myfile.width(20);
          myfile << deltaAngCoordLoc[iSpan][iSpanVertex];
        } else {
          myfile.width(20);
          myfile << angCoordLoc[iSpan][iSpanVertex] * 180.0 / PI_NUMBER;
          myfile.width(20);
          myfile << deltaAngCoordLoc[iSpan][iSpanVertex] * 180.0 / PI_NUMBER;
        }
        myfile.width(20);
        myfile << rankLoc[iSpan][iSpanVertex] << endl;
      }
      myfile << endl;
    }
  }

  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
    delete[] xLoc[iSpan];
    delete[] yLoc[iSpan];
    delete[] zLoc[iSpan];
    delete[] angCoordLoc[iSpan];
    delete[] deltaAngCoordLoc[iSpan];
    delete[] rankLoc[iSpan];
  }

  delete[] area;
  delete[] ordered;
  delete[] disordered;
  delete[] oldVertex3D;
  delete[] checkAssign;
  delete[] turboNormal;
  delete[] unitnormal;
  delete[] normalArea;
  delete[] xLoc;
  delete[] yLoc;
  delete[] zLoc;
  delete[] angCoordLoc;
  delete[] nTotVertexGb;
  delete[] nVertexSpanHalo;
  delete[] angPitch;
  delete[] deltaAngPitch;
  delete[] deltaAngCoordLoc;
  delete[] rankLoc;
  delete[] minAngPitch;
  delete[] maxAngPitch;
  delete[] minIntAngPitch;
}

void CPhysicalGeometry::UpdateTurboVertex(CConfig* config, unsigned short iZone, unsigned short markerFlag) {
  unsigned short iMarker, iMarkerTP, iSpan, iDim;
  long iSpanVertex, iPoint;
  su2double *coord, *turboNormal, normal2;

  /*--- Initialize auxiliary pointers ---*/
  turboNormal = new su2double[3];

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
          for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
            for (iSpanVertex = 0; iSpanVertex < nVertexSpan[iMarker][iSpan]; iSpanVertex++) {
              iPoint = turbovertex[iMarker][iSpan][iSpanVertex]->GetNode();
              coord = nodes->GetCoord(iPoint);
              /*--- compute appropriate turbo normal ---*/
              switch (config->GetKindTurboMachinery(iZone)) {
                case TurbomachineryType::CENTRIFUGAL:
                  normal2 = 0.0;
                  for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                  if (markerFlag == INFLOW) {
                    turboNormal[0] = -coord[0] / sqrt(normal2);
                    turboNormal[1] = -coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  } else {
                    turboNormal[0] = coord[0] / sqrt(normal2);
                    turboNormal[1] = coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  }
                  break;
                case TurbomachineryType::CENTRIPETAL:
                  normal2 = 0.0;
                  for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                  if (markerFlag == OUTFLOW) {
                    turboNormal[0] = -coord[0] / sqrt(normal2);
                    turboNormal[1] = -coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  } else {
                    turboNormal[0] = coord[0] / sqrt(normal2);
                    turboNormal[1] = coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  }
                  break;
                case TurbomachineryType::AXIAL:
                  normal2 = 0.0;
                  for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                  if (nDim == 3) {
                    if (markerFlag == INFLOW) {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    } else {
                      turboNormal[0] = coord[0] / sqrt(normal2);
                      turboNormal[1] = coord[1] / sqrt(normal2);
                      turboNormal[2] = 0.0;
                    }
                  } else {
                    if (markerFlag == INFLOW) {
                      turboNormal[0] = -1.0;
                      turboNormal[1] = 0.0;
                      turboNormal[2] = 0.0;
                    } else {
                      turboNormal[0] = 1.0;
                      turboNormal[1] = 0.0;
                      turboNormal[2] = 0.0;
                    }
                  }

                  break;
                case TurbomachineryType::CENTRIPETAL_AXIAL:
                  normal2 = 0.0;
                  for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                  if (markerFlag == INFLOW) {
                    turboNormal[0] = coord[0] / sqrt(normal2);
                    turboNormal[1] = coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  } else {
                    turboNormal[0] = coord[0] / sqrt(normal2);
                    turboNormal[1] = coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  }
                  break;

                case TurbomachineryType::AXIAL_CENTRIFUGAL:
                  normal2 = 0.0;
                  for (iDim = 0; iDim < 2; iDim++) normal2 += coord[iDim] * coord[iDim];
                  if (markerFlag == INFLOW) {
                    turboNormal[0] = coord[0] / sqrt(normal2);
                    turboNormal[1] = coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  } else {
                    turboNormal[0] = coord[0] / sqrt(normal2);
                    turboNormal[1] = coord[1] / sqrt(normal2);
                    turboNormal[2] = 0.0;
                  }
                  break;
              }

              /*--- store the new turbo normal ---*/
              turbovertex[iMarker][iSpan][iSpanVertex]->SetTurboNormal(turboNormal);
            }
          }
        }
      }
    }
  }

  delete[] turboNormal;
}

void CPhysicalGeometry::SetAvgTurboValue(CConfig* config, unsigned short iZone, unsigned short markerFlag,
                                         bool allocate) {
  unsigned short iMarker, iMarkerTP, iSpan, iDim;
  unsigned long iPoint;
  su2double *turboNormal, *coord, *normal, turboNormal2, normal2, *gridVel, totalArea, totalRadius, radius;
  su2double *totalTurboNormal, *totalNormal, *totalGridVel, area;
  long iVertex;
  /*-- Variables declaration and allocation ---*/
  totalTurboNormal = new su2double[nDim];
  totalNormal = new su2double[nDim];
  turboNormal = new su2double[nDim];
  totalGridVel = new su2double[nDim];
  normal = new su2double[nDim];

  bool gridMovement = config->GetGridMovement();
#ifdef HAVE_MPI
  su2double myTotalArea, myTotalRadius, *myTotalTurboNormal = nullptr, *myTotalNormal = nullptr,
                                        *myTotalGridVel = nullptr;
#endif

  /*--- Intialization of the vector for the interested boundary ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
          if (allocate) {
            averageTurboNormal[iMarker] = new su2double*[nSpanWiseSections[markerFlag - 1] + 1];
            averageNormal[iMarker] = new su2double*[nSpanWiseSections[markerFlag - 1] + 1];
            averageGridVel[iMarker] = new su2double*[nSpanWiseSections[markerFlag - 1] + 1];
            averageTangGridVel[iMarker] = new su2double[nSpanWiseSections[markerFlag - 1] + 1];
            spanArea[iMarker] = new su2double[nSpanWiseSections[markerFlag - 1] + 1];
            turboRadius[iMarker] = new su2double[nSpanWiseSections[markerFlag - 1] + 1];
            for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1] + 1; iSpan++) {
              averageTurboNormal[iMarker][iSpan] = new su2double[nDim];
              averageNormal[iMarker][iSpan] = new su2double[nDim];
              averageGridVel[iMarker][iSpan] = new su2double[nDim];
            }
          }
          for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1] + 1; iSpan++) {
            averageTangGridVel[iMarker][iSpan] = 0.0;
            spanArea[iMarker][iSpan] = 0.0;
            turboRadius[iMarker][iSpan] = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              averageTurboNormal[iMarker][iSpan][iDim] = 0.0;
              averageNormal[iMarker][iSpan][iDim] = 0.0;
              averageGridVel[iMarker][iSpan][iDim] = 0.0;
            }
          }
        }
      }
    }
  }

  /*--- start computing the average quantities span wise --- */
  for (iSpan = 0; iSpan < nSpanWiseSections[markerFlag - 1]; iSpan++) {
    /*--- Forces initialization for contenitors to zero ---*/
    for (iDim = 0; iDim < nDim; iDim++) {
      totalTurboNormal[iDim] = 0.0;
      totalNormal[iDim] = 0.0;
      totalGridVel[iDim] = 0.0;
    }
    totalArea = 0.0;
    totalRadius = 0.0;
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            for (iVertex = 0; iVertex < nVertexSpan[iMarker][iSpan]; iVertex++) {
              iPoint = turbovertex[iMarker][iSpan][iVertex]->GetNode();
              turbovertex[iMarker][iSpan][iVertex]->GetTurboNormal(turboNormal);
              turbovertex[iMarker][iSpan][iVertex]->GetNormal(normal);
              coord = nodes->GetCoord(iPoint);

              if (nDim == 3) {
                radius = sqrt(coord[0] * coord[0] + coord[1] * coord[1]);
              } else {
                radius = 0.0;
              }
              area = turbovertex[iMarker][iSpan][iVertex]->GetArea();
              totalArea += area;
              totalRadius += radius;
              for (iDim = 0; iDim < nDim; iDim++) {
                totalTurboNormal[iDim] += turboNormal[iDim];
                totalNormal[iDim] += normal[iDim];
              }
              if (gridMovement) {
                gridVel = nodes->GetGridVel(iPoint);
                for (iDim = 0; iDim < nDim; iDim++) totalGridVel[iDim] += gridVel[iDim];
              }
            }
          }
        }
      }
    }

#ifdef HAVE_MPI

    myTotalArea = totalArea;
    totalArea = 0;
    myTotalRadius = totalRadius;
    totalRadius = 0;
    SU2_MPI::Allreduce(&myTotalArea, &totalArea, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&myTotalRadius, &totalRadius, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    myTotalTurboNormal = new su2double[nDim];
    myTotalNormal = new su2double[nDim];
    myTotalGridVel = new su2double[nDim];

    for (iDim = 0; iDim < nDim; iDim++) {
      myTotalTurboNormal[iDim] = totalTurboNormal[iDim];
      totalTurboNormal[iDim] = 0.0;
      myTotalNormal[iDim] = totalNormal[iDim];
      totalNormal[iDim] = 0.0;
      myTotalGridVel[iDim] = totalGridVel[iDim];
      totalGridVel[iDim] = 0.0;
    }

    SU2_MPI::Allreduce(myTotalTurboNormal, totalTurboNormal, nDim, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(myTotalNormal, totalNormal, nDim, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(myTotalGridVel, totalGridVel, nDim, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    delete[] myTotalTurboNormal;
    delete[] myTotalNormal;
    delete[] myTotalGridVel;

#endif

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            spanArea[iMarker][iSpan] = totalArea;
            turboRadius[iMarker][iSpan] = totalRadius / nTotVertexSpan[iMarker][iSpan];

            turboNormal2 = 0.0;
            normal2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              turboNormal2 += totalTurboNormal[iDim] * totalTurboNormal[iDim];
              normal2 += totalNormal[iDim] * totalNormal[iDim];
            }
            for (iDim = 0; iDim < nDim; iDim++) {
              averageTurboNormal[iMarker][iSpan][iDim] = totalTurboNormal[iDim] / sqrt(turboNormal2);
              averageNormal[iMarker][iSpan][iDim] = totalNormal[iDim] / sqrt(normal2);
            }
            if (gridMovement) {
              for (iDim = 0; iDim < nDim; iDim++) {
                averageGridVel[iMarker][iSpan][iDim] = totalGridVel[iDim] / nTotVertexSpan[iMarker][iSpan];
              }
              switch (config->GetKindTurboMachinery(iZone)) {
                case TurbomachineryType::CENTRIFUGAL:
                case TurbomachineryType::CENTRIPETAL:
                  if (markerFlag == INFLOW) {
                    averageTangGridVel[iMarker][iSpan] =
                        -(averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                          averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0]);
                  } else {
                    averageTangGridVel[iMarker][iSpan] =
                        averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                        averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0];
                  }
                  break;
                case TurbomachineryType::AXIAL:
                  if (markerFlag == INFLOW && nDim == 2) {
                    averageTangGridVel[iMarker][iSpan] =
                        -averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] +
                        averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0];
                  } else {
                    averageTangGridVel[iMarker][iSpan] =
                        averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                        averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0];
                  }
                  break;
                case TurbomachineryType::CENTRIPETAL_AXIAL:
                  if (markerFlag == OUTFLOW) {
                    averageTangGridVel[iMarker][iSpan] =
                        (averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                         averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0]);
                  } else {
                    averageTangGridVel[iMarker][iSpan] =
                        -(averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                          averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0]);
                  }
                  break;
                case TurbomachineryType::AXIAL_CENTRIFUGAL:
                  if (markerFlag == INFLOW) {
                    averageTangGridVel[iMarker][iSpan] =
                        averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                        averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0];
                  } else {
                    averageTangGridVel[iMarker][iSpan] =
                        averageTurboNormal[iMarker][iSpan][0] * averageGridVel[iMarker][iSpan][1] -
                        averageTurboNormal[iMarker][iSpan][1] * averageGridVel[iMarker][iSpan][0];
                  }
                  break;

                default:
                  SU2_MPI::Error("Tang grid velocity NOT IMPLEMENTED YET for this configuration", CURRENT_FUNCTION);
                  break;
              }
            }

            /*--- Compute the 1D average values ---*/
            averageTangGridVel[iMarker][nSpanWiseSections[markerFlag - 1]] +=
                averageTangGridVel[iMarker][iSpan] / nSpanWiseSections[markerFlag - 1];
            spanArea[iMarker][nSpanWiseSections[markerFlag - 1]] += spanArea[iMarker][iSpan];
            for (iDim = 0; iDim < nDim; iDim++) {
              averageTurboNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] +=
                  averageTurboNormal[iMarker][iSpan][iDim];
              averageNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] += averageNormal[iMarker][iSpan][iDim];
              averageGridVel[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] +=
                  averageGridVel[iMarker][iSpan][iDim] / nSpanWiseSections[markerFlag - 1];
            }
          }
        }
      }
    }
  }

  /*--- Normalize 1D normals---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
          turboNormal2 = 0.0;
          normal2 = 0.0;

          for (iDim = 0; iDim < nDim; iDim++) {
            turboNormal2 += averageTurboNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] *
                            averageTurboNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim];
            normal2 += averageNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] *
                       averageNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim];
          }
          for (iDim = 0; iDim < nDim; iDim++) {
            averageTurboNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] /= sqrt(turboNormal2);
            averageNormal[iMarker][nSpanWiseSections[markerFlag - 1]][iDim] /= sqrt(normal2);
          }
        }
      }
    }
  }

  delete[] totalTurboNormal;
  delete[] totalNormal;
  delete[] totalGridVel;
  delete[] turboNormal;
  delete[] normal;
}

void CPhysicalGeometry::GatherInOutAverageValues(CConfig* config, bool allocate) {
  unsigned short iMarker, iMarkerTP;
  unsigned short iSpan, iDim;
  int markerTP;
  su2double nBlades;
  unsigned short nSpanWiseSections = config->GetnSpanWiseSections();

  su2double valTangGridVelIn, valTangGridVelOut;
  su2double areaIn, areaOut, pitchIn, pitch;
  su2double radiusIn, radiusOut, *turboNormal;

  turboNormal = new su2double[nDim];
  pitch = 0.0;

  if (allocate) {
    for (iMarkerTP = 0; iMarkerTP < config->GetnMarkerTurboPerformance(); iMarkerTP++) {
      spanAreaIn[iMarkerTP] = new su2double[config->GetnSpanMaxAllZones() + 1];
      tangGridVelIn[iMarkerTP] = new su2double[config->GetnSpanMaxAllZones() + 1];
      turboRadiusIn[iMarkerTP] = new su2double[config->GetnSpanMaxAllZones() + 1];
      spanAreaOut[iMarkerTP] = new su2double[config->GetnSpanMaxAllZones() + 1];
      tangGridVelOut[iMarkerTP] = new su2double[config->GetnSpanMaxAllZones() + 1];
      turboRadiusOut[iMarkerTP] = new su2double[config->GetnSpanMaxAllZones() + 1];

      for (iSpan = 0; iSpan < config->GetnSpanMaxAllZones() + 1; iSpan++) {
        spanAreaIn[iMarkerTP][iSpan] = 0.0;
        tangGridVelIn[iMarkerTP][iSpan] = 0.0;
        turboRadiusIn[iMarkerTP][iSpan] = 0.0;
        spanAreaOut[iMarkerTP][iSpan] = 0.0;
        tangGridVelOut[iMarkerTP][iSpan] = 0.0;
        turboRadiusOut[iMarkerTP][iSpan] = 0.0;
      }
    }
  }

  for (iSpan = 0; iSpan < nSpanWiseSections + 1; iSpan++) {
#ifdef HAVE_MPI
    unsigned short i, n1, n2, n1t, n2t;
    su2double *turbGeoIn = nullptr, *turbGeoOut = nullptr;
    su2double *totTurbGeoIn = nullptr, *totTurbGeoOut = nullptr;
    int* totMarkerTP;

    n1 = 6;
    n2 = 3;
    n1t = n1 * size;
    n2t = n2 * size;
    turbGeoIn = new su2double[n1];
    turbGeoOut = new su2double[n2];

    for (i = 0; i < n1; i++) turbGeoIn[i] = -1.0;
    for (i = 0; i < n2; i++) turbGeoOut[i] = -1.0;
#endif
    pitchIn = 0.0;
    areaIn = -1.0;
    valTangGridVelIn = -1.0;
    radiusIn = -1.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      turboNormal[iDim] = -1.0;
    }

    areaOut = -1.0;
    valTangGridVelOut = -1.0;
    radiusOut = -1.0;

    markerTP = -1;

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == INFLOW) {
            markerTP = iMarkerTP;
            if (iSpan < nSpanWiseSections) {
              pitchIn = maxAngularCoord[iMarker][iSpan] - minAngularCoord[iMarker][iSpan];
            }
            areaIn = spanArea[iMarker][iSpan];
            valTangGridVelIn = averageTangGridVel[iMarker][iSpan];
            radiusIn = turboRadius[iMarker][iSpan];
            for (iDim = 0; iDim < nDim; iDim++) turboNormal[iDim] = averageTurboNormal[iMarker][iSpan][iDim];

#ifdef HAVE_MPI
            turbGeoIn[0] = areaIn;
            turbGeoIn[1] = valTangGridVelIn;
            turbGeoIn[2] = radiusIn;
            turbGeoIn[3] = turboNormal[0];
            turbGeoIn[4] = turboNormal[1];
            turbGeoIn[5] = pitchIn;
#endif
          }

          /*--- retrieve outlet information ---*/
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == OUTFLOW) {
            if (iSpan < nSpanWiseSections) {
              pitchIn = maxAngularCoord[iMarker][iSpan] - minAngularCoord[iMarker][iSpan];
            }
            areaOut = spanArea[iMarker][iSpan];
            valTangGridVelOut = averageTangGridVel[iMarker][iSpan];
            radiusOut = turboRadius[iMarker][iSpan];
#ifdef HAVE_MPI
            turbGeoOut[0] = areaOut;
            turbGeoOut[1] = valTangGridVelOut;
            turbGeoOut[2] = radiusOut;
#endif
          }
        }
      }
    }

#ifdef HAVE_MPI
    totTurbGeoIn = new su2double[n1t];
    totTurbGeoOut = new su2double[n2t];
    for (i = 0; i < n1t; i++) totTurbGeoIn[i] = -1.0;
    for (i = 0; i < n2t; i++) totTurbGeoOut[i] = -1.0;
    totMarkerTP = new int[size];
    for (i = 0; i < size; i++) {
      totMarkerTP[i] = -1;
    }

    SU2_MPI::Allgather(turbGeoIn, n1, MPI_DOUBLE, totTurbGeoIn, n1, MPI_DOUBLE, SU2_MPI::GetComm());
    SU2_MPI::Allgather(turbGeoOut, n2, MPI_DOUBLE, totTurbGeoOut, n2, MPI_DOUBLE, SU2_MPI::GetComm());
    SU2_MPI::Allgather(&markerTP, 1, MPI_INT, totMarkerTP, 1, MPI_INT, SU2_MPI::GetComm());

    delete[] turbGeoIn, delete[] turbGeoOut;

    for (i = 0; i < size; i++) {
      if (totTurbGeoIn[n1 * i] > 0.0) {
        areaIn = 0.0;
        areaIn = totTurbGeoIn[n1 * i];
        valTangGridVelIn = 0.0;
        valTangGridVelIn = totTurbGeoIn[n1 * i + 1];
        radiusIn = 0.0;
        radiusIn = totTurbGeoIn[n1 * i + 2];
        turboNormal[0] = 0.0;
        turboNormal[0] = totTurbGeoIn[n1 * i + 3];
        turboNormal[1] = 0.0;
        turboNormal[1] = totTurbGeoIn[n1 * i + 4];
        pitchIn = 0.0;
        pitchIn = totTurbGeoIn[n1 * i + 5];

        markerTP = -1;
        markerTP = totMarkerTP[i];
      }

      if (totTurbGeoOut[n2 * i] > 0.0) {
        areaOut = 0.0;
        areaOut = totTurbGeoOut[n2 * i];
        valTangGridVelOut = 0.0;
        valTangGridVelOut = totTurbGeoOut[n2 * i + 1];
        radiusOut = 0.0;
        radiusOut = totTurbGeoOut[n2 * i + 2];
      }
    }

    delete[] totTurbGeoIn, delete[] totTurbGeoOut;
    delete[] totMarkerTP;

#endif

    pitch += pitchIn / nSpanWiseSections;

    if (iSpan == nSpanWiseSections) {
      config->SetFreeStreamTurboNormal(turboNormal);
      if (config->GetKindTurboMachinery(config->GetiZone()) == TurbomachineryType::AXIAL && nDim == 2) {
        nBlades = 1 / pitch;
      } else {
        nBlades = 2 * PI_NUMBER / pitch;
      }
      config->SetnBlades(config->GetiZone(), nBlades);
    }

    if (rank == MASTER_NODE) {
      /*----Quantities needed for computing the turbomachinery performance -----*/
      spanAreaIn[markerTP - 1][iSpan] = areaIn;
      tangGridVelIn[markerTP - 1][iSpan] = valTangGridVelIn;
      turboRadiusIn[markerTP - 1][iSpan] = radiusIn;

      spanAreaOut[markerTP - 1][iSpan] = areaOut;
      tangGridVelOut[markerTP - 1][iSpan] = valTangGridVelOut;
      turboRadiusOut[markerTP - 1][iSpan] = radiusOut;
    }
  }
  delete[] turboNormal;
}

void CPhysicalGeometry::SetAvgTurboGeoValues(const CConfig* donorConfig, CGeometry* donorGeometry,
                                             unsigned short donorZone) {
  unsigned short iSpan;
  unsigned short nSpanMaxAllZones = donorConfig->GetnSpanMaxAllZones();

  for (iSpan = 0; iSpan < nSpanMaxAllZones + 1; iSpan++) {
    SetTurboRadiusIn(donorGeometry->GetTurboRadiusIn(donorZone, iSpan), donorZone, iSpan);
    SetSpanAreaIn(donorGeometry->GetSpanAreaIn(donorZone, iSpan), donorZone, iSpan);
    SetTangGridVelIn(donorGeometry->GetTangGridVelIn(donorZone, iSpan), donorZone, iSpan);
    SetTurboRadiusOut(donorGeometry->GetTurboRadiusOut(donorZone, iSpan), donorZone, iSpan);
    SetSpanAreaOut(donorGeometry->GetSpanAreaOut(donorZone, iSpan), donorZone, iSpan);
    SetTangGridVelOut(donorGeometry->GetTangGridVelOut(donorZone, iSpan), donorZone, iSpan);
  }
}

void CPhysicalGeometry::SetMaxLength(CConfig* config) {
  SU2_OMP_FOR_STAT(roundUpDiv(nPointDomain, omp_get_max_threads()))
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    const su2double* coordI = nodes->GetCoord(iPoint);

    /*--- If using AD, stop the recording to find the most distant
     * neighbor, then enable it again and recompute the distance.
     * This reduces the overhead of storing irrelevant computations. ---*/

    const bool wasActive = AD::BeginPassive();

    su2double maxDelta = 0;
    auto maxNeighbor = iPoint;
    for (unsigned short iNeigh = 0; iNeigh < nodes->GetnPoint(iPoint); iNeigh++) {
      /*-- Calculate the cell-center to cell-center length ---*/

      const unsigned long jPoint = nodes->GetPoint(iPoint, iNeigh);
      const su2double* coordJ = nodes->GetCoord(jPoint);

      su2double delta = GeometryToolbox::SquaredDistance(nDim, coordI, coordJ);

      /*--- Only keep the maximum length ---*/

      if (delta > maxDelta) {
        maxDelta = delta;
        maxNeighbor = jPoint;
      }
    }

    AD::EndPassive(wasActive);

    /*--- Recompute and set. ---*/
    const su2double* coordJ = nodes->GetCoord(maxNeighbor);
    maxDelta = GeometryToolbox::Distance(nDim, coordI, coordJ);
    nodes->SetMaxLength(iPoint, maxDelta);
  }
  END_SU2_OMP_FOR

  InitiateComms(this, config, MpiQuantities::MAX_LENGTH);
  CompleteComms(this, config, MpiQuantities::MAX_LENGTH);
}

void CPhysicalGeometry::MatchActuatorDisk(const CConfig* config) {
  su2double epsilon = 1e-1;

  unsigned short nMarkerActDiskInlet = config->GetnMarkerActDiskInlet();

  if (nMarkerActDiskInlet != 0) {
    unsigned short iMarker, iDim;
    unsigned long iVertex, iPoint, iPointGlobal, pPoint = 0, pPointGlobal = 0, pVertex = 0, pMarker = 0, jVertex,
                                                 jVertex2, jPoint, jPointGlobal, jMarker;
    su2double *coordI, coordJ[3], dist = 0.0, mindist, maxdistLocal = 0.0, maxdistGlobal = 0.0;
    int iProcessor, pProcessor = 0;
    unsigned long nLocalVertexActDisk = 0, maxLocalVertexActDisk = 0;
    int nProcessor = size;
    unsigned short beneficiary = 0, donor = 0, iBC;
    bool perimeter;

    for (iBC = 0; iBC < 2; iBC++) {
      if (iBC == 0) {
        beneficiary = ACTDISK_INLET;
        donor = ACTDISK_OUTLET;
      }
      if (iBC == 1) {
        beneficiary = ACTDISK_OUTLET;
        donor = ACTDISK_INLET;
      }

      auto* bufferSendNVertex = new unsigned long[1];
      auto* bufferReceiveNVertex = new unsigned long[nProcessor];

      if ((iBC == 0) && (rank == MASTER_NODE)) cout << "Set Actuator Disk inlet boundary conditions." << endl;
      if ((iBC == 1) && (rank == MASTER_NODE)) cout << "Set Actuator Disk outlet boundary conditions." << endl;

      /*--- Compute the number of vertex that have an actuator disk outlet boundary condition
       without including the ghost nodes ---*/

      nLocalVertexActDisk = 0;
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if (config->GetMarkerAllKindBC(iMarker) == donor) {
          for (iVertex = 0; iVertex < GetnVertex(iMarker); iVertex++) {
            iPoint = vertex[iMarker][iVertex]->GetNode();
            if (nodes->GetDomain(iPoint)) nLocalVertexActDisk++;
          }
        }
      }

      bufferSendNVertex[0] = nLocalVertexActDisk;

      /*--- Send actuator disk vertex information --*/

      SU2_MPI::Allreduce(&nLocalVertexActDisk, &maxLocalVertexActDisk, 1, MPI_UNSIGNED_LONG, MPI_MAX,
                         SU2_MPI::GetComm());
      SU2_MPI::Allgather(bufferSendNVertex, 1, MPI_UNSIGNED_LONG, bufferReceiveNVertex, 1, MPI_UNSIGNED_LONG,
                         SU2_MPI::GetComm());

      /*--- Array dimensionalization --*/

      auto* bufferSendCoord = new su2double[maxLocalVertexActDisk * nDim];
      auto* bufferSendPoint = new unsigned long[maxLocalVertexActDisk];
      auto* bufferSendGlobalIndex = new unsigned long[maxLocalVertexActDisk];
      auto* bufferSendVertex = new unsigned long[maxLocalVertexActDisk];
      auto* bufferSendMarker = new unsigned long[maxLocalVertexActDisk];

      auto* bufferReceiveCoord = new su2double[nProcessor * maxLocalVertexActDisk * nDim];
      auto* bufferReceivePoint = new unsigned long[nProcessor * maxLocalVertexActDisk];
      auto* bufferReceiveGlobalIndex = new unsigned long[nProcessor * maxLocalVertexActDisk];
      auto* bufferReceiveVertex = new unsigned long[nProcessor * maxLocalVertexActDisk];
      auto* bufferReceiveMarker = new unsigned long[nProcessor * maxLocalVertexActDisk];

      unsigned long nBufferCoord = maxLocalVertexActDisk * nDim;
      unsigned long nBufferPoint = maxLocalVertexActDisk;
      unsigned long nBufferGlobalIndex = maxLocalVertexActDisk;
      unsigned long nBufferVertex = maxLocalVertexActDisk;
      unsigned long nBufferMarker = maxLocalVertexActDisk;

      for (iVertex = 0; iVertex < maxLocalVertexActDisk; iVertex++) {
        bufferSendPoint[iVertex] = 0;
        bufferSendGlobalIndex[iVertex] = 0;
        bufferSendVertex[iVertex] = 0;
        bufferSendMarker[iVertex] = 0;
        for (iDim = 0; iDim < nDim; iDim++) bufferSendCoord[iVertex * nDim + iDim] = 0.0;
      }

      /*--- Copy coordinates and point to the auxiliar vector --*/

      nLocalVertexActDisk = 0;
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if (config->GetMarkerAllKindBC(iMarker) == donor) {
          for (iVertex = 0; iVertex < GetnVertex(iMarker); iVertex++) {
            iPoint = vertex[iMarker][iVertex]->GetNode();
            iPointGlobal = nodes->GetGlobalIndex(iPoint);
            if (nodes->GetDomain(iPoint)) {
              bufferSendPoint[nLocalVertexActDisk] = iPoint;
              bufferSendGlobalIndex[nLocalVertexActDisk] = iPointGlobal;
              bufferSendVertex[nLocalVertexActDisk] = iVertex;
              bufferSendMarker[nLocalVertexActDisk] = iMarker;
              for (iDim = 0; iDim < nDim; iDim++)
                bufferSendCoord[nLocalVertexActDisk * nDim + iDim] = nodes->GetCoord(iPoint, iDim);
              nLocalVertexActDisk++;
            }
          }
        }
      }

      SU2_MPI::Allgather(bufferSendCoord, nBufferCoord, MPI_DOUBLE, bufferReceiveCoord, nBufferCoord, MPI_DOUBLE,
                         SU2_MPI::GetComm());
      SU2_MPI::Allgather(bufferSendPoint, nBufferPoint, MPI_UNSIGNED_LONG, bufferReceivePoint, nBufferPoint,
                         MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
      SU2_MPI::Allgather(bufferSendGlobalIndex, nBufferGlobalIndex, MPI_UNSIGNED_LONG, bufferReceiveGlobalIndex,
                         nBufferGlobalIndex, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
      SU2_MPI::Allgather(bufferSendVertex, nBufferVertex, MPI_UNSIGNED_LONG, bufferReceiveVertex, nBufferVertex,
                         MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
      SU2_MPI::Allgather(bufferSendMarker, nBufferMarker, MPI_UNSIGNED_LONG, bufferReceiveMarker, nBufferMarker,
                         MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

      /*--- Compute the closest point to an actuator disk inlet point ---*/

      maxdistLocal = 0.0;

      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if (config->GetMarkerAllKindBC(iMarker) == beneficiary) {
          for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
            iPoint = vertex[iMarker][iVertex]->GetNode();
            iPointGlobal = nodes->GetGlobalIndex(iPoint);

            if (nodes->GetDomain(iPoint)) {
              /*--- Coordinates of the boundary point ---*/

              coordI = nodes->GetCoord(iPoint);
              mindist = 1E6;
              pProcessor = 0;
              pPoint = 0;

              /*--- Loop over all the boundaries to find the pair ---*/

              perimeter = false;

              for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
                for (jVertex = 0; jVertex < bufferReceiveNVertex[iProcessor]; jVertex++) {
                  jPoint = bufferReceivePoint[iProcessor * maxLocalVertexActDisk + jVertex];
                  jPointGlobal = bufferReceiveGlobalIndex[iProcessor * maxLocalVertexActDisk + jVertex];
                  jVertex2 = bufferReceiveVertex[iProcessor * maxLocalVertexActDisk + jVertex];
                  jMarker = bufferReceiveMarker[iProcessor * maxLocalVertexActDisk + jVertex];

                  //                 if (jPointGlobal != iPointGlobal) {
                  //                 ActDisk_Perimeter

                  /*--- Compute the distance ---*/

                  dist = 0.0;
                  for (iDim = 0; iDim < nDim; iDim++) {
                    coordJ[iDim] = bufferReceiveCoord[(iProcessor * maxLocalVertexActDisk + jVertex) * nDim + iDim];
                    dist += pow(coordJ[iDim] - coordI[iDim], 2.0);
                  }
                  dist = sqrt(dist);

                  if (dist < mindist) {
                    mindist = dist;
                    pProcessor = iProcessor;
                    pPoint = jPoint;
                    pPointGlobal = jPointGlobal;
                    pVertex = jVertex2;
                    pMarker = jMarker;
                    if (dist == 0.0) break;
                  }

                  //                  }
                  //                  else { perimeter = true; mindist = 0.0; dist = 0.0; break; }
                }
              }

              /*--- Store the value of the pair ---*/

              maxdistLocal = max(maxdistLocal, mindist);
              vertex[iMarker][iVertex]->SetDonorPoint(pPoint, pPointGlobal, pVertex, pMarker, pProcessor);
              vertex[iMarker][iVertex]->SetActDiskPerimeter(perimeter);

              if (mindist > epsilon) {
                cout.precision(10);
                cout << endl;
                cout << "   Bad match for point " << iPoint << ".\tNearest";
                cout << " donor distance: " << scientific << mindist << ".";
                vertex[iMarker][iVertex]->SetDonorPoint(iPoint, iPointGlobal, pVertex, pMarker, pProcessor);
                maxdistLocal = min(maxdistLocal, 0.0);
              }
            }
          }
        }
      }

      SU2_MPI::Reduce(&maxdistLocal, &maxdistGlobal, 1, MPI_DOUBLE, MPI_MAX, MASTER_NODE, SU2_MPI::GetComm());

      if (rank == MASTER_NODE) cout << "The max distance between points is: " << maxdistGlobal << "." << endl;

      delete[] bufferSendCoord;
      delete[] bufferSendPoint;

      delete[] bufferReceiveCoord;
      delete[] bufferReceivePoint;

      delete[] bufferSendNVertex;
      delete[] bufferReceiveNVertex;

      delete[] bufferSendGlobalIndex;
      delete[] bufferSendVertex;
      delete[] bufferSendMarker;

      delete[] bufferReceiveGlobalIndex;
      delete[] bufferReceiveVertex;
      delete[] bufferReceiveMarker;
    }
  }
}

void CPhysicalGeometry::FindUniqueNodePeriodicBound(const CConfig* config) {
  /*-------------------------------------------------------------------------------------------*/
  /*--- Find reference node on the 'inlet' streamwise periodic marker for the computation   ---*/
  /*--- of recovered pressure/temperature, such that this found node is independent of the  ---*/
  /*--- number of ranks. This does not affect the 'correctness' of the solution as the      ---*/
  /*--- absolute value is arbitrary anyway, but it assures that the solution does not change---*/
  /*--- with a higher number of ranks. If the periodic markers are a line\plane and the     ---*/
  /*--- streamwise coordinate vector is perpendicular to that |--->|, the choice of the     ---*/
  /*--- reference node is not relevant at all. This is probably true for most streamwise    ---*/
  /*--- periodic cases. Other cases where it is relevant could look like this (--->( or     ---*/
  /*--- \--->\ . The chosen metric is the minimal distance to the origin.                   ---*/
  /*-------------------------------------------------------------------------------------------*/

  /*--- Initialize/Allocate variables. ---*/
  su2double minNorm = numeric_limits<su2double>::max();

  /*--- Communicate Coordinates plus the minimum distance, therefor the nDim+1 ---*/
  vector<su2double> bufferSendRefNode(nDim + 1, numeric_limits<su2double>::max());
  su2activematrix bufferRecvRefNode(size, nDim + 1);
  unsigned long iPointMin = 0;  // Initialisaton, otherwise 'may be uninitialized` warning'

  /*-------------------------------------------------------------------------------------------*/
  /*--- Step 1: Find a unique reference node on each rank and communicate them such that    ---*/
  /*---         each process has the local ref-nodes from every process. Most processes     ---*/
  /*---         won't have a boundary with the streamwise periodic 'inlet' marker,          ---*/
  /*---         therefore the default value of the send value is set super high.            ---*/
  /*-------------------------------------------------------------------------------------------*/

  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) {
      /*--- 1 is the receiver/'inlet', 2 is the donor/'outlet', 0 if no PBC at all. ---*/
      auto iPeriodic = config->GetMarkerAllPerBound(iMarker);
      if (iPeriodic == 1) {
        for (auto iVertex = 0ul; iVertex < GetnVertex(iMarker); iVertex++) {
          auto iPoint = vertex[iMarker][iVertex]->GetNode();

          /*--- Get the squared norm of the current point. sqrt is a monotonic function in [0,R+) so for comparison we
           * dont need Norm. ---*/
          auto norm = GeometryToolbox::SquaredNorm(nDim, nodes->GetCoord(iPoint));

          /*--- Check if new unique reference node is found and store Point ID. ---*/
          if (norm < minNorm) {
            minNorm = norm;
            iPointMin = iPoint;
          }
          /*--- The theoretical case, that multiple inlet points with the same distance to the origin exists, remains.
           * ---*/
        }
        break;  // Actually no more than one streamwise periodic marker pair is allowed
      }         // receiver conditional
    }           // periodic conditional
  }             // marker loop

  /*--- Copy the Coordinates and norm into send buffer. ---*/
  for (unsigned short iDim = 0; iDim < nDim; iDim++) bufferSendRefNode[iDim] = nodes->GetCoord(iPointMin, iDim);
  bufferSendRefNode[nDim] = minNorm;

  /*--- Communicate unique nodes to all processes. In case of serial mode nothing happens. ---*/
  SU2_MPI::Allgather(bufferSendRefNode.data(), nDim + 1, MPI_DOUBLE, bufferRecvRefNode.data(), nDim + 1, MPI_DOUBLE,
                     SU2_MPI::GetComm());

  /*-------------------------------------------------------------------------------------------*/
  /*--- Step 2: Amongst all local nodes with the smallest distance to the origin, find the  ---*/
  /*---         globally closest to the origin. Store the found node coordinates in the     ---*/
  /*---         geometry container.                                                         ---*/
  /*-------------------------------------------------------------------------------------------*/

  minNorm = numeric_limits<su2double>::max();

  for (int iRank = 0; iRank < size; iRank++) {
    auto norm = bufferRecvRefNode(iRank, nDim);

    /*--- Check if new unique reference node is found. ---*/
    if (norm < minNorm) {
      minNorm = norm;
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        streamwisePeriodicRefNode[iDim] = bufferRecvRefNode(iRank, iDim);
    }
  }

  /*--- Print the reference node to screen. ---*/
  if (rank == MASTER_NODE) {
    cout << "Streamwise Periodic Reference Node: [";
    for (unsigned short iDim = 0; iDim < nDim; iDim++) cout << " " << streamwisePeriodicRefNode[iDim];
    cout << " ]" << endl;
  }
}

void CPhysicalGeometry::SetControlVolume(CConfig* config, unsigned short action) {
  /*--- Update values of faces of the edge ---*/
  if (action != ALLOCATE) {
    su2double zeroArea[MAXNDIM] = {0.0};

    SU2_OMP_FOR_STAT(1024)
    for (auto iEdge = 0ul; iEdge < nEdge; iEdge++) edges->SetNormal(iEdge, zeroArea);
    END_SU2_OMP_FOR

    SU2_OMP_FOR_STAT(1024)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) nodes->SetVolume(iPoint, 0.0);
    END_SU2_OMP_FOR
  }

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS { /*--- The following is difficult to parallelize with threads. ---*/

    su2double myDomainVolume = 0.0;
    for (auto iElem = 0ul; iElem < nElem; iElem++) {
      const auto nNodes = elem[iElem]->GetnNodes();

      /*--- To make preaccumulation more effective, use as few inputs
       as possible, recomputing intermediate quantities as needed. ---*/
      AD::StartPreacc();

      /*--- Get pointers to the coordinates of all the element nodes ---*/
      array<const su2double*, N_POINTS_MAXIMUM> coord;

      for (unsigned short iNode = 0; iNode < nNodes; iNode++) {
        auto iPoint = elem[iElem]->GetNode(iNode);
        coord[iNode] = nodes->GetCoord(iPoint);
#ifdef CODI_REVERSE_TYPE
        /*--- The same points and edges will be referenced multiple times as they are common
         to many of the element's faces, therefore they are "registered" here only once. ---*/
        AD::SetPreaccIn(nodes->volume(iPoint));
        for (unsigned short jNode = iNode + 1; jNode < nNodes; jNode++) {
          auto jPoint = elem[iElem]->GetNode(jNode);
          auto iEdge = FindEdge(iPoint, jPoint, false);
          if (iEdge >= 0) AD::SetPreaccIn(edges->normal[iEdge], nDim);
        }
#endif
      }
      AD::SetPreaccIn(coord, nNodes, nDim);

      /*--- Compute the element median CG coordinates ---*/
      auto coordElemCG = elem[iElem]->SetCoordCG(nDim, coord);
      AD::SetPreaccOut(coordElemCG, nDim);

      for (unsigned short iFace = 0; iFace < elem[iElem]->GetnFaces(); iFace++) {
        /*--- In 2D all the faces have only one edge ---*/
        unsigned short nEdgesFace = 1;

        /*--- In 3D the number of edges per face is the same as the number of point
         per face and the median CG of the face is needed. ---*/
        su2double coordFaceElemCG[MAXNDIM] = {0.0};
        if (nDim == 3) {
          nEdgesFace = elem[iElem]->GetnNodesFace(iFace);

          for (unsigned short iNode = 0; iNode < nEdgesFace; iNode++) {
            auto nodeFace = elem[iElem]->GetFaces(iFace, iNode);
            for (unsigned short iDim = 0; iDim < nDim; iDim++)
              coordFaceElemCG[iDim] += coord[nodeFace][iDim] / nEdgesFace;
          }
        }

        /*-- Loop over the edges of a face ---*/
        for (unsigned short iEdgesFace = 0; iEdgesFace < nEdgesFace; iEdgesFace++) {
          const auto faceINode = elem[iElem]->GetFaces(iFace, iEdgesFace);
          unsigned short faceJNode;

          if (nDim == 2) {
            /*--- In 2D only one edge (two points) per edge ---*/
            faceJNode = elem[iElem]->GetFaces(iFace, 1);
          } else {
            /*--- In 3D we "circle around" the face ---*/
            faceJNode = elem[iElem]->GetFaces(iFace, (iEdgesFace + 1) % nEdgesFace);
          }

          const auto faceIPoint = elem[iElem]->GetNode(faceINode);
          const auto faceJPoint = elem[iElem]->GetNode(faceJNode);

          /*--- We define a direction (from the smalest index to the greatest) --*/
          const bool changeFaceOrientation = (faceIPoint > faceJPoint);
          const auto iEdge = FindEdge(faceIPoint, faceJPoint);

          su2double coordEdgeCG[MAXNDIM] = {0.0};
          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            coordEdgeCG[iDim] = 0.5 * (coord[faceINode][iDim] + coord[faceJNode][iDim]);
          }

          su2double volumeI, volumeJ;

          if (nDim == 2) {
            /*--- Two dimensional problem ---*/
            if (changeFaceOrientation)
              edges->SetNodesCoord(iEdge, coordElemCG, coordEdgeCG);
            else
              edges->SetNodesCoord(iEdge, coordEdgeCG, coordElemCG);

            volumeI = CEdge::GetVolume(coord[faceINode], coordEdgeCG, coordElemCG);
            volumeJ = CEdge::GetVolume(coord[faceJNode], coordEdgeCG, coordElemCG);
          } else {
            /*--- Three dimensional problem ---*/
            if (changeFaceOrientation)
              edges->SetNodesCoord(iEdge, coordFaceElemCG, coordEdgeCG, coordElemCG);
            else
              edges->SetNodesCoord(iEdge, coordEdgeCG, coordFaceElemCG, coordElemCG);

            volumeI = CEdge::GetVolume(coord[faceINode], coordEdgeCG, coordFaceElemCG, coordElemCG);
            volumeJ = CEdge::GetVolume(coord[faceJNode], coordEdgeCG, coordFaceElemCG, coordElemCG);
          }

          nodes->AddVolume(faceIPoint, volumeI);
          nodes->AddVolume(faceJPoint, volumeJ);

          myDomainVolume += volumeI + volumeJ;
        }
      }

#ifdef CODI_REVERSE_TYPE
      for (unsigned short iNode = 0; iNode < nNodes; iNode++) {
        auto iPoint = elem[iElem]->GetNode(iNode);
        AD::SetPreaccOut(nodes->volume(iPoint));
        for (unsigned short jNode = iNode + 1; jNode < nNodes; jNode++) {
          auto jPoint = elem[iElem]->GetNode(jNode);
          auto iEdge = FindEdge(iPoint, jPoint, false);
          if (iEdge >= 0) AD::SetPreaccOut(edges->normal[iEdge], nDim);
        }
      }
#endif
      AD::EndPreacc();
    }

    su2double domainVolume;
    SU2_MPI::Allreduce(&myDomainVolume, &domainVolume, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    config->SetDomainVolume(domainVolume);

    if ((rank == MASTER_NODE) && (action == ALLOCATE)) {
      if (nDim == 2) cout << "Area of the computational grid: " << domainVolume << "." << endl;
      if (nDim == 3) cout << "Volume of the computational grid: " << domainVolume << "." << endl;
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Check if there is a normal with null area ---*/
  SU2_OMP_FOR_STAT(1024)
  for (auto iEdge = 0ul; iEdge < nEdge; iEdge++) {
    const auto area2 = GeometryToolbox::SquaredNorm(nDim, edges->GetNormal(iEdge));
    su2double defaultArea[MAXNDIM] = {EPS * EPS};
    if (area2 == 0.0) edges->SetNormal(iEdge, defaultArea);
  }
  END_SU2_OMP_FOR
}

void CPhysicalGeometry::SetBoundControlVolume(const CConfig* config, unsigned short action) {
  /*--- Clear normals ---*/

  if (action != ALLOCATE) {
    SU2_OMP_FOR_DYN(1)
    for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++)
      for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) vertex[iMarker][iVertex]->SetZeroValues();
    END_SU2_OMP_FOR
  }

  /*--- Loop over all the boundary elements ---*/

  SU2_OMP_FOR_DYN(1)
  for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
    for (unsigned long iElem = 0; iElem < nElemBound[iMarker]; iElem++) {
      const auto nNodes = bound[iMarker][iElem]->GetnNodes();

      /*--- Cannot preaccumulate if hybrid parallel due to shared reading. ---*/
      if (omp_get_num_threads() == 1) AD::StartPreacc();

      /*--- Get pointers to the coordinates of all the element nodes ---*/
      array<const su2double*, N_POINTS_MAXIMUM> coord;

      for (unsigned short iNode = 0; iNode < nNodes; iNode++) {
        const auto iPoint = bound[iMarker][iElem]->GetNode(iNode);
        const auto iVertex = nodes->GetVertex(iPoint, iMarker);
        coord[iNode] = nodes->GetCoord(iPoint);
        AD::SetPreaccIn(vertex[iMarker][iVertex]->GetNormal(), nDim);
      }
      AD::SetPreaccIn(coord, nNodes, nDim);

      /*--- Compute the element CG coordinates ---*/
      auto coordElemCG = bound[iMarker][iElem]->SetCoordCG(nDim, coord);
      AD::SetPreaccOut(coordElemCG, nDim);

      /*--- Loop over all the nodes of the boundary element ---*/

      for (unsigned short iNode = 0; iNode < nNodes; iNode++) {
        const auto iPoint = bound[iMarker][iElem]->GetNode(iNode);
        const auto iVertex = nodes->GetVertex(iPoint, iMarker);
        auto coordVertex = coord[iNode];

        /*--- Loop over the neighbor nodes, there is a face for each one ---*/

        for (unsigned short iNeighbor = 0; iNeighbor < bound[iMarker][iElem]->GetnNeighborNodes(iNode); iNeighbor++) {
          if (nDim == 2) {
            /*--- Store the 2D face ---*/
            if (iNode == 0) vertex[iMarker][iVertex]->SetNodesCoord(coordElemCG, coordVertex);
            if (iNode == 1) vertex[iMarker][iVertex]->SetNodesCoord(coordVertex, coordElemCG);
          } else {
            const auto neighborNode = bound[iMarker][iElem]->GetNeighborNodes(iNode, iNeighbor);
            auto neighborCoord = coord[neighborNode];

            /*--- Store the 3D face ---*/
            su2double coordEdgeCG[MAXNDIM] = {0.0};
            for (unsigned short iDim = 0; iDim < nDim; iDim++)
              coordEdgeCG[iDim] = 0.5 * (coordVertex[iDim] + neighborCoord[iDim]);

            if (iNeighbor == 0) vertex[iMarker][iVertex]->SetNodesCoord(coordElemCG, coordEdgeCG, coordVertex);
            if (iNeighbor == 1) vertex[iMarker][iVertex]->SetNodesCoord(coordEdgeCG, coordElemCG, coordVertex);
          }
        }
      }

      for (unsigned short iNode = 0; iNode < nNodes; iNode++) {
        const auto iPoint = bound[iMarker][iElem]->GetNode(iNode);
        const auto iVertex = nodes->GetVertex(iPoint, iMarker);
        AD::SetPreaccOut(vertex[iMarker][iVertex]->GetNormal(), nDim);
      }
      AD::EndPreacc();
    }
  }
  END_SU2_OMP_FOR

  /*--- Check if there is a normal with null area ---*/

  SU2_OMP_FOR_DYN(1)
  for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      auto area2 = GeometryToolbox::SquaredNorm(nDim, vertex[iMarker][iVertex]->GetNormal());
      su2double defaultArea[MAXNDIM] = {EPS * EPS};
      if (area2 == 0.0) vertex[iMarker][iVertex]->SetNormal(defaultArea);
    }
  }
  END_SU2_OMP_FOR

  SU2_OMP_SAFE_GLOBAL_ACCESS(ComputeModifiedSymmetryNormals(config);)
}

void CPhysicalGeometry::VisualizeControlVolume(const CConfig* config) const {
  /*--- Access the point number for control volume we want to vizualize ---*/

  auto iPoint = GetGlobalToLocalPoint(config->GetVisualizeCV());
  if (iPoint < 0) return;
  const unsigned long iPointViz = iPoint;

  int counter = 0;
  vector<su2double> x, y, z;

  /*--- Loop over each face of each element ---*/

  for (auto iElem = 0ul; iElem < nElem; iElem++) {
    /*--- Get pointers to the coordinates of all the element nodes ---*/
    array<const su2double*, N_POINTS_MAXIMUM> coord;

    for (unsigned short iNode = 0; iNode < elem[iElem]->GetnNodes(); iNode++) {
      auto elemPoin = elem[iElem]->GetNode(iNode);
      coord[iNode] = nodes->GetCoord(elemPoin);
    }

    for (unsigned short iFace = 0; iFace < elem[iElem]->GetnFaces(); iFace++) {
      /*--- In 2D all the faces have only one edge ---*/
      unsigned short nEdgesFace = 1;

      /*--- In 3D the number of edges per face is the same as the number of point
       per face and the median CG of the face is needed. ---*/
      su2double coordFaceElemCG[MAXNDIM] = {0.0};
      if (nDim == 3) {
        nEdgesFace = elem[iElem]->GetnNodesFace(iFace);

        for (unsigned short iNode = 0; iNode < nEdgesFace; iNode++) {
          auto nodeFace = elem[iElem]->GetFaces(iFace, iNode);
          for (unsigned short iDim = 0; iDim < nDim; iDim++)
            coordFaceElemCG[iDim] += coord[nodeFace][iDim] / nEdgesFace;
        }
      }

      /*-- Loop over the edges of a face ---*/
      for (unsigned short iEdgesFace = 0; iEdgesFace < nEdgesFace; iEdgesFace++) {
        const auto faceIPoint = elem[iElem]->GetNode(elem[iElem]->GetFaces(iFace, iEdgesFace));
        unsigned long faceJPoint;

        if (nDim == 2) {
          /*--- In 2D only one edge (two points) per edge ---*/
          faceJPoint = elem[iElem]->GetNode(elem[iElem]->GetFaces(iFace, 1));
        } else {
          /*--- In 3D we "circle around" the face ---*/
          faceJPoint = elem[iElem]->GetNode(elem[iElem]->GetFaces(iFace, (iEdgesFace + 1) % nEdgesFace));
        }

        /*--- Print out the coordinates for a set of triangles making
         up a single dual control volume for visualization. ---*/

        if (faceIPoint == iPointViz || faceJPoint == iPointViz) {
          const su2double* coordFaceiPoint = nodes->GetCoord(faceIPoint);
          const su2double* coordFacejPoint = nodes->GetCoord(faceJPoint);
          const su2double* coordElemCG = elem[iElem]->GetCG();

          su2double coordEdgeCG[MAXNDIM] = {0.0};
          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            coordEdgeCG[iDim] = 0.5 * (coordFaceiPoint[iDim] + coordFacejPoint[iDim]);
          }

          if (nDim == 2) {
            x.push_back(coordElemCG[0]);
            x.push_back(coordEdgeCG[0]);
            y.push_back(coordElemCG[1]);
            y.push_back(coordEdgeCG[1]);
          } else {
            x.push_back(coordFaceElemCG[0]);
            x.push_back(coordEdgeCG[0]);
            x.push_back(coordElemCG[0]);
            y.push_back(coordFaceElemCG[1]);
            y.push_back(coordEdgeCG[1]);
            y.push_back(coordElemCG[1]);
            z.push_back(coordFaceElemCG[2]);
            z.push_back(coordEdgeCG[2]);
            z.push_back(coordElemCG[2]);
          }
          counter++;
        }
      }
    }
  }

  /*--- Write a Tecplot file to visualize the CV ---*/

  ofstream tecplotFile;
  char cstr[MAX_STRING_SIZE];
  SPRINTF(cstr, "dual_cv_%d.dat", config->GetVisualizeCV());
  tecplotFile.open(cstr);
  tecplotFile << "TITLE= \"Visualization of the control volume\"" << endl;

  if (nDim == 2) {
    tecplotFile << R"(VARIABLES = "x","y" )" << endl;
    tecplotFile << "ZONE NODES= " << counter * 2 << ", ELEMENTS= ";
    tecplotFile << counter << ", DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL" << endl;
  } else {
    tecplotFile << R"(VARIABLES = "x","y","z" )" << endl;
    tecplotFile << "ZONE NODES= " << counter * 3 << ", ELEMENTS= ";
    tecplotFile << counter << ", DATAPACKING=POINT, ZONETYPE=FEBRICK" << endl;
  }

  /*--- Write coordinates for the nodes in the order that they were found
   for each of the edges/triangles making up a dual control volume. ---*/

  for (size_t i = 0; i != x.size(); i++) {
    tecplotFile << x[i] << "\t" << y[i];
    if (nDim == 3) tecplotFile << "\t" << z[i];
    tecplotFile << "\n";
  }

  /*--- Create a new connectivity table in the order the faces were found ---*/

  for (int i = 0, j; i < counter; i++) {
    if (nDim == 2) {
      j = i * 2;
      tecplotFile << j + 1 << "\t" << j + 2 << "\t" << j + 2 << "\t" << j + 2 << endl;
    } else {
      j = i * 3;
      tecplotFile << j + 1 << "\t" << j + 2 << "\t" << j + 3 << "\t" << j + 3 << "\t";
      tecplotFile << j + 3 << "\t" << j + 3 << "\t" << j + 3 << "\t" << j + 3 << endl;
    }
  }
}

bool CPhysicalGeometry::FindFace(unsigned long firstElem, unsigned long secondElem, unsigned short& faceFirstElem,
                                 unsigned short& faceSecondElem) {
  if (firstElem == secondElem) return false;

  /*--- Find repeated nodes between two elements to identify the common face. ---*/

  unsigned long numCommonPoints = 0;
  unsigned long commonPoints[N_POINTS_MAXIMUM] = {0};

  for (auto iNode = 0u; iNode < elem[firstElem]->GetnNodes(); iNode++) {
    const auto iPoint = elem[firstElem]->GetNode(iNode);
    for (auto jNode = 0u; jNode < elem[secondElem]->GetnNodes(); jNode++) {
      const auto jPoint = elem[secondElem]->GetNode(jNode);
      if (iPoint == jPoint) {
        commonPoints[numCommonPoints] = iPoint;
        ++numCommonPoints;
        break;
      }
    }
  }

  /*--- Sort point in face and check that the list is unique ---*/
  sort(commonPoints, commonPoints + numCommonPoints);

  /*--- In 2D, the two elements must share two points that make up
   an edge, as all "faces" are edges in 2D. In 3D, we need to find
   exactly 3 (tri) or 4 (quad) common points. Return immediately to
   avoid a memory issue due to vectors of different lengths below. ---*/

  if (numCommonPoints < nDim) return false;

  /*--- Find the faces with the CommonPoint sequence in the first and second elements ---*/
  for (auto iElem = 0ul; iElem < 2; ++iElem) {
    const auto idxElem = (iElem == 0) ? firstElem : secondElem;
    auto& idxFaceOut = (iElem == 0) ? faceFirstElem : faceSecondElem;
    bool faceFound = false;

    for (auto iFace = 0u; iFace < elem[idxElem]->GetnFaces(); iFace++) {
      const auto nNodesFace = elem[idxElem]->GetnNodesFace(iFace);

      if (nNodesFace != numCommonPoints) continue;

      unsigned long pointsFace[N_POINTS_MAXIMUM] = {0};

      for (auto iNode = 0u; iNode < nNodesFace; iNode++) {
        const auto faceNode = elem[idxElem]->GetFaces(iFace, iNode);
        pointsFace[iNode] = elem[idxElem]->GetNode(faceNode);
      }

      /*--- Sort face_poin to perform comparison ---*/
      const auto pointsFaceEnd = pointsFace + nNodesFace;
      sort(pointsFace, pointsFaceEnd);

      /*--- List comparison ---*/
      auto mypair = mismatch(pointsFace, pointsFaceEnd, commonPoints);
      if (mypair.first == pointsFaceEnd) {
        idxFaceOut = iFace;
        faceFound = true;
        break;
      }
    }

    if (!faceFound) return false;
  }

  /*--- To get here, the face was found for both elements. ---*/
  return true;
}

void CPhysicalGeometry::SetTecPlot(char meshFilename[MAX_STRING_SIZE], bool newFile) {
  unsigned long iElem, iPoint;
  unsigned short iDim;
  ofstream tecplotFile;

  /*--- Open the tecplot file and write the header ---*/

  if (newFile) {
    tecplotFile.open(meshFilename, ios::out);
    tecplotFile << "TITLE= \"Visualization of the volumetric grid\"" << endl;
    if (nDim == 2) tecplotFile << R"(VARIABLES = "x","y" )" << endl;
    if (nDim == 3) tecplotFile << R"(VARIABLES = "x","y","z" )" << endl;
  } else
    tecplotFile.open(meshFilename, ios::out | ios::app);

  tecplotFile << "ZONE T= ";
  if (newFile)
    tecplotFile << "\"Original grid\", C=BLACK, ";
  else
    tecplotFile << "\"Deformed grid\", C=RED, ";
  tecplotFile << "NODES= " << nPoint << ", ELEMENTS= " << nElem << ", DATAPACKING= POINT";
  if (nDim == 2) tecplotFile << ", ZONETYPE= FEQUADRILATERAL" << endl;
  if (nDim == 3) tecplotFile << ", ZONETYPE= FEBRICK" << endl;

  /*--- Adding coordinates ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) tecplotFile << scientific << nodes->GetCoord(iPoint, iDim) << "\t";
    tecplotFile << "\n";
  }

  /*--- Adding conectivity ---*/

  for (iElem = 0; iElem < nElem; iElem++) {
    if (elem[iElem]->GetVTKType() == TRIANGLE) {
      tecplotFile << elem[iElem]->GetNode(0) + 1 << " " << elem[iElem]->GetNode(1) + 1 << " "
                  << elem[iElem]->GetNode(2) + 1 << " " << elem[iElem]->GetNode(2) + 1 << endl;
    }
    if (elem[iElem]->GetVTKType() == QUADRILATERAL) {
      tecplotFile << elem[iElem]->GetNode(0) + 1 << " " << elem[iElem]->GetNode(1) + 1 << " "
                  << elem[iElem]->GetNode(2) + 1 << " " << elem[iElem]->GetNode(3) + 1 << endl;
    }
    if (elem[iElem]->GetVTKType() == TETRAHEDRON) {
      tecplotFile << elem[iElem]->GetNode(0) + 1 << " " << elem[iElem]->GetNode(1) + 1 << " "
                  << elem[iElem]->GetNode(2) + 1 << " " << elem[iElem]->GetNode(2) + 1 << " "
                  << elem[iElem]->GetNode(3) + 1 << " " << elem[iElem]->GetNode(3) + 1 << " "
                  << elem[iElem]->GetNode(3) + 1 << " " << elem[iElem]->GetNode(3) + 1 << endl;
    }
    if (elem[iElem]->GetVTKType() == HEXAHEDRON) {
      tecplotFile << elem[iElem]->GetNode(0) + 1 << " " << elem[iElem]->GetNode(1) + 1 << " "
                  << elem[iElem]->GetNode(2) + 1 << " " << elem[iElem]->GetNode(3) + 1 << " "
                  << elem[iElem]->GetNode(4) + 1 << " " << elem[iElem]->GetNode(5) + 1 << " "
                  << elem[iElem]->GetNode(6) + 1 << " " << elem[iElem]->GetNode(7) + 1 << endl;
    }
    if (elem[iElem]->GetVTKType() == PYRAMID) {
      tecplotFile << elem[iElem]->GetNode(0) + 1 << " " << elem[iElem]->GetNode(1) + 1 << " "
                  << elem[iElem]->GetNode(2) + 1 << " " << elem[iElem]->GetNode(3) + 1 << " "
                  << elem[iElem]->GetNode(4) + 1 << " " << elem[iElem]->GetNode(4) + 1 << " "
                  << elem[iElem]->GetNode(4) + 1 << " " << elem[iElem]->GetNode(4) + 1 << endl;
    }
    if (elem[iElem]->GetVTKType() == PRISM) {
      tecplotFile << elem[iElem]->GetNode(0) + 1 << " " << elem[iElem]->GetNode(1) + 1 << " "
                  << elem[iElem]->GetNode(1) + 1 << " " << elem[iElem]->GetNode(2) + 1 << " "
                  << elem[iElem]->GetNode(3) + 1 << " " << elem[iElem]->GetNode(4) + 1 << " "
                  << elem[iElem]->GetNode(4) + 1 << " " << elem[iElem]->GetNode(5) + 1 << endl;
    }
  }

  tecplotFile.close();
}

void CPhysicalGeometry::SetBoundTecPlot(char meshFilename[MAX_STRING_SIZE], bool newFile, CConfig* config) {
  ofstream tecplotFile;
  unsigned long iPoint, totalNElemBound, iElem, *pointSurface = nullptr, nPointSurface = 0;
  unsigned short coordI, iMarker;

  /*--- It is important to do a renumbering to don't add points
   that do not belong to the surfaces ---*/

  pointSurface = new unsigned long[nPoint];
  for (iPoint = 0; iPoint < nPoint; iPoint++)
    if (nodes->GetBoundary(iPoint)) {
      pointSurface[iPoint] = nPointSurface;
      nPointSurface++;
    }

  /*--- Compute the total number of elements ---*/

  totalNElemBound = 0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllPlotting(iMarker) == YES) {
      totalNElemBound += nElemBound[iMarker];
    }
  }

  /*--- Open the tecplot file and write the header ---*/

  if (newFile) {
    tecplotFile.open(meshFilename, ios::out);
    tecplotFile << "TITLE= \"Visualization of the surface grid\"" << endl;
    if (nDim == 2) tecplotFile << R"(VARIABLES = "x","y" )" << endl;
    if (nDim == 3) tecplotFile << R"(VARIABLES = "x","y","z" )" << endl;
  } else
    tecplotFile.open(meshFilename, ios::out | ios::app);

  if (totalNElemBound != 0) {
    /*--- Write the header of the file ---*/

    tecplotFile << "ZONE T= ";
    if (newFile)
      tecplotFile << "\"Original grid\", C=BLACK, ";
    else
      tecplotFile << "\"Deformed grid\", C=RED, ";
    tecplotFile << "NODES= " << nPointSurface << ", ELEMENTS= " << totalNElemBound << ", DATAPACKING= POINT";
    if (nDim == 2) tecplotFile << ", ZONETYPE= FELINESEG" << endl;
    if (nDim == 3) tecplotFile << ", ZONETYPE= FEQUADRILATERAL" << endl;

    /*--- Only write the coordiantes of the points that are on the surfaces ---*/

    if (nDim == 3) {
      for (iPoint = 0; iPoint < nPoint; iPoint++)
        if (nodes->GetBoundary(iPoint)) {
          for (coordI = 0; coordI < nDim - 1; coordI++) tecplotFile << nodes->GetCoord(iPoint, coordI) << " ";
          tecplotFile << nodes->GetCoord(iPoint, nDim - 1) << "\n";
        }
    } else {
      for (iPoint = 0; iPoint < nPoint; iPoint++)
        if (nodes->GetBoundary(iPoint)) {
          for (coordI = 0; coordI < nDim; coordI++) tecplotFile << nodes->GetCoord(iPoint, coordI) << " ";
          tecplotFile << "\n";
        }
    }

    /*--- Write the cells using the new numbering ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
      if (config->GetMarkerAllPlotting(iMarker) == YES)
        for (iElem = 0; iElem < nElemBound[iMarker]; iElem++) {
          if (nDim == 2) {
            tecplotFile << pointSurface[bound[iMarker][iElem]->GetNode(0)] + 1 << " "
                        << pointSurface[bound[iMarker][iElem]->GetNode(1)] + 1 << endl;
          }
          if (nDim == 3) {
            if (bound[iMarker][iElem]->GetnNodes() == 3) {
              tecplotFile << pointSurface[bound[iMarker][iElem]->GetNode(0)] + 1 << " "
                          << pointSurface[bound[iMarker][iElem]->GetNode(1)] + 1 << " "
                          << pointSurface[bound[iMarker][iElem]->GetNode(2)] + 1 << " "
                          << pointSurface[bound[iMarker][iElem]->GetNode(2)] + 1 << endl;
            }
            if (bound[iMarker][iElem]->GetnNodes() == 4) {
              tecplotFile << pointSurface[bound[iMarker][iElem]->GetNode(0)] + 1 << " "
                          << pointSurface[bound[iMarker][iElem]->GetNode(1)] + 1 << " "
                          << pointSurface[bound[iMarker][iElem]->GetNode(2)] + 1 << " "
                          << pointSurface[bound[iMarker][iElem]->GetNode(3)] + 1 << endl;
            }
          }
        }
  } else {
    /*--- No elements in the surface ---*/

    if (nDim == 2) {
      tecplotFile << "ZONE NODES= 1, ELEMENTS= 1, DATAPACKING=POINT, ZONETYPE=FELINESEG" << endl;
      tecplotFile << "0.0 0.0" << endl;
      tecplotFile << "1 1" << endl;
    }
    if (nDim == 3) {
      tecplotFile << "ZONE NODES= 1, ELEMENTS= 1, DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL" << endl;
      tecplotFile << "0.0 0.0 0.0" << endl;
      tecplotFile << "1 1 1 1" << endl;
    }
  }

  /*--- Dealocate memory and close the file ---*/

  delete[] pointSurface;
  tecplotFile.close();
}

void CPhysicalGeometry::SetColorGridParallel(const CConfig* config) {
  /*--- We need to have parallel support with MPI and have the ParMETIS
   library compiled and linked for parallel graph partitioning. ---*/

#if defined(HAVE_MPI) && defined(HAVE_PARMETIS)

  /*--- Only call ParMETIS if we have more than one rank to avoid errors ---*/

  if (size == SINGLE_NODE) return;

  MPI_Comm comm = SU2_MPI::GetComm();

  /*--- Linear partitioner object to help prepare parmetis data. ---*/

  CLinearPartitioner pointPartitioner(globalNPointDomain, 0);

  /*--- Some recommended defaults for the various ParMETIS options. ---*/

  idx_t wgtflag = 2;
  idx_t numflag = 0;
  idx_t ncon = 1;
  real_t ubvec = 1.0 + config->GetParMETISTolerance();
  idx_t nparts = size;
  idx_t options[METIS_NOPTIONS];
  METIS_SetDefaultOptions(options);
  options[1] = 0;

  /*--- Fill the necessary ParMETIS input data arrays. ---*/

  vector<real_t> tpwgts(size, 1.0 / size);

  vector<idx_t> vtxdist(size + 1);
  vtxdist[0] = 0;
  for (int i = 0; i < size; i++) {
    vtxdist[i + 1] = pointPartitioner.GetLastIndexOnRank(i);
  }

  /*--- For most FVM-type operations the amount of work is proportional to the
   * number of edges, for a few however it is proportional to the number of points.
   * Therefore, for (static) load balancing we consider a weighted function of points
   * and number of edges (or neighbors) per point, giving more importance to the latter
   * skews the partitioner towards evenly distributing the total number of edges. ---*/

  const auto wp = config->GetParMETISPointWeight();
  const auto we = config->GetParMETISEdgeWeight();

  vector<idx_t> vwgt(nPoint);
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    vwgt[iPoint] = wp + we * (xadj[iPoint + 1] - xadj[iPoint]);
  }

  /*--- Create some structures that ParMETIS needs to output the partitioning. ---*/

  idx_t edgecut;
  vector<idx_t> part(nPoint);

  /*--- Calling ParMETIS ---*/

  if (rank == MASTER_NODE) cout << "Calling ParMETIS...";
  auto err =
      ParMETIS_V3_PartKway(vtxdist.data(), xadj.data(), adjacency.data(), vwgt.data(), nullptr, &wgtflag, &numflag,
                           &ncon, &nparts, tpwgts.data(), &ubvec, options, &edgecut, part.data(), &comm);
  if (err != METIS_OK) SU2_MPI::Error("Partitioning failed.", CURRENT_FUNCTION);
  if (rank == MASTER_NODE) {
    cout << " graph partitioning complete (" << edgecut << " edge cuts)." << endl;
  }

  /*--- Store the results of the partitioning (note that this is local
   since each processor is calling ParMETIS in parallel and storing the
   results for its initial piece of the grid. ---*/

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    nodes->SetColor(iPoint, part[iPoint]);
  }

  /*--- Force free the connectivity. ---*/

  decltype(xadj)().swap(xadj);
  decltype(adjacency)().swap(adjacency);

#endif
}

void CPhysicalGeometry::ComputeMeshQualityStatistics(const CConfig* config) {
  /*--- Resize our vectors for the 3 metrics: orthogonality, aspect
   ratio, and volume ratio. All are vertex-based for the dual CV. ---*/

  orthogonality.resize(nPoint, 0.0);
  aspectRatio.resize(nPoint, 0.0);
  volumeRatio.resize(nPoint, 0.0);

  /*--- Helper vectors for holding intermediate values. ---*/

  vector<su2double> surfaceArea(nPoint, 0.0);
  vector<su2double> areaMax(nPoint, 0.0);
  vector<su2double> areaMin(nPoint, 1.e6);
  vector<su2double> subVolumeMax(nPoint, 0.0);
  vector<su2double> subVolumeMin(nPoint, 1.e6);

  /*--- Orthogonality and aspect ratio (areas) are computed by
   looping over all edges to check the angles and the face areas. ---*/

  for (unsigned long iEdge = 0; iEdge < nEdge; iEdge++) {
    /*--- Point identification, edge normal vector and area ---*/

    const unsigned long iPoint = edges->GetNode(iEdge, 0);
    const unsigned long jPoint = edges->GetNode(iEdge, 1);

    const unsigned long globalIndexI = nodes->GetGlobalIndex(iPoint);
    const unsigned long globalIndexJ = nodes->GetGlobalIndex(jPoint);

    /*-- Area normal for the current edge. Recall that this normal
     is computed by summing the normals of adjacent faces along
     the edge between iPoint & jPoint. ---*/

    const su2double* normal = edges->GetNormal(iEdge);

    /*--- Get the coordinates for point i & j. ---*/

    const su2double* coordI = nodes->GetCoord(iPoint);
    const su2double* coordJ = nodes->GetCoord(jPoint);

    /*--- Compute the vector pointing from iPoint to jPoint and
     its distance. We also compute face area (norm of the normal vector). ---*/

    su2double distance = 0.0;
    su2double area = 0.0;
    vector<su2double> edgeVector(nDim);
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      edgeVector[iDim] = coordJ[iDim] - coordI[iDim];
      distance += edgeVector[iDim] * edgeVector[iDim];
      area += normal[iDim] * normal[iDim];
    }
    distance = sqrt(distance);
    area = sqrt(area);

    /*--- Aspect ratio is the ratio between the largest and smallest
     faces making up the boundary of the dual CV and is a measure
     of the aspect ratio of the dual control volume. Smaller
     is better (closer to isotropic). ----*/

    if (nodes->GetDomain(iPoint)) {
      areaMin[iPoint] = min(areaMin[iPoint], area);
      areaMax[iPoint] = max(areaMax[iPoint], area);
    }

    if (nodes->GetDomain(jPoint)) {
      areaMin[jPoint] = min(areaMin[jPoint], area);
      areaMax[jPoint] = max(areaMax[jPoint], area);
    }

    if (area <= 0.0) {
      char buf[200];
      SPRINTF(buf, "Zero-area CV face found for edge (%lu,%lu).", globalIndexI, globalIndexJ);
      SU2_MPI::Error(string(buf), CURRENT_FUNCTION);
    }

    /*--- Compute the angle between the unit normal associated
     with the edge and the unit vector pointing from iPoint to jPoint. ---*/

    su2double dotProduct = GeometryToolbox::DotProduct(nDim, normal, edgeVector.data());
    dotProduct = min(max(-1.0, dotProduct / (area * distance)), 1.0);

    /*--- The definition of orthogonality is an area-weighted average of
     90 degrees minus the angle between the face area unit normal and
     the vector between i & j. If the two are perfectly aligned, then
     the orthogonality is the desired max of 90 degrees. If they are
     not aligned, the orthogonality will reduce from there. Good values
     are close to 90 degress, poor values are typically below 20 degress. ---*/

    if (nodes->GetDomain(iPoint)) {
      orthogonality[iPoint] += area * (90.0 - acos(dotProduct) * 180.0 / PI_NUMBER);
      surfaceArea[iPoint] += area;
    }
    if (nodes->GetDomain(jPoint)) {
      orthogonality[jPoint] += area * (90.0 - acos(dotProduct) * 180.0 / PI_NUMBER);
      surfaceArea[jPoint] += area;
    }

    /*--- Error check for zero volume of the dual CVs. ---*/

    if (nodes->GetVolume(iPoint) <= 0.0) {
      char buf[200];
      SPRINTF(buf, "Zero-area CV face found for point %lu.", globalIndexI);
      SU2_MPI::Error(string(buf), CURRENT_FUNCTION);
    }

    if (nodes->GetVolume(jPoint) <= 0.0) {
      char buf[200];
      SPRINTF(buf, "Zero-area CV face found for point %lu.", globalIndexJ);
      SU2_MPI::Error(string(buf), CURRENT_FUNCTION);
    }
  }

  /*--- Loop boundary edges to include the area of the boundary elements.  ---*/

  for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
        (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE)) {
      for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        const unsigned long iPoint = vertex[iMarker][iVertex]->GetNode();
        const su2double* normal = vertex[iMarker][iVertex]->GetNormal();

        if (nodes->GetDomain(iPoint)) {
          /*--- Face area (norm of the normal vector) ---*/

          su2double area = 0.0;
          for (unsigned short iDim = 0; iDim < nDim; iDim++) area += normal[iDim] * normal[iDim];
          area = sqrt(area);

          /*--- Check to store the area as the min or max for i or j. ---*/

          areaMin[iPoint] = min(areaMin[iPoint], area);
          areaMax[iPoint] = max(areaMax[iPoint], area);
        }
      }
    }
  }

  /*--- Volume ratio is computed by looping over all volume elements and
   computing the sub-element volume contributions. The ratio between the
   largest and smallest sub-elements making up the dual CV is a
   measure of the volume stretching ratio for the cell. Smaller
   is better (closer to isotropic). ----*/

  for (unsigned long iElem = 0; iElem < nElem; iElem++) {
    /*--- Get pointers to the coordinates of all the element nodes ---*/
    array<const su2double*, N_POINTS_MAXIMUM> coord;

    for (unsigned short iNode = 0; iNode < elem[iElem]->GetnNodes(); iNode++) {
      auto elemPoin = elem[iElem]->GetNode(iNode);
      coord[iNode] = nodes->GetCoord(elemPoin);
    }

    const su2double* coordElemCG = elem[iElem]->GetCG();

    for (unsigned short iFace = 0; iFace < elem[iElem]->GetnFaces(); iFace++) {
      /*--- In 2D all the faces have only one edge ---*/
      unsigned short nEdgesFace = 1;

      /*--- In 3D the number of edges per face is the same as the number of point
       per face and the median CG of the face is needed. ---*/
      su2double coordFaceElemCG[MAXNDIM] = {0.0};
      if (nDim == 3) {
        nEdgesFace = elem[iElem]->GetnNodesFace(iFace);

        for (unsigned short iNode = 0; iNode < nEdgesFace; iNode++) {
          auto nodeFace = elem[iElem]->GetFaces(iFace, iNode);
          for (unsigned short iDim = 0; iDim < nDim; iDim++)
            coordFaceElemCG[iDim] += coord[nodeFace][iDim] / nEdgesFace;
        }
      }

      /*-- Loop over the edges of a face ---*/
      for (unsigned short iEdgesFace = 0; iEdgesFace < nEdgesFace; iEdgesFace++) {
        const auto faceINode = elem[iElem]->GetFaces(iFace, iEdgesFace);
        unsigned short faceJNode;

        if (nDim == 2) {
          /*--- In 2D only one edge (two points) per edge ---*/
          faceJNode = elem[iElem]->GetFaces(iFace, 1);
        } else {
          /*--- In 3D we "circle around" the face ---*/
          faceJNode = elem[iElem]->GetFaces(iFace, (iEdgesFace + 1) % nEdgesFace);
        }

        const auto faceIPoint = elem[iElem]->GetNode(faceINode);
        const auto faceJPoint = elem[iElem]->GetNode(faceJNode);

        su2double coordEdgeCG[MAXNDIM] = {0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          coordEdgeCG[iDim] = 0.5 * (coord[faceINode][iDim] + coord[faceJNode][iDim]);
        }

        /*--- Access the sub-volume of the element separately in 2D or 3D. ---*/

        su2double volumeI, volumeJ;
        if (nDim == 2) {
          volumeI = CEdge::GetVolume(coord[faceINode], coordEdgeCG, coordElemCG);
          volumeJ = CEdge::GetVolume(coord[faceJNode], coordEdgeCG, coordElemCG);
        } else {
          volumeI = CEdge::GetVolume(coord[faceINode], coordEdgeCG, coordFaceElemCG, coordElemCG);
          volumeJ = CEdge::GetVolume(coord[faceJNode], coordEdgeCG, coordFaceElemCG, coordElemCG);
        }

        /*--- Check if sub-elem volume is the min or max for iPoint. ---*/

        if (nodes->GetDomain(faceIPoint)) {
          subVolumeMin[faceIPoint] = min(subVolumeMin[faceIPoint], volumeI);
          subVolumeMax[faceIPoint] = max(subVolumeMax[faceIPoint], volumeI);
        }

        /*--- Check if sub-elem volume is the min or max for jPoint. ---*/

        if (nodes->GetDomain(faceJPoint)) {
          subVolumeMin[faceJPoint] = min(subVolumeMin[faceJPoint], volumeJ);
          subVolumeMax[faceJPoint] = max(subVolumeMax[faceJPoint], volumeJ);
        }
      }
    }
  }

  /*--- Compute the metrics with a final loop over the vertices. Also
   compute the local min and max values here for reporting. ---*/

  su2double orthoMin = 1.e6, arMin = 1.e6, vrMin = 1.e6, volMin = 1.e6;
  su2double orthoMax = 0.0, arMax = 0.0, vrMax = 0.0, volMax = 0.0;
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    orthogonality[iPoint] = orthogonality[iPoint] / surfaceArea[iPoint];
    orthoMin = min(orthogonality[iPoint], orthoMin);
    orthoMax = max(orthogonality[iPoint], orthoMax);

    aspectRatio[iPoint] = areaMax[iPoint] / areaMin[iPoint];
    arMin = min(aspectRatio[iPoint], arMin);
    arMax = max(aspectRatio[iPoint], arMax);

    volumeRatio[iPoint] = subVolumeMax[iPoint] / subVolumeMin[iPoint];
    vrMin = min(volumeRatio[iPoint], vrMin);
    vrMax = max(volumeRatio[iPoint], vrMax);

    /*--- The dual CV's own volume, not a ratio: a collapsed cell can have a normal aspect
     ratio and sub-volume ratio yet still be degenerate in absolute size. ---*/
    const su2double volumeI = SU2_TYPE::GetValue(nodes->GetVolume(iPoint));
    volMin = min(volumeI, volMin);
    volMax = max(volumeI, volMax);
  }

  /*--- Reduction to find the min and max values globally. ---*/

  su2double globalOrthoMin, globalOrthoMax;
  SU2_MPI::Allreduce(&orthoMin, &globalOrthoMin, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&orthoMax, &globalOrthoMax, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  su2double globalARMin, globalARMax;
  SU2_MPI::Allreduce(&arMin, &globalARMin, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&arMax, &globalARMax, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  su2double globalVRMin, globalVRMax;
  SU2_MPI::Allreduce(&vrMin, &globalVRMin, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&vrMax, &globalVRMax, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  su2double globalVolMin, globalVolMax;
  SU2_MPI::Allreduce(&volMin, &globalVolMin, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&volMax, &globalVolMax, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  /*--- Print the summary to the console for the user. ---*/

  PrintingToolbox::CTablePrinter metricsTable(&std::cout);
  metricsTable.AddColumn("Mesh Quality Metric", 30);
  metricsTable.AddColumn("Minimum", 15);
  metricsTable.AddColumn("Maximum", 15);
  if (rank == MASTER_NODE) {
    metricsTable.PrintHeader();
    metricsTable << "Orthogonality Angle (deg.)" << globalOrthoMin << globalOrthoMax;
    metricsTable << "CV Face Area Aspect Ratio" << globalARMin << globalARMax;
    metricsTable << "CV Sub-Volume Ratio" << globalVRMin << globalVRMax;
    metricsTable << "CV Volume" << globalVolMin << globalVolMax;
    metricsTable.PrintFooter();
  }

  /*--- If we will not be writing the stats to the visualization files,
   force clear the memory with the swap() function. ---*/

  if (!config->GetWrtMeshQuality()) {
    vector<su2double>().swap(orthogonality);
    vector<su2double>().swap(aspectRatio);
    vector<su2double>().swap(volumeRatio);
  }
}

void CPhysicalGeometry::FindNormalNeighbor(const CConfig* config) {
  su2double cosMax, scalarProd, normVect, normNormal, cosAlpha, diffCoord, *normal;
  unsigned long pointNormal, jPoint;
  unsigned short iNeigh, iMarker, iDim;
  unsigned long iPoint, iVertex;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE &&
        config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY &&
        config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) {
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        iPoint = vertex[iMarker][iVertex]->GetNode();
        normal = vertex[iMarker][iVertex]->GetNormal();

        /*--- Compute closest normal neighbor, note that the normal are oriented inwards ---*/
        pointNormal = 0;
        cosMax = -1.0;
        for (iNeigh = 0; iNeigh < nodes->GetnPoint(iPoint); iNeigh++) {
          jPoint = nodes->GetPoint(iPoint, iNeigh);
          scalarProd = 0.0;
          normVect = 0.0;
          normNormal = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            diffCoord = nodes->GetCoord(jPoint, iDim) - nodes->GetCoord(iPoint, iDim);
            scalarProd += diffCoord * normal[iDim];
            normVect += diffCoord * diffCoord;
            normNormal += normal[iDim] * normal[iDim];
          }
          normVect = sqrt(normVect);
          normNormal = sqrt(normNormal);
          cosAlpha = scalarProd / (normVect * normNormal);

          /*--- Get maximum cosine ---*/
          if (cosAlpha >= cosMax) {
            pointNormal = jPoint;
            cosMax = cosAlpha;
          }
        }
        vertex[iMarker][iVertex]->SetNormalNeighbor(pointNormal);
      }
    }
  }
}

void CPhysicalGeometry::SetBoundSensitivity(CConfig* config) {
  unsigned short iMarker, icommas;
  unsigned long iVertex, iPoint, (*point2Vertex)[2], nPointLocal = 0, nPointGlobal = 0;
  su2double valSensitivity;
  bool* pointInDomain;

  nPointLocal = nPoint;
  SU2_MPI::Allreduce(&nPointLocal, &nPointGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  point2Vertex = new unsigned long[nPointGlobal][2];
  pointInDomain = new bool[nPointGlobal];

  for (iPoint = 0; iPoint < nPointGlobal; iPoint++) pointInDomain[iPoint] = false;

  for (iMarker = 0; iMarker < nMarker; iMarker++)
    if (config->GetMarkerAllDV(iMarker) == YES)
      for (iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        /*--- The sensitivity file uses the global numbering ---*/
        iPoint = nodes->GetGlobalIndex(vertex[iMarker][iVertex]->GetNode());

        if (vertex[iMarker][iVertex]->GetNode() < GetnPointDomain()) {
          point2Vertex[iPoint][0] = iMarker;
          point2Vertex[iPoint][1] = iVertex;
          pointInDomain[iPoint] = true;
          vertex[iMarker][iVertex]->SetAuxVar(0.0);
        }
      }

  /*--- Time-average any unsteady surface sensitivities ---*/

  unsigned long iTimeIter, nTimeIter;
  su2double deltaT, totalT;
  if ((config->GetTimeMarching() != TimeMarching::STEADY) && config->GetTimeDomain()) {
    nTimeIter = config->GetUnstAdjointIter();
    deltaT = config->GetTimeStep();
    totalT = (su2double)nTimeIter * deltaT;
  } else if (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE) {
    /*--- Compute period of oscillation & compute time interval using nTimeInstances ---*/

    su2double period = config->GetHarmonicBalancePeriod();
    nTimeIter = config->GetnTimeInstances();
    deltaT = period / (su2double)nTimeIter;
    totalT = period;

  } else {
    nTimeIter = 1;
    deltaT = 1.0;
    totalT = 1.0;
  }

  for (iTimeIter = 0; iTimeIter < nTimeIter; iTimeIter++) {
    /*--- Prepare to read surface sensitivity files (CSV) ---*/

    string textLine;
    ifstream surfaceFile;
    char buffer[50];
    char cstr[MAX_STRING_SIZE];
    string surfadjFilename = config->GetSurfAdjCoeffFileName();
    strcpy(cstr, surfadjFilename.c_str());

    /*--- Write file name with extension if unsteady or steady ---*/
    if (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE)
      SPRINTF(buffer, "_%d.csv", SU2_TYPE::Int(iTimeIter));

    if (((config->GetTimeMarching() != TimeMarching::STEADY) && config->GetTimeDomain()) ||
        (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE)) {
      if ((SU2_TYPE::Int(iTimeIter) >= 0) && (SU2_TYPE::Int(iTimeIter) < 10))
        SPRINTF(buffer, "_0000%d.csv", SU2_TYPE::Int(iTimeIter));
      if ((SU2_TYPE::Int(iTimeIter) >= 10) && (SU2_TYPE::Int(iTimeIter) < 100))
        SPRINTF(buffer, "_000%d.csv", SU2_TYPE::Int(iTimeIter));
      if ((SU2_TYPE::Int(iTimeIter) >= 100) && (SU2_TYPE::Int(iTimeIter) < 1000))
        SPRINTF(buffer, "_00%d.csv", SU2_TYPE::Int(iTimeIter));
      if ((SU2_TYPE::Int(iTimeIter) >= 1000) && (SU2_TYPE::Int(iTimeIter) < 10000))
        SPRINTF(buffer, "_0%d.csv", SU2_TYPE::Int(iTimeIter));
      if (SU2_TYPE::Int(iTimeIter) >= 10000) SPRINTF(buffer, "_%d.csv", SU2_TYPE::Int(iTimeIter));
    } else
      SPRINTF(buffer, ".csv");

    strcat(cstr, buffer);

    /*--- Read the sensitivity file ---*/

    string::size_type position;

    surfaceFile.open(cstr, ios::in);

    /*--- File header ---*/

    getline(surfaceFile, textLine);

    vector<string> splitLine;

    char delimiter = ',';
    splitLine = PrintingToolbox::Split(textLine, delimiter);

    for (unsigned short iField = 0; iField < splitLine.size(); iField++) {
      PrintingToolbox::Trim(splitLine[iField]);
    }

    auto it = std::find(splitLine.begin(), splitLine.end(), "\"Surface_Sensitivity\"");

    if (it == splitLine.end()) {
      SU2_MPI::Error("Surface sensitivity not found in file.", CURRENT_FUNCTION);
    }

    unsigned short sensIndex = std::distance(splitLine.begin(), it);

    while (getline(surfaceFile, textLine)) {
      for (icommas = 0; icommas < 50; icommas++) {
        position = textLine.find(',', 0);
        if (position != string::npos) textLine.erase(position, 1);
      }
      stringstream pointLine(textLine);
      pointLine >> iPoint;

      for (int i = 1; i <= sensIndex; i++) pointLine >> valSensitivity;

      if (pointInDomain[iPoint]) {
        /*--- Find the vertex for the Point and Marker ---*/

        iMarker = point2Vertex[iPoint][0];
        iVertex = point2Vertex[iPoint][1];

        /*--- Increment the auxiliary variable with the contribution of
         this unsteady timestep. For steady problems, this reduces to
         a single sensitivity value multiplied by 1.0. ---*/

        vertex[iMarker][iVertex]->AddAuxVar(valSensitivity * (deltaT / totalT));
      }
    }
    surfaceFile.close();
  }

  delete[] point2Vertex;
  delete[] pointInDomain;
}

void CPhysicalGeometry::SetSensitivity(CConfig* config) {
  ifstream restartFile;
  string filename = config->GetSolutionAdjFileName();

  su2double aoASens;
  unsigned short nTimeIter;
  unsigned long index;
  string::size_type position;
  int counter = 0;

  sensitivity.resize(nPoint, nDim) = su2double(0.0);

  if (config->GetTimeDomain()) {
    nTimeIter = config->GetnTimeIter();
  } else {
    nTimeIter = 1;
  }

  if (rank == MASTER_NODE) cout << "Reading in sensitivity at iteration " << nTimeIter - 1 << "." << endl;

  /*--- Read all lines in the restart file ---*/
  long iPointLocal;
  unsigned long iPointGlobal = 0;
  string textLine;

  iPointGlobal = 0;

  filename = config->GetSolutionAdjFileName();

  filename = config->GetObjFuncExtension(filename);

  if (config->GetReadBinaryRestart()) {
    filename = config->GetFilename(filename, ".dat", nTimeIter - 1);

    char strBuf[CGNS_STRING_SIZE], fname[100];
    unsigned short iVar;
    strcpy(fname, filename.c_str());
    int nRestartVars = SU2_RESTART_HEADER_SIZE, nFields;
    int* restartVars = new int[SU2_RESTART_HEADER_SIZE];
    passivedouble* restartData = nullptr;
    int restartIter = 0;
    passivedouble restartMetaPassive[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    su2double restartMeta[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

#ifndef HAVE_MPI

    /*--- Serial binary input. ---*/

    FILE* fhw;
    fhw = fopen(fname, "rb");
    size_t ret;

    /*--- Error check for opening the file. ---*/

    if (!fhw) {
      SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);
    }

    /*--- First, read the number of variables and points. ---*/

    ret = fread(restartVars, sizeof(int), nRestartVars, fhw);
    if (ret != static_cast<unsigned long>(nRestartVars)) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (restartVars[0] != SU2_RESTART_MAGIC_NUMBER) {
      SU2_MPI::Error(string("File ") + string(fname) + string(" is not a binary SU2 restart file.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    }

    /*--- Store the number of fields for simplicity. The file may have been written by
     a build of different precision, in which case the data needs to be converted. ---*/

    nFields = restartVars[1];
    const int scalarSize = GetSU2BinaryScalarSize(restartVars[SU2_RESTART_PRECISION_IDX]);

    /*--- Read the variable names from the file. Note that we are adopting a
     fixed length of 33 for the string length to match with CGNS. This is
     needed for when we read the strings later. We pad the beginning of the
     variable string vector with the Point_ID tag that wasn't written. ---*/

    config->fields.push_back("Point_ID");
    for (iVar = 0; iVar < nFields; iVar++) {
      ret = fread(strBuf, sizeof(char), CGNS_STRING_SIZE, fhw);
      if (ret != static_cast<unsigned long>(CGNS_STRING_SIZE)) {
        SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
      }
      config->fields.push_back(strBuf);
    }

    /*--- For now, create a temp 1D buffer to read the data from file. ---*/

    restartData = new passivedouble[nFields * GetnPointDomain()];

    /*--- Read in the data for the restart at all local points. ---*/

    const unsigned long nScalars = static_cast<unsigned long>(nFields) * GetnPointDomain();

    if (scalarSize == static_cast<int>(sizeof(passivedouble))) {
      ret = fread(restartData, scalarSize, nScalars, fhw);
    } else {
      vector<char> buffer(nScalars * scalarSize);
      ret = fread(buffer.data(), scalarSize, nScalars, fhw);
      SU2BinaryDataToPassive(buffer.data(), scalarSize, nScalars, restartData);
    }
    if (ret != nScalars) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }

    /*--- Grab the metadata trailer, which only old files have. Without it the iteration
     number and the metadata keep the zeros they were initialized with. ---*/

    const int nMeta =
        GetSU2BinaryMetadataSize(restartVars[SU2_RESTART_PRECISION_IDX], restartVars[SU2_RESTART_METADATA_IDX]);
    if (nMeta > 0) {
      /*--- Compute (negative) displacements and jump to the trailer. ---*/

      ret = sizeof(int) + nMeta * scalarSize;
      fseek(fhw, -ret, SEEK_END);

      /*--- Read the external iteration. ---*/

      ret = fread(&restartIter, sizeof(int), 1, fhw);
      if (ret != 1) {
        SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
      }

      /*--- Read the metadata. ---*/

      double metaBuf[SU2_RESTART_MAX_METADATA]; /*--- Correctly aligned for either precision. ---*/
      ret = fread(metaBuf, scalarSize, nMeta, fhw);
      if (ret != static_cast<unsigned long>(nMeta)) {
        SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
      }
      SU2BinaryDataToPassive(metaBuf, scalarSize, nMeta, restartMetaPassive);
    }

    /*--- Close the file. ---*/

    fclose(fhw);

#else

    /*--- Parallel binary input using MPI I/O. ---*/

    MPI_File fhw;
    SU2_MPI::Status status;
    MPI_Datatype etype, filetype;
    MPI_Offset disp;
    unsigned long iPointGlobal, iChar;
    string fieldBuf;

    int ierr;

    /*--- All ranks open the file using MPI. ---*/

    ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

    /*--- Error check opening the file. ---*/

    if (ierr) {
      SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);
    }

    /*--- First, read the number of variables and points (i.e., cols and rows),
     which we will need in order to read the file later. Also, read the
     variable string names here. Only the master rank reads the header. ---*/

    if (rank == MASTER_NODE) MPI_File_read(fhw, restartVars, nRestartVars, MPI_INT, MPI_STATUS_IGNORE);

    /*--- Broadcast the number of variables to all procs and store clearly. ---*/

    SU2_MPI::Bcast(restartVars, nRestartVars, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (restartVars[0] != SU2_RESTART_MAGIC_NUMBER) {
      SU2_MPI::Error(string("File ") + string(fname) + string(" is not a binary SU2 restart file.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    }

    /*--- Store the number of fields for simplicity. The file may have been written by
     a build of different precision, in which case the data needs to be converted. ---*/

    nFields = restartVars[1];
    const int scalarSize = GetSU2BinaryScalarSize(restartVars[SU2_RESTART_PRECISION_IDX]);

    /*--- Read the variable names from the file. Note that we are adopting a
     fixed length of 33 for the string length to match with CGNS. This is
     needed for when we read the strings later. ---*/

    char* mpiStrBuf = new char[nFields * CGNS_STRING_SIZE];
    if (rank == MASTER_NODE) {
      disp = nRestartVars * sizeof(int);
      MPI_File_read_at(fhw, disp, mpiStrBuf, nFields * CGNS_STRING_SIZE, MPI_CHAR, MPI_STATUS_IGNORE);
    }

    /*--- Broadcast the string names of the variables. ---*/

    SU2_MPI::Bcast(mpiStrBuf, nFields * CGNS_STRING_SIZE, MPI_CHAR, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Now parse the string names and load into the config class in case
     we need them for writing visualization files (SU2_SOL). ---*/

    config->fields.emplace_back("Point_ID");
    for (iVar = 0; iVar < nFields; iVar++) {
      index = iVar * CGNS_STRING_SIZE;
      for (iChar = 0; iChar < static_cast<unsigned long>(CGNS_STRING_SIZE); iChar++) {
        strBuf[iChar] = mpiStrBuf[index + iChar];
      }
      fieldBuf.append(strBuf);
      config->fields.emplace_back(fieldBuf.c_str());
      fieldBuf.clear();
    }

    /*--- Free string buffer memory. ---*/

    delete[] mpiStrBuf;

    /*--- The data portion of the file holds scalars of the precision recorded in the
     header, which is not necessarily that of this build. Describe them as opaque
     blocks of bytes so that the file views do not depend on the build precision. ---*/

    MPI_Type_contiguous(scalarSize, MPI_BYTE, &etype);
    MPI_Type_commit(&etype);

    /*--- We need to ignore the 4 ints describing the nVar_Restart and nPoints,
     along with the string names of the variables. ---*/

    disp = nRestartVars * sizeof(int) + CGNS_STRING_SIZE * nFields * sizeof(char);

    /*--- Define a derived datatype for this rank's set of non-contiguous data
     that will be placed in the restart. Here, we are collecting each one of the
     points which are distributed throughout the file in blocks of nVar_Restart data. ---*/

    int* blocklen = new int[GetnPointDomain()];
    auto* displace = new MPI_Aint[GetnPointDomain()];

    counter = 0;
    for (iPointGlobal = 0; iPointGlobal < GetGlobalNPointDomain(); iPointGlobal++) {
      if (GetGlobalToLocalPoint(iPointGlobal) > -1) {
        blocklen[counter] = nFields;
        displace[counter] = iPointGlobal * nFields * scalarSize;
        counter++;
      }
    }
    MPI_Type_create_hindexed(GetnPointDomain(), blocklen, displace, etype, &filetype);
    MPI_Type_commit(&filetype);

    /*--- Set the view for the MPI file write, i.e., describe the location in
     the file that this rank "sees" for writing its piece of the restart file. ---*/

    MPI_File_set_view(fhw, disp, etype, filetype, (char*)"native", MPI_INFO_NULL);

    /*--- For now, create a temp 1D buffer to read the data from file. ---*/

    restartData = new passivedouble[nFields * GetnPointDomain()];

    /*--- Collective call for all ranks to read from their view simultaneously,
     converting the data if the file precision does not match this build. ---*/

    const unsigned long nScalars = static_cast<unsigned long>(nFields) * GetnPointDomain();

    if (scalarSize == static_cast<int>(sizeof(passivedouble))) {
      MPI_File_read_all(fhw, restartData, nScalars, etype, &status);
    } else {
      vector<char> buffer(nScalars * scalarSize);
      MPI_File_read_all(fhw, buffer.data(), nScalars, etype, &status);
      SU2BinaryDataToPassive(buffer.data(), scalarSize, nScalars, restartData);
    }

    /*--- Free the derived datatypes. ---*/

    MPI_Type_free(&filetype);
    MPI_Type_free(&etype);

    /*--- Reset the file view before writing the metadata. ---*/

    MPI_File_set_view(fhw, 0, MPI_BYTE, MPI_BYTE, (char*)"native", MPI_INFO_NULL);

    /*--- Access the metadata trailer, which only old files have. Without it the iteration
     number and the metadata keep the zeros they were initialized with. ---*/

    const int nMeta =
        GetSU2BinaryMetadataSize(restartVars[SU2_RESTART_PRECISION_IDX], restartVars[SU2_RESTART_METADATA_IDX]);
    if (nMeta > 0 && rank == MASTER_NODE) {
      /*--- External iteration. ---*/
      disp = (nRestartVars * sizeof(int) + nFields * CGNS_STRING_SIZE * sizeof(char) +
              static_cast<unsigned long>(nFields) * restartVars[2] * scalarSize);
      MPI_File_read_at(fhw, disp, &restartIter, 1, MPI_INT, MPI_STATUS_IGNORE);

      /*--- Additional doubles for AoA, AoS, etc. ---*/

      disp += sizeof(int);
      double metaBuf[SU2_RESTART_MAX_METADATA]; /*--- Correctly aligned for either precision. ---*/
      MPI_File_read_at(fhw, disp, metaBuf, nMeta * scalarSize, MPI_BYTE, MPI_STATUS_IGNORE);
      SU2BinaryDataToPassive(metaBuf, scalarSize, nMeta, restartMetaPassive);
    }

    /*--- Communicate metadata. ---*/

    SU2_MPI::Bcast(&restartIter, 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Copy to a su2double structure (because of the SU2_MPI::Bcast
              doesn't work with passive data)---*/

    for (unsigned short iVar = 0; iVar < 8; iVar++) restartMeta[iVar] = restartMetaPassive[iVar];

    SU2_MPI::Bcast(restartMeta, 8, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());

    /*--- All ranks close the file after writing. ---*/

    MPI_File_close(&fhw);

    delete[] blocklen;
    delete[] displace;

#endif

    auto itx = std::find(config->fields.begin(), config->fields.end(), "Sensitivity_x");
    auto ity = std::find(config->fields.begin(), config->fields.end(), "Sensitivity_y");
    auto itz = std::find(config->fields.begin(), config->fields.end(), "Sensitivity_z");

    if (itx == config->fields.end()) {
      SU2_MPI::Error("Sensitivity x not found in file.", CURRENT_FUNCTION);
    }
    if (ity == config->fields.end()) {
      SU2_MPI::Error("Sensitivity y not found in file.", CURRENT_FUNCTION);
    }
    if (nDim == 3) {
      if (itz == config->fields.end()) {
        SU2_MPI::Error("Sensitivity z not found in file.", CURRENT_FUNCTION);
      }
    }

    unsigned short sensXIdx = std::distance(config->fields.begin(), itx);
    unsigned short sensYIdx = std::distance(config->fields.begin(), ity);
    unsigned short sensZIdx = 0;
    if (nDim == 3) sensZIdx = std::distance(config->fields.begin(), itz);

    /*--- Load the data from the binary restart. ---*/

    counter = 0;
    for (iPointGlobal = 0; iPointGlobal < GetGlobalNPointDomain(); iPointGlobal++) {
      /*--- Retrieve local index. If this node from the restart file lives
       on the current processor, we will load and instantiate the vars. ---*/

      iPointLocal = GetGlobalToLocalPoint(iPointGlobal);

      if (iPointLocal > -1) {
        /*--- We need to store this point's data, so jump to the correct
         offset in the buffer of data from the restart file and load it. ---*/

        index = counter * nFields + sensXIdx - 1;
        sensitivity(iPointLocal, 0) = restartData[index];
        index = counter * nFields + sensYIdx - 1;
        sensitivity(iPointLocal, 1) = restartData[index];

        if (nDim == 3) {
          index = counter * nFields + sensZIdx - 1;
          sensitivity(iPointLocal, 2) = restartData[index];
        }
        /*--- Increment the overall counter for how many points have been loaded. ---*/
        counter++;
      }
    }

    /*--- Lastly, load the AoA sensitivity from the binary metadata. ---*/

    config->SetAoASens(restartMeta[4]);

  } else {
    filename = config->GetFilename(filename, ".csv", nTimeIter - 1);

    /*--- First, check that this is not a binary restart file. ---*/

    char fname[100];
    strcpy(fname, filename.c_str());
    int magicNumber;

#ifndef HAVE_MPI

    /*--- Serial binary input. ---*/

    FILE* fhw;
    fhw = fopen(fname, "rb");
    size_t ret;

    /*--- Error check for opening the file. ---*/

    if (!fhw) {
      SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);
    }

    /*--- Attempt to read the first int, which should be our magic number. ---*/

    ret = fread(&magicNumber, sizeof(int), 1, fhw);
    if (ret != 1) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (magicNumber == SU2_RESTART_MAGIC_NUMBER) {
      SU2_MPI::Error(string("File ") + string(fname) + string(" is a binary SU2 restart file, expected ASCII.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    }

    fclose(fhw);

#else

    /*--- Parallel binary input using MPI I/O. ---*/

    MPI_File fhw;
    int ierr;

    /*--- All ranks open the file using MPI. ---*/

    ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

    /*--- Error check opening the file. ---*/

    if (ierr) {
      SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);
    }

    /*--- Have the master attempt to read the magic number. ---*/

    if (rank == MASTER_NODE) MPI_File_read(fhw, &magicNumber, 1, MPI_INT, MPI_STATUS_IGNORE);

    /*--- Broadcast the number of variables to all procs and store clearly. ---*/

    SU2_MPI::Bcast(&magicNumber, 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (magicNumber == SU2_RESTART_MAGIC_NUMBER) {
      SU2_MPI::Error(string("File ") + string(fname) + string(" is a binary SU2 restart file, expected ASCII.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    }

    MPI_File_close(&fhw);

#endif

    restartFile.open(filename.data(), ios::in);
    if (restartFile.fail()) {
      SU2_MPI::Error(string("There is no adjoint restart file ") + filename, CURRENT_FUNCTION);
    }

    /*--- The first line is the header ---*/

    getline(restartFile, textLine);

    vector<string> fields = PrintingToolbox::Split(textLine, ',');

    for (unsigned short iField = 0; iField < fields.size(); iField++) {
      PrintingToolbox::Trim(fields[iField]);
    }

    auto itx = std::find(fields.begin(), fields.end(), "\"Sensitivity_x\"");
    auto ity = std::find(fields.begin(), fields.end(), "\"Sensitivity_y\"");
    auto itz = std::find(fields.begin(), fields.end(), "\"Sensitivity_z\"");

    if (itx == fields.end()) {
      SU2_MPI::Error("Sensitivity x not found in file.", CURRENT_FUNCTION);
    }
    if (ity == fields.end()) {
      SU2_MPI::Error("Sensitivity y not found in file.", CURRENT_FUNCTION);
    }
    if (nDim == 3) {
      if (itz == fields.end()) {
        SU2_MPI::Error("Sensitivity z not found in file.", CURRENT_FUNCTION);
      }
    }

    unsigned short sensXIdx = std::distance(fields.begin(), itx);
    unsigned short sensYIdx = std::distance(fields.begin(), ity);
    unsigned short sensZIdx = 0;
    if (nDim == 3) sensZIdx = std::distance(fields.begin(), itz);

    for (iPointGlobal = 0; iPointGlobal < GetGlobalNPointDomain(); iPointGlobal++) {
      getline(restartFile, textLine);

      vector<string> pointLine = PrintingToolbox::Split(textLine, ',');

      /*--- Retrieve local index. If this node from the restart file lives
       on the current processor, we will load and instantiate the vars. ---*/

      iPointLocal = GetGlobalToLocalPoint(iPointGlobal);

      if (iPointLocal > -1) {
        sensitivity(iPointLocal, 0) = PrintingToolbox::stod(pointLine[sensXIdx]);
        sensitivity(iPointLocal, 1) = PrintingToolbox::stod(pointLine[sensYIdx]);
        if (nDim == 3) sensitivity(iPointLocal, 2) = PrintingToolbox::stod(pointLine[sensZIdx]);
      }
    }

    /*--- Read AoA sensitivity ---*/

    while (getline(restartFile, textLine)) {
      position = textLine.find("SENS_AOA=", 0);
      if (position != string::npos) {
        textLine.erase(0, 9);
        aoASens = atof(textLine.c_str());
        config->SetAoASens(aoASens);
      }
    }

    restartFile.close();
  }
}

void CPhysicalGeometry::ReadUnorderedSensitivity(CConfig* config) {
  /*--- This routine makes SU2_DOT more interoperable with other
   packages so that folks can customize their workflows. For example, one
   may want to compute flow and adjoint with package A, deform the mesh
   and project the sensitivities with SU2, and control the actual shape
   parameterization with package C. This routine allows SU2_DOT to read
   in an additional format for volume sensitivities that looks like:

    x0, y0, z0, dj/dx, dj/dy, dj/dz
    x1, y1, z1, dj/dx, dj/dy, dj/dz
    ...
    xN, yN, zN, dj/dx, dj/dy, dj/dz

   with N being the number of grid points. This is a format already used
   in other packages. Note that the nodes can be in any order in the file. ---*/

  unsigned short iDim;
  unsigned long iPoint, pointID;
  unsigned long unmatched = 0, iPointFound = 0, iPointExt = 0;

  su2double coorExternal[3] = {0.0, 0.0, 0.0}, sensExternal[3] = {0.0, 0.0, 0.0};
  su2double dist;
  int rankID;

  string filename, textLine;
  ifstream externalFile;
  ofstream sensFile;

  if (rank == MASTER_NODE) cout << "Parsing unordered ASCII volume sensitivity file." << endl;

  /*--- Allocate space for the sensitivity and initialize. ---*/

  sensitivity.resize(nPoint, nDim) = su2double(0.0);

  /*--- Get the filename for the unordered ASCII sensitivity file input. ---*/

  filename = config->GetDVUnorderedSensFilename();
  externalFile.open(filename.data(), ios::in);
  if (externalFile.fail()) {
    SU2_MPI::Error(string("There is no unordered ASCII sensitivity file ") + filename, CURRENT_FUNCTION);
  }

  /*--- Allocate the vectors to hold boundary node coordinates
   and its local ID. ---*/

  vector<su2double> coords(nDim * nPointDomain);
  vector<unsigned long> pointIDs(nPointDomain);

  /*--- Retrieve and store the coordinates of owned interior nodes
   and their local point IDs. ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    pointIDs[iPoint] = iPoint;
    for (iDim = 0; iDim < nDim; iDim++) coords[iPoint * nDim + iDim] = nodes->GetCoord(iPoint, iDim);
  }

  /*--- Build the ADT of all interior nodes. ---*/

  CADTPointsOnlyClass vertexADT(nDim, nPointDomain, coords.data(), pointIDs.data(), true);

  /*--- Loop over all interior mesh nodes owned by this rank and find the
   matching point with minimum distance. Once we have the match, store the
   sensitivities from the file for that node. ---*/

  if (vertexADT.IsEmpty()) {
    SU2_MPI::Error("No external points given to ADT.", CURRENT_FUNCTION);

  } else {
    /*--- Read the input sensitivity file and locate the point matches
     using the ADT search, on a line-by-line basis. ---*/

    iPointFound = 0;
    iPointExt = 0;
    while (getline(externalFile, textLine)) {
      /*--- First, check that the line has 6 entries, otherwise throw out. ---*/

      istringstream pointLine(textLine);
      vector<string> tokens((istream_iterator<string>(pointLine)), istream_iterator<string>());

      if (tokens.size() == 6) {
        istringstream pointLine(textLine);

        /*--- Get the coordinates and sensitivity for this line. ---*/

        for (iDim = 0; iDim < nDim; iDim++) pointLine >> coorExternal[iDim];
        for (iDim = 0; iDim < nDim; iDim++) pointLine >> sensExternal[iDim];

        /*--- Locate the nearest node to this external point. If it is on
         our rank, then store the sensitivity value. ---*/

        vertexADT.DetermineNearestNode(&coorExternal[0], dist, pointID, rankID);

        if (rankID == rank) {
          /*--- Store the sensitivities at the matched local node. ---*/

          for (iDim = 0; iDim < nDim; iDim++) sensitivity(pointID, iDim) = sensExternal[iDim];

          /*--- Keep track of how many points we match. ---*/

          iPointFound++;

          /*--- Keep track of points with poor matches for reporting. ---*/

          if (dist > 1e-10) unmatched++;
        }

        /*--- Increment counter for total points in the external file. ---*/

        iPointExt++;
      }
    }

    /*--- Close the external file. ---*/

    externalFile.close();

    /*--- We have not received all nodes in the input file. Throw an error. ---*/

    if ((iPointExt < GetGlobalNPointDomain()) && (rank == MASTER_NODE)) {
      sensFile.open(config->GetDVUnorderedSensFilename().data(), ios::out);
      sensFile.close();
      SU2_MPI::Error("Not enough points in the input sensitivity file.", CURRENT_FUNCTION);
    }

    /*--- Check for points with a poor match and report the count. ---*/

    unsigned long myUnmatched = unmatched;
    unmatched = 0;
    SU2_MPI::Allreduce(&myUnmatched, &unmatched, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
    if ((unmatched > 0) && (rank == MASTER_NODE)) {
      cout << " Warning: there are " << unmatched;
      cout << " points with a match distance > 1e-10." << endl;
    }
  }
}

su2double CPhysicalGeometry::ComputeMaxThickness(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                                 vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                                 vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, jVertex, trailingPoint, leadingPoint;
  su2double normal[3], tangent[3], biNormal[3], auxXCoord, auxYCoord, auxZCoord, zp1, zpn,
      maxThicknessValue = 0, thickness, length, xcoordTrailing, ycoordTrailing, zcoordTrailing, valCos, valSin, xValue,
      zValue, maxDistance, distance, aoA;
  vector<su2double> xcoord, ycoord, zcoord, xcoordNormal, ycoordNormal, zcoordNormal, xcoordAirfoil2, ycoordAirfoil2,
      zcoordAirfoil2;

  /*--- Find the leading and trailing edges and compute the angle of attack ---*/

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0) +
                    pow(ycoordAirfoil[iVertex] - ycoordAirfoil[trailingPoint], 2.0) +
                    pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));

    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  aoA = atan((zcoordAirfoil[leadingPoint] - zcoordAirfoil[trailingPoint]) /
             (xcoordAirfoil[trailingPoint] - xcoordAirfoil[leadingPoint])) *
        180 / PI_NUMBER;

  /*--- Translate to the origin ---*/

  xcoordTrailing = xcoordAirfoil[0];
  ycoordTrailing = ycoordAirfoil[0];
  zcoordTrailing = zcoordAirfoil[0];

  for (iVertex = 0; iVertex < xcoordAirfoil.size(); iVertex++) {
    xcoordAirfoil2.emplace_back(xcoordAirfoil[iVertex] - xcoordTrailing);
    ycoordAirfoil2.emplace_back(ycoordAirfoil[iVertex] - ycoordTrailing);
    zcoordAirfoil2.emplace_back(zcoordAirfoil[iVertex] - zcoordTrailing);
  }

  /*--- Rotate the airfoil ---*/

  valCos = cos(aoA * PI_NUMBER / 180.0);
  valSin = sin(aoA * PI_NUMBER / 180.0);

  for (iVertex = 0; iVertex < xcoordAirfoil.size(); iVertex++) {
    xValue = xcoordAirfoil2[iVertex];
    zValue = zcoordAirfoil2[iVertex];
    xcoordAirfoil2[iVertex] = xValue * valCos - zValue * valSin;
    zcoordAirfoil2[iVertex] = zValue * valCos + xValue * valSin;
  }

  /*--- Identify upper and lower side, and store the value of the normal --*/

  for (iVertex = 1; iVertex < xcoordAirfoil2.size(); iVertex++) {
    tangent[0] = xcoordAirfoil2[iVertex] - xcoordAirfoil2[iVertex - 1];
    tangent[1] = ycoordAirfoil2[iVertex] - ycoordAirfoil2[iVertex - 1];
    tangent[2] = zcoordAirfoil2[iVertex] - zcoordAirfoil2[iVertex - 1];
    length = sqrt(pow(tangent[0], 2.0) + pow(tangent[1], 2.0) + pow(tangent[2], 2.0));

    tangent[0] /= length;
    tangent[1] /= length;
    tangent[2] /= length;

    biNormal[0] = planeNormal[0];
    biNormal[1] = planeNormal[1];
    biNormal[2] = planeNormal[2];
    length = sqrt(pow(biNormal[0], 2.0) + pow(biNormal[1], 2.0) + pow(biNormal[2], 2.0));
    biNormal[0] /= length;
    biNormal[1] /= length;
    biNormal[2] /= length;

    normal[0] = tangent[1] * biNormal[2] - tangent[2] * biNormal[1];
    normal[1] = tangent[2] * biNormal[0] - tangent[0] * biNormal[2];
    normal[2] = tangent[0] * biNormal[1] - tangent[1] * biNormal[0];

    xcoordNormal.push_back(normal[0]);
    ycoordNormal.push_back(normal[1]);
    zcoordNormal.push_back(normal[2]);

    unsigned short index = 2;

    /*--- Removing the trailing edge from list of points that we are going to use in the interpolation,
      to be sure that a blunt trailing edge do not affect the interpolation ---*/

    if ((normal[index] >= 0.0) && (fabs(xcoordAirfoil2[iVertex]) > maxDistance * 0.01)) {
      xcoord.push_back(xcoordAirfoil2[iVertex]);
      ycoord.push_back(ycoordAirfoil2[iVertex]);
      zcoord.push_back(zcoordAirfoil2[iVertex]);
    }
  }

  /*--- Order the arrays using the X component ---*/

  for (iVertex = 0; iVertex < xcoord.size(); iVertex++) {
    for (jVertex = 0; jVertex < xcoord.size() - 1 - iVertex; jVertex++) {
      if (xcoord[jVertex] > xcoord[jVertex + 1]) {
        auxXCoord = xcoord[jVertex];
        xcoord[jVertex] = xcoord[jVertex + 1];
        xcoord[jVertex + 1] = auxXCoord;
        auxYCoord = ycoord[jVertex];
        ycoord[jVertex] = ycoord[jVertex + 1];
        ycoord[jVertex + 1] = auxYCoord;
        auxZCoord = zcoord[jVertex];
        zcoord[jVertex] = zcoord[jVertex + 1];
        zcoord[jVertex + 1] = auxZCoord;
      }
    }
  }

  const auto n = xcoord.size();
  if (n > 1) {
    zp1 = (zcoord[1] - zcoord[0]) / (xcoord[1] - xcoord[0]);
    zpn = (zcoord[n - 1] - zcoord[n - 2]) / (xcoord[n - 1] - xcoord[n - 2]);

    CCubicSpline spline(xcoord, zcoord, CCubicSpline::FIRST, zp1, CCubicSpline::FIRST, zpn);

    /*--- Compute the thickness (we add a fabs because we can not guarantee the
     right sorting of the points and the upper and/or lower part of the airfoil is not well defined) ---*/

    maxThicknessValue = 0.0;
    for (iVertex = 0; iVertex < xcoordAirfoil2.size(); iVertex++) {
      if (zcoordNormal[iVertex] < 0.0) {
        thickness = fabs(zcoordAirfoil2[iVertex] - spline(xcoordAirfoil2[iVertex]));
        if (thickness > maxThicknessValue) {
          maxThicknessValue = thickness;
        }
      }
    }
  } else {
    maxThicknessValue = 0.0;
  }

  return maxThicknessValue;
}

su2double CPhysicalGeometry::ComputeDihedral(su2double* leadingEdgeIm1, su2double* trailingEdgeIm1,
                                             su2double* leadingEdgeI, su2double* trailingEdgeI) {
  // su2double Dihedral_Leading = atan((leadingEdgeI[2] - leadingEdgeIm1[2]) / (leadingEdgeI[1] -
  // leadingEdgeIm1[1]))*180/PI_NUMBER;
  su2double dihedralTrailing =
      atan((trailingEdgeI[2] - trailingEdgeIm1[2]) / (trailingEdgeI[1] - trailingEdgeIm1[1])) * 180 / PI_NUMBER;

  // su2double Dihedral = 0.5*(Dihedral_Leading + dihedralTrailing);

  return dihedralTrailing;
}

su2double CPhysicalGeometry::ComputeCurvature(su2double* leadingEdgeIm1, su2double* trailingEdgeIm1,
                                              su2double* leadingEdgeI, su2double* trailingEdgeI,
                                              su2double* leadingEdgeIp1, su2double* trailingEdgeIp1) {
  su2double a[2], b[2], c[2], bc[2], ab[2], ac[2], bcMod, abMod, acMod, abCrossAc;

  // a[0] = leadingEdgeIm1[1];     a[1] = leadingEdgeIm1[2];
  // b[0] = leadingEdgeI[1];           b[1] = leadingEdgeI[2];
  // c[0] = leadingEdgeIp1[1];      c[1] = leadingEdgeIp1[2];

  // bc[0] = c[0] - b[0]; bc[1] = c[1] - b[1];
  // ab[0] = b[0] - a[0]; ab[1] = b[1] - a[1];
  // ac[0] = c[0] - a[0]; ac[1] = c[1] - a[1];
  // bcMod = sqrt(bc[0]*bc[0] + bc[1]*bc[1] );
  // abMod = sqrt(ab[0]*ab[0] + ab[1]*ab[1] );
  // acMod = sqrt(ac[0]*ac[0] + ac[1]*ac[1] );
  // abCrossAc = ab[0]* ac[1] - ab[1]* ac[0];

  // su2double Curvature_Leading = fabs(1.0/(0.5*bcMod*abMod*acMod/abCrossAc));

  a[0] = trailingEdgeIm1[1];
  a[1] = trailingEdgeIm1[2];
  b[0] = trailingEdgeI[1];
  b[1] = trailingEdgeI[2];
  c[0] = trailingEdgeIp1[1];
  c[1] = trailingEdgeIp1[2];

  bc[0] = c[0] - b[0];
  bc[1] = c[1] - b[1];
  ab[0] = b[0] - a[0];
  ab[1] = b[1] - a[1];
  ac[0] = c[0] - a[0];
  ac[1] = c[1] - a[1];
  bcMod = sqrt(bc[0] * bc[0] + bc[1] * bc[1]);
  abMod = sqrt(ab[0] * ab[0] + ab[1] * ab[1]);
  acMod = sqrt(ac[0] * ac[0] + ac[1] * ac[1]);
  abCrossAc = ab[0] * ac[1] - ab[1] * ac[0];

  su2double curvatureTrailing = fabs(1.0 / (0.5 * bcMod * abMod * acMod / abCrossAc));

  // su2double Curvature = 0.5*(Curvature_Leading + curvatureTrailing);

  return curvatureTrailing;
}

su2double CPhysicalGeometry::ComputeTwist(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                          vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint, leadingPoint;
  su2double maxDistance, distance, twist = 0.0;

  /*--- Find the leading and trailing edges and compute the angle of attack ---*/

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0) +
                    pow(ycoordAirfoil[iVertex] - ycoordAirfoil[trailingPoint], 2.0) +
                    pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));

    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  twist = atan((zcoordAirfoil[leadingPoint] - zcoordAirfoil[trailingPoint]) /
               (xcoordAirfoil[trailingPoint] - xcoordAirfoil[leadingPoint])) *
          180 / PI_NUMBER;

  return twist;
}

void CPhysicalGeometry::ComputeWingLeadingTrailing(su2double* leadingEdge, su2double* trailingEdge, su2double* planeP0,
                                                   su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                                   vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint, leadingPoint;
  su2double maxDistance, distance;

  /*--- Find the leading and trailing edges and compute the angle of attack ---*/

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0) +
                    pow(ycoordAirfoil[iVertex] - ycoordAirfoil[trailingPoint], 2.0) +
                    pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));

    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  leadingEdge[0] = xcoordAirfoil[leadingPoint];
  leadingEdge[1] = ycoordAirfoil[leadingPoint];
  leadingEdge[2] = zcoordAirfoil[leadingPoint];

  trailingEdge[0] = xcoordAirfoil[trailingPoint];
  trailingEdge[1] = ycoordAirfoil[trailingPoint];
  trailingEdge[2] = zcoordAirfoil[trailingPoint];
}

void CPhysicalGeometry::ComputeFuselageLeadingTrailing(su2double* leadingEdge, su2double* trailingEdge,
                                                       su2double* planeP0, su2double* planeNormal,
                                                       vector<su2double>& xcoordAirfoil,
                                                       vector<su2double>& ycoordAirfoil,
                                                       vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint, leadingPoint;
  su2double maxDistance, distance;

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0));
    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  leadingEdge[0] = xcoordAirfoil[leadingPoint];
  leadingEdge[1] = ycoordAirfoil[leadingPoint];
  leadingEdge[2] = zcoordAirfoil[leadingPoint];

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < zcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));
    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  trailingEdge[0] = 0.5 * (xcoordAirfoil[trailingPoint] + xcoordAirfoil[leadingPoint]);
  trailingEdge[1] = 0.5 * (ycoordAirfoil[trailingPoint] + ycoordAirfoil[leadingPoint]);
  trailingEdge[2] = 0.5 * (zcoordAirfoil[trailingPoint] + zcoordAirfoil[leadingPoint]);
}

su2double CPhysicalGeometry::ComputeChord(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                          vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint;
  su2double maxDistance, distance, chord = 0.0;

  /*--- Find the leading and trailing edges and compute the angle of attack ---*/
  maxDistance = 0.0;
  trailingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0) +
                    pow(ycoordAirfoil[iVertex] - ycoordAirfoil[trailingPoint], 2.0) +
                    pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));

    if (maxDistance < distance) {
      maxDistance = distance;
    }
  }

  chord = maxDistance;

  return chord;
}

su2double CPhysicalGeometry::ComputeWidth(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                          vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint;
  su2double maxDistance, distance, width = 0.0;

  maxDistance = 0.0;
  trailingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = fabs(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint]);
    if (maxDistance < distance) {
      maxDistance = distance;
    }
  }

  width = maxDistance;
  return width;
}

su2double CPhysicalGeometry::ComputeWaterLineWidth(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                                   vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                                   vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint;
  su2double minDistance, distance, waterLineWidth = 0.0;
  su2double waterLine = config->GetGeoWaterlineLocation();

  minDistance = 1E10;
  waterLineWidth = 0;
  trailingPoint = 0;
  for (iVertex = 0; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = fabs(zcoordAirfoil[iVertex] - waterLine);
    if (distance < minDistance) {
      minDistance = distance;
      waterLineWidth = fabs(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint]);
    }
  }

  return waterLineWidth;
}

su2double CPhysicalGeometry::ComputeHeight(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                           vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint;
  su2double maxDistance, distance, height = 0.0;

  maxDistance = 0.0;
  trailingPoint = 0;
  for (iVertex = 1; iVertex < zcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));
    if (maxDistance < distance) {
      maxDistance = distance;
    }
  }

  height = maxDistance;

  return height;
}

su2double CPhysicalGeometry::ComputeLERadius(su2double* planeP0, su2double* planeNormal,
                                             vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                             vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex, trailingPoint, leadingPoint;
  su2double maxDistance, distance, leRadius = 0.0, x1, x2, x3, y1, y2, y3, ma, mb, xc, yc, radius;

  /*--- Find the leading and trailing edges and compute the radius of curvature ---*/

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0) +
                    pow(ycoordAirfoil[iVertex] - ycoordAirfoil[trailingPoint], 2.0) +
                    pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));

    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  x1 = xcoordAirfoil[leadingPoint - 3];
  y1 = zcoordAirfoil[leadingPoint - 3];

  x2 = xcoordAirfoil[leadingPoint];
  y2 = zcoordAirfoil[leadingPoint];

  x3 = xcoordAirfoil[leadingPoint + 3];
  y3 = zcoordAirfoil[leadingPoint + 3];

  if (x2 != x1)
    ma = (y2 - y1) / (x2 - x1);
  else
    ma = 0.0;
  if (x3 != x2)
    mb = (y3 - y2) / (x3 - x2);
  else
    mb = 0.0;

  if (mb != ma)
    xc = (ma * mb * (y1 - y3) + mb * (x1 + x2) - ma * (x2 + x3)) / (2.0 * (mb - ma));
  else
    xc = 0.0;
  if (ma != 0.0)
    yc = -(1.0 / ma) * (xc - 0.5 * (x1 + x2)) + 0.5 * (y1 + y2);
  else
    yc = 0.0;

  radius = sqrt((xc - x1) * (xc - x1) + (yc - y1) * (yc - y1));
  if (radius != 0.0)
    leRadius = 1.0 / radius;
  else
    leRadius = 0.0;

  return leRadius;
}

su2double CPhysicalGeometry::ComputeThickness(su2double* planeP0, su2double* planeNormal, su2double location,
                                              CConfig* config, vector<su2double>& xcoordAirfoil,
                                              vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil,
                                              su2double& zLoc) {
  unsigned long iVertex, jVertex, nUpper, nLower, trailingPoint, leadingPoint;
  su2double thicknessLocation, normal[3], tangent[3], biNormal[3], auxXCoord, auxYCoord, auxZCoord,
      thicknessValue = 0.0, length, xcoordTrailing, ycoordTrailing, zcoordTrailing, valCos, valSin, xValue, zValue, zp1,
      zpn, chord, maxDistance, distance, aoA;

  vector<su2double> xcoordUpper, ycoordUpper, zcoordUpper, xcoordLower, ycoordLower, zcoordLower, xcoordNormal,
      ycoordNormal, zcoordNormal, xcoordAirfoil2, ycoordAirfoil2, zcoordAirfoil2;

  su2double zcoordUp, zcoordDown, zLoc2, yLoc;

  /*--- Find the leading and trailing edges and compute the angle of attack ---*/

  maxDistance = 0.0;
  trailingPoint = 0;
  leadingPoint = 0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size(); iVertex++) {
    distance = sqrt(pow(xcoordAirfoil[iVertex] - xcoordAirfoil[trailingPoint], 2.0) +
                    pow(ycoordAirfoil[iVertex] - ycoordAirfoil[trailingPoint], 2.0) +
                    pow(zcoordAirfoil[iVertex] - zcoordAirfoil[trailingPoint], 2.0));

    if (maxDistance < distance) {
      maxDistance = distance;
      leadingPoint = iVertex;
    }
  }

  aoA = atan((zcoordAirfoil[leadingPoint] - zcoordAirfoil[trailingPoint]) /
             (xcoordAirfoil[trailingPoint] - xcoordAirfoil[leadingPoint])) *
        180 / PI_NUMBER;
  chord = maxDistance;

  /*--- Translate to the origin ---*/

  xcoordTrailing = xcoordAirfoil[0];
  ycoordTrailing = ycoordAirfoil[0];
  zcoordTrailing = zcoordAirfoil[0];

  for (iVertex = 0; iVertex < xcoordAirfoil.size(); iVertex++) {
    xcoordAirfoil2.emplace_back(xcoordAirfoil[iVertex] - xcoordTrailing);
    ycoordAirfoil2.emplace_back(ycoordAirfoil[iVertex] - ycoordTrailing);
    zcoordAirfoil2.emplace_back(zcoordAirfoil[iVertex] - zcoordTrailing);
  }

  /*--- Rotate the airfoil ---*/

  valCos = cos(aoA * PI_NUMBER / 180.0);
  valSin = sin(aoA * PI_NUMBER / 180.0);

  for (iVertex = 0; iVertex < xcoordAirfoil.size(); iVertex++) {
    xValue = xcoordAirfoil2[iVertex];
    zValue = zcoordAirfoil2[iVertex];

    xcoordAirfoil2[iVertex] = xValue * valCos - zValue * valSin;
    zcoordAirfoil2[iVertex] = zValue * valCos + xValue * valSin;
  }

  /*--- Identify upper and lower side, and store the value of the normal --*/

  for (iVertex = 1; iVertex < xcoordAirfoil2.size(); iVertex++) {
    tangent[0] = xcoordAirfoil2[iVertex] - xcoordAirfoil2[iVertex - 1];
    tangent[1] = ycoordAirfoil2[iVertex] - ycoordAirfoil2[iVertex - 1];
    tangent[2] = zcoordAirfoil2[iVertex] - zcoordAirfoil2[iVertex - 1];
    length = sqrt(pow(tangent[0], 2.0) + pow(tangent[1], 2.0) + pow(tangent[2], 2.0));
    tangent[0] /= length;
    tangent[1] /= length;
    tangent[2] /= length;

    biNormal[0] = planeNormal[0];
    biNormal[1] = planeNormal[1];
    biNormal[2] = planeNormal[2];
    length = sqrt(pow(biNormal[0], 2.0) + pow(biNormal[1], 2.0) + pow(biNormal[2], 2.0));
    biNormal[0] /= length;
    biNormal[1] /= length;
    biNormal[2] /= length;

    normal[0] = tangent[1] * biNormal[2] - tangent[2] * biNormal[1];
    normal[1] = tangent[2] * biNormal[0] - tangent[0] * biNormal[2];
    normal[2] = tangent[0] * biNormal[1] - tangent[1] * biNormal[0];

    xcoordNormal.push_back(normal[0]);
    ycoordNormal.push_back(normal[1]);
    zcoordNormal.push_back(normal[2]);

    unsigned short index = 2;

    if (normal[index] >= 0.0) {
      xcoordUpper.push_back(xcoordAirfoil2[iVertex]);
      ycoordUpper.push_back(ycoordAirfoil2[iVertex]);
      zcoordUpper.push_back(zcoordAirfoil2[iVertex]);
    } else {
      xcoordLower.push_back(xcoordAirfoil2[iVertex]);
      ycoordLower.push_back(ycoordAirfoil2[iVertex]);
      zcoordLower.push_back(zcoordAirfoil2[iVertex]);
    }
  }

  /*--- Order the arrays using the X component ---*/

  for (iVertex = 0; iVertex < xcoordUpper.size(); iVertex++) {
    for (jVertex = 0; jVertex < xcoordUpper.size() - 1 - iVertex; jVertex++) {
      if (xcoordUpper[jVertex] > xcoordUpper[jVertex + 1]) {
        auxXCoord = xcoordUpper[jVertex];
        xcoordUpper[jVertex] = xcoordUpper[jVertex + 1];
        xcoordUpper[jVertex + 1] = auxXCoord;
        auxYCoord = ycoordUpper[jVertex];
        ycoordUpper[jVertex] = ycoordUpper[jVertex + 1];
        ycoordUpper[jVertex + 1] = auxYCoord;
        auxZCoord = zcoordUpper[jVertex];
        zcoordUpper[jVertex] = zcoordUpper[jVertex + 1];
        zcoordUpper[jVertex + 1] = auxZCoord;
      }
    }
  }

  /*--- Order the arrays using the X component ---*/

  for (iVertex = 0; iVertex < xcoordLower.size(); iVertex++) {
    for (jVertex = 0; jVertex < xcoordLower.size() - 1 - iVertex; jVertex++) {
      if (xcoordLower[jVertex] > xcoordLower[jVertex + 1]) {
        auxXCoord = xcoordLower[jVertex];
        xcoordLower[jVertex] = xcoordLower[jVertex + 1];
        xcoordLower[jVertex + 1] = auxXCoord;
        auxYCoord = ycoordLower[jVertex];
        ycoordLower[jVertex] = ycoordLower[jVertex + 1];
        ycoordLower[jVertex + 1] = auxYCoord;
        auxZCoord = zcoordLower[jVertex];
        zcoordLower[jVertex] = zcoordLower[jVertex + 1];
        zcoordLower[jVertex + 1] = auxZCoord;
      }
    }
  }

  nUpper = xcoordUpper.size();
  nLower = xcoordLower.size();

  if ((nUpper > 1) && (nLower > 1)) {
    zp1 = (zcoordUpper[1] - zcoordUpper[0]) / (xcoordUpper[1] - xcoordUpper[0]);
    zpn = (zcoordUpper[nUpper - 1] - zcoordUpper[nUpper - 2]) / (xcoordUpper[nUpper - 1] - xcoordUpper[nUpper - 2]);

    CCubicSpline splineUpper(xcoordUpper, zcoordUpper, CCubicSpline::FIRST, zp1, CCubicSpline::FIRST, zpn);

    zp1 = (zcoordLower[1] - zcoordLower[0]) / (xcoordLower[1] - xcoordLower[0]);
    zpn = (zcoordLower[nLower - 1] - zcoordLower[nLower - 2]) / (xcoordLower[nLower - 1] - xcoordLower[nLower - 2]);

    CCubicSpline splineLower(xcoordLower, zcoordLower, CCubicSpline::FIRST, zp1, CCubicSpline::FIRST, zpn);

    thicknessLocation = -chord * (1.0 - location);

    zcoordUp = splineUpper(thicknessLocation);
    zcoordDown = splineLower(thicknessLocation);

    yLoc = thicknessLocation;
    zLoc2 = 0.5 * (zcoordUp + zcoordDown);

    zLoc = sin(-aoA * PI_NUMBER / 180.0) * yLoc + cos(-aoA * PI_NUMBER / 180.0) * zLoc2 + zcoordTrailing;

    /*--- Compute the thickness (we add a fabs because we can not guarantee the
     right sorting of the points and the upper and/or lower part of the airfoil is not well defined) ---*/

    thicknessValue = fabs(zcoordUp - zcoordDown);

  } else {
    thicknessValue = 0.0;
  }

  return thicknessValue;
}

su2double CPhysicalGeometry::ComputeArea(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                         vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                         vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex;
  su2double areaValue = 0.0;
  vector<su2double> xcoordUpper, ycoordUpper, zcoordUpper, xcoordLower, ycoordLower, zcoordLower, z2coord, xcoordNormal,
      ycoordNormal, zcoordNormal, xcoordAirfoil2, ycoordAirfoil2, zcoordAirfoil2;
  su2double deltaZ, deltaX, x, z;

  /*--- Use the Green theorem to evaluate the area (the points have been sortered),
   we assume that the airfoil is in the x-z plane  ---*/

  areaValue = 0.0;

  for (iVertex = 0; iVertex < xcoordAirfoil.size() - 1; iVertex++) {
    x = 0.5 * (xcoordAirfoil[iVertex] + xcoordAirfoil[iVertex + 1]);
    z = 0.5 * (zcoordAirfoil[iVertex] + zcoordAirfoil[iVertex + 1]);
    deltaX = xcoordAirfoil[iVertex + 1] - xcoordAirfoil[iVertex];
    deltaZ = zcoordAirfoil[iVertex + 1] - zcoordAirfoil[iVertex];
    areaValue += 0.5 * (x * deltaZ - z * deltaX);
  }

  x = 0.5 * (xcoordAirfoil[xcoordAirfoil.size() - 1] + xcoordAirfoil[0]);
  z = 0.5 * (zcoordAirfoil[xcoordAirfoil.size() - 1] + zcoordAirfoil[0]);
  deltaX = xcoordAirfoil[0] - xcoordAirfoil[xcoordAirfoil.size() - 1];
  deltaZ = zcoordAirfoil[0] - zcoordAirfoil[xcoordAirfoil.size() - 1];
  areaValue += 0.5 * (x * deltaZ - z * deltaX);

  areaValue = fabs(areaValue);

  return areaValue;
}

su2double CPhysicalGeometry::ComputeLength(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                           vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                           vector<su2double>& zcoordAirfoil) {
  unsigned long iVertex;
  su2double lengthValue = 0.0, lengthValue2 = 0.0;
  su2double deltaZ, deltaX;

  /*--- Not that in a symmetry plane configuration there is an extra edge that connects
   the two extremes, and we really don't know the curve orientation. We will evaluate
   both distance and picked the smallest one ---*/

  lengthValue = 0.0;
  for (iVertex = 0; iVertex < xcoordAirfoil.size() - 2; iVertex++) {
    deltaX = xcoordAirfoil[iVertex + 1] - xcoordAirfoil[iVertex];
    deltaZ = zcoordAirfoil[iVertex + 1] - zcoordAirfoil[iVertex];
    lengthValue += sqrt(deltaX * deltaX + deltaZ * deltaZ);
  }

  lengthValue2 = 0.0;
  for (iVertex = 1; iVertex < xcoordAirfoil.size() - 1; iVertex++) {
    deltaX = xcoordAirfoil[iVertex + 1] - xcoordAirfoil[iVertex];
    deltaZ = zcoordAirfoil[iVertex + 1] - zcoordAirfoil[iVertex];
    lengthValue2 += sqrt(deltaX * deltaX + deltaZ * deltaZ);
  }

  lengthValue = min(lengthValue, lengthValue2);

  return lengthValue;
}

void CPhysicalGeometry::ComputeWing(CConfig* config, bool originalSurface, su2double& wingVolume,
                                    su2double& wingMinMaxThickness, su2double& wingMaxMaxThickness,
                                    su2double& wingMinChord, su2double& wingMaxChord, su2double& wingMinLERadius,
                                    su2double& wingMaxLERadius, su2double& wingMinToC, su2double& wingMaxToC,
                                    su2double& wingObjFunMinToC, su2double& wingMaxTwist, su2double& wingMaxCurvature,
                                    su2double& wingMaxDihedral) {
  unsigned short iPlane, iDim, nPlane = 0;
  unsigned long iVertex;
  su2double minPlane, maxPlane, dPlane, *area, *maxThickness, *toC, *chord, *leRadius, *twist, *curvature, *dihedral,
      semiSpan;
  vector<su2double>*xcoordAirfoil, *ycoordAirfoil, *zcoordAirfoil, *variableAirfoil;
  ofstream wingFile, sectionFile;

  /*--- Make a large number of section cuts for approximating volume ---*/

  nPlane = config->GetnWingStations();
  semiSpan = config->GetSemiSpan();

  /*--- Allocate memory for the section cutting ---*/

  area = new su2double[nPlane];
  maxThickness = new su2double[nPlane];
  chord = new su2double[nPlane];
  leRadius = new su2double[nPlane];
  toC = new su2double[nPlane];
  twist = new su2double[nPlane];
  curvature = new su2double[nPlane];
  dihedral = new su2double[nPlane];

  auto** leadingEdge = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) leadingEdge[iPlane] = new su2double[nDim];

  auto** trailingEdge = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) trailingEdge[iPlane] = new su2double[nDim];

  auto** planeP0 = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) planeP0[iPlane] = new su2double[nDim];

  auto** planeNormal = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) planeNormal[iPlane] = new su2double[nDim];

  minPlane = config->GetStationsBounds(0);
  maxPlane = config->GetStationsBounds(1);
  dPlane = fabs((maxPlane - minPlane) / su2double(nPlane - 1));

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    planeNormal[iPlane][0] = 0.0;
    planeP0[iPlane][0] = 0.0;
    planeNormal[iPlane][1] = 0.0;
    planeP0[iPlane][1] = 0.0;
    planeNormal[iPlane][2] = 0.0;
    planeP0[iPlane][2] = 0.0;

    if (config->GetGeoDescription() == WING) {
      planeNormal[iPlane][1] = 1.0;
      planeP0[iPlane][1] = minPlane + iPlane * dPlane;
    }

    if (config->GetGeoDescription() == TWOD_AIRFOIL) {
      planeNormal[iPlane][2] = 1.0;
      planeP0[iPlane][2] = minPlane + iPlane * dPlane;
    }
  }

  /*--- Allocate some vectors for storing airfoil coordinates ---*/

  xcoordAirfoil = new vector<su2double>[nPlane];
  ycoordAirfoil = new vector<su2double>[nPlane];
  zcoordAirfoil = new vector<su2double>[nPlane];
  variableAirfoil = new vector<su2double>[nPlane];

  /*--- Create the section slices through the geometry ---*/

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    ComputeAirfoilSection(planeP0[iPlane], planeNormal[iPlane], -1E6, 1E6, -1E6, 1E6, -1E6, 1E6, nullptr,
                          xcoordAirfoil[iPlane], ycoordAirfoil[iPlane], zcoordAirfoil[iPlane], variableAirfoil[iPlane],
                          originalSurface, config);
  }

  /*--- Compute airfoil characteristic only in the master node ---*/

  if (rank == MASTER_NODE) {
    /*--- Write an output file---*/

    if (config->GetTabularFileFormat() == TabOutput::TAB_CSV) {
      wingFile.open("wing_description.csv", ios::out);
      if (config->GetSystemMeasurements() == US)
        wingFile << "\"yCoord/SemiSpan\",\"Area (in^2)\",\"Max. Thickness (in)\",\"Chord (in)\",\"Leading Edge Radius "
                    "(1/in)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Curvature (1/in)\",\"Dihedral "
                    "(deg)\",\"Leading Edge XLoc/SemiSpan\",\"Leading Edge ZLoc/SemiSpan\",\"Trailing Edge "
                    "XLoc/SemiSpan\",\"Trailing Edge ZLoc/SemiSpan\""
                 << endl;
      else
        wingFile << "\"yCoord/SemiSpan\",\"Area (m^2)\",\"Max. Thickness (m)\",\"Chord (m)\",\"Leading Edge Radius "
                    "(1/m)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Curvature (1/in)\",\"Dihedral "
                    "(deg)\",\"Leading Edge XLoc/SemiSpan\",\"Leading Edge ZLoc/SemiSpan\",\"Trailing Edge "
                    "XLoc/SemiSpan\",\"Trailing Edge ZLoc/SemiSpan\""
                 << endl;
    } else {
      wingFile.open("wing_description.dat", ios::out);
      wingFile << "TITLE = \"Wing description\"" << endl;
      if (config->GetSystemMeasurements() == US)
        wingFile << "VARIABLES = \"<greek>h</greek>\",\"Area (in<sup>2</sup>)\",\"Max. Thickness (in)\",\"Chord "
                    "(in)\",\"Leading Edge Radius (1/in)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Curvature "
                    "(1/in)\",\"Dihedral (deg)\",\"Leading Edge XLoc/SemiSpan\",\"Leading Edge "
                    "ZLoc/SemiSpan\",\"Trailing Edge XLoc/SemiSpan\",\"Trailing Edge ZLoc/SemiSpan\""
                 << endl;
      else
        wingFile << "VARIABLES = \"<greek>h</greek>\",\"Area (m<sup>2</sup>)\",\"Max. Thickness (m)\",\"Chord "
                    "(m)\",\"Leading Edge Radius (1/m)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Curvature "
                    "(1/m)\",\"Dihedral (deg)\",\"Leading Edge XLoc/SemiSpan\",\"Leading Edge "
                    "ZLoc/SemiSpan\",\"Trailing Edge XLoc/SemiSpan\",\"Trailing Edge ZLoc/SemiSpan\""
                 << endl;
      wingFile << "ZONE T= \"Baseline wing\"" << endl;
    }

    /*--- Evaluate  geometrical quatities that do not require any kind of filter, local to each point ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        leadingEdge[iPlane][iDim] = 0.0;
        trailingEdge[iPlane][iDim] = 0.0;
      }

      area[iPlane] = 0.0;
      maxThickness[iPlane] = 0.0;
      chord[iPlane] = 0.0;
      leRadius[iPlane] = 0.0;
      toC[iPlane] = 0.0;
      twist[iPlane] = 0.0;

      if (xcoordAirfoil[iPlane].size() > 1) {
        ComputeWingLeadingTrailing(leadingEdge[iPlane], trailingEdge[iPlane], planeP0[iPlane], planeNormal[iPlane],
                                   xcoordAirfoil[iPlane], ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        area[iPlane] = ComputeArea(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                   ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        maxThickness[iPlane] = ComputeMaxThickness(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                                   ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        chord[iPlane] = ComputeChord(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                                     zcoordAirfoil[iPlane]);

        twist[iPlane] = ComputeTwist(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                                     zcoordAirfoil[iPlane]);

        leRadius[iPlane] = ComputeLERadius(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                           ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        toC[iPlane] = maxThickness[iPlane] / chord[iPlane];
      }
    }

    /*--- Evaluate  geometrical quatities that have been computed using a filtered value (they depend on more than one
     * point) ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      curvature[iPlane] = 0.0;
      dihedral[iPlane] = 0.0;

      if (xcoordAirfoil[iPlane].size() > 1) {
        if ((iPlane == 0) || (iPlane == nPlane - 1))
          curvature[iPlane] = 0.0;
        else
          curvature[iPlane] = ComputeCurvature(leadingEdge[iPlane - 1], trailingEdge[iPlane - 1], leadingEdge[iPlane],
                                               trailingEdge[iPlane], leadingEdge[iPlane + 1], trailingEdge[iPlane + 1]);

        if (iPlane == 0)
          dihedral[iPlane] = 0.0;
        else
          dihedral[iPlane] = ComputeDihedral(leadingEdge[iPlane - 1], trailingEdge[iPlane - 1], leadingEdge[iPlane],
                                             trailingEdge[iPlane]);
      }
    }

    /*--- Set the curvature and dihedral angles at the extremes ---*/

    if (nPlane > 1) {
      if ((!xcoordAirfoil[0].empty()) && (!xcoordAirfoil[1].empty())) {
        curvature[0] = curvature[1];
        dihedral[0] = dihedral[1];
      }
      if ((!xcoordAirfoil[nPlane - 1].empty()) && (!xcoordAirfoil[nPlane - 2].empty())) {
        curvature[nPlane - 1] = curvature[nPlane - 2];
      }
    }

    /*--- Plot the geometrical quatities ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        if (config->GetTabularFileFormat() == TabOutput::TAB_CSV) {
          wingFile << ycoordAirfoil[iPlane][0] / semiSpan << ", " << area[iPlane] << ", " << maxThickness[iPlane]
                   << ", " << chord[iPlane] << ", " << leRadius[iPlane] << ", " << toC[iPlane] << ", " << twist[iPlane]
                   << ", " << curvature[iPlane] << ", " << dihedral[iPlane] << ", " << leadingEdge[iPlane][0] / semiSpan
                   << ", " << leadingEdge[iPlane][2] / semiSpan << ", " << trailingEdge[iPlane][0] / semiSpan << ", "
                   << trailingEdge[iPlane][2] / semiSpan << endl;
        } else {
          wingFile << ycoordAirfoil[iPlane][0] / semiSpan << " " << area[iPlane] << " " << maxThickness[iPlane] << " "
                   << chord[iPlane] << " " << leRadius[iPlane] << " " << toC[iPlane] << " " << twist[iPlane] << " "
                   << curvature[iPlane] << " " << dihedral[iPlane] << " " << leadingEdge[iPlane][0] / semiSpan << " "
                   << leadingEdge[iPlane][2] / semiSpan << " " << trailingEdge[iPlane][0] / semiSpan << " "
                   << trailingEdge[iPlane][2] / semiSpan << endl;
        }
      }
    }

    wingFile.close();

    sectionFile.open("wing_slices.dat", ios::out);

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (iPlane == 0) {
        sectionFile << "TITLE = \"Aircraft Slices\"" << endl;
        if (config->GetSystemMeasurements() == US)
          sectionFile << R"lit(VARIABLES = "x (in)", "y (in)", "z (in)", "x<sub>2D</sub>/c", "y<sub>2D</sub>/c")lit"
                      << endl;
        else
          sectionFile << R"lit(VARIABLES = "x (m)", "y (m)", "z (m)", "x<sub>2D</sub>/c", "y<sub>2D</sub>/c")lit"
                      << endl;
      }

      if (xcoordAirfoil[iPlane].size() > 1) {
        sectionFile << "ZONE T=\"<greek>h</greek> = " << ycoordAirfoil[iPlane][0] / semiSpan
                    << " \", I= " << xcoordAirfoil[iPlane].size() << ", F=POINT" << endl;

        for (iVertex = 0; iVertex < xcoordAirfoil[iPlane].size(); iVertex++) {
          /*--- Move to the origin  ---*/

          su2double xValue2 = xcoordAirfoil[iPlane][iVertex] - leadingEdge[iPlane][0];
          su2double zValue2 = zcoordAirfoil[iPlane][iVertex] - leadingEdge[iPlane][2];

          /*--- Rotate the airfoil and divide by the chord ---*/

          su2double valCos = cos(twist[iPlane] * PI_NUMBER / 180.0);
          su2double valSin = sin(twist[iPlane] * PI_NUMBER / 180.0);

          su2double xValue = (xValue2 * valCos - zValue2 * valSin) / chord[iPlane];
          su2double zValue = (zValue2 * valCos + xValue2 * valSin) / chord[iPlane];

          /*--- Write the file ---*/

          sectionFile << xcoordAirfoil[iPlane][iVertex] << " " << ycoordAirfoil[iPlane][iVertex] << " "
                      << zcoordAirfoil[iPlane][iVertex] << " " << xValue << " " << zValue << endl;
        }
      }
    }

    sectionFile.close();

    /*--- Compute the wing volume using a composite Simpson's rule ---*/

    wingVolume = 0.0;
    for (iPlane = 0; iPlane < nPlane - 2; iPlane += 2) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        wingVolume += (1.0 / 3.0) * dPlane * (area[iPlane] + 4.0 * area[iPlane + 1] + area[iPlane + 2]);
      }
    }

    /*--- Evaluate Max and Min quantities ---*/

    wingMaxMaxThickness = -1E6;
    wingMinMaxThickness = 1E6;
    wingMinChord = 1E6;
    wingMaxChord = -1E6;
    wingMinLERadius = 1E6;
    wingMaxLERadius = -1E6;
    wingMinToC = 1E6;
    wingMaxToC = -1E6;
    wingMaxTwist = -1E6;
    wingMaxCurvature = -1E6;
    wingMaxDihedral = -1E6;

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (maxThickness[iPlane] != 0.0) wingMinMaxThickness = min(wingMinMaxThickness, maxThickness[iPlane]);
      wingMaxMaxThickness = max(wingMaxMaxThickness, maxThickness[iPlane]);
      if (chord[iPlane] != 0.0) wingMinChord = min(wingMinChord, chord[iPlane]);
      wingMaxChord = max(wingMaxChord, chord[iPlane]);
      if (leRadius[iPlane] != 0.0) wingMinLERadius = min(wingMinLERadius, leRadius[iPlane]);
      wingMaxLERadius = max(wingMaxLERadius, leRadius[iPlane]);
      if (toC[iPlane] != 0.0) wingMinToC = min(wingMinToC, toC[iPlane]);
      wingMaxToC = max(wingMaxToC, toC[iPlane]);
      wingObjFunMinToC = sqrt((wingMinToC - 0.07) * (wingMinToC - 0.07));
      wingMaxTwist = max(wingMaxTwist, fabs(twist[iPlane]));
      wingMaxCurvature = max(wingMaxCurvature, curvature[iPlane]);
      wingMaxDihedral = max(wingMaxDihedral, fabs(dihedral[iPlane]));
    }
  }

  /*--- Free memory for the section cuts ---*/

  delete[] xcoordAirfoil;
  delete[] ycoordAirfoil;
  delete[] zcoordAirfoil;
  delete[] variableAirfoil;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] leadingEdge[iPlane];
  delete[] leadingEdge;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] trailingEdge[iPlane];
  delete[] trailingEdge;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] planeP0[iPlane];
  delete[] planeP0;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] planeNormal[iPlane];
  delete[] planeNormal;

  delete[] area;
  delete[] maxThickness;
  delete[] chord;
  delete[] leRadius;
  delete[] toC;
  delete[] twist;
  delete[] curvature;
  delete[] dihedral;
}

void CPhysicalGeometry::ComputeFuselage(CConfig* config, bool originalSurface, su2double& fuselageVolume,
                                        su2double& fuselageWettedArea, su2double& fuselageMinWidth,
                                        su2double& fuselageMaxWidth, su2double& fuselageMinWaterLineWidth,
                                        su2double& fuselageMaxWaterLineWidth, su2double& fuselageMinHeight,
                                        su2double& fuselageMaxHeight, su2double& fuselageMaxCurvature) {
  unsigned short iPlane, iDim, nPlane = 0;
  unsigned long iVertex;
  su2double minPlane, maxPlane, dPlane, *area, *length, *width, *waterLineWidth, *height, *curvature;
  vector<su2double>*xcoordAirfoil, *ycoordAirfoil, *zcoordAirfoil, *variableAirfoil;
  ofstream fuselageFile, sectionFile;

  /*--- Make a large number of section cuts for approximating volume ---*/

  nPlane = config->GetnWingStations();

  /*--- Allocate memory for the section cutting ---*/

  area = new su2double[nPlane];
  length = new su2double[nPlane];
  width = new su2double[nPlane];
  waterLineWidth = new su2double[nPlane];
  height = new su2double[nPlane];
  curvature = new su2double[nPlane];

  auto** leadingEdge = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) leadingEdge[iPlane] = new su2double[nDim];

  auto** trailingEdge = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) trailingEdge[iPlane] = new su2double[nDim];

  auto** planeP0 = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) planeP0[iPlane] = new su2double[nDim];

  auto** planeNormal = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) planeNormal[iPlane] = new su2double[nDim];

  minPlane = config->GetStationsBounds(0);
  maxPlane = config->GetStationsBounds(1);
  dPlane = fabs((maxPlane - minPlane) / su2double(nPlane - 1));

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    planeNormal[iPlane][0] = 0.0;
    planeP0[iPlane][0] = 0.0;
    planeNormal[iPlane][1] = 0.0;
    planeP0[iPlane][1] = 0.0;
    planeNormal[iPlane][2] = 0.0;
    planeP0[iPlane][2] = 0.0;

    planeNormal[iPlane][0] = 1.0;
    planeP0[iPlane][0] = minPlane + iPlane * dPlane;
  }

  /*--- Allocate some vectors for storing airfoil coordinates ---*/

  xcoordAirfoil = new vector<su2double>[nPlane];
  ycoordAirfoil = new vector<su2double>[nPlane];
  zcoordAirfoil = new vector<su2double>[nPlane];
  variableAirfoil = new vector<su2double>[nPlane];

  /*--- Create the section slices through the geometry ---*/

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    ComputeAirfoilSection(planeP0[iPlane], planeNormal[iPlane], -1E6, 1E6, -1E6, 1E6, -1E6, 1E6, nullptr,
                          xcoordAirfoil[iPlane], ycoordAirfoil[iPlane], zcoordAirfoil[iPlane], variableAirfoil[iPlane],
                          originalSurface, config);
  }

  /*--- Compute the area at each section ---*/

  if (rank == MASTER_NODE) {
    /*--- Write an output file---*/

    if (config->GetTabularFileFormat() == TabOutput::TAB_CSV) {
      fuselageFile.open("fuselage_description.csv", ios::out);
      if (config->GetSystemMeasurements() == US)
        fuselageFile
            << "\"x (in)\",\"Area (in^2)\",\"Length (in)\",\"Width (in)\",\"Waterline width (in)\",\"Height "
               "(in)\",\"Curvature (1/in)\",\"Generatrix Curve X (in)\",\"Generatrix Curve Y (in)\",\"Generatrix Curve "
               "Z (in)\",\"Axis Curve X (in)\",\"Axis Curve Y (in)\",\"Axis Curve Z (in)\""
            << endl;
      else
        fuselageFile
            << "\"x (m)\",\"Area (m^2)\",\"Length (m)\",\"Width (m)\",\"Waterline width (m)\",\"Height "
               "(m)\",\"Curvature (1/in)\",\"Generatrix Curve X (m)\",\"Generatrix Curve Y (m)\",\"Generatrix Curve Z "
               "(m)\",\"Axis Curve X (m)\",\"Axis Curve Y (m)\",\"Axis Curve Z (m)\""
            << endl;
    } else {
      fuselageFile.open("fuselage_description.dat", ios::out);
      fuselageFile << "TITLE = \"Fuselage description\"" << endl;
      if (config->GetSystemMeasurements() == US)
        fuselageFile
            << "VARIABLES = \"x (in)\",\"Area (in<sup>2</sup>)\",\"Length (in)\",\"Width (in)\",\"Waterline width "
               "(in)\",\"Height (in)\",\"Curvature (1/in)\",\"Generatrix Curve X (in)\",\"Generatrix Curve Y "
               "(in)\",\"Generatrix Curve Z (in)\",\"Axis Curve X (in)\",\"Axis Curve Y (in)\",\"Axis Curve Z (in)\""
            << endl;
      else
        fuselageFile
            << "VARIABLES = \"x (m)\",\"Area (m<sup>2</sup>)\",\"Length (m)\",\"Width (m)\",\"Waterline width "
               "(m)\",\"Height (m)\",\"Curvature (1/m)\",\"Generatrix Curve X (m)\",\"Generatrix Curve Y "
               "(m)\",\"Generatrix Curve Z (m)\",\"Axis Curve X (m)\",\"Axis Curve Y (m)\",\"Axis Curve Z (m)\""
            << endl;
      fuselageFile << "ZONE T= \"Baseline fuselage\"" << endl;
    }

    /*--- Evaluate  geometrical quatities that do not require any kind of filter, local to each point ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        leadingEdge[iPlane][iDim] = 0.0;
        trailingEdge[iPlane][iDim] = 0.0;
      }

      area[iPlane] = 0.0;
      length[iPlane] = 0.0;
      width[iPlane] = 0.0;
      waterLineWidth[iPlane] = 0.0;
      height[iPlane] = 0.0;

      if (xcoordAirfoil[iPlane].size() > 1) {
        ComputeFuselageLeadingTrailing(leadingEdge[iPlane], trailingEdge[iPlane], planeP0[iPlane], planeNormal[iPlane],
                                       xcoordAirfoil[iPlane], ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        area[iPlane] = ComputeArea(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                   ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        length[iPlane] = ComputeLength(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                       ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        width[iPlane] = ComputeWidth(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                                     zcoordAirfoil[iPlane]);

        waterLineWidth[iPlane] =
            ComputeWaterLineWidth(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                  ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        height[iPlane] = ComputeHeight(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                       ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
      }
    }

    /*--- Evaluate  geometrical quatities that have been computed using a filtered value (they depend on more than one
     * point) ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      curvature[iPlane] = 0.0;

      if (xcoordAirfoil[iPlane].size() > 1) {
        if ((iPlane == 0) || (iPlane == nPlane - 1))
          curvature[iPlane] = 0.0;
        else
          curvature[iPlane] = ComputeCurvature(leadingEdge[iPlane - 1], trailingEdge[iPlane - 1], leadingEdge[iPlane],
                                               trailingEdge[iPlane], leadingEdge[iPlane + 1], trailingEdge[iPlane + 1]);
      }
    }

    /*--- Set the curvature and dihedral angles at the extremes ---*/

    if (nPlane > 1) {
      if ((!xcoordAirfoil[0].empty()) && (!xcoordAirfoil[1].empty())) {
        curvature[0] = curvature[1];
      }
      if ((!xcoordAirfoil[nPlane - 1].empty()) && (!xcoordAirfoil[nPlane - 2].empty())) {
        curvature[nPlane - 1] = curvature[nPlane - 2];
      }
    }

    /*--- Plot the geometrical quatities ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        if (config->GetTabularFileFormat() == TabOutput::TAB_CSV) {
          fuselageFile << -ycoordAirfoil[iPlane][0] << ", " << area[iPlane] << ", " << length[iPlane] << ", "
                       << width[iPlane] << ", " << waterLineWidth[iPlane] << ", " << height[iPlane] << ", "
                       << curvature[iPlane] << ", " << -leadingEdge[iPlane][1] << ", " << leadingEdge[iPlane][0] << ", "
                       << leadingEdge[iPlane][2] << ", " << -trailingEdge[iPlane][1] << ", " << trailingEdge[iPlane][0]
                       << ", " << trailingEdge[iPlane][2] << endl;
        } else {
          fuselageFile << -ycoordAirfoil[iPlane][0] << " " << area[iPlane] << " " << length[iPlane] << " "
                       << width[iPlane] << " " << waterLineWidth[iPlane] << " " << height[iPlane] << " "
                       << curvature[iPlane] << " " << -leadingEdge[iPlane][1] << " " << leadingEdge[iPlane][0] << " "
                       << leadingEdge[iPlane][2] << " " << -trailingEdge[iPlane][1] << " " << trailingEdge[iPlane][0]
                       << " " << trailingEdge[iPlane][2] << endl;
        }
      }
    }

    fuselageFile.close();

    sectionFile.open("fuselage_slices.dat", ios::out);

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (iPlane == 0) {
        sectionFile << "TITLE = \"Aircraft Slices\"" << endl;
        if (config->GetSystemMeasurements() == US)
          sectionFile << "VARIABLES = \"x (in)\", \"y (in)\", \"z (in)\"" << endl;
        else
          sectionFile << "VARIABLES = \"x (m)\", \"y (m)\", \"z (m)\"" << endl;
      }

      if (xcoordAirfoil[iPlane].size() > 1) {
        sectionFile << "ZONE T=\"X = " << -ycoordAirfoil[iPlane][0] << " \", I= " << ycoordAirfoil[iPlane].size()
                    << ", F=POINT" << endl;

        for (iVertex = 0; iVertex < xcoordAirfoil[iPlane].size(); iVertex++) {
          /*--- Write the file ---*/

          sectionFile << -ycoordAirfoil[iPlane][iVertex] << " " << xcoordAirfoil[iPlane][iVertex] << " "
                      << zcoordAirfoil[iPlane][iVertex] << endl;
        }
      }
    }

    sectionFile.close();

    /*--- Compute the fuselage volume using a composite Simpson's rule ---*/

    fuselageVolume = 0.0;
    for (iPlane = 0; iPlane < nPlane - 2; iPlane += 2) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        fuselageVolume += (1.0 / 3.0) * dPlane * (area[iPlane] + 4.0 * area[iPlane + 1] + area[iPlane + 2]);
      }
    }

    /*--- Compute the fuselage wetted area ---*/

    fuselageWettedArea = 0.0;
    if (xcoordAirfoil[0].size() > 1) fuselageWettedArea += (1.0 / 2.0) * dPlane * length[0];
    for (iPlane = 1; iPlane < nPlane - 1; iPlane++) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        fuselageWettedArea += dPlane * length[iPlane];
      }
    }
    if (xcoordAirfoil[nPlane - 1].size() > 1) fuselageWettedArea += (1.0 / 2.0) * dPlane * length[nPlane - 1];

    /*--- Evaluate Max and Min quantities ---*/

    fuselageMaxWidth = -1E6;
    fuselageMinWidth = 1E6;
    fuselageMaxWaterLineWidth = -1E6;
    fuselageMinWaterLineWidth = 1E6;
    fuselageMaxHeight = -1E6;
    fuselageMinHeight = 1E6;
    fuselageMaxCurvature = -1E6;

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (width[iPlane] != 0.0) fuselageMinWidth = min(fuselageMinWidth, width[iPlane]);
      fuselageMaxWidth = max(fuselageMaxWidth, width[iPlane]);
      if (waterLineWidth[iPlane] != 0.0)
        fuselageMinWaterLineWidth = min(fuselageMinWaterLineWidth, waterLineWidth[iPlane]);
      fuselageMaxWaterLineWidth = max(fuselageMaxWaterLineWidth, waterLineWidth[iPlane]);
      if (height[iPlane] != 0.0) fuselageMinHeight = min(fuselageMinHeight, height[iPlane]);
      fuselageMaxHeight = max(fuselageMaxHeight, height[iPlane]);
      fuselageMaxCurvature = max(fuselageMaxCurvature, curvature[iPlane]);
    }
  }

  /*--- Free memory for the section cuts ---*/

  delete[] xcoordAirfoil;
  delete[] ycoordAirfoil;
  delete[] zcoordAirfoil;
  delete[] variableAirfoil;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] leadingEdge[iPlane];
  delete[] leadingEdge;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] trailingEdge[iPlane];
  delete[] trailingEdge;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] planeP0[iPlane];
  delete[] planeP0;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] planeNormal[iPlane];
  delete[] planeNormal;

  delete[] area;
  delete[] length;
  delete[] width;
  delete[] waterLineWidth;
  delete[] height;
  delete[] curvature;
}

void CPhysicalGeometry::ComputeNacelle(CConfig* config, bool originalSurface, su2double& nacelleVolume,
                                       su2double& nacelleMinMaxThickness, su2double& nacelleMinChord,
                                       su2double& nacelleMaxChord, su2double& nacelleMaxMaxThickness,
                                       su2double& nacelleMinLERadius, su2double& nacelleMaxLERadius,
                                       su2double& nacelleMinToC, su2double& nacelleMaxToC,
                                       su2double& nacelleObjFunMinToC, su2double& nacelleMaxTwist) {
  unsigned short iPlane, iDim, nPlane = 0;
  unsigned long iVertex;
  su2double angle, minAngle, maxAngle, dAngle, *area, *maxThickness, *toC, *chord, *leRadius, *twist;
  vector<su2double>*xcoordAirfoil, *ycoordAirfoil, *zcoordAirfoil, *variableAirfoil;
  ofstream nacelleFile, sectionFile;

  /*--- Make a large number of section cuts for approximating volume ---*/

  nPlane = config->GetnWingStations();

  /*--- Allocate memory for the section cutting ---*/

  area = new su2double[nPlane];
  maxThickness = new su2double[nPlane];
  chord = new su2double[nPlane];
  leRadius = new su2double[nPlane];
  toC = new su2double[nPlane];
  twist = new su2double[nPlane];

  auto** leadingEdge = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) leadingEdge[iPlane] = new su2double[nDim];

  auto** trailingEdge = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) trailingEdge[iPlane] = new su2double[nDim];

  auto** planeP0 = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) planeP0[iPlane] = new su2double[nDim];

  auto** planeNormal = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) planeNormal[iPlane] = new su2double[nDim];

  minAngle = config->GetStationsBounds(0);
  maxAngle = config->GetStationsBounds(1);
  dAngle = fabs((maxAngle - minAngle) / su2double(nPlane - 1));

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    planeNormal[iPlane][0] = 0.0;
    planeP0[iPlane][0] = 0.0;
    planeNormal[iPlane][1] = 0.0;
    planeP0[iPlane][1] = 0.0;
    planeNormal[iPlane][2] = 0.0;
    planeP0[iPlane][2] = 0.0;

    /*--- Apply roll to cut the nacelle ---*/

    angle = minAngle + iPlane * dAngle * PI_NUMBER / 180.0;

    if (angle <= 0) angle = 1E-6;
    if (angle >= 360) angle = 359.999999;

    planeNormal[iPlane][0] = 0.0;
    planeNormal[iPlane][1] = -sin(angle);
    planeNormal[iPlane][2] = cos(angle);

    /*--- Apply tilt angle to the plane ---*/

    su2double tiltAngle = config->GetNacelleLocation(3) * PI_NUMBER / 180;
    su2double planeNormalXTilt = planeNormal[iPlane][0] * cos(tiltAngle) + planeNormal[iPlane][2] * sin(tiltAngle);
    su2double planeNormalYTilt = planeNormal[iPlane][1];
    su2double planeNormalZTilt = planeNormal[iPlane][2] * cos(tiltAngle) - planeNormal[iPlane][0] * sin(tiltAngle);

    /*--- Apply toe angle to the plane ---*/

    su2double toeAngle = config->GetNacelleLocation(4) * PI_NUMBER / 180;
    su2double planeNormalXTiltToe = planeNormalXTilt * cos(toeAngle) - planeNormalYTilt * sin(toeAngle);
    su2double planeNormalYTiltToe = planeNormalXTilt * sin(toeAngle) + planeNormalYTilt * cos(toeAngle);
    su2double planeNormalZTiltToe = planeNormalZTilt;

    /*--- Update normal vector ---*/

    planeNormal[iPlane][0] = planeNormalXTiltToe;
    planeNormal[iPlane][1] = planeNormalYTiltToe;
    planeNormal[iPlane][2] = planeNormalZTiltToe;

    /*--- Point in the plane ---*/

    planeP0[iPlane][0] = config->GetNacelleLocation(0);
    planeP0[iPlane][1] = config->GetNacelleLocation(1);
    planeP0[iPlane][2] = config->GetNacelleLocation(2);
  }

  /*--- Allocate some vectors for storing airfoil coordinates ---*/

  xcoordAirfoil = new vector<su2double>[nPlane];
  ycoordAirfoil = new vector<su2double>[nPlane];
  zcoordAirfoil = new vector<su2double>[nPlane];
  variableAirfoil = new vector<su2double>[nPlane];

  /*--- Create the section slices through the geometry ---*/

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    ComputeAirfoilSection(planeP0[iPlane], planeNormal[iPlane], -1E6, 1E6, -1E6, 1E6, -1E6, 1E6, nullptr,
                          xcoordAirfoil[iPlane], ycoordAirfoil[iPlane], zcoordAirfoil[iPlane], variableAirfoil[iPlane],
                          originalSurface, config);
  }

  /*--- Compute airfoil characteristic only in the master node ---*/

  if (rank == MASTER_NODE) {
    /*--- Write an output file---*/

    if (config->GetTabularFileFormat() == TabOutput::TAB_CSV) {
      nacelleFile.open("nacelle_description.csv", ios::out);
      if (config->GetSystemMeasurements() == US)
        nacelleFile << "\"Theta (deg)\",\"Area (in^2)\",\"Max. Thickness (in)\",\"Chord (in)\",\"Leading Edge Radius "
                       "(1/in)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Leading Edge XLoc\",\"Leading Edge "
                       "ZLoc\",\"Trailing Edge XLoc\",\"Trailing Edge ZLoc\""
                    << endl;
      else
        nacelleFile
            << "\"Theta (deg)\",\"Area (m^2)\",\"Max. Thickness (m)\",\"Chord (m)\",\"Leading Edge Radius "
               "(1/m)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Curvature (1/in)\",\"Dihedral (deg)\",\"Leading "
               "Edge XLoc\",\"Leading Edge ZLoc\",\"Trailing Edge XLoc\",\"Trailing Edge ZLoc\""
            << endl;
    } else {
      nacelleFile.open("nacelle_description.dat", ios::out);
      nacelleFile << "TITLE = \"Nacelle description\"" << endl;
      if (config->GetSystemMeasurements() == US)
        nacelleFile
            << "VARIABLES = \"<greek>q</greek> (deg)\",\"Area (in<sup>2</sup>)\",\"Max. Thickness (in)\",\"Chord "
               "(in)\",\"Leading Edge Radius (1/in)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Leading Edge "
               "XLoc\",\"Leading Edge ZLoc\",\"Trailing Edge XLoc\",\"Trailing Edge ZLoc\""
            << endl;
      else
        nacelleFile << "VARIABLES = \"<greek>q</greek> (deg)\",\"Area (m<sup>2</sup>)\",\"Max. Thickness (m)\",\"Chord "
                       "(m)\",\"Leading Edge Radius (1/m)\",\"Max. Thickness/Chord\",\"Twist (deg)\",\"Leading Edge "
                       "XLoc\",\"Leading Edge ZLoc\",\"Trailing Edge XLoc\",\"Trailing Edge ZLoc\""
                    << endl;
      nacelleFile << "ZONE T= \"Baseline nacelle\"" << endl;
    }

    /*--- Evaluate  geometrical quatities that do not require any kind of filter, local to each point ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        leadingEdge[iPlane][iDim] = 0.0;
        trailingEdge[iPlane][iDim] = 0.0;
      }

      area[iPlane] = 0.0;
      maxThickness[iPlane] = 0.0;
      chord[iPlane] = 0.0;
      leRadius[iPlane] = 0.0;
      toC[iPlane] = 0.0;
      twist[iPlane] = 0.0;

      if (xcoordAirfoil[iPlane].size() > 1) {
        ComputeWingLeadingTrailing(leadingEdge[iPlane], trailingEdge[iPlane], planeP0[iPlane], planeNormal[iPlane],
                                   xcoordAirfoil[iPlane], ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        area[iPlane] = ComputeArea(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                   ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        maxThickness[iPlane] = ComputeMaxThickness(planeP0[iPlane], planeNormal[iPlane], config, xcoordAirfoil[iPlane],
                                                   ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        chord[iPlane] = ComputeChord(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                                     zcoordAirfoil[iPlane]);

        twist[iPlane] = ComputeTwist(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                                     zcoordAirfoil[iPlane]);

        leRadius[iPlane] = ComputeLERadius(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                           ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

        toC[iPlane] = maxThickness[iPlane] / chord[iPlane];
      }
    }

    /*--- Plot the geometrical quatities ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      su2double thetaDeg = atan2(planeNormal[iPlane][1], -planeNormal[iPlane][2]) / PI_NUMBER * 180 + 180;

      if (xcoordAirfoil[iPlane].size() > 1) {
        if (config->GetTabularFileFormat() == TabOutput::TAB_CSV) {
          nacelleFile << thetaDeg << ", " << area[iPlane] << ", " << maxThickness[iPlane] << ", " << chord[iPlane]
                      << ", " << leRadius[iPlane] << ", " << toC[iPlane] << ", " << twist[iPlane] << ", "
                      << leadingEdge[iPlane][0] << ", " << leadingEdge[iPlane][2] << ", " << trailingEdge[iPlane][0]
                      << ", " << trailingEdge[iPlane][2] << endl;
        } else {
          nacelleFile << thetaDeg << " " << area[iPlane] << " " << maxThickness[iPlane] << " " << chord[iPlane] << " "
                      << leRadius[iPlane] << " " << toC[iPlane] << " " << twist[iPlane] << " " << leadingEdge[iPlane][0]
                      << " " << leadingEdge[iPlane][2] << " " << trailingEdge[iPlane][0] << " "
                      << trailingEdge[iPlane][2] << endl;
        }
      }
    }

    nacelleFile.close();

    sectionFile.open("nacelle_slices.dat", ios::out);

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (iPlane == 0) {
        sectionFile << "TITLE = \"Nacelle Slices\"" << endl;
        if (config->GetSystemMeasurements() == US)
          sectionFile << R"lit(VARIABLES = "x (in)", "y (in)", "z (in)", "x<sub>2D</sub>/c", "y<sub>2D</sub>/c")lit"
                      << endl;
        else
          sectionFile << R"lit(VARIABLES = "x (m)", "y (m)", "z (m)", "x<sub>2D</sub>/c", "y<sub>2D</sub>/c")lit"
                      << endl;
      }

      if (xcoordAirfoil[iPlane].size() > 1) {
        su2double thetaDeg = atan2(planeNormal[iPlane][1], -planeNormal[iPlane][2]) / PI_NUMBER * 180 + 180;
        su2double angle = thetaDeg * PI_NUMBER / 180 - 0.5 * PI_NUMBER;

        sectionFile << "ZONE T=\"<greek>q</greek> = " << thetaDeg << " deg\", I= " << xcoordAirfoil[iPlane].size()
                    << ", F=POINT" << endl;

        for (iVertex = 0; iVertex < xcoordAirfoil[iPlane].size(); iVertex++) {
          /*--- Move to the origin  ---*/

          su2double xValue2 = xcoordAirfoil[iPlane][iVertex] - leadingEdge[iPlane][0];
          su2double zValue2 = zcoordAirfoil[iPlane][iVertex] - leadingEdge[iPlane][2];

          /*--- Rotate the airfoil and divide by the chord ---*/

          su2double valCos = cos(twist[iPlane] * PI_NUMBER / 180.0);
          su2double valSin = sin(twist[iPlane] * PI_NUMBER / 180.0);

          su2double xValue = (xValue2 * valCos - zValue2 * valSin) / chord[iPlane];
          su2double zValue = (zValue2 * valCos + xValue2 * valSin) / chord[iPlane];

          su2double xCoord = xcoordAirfoil[iPlane][iVertex] + config->GetNacelleLocation(0);
          su2double yCoord =
              (ycoordAirfoil[iPlane][iVertex] * cos(angle) - zcoordAirfoil[iPlane][iVertex] * sin(angle)) +
              config->GetNacelleLocation(1);
          su2double zCoord =
              (zcoordAirfoil[iPlane][iVertex] * cos(angle) + ycoordAirfoil[iPlane][iVertex] * sin(angle)) +
              config->GetNacelleLocation(2);

          /*--- Write the file ---*/

          sectionFile << xCoord << " " << yCoord << " " << zCoord << " " << xValue << " " << zValue << endl;
        }
      }
    }

    sectionFile.close();

    /*--- Compute the wing volume using a composite Simpson's rule ---*/

    nacelleVolume = 0.0;
    for (iPlane = 0; iPlane < nPlane - 2; iPlane += 2) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        nacelleVolume += (1.0 / 3.0) * dAngle * (area[iPlane] + 4.0 * area[iPlane + 1] + area[iPlane + 2]);
      }
    }

    /*--- Evaluate Max and Min quantities ---*/

    nacelleMaxMaxThickness = -1E6;
    nacelleMinMaxThickness = 1E6;
    nacelleMinChord = 1E6;
    nacelleMaxChord = -1E6;
    nacelleMinLERadius = 1E6;
    nacelleMaxLERadius = -1E6;
    nacelleMinToC = 1E6;
    nacelleMaxToC = -1E6;
    nacelleMaxTwist = -1E6;

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (maxThickness[iPlane] != 0.0) nacelleMinMaxThickness = min(nacelleMinMaxThickness, maxThickness[iPlane]);
      nacelleMaxMaxThickness = max(nacelleMaxMaxThickness, maxThickness[iPlane]);
      if (chord[iPlane] != 0.0) nacelleMinChord = min(nacelleMinChord, chord[iPlane]);
      nacelleMaxChord = max(nacelleMaxChord, chord[iPlane]);
      if (leRadius[iPlane] != 0.0) nacelleMinLERadius = min(nacelleMinLERadius, leRadius[iPlane]);
      nacelleMaxLERadius = max(nacelleMaxLERadius, leRadius[iPlane]);
      if (toC[iPlane] != 0.0) nacelleMinToC = min(nacelleMinToC, toC[iPlane]);
      nacelleMaxToC = max(nacelleMaxToC, toC[iPlane]);
      nacelleObjFunMinToC = sqrt((nacelleMinToC - 0.07) * (nacelleMinToC - 0.07));
      nacelleMaxTwist = max(nacelleMaxTwist, fabs(twist[iPlane]));
    }
  }

  /*--- Free memory for the section cuts ---*/

  delete[] xcoordAirfoil;
  delete[] ycoordAirfoil;
  delete[] zcoordAirfoil;
  delete[] variableAirfoil;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] leadingEdge[iPlane];
  delete[] leadingEdge;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] trailingEdge[iPlane];
  delete[] trailingEdge;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] planeP0[iPlane];
  delete[] planeP0;

  for (iPlane = 0; iPlane < nPlane; iPlane++) delete[] planeNormal[iPlane];
  delete[] planeNormal;

  delete[] area;
  delete[] maxThickness;
  delete[] chord;
  delete[] leRadius;
  delete[] toC;
  delete[] twist;
}

std::unique_ptr<CADTElemClass> CPhysicalGeometry::ComputeViscousWallADT(const CConfig* config) const {
  /*--------------------------------------------------------------------------*/
  /*--- Step 1: Create the coordinates and connectivity of the linear      ---*/
  /*---         subelements of the local boundaries that must be taken     ---*/
  /*---         into account in the wall distance computation.             ---*/
  /*--------------------------------------------------------------------------*/

  /* Initialize an array for the mesh points, which eventually contains the
     mapping from the local nodes to the number used in the connectivity of the
     local boundary faces. However, in a first pass it is an indicator whether
     or not a mesh point is on a local wall boundary. */
  vector<unsigned long> meshToSurface(nPoint, 0);

  /* Define the vectors for the connectivity of the local linear subelements,
     the element ID's, the element type and marker ID's. */
  vector<unsigned long> surfaceConn;
  vector<unsigned long> elemIDs;
  vector<unsigned short> vtkTypeElem;
  vector<unsigned short> markerIDs;

  /* Loop over the boundary markers. */

  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); ++iMarker) {
    /* Check for a viscous wall. */
    if (config->GetViscousWall(iMarker)) {
      /* Loop over the surface elements of this marker. */
      for (unsigned long iElem = 0; iElem < nElemBound[iMarker]; iElem++) {
        /* Set the flag of the mesh points on this surface to true. */
        for (unsigned short iNode = 0; iNode < bound[iMarker][iElem]->GetnNodes(); iNode++) {
          unsigned long iPoint = bound[iMarker][iElem]->GetNode(iNode);
          meshToSurface[iPoint] = 1;
        }
        /* Determine the necessary data from the corresponding standard face,
          such as the number of linear subfaces, the number of DOFs per
          linear subface and the corresponding local connectivity. */
        const unsigned short vtkType = bound[iMarker][iElem]->GetVTKType();
        const unsigned short nDOFsPerElem = bound[iMarker][iElem]->GetnNodes();

        /* Loop over the nodes of element and store the required data. */

        markerIDs.push_back(iMarker);
        vtkTypeElem.push_back(vtkType);
        elemIDs.push_back(iElem);
        for (unsigned short iNode = 0; iNode < nDOFsPerElem; iNode++)
          surfaceConn.push_back(bound[iMarker][iElem]->GetNode(iNode));
      }
    }
  }

  /*--- Create the coordinates of the local points on the viscous surfaces and
        create the final version of the mapping from all volume points to the
        points on the viscous surfaces. ---*/
  vector<su2double> surfaceCoor;
  unsigned long nVertexSolidWall = 0;

  for (unsigned long i = 0; i < nPoint; ++i) {
    if (meshToSurface[i]) {
      meshToSurface[i] = nVertexSolidWall++;

      for (unsigned short k = 0; k < nDim; ++k) surfaceCoor.push_back(nodes->GetCoord(i, k));
    }
  }

  /*--- Change the surface connectivity, such that it corresponds to
        the entries in surfaceCoor rather than in meshPoints. ---*/
  for (unsigned long i = 0; i < surfaceConn.size(); ++i) surfaceConn[i] = meshToSurface[surfaceConn[i]];

  /*--------------------------------------------------------------------------*/
  /*--- Step 2: Build the ADT, which is an ADT of bounding boxes of the    ---*/
  /*---         surface elements. A nearest point search does not give     ---*/
  /*---         accurate results, especially not for the integration       ---*/
  /*---         points of the elements close to a wall boundary.           ---*/
  /*--------------------------------------------------------------------------*/

  std::unique_ptr<CADTElemClass> wallADT(
      new CADTElemClass(nDim, surfaceCoor, surfaceConn, vtkTypeElem, markerIDs, elemIDs, true));

  return wallADT;
}

/*--- Use a thread-sanitizer dependent loop schedule to work around suspected false positives ---*/
#ifndef __SANITIZE_THREAD__
#define CPHYSGEO_PARFOR SU2_OMP_FOR_DYN(roundUpDiv(nPoint, 2 * omp_get_max_threads()))
#else
#define CPHYSGEO_PARFOR SU2_OMP_FOR_()
#endif

#define END_CPHYSGEO_PARFOR END_SU2_OMP_FOR

void CPhysicalGeometry::SetWallDistance(CADTElemClass* wallADT, const CConfig* config, unsigned short iZone) {
  /*--------------------------------------------------------------------------*/
  /*--- Step 3: Loop over all interior mesh nodes and compute minimum      ---*/
  /*---        distance to a solid wall element                           ---*/
  /*--------------------------------------------------------------------------*/

  if (!wallADT->IsEmpty()) {
    /*--- Solid wall boundary nodes are present. Compute the wall
     distance for all nodes. ---*/
    SU2_OMP_PARALLEL {
      CPHYSGEO_PARFOR
      for (unsigned long iPoint = 0; iPoint < GetnPoint(); ++iPoint) {
        unsigned short markerID;
        unsigned long elemID;
        int rankID;
        su2double dist;

        wallADT->DetermineNearestElement(nodes->GetCoord(iPoint), dist, markerID, elemID, rankID);

        if (dist < nodes->GetWallDistance(iPoint)) {
          nodes->SetWallDistance(iPoint, dist, rankID, iZone, markerID, elemID);
        }
      }
      END_CPHYSGEO_PARFOR
    }
    END_SU2_OMP_PARALLEL
  }
}

#undef CPHYSGEO_PARFOR
#undef END_CPHYSGEO_PARFOR
