/*!
 * \file CSlidingMesh.cpp
 * \brief Implementation of sliding mesh interpolation.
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

#include "../../include/interface_interpolation/CSlidingMesh.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"

CSlidingMesh::CSlidingMesh(CGeometry**** geometryContainer, const CConfig* const* config, unsigned int iZone,
                           unsigned int jZone)
    : CInterpolator(geometryContainer, config, iZone, jZone) {
  SetTransferCoeff(geometryContainer, config);
}

void CSlidingMesh::SetTransferCoeff(CGeometry**** valGeometry, const CConfig* const* config) {
  /* 0 - Variable declaration */

  /* --- General variables --- */

  bool check;

  unsigned short iDim;

  unsigned long ii, jj, *uptr;
  unsigned long vPoint;
  unsigned long iEdgeVisited, nEdgeVisited, iNodeVisited;
  unsigned long nAlreadyVisited, nToVisit, startVisited;

  unsigned long *alreadyVisitedDonor, *toVisit, *tmpVect;
  unsigned long *storeProc, *tmpStoreProc;

  su2double dTMP;
  su2double *coeffVect, *tmpCoeffVect;

  /* --- Geometrical variables --- */

  su2double *coordI, *coordJ, dist, mindist, *normal;
  su2double area, areaOld, tmpArea;
  su2double lineIntersectionLength, *direction, length;

  /* --- Markers Variables --- */

  unsigned short iMarkerInt, nMarkerInt;

  unsigned long iVertex, nVertexTarget;

  int markDonor, markTarget;

  /* --- Target variables --- */

  unsigned long targetIPoint, jVertexTarget;
  unsigned long nEdgesTarget, nNodeTarget;

  su2vector<unsigned long> targetNLinkedNodes;
  su2vector<unsigned long> targetStartLinkedNodes;
  unsigned long* targetSegment;
  su2vector<unsigned long> targetLinkedNodes;
  su2vector<unsigned long> targetGlobalPoint, donorGlobalPoint;

  su2double *targetIMidEdgePoint, *targetJMidEdgePoint, **targetElement;
  su2activematrix targetPointCoord;

  /* --- Donor variables --- */

  unsigned long donorStartIndex, donorForwardPoint, donorBackwardPoint, donorIPoint, donorOldiPoint;
  unsigned long nEdgesDonor, nNodeDonor, valNGlobalVertexDonor;

  unsigned long nDonorPoints, iDonor;
  unsigned long *donorVect, *tmpDonorVect;
  su2vector<unsigned long> donorNLinkedNodes;
  su2vector<unsigned long> donorStartLinkedNodes;
  su2vector<unsigned long> donorLinkedNodes;
  su2vector<unsigned long> donorProc;

  su2double *donorIMidEdgePoint, *donorJMidEdgePoint;
  su2double** donorElement;
  su2activematrix donorPointCoord;

  targetVertices.resize(config[targetZone]->GetnMarkerAll());

  /* 1 - Variable pre-processing */

  const unsigned short nDim = donorGeometry->GetnDim();

  /*--- Setting up auxiliary vectors ---*/

  donorVect = nullptr;
  coeffVect = nullptr;
  storeProc = nullptr;

  tmpDonorVect = nullptr;
  tmpCoeffVect = nullptr;
  tmpStoreProc = nullptr;

  normal = new su2double[nDim];
  direction = new su2double[nDim];

  /* 2 - Find boundary tag between touching grids */

  /*--- Number of markers on the FSI interface ---*/
  nMarkerInt = (int)(config[donorZone]->GetMarkerNZoneInterface()) / 2;

  /*--- For the number of markers on the interface... ---*/
  for (iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
    /*--- On the donor side: find the tag of the boundary sharing the interface ---*/
    markDonor = config[donorZone]->FindInterfaceMarker(iMarkerInt);

    /*--- On the target side: find the tag of the boundary sharing the interface ---*/
    markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);

    /*--- Checks if the zone contains the interface, if not continue to the next step ---*/
    if (!CheckInterfaceBoundary(markDonor, markTarget)) continue;

    nVertexTarget = 0;
    if (markTarget != -1) nVertexTarget = targetGeometry->GetnVertex(markTarget);

    /*
    3 -Reconstruct the boundaries from parallel partitioning
    */

    /*--- Target boundary ---*/
    ReconstructBoundary(targetZone, markTarget);

    nGlobalVertexTarget = nGlobalVertex;

    targetPointCoord = bufferReceiveCoord;
    targetGlobalPoint = bufferReceiveGlobalPoint;
    targetNLinkedNodes = bufferReceiveNLinkedNodes;
    targetStartLinkedNodes = bufferReceiveStartLinkedNodes;
    targetLinkedNodes = bufferReceiveLinkedNodes;

    /*--- Donor boundary ---*/
    ReconstructBoundary(donorZone, markDonor);

    valNGlobalVertexDonor = nGlobalVertex;

    donorPointCoord = bufferReceiveCoord;
    donorGlobalPoint = bufferReceiveGlobalPoint;
    donorNLinkedNodes = bufferReceiveNLinkedNodes;
    donorStartLinkedNodes = bufferReceiveStartLinkedNodes;
    donorLinkedNodes = bufferReceiveLinkedNodes;
    donorProc = bufferReceiveProc;

    /*--- Starts building the supermesh layer (2D or 3D) ---*/
    /* - For each target node, it first finds the closest donor point
     * - Then it creates the supermesh in the close proximity of the target point:
     * - Starting from the closest donor node, it expands the supermesh by including
     * donor elements neighboring the initial one, until the overall target area is fully covered.
     */
    if (nVertexTarget) targetVertices[markTarget].resize(nVertexTarget);

    if (nDim == 2) {
      targetIMidEdgePoint = new su2double[nDim];
      targetJMidEdgePoint = new su2double[nDim];

      donorIMidEdgePoint = new su2double[nDim];
      donorJMidEdgePoint = new su2double[nDim];

      /*--- Starts with supermesh reconstruction ---*/

      targetSegment = new unsigned long[2];

      for (iVertex = 0; iVertex < nVertexTarget; iVertex++) {
        nDonorPoints = 0;

        /*--- Stores coordinates of the target node ---*/

        targetIPoint = targetGeometry->vertex[markTarget][iVertex]->GetNode();

        if (targetGeometry->nodes->GetDomain(targetIPoint)) {
          coordI = targetGeometry->nodes->GetCoord(targetIPoint);

          /*--- Brute force to find the closest donor_node ---*/

          mindist = 1E6;
          donorStartIndex = 0;

          for (donorIPoint = 0; donorIPoint < valNGlobalVertexDonor; donorIPoint++) {
            coordJ = donorPointCoord[donorIPoint];

            dist = GeometryToolbox::Distance(nDim, coordI, coordJ);

            if (dist < mindist) {
              mindist = dist;
              donorStartIndex = donorIPoint;
            }

            if (dist == 0.0) {
              donorStartIndex = donorIPoint;
              break;
            }
          }

          donorIPoint = donorStartIndex;
          donorOldiPoint = donorIPoint;

          /*--- Contruct information regarding the target cell ---*/

          auto dPoint = targetGeometry->nodes->GetGlobalIndex(targetIPoint);
          for (jVertexTarget = 0; jVertexTarget < nGlobalVertexTarget; jVertexTarget++)
            if (dPoint == targetGlobalPoint[jVertexTarget]) break;

          if (targetNLinkedNodes[jVertexTarget] == 1) {
            targetSegment[0] = targetLinkedNodes[targetStartLinkedNodes[jVertexTarget]];
            targetSegment[1] = jVertexTarget;
          } else {
            targetSegment[0] = targetLinkedNodes[targetStartLinkedNodes[jVertexTarget]];
            targetSegment[1] = targetLinkedNodes[targetStartLinkedNodes[jVertexTarget] + 1];
          }

          dTMP = 0;
          for (iDim = 0; iDim < nDim; iDim++) {
            targetIMidEdgePoint[iDim] =
                (targetPointCoord(targetSegment[0], iDim) + targetGeometry->nodes->GetCoord(targetIPoint, iDim)) / 2.;
            targetJMidEdgePoint[iDim] =
                (targetPointCoord(targetSegment[1], iDim) + targetGeometry->nodes->GetCoord(targetIPoint, iDim)) / 2.;

            direction[iDim] = targetJMidEdgePoint[iDim] - targetIMidEdgePoint[iDim];
            dTMP += direction[iDim] * direction[iDim];
          }

          dTMP = sqrt(dTMP);
          for (iDim = 0; iDim < nDim; iDim++) direction[iDim] /= dTMP;

          length = GeometryToolbox::Distance(nDim, targetIMidEdgePoint, targetJMidEdgePoint);

          check = false;

          /*--- Proceeds along the forward direction (depending on which connected boundary node is found first) ---*/

          while (!check) {
            /*--- Proceeds until the value of the intersection area is null ---*/

            if (donorNLinkedNodes[donorIPoint] == 1) {
              donorForwardPoint = donorLinkedNodes[donorStartLinkedNodes[donorIPoint]];
              donorBackwardPoint = donorIPoint;
            } else {
              uptr = &donorLinkedNodes[donorStartLinkedNodes[donorIPoint]];

              if (donorOldiPoint != uptr[0]) {
                donorForwardPoint = uptr[0];
                donorBackwardPoint = uptr[1];
              } else {
                donorForwardPoint = uptr[1];
                donorBackwardPoint = uptr[0];
              }
            }

            if (donorIPoint >= valNGlobalVertexDonor) {
              check = true;
              continue;
            }

            for (iDim = 0; iDim < nDim; iDim++) {
              donorIMidEdgePoint[iDim] =
                  (donorPointCoord(donorForwardPoint, iDim) + donorPointCoord(donorIPoint, iDim)) / 2.;
              donorJMidEdgePoint[iDim] =
                  (donorPointCoord(donorBackwardPoint, iDim) + donorPointCoord(donorIPoint, iDim)) / 2.;
            }

            lineIntersectionLength = ComputeLineIntersectionLength(nDim, targetIMidEdgePoint, targetJMidEdgePoint,
                                                                   donorIMidEdgePoint, donorJMidEdgePoint, direction);

            if (lineIntersectionLength == 0.0) {
              check = true;
              continue;
            }

            /*--- In case the element intersects the target cell, update the auxiliary communication data structure
             * ---*/

            tmpCoeffVect = new su2double[nDonorPoints + 1];
            tmpDonorVect = new unsigned long[nDonorPoints + 1];
            tmpStoreProc = new unsigned long[nDonorPoints + 1];

            for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
              tmpDonorVect[iDonor] = donorVect[iDonor];
              tmpCoeffVect[iDonor] = coeffVect[iDonor];
              tmpStoreProc[iDonor] = storeProc[iDonor];
            }

            tmpDonorVect[nDonorPoints] = donorIPoint;
            tmpCoeffVect[nDonorPoints] = lineIntersectionLength / length;
            tmpStoreProc[nDonorPoints] = donorProc[donorIPoint];

            delete[] donorVect;
            delete[] coeffVect;
            delete[] storeProc;

            donorVect = tmpDonorVect;
            coeffVect = tmpCoeffVect;
            storeProc = tmpStoreProc;

            donorOldiPoint = donorIPoint;
            donorIPoint = donorForwardPoint;

            nDonorPoints++;
          }

          if (donorNLinkedNodes[donorStartIndex] == 2) {
            check = false;

            uptr = &donorLinkedNodes[donorStartLinkedNodes[donorStartIndex]];

            donorIPoint = uptr[1];
            donorOldiPoint = donorStartIndex;
          } else
            check = true;

          /*--- Proceeds along the backward direction (depending on which connected boundary node is found first) ---*/

          while (!check) {
            /*--- Proceeds until the value of the intersection length is null ---*/
            if (donorNLinkedNodes[donorIPoint] == 1) {
              donorForwardPoint = donorOldiPoint;
              donorBackwardPoint = donorIPoint;
            } else {
              uptr = &donorLinkedNodes[donorStartLinkedNodes[donorIPoint]];

              if (donorOldiPoint != uptr[0]) {
                donorForwardPoint = uptr[0];
                donorBackwardPoint = uptr[1];
              } else {
                donorForwardPoint = uptr[1];
                donorBackwardPoint = uptr[0];
              }
            }

            if (donorIPoint >= valNGlobalVertexDonor) {
              check = true;
              continue;
            }

            for (iDim = 0; iDim < nDim; iDim++) {
              donorIMidEdgePoint[iDim] =
                  (donorPointCoord(donorForwardPoint, iDim) + donorPointCoord(donorIPoint, iDim)) / 2.;
              donorJMidEdgePoint[iDim] =
                  (donorPointCoord(donorBackwardPoint, iDim) + donorPointCoord(donorIPoint, iDim)) / 2.;
            }

            lineIntersectionLength = ComputeLineIntersectionLength(nDim, targetIMidEdgePoint, targetJMidEdgePoint,
                                                                   donorIMidEdgePoint, donorJMidEdgePoint, direction);

            if (lineIntersectionLength == 0.0) {
              check = true;
              continue;
            }

            /*--- In case the element intersects the target cell, update the auxiliary communication data structure
             * ---*/

            tmpCoeffVect = new su2double[nDonorPoints + 1];
            tmpDonorVect = new unsigned long[nDonorPoints + 1];
            tmpStoreProc = new unsigned long[nDonorPoints + 1];

            for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
              tmpDonorVect[iDonor] = donorVect[iDonor];
              tmpCoeffVect[iDonor] = coeffVect[iDonor];
              tmpStoreProc[iDonor] = storeProc[iDonor];
            }

            tmpCoeffVect[nDonorPoints] = lineIntersectionLength / length;
            tmpDonorVect[nDonorPoints] = donorIPoint;
            tmpStoreProc[nDonorPoints] = donorProc[donorIPoint];

            delete[] donorVect;
            delete[] coeffVect;
            delete[] storeProc;

            donorVect = tmpDonorVect;
            coeffVect = tmpCoeffVect;
            storeProc = tmpStoreProc;

            donorOldiPoint = donorIPoint;
            donorIPoint = donorForwardPoint;

            nDonorPoints++;
          }

          /*--- Set the communication data structure and copy data from the auxiliary vectors ---*/

          targetVertices[markTarget][iVertex].resize(nDonorPoints);

          for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
            targetVertices[markTarget][iVertex].coefficient[iDonor] = coeffVect[iDonor];
            targetVertices[markTarget][iVertex].globalPoint[iDonor] = donorGlobalPoint[donorVect[iDonor]];
            targetVertices[markTarget][iVertex].processor[iDonor] = storeProc[iDonor];
          }
        }
      }

      delete[] targetSegment;

      delete[] targetIMidEdgePoint;
      delete[] targetJMidEdgePoint;

      delete[] donorIMidEdgePoint;
      delete[] donorJMidEdgePoint;
    } else {
      /* --- 3D valGeometry, creates a superficial super-mesh --- */

      for (iVertex = 0; iVertex < nVertexTarget; iVertex++) {
        nDonorPoints = 0;

        /*--- Stores coordinates of the target node ---*/

        targetIPoint = targetGeometry->vertex[markTarget][iVertex]->GetNode();

        if (!targetGeometry->nodes->GetDomain(targetIPoint)) continue;

        coordI = targetGeometry->nodes->GetCoord(targetIPoint);

        targetGeometry->vertex[markTarget][iVertex]->GetNormal(normal);

        /*--- The value of area computed here includes also portion of boundary belonging to different marker ---*/
        area = GeometryToolbox::Norm(nDim, normal);

        for (iDim = 0; iDim < nDim; iDim++) normal[iDim] /= area;

        for (iDim = 0; iDim < nDim; iDim++) coordI[iDim] = targetGeometry->nodes->GetCoord(targetIPoint, iDim);

        auto dPoint = targetGeometry->nodes->GetGlobalIndex(targetIPoint);
        for (targetIPoint = 0; targetIPoint < nGlobalVertexTarget; targetIPoint++) {
          if (dPoint == targetGlobalPoint[targetIPoint]) break;
        }

        /*--- Build local surface dual mesh for target element ---*/

        nEdgesTarget = targetNLinkedNodes[targetIPoint];

        nNodeTarget = 2 * (nEdgesTarget + 1);

        targetElement = new su2double*[nNodeTarget];
        for (ii = 0; ii < nNodeTarget; ii++) targetElement[ii] = new su2double[nDim];

        nNodeTarget = Build3DSurfaceElement(targetLinkedNodes, targetStartLinkedNodes, targetNLinkedNodes,
                                            targetPointCoord, targetIPoint, targetElement);

        /*--- Brute force to find the closest donor_node ---*/

        mindist = 1E6;
        donorStartIndex = 0;

        for (donorIPoint = 0; donorIPoint < valNGlobalVertexDonor; donorIPoint++) {
          coordJ = donorPointCoord[donorIPoint];

          dist = GeometryToolbox::Distance(nDim, coordI, coordJ);

          if (dist < mindist) {
            mindist = dist;
            donorStartIndex = donorIPoint;
          }

          if (dist == 0.0) {
            donorStartIndex = donorIPoint;
            break;
          }
        }

        donorIPoint = donorStartIndex;

        nEdgesDonor = donorNLinkedNodes[donorIPoint];

        donorElement = new su2double*[2 * nEdgesDonor + 2];
        for (ii = 0; ii < 2 * nEdgesDonor + 2; ii++) donorElement[ii] = new su2double[nDim];

        nNodeDonor = Build3DSurfaceElement(donorLinkedNodes, donorStartLinkedNodes, donorNLinkedNodes, donorPointCoord,
                                           donorIPoint, donorElement);

        area = 0;
        for (ii = 1; ii < nNodeTarget - 1; ii++) {
          for (jj = 1; jj < nNodeDonor - 1; jj++) {
            area += ComputeTriangleIntersection(targetElement[0], targetElement[ii], targetElement[ii + 1],
                                                donorElement[0], donorElement[jj], donorElement[jj + 1], normal);
          }
        }

        for (ii = 0; ii < 2 * nEdgesDonor + 2; ii++) delete[] donorElement[ii];
        delete[] donorElement;

        nDonorPoints = 1;

        /*--- In case the element intersect the target cell update the auxiliary communication data structure ---*/

        coeffVect = new su2double[nDonorPoints];
        donorVect = new unsigned long[nDonorPoints];
        storeProc = new unsigned long[nDonorPoints];

        coeffVect[0] = area;
        donorVect[0] = donorIPoint;
        storeProc[0] = donorProc[donorIPoint];

        alreadyVisitedDonor = new unsigned long[1];

        alreadyVisitedDonor[0] = donorIPoint;
        nAlreadyVisited = 1;
        startVisited = 0;

        areaOld = -1;

        while (area > areaOld) {
          /*
           * - Starting from the closest donor_point, it expands the supermesh by a countour search pattern.
           * - The closest donor element becomes the core, at each iteration a new layer of elements around the core is
           * taken into account
           */

          areaOld = area;

          toVisit = nullptr;
          nToVisit = 0;

          for (iNodeVisited = startVisited; iNodeVisited < nAlreadyVisited; iNodeVisited++) {
            vPoint = alreadyVisitedDonor[iNodeVisited];

            nEdgeVisited = donorNLinkedNodes[vPoint];

            for (iEdgeVisited = 0; iEdgeVisited < nEdgeVisited; iEdgeVisited++) {
              donorIPoint = donorLinkedNodes[donorStartLinkedNodes[vPoint] + iEdgeVisited];

              /*--- Check if the node to visit is already listed in the data structure to avoid double visits ---*/

              check = false;

              for (jj = 0; jj < nAlreadyVisited; jj++) {
                if (donorIPoint == alreadyVisitedDonor[jj]) {
                  check = true;
                  break;
                }
              }

              if (check == 0 && toVisit != nullptr) {
                for (jj = 0; jj < nToVisit; jj++)
                  if (donorIPoint == toVisit[jj]) {
                    check = true;
                    break;
                  }
              }

              if (check == 0) {
                /*--- If the node was not already visited, visit it and list it into data structure ---*/

                tmpVect = new unsigned long[nToVisit + 1];

                for (jj = 0; jj < nToVisit; jj++) tmpVect[jj] = toVisit[jj];
                tmpVect[nToVisit] = donorIPoint;

                delete[] toVisit;

                toVisit = tmpVect;
                tmpVect = nullptr;

                nToVisit++;

                /*--- Find the value of the intersection area between the current donor element and the target element
                 * --- */

                nEdgesDonor = donorNLinkedNodes[donorIPoint];

                donorElement = new su2double*[2 * nEdgesDonor + 2];
                for (ii = 0; ii < 2 * nEdgesDonor + 2; ii++) donorElement[ii] = new su2double[nDim];

                nNodeDonor = Build3DSurfaceElement(donorLinkedNodes, donorStartLinkedNodes, donorNLinkedNodes,
                                                   donorPointCoord, donorIPoint, donorElement);

                tmpArea = 0;
                for (ii = 1; ii < nNodeTarget - 1; ii++)
                  for (jj = 1; jj < nNodeDonor - 1; jj++)
                    tmpArea +=
                        ComputeTriangleIntersection(targetElement[0], targetElement[ii], targetElement[ii + 1],
                                                    donorElement[0], donorElement[jj], donorElement[jj + 1], normal);

                for (ii = 0; ii < 2 * nEdgesDonor + 2; ii++) delete[] donorElement[ii];
                delete[] donorElement;

                /*--- In case the element intersect the target cell update the auxiliary communication data structure
                 * ---*/

                tmpCoeffVect = new su2double[nDonorPoints + 1];
                tmpDonorVect = new unsigned long[nDonorPoints + 1];
                tmpStoreProc = new unsigned long[nDonorPoints + 1];

                for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
                  tmpDonorVect[iDonor] = donorVect[iDonor];
                  tmpCoeffVect[iDonor] = coeffVect[iDonor];
                  tmpStoreProc[iDonor] = storeProc[iDonor];
                }

                tmpCoeffVect[nDonorPoints] = tmpArea;
                tmpDonorVect[nDonorPoints] = donorIPoint;
                tmpStoreProc[nDonorPoints] = donorProc[donorIPoint];

                delete[] donorVect;
                delete[] coeffVect;
                delete[] storeProc;

                donorVect = tmpDonorVect;
                coeffVect = tmpCoeffVect;
                storeProc = tmpStoreProc;

                tmpCoeffVect = nullptr;
                tmpDonorVect = nullptr;
                tmpStoreProc = nullptr;

                nDonorPoints++;

                area += tmpArea;
              }
            }
          }

          /*--- Update auxiliary data structure ---*/

          startVisited = nAlreadyVisited;

          tmpVect = new unsigned long[nAlreadyVisited + nToVisit];

          for (jj = 0; jj < nAlreadyVisited; jj++) tmpVect[jj] = alreadyVisitedDonor[jj];

          for (jj = 0; jj < nToVisit; jj++) tmpVect[nAlreadyVisited + jj] = toVisit[jj];

          delete[] alreadyVisitedDonor;

          alreadyVisitedDonor = tmpVect;

          nAlreadyVisited += nToVisit;

          delete[] toVisit;
        }

        delete[] alreadyVisitedDonor;

        /*--- Set the communication data structure and copy data from the auxiliary vectors ---*/

        targetVertices[markTarget][iVertex].resize(nDonorPoints);

        for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
          targetVertices[markTarget][iVertex].coefficient[iDonor] = coeffVect[iDonor] / area;
          targetVertices[markTarget][iVertex].globalPoint[iDonor] = donorGlobalPoint[donorVect[iDonor]];
          targetVertices[markTarget][iVertex].processor[iDonor] = storeProc[iDonor];
        }

        for (ii = 0; ii < 2 * nEdgesTarget + 2; ii++) delete[] targetElement[ii];
        delete[] targetElement;

        delete[] donorVect;
        donorVect = nullptr;
        delete[] coeffVect;
        coeffVect = nullptr;
        delete[] storeProc;
        storeProc = nullptr;
      }
    }
  }

  delete[] normal;
  delete[] direction;

  delete[] donorVect;
  delete[] coeffVect;
  delete[] storeProc;
}

int CSlidingMesh::Build3DSurfaceElement(const su2vector<unsigned long>& map, const su2vector<unsigned long>& startIndex,
                                        const su2vector<unsigned long>& nNeighbor, su2activematrix const& coord,
                                        unsigned long centralNode, su2double** element) {
  /*--- Given a node "centralNode", this routines reconstruct the vertex centered
   *    surface element around the node and store it into "element" ---*/

  constexpr unsigned short nDim = 3;

  const unsigned long* outerNodes;

  /* --- Store central node as element first point --- */

  for (unsigned short iDim = 0; iDim < nDim; iDim++) element[0][iDim] = coord(centralNode, iDim);

  unsigned long nOuterNodes = nNeighbor[centralNode];

  outerNodes = &map[startIndex[centralNode]];

  // For each neighbor n of centralNode, store <=2 neighbors of centralNode that are neighbors of n.
  su2matrix<int> outerNodesNeighbour(nOuterNodes, 2);
  outerNodesNeighbour = -1;
  // Typically there are exactly 2 such neighbors, and all the neighbors of centralNode can be
  // arranged into a closed chain. However at 1D boundaries of 2D markers, the neighbors might
  // be an open chain, with the two ends having only 1 such neighbor.
  // startNode is a node where we can start to iterate through the chain. I.e. it's any node in
  // case of a closed chain, or one of the two ends in case of an open chain.
  int startNode = 0;
  for (unsigned long iNode = 0; iNode < nOuterNodes; iNode++) {
    int count = 0;  // number of neighboring outer nodes already found
    const unsigned long iPoint = outerNodes[iNode];
    const unsigned long* ptr = &map[startIndex[iPoint]];

    for (unsigned long jNode = 0; jNode < nNeighbor[iPoint]; jNode++) {
      const unsigned long jPoint = ptr[jNode];
      for (unsigned long kNode = 0; kNode < nOuterNodes; kNode++) {
        if (jPoint == outerNodes[kNode] && jPoint != centralNode) {
          outerNodesNeighbour(iNode, count) = static_cast<int>(kNode);
          count++;
          break;
        }
      }
    }
    if (count == 1) startNode = static_cast<int>(iNode);
  }

  /* --- Build element, starts from one outer node and loops along the external edges until the element is reconstructed
   * --- */

  int currentNode = startNode;
  int nextNode = outerNodesNeighbour(currentNode, 0);
  unsigned long iElementNode = 1;

  while (nextNode !=
         -1) {  // We finished iterating through the chain if it is an open chain and we reached the other end.

    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(outerNodes[currentNode], iDim)) / 2.;

    iElementNode++;

    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] =
          (element[0][iDim] + coord[outerNodes[currentNode]][iDim] + coord(outerNodes[nextNode], iDim)) / 3.;
    iElementNode++;

    // "Place the next domino piece in the correct orientation."
    if (outerNodesNeighbour(nextNode, 0) == currentNode) {
      currentNode = nextNode;
      nextNode = outerNodesNeighbour(nextNode, 1);
    } else {
      currentNode = nextNode;
      nextNode = outerNodesNeighbour(nextNode, 0);
    }

    // We finished iterating through the chain if it is closed and we reached the beginning again.
    if (currentNode == startNode) break;
  }

  if (currentNode ==
      startNode) {  // This is a closed element, so add again element 1 to the end of the structure, useful later
    for (unsigned short iDim = 0; iDim < nDim; iDim++) element[iElementNode][iDim] = element[1][iDim];
    iElementNode++;
  } else {
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(outerNodes[currentNode], iDim)) / 2.;
    iElementNode++;
  }

  return static_cast<int>(iElementNode);
}

su2double CSlidingMesh::ComputeLineIntersectionLength(unsigned short nDim, const su2double* a1, const su2double* a2,
                                                      const su2double* b1, const su2double* b2,
                                                      const su2double* direction) {
  /*--- Given 2 segments, each defined by 2 points, it projects them along a given direction
   *    and it computes the length of the segment resulting from their intersection ---*/
  /*--- The algorithm works for both 2D and 3D problems ---*/

  unsigned short iDim;

  su2double dotA2, dotB1, dotB2;

  dotA2 = 0;
  for (iDim = 0; iDim < nDim; iDim++) dotA2 += (a2[iDim] - a1[iDim]) * direction[iDim];

  if (dotA2 >= 0) {
    dotB1 = 0;
    dotB2 = 0;
    for (iDim = 0; iDim < nDim; iDim++) {
      dotB1 += (b1[iDim] - a1[iDim]) * direction[iDim];
      dotB2 += (b2[iDim] - a1[iDim]) * direction[iDim];
    }
  } else {
    dotA2 *= -1;

    dotB1 = 0;
    dotB2 = 0;
    for (iDim = 0; iDim < nDim; iDim++) {
      dotB1 -= (b1[iDim] - a1[iDim]) * direction[iDim];
      dotB2 -= (b2[iDim] - a1[iDim]) * direction[iDim];
    }
  }

  if (dotB1 >= 0 && dotB1 <= dotA2) {
    if (dotB2 < 0) return fabs(dotB1);
    if (dotB2 > dotA2) return fabs(dotA2 - dotB1);

    return fabs(dotB1 - dotB2);
  }

  if (dotB2 >= 0 && dotB2 <= dotA2) {
    if (dotB1 < 0) return fabs(dotB2);
    if (dotB1 > dotA2) return fabs(dotA2 - dotB2);
  }

  if ((dotB1 <= 0 && dotA2 <= dotB2) || (dotB2 <= 0 && dotA2 <= dotB1)) return fabs(dotA2);

  return 0.0;
}

su2double CSlidingMesh::ComputeTriangleIntersection(const su2double* capA1, const su2double* capA2,
                                                    const su2double* capA3, const su2double* capB1,
                                                    const su2double* capB2, const su2double* capB3,
                                                    const su2double* direction) {
  /* --- This routine is ONLY for 3D grids --- */
  /* --- Projects triangle points onto a plane, specified by its normal "Direction", and calls the
   * ComputeIntersectionArea routine --- */

  unsigned short iDim;
  constexpr unsigned short nDim = 3;

  su2double i[3], j[3], k[3];
  su2double a1[3], a2[3], a3[3];
  su2double b1[3], b2[3], b3[3];
  su2double m1, m2;

  /* --- Reference frame is determined by: x = A1A2 y = x ^ ( -direction ) --- */

  for (iDim = 0; iDim < 3; iDim++) {
    a1[iDim] = 0;
    a2[iDim] = 0;
    a3[iDim] = 0;

    b1[iDim] = 0;
    b2[iDim] = 0;
    b3[iDim] = 0;
  }

  m1 = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    k[iDim] = direction[iDim];

    m1 += k[iDim] * k[iDim];
  }

  for (iDim = 0; iDim < nDim; iDim++) k[iDim] /= sqrt(m1);

  m2 = 0;
  for (iDim = 0; iDim < nDim; iDim++) m2 += (capA2[iDim] - capA1[iDim]) * k[iDim];

  m1 = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    i[iDim] = (capA2[iDim] - capA1[iDim]) - m2 * k[iDim];
    m1 += i[iDim] * i[iDim];
  }

  for (iDim = 0; iDim < nDim; iDim++) i[iDim] /= sqrt(m1);

  // Cross product to find Y
  j[0] = k[1] * i[2] - k[2] * i[1];
  j[1] = -(k[0] * i[2] - k[2] * i[0]);
  j[2] = k[0] * i[1] - k[1] * i[0];

  /* --- Project all points on the plane specified by direction and change their reference frame taking capA1 as origin
   * ---
   */

  for (iDim = 0; iDim < nDim; iDim++) {
    a2[0] += (capA2[iDim] - capA1[iDim]) * i[iDim];
    a2[1] += (capA2[iDim] - capA1[iDim]) * j[iDim];
    a2[2] += (capA2[iDim] - capA1[iDim]) * k[iDim];

    a3[0] += (capA3[iDim] - capA1[iDim]) * i[iDim];
    a3[1] += (capA3[iDim] - capA1[iDim]) * j[iDim];
    a3[2] += (capA3[iDim] - capA1[iDim]) * k[iDim];

    b1[0] += (capB1[iDim] - capA1[iDim]) * i[iDim];
    b1[1] += (capB1[iDim] - capA1[iDim]) * j[iDim];
    b1[2] += (capB1[iDim] - capA1[iDim]) * k[iDim];

    b2[0] += (capB2[iDim] - capA1[iDim]) * i[iDim];
    b2[1] += (capB2[iDim] - capA1[iDim]) * j[iDim];
    b2[2] += (capB2[iDim] - capA1[iDim]) * k[iDim];

    b3[0] += (capB3[iDim] - capA1[iDim]) * i[iDim];
    b3[1] += (capB3[iDim] - capA1[iDim]) * j[iDim];
    b3[2] += (capB3[iDim] - capA1[iDim]) * k[iDim];
  }

  /*--- Compute intersection area ---*/

  return ComputeIntersectionArea(a1, a2, a3, b1, b2, b3);
}

su2double CSlidingMesh::ComputeIntersectionArea(const su2double* p1, const su2double* p2, const su2double* p3,
                                                const su2double* q1, const su2double* q2, const su2double* q3) {
  /* --- This routines computes the area of the polygonal element generated by the superimposition of 2 planar triangle
   * --- */
  /* --- The 2 triangle must lie on the same plane --- */

  unsigned short iDim, nPoints = 0, i, j, k;
  unsigned short minThetaIndex;

  su2double points[16][2], intersectionPoint[2], theta[6];
  su2double triangleP[4][2], triangleQ[4][2];
  su2double area, det, dot1, dot2, dtmp, minTheta;

  constexpr unsigned short nDim = 2;

  for (iDim = 0; iDim < nDim; iDim++) {
    triangleP[0][iDim] = 0;
    triangleP[1][iDim] = p2[iDim] - p1[iDim];
    triangleP[2][iDim] = p3[iDim] - p1[iDim];
    triangleP[3][iDim] = 0;

    triangleQ[0][iDim] = q1[iDim] - p1[iDim];
    triangleQ[1][iDim] = q2[iDim] - p1[iDim];
    triangleQ[2][iDim] = q3[iDim] - p1[iDim];
    triangleQ[3][iDim] = q1[iDim] - p1[iDim];
  }

  for (j = 0; j < 3; j++) {
    if (CheckPointInsideTriangle(triangleP[j], triangleQ[0], triangleQ[1], triangleQ[2])) {
      // Then p1 is also inside triangle Q, so store it
      for (iDim = 0; iDim < nDim; iDim++) points[nPoints][iDim] = triangleP[j][iDim];

      nPoints++;
    }
  }

  for (j = 0; j < 3; j++) {
    if (CheckPointInsideTriangle(triangleQ[j], triangleP[0], triangleP[1], triangleP[2])) {
      // Then q1 is also inside triangle P, so store it
      for (iDim = 0; iDim < nDim; iDim++) points[nPoints][iDim] = triangleQ[j][iDim];

      nPoints++;
    }
  }

  // Compute all edge intersections

  for (j = 0; j < 3; j++) {
    for (i = 0; i < 3; i++) {
      det = (triangleP[j][0] - triangleP[j + 1][0]) * (triangleQ[i][1] - triangleQ[i + 1][1]) -
            (triangleP[j][1] - triangleP[j + 1][1]) * (triangleQ[i][0] - triangleQ[i + 1][0]);

      if (det != 0.0) {
        ComputeLineIntersectionPoint(triangleP[j], triangleP[j + 1], triangleQ[i], triangleQ[i + 1], intersectionPoint);

        dot1 = 0;
        dot2 = 0;
        for (iDim = 0; iDim < nDim; iDim++) {
          dot1 += (triangleP[j][iDim] - intersectionPoint[iDim]) * (triangleP[j + 1][iDim] - intersectionPoint[iDim]);
          dot2 += (triangleQ[i][iDim] - intersectionPoint[iDim]) * (triangleQ[i + 1][iDim] - intersectionPoint[iDim]);
        }

        if (dot1 <= 0 && dot2 <= 0) {  // It found one intersection

          // Store temporarily the intersection point

          for (iDim = 0; iDim < nDim; iDim++) points[nPoints][iDim] = intersectionPoint[iDim];

          nPoints++;
        }
      }
    }
  }

  // Remove double points, if any

  for (i = 0; i < nPoints; i++) {
    for (j = i + 1; j < nPoints; j++) {
      if (points[j][0] == points[i][0] && points[j][1] == points[i][1]) {
        for (k = j; k < nPoints - 1; k++) {
          points[k][0] = points[k + 1][0];
          points[k][1] = points[k + 1][1];
        }
        nPoints--;
        j--;
      }
    }
  }

  // Re-order nodes

  for (i = 1; i < nPoints; i++) {  // Change again reference frame
    for (iDim = 0; iDim < nDim; iDim++) points[i][iDim] -= points[0][iDim];

    // Compute polar azimuth for each node but the first
    theta[i] = atan2(points[i][1], points[i][0]);
  }

  for (iDim = 0; iDim < nDim; iDim++) points[0][iDim] = 0;

  for (i = 1; i < nPoints; i++) {
    minTheta = theta[i];
    minThetaIndex = 0;

    for (j = i + 1; j < nPoints; j++) {
      if (theta[j] < minTheta) {
        minTheta = theta[j];
        minThetaIndex = j;
      }
    }

    if (minThetaIndex != 0) {
      dtmp = theta[i];
      theta[i] = theta[minThetaIndex];
      theta[minThetaIndex] = dtmp;

      dtmp = points[i][0];
      points[i][0] = points[minThetaIndex][0];
      points[minThetaIndex][0] = dtmp;

      dtmp = points[i][1];
      points[i][1] = points[minThetaIndex][1];
      points[minThetaIndex][1] = dtmp;
    }
  }

  // compute area using cross product rule, points position are referred to the
  // 2-dimensional, local, reference frame centered in points[0]

  area = 0;

  if (nPoints > 2) {
    for (i = 1; i < nPoints - 1; i++) {
      // Ax*By
      area += (points[i][0] - points[0][0]) * (points[i + 1][1] - points[0][1]);

      // Ay*Bx
      area -= (points[i][1] - points[0][1]) * (points[i + 1][0] - points[0][0]);
    }
  }

  return fabs(area) / 2;
}

void CSlidingMesh::ComputeLineIntersectionPoint(const su2double* a1, const su2double* a2, const su2double* b1,
                                                const su2double* b2, su2double* intersectionPoint) {
  /* --- Uses determinant rule to compute the intersection point between 2 straight segments --- */
  /* This works only for lines on a 2D plane, a1, a2 and b1, b2 are respectively the head and the tail points of each
   * segment, since they're on a 2D plane they are defined by a 2-elements array containing their coordinates */

  su2double det;

  det = (a1[0] - a2[0]) * (b1[1] - b2[1]) - (a1[1] - a2[1]) * (b1[0] - b2[0]);

  if (det != 0.0) {  // else there is no intersection point
    intersectionPoint[0] =
        ((a1[0] * a2[1] - a1[1] * a2[0]) * (b1[0] - b2[0]) - (b1[0] * b2[1] - b1[1] * b2[0]) * (a1[0] - a2[0])) / det;
    intersectionPoint[1] =
        ((a1[0] * a2[1] - a1[1] * a2[0]) * (b1[1] - b2[1]) - (b1[0] * b2[1] - b1[1] * b2[0]) * (a1[1] - a2[1])) / det;
  }
}

bool CSlidingMesh::CheckPointInsideTriangle(const su2double* point, const su2double* t1, const su2double* t2,
                                            const su2double* t3) {
  /* --- Check whether a point "Point" lies inside or outside a triangle defined by 3 points "T1", "T2", "T3" --- */
  /* For each edge it checks on which side the point lies:
   * - Computes the unit vector pointing at the internal side of the edge
   * - Comutes the vector that connects the point to a point along the edge
   * - If the dot product is positive it means that the point is on the internal side of the edge
   * - If the check is positive for all the 3 edges, then the point lies within the triangle
   */

  unsigned short iDim, check = 0;

  su2double vect1[2], vect2[2], r[2];
  su2double dot;

  constexpr unsigned short nDim = 2;

  /* --- Check first edge --- */

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    vect1[iDim] = t3[iDim] - t1[iDim];  // vec 1 is aligned to the edge
    vect2[iDim] = t2[iDim] - t1[iDim];  // vect 2 is the vector connecting one edge point to the third triangle vertex

    r[iDim] = point[iDim] - t1[iDim];  // Connects point to vertex t1

    dot += vect2[iDim] * vect2[iDim];
  }
  dot = sqrt(dot);

  for (iDim = 0; iDim < nDim; iDim++) vect2[iDim] /= dot;

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * vect2[iDim];

  for (iDim = 0; iDim < nDim; iDim++)
    vect1[iDim] = t3[iDim] - (t1[iDim] + dot * vect2[iDim]);  // Computes the inward unit vector

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++)  // Checs that the point lies on the internal plane
    dot += vect1[iDim] * r[iDim];

  if (dot >= 0) check++;

  /* --- Check second edge --- */

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    vect1[iDim] = t1[iDim] - t2[iDim];
    vect2[iDim] = t3[iDim] - t2[iDim];

    r[iDim] = point[iDim] - t2[iDim];

    dot += vect2[iDim] * vect2[iDim];
  }
  dot = sqrt(dot);

  for (iDim = 0; iDim < nDim; iDim++) vect2[iDim] /= dot;

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * vect2[iDim];

  for (iDim = 0; iDim < nDim; iDim++) vect1[iDim] = t1[iDim] - (t2[iDim] + dot * vect2[iDim]);

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * r[iDim];

  if (dot >= 0) check++;

  /* --- Check third edge --- */

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    vect1[iDim] = t2[iDim] - t3[iDim];
    vect2[iDim] = t1[iDim] - t3[iDim];

    r[iDim] = point[iDim] - t3[iDim];

    dot += vect2[iDim] * vect2[iDim];
  }
  dot = sqrt(dot);

  for (iDim = 0; iDim < nDim; iDim++) vect2[iDim] /= dot;

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * vect2[iDim];

  for (iDim = 0; iDim < nDim; iDim++) vect1[iDim] = t2[iDim] - (t3[iDim] + dot * vect2[iDim]);

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * r[iDim];

  if (dot >= 0) check++;

  return (check == 3);
}
