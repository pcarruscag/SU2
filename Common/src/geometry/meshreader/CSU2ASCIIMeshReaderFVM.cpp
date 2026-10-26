/*!
 * \file CSU2ASCIIMeshReaderFVM.cpp
 * \brief Reads a native SU2 ASCII grid into linear partitions for the
 *        finite volume solver (FVM).
 * \author T. Economon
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

#include "../../../include/geometry/meshreader/CSU2ASCIIMeshReaderFVM.hpp"

CSU2ASCIIMeshReaderFVM::CSU2ASCIIMeshReaderFVM(CConfig* valConfig, unsigned short iZone, unsigned short nZone)
    : CSU2ASCIIMeshReaderBase(valConfig, iZone, nZone) {
  actuatorDisk = (((config->GetnMarkerActDiskInlet() != 0) || (config->GetnMarkerActDiskOutlet() != 0)) &&
                  ((config->GetKindSU2() == Su2Component::SU2_CFD) ||
                   ((config->GetKindSU2() == Su2Component::SU2_DEF) && (config->GetActDiskSU2DEF()))));
  if (config->GetActDiskDoubleSurface()) actuatorDisk = false;

  /* Read the basic metadata and perform some basic error checks. */
  const auto trySinglePass = !actuatorDisk;

  if (ReadMetadata(trySinglePass, valConfig)) {
    /* The file contents were read together with the metadata. */
    return;
  }

  /* If the mesh contains an actuator disk as a single surface,
   we need to first split the surface into repeated points and update
   the connectivity for each element touching the surface. */
  if (actuatorDisk) SplitActuatorDiskSurface();

  /* Read and store the points, interior elements, and surface elements.
   We store only the points and interior elements on our rank's linear
   partition, but the master stores the entire set of surface connectivity. */

  meshFile.open(meshFilename);
  FastForwardToMyZone();

  for (auto section : sectionOrder) {
    switch (section) {
      case FileSection::ELEMENTS:
        ReadVolumeElementConnectivity();
        break;
      case FileSection::POINTS:
        ReadPointCoordinates();
        break;
      case FileSection::MARKERS:
        ReadSurfaceElementConnectivity();
        break;
    }
  }
  meshFile.close();

  /*--- Duplicate some markers if requested. ---*/
  CopyMarkers(valConfig->GetMarkerCreateCopy());
}

CSU2ASCIIMeshReaderFVM::~CSU2ASCIIMeshReaderFVM() = default;

void CSU2ASCIIMeshReaderFVM::SplitActuatorDiskSurface() {
  /*--- Actuator disk preprocesing ---*/

  bool inElem, perimeter;
  unsigned long counter = 0;
  xloc = 0.0;
  yloc = 0.0;
  zloc = 0.0;
  unsigned long nElemBound;

  vector<unsigned long long> edgeBegin, edgeEnd;

  unsigned long auxEdge, iEdge, jEdge, nEdges, nPointVolume;
  unsigned long long firstEdgeIndex, secondEdgeIndex;

  vector<unsigned long> connectivity(N_POINTS_HEXAHEDRON, 0);
  vector<unsigned long> actDiskPointFrontInv(numberOfGlobalPoints);
  vector<unsigned long> actDiskPointFront;
  vector<unsigned long> volumePoint;
  vector<unsigned long> perimeterPoint;

  actDiskNewPoints = 0;

  /* Note this routine is hard-coded to split for only one actuator disk
   boundary. Throw an error otherwise. */
  if (config->GetnMarkerActDiskInlet() > 1) {
    SU2_MPI::Error(string("Current implementation can only split a single actuator disk.") +
                       string(" \n Remove disks or re-export your mesh with double surfaces (repeated points)."),
                   CURRENT_FUNCTION);
  }

  /*--- Open grid file ---*/

  meshFile.open(meshFilename);
  FastForwardToMyZone();

  /*--- Read grid file with format SU2 ---*/

  string textLine;
  string::size_type position;
  while (getline(meshFile, textLine)) {
    position = textLine.find("NMARK=", 0);
    if (position != string::npos) {
      for (unsigned short iMarker = 0; iMarker < numberOfMarkers; iMarker++) {
        getline(meshFile, textLine);
        textLine.erase(0, 11);
        string::size_type position;
        for (unsigned short iChar = 0; iChar < 20; iChar++) {
          position = textLine.find(' ', 0);
          if (position != string::npos) textLine.erase(position, 1);
          position = textLine.find('\r', 0);
          if (position != string::npos) textLine.erase(position, 1);
          position = textLine.find('\n', 0);
          if (position != string::npos) textLine.erase(position, 1);
        }
        string markerTag = textLine;

        getline(meshFile, textLine);
        textLine.erase(0, 13);
        nElemBound = atoi(textLine.c_str());

        if (markerTag != config->GetMarkerActDiskInletTagBound(0)) {
          for (unsigned long iElemBound = 0; iElemBound < nElemBound; iElemBound++) {
            getline(meshFile, textLine);
          }
        } else {
          if (rank == MASTER_NODE)
            cout << "Splitting the surface " << markerTag << "( " << nElemBound << " boundary elements )." << endl;

          /*--- Create a list of edges ---*/

          for (unsigned long iElemBound = 0; iElemBound < nElemBound; iElemBound++) {
            getline(meshFile, textLine);

            unsigned short vtkType;
            istringstream boundLine(textLine);
            boundLine >> vtkType;

            switch (vtkType) {
              case LINE:
                boundLine >> connectivity[0];
                boundLine >> connectivity[1];

                edgeBegin.push_back(connectivity[0]);
                edgeEnd.push_back(connectivity[1]);
                break;
              case TRIANGLE:
                boundLine >> connectivity[0];
                boundLine >> connectivity[1];
                boundLine >> connectivity[2];
                edgeBegin.push_back(connectivity[0]);
                edgeEnd.push_back(connectivity[1]);
                edgeBegin.push_back(connectivity[1]);
                edgeEnd.push_back(connectivity[2]);
                edgeBegin.push_back(connectivity[2]);
                edgeEnd.push_back(connectivity[0]);
                break;
              case QUADRILATERAL:
                boundLine >> connectivity[0];
                boundLine >> connectivity[1];
                boundLine >> connectivity[2];
                boundLine >> connectivity[3];
                edgeBegin.push_back(connectivity[0]);
                edgeEnd.push_back(connectivity[1]);
                edgeBegin.push_back(connectivity[1]);
                edgeEnd.push_back(connectivity[2]);
                edgeBegin.push_back(connectivity[2]);
                edgeEnd.push_back(connectivity[3]);
                edgeBegin.push_back(connectivity[3]);
                edgeEnd.push_back(connectivity[0]);
                break;
            }
          }

          /*--- Set the total number of edges ---*/

          nEdges = edgeBegin.size();

          /*--- Sort edges based on local point index, first index is always the largest ---*/

          for (iEdge = 0; iEdge < nEdges; iEdge++) {
            if (edgeEnd[iEdge] < edgeBegin[iEdge]) {
              auxEdge = edgeEnd[iEdge];
              edgeEnd[iEdge] = edgeBegin[iEdge];
              edgeBegin[iEdge] = auxEdge;
            }
          }

          /*--- Bubble sort of the points based on the first index   ---*/

          for (iEdge = 0; iEdge < nEdges; iEdge++) {
            for (jEdge = iEdge + 1; jEdge < nEdges; jEdge++) {
              firstEdgeIndex = edgeBegin[jEdge] << 31;
              firstEdgeIndex += edgeEnd[jEdge];

              secondEdgeIndex = edgeBegin[iEdge] << 31;
              secondEdgeIndex += edgeEnd[iEdge];

              if (firstEdgeIndex <= secondEdgeIndex) {
                auxEdge = edgeBegin[iEdge];
                edgeBegin[iEdge] = edgeBegin[jEdge];
                edgeBegin[jEdge] = auxEdge;
                auxEdge = edgeEnd[iEdge];
                edgeEnd[iEdge] = edgeEnd[jEdge];
                edgeEnd[jEdge] = auxEdge;
              }
            }
          }

          if (dimension == 3) {
            /*--- Check the begning of the list ---*/

            if ((edgeBegin[0] != edgeBegin[1]) || (edgeEnd[0] != edgeEnd[1])) {
              perimeterPoint.push_back(edgeBegin[0]);
              perimeterPoint.push_back(edgeEnd[0]);
            }

            for (iEdge = 1; iEdge < nEdges - 1; iEdge++) {
              bool check1 = (edgeBegin[iEdge] != edgeBegin[iEdge - 1]) || (edgeEnd[iEdge] != edgeEnd[iEdge - 1]);
              bool check2 = (edgeBegin[iEdge] != edgeBegin[iEdge + 1]) || (edgeEnd[iEdge] != edgeEnd[iEdge + 1]);
              if ((check1 && check2)) {
                perimeterPoint.push_back(edgeBegin[iEdge]);
                perimeterPoint.push_back(edgeEnd[iEdge]);
              }
            }

            /*--- Check the  end of the list ---*/

            if ((edgeBegin[nEdges - 1] != edgeBegin[nEdges - 2]) || (edgeEnd[nEdges - 1] != edgeEnd[nEdges - 2])) {
              perimeterPoint.push_back(edgeBegin[nEdges - 1]);
              perimeterPoint.push_back(edgeEnd[nEdges - 1]);
            }

          } else {
            /*--- Create a list with all the points ---*/

            for (iEdge = 0; iEdge < nEdges; iEdge++) {
              actDiskPointFront.push_back(edgeBegin[iEdge]);
              actDiskPointFront.push_back(edgeEnd[iEdge]);
            }

            sort(actDiskPointFront.begin(), actDiskPointFront.end());
            auto it = unique(actDiskPointFront.begin(), actDiskPointFront.end());
            actDiskPointFront.resize(it - actDiskPointFront.begin());

            /*--- Check the begning of the list ---*/

            if (!(actDiskPointFront[0] == actDiskPointFront[1])) {
              perimeterPoint.push_back(actDiskPointFront[0]);
            }

            for (unsigned long iPoint = 1; iPoint < actDiskPointFront.size() - 1; iPoint++) {
              bool check1 = !((actDiskPointFront[iPoint] == actDiskPointFront[iPoint - 1]));
              bool check2 = !((actDiskPointFront[iPoint] == actDiskPointFront[iPoint + 1]));
              if ((check1 && check2)) {
                perimeterPoint.push_back(actDiskPointFront[iEdge]);
              }
            }

            /*--- Check the  end of the list ---*/

            if (!((edgeBegin[actDiskPointFront.size() - 1] == edgeBegin[actDiskPointFront.size() - 2]))) {
              perimeterPoint.push_back(actDiskPointFront[actDiskPointFront.size() - 1]);
            }

            actDiskPointFront.clear();
          }

          vector<unsigned long>::iterator it;
          sort(perimeterPoint.begin(), perimeterPoint.end());
          it = unique(perimeterPoint.begin(), perimeterPoint.end());
          perimeterPoint.resize(it - perimeterPoint.begin());

          for (iEdge = 0; iEdge < nEdges; iEdge++) {
            perimeter = false;
            for (unsigned long iPoint = 0; iPoint < perimeterPoint.size(); iPoint++) {
              if (edgeBegin[iEdge] == perimeterPoint[iPoint]) {
                perimeter = true;
                break;
              }
            }

            if (!perimeter) actDiskPointFront.push_back(edgeBegin[iEdge]);

            perimeter = false;
            for (unsigned long iPoint = 0; iPoint < perimeterPoint.size(); iPoint++) {
              if (edgeEnd[iEdge] == perimeterPoint[iPoint]) {
                perimeter = true;
                break;
              }
            }

            if (!perimeter) actDiskPointFront.push_back(edgeEnd[iEdge]);
          }

          /*--- Sort, and remove repeated points from the disk list of points ---*/

          sort(actDiskPointFront.begin(), actDiskPointFront.end());
          it = unique(actDiskPointFront.begin(), actDiskPointFront.end());
          actDiskPointFront.resize(it - actDiskPointFront.begin());
          actDiskNewPoints = actDiskPointFront.size();

          if (rank == MASTER_NODE)
            cout << "Splitting the surface " << markerTag << "( " << actDiskPointFront.size() << " internal points )."
                 << endl;

          /*--- Create a map from original point to the new ones (back plane) ---*/

          actDiskPointBack.resize(numberOfGlobalPoints);
          actDiskBool.resize(numberOfGlobalPoints);

          for (unsigned long iPoint = 0; iPoint < numberOfGlobalPoints; iPoint++) {
            actDiskBool[iPoint] = false;
            actDiskPointBack[iPoint] = 0;
          }

          unsigned long kPoint = numberOfGlobalPoints;
          for (unsigned long iPoint = 0; iPoint < actDiskPointFront.size(); iPoint++) {
            actDiskPointFrontInv[actDiskPointFront[iPoint]] = iPoint;
            actDiskBool[actDiskPointFront[iPoint]] = true;
            actDiskPointBack[actDiskPointFront[iPoint]] = kPoint;
            kPoint++;
          }
        }
      }
      break;
    }
  }

  meshFile.close();

  /*--- Store the coordinates of the new points ---*/

  coordXActDisk.resize(actDiskNewPoints);
  coordYActDisk.resize(actDiskNewPoints);
  coordZActDisk.resize(actDiskNewPoints);

  /* Open the mesh file again to read the coordinates of the new points. */

  meshFile.open(meshFilename);
  FastForwardToMyZone();

  while (getline(meshFile, textLine)) {
    position = textLine.find("NPOIN=", 0);
    if (position != string::npos) {
      for (unsigned long iPoint = 0; iPoint < numberOfGlobalPoints; iPoint++) {
        getline(meshFile, textLine);
        istringstream pointLine(textLine);

        su2double coords[3] = {0.0, 0.0, 0.0};
        if (dimension == 2) {
          pointLine >> coords[0];
          pointLine >> coords[1];
        } else {
          pointLine >> coords[0];
          pointLine >> coords[1];
          pointLine >> coords[2];
        }

        /*--- Compute the CG of the actuator disk surface ---*/

        if (actDiskBool[iPoint]) {
          coordXActDisk[actDiskPointFrontInv[iPoint]] = coords[0];
          coordYActDisk[actDiskPointFrontInv[iPoint]] = coords[1];
          xloc += coords[0];
          yloc += coords[1];
          if (dimension == 3) {
            coordZActDisk[actDiskPointFrontInv[iPoint]] = coords[2];
            zloc += coords[2];
          }
          counter++;
        }
      }
    }

    /*--- Locate and tag points that touch the actuator disk surface. ---*/

    position = textLine.find("NELEM=", 0);
    if (position != string::npos) {
      for (unsigned long iElem = 0; iElem < numberOfGlobalElements; iElem++) {
        getline(meshFile, textLine);
        istringstream elemLine(textLine);

        unsigned short vtkType;
        elemLine >> vtkType;

        switch (vtkType) {
          case TRIANGLE:
            elemLine >> connectivity[0];
            elemLine >> connectivity[1];
            elemLine >> connectivity[2];
            inElem = false;
            for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_TRIANGLE); i++) {
              if (actDiskBool[connectivity[i]]) {
                inElem = true;
                break;
              }
            }
            if (inElem) {
              for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_TRIANGLE); i++) {
                volumePoint.push_back(connectivity[i]);
              }
            }
            break;
          case QUADRILATERAL:
            elemLine >> connectivity[0];
            elemLine >> connectivity[1];
            elemLine >> connectivity[2];
            elemLine >> connectivity[3];
            inElem = false;
            for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_QUADRILATERAL); i++) {
              if (actDiskBool[connectivity[i]]) {
                inElem = true;
                break;
              }
            }
            if (inElem) {
              for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_QUADRILATERAL); i++) {
                volumePoint.push_back(connectivity[i]);
              }
            }
            break;
          case TETRAHEDRON:
            elemLine >> connectivity[0];
            elemLine >> connectivity[1];
            elemLine >> connectivity[2];
            elemLine >> connectivity[3];
            inElem = false;
            for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_TETRAHEDRON); i++) {
              if (actDiskBool[connectivity[i]]) {
                inElem = true;
                break;
              }
            }
            if (inElem) {
              for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_TETRAHEDRON); i++) {
                volumePoint.push_back(connectivity[i]);
              }
            }
            break;
          case HEXAHEDRON:
            elemLine >> connectivity[0];
            elemLine >> connectivity[1];
            elemLine >> connectivity[2];
            elemLine >> connectivity[3];
            elemLine >> connectivity[4];
            elemLine >> connectivity[5];
            elemLine >> connectivity[6];
            elemLine >> connectivity[7];
            inElem = false;
            for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_HEXAHEDRON); i++) {
              if (actDiskBool[connectivity[i]]) {
                inElem = true;
                break;
              }
            }
            if (inElem) {
              for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_HEXAHEDRON); i++) {
                volumePoint.push_back(connectivity[i]);
              }
            }
            break;
          case PRISM:
            elemLine >> connectivity[0];
            elemLine >> connectivity[1];
            elemLine >> connectivity[2];
            elemLine >> connectivity[3];
            elemLine >> connectivity[4];
            elemLine >> connectivity[5];
            inElem = false;
            for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_PRISM); i++) {
              if (actDiskBool[connectivity[i]]) {
                inElem = true;
                break;
              }
            }
            if (inElem) {
              for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_PRISM); i++) {
                volumePoint.push_back(connectivity[i]);
              }
            }
            break;
          case PYRAMID:
            elemLine >> connectivity[0];
            elemLine >> connectivity[1];
            elemLine >> connectivity[2];
            elemLine >> connectivity[3];
            elemLine >> connectivity[4];
            inElem = false;
            for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_PYRAMID); i++) {
              if (actDiskBool[connectivity[i]]) {
                inElem = true;
                break;
              }
            }
            if (inElem) {
              for (unsigned long i = 0; i < static_cast<unsigned long>(N_POINTS_PYRAMID); i++) {
                volumePoint.push_back(connectivity[i]);
              }
            }
            break;
        }
      }
    }
  }

  meshFile.close();

  /*--- Compute the CG of the surface ---*/

  xloc /= su2double(counter);
  yloc /= su2double(counter);
  zloc /= su2double(counter);

  /*--- Sort and remove repeated points from the disk list of points. ---*/

  vector<unsigned long>::iterator it;
  sort(volumePoint.begin(), volumePoint.end());
  it = unique(volumePoint.begin(), volumePoint.end());
  volumePoint.resize(it - volumePoint.begin());
  nPointVolume = volumePoint.size();

  /*--- Prepare some class data vectors for storage. ---*/

  coordXVolumePoint.resize(nPointVolume);
  coordYVolumePoint.resize(nPointVolume);
  coordZVolumePoint.resize(nPointVolume);
  volumePointInv.resize(numberOfGlobalPoints);

  vector<bool> mapVolumePointBool(numberOfGlobalPoints);
  for (unsigned long iPoint = 0; iPoint < numberOfGlobalPoints; iPoint++) {
    mapVolumePointBool[iPoint] = false;
  }

  for (unsigned long iPoint = 0; iPoint < nPointVolume; iPoint++) {
    mapVolumePointBool[volumePoint[iPoint]] = true;
    volumePointInv[volumePoint[iPoint]] = iPoint;
  }

  /*--- Store the coordinates of all the surface and volume
   points that touch the actuator disk ---*/

  meshFile.open(meshFilename);
  FastForwardToMyZone();

  while (getline(meshFile, textLine)) {
    position = textLine.find("NPOIN=", 0);
    if (position != string::npos) {
      for (unsigned long iPoint = 0; iPoint < numberOfGlobalPoints; iPoint++) {
        getline(meshFile, textLine);
        istringstream pointLine(textLine);
        su2double coords[3] = {0.0, 0.0, 0.0};
        if (dimension == 2) {
          pointLine >> coords[0];
          pointLine >> coords[1];
        } else {
          pointLine >> coords[0];
          pointLine >> coords[1];
          pointLine >> coords[2];
        }

        if (mapVolumePointBool[iPoint]) {
          coordXVolumePoint[volumePointInv[iPoint]] = coords[0];
          coordYVolumePoint[volumePointInv[iPoint]] = coords[1];
          if (dimension == 3) {
            coordZVolumePoint[volumePointInv[iPoint]] = coords[2];
          }
        }
      }
      break;
    }
  }

  /* Lastly, increment the total number of points in order to add the
   new repeated points on the actuator disk. We also increment the
   number of markers by one. */
  numberOfGlobalPoints += actDiskNewPoints;
  numberOfMarkers++;

  meshFile.close();
}
