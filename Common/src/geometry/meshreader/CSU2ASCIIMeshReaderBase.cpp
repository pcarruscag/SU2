/*!
 * \file CSU2ASCIIMeshReaderBase.cpp
 * \brief Helper class for the reading of a native SU2 ASCII grid file.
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

#include "../../../include/toolboxes/CLinearPartitioner.hpp"
#include "../../../include/geometry/meshreader/CSU2ASCIIMeshReaderBase.hpp"

CSU2ASCIIMeshReaderBase::CSU2ASCIIMeshReaderBase(CConfig* valConfig, unsigned short iZone, unsigned short nZone)
    : CSU2MeshReaderBase(valConfig, iZone, nZone) {}

CSU2ASCIIMeshReaderBase::~CSU2ASCIIMeshReaderBase(void) = default;

bool CSU2ASCIIMeshReaderBase::ReadMetadata(const bool singlePass, CConfig* config) {
  const bool harmonicBalance = config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE;
  const bool multizoneFile = config->GetMultizoneMesh();

  /*--- Open grid file ---*/

  meshFile.open(meshFilename);
  if (meshFile.fail()) {
    SU2_MPI::Error(
        "Error opening SU2 ASCII grid.\n"
        "Check that the file exists.",
        CURRENT_FUNCTION);
  }

  /*--- If more than one, find the curent zone in the mesh file. ---*/

  string textLine;
  if ((nZones > 1 && multizoneFile) || harmonicBalance) {
    if (harmonicBalance) {
      if (rank == MASTER_NODE) cout << "Reading time instance " << config->GetiInst() + 1 << "." << endl;
    } else {
      bool foundZone = false;
      while (getline(meshFile, textLine)) {
        /*--- Search for the current domain ---*/
        if (textLine.find("IZONE=", 0) != string::npos) {
          textLine.erase(0, 6);
          unsigned short jZone = atoi(textLine.c_str());
          if (jZone == myZone + 1) {
            if (rank == MASTER_NODE) cout << "Reading zone " << myZone << " from native SU2 ASCII mesh." << endl;
            foundZone = true;
            break;
          }
        }
      }
      if (!foundZone) {
        SU2_MPI::Error(
            "Could not find the IZONE= keyword or the zone contents.\n"
            "Check the SU2 ASCII file format.",
            CURRENT_FUNCTION);
      }
    }
  }

  /*--- Read the metadata: problem dimension, offsets for angle
   of attack and angle of sideslip, global points, global elements,
   and number of markers. Perform error checks as we go. ---*/

  bool foundNDIME = false, foundNPOIN = false;
  bool foundNELEM = false, foundNMARK = false;

  int currentSectionIdx = 0;
  bool singlePassActive = false;

  while (getline(meshFile, textLine)) {
    /*--- Read the dimension of the problem ---*/

    if (!foundNDIME && textLine.find("NDIME=", 0) != string::npos) {
      textLine.erase(0, 6);
      dimension = atoi(textLine.c_str());
      foundNDIME = true;
      continue;
    }

    /*--- The AoA and AoS offset values are optional. ---*/

    if (textLine.find("AOA_OFFSET=", 0) != string::npos) {
      textLine.erase(0, 11);
      su2double aoAOffset = atof(textLine.c_str());

      /*--- The offset is in deg ---*/
      const su2double aoACurrent = config->GetAoA() + aoAOffset;
      config->SetAoAOffset(aoAOffset);
      config->SetAoA(aoACurrent);

      if (aoAOffset != 0.0) {
        if (!config->GetDiscardInFiles()) {
          cout << "WARNING: AoA in the config file (" << config->GetAoA() << " deg.) +\n";
          cout << "         AoA offset in mesh file (" << aoAOffset << " deg.) = " << aoACurrent << " deg." << endl;
        } else {
          cout << "WARNING: Discarding the AoA offset in the mesh file." << endl;
        }
      }
      continue;
    }

    if (textLine.find("AOS_OFFSET=", 0) != string::npos) {
      textLine.erase(0, 11);
      su2double aoSOffset = atof(textLine.c_str());

      /*--- The offset is in deg ---*/
      const su2double aoSCurrent = config->GetAoS() + aoSOffset;
      config->SetAoSOffset(aoSOffset);
      config->SetAoS(aoSCurrent);

      if (aoSOffset != 0.0) {
        if (!config->GetDiscardInFiles()) {
          cout << "WARNING: AoS in the config file (" << config->GetAoS() << " deg.) +\n";
          cout << "         AoS offset in mesh file (" << aoSOffset << " deg.) = " << aoSCurrent << " deg." << endl;
        } else {
          cout << "WARNING: Discarding the AoS offset in the mesh file." << endl;
        }
      }
      continue;
    }

    if (!foundNPOIN && textLine.find("NPOIN=", 0) != string::npos) {
      textLine.erase(0, 6);
      numberOfGlobalPoints = atoi(textLine.c_str());

      /* If the points were found first, read them, otherwise just consume the lines. */
      if (singlePass && foundNDIME && currentSectionIdx == 0) {
        singlePassActive = true;
        ReadPointCoordinates(true);
      } else {
        for (auto iPoint = 0ul; iPoint < numberOfGlobalPoints; iPoint++) getline(meshFile, textLine);
      }
      sectionOrder[currentSectionIdx++] = FileSection::POINTS;
      foundNPOIN = true;
      continue;
    }

    if (!foundNELEM && textLine.find("NELEM=", 0) != string::npos) {
      textLine.erase(0, 6);
      numberOfGlobalElements = atoi(textLine.c_str());

      if (singlePassActive) {
        ReadVolumeElementConnectivity(true);
      } else {
        for (auto iElem = 0ul; iElem < numberOfGlobalElements; iElem++) getline(meshFile, textLine);
      }
      sectionOrder[currentSectionIdx++] = FileSection::ELEMENTS;
      foundNELEM = true;
      continue;
    }

    if (!foundNMARK && textLine.find("NMARK=", 0) != string::npos) {
      textLine.erase(0, 6);
      numberOfMarkers = atoi(textLine.c_str());

      if (currentSectionIdx != 2) {
        SU2_MPI::Error("Markers must be listed after points and elements in the SU2 mesh file.", CURRENT_FUNCTION);
      }

      if (singlePassActive) ReadSurfaceElementConnectivity(true);

      sectionOrder[currentSectionIdx++] = FileSection::MARKERS;
      foundNMARK = true;
      continue;
    }

    /* Stop before we reach the next zone then check for errors below. */
    if (textLine.find("IZONE=", 0) != string::npos) {
      break;
    }
  }

  meshFile.close();

  /* Throw an error if any of the keywords was not found. */
  if (!foundNDIME) {
    SU2_MPI::Error(
        "Could not find the keyword \"NDIME=\".\n"
        "Check the SU2 ASCII file format.",
        CURRENT_FUNCTION);
  }
  if (!foundNPOIN) {
    SU2_MPI::Error(
        "Could not find the keyword \"NPOIN=\".\n"
        "Check the SU2 ASCII file format.",
        CURRENT_FUNCTION);
  }
  if (!foundNELEM) {
    SU2_MPI::Error(
        "Could not find the keyword \"NELEM=\".\n"
        "Check the SU2 ASCII file format.",
        CURRENT_FUNCTION);
  }
  if (!foundNMARK) {
    SU2_MPI::Error(
        "Could not find the keyword \"NMARK=\".\n"
        "Check the SU2 ASCII file format.",
        CURRENT_FUNCTION);
  }

  return singlePassActive;
}

void CSU2ASCIIMeshReaderBase::ReadPointCoordinates(const bool singlePass) {
  /* Get a partitioner to help with linear partitioning. */
  CLinearPartitioner pointPartitioner(numberOfGlobalPoints, 0);

  /* Determine number of local points */
  numberOfLocalPoints = pointPartitioner.GetSizeOnRank(rank);

  /* Prepare our data structure for the point coordinates. */
  localPointCoordinates.resize(dimension);
  for (int k = 0; k < dimension; k++) localPointCoordinates[k].reserve(numberOfLocalPoints);

  /*--- Read the point coordinates into our data structure. ---*/

  while (true) {
    string textLine;
    if (!singlePass) {
      getline(meshFile, textLine);
      if (textLine.find("NPOIN=", 0) == string::npos) continue;
    }

    for (unsigned long globalIndex = 0; globalIndex < numberOfGlobalPoints; ++globalIndex) {
      if (!actuatorDisk) {
        getline(meshFile, textLine);
      } else {
        if (globalIndex < numberOfGlobalPoints - actDiskNewPoints) {
          getline(meshFile, textLine);
        } else {
          /* This is a new actuator disk point, so we must construct a
           string with the new point's coordinates. */
          ostringstream strsX, strsY, strsZ;
          unsigned long backActDiskIndex = globalIndex;
          unsigned long localIndex = backActDiskIndex - (numberOfGlobalPoints - actDiskNewPoints);
          strsX.precision(20);
          strsY.precision(20);
          strsZ.precision(20);
          su2double coordX = coordXActDisk[localIndex];
          strsX << scientific << coordX;
          su2double coordY = coordYActDisk[localIndex];
          strsY << scientific << coordY;
          su2double coordZ = coordZActDisk[localIndex];
          strsZ << scientific << coordZ;
          textLine = strsX.str() + "\t" + strsY.str() + "\t" + strsZ.str();
        }
      }

      /*--- We only read information for this node if it is owned by this
       rank based upon our initial linear partitioning. ---*/

      passivedouble coords[3] = {0.0, 0.0, 0.0};
      if (pointPartitioner.IndexBelongsToRank(globalIndex, rank)) {
        istringstream pointLine(textLine);

        /* Store the coordinates more clearly. */
        pointLine >> coords[0];
        pointLine >> coords[1];
        if (dimension == 3) {
          pointLine >> coords[2];
        }

        /* Load into the coordinate class data structure. */
        for (unsigned short iDim = 0; iDim < dimension; iDim++) {
          localPointCoordinates[iDim].push_back(coords[iDim]);
        }
      }
    }
    break;
  }
}

void CSU2ASCIIMeshReaderBase::ReadVolumeElementConnectivity(const bool singlePass) {
  /* Get a partitioner to help with linear partitioning. */
  CLinearPartitioner pointPartitioner(numberOfGlobalPoints, 0);

  /* Loop over our analytically defined of elements and store only those
   that contain a node within our linear partition of points. */
  numberOfLocalElements = 0;
  array<unsigned long, N_POINTS_HEXAHEDRON> connectivity{};

  while (true) {
    string textLine;
    if (!singlePass) {
      if (!getline(meshFile, textLine)) break;
      if (textLine.find("NELEM=", 0) == string::npos) continue;
    }

    /*--- Loop over all the volumetric elements and store any element that
     contains at least one of an owned node for this rank (i.e., there will
     be element redundancy, since multiple ranks will store the same elems
     on the boundaries of the initial linear partitioning. ---*/

    numberOfLocalElements = 0;

    for (unsigned long globalIndex = 0; globalIndex < numberOfGlobalElements; ++globalIndex) {
      getline(meshFile, textLine);
      istringstream elemLine(textLine);

      /*--- Decide whether this rank needs each element. ---*/

      unsigned short vtkType;
      elemLine >> vtkType;

      const auto nPointsElem = NPointsOfElementType(vtkType);

      for (unsigned short i = 0; i < nPointsElem; i++) {
        elemLine >> connectivity[i];
      }

      if (actuatorDisk) {
        for (unsigned short i = 0; i < nPointsElem; i++) {
          if (actDiskBool[connectivity[i]]) {
            su2double xcg = 0.0;
            unsigned long counter = 0;
            for (unsigned short j = 0; j < nPointsElem; j++) {
              if (connectivity[j] < numberOfGlobalPoints - actDiskNewPoints) {
                xcg += coordXVolumePoint[volumePointInv[connectivity[j]]];
                counter++;
              }
            }
            xcg = xcg / su2double(counter);

            if (counter != 0 && xcg > xloc) {
              connectivity[i] = actDiskPointBack[connectivity[i]];
            }
          }
        }
      }

      /* Check whether any of the points reside in our linear partition. */
      bool isOwned = false;
      for (unsigned short i = 0; i < nPointsElem; i++) {
        if (pointPartitioner.IndexBelongsToRank(connectivity[i], rank)) {
          isOwned = true;
          break;
        }
      }

      /* If element is owned, we need to store it locally. */
      if (isOwned) {
        localVolumeElementConnectivity.push_back(globalIndex);
        localVolumeElementConnectivity.push_back(vtkType);
        /// TODO: Use a compressed format.
        for (unsigned short i = 0; i < N_POINTS_HEXAHEDRON; i++) {
          localVolumeElementConnectivity.push_back(connectivity[i]);
        }
        numberOfLocalElements++;
      }
    }
    break;
  }
}

void CSU2ASCIIMeshReaderBase::ReadSurfaceElementConnectivity(const bool singlePass) {
  /* We already read in the number of markers with the metadata. */
  surfaceElementConnectivity.resize(numberOfMarkers);
  markerNames.resize(numberOfMarkers);

  array<unsigned long, N_POINTS_HEXAHEDRON> connectivity{};

  /*--- In this routine, the boundary info is read by all ranks,
   however, the surface connectivity is still handled by the
   master node (and eventually distributed by the master as well). ---*/

  while (true) {
    string textLine;
    if (!singlePass) {
      if (!getline(meshFile, textLine)) break;
      if (textLine.find("NMARK=", 0) == string::npos) continue;
    }

    for (unsigned long iMarker = 0; iMarker < numberOfMarkers; ++iMarker) {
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
      markerNames[iMarker] = textLine;

      bool duplicate = false;
      if ((actuatorDisk) && (markerNames[iMarker] == config->GetMarkerActDiskInletTagBound(0))) {
        duplicate = true;
        markerNames[iMarker + 1] = config->GetMarkerActDiskOutletTagBound(0);
      }

      /*--- Physical boundaries definition ---*/

      if (markerNames[iMarker] == "SEND_RECEIVE") {
        /*--- Throw an error if we find deprecated references to SEND_RECEIVE
         boundaries in the mesh. ---*/
        SU2_MPI::Error(
            "Mesh file contains deprecated SEND_RECEIVE marker!\n"
            "Please remove any SEND_RECEIVE markers from the SU2 ASCII mesh.",
            CURRENT_FUNCTION);
      }

      getline(meshFile, textLine);
      textLine.erase(0, 13);
      unsigned long nElemBound = atoi(textLine.c_str());

      /*--- Allocate space for elements ---*/

      for (unsigned long iElemBound = 0; iElemBound < nElemBound; iElemBound++) {
        getline(meshFile, textLine);
        istringstream boundLine(textLine);

        unsigned short vtkType;
        boundLine >> vtkType;

        const auto nPointsElem = NPointsOfElementType(vtkType);

        if (dimension == 3 && vtkType == LINE) {
          SU2_MPI::Error(
              "Line boundary conditions are not possible for 3D calculations.\n"
              "Please check the SU2 ASCII mesh file.",
              CURRENT_FUNCTION);
        }

        for (unsigned short i = 0; i < nPointsElem; i++) {
          boundLine >> connectivity[i];
        }

        surfaceElementConnectivity[iMarker].push_back(0);
        surfaceElementConnectivity[iMarker].push_back(vtkType);
        for (unsigned short i = 0; i < N_POINTS_HEXAHEDRON; i++) {
          surfaceElementConnectivity[iMarker].push_back(connectivity[i]);
        }

        if (duplicate) {
          for (unsigned short i = 0; i < nPointsElem; i++) {
            if (actDiskBool[connectivity[i]]) {
              connectivity[i] = actDiskPointBack[connectivity[i]];
            }
          }
          surfaceElementConnectivity[iMarker + 1].push_back(0);
          surfaceElementConnectivity[iMarker + 1].push_back(vtkType);
          for (unsigned short i = 0; i < N_POINTS_HEXAHEDRON; i++) {
            surfaceElementConnectivity[iMarker + 1].push_back(connectivity[i]);
          }
        }
      }
      /*--- Increment the counter an extra time if we stored a duplicate. ---*/
      iMarker += duplicate;
    }
    break;
  }

  if (rank != MASTER_NODE) return;

  /*--- Final error check for deprecated periodic BC format. ---*/

  string textLine;
  while (getline(meshFile, textLine)) {
    /*--- Find any periodic transformation information. ---*/

    if (textLine.find("NPERIODIC=", 0) != string::npos) {
      /*--- Read and store the number of transformations. ---*/
      textLine.erase(0, 10);
      unsigned short nPeriodic = atoi(textLine.c_str());
      if (nPeriodic - 1 != 0) {
        SU2_MPI::Error(
            "Mesh file contains deprecated periodic format!\n\n"
            "For SU2 v7.0.0 and later, preprocessing of periodic grids by SU2_MSH\n"
            "is no longer necessary. Please use the original mesh file (prior to SU2_MSH)\n"
            "with the same MARKER_PERIODIC definition in the configuration file.",
            CURRENT_FUNCTION);
      }
    }

    /*--- Stop before we reach the next zone. ---*/
    if (textLine.find("IZONE=", 0) != string::npos) break;
  }
}

void CSU2ASCIIMeshReaderBase::FastForwardToMyZone() {
  /*--- If more than one, fast-forward to my zone in the mesh file.  ---*/

  if (nZones == 1 || !config->GetMultizoneMesh()) return;

  string textLine;
  while (getline(meshFile, textLine)) {
    /*--- Search for the current domain ---*/
    if (textLine.find("IZONE=", 0) == string::npos) continue;
    textLine.erase(0, 6);
    unsigned short jZone = atoi(textLine.c_str());
    if (jZone == myZone + 1) break;
  }
}
