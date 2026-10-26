/*!
 * \file CSU2MeshFileWriter.cpp
 * \brief Filewriter class SU2 native mesh format.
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

#include "../../../include/output/filewriter/CSU2MeshFileWriter.hpp"

#include "../../../../Common/include/toolboxes/printing_toolbox.hpp"

const string CSU2MeshFileWriter::FILE_EXT = ".su2";

CSU2MeshFileWriter::CSU2MeshFileWriter(CParallelDataSorter* valDataSorter, unsigned short valiZone,
                                       unsigned short valnZone)
    : CFileWriter(valDataSorter, FILE_EXT), iZone(valiZone), nZone(valnZone) {}

void CSU2MeshFileWriter::WriteData(string filename) {
  /*--- For multizone cases all zones are written into one file, the zones after the first are appended. ---*/

  OpenMPIFile(filename, iZone != 0);

  /*--- Write the header. ---*/

  ostringstream header;

  if (iZone == 0 && nZone > 1) header << "NZONE= " << nZone << endl;
  if (nZone > 1) header << "IZONE= " << iZone + 1 << endl;

  header << "NDIME= " << dataSorter->GetnDim() << endl;
  header << "NELEM= " << dataSorter->GetnElemGlobal() << endl;

  WriteMPIString(header.str(), MASTER_NODE);

  /*--- Each rank formats the data of its own elements and points into a string, and all ranks then write their
   strings to the file at the same time, one after the other in rank order. The global index of an element or
   point is its local index plus the number of elements or points of the ranks before this one. ---*/

  ostringstream data;

  /*--- Write the connectivity, the type of each element is written before its nodes. ---*/

  unsigned long nElem = 0;
  for (auto type : {TRIANGLE, QUADRILATERAL, TETRAHEDRON, HEXAHEDRON, PRISM, PYRAMID})
    nElem += dataSorter->GetnElem(type);

  unsigned long offset = GetRankOffset(nElem).first;

  nElem = 0;
  for (auto type : {TRIANGLE, QUADRILATERAL, TETRAHEDRON, HEXAHEDRON, PRISM, PYRAMID}) {
    const auto nPoints = NPointsOfElementType(type);
    for (auto iElem = 0ul; iElem < dataSorter->GetnElem(type); iElem++) {
      data << type << "\t";
      for (auto iNode = 0u; iNode < nPoints; ++iNode)
        data << dataSorter->GetElemConnectivity(type, iElem, iNode) - 1 << "\t";
      data << nElem + offset << "\n";
      nElem++;
    }
  }

  WriteMPIStringAll(data.str());

  /*--- Write the node coordinates. ---*/

  WriteMPIString("NPOIN= " + to_string(dataSorter->GetnPointsGlobal()) + "\n", MASTER_NODE);

  offset = GetRankOffset(dataSorter->GetnPoints()).first;

  data.str("");
  data.clear();
  data.precision(15);
  data << scientific;

  for (auto iPoint = 0ul; iPoint < dataSorter->GetnPoints(); iPoint++) {
    /*--- Loop over the coordinates and write the values to file. ---*/

    for (auto iDim = 0u; iDim < dataSorter->GetnDim(); iDim++) {
      data << dataSorter->GetData(iDim, iPoint) << "\t";
    }

    /*--- Write global index. ---*/

    data << iPoint + offset << "\n";
  }

  WriteMPIStringAll(data.str());

  /*--- The boundaries are copied from the file written by the mesh deformation, only the master node has them.
   This is the last thing written to the file. ---*/

  ostringstream boundaries;

  if (rank == MASTER_NODE) {
    /*--- Read the boundary information ---*/

    string str = "boundary";
    if (nZone > 1) str += "_" + PrintingToolbox::to_string(iZone);
    str += ".dat";

    ifstream inputFile;
    inputFile.open(str);

    if (!inputFile.is_open()) {
      SU2_MPI::Error(string("Cannot find ") + str, CURRENT_FUNCTION);
    }

    /*--- Read grid file with format SU2 ---*/

    string textLine;
    while (getline(inputFile, textLine)) {
      /*--- Write the physical boundaries ---*/

      auto position = textLine.find("NMARK=", 0);

      if (position == string::npos) continue;

      textLine.erase(0, 6);
      const auto nMarker = atoi(textLine.c_str());
      boundaries << "NMARK= " << nMarker << endl;

      for (auto iMarker = 0; iMarker < nMarker; iMarker++) {
        getline(inputFile, textLine);
        textLine.erase(0, 11);
        for (int iChar = 0; iChar < 20; iChar++) {
          position = textLine.find(' ', 0);
          if (position != string::npos) textLine.erase(position, 1);
          position = textLine.find('\r', 0);
          if (position != string::npos) textLine.erase(position, 1);
          position = textLine.find('\n', 0);
          if (position != string::npos) textLine.erase(position, 1);
        }
        string markerTag = textLine;

        /*--- Standart physical boundary ---*/

        getline(inputFile, textLine);

        textLine.erase(0, 13);
        const auto nElemBound = atoi(textLine.c_str());
        boundaries << "MARKER_TAG= " << markerTag << endl;
        boundaries << "MARKER_ELEMS= " << nElemBound << endl;
        getline(inputFile, textLine);

        textLine.erase(0, 8);
        const auto sendTo = atoi(textLine.c_str());

        if (markerTag == "SEND_RECEIVE") {
          boundaries << "SEND_TO= " << sendTo << endl;
        }

        for (auto iElemBound = 0; iElemBound < nElemBound; iElemBound++) {
          getline(inputFile, textLine);
          istringstream boundLine(textLine);

          unsigned short vtkType;
          boundLine >> vtkType;
          boundaries << vtkType;
          unsigned long vnodes[4] = {0};

          switch (vtkType) {
            case LINE:
            case VERTEX:
              boundLine >> vnodes[0];
              boundLine >> vnodes[1];
              boundaries << "\t" << vnodes[0] << "\t" << vnodes[1] << "\n";
              break;
            case TRIANGLE:
              boundLine >> vnodes[0];
              boundLine >> vnodes[1];
              boundLine >> vnodes[2];
              boundaries << "\t" << vnodes[0] << "\t" << vnodes[1] << "\t" << vnodes[2] << "\n";
              break;
            case QUADRILATERAL:
              boundLine >> vnodes[0];
              boundLine >> vnodes[1];
              boundLine >> vnodes[2];
              boundLine >> vnodes[3];
              boundaries << "\t" << vnodes[0] << "\t" << vnodes[1] << "\t" << vnodes[2] << "\t" << vnodes[3] << "\n";
              break;
          }
        }
      }
    }
  }

  /*--- Only the master node has this text, the other ranks write nothing. ---*/

  WriteMPIString(boundaries.str(), MASTER_NODE);

  CloseMPIFile();
}
