/*!
 * \file CFileReaderLUT.cpp
 * \brief reading lookup table for tabulated fluid properties
 * \author D. Mayer, T. Economon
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

#include "../../Common/include/containers/CFileReaderLUT.hpp"

#include "../../../Common/include/linear_algebra/blas_structure.hpp"
#include "../../../Common/include/toolboxes/CSquareMatrixCM.hpp"
#include "../../Common/include/option_structure.hpp"
#include "../../Common/include/parallelization/mpi_structure.hpp"

using namespace std;

void CFileReaderLUT::ReadRawLUT(const string& fileName) {
  versionReader = "1.1.0";

  /*--- Store MPI rank. ---*/
  rank = SU2_MPI::GetRank();

  string line;
  string word;

  istringstream streamNamesVar;

  ifstream fileStream;

  bool eoHeader = false;
  bool eoData = false;
  bool eoConnectivity = false;
  bool eoHull = false;

  fileStream.open(fileName.c_str(), ifstream::in);

  if (!fileStream.is_open()) {
    SU2_MPI::Error(string("There is no look-up-table file called ") + fileName, CURRENT_FUNCTION);
  }

  /*--- Read header ---*/
  SkipToFlag(fileStream, line, "<Header>");
  tableDim = 2;
  bool foundLevelCount = false;
  while (GetNextNonEmptyLine(fileStream, line) && !eoHeader) {
    /*--- check version_lut ---*/
    if (line.compare("[Version]") == 0) {
      GetNextNonEmptyLine(fileStream, line);
      versionLut = line;

      if (versionLut.compare("1.0.1") == 0) {
        tableDim = 2;
        nLevels = 1;
        foundLevelCount = true;
        nPoints.resize(nLevels);
        nTriangles.resize(nLevels);
        nHullPoints.resize(nLevels);
      } else if (versionLut.compare("1.1.0") == 0) {
        tableDim = 3;
      } else {
        SU2_MPI::Error("Version conflict between LUT reader and LUT library file.", CURRENT_FUNCTION);
      }
    }

    if (line.compare("[Number of table levels]") == 0) {
      foundLevelCount = true;
      GetNextNonEmptyLine(fileStream, line);
      nLevels = stoul(line);

      nPoints.resize(nLevels);
      nTriangles.resize(nLevels);
      nHullPoints.resize(nLevels);
      tableLevels.resize(nLevels);
    }

    /*--- number of points in LUT ---*/
    if (line.compare("[Number of points]") == 0) {
      if (!foundLevelCount)
        SU2_MPI::Error("Number of points provided before specifying level count.", CURRENT_FUNCTION);
      for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) {
        GetNextNonEmptyLine(fileStream, line);
        nPoints[iLevel] = stoi(line);
      }
    }

    /*--- number of triangles in LUT ---*/
    if (line.compare("[Number of triangles]") == 0) {
      if (!foundLevelCount)
        SU2_MPI::Error("Number of triangles provided before specifying level count.", CURRENT_FUNCTION);
      for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) {
        GetNextNonEmptyLine(fileStream, line);
        nTriangles[iLevel] = stoi(line);
      }
    }

    /*--- number of points on the hull ---*/
    if (line.compare("[Number of hull points]") == 0) {
      if (!foundLevelCount)
        SU2_MPI::Error("Number of hull points provided before specifying level count.", CURRENT_FUNCTION);
      for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) {
        GetNextNonEmptyLine(fileStream, line);
        nHullPoints[iLevel] = stoi(line);
      }
    }

    if (line.compare("[Table levels]") == 0) {
      for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) {
        GetNextNonEmptyLine(fileStream, line);
        tableLevels[iLevel] = stod(line);
      }

      /*--- Checking whether table levels are ordered and appearance of duplicates ---*/
      for (auto iLevel = 0u; iLevel < nLevels - 1; iLevel++) {
        if (tableLevels[iLevel] > tableLevels[iLevel + 1])
          SU2_MPI::Error("Table levels are not provided in ascending order.", CURRENT_FUNCTION);
      }
      auto duplicate = adjacent_find(tableLevels.begin(), tableLevels.end()) != tableLevels.end();
      if (duplicate) SU2_MPI::Error("Duplicate table levels are present in LUT file", CURRENT_FUNCTION);
    }

    /*--- number of variables in LUT ---*/
    if (line.compare("[Number of variables]") == 0) {
      GetNextNonEmptyLine(fileStream, line);
      nVariables = stoi(line);
    }

    /*--- variable names ---*/
    if (line.compare("[Variable names]") == 0) {
      namesVar.resize(nVariables);
      for (unsigned long i = 0; i < nVariables; i++) {
        /*--- grab a single line ---*/
        GetNextNonEmptyLine(fileStream, line);
        namesVar[i] = line.substr(line.find(':') + 1);
      }
    }

    /*--- check if end of header is reached ---*/
    if (line.compare("</Header>") == 0) eoHeader = true;
  }

  /*--- check header quantities ---*/
  for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) {
    if (nPoints[iLevel] == 0 || nTriangles[iLevel] == 0 || nVariables == 0 || nHullPoints[iLevel] == 0)
      SU2_MPI::Error(
          "Number of points, triangles, hull points, or variables in lookup table "
          "library header is zero.",
          CURRENT_FUNCTION);
  }

  /*--- check if number of variables is consistent ---*/
  if (nVariables != namesVar.size())
    SU2_MPI::Error(
        "Number of read variables does not match number of "
        "variables specified in lookup table "
        "library header.",
        CURRENT_FUNCTION);

  /*--- now that n_variables, n_points, n_hull_points and n_variables are available, allocate memory ---*/
  if (rank == MASTER_NODE)
    cout << "allocating memory for the data, size = ( " << GetNVariables() << " , " << GetNPoints() << " )" << endl;
  tableData.resize(nLevels);
  for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++)
    tableData[iLevel].resize(GetNVariables(), GetNPoints(iLevel));

  if (rank == MASTER_NODE) cout << "allocating memory for the triangles, size = " << GetNTriangles() << endl;
  triangles.resize(nLevels);
  for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) triangles[iLevel].resize(GetNTriangles(iLevel), 3);

  if (rank == MASTER_NODE) cout << "allocating memory for the hull points, size = " << GetNHullPoints() << endl;
  hull.resize(nLevels);
  for (unsigned long iLevel = 0; iLevel < nLevels; iLevel++) hull[iLevel].resize(GetNHullPoints(iLevel));

  /*--- flush any cout ---*/
  if (rank == MASTER_NODE) cout << endl;

  /*--- read data block ---*/
  if (rank == MASTER_NODE) cout << "loading data block" << endl;

  SkipToFlag(fileStream, line, "<Data>");
  bool eoLevel = true;
  unsigned long pointCounter = 0;
  unsigned long levelCounter = 0;
  while (GetNextNonEmptyLine(fileStream, line) && !eoData) {
    /*--- check if end of data is reached ---*/
    if (line.compare("</Data>") == 0) eoData = true;

    if (!eoData) {
      if (line.compare("<Level>") == 0) {
        eoLevel = false;
        pointCounter = 0;
        GetNextNonEmptyLine(fileStream, line);
      }
      if (line.compare("</Level>") == 0) {
        eoLevel = true;
        if (nPoints[levelCounter] != pointCounter)
          SU2_MPI::Error("Number of read points on level " + std::to_string(levelCounter) +
                             " does not match number of points "
                             "specified in lookup table library header.",
                         CURRENT_FUNCTION);
        levelCounter++;
      }
      if (!eoLevel || (tableDim == 2)) {
        /*--- one line contains values for one point for all variables ---*/
        istringstream streamDataLine(line);

        /*--- add next line to table array ---*/
        for (unsigned long iVar = 0; iVar < nVariables; iVar++) {
          streamDataLine >> word;
          passivedouble tmp = stod(word);
          tableData[levelCounter][iVar][pointCounter] = (su2double)tmp;
        }
        pointCounter++;
      }
    }
  }

  /*--- read connectivity ---*/
  if (rank == MASTER_NODE) cout << "loading connectivity block" << endl;

  SkipToFlag(fileStream, line, "<Connectivity>");
  unsigned long triCounter = 0;
  eoLevel = true;
  levelCounter = 0;
  while (GetNextNonEmptyLine(fileStream, line) && !eoConnectivity) {
    if (!line.empty() && (line[line.length() - 1] == '\n' || line[line.length() - 1] == '\r')) {
      line.erase(line.length() - 1);
    }
    /*--- check if end of data is reached ---*/
    if (line.compare("</Connectivity>") == 0) eoConnectivity = true;

    if (!eoConnectivity) {
      if (line.compare("<Level>") == 0) {
        eoLevel = false;
        triCounter = 0;
        GetNextNonEmptyLine(fileStream, line);
      }
      if (line.compare("</Level>") == 0) {
        eoLevel = true;
        if (nTriangles[levelCounter] != triCounter)
          SU2_MPI::Error("Number of read triangles on level " + std::to_string(levelCounter) +
                             " does not match number of triangles "
                             "specified in lookup table library header.",
                         CURRENT_FUNCTION);
        levelCounter++;
      }
      if (!eoLevel || (tableDim == 2)) {
        /*--- one line contains values for one triangle (3 points) ---*/
        istringstream streamTriLine(line);

        /*--- add next line to triangles ---*/
        for (int iPoint = 0; iPoint < 3; iPoint++) {
          streamTriLine >> word;

          /*--- lookup table index starts with 1, convert to c++ indexing starting with 0: ---*/
          triangles[levelCounter][triCounter][iPoint] = stol(word) - 1;
        }
        triCounter++;
      }
    }
  }

  /*--- read hull points ---*/
  if (rank == MASTER_NODE) cout << "loading hull block" << endl;

  SkipToFlag(fileStream, line, "<Hull>");
  unsigned long hullCounter = 0;
  eoLevel = true;
  levelCounter = 0;
  while (GetNextNonEmptyLine(fileStream, line) && !eoHull) {
    if (!line.empty() && (line[line.length() - 1] == '\n' || line[line.length() - 1] == '\r')) {
      line.erase(line.length() - 1);
    }
    /*--- check if end of data is reached ---*/
    if (line.compare("</Hull>") == 0) eoHull = true;

    if (!eoHull) {
      if (line.compare("<Level>") == 0) {
        eoLevel = false;
        hullCounter = 0;
        GetNextNonEmptyLine(fileStream, line);
      }
      if (line.compare("</Level>") == 0) {
        eoLevel = true;
        if (nHullPoints[levelCounter] != hullCounter)
          SU2_MPI::Error("Number of read hull nodes on level " + std::to_string(levelCounter) +
                             " does not match number of hull nodes "
                             "specified in lookup table library header.",
                         CURRENT_FUNCTION);
        levelCounter++;
      }
      if (!eoLevel || (tableDim == 2)) {
        /*--- one line contains one point ID for one point on the hull  ---*/
        istringstream streamHullLine(line);

        streamHullLine >> word;

        /*--- Lookup table indices start with 1, convert to c++ indexing starting with 0: ---*/
        hull[levelCounter][hullCounter] = stol(word) - 1;
        hullCounter++;
      }
    }
  }

  fileStream.close();
}

void CFileReaderLUT::SkipToFlag(ifstream& fileStream, const string& currentLine, const string& flag) const {
  string nextLine;

  /*--- compare current line to flag and return if equal ---*/
  if (currentLine.compare(flag) == 0) return;

  /*--- else, search for flag ---*/
  while (nextLine.find(flag) == string::npos && !(fileStream).eof()) {
    GetStrippedLine(fileStream, nextLine);
  }

  /*--- throw error if end of file reached ---*/
  if ((fileStream).eof()) SU2_MPI::Error("Flag " + flag + " not found in file", CURRENT_FUNCTION);
}

bool CFileReaderLUT::GetNextNonEmptyLine(ifstream& fileStream, string& line) const {
  /*--- get next line and save return value ---*/
  bool returnValue = GetStrippedLine(fileStream, line);

  /*--- skip empty lines ---*/
  while (line.empty() && !(fileStream).eof()) {
    returnValue = GetStrippedLine(fileStream, line);
  }

  /*--- return true if line is not empty, else return false ---*/
  return returnValue;
}

bool CFileReaderLUT::GetStrippedLine(ifstream& fileStream, string& line) const {
  /*--- get next line and save return value ---*/
  getline(fileStream, line);

  /*--- find last non-control-character character ---*/
  size_t end = line.find_last_not_of(" \n\r\t\f\v");

  /*--- clean up line ---*/
  line = (end == string::npos) ? "" : line.substr(0, end + 1);

  /*--- return true if line is not empty, else return false ---*/
  return !line.empty();
}
