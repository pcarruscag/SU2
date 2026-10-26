/*!
 * \file CTecplotFileWriter.cpp
 * \brief Filewriter class for Tecplot ASCII format.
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

#include "../../../include/output/filewriter/CTecplotFileWriter.hpp"

const string CTecplotFileWriter::FILE_EXT = ".dat";

CTecplotFileWriter::CTecplotFileWriter(CParallelDataSorter* valDataSorter, unsigned long valTimeIter,
                                       su2double valTimeStep)
    : CFileWriter(valDataSorter, FILE_EXT), timeIter(valTimeIter), timeStep(valTimeStep) {}

CTecplotFileWriter::~CTecplotFileWriter() = default;

void CTecplotFileWriter::WriteData(string filename) {
  if (!dataSorter->GetConnectivitySorted()) {
    SU2_MPI::Error("Connectivity must be sorted.", CURRENT_FUNCTION);
  }

  const vector<string> fieldNames = dataSorter->GetFieldNames();

  /*--- Reduce the total number of each element. ---*/

  unsigned long nParallelLine = dataSorter->GetnElem(LINE), nParallelTria = dataSorter->GetnElem(TRIANGLE),
                nParallelQuad = dataSorter->GetnElem(QUADRILATERAL), nParallelTetr = dataSorter->GetnElem(TETRAHEDRON),
                nParallelHexa = dataSorter->GetnElem(HEXAHEDRON), nParallelPris = dataSorter->GetnElem(PRISM),
                nParallelPyra = dataSorter->GetnElem(PYRAMID);

  unsigned long nTotLine = dataSorter->GetnElemGlobal(LINE), nTotTria = dataSorter->GetnElemGlobal(TRIANGLE),
                nTotQuad = dataSorter->GetnElemGlobal(QUADRILATERAL),
                nTotTetr = dataSorter->GetnElemGlobal(TETRAHEDRON), nTotHexa = dataSorter->GetnElemGlobal(HEXAHEDRON),
                nTotPris = dataSorter->GetnElemGlobal(PRISM), nTotPyra = dataSorter->GetnElemGlobal(PYRAMID);

  /*--- Open Tecplot ASCII file and write the header. ---*/

  OpenMPIFile(filename);

  ostringstream header;
  header.precision(6);
  header << "TITLE = \"Visualization of the solution\"" << endl;

  header << "VARIABLES = ";
  for (auto iVar = 0ul; iVar < fieldNames.size() - 1; iVar++) {
    header << "\"" << fieldNames[iVar] << "\",";
  }
  header << "\"" << fieldNames[fieldNames.size() - 1] << "\"" << endl;

  header << "ZONE ";

  if (timeStep > 0.0) {
    header << "STRANDID=" << SU2_TYPE::Int(timeIter + 1) << ", SOLUTIONTIME=" << timeIter * timeStep << ", ";
  }

  header << "NODES= " << dataSorter->GetnPointsGlobal() << ", ELEMENTS= " << dataSorter->GetnElemGlobal();

  if (dataSorter->GetnDim() == 3) {
    if ((nTotQuad > 0 || nTotTria > 0) && (nTotHexa + nTotPris + nTotPyra + nTotTetr == 0)) {
      header << ", DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL" << endl;
    } else {
      header << ", DATAPACKING=POINT, ZONETYPE=FEBRICK" << endl;
    }
  } else {
    if (nTotLine > 0 && (nTotTria + nTotQuad == 0)) {
      header << ", DATAPACKING=POINT, ZONETYPE=FELINESEG" << endl;
    } else {
      header << ", DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL" << endl;
    }
  }

  WriteMPIString(header.str(), MASTER_NODE);

  /*--- Each rank formats the data of its own points and elements into a string, and all ranks then write
   their strings to the file at the same time, one after the other in rank order. ---*/

  ostringstream data;
  data.precision(6);
  data << scientific;

  /*--- Write surface and volumetric solution data. ---*/

  for (auto iPoint = 0ul; iPoint < dataSorter->GetnPoints(); iPoint++) {
    for (auto iVar = 0ul; iVar < fieldNames.size(); iVar++) data << dataSorter->GetData(iVar, iPoint) << "\t";
    data << endl;
  }

  WriteMPIStringAll(data.str());

  data.str("");
  data.clear();

  /*--- Write connectivity data. ---*/

  for (auto iElem = 0ul; iElem < nParallelLine; iElem++) {
    data << dataSorter->GetElemConnectivity(LINE, iElem, 0) << "\t";
    data << dataSorter->GetElemConnectivity(LINE, iElem, 1) << "\n";
  }

  for (auto iElem = 0ul; iElem < nParallelTria; iElem++) {
    data << dataSorter->GetElemConnectivity(TRIANGLE, iElem, 0) << "\t";
    data << dataSorter->GetElemConnectivity(TRIANGLE, iElem, 1) << "\t";
    data << dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2) << "\t";
    data << dataSorter->GetElemConnectivity(TRIANGLE, iElem, 2) << "\n";
  }

  for (auto iElem = 0ul; iElem < nParallelQuad; iElem++) {
    data << dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 0) << "\t";
    data << dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 1) << "\t";
    data << dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 2) << "\t";
    data << dataSorter->GetElemConnectivity(QUADRILATERAL, iElem, 3) << "\n";
  }

  for (auto iElem = 0ul; iElem < nParallelTetr; iElem++) {
    data << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 0) << "\t"
         << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 1) << "\t";
    data << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 2) << "\t"
         << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 2) << "\t";
    data << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3) << "\t"
         << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3) << "\t";
    data << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3) << "\t"
         << dataSorter->GetElemConnectivity(TETRAHEDRON, iElem, 3) << "\n";
  }

  for (auto iElem = 0ul; iElem < nParallelHexa; iElem++) {
    data << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 0) << "\t"
         << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 1) << "\t";
    data << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 2) << "\t"
         << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 3) << "\t";
    data << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 4) << "\t"
         << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 5) << "\t";
    data << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 6) << "\t"
         << dataSorter->GetElemConnectivity(HEXAHEDRON, iElem, 7) << "\n";
  }

  for (auto iElem = 0ul; iElem < nParallelPris; iElem++) {
    data << dataSorter->GetElemConnectivity(PRISM, iElem, 0) << "\t" << dataSorter->GetElemConnectivity(PRISM, iElem, 1)
         << "\t";
    data << dataSorter->GetElemConnectivity(PRISM, iElem, 1) << "\t" << dataSorter->GetElemConnectivity(PRISM, iElem, 2)
         << "\t";
    data << dataSorter->GetElemConnectivity(PRISM, iElem, 3) << "\t" << dataSorter->GetElemConnectivity(PRISM, iElem, 4)
         << "\t";
    data << dataSorter->GetElemConnectivity(PRISM, iElem, 4) << "\t" << dataSorter->GetElemConnectivity(PRISM, iElem, 5)
         << "\n";
  }

  for (auto iElem = 0ul; iElem < nParallelPyra; iElem++) {
    data << dataSorter->GetElemConnectivity(PYRAMID, iElem, 0) << "\t"
         << dataSorter->GetElemConnectivity(PYRAMID, iElem, 1) << "\t";
    data << dataSorter->GetElemConnectivity(PYRAMID, iElem, 2) << "\t"
         << dataSorter->GetElemConnectivity(PYRAMID, iElem, 3) << "\t";
    data << dataSorter->GetElemConnectivity(PYRAMID, iElem, 4) << "\t"
         << dataSorter->GetElemConnectivity(PYRAMID, iElem, 4) << "\t";
    data << dataSorter->GetElemConnectivity(PYRAMID, iElem, 4) << "\t"
         << dataSorter->GetElemConnectivity(PYRAMID, iElem, 4) << "\n";
  }

  WriteMPIStringAll(data.str());

  CloseMPIFile();
}
