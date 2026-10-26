/*!
 * \file CMarkerProfileReaderFVM.cpp
 * \brief Class that handles the reading of marker profile files.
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

#include <utility>

#include "../include/CMarkerProfileReaderFVM.hpp"

CMarkerProfileReaderFVM::CMarkerProfileReaderFVM(CGeometry      *valGeometry,
                                                 CConfig        *valConfig,
                                                 string         valFilename,
                                                 unsigned short kindMarker,
                                                 unsigned short numberVars,
                                                 vector<string> valColumnNames,
                                                 vector<string> valColumnValues) {

  /*--- Store input values and pointers to class data. ---*/

  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();

  this->config    = valConfig;
  this->geometry  = valGeometry;
  dimension       = geometry->GetnDim();

  filename     = std::move(valFilename);
  markerType   = kindMarker;
  numberOfVars = numberVars;
  columnNames  = std::move(valColumnNames);
  columnValues = std::move(valColumnValues);

  /* Attempt to open the specified file. */
  ifstream profileFile;
  profileFile.open(filename.data(), ios::in);

  /* If the file is not found, then we merge the information necessary
   and write a template marker profile file. Otherwise, we read and
   store the information in the marker profile file. */

  if (profileFile.fail()) {
    MergeProfileMarkers();
    WriteMarkerProfileTemplate();
    SU2_MPI::Barrier(SU2_MPI::GetComm());
  } else {
    ReadMarkerProfile();
  }

}

CMarkerProfileReaderFVM::~CMarkerProfileReaderFVM() = default;

void CMarkerProfileReaderFVM::ReadMarkerProfile() {

  /*--- Open the profile file (we have already error checked) ---*/

  ifstream profileFile;
  profileFile.open(filename.data(), ios::in);
  bool nmarkFound = false;
  unsigned long skip = 0;

  /*--- Identify the markers and data set in the profile file ---*/

  string textLine;
  /*--- We search the file until we find the keyword NMARK=. Data before NMARK= will be ignored.
        This allows for some information in a header that will be ignored by the profile reader. ---*/
  while (getline (profileFile, textLine)) {
    /*--- read NMARK ---*/
    string::size_type position = textLine.find ("NMARK=",0);
    if (position != string::npos) {
      nmarkFound = true;
      textLine.erase (0,6); numberOfProfiles = atoi(textLine.c_str());

      numberOfRowsInProfile.resize(numberOfProfiles);
      numberOfColumnsInProfile.resize(numberOfProfiles);

      for (unsigned short iMarker = 0 ; iMarker < numberOfProfiles; iMarker++) {

        /*--- read MARKER_TAG ---*/
        getline (profileFile, textLine);
        textLine.erase (0,11);
        for (unsigned short iChar = 0; iChar < 20; iChar++) {
          position = textLine.find( ' ', 0 );  if (position != string::npos) textLine.erase (position,1);
          position = textLine.find( '\r', 0 ); if (position != string::npos) textLine.erase (position,1);
          position = textLine.find( '\n', 0 ); if (position != string::npos) textLine.erase (position,1);
        }
        profileTags.emplace_back(textLine.c_str());

        /*--- read NROW ---*/
        getline (profileFile, textLine);
        textLine.erase (0,5); numberOfRowsInProfile[iMarker] = atoi(textLine.c_str());

        /*--- read NCOL ---*/
        getline (profileFile, textLine);
        textLine.erase (0,5); numberOfColumnsInProfile[iMarker] = atoi(textLine.c_str());

        /*--- read the column format description. This line is not required, so if we cannot find it, we just continue  ---*/
        getline (profileFile, textLine);
        string::size_type dataheader = textLine.find ("# COORD",0);
        if (dataheader == 0) {
          skip = 0;
        } else {
          /*--- no header, but we have read a line, so we have to read one line less data ---*/
          skip = 1;
        }

        /*--- Skip the data. This is read in the next loop. ---*/

        for (unsigned long iRow = 0; iRow < (numberOfRowsInProfile[iMarker]-skip); iRow++) getline (profileFile, textLine);

      }
    }
  }

  profileFile.close();

  if (!nmarkFound) {
    SU2_MPI::Error("While opening profile file, no \"NMARK=\" specification was found", CURRENT_FUNCTION);
  }

  /*--- Compute array bounds and offsets. Allocate data structure. ---*/

  profileData.resize(numberOfProfiles);
  for (unsigned short iMarker = 0; iMarker < numberOfProfiles; iMarker++) {
    profileData[iMarker].resize(numberOfRowsInProfile[iMarker]*numberOfColumnsInProfile[iMarker], 0.0);
  }

  /*--- Read all lines in the profile file and extract data. ---*/

  profileFile.open(filename.data(), ios::in);

  int counter = 0;
  while (getline (profileFile, textLine)) {

    string::size_type position = textLine.find ("NMARK=",0);
    if (position != string::npos) {

      for (unsigned short iMarker = 0; iMarker < numberOfProfiles; iMarker++) {

        /*--- Skip the tag, nRow and nCol lines. ---*/

        getline (profileFile, textLine);
        getline (profileFile, textLine);
        getline (profileFile, textLine);

        /*--- if skip=0 then we can expect column format description ---*/
        if (skip == 0) getline (profileFile, textLine);

        /*--- Now read the data for each row and store. ---*/

        for (unsigned long iRow = 0; iRow < numberOfRowsInProfile[iMarker]; iRow++) {

          getline (profileFile, textLine);

          istringstream pointLine(textLine);

          /*--- Store the values (starting with node coordinates) --*/

          for (unsigned short iVar = 0; iVar < numberOfColumnsInProfile[iMarker]; iVar++)
            pointLine >> profileData[iMarker][iRow*numberOfColumnsInProfile[iMarker] + iVar];

          /*--- Increment our local row counter. ---*/

          counter++;

        }
      }
    }
  }

  profileFile.close();

}

void CMarkerProfileReaderFVM::MergeProfileMarkers() {

  /*--- Local variables needed on all processors ---*/

  unsigned long iPoint, jPoint, kPoint;

  int iProcessor, nProcessor = size;

  unsigned long iVertex, iMarker;
  unsigned long bufferSendNPoin[1], *bufferRecvNPoin = nullptr;
  unsigned long nLocalPoint = 0, maxLocalPoint = 0;
  unsigned long maxProfiles = 0;
  unsigned long index, iChar;

  char strBuf[MAX_STRING_SIZE];
  char nameBuf[MAX_STRING_SIZE];
  char valueBuf[MAX_STRING_SIZE];

  vector<string> markerTags;

  vector<unsigned long> nRowCumCounter;

  if (rank == MASTER_NODE) bufferRecvNPoin = new unsigned long[nProcessor];

  /*--- Search all boundaries on the present rank to count the number
   of nodes found on profile markers. ---*/

  nLocalPoint = 0; numberOfProfiles = 0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == markerType) {

      numberOfProfiles++;
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Only communicate owned nodes to avoid duplicates. ---*/

        if (geometry->nodes->GetDomain(iPoint))
          nLocalPoint++;

      }
    }
  }
  bufferSendNPoin[0] = nLocalPoint;

  /*--- Communicate the total number of nodes on this domain. ---*/

  SU2_MPI::Gather(&bufferSendNPoin, 1, MPI_UNSIGNED_LONG,
                  bufferRecvNPoin, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nLocalPoint, &maxLocalPoint, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Reduce(&numberOfProfiles, &maxProfiles, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE,
                  SU2_MPI::GetComm());

  /*--- Send and Recv buffers. ---*/

  auto *bufferSendX = new su2double[maxLocalPoint];
  su2double *bufferRecvX = nullptr;

  auto *bufferSendY = new su2double[maxLocalPoint];
  su2double *bufferRecvY = nullptr;

  su2double *bufferSendZ = nullptr, *bufferRecvZ = nullptr;
  if (dimension == 3) bufferSendZ = new su2double[maxLocalPoint];

  char *bufferSendStr = new char[maxLocalPoint*MAX_STRING_SIZE];
  char *bufferRecvStr = nullptr;

  char *bufferSendName = new char[maxLocalPoint*MAX_STRING_SIZE];
  char *bufferRecvName = nullptr;

  char *bufferSendValue = new char[maxLocalPoint*MAX_STRING_SIZE];
  char *bufferRecvValue = nullptr;

  /*--- Prepare the receive buffers in the master node only. ---*/

  if (rank == MASTER_NODE) {

    bufferRecvX = new su2double[nProcessor*maxLocalPoint];
    bufferRecvY = new su2double[nProcessor*maxLocalPoint];
    if (dimension == 3) bufferRecvZ = new su2double[nProcessor*maxLocalPoint];

    bufferRecvStr = new char[nProcessor*maxLocalPoint*MAX_STRING_SIZE];
    bufferRecvName = new char[nProcessor*maxLocalPoint*MAX_STRING_SIZE];
    bufferRecvValue = new char[nProcessor*maxLocalPoint*MAX_STRING_SIZE];

    /*--- Sum total number of nodes to be written and allocate arrays ---*/

    unsigned long nGlobalInletPoint = 0;
    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      nGlobalInletPoint += bufferRecvNPoin[iProcessor];
    }

    profileCoords.resize(maxProfiles);
    for (iMarker = 0; iMarker < maxProfiles; iMarker++) {
      profileCoords[iMarker].resize(dimension);
    }

    totalColumnNames.resize(maxProfiles);
    totalColumnValues.resize(maxProfiles);

  }

  /*--- Main communication routine. Loop over each coordinate and perform
   the MPI comm. Temporary 1-D buffers are used to send the coordinates at
   all nodes on each partition to the master node. These are then unpacked
   by the master and sorted by marker tag in one large n-dim. array. ---*/

  su2double *coordsLocal; jPoint = 0;

  /*--- Index to the string in columNames and columnValues ---*/
  unsigned short columnIndex=0;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == markerType) {

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Only communicate owned nodes to avoid duplicates. ---*/

        if (geometry->nodes->GetDomain(iPoint)) {

          /*--- Retrieve local coordinates at this node. ---*/

          coordsLocal = geometry->nodes->GetCoord(iPoint);

          /*--- Load local coords into the temporary send buffer. ---*/

          bufferSendX[jPoint] = coordsLocal[0];
          bufferSendY[jPoint] = coordsLocal[1];
          if (dimension == 3) bufferSendZ[jPoint] = coordsLocal[2];

          /*--- If US system, the output should be in inches ---*/

          if (config->GetSystemMeasurements() == US) {
            bufferSendX[jPoint] *= 12.0;
            bufferSendY[jPoint] *= 12.0;
            if (dimension == 3) bufferSendZ[jPoint] *= 12.0;
          }

          /*--- Store the marker tag for this particular node. ---*/

          SPRINTF(&bufferSendStr[jPoint*MAX_STRING_SIZE], "%s",
                  config->GetMarkerAllTagBound(iMarker).c_str());

          /*--- Store the column names ---*/

          SPRINTF(&bufferSendName[jPoint*MAX_STRING_SIZE], "%s",
                  columnNames[columnIndex].c_str());

           /*--- Store the column values ---*/

         SPRINTF(&bufferSendValue[jPoint*MAX_STRING_SIZE], "%s",
                  columnValues[columnIndex].c_str());

          /*--- Increment jPoint as the counter. We need this because iPoint
           may include halo nodes that we skip over during this loop. ---*/

          jPoint++;

        }
      }
      columnIndex++;
    }
  }

  /*--- Gather the coordinate data on the master node using MPI. ---*/

  SU2_MPI::Gather(bufferSendX, (int)maxLocalPoint, MPI_DOUBLE,
                  bufferRecvX, (int)maxLocalPoint, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendY, (int)maxLocalPoint, MPI_DOUBLE,
                  bufferRecvY, (int)maxLocalPoint, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  if (dimension == 3) {
    SU2_MPI::Gather(bufferSendZ, (int)maxLocalPoint, MPI_DOUBLE,
                    bufferRecvZ, (int)maxLocalPoint, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  }
  SU2_MPI::Gather(bufferSendStr, (int)maxLocalPoint*MAX_STRING_SIZE, MPI_CHAR,
                  bufferRecvStr, (int)maxLocalPoint*MAX_STRING_SIZE, MPI_CHAR, MASTER_NODE, SU2_MPI::GetComm());

  SU2_MPI::Gather(bufferSendName, (int)maxLocalPoint*MAX_STRING_SIZE, MPI_CHAR,
                  bufferRecvName, (int)maxLocalPoint*MAX_STRING_SIZE, MPI_CHAR, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendValue, (int)maxLocalPoint*MAX_STRING_SIZE, MPI_CHAR,
                  bufferRecvValue, (int)maxLocalPoint*MAX_STRING_SIZE, MPI_CHAR, MASTER_NODE, SU2_MPI::GetComm());

  /*--- The master node unpacks and sorts this variable by marker tag. ---*/

  if (rank == MASTER_NODE) {

    profileTags.clear();
    totalColumnNames.clear();
    totalColumnValues.clear();

    /*--- First, parse the marker tags to count how many total profile markers
     we have now on the master. ---*/

    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      for (iPoint = 0; iPoint < bufferRecvNPoin[iProcessor]; iPoint++) {
        index = (iProcessor*maxLocalPoint + iPoint)*MAX_STRING_SIZE;
        for (iChar = 0; iChar < MAX_STRING_SIZE; iChar++) {
          strBuf[iChar] = bufferRecvStr[index + iChar];
          nameBuf[iChar] = bufferRecvName[index + iChar];
          valueBuf[iChar] = bufferRecvValue[index + iChar];
        }

        markerTags.push_back(strBuf);

        /*--- only add if not already in the list ---*/
        if (std::find(profileTags.begin(), profileTags.end(), strBuf) == profileTags.end()) {
          profileTags.push_back(strBuf);
          totalColumnNames.push_back(nameBuf);
          totalColumnValues.push_back(valueBuf);
        }

      }

    }

    numberOfProfiles = profileTags.size();

    /*--- Count the number of rows (nodes) per marker. ---*/

    numberOfRowsInProfile.resize(maxProfiles,0.0);
    jPoint = 0;
    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      for (iPoint = 0; iPoint < bufferRecvNPoin[iProcessor]; iPoint++) {
        for (iMarker = 0; iMarker < maxProfiles; iMarker++) {
          if (profileTags[iMarker] == markerTags[jPoint]) {

            numberOfRowsInProfile[iMarker]++;
          }
        }
        jPoint++;
      }
    }

    /*--- Load up the coordinates, sorted into chunks per marker. ---*/

    jPoint = 0; kPoint = 0;
    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      for (iPoint = 0; iPoint < bufferRecvNPoin[iProcessor]; iPoint++) {
        for (iMarker = 0; iMarker < maxProfiles; iMarker++) {

          if (profileTags[iMarker] == markerTags[kPoint]) {

            /*--- Find our current index for this marker and store coords. ---*/

            profileCoords[iMarker][0].push_back(bufferRecvX[jPoint]);
            profileCoords[iMarker][1].push_back(bufferRecvY[jPoint]);
            if (dimension == 3)
              profileCoords[iMarker][2].push_back(bufferRecvZ[jPoint]);

          }
        }

        /*--- Increment point counter for marker tags and data. ---*/

        kPoint++;
        jPoint++;

      }

      /*--- Adjust jPoint to index of next proc's data in the buffers. ---*/

      jPoint = (iProcessor+1)*maxLocalPoint;

    }

  }

  /*--- Immediately release the temporary data buffers. ---*/
  delete [] bufferSendX;
  delete [] bufferSendY;
  delete [] bufferSendZ;
  delete [] bufferSendStr;
  delete [] bufferSendName;
  delete [] bufferSendValue;

  if (rank == MASTER_NODE) {
    delete [] bufferRecvX;
    delete [] bufferRecvY;
     delete [] bufferRecvZ;
    delete [] bufferRecvNPoin;
    delete [] bufferRecvStr;
    delete [] bufferRecvName;
    delete [] bufferRecvValue;
  }
}

void CMarkerProfileReaderFVM::WriteMarkerProfileTemplate() {

  /*--- Count the number of columns that we have for this case.
   Here, we have dimension entries for node coordinates and then the
   total number of columns of data specified in the constructor. ---*/

  const unsigned short nColumns = dimension + numberOfVars;

  /*--- Write the profile file. Note that we have already merged
   all of the information for the markers and coordinates previously
   in the MergeProfileMarkers() routine and only the master writes. ---*/

  if (rank == MASTER_NODE) {

    ofstream nodeFile("example_"+filename);
    nodeFile << "NMARK= " << numberOfProfiles << endl;

    for (unsigned long iMarker = 0; iMarker < numberOfProfiles; iMarker++) {

        /*--- Access the default data for this marker. ---*/
        string markerTag = profileTags[iMarker];

        /*--- Header information for this marker. ---*/

        nodeFile << "MARKER_TAG= " << markerTag              << endl;
        nodeFile << "NROW="        << numberOfRowsInProfile[iMarker] << endl;
        nodeFile << "NCOL="        << nColumns          << endl;


        /*--- header line (names of the columns) --- */
        nodeFile << totalColumnNames[iMarker] << endl;

        nodeFile << setprecision(15);
        nodeFile << std::scientific;

        /*--- Loop over the data structure and write the coords and vars. ---*/

        for (unsigned long iPoint = 0; iPoint < numberOfRowsInProfile[iMarker]; iPoint++) {
          for (unsigned short iDim = 0; iDim < dimension; iDim++) {
            nodeFile << profileCoords[iMarker][iDim][iPoint] << "\t";
          }

          nodeFile << totalColumnValues[iMarker] << endl;

        }


    } // iMarker
    nodeFile.close();

    /*--- Print a message to inform the user about the template file. ---*/

    stringstream err;
    err << endl;
    err << "  Could not find the input file for the marker profile." << endl;
    err << "  Looked for: " << filename << "." << endl;
    err << "  Created a template profile file with default values" << endl;
    err << "  named example_" << filename << endl;
    err << "  You can use this file as a guide for making your own profile" << endl;
    err << "  specification." << endl << endl;
    SU2_MPI::Error(err.str(), CURRENT_FUNCTION);

  }

}
