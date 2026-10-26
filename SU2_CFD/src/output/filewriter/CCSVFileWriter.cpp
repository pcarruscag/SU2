/*!
 * \file CCSVFileWriter.cpp
 * \brief CSV Writer output class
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

#include "../../../include/output/filewriter/CCSVFileWriter.hpp"
#include "../../../include/output/filewriter/CParallelDataSorter.hpp"

CCSVFileWriter::CCSVFileWriter(CParallelDataSorter *valDataSorter) :
  CFileWriter(valDataSorter, ".csv"){}


CCSVFileWriter::~CCSVFileWriter()= default;

void CCSVFileWriter::WriteData(string filename){

  /*--- Routine to write the surface CSV files (ASCII). We
   assume here that, as an ASCII file, it is safer to merge the
   surface data onto the master rank for writing for 2 reasons:
   (a) as a surface file, the amount of data should be much less
   than the volume solution, and (b) writing ASCII files in parallel
   requires serializing the IO calls with barriers, which ruins
   the performance at moderate to high rank counts. ---*/

  unsigned short iVar;

  int iProcessor, nProcessor = size;

  unsigned long iPoint, index;
  unsigned long bufferSendNVertex[1], *bufferRecvNVertex = nullptr;
  unsigned long nLocalVertexSurface = 0, maxLocalVertexSurface = 0;

  const vector<string> fieldNames = dataSorter->GetFieldNames();

  ofstream surfFile;
  surfFile.precision(15);

  /*--- Find the max number of surface vertices among all
   partitions so we can set up buffers. The master node will handle
   the writing of the CSV file after gathering all of the data. ---*/

  nLocalVertexSurface   = dataSorter->GetnPoints();
  bufferSendNVertex[0] = nLocalVertexSurface;
  if (rank == MASTER_NODE) bufferRecvNVertex = new unsigned long[nProcessor];

  /*--- Communicate the number of local vertices on each partition
   to the master node with collective calls. ---*/

  SU2_MPI::Allreduce(&nLocalVertexSurface, &maxLocalVertexSurface, 1,
                     MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());

  SU2_MPI::Gather(&bufferSendNVertex, 1, MPI_UNSIGNED_LONG,
                  bufferRecvNVertex,  1, MPI_UNSIGNED_LONG,
                  MASTER_NODE, SU2_MPI::GetComm());

  /*--- Allocate buffers for send/recv of the data and global IDs. ---*/

  auto *bufDSend = new su2double[maxLocalVertexSurface*fieldNames.size()]();
  su2double *bufDRecv = nullptr;

  auto *bufLSend = new unsigned long [maxLocalVertexSurface]();
  unsigned long *bufLRecv = nullptr;

  /*--- Load send buffers with the local data on this rank. ---*/

  index = 0;
  for (iPoint = 0; iPoint < nLocalVertexSurface; iPoint++) {

    /*--- Global index values. ---*/

    bufLSend[iPoint] = dataSorter->GetGlobalIndex(iPoint);

    /*--- Solution data. ---*/

    for (iVar = 0; iVar < fieldNames.size(); iVar++){
      bufDSend[index] = dataSorter->GetData(iVar, iPoint);
      index++;
    }

  }

  /*--- Only the master rank allocates buffers for the recv. ---*/

  if (rank == MASTER_NODE) {
    bufDRecv = new su2double[nProcessor*maxLocalVertexSurface*fieldNames.size()]();
    bufLRecv = new unsigned long[nProcessor*maxLocalVertexSurface];
  }

  /*--- Collective comms of the solution data and global IDs. ---*/

  SU2_MPI::Gather(bufDSend, (int)maxLocalVertexSurface*fieldNames.size(), MPI_DOUBLE,
                  bufDRecv, (int)maxLocalVertexSurface*fieldNames.size(), MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());

  SU2_MPI::Gather(bufLSend, (int)maxLocalVertexSurface, MPI_UNSIGNED_LONG,
                  bufLRecv, (int)maxLocalVertexSurface, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());

  /*--- The master rank alone writes the surface CSV file. ---*/

  if (rank == MASTER_NODE) {

    /*--- We append the pre-defined suffix (extension) to the filename (prefix) ---*/
    filename.append(fileExt);

    /*--- Open the CSV file and write the header with variable names. ---*/
    surfFile.open(filename.c_str(), ios::out);
    surfFile << "\"Point\",";
    for (iVar = 0; iVar < fieldNames.size()-1; iVar++) {
      surfFile << "\"" << fieldNames[iVar] << "\",";
    }
    surfFile << "\"" << fieldNames[fieldNames.size()-1] << "\"" << endl;

    /*--- Loop through all of the collected data and write each node's values ---*/

    for (iProcessor = 0; iProcessor < nProcessor; iProcessor++) {
      for (iPoint = 0; iPoint < bufferRecvNVertex[iProcessor]; iPoint++) {

        /*--- Current index position for global index access. ---*/

        index  = iProcessor*maxLocalVertexSurface + iPoint;

        /*--- Write global index values. ---*/

        surfFile << bufLRecv[index] << ", ";

        /*--- Reset index for solution data access. ---*/

        index  = (iProcessor*maxLocalVertexSurface*fieldNames.size() +
                  iPoint*fieldNames.size());

        /*--- Write the solution data for each field variable. ---*/

        for (iVar = 0; iVar < fieldNames.size(); iVar++){
          surfFile << scientific << bufDRecv[index + iVar];
          if (iVar != fieldNames.size() -1) surfFile << ", ";
        }
        surfFile << endl;

      }
    }

    /*--- Close the file. ---*/

    surfFile.close();

  }

  /*--- Free temporary memory. ---*/

  if (rank == MASTER_NODE) {
    delete [] bufLRecv;
    delete [] bufDRecv;
    delete [] bufferRecvNVertex;
  }
  delete [] bufLSend;
  delete [] bufDSend;
}
