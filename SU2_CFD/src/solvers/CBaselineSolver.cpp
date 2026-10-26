/*!
 * \file CBaselineSolver.cpp
 * \brief Main subroutines for CBaselineSolver class.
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

#include <utility>

#include "../../include/solvers/CBaselineSolver.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"

CBaselineSolver::CBaselineSolver() : CSolver() {}

CBaselineSolver::CBaselineSolver(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  nPoint = geometry->GetnPoint();

  /*--- Define geometry constants in the solver structure ---*/

  nDim = geometry->GetnDim();

  /*--- Routines to access the number of variables and string names. ---*/

  SetOutputVariables(geometry, config);

  /*--- Initialize a zero solution and instantiate the CVariable class. ---*/

  solution = new su2double[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) solution[iVar] = 0.0;

  nodes = new CBaselineVariable(nPoint, nVar, config);
  SetBaseClassPointerToNodes();

  dynamicGrid = config->GetDynamicGrid();
}

CBaselineSolver::CBaselineSolver(CGeometry* geometry, CConfig* config, unsigned short nvar, vector<string> fieldNames) {
  SU2_ZONE_SCOPED

  /*--- Define geometry constants in the solver structure ---*/

  nPoint = geometry->GetnPoint();
  nDim = geometry->GetnDim();
  nVar = nvar;
  fields = std::move(fieldNames);

  /*--- Allocate the node variables ---*/

  nodes = new CBaselineVariable(nPoint, nVar, config);
  SetBaseClassPointerToNodes();

  dynamicGrid = config->GetDynamicGrid();
}

void CBaselineSolver::SetOutputVariables(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Open the restart file and extract the nVar and field names. ---*/

  string tag, textLine;

  ifstream restartFile;
  string filename;

  /*--- Retrieve filename from config ---*/

  if (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint()) {
    filename = config->GetSolutionAdjFileName();
    filename = config->GetObjFuncExtension(filename);
  } else {
    filename = config->GetSolutionFileName();
  }

  /*--- Read only the number of variables in the restart file. ---*/

  if (config->GetReadBinaryRestart()) {
    /*--- Unsteady problems require the number of the iteration to be appended. ---*/

    filename = config->GetFilename(filename, ".dat", config->GetTimeIter());

    char fname[100];
    strcpy(fname, filename.c_str());
    int nVarBuf = SU2_RESTART_HEADER_SIZE;
    int varBuf[SU2_RESTART_HEADER_SIZE];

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

    ret = fread(varBuf, sizeof(int), nVarBuf, fhw);
    if (ret != (unsigned long)nVarBuf) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (varBuf[0] != SU2_RESTART_MAGIC_NUMBER) {
      SU2_MPI::Error(string("File ") + string(fname) + string(" is not a binary SU2 restart file.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    }

    /*--- Close the file. ---*/

    fclose(fhw);

    /*--- Set the number of variables, one per field in the
     restart file (without including the PointID) ---*/

    nVar = varBuf[1];
#else

    /*--- Parallel binary input using MPI I/O. ---*/

    MPI_File fhw;
    int ierr;
    MPI_Offset disp;
    unsigned short iVar;
    unsigned long index, iChar;
    string fieldBuf;
    char strBuf[CGNS_STRING_SIZE];

    /*--- All ranks open the file using MPI. ---*/

    ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

    /*--- Error check opening the file. ---*/

    if (ierr) {
      SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);
    }

    /*--- First, read the number of variables and points (i.e., cols and rows),
     which we will need in order to read the file later. Also, read the
     variable string names here. Only the master rank reads the header. ---*/

    if (rank == MASTER_NODE) {
      MPI_File_read(fhw, varBuf, nVarBuf, MPI_INT, MPI_STATUS_IGNORE);
    }

    /*--- Broadcast the number of variables to all procs and store more clearly. ---*/

    SU2_MPI::Bcast(varBuf, nVarBuf, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (varBuf[0] != SU2_RESTART_MAGIC_NUMBER) {
      SU2_MPI::Error(string("File ") + string(fname) + string(" is not a binary SU2 restart file.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    }

    /*--- Set the number of variables, one per field in the
     restart file (without including the PointID) ---*/

    nVar = varBuf[1];

    /*--- Read the variable names from the file. Note that we are adopting a
     fixed length of 33 for the string length to match with CGNS. This is
     needed for when we read the strings later. ---*/

    char* mpiStrBuf = new char[nVar * CGNS_STRING_SIZE];
    if (rank == MASTER_NODE) {
      disp = nVarBuf * sizeof(int);
      MPI_File_read_at(fhw, disp, mpiStrBuf, nVar * CGNS_STRING_SIZE, MPI_CHAR, MPI_STATUS_IGNORE);
    }

    /*--- Broadcast the string names of the variables. ---*/

    SU2_MPI::Bcast(mpiStrBuf, nVar * CGNS_STRING_SIZE, MPI_CHAR, MASTER_NODE, SU2_MPI::GetComm());

    fields.emplace_back("Point_ID");

    for (iVar = 0; iVar < nVar; iVar++) {
      index = iVar * CGNS_STRING_SIZE;
      fieldBuf.append("\"");
      for (iChar = 0; iChar < (unsigned long)CGNS_STRING_SIZE; iChar++) {
        strBuf[iChar] = mpiStrBuf[index + iChar];
      }
      fieldBuf.append(strBuf);
      fieldBuf.append("\"");
      fields.emplace_back(fieldBuf.c_str());
      fieldBuf.clear();
    }

    /*--- All ranks close the file after writing. ---*/

    MPI_File_close(&fhw);

#endif
  } else {
    /*--- Multizone problems require the number of the zone to be appended. ---*/

    filename = config->GetFilename(filename, ".csv", config->GetTimeIter());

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

    /*--- Open the restart file ---*/

    restartFile.open(filename.data(), ios::in);

    /*--- In case there is no restart file ---*/

    if (restartFile.fail()) {
      SU2_MPI::Error(string("SU2 solution file ") + filename + string(" not found"), CURRENT_FUNCTION);
    }

    /*--- Identify the number of fields (and names) in the restart file ---*/

    getline(restartFile, textLine);

    fields = PrintingToolbox::Split(textLine, ',');

    for (unsigned short iField = 0; iField < fields.size(); iField++) {
      PrintingToolbox::Trim(fields[iField]);
    }

    /*--- Close the file (the solution date is read later). ---*/

    restartFile.close();

    /*--- Set the number of variables, one per field in the
     restart file (without including the PointID) ---*/

    nVar = fields.size() - 1;
  }
}

void CBaselineSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/

  string restartFilename;
  unsigned long index;
  unsigned short iDim, iVar;
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());
  unsigned short iInst = config->GetiInst();
  bool steadyRestart = config->GetSteadyRestart();
  TurbModel turbModel = config->GetKindTurbModel();

  auto* coord = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) coord[iDim] = 0.0;

  /*--- Skip coordinates ---*/

  unsigned short skipVars = geometry[iInst]->GetnDim();

  /*--- Retrieve filename from config ---*/

  if (adjoint) {
    restartFilename = config->GetSolutionAdjFileName();
    restartFilename = config->GetObjFuncExtension(restartFilename);
  } else {
    restartFilename = config->GetSolutionFileName();
  }

  /*--- Output the file name to the console. ---*/

  if (rank == MASTER_NODE) cout << "Reading and storing the solution from " << restartFilename << "." << endl;

  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  if (config->GetReadBinaryRestart()) {
    restartFilename = config->GetFilename(restartFilename, ".dat", iter);
    ReadSU2RestartBinary(geometry[iInst], config, restartFilename);
  } else {
    restartFilename = config->GetFilename(restartFilename, ".csv", iter);
    ReadSU2RestartASCII(geometry[iInst], config, restartFilename);
  }

  int counter = 0;
  long iPointLocal = 0;
  unsigned long iPointGlobal = 0;

  /*--- Load data from the restart into correct containers. ---*/

  for (iPointGlobal = 0; iPointGlobal < geometry[iInst]->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry[iInst]->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      index = counter * restartVars[1];
      for (iVar = 0; iVar < nVar; iVar++) solution[iVar] = restartData[index + iVar];
      nodes->SetSolution(iPointLocal, solution);

      /*--- For dynamic meshes, read in and store the
       grid coordinates and grid velocities for each node. ---*/

      if (dynamicGrid && updateGeo) {
        /*--- First, remove any variables for the turbulence model that
         appear in the restart file before the grid velocities. ---*/

        if (turbModel == TurbModel::SA) {
          index++;
        } else if (turbModel == TurbModel::SST) {
          index += 2;
        }

        /*--- Read in the next 2 or 3 variables which are the grid velocities ---*/
        /*--- If we are restarting the solution from a previously computed static calculation (no grid movement) ---*/
        /*--- the grid velocities are set to 0. This is useful for FSI computations ---*/

        su2double gridVel[3] = {0.0, 0.0, 0.0};
        if (!steadyRestart) {
          /*--- Rewind the index to retrieve the Coords. ---*/
          index = counter * restartVars[1];
          for (iDim = 0; iDim < nDim; iDim++) {
            coord[iDim] = restartData[index + iDim];
          }

          /*--- Move the index forward to get the grid velocities. ---*/
          index = counter * restartVars[1] + skipVars + nVar;
          for (iDim = 0; iDim < nDim; iDim++) {
            gridVel[iDim] = restartData[index + iDim];
          }
        }

        for (iDim = 0; iDim < nDim; iDim++) {
          geometry[iInst]->nodes->SetCoord(iPointLocal, iDim, coord[iDim]);
          geometry[iInst]->nodes->SetGridVel(iPointLocal, iDim, gridVel[iDim]);
        }
      }

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- MPI solution ---*/

  InitiateComms(geometry[iInst], config, MpiQuantities::SOLUTION);
  CompleteComms(geometry[iInst], config, MpiQuantities::SOLUTION);

  /*--- Update the geometry for flows on dynamic meshes ---*/

  if (dynamicGrid && updateGeo) {
    /*--- Communicate the new coordinates and grid velocities at the halos ---*/

    geometry[iInst]->InitiateComms(geometry[iInst], config, MpiQuantities::COORDINATES);
    geometry[iInst]->CompleteComms(geometry[iInst], config, MpiQuantities::COORDINATES);

    geometry[iInst]->InitiateComms(geometry[iInst], config, MpiQuantities::GRID_VELOCITY);
    geometry[iInst]->CompleteComms(geometry[iInst], config, MpiQuantities::GRID_VELOCITY);
  }

  delete[] coord;

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};
}

void CBaselineSolver::LoadRestartFSI(CGeometry* geometry, CConfig* config, int iter) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/
  string filename;
  unsigned long index;
  unsigned short iVar;
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());

  /*--- Retrieve filename from config ---*/
  if (adjoint) {
    filename = config->GetSolutionAdjFileName();
    filename = config->GetObjFuncExtension(filename);
  } else {
    filename = config->GetSolutionFileName();
  }

  /*--- Output the file name to the console. ---*/

  if (rank == MASTER_NODE) cout << "Reading and storing the solution from " << filename << "." << endl;

  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  if (config->GetReadBinaryRestart()) {
    filename = config->GetFilename(filename, ".dat", iter);
    ReadSU2RestartBinary(geometry, config, filename);
  } else {
    filename = config->GetFilename(filename, ".csv", iter);
    ReadSU2RestartASCII(geometry, config, filename);
  }

  unsigned short nVarLocal = restartVars[1];
  auto* solutionLocal = new su2double[nVarLocal];

  int counter = 0;
  long iPointLocal = 0;
  unsigned long iPointGlobal = 0;

  /*--- Load data from the restart into correct containers. ---*/

  for (iPointGlobal = 0; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      index = counter * restartVars[1];
      for (iVar = 0; iVar < nVarLocal; iVar++) solution[iVar] = restartData[index + iVar];
      nodes->SetSolution(iPointLocal, solution);

      /*--- Increment the overall counter for how many points have been loaded. ---*/

      counter++;
    }
  }

  delete[] solutionLocal;
}

CBaselineSolver::~CBaselineSolver() {
  SU2_ZONE_SCOPED
  delete nodes;
}
