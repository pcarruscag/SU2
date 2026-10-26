/*!
 * \file CBaselineSolver_FEM.cpp
 * \brief Main subroutines for CBaselineSolver_FEM class.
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

#include "../../include/solvers/CBaselineSolver_FEM.hpp"

CBaselineSolverFEM::CBaselineSolverFEM() : CSolver() {}

CBaselineSolverFEM::CBaselineSolverFEM(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define geometry constants in the solver structure ---*/

  nDim = geometry->GetnDim();

  /*--- Create an object of the class CMeshFEM_DG and retrieve the necessary
   geometrical information for the FEM DG solver. If necessary, it is
   possible to increase nMatchingFacesWithHaloElem a bit, such that
   the computation of the external faces may be more efficient when
   using multiple threads. ---*/

  auto* dgGeometry = dynamic_cast<CMeshFEMDG*>(geometry);

  nVolElemTot = dgGeometry->GetNVolElemTot();
  nVolElemOwned = dgGeometry->GetNVolElemOwned();
  volElem = dgGeometry->GetVolElem();

  /*--- Routines to access the number of variables and string names. ---*/

  SetOutputVariables(geometry, config);

  /*--- Determine the total number of DOFs stored on this rank and allocate the memory
   to store the conservative variables. ---*/
  nDOFsLocOwned = 0;
  for (unsigned long i = 0; i < nVolElemOwned; ++i) nDOFsLocOwned += volElem[i].nDOFsSol;

  nDOFsLocTot = nDOFsLocOwned;
  for (unsigned long i = nVolElemOwned; i < nVolElemTot; ++i) nDOFsLocTot += volElem[i].nDOFsSol;

  vecSolDOFs.resize(nVar * nDOFsLocTot);

  /*--- Determine the global number of DOFs. ---*/
#ifdef HAVE_MPI
  SU2_MPI::Allreduce(&nDOFsLocOwned, &nDOFsGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
#else
  nDOFsGlobal = nDOFsLocOwned;
#endif

  /*--- Store the number of DOFs in the geometry class in case of restart. ---*/
  geometry->SetnPointDomain(nDOFsLocOwned);
  geometry->SetGlobalNPointDomain(nDOFsGlobal);

  /*--- Initialize the solution to zero. ---*/

  unsigned long ii = 0;
  for (unsigned long i = 0; i < nDOFsLocTot; ++i) {
    for (unsigned short j = 0; j < nVar; ++j, ++ii) {
      vecSolDOFs[ii] = 0.0;
    }
  }
}

void CBaselineSolverFEM::SetOutputVariables(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Open the restart file and extract the nVar and field names. ---*/

  string tag, textLine, adjExt, unstExt;
  unsigned long timeIter = config->GetTimeIter();

  ifstream restartFile;
  string filename;

  /*--- Retrieve filename from config ---*/

  filename = config->GetSolutionFileName();

  /*--- Unsteady problems require an iteration number to be appended. ---*/

  if (config->GetTimeDomain()) {
    filename = config->GetUnsteadyFileName(filename, SU2_TYPE::Int(timeIter), ".dat");
  }

  /*--- Read only the number of variables in the restart file. ---*/

  if (config->GetReadBinaryRestart()) {
    int nVarBuf = SU2_RESTART_HEADER_SIZE;
    int varBuf[SU2_RESTART_HEADER_SIZE];

#ifndef HAVE_MPI

    /*--- Serial binary input. ---*/

    FILE* fhw;
    fhw = fopen(filename.c_str(), "rb");
    size_t ret;

    /*--- Error check for opening the file. ---*/

    if (!fhw) SU2_MPI::Error(string("Unable to open SU2 restart file ") + filename, CURRENT_FUNCTION);

    /*--- First, read the number of variables and points. ---*/

    ret = fread(varBuf, sizeof(int), nVarBuf, fhw);
    if (ret != (unsigned long)nVarBuf) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (varBuf[0] != SU2_RESTART_MAGIC_NUMBER)
      SU2_MPI::Error(string("File ") + filename + string(" is not a binary SU2 restart file.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);

    /*--- Close the file. ---*/

    fclose(fhw);

#else

    /*--- Parallel binary input using MPI I/O. ---*/

    MPI_File fhw;
    int ierr;

    /*--- All ranks open the file using MPI. ---*/

    char fname[100];
    strcpy(fname, filename.c_str());
    ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

    /*--- Error check opening the file. ---*/

    if (ierr) SU2_MPI::Error(string("Unable to open SU2 restart file ") + filename, CURRENT_FUNCTION);

    /*--- First, read the number of variables and points (i.e., cols and rows),
     which we will need in order to read the file later. Also, read the
     variable string names here. Only the master rank reads the header. ---*/

    if (rank == MASTER_NODE) MPI_File_read(fhw, varBuf, nVarBuf, MPI_INT, MPI_STATUS_IGNORE);

    /*--- Broadcast the number of variables to all procs and store more clearly. ---*/

    SU2_MPI::Bcast(varBuf, nVarBuf, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (varBuf[0] != SU2_RESTART_MAGIC_NUMBER)
      SU2_MPI::Error(string("File ") + filename + string(" is not a binary SU2 restart file.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);

    /*--- All ranks close the file after writing. ---*/

    MPI_File_close(&fhw);

#endif

    /*--- Set the number of variables, one per field in the
     restart file (without including the PointID) ---*/

    nVar = varBuf[1];

  } else {
    /*--- First, check that this is not a binary restart file. ---*/

    int magicNumber;

#ifndef HAVE_MPI

    /*--- Serial binary input. ---*/

    FILE* fhw;
    fhw = fopen(filename.c_str(), "rb");
    size_t ret;

    /*--- Error check for opening the file. ---*/

    if (!fhw) SU2_MPI::Error(string("Unable to open SU2 restart file ") + filename, CURRENT_FUNCTION);

    /*--- Attempt to read the first int, which should be our magic number. ---*/

    ret = fread(&magicNumber, sizeof(int), 1, fhw);
    if (ret != 1) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (magicNumber == SU2_RESTART_MAGIC_NUMBER)
      SU2_MPI::Error(string("File ") + filename + string(" is a binary SU2 restart file, expected ASCII.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);
    fclose(fhw);

#else

    /*--- Parallel binary input using MPI I/O. ---*/

    MPI_File fhw;
    int ierr;

    /*--- All ranks open the file using MPI. ---*/

    char fname[100];
    strcpy(fname, filename.c_str());
    ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

    /*--- Error check opening the file. ---*/

    if (ierr) SU2_MPI::Error(string("Unable to open SU2 restart file ") + filename, CURRENT_FUNCTION);

    /*--- Have the master attempt to read the magic number. ---*/

    if (rank == MASTER_NODE) MPI_File_read(fhw, &magicNumber, 1, MPI_INT, MPI_STATUS_IGNORE);

    /*--- Broadcast the number of variables to all procs and store clearly. ---*/

    SU2_MPI::Bcast(&magicNumber, 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

    /*--- Check that this is an SU2 binary file. SU2 binary files
     have the hex representation of "SU2" as the first int in the file. ---*/

    if (magicNumber == SU2_RESTART_MAGIC_NUMBER)
      SU2_MPI::Error(string("File ") + filename + string(" is a binary SU2 restart file, expected ASCII.\n") +
                         string("SU2 reads/writes binary restart files by default.\n") +
                         string("Note that backward compatibility for ASCII restart files is\n") +
                         string("possible with the READ_BINARY_RESTART option."),
                     CURRENT_FUNCTION);

    MPI_File_close(&fhw);

#endif

    /*--- Open the restart file ---*/

    restartFile.open(filename.data(), ios::in);

    /*--- In case there is no restart file ---*/

    if (restartFile.fail())
      SU2_MPI::Error(string("SU2 solution file ") + filename + string(" not found"), CURRENT_FUNCTION);

    /*--- Identify the number of fields (and names) in the restart file ---*/

    getline(restartFile, textLine);

    stringstream ss(textLine);
    while (ss >> tag) {
      config->fields.push_back(tag);
      if (ss.peek() == ',') ss.ignore();
    }

    /*--- Close the file (the solution date is read later). ---*/

    restartFile.close();

    /*--- Set the number of variables, one per field in the
     restart file (without including the PointID) ---*/

    nVar = config->fields.size() - 1;

    /*--- Clear the fields vector since we'll read it again. ---*/

    config->fields.clear();
  }
}

void CBaselineSolverFEM::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter,
                                     bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/
  unsigned short iVar;
  unsigned long index;

  string restartFilename = config->GetSolutionFileName();

  int counter = 0;
  long iPointLocal = 0;
  unsigned long iPointGlobal = 0;
  unsigned short rbufNotMatching = 0;
  unsigned long nDOFRead = 0;

  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  if (config->GetReadBinaryRestart()) {
    restartFilename = config->GetFilename(restartFilename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
  } else {
    restartFilename = config->GetFilename(restartFilename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
  }

  /*--- Load data from the restart into correct containers. ---*/

  counter = 0;
  for (iPointGlobal = 0; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      index = counter * restartVars[1];
      for (iVar = 0; iVar < nVar; iVar++) {
        vecSolDOFs[nVar * iPointLocal + iVar] = restartData[index + iVar];
      }
      /*--- Update the local counter nDOFRead. ---*/
      ++nDOFRead;

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- Detect a wrong solution file ---*/
  if (nDOFRead < nDOFsLocOwned) rbufNotMatching = 1;

#ifdef HAVE_MPI
  unsigned short sbufNotMatching = rbufNotMatching;
  SU2_MPI::Allreduce(&sbufNotMatching, &rbufNotMatching, 1, MPI_UNSIGNED_SHORT, MPI_MAX, SU2_MPI::GetComm());
#endif

  if (rbufNotMatching != 0)
    SU2_MPI::Error(string("The solution file ") + restartFilename + string(" doesn't match with the mesh file!\n") +
                       string("It could be empty lines at the end of the file."),
                   CURRENT_FUNCTION);

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};
}

CBaselineSolverFEM::~CBaselineSolverFEM() = default;
