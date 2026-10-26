/*!
 * \file SU2_SOL.cpp
 * \brief Main file for the solution export/conversion code (SU2_SOL).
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

#include "../include/SU2_SOL.hpp"

using namespace std;

int main(int argc, char* argv[]) {
  unsigned short iZone, iInst;
  su2double startTime = 0.0, stopTime = 0.0, usedTime = 0.0;

  char configFileName[MAX_STRING_SIZE];

  /*--- MPI initialization ---*/

  SU2_MPI::Init(&argc, &argv);
  SU2_MPI::Comm mpiCommunicator = SU2_MPI::GetComm();

  const int rank = SU2_MPI::GetRank();
  const int size = SU2_MPI::GetSize();

  /*--- Pointer to different structures that will be used throughout the entire code ---*/

  COutput** output = nullptr;
  CGeometry*** geometryContainer = nullptr;
  CSolver*** solverContainer = nullptr;
  CConfig** configContainer = nullptr;
  CConfig* driverConfig = nullptr;
  unsigned short* nInst = nullptr;

  /*--- Load in the number of zones and spatial dimensions in the mesh file (if no config
   file is specified, default.cfg is used) ---*/

  if (argc == 2 || argc == 3) {
    strcpy(configFileName, argv[1]);
  } else {
    strcpy(configFileName, "default.cfg");
  }

  CConfig* config = nullptr;
  config = new CConfig(configFileName, Su2Component::SU2_SOL);

  const auto nZone = config->GetnZone();

  /*--- Definition of the containers per zones ---*/

  solverContainer = new CSolver**[nZone]();
  configContainer = new CConfig*[nZone]();
  geometryContainer = new CGeometry**[nZone]();
  nInst = new unsigned short[nZone];
  driverConfig = nullptr;
  output = new COutput*[nZone]();

  for (iZone = 0; iZone < nZone; iZone++) {
    nInst[iZone] = 1;
  }

  /*--- Initialize the configuration of the driver ---*/
  driverConfig = new CConfig(configFileName, Su2Component::SU2_SOL, false);

  /*--- Initialize a char to store the zone filename ---*/
  char zoneFileName[MAX_STRING_SIZE];

  /*--- Store a boolean for multizone problems ---*/
  const bool multizone = config->GetMultizoneProblem();

  /*--- Loop over all zones to initialize the various classes. In most
   cases, nZone is equal to one. This represents the solution of a partial
   differential equation on a single block, unstructured mesh. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Definition of the configuration option class for all zones. In this
     constructor, the input configuration file is parsed and all options are
     read and stored. ---*/

    if (driverConfig->GetnConfigFiles() > 0) {
      strcpy(zoneFileName, driverConfig->GetConfigFilename(iZone).c_str());
      configContainer[iZone] = new CConfig(driverConfig, zoneFileName, Su2Component::SU2_SOL, iZone, nZone, true);
    } else {
      configContainer[iZone] = new CConfig(driverConfig, configFileName, Su2Component::SU2_SOL, iZone, nZone, true);
    }

    configContainer[iZone]->SetMPICommunicator(mpiCommunicator);
  }

  /*--- Set the multizone part of the problem. ---*/
  if (multizone) {
    for (iZone = 0; iZone < nZone; iZone++) {
      /*--- Set the interface markers for multizone ---*/
      configContainer[iZone]->SetMultizone(driverConfig, configContainer);
    }
  }

  /*--- Read the geometry for each zone ---*/
  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Determine whether or not the FEM solver is used, which decides the
     type of geometry classes that are instantiated. ---*/
    const bool femSolver = configContainer[iZone]->GetFEMSolver();

    /*--- Read the number of instances for each zone ---*/

    nInst[iZone] = configContainer[iZone]->GetnTimeInstances();

    geometryContainer[iZone] = new CGeometry*[nInst[iZone]];
    solverContainer[iZone] = new CSolver*[nInst[iZone]];

    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      /*--- Allocate solver. ---*/
      solverContainer[iZone][iInst] = nullptr;

      configContainer[iZone]->SetiInst(iInst);

      /*--- Definition of the geometry class to store the primal grid in the partitioning process. ---*/

      CGeometry* geometryAux = nullptr;

      /*--- All ranks process the grid and call ParMETIS for partitioning ---*/

      geometryAux = new CPhysicalGeometry(configContainer[iZone], iZone, nZone);

      /*--- Color the initial grid and set the send-receive domains (ParMETIS) ---*/

      if (femSolver)
        geometryAux->SetColorFEMGridParallel(configContainer[iZone]);
      else
        geometryAux->SetColorGridParallel(configContainer[iZone]);

      /*--- Allocate the memory of the current domain, and divide the grid between the nodes ---*/

      geometryContainer[iZone][iInst] = nullptr;

      /*--- Build the grid data structures using the ParMETIS coloring. ---*/

      if (femSolver) {
        switch (configContainer[iZone]->GetKindFEMFlow()) {
          case DG: {
            geometryContainer[iZone][iInst] = new CMeshFEMDG(geometryAux, configContainer[iZone]);
            break;
          }
        }
      } else {
        geometryContainer[iZone][iInst] = new CPhysicalGeometry(geometryAux, configContainer[iZone]);
      }

      /*--- Deallocate the memory of geometryAux ---*/

      delete geometryAux;

      /*--- Add the Send/Receive boundaries ---*/

      geometryContainer[iZone][iInst]->SetSendReceive(configContainer[iZone]);

      /*--- Add the Send/Receive boundaries ---*/

      geometryContainer[iZone][iInst]->SetBoundaries(configContainer[iZone]);

      /*--- Create the vertex structure (required for MPI) ---*/

      if (rank == MASTER_NODE) cout << "Identify vertices." << endl;
      geometryContainer[iZone][iInst]->SetVertex(configContainer[iZone]);

      /*--- Store the global to local mapping after preprocessing. ---*/

      if (rank == MASTER_NODE) cout << "Storing a mapping from global to local point index." << endl;
      geometryContainer[iZone][iInst]->SetGlobalToLocalPoint();

      /*--- Create the point-to-point MPI communication structures for the fvm solver. ---*/

      if (!femSolver)
        geometryContainer[iZone][iInst]->PreprocessP2PComms(geometryContainer[iZone][iInst], configContainer[iZone]);

      /* Test for a fem solver, because some more work must be done. */

      if (femSolver) {
        /*--- Carry out a dynamic cast to CMeshFEM_DG, such that it is not needed to
         define all virtual functions in the base class CGeometry. ---*/
        auto* dgMesh = dynamic_cast<CMeshFEMDG*>(geometryContainer[iZone][iInst]);

        /*--- Determine the standard elements for the volume elements. ---*/
        if (rank == MASTER_NODE) cout << "Creating standard volume elements." << endl;
        dgMesh->CreateStandardVolumeElements(configContainer[iZone]);

        /*--- Create the face information needed to compute the contour integral
         for the elements in the Discontinuous Galerkin formulation. ---*/
        if (rank == MASTER_NODE) cout << "Creating face information." << endl;
        dgMesh->CreateFaces(configContainer[iZone]);
      }
    }
  }

  const bool fsi = configContainer[ZONE_0]->GetFSISimulation();
  const bool femSolver = configContainer[ZONE_0]->GetFEMSolver();

  /*--- Set up a timer for performance benchmarking (preprocessing time is included) ---*/

  startTime = SU2_MPI::Wtime();

  if (rank == MASTER_NODE)
    cout << endl << "------------------------- Solution Postprocessing -----------------------" << endl;

  /*---  Check whether this is an FSI, fluid unsteady, harmonic balance or structural dynamic simulation and call the
   solution merging routines accordingly.---*/

  if (multizone) {
    bool timeDomain = driverConfig->GetTimeDomain();

    if (timeDomain) {
      su2double physicalDt, physicalT;
      unsigned long timeIter = 0;
      bool stopCalc = false;

      /*--- Physical time step ---*/
      physicalDt = driverConfig->GetTimeStep();

      /*--- Check for an unsteady restart. Update timeIter if necessary. ---*/
      if (driverConfig->GetRestart()) {
        timeIter = driverConfig->GetRestartIter();
      }

      /*--- Instantiate the solvers for each zone. ---*/
      for (iZone = 0; iZone < nZone; iZone++) {
        configContainer[iZone]->SetiInst(INST_0);
        configContainer[iZone]->SetTimeIter(timeIter);
        solverContainer[iZone][INST_0] = new CBaselineSolver(geometryContainer[iZone][INST_0], configContainer[iZone]);

        output[iZone] = new CBaselineOutput(configContainer[iZone], geometryContainer[iZone][INST_0]->GetnDim(),
                                            solverContainer[iZone][INST_0]);
        output[iZone]->PreprocessVolumeOutput(configContainer[iZone]);
        output[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);
      }

      /*--- Loop over the whole time domain ---*/
      while (timeIter < driverConfig->GetnTimeIter()) {
        /*--- Check if the maximum time has been surpassed. ---*/
        physicalT = (timeIter + 1) * physicalDt;
        if (physicalT >= driverConfig->GetMaxTime()) stopCalc = true;

        if ((timeIter + 1 == driverConfig->GetnTimeIter()) ||  // The last time iteration
            (stopCalc) ||                                      // We have surpassed the requested time
            ((timeIter == 0) || (timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) ==
                                 0))  // The iteration has been requested
        ) {
          if (rank == MASTER_NODE)
            cout << "Writing the volume solution for time step " << timeIter << ", t = " << physicalT << " s ." << endl;

          /*--- Load the restart for all the zones. ---*/
          for (iZone = 0; iZone < nZone; iZone++) {
            /*--- Set the current iteration number in the config class. ---*/
            configContainer[iZone]->SetTimeIter(timeIter);
            /*--- So far, only enabled for single-instance problems ---*/
            configContainer[iZone]->SetiInst(INST_0);
            solverContainer[iZone][INST_0]->LoadRestart(geometryContainer[iZone], &solverContainer[iZone],
                                                        configContainer[iZone], timeIter, true);
          }

          for (iZone = 0; iZone < nZone; iZone++) {
            WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                       output[iZone], timeIter);
          }
        }

        timeIter++;
        if (stopCalc) break;
      }
    } else {
      /*--- Steady simulation: merge the solution files for each zone. ---*/
      for (iZone = 0; iZone < nZone; iZone++) {
        configContainer[iZone]->SetiInst(INST_0);
        /*--- Definition of the solution class ---*/
        solverContainer[iZone][INST_0] = new CBaselineSolver(geometryContainer[iZone][INST_0], configContainer[iZone]);
        solverContainer[iZone][INST_0]->LoadRestart(geometryContainer[iZone], &solverContainer[iZone],
                                                    configContainer[iZone], 0, true);
        output[iZone] = new CBaselineOutput(configContainer[iZone], geometryContainer[iZone][INST_0]->GetnDim(),
                                            solverContainer[iZone][INST_0]);
        output[iZone]->PreprocessVolumeOutput(configContainer[iZone]);
        output[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);
      }
      for (iZone = 0; iZone < nZone; iZone++) {
        WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                   output[iZone], 0);
      }
    }

  } else if (fsi) {
    if (nZone < 2) {
      SU2_MPI::Error("For multizone computations, please add the number of zones as a second argument for SU2_SOL.",
                     CURRENT_FUNCTION);
    }

    su2double physicalDt, physicalT;
    unsigned long timeIter = 0, timeIterFlow = 0, timeIterFEM = 0;
    bool stopCalc = false;
    bool solutionInstantiatedFlow = false, solutionInstantiatedFEM = false;

    /*--- Check for an unsteady restart. Update ExtIter if necessary. ---*/
    if (configContainer[ZONE_0]->GetRestart()) {
      timeIterFlow = configContainer[ZONE_0]->GetRestartIter();
      timeIterFEM = configContainer[ZONE_1]->GetRestartIter();
      if (timeIterFlow != timeIterFEM) {
        SU2_MPI::Error("For multizone computations, please add the number of zones as a second argument for SU2_SOL.",
                       CURRENT_FUNCTION);
      } else {
        timeIter = timeIterFlow;
      }
    }

    while (timeIter < configContainer[ZONE_0]->GetnTimeIter()) {
      /*--- Check several conditions in order to merge the correct time step files. ---*/

      physicalDt = configContainer[ZONE_0]->GetDeltaUnstTime();
      physicalT = (timeIter + 1) * physicalDt;
      if (physicalT >= configContainer[ZONE_0]->GetTotalUnstTime()) stopCalc = true;

      if (((timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter()) ||
           ((timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0) && (timeIter != 0) &&
            (configContainer[ZONE_0]->GetTimeMarching() != TimeMarching::DT_STEPPING_1ST) &&
            (configContainer[ZONE_0]->GetTimeMarching() != TimeMarching::DT_STEPPING_2ND)) ||
           (stopCalc) ||
           (((configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
             (configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) &&
            ((timeIter == 0) || (timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0))))

          &&

          ((timeIter + 1 == configContainer[ZONE_1]->GetnTimeIter()) || (stopCalc) ||
           ((configContainer[ZONE_1]->GetTimeDomain()) &&
            ((timeIter == 0) || (timeIter % configContainer[ZONE_1]->GetVolumeOutputFrequency(0) == 0))))

      ) {
        /*--- Set the current iteration number in the config class. ---*/
        configContainer[ZONE_0]->SetTimeIter(timeIter);
        configContainer[ZONE_1]->SetTimeIter(timeIter);

        /*--- Read in the restart file for this time step ---*/

        /*--- For the fluid zone (ZONE_0) ---*/
        /*--- Either instantiate the solution class or load a restart file. ---*/
        if (!solutionInstantiatedFlow &&
            (timeIter == 0 ||
             ((configContainer[ZONE_0]->GetRestart() &&
               (SU2_TYPE::Int(timeIter) == SU2_TYPE::Int(configContainer[ZONE_0]->GetRestartIter()))) ||
              timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0 ||
              timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter()))) {
          solverContainer[ZONE_0][INST_0] =
              new CBaselineSolver(geometryContainer[ZONE_0][INST_0], configContainer[ZONE_0]);
          output[ZONE_0] = new CBaselineOutput(configContainer[ZONE_0], geometryContainer[ZONE_0][INST_0]->GetnDim(),
                                               solverContainer[ZONE_0][INST_0]);
          output[ZONE_0]->PreprocessVolumeOutput(configContainer[ZONE_0]);
          output[ZONE_0]->PreprocessHistoryOutput(configContainer[ZONE_0], false);

          solutionInstantiatedFlow = true;
        }
        solverContainer[ZONE_0][INST_0]->LoadRestartFSI(geometryContainer[ZONE_0][INST_0], configContainer[ZONE_0],
                                                        timeIter);

        /*--- For the structural zone (ZONE_1) ---*/
        /*--- Either instantiate the solution class or load a restart file. ---*/
        /*--- Either instantiate the solution class or load a restart file. ---*/
        if (!solutionInstantiatedFEM &&
            (timeIter == 0 ||
             ((configContainer[ZONE_1]->GetRestart() &&
               (SU2_TYPE::Int(timeIter) == SU2_TYPE::Int(configContainer[ZONE_1]->GetRestartIter()))) ||
              timeIter % configContainer[ZONE_1]->GetVolumeOutputFrequency(0) == 0 ||
              timeIter + 1 == configContainer[ZONE_1]->GetnTimeIter()))) {
          solverContainer[ZONE_1][INST_0] =
              new CBaselineSolver(geometryContainer[ZONE_1][INST_0], configContainer[ZONE_1]);
          output[ZONE_1] = new CBaselineOutput(configContainer[ZONE_1], geometryContainer[ZONE_1][INST_0]->GetnDim(),
                                               solverContainer[ZONE_1][INST_0]);
          output[ZONE_1]->PreprocessVolumeOutput(configContainer[ZONE_1]);
          solutionInstantiatedFEM = true;
        }
        solverContainer[ZONE_1][INST_0]->LoadRestartFSI(geometryContainer[ZONE_1][INST_0], configContainer[ZONE_1],
                                                        timeIter);

        if (rank == MASTER_NODE) cout << "Writing the volume solution for time step " << timeIter << "." << endl;
        for (iZone = 0; iZone < nZone; iZone++) {
          WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                     output[iZone], timeIter);
        }
      }

      timeIter++;
      if (stopCalc) break;
    }

  } else if (femSolver) {
    if (config->GetTimeDomain()) {
      /*--- Unsteady DG simulation: merge all unsteady time steps. First,
       find the frequency and total number of files to write. ---*/

      su2double physicalDt, physicalT;
      unsigned long timeIter = 0;
      bool stopCalc = false;
      bool* solutionInstantiated = new bool[nZone];

      for (iZone = 0; iZone < nZone; iZone++) solutionInstantiated[iZone] = false;

      /*--- Check for an unsteady restart. Update ExtIter if necessary. ---*/
      if (configContainer[ZONE_0]->GetTimeDomain() && configContainer[ZONE_0]->GetRestart())
        timeIter = configContainer[ZONE_0]->GetRestartIter();

      while (timeIter < configContainer[ZONE_0]->GetnTimeIter()) {
        /*--- Check several conditions in order to merge the correct time step files. ---*/
        physicalDt = configContainer[ZONE_0]->GetDeltaUnstTime();
        physicalT = (timeIter + 1) * physicalDt;
        if (physicalT >= configContainer[ZONE_0]->GetTotalUnstTime()) stopCalc = true;

        if ((timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter()) ||
            ((timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0) && (timeIter != 0) &&
             !(configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::TIME_STEPPING)) ||
            (stopCalc) ||
            ((configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::TIME_STEPPING) &&
             ((timeIter == 0) || (timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0)))) {
          /*--- Read in the restart file for this time step ---*/
          for (iZone = 0; iZone < nZone; iZone++) {
            /*--- Set the current iteration number in the config class. ---*/
            configContainer[iZone]->SetTimeIter(timeIter);

            /*--- Either instantiate the solution class or load a restart file. ---*/
            if (!solutionInstantiated[iZone] &&
                (timeIter == 0 || (configContainer[ZONE_0]->GetRestart() &&
                                   ((long)timeIter == SU2_TYPE::Int(configContainer[ZONE_0]->GetRestartIter()) ||
                                    timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0 ||
                                    timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter())))) {
              solverContainer[iZone][INST_0] =
                  new CBaselineSolverFEM(geometryContainer[iZone][INST_0], configContainer[iZone]);
              output[iZone] = new CBaselineOutput(configContainer[ZONE_0], geometryContainer[ZONE_0][INST_0]->GetnDim(),
                                                  solverContainer[ZONE_0][INST_0]);
              output[iZone]->PreprocessVolumeOutput(configContainer[ZONE_0]);
              output[iZone]->PreprocessHistoryOutput(configContainer[ZONE_0], false);
              solutionInstantiated[iZone] = true;
            }
            solverContainer[iZone][INST_0]->LoadRestart(&geometryContainer[iZone][INST_0], &solverContainer[iZone],
                                                        configContainer[iZone], (int)timeIter, true);
          }

          if (rank == MASTER_NODE) cout << "Writing the volume solution for time step " << timeIter << "." << endl;

          for (iZone = 0; iZone < nZone; iZone++) {
            WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                       output[iZone], timeIter);
          }
        }

        timeIter++;
        if (stopCalc) break;
      }

    } else {
      /*--- Steady simulation: merge the single solution file. ---*/

      for (iZone = 0; iZone < nZone; iZone++) {
        /*--- Definition of the solution class ---*/

        solverContainer[iZone][INST_0] =
            new CBaselineSolverFEM(geometryContainer[iZone][INST_0], configContainer[iZone]);
        output[iZone] = new CBaselineOutput(configContainer[ZONE_0], geometryContainer[ZONE_0][INST_0]->GetnDim(),
                                            solverContainer[ZONE_0][INST_0]);
        output[iZone]->PreprocessVolumeOutput(configContainer[ZONE_0]);
        output[iZone]->PreprocessHistoryOutput(configContainer[ZONE_0], false);
        solverContainer[iZone][INST_0]->LoadRestart(&geometryContainer[iZone][INST_0], &solverContainer[iZone],
                                                    configContainer[iZone], 0, true);
      }

      for (iZone = 0; iZone < nZone; iZone++) {
        WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                   output[iZone], 0);
      }
    }

  } else {
    if (configContainer[ZONE_0]->GetTimeDomain()) {
      /*--- Unsteady simulation: merge all unsteady time steps. First,
       find the frequency and total number of files to write. ---*/

      su2double physicalDt, physicalT;
      unsigned long timeIter = 0;
      bool stopCalc = false;
      bool* solutionInstantiated = new bool[nZone];

      for (iZone = 0; iZone < nZone; iZone++) solutionInstantiated[iZone] = false;

      /*--- Check for an unsteady restart. Update ExtIter if necessary. ---*/
      if (configContainer[ZONE_0]->GetTimeDomain() && configContainer[ZONE_0]->GetRestart())
        timeIter = configContainer[ZONE_0]->GetRestartIter();

      while (timeIter < configContainer[ZONE_0]->GetnTimeIter()) {
        /*--- Check several conditions in order to merge the correct time step files. ---*/
        physicalDt = configContainer[ZONE_0]->GetTimeStep();
        physicalT = (timeIter + 1) * physicalDt;
        if (physicalT >= configContainer[ZONE_0]->GetMaxTime()) stopCalc = true;

        if ((timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter()) ||
            ((timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0) && (timeIter != 0) &&
             (configContainer[ZONE_0]->GetTimeMarching() != TimeMarching::DT_STEPPING_1ST) &&
             (configContainer[ZONE_0]->GetTimeMarching() != TimeMarching::DT_STEPPING_2ND)) ||
            (stopCalc) ||
            (((configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
              (configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) &&
             ((timeIter == 0) || (timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0)))) {
          /*--- Read in the restart file for this time step ---*/
          for (iZone = 0; iZone < nZone; iZone++) {
            /*--- Set the current iteration number in the config class. ---*/
            configContainer[iZone]->SetTimeIter(timeIter);

            /*--- Either instantiate the solution class or load a restart file. ---*/
            if (!solutionInstantiated[iZone] &&
                (timeIter == 0 || (configContainer[ZONE_0]->GetRestart() &&
                                   ((long)timeIter == SU2_TYPE::Int(configContainer[ZONE_0]->GetRestartIter()) ||
                                    timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0 ||
                                    timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter())))) {
              solverContainer[iZone][INST_0] =
                  new CBaselineSolver(geometryContainer[iZone][INST_0], configContainer[iZone]);
              output[iZone] = new CBaselineOutput(configContainer[iZone], geometryContainer[iZone][INST_0]->GetnDim(),
                                                  solverContainer[iZone][INST_0]);
              output[iZone]->PreprocessVolumeOutput(configContainer[iZone]);
              output[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);

              solutionInstantiated[iZone] = true;
            }
            configContainer[iZone]->SetiInst(INST_0);
            solverContainer[iZone][INST_0]->LoadRestart(geometryContainer[iZone], &solverContainer[iZone],
                                                        configContainer[iZone], timeIter, true);
          }

          if (rank == MASTER_NODE) cout << "Writing the volume solution for time step " << timeIter << "." << endl;

          for (iZone = 0; iZone < nZone; iZone++) {
            WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                       output[iZone], timeIter);
          }
        }

        timeIter++;
        if (stopCalc) break;
      }

    }

    else if (configContainer[ZONE_0]->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE) {
      /*--- Read in the restart file for this time step ---*/
      for (iZone = 0; iZone < nZone; iZone++) {
        for (iInst = 0; iInst < nInst[iZone]; iInst++) {
          configContainer[iZone]->SetiInst(iInst);
          configContainer[iZone]->SetTimeIter(iInst);

          /*--- Either instantiate the solution class or load a restart file. ---*/
          solverContainer[iZone][iInst] = new CBaselineSolver(geometryContainer[iZone][iInst], configContainer[iZone]);
          solverContainer[iZone][iInst]->LoadRestart(geometryContainer[iZone], &solverContainer[iZone],
                                                     configContainer[iZone], iInst, true);
          output[iZone] = new CBaselineOutput(configContainer[iZone], geometryContainer[iZone][iInst]->GetnDim(),
                                              solverContainer[iZone][iInst]);
          output[iZone]->PreprocessVolumeOutput(configContainer[iZone]);
          output[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);

          /*--- Print progress in solution writing to the screen. ---*/
          if (rank == MASTER_NODE) {
            cout << "Storing the volume solution for time instance " << iInst << "." << endl;
          }

          WriteFiles(configContainer[iZone], geometryContainer[iZone][iInst], &solverContainer[iZone][iInst],
                     output[iZone], iInst);
        }
      }

    }

    else if (configContainer[ZONE_0]->GetTimeDomain()) {
      /*--- Dynamic simulation: merge all unsteady time steps. First,
       find the frequency and total number of files to write. ---*/

      su2double physicalDt, physicalT;
      unsigned long timeIter = 0;
      bool stopCalc = false;
      bool solutionInstantiated = false;

      /*--- Check for an dynamic restart (structural analysis). Update ExtIter if necessary. ---*/
      if (configContainer[ZONE_0]->GetKindSolver() == MainSolver::FEM_ELASTICITY &&
          configContainer[ZONE_0]->GetRestart())
        timeIter = configContainer[ZONE_0]->GetRestartIter();

      while (timeIter < configContainer[ZONE_0]->GetnTimeIter()) {
        /*--- Check several conditions in order to merge the correct time step files. ---*/
        /*--- If the solver is structural, the total and delta_t are obtained from different functions. ---*/

        physicalDt = configContainer[ZONE_0]->GetTimeStep();
        physicalT = (timeIter + 1) * physicalDt;
        if (physicalT >= configContainer[ZONE_0]->GetMaxTime()) stopCalc = true;

        if ((timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter()) || (stopCalc) ||
            ((configContainer[ZONE_0]->GetTimeDomain()) &&
             ((timeIter == 0) || (timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0)))) {
          /*--- Set the current iteration number in the config class. ---*/
          configContainer[ZONE_0]->SetTimeIter(timeIter);

          /*--- Read in the restart file for this time step ---*/
          for (iZone = 0; iZone < nZone; iZone++) {
            /*--- Either instantiate the solution class or load a restart file. ---*/
            if (!solutionInstantiated &&
                (timeIter == 0 ||
                 ((configContainer[ZONE_0]->GetRestart() &&
                   (SU2_TYPE::Int(timeIter) == SU2_TYPE::Int(configContainer[ZONE_0]->GetRestartIter()))) ||
                  timeIter % configContainer[ZONE_0]->GetVolumeOutputFrequency(0) == 0 ||
                  timeIter + 1 == configContainer[ZONE_0]->GetnTimeIter()))) {
              solverContainer[iZone][INST_0] =
                  new CBaselineSolver(geometryContainer[iZone][INST_0], configContainer[iZone]);
              output[iZone] = new CBaselineOutput(configContainer[iZone], geometryContainer[iZone][INST_0]->GetnDim(),
                                                  solverContainer[iZone][INST_0]);
              output[iZone]->PreprocessVolumeOutput(configContainer[iZone]);
              output[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);

              solutionInstantiated = true;
            }
            configContainer[iZone]->SetiInst(INST_0);
            solverContainer[iZone][INST_0]->LoadRestart(geometryContainer[iZone], &solverContainer[iZone],
                                                        configContainer[iZone], timeIter, true);
          }

          if (rank == MASTER_NODE) cout << "Writing the volume solution for time step " << timeIter << "." << endl;
          for (iZone = 0; iZone < nZone; iZone++) {
            WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                       output[iZone], timeIter);
          }
        }

        timeIter++;
        if (stopCalc) break;
      }

    }

    else {
      /*--- Steady simulation: merge the single solution file. ---*/

      for (iZone = 0; iZone < nZone; iZone++) {
        configContainer[iZone]->SetiInst(INST_0);
        /*--- Definition of the solution class ---*/
        solverContainer[iZone][INST_0] = new CBaselineSolver(geometryContainer[iZone][INST_0], configContainer[iZone]);
        solverContainer[iZone][INST_0]->LoadRestart(geometryContainer[iZone], &solverContainer[iZone],
                                                    configContainer[iZone], 0, true);
        output[iZone] = new CBaselineOutput(configContainer[iZone], geometryContainer[iZone][INST_0]->GetnDim(),
                                            solverContainer[iZone][INST_0]);
        output[iZone]->PreprocessVolumeOutput(configContainer[iZone]);
        output[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);
      }
      for (iZone = 0; iZone < nZone; iZone++) {
        WriteFiles(configContainer[iZone], geometryContainer[iZone][INST_0], &solverContainer[iZone][INST_0],
                   output[iZone], 0);
      }
    }
  }

  delete config;
  config = nullptr;

  if (rank == MASTER_NODE)
    cout << endl << "------------------------- Finalize Solver -------------------------" << endl;

  if (geometryContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      for (iInst = 0; iInst < nInst[iZone]; iInst++) {
        if (geometryContainer[iZone][iInst] != nullptr) {
          delete geometryContainer[iZone][iInst];
        }
      }
      if (geometryContainer[iZone] != nullptr) delete[] geometryContainer[iZone];
    }
    delete[] geometryContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CGeometry container." << endl;

  if (solverContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      for (iInst = 0; iInst < nInst[iZone]; iInst++) {
        if (solverContainer[iZone][iInst] != nullptr) {
          delete solverContainer[iZone][iInst];
        }
      }
      if (solverContainer[iZone] != nullptr) delete[] solverContainer[iZone];
    }
    delete[] solverContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CSolver class." << endl;

  if (configContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (configContainer[iZone] != nullptr) {
        delete configContainer[iZone];
      }
    }
    delete[] configContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CConfig container." << endl;

  if (output != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (output[iZone] != nullptr) {
        delete output[iZone];
      }
    }
    delete[] output;
  }
  if (rank == MASTER_NODE) cout << "Deleted COutput class." << endl;

  /*--- Synchronization point after a single solver iteration. Compute the
   wall clock time required. ---*/

  stopTime = SU2_MPI::Wtime();

  /*--- Compute/print the total time for performance benchmarking. ---*/

  usedTime = stopTime - startTime;
  if (rank == MASTER_NODE) {
    cout << "\nCompleted in " << fixed << usedTime << " seconds on " << size;
    if (size == 1)
      cout << " core." << endl;
    else
      cout << " cores." << endl;
  }

  /*--- Exit the solver cleanly ---*/

  if (rank == MASTER_NODE)
    cout << endl << "------------------------- Exit Success (SU2_SOL) ------------------------" << endl << endl;

  /*--- Finalize MPI parallelization ---*/
  SU2_MPI::Finalize();

  return EXIT_SUCCESS;
}

void WriteFiles(CConfig* config, CGeometry* geometry, CSolver** solverContainer, COutput* output,
                unsigned long timeIter) {
  /*--- Load history data (volume output might require some values) --- */

  output->SetHistoryOutput(geometry, solverContainer, config, timeIter, 0, 0);

  /*--- Load the data --- */

  output->LoadData(geometry, config, solverContainer);

  /*--- Set the filenames ---*/

  output->SetVolumeFilename(config->GetVolumeFileName());

  output->SetSurfaceFilename(config->GetSurfCoeffFileName());

  for (unsigned short iFile = 0; iFile < config->GetnVolumeOutputFiles(); iFile++) {
    auto fileFormat = config->GetVolumeOutputFiles();
    if (fileFormat[iFile] != OutputType::RESTART_ASCII && fileFormat[iFile] != OutputType::RESTART_BINARY &&
        fileFormat[iFile] != OutputType::CSV)
      output->WriteToFile(config, geometry, fileFormat[iFile]);
  }
}
