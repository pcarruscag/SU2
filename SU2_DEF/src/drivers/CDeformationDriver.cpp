/*!
 * \file CDeformationDriver.cpp
 * \brief Main subroutines for driving the mesh deformation.
 * \author A. Gastaldi, H. Patel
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
 * modify it under the terms of the GNU Lesser/ General Public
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

#include "../../include/drivers/CDeformationDriver.hpp"

#include "../../../Common/include/geometry/CPhysicalGeometry.hpp"
#include "../../../SU2_CFD/include/numerics/elasticity/CFEALinearElasticity.hpp"
#include "../../../SU2_CFD/include/output/CMeshOutput.hpp"
#include "../../../SU2_CFD/include/solvers/CMeshSolver.hpp"

#include "../../../Common/include/grid_movement/CVolumetricMovementFactory.hpp"

using namespace std;

CDeformationDriver::CDeformationDriver(char* confFile, SU2_Comm mpiCommunicator)
    : CDriverBase(confFile, 1, mpiCommunicator) {
  /*--- Preprocessing of the config files. ---*/

  PreprocessInput();

  /*--- Set up a timer for performance benchmarking. ---*/

  startTime = SU2_MPI::Wtime();

  /*--- Preprocessing of the geometry for all zones. ---*/

  InitializeGeometry();

  /*--- Preprocessing of the output for all zones. ---*/

  PreprocessOutput();

  if (driverConfig->GetDeformMesh()) {
    /*--- Preprocessing of the mesh solver for all zones. ---*/

    InitializeSolver();

    /*--- Preprocessing of the mesh solver for all zones. ---*/

    InitializeNumerics();
  }

  /*--- Preprocessing time is reported now, but not included in the next compute portion. ---*/

  stopTime = SU2_MPI::Wtime();

  /*--- Compute the total time for performance benchmarking. ---*/

  usedTime = stopTime - startTime;
  usedTimePreproc = usedTime;
  usedTimeCompute = 0.0;
}

void CDeformationDriver::PreprocessInput() {
  /*--- Initialize a char to store the zone filename. ---*/

  char zoneFileName[MAX_STRING_SIZE];

  /*--- Initialize the configuration of the driver. ---*/

  driverConfig = new CConfig(configFileName, Su2Component::SU2_DEF);

  nZone = driverConfig->GetnZone();

  /*--- Initialize containers. --- */

  InitializeContainers();

  /*--- Loop over all zones to initialize the various classes. In most
   cases, nZone is equal to one. This represents the solution of a partial
   differential equation on a single block, unstructured mesh. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Definition of the configuration option class for all zones. In this
     constructor, the input configuration file is parsed and all options are
     read and stored. ---*/

    if (driverConfig->GetnConfigFiles() > 0) {
      strcpy(zoneFileName, driverConfig->GetConfigFilename(iZone).c_str());
      configContainer[iZone] = new CConfig(driverConfig, zoneFileName, Su2Component::SU2_DEF, iZone, nZone, true);
    } else {
      configContainer[iZone] = new CConfig(driverConfig, configFileName, Su2Component::SU2_DEF, iZone, nZone, true);
    }

    configContainer[iZone]->SetMPICommunicator(SU2_MPI::GetComm());
  }

  /*--- Set the multi-zone part of the problem. ---*/

  if (driverConfig->GetMultizoneProblem()) {
    for (iZone = 0; iZone < nZone; iZone++) {
      /*--- Set the interface markers for multi-zone. ---*/

      configContainer[iZone]->SetMultizone(driverConfig, configContainer);
    }
  }

  /*--- Keep a reference to the main (ZONE 0) config. ---*/

  mainConfig = configContainer[ZONE_0];
}

void CDeformationDriver::InitializeGeometry() {
  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Definition of the geometry class to store the primal grid in the partitioning process. ---*/

    CGeometry* geometryAux = nullptr;

    /*--- All ranks process the grid and call ParMETIS for partitioning. ---*/

    geometryAux = new CPhysicalGeometry(configContainer[iZone], iZone, nZone);

    /*--- Color the initial grid and set the send-receive domains (ParMETIS). ---*/

    geometryAux->SetColorGridParallel(configContainer[iZone]);

    /*--- Build the grid data structures using the ParMETIS coloring. ---*/

    unsigned short nInstZone = nInst[iZone];
    unsigned short nMesh = 1;

    geometryContainer[iZone] = new CGeometry**[nInstZone]();
    geometryContainer[iZone][INST_0] = new CGeometry*[nMesh]();
    geometryContainer[iZone][INST_0][MESH_0] = new CPhysicalGeometry(geometryAux, configContainer[iZone]);

    /*--- Deallocate the memory of geometryAux. ---*/

    delete geometryAux;

    /*--- Add the Send/Receive boundaries. ---*/

    geometryContainer[iZone][INST_0][MESH_0]->SetSendReceive(configContainer[iZone]);

    /*--- Add the Send/Receive boundaries. ---*/

    geometryContainer[iZone][INST_0][MESH_0]->SetBoundaries(configContainer[iZone]);

    /*--- Computational grid preprocessing. ---*/

    if (rank == MASTER_NODE)
      cout << "\n----------------------- Preprocessing computations ----------------------" << endl;

    /*--- Compute elements surrounding points, points surrounding points. ---*/

    if (rank == MASTER_NODE) cout << "Setting local point connectivity." << endl;
    geometryContainer[iZone][INST_0][MESH_0]->SetPointConnectivity();

    /*--- Check the orientation before computing geometrical quantities. ---*/

    geometryContainer[iZone][INST_0][MESH_0]->SetBoundVolume();
    if (configContainer[iZone]->GetReorientElements()) {
      if (rank == MASTER_NODE) cout << "Checking the numerical grid orientation of the interior elements." << endl;
      geometryContainer[iZone][INST_0][MESH_0]->CheckIntElemOrientation(configContainer[iZone]);
      geometryContainer[iZone][INST_0][MESH_0]->CheckBoundElemOrientation(configContainer[iZone]);
    }

    /*--- Create the edge structure. ---*/

    if (rank == MASTER_NODE) cout << "Identify edges and vertices." << endl;
    geometryContainer[iZone][INST_0][MESH_0]->SetEdges();
    geometryContainer[iZone][INST_0][MESH_0]->SetVertex(configContainer[iZone]);

    if (configContainer[iZone]->GetDesignVariable(0) != NO_DEFORMATION) {
      /*--- Create the dual control volume structures. ---*/

      if (rank == MASTER_NODE) cout << "Setting the bound control volume structure." << endl;
      geometryContainer[iZone][INST_0][MESH_0]->SetControlVolume(configContainer[iZone], ALLOCATE);
      geometryContainer[iZone][INST_0][MESH_0]->SetBoundControlVolume(configContainer[iZone], ALLOCATE);
    }

    /*--- Create the point-to-point MPI communication structures. ---*/

    geometryContainer[iZone][INST_0][MESH_0]->PreprocessP2PComms(geometryContainer[iZone][INST_0][MESH_0],
                                                                 configContainer[iZone]);
  }

  /*--- Get the number of dimensions. ---*/

  nDim = geometryContainer[ZONE_0][INST_0][MESH_0]->GetnDim();

  /*--- Keep a reference to the main (ZONE_0, INST_0, MESH_0) geometry. ---*/

  mainGeometry = geometryContainer[ZONE_0][INST_0][MESH_0];
}

void CDeformationDriver::PreprocessOutput() {
  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Allocate the mesh output. ---*/

    outputContainer[iZone] =
        new CMeshOutput(configContainer[iZone], geometryContainer[iZone][INST_0][MESH_0]->GetnDim());

    /*--- Preprocess the volume output. ---*/

    outputContainer[iZone]->PreprocessVolumeOutput(configContainer[iZone]);

    /*--- Preprocess history. --- */

    outputContainer[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);
  }
}

void CDeformationDriver::InitializeSolver() {
  for (iZone = 0; iZone < nZone; iZone++) {
    unsigned short nInstZone = nInst[iZone];
    unsigned short nMesh = 1;
    unsigned short nSols = MAX_SOLS;

    solverContainer[iZone] = new CSolver***[nInstZone]();
    solverContainer[iZone][INST_0] = new CSolver**[nMesh]();
    solverContainer[iZone][INST_0][MESH_0] = new CSolver*[nSols]();
    solverContainer[iZone][INST_0][MESH_0][MESH_SOL] =
        new CMeshSolver(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);
  }
}

void CDeformationDriver::InitializeNumerics() {
  for (iZone = 0; iZone < nZone; iZone++) {
    unsigned short nInstZone = nInst[iZone];
    unsigned short nMesh = 1;
    unsigned short nSols = MAX_SOLS;
    unsigned int nTerm = omp_get_num_threads() * MAX_TERMS;

    numericsContainer[iZone] = new CNumerics****[nInstZone]();
    numericsContainer[iZone][INST_0] = new CNumerics***[nMesh]();
    numericsContainer[iZone][INST_0][MESH_0] = new CNumerics**[nSols]();
    numericsContainer[iZone][INST_0][MESH_0][MESH_SOL] = new CNumerics*[nTerm]();

    for (int thread = 0; thread < omp_get_max_threads(); ++thread) {
      const int iTerm = FEA_TERM + thread * MAX_TERMS;
      const int nDim = geometryContainer[iZone][INST_0][MESH_0]->GetnDim();

      numericsContainer[iZone][INST_0][MESH_0][MESH_SOL][iTerm] = new CFEAMeshElasticity(
          nDim, nDim, geometryContainer[iZone][INST_0][MESH_0]->GetnElem(), configContainer[iZone]);
    }
  }
}

void CDeformationDriver::Run() {
  /* --- Start measuring computation time. ---*/

  startTime = SU2_MPI::Wtime();

  /*--- Surface grid deformation using design variables. ---*/

  DeformMesh();

  /*--- Synchronization point after a single solver iteration. Compute the wall clock time required. ---*/

  stopTime = SU2_MPI::Wtime();

  usedTimeCompute = stopTime - startTime;
  if (rank == MASTER_NODE) {
    cout << "\nCompleted in " << fixed << usedTimeCompute << " seconds on " << size;

    if (size == 1)
      cout << " core." << endl;
    else
      cout << " cores." << endl;
  }

  /*--- Output the deformed mesh. ---*/

  OutputFiles();
}

void CDeformationDriver::DeformMesh() {
  if (!driverConfig->GetDeformMesh()) return DeformLegacy();

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Set the stiffness of each element mesh into the mesh numerics. ---*/

    solverContainer[iZone][INST_0][MESH_0][MESH_SOL]->SetMeshStiffness(
        numericsContainer[iZone][INST_0][MESH_0][MESH_SOL], configContainer[iZone]);

    /*--- Deform the volume grid around the new boundary locations. ---*/
    /*--- Force the number of levels to be 0 because in this driver we do not build MG levels. ---*/
    const auto nMGLevels = configContainer[iZone]->GetnMGLevels();
    configContainer[iZone]->SetMGLevels(0);
    solverContainer[iZone][INST_0][MESH_0][MESH_SOL]->DeformMesh(
        geometryContainer[iZone][INST_0], numericsContainer[iZone][INST_0][MESH_0][MESH_SOL], configContainer[iZone]);
    configContainer[iZone]->SetMGLevels(nMGLevels);
  }
}

void CDeformationDriver::DeformLegacy() {
  for (iZone = 0; iZone < nZone; iZone++) {
    if (configContainer[iZone]->GetDesignVariable(0) != NO_DEFORMATION) {
      unsigned short nInstZone = nInst[iZone];

      /*--- Definition of the Class for grid movement. ---*/

      gridMovement[iZone] = new CVolumetricMovement*[nInstZone]();
      gridMovement[iZone][INST_0] = CVolumetricMovementFactory::CreateCVolumetricMovement(
          geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);

      /*--- Save original coordinates to be reused in convexity checking procedure. ---*/

      auto originalCoordinates = geometryContainer[iZone][INST_0][MESH_0]->nodes->GetCoord();

      /*--- First check for volumetric grid deformation/transformations. ---*/

      if (configContainer[iZone]->GetDesignVariable(0) == SCALE_GRID) {
        if (rank == MASTER_NODE)
          cout << endl
               << "--------------------- Volumetric grid scaling (ZONE " << iZone << ") ------------------" << endl;
        gridMovement[iZone][INST_0]->SetVolumeScaling(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone],
                                                      false);

      } else if (configContainer[iZone]->GetDesignVariable(0) == TRANSLATE_GRID) {
        if (rank == MASTER_NODE)
          cout << endl
               << "------------------- Volumetric grid translation (ZONE " << iZone << ") ----------------" << endl;
        gridMovement[iZone][INST_0]->SetVolumeTranslation(geometryContainer[iZone][INST_0][MESH_0],
                                                          configContainer[iZone], false);

      } else if (configContainer[iZone]->GetDesignVariable(0) == ROTATE_GRID) {
        if (rank == MASTER_NODE)
          cout << endl
               << "--------------------- Volumetric grid rotation (ZONE " << iZone << ") -----------------" << endl;
        gridMovement[iZone][INST_0]->SetVolumeRotation(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone],
                                                       false);

      } else {
        /*--- If no volume-type deformations are requested, then this is a
         * surface-based deformation or FFD set up. ---*/

        if (rank == MASTER_NODE)
          cout << endl
               << "--------------------- Surface grid deformation (ZONE " << iZone << ") -----------------" << endl;

        /*--- Definition and initialization of the surface deformation class. ---*/

        surfaceMovement[iZone] = new CSurfaceMovement();
        haveSurfaceDeformation = true;

        /*--- Copy coordinates to the surface structure. ---*/

        surfaceMovement[iZone]->CopyBoundary(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);

        /*--- Surface grid deformation. ---*/

        if (rank == MASTER_NODE) cout << "Performing the deformation of the surface grid." << endl;
        auto totalDeformation = surfaceMovement[iZone]->SetSurfaceDeformation(geometryContainer[iZone][INST_0][MESH_0],
                                                                              configContainer[iZone]);

        if (configContainer[iZone]->GetDesignVariable(0) != FFD_SETTING) {
          if (rank == MASTER_NODE)
            cout << endl
                 << "------------------- Volumetric grid deformation (ZONE " << iZone << ") ----------------" << endl;

          if (rank == MASTER_NODE) cout << "Performing the deformation of the volumetric grid." << endl;
          gridMovement[iZone][INST_0]->SetVolumeDeformation(geometryContainer[iZone][INST_0][MESH_0],
                                                            configContainer[iZone], false);

          /*--- Get parameters for convexity check. ---*/
          bool convexityCheck;
          unsigned short convexityCheckMaxIter, convexityCheckMaxDepth;

          tie(convexityCheck, convexityCheckMaxIter, convexityCheckMaxDepth) =
              configContainer[iZone]->GetConvexityCheck();

          /*--- Recursively change deformations if there are non-convex elements. ---*/

          if (convexityCheck && geometryContainer[iZone][INST_0][MESH_0]->GetnNonconvexElements() > 0) {
            if (rank == MASTER_NODE) {
              cout << "Non-convex elements present after deformation." << endl;
              cout << "Recursively lowering deformation magnitude." << endl;
            }

            /*--- Load initial deformation values. ---*/

            auto initialDeformation = totalDeformation;

            unsigned short convexityCheckIter, recursionDepth = 0;
            su2double deformationFactor = 1.0, deformationDifference = 1.0;
            for (convexityCheckIter = 1; convexityCheckIter <= convexityCheckMaxIter; convexityCheckIter++) {
              /*--- Recursively change deformation magnitude (decrease for non-convex elements, increase otherwise).
               * ---*/

              deformationDifference /= 2.0;

              if (geometryContainer[iZone][INST_0][MESH_0]->GetnNonconvexElements() > 0) {
                deformationFactor -= deformationDifference;
              } else {
                recursionDepth += 1;

                if (recursionDepth == convexityCheckMaxDepth) {
                  if (rank == MASTER_NODE) {
                    cout << "Maximum recursion depth reached." << endl;
                    cout << "Remaining amount of original deformation: ";
                    cout << deformationFactor * 100.0 << " percent. " << endl;
                  }
                  break;
                }

                deformationFactor += deformationDifference;
              }

              /*--- Load mesh to start every iteration with an undeformed grid. ---*/

              for (auto iPoint = 0ul; iPoint < originalCoordinates.rows(); iPoint++) {
                for (auto iDim = 0ul; iDim < originalCoordinates.cols(); iDim++) {
                  geometryContainer[iZone][INST_0][MESH_0]->nodes->SetCoord(iPoint, iDim,
                                                                            originalCoordinates(iPoint, iDim));
                }
              }

              /*--- Set deformation magnitude as percentage of initial deformation. ---*/

              for (auto iDV = 0u; iDV < driverConfig->GetnDV(); iDV++) {
                for (auto iDVValue = 0u; iDVValue < driverConfig->GetnDVValue(iDV); iDVValue++) {
                  configContainer[iZone]->SetDVValue(iDV, iDVValue,
                                                     initialDeformation[iDV][iDVValue] * deformationFactor);
                }
              }

              /*--- Surface grid deformation. ---*/

              if (rank == MASTER_NODE) cout << "Performing the deformation of the surface grid." << endl;

              totalDeformation = surfaceMovement[iZone]->SetSurfaceDeformation(geometryContainer[iZone][INST_0][MESH_0],
                                                                               configContainer[iZone]);

              if (rank == MASTER_NODE)
                cout << endl
                     << "------------------- Volumetric grid deformation (ZONE " << iZone << ") ----------------"
                     << endl;

              if (rank == MASTER_NODE) cout << "Performing the deformation of the volumetric grid." << endl;
              gridMovement[iZone][INST_0]->SetVolumeDeformation(geometryContainer[iZone][INST_0][MESH_0],
                                                                configContainer[iZone], false);

              if (rank == MASTER_NODE) {
                cout << "Number of non-convex elements for iteration " << convexityCheckIter << ": ";
                cout << geometryContainer[iZone][INST_0][MESH_0]->GetnNonconvexElements() << endl;
                cout << "Remaining amount of original deformation: ";
                cout << deformationFactor * 100.0 << " percent. " << endl;
              }
            }
          }
        }
      }
    }
  }
}

void CDeformationDriver::OutputFiles() {
  /*--- Output deformed grid for visualization, if requested (surface and volumetric), in parallel
   requires to move all the data to the master node. ---*/

  if (rank == MASTER_NODE)
    cout << endl << "----------------------- Write deformed grid files -----------------------" << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Compute Mesh Quality if requested. Necessary geometry preprocessing re-done beforehand. ---*/

    if (configContainer[iZone]->GetWrtMeshQuality() && !driverConfig->GetStructuralProblem()) {
      if (rank == MASTER_NODE) cout << "Recompute geometry properties necessary to evaluate mesh quality statistics.\n";

      geometryContainer[iZone][INST_0][MESH_0]->SetPointConnectivity();
      geometryContainer[iZone][INST_0][MESH_0]->SetBoundVolume();
      geometryContainer[iZone][INST_0][MESH_0]->SetEdges();
      geometryContainer[iZone][INST_0][MESH_0]->SetVertex(configContainer[iZone]);
      geometryContainer[iZone][INST_0][MESH_0]->SetControlVolume(configContainer[iZone], ALLOCATE);
      geometryContainer[iZone][INST_0][MESH_0]->SetBoundControlVolume(configContainer[iZone], ALLOCATE);

      if (rank == MASTER_NODE) cout << "Computing mesh quality statistics for the dual control volumes.\n";
      geometryContainer[iZone][INST_0][MESH_0]->ComputeMeshQualityStatistics(configContainer[iZone]);
    }

    /*--- Load the data and write the mesh. The format is either
          ASCII or binary su2 format. --- */

    outputContainer[iZone]->LoadData(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone], nullptr);

    OutputType outputType;
    switch (configContainer[iZone]->GetMeshOutFileFormat()) {
      case EnumGrid::SU2:
        outputType = OutputType::MESH;
        break;
      case EnumGrid::SU2_BIN:
        outputType = OutputType::MESH_BINARY;
        break;
      default:
        SU2_MPI::Error("Unrecognized mesh_out format specified!", CURRENT_FUNCTION);
        outputType = OutputType::MESH;
        break;
    }

    outputContainer[iZone]->WriteToFile(configContainer[iZone], geometryContainer[iZone][INST_0][MESH_0], outputType,
                                        driverConfig->GetMeshOutFileName());

    /*--- Set the file names for the visualization files. ---*/

    outputContainer[iZone]->SetVolumeFilename("volume_deformed");
    outputContainer[iZone]->SetSurfaceFilename("surface_deformed");

    for (unsigned short iFile = 0; iFile < configContainer[iZone]->GetnVolumeOutputFiles(); iFile++) {
      auto fileFormat = configContainer[iZone]->GetVolumeOutputFiles();
      if (fileFormat[iFile] != OutputType::RESTART_ASCII && fileFormat[iFile] != OutputType::RESTART_BINARY &&
          fileFormat[iFile] != OutputType::CSV)
        outputContainer[iZone]->WriteToFile(configContainer[iZone], geometryContainer[iZone][INST_0][MESH_0],
                                            fileFormat[iFile]);
    }
  }

  if (!driverConfig->GetDeformMesh()) {
    if ((configContainer[ZONE_0]->GetDesignVariable(0) != NO_DEFORMATION) &&
        (configContainer[ZONE_0]->GetDesignVariable(0) != SCALE_GRID) &&
        (configContainer[ZONE_0]->GetDesignVariable(0) != TRANSLATE_GRID) &&
        (configContainer[ZONE_0]->GetDesignVariable(0) != ROTATE_GRID)) {
      /*--- Write the free form deformation boxes after deformation if defined. ---*/
      if (!haveSurfaceDeformation) {
        if (rank == MASTER_NODE) cout << "No FFD information available." << endl;
      } else {
        if (rank == MASTER_NODE) cout << "Adding any FFD information to the SU2 file." << endl;

        surfaceMovement[ZONE_0]->WriteFFDInfo(surfaceMovement, geometryContainer, configContainer);
      }
    }
  }
}

void CDeformationDriver::Finalize() {
  if (rank == MASTER_NODE) cout << "\n------------------------- Finalize Solver -------------------------" << endl;

  if (driverConfig->GetDeformMesh()) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (numericsContainer[iZone] != nullptr) {
        for (int thread = 0; thread < omp_get_max_threads(); thread++) {
          const int iTerm = FEA_TERM + thread * MAX_TERMS;
          delete numericsContainer[iZone][INST_0][MESH_0][MESH_SOL][iTerm];
        }
        delete[] numericsContainer[iZone][INST_0][MESH_0][MESH_SOL];
        delete[] numericsContainer[iZone][INST_0][MESH_0];
        delete[] numericsContainer[iZone][INST_0];
      }
      /*--- The remaining levels in the container are deleted in CommonFinalize ---*/
    }

    for (iZone = 0; iZone < nZone; iZone++) {
      if (solverContainer[iZone] != nullptr) {
        delete solverContainer[iZone][INST_0][MESH_0][MESH_SOL];
        delete[] solverContainer[iZone][INST_0][MESH_0];
        delete[] solverContainer[iZone][INST_0];
      }
      /*--- The remaining levels in the container are deleted in CommonFinalize ---*/
    }
  }

  CommonFinalize();

  /*--- Exit the solver cleanly. ---*/

  if (rank == MASTER_NODE)
    cout << "\n------------------------- Exit Success (SU2_DEF) ------------------------" << endl << endl;
}
