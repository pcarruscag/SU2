/*!
 * \file CDiscAdjDeformationDriver.cpp
 * \brief Main subroutines for driving the projection of sensitivities.
 * \author T. Economon, H. Kline, R. Sanchez, A. Gastaldi, H. Patel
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

#define ENABLE_MAPS
#include "../../../Common/include/CConfig.hpp"
#undef ENABLE_MAPS

#include "../../../Common/include/geometry/CPhysicalGeometry.hpp"
#include "../../../Common/include/grid_movement/CSurfaceMovement.hpp"
#include "../../../Common/include/grid_movement/CVolumetricMovementFactory.hpp"
#include "../../../SU2_CFD/include/numerics/CGradSmoothing.hpp"
#include "../../../SU2_CFD/include/output/CBaselineOutput.hpp"
#include "../../../SU2_CFD/include/solvers/CBaselineSolver.hpp"
#include "../../../SU2_CFD/include/solvers/CGradientSmoothingSolver.hpp"
#include "../../include/drivers/CDiscAdjDeformationDriver.hpp"

using namespace std;

CDiscAdjDeformationDriver::CDiscAdjDeformationDriver(char* confFile, SU2_Comm mpiCommunicator)
    : CDriverBase(confFile, 1, mpiCommunicator) {
  /*--- Preprocessing of the config files. ---*/

  InputPreprocessing();

  /*--- Initialize structure to store the gradient. ---*/

  unsigned short nDV = configContainer[ZONE_0]->GetnDV();
  gradient = new su2double*[nDV];

  for (auto iDV = 0u; iDV < nDV; iDV++) {
    /*--- Initialize to zero ---*/
    unsigned short nValue = configContainer[ZONE_0]->GetnDVValue(iDV);

    gradient[iDV] = new su2double[nValue];
  }

  /*--- Set up a timer for performance benchmarking. ---*/

  startTime = SU2_MPI::Wtime();

  /*--- Preprocessing of the geometry for all zones. ---*/

  GeometricalPreprocessing();

  /*--- Preprocessing of the outputs for all zones. ---*/

  OutputPreprocessing();

  /*--- Preprocessing time is reported now, but not included in the next compute portion. ---*/

  stopTime = SU2_MPI::Wtime();

  /*--- Compute the total time for performance benchmarking. ---*/

  usedTime = stopTime - startTime;
  usedTimePreproc = usedTime;
  usedTimeCompute = 0.0;
}

void CDiscAdjDeformationDriver::InputPreprocessing() {
  /*--- Initialize a char to store the zone filename. ---*/

  char zoneFileName[MAX_STRING_SIZE];

  /*--- Initialize the configuration of the driver. ---*/

  driverConfig = new CConfig(configFileName, Su2Component::SU2_DEF);

  nZone = driverConfig->GetnZone();

  /*--- Initialize containers. --- */

  InitializeContainers();

  /*--- Loop over all zones to initialize the various classes. In most
   * cases, nZone is equal to one. This represents the solution of a partial
   * differential equation on a single block, unstructured mesh. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Definition of the configuration option class for all zones. In this
     * constructor, the input configuration file is parsed and all options are
     * read and stored. ---*/

    if (driverConfig->GetnConfigFiles() > 0) {
      strcpy(zoneFileName, driverConfig->GetConfigFilename(iZone).c_str());
      configContainer[iZone] = new CConfig(driverConfig, zoneFileName, Su2Component::SU2_DOT, iZone, nZone, true);
    } else {
      configContainer[iZone] = new CConfig(driverConfig, configFileName, Su2Component::SU2_DOT, iZone, nZone, true);
    }

    configContainer[iZone]->SetMPICommunicator(SU2_MPI::GetComm());

    if (!configContainer[iZone]->GetDiscreteAdjoint() && !configContainer[iZone]->GetContinuousAdjoint()) {
      SU2_MPI::Error("An adjoint solver (discrete or continuous) was not specified in the configuration file.",
                     CURRENT_FUNCTION);
    }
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

void CDiscAdjDeformationDriver::GeometricalPreprocessing() {
  /*--- Loop over all zones to initialize the various classes. In most
   * cases, nZone is equal to one. This represents the solution of a partial
   * differential equation on a single block, unstructured mesh. ---*/

  unsigned short nMesh = 1;

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Determine if the FEM solver is used, which decides the type of geometry classes that are instantiated. ---*/

    const bool femSolver = configContainer[iZone]->GetFEMSolver();

    /*--- Read the number of instances for each zone. ---*/

    nInst[iZone] = configContainer[iZone]->GetnTimeInstances();

    geometryContainer[iZone] = new CGeometry**[nInst[iZone]];

    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      /*--- Definition of the geometry class to store the primal grid in the partitioning process. ---*/

      CGeometry* geometryAux = nullptr;

      /*--- All ranks process the grid and call ParMETIS for partitioning. ---*/

      geometryAux = new CPhysicalGeometry(configContainer[iZone], iZone, nZone);

      /*--- Color the initial grid and set the send-receive domains (ParMETIS). ---*/

      if (femSolver) {
        geometryAux->SetColorFEMGridParallel(configContainer[iZone]);
      } else {
        geometryAux->SetColorGridParallel(configContainer[iZone]);
      }

      /*--- Build the grid data structures using the ParMETIS coloring. ---*/

      if (femSolver) {
        switch (configContainer[iZone]->GetKindFEMFlow()) {
          case DG:
            geometryContainer[iZone][iInst] = new CGeometry*[nMesh];
            geometryContainer[iZone][iInst][MESH_0] = new CMeshFEMDG(geometryAux, configContainer[iZone]);
            break;
        }
      } else {
        geometryContainer[iZone][iInst] = new CGeometry*[nMesh];
        geometryContainer[iZone][iInst][MESH_0] = new CPhysicalGeometry(geometryAux, configContainer[iZone]);
      }

      /*--- Deallocate the memory of geometryAux. ---*/

      delete geometryAux;

      /*--- Add the Send/Receive boundaries. ---*/

      geometryContainer[iZone][iInst][MESH_0]->SetSendReceive(configContainer[iZone]);

      /*--- Add the Send/Receive boundaries. ---*/

      geometryContainer[iZone][iInst][MESH_0]->SetBoundaries(configContainer[iZone]);

      /*--- Create the vertex structure (required for MPI). ---*/

      if (rank == MASTER_NODE) cout << "Identify vertices." << endl;
      geometryContainer[iZone][iInst][MESH_0]->SetVertex(configContainer[iZone]);

      /*--- Store the global to local mapping after preprocessing. ---*/

      if (rank == MASTER_NODE) cout << "Storing a mapping from global to local point index." << endl;
      geometryContainer[iZone][iInst][MESH_0]->SetGlobalToLocalPoint();

      /*--- Test for a fem solver, because some more work must be done. ---*/

      if (femSolver) {
        /*--- Carry out a dynamic cast to CMeshFEM_DG, such that it is not needed to
         * define all virtual functions in the base class CGeometry. ---*/

        auto* dgMesh = dynamic_cast<CMeshFEMDG*>(geometryContainer[iZone][iInst][MESH_0]);

        /*--- Determine the standard elements for the volume elements. ---*/

        if (rank == MASTER_NODE) cout << "Creating standard volume elements." << endl;
        dgMesh->CreateStandardVolumeElements(configContainer[iZone]);

        /*--- Create the face information needed to compute the contour integral
         * for the elements in the Discontinuous Galerkin formulation. ---*/

        if (rank == MASTER_NODE) cout << "Creating face information." << endl;
        dgMesh->CreateFaces(configContainer[iZone]);
      }
    }

    if (rank == MASTER_NODE)
      cout << "\n----------------------- Preprocessing computations ----------------------" << endl;

    /*--- Compute elements surrounding points, points surrounding points. ---*/

    if (rank == MASTER_NODE) cout << "Setting local point connectivity." << endl;
    geometryContainer[iZone][INST_0][MESH_0]->SetPointConnectivity();

    /*--- Check the orientation before computing geometrical quantities. ---*/

    geometryContainer[iZone][INST_0][MESH_0]->SetBoundVolume();
    if (configContainer[iZone]->GetReorientElements()) {
      if (rank == MASTER_NODE) cout << "Checking the numerical grid orientation of the elements." << endl;
      geometryContainer[iZone][INST_0][MESH_0]->CheckIntElemOrientation(configContainer[iZone]);
      geometryContainer[iZone][INST_0][MESH_0]->CheckBoundElemOrientation(configContainer[iZone]);
    }

    /*--- Create the edge structure. ---*/

    if (rank == MASTER_NODE) cout << "Identify edges and vertices." << endl;
    geometryContainer[iZone][INST_0][MESH_0]->SetEdges();
    geometryContainer[iZone][INST_0][MESH_0]->SetVertex(configContainer[iZone]);

    /*--- Create the dual control volume structures. ---*/

    if (rank == MASTER_NODE) cout << "Setting the bound control volume structure." << endl;
    geometryContainer[iZone][INST_0][MESH_0]->SetBoundControlVolume(configContainer[ZONE_0], ALLOCATE);

    /*--- Store the global to local mapping after preprocessing. ---*/

    if (rank == MASTER_NODE) cout << "Storing a mapping from global to local point index." << endl;
    geometryContainer[iZone][INST_0][MESH_0]->SetGlobalToLocalPoint();

    /*--- Create the point-to-point MPI communication structures. ---*/

    geometryContainer[iZone][INST_0][MESH_0]->PreprocessP2PComms(geometryContainer[iZone][INST_0][MESH_0],
                                                                 configContainer[iZone]);
  }

  /*--- Keep a reference to the main (ZONE_0, INST_0, MESH_0) geometry. ---*/

  mainGeometry = geometryContainer[ZONE_0][INST_0][MESH_0];
}

void CDiscAdjDeformationDriver::OutputPreprocessing() {}

void CDiscAdjDeformationDriver::Preprocess() {
  for (iZone = 0; iZone < nZone; iZone++) {
    if (!configContainer[iZone]->GetDiscreteAdjoint()) {
      if (rank == MASTER_NODE) cout << "Reading surface sensitivities at each node from file." << endl;
      geometryContainer[iZone][INST_0][MESH_0]->SetBoundSensitivity(configContainer[iZone]);

    } else {
      if (rank == MASTER_NODE) cout << "Reading volume sensitivities at each node from file." << endl;
      unsigned short nInstZone = nInst[iZone];

      gridMovement[iZone] = new CVolumetricMovement*[nInstZone]();
      gridMovement[iZone][INST_0] = CVolumetricMovementFactory::CreateCVolumetricMovement(
          geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);

      /*--- Read in sensitivities from file. ---*/

      if (configContainer[ZONE_0]->GetSensitivityFormat() == UNORDERED_ASCII)
        geometryContainer[iZone][INST_0][MESH_0]->ReadUnorderedSensitivity(configContainer[iZone]);
      else
        geometryContainer[iZone][INST_0][MESH_0]->SetSensitivity(configContainer[iZone]);
    }
  }
}

void CDiscAdjDeformationDriver::Run() {
  for (iZone = 0; iZone < nZone; iZone++) {
    if (!configContainer[iZone]->GetDiscreteAdjoint()) {
      continue;
    }
    if (rank == MASTER_NODE)
      cout << "\n---------------------- Mesh sensitivity computation ---------------------" << endl;
    if (configContainer[iZone]->GetDiscreteAdjoint() && configContainer[iZone]->GetSmoothGradient() &&
        configContainer[iZone]->GetSobMode() == EnumSobolevModus::MESH_LEVEL) {
      DerivativeTreatmentMeshSensitivity(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone],
                                         gridMovement[iZone][INST_0]);
    } else {
      gridMovement[iZone][INST_0]->SetVolumeDeformation(geometryContainer[iZone][INST_0][MESH_0],
                                                        configContainer[iZone], false, true);
    }
  }

  if (configContainer[ZONE_0]->GetDiscreteAdjoint()) {
    if (rank == MASTER_NODE)
      cout << "\n------------------------ Mesh sensitivity Output ------------------------" << endl;
    SetSensitivityFiles(geometryContainer, configContainer, nZone);
  }

  ofstream gradientFile;
  gradientFile.precision(driverConfig->OptionIsSet("OUTPUT_PRECISION") ? driverConfig->GetOutputPrecision() : 6);

  /*--- For multi-zone computations the gradient contributions are summed up and written into one file. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    if ((configContainer[iZone]->GetDesignVariable(0) != NONE) &&
        (configContainer[iZone]->GetDesignVariable(0) != SURFACE_FILE)) {
      if (rank == MASTER_NODE)
        cout << "\n---------- Start gradient evaluation using sensitivity information ----------" << endl;

      /*--- Definition of the Class for surface deformation. ---*/

      surfaceMovement[iZone] = new CSurfaceMovement();

      /*--- Copy coordinates to the surface structure. ---*/

      surfaceMovement[iZone]->CopyBoundary(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);

      /*--- If AD mode is enabled we can use it to compute the projection, otherwise we use finite differences. ---*/

      if (configContainer[iZone]->GetADMode()) {
        if (configContainer[iZone]->GetSmoothGradient()) {
          DerivativeTreatmentGradient(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone],
                                      gridMovement[iZone][INST_0], surfaceMovement[iZone], gradient);
        } else {
          SetProjectionAD(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone], surfaceMovement[iZone],
                          gradient);
        }
      } else {
        SetProjectionFD(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone], surfaceMovement[iZone],
                        gradient);
      }
    }
  }

  /*--- Write the gradient to a file. ---*/

  if (rank == MASTER_NODE) gradientFile.open(configContainer[ZONE_0]->GetObjFuncGradFileName().c_str(), ios::out);

  /*--- Print gradients to screen and writes to file. ---*/

  OutputGradient(gradient, configContainer[ZONE_0], gradientFile);
}

void CDiscAdjDeformationDriver::Finalize() {
  for (auto iDV = 0u; iDV < configContainer[ZONE_0]->GetnDV(); iDV++) {
    delete[] gradient[iDV];
  }
  delete[] gradient;

  if (rank == MASTER_NODE) cout << "\n------------------------- Finalize Solver  -------------------------" << endl;

  CommonFinalize();

  /*--- Exit the solver cleanly. ---*/

  if (rank == MASTER_NODE)
    cout << "\n------------------------- Exit Success (SU2_DOT) ------------------------" << endl << endl;
}

void CDiscAdjDeformationDriver::SetProjectionFD(CGeometry* geometry, CConfig* config,
                                                CSurfaceMovement* valSurfaceMovement, su2double** valGradient) {
  unsigned short iDV, nDV, iFFDBox, nDVValue, iMarker, iDim;
  unsigned long iVertex, iPoint;
  su2double deltaEps, myGradient, localGradient, *normal, dS, *varCoord, sensitivity, dalpha[3], deps[3], dalphaDeps;
  bool *updatePoint, moveSurface, localMoveSurface;
  CFreeFormDefBox** ffdBox;

  int rank = SU2_MPI::GetRank();

  nDV = config->GetnDV();

  /*--- Boolean controlling points to be updated. ---*/

  updatePoint = new bool[geometry->GetnPoint()];

  /*--- Definition of the FFD deformation class. ---*/

  unsigned short nFFDBox = MAX_NUMBER_FFD;
  ffdBox = new CFreeFormDefBox*[nFFDBox];
  for (iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; iFFDBox++) ffdBox[iFFDBox] = nullptr;

  for (iDV = 0; iDV < nDV; iDV++) {
    nDVValue = config->GetnDVValue(iDV);
    if (nDVValue != 1) {
      SU2_MPI::Error(
          "The projection using finite differences currently only supports a fixed direction of movement for FFD "
          "points.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Continuous adjoint gradient computation. ---*/

  if (rank == MASTER_NODE) cout << "Evaluate functional gradient using Finite Differences." << endl;

  for (iDV = 0; iDV < nDV; iDV++) {
    moveSurface = true;
    localMoveSurface = true;

    /*--- Free form deformation based. ---*/

    if ((config->GetDesignVariable(iDV) == FFD_CONTROL_POINT_2D) || (config->GetDesignVariable(iDV) == FFD_CAMBER_2D) ||
        (config->GetDesignVariable(iDV) == FFD_THICKNESS_2D) || (config->GetDesignVariable(iDV) == FFD_CONTROL_POINT) ||
        (config->GetDesignVariable(iDV) == FFD_NACELLE) || (config->GetDesignVariable(iDV) == FFD_GULL) ||
        (config->GetDesignVariable(iDV) == FFD_TWIST) || (config->GetDesignVariable(iDV) == FFD_ROTATION) ||
        (config->GetDesignVariable(iDV) == FFD_CAMBER) || (config->GetDesignVariable(iDV) == FFD_THICKNESS) ||
        (config->GetDesignVariable(iDV) == FFD_ANGLE_OF_ATTACK)) {
      /*--- Read the FFD information in the first iteration. ---*/

      if (iDV == 0) {
        if (rank == MASTER_NODE) cout << "Read the FFD information from mesh file." << endl;

        /*--- Read the FFD information from the grid file. ---*/

        valSurfaceMovement->ReadFFDInfo(geometry, config, ffdBox, config->GetMeshFileName());

        /*--- If the ffdBox was not defined in the input file. ---*/

        if (!valSurfaceMovement->GetFFDBoxDefinition()) {
          SU2_MPI::Error("The input grid doesn't have the entire FFD information!", CURRENT_FUNCTION);
        }

        for (iFFDBox = 0; iFFDBox < valSurfaceMovement->GetnFFDBox(); iFFDBox++) {
          if (rank == MASTER_NODE) cout << "Checking FFD box dimension." << endl;
          valSurfaceMovement->CheckFFDDimension(geometry, config, ffdBox[iFFDBox], iFFDBox);

          if (rank == MASTER_NODE) cout << "Check the FFD box intersections with the solid surfaces." << endl;
          valSurfaceMovement->CheckFFDIntersections(geometry, config, ffdBox[iFFDBox], iFFDBox);
        }

        if (rank == MASTER_NODE)
          cout << "-------------------------------------------------------------------------" << endl;
      }

      if (rank == MASTER_NODE) {
        cout << endl << "Design variable number " << iDV << "." << endl;
        cout << "Performing 3D deformation of the surface." << endl;
      }

      /*--- Apply the control point change. ---*/

      moveSurface = false;

      for (iFFDBox = 0; iFFDBox < valSurfaceMovement->GetnFFDBox(); iFFDBox++) {
        /*--- Reset FFD box. ---*/

        switch (config->GetDesignVariable(iDV)) {
          case FFD_CONTROL_POINT_2D:
            localMoveSurface =
                valSurfaceMovement->SetFFDCPChange2D(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_CAMBER_2D:
            localMoveSurface = valSurfaceMovement->SetFFDCamber2D(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_THICKNESS_2D:
            localMoveSurface =
                valSurfaceMovement->SetFFDThickness2D(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_CONTROL_POINT:
            localMoveSurface = valSurfaceMovement->SetFFDCPChange(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_NACELLE:
            localMoveSurface = valSurfaceMovement->SetFFDNacelle(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_GULL:
            localMoveSurface = valSurfaceMovement->SetFFDGull(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_TWIST:
            localMoveSurface = valSurfaceMovement->SetFFDTwist(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_ROTATION:
            localMoveSurface = valSurfaceMovement->SetFFDRotation(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_CAMBER:
            localMoveSurface = valSurfaceMovement->SetFFDCamber(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_THICKNESS:
            localMoveSurface =
                valSurfaceMovement->SetFFDThickness(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_CONTROL_SURFACE:
            localMoveSurface =
                valSurfaceMovement->SetFFDControlSurface(geometry, config, ffdBox[iFFDBox], ffdBox, iDV, true);
            break;
          case FFD_ANGLE_OF_ATTACK:
            valGradient[iDV][0] = config->GetAoASens();
            break;
        }

        /*--- Recompute cartesian coordinates using the new control points position. ---*/

        if (localMoveSurface) {
          moveSurface = true;
          valSurfaceMovement->SetCartesianCoord(geometry, config, ffdBox[iFFDBox], iFFDBox, true);
        }
      }
    }

    /*--- Hicks-Henne design variable. ---*/

    else if (config->GetDesignVariable(iDV) == HICKS_HENNE) {
      valSurfaceMovement->SetHicksHenne(geometry, config, iDV, true);
    }

    /*--- Surface bump design variable. ---*/

    else if (config->GetDesignVariable(iDV) == SURFACE_BUMP) {
      valSurfaceMovement->SetSurfaceBump(geometry, config, iDV, true);
    }

    /*--- Kulfan (CST) design variable. ---*/

    else if (config->GetDesignVariable(iDV) == CST) {
      valSurfaceMovement->SetCST(geometry, config, iDV, true);
    }

    /*--- Displacement design variable. ---*/

    else if (config->GetDesignVariable(iDV) == TRANSLATION) {
      valSurfaceMovement->SetTranslation(geometry, config, iDV, true);
    }

    /*--- Angle of Attack design variable. ---*/

    else if (config->GetDesignVariable(iDV) == ANGLE_OF_ATTACK) {
      valGradient[iDV][0] = config->GetAoASens();
    }

    /*--- Scale design variable. ---*/

    else if (config->GetDesignVariable(iDV) == SCALE) {
      valSurfaceMovement->SetScale(geometry, config, iDV, true);
    }

    /*--- Rotation design variable. ---*/

    else if (config->GetDesignVariable(iDV) == ROTATION) {
      valSurfaceMovement->SetRotation(geometry, config, iDV, true);
    }

    else if (config->GetDesignVariable(iDV) == HICKS_HENNE_CAMBER) {
      valSurfaceMovement->SetHicksHenneCamber(geometry, config);
    }

    /*--- NACA_4Digits design variable. ---*/

    else if (config->GetDesignVariable(iDV) == NACA_4DIGITS) {
      valSurfaceMovement->SetNACA4Digits(geometry, config);
    }

    /*--- Parabolic design variable. ---*/

    else if (config->GetDesignVariable(iDV) == PARABOLIC) {
      valSurfaceMovement->SetParabolic(geometry, config);
    }

    /*--- Design variable not implemented. ---*/

    else {
      if (rank == MASTER_NODE) cout << "Design Variable not implemented yet" << endl;
    }

    /*--- Load the delta change in the design variable (finite difference step). ---*/

    if ((config->GetDesignVariable(iDV) != ANGLE_OF_ATTACK) &&
        (config->GetDesignVariable(iDV) != FFD_ANGLE_OF_ATTACK)) {
      /*--- If the Angle of attack is not involved, reset the value of the gradient. ---*/

      myGradient = 0.0;
      valGradient[iDV][0] = 0.0;

      if (moveSurface) {
        deltaEps = config->GetDVValue(iDV);

        for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) updatePoint[iPoint] = true;

        for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
          if (config->GetMarkerAllDV(iMarker) == YES) {
            for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
              iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
              if ((iPoint < geometry->GetnPointDomain()) && updatePoint[iPoint]) {
                normal = geometry->vertex[iMarker][iVertex]->GetNormal();
                varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();
                sensitivity = geometry->vertex[iMarker][iVertex]->GetAuxVar();

                dS = 0.0;
                for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
                  dS += normal[iDim] * normal[iDim];
                  deps[iDim] = varCoord[iDim] / deltaEps;
                }
                dS = sqrt(dS);

                dalphaDeps = 0.0;
                for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
                  dalpha[iDim] = normal[iDim] / dS;
                  dalphaDeps -= dalpha[iDim] * deps[iDim];
                }

                myGradient += sensitivity * dalphaDeps;
                updatePoint[iPoint] = false;
              }
            }
          }
        }
      }

      SU2_MPI::Allreduce(&myGradient, &localGradient, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      valGradient[iDV][0] += localGradient;
    }
  }

  /*--- Delete memory for parameterization. ---*/

  if (ffdBox != nullptr) {
    for (iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; iFFDBox++) {
      if (ffdBox[iFFDBox] != nullptr) {
        delete ffdBox[iFFDBox];
      }
    }
    delete[] ffdBox;
  }

  delete[] updatePoint;
}

void CDiscAdjDeformationDriver::SetProjectionAD(CGeometry* geometry, CConfig* config,
                                                CSurfaceMovement* valSurfaceMovement, su2double** valGradient) {
  su2double *varCoord = nullptr, sensitivity, myGradient, localGradient, *normal, area = 0.0;
  unsigned short iDVValue = 0, iMarker, nMarker, iDim, nDim, iDV, nDV;
  unsigned long iVertex, nVertex, iPoint;

  const int rank = SU2_MPI::GetRank();

  nMarker = config->GetnMarkerAll();
  nDim = geometry->GetnDim();
  nDV = config->GetnDV();

  /*--- Discrete adjoint gradient computation. ---*/

  if (rank == MASTER_NODE)
    cout << endl
         << "Evaluate functional gradient using Algorithmic Differentiation (ZONE " << config->GetiZone() << ")."
         << endl;

  /*--- Start recording of operations. ---*/

  AD::StartRecording();

  /*--- Register design variables as input and set them to zero
   * (since we want to have the derivative at alpha = 0, i.e. for the current design). ---*/

  for (iDV = 0; iDV < nDV; iDV++) {
    for (iDVValue = 0; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
      config->SetDVValue(iDV, iDVValue, 0.0);

      AD::RegisterInput(config->GetDVValue(iDV, iDVValue));
    }
  }

  /*--- Call the surface deformation routine. ---*/

  valSurfaceMovement->SetSurfaceDeformation(geometry, config);

  /*--- Stop the recording. --- */

  AD::StopRecording();

  /*--- Create a structure to identify points that have been already visited.
   * We need that to make sure to set the sensitivity of surface points only once.
   * Markers share points, so we would visit them more than once in the loop over the markers below). ---*/

  vector<bool> visited(geometry->GetnPoint(), false);

  /*--- Initialize the derivatives of the output of the surface deformation routine
   * with the discrete adjoints from the CFD solution. ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      nVertex = geometry->nVertex[iMarker];
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        if (!visited[iPoint]) {
          varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();
          normal = geometry->vertex[iMarker][iVertex]->GetNormal();

          area = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            area += normal[iDim] * normal[iDim];
          }
          area = sqrt(area);

          for (iDim = 0; iDim < nDim; iDim++) {
            if (config->GetDiscreteAdjoint()) {
              sensitivity = geometry->GetSensitivity(iPoint, iDim);
            } else {
              sensitivity = -normal[iDim] * geometry->vertex[iMarker][iVertex]->GetAuxVar() / area;
            }
            SU2_TYPE::SetDerivative(varCoord[iDim], SU2_TYPE::GetValue(sensitivity));
          }
          visited[iPoint] = true;
        }
      }
    }
  }

  /*--- Compute derivatives and extract gradient. ---*/

  AD::ComputeAdjoint();

  for (iDV = 0; iDV < nDV; iDV++) {
    for (iDVValue = 0; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
      myGradient = SU2_TYPE::GetDerivative(config->GetDVValue(iDV, iDVValue));

      SU2_MPI::Allreduce(&myGradient, &localGradient, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

      /*--- Angle of Attack design variable (this is different, the value comes form the input file). ---*/

      if ((config->GetDesignVariable(iDV) == ANGLE_OF_ATTACK) ||
          (config->GetDesignVariable(iDV) == FFD_ANGLE_OF_ATTACK)) {
        valGradient[iDV][iDVValue] = config->GetAoASens();
      }

      valGradient[iDV][iDVValue] += localGradient;
    }
  }

  AD::Reset();
}

void CDiscAdjDeformationDriver::OutputGradient(su2double** valGradient, CConfig* config, ofstream& gradientFile) {
  unsigned short nDV, iDV, iDVValue, nDVValue;

  int rank = SU2_MPI::GetRank();

  nDV = config->GetnDV();

  /*--- Loop through all design variables and their gradients. ---*/

  for (iDV = 0; iDV < nDV; iDV++) {
    nDVValue = config->GetnDVValue(iDV);
    if (rank == MASTER_NODE) {
      /*--- Print the kind of design variable on screen. ---*/

      cout << endl << "Design variable (";
      for (auto it = PARAM_MAP.begin(); it != PARAM_MAP.end(); ++it) {
        if (it->second == config->GetDesignVariable(iDV)) {
          cout << it->first << ") number " << iDV << "." << endl;
        }
      }

      /*--- Print the kind of objective function to screen. ---*/

      for (auto it = OBJECTIVE_MAP.begin(); it != OBJECTIVE_MAP.end(); ++it) {
        if (it->second == config->GetKindObjFunc()) {
          cout << it->first << " gradient : ";
          if (iDV == 0) gradientFile << it->first << " gradient " << endl;
        }
      }

      /*--- Print the gradient to file and screen. ---*/

      for (iDVValue = 0; iDVValue < nDVValue; iDVValue++) {
        cout << valGradient[iDV][iDVValue];
        if (iDVValue != nDVValue - 1) {
          cout << ", ";
        }
        gradientFile << valGradient[iDV][iDVValue] << endl;
      }
      cout << endl;
      cout << "-------------------------------------------------------------------------" << endl;
    }
  }
}

void CDiscAdjDeformationDriver::SetSensitivityFiles(CGeometry**** geometry, CConfig** config, unsigned short valNZone) {
  unsigned short iMarker, iDim, nDim, nMarker, nVar;
  unsigned long iVertex, iPoint, nPoint, nVertex;
  su2double *normal, prod, sens = 0.0, sensDim, area;

  unsigned short iZone;

  CSolver* solver = nullptr;
  COutput* output = nullptr;

  for (iZone = 0; iZone < valNZone; iZone++) {
    nPoint = geometry[iZone][INST_0][MESH_0]->GetnPoint();
    nDim = geometry[iZone][INST_0][MESH_0]->GetnDim();
    nMarker = config[iZone]->GetnMarkerAll();
    nVar = nDim + 1;

    /*--- We create a baseline solver to easily merge the sensitivity information. ---*/

    vector<string> fieldnames;
    fieldnames.emplace_back("\"Point\"");
    fieldnames.emplace_back("\"x\"");
    fieldnames.emplace_back("\"y\"");
    if (nDim == 3) {
      fieldnames.emplace_back("\"z\"");
    }
    fieldnames.emplace_back("\"Sensitivity_x\"");
    fieldnames.emplace_back("\"Sensitivity_y\"");
    if (nDim == 3) {
      fieldnames.emplace_back("\"Sensitivity_z\"");
    }
    fieldnames.emplace_back("\"Surface_Sensitivity\"");

    solver = new CBaselineSolver(geometry[iZone][INST_0][MESH_0], config[iZone], nVar + nDim, fieldnames);

    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        solver->GetNodes()->SetSolution(iPoint, iDim, geometry[iZone][INST_0][MESH_0]->nodes->GetCoord(iPoint, iDim));
        solver->GetNodes()->SetSolution(iPoint, iDim + nDim,
                                        geometry[iZone][INST_0][MESH_0]->GetSensitivity(iPoint, iDim));
      }
    }

    /*--- Compute the sensitivity in normal direction. ---*/

    for (iMarker = 0; iMarker < nMarker; iMarker++) {
      if (config[iZone]->GetSolidWall(iMarker) || (config[iZone]->GetMarkerAllDV(iMarker) == YES)) {
        nVertex = geometry[iZone][INST_0][MESH_0]->GetnVertex(iMarker);

        for (iVertex = 0; iVertex < nVertex; iVertex++) {
          iPoint = geometry[iZone][INST_0][MESH_0]->vertex[iMarker][iVertex]->GetNode();
          normal = geometry[iZone][INST_0][MESH_0]->vertex[iMarker][iVertex]->GetNormal();
          prod = 0.0;
          area = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            /*--- Retrieve the gradient calculated with discrete adjoint method. ---*/

            sensDim = geometry[iZone][INST_0][MESH_0]->GetSensitivity(iPoint, iDim);

            /*--- Calculate scalar product for projection onto the normal vector. ---*/

            prod += normal[iDim] * sensDim;

            area += normal[iDim] * normal[iDim];
          }

          area = sqrt(area);

          /*--- Projection of the gradient onto the normal vector of the surface. ---*/

          sens = prod / area;

          solver->GetNodes()->SetSolution(iPoint, 2 * nDim, sens);
        }
      }
    }

    output = new CBaselineOutput(config[iZone], nDim, solver);
    output->PreprocessVolumeOutput(config[iZone]);
    output->PreprocessHistoryOutput(config[iZone], false);

    /*--- Load the data. --- */

    output->LoadData(geometry[iZone][INST_0][MESH_0], config[iZone], &solver);

    /*--- Set the surface filename. ---*/

    output->SetSurfaceFilename(config[iZone]->GetSurfSensFileName());

    /*--- Set the volume filename. ---*/

    output->SetVolumeFilename(config[iZone]->GetVolSensFileName());

    /*--- Write to file. ---*/

    for (unsigned short iFile = 0; iFile < config[iZone]->GetnVolumeOutputFiles(); iFile++) {
      auto fileFormat = config[iZone]->GetVolumeOutputFiles();
      if (fileFormat[iFile] != OutputType::RESTART_ASCII && fileFormat[iFile] != OutputType::RESTART_BINARY &&
          fileFormat[iFile] != OutputType::CSV)
        output->WriteToFile(config[iZone], geometry[iZone][INST_0][MESH_0], fileFormat[iFile]);
    }

    /*--- Free memory. ---*/

    delete output;
    delete solver;
  }
}

void CDiscAdjDeformationDriver::DerivativeTreatmentMeshSensitivity(CGeometry* geometry, CConfig* config,
                                                                   CVolumetricMovement* valGridMovement) {
  int rank = SU2_MPI::GetRank();

  /*--- Warning if chosen smoothing mode is unsupported.
   * This is the default option if the user has not specified a mode in the config file. ---*/

  if (config->GetSobMode() == EnumSobolevModus::NONE) {
    SU2_MPI::Error("Unsupported operation modus for the Sobolev Smoothing Solver.", CURRENT_FUNCTION);
  }

  /*-- Construct the smoothing solver and numerics. ---*/

  std::unique_ptr<CSolver> solver(new CGradientSmoothingSolver(geometry, config));
  unsigned dim = (config->GetSmoothOnSurface() ? geometry->GetnDim() - 1 : geometry->GetnDim());
  std::unique_ptr<CNumerics> numerics(new CGradSmoothing(dim, config));

  if (rank == MASTER_NODE) cout << "Sobolev Smoothing of derivatives is active." << endl;

  /*--- Apply the smoothing procedure on the mesh level. ---*/

  if (config->GetSobMode() == EnumSobolevModus::MESH_LEVEL) {
    if (rank == MASTER_NODE) cout << "  working on mesh level" << endl;

    /*--- Work with the surface derivatives. ---*/
    if (config->GetSmoothOnSurface()) {
      /*--- Project to surface and then smooth on surface. ---*/

      valGridMovement->SetVolumeDeformation(geometry, config, false, true);

      /*--- Get the sensitivities from the geometry class to work with. ---*/

      solver->ReadSensFromGeometry(geometry);

      /*--- Perform the smoothing procedure on all boundaries marked as DV marker. ---*/

      solver->ApplyGradientSmoothingSurface(geometry, numerics.get(), config);

      /*--- After applying the solver write the results back. ---*/

      solver->WriteSensToGeometry(geometry);

      /*--- Work with the volume derivatives. ---*/
    } else {
      /*--- Get the sensitivities from the geometry class to work with. ---*/

      solver->ReadSensFromGeometry(geometry);

      solver->ApplyGradientSmoothingVolume(geometry, numerics.get(), config);

      /*--- After applying the solver write the results back. ---*/

      solver->WriteSensToGeometry(geometry);

      /*--- Projection is applied after smoothing. ---*/

      valGridMovement->SetVolumeDeformation(geometry, config, false, true);
    }
  }
}

void CDiscAdjDeformationDriver::DerivativeTreatmentGradient(CGeometry* geometry, CConfig* config,
                                                            CVolumetricMovement* valGridMovement,
                                                            CSurfaceMovement* valSurfaceMovement,
                                                            su2double** valGradient) {
  int rank = SU2_MPI::GetRank();

  /*--- Error if chosen smoothing mode is unsupported.
   * This is the default option if the user has not specified a mode in the config file. ---*/

  if (config->GetSobMode() == EnumSobolevModus::NONE) {
    SU2_MPI::Error("Unsupported operation modus for the Sobolev Smoothing Solver.", CURRENT_FUNCTION);
  }

  /*-- Construct the smoothing solver and numerics. ---*/

  std::unique_ptr<CSolver> solver(new CGradientSmoothingSolver(geometry, config));
  unsigned dim = (config->GetSmoothOnSurface() ? geometry->GetnDim() - 1 : geometry->GetnDim());
  std::unique_ptr<CNumerics> numerics(new CGradSmoothing(dim, config));

  if (rank == MASTER_NODE) cout << "Sobolev Smoothing of derivatives is active." << endl;

  /*--- Get the sensitivities from the geometry class to work with. ---*/

  solver->ReadSensFromGeometry(geometry);

  /*--- Apply the smoothing procedure on the DV level. ---*/
  if (config->GetSobMode() == EnumSobolevModus::PARAM_LEVEL_COMPLETE) {
    solver->ApplyGradientSmoothingDV(geometry, numerics.get(), valSurfaceMovement, valGridMovement, config,
                                     valGradient);

    /*--- If smoothing already took place on the mesh level, or none is requested, just do standard projection. ---*/
  } else if (config->GetSobMode() == EnumSobolevModus::ONLY_GRAD ||
             config->GetSobMode() == EnumSobolevModus::MESH_LEVEL) {
    solver->RecordTapeAndCalculateOriginalGradient(geometry, valSurfaceMovement, valGridMovement, config, valGradient);
  }
}
