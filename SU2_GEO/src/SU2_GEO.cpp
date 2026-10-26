/*!
 * \file SU2_GEO.cpp
 * \brief Main file of the Geometry Definition Code (SU2_GEO).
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

#include "../include/SU2_GEO.hpp"
using namespace std;

int main(int argc, char* argv[]) {
  unsigned short iZone, nZone = SINGLE_ZONE;
  su2double startTime = 0.0, stopTime = 0.0, usedTime = 0.0;
  unsigned short iDV, iFFDBox, iPlane, nPlane, iVar;
  su2double *objectiveFunc, *objectiveFuncNew, *gradient, deltaEps, **planeP0, **planeNormal,

      fuselageVolume = 0.0, fuselageWettedArea = 0.0, fuselageMinWidth = 0.0, fuselageMaxWidth = 0.0,
      fuselageMinWaterLineWidth = 0.0, fuselageMaxWaterLineWidth = 0.0, fuselageMinHeight = 0.0,
      fuselageMaxHeight = 0.0, fuselageMaxCurvature = 0.0, fuselageVolumeNew = 0.0, fuselageWettedAreaNew = 0.0,
      fuselageMinWidthNew = 0.0, fuselageMaxWidthNew = 0.0, fuselageMinWaterLineWidthNew = 0.0,
      fuselageMaxWaterLineWidthNew = 0.0, fuselageMinHeightNew = 0.0, fuselageMaxHeightNew = 0.0,
      fuselageMaxCurvatureNew = 0.0, fuselageVolumeGrad = 0.0, fuselageWettedAreaGrad = 0.0, fuselageMinWidthGrad = 0.0,
      fuselageMaxWidthGrad = 0.0, fuselageMinWaterLineWidthGrad = 0.0, fuselageMaxWaterLineWidthGrad = 0.0,
      fuselageMinHeightGrad = 0.0, fuselageMaxHeightGrad = 0.0, fuselageMaxCurvatureGrad = 0.0,

      wingVolume = 0.0, wingMinThickness = 0.0, wingMaxThickness = 0.0, wingMinChord = 0.0, wingMaxChord = 0.0,
      wingMinLERadius = 0.0, wingMaxLERadius = 0.0, wingMinToC = 0.0, wingMaxToC = 0.0, wingObjFunMinToC = 0.0,
      wingMaxTwist = 0.0, wingMaxCurvature = 0.0, wingMaxDihedral = 0.0, wingVolumeNew = 0.0, wingMinThicknessNew = 0.0,
      wingMaxThicknessNew = 0.0, wingMinChordNew = 0.0, wingMaxChordNew = 0.0, wingMinLERadiusNew = 0.0,
      wingMaxLERadiusNew = 0.0, wingMinToCNew = 0.0, wingMaxToCNew = 0.0, wingObjFunMinToCNew = 0.0,
      wingMaxTwistNew = 0.0, wingMaxCurvatureNew = 0.0, wingMaxDihedralNew = 0.0, wingVolumeGrad = 0.0,
      wingMinThicknessGrad = 0.0, wingMaxThicknessGrad = 0.0, wingMinChordGrad = 0.0, wingMaxChordGrad = 0.0,
      wingMinLERadiusGrad = 0.0, wingMaxLERadiusGrad = 0.0, wingMinToCGrad = 0.0, wingMaxToCGrad = 0.0,
      wingObjFunMinToCGrad = 0.0, wingMaxTwistGrad = 0.0, wingMaxCurvatureGrad = 0.0, wingMaxDihedralGrad = 0.0,

      nacelleVolume = 0.0, nacelleMinThickness = 0.0, nacelleMaxThickness = 0.0, nacelleMinChord = 0.0,
      nacelleMaxChord = 0.0, nacelleMinLERadius = 0.0, nacelleMaxLERadius = 0.0, nacelleMinToC = 0.0,
      nacelleMaxToC = 0.0, nacelleObjFunMinToC = 0.0, nacelleMaxTwist = 0.0, nacelleVolumeNew = 0.0,
      nacelleMinThicknessNew = 0.0, nacelleMaxThicknessNew = 0.0, nacelleMinChordNew = 0.0, nacelleMaxChordNew = 0.0,
      nacelleMinLERadiusNew = 0.0, nacelleMaxLERadiusNew = 0.0, nacelleMinToCNew = 0.0, nacelleMaxToCNew = 0.0,
      nacelleObjFunMinToCNew = 0.0, nacelleMaxTwistNew = 0.0, nacelleVolumeGrad = 0.0, nacelleMinThicknessGrad = 0.0,
      nacelleMaxThicknessGrad = 0.0, nacelleMinChordGrad = 0.0, nacelleMaxChordGrad = 0.0, nacelleMinLERadiusGrad = 0.0,
      nacelleMaxLERadiusGrad = 0.0, nacelleMinToCGrad = 0.0, nacelleMaxToCGrad = 0.0, nacelleObjFunMinToCGrad = 0.0,
      nacelleMaxTwistGrad = 0.0;

  vector<su2double>*xcoordAirfoil, *ycoordAirfoil, *zcoordAirfoil, *variableAirfoil;
  vector<su2double> xcoordFan, ycoordFan, zcoordFan;
  char configFileName[MAX_STRING_SIZE];
  bool localMoveSurface, moveSurface = false;
  ofstream gradientFile, objFuncFile;
  int rank, size;

  /*--- MPI initialization ---*/

  SU2_MPI::Init(&argc, &argv);
  SU2_MPI::Comm mpiCommunicator = SU2_MPI::GetComm();

  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();

  /*--- Pointer to different structures that will be used throughout the entire code ---*/

  CConfig** configContainer = nullptr;
  CGeometry** geometryContainer = nullptr;
  CSurfaceMovement* surfaceMovement = nullptr;
  CFreeFormDefBox** ffdBox = nullptr;

  /*--- Load in the number of zones and spatial dimensions in the mesh file (if no config
   file is specified, default.cfg is used) ---*/

  if (argc == 2) {
    strcpy(configFileName, argv[1]);
  } else {
    strcpy(configFileName, "default.cfg");
  }

  /*--- Read the name and format of the input mesh file to get from the mesh
   file the number of zones and dimensions from the numerical grid (required
   for variables allocation)  ---*/

  CConfig* config = nullptr;
  config = new CConfig(configFileName, Su2Component::SU2_GEO);

  nZone = config->GetnZone();

  /*--- Definition of the containers per zones ---*/

  configContainer = new CConfig*[nZone];
  geometryContainer = new CGeometry*[nZone];

  for (iZone = 0; iZone < nZone; iZone++) {
    configContainer[iZone] = nullptr;
    geometryContainer[iZone] = nullptr;
  }

  /*--- Loop over all zones to initialize the various classes. In most
   cases, nZone is equal to one. This represents the solution of a partial
   differential equation on a single block, unstructured mesh. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Definition of the configuration option class for all zones. In this
     constructor, the input configuration file is parsed and all options are
     read and stored. ---*/

    configContainer[iZone] = new CConfig(configFileName, Su2Component::SU2_GEO, true);
    configContainer[iZone]->SetMPICommunicator(mpiCommunicator);

    /*--- Definition of the geometry class to store the primal grid in the partitioning process. ---*/

    CGeometry* geometryAux = nullptr;

    /*--- All ranks process the grid and call ParMETIS for partitioning ---*/

    geometryAux = new CPhysicalGeometry(configContainer[iZone], iZone, nZone);

    /*--- Color the initial grid and set the send-receive domains (ParMETIS) ---*/

    geometryAux->SetColorGridParallel(configContainer[iZone]);

    /*--- Build the grid data structures using the ParMETIS coloring. ---*/

    geometryContainer[iZone] = new CPhysicalGeometry(geometryAux, configContainer[iZone]);

    /*--- Deallocate the memory of geometryAux ---*/

    delete geometryAux;

    /*--- Add the Send/Receive boundaries ---*/

    geometryContainer[iZone]->SetSendReceive(configContainer[iZone]);

    /*--- Add the Send/Receive boundaries ---*/

    geometryContainer[iZone]->SetBoundaries(configContainer[iZone]);
  }

  bool tabTecplot = configContainer[ZONE_0]->GetTabularFileFormat() == TabOutput::TAB_TECPLOT;

  /*--- Set up a timer for performance benchmarking (preprocessing time is included) ---*/

  startTime = SU2_MPI::Wtime();

  /*--- Evaluation of the objective function ---*/

  if (rank == MASTER_NODE)
    cout << endl << "----------------------- Preprocessing computations ----------------------" << endl;

  /*--- Set the number of sections, and allocate the memory ---*/

  if (geometryContainer[ZONE_0]->GetnDim() == 2)
    nPlane = 1;
  else
    nPlane = configContainer[ZONE_0]->GetnLocationStations();

  xcoordAirfoil = new vector<su2double>[nPlane];
  ycoordAirfoil = new vector<su2double>[nPlane];
  zcoordAirfoil = new vector<su2double>[nPlane];
  variableAirfoil = new vector<su2double>[nPlane];

  planeP0 = new su2double*[nPlane];
  planeNormal = new su2double*[nPlane];
  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    planeP0[iPlane] = new su2double[3];
    planeNormal[iPlane] = new su2double[3];
  }

  objectiveFunc = new su2double[nPlane * 20];
  objectiveFuncNew = new su2double[nPlane * 20];
  gradient = new su2double[nPlane * 20];

  for (iVar = 0; iVar < nPlane * 20; iVar++) {
    objectiveFunc[iVar] = 0.0;
    objectiveFuncNew[iVar] = 0.0;
    gradient[iVar] = 0.0;
  }

  /*--- Compute elements surrounding points, points surrounding points ---*/

  if (rank == MASTER_NODE) cout << "Setting local point connectivity." << endl;
  geometryContainer[ZONE_0]->SetPointConnectivity();

  /*--- Check the orientation before computing geometrical quantities ---*/

  if (configContainer[ZONE_0]->GetReorientElements()) {
    if (rank == MASTER_NODE) cout << "Checking the numerical grid orientation of the interior elements." << endl;
    geometryContainer[ZONE_0]->CheckIntElemOrientation(configContainer[ZONE_0]);
  }

  /*--- Create the edge structure ---*/

  if (rank == MASTER_NODE) cout << "Identify edges and vertices." << endl;
  geometryContainer[ZONE_0]->SetEdges();
  geometryContainer[ZONE_0]->SetVertex(configContainer[ZONE_0]);

  /*--- Create the dual control volume structures ---*/

  if (rank == MASTER_NODE) cout << "Setting the bound control volume structure." << endl;
  geometryContainer[ZONE_0]->SetBoundControlVolume(configContainer[ZONE_0], ALLOCATE);

  /*--- Compute the surface curvature ---*/

  if (rank == MASTER_NODE) cout << "Compute the surface curvature." << endl;
  geometryContainer[ZONE_0]->ComputeSurfCurvature(configContainer[ZONE_0]);

  /*--- Computation of positive surface area in the z-plane ---*/

  if (rank == MASTER_NODE) cout << "Setting reference area and span." << endl;
  geometryContainer[ZONE_0]->SetPositiveZArea(configContainer[ZONE_0]);

  /*--- Create the point-to-point MPI communication structures. ---*/
  geometryContainer[ZONE_0]->PreprocessP2PComms(geometryContainer[ZONE_0], configContainer[ZONE_0]);

  /*--- Create plane structure ---*/

  if (rank == MASTER_NODE) cout << "Set plane structure." << endl;

  if (geometryContainer[ZONE_0]->GetnDim() == 2) {
    planeNormal[0][0] = 0.0;
    planeP0[0][0] = 0.0;
    planeNormal[0][1] = 1.0;
    planeP0[0][1] = 0.0;
    planeNormal[0][2] = 0.0;
    planeP0[0][2] = 0.0;
  } else if (geometryContainer[ZONE_0]->GetnDim() == 3) {
    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      planeNormal[iPlane][0] = 0.0;
      planeP0[iPlane][0] = 0.0;
      planeNormal[iPlane][1] = 0.0;
      planeP0[iPlane][1] = 0.0;
      planeNormal[iPlane][2] = 0.0;
      planeP0[iPlane][2] = 0.0;

      if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
        planeNormal[iPlane][0] = 1.0;
        planeP0[iPlane][0] = configContainer[ZONE_0]->GetLocationStations(iPlane);
      } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
        planeNormal[iPlane][0] = 0.0;
        planeNormal[iPlane][1] = -sin(configContainer[ZONE_0]->GetLocationStations(iPlane) * PI_NUMBER / 180.0);
        planeNormal[iPlane][2] = cos(configContainer[ZONE_0]->GetLocationStations(iPlane) * PI_NUMBER / 180.0);

        /*--- Apply tilt angle to the plane ---*/

        su2double tiltAngle = configContainer[ZONE_0]->GetNacelleLocation(3) * PI_NUMBER / 180;
        su2double planeNormalXTilt = planeNormal[iPlane][0] * cos(tiltAngle) + planeNormal[iPlane][2] * sin(tiltAngle);
        su2double planeNormalYTilt = planeNormal[iPlane][1];
        su2double planeNormalZTilt = planeNormal[iPlane][2] * cos(tiltAngle) - planeNormal[iPlane][0] * sin(tiltAngle);

        /*--- Apply toe angle to the plane ---*/

        su2double toeAngle = configContainer[ZONE_0]->GetNacelleLocation(4) * PI_NUMBER / 180;
        su2double planeNormalXTiltToe = planeNormalXTilt * cos(toeAngle) - planeNormalYTilt * sin(toeAngle);
        su2double planeNormalYTiltToe = planeNormalXTilt * sin(toeAngle) + planeNormalYTilt * cos(toeAngle);
        su2double planeNormalZTiltToe = planeNormalZTilt;

        /*--- Update normal vector ---*/

        planeNormal[iPlane][0] = planeNormalXTiltToe;
        planeNormal[iPlane][1] = planeNormalYTiltToe;
        planeNormal[iPlane][2] = planeNormalZTiltToe;

        /*--- Point in the plane ---*/

        planeP0[iPlane][0] = configContainer[ZONE_0]->GetNacelleLocation(0);
        planeP0[iPlane][1] = configContainer[ZONE_0]->GetNacelleLocation(1);
        planeP0[iPlane][2] = configContainer[ZONE_0]->GetNacelleLocation(2);
      } else {
        planeNormal[iPlane][1] = 1.0;
        planeP0[iPlane][1] = configContainer[ZONE_0]->GetLocationStations(iPlane);
      }
    }
  }

  /*--- Compute the wing and fan description (only 3D). ---*/

  if (geometryContainer[ZONE_0]->GetnDim() == 3) {
    if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
      if (rank == MASTER_NODE) {
        cout << "Computing the fuselage continuous description." << endl << endl;
      }

      geometryContainer[ZONE_0]->ComputeFuselage(configContainer[ZONE_0], true, fuselageVolume, fuselageWettedArea,
                                                 fuselageMinWidth, fuselageMaxWidth, fuselageMinWaterLineWidth,
                                                 fuselageMaxWaterLineWidth, fuselageMinHeight, fuselageMaxHeight,
                                                 fuselageMaxCurvature);

      /*--- Screen output for the wing definition ---*/

      if (rank == MASTER_NODE) {
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage volume: " << fuselageVolume << " in^3. ";
        else
          cout << "Fuselage volume: " << fuselageVolume << " m^3. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage wetted area: " << fuselageWettedArea << " in^2. " << endl;
        else
          cout << "Fuselage wetted area: " << fuselageWettedArea << " m^2. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage min. width: " << fuselageMinWidth << " in. ";
        else
          cout << "Fuselage min. width: " << fuselageMinWidth << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage max. width: " << fuselageMaxWidth << " in. " << endl;
        else
          cout << "Fuselage max. width: " << fuselageMaxWidth << " m. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage min. waterline width: " << fuselageMinWaterLineWidth << " in. ";
        else
          cout << "Fuselage min. waterline width: " << fuselageMinWaterLineWidth << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage max. waterline width: " << fuselageMaxWaterLineWidth << " in. " << endl;
        else
          cout << "Fuselage max. waterline width: " << fuselageMaxWaterLineWidth << " m. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage min. height: " << fuselageMinHeight << " in. ";
        else
          cout << "Fuselage min. height: " << fuselageMinHeight << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage max. height: " << fuselageMaxHeight << " in. " << endl;
        else
          cout << "Fuselage max. height: " << fuselageMaxHeight << " m. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Fuselage max. curvature: " << fuselageMaxCurvature << " 1/in. " << endl;
        else
          cout << "Fuselage max. curvature: " << fuselageMaxCurvature << " 1/m. " << endl;
      }

    }

    else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
      if (rank == MASTER_NODE) {
        cout << "Computing the nacelle continuous description." << endl << endl;
      }

      geometryContainer[ZONE_0]->ComputeNacelle(configContainer[ZONE_0], true, nacelleVolume, nacelleMinThickness,
                                                nacelleMaxThickness, nacelleMinChord, nacelleMaxChord,
                                                nacelleMinLERadius, nacelleMaxLERadius, nacelleMinToC, nacelleMaxToC,
                                                nacelleObjFunMinToC, nacelleMaxTwist);

      /*--- Screen output for the wing definition ---*/

      if (rank == MASTER_NODE) {
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle volume: " << nacelleVolume << " in^3. ";
        else
          cout << "Nacelle volume: " << nacelleVolume << " m^3. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle min. thickness: " << nacelleMinThickness << " in. ";
        else
          cout << "Nacelle min. thickness: " << nacelleMinThickness << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle max. thickness: " << nacelleMaxThickness << " in. " << endl;
        else
          cout << "Nacelle max. thickness: " << nacelleMaxThickness << " m. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle min. chord: " << nacelleMinChord << " in. ";
        else
          cout << "Nacelle min. chord: " << nacelleMinChord << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle max. chord: " << nacelleMaxChord << " in. ";
        else
          cout << "Nacelle max. chord: " << nacelleMaxChord << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle min. LE radius: " << nacelleMinLERadius << " 1/in. ";
        else
          cout << "Nacelle min. LE radius: " << nacelleMinLERadius << " 1/m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Nacelle max. LE radius: " << nacelleMaxLERadius << " 1/in. " << endl;
        else
          cout << "Nacelle max. LE radius: " << nacelleMaxLERadius << " 1/m. " << endl;
        cout << "Nacelle min. ToC: " << nacelleMinToC << ". ";
        cout << "Nacelle max. ToC: " << nacelleMaxToC << ". ";
        cout << "Nacelle delta ToC: " << nacelleObjFunMinToC << ". ";
        cout << "Nacelle max. twist: " << nacelleMaxTwist << " deg. " << endl;
      }

    }

    else {
      if (rank == MASTER_NODE) {
        cout << "Computing the wing continuous description." << endl << endl;
      }

      geometryContainer[ZONE_0]->ComputeWing(configContainer[ZONE_0], true, wingVolume, wingMinThickness,
                                             wingMaxThickness, wingMinChord, wingMaxChord, wingMinLERadius,
                                             wingMaxLERadius, wingMinToC, wingMaxToC, wingObjFunMinToC, wingMaxTwist,
                                             wingMaxCurvature, wingMaxDihedral);

      /*--- Screen output for the wing definition ---*/

      if (rank == MASTER_NODE) {
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing volume: " << wingVolume << " in^3. ";
        else
          cout << "Wing volume: " << wingVolume << " m^3. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing min. thickness: " << wingMinThickness << " in. ";
        else
          cout << "Wing min. thickness: " << wingMinThickness << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing max. thickness: " << wingMaxThickness << " in. " << endl;
        else
          cout << "Wing max. thickness: " << wingMaxThickness << " m. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing min. chord: " << wingMinChord << " in. ";
        else
          cout << "Wing min. chord: " << wingMinChord << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing max. chord: " << wingMaxChord << " in. ";
        else
          cout << "Wing max. chord: " << wingMaxChord << " m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing min. LE radius: " << wingMinLERadius << " 1/in. ";
        else
          cout << "Wing min. LE radius: " << wingMinLERadius << " 1/m. ";
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing max. LE radius: " << wingMaxLERadius << " 1/in. " << endl;
        else
          cout << "Wing max. LE radius: " << wingMaxLERadius << " 1/m. " << endl;
        cout << "Wing min. ToC: " << wingMinToC << ". ";
        cout << "Wing max. ToC: " << wingMaxToC << ". ";
        cout << "Wing delta ToC: " << wingObjFunMinToC << ". ";
        cout << "Wing max. twist: " << wingMaxTwist << " deg. " << endl;
        if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
          cout << "Wing max. curvature: " << wingMaxCurvature << " 1/in. ";
        else
          cout << "Wing max. curvature: " << wingMaxCurvature << " 1/m. ";
        cout << "Wing max. dihedral: " << wingMaxDihedral << " deg." << endl;
      }
    }
  }

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    geometryContainer[ZONE_0]->ComputeAirfoilSection(
        planeP0[iPlane], planeNormal[iPlane], -1E6, 1E6, -1E6, 1E6, -1E6, 1E6, nullptr, xcoordAirfoil[iPlane],
        ycoordAirfoil[iPlane], zcoordAirfoil[iPlane], variableAirfoil[iPlane], true, configContainer[ZONE_0]);
  }

  if (rank == MASTER_NODE)
    cout << endl << "-------------------- Objective function evaluation ----------------------" << endl;

  if (rank == MASTER_NODE) {
    /*--- Evaluate objective function ---*/

    for (iPlane = 0; iPlane < nPlane; iPlane++) {
      if (xcoordAirfoil[iPlane].size() > 1) {
        cout << "\nStation " << (iPlane + 1);
        if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << ". XCoord: " << planeP0[iPlane][0] << " in, ";
          else
            cout << ". XCoord: " << planeP0[iPlane][0] << " m, ";
        }
        if (configContainer[ZONE_0]->GetGeoDescription() == WING) {
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << ". YCoord: " << planeP0[iPlane][1] << " in, ";
          else
            cout << ". YCoord: " << planeP0[iPlane][1] << " m, ";
        }
        if (configContainer[ZONE_0]->GetGeoDescription() == TWOD_AIRFOIL) {
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << ". ZCoord: " << planeP0[iPlane][2] << " in, ";
          else
            cout << ". ZCoord: " << planeP0[iPlane][2] << " m, ";
        }
        if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE)
          cout << ". Theta: " << atan2(planeNormal[iPlane][1], -planeNormal[iPlane][2]) / PI_NUMBER * 180 + 180
               << " deg, ";

        if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
          objectiveFunc[0 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeArea(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[1 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeLength(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[2 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeWidth(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                      ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[3 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeWaterLineWidth(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[4 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeHeight(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                       ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Area: " << objectiveFunc[0 * nPlane + iPlane] << " in^2, ";
          else
            cout << "Area: " << objectiveFunc[0 * nPlane + iPlane] << " m^2, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Length: " << objectiveFunc[1 * nPlane + iPlane] << " in, ";
          else
            cout << "Length: " << objectiveFunc[1 * nPlane + iPlane] << " m, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Width: " << objectiveFunc[2 * nPlane + iPlane] << " in, ";
          else
            cout << "Width: " << objectiveFunc[2 * nPlane + iPlane] << " m, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Waterline width: " << objectiveFunc[3 * nPlane + iPlane] << " in, ";
          else
            cout << "Waterline width: " << objectiveFunc[3 * nPlane + iPlane] << " m, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Height: " << objectiveFunc[4 * nPlane + iPlane] << " in.";
          else
            cout << "Height: " << objectiveFunc[4 * nPlane + iPlane] << " m.";
        } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
          objectiveFunc[0 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeArea(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[1 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeMaxThickness(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[2 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeChord(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                      ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[3 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeLERadius(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                         ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[4 * nPlane + iPlane] = objectiveFunc[1 * nPlane + iPlane] / objectiveFunc[2 * nPlane + iPlane];
          objectiveFunc[5 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeTwist(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                      ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Area: " << objectiveFunc[0 * nPlane + iPlane] << " in^2, ";
          else
            cout << "Area: " << objectiveFunc[0 * nPlane + iPlane] << " m^2, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Thickness: " << objectiveFunc[1 * nPlane + iPlane] << " in, " << endl;
          else
            cout << "Thickness: " << objectiveFunc[1 * nPlane + iPlane] << " m, " << endl;
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Chord: " << objectiveFunc[2 * nPlane + iPlane] << " in, ";
          else
            cout << "Chord: " << objectiveFunc[2 * nPlane + iPlane] << " m, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "LE radius: " << objectiveFunc[3 * nPlane + iPlane] << " 1/in, ";
          else
            cout << "LE radius: " << objectiveFunc[3 * nPlane + iPlane] << " 1/m, ";
          cout << "ToC: " << objectiveFunc[4 * nPlane + iPlane] << ", ";
          if (geometryContainer[ZONE_0]->GetnDim() == 2)
            cout << "Alpha: " << objectiveFunc[5 * nPlane + iPlane] << " deg.";
          else if (geometryContainer[ZONE_0]->GetnDim() == 3)
            cout << "Twist angle: " << objectiveFunc[5 * nPlane + iPlane] << " deg.";
        } else {
          objectiveFunc[0 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeArea(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[1 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeMaxThickness(
              planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[2 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeChord(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                      ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[3 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeLERadius(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                         ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
          objectiveFunc[4 * nPlane + iPlane] = objectiveFunc[1 * nPlane + iPlane] / objectiveFunc[2 * nPlane + iPlane];
          objectiveFunc[5 * nPlane + iPlane] =
              geometryContainer[ZONE_0]->ComputeTwist(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                      ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);

          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Area: " << objectiveFunc[0 * nPlane + iPlane] << " in^2, ";
          else
            cout << "Area: " << objectiveFunc[0 * nPlane + iPlane] << " m^2, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Thickness: " << objectiveFunc[1 * nPlane + iPlane] << " in, " << endl;
          else
            cout << "Thickness: " << objectiveFunc[1 * nPlane + iPlane] << " m, " << endl;
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "Chord: " << objectiveFunc[2 * nPlane + iPlane] << " in, ";
          else
            cout << "Chord: " << objectiveFunc[2 * nPlane + iPlane] << " m, ";
          if (configContainer[ZONE_0]->GetSystemMeasurements() == US)
            cout << "LE radius: " << objectiveFunc[3 * nPlane + iPlane] << " 1/in, ";
          else
            cout << "LE radius: " << objectiveFunc[3 * nPlane + iPlane] << " 1/m, ";
          cout << "ToC: " << objectiveFunc[4 * nPlane + iPlane] << ", ";
          if (geometryContainer[ZONE_0]->GetnDim() == 2)
            cout << "Alpha: " << objectiveFunc[5 * nPlane + iPlane] << " deg.";
          else if (geometryContainer[ZONE_0]->GetnDim() == 3)
            cout << "Twist angle: " << objectiveFunc[5 * nPlane + iPlane] << " deg.";
        }
      }
    }

    /*--- Write the objective function in a external file ---*/
    string filename = configContainer[ZONE_0]->GetObjFuncValueFileName();
    if (tabTecplot)
      filename += ".dat";
    else
      filename += ".csv";
    objFuncFile.open(filename.c_str(), ios::out);
    if (tabTecplot) objFuncFile << "TITLE = \"SU2_GEO Evaluation\"" << endl;

    if (geometryContainer[ZONE_0]->GetnDim() == 2) {
      if (tabTecplot) objFuncFile << "VARIABLES =//" << endl;
      objFuncFile << "\"AIRFOIL_AREA\",\"AIRFOIL_THICKNESS\",\"AIRFOIL_CHORD\",\"AIRFOIL_LE_RADIUS\",\"AIRFOIL_TOC\","
                     "\"AIRFOIL_ALPHA\"";
    } else if (geometryContainer[ZONE_0]->GetnDim() == 3) {
      if (tabTecplot) objFuncFile << "VARIABLES = //" << endl;

      if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
        objFuncFile << "\"FUSELAGE_VOLUME\",\"FUSELAGE_WETTED_AREA\",\"FUSELAGE_MIN_WIDTH\",\"FUSELAGE_MAX_WIDTH\","
                       "\"FUSELAGE_MIN_WATERLINE_WIDTH\",\"FUSELAGE_MAX_WATERLINE_WIDTH\",\"FUSELAGE_MIN_HEIGHT\","
                       "\"FUSELAGE_MAX_HEIGHT\",\"FUSELAGE_MAX_CURVATURE\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_AREA\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_LENGTH\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_WIDTH\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_WATERLINE_WIDTH\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) {
          objFuncFile << "\"STATION" << (iPlane + 1) << "_HEIGHT\"";
          if (iPlane != nPlane - 1) objFuncFile << ",";
        }
      } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
        objFuncFile << "\"NACELLE_VOLUME\",\"NACELLE_MIN_THICKNESS\",\"NACELLE_MAX_THICKNESS\",\"NACELLE_MIN_CHORD\","
                       "\"NACELLE_MAX_CHORD\",\"NACELLE_MIN_LE_RADIUS\",\"NACELLE_MAX_LE_RADIUS\",\"NACELLE_MIN_TOC\","
                       "\"NACELLE_MAX_TOC\",\"NACELLE_OBJFUN_MIN_TOC\",\"NACELLE_MAX_TWIST\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_AREA\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_THICKNESS\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_CHORD\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_LE_RADIUS\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_TOC\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) {
          objFuncFile << "\"STATION" << (iPlane + 1) << "_TWIST\"";
          if (iPlane != nPlane - 1) objFuncFile << ",";
        }
      } else {
        objFuncFile << "\"WING_VOLUME\",\"WING_MIN_THICKNESS\",\"WING_MAX_THICKNESS\",\"WING_MIN_CHORD\",\"WING_MAX_"
                       "CHORD\",\"WING_MIN_LE_RADIUS\",\"WING_MAX_LE_RADIUS\",\"WING_MIN_TOC\",\"WING_MAX_TOC\","
                       "\"WING_OBJFUN_MIN_TOC\",\"WING_MAX_TWIST\",\"WING_MAX_CURVATURE\",\"WING_MAX_DIHEDRAL\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_AREA\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_THICKNESS\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_CHORD\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_LE_RADIUS\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) objFuncFile << "\"STATION" << (iPlane + 1) << "_TOC\",";
        for (iPlane = 0; iPlane < nPlane; iPlane++) {
          objFuncFile << "\"STATION" << (iPlane + 1) << "_TWIST\"";
          if (iPlane != nPlane - 1) objFuncFile << ",";
        }
      }
    }

    if (tabTecplot)
      objFuncFile << "\nZONE T= \"Geometrical variables (value)\"" << endl;
    else
      objFuncFile << endl;

    if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
      if (geometryContainer[ZONE_0]->GetnDim() == 3) {
        objFuncFile << fuselageVolume << ", " << fuselageWettedArea << ", " << fuselageMinWidth << ", "
                    << fuselageMaxWidth << ", " << fuselageMinWaterLineWidth << ", " << fuselageMaxWaterLineWidth
                    << ", " << fuselageMinHeight << ", " << fuselageMaxHeight << ", " << fuselageMaxCurvature << ", ";
      }
      for (iPlane = 0; iPlane < nPlane * 5; iPlane++) {
        objFuncFile << objectiveFunc[iPlane];
        if (iPlane != (nPlane * 5) - 1) objFuncFile << ", ";
      }
    } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
      if (geometryContainer[ZONE_0]->GetnDim() == 3) {
        objFuncFile << nacelleVolume << ", " << nacelleMinThickness << ", " << nacelleMaxThickness << ", "
                    << nacelleMinChord << ", " << nacelleMaxChord << ", " << nacelleMinLERadius << ", "
                    << nacelleMaxLERadius << ", " << nacelleMinToC << ", " << nacelleMaxToC << ", "
                    << nacelleObjFunMinToC << ", " << nacelleMaxTwist << ", ";
      }
      for (iPlane = 0; iPlane < nPlane * 6; iPlane++) {
        objFuncFile << objectiveFunc[iPlane];
        if (iPlane != (nPlane * 6) - 1) objFuncFile << ", ";
      }
    } else {
      if (geometryContainer[ZONE_0]->GetnDim() == 3) {
        objFuncFile << wingVolume << ", " << wingMinThickness << ", " << wingMaxThickness << ", " << wingMinChord
                    << ", " << wingMaxChord << ", " << wingMinLERadius << ", " << wingMaxLERadius << ", " << wingMinToC
                    << ", " << wingMaxToC << ", " << wingObjFunMinToC << ", " << wingMaxTwist << ", "
                    << wingMaxCurvature << ", " << wingMaxDihedral << ", ";
      }
      for (iPlane = 0; iPlane < nPlane * 6; iPlane++) {
        objFuncFile << objectiveFunc[iPlane];
        if (iPlane != (nPlane * 6) - 1) objFuncFile << ", ";
      }
    }

    objFuncFile.close();
  }

  if (configContainer[ZONE_0]->GetGeometryMode() == GRADIENT) {
    /*--- Definition of the Class for surface deformation ---*/
    surfaceMovement = new CSurfaceMovement();

    /*--- Copy coordinates to the surface structure ---*/
    surfaceMovement->CopyBoundary(geometryContainer[ZONE_0], configContainer[ZONE_0]);

    /*--- Definition of the FFD deformation class ---*/
    ffdBox = new CFreeFormDefBox*[MAX_NUMBER_FFD];
    for (iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; iFFDBox++) ffdBox[iFFDBox] = nullptr;

    if (rank == MASTER_NODE)
      cout << endl << endl << "------------- Gradient evaluation using finite differences --------------" << endl;

    /*--- Write the gradient in a external file ---*/
    if (rank == MASTER_NODE) {
      string filename = configContainer[ZONE_0]->GetObjFuncGradFileName();
      if (tabTecplot)
        filename += ".dat";
      else
        filename += ".csv";
      gradientFile.open(filename.c_str(), ios::out);
    }

    for (iDV = 0; iDV < configContainer[ZONE_0]->GetnDV(); iDV++) {
      /*--- Free Form deformation based ---*/

      if ((configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_CONTROL_POINT_2D) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_CAMBER_2D) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_THICKNESS_2D) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_CONTROL_POINT) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_NACELLE) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_GULL) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_TWIST) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_ROTATION) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_CAMBER) ||
          (configContainer[ZONE_0]->GetDesignVariable(iDV) == FFD_THICKNESS)) {
        /*--- Read the FFD information in the first iteration ---*/

        if (iDV == 0) {
          if (rank == MASTER_NODE) cout << "Read the FFD information from mesh file." << endl;

          /*--- Read the FFD information from the grid file ---*/

          surfaceMovement->ReadFFDInfo(geometryContainer[ZONE_0], configContainer[ZONE_0], ffdBox,
                                       configContainer[ZONE_0]->GetMeshFileName());

          /*--- Modify the control points for polar based computations ---*/

          if (configContainer[ZONE_0]->GetFFDCoordSystem() == CYLINDRICAL) {
            for (iFFDBox = 0; iFFDBox < surfaceMovement->GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetCart2CylControlPoints(configContainer[ZONE_0]);
            }
          } else if (configContainer[ZONE_0]->GetFFDCoordSystem() == SPHERICAL) {
            for (iFFDBox = 0; iFFDBox < surfaceMovement->GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetCart2SpheControlPoints(configContainer[ZONE_0]);
            }
          } else if (configContainer[ZONE_0]->GetFFDCoordSystem() == POLAR) {
            for (iFFDBox = 0; iFFDBox < surfaceMovement->GetnFFDBox(); iFFDBox++) {
              ffdBox[iFFDBox]->SetCart2SpheControlPoints(configContainer[ZONE_0]);
            }
          }

          /*--- If the ffdBox was not defined in the input file ---*/

          if (!surfaceMovement->GetFFDBoxDefinition()) {
            SU2_MPI::Error("The input grid doesn't have the entire FFD information!", CURRENT_FUNCTION);
          }

          for (iFFDBox = 0; iFFDBox < surfaceMovement->GetnFFDBox(); iFFDBox++) {
            if (rank == MASTER_NODE) cout << "Checking FFD box dimension." << endl;
            surfaceMovement->CheckFFDDimension(geometryContainer[ZONE_0], configContainer[ZONE_0], ffdBox[iFFDBox],
                                               iFFDBox);

            if (rank == MASTER_NODE) cout << "Check the FFD box intersections with the solid surfaces." << endl;
            surfaceMovement->CheckFFDIntersections(geometryContainer[ZONE_0], configContainer[ZONE_0], ffdBox[iFFDBox],
                                                   iFFDBox);
          }

          if (rank == MASTER_NODE)
            cout << "-------------------------------------------------------------------------" << endl;
        }

        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 3D deformation of the surface." << endl;
        }

        /*--- Apply the control point change ---*/

        moveSurface = false;

        for (iFFDBox = 0; iFFDBox < surfaceMovement->GetnFFDBox(); iFFDBox++) {
          localMoveSurface = false;

          switch (configContainer[ZONE_0]->GetDesignVariable(iDV)) {
            case FFD_CONTROL_POINT_2D:
              localMoveSurface = surfaceMovement->SetFFDCPChange2D(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                   ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_CAMBER_2D:
              localMoveSurface = surfaceMovement->SetFFDCamber2D(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                 ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_THICKNESS_2D:
              localMoveSurface = surfaceMovement->SetFFDThickness2D(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                    ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_CONTROL_POINT:
              localMoveSurface = surfaceMovement->SetFFDCPChange(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                 ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_NACELLE:
              localMoveSurface = surfaceMovement->SetFFDNacelle(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_GULL:
              localMoveSurface = surfaceMovement->SetFFDGull(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                             ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_TWIST:
              localMoveSurface = surfaceMovement->SetFFDTwist(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                              ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_ROTATION:
              localMoveSurface = surfaceMovement->SetFFDRotation(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                 ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_CAMBER:
              localMoveSurface = surfaceMovement->SetFFDCamber(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                               ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_THICKNESS:
              localMoveSurface = surfaceMovement->SetFFDThickness(geometryContainer[ZONE_0], configContainer[ZONE_0],
                                                                  ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
            case FFD_CONTROL_SURFACE:
              localMoveSurface = surfaceMovement->SetFFDControlSurface(
                  geometryContainer[ZONE_0], configContainer[ZONE_0], ffdBox[iFFDBox], ffdBox, iDV, true);
              break;
          }

          /*--- Recompute cartesian coordinates using the new control points position ---*/

          if (localMoveSurface) {
            moveSurface = true;
            surfaceMovement->SetCartesianCoord(geometryContainer[ZONE_0], configContainer[ZONE_0], ffdBox[iFFDBox],
                                               iFFDBox, true);
          }
        }

      }

      /*--- Hicks Henne design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == HICKS_HENNE) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetHicksHenne(geometryContainer[ZONE_0], configContainer[ZONE_0], iDV, true);
      }

      /*--- Surface bump design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == SURFACE_BUMP) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetSurfaceBump(geometryContainer[ZONE_0], configContainer[ZONE_0], iDV, true);
      }

      /*--- CST design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == CST) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetCST(geometryContainer[ZONE_0], configContainer[ZONE_0], iDV, true);
      }

      /*--- Translation design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == TRANSLATION) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetTranslation(geometryContainer[ZONE_0], configContainer[ZONE_0], iDV, true);
      }

      /*--- Scale design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == SCALE) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetScale(geometryContainer[ZONE_0], configContainer[ZONE_0], iDV, true);
      }

      /*--- Rotation design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == ROTATION) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetRotation(geometryContainer[ZONE_0], configContainer[ZONE_0], iDV, true);
      }

      /*--- HICKS_HENNE_CAMBER design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == HICKS_HENNE_CAMBER) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetHicksHenneCamber(geometryContainer[ZONE_0], configContainer[ZONE_0]);
      }

      /*--- NACA_4Digits design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == NACA_4DIGITS) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetNACA4Digits(geometryContainer[ZONE_0], configContainer[ZONE_0]);
      }

      /*--- Parabolic design variable ---*/

      else if (configContainer[ZONE_0]->GetDesignVariable(iDV) == PARABOLIC) {
        if (rank == MASTER_NODE) {
          cout << endl << "Design variable number " << iDV << "." << endl;
          cout << "Perform 2D deformation of the surface." << endl;
        }
        moveSurface = true;
        surfaceMovement->SetParabolic(geometryContainer[ZONE_0], configContainer[ZONE_0]);
      }

      /*--- Design variable not implement ---*/

      else {
        if (rank == MASTER_NODE) cout << "Design Variable not implemented yet" << endl;
      }

      if (moveSurface) {
        /*--- Compute the gradient for the volume. In 2D this is just
         the gradient of the area. ---*/

        if (geometryContainer[ZONE_0]->GetnDim() == 3) {
          if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
            geometryContainer[ZONE_0]->ComputeFuselage(
                configContainer[ZONE_0], false, fuselageVolumeNew, fuselageWettedAreaNew, fuselageMinWidthNew,
                fuselageMaxWidthNew, fuselageMinWaterLineWidthNew, fuselageMaxWaterLineWidthNew, fuselageMinHeightNew,
                fuselageMaxHeightNew, fuselageMaxCurvatureNew);
          } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
            geometryContainer[ZONE_0]->ComputeNacelle(
                configContainer[ZONE_0], false, nacelleVolumeNew, nacelleMinThicknessNew, nacelleMaxThicknessNew,
                nacelleMinChordNew, nacelleMaxChordNew, nacelleMinLERadiusNew, nacelleMaxLERadiusNew, nacelleMinToCNew,
                nacelleMaxToCNew, nacelleObjFunMinToCNew, nacelleMaxTwistNew);
          } else {
            geometryContainer[ZONE_0]->ComputeWing(
                configContainer[ZONE_0], false, wingVolumeNew, wingMinThicknessNew, wingMaxThicknessNew,
                wingMinChordNew, wingMaxChordNew, wingMinLERadiusNew, wingMaxLERadiusNew, wingMinToCNew, wingMaxToCNew,
                wingObjFunMinToCNew, wingMaxTwistNew, wingMaxCurvatureNew, wingMaxDihedralNew);
          }
        }

        /*--- Create airfoil structure ---*/

        for (iPlane = 0; iPlane < nPlane; iPlane++) {
          geometryContainer[ZONE_0]->ComputeAirfoilSection(
              planeP0[iPlane], planeNormal[iPlane], -1E6, 1E6, -1E6, 1E6, -1E6, 1E6, nullptr, xcoordAirfoil[iPlane],
              ycoordAirfoil[iPlane], zcoordAirfoil[iPlane], variableAirfoil[iPlane], false, configContainer[ZONE_0]);
        }
      }

      /*--- Compute gradient ---*/

      if (rank == MASTER_NODE) {
        deltaEps = configContainer[ZONE_0]->GetDVValue(iDV);

        if (deltaEps == 0) {
          SU2_MPI::Error("The finite difference steps is zero!!", CURRENT_FUNCTION);
        }

        if (moveSurface) {
          if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
            fuselageVolumeGrad = (fuselageVolumeNew - fuselageVolume) / deltaEps;
            fuselageWettedAreaGrad = (fuselageWettedAreaNew - fuselageWettedArea) / deltaEps;
            fuselageMinWidthGrad = (fuselageMinWidthNew - fuselageMinWidth) / deltaEps;
            fuselageMaxWidthGrad = (fuselageMaxWidthNew - fuselageMaxWidth) / deltaEps;
            fuselageMinWaterLineWidthGrad = (fuselageMinWaterLineWidthNew - fuselageMinWaterLineWidth) / deltaEps;
            fuselageMaxWaterLineWidthGrad = (fuselageMaxWaterLineWidthNew - fuselageMaxWaterLineWidth) / deltaEps;
            fuselageMinHeightGrad = (fuselageMinHeightNew - fuselageMinHeight) / deltaEps;
            fuselageMaxHeightGrad = (fuselageMaxHeightNew - fuselageMaxHeight) / deltaEps;
            fuselageMaxCurvatureGrad = (fuselageMaxCurvatureNew - fuselageMaxCurvature) / deltaEps;

          } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
            nacelleVolumeGrad = (nacelleVolumeNew - nacelleVolume) / deltaEps;
            nacelleMinThicknessGrad = (nacelleMinThicknessNew - nacelleMinThickness) / deltaEps;
            nacelleMaxThicknessGrad = (nacelleMaxThicknessNew - nacelleMaxThickness) / deltaEps;
            nacelleMinChordGrad = (nacelleMinChordNew - nacelleMinChord) / deltaEps;
            nacelleMaxChordGrad = (nacelleMaxChordNew - nacelleMaxChord) / deltaEps;
            nacelleMinLERadiusGrad = (nacelleMinLERadiusNew - nacelleMinLERadius) / deltaEps;
            nacelleMaxLERadiusGrad = (nacelleMaxLERadiusNew - nacelleMaxLERadius) / deltaEps;
            nacelleMinToCGrad = (nacelleMinToCNew - nacelleMinToC) / deltaEps;
            nacelleMaxToCGrad = (nacelleMaxToCNew - nacelleMaxToC) / deltaEps;
            nacelleObjFunMinToCGrad = (nacelleObjFunMinToCNew - nacelleObjFunMinToC) / deltaEps;
            nacelleMaxTwistGrad = (nacelleMaxTwistNew - nacelleMaxTwist) / deltaEps;
          } else {
            wingVolumeGrad = (wingVolumeNew - wingVolume) / deltaEps;
            wingMinThicknessGrad = (wingMinThicknessNew - wingMinThickness) / deltaEps;
            wingMaxThicknessGrad = (wingMaxThicknessNew - wingMaxThickness) / deltaEps;
            wingMinChordGrad = (wingMinChordNew - wingMinChord) / deltaEps;
            wingMaxChordGrad = (wingMaxChordNew - wingMaxChord) / deltaEps;
            wingMinLERadiusGrad = (wingMinLERadiusNew - wingMinLERadius) / deltaEps;
            wingMaxLERadiusGrad = (wingMaxLERadiusNew - wingMaxLERadius) / deltaEps;
            wingMinToCGrad = (wingMinToCNew - wingMinToC) / deltaEps;
            wingMaxToCGrad = (wingMaxToCNew - wingMaxToC) / deltaEps;
            wingObjFunMinToCGrad = (wingObjFunMinToCNew - wingObjFunMinToC) / deltaEps;
            wingMaxTwistGrad = (wingMaxTwistNew - wingMaxTwist) / deltaEps;
            wingMaxCurvatureGrad = (wingMaxCurvatureNew - wingMaxCurvature) / deltaEps;
            wingMaxDihedralGrad = (wingMaxDihedralNew - wingMaxDihedral) / deltaEps;
          }

          for (iPlane = 0; iPlane < nPlane; iPlane++) {
            if (xcoordAirfoil[iPlane].size() > 1) {
              if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
                objectiveFuncNew[0 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeArea(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[0 * nPlane + iPlane] =
                    (objectiveFuncNew[0 * nPlane + iPlane] - objectiveFunc[0 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[1 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeLength(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[1 * nPlane + iPlane] =
                    (objectiveFuncNew[1 * nPlane + iPlane] - objectiveFunc[1 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[2 * nPlane + iPlane] =
                    geometryContainer[ZONE_0]->ComputeWidth(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                            ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[2 * nPlane + iPlane] =
                    (objectiveFuncNew[2 * nPlane + iPlane] - objectiveFunc[2 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[3 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeWaterLineWidth(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[3 * nPlane + iPlane] =
                    (objectiveFuncNew[3 * nPlane + iPlane] - objectiveFunc[3 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[4 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeHeight(
                    planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                    zcoordAirfoil[iPlane]);
                gradient[4 * nPlane + iPlane] =
                    (objectiveFuncNew[4 * nPlane + iPlane] - objectiveFunc[4 * nPlane + iPlane]) / deltaEps;

              }

              else if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
                objectiveFuncNew[0 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeArea(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[0 * nPlane + iPlane] =
                    (objectiveFuncNew[0 * nPlane + iPlane] - objectiveFunc[0 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[1 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeMaxThickness(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[1 * nPlane + iPlane] =
                    (objectiveFuncNew[1 * nPlane + iPlane] - objectiveFunc[1 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[2 * nPlane + iPlane] =
                    geometryContainer[ZONE_0]->ComputeChord(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                            ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[2 * nPlane + iPlane] =
                    (objectiveFuncNew[2 * nPlane + iPlane] - objectiveFunc[2 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[3 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeLERadius(
                    planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                    zcoordAirfoil[iPlane]);
                gradient[3 * nPlane + iPlane] =
                    (objectiveFuncNew[3 * nPlane + iPlane] - objectiveFunc[3 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[4 * nPlane + iPlane] =
                    objectiveFuncNew[1 * nPlane + iPlane] / objectiveFuncNew[2 * nPlane + iPlane];
                gradient[4 * nPlane + iPlane] =
                    (objectiveFuncNew[4 * nPlane + iPlane] - objectiveFunc[4 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[5 * nPlane + iPlane] =
                    geometryContainer[ZONE_0]->ComputeTwist(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                            ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[5 * nPlane + iPlane] =
                    (objectiveFuncNew[5 * nPlane + iPlane] - objectiveFunc[5 * nPlane + iPlane]) / deltaEps;

              }

              else {
                objectiveFuncNew[0 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeArea(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[0 * nPlane + iPlane] =
                    (objectiveFuncNew[0 * nPlane + iPlane] - objectiveFunc[0 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[1 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeMaxThickness(
                    planeP0[iPlane], planeNormal[iPlane], configContainer[ZONE_0], xcoordAirfoil[iPlane],
                    ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[1 * nPlane + iPlane] =
                    (objectiveFuncNew[1 * nPlane + iPlane] - objectiveFunc[1 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[2 * nPlane + iPlane] =
                    geometryContainer[ZONE_0]->ComputeChord(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                            ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[2 * nPlane + iPlane] =
                    (objectiveFuncNew[2 * nPlane + iPlane] - objectiveFunc[2 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[3 * nPlane + iPlane] = geometryContainer[ZONE_0]->ComputeLERadius(
                    planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane], ycoordAirfoil[iPlane],
                    zcoordAirfoil[iPlane]);
                gradient[3 * nPlane + iPlane] =
                    (objectiveFuncNew[3 * nPlane + iPlane] - objectiveFunc[3 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[4 * nPlane + iPlane] =
                    objectiveFuncNew[1 * nPlane + iPlane] / objectiveFuncNew[2 * nPlane + iPlane];
                gradient[4 * nPlane + iPlane] =
                    (objectiveFuncNew[4 * nPlane + iPlane] - objectiveFunc[4 * nPlane + iPlane]) / deltaEps;

                objectiveFuncNew[5 * nPlane + iPlane] =
                    geometryContainer[ZONE_0]->ComputeTwist(planeP0[iPlane], planeNormal[iPlane], xcoordAirfoil[iPlane],
                                                            ycoordAirfoil[iPlane], zcoordAirfoil[iPlane]);
                gradient[5 * nPlane + iPlane] =
                    (objectiveFuncNew[5 * nPlane + iPlane] - objectiveFunc[5 * nPlane + iPlane]) / deltaEps;
              }
            }
          }

        }

        else {
          if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
            fuselageVolumeGrad = 0.0;
            fuselageWettedAreaGrad = 0.0;
            fuselageMinWidthGrad = 0.0;
            fuselageMaxWidthGrad = 0.0;
            fuselageMinWaterLineWidthGrad = 0.0;
            fuselageMaxWaterLineWidthGrad = 0.0;
            fuselageMinHeightGrad = 0.0;
            fuselageMaxHeightGrad = 0.0;
            fuselageMaxCurvatureGrad = 0.0;

            for (iPlane = 0; iPlane < nPlane; iPlane++) {
              gradient[0 * nPlane + iPlane] = 0.0;
              gradient[1 * nPlane + iPlane] = 0.0;
              gradient[2 * nPlane + iPlane] = 0.0;
              gradient[3 * nPlane + iPlane] = 0.0;
              gradient[4 * nPlane + iPlane] = 0.0;
            }

          } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
            nacelleVolumeGrad = 0.0;
            nacelleMinThicknessGrad = 0.0;
            nacelleMaxThicknessGrad = 0.0;
            nacelleMinChordGrad = 0.0;
            nacelleMaxChordGrad = 0.0;
            nacelleMinLERadiusGrad = 0.0;
            nacelleMaxLERadiusGrad = 0.0;
            nacelleMinToCGrad = 0.0;
            nacelleMaxToCGrad = 0.0;
            nacelleObjFunMinToCGrad = 0.0;
            nacelleMaxTwistGrad = 0.0;

            for (iPlane = 0; iPlane < nPlane; iPlane++) {
              gradient[0 * nPlane + iPlane] = 0.0;
              gradient[1 * nPlane + iPlane] = 0.0;
              gradient[2 * nPlane + iPlane] = 0.0;
              gradient[3 * nPlane + iPlane] = 0.0;
              gradient[4 * nPlane + iPlane] = 0.0;
              gradient[5 * nPlane + iPlane] = 0.0;
            }
          } else {
            wingVolumeGrad = 0.0;
            wingMinThicknessGrad = 0.0;
            wingMaxThicknessGrad = 0.0;
            wingMinChordGrad = 0.0;
            wingMaxChordGrad = 0.0;
            wingMinLERadiusGrad = 0.0;
            wingMaxLERadiusGrad = 0.0;
            wingMinToCGrad = 0.0;
            wingMaxToCGrad = 0.0;
            wingObjFunMinToCGrad = 0.0;
            wingMaxTwistGrad = 0.0;
            wingMaxCurvatureGrad = 0.0;
            wingMaxDihedralGrad = 0.0;

            for (iPlane = 0; iPlane < nPlane; iPlane++) {
              gradient[0 * nPlane + iPlane] = 0.0;
              gradient[1 * nPlane + iPlane] = 0.0;
              gradient[2 * nPlane + iPlane] = 0.0;
              gradient[3 * nPlane + iPlane] = 0.0;
              gradient[4 * nPlane + iPlane] = 0.0;
              gradient[5 * nPlane + iPlane] = 0.0;
            }
          }
        }

        /*--- Screen output ---*/

        if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
          if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            cout << "\nFuselage volume grad.: " << fuselageVolumeGrad << ". ";
            cout << "Fuselage wetted area grad.: " << fuselageWettedAreaGrad << ". ";
            cout << "Fuselage min. width grad.: " << fuselageMinWidthGrad << ". ";
            cout << "Fuselage max. width grad.: " << fuselageMaxWidthGrad << "." << endl;
            cout << "Fuselage min. waterline width grad.: " << fuselageMinWaterLineWidthGrad << ". ";
            cout << "Fuselage max. waterline width grad.: " << fuselageMaxWaterLineWidthGrad << "." << endl;
            cout << "Fuselage min. height grad.: " << fuselageMinHeightGrad << ". ";
            cout << "Fuselage max. height grad.: " << fuselageMaxHeightGrad << ". ";
            cout << "Fuselage max. curv. grad.: " << fuselageMaxCurvatureGrad << ".";
          }

          for (iPlane = 0; iPlane < nPlane; iPlane++) {
            if (xcoordAirfoil[iPlane].size() > 1) {
              cout << "\nStation " << (iPlane + 1) << ". XCoord: " << planeP0[iPlane][0] << ". ";
              cout << "Area grad.: " << gradient[0 * nPlane + iPlane] << ". ";
              cout << "Length grad.: " << gradient[1 * nPlane + iPlane] << ". ";
              cout << "Width grad.: " << gradient[2 * nPlane + iPlane] << ". ";
              cout << "Waterline width grad.: " << gradient[3 * nPlane + iPlane] << ". ";
              cout << "Height grad.: " << gradient[4 * nPlane + iPlane] << ". ";
            }
          }
        } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
          if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            cout << "\nNacelle volume grad.: " << nacelleVolumeGrad << ". ";
            cout << "Nacelle min. thickness grad.: " << nacelleMinThicknessGrad << ". ";
            cout << "Nacelle max. thickness grad.: " << nacelleMaxThicknessGrad << ". ";
            cout << "Nacelle min. chord grad.: " << nacelleMinChordGrad << ". ";
            cout << "Nacelle max. chord grad.: " << nacelleMaxChordGrad << "." << endl;
            cout << "Nacelle min. LE radius grad.: " << nacelleMinChordGrad << ". ";
            cout << "Nacelle max. LE radius grad.: " << nacelleMaxChordGrad << ". ";
            cout << "Nacelle min. ToC grad.: " << nacelleMinToCGrad << ". ";
            cout << "Nacelle max. ToC grad.: " << nacelleMaxToCGrad << ". ";
            cout << "Nacelle delta ToC grad.: " << nacelleObjFunMinToCGrad << "." << endl;
            cout << "Nacelle max. twist grad.: " << nacelleMaxTwistGrad << ". ";
          }

          for (iPlane = 0; iPlane < nPlane; iPlane++) {
            if (xcoordAirfoil[iPlane].size() > 1) {
              cout << "\nStation " << (iPlane + 1) << ". YCoord: " << planeP0[iPlane][1] << ". ";
              cout << "Area grad.: " << gradient[0 * nPlane + iPlane] << ". ";
              cout << "Thickness grad.: " << gradient[1 * nPlane + iPlane] << ". ";
              cout << "Chord grad.: " << gradient[2 * nPlane + iPlane] << ". ";
              cout << "LE radius grad.: " << gradient[3 * nPlane + iPlane] << ". ";
              cout << "ToC grad.: " << gradient[4 * nPlane + iPlane] << ". ";
              cout << "Twist angle grad.: " << gradient[5 * nPlane + iPlane] << ". ";
            }
          }
        } else {
          if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            cout << "\nWing volume grad.: " << wingVolumeGrad << ". ";
            cout << "Wing min. thickness grad.: " << wingMinThicknessGrad << ". ";
            cout << "Wing max. thickness grad.: " << wingMaxThicknessGrad << ". ";
            cout << "Wing min. chord grad.: " << wingMinChordGrad << ". ";
            cout << "Wing max. chord grad.: " << wingMaxChordGrad << "." << endl;
            cout << "Wing min. LE radius grad.: " << wingMinChordGrad << ". ";
            cout << "Wing max. LE radius grad.: " << wingMaxChordGrad << ". ";
            cout << "Wing min. ToC grad.: " << wingMinToCGrad << ". ";
            cout << "Wing max. ToC grad.: " << wingMaxToCGrad << ". ";
            cout << "Wing delta ToC grad.: " << wingObjFunMinToCGrad << "." << endl;
            cout << "Wing max. twist grad.: " << wingMaxTwistGrad << ". ";
            cout << "Wing max. curv. grad.: " << wingMaxCurvatureGrad << ". ";
            cout << "Wing max. dihedral grad.: " << wingMaxDihedralGrad << "." << endl;
          }

          for (iPlane = 0; iPlane < nPlane; iPlane++) {
            if (xcoordAirfoil[iPlane].size() > 1) {
              cout << "\nStation " << (iPlane + 1) << ". YCoord: " << planeP0[iPlane][1] << ". ";
              cout << "Area grad.: " << gradient[0 * nPlane + iPlane] << ". ";
              cout << "Thickness grad.: " << gradient[1 * nPlane + iPlane] << ". ";
              cout << "Chord grad.: " << gradient[2 * nPlane + iPlane] << ". ";
              cout << "LE radius grad.: " << gradient[3 * nPlane + iPlane] << ". ";
              cout << "ToC grad.: " << gradient[4 * nPlane + iPlane] << ". ";
              cout << "Twist angle grad.: " << gradient[5 * nPlane + iPlane] << ". ";
            }
          }
        }

        cout << endl;

        if (iDV == 0) {
          if (tabTecplot) gradientFile << "TITLE = \"SU2_GEO Gradient\"" << endl;
          if (tabTecplot) gradientFile << "VARIABLES = //" << endl;

          if (geometryContainer[ZONE_0]->GetnDim() == 2) {
            gradientFile << "\"DESIGN_VARIABLE\",\"AIRFOIL_AREA\",\"AIRFOIL_THICKNESS\",\"AIRFOIL_CHORD\",\"AIRFOIL_"
                            "LE_RADIUS\",\"AIRFOIL_TOC\",\"AIRFOIL_ALPHA\"";
          } else if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
              gradientFile << "\"DESIGN_VARIABLE\",";
              gradientFile << "\"FUSELAGE_VOLUME\",\"FUSELAGE_WETTED_AREA\",\"FUSELAGE_MIN_WIDTH\",\"FUSELAGE_MAX_"
                              "WIDTH\",\"FUSELAGE_MIN_WATERLINE_WIDTH\",\"FUSELAGE_MAX_WATERLINE_WIDTH\",\"FUSELAGE_"
                              "MIN_HEIGHT\",\"FUSELAGE_MAX_HEIGHT\",\"FUSELAGE_MAX_CURVATURE\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_AREA\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_LENGTH\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_WIDTH\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++)
                gradientFile << "\"STATION" << (iPlane + 1) << "_WATERLINE_WIDTH\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) {
                gradientFile << "\"STATION" << (iPlane + 1) << "_HEIGHT\"";
                if (iPlane != nPlane - 1) gradientFile << ",";
              }
            } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
              gradientFile << "\"DESIGN_VARIABLE\",";
              gradientFile
                  << "\"NACELLE_VOLUME\",\"NACELLE_MIN_THICKNESS\",\"NACELLE_MAX_THICKNESS\",\"NACELLE_MIN_CHORD\","
                     "\"NACELLE_MAX_CHORD\",\"NACELLE_MIN_LE_RADIUS\",\"NACELLE_MAX_LE_RADIUS\",\"NACELLE_MIN_TOC\","
                     "\"NACELLE_MAX_TOC\",\"NACELLE_OBJFUN_MIN_TOC\",\"NACELLE_MAX_TWIST\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_AREA\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++)
                gradientFile << "\"STATION" << (iPlane + 1) << "_THICKNESS\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_CHORD\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++)
                gradientFile << "\"STATION" << (iPlane + 1) << "_LE_RADIUS\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_TOC\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) {
                gradientFile << "\"STATION" << (iPlane + 1) << "_TWIST\"";
                if (iPlane != nPlane - 1) gradientFile << ",";
              }
            } else {
              gradientFile << "\"DESIGN_VARIABLE\",";
              gradientFile
                  << "\"WING_VOLUME\",\"WING_MIN_THICKNESS\",\"WING_MAX_THICKNESS\",\"WING_MIN_CHORD\",\"WING_MAX_"
                     "CHORD\",\"WING_MIN_LE_RADIUS\",\"WING_MAX_LE_RADIUS\",\"WING_MIN_TOC\",\"WING_MAX_TOC\",\"WING_"
                     "OBJFUN_MIN_TOC\",\"WING_MAX_TWIST\",\"WING_MAX_CURVATURE\",\"WING_MAX_DIHEDRAL\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_AREA\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++)
                gradientFile << "\"STATION" << (iPlane + 1) << "_THICKNESS\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_CHORD\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++)
                gradientFile << "\"STATION" << (iPlane + 1) << "_LE_RADIUS\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) gradientFile << "\"STATION" << (iPlane + 1) << "_TOC\",";
              for (iPlane = 0; iPlane < nPlane; iPlane++) {
                gradientFile << "\"STATION" << (iPlane + 1) << "_TWIST\"";
                if (iPlane != nPlane - 1) gradientFile << ",";
              }
            }
          }

          if (tabTecplot)
            gradientFile << "\nZONE T= \"Geometrical variables (gradient)\"" << endl;
          else
            gradientFile << endl;
        }

        gradientFile << (iDV) << ",";

        if (configContainer[ZONE_0]->GetGeoDescription() == FUSELAGE) {
          if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            gradientFile << fuselageVolumeGrad << "," << fuselageWettedAreaGrad << "," << fuselageMinWidthGrad << ","
                         << fuselageMaxWidthGrad << "," << fuselageMinWaterLineWidthGrad << ","
                         << fuselageMaxWaterLineWidthGrad << "," << fuselageMinHeightGrad << ","
                         << fuselageMaxHeightGrad << "," << fuselageMaxCurvatureGrad << ",";
          }
          for (iPlane = 0; iPlane < nPlane * 5; iPlane++) {
            gradientFile << gradient[iPlane];
            if (iPlane != (nPlane * 5) - 1) gradientFile << ",";
          }
        } else if (configContainer[ZONE_0]->GetGeoDescription() == NACELLE) {
          if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            gradientFile << nacelleVolumeGrad << "," << nacelleMinThicknessGrad << "," << nacelleMaxThicknessGrad << ","
                         << nacelleMinChordGrad << "," << nacelleMaxChordGrad << "," << nacelleMinLERadiusGrad << ","
                         << nacelleMaxLERadiusGrad << "," << nacelleMinToCGrad << "," << nacelleMaxToCGrad << ","
                         << nacelleObjFunMinToCGrad << "," << nacelleMaxTwistGrad << ",";
          }
          for (iPlane = 0; iPlane < nPlane * 6; iPlane++) {
            gradientFile << gradient[iPlane];
            if (iPlane != (nPlane * 6) - 1) gradientFile << ",";
          }
        } else {
          if (geometryContainer[ZONE_0]->GetnDim() == 3) {
            gradientFile << wingVolumeGrad << "," << wingMinThicknessGrad << "," << wingMaxThicknessGrad << ","
                         << wingMinChordGrad << "," << wingMaxChordGrad << "," << wingMinLERadiusGrad << ","
                         << wingMaxLERadiusGrad << "," << wingMinToCGrad << "," << wingMaxToCGrad << ","
                         << wingObjFunMinToCGrad << "," << wingMaxTwistGrad << "," << wingMaxCurvatureGrad << ","
                         << wingMaxDihedralGrad << ",";
          }
          for (iPlane = 0; iPlane < nPlane * 6; iPlane++) {
            gradientFile << gradient[iPlane];
            if (iPlane != (nPlane * 6) - 1) gradientFile << ",";
          }
        }

        gradientFile << endl;

        if (iDV != (configContainer[ZONE_0]->GetnDV() - 1))
          cout << "-------------------------------------------------------------------------" << endl;
      }
    }

    if (rank == MASTER_NODE) gradientFile.close();
  }

  if (rank == MASTER_NODE)
    cout << endl << "------------------------- Finalize Solver -------------------------" << endl;

  delete[] xcoordAirfoil;
  delete[] ycoordAirfoil;
  delete[] zcoordAirfoil;
  delete[] variableAirfoil;

  delete[] objectiveFunc;
  delete[] objectiveFuncNew;
  delete[] gradient;

  for (iPlane = 0; iPlane < nPlane; iPlane++) {
    delete[] planeP0[iPlane];
    delete[] planeNormal[iPlane];
  }
  delete[] planeP0;
  delete[] planeNormal;

  delete config;
  config = nullptr;

  if (rank == MASTER_NODE) cout << "Deleted main variables." << endl;

  if (geometryContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (geometryContainer[iZone] != nullptr) {
        delete geometryContainer[iZone];
      }
    }
    delete[] geometryContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CGeometry container." << endl;

  delete surfaceMovement;
  if (rank == MASTER_NODE) cout << "Deleted CSurfaceMovement class." << endl;

  if (ffdBox != nullptr) {
    for (iFFDBox = 0; iFFDBox < MAX_NUMBER_FFD; iFFDBox++) {
      if (ffdBox[iFFDBox] != nullptr) {
        delete ffdBox[iFFDBox];
      }
    }
    delete[] ffdBox;
  }
  if (rank == MASTER_NODE) cout << "Deleted CFreeFormDefBox class." << endl;

  if (configContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (configContainer[iZone] != nullptr) {
        delete configContainer[iZone];
      }
    }
    delete[] configContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CConfig container." << endl;

  /*--- Synchronization point after a single solver iteration. Compute the
   wall clock time required. ---*/

  stopTime = SU2_MPI::Wtime();

  /*--- Compute/print the total time for performance benchmarking. ---*/

  usedTime = stopTime - startTime;
  if (rank == MASTER_NODE) {
    cout << "\n\nCompleted in " << fixed << usedTime << " seconds on " << size;
    if (size == 1)
      cout << " core." << endl;
    else
      cout << " cores." << endl;
  }

  /*--- Exit the solver cleanly ---*/

  if (rank == MASTER_NODE)
    cout << endl << "------------------------- Exit Success (SU2_GEO) ------------------------" << endl << endl;

  /*--- Finalize MPI parallelization ---*/
  SU2_MPI::Finalize();

  return EXIT_SUCCESS;
}
