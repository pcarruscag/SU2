/*!
 * \file CAdjFlowCompOutput.cpp
 * \brief Main subroutines for flow discrete adjoint output
 * \author R. Sanchez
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

#include "../../include/output/CAdjFlowCompOutput.hpp"

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

CAdjFlowCompOutput::CAdjFlowCompOutput(CConfig* config, unsigned short nDim) : CAdjFlowOutput(config, nDim) {
  /*--- Set the default history fields if nothing is set in the config file ---*/

  if (nRequestedHistoryFields == 0) {
    RequestCommonHistory(config->GetTimeDomain());
    requestedHistoryFields.emplace_back("SENSITIVITY");
    nRequestedHistoryFields = requestedHistoryFields.size();
  }

  if (nRequestedScreenFields == 0) {
    if (config->GetTimeDomain()) requestedScreenFields.emplace_back("TIME_ITER");
    if (multiZone) requestedScreenFields.emplace_back("OUTER_ITER");
    requestedScreenFields.emplace_back("INNER_ITER");
    requestedScreenFields.emplace_back("RMS_ADJ_DENSITY");
    requestedScreenFields.emplace_back("RMS_ADJ_MOMENTUM-X");
    requestedScreenFields.emplace_back("SENS_GEO");
    requestedScreenFields.emplace_back("SENS_AOA");
    nRequestedScreenFields = requestedScreenFields.size();
  }

  if (nRequestedVolumeFields == 0) {
    requestedVolumeFields.emplace_back("COORDINATES");
    requestedVolumeFields.emplace_back("SOLUTION");
    requestedVolumeFields.emplace_back("SENSITIVITY");
    nRequestedVolumeFields = requestedVolumeFields.size();
  }

  if (find(requestedVolumeFields.begin(), requestedVolumeFields.end(), string("SENSITIVITY")) ==
      requestedVolumeFields.end()) {
    requestedVolumeFields.emplace_back("SENSITIVITY");
    nRequestedVolumeFields++;
  }

  stringstream ss;
  ss << "Zone " << config->GetiZone() << " (Adj. Comp. Fluid)";
  multiZoneHeaderString = ss.str();

  /*--- Set the volume filename --- */

  volumeFilename = config->GetAdjFileName();

  /*--- Set the surface filename --- */

  surfaceFilename = config->GetSurfAdjCoeffFileName();

  /*--- Set the restart filename --- */

  restartFilename = config->GetRestartAdjFileName();

  /*--- Add the obj. function extension --- */

  restartFilename = config->GetObjFuncExtension(restartFilename);

  /*--- Set the default convergence field --- */

  if (convFields.empty()) convFields.emplace_back("RMS_ADJ_DENSITY");
}

CAdjFlowCompOutput::~CAdjFlowCompOutput() = default;

void CAdjFlowCompOutput::SetHistoryOutputFields(CConfig* config) {
  /// BEGIN_GROUP: RMS_RES, DESCRIPTION: The root-mean-square residuals of the SOLUTION variables.
  /// DESCRIPTION: Root-mean square residual of the adjoint density.
  AddHistoryOutput("RMS_ADJ_DENSITY", "rms[A_Rho]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint density.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the adjoint momentum x-component.
  AddHistoryOutput("RMS_ADJ_MOMENTUM-X", "rms[A_RhoU]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint momentum x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the adjoint momentum y-component.
  AddHistoryOutput("RMS_ADJ_MOMENTUM-Y", "rms[A_RhoV]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint momentum y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the adjoint momentum z-component.
  if (nDim == 3) {
    AddHistoryOutput("RMS_ADJ_MOMENTUM-Z", "rms[A_RhoW]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the adjoint momentum z-component.", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: Root-mean square residual of the adjoint energy.
  AddHistoryOutput("RMS_ADJ_ENERGY", "rms[A_E]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint energy.", HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsAdjScalarRMSRES(config);
  /// END_GROUP

  /// BEGIN_GROUP: MAX_RES, DESCRIPTION: The maximum residuals of the SOLUTION variables.
  /// DESCRIPTION: Maximum residual of the adjoint density.
  AddHistoryOutput("MAX_ADJ_DENSITY", "max[A_Rho]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint density.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the adjoint momentum x-component
  AddHistoryOutput("MAX_ADJ_MOMENTUM-X", "max[A_RhoU]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint momentum x-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the adjoint momentum y-component
  AddHistoryOutput("MAX_ADJ_MOMENTUM-Y", "max[A_RhoV]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint momentum y-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the adjoint momentum z-component
  if (nDim == 3) {
    AddHistoryOutput("MAX_ADJ_MOMENTUM-Z", "max[A_RhoW]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the adjoint momentum z-component", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: Maximum residual of the adjoint energy.
  AddHistoryOutput("MAX_ADJ_ENERGY", "max[A_E]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint energy.", HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsAdjScalarMAXRES(config);
  /// END_GROUP

  ///  /// BEGIN_GROUP: BGS_RES, DESCRIPTION: The Block Gauss Seidel residuals of the SOLUTION variables.
  /// DESCRIPTION: BGS residual of the adjoint density.
  AddHistoryOutput("BGS_ADJ_DENSITY", "bgs[A_Rho]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint density.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: BGS residual of the adjoint momentum x-component
  AddHistoryOutput("BGS_ADJ_MOMENTUM-X", "bgs[A_RhoU]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint momentum x-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: BGS residual of the adjoint momentum y-component
  AddHistoryOutput("BGS_ADJ_MOMENTUM-Y", "bgs[A_RhoV]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint momentum y-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: BGS residual of the adjoint momentum z-component
  if (nDim == 3) {
    AddHistoryOutput("BGS_ADJ_MOMENTUM-Z", "bgs[A_RhoW]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the adjoint momentum z-component", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: BGS residual of the adjoint energy.
  AddHistoryOutput("BGS_ADJ_ENERGY", "bgs[A_E]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint energy.", HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsAdjScalarBGSRES(config);
  /// END_GROUP

  /// BEGIN_GROUP: SENSITIVITY, DESCRIPTION: Sensitivities of different geometrical or boundary values.
  /// DESCRIPTION: Sum of the geometrical sensitivities on all markers set in MARKER_MONITORING.
  AddHistoryOutput("SENS_GEO", "Sens_Geo", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   "Sum of the geometrical sensitivities on all markers set in MARKER_MONITORING.",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the angle of attack (only for compressible
  /// solver).
  AddHistoryOutput(
      "SENS_AOA", "Sens_AoA", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
      "Sensitivity of the objective function with respect to the angle of attack (only for compressible solver).",
      HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the Mach number (only of compressible solver).
  AddHistoryOutput(
      "SENS_MACH", "Sens_Mach", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
      "Sensitivity of the objective function with respect to the Mach number (only of compressible solver).",
      HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the far-field pressure.
  AddHistoryOutput("SENS_PRESS", "Sens_Press", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   "Sensitivity of the objective function with respect to the far-field pressure.",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the far-field temperature.
  AddHistoryOutput("SENS_TEMP", "Sens_Temp", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   "Sensitivity of the objective function with respect to the far-field temperature.",
                   HistoryFieldType::COEFFICIENT);
  /// END_GROUP

  AddHistoryOutput("LINSOL_ITER", "LinSolIter", ScreenOutputFormat::INTEGER, "LINSOL",
                   "Number of iterations of the linear solver.");
  AddHistoryOutput("LINSOL_RESIDUAL", "LinSolRes", ScreenOutputFormat::FIXED, "LINSOL",
                   "Residual of the linear solver.");

  AddHistoryOutputFieldsAdjScalarLinsol(config);

  if (config->GetDeformMesh()) {
    AddHistoryOutput("DEFORM_ITER", "DeformIter", ScreenOutputFormat::INTEGER, "DEFORM",
                     "Linear solver iterations for the mesh deformation");
    AddHistoryOutput("DEFORM_RESIDUAL", "DeformRes", ScreenOutputFormat::FIXED, "DEFORM",
                     "Residual of the linear solver for the mesh deformation");
  }
}

void CAdjFlowCompOutput::LoadHistoryData(CConfig* config, CGeometry* geometry, CSolver** solver) {
  CSolver* adjflowSolver = solver[ADJFLOW_SOL];
  CSolver* meshSolver = solver[MESH_SOL];

  SetHistoryOutputValue("RMS_ADJ_DENSITY", log10(adjflowSolver->GetResRMS(0)));
  SetHistoryOutputValue("RMS_ADJ_MOMENTUM-X", log10(adjflowSolver->GetResRMS(1)));
  SetHistoryOutputValue("RMS_ADJ_MOMENTUM-Y", log10(adjflowSolver->GetResRMS(2)));
  if (geometry->GetnDim() == 3) {
    SetHistoryOutputValue("RMS_ADJ_MOMENTUM-Z", log10(adjflowSolver->GetResRMS(3)));
    SetHistoryOutputValue("RMS_ADJ_ENERGY", log10(adjflowSolver->GetResRMS(4)));
  } else {
    SetHistoryOutputValue("RMS_ADJ_ENERGY", log10(adjflowSolver->GetResRMS(3)));
  }

  SetHistoryOutputValue("MAX_ADJ_DENSITY", log10(adjflowSolver->GetResMax(0)));
  SetHistoryOutputValue("MAX_ADJ_MOMENTUM-X", log10(adjflowSolver->GetResMax(1)));
  SetHistoryOutputValue("MAX_ADJ_MOMENTUM-Y", log10(adjflowSolver->GetResMax(2)));
  if (geometry->GetnDim() == 3) {
    SetHistoryOutputValue("MAX_ADJ_MOMENTUM-Z", log10(adjflowSolver->GetResMax(3)));
    SetHistoryOutputValue("MAX_ADJ_ENERGY", log10(adjflowSolver->GetResMax(4)));
  } else {
    SetHistoryOutputValue("MAX_ADJ_ENERGY", log10(adjflowSolver->GetResMax(3)));
  }

  if (multiZone) {
    SetHistoryOutputValue("BGS_ADJ_DENSITY", log10(adjflowSolver->GetResBGS(0)));
    SetHistoryOutputValue("BGS_ADJ_MOMENTUM-X", log10(adjflowSolver->GetResBGS(1)));
    SetHistoryOutputValue("BGS_ADJ_MOMENTUM-Y", log10(adjflowSolver->GetResBGS(2)));
    if (geometry->GetnDim() == 3) {
      SetHistoryOutputValue("BGS_ADJ_MOMENTUM-Z", log10(adjflowSolver->GetResBGS(3)));
      SetHistoryOutputValue("BGS_ADJ_ENERGY", log10(adjflowSolver->GetResBGS(4)));
    } else {
      SetHistoryOutputValue("BGS_ADJ_ENERGY", log10(adjflowSolver->GetResBGS(3)));
    }
  }

  SetHistoryOutputValue("SENS_GEO", adjflowSolver->GetTotalSensGeo());
  SetHistoryOutputValue("SENS_AOA", adjflowSolver->GetTotalSensAoA() * PI_NUMBER / 180.0);
  SetHistoryOutputValue("SENS_MACH", adjflowSolver->GetTotalSensMach());
  SetHistoryOutputValue("SENS_PRESS", adjflowSolver->GetTotalSensPress());
  SetHistoryOutputValue("SENS_TEMP", adjflowSolver->GetTotalSensTemp());

  SetHistoryOutputValue("LINSOL_ITER", adjflowSolver->GetIterLinSolver());
  SetHistoryOutputValue("LINSOL_RESIDUAL", log10(adjflowSolver->GetResLinSolver()));

  if (config->GetDeformMesh()) {
    SetHistoryOutputValue("DEFORM_ITER", meshSolver->system.GetIterations());
    SetHistoryOutputValue("DEFORM_RESIDUAL", log10(meshSolver->system.GetResidual()));
  }

  LoadHistoryDataAdjScalar(config, solver);

  ComputeSimpleCustomOutputs(config);
}

void CAdjFlowCompOutput::SetVolumeOutputFields(CConfig* config) {
  // Grid coordinates
  AddVolumeOutput("COORD-X", "x", "COORDINATES", "x-component of the coordinate vector");
  AddVolumeOutput("COORD-Y", "y", "COORDINATES", "y-component of the coordinate vector");
  if (nDim == 3) AddVolumeOutput("COORD-Z", "z", "COORDINATES", "z-component of the coordinate vector");

  /// BEGIN_GROUP: SOLUTION, DESCRIPTION: The SOLUTION variables of the adjoint solver.
  /// DESCRIPTION: Adjoint density.
  AddVolumeOutput("ADJ_DENSITY", "Adjoint_Density", "SOLUTION", "Adjoint density");
  /// DESCRIPTION: Adjoint momentum x-component.
  AddVolumeOutput("ADJ_MOMENTUM-X", "Adjoint_Momentum_x", "SOLUTION", "x-component of the adjoint momentum vector");
  /// DESCRIPTION: Adjoint momentum y-component.
  AddVolumeOutput("ADJ_MOMENTUM-Y", "Adjoint_Momentum_y", "SOLUTION", "y-component of the adjoint momentum vector");
  if (nDim == 3)
    /// DESCRIPTION: Adjoint momentum z-component.
    AddVolumeOutput("ADJ_MOMENTUM-Z", "Adjoint_Momentum_z", "SOLUTION", "z-component of the adjoint momentum vector");
  /// DESCRIPTION: Adjoint energy.
  AddVolumeOutput("ADJ_ENERGY", "Adjoint_Energy", "SOLUTION", "Adjoint energy");

  SetVolumeOutputFieldsAdjScalarSolution(config);
  /// END_GROUP

  /// BEGIN_GROUP: RESIDUAL, DESCRIPTION: Residuals of the SOLUTION variables.
  /// DESCRIPTION: Residual of the adjoint density.
  AddVolumeOutput("RES_ADJ_DENSITY", "Residual_Adjoint_Density", "RESIDUAL", "Residual of the adjoint density");
  /// DESCRIPTION: Residual of the adjoint momentum x-component.
  AddVolumeOutput("RES_ADJ_MOMENTUM-X", "Residual_Adjoint_Momentum_x", "RESIDUAL",
                  "Residual of the adjoint x-momentum");
  /// DESCRIPTION: Residual of the adjoint momentum y-component.
  AddVolumeOutput("RES_ADJ_MOMENTUM-Y", "Residual_Adjoint_Momentum_y", "RESIDUAL",
                  "Residual of the adjoint y-momentum");
  if (nDim == 3)
    /// DESCRIPTION: Residual of the adjoint momentum z-component.
    AddVolumeOutput("RES_ADJ_MOMENTUM-Z", "Residual_Adjoint_Momentum_z", "RESIDUAL",
                    "Residual of the adjoint z-momentum");
  /// DESCRIPTION: Residual of the adjoint energy.
  AddVolumeOutput("RES_ADJ_ENERGY", "Residual_Adjoint_Energy", "RESIDUAL", "Residual of the adjoint energy");

  SetVolumeOutputFieldsAdjScalarResidual(config);
  /// END_GROUP

  /// BEGIN_GROUP: SENSITIVITY, DESCRIPTION: Geometrical sensitivities of the current objective function.
  /// DESCRIPTION: Sensitivity x-component.
  AddVolumeOutput("SENSITIVITY-X", "Sensitivity_x", "SENSITIVITY", "x-component of the sensitivity vector");
  /// DESCRIPTION: Sensitivity y-component.
  AddVolumeOutput("SENSITIVITY-Y", "Sensitivity_y", "SENSITIVITY", "y-component of the sensitivity vector");
  if (nDim == 3)
    /// DESCRIPTION: Sensitivity z-component.
    AddVolumeOutput("SENSITIVITY-Z", "Sensitivity_z", "SENSITIVITY", "z-component of the sensitivity vector");
  /// DESCRIPTION: Sensitivity in normal direction.
  AddVolumeOutput("SENSITIVITY", "Surface_Sensitivity", "SENSITIVITY", "sensitivity in normal direction");
  /// END_GROUP
}

void CAdjFlowCompOutput::LoadVolumeData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint) {
  CVariable* nodeAdjFlow = solver[ADJFLOW_SOL]->GetNodes();
  CPoint* nodeGeo = geometry->nodes;

  SetVolumeOutputValue("COORD-X", iPoint, nodeGeo->GetCoord(iPoint, 0));
  SetVolumeOutputValue("COORD-Y", iPoint, nodeGeo->GetCoord(iPoint, 1));
  if (nDim == 3) SetVolumeOutputValue("COORD-Z", iPoint, nodeGeo->GetCoord(iPoint, 2));

  SetVolumeOutputValue("ADJ_DENSITY", iPoint, nodeAdjFlow->GetSolution(iPoint, 0));
  SetVolumeOutputValue("ADJ_MOMENTUM-X", iPoint, nodeAdjFlow->GetSolution(iPoint, 1));
  SetVolumeOutputValue("ADJ_MOMENTUM-Y", iPoint, nodeAdjFlow->GetSolution(iPoint, 2));
  if (nDim == 3) {
    SetVolumeOutputValue("ADJ_MOMENTUM-Z", iPoint, nodeAdjFlow->GetSolution(iPoint, 3));
    SetVolumeOutputValue("ADJ_ENERGY", iPoint, nodeAdjFlow->GetSolution(iPoint, 4));
  } else {
    SetVolumeOutputValue("ADJ_ENERGY", iPoint, nodeAdjFlow->GetSolution(iPoint, 3));
  }

  // Residuals
  SetVolumeOutputValue("RES_ADJ_DENSITY", iPoint,
                       nodeAdjFlow->GetSolution(iPoint, 0) - nodeAdjFlow->GetSolutionOld(iPoint, 0));
  SetVolumeOutputValue("RES_ADJ_MOMENTUM-X", iPoint,
                       nodeAdjFlow->GetSolution(iPoint, 1) - nodeAdjFlow->GetSolutionOld(iPoint, 1));
  SetVolumeOutputValue("RES_ADJ_MOMENTUM-Y", iPoint,
                       nodeAdjFlow->GetSolution(iPoint, 2) - nodeAdjFlow->GetSolutionOld(iPoint, 2));
  if (nDim == 3) {
    SetVolumeOutputValue("RES_ADJ_MOMENTUM-Z", iPoint,
                         nodeAdjFlow->GetSolution(iPoint, 3) - nodeAdjFlow->GetSolutionOld(iPoint, 3));
    SetVolumeOutputValue("RES_ADJ_ENERGY", iPoint,
                         nodeAdjFlow->GetSolution(iPoint, 4) - nodeAdjFlow->GetSolutionOld(iPoint, 4));
  } else {
    SetVolumeOutputValue("RES_ADJ_ENERGY", iPoint,
                         nodeAdjFlow->GetSolution(iPoint, 3) - nodeAdjFlow->GetSolutionOld(iPoint, 3));
  }

  SetVolumeOutputValue("SENSITIVITY-X", iPoint, nodeAdjFlow->GetSensitivity(iPoint, 0));
  SetVolumeOutputValue("SENSITIVITY-Y", iPoint, nodeAdjFlow->GetSensitivity(iPoint, 1));
  if (nDim == 3) SetVolumeOutputValue("SENSITIVITY-Z", iPoint, nodeAdjFlow->GetSensitivity(iPoint, 2));

  LoadVolumeDataAdjScalar(config, solver, iPoint);
}

void CAdjFlowCompOutput::LoadSurfaceData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint,
                                         unsigned short iMarker, unsigned long iVertex) {
  SetVolumeOutputValue("SENSITIVITY", iPoint, solver[ADJFLOW_SOL]->GetCSensitivity(iMarker, iVertex));
}

bool CAdjFlowCompOutput::SetInitResiduals(const CConfig* config) {
  return ((config->GetTimeMarching() != TimeMarching::STEADY) && (curInnerIter == 0)) ||
         ((config->GetTimeMarching() == TimeMarching::STEADY) && (curInnerIter < 2));
}
