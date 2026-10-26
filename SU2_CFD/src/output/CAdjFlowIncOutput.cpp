/*!
 * \file CAdjFlowIncOutput.cpp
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

#include "../../include/output/CAdjFlowIncOutput.hpp"

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

CAdjFlowIncOutput::CAdjFlowIncOutput(CConfig* config, unsigned short nDim) : CAdjFlowOutput(config, nDim) {
  heat = config->GetEnergyEquation();

  weaklyCoupledHeat = config->GetWeaklyCoupledHeat();

  radModel = config->GetKindRadiationModel();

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
    requestedScreenFields.emplace_back("RMS_ADJ_PRESSURE");
    requestedScreenFields.emplace_back("RMS_ADJ_VELOCITY-X");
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
  ss << "Zone " << config->GetiZone() << " (Adj. Incomp. Fluid)";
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

  if (convFields.empty()) convFields.emplace_back("RMS_ADJ_PRESSURE");
}

CAdjFlowIncOutput::~CAdjFlowIncOutput() = default;

void CAdjFlowIncOutput::SetHistoryOutputFields(CConfig* config) {
  /// BEGIN_GROUP: RMS_RES, DESCRIPTION: The root-mean-square residuals of the SOLUTION variables.
  /// DESCRIPTION: Root-mean square residual of the adjoint Pressure.
  AddHistoryOutput("RMS_ADJ_PRESSURE", "rms[A_P]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint Pressure.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the adjoint Velocity x-component.
  AddHistoryOutput("RMS_ADJ_VELOCITY-X", "rms[A_U]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint Velocity x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the adjoint Velocity y-component.
  AddHistoryOutput("RMS_ADJ_VELOCITY-Y", "rms[A_V]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the adjoint Velocity y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the adjoint Velocity z-component.
  if (nDim == 3) {
    AddHistoryOutput("RMS_ADJ_VELOCITY-Z", "rms[A_W]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the adjoint Velocity z-component.", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: Root-mean square residual of the adjoint temperature.
  if (weaklyCoupledHeat) {
    AddHistoryOutput("RMS_ADJ_TEMPERATURE", "rms[A_T]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the adjoint temperature.", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: Root-mean square residual of the adjoint enthalpy.
  if (heat) {
    AddHistoryOutput("RMS_ADJ_ENTHALPY", "rms[A_h]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the enthalpy.", HistoryFieldType::RESIDUAL);
  }

  if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
    AddHistoryOutput("ADJOINT_SOLEXTRA", "Adjoint_SolExtra", ScreenOutputFormat::FIXED, "ADJOINT_SOLEXTRA",
                     "Adjoint value of the first extra Solution.", HistoryFieldType::COEFFICIENT);
  }

  AddHistoryOutputFieldsAdjScalarRMSRES(config);

  if (config->AddRadiation()) {
    /// DESCRIPTION: Root-mean square residual of the adjoint radiative energy tilde.
    AddHistoryOutput("RMS_ADJ_RAD_ENERGY", "rms[A_P1]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the P1 radiative energy.", HistoryFieldType::RESIDUAL);
  }
  /// END_GROUP

  /// BEGIN_GROUP: MAX_RES, DESCRIPTION: The maximum residuals of the SOLUTION variables.
  /// DESCRIPTION: Maximum residual of the adjoint Pressure.
  AddHistoryOutput("MAX_ADJ_PRESSURE", "max[A_Rho]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint Pressure.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the adjoint Velocity x-component
  AddHistoryOutput("MAX_ADJ_VELOCITY-X", "max[A_RhoU]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint Velocity x-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the adjoint Velocity y-component
  AddHistoryOutput("MAX_ADJ_VELOCITY-Y", "max[A_RhoV]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the adjoint Velocity y-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the adjoint Velocity z-component
  if (nDim == 3) {
    AddHistoryOutput("MAX_ADJ_VELOCITY-Z", "max[A_RhoW]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the adjoint Velocity z-component", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: Maximum residual of the adjoint temperature.
  if (weaklyCoupledHeat) {
    AddHistoryOutput("MAX_ADJ_TEMPERATURE", "max[A_T]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the temperature.", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: Maximum residual of the adjoint enthalpy.
  if (heat) {
    AddHistoryOutput("MAX_ADJ_ENTHALPY", "max[A_h]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the enthalpy.", HistoryFieldType::RESIDUAL);
  }

  AddHistoryOutputFieldsAdjScalarMAXRES(config);
  /// END_GROUP

  /// BEGIN_GROUP: BGS_RES, DESCRIPTION: The block Gauss Seidel residuals of the SOLUTION variables.
  /// DESCRIPTION: BGS residual of the adjoint Pressure.
  AddHistoryOutput("BGS_ADJ_PRESSURE", "bgs[A_Rho]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint Pressure.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: BGS residual of the adjoint Velocity x-component
  AddHistoryOutput("BGS_ADJ_VELOCITY-X", "bgs[A_RhoU]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint Velocity x-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: BGS residual of the adjoint Velocity y-component
  AddHistoryOutput("BGS_ADJ_VELOCITY-Y", "bgs[A_RhoV]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the adjoint Velocity y-component", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: BGS residual of the adjoint Velocity z-component
  if (nDim == 3) {
    AddHistoryOutput("BGS_ADJ_VELOCITY-Z", "bgs[A_RhoW]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the adjoint Velocity z-component", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: BGS residual of the adjoint temperature.
  if (weaklyCoupledHeat) {
    AddHistoryOutput("BGS_ADJ_TEMPERATURE", "bgs[A_T]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the adjoint temperature.", HistoryFieldType::RESIDUAL);
  }
  /// DESCRIPTION: BGS residual of the adjoint enthalpy.
  if (heat) {
    AddHistoryOutput("BGS_ADJ_ENTHALPY", "bgs[A_h]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the adjoint enthalpy.", HistoryFieldType::RESIDUAL);
  }

  AddHistoryOutputFieldsAdjScalarBGSRES(config);

  if (config->AddRadiation()) {
    /// DESCRIPTION: Root-mean square residual of the adjoint radiative energy tilde.
    AddHistoryOutput("BGS_ADJ_RAD_ENERGY", "bgs[A_P1]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual  of the P1 radiative energy.", HistoryFieldType::RESIDUAL);
  }
  /// END_GROUP

  /// BEGIN_GROUP: SENSITIVITY, DESCRIPTION: Sensitivities of different geometrical or boundary values.
  /// DESCRIPTION: Sum of the geometrical sensitivities on all markers set in MARKER_MONITORING.
  AddHistoryOutput("SENS_GEO", "Sens_Geo", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   "Sum of the geometrical sensitivities on all markers set in MARKER_MONITORING.",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the far-field pressure.
  AddHistoryOutput("SENS_PRESS", "Sens_Press", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   "Sensitivity of the objective function with respect to the far-field pressure.",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the far-field temperature.
  AddHistoryOutput("SENS_TEMP", "Sens_Temp", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   " Sensitivity of the objective function with respect to the far-field temperature.",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the inlet velocity.
  AddHistoryOutput("SENS_VEL_IN", "Sens_Vin", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   " Sensitivity of the objective function with respect to the inlet velocity.",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sensitivity of the objective function with respect to the outlet pressure.
  AddHistoryOutput("SENS_PRESS_OUT", "Sens_Pout", ScreenOutputFormat::SCIENTIFIC, "SENSITIVITY",
                   "Sensitivity of the objective function with respect to the outlet pressure.",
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

void CAdjFlowIncOutput::LoadHistoryData(CConfig* config, CGeometry* geometry, CSolver** solver) {
  CSolver* adjflowSolver = solver[ADJFLOW_SOL];
  CSolver* adjheatSolver = solver[ADJHEAT_SOL];
  CSolver* adjradSolver = solver[ADJRAD_SOL];
  CSolver* meshSolver = solver[MESH_SOL];

  SetHistoryOutputValue("RMS_ADJ_PRESSURE", log10(adjflowSolver->GetResRMS(0)));
  SetHistoryOutputValue("RMS_ADJ_VELOCITY-X", log10(adjflowSolver->GetResRMS(1)));
  SetHistoryOutputValue("RMS_ADJ_VELOCITY-Y", log10(adjflowSolver->GetResRMS(2)));
  if (nDim == 3) {
    SetHistoryOutputValue("RMS_ADJ_VELOCITY-Z", log10(adjflowSolver->GetResRMS(3)));
  }
  if (weaklyCoupledHeat) {
    SetHistoryOutputValue("RMS_ADJ_TEMPERATURE", log10(adjheatSolver->GetResRMS(0)));
  }
  if (heat) {
    SetHistoryOutputValue("RMS_ADJ_ENTHALPY", log10(adjflowSolver->GetResRMS(nDim + 1)));
  }

  if (config->AddRadiation()) {
    SetHistoryOutputValue("RMS_ADJ_RAD_ENERGY", log10(adjradSolver->GetResRMS(0)));
  }

  if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
    SetHistoryOutputValue("ADJOINT_SOLEXTRA", adjflowSolver->GetNodes()->GetSolutionExtra()[0]);
  }

  SetHistoryOutputValue("MAX_ADJ_PRESSURE", log10(adjflowSolver->GetResMax(0)));
  SetHistoryOutputValue("MAX_ADJ_VELOCITY-X", log10(adjflowSolver->GetResMax(1)));
  SetHistoryOutputValue("MAX_ADJ_VELOCITY-Y", log10(adjflowSolver->GetResMax(2)));
  if (nDim == 3) {
    SetHistoryOutputValue("MAX_ADJ_VELOCITY-Z", log10(adjflowSolver->GetResMax(3)));
  }
  if (weaklyCoupledHeat) {
    SetHistoryOutputValue("MAX_ADJ_TEMPERATURE", log10(adjheatSolver->GetResMax(0)));
  }
  if (heat) {
    if (nDim == 3)
      SetHistoryOutputValue("MAX_ADJ_ENTHALPY", log10(adjflowSolver->GetResMax(4)));
    else
      SetHistoryOutputValue("MAX_ADJ_ENTHALPY", log10(adjflowSolver->GetResMax(3)));
  }

  if (multiZone) {
    SetHistoryOutputValue("BGS_ADJ_PRESSURE", log10(adjflowSolver->GetResBGS(0)));
    SetHistoryOutputValue("BGS_ADJ_VELOCITY-X", log10(adjflowSolver->GetResBGS(1)));
    SetHistoryOutputValue("BGS_ADJ_VELOCITY-Y", log10(adjflowSolver->GetResBGS(2)));
    if (nDim == 3) {
      SetHistoryOutputValue("BGS_ADJ_VELOCITY-Z", log10(adjflowSolver->GetResBGS(3)));
    }
    if (weaklyCoupledHeat) {
      SetHistoryOutputValue("BGS_ADJ_TEMPERATURE", log10(adjheatSolver->GetResBGS(0)));
    }
    if (heat) {
      if (nDim == 3)
        SetHistoryOutputValue("BGS_ADJ_ENTHALPY", log10(adjflowSolver->GetResBGS(4)));
      else
        SetHistoryOutputValue("BGS_ADJ_ENTHALPY", log10(adjflowSolver->GetResBGS(3)));
    }

    if (config->AddRadiation()) {
      SetHistoryOutputValue("BGS_ADJ_RAD_ENERGY", log10(adjradSolver->GetResBGS(0)));
    }
  }

  SetHistoryOutputValue("SENS_GEO", adjflowSolver->GetTotalSensGeo());
  SetHistoryOutputValue("SENS_PRESS", adjflowSolver->GetTotalSensPress());
  SetHistoryOutputValue("SENS_TEMP", adjflowSolver->GetTotalSensTemp());
  SetHistoryOutputValue("SENS_VEL_IN", adjflowSolver->GetTotalSensModVel());
  SetHistoryOutputValue("SENS_PRESS_OUT", adjflowSolver->GetTotalSensBPress());

  SetHistoryOutputValue("LINSOL_ITER", adjflowSolver->GetIterLinSolver());
  SetHistoryOutputValue("LINSOL_RESIDUAL", log10(adjflowSolver->GetResLinSolver()));

  if (config->GetDeformMesh()) {
    SetHistoryOutputValue("DEFORM_ITER", meshSolver->system.GetIterations());
    SetHistoryOutputValue("DEFORM_RESIDUAL", log10(meshSolver->system.GetResidual()));
  }

  LoadHistoryDataAdjScalar(config, solver);

  ComputeSimpleCustomOutputs(config);
}

void CAdjFlowIncOutput::SetVolumeOutputFields(CConfig* config) {
  // Grid coordinates
  AddVolumeOutput("COORD-X", "x", "COORDINATES", "x-component of the coordinate vector");
  AddVolumeOutput("COORD-Y", "y", "COORDINATES", "y-component of the coordinate vector");
  if (nDim == 3) {
    AddVolumeOutput("COORD-Z", "z", "COORDINATES", "z-component of the coordinate vector");
  }
  /// BEGIN_GROUP: SOLUTION, DESCRIPTION: The SOLUTION variables of the adjoint solver.
  /// DESCRIPTION: Adjoint Pressure.
  AddVolumeOutput("ADJ_PRESSURE", "Adjoint_Pressure", "SOLUTION", "Adjoint pressure");
  /// DESCRIPTION: Adjoint Velocity x-component.
  AddVolumeOutput("ADJ_VELOCITY-X", "Adjoint_Velocity_x", "SOLUTION", "x-component of the adjoint velocity vector");
  /// DESCRIPTION: Adjoint Velocity y-component.
  AddVolumeOutput("ADJ_VELOCITY-Y", "Adjoint_Velocity_y", "SOLUTION", "y-component of the adjoint velocity vector");
  if (nDim == 3) {
    /// DESCRIPTION: Adjoint Velocity z-component.
    AddVolumeOutput("ADJ_VELOCITY-Z", "Adjoint_Velocity_z", "SOLUTION", "z-component of the adjoint velocity vector");
  }
  if (weaklyCoupledHeat) {
    /// DESCRIPTION: Adjoint Temperature.
    AddVolumeOutput("ADJ_TEMPERATURE", "Adjoint_Temperature", "SOLUTION", "Adjoint temperature");
  } else {
    /// DESCRIPTION: Adjoint Enthalpy.
    AddVolumeOutput("ADJ_ENTHALPY", "Adjoint_Enthalpy", "SOLUTION", "Adjoint_Enthalpy");
  }

  SetVolumeOutputFieldsAdjScalarSolution(config);

  if (config->AddRadiation()) {
    AddVolumeOutput("ADJ_P1_ENERGY", "Adjoint_Energy(P1)", "SOLUTION", "Adjoint radiative energy");
  }
  /// END_GROUP

  // Grid velocity
  if (config->GetDynamicGrid()) {
    AddVolumeOutput("GRID_VELOCITY-X", "Grid_Velocity_x", "GRID_VELOCITY", "x-component of the grid velocity vector");
    AddVolumeOutput("GRID_VELOCITY-Y", "Grid_Velocity_y", "GRID_VELOCITY", "y-component of the grid velocity vector");
    if (nDim == 3) {
      AddVolumeOutput("GRID_VELOCITY-Z", "Grid_Velocity_z", "GRID_VELOCITY", "z-component of the grid velocity vector");
    }
  }

  /// BEGIN_GROUP: RESIDUAL, DESCRIPTION: Residuals of the SOLUTION variables.
  /// DESCRIPTION: Residual of the adjoint Pressure.
  AddVolumeOutput("RES_ADJ_PRESSURE", "Residual_Adjoint_Pressure", "RESIDUAL", "Residual of the adjoint pressure");
  /// DESCRIPTION: Residual of the adjoint Velocity x-component.
  AddVolumeOutput("RES_ADJ_VELOCITY-X", "Residual_Adjoint_Velocity_x", "RESIDUAL",
                  "Residual of the adjoint x-velocity");
  /// DESCRIPTION: Residual of the adjoint Velocity y-component.
  AddVolumeOutput("RES_ADJ_VELOCITY-Y", "Residual_Adjoint_Velocity_y", "RESIDUAL",
                  "Residual of the adjoint y-velocity");
  if (nDim == 3) {
    /// DESCRIPTION: Residual of the adjoint Velocity z-component.
    AddVolumeOutput("RES_ADJ_VELOCITY-Z", "Residual_Adjoint_Velocity_z", "RESIDUAL",
                    "Residual of the adjoint z-velocity");
  }
  /// DESCRIPTION: Residual of the adjoint energy.
  if (weaklyCoupledHeat) {
    AddVolumeOutput("RES_ADJ_TEMPERATURE", "Residual_Adjoint_Heat", "RESIDUAL", "Residual of the adjoint temperature");
  } else {
    AddVolumeOutput("RES_ADJ_ENTHALPY", "Residual_Adjoint_Heat", "RESIDUAL", "Residual of the adjoint enthalpy");
  }

  SetVolumeOutputFieldsAdjScalarResidual(config);

  if (config->AddRadiation()) {
    AddVolumeOutput("RES_P1_ENERGY", "Residual_Adjoint_Energy_P1", "RESIDUAL", "Residual of adjoint radiative energy");
  }
  /// END_GROUP

  /// BEGIN_GROUP: SENSITIVITY, DESCRIPTION: Geometrical sensitivities of the current objective function.
  /// DESCRIPTION: Sensitivity x-component.
  AddVolumeOutput("SENSITIVITY-X", "Sensitivity_x", "SENSITIVITY", "x-component of the sensitivity vector");
  /// DESCRIPTION: Sensitivity y-component.
  AddVolumeOutput("SENSITIVITY-Y", "Sensitivity_y", "SENSITIVITY", "y-component of the sensitivity vector");
  if (nDim == 3) {
    /// DESCRIPTION: Sensitivity z-component.
    AddVolumeOutput("SENSITIVITY-Z", "Sensitivity_z", "SENSITIVITY", "z-component of the sensitivity vector");
  }
  /// DESCRIPTION: Sensitivity in normal direction.
  AddVolumeOutput("SENSITIVITY", "Surface_Sensitivity", "SENSITIVITY", "sensitivity in normal direction");
  /// END_GROUP
}

void CAdjFlowIncOutput::LoadVolumeData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint) {
  CVariable* nodeAdjFlow = solver[ADJFLOW_SOL]->GetNodes();
  CVariable* nodeAdjHeat = nullptr;
  CVariable* nodeAdjRad = nullptr;
  CPoint* nodeGeo = geometry->nodes;

  if (weaklyCoupledHeat) {
    nodeAdjHeat = solver[ADJHEAT_SOL]->GetNodes();
  }
  if (config->GetKindRadiationModel() != RadiationModel::NONE) {
    nodeAdjRad = solver[ADJRAD_SOL]->GetNodes();
  }

  SetVolumeOutputValue("COORD-X", iPoint, nodeGeo->GetCoord(iPoint, 0));
  SetVolumeOutputValue("COORD-Y", iPoint, nodeGeo->GetCoord(iPoint, 1));
  if (nDim == 3) {
    SetVolumeOutputValue("COORD-Z", iPoint, nodeGeo->GetCoord(iPoint, 2));
  }

  SetVolumeOutputValue("ADJ_PRESSURE", iPoint, nodeAdjFlow->GetSolution(iPoint, 0));
  SetVolumeOutputValue("ADJ_VELOCITY-X", iPoint, nodeAdjFlow->GetSolution(iPoint, 1));
  SetVolumeOutputValue("ADJ_VELOCITY-Y", iPoint, nodeAdjFlow->GetSolution(iPoint, 2));
  if (nDim == 3) {
    SetVolumeOutputValue("ADJ_VELOCITY-Z", iPoint, nodeAdjFlow->GetSolution(iPoint, 3));
  }

  if (weaklyCoupledHeat) {
    SetVolumeOutputValue("ADJ_TEMPERATURE", iPoint, nodeAdjHeat->GetSolution(iPoint, 0));
  } else {
    if (nDim == 3)
      SetVolumeOutputValue("ADJ_ENTHALPY", iPoint, nodeAdjFlow->GetSolution(iPoint, 4));
    else
      SetVolumeOutputValue("ADJ_ENTHALPY", iPoint, nodeAdjFlow->GetSolution(iPoint, 3));
  }

  // Radiation
  if (config->AddRadiation()) {
    SetVolumeOutputValue("ADJ_P1_ENERGY", iPoint, nodeAdjRad->GetSolution(iPoint, 0));
  }

  // Residuals
  SetVolumeOutputValue("RES_ADJ_PRESSURE", iPoint,
                       nodeAdjFlow->GetSolution(iPoint, 0) - nodeAdjFlow->GetSolutionOld(iPoint, 0));
  SetVolumeOutputValue("RES_ADJ_VELOCITY-X", iPoint,
                       nodeAdjFlow->GetSolution(iPoint, 1) - nodeAdjFlow->GetSolutionOld(iPoint, 1));
  SetVolumeOutputValue("RES_ADJ_VELOCITY-Y", iPoint,
                       nodeAdjFlow->GetSolution(iPoint, 2) - nodeAdjFlow->GetSolutionOld(iPoint, 2));
  if (nDim == 3) {
    SetVolumeOutputValue("RES_ADJ_VELOCITY-Z", iPoint,
                         nodeAdjFlow->GetSolution(iPoint, 3) - nodeAdjFlow->GetSolutionOld(iPoint, 3));
    if (heat)
      SetVolumeOutputValue("RES_ADJ_ENTHALPY", iPoint,
                           nodeAdjFlow->GetSolution(iPoint, 4) - nodeAdjFlow->GetSolutionOld(iPoint, 4));
  } else {
    if (heat)
      SetVolumeOutputValue("RES_ADJ_ENTHALPY", iPoint,
                           nodeAdjFlow->GetSolution(iPoint, 3) - nodeAdjFlow->GetSolutionOld(iPoint, 3));
  }

  if (config->AddRadiation()) {
    SetVolumeOutputValue("RES_P1_ENERGY", iPoint,
                         nodeAdjRad->GetSolution(iPoint, 0) - nodeAdjRad->GetSolutionOld(iPoint, 0));
  }

  SetVolumeOutputValue("SENSITIVITY-X", iPoint, nodeAdjFlow->GetSensitivity(iPoint, 0));
  SetVolumeOutputValue("SENSITIVITY-Y", iPoint, nodeAdjFlow->GetSensitivity(iPoint, 1));
  if (nDim == 3) {
    SetVolumeOutputValue("SENSITIVITY-Z", iPoint, nodeAdjFlow->GetSensitivity(iPoint, 2));
  }

  LoadVolumeDataAdjScalar(config, solver, iPoint);
}

void CAdjFlowIncOutput::LoadSurfaceData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint,
                                        unsigned short iMarker, unsigned long iVertex) {
  SetVolumeOutputValue("SENSITIVITY", iPoint, solver[ADJFLOW_SOL]->GetCSensitivity(iMarker, iVertex));
}

bool CAdjFlowIncOutput::SetInitResiduals(const CConfig* config) {
  return (config->GetTimeMarching() != TimeMarching::STEADY && (curInnerIter == 0)) ||
         (config->GetTimeMarching() == TimeMarching::STEADY && (curTimeIter < 2));
}
