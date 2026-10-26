/*!
 * \file CFlowCompOutput.cpp
 * \brief Main subroutines for compressible flow output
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

#include "../../include/output/CFlowCompOutput.hpp"

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

CFlowCompOutput::CFlowCompOutput(const CConfig* config, unsigned short nDim) : CFlowOutput(config, nDim, false) {
  turbModel = config->GetKindTurbModel();

  /*--- Set the default history fields if nothing is set in the config file ---*/

  if (nRequestedHistoryFields == 0) {
    RequestCommonHistory(config->GetTimeDomain());
    nRequestedHistoryFields = requestedHistoryFields.size();
  }
  if (nRequestedScreenFields == 0) {
    if (config->GetTimeDomain()) requestedScreenFields.emplace_back("TIME_ITER");
    if (multiZone) requestedScreenFields.emplace_back("OUTER_ITER");
    requestedScreenFields.emplace_back("INNER_ITER");
    requestedScreenFields.emplace_back("RMS_DENSITY");
    requestedScreenFields.emplace_back("RMS_MOMENTUM-X");
    requestedScreenFields.emplace_back("RMS_MOMENTUM-Y");
    requestedScreenFields.emplace_back("RMS_ENERGY");
    nRequestedScreenFields = requestedScreenFields.size();
  }
  if (nRequestedVolumeFields == 0) {
    requestedVolumeFields.emplace_back("COORDINATES");
    requestedVolumeFields.emplace_back("SOLUTION");
    requestedVolumeFields.emplace_back("PRIMITIVE");
    nRequestedVolumeFields = requestedVolumeFields.size();
  }

  if (gridMovement) {
    auto notFound = requestedVolumeFields.end();
    if (find(requestedVolumeFields.begin(), notFound, string("GRID_VELOCITY")) == notFound) {
      requestedVolumeFields.emplace_back("GRID_VELOCITY");
      nRequestedVolumeFields++;
    }
  }

  stringstream ss;
  ss << "Zone " << config->GetiZone() << " (Comp. Fluid)";
  multiZoneHeaderString = ss.str();

  /*--- Set the volume filename --- */

  volumeFilename = config->GetVolumeFileName();

  /*--- Set the surface filename --- */

  surfaceFilename = config->GetSurfCoeffFileName();

  /*--- Set the restart filename --- */

  restartFilename = config->GetRestartFileName();

  /*--- Set the default convergence field --- */

  if (convFields.empty()) convFields.emplace_back("RMS_DENSITY");

  if (config->GetFixedCLMode()) {
    if (std::find(convFields.begin(), convFields.end(), "LIFT") != convFields.end()) {
      if (rank == MASTER_NODE)
        cout << "  Fixed CL: Adding LIFT as Convergence Field to ensure convergence to target CL" << endl;
      convFields.emplace_back("LIFT");
      newFunc.resize(convFields.size());
      oldFunc.resize(convFields.size());
      cauchySerie.resize(convFields.size(), vector<su2double>(nCauchyElems, 0.0));
    }
  }
}

void CFlowCompOutput::SetHistoryOutputFields(CConfig* config) {
  /// BEGIN_GROUP: RMS_RES, DESCRIPTION: The root-mean-square residuals of the SOLUTION variables.
  /// DESCRIPTION: Root-mean square residual of the density.
  AddHistoryOutput("RMS_DENSITY", "rms[Rho]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the density.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the momentum x-component.
  AddHistoryOutput("RMS_MOMENTUM-X", "rms[RhoU]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the momentum x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the momentum y-component.
  AddHistoryOutput("RMS_MOMENTUM-Y", "rms[RhoV]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the momentum y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the momentum z-component.
  if (nDim == 3)
    AddHistoryOutput("RMS_MOMENTUM-Z", "rms[RhoW]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the momentum z-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the energy.
  AddHistoryOutput("RMS_ENERGY", "rms[RhoE]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the energy.", HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsScalarRMSRES(config);
  /// END_GROUP

  /// BEGIN_GROUP: MAX_RES, DESCRIPTION: The maximum residuals of the SOLUTION variables.
  /// DESCRIPTION: Maximum residual of the density.
  AddHistoryOutput("MAX_DENSITY", "max[Rho]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum square residual of the density.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the momentum x-component.
  AddHistoryOutput("MAX_MOMENTUM-X", "max[RhoU]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum square residual of the momentum x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the momentum y-component.
  AddHistoryOutput("MAX_MOMENTUM-Y", "max[RhoV]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum square residual of the momentum y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the momentum z-component.
  if (nDim == 3)
    AddHistoryOutput("MAX_MOMENTUM-Z", "max[RhoW]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the z-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the energy.
  AddHistoryOutput("MAX_ENERGY", "max[RhoE]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the energy.",
                   HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsScalarMAXRES(config);
  /// END_GROUP

  /// BEGIN_GROUP: BGS_RES, DESCRIPTION: The block Gauss Seidel residuals of the SOLUTION variables.
  /// DESCRIPTION: Maximum residual of the density.
  AddHistoryOutput("BGS_DENSITY", "bgs[Rho]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the density.",
                   HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the momentum x-component.
  AddHistoryOutput("BGS_MOMENTUM-X", "bgs[RhoU]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the momentum x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the momentum y-component.
  AddHistoryOutput("BGS_MOMENTUM-Y", "bgs[RhoV]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the momentum y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the momentum z-component.
  if (nDim == 3)
    AddHistoryOutput("BGS_MOMENTUM-Z", "bgs[RhoW]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the z-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the energy.
  AddHistoryOutput("BGS_ENERGY", "bgs[RhoE]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the energy.",
                   HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsScalarBGSRES(config);
  /// END_GROUP

  vector<string> markerMonitoring;
  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    markerMonitoring.push_back(config->GetMarkerMonitoringTagBound(iMarkerMonitoring));
  }

  if (config->GetAeroelasticSimulation()) {
    /// BEGIN_GROUP: AEROELASTIC, DESCRIPTION: Aeroelastic plunge, pitch
    /// DESCRIPTION: Aeroelastic plunge
    AddHistoryOutputPerSurface("PLUNGE", "plunge", ScreenOutputFormat::FIXED, "AEROELASTIC", markerMonitoring,
                               HistoryFieldType::COEFFICIENT);
    /// DESCRIPTION: Aeroelastic pitch
    AddHistoryOutputPerSurface("PITCH", "pitch", ScreenOutputFormat::FIXED, "AEROELASTIC", markerMonitoring,
                               HistoryFieldType::COEFFICIENT);
    /// END_GROUP
  }

  /// DESCRIPTION: Linear solver iterations
  AddHistoryOutput("LINSOL_ITER", "Linear_Solver_Iterations", ScreenOutputFormat::INTEGER, "LINSOL",
                   "Number of iterations of the linear solver.");
  AddHistoryOutput("LINSOL_RESIDUAL", "LinSolRes", ScreenOutputFormat::FIXED, "LINSOL",
                   "Residual of the linear solver.");
  AddHistoryOutputFieldsScalarLinsol(config);

  AddHistoryOutput("MIN_DELTA_TIME", "Min DT", ScreenOutputFormat::SCIENTIFIC, "CFL_NUMBER",
                   "Current minimum local time step");
  AddHistoryOutput("MAX_DELTA_TIME", "Max DT", ScreenOutputFormat::SCIENTIFIC, "CFL_NUMBER",
                   "Current maximum local time step");

  AddHistoryOutput("MIN_CFL", "Min CFL", ScreenOutputFormat::SCIENTIFIC, "CFL_NUMBER",
                   "Current minimum of the local CFL numbers");
  AddHistoryOutput("MAX_CFL", "Max CFL", ScreenOutputFormat::SCIENTIFIC, "CFL_NUMBER",
                   "Current maximum of the local CFL numbers");
  AddHistoryOutput("AVG_CFL", "Avg CFL", ScreenOutputFormat::SCIENTIFIC, "CFL_NUMBER",
                   "Current average of the local CFL numbers");

  /// BEGIN_GROUP: FIXED_CL, DESCRIPTION: Relevant outputs for the Fixed CL mode
  if (config->GetFixedCLMode()) {
    /// DESCRIPTION: Difference between current and target CL
    AddHistoryOutput("DELTA_CL", "Delta_CL", ScreenOutputFormat::SCIENTIFIC, "FIXED_CL",
                     "Difference between Target CL and current CL", HistoryFieldType::COEFFICIENT);
    /// DESCRIPTION: Angle of attack before the most recent update
    AddHistoryOutput("PREV_AOA", "Previous_AOA", ScreenOutputFormat::FIXED, "FIXED_CL",
                     "Angle of Attack at the previous iteration of the Fixed CL driver");
    /// DESCRIPTION: Last change in angle of attack by the Fixed CL driver
    AddHistoryOutput("CHANGE_IN_AOA", "Change_in_AOA", ScreenOutputFormat::SCIENTIFIC, "FIXED_CL",
                     "Last change in Angle of Attack by Fixed CL Driver", HistoryFieldType::RESIDUAL);
    /// DESCRIPTION: AOA control command by the CL Driver
    AddHistoryOutput("CL_DRIVER_COMMAND", "CL_Driver_Command", ScreenOutputFormat::SCIENTIFIC, "FIXED_CL",
                     "CL Driver's control command", HistoryFieldType::RESIDUAL);
  }
  /// END_GROUP

  if (config->GetDeformMesh()) {
    AddHistoryOutput("DEFORM_MIN_VOLUME", "MinVolume", ScreenOutputFormat::SCIENTIFIC, "DEFORM",
                     "Minimum volume in the mesh");
    AddHistoryOutput("DEFORM_MAX_VOLUME", "MaxVolume", ScreenOutputFormat::SCIENTIFIC, "DEFORM",
                     "Maximum volume in the mesh");
    AddHistoryOutput("DEFORM_ITER", "DeformIter", ScreenOutputFormat::INTEGER, "DEFORM",
                     "Linear solver iterations for the mesh deformation");
    AddHistoryOutput("DEFORM_RESIDUAL", "DeformRes", ScreenOutputFormat::FIXED, "DEFORM",
                     "Residual of the linear solver for the mesh deformation");
  }

  AddAnalyzeSurfaceOutput(config);

  AddAerodynamicCoefficients(config);

  if (config->GetViscous()) {
    AddHistoryOutput("BUFFET", "Buffet", ScreenOutputFormat::SCIENTIFIC, "AERO_COEFF", "Buffet sensor",
                     HistoryFieldType::COEFFICIENT);
  }

  AddHeatCoefficients(config);

  AddRotatingFrameCoefficients();

  AddCpInverseDesignOutput();

  AddNearfieldInverseDesignOutput();

  if (config->GetBoolTurbomachinery()) AddTurboOutput(config->GetnZone());
}

void CFlowCompOutput::SetVolumeOutputFields(CConfig* config) {
  // Grid coordinates
  AddCoordinates();

  // Solution variables
  AddVolumeOutput("DENSITY", "Density", "SOLUTION", "Density");
  AddVolumeOutput("MOMENTUM-X", "Momentum_x", "SOLUTION", "x-component of the momentum vector");
  AddVolumeOutput("MOMENTUM-Y", "Momentum_y", "SOLUTION", "y-component of the momentum vector");

  if (nDim == 3) AddVolumeOutput("MOMENTUM-Z", "Momentum_z", "SOLUTION", "z-component of the momentum vector");
  AddVolumeOutput("ENERGY", "Energy", "SOLUTION", "Energy");

  SetVolumeOutputFieldsScalarSolution(config);

  // Grid velocity
  if (gridMovement) {
    AddVolumeOutput("GRID_VELOCITY-X", "Grid_Velocity_x", "GRID_VELOCITY", "x-component of the grid velocity vector");
    AddVolumeOutput("GRID_VELOCITY-Y", "Grid_Velocity_y", "GRID_VELOCITY", "y-component of the grid velocity vector");
    if (nDim == 3)
      AddVolumeOutput("GRID_VELOCITY-Z", "Grid_Velocity_z", "GRID_VELOCITY", "z-component of the grid velocity vector");
  }

  // Primitive variables
  AddVolumeOutput("PRESSURE", "Pressure", "PRIMITIVE", "Pressure");
  AddVolumeOutput("TEMPERATURE", "Temperature", "PRIMITIVE", "Temperature");
  AddVolumeOutput("MACH", "Mach", "PRIMITIVE", "Mach number");
  AddVolumeOutput("PRESSURE_COEFF", "Pressure_Coefficient", "PRIMITIVE", "Pressure coefficient");
  AddVolumeOutput("VELOCITY-X", "Velocity_x", "PRIMITIVE", "x-component of the velocity vector");
  AddVolumeOutput("VELOCITY-Y", "Velocity_y", "PRIMITIVE", "y-component of the velocity vector");

  if (nDim == 3) AddVolumeOutput("VELOCITY-Z", "Velocity_z", "PRIMITIVE", "z-component of the velocity vector");

  // Datadriven fluid model
  if (config->GetKindFluidModel() == DATADRIVEN_FLUID) {
    AddVolumeOutput("EXTRAPOLATION", "Extrapolation", "PRIMITIVE", "Density, energy outside data range");
    AddVolumeOutput("FLUIDMODEL_NEWTONITER", "nIter_Newton", "PRIMITIVE",
                    "Number of iterations evaluated by the Newton solver");
    AddVolumeOutput("ENTROPY", "Entropy", "PRIMITIVE", "Fluid entropy value");
  }

  if (config->GetViscous()) {
    AddVolumeOutput("LAMINAR_VISCOSITY", "Laminar_Viscosity", "PRIMITIVE", "Laminar viscosity");

    AddVolumeOutput("SKIN_FRICTION-X", "Skin_Friction_Coefficient_x", "PRIMITIVE",
                    "x-component of the skin friction vector");
    AddVolumeOutput("SKIN_FRICTION-Y", "Skin_Friction_Coefficient_y", "PRIMITIVE",
                    "y-component of the skin friction vector");
    if (nDim == 3)
      AddVolumeOutput("SKIN_FRICTION-Z", "Skin_Friction_Coefficient_z", "PRIMITIVE",
                      "z-component of the skin friction vector");

    AddVolumeOutput("HEAT_FLUX", "Heat_Flux", "PRIMITIVE", "Heat-flux");
    AddVolumeOutput("Y_PLUS", "Y_Plus", "PRIMITIVE", "Non-dim. wall distance (Y-Plus)");
  }

  SetVolumeOutputFieldsScalarPrimitive(config);

  // Residuals
  AddVolumeOutput("RES_DENSITY", "Residual_Density", "RESIDUAL", "Residual of the density");
  AddVolumeOutput("RES_MOMENTUM-X", "Residual_Momentum_x", "RESIDUAL", "Residual of the x-momentum component");
  AddVolumeOutput("RES_MOMENTUM-Y", "Residual_Momentum_y", "RESIDUAL", "Residual of the y-momentum component");
  if (nDim == 3)
    AddVolumeOutput("RES_MOMENTUM-Z", "Residual_Momentum_z", "RESIDUAL", "Residual of the z-momentum component");
  AddVolumeOutput("RES_ENERGY", "Residual_Energy", "RESIDUAL", "Residual of the energy");

  SetVolumeOutputFieldsScalarResidual(config);

  if (config->GetKindSlopeLimitFlow() != LIMITER::NONE && config->GetKindSlopeLimitFlow() != LIMITER::VAN_ALBADA_EDGE) {
    AddVolumeOutput("LIMITER_TEMPERATURE", "Limiter_Temperature", "LIMITER", "Limiter value of the temperature");
    AddVolumeOutput("LIMITER_VELOCITY-X", "Limiter_Velocity_x", "LIMITER", "Limiter value of the x-velocity");
    AddVolumeOutput("LIMITER_VELOCITY-Y", "Limiter_Velocity_y", "LIMITER", "Limiter value of the y-velocity");
    if (nDim == 3) {
      AddVolumeOutput("LIMITER_VELOCITY-Z", "Limiter_Velocity_z", "LIMITER", "Limiter value of the z-velocity");
    }
    AddVolumeOutput("LIMITER_PRESSURE", "Limiter_Pressure", "LIMITER", "Limiter value of the pressure");
    AddVolumeOutput("LIMITER_DENSITY", "Limiter_Density", "LIMITER", "Limiter value of the density");
    AddVolumeOutput("LIMITER_ENTHALPY", "Limiter_Enthalpy", "LIMITER", "Limiter value of the enthalpy");
  }

  if (config->GetKindUpwindFlow() == UPWIND::MSW) {
    AddVolumeOutput("MSW_SENSOR", "MSW_Sensor", "LIMITER", "Value of sensor used to switch from SW to MSW");
  }

  SetVolumeOutputFieldsScalarLimiter(config);

  SetVolumeOutputFieldsScalarSource(config);

  SetVolumeOutputFieldsScalarLookup(config);

  SetVolumeOutputFieldsScalarMisc(config);

  // Roe Low Dissipation
  if (config->GetKindRoeLowDiss() != NO_ROELOWDISS) {
    AddVolumeOutput("ROE_DISSIPATION", "Roe_Dissipation", "ROE_DISSIPATION", "Value of the Roe dissipation");
  }

  AddCommonFVMOutputs(config);

  if (config->GetTimeDomain()) {
    SetTimeAveragedFields(config);
  }
}

void CFlowCompOutput::LoadVolumeData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint) {
  const auto* nodeFlow = solver[FLOW_SOL]->GetNodes();
  const CVariable* nodeTurb = nullptr;
  if (config->GetKindTurbModel() != TurbModel::NONE) nodeTurb = solver[TURB_SOL]->GetNodes();
  auto* nodeGeo = geometry->nodes;

  LoadCoordinates(nodeGeo->GetCoord(iPoint), iPoint);

  SetVolumeOutputValue("DENSITY", iPoint, nodeFlow->GetSolution(iPoint, 0));
  SetVolumeOutputValue("MOMENTUM-X", iPoint, nodeFlow->GetSolution(iPoint, 1));
  SetVolumeOutputValue("MOMENTUM-Y", iPoint, nodeFlow->GetSolution(iPoint, 2));
  if (nDim == 3) {
    SetVolumeOutputValue("MOMENTUM-Z", iPoint, nodeFlow->GetSolution(iPoint, 3));
    SetVolumeOutputValue("ENERGY", iPoint, nodeFlow->GetSolution(iPoint, 4));
  } else {
    SetVolumeOutputValue("ENERGY", iPoint, nodeFlow->GetSolution(iPoint, 3));
  }

  if (gridMovement) {
    SetVolumeOutputValue("GRID_VELOCITY-X", iPoint, nodeGeo->GetGridVel(iPoint)[0]);
    SetVolumeOutputValue("GRID_VELOCITY-Y", iPoint, nodeGeo->GetGridVel(iPoint)[1]);
    if (nDim == 3) SetVolumeOutputValue("GRID_VELOCITY-Z", iPoint, nodeGeo->GetGridVel(iPoint)[2]);
  }

  SetVolumeOutputValue("PRESSURE", iPoint, nodeFlow->GetPressure(iPoint));
  SetVolumeOutputValue("TEMPERATURE", iPoint, nodeFlow->GetTemperature(iPoint));
  SetVolumeOutputValue("MACH", iPoint, sqrt(nodeFlow->GetVelocity2(iPoint)) / nodeFlow->GetSoundSpeed(iPoint));

  const su2double factor = solver[FLOW_SOL]->GetReferenceDynamicPressure();
  SetVolumeOutputValue("PRESSURE_COEFF", iPoint,
                       (nodeFlow->GetPressure(iPoint) - solver[FLOW_SOL]->GetPressureInf()) / factor);
  SetVolumeOutputValue("VELOCITY-X", iPoint, nodeFlow->GetVelocity(iPoint, 0));
  SetVolumeOutputValue("VELOCITY-Y", iPoint, nodeFlow->GetVelocity(iPoint, 1));
  if (nDim == 3) {
    SetVolumeOutputValue("VELOCITY-Z", iPoint, nodeFlow->GetVelocity(iPoint, 2));
  }

  if (config->GetKindFluidModel() == DATADRIVEN_FLUID) {
    SetVolumeOutputValue("EXTRAPOLATION", iPoint, nodeFlow->GetDataExtrapolation(iPoint));
    SetVolumeOutputValue("FLUIDMODEL_NEWTONITER", iPoint, nodeFlow->GetNewtonSolverIterations(iPoint));
    SetVolumeOutputValue("ENTROPY", iPoint, nodeFlow->GetEntropy(iPoint));
  }

  if (config->GetKindSolver() == MainSolver::RANS || config->GetKindSolver() == MainSolver::NAVIER_STOKES) {
    SetVolumeOutputValue("LAMINAR_VISCOSITY", iPoint, nodeFlow->GetLaminarViscosity(iPoint));
  }

  SetVolumeOutputValue("RES_DENSITY", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 0));
  SetVolumeOutputValue("RES_MOMENTUM-X", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 1));
  SetVolumeOutputValue("RES_MOMENTUM-Y", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 2));
  if (nDim == 3) {
    SetVolumeOutputValue("RES_MOMENTUM-Z", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 3));
    SetVolumeOutputValue("RES_ENERGY", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 4));
  } else {
    SetVolumeOutputValue("RES_ENERGY", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 3));
  }

  if (config->GetKindSlopeLimitFlow() != LIMITER::NONE && config->GetKindSlopeLimitFlow() != LIMITER::VAN_ALBADA_EDGE) {
    SetVolumeOutputValue("LIMITER_TEMPERATURE", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 0));
    SetVolumeOutputValue("LIMITER_VELOCITY-X", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 1));
    SetVolumeOutputValue("LIMITER_VELOCITY-Y", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 2));
    if (nDim == 3) {
      SetVolumeOutputValue("LIMITER_VELOCITY-Z", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 3));
    }
    SetVolumeOutputValue("LIMITER_PRESSURE", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, nDim + 1));
    if (solver[FLOW_SOL]->GetnPrimVarGrad() > nDim + 2) {
      SetVolumeOutputValue("LIMITER_DENSITY", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, nDim + 2));
      SetVolumeOutputValue("LIMITER_ENTHALPY", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, nDim + 3));
    }
  }

  if (config->GetKindUpwindFlow() == UPWIND::MSW) {
    SetVolumeOutputValue("MSW_SENSOR", iPoint, nodeFlow->GetSensor(iPoint));
  }

  if (config->GetKindRoeLowDiss() != NO_ROELOWDISS) {
    SetVolumeOutputValue("ROE_DISSIPATION", iPoint, nodeFlow->GetRoeDissipation(iPoint));
  }

  LoadVolumeDataScalar(config, solver, geometry, iPoint);

  LoadCommonFVMOutputs(config, geometry, iPoint);

  if (config->GetTimeDomain()) {
    LoadTimeAveragedData(iPoint, nodeFlow, nodeTurb, config);
  }
}

void CFlowCompOutput::LoadHistoryData(CConfig* config, CGeometry* geometry, CSolver** solver) {
  CSolver* flowSolver = solver[FLOW_SOL];
  CSolver* meshSolver = solver[MESH_SOL];

  SetHistoryOutputValue("RMS_DENSITY", log10(flowSolver->GetResRMS(0)));
  SetHistoryOutputValue("RMS_MOMENTUM-X", log10(flowSolver->GetResRMS(1)));
  SetHistoryOutputValue("RMS_MOMENTUM-Y", log10(flowSolver->GetResRMS(2)));
  if (nDim == 2)
    SetHistoryOutputValue("RMS_ENERGY", log10(flowSolver->GetResRMS(3)));
  else {
    SetHistoryOutputValue("RMS_MOMENTUM-Z", log10(flowSolver->GetResRMS(3)));
    SetHistoryOutputValue("RMS_ENERGY", log10(flowSolver->GetResRMS(4)));
  }
  SetHistoryOutputValue("MAX_DENSITY", log10(flowSolver->GetResMax(0)));
  SetHistoryOutputValue("MAX_MOMENTUM-X", log10(flowSolver->GetResMax(1)));
  SetHistoryOutputValue("MAX_MOMENTUM-Y", log10(flowSolver->GetResMax(2)));
  if (nDim == 2)
    SetHistoryOutputValue("MAX_ENERGY", log10(flowSolver->GetResMax(3)));
  else {
    SetHistoryOutputValue("MAX_MOMENTUM-Z", log10(flowSolver->GetResMax(3)));
    SetHistoryOutputValue("MAX_ENERGY", log10(flowSolver->GetResMax(4)));
  }
  if (multiZone) {
    SetHistoryOutputValue("BGS_DENSITY", log10(flowSolver->GetResBGS(0)));
    SetHistoryOutputValue("BGS_MOMENTUM-X", log10(flowSolver->GetResBGS(1)));
    SetHistoryOutputValue("BGS_MOMENTUM-Y", log10(flowSolver->GetResBGS(2)));
    if (nDim == 2)
      SetHistoryOutputValue("BGS_ENERGY", log10(flowSolver->GetResBGS(3)));
    else {
      SetHistoryOutputValue("BGS_MOMENTUM-Z", log10(flowSolver->GetResBGS(3)));
      SetHistoryOutputValue("BGS_ENERGY", log10(flowSolver->GetResBGS(4)));
    }
  }

  SetHistoryOutputValue("MIN_DELTA_TIME", flowSolver->GetMinDeltaTime());
  SetHistoryOutputValue("MAX_DELTA_TIME", flowSolver->GetMaxDeltaTime());

  SetHistoryOutputValue("MIN_CFL", flowSolver->GetMinCFLLocal());
  SetHistoryOutputValue("MAX_CFL", flowSolver->GetMaxCFLLocal());
  SetHistoryOutputValue("AVG_CFL", flowSolver->GetAvgCFLLocal());

  SetHistoryOutputValue("LINSOL_ITER", flowSolver->GetIterLinSolver());
  SetHistoryOutputValue("LINSOL_RESIDUAL", log10(flowSolver->GetResLinSolver()));

  if (config->GetDeformMesh()) {
    SetHistoryOutputValue("DEFORM_MIN_VOLUME", meshSolver->GetMinimumVolume());
    SetHistoryOutputValue("DEFORM_MAX_VOLUME", meshSolver->GetMaximumVolume());
    SetHistoryOutputValue("DEFORM_ITER", meshSolver->GetIterLinSolver());
    SetHistoryOutputValue("DEFORM_RESIDUAL", log10(meshSolver->GetResLinSolver()));
  }

  if (config->GetFixedCLMode()) {
    SetHistoryOutputValue("DELTA_CL", fabs(flowSolver->GetTotalCL() - config->GetTargetCL()));
    SetHistoryOutputValue("PREV_AOA", flowSolver->GetPreviousAoA());
    SetHistoryOutputValue("CHANGE_IN_AOA", config->GetAoA() - flowSolver->GetPreviousAoA());
    SetHistoryOutputValue("CL_DRIVER_COMMAND", flowSolver->GetAoAInc());
  }

  LoadHistoryDataScalar(config, solver);

  /*--- Set the analyse surface history values --- */

  SetAnalyzeSurface(solver, geometry, config, false);

  /*--- Set aerodynamic coefficients --- */

  SetAerodynamicCoefficients(config, flowSolver);

  if (config->GetViscous()) {
    SetHistoryOutputValue("BUFFET", flowSolver->GetTotalBuffetMetric());
  }

  SetHeatCoefficients(config, flowSolver);

  /*--- Set rotating frame coefficients --- */

  SetRotatingFrameCoefficients(flowSolver);

  /*--- Set Cp diff fields ---*/

  SetCpInverseDesign(flowSolver, geometry, config);

  /*--- Set nearfield diff fields ---*/

  if (config->GetEquivArea()) SetNearfieldInverseDesign(flowSolver, geometry, config);

  /*--- Keep this as last, since it uses the history values that were set. ---*/

  SetCustomOutputs(solver, geometry, config);

  SetCustomAndComboObjectives(FLOW_SOL, config, solver);
}

bool CFlowCompOutput::SetInitResiduals(const CConfig* config) {
  return (config->GetTimeMarching() != TimeMarching::STEADY && (curInnerIter == 0)) ||
         (config->GetTimeMarching() == TimeMarching::STEADY && (curInnerIter < 2));
}

void CFlowCompOutput::SetAdditionalScreenOutput(const CConfig* config) {
  if (config->GetFixedCLMode()) {
    SetFixedCLScreenOutput(config);
  }
}

bool CFlowCompOutput::WriteHistoryFileOutput(const CConfig* config) {
  return !config->GetFiniteDifferenceMode() && COutput::WriteHistoryFileOutput(config);
}

void CFlowCompOutput::SetTurboPerformanceOutput(su2vector<std::shared_ptr<CTurboOutput>> turboBladePerfs,
                                                CConfig* config, unsigned long timeIter, unsigned long outerIter,
                                                unsigned long innerIter) {
  curTimeIter = timeIter;
  curAbsTimeIter = timeIter - config->GetRestartIter();
  curOuterIter = outerIter;
  curInnerIter = innerIter;
  stringstream turboInOutTable, turboPerfTable;

  /*-- Table for Turbomachinery Performance Values --*/
  PrintingToolbox::CTablePrinter turboInOut(&turboInOutTable);

  turboInOutTable << "-- Turbomachinery inlet and outlet property Summary:" << endl;
  turboInOut.AddColumn("Properties", 25);
  turboInOut.AddColumn("Inlet", 25);
  turboInOut.AddColumn("Outlet", 25);
  turboInOut.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
  turboInOut.PrintHeader();

  for (unsigned short iZone = 0; iZone <= config->GetnZone() - 1; iZone++) {
    auto nSpan = config->GetnSpanIZones(iZone);
    const auto& bladePerf = turboBladePerfs[iZone]->GetBladesPerformances().at(nSpan);

    turboInOut << " BLADE ROW INDEX " << iZone << "";
    turboInOut.PrintFooter();
    // TODO: Blade Wise Printing
    turboInOut << "Entropy " << bladePerf->GetInletState().GetEntropy() << bladePerf->GetOutletState().GetEntropy();
    turboInOut << "Total Enthalpy " << bladePerf->GetInletState().GetTotalEnthalpy()
               << bladePerf->GetOutletState().GetTotalEnthalpy();
    turboInOut << "Total Pressure " << bladePerf->GetInletState().GetTotalPressure()
               << bladePerf->GetOutletState().GetTotalPressure();
    turboInOut << "Pressure " << bladePerf->GetInletState().GetPressure() << bladePerf->GetOutletState().GetPressure();
    turboInOut << "Density " << bladePerf->GetInletState().GetDensity() << bladePerf->GetOutletState().GetDensity();
    turboInOut << "Normal Velocity " << bladePerf->GetInletState().GetVelocity()[0]
               << bladePerf->GetOutletState().GetVelocity()[0];
    turboInOut << "Tangential Velocity " << bladePerf->GetInletState().GetVelocity()[1]
               << bladePerf->GetOutletState().GetVelocity()[1];
    turboInOut << "Mass Flow " << bladePerf->GetInletState().GetMassFlow() << bladePerf->GetOutletState().GetMassFlow();
    turboInOut << "Mach " << bladePerf->GetInletState().GetMachValue() << bladePerf->GetOutletState().GetMachValue();
    turboInOut << "Abs Flow Angle " << bladePerf->GetInletState().GetAbsFlowAngle() * 180 / PI_NUMBER
               << bladePerf->GetOutletState().GetAbsFlowAngle() * 180 / PI_NUMBER;
    turboInOut << "Rel Flow Angle " << bladePerf->GetInletState().GetFlowAngle() * 180 / PI_NUMBER
               << bladePerf->GetOutletState().GetFlowAngle() * 180 / PI_NUMBER;
    turboInOut.PrintFooter();
  }
  cout << turboInOutTable.str();
}

void CFlowCompOutput::SetTurboMultiZonePerformanceOutput(
    std::shared_ptr<CTurbomachineryStagePerformance> turboStagePerf, su2vector<std::shared_ptr<CTurboOutput>> turboPerf,
    CConfig* config) {
  stringstream turboMZPerf;

  PrintingToolbox::CTablePrinter turboInOut(&turboMZPerf);

  /*--- Print header for the stage performance computation ---*/
  turboMZPerf << "-- Turbomachinery Stage Performance --" << endl;
  turboInOut.AddColumn("Index", 13);
  turboInOut.AddColumn(" Sgen    (%)", 13);
  turboInOut.AddColumn(" Work (J/kg)", 13);
  turboInOut.AddColumn(" Efi ts  (%)", 13);
  turboInOut.AddColumn(" Efi tt  (%)", 13);
  turboInOut.AddColumn(" PR ts   (-)", 13);
  turboInOut.AddColumn(" PR tt   (-)", 13);
  turboInOut.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
  turboInOut.PrintHeader();

  /*--- Print Machine Performance (In future also add if the performance is TURBINE or COMPRESSOR) ---*/
  turboInOut << "MACHINE" << turboStagePerf->GetNormEntropyGen() * 100 << turboStagePerf->GetEulerianWork()
             << turboStagePerf->GetTotalStaticEfficiency() * 100 << turboStagePerf->GetTotalTotalEfficiency() * 100
             << turboStagePerf->GetTotalStaticPressureRatio() << turboStagePerf->GetTotalTotalPressureRatio();
  turboInOut.PrintFooter();
  cout << turboMZPerf.str();
}

void CFlowCompOutput::LoadTurboHistoryData(std::shared_ptr<CTurbomachineryStagePerformance> turboStagePerf,
                                           su2vector<std::shared_ptr<CTurboOutput>> turboBladePerfs, CConfig* config) {
  for (unsigned short iZone = 0; iZone <= config->GetnZone() - 1; iZone++) {
    auto nSpan = config->GetnSpanIZones(iZone);
    const auto& bladePerf = turboBladePerfs[iZone]->GetBladesPerformances().at(nSpan);

    stringstream tag;
    tag << iZone + 1;

    SetHistoryOutputValue("EntropyIn_" + tag.str(), bladePerf->GetInletState().GetEntropy());
    SetHistoryOutputValue("EntropyOut_" + tag.str(), bladePerf->GetOutletState().GetEntropy());
    SetHistoryOutputValue("TotalEntahalpyIn_" + tag.str(), bladePerf->GetInletState().GetTotalEnthalpy());
    SetHistoryOutputValue("TotalEnthalpyOut_" + tag.str(), bladePerf->GetOutletState().GetTotalEnthalpy());
    SetHistoryOutputValue("TotalPressureIn_" + tag.str(), bladePerf->GetInletState().GetTotalPressure());
    SetHistoryOutputValue("TotalPressureOut_" + tag.str(), bladePerf->GetOutletState().GetTotalPressure());
    SetHistoryOutputValue("PressureIn_" + tag.str(), bladePerf->GetInletState().GetPressure());
    SetHistoryOutputValue("PressureOut_" + tag.str(), bladePerf->GetOutletState().GetPressure());
    SetHistoryOutputValue("TotalTemperatureIn_" + tag.str(), bladePerf->GetInletState().GetTotalTemperature());
    SetHistoryOutputValue("TotalTemperatureOut_" + tag.str(), bladePerf->GetOutletState().GetTotalTemperature());
    SetHistoryOutputValue("TemperatureIn_" + tag.str(), bladePerf->GetInletState().GetTemperature());
    SetHistoryOutputValue("TemperatureOut_" + tag.str(), bladePerf->GetOutletState().GetTemperature());
    SetHistoryOutputValue("DensityIn_" + tag.str(), bladePerf->GetInletState().GetDensity());
    SetHistoryOutputValue("DensityOut_" + tag.str(), bladePerf->GetOutletState().GetDensity());
    SetHistoryOutputValue("NormalVelocityIn_" + tag.str(), bladePerf->GetInletState().GetVelocity()[0]);
    SetHistoryOutputValue("NormalVelocityOut_" + tag.str(), bladePerf->GetOutletState().GetVelocity()[0]);
    SetHistoryOutputValue("TangentialVelocityIn_" + tag.str(), bladePerf->GetInletState().GetVelocity()[1]);
    SetHistoryOutputValue("TangentialVelocityOut_" + tag.str(), bladePerf->GetOutletState().GetVelocity()[1]);
    SetHistoryOutputValue("MassFlowIn_" + tag.str(), bladePerf->GetInletState().GetMassFlow());
    SetHistoryOutputValue("MassFlowOut_" + tag.str(), bladePerf->GetOutletState().GetMassFlow());
    SetHistoryOutputValue("MachIn_" + tag.str(), bladePerf->GetInletState().GetMachValue());
    SetHistoryOutputValue("MachOut_" + tag.str(), bladePerf->GetOutletState().GetMachValue());
    SetHistoryOutputValue("AbsFlowAngleIn_" + tag.str(),
                          bladePerf->GetInletState().GetAbsFlowAngle() * 180 / PI_NUMBER);
    SetHistoryOutputValue("AbsFlowAngleOut_" + tag.str(),
                          bladePerf->GetOutletState().GetAbsFlowAngle() * 180 / PI_NUMBER);
    SetHistoryOutputValue("RelFlowAngleIn_" + tag.str(), bladePerf->GetInletState().GetFlowAngle() * 180 / PI_NUMBER);
    SetHistoryOutputValue("RelFlowAngleOut_" + tag.str(), bladePerf->GetOutletState().GetFlowAngle() * 180 / PI_NUMBER);
    SetHistoryOutputValue("KineticEnergyLoss_" + tag.str(), bladePerf->GetKineticEnergyLoss());
    SetHistoryOutputValue("TotPressureLoss_" + tag.str(), bladePerf->GetTotalPressureLoss());
  }
  SetHistoryOutputValue("EntropyGeneration", turboStagePerf->GetNormEntropyGen() * 100);
  SetHistoryOutputValue("EulerianWork", turboStagePerf->GetEulerianWork());
  SetHistoryOutputValue("TotalStaticEfficiency", turboStagePerf->GetTotalStaticEfficiency() * 100);
  SetHistoryOutputValue("TotalTotalEfficiency", turboStagePerf->GetTotalTotalEfficiency() * 100);
  SetHistoryOutputValue("PressureRatioTS", turboStagePerf->GetTotalStaticPressureRatio());
  SetHistoryOutputValue("PressureRatioTT", turboStagePerf->GetTotalTotalPressureRatio());
  SetHistoryOutputValue("KineticEnergyLoss_Stage", turboStagePerf->GetKineticEnergyLoss());
  SetHistoryOutputValue("TotPressureLoss_Stage", turboStagePerf->GetTotalPressureLoss());
}

void CFlowCompOutput::WriteTurboSpanwisePerformance(su2vector<std::shared_ptr<CTurboOutput>> turboBladePerfs,
                                                    CGeometry* geometry, CConfig** config, unsigned short iZone) {
  string inMarkerTag, outMarkerTag, inMarkerTagMix;
  unsigned short nZone = config[iZone]->GetnZone();

  unsigned short iDim, iSpan;

  unsigned long iExtIter = config[iZone]->GetOuterIter();
  const su2double *spanWiseValuesIn, *spanWiseValuesOut;
  ofstream file;
  string spanwisePerformanceFilename;

  /*--- Start of write file turboperformance spanwise ---*/
  spanWiseValuesIn = geometry->GetSpanWiseValue(INFLOW);
  spanWiseValuesOut = geometry->GetSpanWiseValue(OUTFLOW);

  /*--- Writing Span wise inflow thermodynamic quantities. ---*/
  spanwisePerformanceFilename = "TURBOMACHINERY/inflow_spanwise_thermodynamic_values";
  if (nZone > 1) {
    spanwisePerformanceFilename.append("_" + std::to_string(iZone) + ".dat");
  } else {
    spanwisePerformanceFilename.append(".dat");
  }
  file.open(spanwisePerformanceFilename.data(), ios::out | ios::trunc);
  file.setf(ios::scientific);
  file.precision(12);

  file << "TITLE = \"Inflow Spanwise Thermodynamic Values. iOuterIter = " << iExtIter << " \"" << endl;
  file << "VARIABLES =" << endl;

  file.width(30);
  file << "\"SpanWise Value[m]\"";
  file.width(15);
  file << "\"iSpan\"";
  file.width(30);
  file << "\"Pressure[Pa]\"";
  file.width(30);
  file << "\"TotalPressure[Pa]\"";
  file.width(30);
  file << "\"Temperature[K]\"";
  file.width(30);
  file << "\"TotalTemperature[K]\"";
  file.width(30);
  file << "\"Enthalpy[J]\"";
  file.width(30);
  file << "\"TotalEnthalpy[J]\"";
  file.width(30);
  file << "\"Density[kg/m3]\"";
  file.width(30);
  file << "\"Entropy[J/K]\"";
  file << endl;

  for (iSpan = 0; iSpan < config[iZone]->GetnSpanWiseSections(); iSpan++) {
    const auto& bladePerf = turboBladePerfs[iZone]->GetBladesPerformances().at(iSpan);

    file.width(30);
    file << spanWiseValuesIn[iSpan];
    file.width(15);
    file << iSpan;
    file.width(30);
    file << bladePerf->GetInletState().GetPressure() * config[ZONE_0]->GetPressureRef();
    file.width(30);
    file << bladePerf->GetInletState().GetTotalPressure() * config[ZONE_0]->GetPressureRef();
    file.width(30);
    file << bladePerf->GetInletState().GetTemperature() * config[ZONE_0]->GetTemperatureRef();
    file.width(30);
    file << bladePerf->GetInletState().GetTotalTemperature() * config[ZONE_0]->GetTemperatureRef();
    file.width(30);
    file << bladePerf->GetInletState().GetEnthalpy() * config[ZONE_0]->GetEnergyRef();
    file.width(30);
    file << bladePerf->GetInletState().GetTotalEnthalpy() * config[ZONE_0]->GetEnergyRef();
    file.width(30);
    file << bladePerf->GetInletState().GetDensity() * config[ZONE_0]->GetDensityRef();
    file.width(30);
    file << bladePerf->GetInletState().GetEntropy() * config[ZONE_0]->GetEnergyRef() /
                config[ZONE_0]->GetTemperatureRef();
    file << endl;
  }

  file.close();

  /*--- Writing Span wise outflow thermodynamic quantities. ---*/
  spanwisePerformanceFilename = "TURBOMACHINERY/outflow_spanwise_thermodynamic_values";
  if (nZone > 1) {
    spanwisePerformanceFilename.append("_" + std::to_string(iZone) + ".dat");
  } else {
    spanwisePerformanceFilename.append(".dat");
  }
  file.open(spanwisePerformanceFilename.data(), ios::out | ios::trunc);
  file.setf(ios::scientific);
  file.precision(12);

  file << "TITLE = \"Outflow Span-wise Thermodynamic Values. iOuterIter = " << iExtIter << " \"" << endl;
  file << "VARIABLES =" << endl;

  file.width(30);
  file << "\"SpanWise Value[m]\"";
  file.width(15);
  file << "\"iSpan\"";
  file.width(30);
  file << "\"Pressure[Pa]\"";
  file.width(30);
  file << "\"TotalPressure[Pa]\"";
  file.width(30);
  file << "\"Temperature[K]\"";
  file.width(30);
  file << "\"TotalTemperature[K]\"";
  file.width(30);
  file << "\"Enthalpy[J]\"";
  file.width(30);
  file << "\"TotalEnthalpy[J]\"";
  file.width(30);
  file << "\"Density[kg/m3]\"";
  file.width(30);
  file << "\"Entropy[J/K]\"";
  file << endl;

  for (iSpan = 0; iSpan < config[iZone]->GetnSpanWiseSections(); iSpan++) {
    const auto& bladePerf = turboBladePerfs[iZone]->GetBladesPerformances().at(iSpan);

    file.width(30);
    file << spanWiseValuesOut[iSpan];
    file.width(15);
    file << iSpan;
    file.width(30);
    file << bladePerf->GetOutletState().GetPressure() * config[ZONE_0]->GetPressureRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetTotalPressure() * config[ZONE_0]->GetPressureRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetTemperature() * config[ZONE_0]->GetTemperatureRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetTotalTemperature() * config[ZONE_0]->GetTemperatureRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetEnthalpy() * config[ZONE_0]->GetEnergyRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetTotalEnthalpy() * config[ZONE_0]->GetEnergyRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetDensity() * config[ZONE_0]->GetDensityRef();
    file.width(30);
    file << bladePerf->GetOutletState().GetEntropy() * config[ZONE_0]->GetEnergyRef() /
                config[ZONE_0]->GetTemperatureRef();
    file << endl;
  }

  file.close();

  /*--- Writing Span wise inflow kinematic quantities. ---*/
  spanwisePerformanceFilename = "TURBOMACHINERY/inflow_spanwise_kinematic_values";
  if (nZone > 1) {
    spanwisePerformanceFilename.append("_" + std::to_string(iZone) + ".dat");
  } else {
    spanwisePerformanceFilename.append(".dat");
  }
  file.open(spanwisePerformanceFilename.data(), ios::out | ios::trunc);
  file.setf(ios::scientific);
  file.precision(12);

  file << "TITLE = \"Inflow Span-wise Kinematic Values. iOuterIter = " << iExtIter << " \"" << endl;
  file << "VARIABLES =" << endl;

  file.width(30);
  file << "\"SpanWise Value[m]\"";
  file.width(15);
  file << "\"iSpan\"";
  file.width(30);
  file << "\"Normal Mach[-]\"";
  file.width(30);
  file << "\"Tangential Mach[-]\"";
  if (geometry->GetnDim() == 3) {
    file.width(30);
    file << "\"3rd Component Mach[-]\"";
  };
  file.width(30);
  file << "\"Mach Module[-]\"";
  file.width(30);
  file << "\"Normal Velocity[m/s]\"";
  file.width(30);
  file << "\"Tangential Velocity[m/s]\"";
  if (geometry->GetnDim() == 3) {
    file.width(30);
    file << "\"3rd Component Velocity[m/s]\"";
  };
  file.width(30);
  file << "\"Velocity Module[m/s]\"";
  file.width(30);
  file << "\"Absolute Flow Angle[deg]\"";
  file.width(30);
  file << "\"Relative Flow Angle[deg]\"";
  file << endl;

  for (iSpan = 0; iSpan < config[iZone]->GetnSpanWiseSections(); iSpan++) {
    const auto& bladePerf = turboBladePerfs[iZone]->GetBladesPerformances().at(iSpan);

    file.width(30);
    file << spanWiseValuesIn[iSpan];
    file.width(15);
    file << iSpan;
    for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
      file.width(30);
      file << bladePerf->GetInletState().GetMach()[iDim];
    }
    file.width(30);
    file << bladePerf->GetInletState().GetMachValue();
    for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
      file.width(30);
      file << bladePerf->GetInletState().GetVelocity()[iDim] * config[ZONE_0]->GetVelocityRef();
    }
    file.width(30);
    file << bladePerf->GetInletState().GetVelocityValue() * config[ZONE_0]->GetVelocityRef();
    // This captures NaNs
    if (std::isnan(bladePerf->GetInletState().GetAbsFlowAngle())) {
      file.width(30);
      file << "0.0000";
    } else {
      file.width(30);
      file << bladePerf->GetInletState().GetAbsFlowAngle() * 180.0 / PI_NUMBER;
    }
    if (std::isnan(bladePerf->GetInletState().GetFlowAngle())) {
      file.width(30);
      file << "0.0000";
    } else {
      file.width(30);
      file << bladePerf->GetInletState().GetFlowAngle() * 180.0 / PI_NUMBER;
    }
    file << endl;
  }

  file.close();

  /*--- Writing Span wise outflow thermodynamic quantities. ---*/
  spanwisePerformanceFilename = "TURBOMACHINERY/outflow_spanwise_kinematic_values";
  if (nZone > 1) {
    spanwisePerformanceFilename.append("_" + std::to_string(iZone) + ".dat");
  } else {
    spanwisePerformanceFilename.append(".dat");
  }
  file.open(spanwisePerformanceFilename.data(), ios::out | ios::trunc);
  file.setf(ios::scientific);
  file.precision(12);

  file << "TITLE = \"Outflow Span-wise Kinematic Values. iOuterIter = " << iExtIter << " \"" << endl;
  file << "VARIABLES =" << endl;

  file.width(30);
  file << "\"SpanWise Value[m]\"";
  file.width(15);
  file << "\"iSpan\"";
  file.width(30);
  file << "\"Normal Mach[-]\"";
  file.width(30);
  file << "\"Tangential Mach[-]\"";
  if (geometry->GetnDim() == 3) {
    file.width(30);
    file << "\"3rd Component Mach[-]\"";
  };
  file.width(30);
  file << "\"Mach Module[-]\"";
  file.width(30);
  file << "\"Normal Velocity[m/s]\"";
  file.width(30);
  file << "\"Tangential Velocity[m/s]\"";
  if (geometry->GetnDim() == 3) {
    file.width(30);
    file << "\"3rd Component Velocity[m/s]\"";
  };
  file.width(30);
  file << "\"Velocity Module[m/s]\"";
  file.width(30);
  file << "\"Absolute Flow Angle[deg]\"";
  file.width(30);
  file << "\"Relative Flow Angle[deg]\"";
  file << endl;

  for (iSpan = 0; iSpan < config[iZone]->GetnSpanWiseSections(); iSpan++) {
    const auto& bladePerf = turboBladePerfs[iZone]->GetBladesPerformances().at(iSpan);

    file.width(30);
    file << spanWiseValuesOut[iSpan];
    file.width(15);
    file << iSpan;
    for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
      file.width(30);
      file << bladePerf->GetOutletState().GetMach()[iDim];
    }
    file.width(30);
    file << bladePerf->GetInletState().GetMachValue();
    for (iDim = 0; iDim < geometry->GetnDim(); iDim++) {
      file.width(30);
      file << bladePerf->GetOutletState().GetVelocity()[iDim] * config[ZONE_0]->GetVelocityRef();
    }
    file.width(30);
    file << bladePerf->GetInletState().GetVelocityValue() * config[ZONE_0]->GetVelocityRef();
    if (std::isnan(bladePerf->GetInletState().GetAbsFlowAngle())) {
      file.width(30);
      file << "0.0000";
    } else {
      file.width(30);
      file << bladePerf->GetOutletState().GetAbsFlowAngle() * 180.0 / PI_NUMBER;
    }
    if (std::isnan(bladePerf->GetInletState().GetAbsFlowAngle())) {
      file.width(30);
      file << "0.0000";
    } else {
      file.width(30);
      file << bladePerf->GetOutletState().GetFlowAngle() * 180.0 / PI_NUMBER;
    }
    file << endl;
  }

  file.close();
}
