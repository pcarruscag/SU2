/*!
 * \file CFlowIncOutput.cpp
 * \brief Main subroutines for incompressible flow output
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

#include "../../include/output/CFlowIncOutput.hpp"

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

CFlowIncOutput::CFlowIncOutput(CConfig* config, unsigned short nDim) : CFlowOutput(config, nDim, false) {
  turbModel = config->GetKindTurbModel();

  heat = config->GetEnergyEquation();

  weaklyCoupledHeat = config->GetWeaklyCoupledHeat();
  flamelet = (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET);

  pressureBased = (config->GetKindIncompSystem() == IncompSystem::PRESSURE_BASED);

  streamwisePeriodic = (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE);
  streamwisePeriodicTemperature = config->GetStreamwisePeriodicTemperature();

  /*--- Set the default history fields if nothing is set in the config file ---*/

  if (nRequestedHistoryFields == 0) {
    RequestCommonHistory(config->GetTimeDomain());
    nRequestedHistoryFields = requestedHistoryFields.size();
  }

  if (nRequestedScreenFields == 0) {
    if (multiZone) requestedScreenFields.emplace_back("OUTER_ITER");
    requestedScreenFields.emplace_back("INNER_ITER");
    requestedScreenFields.emplace_back("RMS_PRESSURE");
    requestedScreenFields.emplace_back("RMS_VELOCITY-X");
    requestedScreenFields.emplace_back("RMS_VELOCITY-Y");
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
  ss << "Zone " << config->GetiZone() << " (Incomp. Fluid)";
  multiZoneHeaderString = ss.str();

  /*--- Set the volume filename --- */

  volumeFilename = config->GetVolumeFileName();

  /*--- Set the surface filename --- */

  surfaceFilename = config->GetSurfCoeffFileName();

  /*--- Set the restart filename --- */

  restartFilename = config->GetRestartFileName();

  /*--- Set the default convergence field --- */
  /*--- The default field for the pressure-based solver is velocity, as the pressure is only
  solved as a correction and it is thus possible to run the pb solver without corrections. to
  ensure the default residual is always defined we use velocity instead ---*/

  if (convFields.empty()) {
    if (pressureBased)
      convFields.emplace_back("RMS_VELOCITY-X");
    else
      convFields.emplace_back("RMS_PRESSURE");
  }
}

void CFlowIncOutput::SetHistoryOutputFields(CConfig* config) {
  /// BEGIN_GROUP: RMS_RES, DESCRIPTION: The root-mean-square residuals of the SOLUTION variables.
  /// DESCRIPTION: Root-mean square residual of the pressure.
  AddHistoryOutput("RMS_PRESSURE", "rms[P]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the pressure.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the velocity x-component.
  AddHistoryOutput("RMS_VELOCITY-X", "rms[U]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the velocity x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the velocity y-component.
  AddHistoryOutput("RMS_VELOCITY-Y", "rms[V]", ScreenOutputFormat::FIXED, "RMS_RES",
                   "Root-mean square residual of the velocity y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the velocity z-component.
  if (nDim == 3)
    AddHistoryOutput("RMS_VELOCITY-Z", "rms[W]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the velocity z-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the temperature.
  if (weaklyCoupledHeat)
    AddHistoryOutput("RMS_TEMPERATURE", "rms[T]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the temperature.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Root-mean square residual of the enthalpy.
  if (heat)
    AddHistoryOutput("RMS_ENTHALPY", "rms[h]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the enthalpy.", HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsScalarRMSRES(config);

  /// DESCRIPTION: Root-mean square residual of the radiative energy (P1 model).
  if (config->AddRadiation())
    AddHistoryOutput("RMS_RAD_ENERGY", "rms[E_Rad]", ScreenOutputFormat::FIXED, "RMS_RES",
                     "Root-mean square residual of the radiative energy.", HistoryFieldType::RESIDUAL);
  /// END_GROUP

  /// BEGIN_GROUP: MAX_RES, DESCRIPTION: The maximum residuals of the SOLUTION variables.
  /// DESCRIPTION: Maximum residual of the pressure.
  AddHistoryOutput("MAX_PRESSURE", "max[P]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the pressure.",
                   HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the velocity x-component.
  AddHistoryOutput("MAX_VELOCITY-X", "max[U]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the velocity x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the velocity y-component.
  AddHistoryOutput("MAX_VELOCITY-Y", "max[V]", ScreenOutputFormat::FIXED, "MAX_RES",
                   "Maximum residual of the velocity y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the velocity z-component.
  if (nDim == 3)
    AddHistoryOutput("MAX_VELOCITY-Z", "max[W]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the velocity z-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the temperature.
  if (weaklyCoupledHeat)
    AddHistoryOutput("MAX_TEMPERATURE", "max[T]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Root-mean square residual of the temperature.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the enthalpy.
  if (heat) {
    AddHistoryOutput("MAX_ENTHALPY", "max[h]", ScreenOutputFormat::FIXED, "MAX_RES",
                     "Maximum residual of the enthalpy.", HistoryFieldType::RESIDUAL);
  }

  AddHistoryOutputFieldsScalarMAXRES(config);
  /// END_GROUP

  /// BEGIN_GROUP: BGS_RES, DESCRIPTION: The block-gauss seidel residuals of the SOLUTION variables.
  /// DESCRIPTION: Maximum residual of the pressure.
  AddHistoryOutput("BGS_PRESSURE", "bgs[P]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the pressure.",
                   HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the velocity x-component.
  AddHistoryOutput("BGS_VELOCITY-X", "bgs[U]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the velocity x-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the velocity y-component.
  AddHistoryOutput("BGS_VELOCITY-Y", "bgs[V]", ScreenOutputFormat::FIXED, "BGS_RES",
                   "BGS residual of the velocity y-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the velocity z-component.
  if (nDim == 3)
    AddHistoryOutput("BGS_VELOCITY-Z", "bgs[W]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the velocity z-component.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the temperature.
  if (weaklyCoupledHeat)
    AddHistoryOutput("BGS_TEMPERATURE", "bgs[T]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the temperature.", HistoryFieldType::RESIDUAL);
  /// DESCRIPTION: Maximum residual of the Enthalpy.
  if (heat)
    AddHistoryOutput("BGS_ENTHALPY", "bgs[h]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the enthalpy.",
                     HistoryFieldType::RESIDUAL);

  AddHistoryOutputFieldsScalarBGSRES(config);

  /// DESCRIPTION: Multizone residual of the radiative energy (P1 model).
  if (config->AddRadiation())
    AddHistoryOutput("BGS_RAD_ENERGY", "bgs[E_Rad]", ScreenOutputFormat::FIXED, "BGS_RES",
                     "BGS residual of the radiative energy.", HistoryFieldType::RESIDUAL);
  /// END_GROUP

  /// DESCRIPTION: Angle of attack
  AddHistoryOutput("AOA", "AoA", ScreenOutputFormat::SCIENTIFIC, "AOA", "Angle of attack");
  /// DESCRIPTION: Linear solver iterations
  AddHistoryOutput("LINSOL_ITER", "LinSolIter", ScreenOutputFormat::INTEGER, "LINSOL",
                   "Number of iterations of the linear solver.");
  AddHistoryOutput("LINSOL_RESIDUAL", "LinSolRes", ScreenOutputFormat::FIXED, "LINSOL",
                   "Residual of the linear solver.");
  if (pressureBased) {
    AddHistoryOutput("LINSOL_POISSON_ITER", "PoissonSolIter", ScreenOutputFormat::INTEGER, "LINSOL",
                     "Number of iterations of the poisson solver.");
    AddHistoryOutput("LINSOL_POISSON_RESIDUAL", "PoissonSolRes", ScreenOutputFormat::FIXED, "LINSOL",
                     "Residual of the poisson solver.");
  }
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

  if (streamwisePeriodic) {
    AddHistoryOutput("STREAMWISE_MASSFLOW", "SWMassflow", ScreenOutputFormat::FIXED, "STREAMWISE_PERIODIC",
                     "Massflow in streamwise periodic flow");
    AddHistoryOutput("STREAMWISE_DP", "SWDeltaP", ScreenOutputFormat::FIXED, "STREAMWISE_PERIODIC",
                     "Pressure drop in streamwise periodic flow");
    AddHistoryOutput("STREAMWISE_HEAT", "SWHeat", ScreenOutputFormat::FIXED, "STREAMWISE_PERIODIC",
                     "Integrated heat for streamwise periodic flow");
  }

  AddAnalyzeSurfaceOutput(config);

  AddAerodynamicCoefficients(config);

  if (heat || weaklyCoupledHeat) {
    AddHeatCoefficients(config);
    AddHistoryOutput("AVG_TEMPERATURE", "Temp", ScreenOutputFormat::SCIENTIFIC, "HEAT",
                     "Average temperature on all surfaces set with MARKER_MONITORING.", HistoryFieldType::COEFFICIENT);
  }

  AddRotatingFrameCoefficients();
}

void CFlowIncOutput::LoadHistoryData(CConfig* config, CGeometry* geometry, CSolver** solver) {
  CSolver* flowSolver = solver[FLOW_SOL];
  CSolver* heatSolver = solver[HEAT_SOL];
  CSolver* radSolver = solver[RAD_SOL];
  CSolver* meshSolver = solver[MESH_SOL];
  CSolver* poissonSolver = solver[POISSON_SOL];

  if (pressureBased) {
    SetHistoryOutputValue("RMS_PRESSURE", log10(poissonSolver->GetResRMS(0)));
  } else {
    SetHistoryOutputValue("RMS_PRESSURE", log10(flowSolver->GetResRMS(0)));
  }
  SetHistoryOutputValue("RMS_VELOCITY-X", log10(flowSolver->GetResRMS(1)));
  SetHistoryOutputValue("RMS_VELOCITY-Y", log10(flowSolver->GetResRMS(2)));
  if (nDim == 3) SetHistoryOutputValue("RMS_VELOCITY-Z", log10(flowSolver->GetResRMS(3)));

  if (config->AddRadiation()) SetHistoryOutputValue("RMS_RAD_ENERGY", log10(radSolver->GetResRMS(0)));

  if (pressureBased) {
    SetHistoryOutputValue("MAX_PRESSURE", log10(poissonSolver->GetResMax(0)));
  } else {
    SetHistoryOutputValue("MAX_PRESSURE", log10(flowSolver->GetResMax(0)));
  }
  SetHistoryOutputValue("MAX_VELOCITY-X", log10(flowSolver->GetResMax(1)));
  SetHistoryOutputValue("MAX_VELOCITY-Y", log10(flowSolver->GetResMax(2)));
  if (nDim == 3) SetHistoryOutputValue("MAX_VELOCITY-Z", log10(flowSolver->GetResMax(3)));

  if (multiZone) {
    SetHistoryOutputValue("BGS_PRESSURE", log10(flowSolver->GetResBGS(0)));
    SetHistoryOutputValue("BGS_VELOCITY-X", log10(flowSolver->GetResBGS(1)));
    SetHistoryOutputValue("BGS_VELOCITY-Y", log10(flowSolver->GetResBGS(2)));
    if (nDim == 3) SetHistoryOutputValue("BGS_VELOCITY-Z", log10(flowSolver->GetResBGS(3)));
    if (config->AddRadiation()) SetHistoryOutputValue("BGS_RAD_ENERGY", log10(radSolver->GetResBGS(0)));
  }

  if (weaklyCoupledHeat) {
    SetHeatCoefficients(config, heatSolver);
    SetHistoryOutputValue("AVG_TEMPERATURE", heatSolver->GetTotalAvgTemperature());
    SetHistoryOutputValue("RMS_TEMPERATURE", log10(heatSolver->GetResRMS(0)));
    SetHistoryOutputValue("MAX_TEMPERATURE", log10(heatSolver->GetResMax(0)));
    if (multiZone) SetHistoryOutputValue("BGS_TEMPERATURE", log10(heatSolver->GetResBGS(0)));
  }
  if (heat) {
    SetHeatCoefficients(config, flowSolver);
    SetHistoryOutputValue("AVG_TEMPERATURE", flowSolver->GetTotalAvgTemperature());
    SetHistoryOutputValue("RMS_ENTHALPY", log10(flowSolver->GetResRMS(nDim + 1)));
    SetHistoryOutputValue("MAX_ENTHALPY", log10(flowSolver->GetResMax(nDim + 1)));
    if (multiZone) {
      SetHistoryOutputValue("BGS_ENTHALPY", log10(flowSolver->GetResBGS(nDim + 1)));
    }
  }

  SetHistoryOutputValue("LINSOL_ITER", flowSolver->GetIterLinSolver());
  SetHistoryOutputValue("LINSOL_RESIDUAL", log10(flowSolver->GetResLinSolver()));
  if (pressureBased) {
    SetHistoryOutputValue("LINSOL_POISSON_ITER", poissonSolver->GetIterLinSolver());
    SetHistoryOutputValue("LINSOL_POISSON_RESIDUAL", log10(poissonSolver->GetResLinSolver()));
  }

  if (config->GetDeformMesh()) {
    SetHistoryOutputValue("DEFORM_MIN_VOLUME", meshSolver->GetMinimumVolume());
    SetHistoryOutputValue("DEFORM_MAX_VOLUME", meshSolver->GetMaximumVolume());
    SetHistoryOutputValue("DEFORM_ITER", meshSolver->GetIterLinSolver());
    SetHistoryOutputValue("DEFORM_RESIDUAL", log10(meshSolver->GetResLinSolver()));
  }

  SetHistoryOutputValue("MIN_DELTA_TIME", flowSolver->GetMinDeltaTime());
  SetHistoryOutputValue("MAX_DELTA_TIME", flowSolver->GetMaxDeltaTime());

  SetHistoryOutputValue("MIN_CFL", flowSolver->GetMinCFLLocal());
  SetHistoryOutputValue("MAX_CFL", flowSolver->GetMaxCFLLocal());
  SetHistoryOutputValue("AVG_CFL", flowSolver->GetAvgCFLLocal());

  LoadHistoryDataScalar(config, solver);

  if (streamwisePeriodic) {
    SetHistoryOutputValue("STREAMWISE_MASSFLOW", flowSolver->GetStreamwisePeriodicValues().streamwisePeriodicMassFlow);
    SetHistoryOutputValue("STREAMWISE_DP", flowSolver->GetStreamwisePeriodicValues().streamwisePeriodicPressureDrop);
    SetHistoryOutputValue("STREAMWISE_HEAT",
                          flowSolver->GetStreamwisePeriodicValues().streamwisePeriodicIntegratedHeatFlow);
  }

  /*--- Set the analyse surface history values --- */

  SetAnalyzeSurface(solver, geometry, config, false);

  /*--- Set aeroydnamic coefficients --- */

  SetAerodynamicCoefficients(config, flowSolver);

  /*--- Set rotating frame coefficients --- */

  SetRotatingFrameCoefficients(flowSolver);

  /*--- Keep this as last, since it uses the history values that were set. ---*/

  SetCustomOutputs(solver, geometry, config);

  SetCustomAndComboObjectives(FLOW_SOL, config, solver);
}

void CFlowIncOutput::SetVolumeOutputFields(CConfig* config) {
  // Grid coordinates
  AddCoordinates();

  // SOLUTION variables
  AddVolumeOutput("PRESSURE", "Pressure", "SOLUTION", "Pressure");
  AddVolumeOutput("VELOCITY-X", "Velocity_x", "SOLUTION", "x-component of the velocity vector");
  AddVolumeOutput("VELOCITY-Y", "Velocity_y", "SOLUTION", "y-component of the velocity vector");
  if (nDim == 3) AddVolumeOutput("VELOCITY-Z", "Velocity_z", "SOLUTION", "z-component of the velocity vector");
  if (weaklyCoupledHeat) AddVolumeOutput("TEMPERATURE", "Temperature", "SOLUTION", "Temperature");
  if (heat) AddVolumeOutput("ENTHALPY", "Enthalpy", "SOLUTION", "Enthalpy");

  SetVolumeOutputFieldsScalarSolution(config);

  // Radiation variables
  if (config->AddRadiation()) AddVolumeOutput("P1-RAD", "Radiative_Energy(P1)", "SOLUTION", "Radiative Energy");

  // Grid velocity
  if (gridMovement) {
    AddVolumeOutput("GRID_VELOCITY-X", "Grid_Velocity_x", "GRID_VELOCITY", "x-component of the grid velocity vector");
    AddVolumeOutput("GRID_VELOCITY-Y", "Grid_Velocity_y", "GRID_VELOCITY", "y-component of the grid velocity vector");
    if (nDim == 3)
      AddVolumeOutput("GRID_VELOCITY-Z", "Grid_Velocity_z", "GRID_VELOCITY", "z-component of the grid velocity vector");
  }

  // Primitive variables
  AddVolumeOutput("PRESSURE_COEFF", "Pressure_Coefficient", "PRIMITIVE", "Pressure coefficient");
  AddVolumeOutput("DENSITY", "Density", "PRIMITIVE", "Density");

  if (config->GetKindSolver() == MainSolver::INC_RANS || config->GetKindSolver() == MainSolver::INC_NAVIER_STOKES) {
    AddVolumeOutput("LAMINAR_VISCOSITY", "Laminar_Viscosity", "PRIMITIVE", "Laminar viscosity");
    AddVolumeOutput("HEAT_CAPACITY", "Heat_Capacity", "PRIMITIVE", "Heat capacity");
    AddVolumeOutput("THERMAL_CONDUCTIVITY", "Thermal_Conductivity", "PRIMITIVE", "Thermal conductivity");
    if (!weaklyCoupledHeat) AddVolumeOutput("TEMPERATURE", "Temperature", "PRIMITIVE", "Temperature");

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

  if (config->GetSAParsedOptions().bc) {
    AddVolumeOutput("INTERMITTENCY", "gamma_BC", "INTERMITTENCY", "Intermittency");
  }

  // Residuals
  AddVolumeOutput("RES_PRESSURE", "Residual_Pressure", "RESIDUAL", "Residual of the pressure");
  AddVolumeOutput("RES_VELOCITY-X", "Residual_Velocity_x", "RESIDUAL", "Residual of the x-velocity component");
  AddVolumeOutput("RES_VELOCITY-Y", "Residual_Velocity_y", "RESIDUAL", "Residual of the y-velocity component");
  if (nDim == 3)
    AddVolumeOutput("RES_VELOCITY-Z", "Residual_Velocity_z", "RESIDUAL", "Residual of the z-velocity component");
  if (heat) {
    AddVolumeOutput("RES_ENTHALPY", "Residual_Enthalpy", "RESIDUAL", "Residual of the enthalpy");
  }
  SetVolumeOutputFieldsScalarResidual(config);

  if (config->GetKindSlopeLimitFlow() != LIMITER::NONE && config->GetKindSlopeLimitFlow() != LIMITER::VAN_ALBADA_EDGE) {
    AddVolumeOutput("LIMITER_PRESSURE", "Limiter_Pressure", "LIMITER", "Limiter value of the pressure");
    AddVolumeOutput("LIMITER_VELOCITY-X", "Limiter_Velocity_x", "LIMITER", "Limiter value of the x-velocity");
    AddVolumeOutput("LIMITER_VELOCITY-Y", "Limiter_Velocity_y", "LIMITER", "Limiter value of the y-velocity");
    if (nDim == 3)
      AddVolumeOutput("LIMITER_VELOCITY-Z", "Limiter_Velocity_z", "LIMITER", "Limiter value of the z-velocity");
    if (weaklyCoupledHeat)
      AddVolumeOutput("LIMITER_TEMPERATURE", "Limiter_Temperature", "LIMITER", "Limiter value of the temperature");
    if (heat) {
      AddVolumeOutput("LIMITER_TEMPERATURE", "Limiter_Temperature", "LIMITER", "Limiter value of the temperature");
      AddVolumeOutput("LIMITER_ENTHALPY", "Limiter_Enthalpy", "LIMITER", "Limiter value of the enthalpy");
    }
  }

  SetVolumeOutputFieldsScalarLimiter(config);

  SetVolumeOutputFieldsScalarSource(config);

  SetVolumeOutputFieldsScalarLookup(config);

  SetVolumeOutputFieldsScalarMisc(config);

  // Streamwise Periodicity
  if (streamwisePeriodic) {
    AddVolumeOutput("RECOVERED_PRESSURE", "Recovered_Pressure", "SOLUTION", "Recovered physical pressure");
    if (heat && streamwisePeriodicTemperature)
      AddVolumeOutput("RECOVERED_TEMPERATURE", "Recovered_Temperature", "SOLUTION", "Recovered physical temperature");
  }

  AddCommonFVMOutputs(config);

  if (config->GetTimeDomain()) {
    SetTimeAveragedFields(config);
  }
}

void CFlowIncOutput::LoadVolumeData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint) {
  const auto* nodeFlow = solver[FLOW_SOL]->GetNodes();
  const CVariable* nodeTurb = nullptr;
  if (config->GetKindTurbModel() != TurbModel::NONE) nodeTurb = solver[TURB_SOL]->GetNodes();
  const CVariable* nodeHeat = nullptr;
  const CVariable* nodeRad = nullptr;
  auto* nodeGeo = geometry->nodes;

  if (weaklyCoupledHeat) {
    nodeHeat = solver[HEAT_SOL]->GetNodes();
  }

  LoadCoordinates(nodeGeo->GetCoord(iPoint), iPoint);

  SetVolumeOutputValue("PRESSURE", iPoint, nodeFlow->GetSolution(iPoint, 0));
  SetVolumeOutputValue("VELOCITY-X", iPoint, nodeFlow->GetSolution(iPoint, 1));
  SetVolumeOutputValue("VELOCITY-Y", iPoint, nodeFlow->GetSolution(iPoint, 2));
  if (nDim == 3) SetVolumeOutputValue("VELOCITY-Z", iPoint, nodeFlow->GetSolution(iPoint, 3));

  if (heat) {
    SetVolumeOutputValue("ENTHALPY", iPoint, nodeFlow->GetSolution(iPoint, nDim + 1));
  }
  if (weaklyCoupledHeat) SetVolumeOutputValue("TEMPERATURE", iPoint, nodeHeat->GetSolution(iPoint, 0));

  // Radiation solver
  if (config->AddRadiation()) {
    nodeRad = solver[RAD_SOL]->GetNodes();
    SetVolumeOutputValue("P1-RAD", iPoint, nodeRad->GetSolution(iPoint, 0));
  }

  if (gridMovement) {
    SetVolumeOutputValue("GRID_VELOCITY-X", iPoint, nodeGeo->GetGridVel(iPoint)[0]);
    SetVolumeOutputValue("GRID_VELOCITY-Y", iPoint, nodeGeo->GetGridVel(iPoint)[1]);
    if (nDim == 3) SetVolumeOutputValue("GRID_VELOCITY-Z", iPoint, nodeGeo->GetGridVel(iPoint)[2]);
  }

  const su2double factor = solver[FLOW_SOL]->GetReferenceDynamicPressure();
  SetVolumeOutputValue("PRESSURE_COEFF", iPoint,
                       (nodeFlow->GetPressure(iPoint) - solver[FLOW_SOL]->GetPressureInf()) / factor);
  SetVolumeOutputValue("DENSITY", iPoint, nodeFlow->GetDensity(iPoint));

  if (config->GetKindSolver() == MainSolver::INC_RANS || config->GetKindSolver() == MainSolver::INC_NAVIER_STOKES) {
    SetVolumeOutputValue("LAMINAR_VISCOSITY", iPoint, nodeFlow->GetLaminarViscosity(iPoint));
    SetVolumeOutputValue("HEAT_CAPACITY", iPoint, nodeFlow->GetSpecificHeatCp(iPoint));
    SetVolumeOutputValue("THERMAL_CONDUCTIVITY", iPoint, nodeFlow->GetThermalConductivity(iPoint));
    if (!weaklyCoupledHeat) SetVolumeOutputValue("TEMPERATURE", iPoint, nodeFlow->GetTemperature(iPoint));
  }

  if (pressureBased) {
    SetVolumeOutputValue("RES_PRESSURE", iPoint, solver[POISSON_SOL]->linSysRes(iPoint, 0));
  } else {
    SetVolumeOutputValue("RES_PRESSURE", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 0));
  }
  SetVolumeOutputValue("RES_VELOCITY-X", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 1));
  SetVolumeOutputValue("RES_VELOCITY-Y", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 2));
  if (nDim == 3) SetVolumeOutputValue("RES_VELOCITY-Z", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, 3));
  if (config->GetEnergyEquation()) {
    SetVolumeOutputValue("RES_ENTHALPY", iPoint, solver[FLOW_SOL]->linSysRes(iPoint, nDim + 1));
  }

  if (config->GetKindSlopeLimitFlow() != LIMITER::NONE && config->GetKindSlopeLimitFlow() != LIMITER::VAN_ALBADA_EDGE) {
    SetVolumeOutputValue("LIMITER_PRESSURE", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 0));
    SetVolumeOutputValue("LIMITER_VELOCITY-X", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 1));
    SetVolumeOutputValue("LIMITER_VELOCITY-Y", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 2));
    if (nDim == 3) SetVolumeOutputValue("LIMITER_VELOCITY-Z", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, 3));
    if (weaklyCoupledHeat)
      SetVolumeOutputValue("LIMITER_TEMPERATURE", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, nDim + 1));
    if (heat) {
      SetVolumeOutputValue("LIMITER_TEMPERATURE", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, nDim + 1));
      SetVolumeOutputValue("LIMITER_ENTHALPY", iPoint, nodeFlow->GetLimiterPrimitive(iPoint, nDim + 3));
    }
  }

  // All turbulence and species outputs.
  LoadVolumeDataScalar(config, solver, geometry, iPoint);

  // Streamwise Periodicity
  if (streamwisePeriodic) {
    SetVolumeOutputValue("RECOVERED_PRESSURE", iPoint, nodeFlow->GetStreamwisePeriodicRecoveredPressure(iPoint));
    if (heat && streamwisePeriodicTemperature)
      SetVolumeOutputValue("RECOVERED_TEMPERATURE", iPoint,
                           nodeFlow->GetStreamwisePeriodicRecoveredTemperature(iPoint));
  }

  LoadCommonFVMOutputs(config, geometry, iPoint);

  if (config->GetTimeDomain()) {
    LoadTimeAveragedData(iPoint, nodeFlow, nodeTurb, config);
  }
}

bool CFlowIncOutput::SetInitResiduals(const CConfig* config) {
  return (config->GetTimeMarching() != TimeMarching::STEADY && (curInnerIter == 0)) ||
         (config->GetTimeMarching() == TimeMarching::STEADY && (curInnerIter < 2));
}
