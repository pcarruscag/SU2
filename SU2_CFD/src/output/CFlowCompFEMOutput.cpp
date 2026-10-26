/*!
 * \file CFlowCompFEMOutput.cpp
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

#include "../../include/output/CFlowCompFEMOutput.hpp"

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

CFlowCompFEMOutput::CFlowCompFEMOutput(CConfig* config, unsigned short nDim) : CFlowOutput(config, nDim, true) {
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
}

CFlowCompFEMOutput::~CFlowCompFEMOutput() = default;

void CFlowCompFEMOutput::SetHistoryOutputFields(CConfig* config) {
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
  /// END_GROUP

  AddHistoryOutput("CFL_NUMBER", "CFL number", ScreenOutputFormat::SCIENTIFIC, "CFL_NUMBER",
                   "Current value of the CFL number");

  /*--- Add analyze surface history fields --- */

  AddAnalyzeSurfaceOutput(config);

  /*--- Add aerodynamic coefficients fields --- */

  AddAerodynamicCoefficients(config);
}

void CFlowCompFEMOutput::SetVolumeOutputFields(CConfig* config) {
  // Grid coordinates
  AddVolumeOutput("COORD-X", "x", "COORDINATES", "x-component of the coordinate vector");
  AddVolumeOutput("COORD-Y", "y", "COORDINATES", "y-component of the coordinate vector");
  if (nDim == 3) AddVolumeOutput("COORD-Z", "z", "COORDINATES", "z-component of the coordinate vector");

  // Solution variables
  AddVolumeOutput("DENSITY", "Density", "SOLUTION", "Density");
  AddVolumeOutput("MOMENTUM-X", "Momentum_x", "SOLUTION", "x-component of the momentum vector");
  AddVolumeOutput("MOMENTUM-Y", "Momentum_y", "SOLUTION", "y-component of the momentum vector");
  if (nDim == 3) AddVolumeOutput("MOMENTUM-Z", "Momentum_z", "SOLUTION", "z-component of the momentum vector");
  AddVolumeOutput("ENERGY", "Energy", "SOLUTION", "Energy");

  // Primitive variables
  AddVolumeOutput("PRESSURE", "Pressure", "PRIMITIVE", "Pressure");
  AddVolumeOutput("TEMPERATURE", "Temperature", "PRIMITIVE", "Temperature");
  AddVolumeOutput("MACH", "Mach", "PRIMITIVE", "Mach number");
  AddVolumeOutput("PRESSURE_COEFF", "Pressure_Coefficient", "PRIMITIVE", "Pressure coefficient");

  if (config->GetKindSolver() == MainSolver::FEM_NAVIER_STOKES) {
    AddVolumeOutput("LAMINAR_VISCOSITY", "Laminar_Viscosity", "PRIMITIVE", "Laminar viscosity");
  }

  if (config->GetKindSolver() == MainSolver::FEM_LES && (config->GetKindSGSModel() != TurbSgsModel::IMPLICIT_LES)) {
    AddVolumeOutput("EDDY_VISCOSITY", "Eddy_Viscosity", "PRIMITIVE", "Turbulent eddy viscosity");
  }
}

void CFlowCompFEMOutput::LoadVolumeDataFEM(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iElem,
                                           unsigned long index, unsigned short dof) {
  unsigned short iDim;

  unsigned short nVar = solver[FLOW_SOL]->GetnVar();

  /*--- Create an object of the class CMeshFEM_DG and retrieve the necessary
   geometrical information for the FEM DG solver. ---*/

  auto* dgGeometry = dynamic_cast<CMeshFEMDG*>(geometry);

  CVolumeElementFEM* volElem = dgGeometry->GetVolElem();

  /*--- Get a pointer to the fluid model class from the DG-FEM solver
   so that we can access the states below. ---*/

  CFluidModel* dgFluidModel = solver[FLOW_SOL]->GetFluidModel();

  /* Set the pointers for the solution for this element. */

  const unsigned long offset = nVar * volElem[iElem].offsetDOFsSolLocal;
  su2double* solDOFs = solver[FLOW_SOL]->GetVecSolDOFs() + offset;

  /*--- Get the conservative variables for this particular DOF. ---*/

  const su2double* u = solDOFs + dof * nVar;

  /*--- Load the coordinate values of the solution DOFs. ---*/

  const su2double* coor = volElem[iElem].coorSolDOFs.data() + dof * nDim;

  /*--- Prepare the primitive states. ---*/

  const su2double densityInv = 1.0 / u[0];
  su2double vel[3], velocity2 = 0.0;
  for (iDim = 0; iDim < nDim; ++iDim) {
    vel[iDim] = u[iDim + 1] * densityInv;
    velocity2 += vel[iDim] * vel[iDim];
  }
  su2double staticEnergy = u[nDim + 1] * densityInv - 0.5 * velocity2;
  dgFluidModel->SetTDStateRhoe(u[0], staticEnergy);

  SetVolumeOutputValue("COORD-X", index, coor[0]);
  SetVolumeOutputValue("COORD-Y", index, coor[1]);
  if (nDim == 3) SetVolumeOutputValue("COORD-Z", index, coor[2]);
  SetVolumeOutputValue("DENSITY", index, u[0]);
  SetVolumeOutputValue("MOMENTUM-X", index, u[1]);
  SetVolumeOutputValue("MOMENTUM-Y", index, u[2]);
  if (nDim == 3) {
    SetVolumeOutputValue("MOMENTUM-Z", index, u[3]);
    SetVolumeOutputValue("ENERGY", index, u[4]);
  } else {
    SetVolumeOutputValue("ENERGY", index, u[3]);
  }

  SetVolumeOutputValue("PRESSURE", index, dgFluidModel->GetPressure());
  SetVolumeOutputValue("TEMPERATURE", index, dgFluidModel->GetTemperature());
  SetVolumeOutputValue("MACH", index, sqrt(velocity2) / dgFluidModel->GetSoundSpeed());
  SetVolumeOutputValue("PRESSURE_COEFF", index, dgFluidModel->GetCp());

  if (config->GetKindSolver() == MainSolver::FEM_NAVIER_STOKES) {
    SetVolumeOutputValue("LAMINAR_VISCOSITY", index, dgFluidModel->GetLaminarViscosity());
  }
  if ((config->GetKindSolver() == MainSolver::FEM_LES) && (config->GetKindSGSModel() != TurbSgsModel::IMPLICIT_LES)) {
    // todo: Export Eddy instead of Laminar viscosity
    SetVolumeOutputValue("EDDY_VISCOSITY", index, dgFluidModel->GetLaminarViscosity());
  }
}

void CFlowCompFEMOutput::LoadHistoryData(CConfig* config, CGeometry* geometry, CSolver** solver) {
  CSolver* flowSolver = solver[FLOW_SOL];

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

  SetHistoryOutputValue("AOA", config->GetAoA());
  SetHistoryOutputValue("CFL_NUMBER", config->GetCFL(MESH_0));

  if (config->GetnMarkerAnalyze() > 0) {
    SU2_MPI::Error("SetAnalyzeSurface is not implemented for FEM-DG solver.", CURRENT_FUNCTION);
  }

  /*--- Set aeroydnamic coefficients --- */

  SetAerodynamicCoefficients(config, flowSolver);

  ComputeSimpleCustomOutputs(config);
}

bool CFlowCompFEMOutput::SetInitResiduals(const CConfig* config) {
  return (config->GetTimeMarching() != TimeMarching::STEADY && (curInnerIter == 0)) ||
         (config->GetTimeMarching() == TimeMarching::STEADY && (curTimeIter < 2));
}
