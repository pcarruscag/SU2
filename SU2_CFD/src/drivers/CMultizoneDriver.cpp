/*!
 * \file driver_structure.cpp
 * \brief The main subroutines for driving multi-zone problems.
 * \author R. Sanchez, O. Burghardt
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

#include "../../include/drivers/CMultizoneDriver.hpp"
#include "../../include/definition_structure.hpp"
#include "../../../Common/include/interface_interpolation/CInterpolator.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/iteration/CIteration.hpp"

CMultizoneDriver::CMultizoneDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator) :
                  CDriver(confFile, valNZone, mpiCommunicator, false) {
                    SU2_ZONE_SCOPED

  /*--- Initialize the counter for TimeIter ---*/
  timeIter = 0;

  /*--- Structure for multizone convergence ---*/
  initRes     = new su2double*[nZone];
  residual     = new su2double*[nZone];
  residualRel = new su2double*[nZone];
  nVarZone     = new unsigned short[nZone];

  for (iZone = 0; iZone < nZone; iZone++){
    nVarZone[iZone] = 0;
    /*--- Account for all the solvers ---*/
    for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++){
      if (solverContainer[iZone][INST_0][MESH_0][iSol] != nullptr)
        nVarZone[iZone] += solverContainer[iZone][INST_0][MESH_0][iSol]->GetnVar();
    }
    initRes[iZone]     = new su2double[nVarZone[iZone]];
    residual[iZone]     = new su2double[nVarZone[iZone]];
    residualRel[iZone] = new su2double[nVarZone[iZone]];
    /*--- Initialize the residual containers to 0.0 ---*/
    for (unsigned short iVar = 0; iVar < nVarZone[iZone]; iVar++){
      initRes[iZone][iVar]     = 0.0;
      residual[iZone][iVar]     = 0.0;
      residualRel[iZone][iVar] = 0.0;
    }
  }

  /*----------------------------------------------------*/
  /*------ Determine the properties of the problem -----*/
  /*----------------------------------------------------*/

  bool structuralZone = false;
  bool fluidZone = false;
  bool heatZone = false;

  /*--- If there is at least a fluid and a structural zone ---*/
  for (iZone = 0; iZone < nZone; iZone++){
    switch (configContainer[iZone]->GetKindSolver()) {
    case MainSolver::EULER: case MainSolver::NAVIER_STOKES: case MainSolver::RANS:
    case MainSolver::NEMO_EULER: case MainSolver::NEMO_NAVIER_STOKES:
    case MainSolver::INC_EULER: case MainSolver::INC_NAVIER_STOKES: case MainSolver::INC_RANS:
      fluidZone = true;
      break;
    case MainSolver::FEM_ELASTICITY:
      structuralZone = true;
      break;
    case MainSolver::HEAT_EQUATION:
      heatZone = true;
      break;
    default:
      break;
    }
  }

  fsi = false; cht = false;
  /*--- If the problem has FSI properties ---*/
  if (fluidZone && structuralZone) fsi = true;
  /*--- If the problem has CHT properties ---*/
  if (fluidZone && heatZone) cht = true;

  /*----------------------------------------------------*/
  /*- Define if a prefixed motion is imposed in a zone -*/
  /*----------------------------------------------------*/

  prefixedMotion = new bool[nZone];
  for (iZone = 0; iZone < nZone; iZone++){
    switch (configContainer[iZone]->GetKindGridMovement()){
      case RIGID_MOTION:
        prefixedMotion[iZone] = true; break;
      case ROTATING_FRAME:
        /*--- A non-deforming rotating-frame zone only needs its interface transfer coefficients
         *    refreshed every time step when the relative-frame sliding-plane feature is active;
         *    otherwise its interpolation weights are constant like any other static zone. ---*/
        prefixedMotion[iZone] = configContainer[iZone]->GetBoolRelFrameSlidingPlane(); break;
      default:
        prefixedMotion[iZone] = false; break;
    }
    if (configContainer[iZone]->GetSurfaceMovement(AEROELASTIC) ||
        configContainer[iZone]->GetSurfaceMovement(AEROELASTIC_RIGID_MOTION) ||
        configContainer[iZone]->GetSurfaceMovement(DEFORMING) ||
        configContainer[iZone]->GetSurfaceMovement(EXTERNAL) ||
        configContainer[iZone]->GetSurfaceMovement(EXTERNAL_ROTATION)){
      prefixedMotion[iZone] = true;
    }
  }

}

CMultizoneDriver::~CMultizoneDriver() {
  SU2_ZONE_SCOPED

  for (iZone = 0; iZone < nZone; iZone++){
    delete [] initRes[iZone];
    delete [] residual[iZone];
    delete [] residualRel[iZone];
  }

  delete [] nVarZone;
  delete [] initRes;
  delete [] residual;
  delete [] residualRel;

  delete [] prefixedMotion;

}

void CMultizoneDriver::StartSolver() {
  SU2_ZONE_SCOPED

  /*--- Find out the minimum of all references times and then set each zone to this (same) value.
        To ensure that all zones run synchronously in time, be it a dimensional or non-dimensionalized one. ---*/

  su2double timeRef = std::numeric_limits<su2double>::max();
  for (iZone = 0; iZone < nZone; iZone++)
    timeRef = min(timeRef, configContainer[iZone]->GetTimeRef());

  for (iZone = 0; iZone < nZone; iZone++) {

    configContainer[iZone]->SetTimeRef(timeRef);

    /*--- Recompute some values as the reference time might has changed in iZone ---*/

    configContainer[iZone]->SetDeltaUnstTimeND(configContainer[iZone]->GetDeltaUnstTime() / timeRef);
    configContainer[iZone]->SetTotalUnstTimeND(configContainer[iZone]->GetTotalUnstTime() / timeRef);
  }

  startTime = SU2_MPI::Wtime();

  driverConfig->SetStartTime(startTime);

  /*--- Main external loop of the solver. Runs for the number of time steps required. ---*/

  if (rank == MASTER_NODE){
    cout << "\n------------------------------ Begin Solver -----------------------------" << endl;
  }

  if (rank == MASTER_NODE){
    cout << "\nSimulation Run using the Multizone Driver" << endl;
    if (driverConfig->GetTimeDomain())
      cout << "The simulation will run until time step " << driverConfig->GetnTimeIter() - driverConfig->GetRestartIter() << "." << endl;
  }

  /*--- Set the initial time iteration to the restart iteration. ---*/
  if (driverConfig->GetRestart() && driverConfig->GetTimeDomain())
    timeIter = driverConfig->GetRestartIter();

  /*--- Run the problem until the number of time iterations required is reached. ---*/
  while ( timeIter < driverConfig->GetnTimeIter() ) {

    /*--- Perform some preprocessing before starting the time-step simulation. ---*/

    Preprocess(timeIter);

    /*--- Run a block iteration of the multizone problem. ---*/
    Run();

    /*--- Update the solution for dual time stepping strategy ---*/

    Update();

    /*--- Monitor the computations after each iteration. ---*/

    stopCalc = Monitor(timeIter);

    /*--- Output the solution in files. ---*/

    Output(timeIter);

    /*--- If the convergence criteria has been met, terminate the simulation. ---*/

    if (stopCalc) break;

    timeIter++;

  }

}

void CMultizoneDriver::Preprocess(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  /*--- Set the current time iteration in the config ---*/
  driverConfig->SetTimeIter(valTimeIter);

  for (iZone = 0; iZone < nZone; iZone++){

    /*--- Set the value of the external iteration to valTimeIter. -------------------------------------*/
    /*--- TODO: This should be generalised for an homogeneous criteria throughout the code. --------*/
    configContainer[iZone]->SetTimeIter(valTimeIter);


    /*--- Store the current physical time in the config container, as
     this can be used for verification / MMS. This should also be more
     general once the drivers are more stable. ---*/

    if (driverConfig->GetTimeDomain()) {
      configContainer[iZone]->SetPhysicalTime(static_cast<su2double>(valTimeIter)*configContainer[iZone]->GetDeltaUnstTimeND());
    }
    else {
      configContainer[iZone]->SetPhysicalTime(0.0);
    }

    /*--- Set the initial condition for EULER/N-S/RANS ---------------------------------------------*/
    /*--- For FSI, the initial conditions are set, after the mesh has been moved. --------------------------------------*/
    if (!fsi && configContainer[iZone]->GetFluidProblem()) {
      solverContainer[iZone][INST_0][MESH_0][FLOW_SOL]->SetInitialCondition(geometryContainer[iZone][INST_0],
                                                                             solverContainer[iZone][INST_0],
                                                                             configContainer[iZone], valTimeIter);
    }
    else if (!fsi && configContainer[iZone]->GetHeatProblem()) {
      /*--- Set the initial condition for HEAT equation ---------------------------------------------*/
      solverContainer[iZone][INST_0][MESH_0][HEAT_SOL]->SetInitialCondition(geometryContainer[iZone][INST_0],
                                                                              solverContainer[iZone][INST_0],
                                                                              configContainer[iZone], valTimeIter);
    }
    if (!fsi && (configContainer[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE)) {
      /*--- Set the initial condition for SPECIES solver (species or flamelet) ----------------------*/
      solverContainer[iZone][INST_0][MESH_0][SPECIES_SOL]->SetInitialCondition(geometryContainer[ZONE_0][INST_0],
                                                                                solverContainer[ZONE_0][INST_0],
                                                                                configContainer[ZONE_0], valTimeIter);
    }


  }

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Run a predictor step ---*/
  for (iZone = 0; iZone < nZone; iZone++) {
    if (configContainer[iZone]->GetPredictor())
      iterationContainer[iZone][INST_0]->Predictor(outputContainer[iZone], integrationContainer, geometryContainer,
                                                    solverContainer, numericsContainer, configContainer, surfaceMovement,
                                                    gridMovement, ffdBox, iZone, INST_0);
  }

  /*--- Perform a dynamic mesh update if required. ---*/

  DynamicMeshUpdate(valTimeIter);

  /*--- Updating zone interface communication patterns for unsteady problems with pre-fixed motion in the config file ---*/
  if (driverConfig->GetTimeDomain()) {
    for (iZone = 0; iZone < nZone; iZone++) {
      for (unsigned short jZone = 0; jZone < nZone; jZone++){
        if(jZone != iZone && interpolatorContainer[iZone][jZone] != nullptr && prefixedMotion[iZone])
          interpolatorContainer[iZone][jZone]->SetTransferCoeff(geometryContainer, configContainer);
      }
    }
  }

}

void CMultizoneDriver::RunGaussSeidel() {
  SU2_ZONE_SCOPED

  unsigned short updateMesh;
  bool deformMesh = false;

  for (iZone = 0; iZone < nZone; iZone++) {
    configContainer[iZone]->SetOuterIter(0ul);
  }

  /*--- Loop over the number of outer iterations ---*/
  for (auto iOuterIter = 0ul; iOuterIter < driverConfig->GetnOuterIter(); iOuterIter++) {

    /*--- Loop over the number of zones (IZONE) ---*/
    for (iZone = 0; iZone < nZone; iZone++) {

      /*--- In principle, the mesh does not need to be updated ---*/
      updateMesh = 0;

      /*--- Set the OuterIter ---*/
      configContainer[iZone]->SetOuterIter(iOuterIter);
      configContainer[iZone]->SetStartTime(SU2_MPI::Wtime());
      driverConfig->SetOuterIter(iOuterIter);

      /*--- Transfer from all the remaining zones ---*/
      for (auto jZone = 0u; jZone < nZone; jZone++){
        /*--- The target zone is iZone ---*/
        if (jZone != iZone){
          deformMesh = TransferData(jZone, iZone);
          if (deformMesh) updateMesh+=1;
        }
      }
      /*--- If a mesh update is required due to the transfer of data ---*/
      if (updateMesh > 0) DynamicMeshUpdate(iZone, timeIter);

      /*--- Iterate the zone as a block, either to convergence or to a max number of iterations ---*/
      iterationContainer[iZone][INST_0]->Solve(outputContainer[iZone], integrationContainer, geometryContainer,
                                                solverContainer, numericsContainer, configContainer,
                                                surfaceMovement, gridMovement, ffdBox, iZone, INST_0);

      /*--- A corrector step can help preventing numerical instabilities ---*/
      Corrector(iZone);

    }

    if (OuterConvergence(iOuterIter)) break;

  }

}

void CMultizoneDriver::RunJacobi() {
  SU2_ZONE_SCOPED

  unsigned short updateMesh;
  bool deformMesh = false;

  for (iZone = 0; iZone < nZone; iZone++) {
    configContainer[iZone]->SetOuterIter(0ul);
  }

  /*--- Loop over the number of outer iterations ---*/
  for (auto iOuterIter = 0ul; iOuterIter < driverConfig->GetnOuterIter(); iOuterIter++){


    /*--- Transfer from all zones ---*/
    for (iZone = 0; iZone < nZone; iZone++){

      /*--- In principle, the mesh does not need to be updated ---*/
      updateMesh = 0;

      /*--- Set the OuterIter ---*/
      configContainer[iZone]->SetOuterIter(iOuterIter);
      driverConfig->SetOuterIter(iOuterIter);

      /*--- Transfer from all the remaining zones ---*/
      for (auto jZone = 0u; jZone < nZone; jZone++){
        /*--- The target zone is iZone ---*/
        if (jZone != iZone && interfaceContainer[iZone][jZone] != nullptr){
          deformMesh = TransferData(jZone, iZone);
          if (deformMesh) updateMesh+=1;
        }
      }
      /*--- If a mesh update is required due to the transfer of data ---*/
      if (updateMesh > 0) DynamicMeshUpdate(iZone, timeIter);

    }

      /*--- Loop over the number of zones (IZONE) ---*/
    for (iZone = 0; iZone < nZone; iZone++) {

      /*--- Set the OuterIter ---*/
      configContainer[iZone]->SetOuterIter(iOuterIter);
      configContainer[iZone]->SetStartTime(SU2_MPI::Wtime());
      driverConfig->SetOuterIter(iOuterIter);

      /*--- Iterate the zone as a block, either to convergence or to a max number of iterations ---*/
      iterationContainer[iZone][INST_0]->Solve(outputContainer[iZone], integrationContainer, geometryContainer,
                                                solverContainer, numericsContainer, configContainer,
                                                surfaceMovement, gridMovement, ffdBox, iZone, INST_0);

      /*--- A corrector step can help preventing numerical instabilities ---*/
      Corrector(iZone);

    }

    if (OuterConvergence(iOuterIter)) break;

  }

}

void CMultizoneDriver::Corrector(unsigned short valIZone) {
  SU2_ZONE_SCOPED

  if (configContainer[valIZone]->GetRelaxation())
    iterationContainer[valIZone][INST_0]->Relaxation(outputContainer[ZONE_0], integrationContainer,
                                            geometryContainer, solverContainer, numericsContainer, configContainer,
                                            surfaceMovement, gridMovement, ffdBox, valIZone, INST_0);
}

bool CMultizoneDriver::OuterConvergence(unsigned long outerIter) {
  SU2_ZONE_SCOPED

  /*--- Update the residual for the all the zones. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {

    /*--- Account for all the solvers in this zone. ---*/

    auto solvers = solverContainer[iZone][INST_0][MESH_0];

    for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++){
      if (solvers[iSol] != nullptr) {
        solvers[iSol]->ComputeResidualMultizone(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);
        solvers[iSol]->GetNodes()->SetBGSSolutionK();
      }
    }

    /*--- Make sure that everything is loaded into the output container. ---*/

    outputContainer[iZone]->SetHistoryOutput(geometryContainer[iZone][INST_0][MESH_0], solvers, configContainer[iZone]);

  }

  /*--- Print out the convergence data to screen and history file. ---*/

  driverOutput->SetMultizoneHistoryOutput(outputContainer, configContainer, driverConfig,
                                            driverConfig->GetTimeIter(), driverConfig->GetOuterIter());

  return driverOutput->GetConvergence();

}

void CMultizoneDriver::Update() {
  SU2_ZONE_SCOPED

  /*--- For enabling a consistent restart, we need to update the mesh with the interface information that introduces displacements --*/
  /*--- Loop over the number of zones (IZONE) ---*/
  for (iZone = 0; iZone < nZone; iZone++){

    unsigned short updateMesh = 0;

    /*--- Transfer from all the remaining zones (JZONE != IZONE)---*/
    for (auto jZone = 0u; jZone < nZone; jZone++){
      /*--- The target zone is iZone ---*/
      if (jZone != iZone){
        updateMesh += TransferData(jZone, iZone);
      }
    }
    /*--- If a mesh update is required due to the transfer of data ---*/
    if (updateMesh > 0) DynamicMeshUpdate(iZone, timeIter);

    iterationContainer[iZone][INST_0]->Update(outputContainer[iZone], integrationContainer, geometryContainer,
        solverContainer, numericsContainer, configContainer,
        surfaceMovement, gridMovement, ffdBox, iZone, INST_0);
  }

}

void CMultizoneDriver::Output(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  /*--- Time the output for performance benchmarking. ---*/

  stopTime = SU2_MPI::Wtime();

  usedTimeCompute += stopTime-startTime;

  startTime = SU2_MPI::Wtime();

  bool wroteFiles = false;

  for (iZone = 0; iZone < nZone; iZone++){
    wroteFiles = outputContainer[iZone]->SetResultFiles(geometryContainer[iZone][INST_0][MESH_0],
                                                            configContainer[iZone],
                                                            solverContainer[iZone][INST_0][MESH_0], valTimeIter, stopCalc );
  }

  if (wroteFiles){

    stopTime = SU2_MPI::Wtime();

    usedTimeOutput += stopTime-startTime;
    outputCount++;
    bandwidthSum = configContainer[ZONE_0]->GetRestartBandwidthAgg();

    startTime = SU2_MPI::Wtime();

    driverConfig->SetStartTime(startTime);
  }

}

void CMultizoneDriver::DynamicMeshUpdate(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  bool anyDeformMesh = false;

  for (iZone = 0; iZone < nZone; iZone++) {
    const auto harmonicBalance = (configContainer[iZone]->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
    /*--- Dynamic mesh update ---*/
    if ((configContainer[iZone]->GetGridMovement()) && (!harmonicBalance) && (!fsi)) {
      iterationContainer[iZone][INST_0]->SetGridMovement(geometryContainer[iZone][INST_0],surfaceMovement[iZone],
                                                           gridMovement[iZone][INST_0], solverContainer[iZone][INST_0],
                                                           configContainer[iZone], 0, valTimeIter);
      anyDeformMesh = true;
    }
  }
  /*--- Update the wall distances if the mesh was deformed. ---*/
  if (anyDeformMesh) {
    CGeometry::ComputeWallDistance(configContainer, geometryContainer);
  }
}

void CMultizoneDriver::DynamicMeshUpdate(unsigned short valIZone, unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  auto iteration = iterationContainer[valIZone][INST_0];

  /*--- Legacy dynamic mesh update - Only if GRID_MOVEMENT = YES ---*/
  if (configContainer[valIZone]->GetGridMovement()) {
    iteration->SetGridMovement(geometryContainer[valIZone][INST_0],surfaceMovement[valIZone],
                                gridMovement[valIZone][INST_0], solverContainer[valIZone][INST_0],
                                configContainer[valIZone], 0, valTimeIter);
  }

  /*--- New solver - all the other routines in SetGrid_Movement should be adapted to this one ---*/
  /*--- Works if DEFORM_MESH = YES ---*/
  iteration->SetMeshDeformation(geometryContainer[valIZone][INST_0],
                                 solverContainer[valIZone][INST_0][MESH_0],
                                 numericsContainer[valIZone][INST_0][MESH_0],
                                 configContainer[valIZone], RECORDING::CLEAR_INDICES);

  /*--- Update the wall distances if the mesh was deformed. ---*/
  if (configContainer[valIZone]->GetGridMovement() ||
      configContainer[valIZone]->GetDeformMesh()) {
    CGeometry::ComputeWallDistance(configContainer, geometryContainer);
  }
}

bool CMultizoneDriver::TransferData(unsigned short donorZone, unsigned short targetZone) {
  SU2_ZONE_SCOPED

  bool updateMesh = false;

  /*--- Select the transfer method according to the magnitudes being transferred ---*/
  if(donorZone == targetZone || interfaceContainer[donorZone][targetZone] == nullptr) return updateMesh; // Zones are equal or unconnected

  auto handleInterfaceType = [&] (const auto interfaceType, auto* interface) {
    auto broadcastData = [&](int donorSol, int targetSol) {
      interface->BroadcastData(
        *interpolatorContainer[donorZone][targetZone],
        solverContainer[donorZone][INST_0][MESH_0][donorSol],
        solverContainer[targetZone][INST_0][MESH_0][targetSol],
        geometryContainer[donorZone][INST_0][MESH_0],
        geometryContainer[targetZone][INST_0][MESH_0],
        configContainer[donorZone],
        configContainer[targetZone]);
    };

    switch (interfaceType) {
    case SLIDING_INTERFACE:
      broadcastData(FLOW_SOL, FLOW_SOL);

      /*--- Additional transfer for turbulence variables. ---*/
      if (configContainer[targetZone]->GetKindSolver() == MainSolver::RANS ||
          configContainer[targetZone]->GetKindSolver() == MainSolver::INC_RANS ||
          configContainer[targetZone]->GetKindSolver() == MainSolver::DISC_ADJ_RANS ||
          configContainer[targetZone]->GetKindSolver() == MainSolver::DISC_ADJ_INC_RANS
        ) {
        broadcastData(TURB_SOL, TURB_SOL);
      }

      /*--- Additional transfer for species variables. ---*/
      if (configContainer[targetZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
        broadcastData(SPECIES_SOL, SPECIES_SOL);
      }
      break;
    case CONJUGATE_HEAT_SS:
      broadcastData(HEAT_SOL, HEAT_SOL);
      break;
    case CONJUGATE_HEAT_FS:
      broadcastData(FLOW_SOL, HEAT_SOL);
      break;
    case CONJUGATE_HEAT_WEAKLY_FS:
      broadcastData(HEAT_SOL, HEAT_SOL);
      break;
    case CONJUGATE_HEAT_SF:
      broadcastData(HEAT_SOL, FLOW_SOL);
      break;
    case CONJUGATE_HEAT_WEAKLY_SF:
      broadcastData(HEAT_SOL, HEAT_SOL);
      break;
    case BOUNDARY_DISPLACEMENTS:
      broadcastData(FEA_SOL, MESH_SOL);
      updateMesh = true;
      break;
    case FLOW_TRACTION:
      broadcastData(FLOW_SOL, FEA_SOL);
      break;
    case MIXING_PLANE:
    {
      interfaceContainer[donorZone][targetZone]->BroadcastDataMixingPlane(
        *interpolatorContainer[donorZone][targetZone].get(),
        solverContainer[donorZone][INST_0][MESH_0][FLOW_SOL],
        solverContainer[targetZone][INST_0][MESH_0][FLOW_SOL],
        geometryContainer[donorZone][INST_0][MESH_0],
        geometryContainer[targetZone][INST_0][MESH_0],
        configContainer[donorZone],
        configContainer[targetZone]);
      break;
    }
    default:
      if (rank == MASTER_NODE) {
        cout << "WARNING: One of the intended interface transfer routines is not "
             << "known to the chosen driver and has not been executed." << endl;
      }
      break;
    }
  };

  auto type = interfaceTypes[donorZone][targetZone];
  auto* interface = interfaceContainer[donorZone][targetZone];

  while (interface != nullptr) {
    handleInterfaceType(type, interface);
    type = interface->nextInterfaceType;
    interface = interface->nextInterface;
  }

  return updateMesh;
}

bool CMultizoneDriver::Monitor(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  /*--- Check whether the inner solver has converged --- */

  if (driverConfig->GetTimeDomain() == NO) {

    const auto outerIter  = driverConfig->GetOuterIter();
    const auto nOuterIter = driverConfig->GetnOuterIter();

    const auto innerConvergence = driverOutput->GetConvergence();
    const bool maxIterationsReached = (outerIter+1 >= nOuterIter);

    if ((maxIterationsReached || innerConvergence) && (rank == MASTER_NODE)) {
      cout << "\n----------------------------- Solver Exit -------------------------------" << endl;
      if (driverOutput->GetConvergenceInterrupted())
        cout << "Interrupt signal received, exiting before the convergence criteria were satisfied." << endl;
      else if (innerConvergence) cout << "All convergence criteria satisfied." << endl;
      else cout << "\nMaximum number of iterations reached (OUTER_ITER = " << outerIter+1 << ") before convergence." << endl;
      driverOutput->PrintConvergenceSummary();
      cout << "-------------------------------------------------------------------------" << endl;
    }

    return (maxIterationsReached || innerConvergence);
  }
  // i.e. unsteady simulation

  /*--- Check whether the outer time integration has reached the final time. ---*/
  const auto timeConvergence = GetTimeConvergence();

  const auto nTimeIter = driverConfig->GetnTimeIter();
  const auto maxTime   = driverConfig->GetMaxTime();
  const auto curTime   = driverOutput->GetHistoryFieldValue("CUR_TIME");

  const bool finalTimeReached = (curTime >= maxTime);
  const bool maxIterationsReached = (valTimeIter+1 >= nTimeIter);

  if ((timeConvergence || finalTimeReached || maxIterationsReached) && (rank == MASTER_NODE)){
    cout << "\n----------------------------- Solver Exit -------------------------------";
    if (timeConvergence)  cout << "\nAll windowed time-averaged convergence criteria are fullfilled." << endl;
    if (finalTimeReached) cout << "\nMaximum time reached (MAX_TIME = " << maxTime << "s)." << endl;
    else cout << "\nMaximum number of time iterations reached (TIME_ITER = " << nTimeIter << ")." << endl;
    cout << "-------------------------------------------------------------------------" << endl;
  }

  return (finalTimeReached || maxIterationsReached);
}

bool CMultizoneDriver::GetTimeConvergence() const{
  SU2_ZONE_SCOPED
  return outputContainer[ZONE_0]->GetCauchyCorrectedTimeConvergence(configContainer[ZONE_0]);
}
