/*!
 * \file driver_direct_singlezone.cpp
 * \brief The main subroutines for driving single-zone problems.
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

#include "../../include/drivers/CSinglezoneDriver.hpp"
#include "../../include/definition_structure.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/iteration/CIteration.hpp"

CSinglezoneDriver::CSinglezoneDriver(char* confFile,
                       unsigned short valNZone,
                       SU2_Comm mpiCommunicator) : CDriver(confFile,
                                                          valNZone,
                                                          mpiCommunicator,
                                                          false) {

  /*--- Initialize the counter for TimeIter ---*/
  timeIter = 0;
}

CSinglezoneDriver::~CSinglezoneDriver() = default;

void CSinglezoneDriver::StartSolver() {
  SU2_ZONE_SCOPED

  startTime = SU2_MPI::Wtime();

  configContainer[ZONE_0]->SetStartTime(startTime);

  /*--- Main external loop of the solver. Runs for the number of time steps required. ---*/

  if (rank == MASTER_NODE)
    cout << endl <<"------------------------------ Begin Solver -----------------------------" << endl;

  if (rank == MASTER_NODE){
    cout << endl <<"Simulation Run using the Single-zone Driver" << endl;
    if (driverConfig->GetTimeDomain())
      cout << "The simulation will run for "
           << driverConfig->GetnTimeIter() - configContainer[ZONE_0]->GetRestartIter() << " time steps." << endl;
  }

  /*--- Set the initial time iteration to the restart iteration. ---*/
  if (configContainer[ZONE_0]->GetRestart() && driverConfig->GetTimeDomain())
    timeIter = configContainer[ZONE_0]->GetRestartIter();

  /*--- Run the problem until the number of time iterations required is reached. ---*/
  /*--- or until a SIGTERM signal stops the loop. We catch SIGTERM and exit gracefully ---*/
  while ( timeIter < configContainer[ZONE_0]->GetnTimeIter()) {
    /*--- Perform some preprocessing before starting the time-step simulation. ---*/

    Preprocess(timeIter);

    /*--- Run a time-step iteration of the single-zone problem. ---*/

    Run();

    /*--- Perform some postprocessing on the solution before the update ---*/

    Postprocess();

    /*--- Update the solution for dual time stepping strategy ---*/

    Update();

    /*--- Monitor the computations after each iteration. ---*/

    Monitor(timeIter);

    /*--- Output the solution in files. ---*/

    Output(timeIter);

    /*--- If the convergence criteria has been met, terminate the simulation. ---*/

    if (stopCalc) break;

    timeIter++;

  }

}

void CSinglezoneDriver::Preprocess(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  /*--- Set the current time iteration in the config and also in the driver
   * because the python interface doesn't offer an explicit way of doing it. ---*/

  this->timeIter = valTimeIter;
  configContainer[ZONE_0]->SetTimeIter(valTimeIter);

  /*--- Store the current physical time in the config container, as
   this can be used for verification / MMS. This should also be more
   general once the drivers are more stable. ---*/

  if (configContainer[ZONE_0]->GetTimeMarching() != TimeMarching::STEADY)
    configContainer[ZONE_0]->SetPhysicalTime(static_cast<su2double>(valTimeIter)*configContainer[ZONE_0]->GetDeltaUnstTimeND());
  else
    configContainer[ZONE_0]->SetPhysicalTime(0.0);


  /*--- Set the initial condition for EULER/N-S/RANS ---------------------------------------------*/
  if (configContainer[ZONE_0]->GetFluidProblem()) {
    solverContainer[ZONE_0][INST_0][MESH_0][FLOW_SOL]->SetInitialCondition(geometryContainer[ZONE_0][INST_0],
                                                                            solverContainer[ZONE_0][INST_0],
                                                                            configContainer[ZONE_0], valTimeIter);
  }
  if (configContainer[ZONE_0]->GetKindSpeciesModel() != SpeciesModel::NONE) {
    solverContainer[ZONE_0][INST_0][MESH_0][SPECIES_SOL]->SetInitialCondition(geometryContainer[ZONE_0][INST_0],
                                                                                solverContainer[ZONE_0][INST_0],
                                                                                configContainer[ZONE_0], valTimeIter);
  }
  else if (configContainer[ZONE_0]->GetHeatProblem()) {
    /*--- Set the initial condition for HEAT equation ---------------------------------------------*/
    solverContainer[ZONE_0][INST_0][MESH_0][HEAT_SOL]->SetInitialCondition(geometryContainer[ZONE_0][INST_0],
                                                                            solverContainer[ZONE_0][INST_0],
                                                                            configContainer[ZONE_0], valTimeIter);
  }

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Run a predictor step ---*/
  if (configContainer[ZONE_0]->GetPredictor())
    iterationContainer[ZONE_0][INST_0]->Predictor(outputContainer[ZONE_0], integrationContainer, geometryContainer, solverContainer,
        numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

  /*--- Perform a dynamic mesh update if required. ---*/
  /*--- For the Disc.Adj. of a case with (rigidly) moving grid, the appropriate
          mesh cordinates are read from the restart files. ---*/
  if (!(configContainer[ZONE_0]->GetGridMovement() && configContainer[ZONE_0]->GetDiscreteAdjoint()))
    DynamicMeshUpdate(valTimeIter);

}

void CSinglezoneDriver::Run() {
  SU2_ZONE_SCOPED

  unsigned long outerIter = 0;
  configContainer[ZONE_0]->SetOuterIter(outerIter);

  /*--- Iterate the zone as a block, either to convergence or to a max number of iterations ---*/
  iterationContainer[ZONE_0][INST_0]->Solve(outputContainer[ZONE_0], integrationContainer, geometryContainer, solverContainer,
        numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

}

void CSinglezoneDriver::Postprocess() {
  SU2_ZONE_SCOPED

  iterationContainer[ZONE_0][INST_0]->Postprocess(outputContainer[ZONE_0], integrationContainer, geometryContainer, solverContainer,
      numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

  /*--- A corrector step can help preventing numerical instabilities ---*/

  if (configContainer[ZONE_0]->GetRelaxation())
    iterationContainer[ZONE_0][INST_0]->Relaxation(outputContainer[ZONE_0], integrationContainer, geometryContainer, solverContainer,
        numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

}

void CSinglezoneDriver::Update() {
  SU2_ZONE_SCOPED

  iterationContainer[ZONE_0][INST_0]->Update(outputContainer[ZONE_0], integrationContainer, geometryContainer,
        solverContainer, numericsContainer, configContainer,
        surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

}

void CSinglezoneDriver::Output(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  /*--- Time the output for performance benchmarking. ---*/

  stopTime = SU2_MPI::Wtime();

  usedTimeCompute += stopTime-startTime;

  startTime = SU2_MPI::Wtime();

  bool wroteFiles = outputContainer[ZONE_0]->SetResultFiles(geometryContainer[ZONE_0][INST_0][MESH_0],
                                                               configContainer[ZONE_0],
                                                               solverContainer[ZONE_0][INST_0][MESH_0],
                                                               valTimeIter, stopCalc);

  /*--- Save iteration solution for libROM ---*/
  if (configContainer[MESH_0]->GetSaveLibROM()) {
    solverContainer[ZONE_0][INST_0][MESH_0][FLOW_SOL]->SavelibROM(geometryContainer[ZONE_0][INST_0][MESH_0],
                                                                   configContainer[ZONE_0], stopCalc);
    wroteFiles = true;
  }

  if (wroteFiles) {

    stopTime = SU2_MPI::Wtime();

    usedTimeOutput += stopTime-startTime;
    outputCount++;
    bandwidthSum = configContainer[ZONE_0]->GetRestartBandwidthAgg();

    startTime = SU2_MPI::Wtime();
  }

  configContainer[ZONE_0]->SetStartTime(startTime);
}

void CSinglezoneDriver::DynamicMeshUpdate(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  auto iteration = iterationContainer[ZONE_0][INST_0];

  /*--- Legacy dynamic mesh update - Only if GRID_MOVEMENT = YES ---*/
  if (configContainer[ZONE_0]->GetGridMovement()) {
    iteration->SetGridMovement(geometryContainer[ZONE_0][INST_0],surfaceMovement[ZONE_0],
                                gridMovement[ZONE_0][INST_0], solverContainer[ZONE_0][INST_0],
                                configContainer[ZONE_0], 0, valTimeIter);
  }

  /*--- New solver - all the other routines in SetGrid_Movement should be adapted to this one ---*/
  /*--- Works if DEFORM_MESH = YES ---*/
  iteration->SetMeshDeformation(geometryContainer[ZONE_0][INST_0],
                                 solverContainer[ZONE_0][INST_0][MESH_0],
                                 numericsContainer[ZONE_0][INST_0][MESH_0],
                                 configContainer[ZONE_0], RECORDING::CLEAR_INDICES);

  /*--- Update the wall distances if the mesh was deformed. ---*/
  if (configContainer[ZONE_0]->GetGridMovement() ||
      configContainer[ZONE_0]->GetDeformMesh()) {
    CGeometry::ComputeWallDistance(configContainer, geometryContainer);
  }
}

bool CSinglezoneDriver::Monitor(unsigned long valTimeIter){
  SU2_ZONE_SCOPED

  unsigned long nInnerIter, innerIter, nTimeIter;
  su2double maxTime, curTime;
  bool timeDomain, innerConvergence, timeConvergence, finalTimeReached, maxIterationsReached;

  nInnerIter = configContainer[ZONE_0]->GetnInnerIter();
  innerIter  = configContainer[ZONE_0]->GetInnerIter();
  nTimeIter  = configContainer[ZONE_0]->GetnTimeIter();
  maxTime    = configContainer[ZONE_0]->GetMaxTime();
  curTime    = outputContainer[ZONE_0]->GetHistoryFieldValue("CUR_TIME");

  timeDomain = configContainer[ZONE_0]->GetTimeDomain();


  /*--- Check whether the inner solver has converged --- */

  if (timeDomain == NO){

    innerConvergence = outputContainer[ZONE_0]->GetConvergence();
    maxIterationsReached = innerIter+1 >= nInnerIter;

    if ((maxIterationsReached || innerConvergence) && (rank == MASTER_NODE)) {
      cout << "\n----------------------------- Solver Exit -------------------------------" << endl;
      if (outputContainer[ZONE_0]->GetConvergenceInterrupted())
        cout << "Interrupt signal received, exiting before the convergence criteria were satisfied." << endl;
      else if (innerConvergence) cout << "All convergence criteria satisfied." << endl;
      else cout << "\nMaximum number of iterations reached (ITER = " << nInnerIter << ") before convergence." << endl;
      outputContainer[ZONE_0]->PrintConvergenceSummary();
      cout << "-------------------------------------------------------------------------" << endl;
    }

    stopCalc = maxIterationsReached || innerConvergence;
  }

  if (timeDomain == YES) {

    /*--- Check whether the outer time integration has reached the final time ---*/

    timeConvergence = GetTimeConvergence();

    finalTimeReached = curTime >= maxTime;
    maxIterationsReached = valTimeIter+1 >= nTimeIter;

    if ((finalTimeReached || maxIterationsReached || timeConvergence) && (rank == MASTER_NODE)){
      cout << "\n----------------------------- Solver Exit -------------------------------";
      if (timeConvergence) cout << "\nAll windowed time-averaged convergence criteria are fullfilled." << endl;
      if (finalTimeReached) cout << "\nMaximum time reached (MAX_TIME = " << maxTime << "s)." << endl;
      if (maxIterationsReached) cout << "\nMaximum number of time iterations reached (TIME_ITER = " << nTimeIter << ")." << endl;
      cout << "-------------------------------------------------------------------------" << endl;
    }
    stopCalc = finalTimeReached || maxIterationsReached || timeConvergence;
  }

  /*--- Reset the inner convergence --- */

  outputContainer[ZONE_0]->SetConvergence(false);

  /*--- Increase the total iteration count --- */

  iterCount += configContainer[ZONE_0]->GetInnerIter()+1;

  return stopCalc;
}

bool CSinglezoneDriver::GetTimeConvergence() const{
  SU2_ZONE_SCOPED
  return outputContainer[ZONE_0]->GetCauchyCorrectedTimeConvergence(configContainer[ZONE_0]);
}
