/*!
 * \file driver_adjoint_singlezone.cpp
 * \brief The main subroutines for driving adjoint single-zone problems.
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

#include "../../include/drivers/CDiscAdjSinglezoneDriver.hpp"
#include "../../include/output/tools/CWindowingTools.hpp"
#include "../../include/output/COutputFactory.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/iteration/CIterationFactory.hpp"
#include "../../include/iteration/CTurboIteration.hpp"
#include "../../../Common/include/toolboxes/CQuasiNewtonInvLeastSquares.hpp"


CDiscAdjSinglezoneDriver::CDiscAdjSinglezoneDriver(char* confFile,
                                                   unsigned short valNZone,
                                                   SU2_Comm mpiCommunicator) : CSinglezoneDriver(confFile,
                                                                                                 valNZone,
                                                                                                 mpiCommunicator) {


  /*--- Store the number of internal iterations that will be run by the adjoint solver ---*/
  nAdjointIter = configContainer[ZONE_0]->GetnInnerIter();

  /*--- Store the pointers ---*/
  config      = configContainer[ZONE_0];
  iteration   = iterationContainer[ZONE_0][INST_0];
  solver      = solverContainer[ZONE_0][INST_0][MESH_0];
  numerics    = numericsContainer[ZONE_0][INST_0][MESH_0];
  geometry    = geometryContainer[ZONE_0][INST_0][MESH_0];
  integration = integrationContainer[ZONE_0][INST_0];

  /*--- Store the recording state ---*/
  recordingState = RECORDING::CLEAR_INDICES;

  /*--- Initialize the direct iteration ---*/

  switch (config->GetKindSolver()) {

  case MainSolver::DISC_ADJ_EULER: case MainSolver::DISC_ADJ_NAVIER_STOKES: case MainSolver::DISC_ADJ_RANS:
  case MainSolver::DISC_ADJ_INC_EULER: case MainSolver::DISC_ADJ_INC_NAVIER_STOKES: case MainSolver::DISC_ADJ_INC_RANS:
    if (rank == MASTER_NODE)
      cout << "Direct iteration: Euler/Navier-Stokes/RANS equation." << endl;

    if (config->GetBoolTurbomachinery()) {
      directIteration = new CTurboIteration(config);
    }
    else { directIteration = CIterationFactory::CreateIteration(MainSolver::EULER, config); }

    if (config->GetKindRegime() == EnumRegime::COMPRESSIBLE) {
      directOutput = COutputFactory::CreateOutput(MainSolver::EULER, config, nDim);
    }
    else { directOutput =  COutputFactory::CreateOutput(MainSolver::INC_EULER, config, nDim); }

    mainVariables = RECORDING::SOLUTION_VARIABLES;
    if (config->GetDeformMesh()) {
      secondaryVariables = RECORDING::MESH_DEFORM;
    }
    else { secondaryVariables = RECORDING::MESH_COORDS; }
    mainSolver = ADJFLOW_SOL;
    break;

  case MainSolver::DISC_ADJ_FEM_EULER : case MainSolver::DISC_ADJ_FEM_NS : case MainSolver::DISC_ADJ_FEM_RANS :
    if (rank == MASTER_NODE)
      cout << "Direct iteration: Euler/Navier-Stokes/RANS equation." << endl;
    directIteration = CIterationFactory::CreateIteration(MainSolver::FEM_EULER, config);
    directOutput = COutputFactory::CreateOutput(MainSolver::FEM_EULER, config, nDim);
    mainVariables = RECORDING::SOLUTION_VARIABLES;
    secondaryVariables = RECORDING::MESH_COORDS;
    mainSolver = ADJFLOW_SOL;
    break;

  case MainSolver::DISC_ADJ_FEM:
    if (rank == MASTER_NODE)
      cout << "Direct iteration: elasticity equation." << endl;
    directIteration =  CIterationFactory::CreateIteration(MainSolver::FEM_ELASTICITY, config);
    directOutput = COutputFactory::CreateOutput(MainSolver::FEM_ELASTICITY, config, nDim);
    mainVariables = RECORDING::SOLUTION_VARIABLES;
    secondaryVariables = RECORDING::MESH_COORDS;
    mainSolver = ADJFEA_SOL;
    break;

  case MainSolver::DISC_ADJ_HEAT:
    if (rank == MASTER_NODE)
      cout << "Direct iteration: heat equation." << endl;
    directIteration = CIterationFactory::CreateIteration(MainSolver::HEAT_EQUATION, config);
    directOutput = COutputFactory::CreateOutput(MainSolver::HEAT_EQUATION, config, nDim);
    mainVariables = RECORDING::SOLUTION_VARIABLES;
    secondaryVariables = RECORDING::MESH_COORDS;
    mainSolver = ADJHEAT_SOL;
    break;

  default:
    break;

  }

 directOutput->PreprocessHistoryOutput(config, false);

}

CDiscAdjSinglezoneDriver::~CDiscAdjSinglezoneDriver() {
  SU2_ZONE_SCOPED

  delete directIteration;
  delete directOutput;

}

void CDiscAdjSinglezoneDriver::Preprocess(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  /*--- Set the current time iteration in the config and also in the driver
   * because the python interface doesn't offer an explicit way of doing it. ---*/

  this->timeIter = valTimeIter;
  configContainer[ZONE_0]->SetTimeIter(valTimeIter);

  /*--- Preprocess the adjoint iteration ---*/

  iteration->Preprocess(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                        solverContainer, numericsContainer, configContainer,
                        surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

  /*--- For the adjoint iteration we need the derivatives of the iteration function with
   *--- respect to the conservative variables. Since these derivatives do not change in the steady state case
   *--- we only have to record if the current recording is different from the main variables. ---*/

  if (recordingState != mainVariables){
    MainRecording();
  }

}

void CDiscAdjSinglezoneDriver::Run() {
  SU2_ZONE_SCOPED

  /*--- No need to solve anything, the tape for the main recording is empty. ---*/
  if (TrivialFunction()) {
    SetAllSolutions(ZONE_0, true, [](auto, auto) { return 0; });
    return;
  }

  CQuasiNewtonInvLeastSquares<passivedouble> fixPtCorrector;
  if (config->GetnQuasiNewtonSamples() > 1) {
    fixPtCorrector.resize(config->GetnQuasiNewtonSamples(),
                          geometryContainer[ZONE_0][INST_0][MESH_0]->GetnPoint(),
                          GetTotalNumberOfVariables(ZONE_0,true),
                          geometryContainer[ZONE_0][INST_0][MESH_0]->GetnPointDomain());

    if (timeIter != 0) GetAllSolutions(ZONE_0, true, fixPtCorrector);
  }

  for (auto adjointIter = 0ul; adjointIter < nAdjointIter; adjointIter++) {

    /*--- Initialize the adjoint of the output variables of the iteration with the adjoint solution
     *--- of the previous iteration. The values are passed to the AD tool.
     *--- Issues with iteration number should be dealt with once the output structure is in place. ---*/

    config->SetInnerIter(adjointIter);

    iteration->InitializeAdjoint(solverContainer, geometryContainer, configContainer, ZONE_0, INST_0);

    /*--- Initialize the adjoint of the objective function with 1.0. ---*/

    SetAdjObjFunction();

    /*--- Interpret the stored information by calling the corresponding routine of the AD tool. ---*/

    AD::ComputeAdjoint();

    /*--- Extract the computed adjoint values of the input variables and store them for the next iteration. ---*/

    iteration->IterateDiscAdj(geometryContainer, solverContainer,
                              configContainer, ZONE_0, INST_0, false);

    /*--- Monitor the pseudo-time ---*/

    stopCalc = iteration->Monitor(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                                  solverContainer, numericsContainer, configContainer,
                                  surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

    /*--- Clear the stored adjoint information to be ready for a new evaluation. ---*/

    AD::ClearAdjoints();

    /*--- Output files for steady state simulations. ---*/

    if (!config->GetTimeDomain()) {
      iteration->Output(outputContainer[ZONE_0], geometryContainer, solverContainer,
                        configContainer, adjointIter, false, ZONE_0, INST_0);
    }

    if (stopCalc) break;

    /*--- Correct the solution with the quasi-Newton approach. ---*/

    if (fixPtCorrector.size()) {
      GetAllSolutions(ZONE_0, true, fixPtCorrector.FPresult());
      SetAllSolutions(ZONE_0, true, fixPtCorrector.Compute());
    }

  }

}

void CDiscAdjSinglezoneDriver::Postprocess() {
  SU2_ZONE_SCOPED

  switch(config->GetKindSolver())
  {
    case MainSolver::DISC_ADJ_EULER :     case MainSolver::DISC_ADJ_NAVIER_STOKES :     case MainSolver::DISC_ADJ_RANS :
    case MainSolver::DISC_ADJ_INC_EULER : case MainSolver::DISC_ADJ_INC_NAVIER_STOKES : case MainSolver::DISC_ADJ_INC_RANS :
    case MainSolver::DISC_ADJ_HEAT :

      /*--- Compute the geometrical sensitivities ---*/
      SecondaryRecording();
      break;

    case MainSolver::DISC_ADJ_FEM :

      /*--- Compute the geometrical sensitivities ---*/
      SecondaryRecording();

      iteration->Postprocess(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                             solverContainer, numericsContainer, configContainer,
                             surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);
      break;

    default:
      break;

  }//switch

}

void CDiscAdjSinglezoneDriver::SetRecording(RECORDING kindRecording){
  SU2_ZONE_SCOPED

  AD::Reset();

  /*--- Prepare for recording by resetting the solution to the initial converged solution. ---*/

  for (unsigned short iSol=0; iSol < MAX_SOLS; iSol++) {
    for (unsigned short iMesh = 0; iMesh <= configContainer[ZONE_0]->GetnMGLevels(); iMesh++) {
      auto solver = solverContainer[ZONE_0][INST_0][iMesh][iSol];
      if (solver && solver->GetAdjoint()) {
        SU2_OMP_PARALLEL_(if (solver->GetHasHybridParallel()))
        solver->SetRecording(geometryContainer[ZONE_0][INST_0][iMesh], configContainer[ZONE_0]);
        END_SU2_OMP_PARALLEL
      }
    }
  }

  if (rank == MASTER_NODE) {
    cout << "\n-------------------------------------------------------------------------\n";
    switch(kindRecording) {
    case RECORDING::CLEAR_INDICES: cout << "Clearing the computational graph." << endl; break;
    case RECORDING::MESH_COORDS:   cout << "Storing computational graph wrt MESH COORDINATES." << endl; break;
    case RECORDING::SOLUTION_VARIABLES:
      cout << "Direct iteration to store the primal computational graph.\n";
      cout << "Computing residuals to check the convergence of the direct problem." << endl; break;
    default: break;
    }
  }

  /*---Enable recording and register input of the iteration --- */

  if (kindRecording != RECORDING::CLEAR_INDICES){

    AD::StartRecording();

    iteration->RegisterInput(solverContainer, geometryContainer, configContainer, ZONE_0, INST_0, kindRecording);
  }

  /*--- Set the dependencies of the iteration ---*/

  iteration->SetDependencies(solverContainer, geometryContainer, numericsContainer, configContainer, ZONE_0,
                             INST_0, kindRecording);

  /*--- Do one iteration of the direct solver ---*/

  DirectRun(kindRecording);

  /*--- Store the recording state ---*/

  recordingState = kindRecording;

  /*--- Register Output of the iteration ---*/

  iteration->RegisterOutput(solverContainer, geometryContainer, configContainer, ZONE_0, INST_0);

  /*--- Extract the objective function and store it --- */

  SetObjFunction();

  if (rank == MASTER_NODE &&
      (kindRecording == RECORDING::SOLUTION_VARIABLES || (TrivialFunction() && kindRecording == RECORDING::MESH_COORDS))) {
    cout << "\nObjective function value: " << std::setprecision(configContainer[ZONE_0]->GetOutputPrecision()) << objFunc;
    cout << "\n-------------------------------------------------------------------------\n" << endl;
  }

  if (kindRecording != RECORDING::CLEAR_INDICES && configContainer[ZONE_0]->GetWrtADStatistics()) {
    AD::PrintStatistics(SU2_MPI::GetComm(), rank == MASTER_NODE);
  }

  AD::StopRecording();

}

void CDiscAdjSinglezoneDriver::SetAdjObjFunction(){
  SU2_ZONE_SCOPED
  su2double seeding = 1.0;

  if (config->GetTimeDomain()) {
    const auto iterAvgObj = config->GetIterAvgObjective();
    if (timeIter < iterAvgObj) {
      /*--- Default behavior when no window is chosen is to use Square-Windowing, i.e. the numerator equals 1.0 ---*/
      auto windowEvaluator = CWindowingTools();
      const su2double weight = windowEvaluator.GetWndWeight(config->GetKindWindow(), timeIter, iterAvgObj - 1);
      seeding = weight / iterAvgObj;
    }
    else {
      seeding = 0.0;
    }
  }
  if (rank == MASTER_NODE) {
    SU2_TYPE::SetDerivative(objFunc, SU2_TYPE::GetValue(seeding));
  } else {
    SU2_TYPE::SetDerivative(objFunc, 0.0);
  }
}

void CDiscAdjSinglezoneDriver::SetObjFunction(){
  SU2_ZONE_SCOPED

  objFunc = 0.0;

  /*--- Specific scalar objective functions ---*/

  switch (config->GetKindSolver()) {
  case MainSolver::DISC_ADJ_INC_EULER:       case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:      case MainSolver::DISC_ADJ_INC_RANS:
  case MainSolver::DISC_ADJ_EULER:           case MainSolver::DISC_ADJ_NAVIER_STOKES:          case MainSolver::DISC_ADJ_RANS:
  case MainSolver::DISC_ADJ_FEM_EULER:       case MainSolver::DISC_ADJ_FEM_NS:                 case MainSolver::DISC_ADJ_FEM_RANS:

    /*--- Surface based obj. function ---*/

    directOutput->SetHistoryOutput(geometry, solver, config, config->GetTimeIter(),
                                     config->GetOuterIter(), config->GetInnerIter());
    objFunc += solver[FLOW_SOL]->GetTotalComboObj();
    break;

  case MainSolver::DISC_ADJ_HEAT:
    directOutput->SetHistoryOutput(geometry, solver, config, config->GetTimeIter(),
                                     config->GetOuterIter(), config->GetInnerIter());
    objFunc = solver[HEAT_SOL]->GetTotalComboObj();
    break;

  case MainSolver::DISC_ADJ_FEM:
    solver[FEA_SOL]->Postprocessing(geometry, config, numericsContainer[ZONE_0][INST_0][MESH_0][FEA_SOL], true);

    directOutput->SetHistoryOutput(geometry, solver, config, config->GetTimeIter(),
                                   config->GetOuterIter(), config->GetInnerIter());
    objFunc = solver[FEA_SOL]->GetTotalComboObj();
    break;

  default:
    break;
  }

  if (rank == MASTER_NODE){
    AD::RegisterOutput(objFunc);
  }

}

void CDiscAdjSinglezoneDriver::DirectRun(RECORDING kindRecording){
  SU2_ZONE_SCOPED

  /*--- Mesh movement ---*/

  directIteration->SetMeshDeformation(geometryContainer[ZONE_0][INST_0], solver, numerics, config, kindRecording);

  /*--- Zone preprocessing ---*/

  directIteration->Preprocess(directOutput, integrationContainer, geometryContainer, solverContainer, numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

  /*--- Iterate the direct solver ---*/

  directIteration->Iterate(directOutput, integrationContainer, geometryContainer, solverContainer, numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

  /*--- Postprocess the direct solver ---*/

  directIteration->Postprocess(directOutput, integrationContainer, geometryContainer, solverContainer, numericsContainer, configContainer, surfaceMovement, gridMovement, ffdBox, ZONE_0, INST_0);

  /*--- Print the direct residual to screen ---*/

  PrintDirectResidual(kindRecording);

}

void CDiscAdjSinglezoneDriver::MainRecording(){
  SU2_ZONE_SCOPED

  /*--- We know this function only depends on the secondary variables, hence skip the main recording. ---*/

  if (TrivialFunction()) {
    if (rank == MASTER_NODE) {
      cout << "Trivial objective function, skipping the solution of the adjoint equations." << endl;
    }
    return;
  }

  /*--- SetRecording stores the computational graph on one iteration of the direct problem. Calling it with
   *    RECORDING::CLEAR_INDICES as argument ensures that all information from a previous recording is removed. ---*/

  SetRecording(RECORDING::CLEAR_INDICES);

  /*--- Store the computational graph of one direct iteration with the solution variables as input. ---*/

  SetRecording(mainVariables);

}

void CDiscAdjSinglezoneDriver::SecondaryRecording(){
  SU2_ZONE_SCOPED
  /*--- SetRecording stores the computational graph on one iteration of the direct problem. Calling it with
   *    RECORDING::CLEAR_INDICES as argument ensures that all information from a previous recording is removed. ---*/

  SetRecording(RECORDING::CLEAR_INDICES);

  /*--- Store the computational graph of one direct iteration with the secondary variables as input. ---*/

  SetRecording(secondaryVariables);

  /*--- Initialize the adjoint of the output variables of the iteration with the adjoint solution
   *    of the current iteration. The values are passed to the AD tool. ---*/

  iteration->InitializeAdjoint(solverContainer, geometryContainer, configContainer, ZONE_0, INST_0);

  /*--- Initialize the adjoint of the objective function with 1.0. ---*/

  SetAdjObjFunction();

  /*--- Interpret the stored information by calling the corresponding routine of the AD tool. ---*/

  AD::ComputeAdjoint();

  /*--- Extract the computed sensitivity values. ---*/

  if (secondaryVariables == RECORDING::MESH_COORDS) {
    solver[mainSolver]->SetSensitivity(geometry, config);
  }
  else { // MESH_DEFORM
    solver[ADJMESH_SOL]->SetSensitivity(geometry, config, solver[mainSolver]);
  }

  /*--- Clear the stored adjoint information to be ready for a new evaluation. ---*/

  AD::ClearAdjoints();

}
