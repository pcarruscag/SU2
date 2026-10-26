/*!
 * \file CDiscAdjMultizoneDriver.cpp
 * \brief The main subroutines for driving adjoint multi-zone problems
 * \author O. Burghardt, P. Gomes, T. Albring, R. Sanchez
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

#include "../../include/drivers/CDiscAdjMultizoneDriver.hpp"
#include "../../include/solvers/CFEASolver.hpp"
#include "../../include/output/COutputFactory.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/iteration/CIterationFactory.hpp"
#include "../../../Common/include/linear_algebra/CPreconditioner.hpp"
#include "../../../Common/include/linear_algebra/CMatrixVectorProduct.hpp"

namespace {
#ifdef CODI_FORWARD_TYPE
using Scalar = su2double;
#else
using Scalar = passivedouble;
#endif

class AdjointProduct : public CMatrixVectorProduct<Scalar> {
 public:
  CDiscAdjMultizoneDriver* const driver;
  const unsigned short iZone = 0;
  mutable unsigned long iInnerIter = 0;

  AdjointProduct(CDiscAdjMultizoneDriver* d, unsigned short i) : driver(d), iZone(i) {}

  inline void operator()(const CSysVector<Scalar>& u, CSysVector<Scalar>& v) const override {
    driver->SetAllSolutions(iZone, true, u);
    driver->Iterate(iZone, iInnerIter, true);
    driver->GetAllSolutions(iZone, true, v);
    v -= u;
    ++iInnerIter;
  }
};

class Identity : public CPreconditioner<Scalar> {
 public:
  inline bool IsIdentity() const override { return true; }
  inline void operator()(const CSysVector<Scalar>& u, CSysVector<Scalar>& v) const override { v = u; }
};
}  // namespace

CDiscAdjMultizoneDriver::CDiscAdjMultizoneDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator)

    : CMultizoneDriver(confFile, valNZone, mpiCommunicator) {
  SU2_ZONE_SCOPED

  directNInst.resize(nZone, 1);
  nInnerIter.resize(nZone);

  for (iZone = 0; iZone < nZone; iZone++) nInnerIter[iZone] = configContainer[iZone]->GetnInnerIter();

  hasDeformation.resize(nZone) = false;

  fixPtCorrector.resize(nZone);
  linSolver.resize(nZone);
  adjRHS.resize(nZone);
  adjSol.resize(nZone);

  directIteration = new CIteration**[nZone];
  directOutput = new COutput*[nZone];

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Instantiate a direct iteration for each zone. ---*/

    directIteration[iZone] = new CIteration*[directNInst[iZone]];

    for (iInst = 0; iInst < directNInst[iZone]; iInst++) {
      switch (configContainer[iZone]->GetKindSolver()) {
        case MainSolver::DISC_ADJ_EULER:
        case MainSolver::DISC_ADJ_NAVIER_STOKES:
        case MainSolver::DISC_ADJ_RANS:
          directIteration[iZone][iInst] = CIterationFactory::CreateIteration(MainSolver::EULER, configContainer[iZone]);
          break;
        case MainSolver::DISC_ADJ_INC_EULER:
        case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
        case MainSolver::DISC_ADJ_INC_RANS:
          directIteration[iZone][iInst] =
              CIterationFactory::CreateIteration(MainSolver::INC_EULER, configContainer[iZone]);
          break;
        case MainSolver::DISC_ADJ_HEAT:
          directIteration[iZone][iInst] =
              CIterationFactory::CreateIteration(MainSolver::HEAT_EQUATION, configContainer[iZone]);
          break;
        case MainSolver::DISC_ADJ_FEM:
          directIteration[iZone][iInst] =
              CIterationFactory::CreateIteration(MainSolver::FEM_ELASTICITY, configContainer[iZone]);
          break;
        default:
          SU2_MPI::Error("There is no discrete adjoint functionality for one of the specified solvers yet.",
                         CURRENT_FUNCTION);
      }
    }

    /*--- Instantiate a direct output to get the results of each direct zone. ---*/

    switch (configContainer[iZone]->GetKindSolver()) {
      case MainSolver::DISC_ADJ_EULER:
      case MainSolver::DISC_ADJ_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_RANS:
        directOutput[iZone] = COutputFactory::CreateOutput(MainSolver::EULER, configContainer[iZone], nDim);
        break;
      case MainSolver::DISC_ADJ_INC_EULER:
      case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_INC_RANS:
        directOutput[iZone] = COutputFactory::CreateOutput(MainSolver::INC_EULER, configContainer[iZone], nDim);
        break;
      case MainSolver::DISC_ADJ_HEAT:
        directOutput[iZone] = COutputFactory::CreateOutput(MainSolver::HEAT_EQUATION, configContainer[iZone], nDim);
        break;
      case MainSolver::DISC_ADJ_FEM:
        directOutput[iZone] = COutputFactory::CreateOutput(MainSolver::FEM_ELASTICITY, configContainer[iZone], nDim);
        break;
      default:
        directOutput[iZone] = nullptr;
        break;
    }

    directOutput[iZone]->PreprocessHistoryOutput(configContainer[iZone], false);
  }
}

CDiscAdjMultizoneDriver::~CDiscAdjMultizoneDriver() {
  SU2_ZONE_SCOPED

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < directNInst[iZone]; iInst++) {
      delete directIteration[iZone][iInst];
    }
    delete[] directIteration[iZone];
    delete directOutput[iZone];
  }

  delete[] directIteration;
  delete[] directOutput;
}

void CDiscAdjMultizoneDriver::Preprocess(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  const bool timeDomain = driverConfig->GetTimeDomain();

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Set current time iteration ---*/
    configContainer[iZone]->SetTimeIter(valTimeIter);

    if (timeDomain)
      configContainer[iZone]->SetPhysicalTime(static_cast<su2double>(valTimeIter) *
                                              configContainer[iZone]->GetDeltaUnstTimeND());
    else
      configContainer[iZone]->SetPhysicalTime(0.0);

    /*--- Preprocess the iteration of each zone. ---*/

    iterationContainer[iZone][INST_0]->Preprocess(outputContainer[iZone], integrationContainer, geometryContainer,
                                                  solverContainer, numericsContainer, configContainer, surfaceMovement,
                                                  gridMovement, ffdBox, iZone, INST_0);
  }

  if (valTimeIter) {
    /*--- Reset cross-terms before new time iterations. ---*/
    for (auto& matOfMat : crossTerms)
      for (auto& vecOfMat : matOfMat)
        for (auto& mat : vecOfMat) mat = 0.0;

    /*--- Initialize external with dynamic contributions. ---*/
    SetExternalToDualTimeDer();
  }
}

void CDiscAdjMultizoneDriver::StartSolver() {
  SU2_ZONE_SCOPED

  /*--- Start the debug recording mode for the discrete adjoint solver. ---*/

  if (driverConfig->GetDiscreteAdjointDebug()) {
    if (rank == MASTER_NODE) {
      cout << "\nSU2_CFD_AD is compiled for debug mode recording. To resume the discrete adjoint solver, adjust "
              "-Dcodi-tape (-Dcodi-tape=JacobianLinear by default) and recompile."
           << endl;
    }
    Preprocess(0);
    TapeTest();
    return;
  }

  const bool timeDomain = driverConfig->GetTimeDomain();

  /*--- Main external loop of the solver. Runs for the number of time steps required. ---*/

  if (rank == MASTER_NODE) {
    cout << "\n------------------------------ Begin Solver -----------------------------" << endl;

    cout << "\nSimulation Run using the Discrete Adjoint Multizone Driver" << endl;

    if (timeDomain) cout << "The simulation will run for " << driverConfig->GetnTimeIter() << " time steps." << endl;
  }

  /*--- General setup. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    wrtSolFreq = min(wrtSolFreq, configContainer[iZone]->GetVolumeOutputFrequency(0));

    /*--- Set BGS_Solution_k to Solution, this is needed to restart
     * correctly as the first OF gradient will overwrite the solution. ---*/

    SetBGSSolutionKToSolution(iZone);

    /*--- Prepare Krylov or quasi-Newton methods. ---*/

    const auto nPoint = geometryContainer[iZone][INST_0][MESH_0]->GetnPoint();
    const auto nPointDomain = geometryContainer[iZone][INST_0][MESH_0]->GetnPointDomain();
    const auto nVar = GetTotalNumberOfVariables(iZone, true);

    if (configContainer[iZone]->GetNewtonKrylov() &&
        configContainer[iZone]->GetnQuasiNewtonSamples() >= KRYLOV_MIN_ITERS) {
      adjRHS[iZone].Initialize(nPoint, nPointDomain, nVar, nullptr);
      adjSol[iZone].Initialize(nPoint, nPointDomain, nVar, nullptr);
      linSolver[iZone].SetToleranceType(LinearToleranceType::RELATIVE);
    } else if (configContainer[iZone]->GetnQuasiNewtonSamples() > 1) {
      fixPtCorrector[iZone].resize(configContainer[iZone]->GetnQuasiNewtonSamples(), nPoint, nVar, nPointDomain);
    }
  }

  /*--- Size and initialize the matrix of cross-terms. ---*/

  InitializeCrossTerms();

  /*--- Run time iterations. ---*/

  while (timeIter < driverConfig->GetnTimeIter()) {
    Preprocess(timeIter);

    Run();

    timeIter++;
  }
}

void CDiscAdjMultizoneDriver::TapeTest() {
  SU2_ZONE_SCOPED

  if (nZone > 100) {
    SU2_MPI::Error("The tape debug mode tag system is limited to a maximum zone number of 100.", CURRENT_FUNCTION);
  }

  if (rank == MASTER_NODE) {
    cout << "\n---------------------------- Start Debug Run ----------------------------" << endl;
  }

  int totalErrors = 0;

  /*--- Errors are reported to an instance of AD::DebugControl that holds an error counter, a pointer to
   *    an error log file and configurations determined by the TAPE_DEBUG_OPTION settings. ---*/
  AD::DebugControl debugControl;

  /*--- Set a pointer to the current status internally in the AD structure. ---*/
  AD::SetDebugControl(&debugControl);

  /*--- Set the callback function that handles the event of a tag mismatch on the tape. ---*/
  AD::ActivateTagErrorCallback();

  /*--- For multizone cases (nZone > 1), we use zone-specific tags. ---*/
  if (nZone > 1) {
    AD::SetTapeDebugOption(AD::TapeDebugOption::MULTIZONE_TAGS);
  }

  /*--- Set the default tag mismatch callback (consider every mismatch an error). ---*/
  AD::SetTapeDebugOption(AD::TapeDebugOption::ACTIVATE_ALL_ERRORS);

  // Make this a config option?
  // AD::SetTapeDebugOption(AD::TAPE_DEBUG_OPTION::ALLOW_ALL_ZONES);

  /*--- Reset the error counter and set the error log file (each process writes its own). ---*/
  AD::ResetErrorCounter(debugControl);
  std::ofstream out("debug_run_process" + to_string(rank) + ".out");
  AD::SetDebugReportFile(debugControl, &out);

  /*--- This recording will assign an initial, zone-specific tag to each registered variable.
   *    During the recording, each dependent variable will be assigned the same tag. ---*/

  out << "-----------------------------------------------------------------------------------------" << std::endl;
  out << "INITIAL recording." << std::endl;
  out << "Errors appearing in this recording are most likely preaccumulation errors (preaccumulation tag: 1337).\n"
      << std::endl;

  AD::SetTapeDebugOption(AD::TapeDebugOption::INIT_RUN);

  if (driverConfig->GetADCheckTapeType() == CheckTapeType::OBJECTIVE_FUNCTION) {
    if (driverConfig->GetADCheckTapeVariables() == CheckTapeVariables::MESH_COORDINATES) {
      if (rank == MASTER_NODE) cout << "\nChecking OBJECTIVE_FUNCTION_TAPE for MESH_COORDINATES." << endl;
      SetRecording(RECORDING::MESH_COORDS, KindTape::OBJECTIVE_FUNCTION_TAPE, ZONE_0);
    } else {
      if (rank == MASTER_NODE) cout << "\nChecking OBJECTIVE_FUNCTION_TAPE for SOLVER_VARIABLES." << endl;
      SetRecording(RECORDING::SOLUTION_VARIABLES, KindTape::OBJECTIVE_FUNCTION_TAPE, ZONE_0);
    }
  } else {
    if (driverConfig->GetADCheckTapeVariables() == CheckTapeVariables::MESH_COORDINATES) {
      if (rank == MASTER_NODE) cout << "\nChecking FULL_SOLVER_TAPE for MESH_COORDINATES." << endl;
      SetRecording(RECORDING::MESH_COORDS, KindTape::FULL_SOLVER_TAPE, ZONE_0);
    } else {
      if (rank == MASTER_NODE) cout << "\nChecking FULL_SOLVER_TAPE for SOLVER_VARIABLES." << endl;
      SetRecording(RECORDING::SOLUTION_VARIABLES, KindTape::FULL_SOLVER_TAPE, ZONE_0);
    }
  }

  /*--- Gather errors from all ranks from the initial recording (e.g. preaccumulation errors). ---*/
  totalErrors = TapeTestGatherErrors(debugControl);
  AD::ResetErrorCounter(debugControl);

  /*--- This recording repeats the initial recording with a different tag.
   *    If a variable was used before it became dependent on the inputs, this variable will still carry the tag
   *    from the initial recording and a mismatch with the "check" recording tag will throw an error.
   *    In such a case, a possible reason could be that such a variable is set by a post-processing routine while
   *    for a mathematically correct recording this dependency must be included earlier. ---*/

  out << "-------------------------------------------------------------------------------------------------"
      << std::endl;
  out << "IZONE = " << iZone << ", SECOND recording." << std::endl;
  out << "Errors appearing hereafter are most likely mathematical errors (e.g. check for circular dependencies)."
      << std::endl;

  AD::SetTapeDebugOption(AD::TapeDebugOption::CHECK_RUN);

  /*--- We ignore preaccumulation mismatches during the second recording as they have already been reported. ---*/
  AD::SetTapeDebugOption(AD::TapeDebugOption::ALLOW_PREACC);

  if (driverConfig->GetADCheckTapeType() == CheckTapeType::OBJECTIVE_FUNCTION) {
    if (driverConfig->GetADCheckTapeVariables() == CheckTapeVariables::MESH_COORDINATES)
      SetRecording(RECORDING::MESH_COORDS, KindTape::OBJECTIVE_FUNCTION_TAPE, ZONE_0);
    else
      SetRecording(RECORDING::SOLUTION_VARIABLES, KindTape::OBJECTIVE_FUNCTION_TAPE, ZONE_0);
  } else {
    if (driverConfig->GetADCheckTapeVariables() == CheckTapeVariables::MESH_COORDINATES)
      SetRecording(RECORDING::MESH_COORDS, KindTape::FULL_SOLVER_TAPE, ZONE_0);
    else
      SetRecording(RECORDING::SOLUTION_VARIABLES, KindTape::FULL_SOLVER_TAPE, ZONE_0);
  }
  totalErrors += TapeTestGatherErrors(debugControl);

  if (rank == MASTER_NODE) {
    cout << "\n------------------------- Tape Test Run Summary -------------------------" << endl;
    cout << "\nTotal number of tape inconsistencies: " << totalErrors << endl;
    cout << "\n--------------------------- End Tape Test Run ---------------------------" << endl;
  }
}

int CDiscAdjMultizoneDriver::TapeTestGatherErrors(AD::DebugControl& debugControl) const {
  SU2_ZONE_SCOPED

  int numErrors = AD::GetErrorCount(debugControl);
  int totalErrors = 0;
  std::vector<int> processError(size);
  SU2_MPI::Allreduce(&numErrors, &totalErrors, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Gather(&numErrors, 1, MPI_INT, processError.data(), 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

  if (rank == MASTER_NODE) {
    std::cout << "\nTotal number of detected tape inconsistencies: " << totalErrors << std::endl;
    if (totalErrors > 0 && size > 1) {
      std::cout << "\n";
      for (int irank = 0; irank < size; irank++) {
        std::cout << "Number of inconsistencies from process " << irank << ": " << processError[irank] << std::endl;
      }
    }
  }
  return totalErrors;
}

bool CDiscAdjMultizoneDriver::Iterate(unsigned short iZone, unsigned long iInnerIter, bool krylovMode) {
  SU2_ZONE_SCOPED

  configContainer[iZone]->SetInnerIter(iInnerIter);

  /*--- Evaluate the tape section belonging to solvers in iZone.
   *    Only evaluate TRANSFER terms on the last iteration or after convergence. ---*/

  evalTransfer = (evalTransfer || (iInnerIter == nInnerIter[iZone] - 1)) && !krylovMode;

  ComputeAdjoints(iZone, evalTransfer);

  /*--- Extracting adjoints for solvers in iZone w.r.t. to outputs in iZone (diagonal part). ---*/

  iterationContainer[iZone][INST_0]->IterateDiscAdj(geometryContainer, solverContainer, configContainer, iZone, INST_0,
                                                    false);

  /*--- Use QN driver to improve the solution. ---*/

  if (fixPtCorrector[iZone].size()) {
    GetAllSolutions(iZone, true, fixPtCorrector[iZone].FPresult());
    fixPtCorrector[iZone].Compute();
    if (iInnerIter) SetAllSolutions(iZone, true, fixPtCorrector[iZone]);
  }

  /*--- This is done explicitly here for multizone cases, only in inner iterations and not when
   *    extracting cross terms so that the adjoint residuals in each zone still make sense. ---*/

  if (!krylovMode) SetSolutionOldToSolution(iZone);

  /*--- Print out the convergence data to screen and history file. ---*/

  return iterationContainer[iZone][INST_0]->Monitor(outputContainer[iZone], integrationContainer, geometryContainer,
                                                    solverContainer, numericsContainer, configContainer,
                                                    surfaceMovement, gridMovement, ffdBox, iZone, INST_0);
}

void CDiscAdjMultizoneDriver::KrylovInnerIters(unsigned short iZone) {
  SU2_ZONE_SCOPED

  /*--- Use FGMRES to solve the adjoint system, the RHS is -External,
   * the solution are the iZone adjoint variables + External,
   * Recall that External also contains the OF gradient. ---*/

  GetAdjointRHS(iZone, adjRHS[iZone]);

  AddExternalToSolution(iZone);

  GetAllSolutions(iZone, true, adjSol[iZone]);

  const bool monitor = configContainer[iZone]->GetWrtZoneConv();
  const auto product = AdjointProduct(this, iZone);

  /*--- Manipulate the screen output frequency to avoid printing garbage. ---*/
  const auto wrtFreq = configContainer[iZone]->GetScreenWrtFreq(2);
  configContainer[iZone]->SetScreenWrtFreq(2, nInnerIter[iZone]);
  linSolver[iZone].SetMonitoringFrequency(wrtFreq);

  Scalar eps = 1.0;
  for (auto totalIter = nInnerIter[iZone]; totalIter >= KRYLOV_MIN_ITERS && eps > krylovTol;) {
    Scalar epsL = 0.0;
    Scalar tolL = krylovTol / eps;
    auto iter = min(totalIter - 2ul, configContainer[iZone]->GetnQuasiNewtonSamples() - 2ul);
    iter = linSolver[iZone].FGCRODRLinSolver(adjRHS[iZone], adjSol[iZone], product, Identity(), tolL, iter, epsL,
                                             monitor, configContainer[iZone], FgcrodrMode::SAME_MAT, iter);
    totalIter -= iter + 1;
    eps *= epsL;
  }

  /*--- Store the solution and restore user settings. ---*/
  SetAllSolutions(iZone, true, adjSol[iZone]);
  configContainer[iZone]->SetScreenWrtFreq(2, wrtFreq);

  /*--- Set the old solution such that iterating gives meaningful residuals. ---*/
  adjSol[iZone] += adjRHS[iZone];
  SetAllSolutionsOld(iZone, true, adjSol[iZone]);

  /*--- Iterate to evaluate cross terms and residuals, this cannot happen within GMRES
   * because the vectors it multiplies by the Jacobian are not the actual solution. ---*/
  evalTransfer = true;
  Iterate(iZone, product.iInnerIter);

  /*--- Set the solution as obtained from GMRES, otherwise it would be GMRES+Iterate once.
   * This is set without the "External" (by adding RHS above) so that it can be added
   * again in the next outer iteration with new contributions from other zones. ---*/
  SetAllSolutions(iZone, true, adjSol[iZone]);
}

void CDiscAdjMultizoneDriver::Run() {
  SU2_ZONE_SCOPED

  const unsigned long nOuterIter = driverConfig->GetnOuterIter();
  const bool timeDomain = driverConfig->GetTimeDomain();
  driverConfig->SetStartTime(SU2_MPI::Wtime());

  /*--- Temporary warning because we need to test writing intermediate output to file (requires re-recording). ---*/
  for (iZone = 0; iZone < nZone; iZone++) {
    for (auto iVolumeFreq = 0; iVolumeFreq < configContainer[iZone]->GetnVolumeOutputFrequencies(); iVolumeFreq++) {
      if (!timeDomain && configContainer[iZone]->GetVolumeOutputFrequency(iVolumeFreq) < nOuterIter) {
        if (rank == MASTER_NODE) {
          cout << "\nWARNING (iZone = " << iZone
               << "): "
                  "Writing out restart files during solver iterations is not tested for the discrete adjoint multizone "
                  "solver.\n"
                  "It is recommended to remove OUTPUT_WRT_FREQ from the config file, output files will be written when "
                  "solver finalizes."
               << std::endl;
        }
        break;
      }
    }
  }

  /*--- If the gradient of the objective function is 0 so are the adjoint variables.
   * Unless in unsteady problems where there are other contributions to the RHS. ---*/

  const auto zeroGrad = EvaluateObjectiveFunctionGradient();

  if (zeroGrad && !timeDomain) {
    if (rank == MASTER_NODE) {
      cout << "\nThe gradient of the objective function is numerically 0.";
      cout << "\nThis implies that the adjoint variables are also 0.\n\n";
    }
    EvaluateSensitivities(0, true);
    return;
  }

  /*--- Loop over the number of outer iterations. ---*/

  for (unsigned long iOuterIter = 0, valStopCalc = false; !valStopCalc; iOuterIter++) {
    driverConfig->SetOuterIter(iOuterIter);

    for (iZone = 0; iZone < nZone; iZone++) configContainer[iZone]->SetOuterIter(iOuterIter);

    /*--- For the adjoint iteration we need the derivatives of the iteration function with
     *    respect to the state (and possibly the mesh coordinate) variables.
     *    Since these derivatives do not change in the steady state case we only have to record
     *    if the current recording is different from them.
     *
     *    To set the tape appropriately, the following recording methods are provided:
     *    (1) CLEAR_INDICES: All information from a previous recording is removed.
     *    (2) SOLUTION_VARIABLES: State variables of all solvers in a zone as input.
     *    (3) MESH_COORDS / MESH_DEFORM: Mesh coordinates as input.
     *    (4) SOLUTION_AND_MESH: Mesh coordinates and state variables as input.
     *
     *    By default, all (state and mesh coordinate variables) will be declared as output,
     *    since it does not change the computational effort, just the memory consumption of the tape. ---*/

    /*--- If we want to set up zone-specific tapes (retape), we do not need to record
     *    here. Otherwise, the whole tape of a coupled run will be created. ---*/

    if (recordingState != RECORDING::SOLUTION_VARIABLES) {
      SetRecording(RECORDING::CLEAR_INDICES, KindTape::FULL_SOLVER_TAPE, ZONE_0);
      SetRecording(RECORDING::SOLUTION_VARIABLES, KindTape::FULL_SOLVER_TAPE, ZONE_0);
    }

    /*-- Start loop over zones. ---*/

    for (iZone = 0; iZone < nZone; iZone++) {
      configContainer[iZone]->SetStartTime(SU2_MPI::Wtime());

      /*--- Start inner iterations from where we stopped in previous outer iteration. ---*/

      SetSolutionToBGSSolutionK(iZone);

      /*--- Inner loop to allow for multiple adjoint updates with respect to solvers in iZone. ---*/

      const bool restart = configContainer[iZone]->GetRestart();
      const bool noRestart = (iOuterIter > 0) || !restart;
      evalTransfer = false;

      /*--- Reset QN driver for new inner iterations. ---*/

      if (fixPtCorrector[iZone].size()) {
        fixPtCorrector[iZone].Reset();
        if (restart && (iOuterIter == 1)) GetAllSolutions(iZone, true, fixPtCorrector[iZone]);
      }

      if (!configContainer[iZone]->GetNewtonKrylov() || !noRestart || nInnerIter[iZone] < KRYLOV_MIN_ITERS) {
        /*--- Regular fixed-point, possibly with quasi-Newton method. ---*/

        for (unsigned long iInnerIter = 0; iInnerIter < nInnerIter[iZone]; iInnerIter++) {
          /*--- Add off-diagonal contribution (including the OF gradient) to Solution. ---*/

          if (noRestart || (iInnerIter > 0)) {
            AddExternalToSolution(iZone);
          } else {
            /*--- If we restarted, Solution already has all contributions,
             *    we run only one inner iter to compute the cross terms. ---*/
            evalTransfer = true;
          }

          const bool converged = Iterate(iZone, iInnerIter);

          if (evalTransfer) break;

          evalTransfer = converged;
        }
      } else {
        /*--- Use Krylov method to drive inner iterations of this zone. ---*/

        KrylovInnerIters(iZone);
      }

      /*--- Off-diagonal (coupling term) BGS update. ---*/

      for (unsigned short jZone = 0; jZone < nZone; jZone++) {
        if (jZone != iZone && interfaceContainer[jZone][iZone] != nullptr) {
          /*--- Extracting adjoints for solvers in jZone w.r.t. to the output of all solvers in iZone,
           *    that is, for the cases iZone != jZone we are evaluating cross derivatives between zones. ---*/

          configContainer[jZone]->SetInnerIter(0);
          iterationContainer[jZone][INST_0]->IterateDiscAdj(geometryContainer, solverContainer, configContainer, jZone,
                                                            INST_0, true);

          /*--- Extract the cross-term performing a relaxed update of it and of the sum (External) for jZone. ---*/

          UpdateCrossTerm(iZone, jZone);
        }
      }

      /*--- Compute residual from Solution and Solution_BGS_k and update the latter. ---*/

      SetResidualBGS(iZone);
      SetBGSSolutionKToSolution(iZone);
    }

    /*--- Set the multizone output. ---*/

    driverOutput->SetMultizoneHistoryOutput(outputContainer, configContainer, driverConfig, timeIter, iOuterIter);

    /*--- Check for convergence. ---*/

    valStopCalc = driverOutput->GetConvergence() || (iOuterIter == nOuterIter - 1) ||
                  ((nZone == 1) && outputContainer[ZONE_0]->GetConvergence());

    /*--- Clear the stored adjoint information to be ready for a new evaluation. ---*/

    AD::ClearAdjoints();

    /*--- Compute the geometrical sensitivities and write them to file, except for timeDomain. ---*/

    if (timeDomain) continue;

    if (valStopCalc || ((iOuterIter % wrtSolFreq == 0) && (iOuterIter != 0)))
      EvaluateSensitivities(iOuterIter, valStopCalc);
  }

  if (timeDomain) {
    for (const auto& ls : linSolver) ls.ResetDeflation();
    EvaluateSensitivities(timeIter, (timeIter + 1) == driverConfig->GetnTimeIter());
  }
}

bool CDiscAdjMultizoneDriver::EvaluateObjectiveFunctionGradient() {
  SU2_ZONE_SCOPED

  /*--- Evaluate the objective function gradient w.r.t. the solutions of all zones. ---*/

  SetRecording(RECORDING::CLEAR_INDICES, KindTape::OBJECTIVE_FUNCTION_TAPE, ZONE_0);
  SetRecording(RECORDING::SOLUTION_VARIABLES, KindTape::OBJECTIVE_FUNCTION_TAPE, ZONE_0);
  recordingState = RECORDING::CLEAR_INDICES;

  AD::ClearAdjoints();
  SetAdjObjFunction();
  AD::ComputeAdjoint(OBJECTIVE_FUNCTION, START);

  /*--- Initialize External with the objective function gradient. ---*/

  su2double rhsNorm = 0.0;

  for (iZone = 0; iZone < nZone; iZone++) {
    iterationContainer[iZone][INST_0]->IterateDiscAdj(geometryContainer, solverContainer, configContainer, iZone,
                                                      INST_0, false);
    AddSolutionToExternal(iZone);

    for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
      auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
      if (solver && solver->GetAdjoint())
        for (unsigned short iVar = 0; iVar < solver->GetnVar(); ++iVar) rhsNorm += solver->GetResRMS(iVar);
    }
  }

  return rhsNorm < EPS;
}

void CDiscAdjMultizoneDriver::EvaluateSensitivities(unsigned long iter, bool forceWriting) {
  SU2_ZONE_SCOPED

  /*--- SetRecording stores the computational graph on one iteration of the direct problem. Calling it with NONE
   *    as argument ensures that all information from a previous recording is removed. ---*/

  SetRecording(RECORDING::CLEAR_INDICES, KindTape::FULL_SOLVER_TAPE, ZONE_0);

  /*--- Store the computational graph of one direct iteration with the mesh coordinates as input. ---*/

  SetRecording(RECORDING::MESH_COORDS, KindTape::FULL_SOLVER_TAPE, ZONE_0);

  /*--- Initialize the adjoint of the output variables of the iteration with the adjoint solution
   *    of the current iteration. The values are passed to the AD tool. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    SetSolutionToBGSSolutionK(iZone);

    AddExternalToSolution(iZone);

    iterationContainer[iZone][INST_0]->InitializeAdjoint(solverContainer, geometryContainer, configContainer, iZone,
                                                         INST_0);
  }

  /*--- Initialize the adjoint of the objective function with 1.0. ---*/

  SetAdjObjFunction();

  /*--- Interpret the stored information by calling the corresponding routine of the AD tool. ---*/

  AD::ComputeAdjoint();

  /*--- Extract the computed sensitivity values. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    auto config = configContainer[iZone];
    auto solvers = solverContainer[iZone][INST_0][MESH_0];
    auto geometry = geometryContainer[iZone][INST_0][MESH_0];

    int idxSol = -1;
    if (config->GetFluidProblem())
      idxSol = ADJFLOW_SOL;
    else if (config->GetHeatProblem())
      idxSol = ADJHEAT_SOL;
    else if (config->GetStructuralProblem())
      idxSol = ADJFEA_SOL;
    else {
      if (rank == MASTER_NODE)
        cout << "WARNING: Sensitivities not set for one of the specified discrete adjoint solvers!" << endl;
      continue;
    }

    if (hasDeformation(iZone))
      solvers[ADJMESH_SOL]->SetSensitivity(geometry, config, solvers[idxSol]);
    else
      solvers[idxSol]->SetSensitivity(geometry, config);

    iterationContainer[iZone][INST_0]->Postprocess(outputContainer[iZone], integrationContainer, geometryContainer,
                                                   solverContainer, numericsContainer, configContainer, surfaceMovement,
                                                   gridMovement, ffdBox, iZone, INST_0);
  }

  /*--- Clear the stored adjoint information to be ready for a new evaluation. ---*/

  AD::ClearAdjoints();

  /*--- Output files (CMultizoneDriver::Output uses StopCalc to force file output). ---*/

  swap(stopCalc, forceWriting);
  Output(iter);
  swap(stopCalc, forceWriting);
}

void CDiscAdjMultizoneDriver::SetRecording(RECORDING kindRecording, KindTape tapeType, unsigned short recordZone) {
  SU2_ZONE_SCOPED

  AD::Reset();

  /*--- Prepare for recording by resetting the solution to the initial converged solution. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
      for (unsigned short iMesh = 0; iMesh <= configContainer[iZone]->GetnMGLevels(); iMesh++) {
        auto solver = solverContainer[iZone][INST_0][iMesh][iSol];
        if (solver && solver->GetAdjoint()) {
          solver->SetRecording(geometryContainer[iZone][INST_0][iMesh], configContainer[iZone]);
        }
      }
    }
  }

  if (rank == MASTER_NODE) {
    cout << "\n-------------------------------------------------------------------------\n";
    switch (kindRecording) {
      case RECORDING::CLEAR_INDICES:
        cout << "Clearing the computational graph." << endl;
        break;
      case RECORDING::MESH_COORDS:
        cout << "Storing computational graph wrt MESH COORDINATES." << endl;
        break;
      case RECORDING::SOLUTION_VARIABLES:
        cout << "Storing computational graph wrt CONSERVATIVE VARIABLES.\n";
        cout << "Computing residuals to check the convergence of the direct problem." << endl;
        break;
      default:
        break;
    }
  }

  /*--- Enable recording and register input of the flow iteration (conservative variables or node coordinates) --- */

  if (kindRecording != RECORDING::CLEAR_INDICES) {
    AD::StartRecording();

    AD::PushTapePosition();  /// START

    for (iZone = 0; iZone < nZone; iZone++) {
      /*--- In multi-physics, MESH_COORDS is an umbrella term for "geometric sensitivities",
       *    if a zone has mesh deformation its recording type needs to change to MESH_DEFORM
       *    as those sensitivities are managed by the adjoint mesh solver instead. ---*/

      RECORDING typeRecording = kindRecording;

      if (hasDeformation(iZone) && (kindRecording == RECORDING::MESH_COORDS)) {
        typeRecording = RECORDING::MESH_DEFORM;
      }

      /*--- If we are in tape debug mode, set a global (but zone-specific) tag.
       *    Every variable that we register below will be initialized with this tag. ---*/
      int tag = AD::ComputeTag(iZone);
      AD::SetTag(tag);
      if (tag != 0) {
        cout << "    - register input variables with tag " << AD::GetTag() << " on zone " << iZone << "." << endl;
      }

      iterationContainer[iZone][INST_0]->RegisterInput(solverContainer, geometryContainer, configContainer, iZone,
                                                       INST_0, typeRecording);
    }
  }

  AD::PushTapePosition();  /// REGISTERED

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- If in tape debug mode, set the zone-specific tag for computations in this zone. ---*/
    AD::SetTag(AD::ComputeTag(iZone));

    iterationContainer[iZone][INST_0]->SetDependencies(solverContainer, geometryContainer, numericsContainer,
                                                       configContainer, iZone, INST_0, kindRecording);
  }

  AD::PushTapePosition();  /// DEPENDENCIES

  /*--- Extract the objective function and store it.
   *    It is necessary to include data transfer and mesh updates in this section as some functions
   *    computed in one zone depend explicitly on the variables of others through that path. --- */

  if ((tapeType == KindTape::OBJECTIVE_FUNCTION_TAPE) || (kindRecording == RECORDING::MESH_COORDS)) {
    HandleDataTransfer();
    for (iZone = 0; iZone < nZone; iZone++) {
      /*--- If in tape debug mode, set the zone-specific test tag for computations in this zone. ---*/
      AD::SetTag(AD::ComputeTag(iZone));

      if (hasDeformation(iZone)) {
        iterationContainer[iZone][INST_0]->SetDependencies(solverContainer, geometryContainer, numericsContainer,
                                                           configContainer, iZone, INST_0, kindRecording);
      }
    }
    SetObjFunction(kindRecording);
  }

  AD::PushTapePosition();  /// OBJECTIVE_FUNCTION

  if (tapeType != KindTape::OBJECTIVE_FUNCTION_TAPE) {
    /*--- We do the communication here to not differentiate wrt updated boundary data.
     *    For recording w.r.t. mesh coordinates the transfer was included before the
     *    objective function, so we do not repeat it here. ---*/

    if (kindRecording != RECORDING::MESH_COORDS) {
      HandleDataTransfer();
    }

    AD::PushTapePosition();  /// TRANSFER

    for (iZone = 0; iZone < nZone; iZone++) {
      AD::PushTapePosition();  /// enter_zone

      /*--- If in tape debug mode, set the zone-specific test tag for computations in this zone. ---*/
      int tag = AD::ComputeTag(iZone);
      AD::SetTag(tag);
      if (tag != 0) {
        cout << "    - check solver of zone " << iZone << " against tag " << tag << endl;
      }

      DirectIteration(iZone, kindRecording);

      iterationContainer[iZone][INST_0]->RegisterOutput(solverContainer, geometryContainer, configContainer, iZone,
                                                        INST_0);
      AD::PushTapePosition();  /// leave_zone
    }
    PrintDirectResidual(kindRecording);
  }

  if (kindRecording != RECORDING::CLEAR_INDICES && driverConfig->GetWrtADStatistics()) {
    AD::PrintStatistics(SU2_MPI::GetComm(), rank == MASTER_NODE);
  }

  AD::StopRecording();

  recordingState = kindRecording;
}

void CDiscAdjMultizoneDriver::DirectIteration(unsigned short iZone, RECORDING kindRecording) {
  SU2_ZONE_SCOPED

  /*--- Do one iteration of the direct solver ---*/
  directIteration[iZone][INST_0]->Preprocess(outputContainer[iZone], integrationContainer, geometryContainer,
                                             solverContainer, numericsContainer, configContainer, surfaceMovement,
                                             gridMovement, ffdBox, iZone, INST_0);

  /*--- Iterate the zone as a block a single time ---*/
  directIteration[iZone][INST_0]->Iterate(outputContainer[iZone], integrationContainer, geometryContainer,
                                          solverContainer, numericsContainer, configContainer, surfaceMovement,
                                          gridMovement, ffdBox, iZone, INST_0);
}

void CDiscAdjMultizoneDriver::SetObjFunction(RECORDING kindRecording) {
  SU2_ZONE_SCOPED

  objFunc = 0.0;

  /*--- Call objective function calculations. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    auto config = configContainer[iZone];
    auto solvers = solverContainer[iZone][INST_0][MESH_0];
    auto geometry = geometryContainer[iZone][INST_0][MESH_0];

    switch (config->GetKindSolver()) {
      case MainSolver::DISC_ADJ_EULER:
      case MainSolver::DISC_ADJ_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_RANS:
      case MainSolver::DISC_ADJ_INC_EULER:
      case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_INC_RANS:

        solvers[FLOW_SOL]->PressureForces(geometry, config);
        solvers[FLOW_SOL]->MomentumForces(geometry, config);
        solvers[FLOW_SOL]->FrictionForces(geometry, config);

        if (config->GetWeaklyCoupledHeat()) {
          solvers[HEAT_SOL]->HeatFluxes(geometry, solvers, config);
        }

        if (config->GetBoolTurbomachinery()) {
          /*--- Gather Inflow and Outflow quantities on the Master Node to compute performance ---*/
          solvers[FLOW_SOL]->GatherInOutAverageValues(config, geometry);
          solvers[FLOW_SOL]->ComputeTurboBladePerformance(geometry, config, iZone);
        }

        directOutput[iZone]->SetObjectiveFunctionValues(geometry, solvers, config);
        objFunc += solvers[FLOW_SOL]->GetTotalComboObj();
        break;

      case MainSolver::DISC_ADJ_HEAT:
        solvers[HEAT_SOL]->HeatFluxes(geometry, solvers, config);
        directOutput[iZone]->SetObjectiveFunctionValues(geometry, solvers, config);
        objFunc += solvers[HEAT_SOL]->GetTotalComboObj();
        break;

      case MainSolver::DISC_ADJ_FEM:
        if (config->GetWeaklyCoupledHeat()) {
          solvers[HEAT_SOL]->HeatFluxes(geometry, solvers, config);
        }
        solvers[FEA_SOL]->Postprocessing(geometry, config, numericsContainer[iZone][INST_0][MESH_0][FEA_SOL], true);
        directOutput[iZone]->SetObjectiveFunctionValues(geometry, solvers, config);
        objFunc += solvers[FEA_SOL]->GetTotalComboObj();
        break;

      default:
        break;
    }
  }

  if (rank == MASTER_NODE) {
    AD::RegisterOutput(objFunc);
    AD::SetIndex(objFuncIndex, objFunc);
    if (kindRecording == RECORDING::SOLUTION_VARIABLES) {
      cout << "Objective function value: " << std::setprecision(driverConfig->GetOutputPrecision()) << objFunc << endl;
    }
  }
}

void CDiscAdjMultizoneDriver::SetAdjObjFunction() {
  SU2_ZONE_SCOPED
  su2double seeding = 1.0;

  if (configContainer[ZONE_0]->GetTimeDomain()) {
    const auto iterAvgObj = configContainer[ZONE_0]->GetIterAvgObjective();
    if (timeIter < iterAvgObj) {
      /*--- Default behavior when no window is chosen is to use Square-Windowing, i.e. the numerator equals 1.0 ---*/
      auto windowEvaluator = CWindowingTools();
      const su2double weight =
          windowEvaluator.GetWndWeight(configContainer[ZONE_0]->GetKindWindow(), timeIter, iterAvgObj - 1);
      seeding = weight / iterAvgObj;
    } else {
      seeding = 0.0;
    }
  }
  if (rank == MASTER_NODE) {
    AD::ResizeAdjoints();
    AD::BeginUseAdjoints();
    AD::SetDerivative(objFuncIndex, SU2_TYPE::GetValue(seeding));
    AD::EndUseAdjoints();
  }
}

void CDiscAdjMultizoneDriver::ComputeAdjoints(unsigned short iZone, bool valEvalTransfer) {
  SU2_ZONE_SCOPED

#if defined(CODI_INDEX_REUSE)
  if (nZone > 1 && rank == MASTER_NODE) {
    std::cout << "WARNING: AD types that reuse indices do not support multiple zones." << std::endl;
  }
#endif

  AD::ClearAdjoints();

  /*--- Initialize the adjoints in iZone ---*/

  iterationContainer[iZone][INST_0]->InitializeAdjoint(solverContainer, geometryContainer, configContainer, iZone,
                                                       INST_0);

  /*--- Interpret the stored information by calling the corresponding routine of the AD tool. ---*/

  const unsigned short enterIzone = iZone * 2 + 1 + ITERATION_READY;
  const unsigned short leaveIzone = iZone * 2 + ITERATION_READY;

  AD::ComputeAdjoint(enterIzone, leaveIzone);

  /*--- Compute adjoints of transfer and mesh deformation routines, only strictly needed
   *    on the last inner iteration. Structural problems have some minor issue and we
   *    need to evaluate this section on every iteration. ---*/

  if (valEvalTransfer || configContainer[iZone]->GetStructuralProblem())
    AD::ComputeAdjoint(TRANSFER, OBJECTIVE_FUNCTION);

  /*--- Adjoints of dependencies, needed if derivatives of variables
   *    are extracted (e.g. AoA, Mach, etc.) ---*/

  AD::ComputeAdjoint(DEPENDENCIES, START);
}

void CDiscAdjMultizoneDriver::InitializeCrossTerms() {
  SU2_ZONE_SCOPED

  if (crossTerms.empty()) {
    crossTerms.resize(nZone, vector<vector<su2passivematrix> >(nZone));
  }

  for (auto iZone = 0u; iZone < nZone; iZone++) {
    for (auto jZone = 0u; jZone < nZone; jZone++) {
      if (iZone != jZone || interfaceContainer[jZone][iZone] != nullptr) {
        /*--- If jZone contributes to iZone in the primal problem, then
         *    iZone contributes to jZone in the adjoint problem. ---*/

        crossTerms[iZone][jZone].resize(MAX_SOLS);

        for (auto iSol = 0u; iSol < MAX_SOLS; iSol++) {
          auto solver = solverContainer[jZone][INST_0][MESH_0][iSol];
          if (solver && solver->GetAdjoint()) {
            const auto nPoint = geometryContainer[jZone][INST_0][MESH_0]->GetnPoint();
            const auto nVar = solver->GetnVar();
            crossTerms[iZone][jZone][iSol].resize(nPoint, nVar) = 0.0;
          }
        }
      }
    }
  }
}

void CDiscAdjMultizoneDriver::HandleDataTransfer() {
  SU2_ZONE_SCOPED

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- In principle, the mesh does not need to be updated ---*/
    bool deformMesh = false;

    int tag = AD::ComputeTag(iZone);
    AD::SetTag(tag);
    if (tag != 0) {
      cout << "    - check data transfer of variables into zone " << iZone << " against its (correct) tag " << tag
           << endl;
    }

    /*--- Transfer from all the remaining zones ---*/
    for (unsigned short jZone = 0; jZone < nZone; jZone++) {
      /*--- The target zone is iZone ---*/
      if (jZone != iZone && interfaceContainer[jZone][iZone] != nullptr) {
        if (tag != 0) {
          cout << "        - From zone " << jZone << " into zone " << iZone << endl;
        }
        deformMesh |= TransferData(jZone, iZone);
      }
    }

    /*--- If a mesh update is required due to the transfer of data ---*/
    const unsigned long extIter = 0;
    if (deformMesh) DynamicMeshUpdate(iZone, extIter);

    hasDeformation(iZone) = deformMesh;
  }
}

void CDiscAdjMultizoneDriver::AddSolutionToExternal(unsigned short iZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint()) solver->AddSolutionToExternal();
  }
}

void CDiscAdjMultizoneDriver::SetExternalToDualTimeDer() {
  SU2_ZONE_SCOPED

  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
      auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
      if (solver && solver->GetAdjoint()) solver->GetNodes()->SetExternalToDualTimeDer();
    }
  }
}

void CDiscAdjMultizoneDriver::AddExternalToSolution(unsigned short iZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint()) solver->AddExternalToSolution();
  }
}

void CDiscAdjMultizoneDriver::SetSolutionOldToSolution(unsigned short iZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint()) solver->SetOldSolution();
  }
}

void CDiscAdjMultizoneDriver::UpdateCrossTerm(unsigned short iZone, unsigned short jZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[jZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint()) solver->UpdateCrossTerm(configContainer[jZone], crossTerms[iZone][jZone][iSol]);
  }
}

void CDiscAdjMultizoneDriver::SetSolutionToBGSSolutionK(unsigned short iZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint()) solver->GetNodes()->RestoreBGSSolutionK();
  }
}

void CDiscAdjMultizoneDriver::SetBGSSolutionKToSolution(unsigned short iZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint()) solver->GetNodes()->SetBGSSolutionK();
  }
}

void CDiscAdjMultizoneDriver::SetResidualBGS(unsigned short iZone) {
  SU2_ZONE_SCOPED

  for (unsigned short iSol = 0; iSol < MAX_SOLS; iSol++) {
    auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
    if (solver && solver->GetAdjoint())
      solver->ComputeResidualMultizone(geometryContainer[iZone][INST_0][MESH_0], configContainer[iZone]);
  }
}
