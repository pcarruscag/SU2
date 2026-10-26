/*!
 * \file CDiscAdjFEAIteration.cpp
 * \brief Main subroutines used by SU2_CFD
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

#include "../../include/iteration/CDiscAdjFEAIteration.hpp"
#include "../../include/iteration/CDiscAdjHeatIteration.hpp"
#include "../../include/iteration/CFEAIteration.hpp"
#include "../../include/solvers/CFEASolver.hpp"
#include "../../include/output/COutput.hpp"

CDiscAdjFEAIteration::CDiscAdjFEAIteration(const CConfig* config) : CIteration(config), currentRecording(NONE) {
  SU2_ZONE_SCOPED
  if (config->GetWeaklyCoupledHeat()) {
    discAdjHeatIteration = new CDiscAdjHeatIteration(config);
  }
}

CDiscAdjFEAIteration::~CDiscAdjFEAIteration() {
  SU2_ZONE_SCOPED
  delete discAdjHeatIteration;
}

void CDiscAdjFEAIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                      CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                      CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                      CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];
  auto dirNodes = solvers0[FEA_SOL]->GetNodes();
  auto adjNodes = solvers0[ADJFEA_SOL]->GetNodes();

  auto storeDirectSolution = [&]() {
    for (auto iPoint = 0ul; iPoint < geometry0->GetnPoint(); iPoint++) {
      adjNodes->SetSolutionDirect(iPoint, dirNodes->GetSolution(iPoint));
    }
  };

  /*--- For the dynamic adjoint, load direct solutions from restart files.
   * For steady, store the direct solution to be able to reset it later. ---*/

  if (config[iZone]->GetTimeDomain()) {
    const int timeIter = config[iZone]->GetTimeIter();
    const int directIter = SU2_TYPE::Int(config[iZone]->GetUnstAdjointIter()) - timeIter - 1;

    /*--- We need the already converged solution at timesteps n and n-1. On the first
     * adjoint time step we load both, then n-1 becomes "n" and we only load n-2. ---*/

    if (timeIter > 0) {
      /*--- Save n-1 to become n. ---*/
      for (auto iPoint = 0ul; iPoint < geometry0->GetnPoint(); iPoint++) {
        adjNodes->SetSolutionDirect(iPoint, dirNodes->GetSolutionTimeN(iPoint));
      }
    }

    /*--- Load solution at timestep n-1 and push back to correct array. ---*/

    LoadDynamicSolution(geometry, solver, config, iZone, iInst, directIter - 1);
    dirNodes->SetSolutionTimeN();

    /*--- Load or set solution at timestep n. ---*/

    if (timeIter == 0) {
      LoadDynamicSolution(geometry, solver, config, iZone, iInst, directIter);
      storeDirectSolution();
    } else {
      /*--- Set n-1 as n. ---*/
      for (auto iPoint = 0ul; iPoint < geometry0->GetnPoint(); iPoint++)
        for (auto iVar = 0u; iVar < solvers0[ADJFEA_SOL]->GetnVar(); iVar++)
          dirNodes->SetSolution(iPoint, iVar, adjNodes->GetSolutionDirect(iPoint)[iVar]);
    }

  } else {
    /*--- Steady. ---*/
    storeDirectSolution();
  }

  solvers0[ADJFEA_SOL]->Preprocessing(geometry0, solvers0, config[iZone], MESH_0, 0, RUNTIME_ADJFEA_SYS, false);

  if (discAdjHeatIteration) {
    discAdjHeatIteration->Preprocess(output, integration, geometry, solver, numerics, config, surfaceMovement,
                                     gridMovement, ffdBox, iZone, iInst);
  }
}

void CDiscAdjFEAIteration::LoadDynamicSolution(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                                               unsigned short iZone, unsigned short iInst, int directIter) {
  SU2_ZONE_SCOPED
  /*--- Set to false to prevent updating Solution_time_n when loading primal solutions of unsteady cases. ---*/
  const bool updateGeo = false;
  auto*** solvers = solver[iZone][iInst];

  if (directIter >= 0) {
    if (rank == MASTER_NODE && iZone == ZONE_0)
      cout << " Loading FEA solution from direct iteration " << directIter << ".\n";
    solvers[MESH_0][FEA_SOL]->LoadRestart(geometry[iZone][iInst], solvers, config[iZone], directIter, updateGeo);
  } else {
    /*--- If there is no solution file we set the initial conditions. ---*/
    if (rank == MASTER_NODE && iZone == ZONE_0)
      cout << " Setting static conditions at direct iteration " << directIter << ".\n";
    solvers[MESH_0][FEA_SOL]->SetInitialCondition(geometry[iZone][iInst], solvers, config[iZone], directIter);
  }
}

void CDiscAdjFEAIteration::IterateDiscAdj(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                                          unsigned short iZone, unsigned short iInst, bool crossTerm) {
  SU2_ZONE_SCOPED

  /*--- Extract the adjoints of the conservative input variables and store them for the next iteration ---*/
  for (const auto iSol : {ADJFEA_SOL, ADJHEAT_SOL}) {
    if (auto* sol = solver[iZone][iInst][MESH_0][iSol]; sol != nullptr) {
      sol->ExtractAdjointSolution(geometry[iZone][iInst][MESH_0], config[iZone], crossTerm);
      sol->ExtractAdjointVariables(geometry[iZone][iInst][MESH_0], config[iZone]);
    }
  }
}

void CDiscAdjFEAIteration::RegisterInput(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                         unsigned short iZone, unsigned short iInst, RECORDING kindRecording) {
  SU2_ZONE_SCOPED
  if (kindRecording != RECORDING::MESH_COORDS) {
    for (const auto iSol : {ADJFEA_SOL, ADJHEAT_SOL}) {
      if (auto* sol = solver[iZone][iInst][MESH_0][iSol]; sol != nullptr) {
        sol->RegisterSolution(geometry[iZone][iInst][MESH_0], config[iZone]);
        sol->RegisterVariables(geometry[iZone][iInst][MESH_0], config[iZone]);
      }
    }
  } else {
    /*--- Register topology optimization densities (note direct solver) ---*/

    solver[iZone][iInst][MESH_0][FEA_SOL]->RegisterVariables(geometry[iZone][iInst][MESH_0], config[iZone]);

    /*--- Register mesh coordinates for geometric sensitivities ---*/

    geometry[iZone][iInst][MESH_0]->RegisterCoordinates();
  }
}

void CDiscAdjFEAIteration::SetDependencies(CSolver***** solver, CGeometry**** geometry, CNumerics****** numerics,
                                           CConfig** config, unsigned short iZone, unsigned short iInst,
                                           RECORDING kindRecording) {
  SU2_ZONE_SCOPED
  if (discAdjHeatIteration) {
    discAdjHeatIteration->SetDependencies(solver, geometry, numerics, config, iZone, iInst, kindRecording);
  }

  auto dirSolver = solver[iZone][iInst][MESH_0][FEA_SOL];
  auto adjSolver = solver[iZone][iInst][MESH_0][ADJFEA_SOL];
  auto structuralGeometry = geometry[iZone][iInst][MESH_0];
  auto structuralNumerics = numerics[iZone][iInst][MESH_0][FEA_SOL];

  /*--- Some numerics are only instanciated under these conditions ---*/
  const bool fsi = config[iZone]->GetFSISimulation() || config[iZone]->GetMultizoneProblem();
  const bool nonlinear = config[iZone]->GetGeometricConditions() == StructDeformation::LARGE;
  const bool deEffects = config[iZone]->GetDEEffects() && nonlinear;
  const bool elementBased = dirSolver->IsElementBased() && nonlinear;

  SU2_OMP_PARALLEL {
    const int thread = omp_get_thread_num();
    const int offset = thread * MAX_TERMS;
    const int feaTerm = FEA_TERM + offset;
    const int matNhcomp = MAT_NHCOMP + offset;
    const int matIdealde = MAT_IDEALDE + offset;
    const int matKnowles = MAT_KNOWLES + offset;
    const int deTerm = DE_TERM + offset;

    for (unsigned short iProp = 0; iProp < config[iZone]->GetnElasticityMat(); iProp++) {
      su2double e = adjSolver->GetValYoung(iProp);
      su2double nu = adjSolver->GetValPoisson(iProp);
      su2double rho = adjSolver->GetValRho(iProp);
      su2double rhoDL = adjSolver->GetValRhoDL(iProp);

      /*--- Add dependencies for E and Nu ---*/

      structuralNumerics[feaTerm]->SetMaterialProperties(iProp, e, nu);

      /*--- Add dependencies for Rho and Rho_DL ---*/

      structuralNumerics[feaTerm]->SetMaterialDensity(iProp, rho, rhoDL);

      /*--- Add dependencies for element-based simulations. ---*/

      if (elementBased) {
        /*--- Neo Hookean Compressible ---*/
        structuralNumerics[matNhcomp]->SetMaterialProperties(iProp, e, nu);
        structuralNumerics[matNhcomp]->SetMaterialDensity(iProp, rho, rhoDL);

        /*--- Ideal DE ---*/
        structuralNumerics[matIdealde]->SetMaterialProperties(iProp, e, nu);
        structuralNumerics[matIdealde]->SetMaterialDensity(iProp, rho, rhoDL);

        /*--- Knowles ---*/
        structuralNumerics[matKnowles]->SetMaterialProperties(iProp, e, nu);
        structuralNumerics[matKnowles]->SetMaterialDensity(iProp, rho, rhoDL);
      }
    }

    if (deEffects) {
      for (unsigned short iEField = 0; iEField < adjSolver->GetnEField(); iEField++) {
        structuralNumerics[feaTerm]->SetElectricField(iEField, adjSolver->GetValEField(iEField));
        structuralNumerics[deTerm]->SetElectricField(iEField, adjSolver->GetValEField(iEField));
      }
    }

    /*--- Add dependencies for element-based simulations. ---*/

    switch (config[iZone]->GetDVFEA()) {
      case YOUNG_MODULUS:
      case POISSON_RATIO:
      case DENSITY_VAL:
      case DEAD_WEIGHT:
      case ELECTRIC_FIELD:

        for (unsigned short iDV = 0; iDV < adjSolver->GetnDVFEA(); iDV++) {
          su2double dvfea = adjSolver->GetValDVFEA(iDV);

          structuralNumerics[feaTerm]->SetDVVal(iDV, dvfea);

          if (deEffects) structuralNumerics[deTerm]->SetDVVal(iDV, dvfea);

          if (elementBased) {
            structuralNumerics[matNhcomp]->SetDVVal(iDV, dvfea);
            structuralNumerics[matIdealde]->SetDVVal(iDV, dvfea);
            structuralNumerics[matKnowles]->SetDVVal(iDV, dvfea);
          }
        }
        break;
    }

    /*--- MPI dependencies. ---*/

    dirSolver->InitiateComms(structuralGeometry, config[iZone], MpiQuantities::SOLUTION_FEA);
    dirSolver->CompleteComms(structuralGeometry, config[iZone], MpiQuantities::SOLUTION_FEA);

    structuralGeometry->InitiateComms(structuralGeometry, config[iZone], MpiQuantities::COORDINATES);
    structuralGeometry->CompleteComms(structuralGeometry, config[iZone], MpiQuantities::COORDINATES);
  }
  END_SU2_OMP_PARALLEL

  /*--- FSI specific dependencies. ---*/
  if (fsi) {
    /*--- Set relation between solution and predicted displacements, which are the transferred ones. ---*/
    dirSolver->PredictStructDisplacement(structuralGeometry, config[iZone]);
  }

  /*--- Topology optimization dependencies. ---*/

  /*--- We only differentiate wrt to this variable in the adjoint secondary recording. ---*/
  if (config[iZone]->GetTopologyOptimization() && (kindRecording == RECORDING::MESH_COORDS)) {
    /*--- The filter may require the volumes of the elements. ---*/
    structuralGeometry->SetElemVolume();
    /// TODO: Ideally there would be a way to capture this dependency without the `static_cast`, but
    ///       making it a virtual method of CSolver does not feel "right" as its purpose could be confused.
    static_cast<CFEASolver*>(dirSolver)->FilterElementDensities(structuralGeometry, config[iZone]);
  }
}

void CDiscAdjFEAIteration::RegisterOutput(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                          unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  /*--- Register solution variables as output of the iteration. ---*/
  for (const auto iSol : {ADJFEA_SOL, ADJHEAT_SOL}) {
    if (auto* sol = solver[iZone][iInst][MESH_0][iSol]; sol != nullptr) {
      sol->RegisterOutput(geometry[iZone][iInst][MESH_0], config[iZone]);
    }
  }
}

void CDiscAdjFEAIteration::InitializeAdjoint(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                             unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  /*--- Initialize the adjoints of the solution variables. ---*/

  AD::ResizeAdjoints();
  AD::BeginUseAdjoints();
  for (const auto iSol : {ADJFEA_SOL, ADJHEAT_SOL}) {
    if (auto* sol = solver[iZone][iInst][MESH_0][iSol]; sol != nullptr) {
      sol->SetAdjointOutput(geometry[iZone][iInst][MESH_0], config[iZone]);
    }
  }
  AD::EndUseAdjoints();
}

bool CDiscAdjFEAIteration::Monitor(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                   CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                   CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                   CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  /*--- Write the convergence history (only screen output) ---*/

  output->SetHistoryOutput(geometry[iZone][INST_0][MESH_0], solver[iZone][INST_0][MESH_0], config[iZone],
                           config[iZone]->GetTimeIter(), config[iZone]->GetOuterIter(), config[iZone]->GetInnerIter());

  return output->GetConvergence();
}

void CDiscAdjFEAIteration::Postprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                       CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                       CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                       CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];

  // TEST: for implementation of python framework in standalone structural problems
  if (config[iZone]->GetAdvancedFEAElementBased() && (rank == MASTER_NODE)) {
    /*--- Header of the temporary output file ---*/
    ofstream myfileRes;
    bool outputDVFEA = true;

    switch (config[iZone]->GetDVFEA()) {
      case YOUNG_MODULUS:
        myfileRes.open("grad_young.opt");
        break;
      case POISSON_RATIO:
        myfileRes.open("grad_poisson.opt");
        break;
      case DENSITY_VAL:
      case DEAD_WEIGHT:
        myfileRes.open("grad_density.opt");
        break;
      case ELECTRIC_FIELD:
        myfileRes.open("grad_efield.opt");
        break;
      default:
        outputDVFEA = false;
        break;
    }

    if (outputDVFEA) {
      const auto nDV = solvers0[ADJFEA_SOL]->GetnDVFEA();
      myfileRes << "INDEX\tGRAD\n";
      myfileRes.precision(15);

      for (auto iDV = 0u; iDV < nDV; iDV++) {
        myfileRes << iDV << "\t";
        myfileRes << scientific << solvers0[ADJFEA_SOL]->GetTotalSensDVFEA(iDV) << "\n";
      }
    }
  }
}
