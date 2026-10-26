/*!
 * \file CDiscAdjFluidIteration.cpp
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

#include "../../include/iteration/CDiscAdjFluidIteration.hpp"
#include "../../include/output/COutput.hpp"

void CDiscAdjFluidIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                        CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                        CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                        CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  startTime = SU2_MPI::Wtime();

  const auto timeIter = config[iZone]->GetTimeIter();
  const bool dualTime1st = (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  const bool dualTime2nd = (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool dualTime = (dualTime1st || dualTime2nd);
  const bool gridIsMoving = config[iZone]->GetGridMovement();
  const bool species = config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE;
  const bool heat = config[iZone]->GetWeaklyCoupledHeat();
  const bool radiation = config[iZone]->AddRadiation();

  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometries = geometry[iZone][iInst];

  unsigned long nSolvers = 1;
  std::array<int, 5> solversToProcess{{FLOW_SOL}};
  if (turbulent) solversToProcess[nSolvers++] = TURB_SOL;
  if (species) solversToProcess[nSolvers++] = SPECIES_SOL;
  if (heat) solversToProcess[nSolvers++] = HEAT_SOL;
  if (radiation) solversToProcess[nSolvers++] = RAD_SOL;

  /*--- For the unsteady adjoint, load direct solutions from restart files. ---*/

  if (config[iZone]->GetTimeMarching() != TimeMarching::STEADY) {
    const int directIter =
        static_cast<int>(config[iZone]->GetUnstAdjointIter()) - static_cast<int>(timeIter) - 2 + dualTime;

    /*--- For dual-time stepping we want to load the already converged solution at previous timesteps.
     * In general we only load one file and shift the previously loaded solutions, on the first we
     * load one or two more (depending on dual time order). ---*/

    if (dualTime2nd) {
      LoadUnsteadySolution(geometry, solver, config, iZone, iInst, directIter - 2);
    } else if (dualTime1st) {
      LoadUnsteadySolution(geometry, solver, config, iZone, iInst, directIter - 1);
    }

    if (timeIter == 0) {
      /*--- Push solution back one level. ---*/

      if (dualTime) {
        for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
          for (auto iSol = 0ul; iSol < nSolvers; ++iSol) {
            solver[iZone][iInst][iMesh][solversToProcess[iSol]]->GetNodes()->SetSolutionTimeN();
          }
          if (gridIsMoving) {
            geometries[iMesh]->nodes->SetCoordN();
          }
          if (config[iZone]->GetDynamicGrid()) {
            geometries[iMesh]->nodes->SetVolumeN();
          }
        }
      }

      /*--- If required load another time step. Push the previous time step to n-1 and the
       loaded time step to n. ---*/

      if (dualTime2nd) {
        LoadUnsteadySolution(geometry, solver, config, iZone, iInst, directIter - 1);

        for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
          for (auto iSol = 0ul; iSol < nSolvers; ++iSol) {
            solver[iZone][iInst][iMesh][solversToProcess[iSol]]->GetNodes()->SetSolutionTimeN1();
            solver[iZone][iInst][iMesh][solversToProcess[iSol]]->GetNodes()->SetSolutionTimeN();
          }
          if (gridIsMoving) {
            geometries[iMesh]->nodes->SetCoordN1();
            geometries[iMesh]->nodes->SetCoordN();
          }
          if (config[iZone]->GetDynamicGrid()) {
            geometries[iMesh]->nodes->SetVolumeNM1();
            geometries[iMesh]->nodes->SetVolumeN();
          }
        }
      }

      /*--- Load solution timestep n ---*/

      LoadUnsteadySolution(geometry, solver, config, iZone, iInst, directIter);

      if (config[iZone]->GetDeformMesh()) {
        solvers0[MESH_SOL]->LoadRestart(geometries, solver[iZone][iInst], config[iZone], directIter, true);
      }
    }
    if ((timeIter > 0) && dualTime) {
      /*--- Here the primal solutions (only working variables) are loaded and put in the correct order
       into containers. For ALE the mesh coordinates have to be put into the correct containers as well,
       i.e. follow the same logic for the solution. Afterwards the GridVelocity is computed based on
       the Coordinates. ---*/

      /*--- Temporarily store the loaded volumes into old containers. ---*/
      if (config[iZone]->GetDynamicGrid()) {
        for (auto iMesh = 0; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
          geometries[iMesh]->nodes->SetVolumeOld();
          geometries[iMesh]->nodes->SetVolumeNOld();
          geometries[iMesh]->nodes->SetVolumeNM1Old();
        }
      }

      /*--- Load mesh solver. ---*/
      if (config[iZone]->GetDeformMesh()) {
        solvers0[MESH_SOL]->LoadRestart(geometries, solver[iZone][iInst], config[iZone], directIter, true);
      }

      /*--- Set volumes into correct containers ---*/
      if (config[iZone]->GetDynamicGrid()) {
        for (auto iMesh = 0; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
          /*--- If negative iteration number, set default. ---*/
          if (directIter - 1 - dualTime2nd < 0) {
            for (auto iPoint = 0ul; iPoint < geometries[iMesh]->GetnPoint(); iPoint++) {
              geometries[iMesh]->nodes->SetVolume(iPoint, 0.0);
            }
          }

          /*--- Set currently loaded volume to Volume_nM1 ---*/
          geometries[iMesh]->nodes->SetVolumeN();
          geometries[iMesh]->nodes->SetVolumeNM1();

          /*--- Set Volume_n and Volume from old containers ---*/
          geometries[iMesh]->nodes->SetVolumeNFromOldnM1();
          geometries[iMesh]->nodes->SetVolumeFromOldn();
        }
      }

      /*--- Temporarily store the loaded solution and coordinates in the "Old" arrays. ---*/

      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        for (auto iSol = 0ul; iSol < nSolvers; ++iSol) {
          solver[iZone][iInst][iMesh][solversToProcess[iSol]]->SetOldSolution();
        }
        if (gridIsMoving) {
          geometries[iMesh]->nodes->SetCoordOld();
        }
      }

      /*--- Move timestep n to current solution. ---*/

      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        for (auto iSol = 0ul; iSol < nSolvers; ++iSol) {
          auto* s = solver[iZone][iInst][iMesh][solversToProcess[iSol]];
          for (auto iPoint = 0ul; iPoint < geometries[iMesh]->GetnPoint(); iPoint++) {
            s->GetNodes()->SetSolution(iPoint, s->GetNodes()->GetSolutionTimeN(iPoint));
          }
        }
        if (gridIsMoving) {
          for (auto iPoint = 0ul; iPoint < geometries[iMesh]->GetnPoint(); iPoint++) {
            geometries[iMesh]->nodes->SetCoord(iPoint, geometries[iMesh]->nodes->GetCoordN(iPoint));
          }
        }
      }

      /*--- Finally, place the loaded solution in the correct place (n or n-1 depending on order). ---*/

      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        for (auto iSol = 0ul; iSol < nSolvers; ++iSol) {
          auto* s = solver[iZone][iInst][iMesh][solversToProcess[iSol]];
          for (auto iPoint = 0ul; iPoint < geometries[iMesh]->GetnPoint(); iPoint++) {
            if (dualTime2nd) {
              /*--- If required also move timestep n-1 to timestep n. ---*/
              s->GetNodes()->SetSolutionTimeN(iPoint, s->GetNodes()->GetSolutionTimeN1(iPoint));
              s->GetNodes()->SetSolutionTimeN1(iPoint, s->GetNodes()->GetSolutionOld(iPoint));
            } else {
              s->GetNodes()->SetSolutionTimeN(iPoint, s->GetNodes()->GetSolutionOld(iPoint));
            }
          }
        }
        if (gridIsMoving) {
          for (auto iPoint = 0ul; iPoint < geometries[iMesh]->GetnPoint(); iPoint++) {
            if (dualTime2nd) {
              geometries[iMesh]->nodes->SetCoordN(iPoint, geometries[iMesh]->nodes->GetCoordN1(iPoint));
              geometries[iMesh]->nodes->SetCoordN1(iPoint, geometries[iMesh]->nodes->GetCoordOld(iPoint));
            } else {
              geometries[iMesh]->nodes->SetCoordN(iPoint, geometries[iMesh]->nodes->GetCoordOld(iPoint));
            }
          }
        }
      }

    }  // else if timeIter > 0

    /*--- Compute & set Grid Velocity via finite differences of the Coordinates. ---*/
    if (gridIsMoving) {
      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++)
        geometries[iMesh]->SetGridVelocity(config[iZone]);
    }

  }  // if unsteady

  SU2_OMP_PARALLEL_(if (solvers0[ADJFLOW_SOL]->GetHasHybridParallel())) {
    /*--- Store flow solution also in the adjoint solver in order to be able to reset it later ---*/

    if (timeIter == 0 || dualTime) {
      auto setSolutionDirect = [&](CSolver** solvers, int adj, int primal, unsigned long nPoint) {
        SU2_OMP_FOR_STAT(1024)
        for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
          solvers[adj]->GetNodes()->SetSolutionDirect(iPoint, solvers[primal]->GetNodes()->GetSolution(iPoint));
        END_SU2_OMP_FOR
      };

      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        auto solvers = solver[iZone][iInst][iMesh];
        setSolutionDirect(solvers, ADJFLOW_SOL, FLOW_SOL, geometries[iMesh]->GetnPoint());
      }
      if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
        setSolutionDirect(solvers0, ADJTURB_SOL, TURB_SOL, geometries[MESH_0]->GetnPoint());
      }
      if (species) {
        setSolutionDirect(solvers0, ADJSPECIES_SOL, SPECIES_SOL, geometries[MESH_0]->GetnPoint());
      }
      if (heat) {
        setSolutionDirect(solvers0, ADJHEAT_SOL, HEAT_SOL, geometries[MESH_0]->GetnPoint());
      }
      if (radiation) {
        setSolutionDirect(solvers0, ADJRAD_SOL, RAD_SOL, geometries[MESH_0]->GetnPoint());
      }
    }

    solvers0[ADJFLOW_SOL]->Preprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0, 0, RUNTIME_ADJFLOW_SYS,
                                         false);

    if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
      solvers0[ADJTURB_SOL]->Preprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0, 0, RUNTIME_ADJTURB_SYS,
                                           false);
    }
    if (species) {
      solvers0[ADJSPECIES_SOL]->Preprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0, 0,
                                              RUNTIME_ADJSPECIES_SYS, false);
    }
    if (heat) {
      solvers0[ADJHEAT_SOL]->Preprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0, 0, RUNTIME_ADJHEAT_SYS,
                                           false);
    }
    if (radiation) {
      solvers0[ADJRAD_SOL]->Preprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0, 0, RUNTIME_ADJRAD_SYS,
                                          false);
    }
  }
  END_SU2_OMP_PARALLEL
}

void CDiscAdjFluidIteration::LoadUnsteadySolution(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                                                  unsigned short iZone, unsigned short iInst, int directIter) {
  SU2_ZONE_SCOPED

  auto solvers = solver[iZone][iInst];
  auto geometries = geometry[iZone][iInst];
  const bool species = config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE;

  if (directIter >= 0) {
    if (rank == MASTER_NODE)
      cout << " Loading flow solution from direct iteration " << directIter << " for zone " << iZone << "." << endl;

    solvers[MESH_0][FLOW_SOL]->LoadRestart(geometries, solvers, config[iZone], directIter, true);

    if (turbulent) {
      solvers[MESH_0][TURB_SOL]->LoadRestart(geometries, solvers, config[iZone], directIter, false);
    }
    if (species) {
      solvers[MESH_0][SPECIES_SOL]->LoadRestart(geometries, solvers, config[iZone], directIter, false);
    }
    if (config[iZone]->GetWeaklyCoupledHeat()) {
      solvers[MESH_0][HEAT_SOL]->LoadRestart(geometries, solvers, config[iZone], directIter, false);
    }
  } else {
    /*--- If there is no solution file we set the freestream condition ---*/
    if (rank == MASTER_NODE)
      cout << " Setting freestream conditions at direct iteration " << directIter << " for zone " << iZone << "."
           << endl;

    for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      solvers[iMesh][FLOW_SOL]->SetFreeStreamSolution(config[iZone]);
      solvers[iMesh][FLOW_SOL]->Preprocessing(geometries[iMesh], solvers[iMesh], config[iZone], iMesh, directIter,
                                              RUNTIME_FLOW_SYS, true);
      if (turbulent) {
        solvers[iMesh][TURB_SOL]->SetFreeStreamSolution(config[iZone]);
        solvers[iMesh][TURB_SOL]->Postprocessing(geometries[iMesh], solvers[iMesh], config[iZone], iMesh);
      }
      if (species) {
        solvers[iMesh][SPECIES_SOL]->SetFreeStreamSolution(config[iZone]);
        solvers[iMesh][SPECIES_SOL]->Postprocessing(geometries[iMesh], solvers[iMesh], config[iZone], iMesh);
      }
      if (config[iZone]->GetWeaklyCoupledHeat()) {
        solvers[iMesh][HEAT_SOL]->SetFreeStreamSolution(config[iZone]);
        solvers[iMesh][HEAT_SOL]->Postprocessing(geometries[iMesh], solvers[iMesh], config[iZone], iMesh);
      }
    }
  }
}

void CDiscAdjFluidIteration::IterateDiscAdj(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                                            unsigned short iZone, unsigned short iInst, bool crossTerm) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];

  SU2_OMP_PARALLEL_(if (solvers0[ADJFLOW_SOL]->GetHasHybridParallel())) {
    /*--- Extract the adjoints of the conservative input variables and store them for the next iteration ---*/

    if (config[iZone]->GetFluidProblem()) {
      solvers0[ADJFLOW_SOL]->ExtractAdjointSolution(geometry0, config[iZone], crossTerm);

      solvers0[ADJFLOW_SOL]->ExtractAdjointVariables(geometry0, config[iZone]);
    }
    if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
      solvers0[ADJTURB_SOL]->ExtractAdjointSolution(geometry0, config[iZone], crossTerm);
    }
    if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
      solvers0[ADJSPECIES_SOL]->ExtractAdjointSolution(geometry0, config[iZone], crossTerm);
    }
    if (config[iZone]->GetWeaklyCoupledHeat()) {
      solvers0[ADJHEAT_SOL]->ExtractAdjointSolution(geometry0, config[iZone], crossTerm);
    }
    if (config[iZone]->AddRadiation()) {
      solvers0[ADJRAD_SOL]->ExtractAdjointSolution(geometry0, config[iZone], crossTerm);

      solvers0[ADJRAD_SOL]->ExtractAdjointVariables(geometry0, config[iZone]);
    }
  }
  END_SU2_OMP_PARALLEL
}

void CDiscAdjFluidIteration::InitializeAdjoint(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                               unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];

  AD::ResizeAdjoints();
  AD::BeginUseAdjoints();

  SU2_OMP_PARALLEL_(if (solvers0[ADJFLOW_SOL]->GetHasHybridParallel())) {
    /*--- Initialize the adjoints the conservative variables ---*/

    if (config[iZone]->GetFluidProblem()) {
      solvers0[ADJFLOW_SOL]->SetAdjointOutput(geometry0, config[iZone]);
    }

    if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
      solvers0[ADJTURB_SOL]->SetAdjointOutput(geometry0, config[iZone]);
    }

    if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
      solvers0[ADJSPECIES_SOL]->SetAdjointOutput(geometry0, config[iZone]);
    }

    if (config[iZone]->GetWeaklyCoupledHeat()) {
      solvers0[ADJHEAT_SOL]->SetAdjointOutput(geometry0, config[iZone]);
    }

    if (config[iZone]->AddRadiation()) {
      solvers0[ADJRAD_SOL]->SetAdjointOutput(geometry0, config[iZone]);
    }

    if (config[iZone]->GetFluidProblem() && !config[iZone]->GetMultizoneProblem()) {
      solvers0[FLOW_SOL]->SetVertexTractionsAdjoint(geometry0, config[iZone]);
    }
  }
  END_SU2_OMP_PARALLEL

  AD::EndUseAdjoints();
}

void CDiscAdjFluidIteration::RegisterInput(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                           unsigned short iZone, unsigned short iInst, RECORDING kindRecording) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];

  SU2_OMP_PARALLEL_(if (solvers0[ADJFLOW_SOL]->GetHasHybridParallel())) {
    bool adDebugMeshCoordinates = false;
    if (config[iZone]->GetDiscreteAdjointDebug() &&
        config[iZone]->GetADCheckTapeVariables() == CheckTapeVariables::MESH_COORDINATES) {
      cout << "Register additional SOLUTION VARIABLES for tag debug mode (zone " << iZone << ")." << endl;
      adDebugMeshCoordinates = true;
    }

    if (kindRecording == RECORDING::SOLUTION_VARIABLES || kindRecording == RECORDING::SOLUTION_AND_MESH ||
        adDebugMeshCoordinates) {
      /*--- Register flow and turbulent variables as input ---*/

      if (config[iZone]->GetFluidProblem()) {
        solvers0[ADJFLOW_SOL]->RegisterSolution(geometry0, config[iZone]);

        solvers0[ADJFLOW_SOL]->RegisterVariables(geometry0, config[iZone]);
      }

      if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
        solvers0[ADJTURB_SOL]->RegisterSolution(geometry0, config[iZone]);
      }
      if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
        solvers0[ADJSPECIES_SOL]->RegisterSolution(geometry0, config[iZone]);
      }
      if (config[iZone]->GetWeaklyCoupledHeat()) {
        solvers0[ADJHEAT_SOL]->RegisterSolution(geometry0, config[iZone]);
      }
      if (config[iZone]->AddRadiation()) {
        solvers0[ADJRAD_SOL]->RegisterSolution(geometry0, config[iZone]);

        solvers0[ADJRAD_SOL]->RegisterVariables(geometry0, config[iZone]);
      }
    }

    if (kindRecording == RECORDING::MESH_COORDS || kindRecording == RECORDING::SOLUTION_AND_MESH) {
      /*--- Register node coordinates as input ---*/
      geometry0->RegisterCoordinates();
    }

    if (kindRecording == RECORDING::MESH_DEFORM) {
      /*--- Undeformed mesh coordinates ---*/
      solvers0[ADJMESH_SOL]->RegisterSolution(geometry0, config[iZone]);

      /*--- Boundary displacements ---*/
      solvers0[ADJMESH_SOL]->RegisterVariables(geometry0, config[iZone]);
    }
  }
  END_SU2_OMP_PARALLEL
}

void CDiscAdjFluidIteration::SetDependencies(CSolver***** solver, CGeometry**** geometry, CNumerics****** numerics,
                                             CConfig** config, unsigned short iZone, unsigned short iInst,
                                             RECORDING kindRecording) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];

  if ((kindRecording == RECORDING::MESH_COORDS) || (kindRecording == RECORDING::CLEAR_INDICES) ||
      (kindRecording == RECORDING::SOLUTION_AND_MESH)) {
    /*--- Update geometry to get the influence on other geometry variables (normals, volume etc) ---*/

    SU2_OMP_PARALLEL
    CGeometry::UpdateGeometry(geometry[iZone][iInst], config[iZone]);
    END_SU2_OMP_PARALLEL

    CGeometry::ComputeWallDistance(config, geometry, iZone);
  }

  SU2_OMP_PARALLEL_(if (solvers0[ADJFLOW_SOL]->GetHasHybridParallel())) {
    /*--- Compute coupling between flow, turbulent and species equations ---*/
    solvers0[FLOW_SOL]->Preprocessing(geometry0, solvers0, config[iZone], MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
    solvers0[FLOW_SOL]->InitiateComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
    solvers0[FLOW_SOL]->CompleteComms(geometry0, config[iZone], MpiQuantities::SOLUTION);

    if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
      solvers0[TURB_SOL]->Postprocessing(geometry0, solvers0, config[iZone], MESH_0);
      solvers0[TURB_SOL]->InitiateComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
      solvers0[TURB_SOL]->CompleteComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
    }
    if (config[iZone]->GetBoolTurbomachinery()) {
      solvers0[FLOW_SOL]->PreprocessAverage(solvers0, geometry0, config[iZone], INFLOW);
      solvers0[FLOW_SOL]->PreprocessAverage(solvers0, geometry0, config[iZone], OUTFLOW);
      solvers0[FLOW_SOL]->TurboAverageProcess(solvers0, geometry0, config[iZone], INFLOW);
      solvers0[FLOW_SOL]->TurboAverageProcess(solvers0, geometry0, config[iZone], OUTFLOW);
      if (config[iZone]->GetBoolGiles() && config[iZone]->GetSpatialFourier()) {
        auto convBoundNumerics =
            numerics[iZone][iInst][MESH_0][FLOW_SOL][CONV_BOUND_TERM + omp_get_thread_num() * MAX_TERMS];
        solvers0[FLOW_SOL]->PreprocessBCGiles(geometry0, config[iZone], convBoundNumerics, INFLOW);
        solvers0[FLOW_SOL]->PreprocessBCGiles(geometry0, config[iZone], convBoundNumerics, OUTFLOW);
      }
    }
    if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
      solvers0[SPECIES_SOL]->Preprocessing(geometry0, solvers0, config[iZone], MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS,
                                           true);
      solvers0[SPECIES_SOL]->InitiateComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
      solvers0[SPECIES_SOL]->CompleteComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
    }
    if (config[iZone]->GetWeaklyCoupledHeat()) {
      solvers0[HEAT_SOL]->SetHeatfluxAreas(geometry0, config[iZone]);
      solvers0[HEAT_SOL]->Preprocessing(geometry0, solvers0, config[iZone], MESH_0, NO_RK_ITER, RUNTIME_HEAT_SYS, true);
      solvers0[HEAT_SOL]->Postprocessing(geometry0, solvers0, config[iZone], MESH_0);
      solvers0[HEAT_SOL]->InitiateComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
      solvers0[HEAT_SOL]->CompleteComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
    }
  }
  END_SU2_OMP_PARALLEL

  if (config[iZone]->AddRadiation()) {
    solvers0[RAD_SOL]->Postprocessing(geometry0, solvers0, config[iZone], MESH_0);
    solvers0[RAD_SOL]->InitiateComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
    solvers0[RAD_SOL]->CompleteComms(geometry0, config[iZone], MpiQuantities::SOLUTION);
  }
}

void CDiscAdjFluidIteration::RegisterOutput(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                            unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];

  SU2_OMP_PARALLEL_(if (solvers0[ADJFLOW_SOL]->GetHasHybridParallel())) {
    /*--- Register conservative variables as output of the iteration ---*/

    if (config[iZone]->GetFluidProblem()) {
      solvers0[ADJFLOW_SOL]->RegisterOutput(geometry0, config[iZone]);
    }
    if (turbulent && !config[iZone]->GetFrozenViscDisc()) {
      solvers0[ADJTURB_SOL]->RegisterOutput(geometry0, config[iZone]);
    }
    if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
      solvers0[ADJSPECIES_SOL]->RegisterOutput(geometry0, config[iZone]);
    }
    if (config[iZone]->GetWeaklyCoupledHeat()) {
      solvers0[ADJHEAT_SOL]->RegisterOutput(geometry0, config[iZone]);
    }
    if (config[iZone]->AddRadiation()) {
      solvers0[ADJRAD_SOL]->RegisterOutput(geometry0, config[iZone]);
    }
    if (config[iZone]->GetFluidProblem() && !config[iZone]->GetMultizoneProblem()) {
      solvers0[FLOW_SOL]->RegisterVertexTractions(geometry0, config[iZone]);
    }
  }
  END_SU2_OMP_PARALLEL
}

bool CDiscAdjFluidIteration::Monitor(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                     CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                     CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                     CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  stopTime = SU2_MPI::Wtime();

  usedTime = stopTime - startTime;

  /*--- Write the convergence history for the fluid (only screen output) ---*/

  output->SetHistoryOutput(geometry[iZone][INST_0][MESH_0], solver[iZone][INST_0][MESH_0], config[iZone],
                           config[iZone]->GetTimeIter(), config[iZone]->GetOuterIter(), config[iZone]->GetInnerIter());

  return output->GetConvergence();
}
