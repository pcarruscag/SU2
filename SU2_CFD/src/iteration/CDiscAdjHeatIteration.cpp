/*!
 * \file CDiscAdjHeatIteration.cpp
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

#include "../../include/iteration/CDiscAdjHeatIteration.hpp"
#include "../../include/output/COutput.hpp"

void CDiscAdjHeatIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                       CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                       CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                       CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  const auto timeIter = config[iZone]->GetTimeIter();
  const bool dualTime1st = (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  const bool dualTime2nd = (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool dualTime = (dualTime1st || dualTime2nd);

  auto solvers = solver[iZone][iInst];

  /*--- For the unsteady adjoint, load direct solutions from restart files. ---*/

  if (config[iZone]->GetTimeMarching() != TimeMarching::STEADY) {
    const int directIter = static_cast<int>(config[iZone]->GetUnstAdjointIter()) -
                            static_cast<int>(timeIter) - 2 + dualTime;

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
          solvers[iMesh][HEAT_SOL]->GetNodes()->SetSolutionTimeN();
        }
      }

      /*--- If required load another time step. Push the previous time step to n-1 and the
       loaded time step to n. ---*/
      if (dualTime2nd) {
        LoadUnsteadySolution(geometry, solver, config, iZone, iInst, directIter - 1);

        for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
          solvers[iMesh][HEAT_SOL]->GetNodes()->SetSolutionTimeN1();
          solvers[iMesh][HEAT_SOL]->GetNodes()->SetSolutionTimeN();
        }
      }

      /*--- Load current solution. ---*/
      LoadUnsteadySolution(geometry, solver, config, iZone, iInst, directIter);
    }
    if ((timeIter > 0) && dualTime) {
      /*--- Temporarily store the loaded solution in the Solution_Old array ---*/
      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++)
        solvers[iMesh][HEAT_SOL]->SetOldSolution();

      /*--- Move timestep n to current solution. ---*/
      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        for (auto iPoint = 0ul; iPoint < geometry[iZone][iInst][iMesh]->GetnPoint(); iPoint++) {
          solvers[iMesh][HEAT_SOL]->GetNodes()->SetSolution(
              iPoint, solvers[iMesh][HEAT_SOL]->GetNodes()->GetSolutionTimeN(iPoint));
        }
      }

      /*--- Finally, place the loaded solution in the correct place (n or n-1 depending on order). ---*/
      for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        auto* heatSol = solvers[iMesh][HEAT_SOL];
        for (auto iPoint = 0ul; iPoint < geometry[iZone][iInst][iMesh]->GetnPoint(); iPoint++) {
          if (dualTime2nd) {
            /*--- If required also move timestep n-1 to timestep n. ---*/
            heatSol->GetNodes()->SetSolutionTimeN(iPoint, heatSol->GetNodes()->GetSolutionTimeN1(iPoint));
            heatSol->GetNodes()->SetSolutionTimeN1(iPoint, heatSol->GetNodes()->GetSolutionOld(iPoint));
          } else {
            heatSol->GetNodes()->SetSolutionTimeN(iPoint, heatSol->GetNodes()->GetSolutionOld(iPoint));
          }
        }
      }
    }
  }

  /*--- Store flow solution also in the adjoint solver in order to be able to reset it later ---*/

  if (timeIter == 0 || dualTime) {
    for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      for (auto iPoint = 0ul; iPoint < geometry[iZone][iInst][iMesh]->GetnPoint(); iPoint++) {
        solvers[iMesh][ADJHEAT_SOL]->GetNodes()->SetSolutionDirect(
            iPoint, solvers[iMesh][HEAT_SOL]->GetNodes()->GetSolution(iPoint));
      }
    }
  }

  solvers[MESH_0][ADJHEAT_SOL]->Preprocessing(
      geometry[iZone][iInst][MESH_0], solvers[MESH_0], config[iZone], MESH_0, 0, RUNTIME_ADJHEAT_SYS, false);
}

void CDiscAdjHeatIteration::LoadUnsteadySolution(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                                                  unsigned short iZone, unsigned short iInst,
                                                  int directIter) {
  SU2_ZONE_SCOPED
  auto solvers = solver[iZone][iInst];
  auto geometries = geometry[iZone][iInst];

  if (directIter >= 0) {
    if (rank == MASTER_NODE)
      cout << " Loading heat solution from direct iteration " << directIter << " for zone " << iZone << "." << endl;

    solvers[MESH_0][HEAT_SOL]->LoadRestart(geometries, solvers, config[iZone], directIter, false);
  }
  else {
    /*--- If there is no solution file we set the freestream condition ---*/
    if (rank == MASTER_NODE)
      cout << " Setting freestream conditions at direct iteration " << directIter << " for zone " << iZone << "." << endl;

    for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      solvers[iMesh][HEAT_SOL]->SetFreeStreamSolution(config[iZone]);
      solvers[iMesh][HEAT_SOL]->Postprocessing(geometries[iMesh], solvers[iMesh], config[iZone], iMesh);
    }
  }
}

void CDiscAdjHeatIteration::IterateDiscAdj(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                                           unsigned short iZone, unsigned short iInst, bool crossTerm) {
  SU2_ZONE_SCOPED

  solver[iZone][iInst][MESH_0][ADJHEAT_SOL]->ExtractAdjointSolution(geometry[iZone][iInst][MESH_0],
                                                                             config[iZone], crossTerm);
}

void CDiscAdjHeatIteration::InitializeAdjoint(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                              unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  /*--- Initialize the adjoints the solution variables ---*/

  AD::ResizeAdjoints();
  AD::BeginUseAdjoints();
  solver[iZone][iInst][MESH_0][ADJHEAT_SOL]->SetAdjointOutput(geometry[iZone][iInst][MESH_0], config[iZone]);
  AD::EndUseAdjoints();
}

void CDiscAdjHeatIteration::RegisterInput(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                          unsigned short iZone, unsigned short iInst, RECORDING kindRecording) {
  SU2_ZONE_SCOPED
  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometry0 = geometry[iZone][iInst][MESH_0];

  if (kindRecording == RECORDING::SOLUTION_VARIABLES || kindRecording == RECORDING::SOLUTION_AND_MESH) {
    /*--- Register flow and turbulent variables as input ---*/

    solvers0[ADJHEAT_SOL]->RegisterSolution(geometry0, config[iZone]);

    solvers0[ADJHEAT_SOL]->RegisterVariables(geometry0, config[iZone]);
  }
  else if (kindRecording == RECORDING::MESH_COORDS) {
    /*--- Register node coordinates as input ---*/

    geometry0->RegisterCoordinates();
  }
  else if (kindRecording == RECORDING::MESH_DEFORM) {
    /*--- Register the variables of the mesh deformation ---*/
    /*--- Undeformed mesh coordinates ---*/
    solvers0[ADJMESH_SOL]->RegisterSolution(geometry0, config[iZone]);

    /*--- Boundary displacements ---*/
    solvers0[ADJMESH_SOL]->RegisterVariables(geometry0, config[iZone]);
  }
}

void CDiscAdjHeatIteration::SetDependencies(CSolver***** solver, CGeometry**** geometry, CNumerics****** numerics,
                                            CConfig** config, unsigned short iZone, unsigned short iInst,
                                            RECORDING kindRecording) {
  SU2_ZONE_SCOPED

  auto solvers0 = solver[iZone][iInst][MESH_0];
  auto geometries = geometry[iZone][iInst];

  if ((kindRecording == RECORDING::MESH_COORDS) ||
      (kindRecording == RECORDING::CLEAR_INDICES) ||
      (kindRecording == RECORDING::SOLUTION_AND_MESH)) {
    /*--- Update geometry to get the influence on other geometry variables (normals, volume etc) ---*/

    CGeometry::UpdateGeometry(geometries, config[iZone]);

    CGeometry::ComputeWallDistance(config, geometry);
  }

  solvers0[HEAT_SOL]->SetHeatfluxAreas(geometries[MESH_0], config[iZone]);

  solvers0[HEAT_SOL]->Preprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0, NO_RK_ITER, RUNTIME_HEAT_SYS, true);
  solvers0[HEAT_SOL]->Postprocessing(geometries[MESH_0], solvers0, config[iZone], MESH_0);

  solvers0[HEAT_SOL]->InitiateComms(geometries[MESH_0], config[iZone], MpiQuantities::SOLUTION);
  solvers0[HEAT_SOL]->CompleteComms(geometries[MESH_0], config[iZone], MpiQuantities::SOLUTION);
}

void CDiscAdjHeatIteration::RegisterOutput(CSolver***** solver, CGeometry**** geometry, CConfig** config,
                                           unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  solver[iZone][iInst][MESH_0][ADJHEAT_SOL]->RegisterOutput(geometry[iZone][iInst][MESH_0], config[iZone]);
}

bool CDiscAdjHeatIteration::Monitor(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                    CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                    CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                    CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  output->SetHistoryOutput(geometry[iZone][INST_0][MESH_0], solver[iZone][INST_0][MESH_0], config[iZone],
                            config[iZone]->GetTimeIter(), config[iZone]->GetOuterIter(),
                            config[iZone]->GetInnerIter());

  return output->GetConvergence();
}
