/*!
 * \file iteration_structure.cpp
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

#include "../../include/iteration/CIteration.hpp"

#include "../../include/output/COutput.hpp"
#include "../../include/solvers/CFEASolver.hpp"

void CIteration::SetGridMovement(CGeometry** geometry, CSurfaceMovement* surfaceMovement,
                                 CVolumetricMovement* gridMovement, CSolver*** solver, CConfig* config,
                                 unsigned long intIter, unsigned long timeIter) {
  SU2_ZONE_SCOPED

  unsigned short kindGridMovement = config->GetKindGridMovement();
  bool adjoint = config->GetContinuousAdjoint();

  unsigned short valIZone = config->GetiZone();

  /*--- Perform mesh movement depending on specified type ---*/
  switch (kindGridMovement) {
    case RIGID_MOTION:

      if (rank == MASTER_NODE) cout << endl << " Performing rigid mesh transformation." << endl;

      /*--- Move each node in the volume mesh using the specified type
       of rigid mesh motion. These routines also compute analytic grid
       velocities for the fine mesh. ---*/

      gridMovement->RigidTranslation(geometry[MESH_0], config, valIZone, timeIter);
      gridMovement->RigidPlunging(geometry[MESH_0], config, valIZone, timeIter);
      gridMovement->RigidPitching(geometry[MESH_0], config, valIZone, timeIter);
      gridMovement->RigidRotation(geometry[MESH_0], config, valIZone, timeIter);

      /*--- Update the multigrid structure after moving the finest grid,
       including computing the grid velocities on the coarser levels. ---*/

      gridMovement->UpdateMultiGrid(geometry, config);

      break;

    case STEADY_TRANSLATION:
      /*--- Set or update the translating frame mesh movement with the current translation rates,
       * which might be altered via the python interface. ---*/

      if (rank == MASTER_NODE) cout << "\n Setting translational grid velocities." << endl;

      /*--- Set the translational velocity on all grid levels. ---*/

      for (auto iMGlevel = 0u; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
        geometry[iMGlevel]->SetTranslationalVelocity(config, iMGlevel == 0);

      break;

    case ROTATING_FRAME:
      /*--- Set or update the rotating frame mesh movement with the current translation and rotation
       * rates, which might be altered via the python interface. ---*/

      if (rank == MASTER_NODE) cout << "\n Setting rotating frame grid velocities." << endl;

      /*--- Set the grid velocities on all multigrid levels for a steadily
         rotating reference frame. ---*/

      for (auto iMGlevel = 0u; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        geometry[iMGlevel]->SetRotationalVelocity(config, iMGlevel == 0);
        geometry[iMGlevel]->SetShroudVelocity(config);
      }

      break;
  }

  if (config->GetSurfaceMovement(AEROELASTIC) || config->GetSurfaceMovement(AEROELASTIC_RIGID_MOTION) ||
      config->GetSurfaceMovement(MOVING_WALL)) {
    /*--- Apply rigid mesh transformation to entire grid first, if necessary ---*/

    if (intIter == 0) {
      if (kindGridMovement == AEROELASTIC_RIGID_MOTION) {
        if (rank == MASTER_NODE) cout << endl << " Performing rigid mesh transformation." << endl;

        /*--- Move each node in the volume mesh using the specified type
         of rigid mesh motion. These routines also compute analytic grid
         velocities for the fine mesh. ---*/

        gridMovement->RigidTranslation(geometry[MESH_0], config, valIZone, timeIter);
        gridMovement->RigidPlunging(geometry[MESH_0], config, valIZone, timeIter);
        gridMovement->RigidPitching(geometry[MESH_0], config, valIZone, timeIter);
        gridMovement->RigidRotation(geometry[MESH_0], config, valIZone, timeIter);

        /*--- Update the multigrid structure after moving the finest grid,
         including computing the grid velocities on the coarser levels. ---*/

        gridMovement->UpdateMultiGrid(geometry, config);
      }
      if (config->GetSurfaceMovement(MOVING_WALL)) {
        for (auto iMGlevel = 0u; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
          geometry[iMGlevel]->SetWallVelocity(config, iMGlevel == 0u);
        }
      }

    }

    /*--- Use the if statement to move the grid only at selected dual time step iterations. ---*/
    else if (intIter % config->GetAeroelasticIter() == 0) {
      if (rank == MASTER_NODE) cout << endl << " Solving aeroelastic equations and updating surface positions." << endl;

      /*--- Solve the aeroelastic equations for the new node locations of the moving markers(surfaces) ---*/

      solver[MESH_0][FLOW_SOL]->Aeroelastic(surfaceMovement, geometry[MESH_0], config, timeIter);

      /*--- Deform the volume grid around the new boundary locations ---*/

      if (rank == MASTER_NODE) cout << " Deforming the volume grid due to the aeroelastic movement." << endl;
      gridMovement->SetVolumeDeformation(geometry[MESH_0], config, true);

      /*--- Update the grid velocities on the fine mesh using finite
       differencing based on node coordinates at previous times. ---*/

      if (rank == MASTER_NODE) cout << " Computing grid velocities by finite differencing." << endl;
      geometry[MESH_0]->SetGridVelocity(config);

      /*--- Update the multigrid structure after moving the finest grid,
       including computing the grid velocities on the coarser levels. ---*/

      gridMovement->UpdateMultiGrid(geometry, config);
    }
  }

  if (config->GetSurfaceMovement(EXTERNAL) || config->GetSurfaceMovement(EXTERNAL_ROTATION)) {
    /*--- Apply rigid rotation to entire grid first, if necessary ---*/

    if (kindGridMovement == EXTERNAL_ROTATION) {
      if (rank == MASTER_NODE) cout << " Updating node locations by rigid rotation." << endl;
      gridMovement->RigidRotation(geometry[MESH_0], config, valIZone, timeIter);
    }

    /*--- Load new surface node locations from external files ---*/

    if (rank == MASTER_NODE) cout << " Updating surface locations from file." << endl;
    surfaceMovement->SetExternalDeformation(geometry[MESH_0], config, valIZone, timeIter);

    /*--- Deform the volume grid around the new boundary locations ---*/

    if (rank == MASTER_NODE) cout << " Deforming the volume grid." << endl;
    gridMovement->SetVolumeDeformation(geometry[MESH_0], config, true);

    /*--- Update the grid velocities on the fine mesh using finite
       differencing based on node coordinates at previous times. ---*/

    if (!adjoint) {
      if (rank == MASTER_NODE) cout << " Computing grid velocities by finite differencing." << endl;
      geometry[MESH_0]->SetGridVelocity(config);
    }

    /*--- Update the multigrid structure after moving the finest grid,
       including computing the grid velocities on the coarser levels. ---*/

    gridMovement->UpdateMultiGrid(geometry, config);
  }
}

void CIteration::SetMeshDeformation(CGeometry** geometry, CSolver** solver, CNumerics*** numerics, CConfig* config,
                                    RECORDING kindRecording) {
  SU2_ZONE_SCOPED
  if (!config->GetDeformMesh()) return;

  /*--- Perform the elasticity mesh movement ---*/

  bool wasActive = false;
  if ((kindRecording != RECORDING::MESH_DEFORM) && !config->GetMultizoneProblem()) {
    /*--- In a primal run, AD::TapeActive returns a false ---*/
    /*--- In any other recordings, the tape is passive during the deformation. ---*/
    wasActive = AD::BeginPassive();
  }

  /*--- Set the stiffness of each element mesh into the mesh numerics ---*/

  solver[MESH_SOL]->SetMeshStiffness(numerics[MESH_SOL], config);

  /*--- Deform the volume grid around the new boundary locations ---*/

  solver[MESH_SOL]->DeformMesh(geometry, numerics[MESH_SOL], config);

  /*--- Continue recording. ---*/
  AD::EndPassive(wasActive);
}

void CIteration::Output(COutput* output, CGeometry**** geometry, CSolver***** solver, CConfig** config,
                        unsigned long innerIter, bool stopCalc, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  output->SetResultFiles(geometry[iZone][INST_0][MESH_0], config[iZone], solver[iZone][INST_0][MESH_0], innerIter);
}

void CIteration::InitTurboPerformance(CGeometry* geometry, CConfig** config, CFluidModel* fluid, unsigned short iZone) {
  turbomachineryStagePerformance = std::make_shared<CTurbomachineryStagePerformance>(*fluid);
}

void CIteration::ComputeTurboPerformance(CSolver***** solver, CGeometry**** geometryContainer,
                                         CConfig** configContainer) {
  // Computes the turboperformance per blade in zone iBlade
  const auto nZone = configContainer[ZONE_0]->GetnZone();

  if (rank == MASTER_NODE) {
    auto turbomachineryBladePerformances = GetBladesPerformanceVector(solver, nZone);

    auto nSpan = configContainer[ZONE_0]->GetnSpanWiseSections();
    auto inState = turbomachineryBladePerformances[ZONE_0]->GetBladesPerformances().at(nSpan)->GetInletState();
    nSpan = configContainer[nZone - 1]->GetnSpanWiseSections();
    auto outState = turbomachineryBladePerformances[nZone - 1]->GetBladesPerformances().at(nSpan)->GetOutletState();

    turbomachineryStagePerformance->ComputePerformanceStage(inState, outState, configContainer[nZone - 1]);
  }
}
