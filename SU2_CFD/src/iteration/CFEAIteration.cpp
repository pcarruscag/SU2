/*!
 * \file CFEAIteration.cpp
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

#include "../../include/iteration/CFEAIteration.hpp"
#include "../../include/output/COutput.hpp"

void CFEAIteration::Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                            CNumerics****** numerics, CConfig** config, CSurfaceMovement** surface_movement,
                            CVolumetricMovement*** grid_movement, CFreeFormDefBox*** FFDBox, unsigned short iZone,
                            unsigned short valIInst) {
  SU2_ZONE_SCOPED
  bool StopCalc = false;
  unsigned long intIter = 0;

  const unsigned long timeIter = config[iZone]->GetTimeIter();
  const unsigned long nIncrements = config[iZone]->GetNumberIncrements();

  const bool nonlinear = (config[iZone]->GetGeometricConditions() == StructDeformation::LARGE);
  const bool linear = (config[iZone]->GetGeometricConditions() == StructDeformation::SMALL);
  const bool heat = config[iZone]->GetWeaklyCoupledHeat();
  const bool disc_adj_fem = config[iZone]->GetDiscreteAdjoint();

  /*--- Loads applied in steps (not used for discrete adjoint). ---*/
  const bool incrementalLoad = config[iZone]->GetIncrementalLoad() && !disc_adj_fem;

  /*--- We need to restore the current inner iter in discrete adjoint cases because file output depends on it. ---*/
  const auto curIter = config[iZone]->GetInnerIter();

  CGeometry** geo = geometry[iZone][valIInst];
  CIntegration* feaIntegration = integration[iZone][valIInst][FEA_SOL];
  CSolver* feaSolver = solver[iZone][valIInst][MESH_0][FEA_SOL];

  const auto nPoint = geo[MESH_0]->GetnPoint();
  const auto nDim = geo[MESH_0]->GetnDim();

  su2activematrix Coords;
  if (nonlinear && heat && Coords.empty()) {
    /*--- Save the mesh coordinates to solve the heat equations in the deformed configuration
     * and then restore the coordinates for the FEA solver. We could use CoordsOld of CPoint but
     * that would require accounting for a lot of physics-specific logic in a geometry class. ---*/
    Coords = geo[MESH_0]->nodes->GetCoord();
  }

  auto IterateHeat = [&]() {
    /*--- Update the FVM mesh for the heat solver based on the structural deformations. ---*/
    if (nonlinear) {
      SU2_OMP_PARALLEL_(for schedule(static))
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
        for (auto iDim = 0u; iDim < nDim; ++iDim) {
          geo[MESH_0]->nodes->SetCoord(iPoint, iDim, Coords(iPoint, iDim) + feaSolver->GetNodes()->GetSolution(iPoint, iDim));
        }
      }
      END_SU2_OMP_PARALLEL

      CGeometry::UpdateGeometry(geo, config[iZone]);
    }

    config[iZone]->SetGlobalParam(MainSolver::HEAT_EQUATION, RUNTIME_HEAT_SYS);
    integration[iZone][valIInst][HEAT_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                      RUNTIME_HEAT_SYS, iZone, valIInst);

    /*--- Restore the coordinates for the FEA solver. ---*/
    if (nonlinear) {
      SU2_OMP_PARALLEL_(for schedule(static))
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
        for (auto iDim = 0u; iDim < nDim; ++iDim) {
          geo[MESH_0]->nodes->SetCoord(iPoint, iDim, Coords(iPoint, iDim));
        }
      }
      END_SU2_OMP_PARALLEL
    }
  };

  auto iterate = [&](unsigned long intIter) {
    config[iZone]->SetInnerIter(intIter);

    /*--- Heat transfer equations. ---*/
    if (heat) IterateHeat();

    /*--- FEA equations. ---*/
    config[iZone]->SetGlobalParam(MainSolver::FEM_ELASTICITY, RUNTIME_FEA_SYS);
    feaIntegration->StructuralIteration(geometry, solver, numerics, config, RUNTIME_FEA_SYS, iZone, valIInst);

    if (!disc_adj_fem) {
      StopCalc = Monitor(output, integration, geometry, solver, numerics, config, surface_movement, grid_movement,
                         FFDBox, iZone, INST_0);
    }
  };


  if (linear || (nonlinear && !incrementalLoad)) {
    /*--- THIS IS THE DIRECT APPROACH (NO INCREMENTAL LOAD APPLIED) ---*/
    /*--- Newton-Raphson subiterations ---*/

    for (intIter = 0; intIter < config[iZone]->GetnInnerIter(); intIter++) {
      iterate(intIter);

      /*--- Limit to only one iteration for the discrete adjoint recording, restore inner iter (see above) ---*/
      if (disc_adj_fem) {
        config[iZone]->SetInnerIter(curIter);
        break;
      }
      /*--- Linear elasticity without thermal effects and double precision only needs one iteration. ---*/
      if (!std::is_same_v<su2mixedfloat, float> && linear && !heat) {
        output->SetConvergence(true);
        break;
      }
      /*--- Normal stopping criteria. ---*/
      if (StopCalc && intIter > 0) break;
    }
    return;
  }

  /*--- THIS IS THE INCREMENTAL LOAD APPROACH (only makes sense for nonlinear) ---*/

  /*--- Assume the initial load increment as 1.0 ---*/
  feaSolver->SetLoadIncrement(0, 1.0);
  feaSolver->SetForceCoeff(1.0);

  /*--- Run two nonlinear iterations to check if incremental loading can be skipped ---*/
  for (intIter = 0; intIter < 2; ++intIter) {
    iterate(intIter);
  }

  /*--- Early return if we already meet the convergence criteria. ---*/
  if (StopCalc) return;

  /*--- Check user-defined criteria to either increment loads or continue with NR iterations. ---*/
  bool meetCriteria = true;
  for (int i = 0; i < 3; ++i) {
    meetCriteria &= (log10(feaSolver->GetResFEM(i)) < config[iZone]->GetIncLoadCriteria(i));
  }

  /*--- If the criteria is met, i.e. the load is not too large, continue the regular calculation. ---*/
  if (meetCriteria) {
    for (intIter = 2; intIter < config[iZone]->GetnInnerIter(); intIter++) {
      iterate(intIter);
      if (StopCalc) break;
    }
    return;
  }

  /*--- If the criteria is not met, a whole set of subiterations for the different loads must be done.
   * Restore solution to initial. Because we ramp the load from zero, in multizone cases it is not
   * adequate to take "old values" as those will be for maximum loading on the previous outer iteration. ---*/

  feaSolver->SetInitialCondition(geometry[iZone][valIInst], solver[iZone][valIInst], config[iZone],
                                 timeIter);

  /*--- For the number of increments ---*/
  for (auto iIncrement = 1ul; iIncrement <= nIncrements; iIncrement++) {
    /*--- Set the load increment and the initial condition, and output the
     * parameters of UTOL, RTOL, ETOL for the previous iteration ---*/

    su2double loadIncrement = su2double(iIncrement) / nIncrements;
    feaSolver->SetLoadIncrement(iIncrement, loadIncrement);

    /*--- Set the convergence monitor to false, to force the solver to converge every subiteration. ---*/
    output->SetConvergence(false);

    if (rank == MASTER_NODE) cout << "\nIncremental load: increment " << iIncrement << endl;

    /*--- Newton-Raphson subiterations ---*/

    for (intIter = 0; intIter < config[iZone]->GetnInnerIter(); intIter++) {
      iterate(intIter);
      if (StopCalc && intIter > 0) break;
    }
  }
  /*--- Just to be sure, set default increment settings. ---*/
  feaSolver->SetLoadIncrement(0, 1.0);
}

void CFEAIteration::Update(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                           CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                           CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                           unsigned short iInst) {
  SU2_ZONE_SCOPED
  CSolver* feaSolver = solver[iZone][iInst][MESH_0][FEA_SOL];

  /*----------------- Update structural solver ----------------------*/

  if (config[iZone]->GetTimeDomain()) {
    integration[iZone][iInst][FEA_SOL]->SetDualTimeSolver(geometry[iZone][iInst][MESH_0], feaSolver,
                                                                   config[iZone], MESH_0);
  } else if (config[iZone]->GetFSISimulation() && config[iZone]->GetRelaxation()) {
    /*--- For FSI problems with relaxation, output the relaxed result, which is the one transferred into the fluid
     * domain (for consistent restart purposes). ---*/
    if (config[iZone]->GetKindTimeIntSchemeFEA() == StructTimeInt::NEWMARK_IMPLICIT) {
      feaSolver->ImplicitNewmarkRelaxation(geometry[iZone][iInst][MESH_0], config[iZone]);
    }
  }
}

void CFEAIteration::Predictor(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                              CSolver***** solver, CNumerics****** numerics, CConfig** config,
                              CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                              CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  CSolver* feaSolver = solver[iZone][iInst][MESH_0][FEA_SOL];

  feaSolver->PredictStructDisplacement(geometry[iZone][iInst][MESH_0], config[iZone]);
}

void CFEAIteration::Relaxation(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                               CSolver***** solver, CNumerics****** numerics, CConfig** config,
                               CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                               CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  CSolver* feaSolver = solver[iZone][iInst][MESH_0][FEA_SOL];

  /*-------------------- Aitken's relaxation ------------------------*/

  /*------------------- Compute the coefficient ---------------------*/

  feaSolver->ComputeAitkenCoefficient(geometry[iZone][iInst][MESH_0], config[iZone],
                                       config[iZone]->GetOuterIter());

  /*----------------- Set the relaxation parameter ------------------*/

  feaSolver->SetAitkenRelaxation(geometry[iZone][iInst][MESH_0], config[iZone]);
}

bool CFEAIteration::Monitor(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                            CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                            CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                            unsigned short iInst) {
  SU2_ZONE_SCOPED
  stopTime = SU2_MPI::Wtime();

  usedTime = stopTime - startTime;

  output->SetHistoryOutput(geometry[iZone][iInst][MESH_0], solver[iZone][iInst][MESH_0],
                           config[iZone], config[iZone]->GetTimeIter(), config[iZone]->GetOuterIter(),
                           config[iZone]->GetInnerIter());

  return output->GetConvergence();
}

void CFEAIteration::Solve(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                          CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                          CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                          unsigned short iInst) {
  SU2_ZONE_SCOPED
  /*------------------ Structural subiteration ----------------------*/
  Iterate(output, integration, geometry, solver, numerics, config, surfaceMovement, gridMovement, ffdBox, iZone,
          iInst);

  if (multizone && !config[iZone]->GetTimeDomain()) {
    Output(output, geometry, solver, config, config[iZone]->GetOuterIter(), false, iZone, iInst);
  }
}
