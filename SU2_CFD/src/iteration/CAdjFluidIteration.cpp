/*!
 * \file CAdjFluidIteration.cpp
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

#include "../../include/iteration/CAdjFluidIteration.hpp"
#include "../../include/output/COutput.hpp"

void CAdjFluidIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                    CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                    CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                    CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  unsigned short iMesh;
  bool harmonicBalance = (config[ZONE_0]->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  bool dynamicMesh = config[ZONE_0]->GetGridMovement();
  unsigned long innerIter = 0;
  unsigned long timeIter = config[ZONE_0]->GetTimeIter();

  /*--- For the unsteady adjoint, load a new direct solution from a restart file. ---*/

  if (((dynamicMesh && timeIter == 0) || (config[iZone]->GetTimeMarching() != TimeMarching::STEADY)) && !harmonicBalance) {
    int directIter = SU2_TYPE::Int(config[iZone]->GetUnstAdjointIter()) - SU2_TYPE::Int(timeIter) - 1;
    if (rank == MASTER_NODE && iZone == ZONE_0 && (config[iZone]->GetTimeMarching() != TimeMarching::STEADY))
      cout << endl << " Loading flow solution from direct iteration " << directIter << "." << endl;
    solver[iZone][iInst][MESH_0][FLOW_SOL]->LoadRestart(
        geometry[iZone][iInst], solver[iZone][iInst], config[iZone], directIter, true);
  }

  /*--- Continuous adjoint Euler, Navier-Stokes or Reynolds-averaged Navier-Stokes (RANS) equations ---*/

  if ((innerIter == 0) || (config[iZone]->GetTimeMarching() != TimeMarching::STEADY)) {
    const auto kindSolver = config[iZone]->GetKindSolver();
    switch (kindSolver) {
      case MainSolver::ADJ_EULER:
      case MainSolver::ADJ_NAVIER_STOKES:
      case MainSolver::ADJ_RANS:
        config[iZone]->SetGlobalParam(kindSolver, RUNTIME_FLOW_SYS);
        break;
      default:
        break;
    }

    /*--- Solve the Euler, Navier-Stokes or Reynolds-averaged Navier-Stokes (RANS) equations (one iteration) ---*/

    if (rank == MASTER_NODE && iZone == ZONE_0)
      cout << "Begin direct solver to store flow data (single iteration)." << endl;

    if (rank == MASTER_NODE && iZone == ZONE_0)
      cout << "Compute residuals to check the convergence of the direct problem." << endl;

    integration[iZone][iInst][FLOW_SOL]->MultiGridIteration(geometry, solver, numerics, config,
                                                                     RUNTIME_FLOW_SYS, iZone, iInst);

    if (config[iZone]->GetKindSolver() == MainSolver::ADJ_RANS) {
      /*--- Solve the turbulence model ---*/

      config[iZone]->SetGlobalParam(MainSolver::ADJ_RANS, RUNTIME_TURB_SYS);
      integration[iZone][iInst][TURB_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                        RUNTIME_TURB_SYS, iZone, iInst);

      /*--- Solve transition model ---*/

      if (config[iZone]->GetKindTransModel() == TurbTransModel::LM) {
        config[iZone]->SetGlobalParam(MainSolver::ADJ_RANS, RUNTIME_TRANS_SYS);
        integration[iZone][iInst][TRANS_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                           RUNTIME_TRANS_SYS, iZone, iInst);
      }
    }

    /*--- Output the residual (visualization purpouses to identify if
     the direct solution is converged)---*/
    if (rank == MASTER_NODE && iZone == ZONE_0)
      cout << "log10[Maximum residual]: " << log10(solver[iZone][iInst][MESH_0][FLOW_SOL]->GetResMax(0))
           << ", located at point " << solver[iZone][iInst][MESH_0][FLOW_SOL]->GetPointMax(0) << "." << endl;

    /*--- Compute gradients of the flow variables, this is necessary for sensitivity computation,
     note that in the direct Euler problem we are not computing the gradients of the primitive variables ---*/

    if (config[iZone]->GetKindGradientMethod() == GREEN_GAUSS)
      solver[iZone][iInst][MESH_0][FLOW_SOL]->SetPrimitiveGradientGG(geometry[iZone][iInst][MESH_0],
                                                                               config[iZone]);
    if (config[iZone]->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES)
      solver[iZone][iInst][MESH_0][FLOW_SOL]->SetPrimitiveGradientLS(geometry[iZone][iInst][MESH_0],
                                                                               config[iZone]);

    /*--- Set contribution from cost function for boundary conditions ---*/

    for (iMesh = 0; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      /*--- Set the value of the non-dimensional coefficients in the coarse levels, using the fine level solution ---*/

      solver[iZone][iInst][iMesh][FLOW_SOL]->SetTotalCD(
          solver[iZone][iInst][MESH_0][FLOW_SOL]->GetTotalCD());
      solver[iZone][iInst][iMesh][FLOW_SOL]->SetTotalCL(
          solver[iZone][iInst][MESH_0][FLOW_SOL]->GetTotalCL());
      solver[iZone][iInst][iMesh][FLOW_SOL]->SetTotalCT(
          solver[iZone][iInst][MESH_0][FLOW_SOL]->GetTotalCT());
      solver[iZone][iInst][iMesh][FLOW_SOL]->SetTotalCQ(
          solver[iZone][iInst][MESH_0][FLOW_SOL]->GetTotalCQ());

      /*--- Compute the adjoint boundary condition on Euler walls ---*/

      solver[iZone][iInst][iMesh][ADJFLOW_SOL]->SetForceProjVector(
          geometry[iZone][iInst][iMesh], solver[iZone][iInst][iMesh], config[iZone]);
    }

    if (rank == MASTER_NODE && iZone == ZONE_0) cout << "End direct solver, begin adjoint problem." << endl;
  }
}
void CAdjFluidIteration::Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                 CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                 CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                 CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  const auto kindSolver = config[iZone]->GetKindSolver();
  switch (kindSolver) {
    case MainSolver::ADJ_EULER:
    case MainSolver::ADJ_NAVIER_STOKES:
    case MainSolver::ADJ_RANS:
      config[iZone]->SetGlobalParam(kindSolver, RUNTIME_ADJFLOW_SYS);
      break;
    default:
      break;
  }

  /*--- Iteration of the flow adjoint problem ---*/

  integration[iZone][iInst][ADJFLOW_SOL]->MultiGridIteration(geometry, solver, numerics, config,
                                                                      RUNTIME_ADJFLOW_SYS, iZone, iInst);

  /*--- Iteration of the turbulence model adjoint ---*/

  if ((config[iZone]->GetKindSolver() == MainSolver::ADJ_RANS) && (!config[iZone]->GetFrozenViscCont())) {
    /*--- Adjoint turbulence model solution ---*/

    config[iZone]->SetGlobalParam(MainSolver::ADJ_RANS, RUNTIME_ADJTURB_SYS);
    integration[iZone][iInst][ADJTURB_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                         RUNTIME_ADJTURB_SYS, iZone, iInst);
  }
}
void CAdjFluidIteration::Update(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  /*--- Dual time stepping strategy ---*/

  if ((config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
      (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) {
    /*--- Update dual time solver ---*/

    for (unsigned short iMesh = 0; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      integration[iZone][iInst][ADJFLOW_SOL]->SetDualTimeSolver(
          geometry[iZone][iInst][iMesh], solver[iZone][iInst][iMesh][ADJFLOW_SOL], config[iZone],
          iMesh);

      integration[iZone][iInst][ADJFLOW_SOL]->SetDualTimeGeometry(
          geometry[iZone][iInst][iMesh], solver[iZone][iInst][iMesh][MESH_SOL], config[iZone],
          iMesh);
    }
  }
}
