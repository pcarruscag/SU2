/*!
 * \file CFEMFluidIteration.cpp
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

#include "../../include/iteration/CFEMFluidIteration.hpp"
#include "../../include/output/COutput.hpp"

void CFEMFluidIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                    CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                    CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                    CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  unsigned long timeIter = config[ZONE_0]->GetTimeIter();
  const bool restart = (config[ZONE_0]->GetRestart() || config[ZONE_0]->GetRestartFlow());

  /*--- Set the initial condition if this is not a restart. ---*/
  if (timeIter == 0 && !restart)
    solver[iZone][iInst][MESH_0][FLOW_SOL]->SetInitialCondition(geometry[iZone][iInst], solver[iZone][iInst],
                                                                config[iZone], timeIter);
}

void CFEMFluidIteration::Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                 CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                 CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                 CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED
  /*--- Update global parameters ---*/

  const auto kindSolver = config[iZone]->GetKindSolver();
  switch (kindSolver) {
    case MainSolver::FEM_EULER:
    case MainSolver::DISC_ADJ_FEM_EULER:
    case MainSolver::FEM_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_FEM_NS:
    case MainSolver::FEM_RANS:
    case MainSolver::DISC_ADJ_FEM_RANS:
    case MainSolver::FEM_LES:
      config[iZone]->SetGlobalParam(kindSolver, RUNTIME_FLOW_SYS);
      break;
    default:
      break;
  }

  /*--- Solve the Euler, Navier-Stokes, RANS or LES equations (one iteration) ---*/

  integration[iZone][iInst][FLOW_SOL]->SingleGridIteration(geometry, solver, numerics, config, RUNTIME_FLOW_SYS, iZone,
                                                           iInst);
}

void CFEMFluidIteration::Update(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {}

void CFEMFluidIteration::Postprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                     CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                     CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                     CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {}
