/*!
 * \file CHeatIteration.cpp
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

#include "../../include/iteration/CHeatIteration.hpp"
#include "../../include/output/COutput.hpp"

void CHeatIteration::Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                             CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                             CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                             unsigned short iInst) {
  SU2_ZONE_SCOPED

  /*--- Update global parameters ---*/

  config[iZone]->SetGlobalParam(MainSolver::HEAT_EQUATION, RUNTIME_HEAT_SYS);

  integration[iZone][iInst][HEAT_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                    RUNTIME_HEAT_SYS, iZone, iInst);
}

void CHeatIteration::Update(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                            CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                            CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                            unsigned short iInst) {
  SU2_ZONE_SCOPED

  /*--- Update dual time solver ---*/
  if ((config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
      (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) {

    for (auto iMesh = 0u; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      integration[iZone][iInst][HEAT_SOL]->SetDualTimeSolver(geometry[iZone][iInst][iMesh],
                                                                      solver[iZone][iInst][iMesh][HEAT_SOL],
                                                                      config[iZone], iMesh);

      integration[iZone][iInst][HEAT_SOL]->SetDualTimeGeometry(geometry[iZone][iInst][iMesh],
                                                                        solver[iZone][iInst][iMesh][MESH_SOL],
                                                                        config[iZone], iMesh);
    }
  }
}
