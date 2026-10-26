/*!
 * \file CTurboIteration.cpp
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

#include "../../include/iteration/CTurboIteration.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/output/CTurboOutput.hpp"

void CTurboIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                 CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                 CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                 CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  /*--- Average quantities at the inflow and outflow boundaries ---*/
  solver[iZone][iInst][MESH_0][FLOW_SOL]->TurboAverageProcess(solver[iZone][iInst][MESH_0],
                                                              geometry[iZone][iInst][MESH_0], config[iZone], INFLOW);
  solver[iZone][iInst][MESH_0][FLOW_SOL]->TurboAverageProcess(solver[iZone][iInst][MESH_0],
                                                              geometry[iZone][iInst][MESH_0], config[iZone], OUTFLOW);

  InitTurboPerformance(geometry[iZone][iInst][MESH_0], config, solver[iZone][iInst][MESH_0][FLOW_SOL]->GetFluidModel());
}

void CTurboIteration::Postprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                  CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                  CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                  CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  /*--- Average quantities at the inflow and outflow boundaries ---*/
  solver[iZone][iInst][MESH_0][FLOW_SOL]->TurboAverageProcess(solver[iZone][iInst][MESH_0],
                                                              geometry[iZone][iInst][MESH_0], config[iZone], INFLOW);
  solver[iZone][iInst][MESH_0][FLOW_SOL]->TurboAverageProcess(solver[iZone][iInst][MESH_0],
                                                              geometry[iZone][iInst][MESH_0], config[iZone], OUTFLOW);

  /*--- Gather Inflow and Outflow quantities on the Master Node to compute performance ---*/

  solver[iZone][iInst][MESH_0][FLOW_SOL]->GatherInOutAverageValues(config[iZone], geometry[iZone][iInst][MESH_0]);

  /*--- Compute the turboperformance ---*/

  solver[iZone][iInst][MESH_0][FLOW_SOL]->ComputeTurboBladePerformance(geometry[iZone][iInst][MESH_0], config[iZone],
                                                                       iZone);
}

void CTurboIteration::InitTurboPerformance(CGeometry* geometry, CConfig** config, CFluidModel* fluid) {
  turbomachineryStagePerformance = std::make_shared<CTurbomachineryStagePerformance>(*fluid);
}
