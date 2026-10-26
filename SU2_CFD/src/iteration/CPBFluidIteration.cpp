/*!
 * \file CPBFluidIteration.cpp
 * \brief Main subroutines used by SU2_CFD
 * \author T. Aalbers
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

#include "../../include/iteration/CPBFluidIteration.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/integration/CIntegration.hpp"

void CPBFluidIteration::Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  const bool frozenVisc = (config[iZone]->GetContinuousAdjoint() && config[iZone]->GetFrozenViscCont()) ||
                          (config[iZone]->GetDiscreteAdjoint() && config[iZone]->GetFrozenViscDisc());
  const bool discAdj = (config[iZone]->GetDiscreteAdjoint());
  const bool periodic = (config[iZone]->GetnMarkerPeriodic() > 0);

  const unsigned short nCorrections = config[iZone]->GetSIMPLEOptions().nCorrectionsPISO;

  /*--- Solve the Euler, Navier-Stokes, RANS equations. ---*/

  const auto mainSolver = config[iZone]->GetKindSolver();
  config[iZone]->SetGlobalParam(mainSolver, RUNTIME_FLOW_SYS);

  /*--- Solve the momentum equations (to find the predicted velocity u*). ---*/

  integration[iZone][iInst][FLOW_SOL]->MultiGridIteration(geometry, solver, numerics, config, RUNTIME_FLOW_SYS, iZone,
                                                          iInst);

  /*--- The momentum coefficients (resulting from the flow solution) are set only once
  at the start of the corrections. These coefficients make up the entirety of the coefficient
  matrix (Jacobian) used by the Poisson solver. Currently the matrix is redefined each correction
  but as the coefficients are frozen this doesnt/shouldnt change the matrix at all. ---*/

  /*--- The mass fluxes at the cell edges then follow from Rhie-Chow interpolation. ---*/

  SU2_OMP_PARALLEL {
    solver[iZone][iInst][MESH_0][POISSON_SOL]->SetMomCoeff(geometry[iZone][iInst][MESH_0], solver[iZone][iInst][MESH_0],
                                                           config[iZone], periodic, MESH_0);

    solver[iZone][iInst][MESH_0][FLOW_SOL]->ComputeEdgeMassFluxesRhieChow(geometry[iZone][iInst][MESH_0],
                                                                          solver[iZone][iInst][MESH_0], config[iZone]);
  }
  END_SU2_OMP_PARALLEL

  /*--- Solve the pressure poisson (correction) equation ---*/

  config[iZone]->SetGlobalParam(MainSolver::POISSON_EQUATION, RUNTIME_POISSON_SYS);

  for (unsigned short iCorrection = 0; iCorrection < nCorrections; ++iCorrection) {
    /*--- For later corrections (PISO) the pressure equation has an additional div(H(u')/A_p) term on the right side, u'
     * is computed in the last correction routine. ---*/

    if (iCorrection > 0) {
      SU2_OMP_PARALLEL
      solver[iZone][iInst][MESH_0][POISSON_SOL]->ComputeHbyA(geometry[iZone][iInst][MESH_0],
                                                             solver[iZone][iInst][MESH_0], config[iZone], MESH_0);
      END_SU2_OMP_PARALLEL
    }

    /*--- Solve the pressure Poisson equation to find p' i.e. div(V/A_p * grad(p')) = div rhou*}. This
    call opens its own parallel region internally, so it must not be nested inside one of ours. ---*/

    integration[iZone][iInst][POISSON_SOL]->SingleGridIteration(geometry, solver, numerics, config, RUNTIME_POISSON_SYS,
                                                                iZone, iInst);

    /*--- The velocity and pressure are corrected based on the solution to the Poisson problem i.e. p* = p + p' and
     * rhou** = rhou* - V/Ap * p' ---*/

    SU2_OMP_PARALLEL
    solver[iZone][iInst][MESH_0][FLOW_SOL]->ApplyPressureVelocityCorrection(
        geometry[iZone][iInst][MESH_0], solver[iZone][iInst][MESH_0], config[iZone]);
    END_SU2_OMP_PARALLEL
  }

  /*--- Pressure-based algorithm finished, now run auxiliary solvers ---*/

  /*--- If the flow integration is not fully coupled, run the various single grid integrations. ---*/
  CommonAuxiliarySolvers(integration, geometry, solver, numerics, config, iZone, iInst, mainSolver, frozenVisc);

  /*--- Adapt the CFL number using an exponential progression with under-relaxation approach. ---*/

  if ((config[iZone]->GetCFLAdapt() == YES) && (!discAdj)) {
    SU2_OMP_PARALLEL
    solver[iZone][iInst][MESH_0][FLOW_SOL]->AdaptCFLNumber(geometry[iZone][iInst], solver[iZone][iInst], config[iZone]);
    END_SU2_OMP_PARALLEL
  }
}
