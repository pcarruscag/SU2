/*!
 * \file CIntegration.cpp
 * \brief Implementation of the base class for space and time integration.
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

#include "../../include/integration/CIntegration.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

CIntegration::CIntegration() {
  SU2_ZONE_SCOPED
  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();
}

void CIntegration::SpaceIntegration(CGeometry* geometry, CSolver** solverContainer, CNumerics** numerics,
                                    CConfig* config, unsigned short iMesh, unsigned short iRKStep,
                                    unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED

  unsigned short iMarker, kindBC;

  unsigned short mainSolver = config->GetContainerPosition(runTimeEqSystem);
  bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                   (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));

  /*--- Compute inviscid residuals ---*/

  switch (config->GetKindConvNumScheme()) {
    case SPACE_CENTERED:
      solverContainer[mainSolver]->CenteredResidual(geometry, solverContainer, numerics, config, iMesh, iRKStep);
      break;
    case SPACE_UPWIND:
      solverContainer[mainSolver]->UpwindResidual(geometry, solverContainer, numerics, config, iMesh);
      break;
  }

  /*--- Compute viscous residuals ---*/
  solverContainer[mainSolver]->ViscousResidual(geometry, solverContainer, numerics, config, iMesh, iRKStep);

  /*--- Compute source term residuals ---*/
  solverContainer[mainSolver]->SourceResidual(geometry, solverContainer, numerics, config, iMesh);

  /*--- Add viscous and convective residuals, and compute the Dual Time Source term ---*/

  if (dualTime)
    solverContainer[mainSolver]->SetResidualDualTime(geometry, solverContainer, config, iRKStep, iMesh,
                                                     runTimeEqSystem);

  /*--- Pick convective and viscous numerics objects for the current thread. ---*/

  CNumerics* convBoundNumerics = numerics[CONV_BOUND_TERM + omp_get_thread_num() * MAX_TERMS];
  CNumerics* viscBoundNumerics = numerics[VISC_BOUND_TERM + omp_get_thread_num() * MAX_TERMS];

  /*--- Pause preaccumulation in boundary conditions for hybrid parallel AD. ---*/
  /// TODO: Check if this is really needed.
  // const auto pausePreacc = (omp_get_num_threads() > 1) && AD::PausePreaccumulation();

  /*--- Boundary conditions that depend on other boundaries (they require MPI sincronization)---*/

  solverContainer[mainSolver]->BCFluidInterface(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                config);

  /*--- Compute Fourier Transformations for markers where NRBC_BOUNDARY is applied.
   Turbomachinery span-wise data structures are only initialized on the fine grid. ---*/

  if (iMesh == MESH_0 && config->GetBoolGiles() && config->GetSpatialFourier()) {
    solverContainer[mainSolver]->PreprocessBCGiles(geometry, config, convBoundNumerics, INFLOW);
    solverContainer[mainSolver]->PreprocessBCGiles(geometry, config, convBoundNumerics, OUTFLOW);
  }

  /*--- Weak boundary conditions ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    kindBC = config->GetMarkerAllKindBC(iMarker);
    switch (kindBC) {
      case ACTDISK_INLET:
        solverContainer[mainSolver]->BCActDiskInlet(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                    config, iMarker);
        break;
      case ENGINE_INFLOW:
        solverContainer[mainSolver]->BCEngineInflow(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                    config, iMarker);
        break;
      case INLET_FLOW:
        solverContainer[mainSolver]->BCInlet(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                             iMarker);
        break;
      case ACTDISK_OUTLET:
        solverContainer[mainSolver]->BCActDiskOutlet(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                     config, iMarker);
        break;
      case ENGINE_EXHAUST:
        solverContainer[mainSolver]->BCEngineExhaust(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                     config, iMarker);
        break;
      case SUPERSONIC_INLET:
        solverContainer[mainSolver]->BCSupersonicInlet(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                       config, iMarker);
        break;
      case OUTLET_FLOW:
        solverContainer[mainSolver]->BCOutlet(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                              iMarker);
        break;
      case SUPERSONIC_OUTLET:
        solverContainer[mainSolver]->BCSupersonicOutlet(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                        config, iMarker);
        break;
      case GILES_BOUNDARY:
        /*--- Giles BC uses turbo geometry data only available on the fine grid. ---*/
        if (iMesh == MESH_0) {
          solverContainer[mainSolver]->BCGiles(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                               iMarker);
        }
        break;
      case RIEMANN_BOUNDARY:
        /*--- TurboRiemann uses turbo geometry data only available on the fine grid. ---*/
        if (config->GetBoolTurbomachinery() && iMesh == MESH_0) {
          solverContainer[mainSolver]->BCTurboRiemann(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                      config, iMarker);
        } else {
          solverContainer[mainSolver]->BCRiemann(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                 config, iMarker);
        }
        break;
      case FAR_FIELD:
        solverContainer[mainSolver]->BCFarField(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                                iMarker);
        break;
    }
  }

  /*--- Modification of the system on the whole domain, like for a strong BC. ---*/
  solverContainer[mainSolver]->ImposeFixedValues(geometry, config);

  /*--- Strong boundary conditions (Navier-Stokes and Dirichlet type BCs) ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) switch (config->GetMarkerAllKindBC(iMarker)) {
      case ISOTHERMAL:
        solverContainer[mainSolver]->BCIsothermalWall(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                      config, iMarker);
        break;
      case HEAT_FLUX:
        solverContainer[mainSolver]->BCHeatFluxWall(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                    config, iMarker);
        break;
      case HEAT_TRANSFER:
        solverContainer[mainSolver]->BCHeatTransferWall(geometry, config, iMarker);
        break;
      case CUSTOM_BOUNDARY:
        solverContainer[mainSolver]->BCCustom(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                              iMarker);
        break;
      case CHT_WALL_INTERFACE:

        if ((mainSolver == FLOW_SOL && (config->GetKindFluidModel() == FLUID_FLAMELET)) ||
            (mainSolver == SPECIES_SOL) || (mainSolver == HEAT_SOL) ||
            ((mainSolver == FLOW_SOL) &&
             ((config->GetKindRegime() == EnumRegime::COMPRESSIBLE) || config->GetEnergyEquation()))) {
          solverContainer[mainSolver]->BCConjugateHeatInterface(geometry, solverContainer, convBoundNumerics, config,
                                                                iMarker);
        } else {
          solverContainer[mainSolver]->BCHeatFluxWall(geometry, solverContainer, convBoundNumerics, viscBoundNumerics,
                                                      config, iMarker);
        }
        break;
      case SMOLUCHOWSKI_MAXWELL:
        solverContainer[mainSolver]->BCSmoluchowskiMaxwell(geometry, solverContainer, convBoundNumerics,
                                                           viscBoundNumerics, config, iMarker);
        break;
    }

  /*--- Complete residuals for periodic boundary conditions. We loop over
   the periodic BCs in matching pairs so that, in the event that there are
   adjacent periodic markers, the repeated points will have their residuals
   accumulated correctly during the communications. ---*/

  if (config->GetnMarkerPeriodic() > 0) {
    solverContainer[mainSolver]->BCPeriodic(geometry, solverContainer, convBoundNumerics, config);
  }

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == SYMMETRY_PLANE)
      solverContainer[mainSolver]->BCSymPlane(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                              iMarker);
    else if (config->GetMarkerAllKindBC(iMarker) == EULER_WALL)
      solverContainer[mainSolver]->BCEulerWall(geometry, solverContainer, convBoundNumerics, viscBoundNumerics, config,
                                               iMarker);
  }
  // AD::ResumePreaccumulation(pausePreacc);
}

void CIntegration::TimeIntegration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iRKStep, unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED

  unsigned short mainSolver = config->GetContainerPosition(runTimeEqSystem);

  switch (config->GetKindTimeIntScheme()) {
    case (RUNGE_KUTTA_EXPLICIT):
      solverContainer[mainSolver]->ExplicitRKIteration(geometry, solverContainer, config, iRKStep);
      break;
    case (CLASSICAL_RK4_EXPLICIT):
      solverContainer[mainSolver]->ClassicalRK4Iteration(geometry, solverContainer, config, iRKStep);
      break;
    case (EULER_EXPLICIT):
      solverContainer[mainSolver]->ExplicitEulerIteration(geometry, solverContainer, config);
      break;
    case (EULER_IMPLICIT):
      solverContainer[mainSolver]->ImplicitEulerIteration(geometry, solverContainer, config);
      break;
  }
}

void CIntegration::SetDualTimeGeometry(CGeometry* geometry, CSolver* meshSolver, const CConfig* config,
                                       unsigned short iMesh) {
  SU2_ZONE_SCOPED

  SU2_OMP_PARALLEL {
    geometry->nodes->SetVolumeNM1();
    geometry->nodes->SetVolumeN();

    if (config->GetGridMovement()) {
      geometry->nodes->SetCoordN1();
      geometry->nodes->SetCoordN();
    }

    if ((iMesh == MESH_0) && config->GetDeformMesh()) meshSolver->SetDualTimeMesh();
  }
  END_SU2_OMP_PARALLEL
}

void CIntegration::SetDualTimeSolver(const CGeometry* geometry, CSolver* solver, const CConfig* config,
                                     unsigned short iMesh) {
  SU2_ZONE_SCOPED

  SU2_OMP_PARALLEL {
    /*--- Store old solution ---*/
    solver->GetNodes()->SetSolutionTimeN1();
    solver->GetNodes()->SetSolutionTimeN();

    SU2_OMP_SAFE_GLOBAL_ACCESS(solver->ResetCFLAdapt();)

    SU2_OMP_FOR_STAT(roundUpDiv(geometry->GetnPoint(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
      /*--- Initialize the underrelaxation ---*/
      solver->GetNodes()->SetUnderRelaxation(iPoint, 1.0);

      /*--- Initialize the local CFL number ---*/
      solver->GetNodes()->SetLocalCFL(iPoint, config->GetCFL(iMesh));
    }
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL
}
