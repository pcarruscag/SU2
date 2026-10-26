/*!
 * \file CFEM_DG_Integration.cpp
 * \brief Definition of time and space integration for the DG solver.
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

#include "../../include/integration/CFEM_DG_Integration.hpp"


CFEMDGIntegration::CFEMDGIntegration() : CIntegration() { }

void CFEMDGIntegration::SingleGridIteration(CGeometry ****geometry,
                                               CSolver *****solverContainer,
                                               CNumerics ******numericsContainer,
                                               CConfig **config,
                                               unsigned short runTimeEqSystem,
                                               unsigned short iZone,
                                               unsigned short iInst) {
  SU2_ZONE_SCOPED

  unsigned short iMesh, iStep;
  unsigned short solContainerPosition = config[iZone]->GetContainerPosition(runTimeEqSystem);
  unsigned short finestMesh = config[iZone]->GetFinestMesh();

  /*--- For now, we assume no geometric multigrid. ---*/
  iMesh = finestMesh;

  /*--- Check if only the Jacobian of the spatial discretization must
        be computed. If so, call the appropriate function and return. ---*/
  if (config[iZone]->GetJacobianSpatialDiscretizationOnly()) {
    solverContainer[iZone][iInst][iMesh][solContainerPosition]->ComputeSpatialJacobian(geometry[iZone][iInst][iMesh], solverContainer[iZone][iInst][iMesh],
                                                                                         numericsContainer[iZone][iInst][iMesh][solContainerPosition],
                                                                                         config[iZone], iMesh, runTimeEqSystem);
    return;
  }

  /*--- Determine the number of stages in the time stepping algorithm.
        For the Runge-Kutta schemes this is the number of RK stages,
        while for ADER-DG this information is not used, because a more
        complicated algorithm must be used to facilitate time accurate
        local time stepping.  Note that we are currently hard-coding
        the classical RK4 scheme. ---*/
  unsigned short iLimit = config[iZone]->GetnRKStep();


  /*--- In case an unsteady simulation is carried out, it is possible that a
        synchronization time step is specified. If so, set the boolean
        TimeSynSpecified to true, which leads to an outer loop in the
        algorithm below. ---*/
  bool timeSyncSpecified   = false;
  const su2double timeSync = config[iZone]->GetTimeStep()/config[iZone]->GetTimeRef();
  if(config[iZone]->GetTimeMarching() == TimeMarching::TIME_STEPPING &&
     config[iZone]->GetUnstCFL()            != 0.0           &&
     timeSync                                != 0.0) timeSyncSpecified = true;

  /*--- Outer loop, which is only active when a synchronization time has been
        specified for an unsteady simulation. ---*/
  bool syncTimeReached = false;
  su2double timeEvolved = 0.0;
  while( !syncTimeReached ) {

    /* Compute the time step for stability. */
    solverContainer[iZone][iInst][iMesh][solContainerPosition]->SetTimeStep(geometry[iZone][iInst][iMesh],
                                                                               solverContainer[iZone][iInst][iMesh],
                                                                               config[iZone], iMesh, config[iZone]->GetTimeIter());
    /* Possibly overrule the specified time step when a synchronization time was
       specified and determine whether or not the time loop must be continued.
       When timeSyncSpecified is false, the loop is always terminated. */
    if( timeSyncSpecified )
      solverContainer[iZone][iInst][iMesh][solContainerPosition]->CheckTimeSynchronization(config[iZone],
                                                                                             timeSync, timeEvolved,
                                                                                             syncTimeReached);
    else
      syncTimeReached = true;

    /*--- For ADER in combination with time accurate local time stepping, the
          space and time integration are tightly coupled and cannot be treated
          segregatedly. Therefore a different function is called for ADER to
          carry out the space and time integration. ---*/
    if( config[iZone]->GetKindTimeIntScheme() == ADER_DG ) {
      solverContainer[iZone][iInst][iMesh][solContainerPosition]->ADERSpaceTimeIntegration(geometry[iZone][iInst][iMesh], solverContainer[iZone][iInst][iMesh],
                                                                                              numericsContainer[iZone][iInst][iMesh][solContainerPosition],
                                                                                              config[iZone], iMesh, runTimeEqSystem);
    }
    else {

      /*--- Time and space integration can be decoupled. ---*/
      for (iStep = 0; iStep < iLimit; iStep++) {

        /*--- Preprocessing ---*/
        solverContainer[iZone][iInst][iMesh][solContainerPosition]->Preprocessing(geometry[iZone][iInst][iMesh], solverContainer[iZone][iInst][iMesh],
                                                                                    config[iZone], iMesh, iStep, runTimeEqSystem, false);

        /*--- Space integration ---*/
        Space_Integration(geometry[iZone][iInst][iMesh], solverContainer[iZone][iInst][iMesh],
                          numericsContainer[iZone][iInst][iMesh][solContainerPosition],
                          config[iZone], iMesh, iStep, runTimeEqSystem);

        /*--- Time integration, update solution using the old solution plus the solution increment ---*/
        Time_Integration(geometry[iZone][iInst][iMesh], solverContainer[iZone][iInst][iMesh],
                         config[iZone], iStep, runTimeEqSystem);

        /*--- Postprocessing ---*/
        solverContainer[iZone][iInst][iMesh][solContainerPosition]->Postprocessing(geometry[iZone][iInst][iMesh], solverContainer[iZone][iInst][iMesh],
                                                                                     config[iZone], iMesh);
      }
    }
  }

  /*--- Calculate the inviscid and viscous forces ---*/
  solverContainer[iZone][iInst][finestMesh][solContainerPosition]->PressureForces(geometry[iZone][iInst][iMesh], config[iZone]);

  solverContainer[iZone][iInst][finestMesh][solContainerPosition]->FrictionForces(geometry[iZone][iInst][iMesh], config[iZone]);

  /*--- Convergence strategy ---*/

  //Convergence_Monitoring(geometry[iZone][iInst][finestMesh], config[iZone], Iteration, monitor, finestMesh);
}

void CFEMDGIntegration::Space_Integration(CGeometry *geometry,
                                            CSolver **solverContainer,
                                            CNumerics **numerics,
                                            CConfig *config, unsigned short iMesh,
                                            unsigned short iStep,
                                            unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED

  unsigned short mainSolver = config->GetContainerPosition(runTimeEqSystem);

  /*--- Runge-Kutta type of time integration schemes. In the first step, i.e.
        if iStep == 0, set the old solution (working solution for the DG part),
        and if needed, the new solution. ---*/
  if (iStep == 0) {
    solverContainer[mainSolver]->SetOldSolution();

    if (config->GetKindTimeIntScheme() == CLASSICAL_RK4_EXPLICIT) {
      solverContainer[mainSolver]->SetNewSolution();
    }
  }

  /*--- Compute the spatial residual by processing the task list. ---*/
  solverContainer[mainSolver]->ProcessTaskListDG(geometry, solverContainer, numerics, config, iMesh);
}

void CFEMDGIntegration::Time_Integration(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iStep,
                                    unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED

  unsigned short mainSolver = config->GetContainerPosition(runTimeEqSystem);

  /*--- Perform the time integration ---*/
  switch (config->GetKindTimeIntScheme()) {
    case (RUNGE_KUTTA_EXPLICIT):
      solverContainer[mainSolver]->ExplicitRKIteration(geometry, solverContainer, config, iStep);
      break;
    case (CLASSICAL_RK4_EXPLICIT):
      solverContainer[mainSolver]->ClassicalRK4Iteration(geometry, solverContainer, config, iStep);
      break;
    default:
      SU2_MPI::Error("Time integration scheme not implemented.", CURRENT_FUNCTION);
  }
}
