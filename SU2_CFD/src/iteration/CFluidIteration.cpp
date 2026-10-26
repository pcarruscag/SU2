/*!
 * \file CFluidIteration.cpp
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

#include "../../include/iteration/CFluidIteration.hpp"
#include "../../include/output/COutput.hpp"

void CFluidIteration::Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                 CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                 CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                 CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  unsigned long timeIter = config[iZone]->GetTimeIter();

  bool fsi = config[iZone]->GetFSISimulation();
  unsigned long outerIter = config[iZone]->GetOuterIter();

  /*--- Set the initial condition for FSI problems with subiterations ---*/
  /*--- This is done only in the first block subiteration.---*/
  /*--- From then on, the solver reuses the partially converged solution obtained in the previous subiteration ---*/
  if (fsi && !config[iZone]->GetDiscreteAdjoint() && (outerIter == 0)) {
    solver[iZone][iInst][MESH_0][FLOW_SOL]->SetInitialCondition(
        geometry[iZone][iInst], solver[iZone][iInst], config[iZone], timeIter);
  }

  /*--- Apply a Wind Gust ---*/

  if (config[iZone]->GetWindGust()) {
    SetWindGustField(config[iZone], geometry[iZone][iInst], solver[iZone][iInst]);
  }
}

void CFluidIteration::Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                              CSolver***** solver, CNumerics****** numerics, CConfig** config,
                              CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                              CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  const bool unsteady = (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool frozenVisc = (config[iZone]->GetContinuousAdjoint() && config[iZone]->GetFrozenViscCont()) ||
                           (config[iZone]->GetDiscreteAdjoint() && config[iZone]->GetFrozenViscDisc());
  const bool discAdj = (config[iZone]->GetDiscreteAdjoint());

  /*--- Setting up iteration values depending on if this is a
   steady or an unsteady simulation */

  const auto innerIter = config[iZone]->GetInnerIter();
  const auto timeIter = config[iZone]->GetTimeIter();

  /*--- Update global parameters ---*/

  const auto mainSolver = config[iZone]->GetKindSolver();
  config[iZone]->SetGlobalParam(mainSolver, RUNTIME_FLOW_SYS);

  /*--- Solve the Euler, Navier-Stokes or Reynolds-averaged Navier-Stokes (RANS) equations (one iteration) ---*/

  integration[iZone][iInst][FLOW_SOL]->MultiGridIteration(geometry, solver, numerics, config, RUNTIME_FLOW_SYS,
                                                                   iZone, iInst);

  /*--- Whether the Full-MG startup is still ramping the finest grid's CFL. ---*/

  const bool fmgCflRamp = integration[iZone][iInst][FLOW_SOL]->GetFullMGCFLRamp();

  /*--- If the flow integration is not fully coupled, run the various single grid integrations. ---*/
  CommonAuxiliarySolvers(integration, geometry, solver, numerics, config, iZone, iInst, mainSolver, frozenVisc);

  /*--- Adapt the CFL number using an exponential progression with under-relaxation approach.
        The Full-MG startup owns the CFL while it ramps, so leave it alone until then. ---*/
  SU2_OMP_PARALLEL
  if (!discAdj && config[iZone]->GetFinestMesh() == MESH_0 && !fmgCflRamp) {
    solver[iZone][iInst][MESH_0][FLOW_SOL]->AdaptCFLNumber(geometry[iZone][iInst],
                                                                   solver[iZone][iInst], config[iZone]);
    solver[iZone][iInst][MESH_0][FLOW_SOL]->IdentifySolutionOutliers(config[iZone], innerIter);
  }
  END_SU2_OMP_PARALLEL

  /*--- Call Dynamic mesh update if AEROELASTIC motion was specified ---*/

  if ((config[iZone]->GetGridMovement()) && (config[iZone]->GetAeroelasticSimulation()) && unsteady) {
    SetGridMovement(geometry[iZone][iInst], surfaceMovement[iZone], gridMovement[iZone][iInst],
                     solver[iZone][iInst], config[iZone], innerIter, timeIter);

    /*--- Apply a Wind Gust ---*/

    if (config[iZone]->GetWindGust()) {
      if (innerIter % config[iZone]->GetAeroelasticIter() == 0 && innerIter != 0)
        SetWindGustField(config[iZone], geometry[iZone][iInst], solver[iZone][iInst]);
    }
  }
}

void CFluidIteration::CommonAuxiliarySolvers(CIntegration**** integration, CGeometry**** geometry,
                              CSolver***** solver, CNumerics****** numerics, CConfig** config,
                              unsigned short iZone, unsigned short iInst, MainSolver mainSolver, bool frozenVisc) {


  if (config[iZone]->GetKindTurbModel() != TurbModel::NONE && !frozenVisc) {

    /*--- Solve transition model ---*/

    if (config[iZone]->GetKindTransModel() == TurbTransModel::LM) {
      config[iZone]->SetGlobalParam(mainSolver, RUNTIME_TRANS_SYS);
      integration[iZone][iInst][TRANS_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                         RUNTIME_TRANS_SYS, iZone, iInst);
    }

    /*--- Solve the turbulence model ---*/

    config[iZone]->SetGlobalParam(mainSolver, RUNTIME_TURB_SYS);
    integration[iZone][iInst][TURB_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                      RUNTIME_TURB_SYS, iZone, iInst);
  }

  if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
    config[iZone]->SetGlobalParam(mainSolver, RUNTIME_SPECIES_SYS);
    integration[iZone][iInst][SPECIES_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                         RUNTIME_SPECIES_SYS, iZone, iInst);

    // This only applies if mixture properties are used. But this also doesn't hurt if done w/out mixture properties.
    // In case of turbulence, the Turb-Post computes the correct eddy viscosity based on mixture-density and
    // mixture lam-visc. In order to get the correct mixture properties, based on the just updated mass-fractions, the
    // Flow-Pre has to be called upfront. The updated eddy-visc are copied into the flow-solver Primitive in another
    // Flow-Pre call which is done at the start of the next iteration.
    if (config[iZone]->GetKindTurbModel() != TurbModel::NONE) {
      solver[iZone][iInst][MESH_0][FLOW_SOL]->Preprocessing(geometry[iZone][iInst][MESH_0], solver[iZone][iInst][MESH_0], config[iZone], MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
      solver[iZone][iInst][MESH_0][TURB_SOL]->Postprocessing(geometry[iZone][iInst][MESH_0], solver[iZone][iInst][MESH_0], config[iZone], MESH_0);
    }
  }

  if (config[iZone]->GetWeaklyCoupledHeat()) {
    config[iZone]->SetGlobalParam(mainSolver, RUNTIME_HEAT_SYS);
    integration[iZone][iInst][HEAT_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                      RUNTIME_HEAT_SYS, iZone, iInst);
  }

  /*--- Incorporate a weakly-coupled radiation model to the analysis ---*/
  if (config[iZone]->AddRadiation()) {
    config[iZone]->SetGlobalParam(mainSolver, RUNTIME_RADIATION_SYS);
    integration[iZone][iInst][RAD_SOL]->SingleGridIteration(geometry, solver, numerics, config,
                                                                     RUNTIME_RADIATION_SYS, iZone, iInst);
  }
  
}

void CFluidIteration::Update(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                             CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                             CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                             unsigned short iInst) {
  SU2_ZONE_SCOPED

  /*--- Dual time stepping strategy ---*/

  if ((config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
      (config[iZone]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) {
    /*--- Update dual time solver on all mesh levels ---*/

    for (unsigned short iMesh = 0; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
      integration[iZone][iInst][FLOW_SOL]->SetDualTimeSolver(geometry[iZone][iInst][iMesh],
                                                                      solver[iZone][iInst][iMesh][FLOW_SOL],
                                                                      config[iZone], iMesh);

      integration[iZone][iInst][FLOW_SOL]->SetDualTimeGeometry(geometry[iZone][iInst][iMesh],
                                                                        solver[iZone][iInst][iMesh][MESH_SOL],
                                                                        config[iZone], iMesh);
    }

    SetDualTimeAeroelastic(config[iZone]);

    /*--- Update dual time solver for the turbulence model ---*/

    if ((config[iZone]->GetKindSolver() == MainSolver::RANS) || (config[iZone]->GetKindSolver() == MainSolver::DISC_ADJ_RANS) ||
        (config[iZone]->GetKindSolver() == MainSolver::INC_RANS) ||
        (config[iZone]->GetKindSolver() == MainSolver::DISC_ADJ_INC_RANS)) {
      integration[iZone][iInst][TURB_SOL]->SetDualTimeSolver(geometry[iZone][iInst][MESH_0],
                                                                      solver[iZone][iInst][MESH_0][TURB_SOL],
                                                                      config[iZone], MESH_0);
    }

    /*--- Update dual time solver for the transition model ---*/

    if (config[iZone]->GetKindTransModel() == TurbTransModel::LM) {
      integration[iZone][iInst][TRANS_SOL]->SetDualTimeSolver(geometry[iZone][iInst][MESH_0],
                                                                       solver[iZone][iInst][MESH_0][TRANS_SOL],
                                                                       config[iZone], MESH_0);
    }

    /*--- Update dual time solver for the weakly coupled energy equation ---*/

    if (config[iZone]->GetWeaklyCoupledHeat()) {
      integration[iZone][iInst][HEAT_SOL]->SetDualTimeSolver(geometry[iZone][iInst][MESH_0],
                                                                      solver[iZone][iInst][MESH_0][HEAT_SOL],
                                                                      config[iZone], MESH_0);
    }

    /*--- Update dual time solver for species transport equations (including flamelet) ---*/

    if (config[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
      integration[iZone][iInst][SPECIES_SOL]->SetDualTimeSolver(geometry[iZone][iInst][MESH_0],
                                                                      solver[iZone][iInst][MESH_0][SPECIES_SOL],
                                                                      config[iZone], MESH_0);
    }

  }
}

bool CFluidIteration::Monitor(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                              CSolver***** solver, CNumerics****** numerics, CConfig** config,
                              CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                              CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  stopTime = SU2_MPI::Wtime();
  usedTime = stopTime - startTime;

  /*--- Turbomachinery Specific Montior ---*/
  if (config[ZONE_0]->GetBoolTurbomachinery()){
    if (iZone == config[ZONE_0]->GetnZone()-1) {
      ComputeTurboPerformance(solver, geometry, config);
      auto turbomachineryBladePerformances = GetBladesPerformanceVector(solver, config[iZone]->GetnZone());

      output->SetHistoryOutput(geometry, solver, config, turbomachineryStagePerformance, turbomachineryBladePerformances,
            iZone, config[iZone]->GetTimeIter(), config[iZone]->GetOuterIter(),
            config[iZone]->GetInnerIter(), iInst);
    }
    /*--- Update ramps, grid first then outlet boundary ---*/
    if (config[iZone]->GetRampMotionFrame())
      UpdateRamps(geometry, config, config[iZone]->GetInnerIter(), iZone, RampType::GRID);
  }

  // Outside turbo scope as Riemann boundaries can be ramped (pressure only)
  if (config[iZone]->GetRampOutflow())
      UpdateRamps(geometry, config, config[iZone]->GetInnerIter(), iZone, RampType::BOUNDARY);

  if (config[iZone]->GetMUSCLRamp())
    UpdateRamps(geometry, config, config[iZone]->GetInnerIter(), iZone, RampType::MUSCL);

  /*--- During Full-MG startup FinestMesh > 0: read residuals from the active (coarse) level. ---*/
  const unsigned short finestMesh = config[iZone]->GetFinestMesh();

  /*--- The startup has just handed over to the finest grid, so restart the convergence history:
   *    everything in it up to now was measured on a coarser mesh. ---*/

  if ((config[iZone]->GetMGCycle() == MgCycle::FULL) && (finestMesh == MESH_0) &&
      (config[iZone]->GetInnerIter() ==
       integration[iZone][iInst][FLOW_SOL]->GetLevelStartIter())) {
    output->ResetConvergenceMonitoring(config[iZone]->GetInnerIter());
  }

  output->SetHistoryOutput(geometry[iZone][iInst][finestMesh], solver[iZone][iInst][finestMesh],
                           config[iZone], config[iZone]->GetTimeIter(), config[iZone]->GetOuterIter(),
                           config[iZone]->GetInnerIter());

  auto stopCalc = output->GetConvergence();

  /*--- Never stop before the fine mesh is active. ---*/
  if (finestMesh != MESH_0) stopCalc = false;

  /*--- The history fields were just written from the active level, feed them to the startup. ---*/
  if (config[iZone]->GetMGCycle() == MgCycle::FULL && finestMesh != MESH_0) {
    integration[iZone][iInst][FLOW_SOL]->MonitorFullMGStartup(output->GetResidualConvFields(),
                                                                      config[iZone]);
  }

  /* --- Checking convergence of Fixed CL mode to target CL, and perform finite differencing if needed  --*/

  if (config[iZone]->GetFixedCLMode()) {
    stopCalc = MonitorFixedCL(output, geometry[iZone][INST_0][MESH_0], solver[iZone][INST_0][MESH_0],
                               config[iZone]);
  }

  return stopCalc;
}

void CFluidIteration::UpdateRamps(CGeometry**** geometryContainer, CConfig** configContainer, unsigned long iter, unsigned short iZone, RampType rampFlag) {
  SU2_ZONE_SCOPED
  /*--- Generic function for handling ramps ---*/
  // Grid updates (i.e. rotation/translation) handled seperately to boundary (i.e. pressure/mass flow) updates
  auto* config = configContainer[iZone];
  auto* geometry = geometryContainer[iZone][INST_0][ZONE_0];

  std::string msg = "\nUpdated rotating frame grid velocities for zone ";
  if (rampFlag == RampType::GRID && config->GetKindGridMovement() == EnumGridmovement::STEADY_TRANSLATION)
    msg = "\nUpdated translation frame grid velocities for zone ";

  if (configContainer[ZONE_0]->GetMultizoneProblem())
    iter = configContainer[ZONE_0]->GetOuterIter();

  /*-- Update grid velocities (ROTATING_FRAME, STEADY_TRANSLATION)*/
  if (rampFlag == RampType::GRID && config->GetGridMovement()) {
    const auto iniVel = config->GetRampCoeff(rampFlag, RampCoeff::INITIAL_VALUE);
    const long unsigned rampFreq = SU2_TYPE::Int(config->GetRampCoeff(rampFlag, RampCoeff::UPDATE_FREQ));
    const long unsigned finalRampIter = SU2_TYPE::Int(config->GetRampCoeff(rampFlag, RampCoeff::FINAL_ITER));

    // Two options needed as if finalRampIter % rampFreq != 0 final value is not set correctly
    if((iter % rampFreq == 0 && iter < finalRampIter) || (iter == finalRampIter)){
      const auto finalVel =  config->GetFinalValue(rampFlag);
      if(fabs(finalVel) > 0.0) {
        const auto vel = iniVel + iter * (finalVel - iniVel)/finalRampIter;
        config->SetRate(vel);
        if (rank == MASTER_NODE && iter > 0) cout << msg << iZone << ".\n";
        geometry->SetVelocity(config, true);
        geometry->SetShroudVelocity(config);
      }
      // Update average turbo values
      geometry->SetAvgTurboValue(config, iZone, INFLOW, false);
      geometry->SetAvgTurboValue(config, iZone, OUTFLOW, false);
      geometry->GatherInOutAverageValues(config, false);
    }
  }

  // Boundary ramps (pressure/mass flow)
  if (rampFlag == RampType::BOUNDARY){
    const auto outValIni = config->GetRampCoeff(rampFlag, RampCoeff::INITIAL_VALUE);
    const long unsigned rampFreq = SU2_TYPE::Int(config->GetRampCoeff(rampFlag, RampCoeff::UPDATE_FREQ));
    const long unsigned finalRampIter = SU2_TYPE::Int(config->GetRampCoeff(rampFlag, RampCoeff::FINAL_ITER));
    const auto outValFinal = config->GetFinalValue(rampFlag);

    if ((iter % rampFreq == 0 && iter < finalRampIter) || (iter == finalRampIter)) {
      const su2double outVal = outValIni + iter * (outValFinal - outValIni) / finalRampIter;
      if (rank == MASTER_NODE) config->SetMonitorValue(outVal);

      for (auto iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        const auto kindBC = config->GetMarkerAllKindBC(iMarker);
        const auto markerTag = config->GetMarkerAllTagBound(iMarker);
        unsigned short kindBCOption;
        switch (kindBC) {
          case RIEMANN_BOUNDARY:
            kindBCOption = config->GetKindDataRiemann(markerTag);
            if (kindBCOption == STATIC_PRESSURE || kindBCOption == RADIAL_EQUILIBRIUM) {
              SU2_MPI::Error("Outlet pressure ramp only implemented for NRBC", CURRENT_FUNCTION);
            }
            break;
          case GILES_BOUNDARY:
            kindBCOption = config->GetKindDataGiles(markerTag);
            if (kindBCOption == STATIC_PRESSURE || kindBCOption == STATIC_PRESSURE_1D ||
                kindBCOption == RADIAL_EQUILIBRIUM || kindBCOption == MASS_FLOW_OUTLET) {
              config->SetGilesVar1(outVal, markerTag);
            }
            break;
        }
      }
    }
  }

  if (rampFlag == RampType::MUSCL) {
    const auto rampMUSCLParam = config->GetMUSCLRampParam();
    const long unsigned startIter = rampMUSCLParam.rampMUSCLCoeff[RampCoeff::INITIAL_VALUE];
    const long unsigned updateFreq = rampMUSCLParam.rampMUSCLCoeff[RampCoeff::UPDATE_FREQ];
    const long unsigned rampLength = rampMUSCLParam.rampMUSCLCoeff[RampCoeff::FINAL_ITER];
    auto iterFrac = (static_cast<double>(iter - startIter)/static_cast<double>((rampLength + startIter) - startIter));
    if (iter < startIter) {
      config->SetMUSCLRampValue(0);
      return;
    }
    if (iter == startIter && rank == MASTER_NODE) cout << "Beginning to ramp MUSCL scheme..." << endl;
    if ((iter % updateFreq == 0 && iter < (rampLength + startIter)) || (iter == (rampLength + startIter))) {
      switch (rampMUSCLParam.kindMUSCLRamp) {
        case MusclRampType::ITERATION:
          config->SetMUSCLRampValue(std::pow(std::min<double>(1.0, iterFrac), rampMUSCLParam.rampMUSCLPower));
          break;
        case MusclRampType::SMOOTH_FUNCTION:
          config->SetMUSCLRampValue(std::pow((0.5 * (1 -  cos(PI_NUMBER * std::min(1.0, iterFrac)))), rampMUSCLParam.rampMUSCLPower));
          break;
        default:
          break;
      }
      if (rank == MASTER_NODE) cout << "MUSCL Ramp value updated. New Value: " << config->GetMUSCLRampValue() << endl;
    }
  }
}

void CFluidIteration::Postprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry,
                                  CSolver***** solver, CNumerics****** numerics, CConfig** config,
                                  CSurfaceMovement** surfaceMovement, CVolumetricMovement*** gridMovement,
                                  CFreeFormDefBox*** ffdBox, unsigned short iZone, unsigned short iInst) {
  SU2_ZONE_SCOPED

  /*--- Temporary: enable only for single-zone driver. This should be removed eventually when generalized. ---*/
  if (!config[iZone]->GetMultizoneProblem()) {

    /*--- Compute the tractions at the vertices ---*/
    solver[iZone][iInst][MESH_0][FLOW_SOL]->ComputeVertexTractions(geometry[iZone][iInst][MESH_0],
                                                                           config[iZone]);
  }
}

void CFluidIteration::Solve(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                            CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                            CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                            unsigned short iInst) {
  SU2_ZONE_SCOPED

  /*--- Boolean to determine if we are running a static or dynamic case ---*/
  bool steady = !config[iZone]->GetTimeDomain();

  unsigned long innerIter, nInnerIter = config[iZone]->GetnInnerIter();
  bool stopCalc = false;

  /*--- Synchronization point before a single solver iteration.
        Compute the wall clock time required. ---*/

  startTime = SU2_MPI::Wtime();

  /*--- Preprocess the solver ---*/
  Preprocess(output, integration, geometry, solver, numerics, config, surfaceMovement, gridMovement, ffdBox,
             iZone, INST_0);

  /*--- For steady-state flow simulations, we need to loop over ExtIter for the number of time steps ---*/
  /*--- However, ExtIter is the number of FSI iterations, so nIntIter is used in this case ---*/

  for (innerIter = 0; innerIter < nInnerIter; innerIter++) {
    config[iZone]->SetInnerIter(innerIter);

    /*--- Run a single iteration of the solver ---*/
    Iterate(output, integration, geometry, solver, numerics, config, surfaceMovement, gridMovement, ffdBox, iZone,
            INST_0);

    /*--- Postprocessing Step ---*/
    Postprocess(output, integration, geometry, solver, numerics, config, surfaceMovement, gridMovement, ffdBox, iZone, iInst);

    /*--- Monitor the pseudo-time ---*/
    stopCalc = Monitor(output, integration, geometry, solver, numerics, config, surfaceMovement, gridMovement, ffdBox,
                       iZone, INST_0);

    /*--- Output files at intermediate iterations if the problem is single zone ---*/

    if (singlezone && steady) {
      Output(output, geometry, solver, config, innerIter, stopCalc, iZone, iInst);
    }

    /*--- If the iteration has converged, break the loop ---*/
    if (stopCalc) break;
  }

  if (multizone && steady) {
    Output(output, geometry, solver, config, config[iZone]->GetOuterIter(), stopCalc, iZone, iInst);
  }
}

void CFluidIteration::SetWindGustField(CConfig* config, CGeometry** geometry, CSolver*** solver) {
  SU2_ZONE_SCOPED

  // The gust is imposed on the flow field via the grid velocities. This method called the Field Velocity Method is
  // described in the NASA TM–2012-217771 - Development, Verification and Use of gust Modeling in the NASA Computational
  // Fluid Dynamics Code FUN3D the desired gust is prescribed as the negative of the grid velocity.

  unsigned short iDim, nDim = geometry[MESH_0]->GetnDim();

  /*--- gust Parameters from config ---*/
  unsigned short gustType = config->GetGustType();
  su2double xbegin = config->GetGustBeginLoc();   // Location at which the gust begins.
  su2double l = config->GetGustWaveLength();       // gust size
  su2double tbegin = config->GetGustBeginTime();  // Physical time at which the gust begins.
  su2double gustAmp = config->GetGustAmpl();      // gust amplitude
  su2double n = config->GetGustPeriods();          // Number of gust periods
  unsigned short gustDir = config->GetGustDir();   // gust direction

  /*--- Variables needed to compute the gust ---*/
  unsigned short kindGridMovement = config->GetKindGridMovement();
  unsigned long iPoint;
  unsigned short iMGlevel, nMGlevel = config->GetnMGLevels();

  su2double x, y, xGust, gust[3] = {0.0}, newGridVel[3] = {0.0};
  const su2double* gridVel = nullptr;

  su2double physicalDt = config->GetDeltaUnstTime();
  unsigned long timeIter = config->GetTimeIter();
  if (config->GetDiscreteAdjoint()) timeIter = config->GetUnstAdjointIter() - timeIter - 1;

  su2double physicalT = timeIter * physicalDt;

  su2double uinf = solver[MESH_0][FLOW_SOL]->GetVelocityInf(0);  // Assumption gust moves at infinity velocity

  // Print some information to check that we are doing the right thing. Not sure how to convert the index back to a string...
  if (rank == MASTER_NODE) {
	  cout << endl << "Setting up a wind gust type " << gustType << " with amplitude of " << gustAmp << " in direction " << gustDir << endl;
	  cout << " U_inf      = " << uinf << endl;
	  cout << " Physical_t = " << physicalT << endl;
	  su2double locX = (xbegin + l + uinf * (physicalT - tbegin));
	  cout << " Location_x = " << locX << endl;
  }

  // Vortex variables
  unsigned long nVortex = 0;
  vector<su2double> x0, y0, vortStrenth, rCore;  // vortex is positive in clockwise direction.
  if (gustType == VORTEX) {
    InitializeVortexDistribution(nVortex, x0, y0, vortStrenth, rCore);
  }

  /*--- Check to make sure gust lenght is not zero or negative (vortex gust doesn't use this). ---*/
  if (l <= 0.0 && gustType != VORTEX) {
    SU2_MPI::Error("The gust length needs to be positive", CURRENT_FUNCTION);
  }

  /*--- Loop over all multigrid levels ---*/

  for (iMGlevel = 0; iMGlevel <= nMGlevel; iMGlevel++) {
    /*--- Loop over each node in the volume mesh ---*/

    for (iPoint = 0; iPoint < geometry[iMGlevel]->GetnPoint(); iPoint++) {
      /*--- Reset the Grid Velocity to zero if there is no grid movement ---*/
      if (kindGridMovement == GUST && !(config->GetFSISimulation()) && !(config->GetDeformMesh())) {
        for (iDim = 0; iDim < nDim; iDim++) geometry[iMGlevel]->nodes->SetGridVel(iPoint, iDim, 0.0);
      }

      /*--- initialize the gust and derivatives to zero everywhere ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        gust[iDim] = 0.0;
      }

      /*--- Begin applying the gust ---*/

      if (physicalT >= tbegin) {
        x = geometry[iMGlevel]->nodes->GetCoord(iPoint)[0];  // x-location of the node.
        y = geometry[iMGlevel]->nodes->GetCoord(iPoint)[1];  // y-location of the node.

        // gust coordinate
        xGust = (x - xbegin - uinf * (physicalT - tbegin)) / l;

        /*--- Calculate the specified gust ---*/
        switch (gustType) {
          case TOP_HAT:
            // Check if we are in the region where the gust is active
            if (xGust > 0 && xGust < n) {
              gust[gustDir] = gustAmp;
              // Still need to put the gust derivatives. Think about this.
            }
            break;

          case SINE:
            // Check if we are in the region where the gust is active
            if (xGust > 0 && xGust < n) {
              gust[gustDir] = gustAmp * (sin(2 * PI_NUMBER * xGust));
            }
            break;

          case ONE_M_COSINE:
            // Check if we are in the region where the gust is active
            if (xGust > 0 && xGust < n) {
              gust[gustDir] = gustAmp * 0.5 * (1 - cos(2 * PI_NUMBER * xGust));
            }
            break;

          case EOG:
            // Check if we are in the region where the gust is active
            if (xGust > 0 && xGust < n) {
              gust[gustDir] = -0.37 * gustAmp * sin(3 * PI_NUMBER * xGust) * (1 - cos(2 * PI_NUMBER * xGust));
            }
            break;

          case VORTEX:

            /*--- Use vortex distribution ---*/
            // Algebraic vortex equation.
            for (unsigned long i = 0; i < nVortex; i++) {
              su2double r2 = pow(x - (x0[i] + uinf * (physicalT - tbegin)), 2) + pow(y - y0[i], 2);
              su2double r = sqrt(r2);
              su2double vTheta = vortStrenth[i] / (2 * PI_NUMBER) * r / (r2 + pow(rCore[i], 2));
              gust[0] = gust[0] + vTheta * (y - y0[i]) / r;
              gust[1] = gust[1] - vTheta * (x - (x0[i] + uinf * (physicalT - tbegin))) / r;
            }
            break;

          case NONE:
          default:

            /*--- There is no wind gust specified. ---*/
            if (rank == MASTER_NODE) {
              cout << "No wind gust specified." << endl;
            }
            break;
        }
      }

      gridVel = geometry[iMGlevel]->nodes->GetGridVel(iPoint);

      /*--- Store new grid velocity ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        newGridVel[iDim] = gridVel[iDim] - gust[iDim];
        geometry[iMGlevel]->nodes->SetGridVel(iPoint, iDim, newGridVel[iDim]);
      }
    }
  }
}

void CFluidIteration::InitializeVortexDistribution(unsigned long& nVortex, vector<su2double>& x0, vector<su2double>& y0,
                                                   vector<su2double>& vortStrength, vector<su2double>& rCore) {
  SU2_ZONE_SCOPED

  /*--- Read in Vortex Distribution ---*/
  std::string line;
  std::ifstream file;
  su2double xTemp, yTemp, vortStrengthTemp, rCoreTemp;
  file.open("vortex_distribution.txt");
  /*--- In case there is no vortex file ---*/
  if (file.fail()) {
    SU2_MPI::Error("There is no vortex data file!!", CURRENT_FUNCTION);
  }

  // Ignore line containing the header
  getline(file, line);
  // Read in the information of the vortices (xloc, yloc, lambda(strength), eta(size, gradient))
  while (file.good()) {
    getline(file, line);
    std::stringstream ss(line);
    if (!line.empty()) {  // ignore blank lines if they exist.
      ss >> xTemp;
      ss >> yTemp;
      ss >> vortStrengthTemp;
      ss >> rCoreTemp;
      x0.push_back(xTemp);
      y0.push_back(yTemp);
      vortStrength.push_back(vortStrengthTemp);
      rCore.push_back(rCoreTemp);
    }
  }
  file.close();
  // number of vortices
  nVortex = x0.size();
}

bool CFluidIteration::MonitorFixedCL(COutput *output, CGeometry *geometry, CSolver **solver, CConfig *config) {
  SU2_ZONE_SCOPED

  CSolver* flowSolver= solver[FLOW_SOL];

  bool fixedClConvergence = flowSolver->FixedCLConvergence(config, output->GetConvergence());

  /* --- If Fixed CL mode has ended and Finite Differencing has started: --- */

  if (flowSolver->GetStartAoAFD() && flowSolver->GetIterUpdateAoA() == config->GetInnerIter()){

    /* --- Print convergence history and volume files since fixed CL mode has converged--- */
    if (rank == MASTER_NODE) output->PrintConvergenceSummary();

    output->SetResultFiles(geometry, config, solver,
                            config->GetInnerIter(), true);

    /* --- Set finite difference mode in config (disables output) --- */
    config->SetFiniteDifferenceMode(true);
  }

  /* --- Set convergence based on fixed CL convergence  --- */
  return fixedClConvergence;
}

void CFluidIteration::SetDualTimeAeroelastic(CConfig* config) const {
  SU2_ZONE_SCOPED

  /*--- Store old aeroelastic solutions ---*/

  if (config->GetGridMovement() && config->GetAeroelasticSimulation()) {

    config->SetAeroelasticN1();
    config->SetAeroelasticN();

    /*--- Also communicate plunge and pitch to the master node. Needed for output in case of parallel run ---*/

#ifdef HAVE_MPI
    su2double plunge, pitch, *plungeAll = nullptr, *pitchAll = nullptr;
    unsigned short iMarker, iMarkerMonitoring;
    unsigned long iProcessor, owner, *ownerAll = nullptr;

    string markerTag, monitoringTag;
    int nProcessor = size;

    /*--- Only if master node allocate memory ---*/

    if (rank == MASTER_NODE) {
      plungeAll = new su2double[nProcessor];
      pitchAll  = new su2double[nProcessor];
      ownerAll  = new unsigned long[nProcessor];
    }

    /*--- Find marker and give it's plunge and pitch coordinate to the master node ---*/

    for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {

      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {

        monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
        markerTag = config->GetMarkerAllTagBound(iMarker);
        if (markerTag == monitoringTag) { owner = 1; break;
        }           owner = 0;

      }
      plunge = config->GetAeroelasticPlunge(iMarkerMonitoring);
      pitch  = config->GetAeroelasticPitch(iMarkerMonitoring);

      /*--- Gather the data on the master node. ---*/

      SU2_MPI::Gather(&plunge, 1, MPI_DOUBLE, plungeAll, 1, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
      SU2_MPI::Gather(&pitch, 1, MPI_DOUBLE, pitchAll, 1, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
      SU2_MPI::Gather(&owner, 1, MPI_UNSIGNED_LONG, ownerAll, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());

      /*--- Set plunge and pitch on the master node ---*/

      if (rank == MASTER_NODE) {
        for (iProcessor = 0; iProcessor < (unsigned long)nProcessor; iProcessor++) {
          if (ownerAll[iProcessor] == 1) {
            config->SetAeroelasticPlunge(iMarkerMonitoring, plungeAll[iProcessor]);
            config->SetAeroelasticPitch(iMarkerMonitoring, pitchAll[iProcessor]);
            break;
          }
        }
      }
    }

    delete [] plungeAll;
    delete [] pitchAll;
    delete [] ownerAll;
#endif
  }

}
