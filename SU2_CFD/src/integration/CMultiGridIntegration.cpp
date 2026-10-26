/*!
 * \file CMultiGridIntegration.cpp
 * \brief Implementation of the multigrid integration class.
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

#include "../../include/integration/CMultiGridIntegration.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include <algorithm>


namespace {

/*!\cond PRIVATE
 *  Moves both damping factors from the cross-cycle EMA ratio: below LO scale up,
 *  at or above HI scale down, in between leave them alone.
 \endcond */
static su2double ApplyGlobalTrend(su2double factor, passivedouble crossCycleRatio) {
  constexpr passivedouble scaleDown = 0.92;
  constexpr passivedouble scaleUp   = 1.02;
  constexpr passivedouble clampMin  = 0.10;
  constexpr passivedouble clampMax  = 0.90;
  constexpr passivedouble lo         = 0.95;  // ratio below this: converging, increase damping
  constexpr passivedouble hi         = 1.05;  // ratio above this: diverging, decrease damping

  if      (crossCycleRatio >= hi) factor *= scaleDown;
  else if (crossCycleRatio <  lo) factor *= scaleUp;
  return max(su2double{clampMin}, min(su2double{clampMax}, factor));
}

inline passivedouble ComputeLinSysResRMS(const CSolver* solver) {
  passivedouble result = 0;
  for (unsigned short iVar = 0; iVar < solver->GetnVar(); ++iVar) {
    result += pow(SU2_TYPE::GetValue(solver->GetResRMS(iVar)), 2);
  }
  return sqrt(result);
}

}  // anonymous namespace

void CMultiGridIntegration::AdaptDampingFactors(CConfig* config, passivedouble crossCycleRatio) {
  SU2_ZONE_SCOPED
  if (config->GetnMGLevels() == 0) return;

  /*--- Both factors share the same global-trend signal.  The EMA already filters
   *    per-cycle noise; no per-level aggregation or floor counter needed. ---*/
  config->SetDampResRestric(
    ApplyGlobalTrend(config->GetDampResRestric(), crossCycleRatio));
  config->SetDampCorrecProlong(
    ApplyGlobalTrend(config->GetDampCorrecProlong(), crossCycleRatio));
}

CMultiGridIntegration::CMultiGridIntegration() : CIntegration() { }

void CMultiGridIntegration::MonitorFullMGStartup(const vector<pair<string, passivedouble> >& convFields,
                                                 const CConfig *config) {

  const auto& mgOpts = config->GetMGOptions();

  /*--- No residual to promote on, MG_STARTUP_ITER and MG_STARTUP_STAGNATION are all that is left. ---*/

  if (convFields.empty()) return;

  const auto nFields = convFields.size();

  /*--- Fields are log10, so MG_STARTUP_CONVERGENCE is added to the level's starting value.
   *    All of them have to have dropped. ---*/

  if (mgStartupConvStart.empty()) {
    for (const auto& field : convFields) mgStartupConvStart.push_back(field.second);
  }
  else {
    const passivedouble drop = SU2_TYPE::GetValue(mgOpts.mgStartupConvergence);
    bool converged = true;
    for (auto iField = 0ul; iField < nFields; iField++)
      converged = converged && (convFields[iField].second <= mgStartupConvStart[iField] + drop);

    if (converged && (mgStartupPromoteReason == MGStartupPromote::NONE))
      mgStartupPromoteReason = MGStartupPromote::CONVERGENCE;
  }

  /*--- Ratio of successive residuals, so a difference in log10. One slow iteration
   *    is not stagnation, and a field still coming down means the level is not stalled. ---*/

  const passivedouble stallTol = SU2_TYPE::GetValue(mgOpts.mgStartupStagnation);
  if (stallTol > 0.0 && !mgStartupConvPrev.empty()) {
    bool stalled = true;
    for (auto iField = 0ul; iField < nFields; iField++)
      stalled = stalled && (convFields[iField].second - mgStartupConvPrev[iField] >= log10(stallTol));

    if (stalled)
      mgStartupStallCount++;
    else
      mgStartupStallCount = 0;

    if ((mgOpts.mgStartupStagnationIter > 0) &&
        (mgStartupStallCount >= mgOpts.mgStartupStagnationIter) &&
        (mgStartupPromoteReason == MGStartupPromote::NONE)) {
      mgStartupPromoteReason = MGStartupPromote::STAGNATION;
    }
  }

  mgStartupConvPrev.clear();
  for (const auto& field : convFields) mgStartupConvPrev.push_back(field.second);
}

void CMultiGridIntegration::SetCoarseGridCFL(CGeometry ****geometry, CSolver *****solverContainer, CConfig **config,
                                             unsigned short runTimeEqSystem, unsigned short iZone,
                                             unsigned short iInst, unsigned short finestMesh, bool fullMG,
                                             bool mesh0RampWindow) {
  SU2_ZONE_SCOPED

  const unsigned short solverPosition = config[iZone]->GetContainerPosition(runTimeEqSystem);
  const unsigned short nMGLevels = config[iZone]->GetnMGLevels();
  const unsigned long startupIter = config[iZone]->GetMGOptions().mgStartupIter;
  CSolver* solF = solverContainer[iZone][iInst][MESH_0][solverPosition];

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
  {
    /*--- The active level is ramped, MESH_0 included, until it reaches its target. ---*/

    const bool ramping = fullMG && (finestMesh <= nMGLevels) && (startupIter > 0) &&
                         ((finestMesh > MESH_0) || mesh0RampWindow);
    const unsigned long iterInLevel = config[iZone]->GetInnerIter() - mgRampLevelStartIter;
    passivedouble rampProgress = 1.0;
    if (ramping) {
      rampProgress = min(passivedouble{1.0}, passivedouble(iterInLevel) / passivedouble(startupIter));
    }

    mgRampMesh0Active = FullMGMesh0Ramping(config[iZone], finestMesh, fullMG);

    /*--- Coarse targets are derived from the level-0 CFL via MG_CFL_SCALING. ---*/
    passivedouble cflBase = mesh0RampWindow ? passivedouble{0.0} : SU2_TYPE::GetValue(solF->GetAvgCFLLocal());
    if (cflBase < EPS)
      cflBase = SU2_TYPE::GetValue(config[iZone]->GetCFL(MESH_0));

    const auto& cflScaling = config[iZone]->GetMGOptions().mgCflScaling;

    passivedouble cflTarget[MAX_MG_LEVELS+1];
    passivedouble cflScale[MAX_MG_LEVELS+1];
    cflTarget[0] = cflBase;
    cflScale[0] = 1.0;
    for (unsigned short lvl = 1; lvl <= nMGLevels; ++lvl) {
      /*--- Entry lvl-1 is the transition lvl-1 -> lvl, clamped so a coarse level never runs
       *    at a higher CFL than the grid above it. ---*/
      const unsigned short iScale = lvl - 1;
      const passivedouble scale =
          max(passivedouble{1e-6}, min(passivedouble{1.0}, SU2_TYPE::GetValue(cflScaling[iScale])));
      cflScale[lvl] = scale;
      cflTarget[lvl] = cflTarget[lvl-1] * scale;
    }

    /*--- Ramp from the CFL the level below handed over at. The coarsest level has none and starts
     *    from its own target scaled down once more. ---*/

    const passivedouble cflHandover =
        (mgRampCflStart > 0.0) ? mgRampCflStart : cflTarget[nMGLevels] * cflScale[nMGLevels];

    passivedouble cflMesh0 = cflTarget[MESH_0];

    for (unsigned short lvl = 0; lvl <= nMGLevels; ++lvl) {
      passivedouble cflLocal = cflTarget[lvl];
      if (ramping && (lvl == finestMesh)) {
        cflLocal = (passivedouble(1.0) - rampProgress) * cflHandover + rampProgress * cflTarget[lvl];
      }
      /*--- The configured level-0 CFL stays as the user wrote it, only the solver value is ramped. ---*/
      if (lvl > MESH_0) config[iZone]->SetCFL(lvl, cflLocal);
      else cflMesh0 = cflLocal;
    }
    /*--- Stashed in the solver's CFL stats for the point loop below to read back. ---*/
    if (mesh0RampWindow) solF->SetCFLLocalStats(cflMesh0);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Propagate the ramped CFL to every point of the finest grid. ---*/
  if (mesh0RampWindow) {
    CGeometry* geoF = geometry[iZone][iInst][MESH_0];
    const passivedouble cflMesh02 = SU2_TYPE::GetValue(solF->GetAvgCFLLocal());
    SU2_OMP_FOR_STAT(roundUpDiv(geoF->GetnPoint(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geoF->GetnPoint(); iPoint++)
      solF->GetNodes()->SetLocalCFL(iPoint, cflMesh02);
    END_SU2_OMP_FOR
  }

  /*--- Propagate the updated CFL to every coarse-grid point. ---*/
  for (unsigned short iMesh = 1; iMesh <= nMGLevels; ++iMesh) {
    const passivedouble cflCoarseNew = SU2_TYPE::GetValue(config[iZone]->GetCFL(iMesh));
    CGeometry* geoC = geometry[iZone][iInst][iMesh];
    CSolver* solC = solverContainer[iZone][iInst][iMesh][solverPosition];
    SU2_OMP_SAFE_GLOBAL_ACCESS(solC->SetCFLLocalStats(cflCoarseNew);)
    SU2_OMP_FOR_STAT(roundUpDiv(geoC->GetnPoint(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geoC->GetnPoint(); iPoint++)
      solC->GetNodes()->SetLocalCFL(iPoint, cflCoarseNew);
    END_SU2_OMP_FOR
  }

  /*--- These solvers scale the flow's time step by CFL_scalar/CFL_flow, so keep the two in step
   *    on the active level for as long as the startup owns the flow's CFL. ---*/

  if ((solverPosition != FLOW_SOL) || !fullMG || ((finestMesh == MESH_0) && !mesh0RampWindow)) return;

  CGeometry* geoA = geometry[iZone][iInst][finestMesh];
  const passivedouble cflFlow =
      SU2_TYPE::GetValue(solverContainer[iZone][iInst][finestMesh][FLOW_SOL]->GetAvgCFLLocal());

  for (const auto scalarPosition : {TURB_SOL, TRANS_SOL, SPECIES_SOL}) {
    CSolver* solS = solverContainer[iZone][iInst][finestMesh][scalarPosition];
    if (solS == nullptr) continue;

    const su2double cfl = cflFlow * SU2_TYPE::GetValue((scalarPosition == SPECIES_SOL)
                                                        ? config[iZone]->GetCFLRedCoeffSpecies()
                                                        : config[iZone]->GetCFLRedCoeffTurb());
    SU2_OMP_SAFE_GLOBAL_ACCESS(solS->SetCFLLocalStats(cfl);)
    SU2_OMP_FOR_STAT(roundUpDiv(geoA->GetnPoint(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geoA->GetnPoint(); iPoint++)
      solS->GetNodes()->SetLocalCFL(iPoint, cfl);
    END_SU2_OMP_FOR
  }
}

void CMultiGridIntegration::MultiGridIteration(CGeometry ****geometry,
                                                CSolver *****solverContainer,
                                                CNumerics ******numericsContainer,
                                                CConfig **config,
                                                unsigned short runTimeEqSystem,
                                                unsigned short iZone,
                                                unsigned short iInst) {
  SU2_ZONE_SCOPED

  bool direct;
  switch (config[iZone]->GetKindSolver()) {
    case MainSolver::EULER:
    case MainSolver::NAVIER_STOKES:
    case MainSolver::INC_EULER:
    case MainSolver::INC_NAVIER_STOKES:
    case MainSolver::INC_RANS:
    case MainSolver::DISC_ADJ_INC_EULER:
    case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_INC_RANS:
    case MainSolver::NEMO_EULER:
    case MainSolver::NEMO_NAVIER_STOKES:
    case MainSolver::RANS:
    case MainSolver::FEM_EULER:
    case MainSolver::FEM_NAVIER_STOKES:
    case MainSolver::FEM_RANS:
    case MainSolver::FEM_LES:
    case MainSolver::DISC_ADJ_EULER:
    case MainSolver::DISC_ADJ_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_FEM_EULER:
    case MainSolver::DISC_ADJ_FEM_NS:
    case MainSolver::DISC_ADJ_RANS:
      direct = true;
      break;
    default:
      direct = false;
      break;
  }

  const unsigned short solverPosition = config[iZone]->GetContainerPosition(runTimeEqSystem);

  /*--- Start an OpenMP parallel region covering the entire MG iteration, if the solver supports it. ---*/

  SU2_OMP_PARALLEL_(if(solverContainer[iZone][iInst][MESH_0][solverPosition]->GetHasHybridParallel()))
  {

  su2double monitor = 1.0;
  bool fullMG = false;

  auto recursiveParam = static_cast<unsigned short>(config[iZone]->GetMGCycle());

  if (config[iZone]->GetMGCycle() == MgCycle::FULL) {
    recursiveParam = static_cast<unsigned short>(MgCycle::V);
    fullMG = true;
  }

  /*--- Full multigrid strategy and start up with fine grid only works with the direct problem ---*/

  unsigned short finestMesh = config[iZone]->GetFinestMesh();

  /*--- Initialize per-level smoothing diagnostics for the current cycle. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
  {
    const unsigned short nMGLevels = config[iZone]->GetnMGLevels();
    const auto& mgOpts = config[iZone]->GetMGOptions();
    for (unsigned short i = 0; i <= nMGLevels; ++i) {
      lastPreSmoothIters[i] = 0;
      lastPostSmoothIters[i] = 0;
      lastCorrecSmoothIters[i] = mgOpts.mgCorrecSmooth[i];
      lastCorrecSmoothRMS[i][0] = lastCorrecSmoothRMS[i][1] = 0.0;
      lastPreSmoothRMS[i][0] = lastPreSmoothRMS[i][1] = 0.0;
      lastPostSmoothRMS[i][0] = lastPostSmoothRMS[i][1] = 0.0;
      lastPreSmoothWorstStepRatio[i] = 0.0;
      lastPostSmoothWorstStepRatio[i] = 0.0;
      lastPreSmoothWorstStep[i] = 0;
      lastPostSmoothWorstStep[i] = 0;
      lastPreSmoothExitReason[i]  = ' ';
      lastPostSmoothExitReason[i] = ' ';
    }

    /*--- InnerIter restarts at every time step, the active level does not; re-anchor so the
     *    difference below cannot wrap around. ---*/

    if (config[iZone]->GetInnerIter() < mgRampLevelStartIter)
      mgRampLevelStartIter = config[iZone]->GetInnerIter();
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Promote to the next finer grid on MG_STARTUP_ITER, MG_STARTUP_CONVERGENCE or
   *    MG_STARTUP_STAGNATION, whichever comes first. ---*/
  const unsigned long startupIter = config[iZone]->GetMGOptions().mgStartupIter;
  const unsigned long itersOnLevel = config[iZone]->GetInnerIter() - mgRampLevelStartIter;
  MGStartupPromote promoteReason = mgStartupPromoteReason;
  if ((promoteReason == MGStartupPromote::NONE) && (startupIter > 0) && (itersOnLevel >= startupIter))
    promoteReason = MGStartupPromote::BUDGET;
  const bool convergenceFullMG = fullMG && (finestMesh != MESH_0) && (promoteReason != MGStartupPromote::NONE);

  if (convergenceFullMG && direct && (runTimeEqSystem == RUNTIME_FLOW_SYS)) {

    SetProlongatedSolution(runTimeEqSystem,
                            solverContainer[iZone][iInst][finestMesh-1][solverPosition],
                            solverContainer[iZone][iInst][finestMesh][solverPosition],
                            geometry[iZone][iInst][finestMesh-1],
                            geometry[iZone][iInst][finestMesh],
                            config[iZone]);

    /*--- The scalar equations only restrict downward, so hand the new level their solution too,
     *    otherwise they restart from their initial condition at every promotion. ---*/

    for (const auto scalarPosition : {TURB_SOL, TRANS_SOL, SPECIES_SOL, HEAT_SOL, RAD_SOL}) {

      CSolver* scalarFine = solverContainer[iZone][iInst][finestMesh-1][scalarPosition];
      CSolver* scalarCoarse = solverContainer[iZone][iInst][finestMesh][scalarPosition];
      if ((scalarFine == nullptr) || (scalarCoarse == nullptr)) continue;

      SetProlongatedScalarSolution(scalarFine, scalarCoarse,
                                    geometry[iZone][iInst][finestMesh-1],
                                    geometry[iZone][iInst][finestMesh],
                                    config[iZone], scalarPosition == TURB_SOL);
    }

    /*--- Report the promotion before the startup state is reset below. ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    if (rank == MASTER_NODE) {
      cout << "Full-MG: mesh level " << finestMesh << " -> " << finestMesh - 1 << " after "
           << itersOnLevel << " iteration(s) (";
      switch (promoteReason) {
        case MGStartupPromote::STAGNATION:
          cout << "residual stalled for " << config[iZone]->GetMGOptions().mgStartupStagnationIter
               << " iteration(s)";
          break;
        case MGStartupPromote::CONVERGENCE:
          cout << "CONV_FIELD dropped "
               << fabs(SU2_TYPE::GetValue(config[iZone]->GetMGOptions().mgStartupConvergence))
               << " order(s) of magnitude";
          break;
        default:
          cout << "MG_STARTUP_ITER= " << startupIter << " reached";
          break;
      }
      cout << ")." << endl;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    SU2_OMP_SAFE_GLOBAL_ACCESS(config[iZone]->SubtractFinestMesh();)
  }

  /*--- Set the current finest grid (full multigrid strategy) ---*/

  finestMesh = config[iZone]->GetFinestMesh();

  /*--- Rebuild the coarse-grid CFL before the cycle. ---*/
  const unsigned short nMGLevels = config[iZone]->GetnMGLevels();
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
  {
    /*--- Capture the configured damping factors, before adaptation has modified them. ---*/
    if (mgDampRestricInitial < 0.0) {
      mgDampRestricInitial = config[iZone]->GetDampResRestric();
      mgDampProlongInitial = config[iZone]->GetDampCorrecProlong();
    }

    /*--- On a change of active level, restart the ramp window and the startup state. ---*/
    if (finestMesh != mgRampLastFinestMesh) {
      /*--- Only a promotion has a level below to take the handover CFL from. ---*/
      if (mgRampLastFinestMesh == finestMesh + 1)
        mgRampCflStart = SU2_TYPE::GetValue(config[iZone]->GetCFL(mgRampLastFinestMesh));

      mgRampLevelStartIter = config[iZone]->GetInnerIter();
      mgRampLastFinestMesh = finestMesh;

      /*--- The EMA is measured on a different grid after a promotion. ---*/
      mgFineRmsEma = 0.0;
      config[iZone]->SetDampResRestric(mgDampRestricInitial);
      config[iZone]->SetDampCorrecProlong(mgDampProlongInitial);

      mgStartupConvStart.clear();
      mgStartupConvPrev.clear();
      mgStartupStallCount = 0;
      mgStartupPromoteReason = MGStartupPromote::NONE;
    }

  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS


  /*--- While the startup ramps a level, its CFL has to be written before the cycle, not after
   *    it as in ordinary operation. ---*/

  const bool fmgWarmup = fullMG && (finestMesh != MESH_0);
  const bool fmgMesh0Ramp = FullMGMesh0RampWindow(config[iZone], finestMesh, fullMG);

  if (fmgWarmup || fmgMesh0Ramp)
    SetCoarseGridCFL(geometry, solverContainer, config, runTimeEqSystem, iZone, iInst, finestMesh, fullMG,
                     fmgMesh0Ramp);

  /*--- Perform the Full Approximation Scheme multigrid ---*/

  MultiGridCycle(geometry, solverContainer, numericsContainer, config,
                  finestMesh, recursiveParam, runTimeEqSystem, iZone, iInst);

  if (!fmgWarmup && !fmgMesh0Ramp)
    SetCoarseGridCFL(geometry, solverContainer, config, runTimeEqSystem, iZone, iInst, finestMesh, fullMG,
                     fmgMesh0Ramp);

  /*--- Coarse-level residuals are per-rank partial sums; reduce once so the promotion criterion
   *    agrees on every rank. The smoothing early exit already reduces when it is on. ---*/

  if (fmgWarmup && !config[iZone]->GetMGOptions().mgSmoothEarlyExit) {
    solverContainer[iZone][iInst][finestMesh][solverPosition]->SetResidualRMS(
        geometry[iZone][iInst][finestMesh], config[iZone], true);
  }

  /*--- Computes primitive variables and gradients in the finest mesh (useful for the next solver (turbulence) and output ---*/

  solverContainer[iZone][iInst][MESH_0][solverPosition]->Preprocessing(geometry[iZone][iInst][MESH_0],
                                                                         solverContainer[iZone][iInst][MESH_0],
                                                                         config[iZone], MESH_0, NO_RK_ITER,
                                                                         runTimeEqSystem, true);

  /*--- Compute non-dimensional parameters and the convergence monitor ---*/

  NonDimensionalParameters(geometry[iZone][iInst], solverContainer[iZone][iInst],
                            numericsContainer[iZone][iInst], config[iZone],
                            finestMesh, runTimeEqSystem, &monitor);

  /*--- Adapt the damping factors, only meaningful when MG_SMOOTH_EARLY_EXIT= YES. ---*/
  const auto& mgOptsZone = config[iZone]->GetMGOptions();
  if (mgOptsZone.mgSmoothEarlyExit) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      constexpr passivedouble emaAlpha = 0.02;
      const passivedouble fineD0 = lastPreSmoothRMS[finestMesh][0];
      const bool emaReady = (mgFineRmsEma >= EPS);
      if (!emaReady)
        mgFineRmsEma = fineD0;
      else
        mgFineRmsEma = (1.0 - emaAlpha) * mgFineRmsEma + emaAlpha * fineD0;
      const passivedouble crossCycleRatio = (mgFineRmsEma > EPS) ? fineD0 / mgFineRmsEma : 1.0;

      /*--- Skip on the first cycle while the EMA is still being seeded. ---*/
      if (emaReady) AdaptDampingFactors(config[iZone], crossCycleRatio);
      lastCrossCycleRatio = crossCycleRatio;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Print compact smoothing summary when MG_SMOOTH_OUTPUT= YES and MGLEVEL > 0. ---*/
  if ((mgOptsZone.mgSmoothOutput) && (nMGLevels > 0)) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    if (SU2_MPI::GetRank() == MASTER_NODE) {

      /*--- Helper: format one cell as "act/max [init->final]". ---*/
      auto cellStr = [](unsigned short act, unsigned short mx, char reason,
            su2double d0, su2double d1,
            passivedouble worstStepRatio,
            unsigned short worstStep) -> std::string {
        /*--- Steps taken/max, exit reason, initial defect and the d1/d0 ratio. ---*/
        std::ostringstream ss;
        ss << act << "/" << mx;
        if (act < mx) ss << reason;  /*--- only tag early exits ---*/
        ss << " [" << std::scientific << std::setprecision(2) << d0 << "]";
        if (d0 > 0.0) {
          ss << std::fixed << std::setprecision(3) << " r=" << d1 / d0;
        }
        if (worstStep > 0) {
          ss << " rw" << worstStep << "=" << std::fixed << std::setprecision(3) << worstStepRatio;
        }
        return ss.str();
      };

      const string eqName = (runTimeEqSystem == RUNTIME_FLOW_SYS)    ? "Flow"    :
                             (runTimeEqSystem == RUNTIME_TURB_SYS)    ? "Turb"    :
                             (runTimeEqSystem == RUNTIME_SPECIES_SYS) ? "Species" :
                             (runTimeEqSystem == RUNTIME_TRANS_SYS)   ? "Trans"   : "Other";

      PrintingToolbox::CTablePrinter table(&std::cout);
      table.AddColumn("Smoother [" + eqName + "]", 13 + 7);
      for (unsigned short i = 0; i <= nMGLevels; ++i)
        table.AddColumn("Level " + std::to_string(i), 38);
      table.PrintHeader();

      /*--- Pre-smooth: defect [d0->d1] — what early exit and damping adaptation read. ---*/
      table << "Pre-smooth";
      for (unsigned short i = 0; i <= nMGLevels; ++i)
        table << cellStr(lastPreSmoothIters[i], mgOptsZone.mgPreSmooth[i],
                          lastPreSmoothExitReason[i],
                          lastPreSmoothRMS[i][0], lastPreSmoothRMS[i][1],
                          lastPreSmoothWorstStepRatio[i], lastPreSmoothWorstStep[i]);

      /*--- Post-smooth: defect [d0->d1] — what early exit and prolongation-damping read. ---*/
      table << "Post-smooth";
      for (unsigned short i = 0; i < nMGLevels; ++i)
        table << cellStr(lastPostSmoothIters[i], mgOptsZone.mgPostSmooth[i],
                          lastPostSmoothExitReason[i],
                          lastPostSmoothRMS[i][0], lastPostSmoothRMS[i][1],
                          lastPostSmoothWorstStepRatio[i], lastPostSmoothWorstStep[i]);
      table << "-";

      /*--- Corr.-smooth: defined on levels 0..nMGLevels-1; coarsest has none. ---*/
      table << "Corr-smooth";
      for (unsigned short i = 0; i < nMGLevels; ++i)
        table << cellStr(lastCorrecSmoothIters[i], mgOptsZone.mgCorrecSmooth[i],
                          ' ', lastCorrecSmoothRMS[i][0], lastCorrecSmoothRMS[i][1],
                          0.0, 0);
      table << "-";

      table << "CFL";
      for (unsigned short i = 0; i <= nMGLevels; ++i) {
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(4);
        if (i == MESH_0) {
          ss << SU2_TYPE::GetValue(solverContainer[iZone][iInst][MESH_0][solverPosition]->GetAvgCFLLocal());
        } else {
          ss << SU2_TYPE::GetValue(config[iZone]->GetCFL(i));
        }
        table << ss.str();
      }

      table.PrintFooter();

      cout << std::fixed << std::setprecision(4)
            << "Damping [restrict | prolong] : " << config[iZone]->GetDampResRestric()
            << " | " << config[iZone]->GetDampCorrecProlong()
            << "  cross-cycle: " << std::setprecision(3) << lastCrossCycleRatio << "\n"
            << std::defaultfloat << std::setprecision(6);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  }
  END_SU2_OMP_PARALLEL

}

void CMultiGridIntegration::MultiGridCycle(CGeometry ****geometry,
                                            CSolver *****solverContainer,
                                            CNumerics ******numericsContainer,
                                            CConfig **configContainer,
                                            unsigned short iMesh,
                                            unsigned short recursiveParam,
                                            unsigned short runTimeEqSystem,
                                            unsigned short iZone,
                                            unsigned short iInst) {
  SU2_ZONE_SCOPED

  CConfig* config = configContainer[iZone];

  const unsigned short solverPosition = config->GetContainerPosition(runTimeEqSystem);
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Shorter names to refer to fine grid entities. ---*/

  CGeometry* geometryFine = geometry[iZone][iInst][iMesh];
  CSolver** solverContainerFine = solverContainer[iZone][iInst][iMesh];
  CSolver* solverFine = solverContainerFine[solverPosition];
  CNumerics** numericsFine = numericsContainer[iZone][iInst][iMesh][solverPosition];

  /*--- Number of RK steps. ---*/

  unsigned short iRKLimit = config->GetnRKStep();

  /*--- Do a presmoothing on the grid iMesh to be restricted to the grid iMesh+1 ---*/

  PreSmoothing(runTimeEqSystem, geometry, solverContainer, configContainer, solverFine, numericsFine,
               geometryFine, solverContainerFine, config, iMesh, iZone, iRKLimit);

  /*--- Compute Forcing Term $P_(k+1) = I^(k+1)_k(P_k+F_k(u_k))-F_(k+1)(I^(k+1)_k u_k)$ and update solution for multigrid ---*/

  if ( iMesh < config->GetnMGLevels() ) {

    /*--- Shorter names to refer to coarse grid entities. ---*/

    CGeometry* geometryCoarse = geometry[iZone][iInst][iMesh+1];
    CSolver** solverContainerCoarse = solverContainer[iZone][iInst][iMesh+1];
    CSolver* solverCoarse = solverContainerCoarse[solverPosition];
    CNumerics** numericsCoarse = numericsContainer[iZone][iInst][iMesh+1][solverPosition];

    /*--- Temporarily disable implicit integration, for what follows we do not need the Jacobian. ---*/

    if (implicit) {
      SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetKindTimeIntScheme(EULER_EXPLICIT);)
    }

    /*--- Compute $r_k = P_k + F_k(u_k)$ ---*/

    solverFine->Preprocessing(geometryFine, solverContainerFine, config, iMesh, NO_RK_ITER, runTimeEqSystem, false);

    SpaceIntegration(geometryFine, solverContainerFine, numericsFine, config, iMesh, NO_RK_ITER, runTimeEqSystem);

    /*--- LinSysRes = R(u_N) here, before tau is added by SetResidual_Term. ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      lastPreSmoothRMS[iMesh][1] = ComputeLinSysResRMS(solverFine);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    SetResidualTerm(geometryFine, solverFine);

    /*--- Compute $r_(k+1) = F_(k+1)(I^(k+1)_k u_k)$ ---*/

    SetRestrictedSolution(runTimeEqSystem, solverFine, solverCoarse, geometryFine, geometryCoarse, config);

    solverCoarse->Preprocessing(geometryCoarse, solverContainerCoarse, config, iMesh+1, NO_RK_ITER, runTimeEqSystem, false);

    SpaceIntegration(geometryCoarse, solverContainerCoarse, numericsCoarse, config, iMesh+1, NO_RK_ITER, runTimeEqSystem);

    /*--- Compute $P_(k+1) = I^(k+1)_k(r_k) - r_(k+1) ---*/

    SetForcingTerm(solverFine, solverCoarse, geometryFine, geometryCoarse, config, iMesh+1);

    /*--- Restore the time integration settings. ---*/

    if (implicit) {
      SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetKindTimeIntScheme(EULER_IMPLICIT);)
    }

    /*--- Recursive call to MultiGrid_Cycle (this routine). ---*/
    /*--- Execute multigrid cycles sequentially to ensure deterministic recursion order ---*/
    /*--- This prevents accumulation of floating-point variations across recursive calls ---*/

    for (unsigned short imu = 0; imu <= recursiveParam; imu++) {

      unsigned short nextRecurseParam = recursiveParam;
      if (iMesh == config->GetnMGLevels()-2)
        nextRecurseParam = 0;

      MultiGridCycle(geometry, solverContainer, numericsContainer, configContainer,
                      iMesh+1, nextRecurseParam, runTimeEqSystem, iZone, iInst);
    }

    /*--- Compute prolongated solution, and smooth the correction $u^(new)_k = u_k +
          Smooth(I^k_(k+1)(u_(k+1)-I^(k+1)_k u_k))$ ---*/

    GetProlongatedCorrection(runTimeEqSystem, solverFine, solverCoarse, geometryFine, geometryCoarse, config);

    const auto& mgOpts = config->GetMGOptions();
    SmoothProlongatedCorrection(runTimeEqSystem, solverFine, geometryFine, mgOpts.mgCorrecSmooth[iMesh], mgOpts.mgSmoothCoeff, config, iMesh);

    SetProlongatedCorrection(solverFine, geometryFine, config, iMesh);

    /*--- Solution post-smoothing in the prolongated grid. ---*/

    PostSmoothing(runTimeEqSystem, solverFine, numericsFine, geometryFine, solverContainerFine,
                  config, iMesh, iRKLimit);
  }

}

void CMultiGridIntegration::PrePostEarlyExit(unsigned short iSmooth, unsigned short iMesh,
                                             passivedouble defect, const CMGOptions& mgOpts,
                                             passivedouble stagTol, bool earlyExit,
                                             passivedouble lastRMS[2], char& exitReason,
                                             passivedouble& worstStepRatio, unsigned short& worstStep) {
  if (iSmooth == 0) {
    mgInitialSmoothRms = defect;
    lastRMS[0] = defect;
  } else {
    if (mgPrevSmoothRms > EPS) {
      const passivedouble stepRatio = defect / mgPrevSmoothRms;
      if (stepRatio > worstStepRatio) {
        worstStepRatio = stepRatio;
        worstStep = iSmooth + 1;
      }
    }

    if (earlyExit) {
      if (defect < mgOpts.mgSmoothResThreshold * mgInitialSmoothRms) {
        exitReason = 'T';
        mgEarlyExitFlag = true;
      } else if (defect >= mgPrevSmoothRms * stagTol) {
        /*--- 'A' = amplifying-stagnation (defect grew vs previous step).
         *    'S' = clean stagnation (defect is not improving but also not growing). ---*/
        exitReason = (defect > mgPrevSmoothRms) ? 'A' : 'S';
        mgEarlyExitFlag = true;
      }
    }
  }
  mgPrevSmoothRms = defect;
}

void CMultiGridIntegration::PreSmoothing(unsigned short runTimeEqSystem,
                                         CGeometry**** geometry,
                                         CSolver***** solverContainer,
                                         CConfig **configContainer,
                                         CSolver* solverFine,
                                         CNumerics** numericsFine,
                                         CGeometry* geometryFine,
                                         CSolver** solverContainerFine,
                                         CConfig *config,
                                         unsigned short iMesh,
                                         unsigned short iZone,
                                         unsigned short iRKLimit) {
  SU2_ZONE_SCOPED

  const auto& mgOpts = config->GetMGOptions();
  const bool classicalRk4 = (config->GetKindTimeIntScheme() == CLASSICAL_RK4_EXPLICIT);
  const unsigned short nPreSmooth = mgOpts.mgPreSmooth[iMesh];
  const unsigned long timeIter = config->GetTimeIter();
  const bool earlyExit = mgOpts.mgSmoothEarlyExit && (nPreSmooth > 1);
  const bool needPerStepRms = earlyExit || mgOpts.mgSmoothOutput;
  /*--- Also capture initial RMS at MESH_0 for the cross-cycle EMA controller, even with nPreSmooth==1. ---*/
  const bool needInitialRms = needPerStepRms || (iMesh == MESH_0 && mgOpts.mgSmoothEarlyExit);
  const passivedouble stagTol = (mgOpts.mgSmoothStagnationTol > 0.0)
                                 ? SU2_TYPE::GetValue(mgOpts.mgSmoothStagnationTol) : passivedouble(1.0);

  /*--- Reset the shared early-exit flag (master only). ---*/
  SU2_OMP_SAFE_GLOBAL_ACCESS(mgEarlyExitFlag = false;)
  for (unsigned short iPreSmooth = 0; iPreSmooth < nPreSmooth; iPreSmooth++) {

    /*--- Time and space integration ---*/
    for (unsigned short iRKStep = 0; iRKStep < iRKLimit; iRKStep++) {

      /*--- Send-Receive boundary conditions, and preprocessing ---*/
      solverFine->Preprocessing(geometryFine, solverContainerFine, config, iMesh, iRKStep, runTimeEqSystem, false);

      if (iRKStep == 0) {

        /*--- Set the old solution ---*/
        solverFine->SetOldSolution();

        if (classicalRk4) solverFine->SetNewSolution();
        solverFine->SetTimeStep(geometryFine, solverContainerFine, config, iMesh, timeIter);
        AdjointSetup(geometry, solverContainer, configContainer, runTimeEqSystem, timeIter, iZone);
      }

      /*--- Space integration ---*/
      SpaceIntegration(geometryFine, solverContainerFine, numericsFine, config, iMesh, iRKStep, runTimeEqSystem);

      /*--- Time integration, update solution using the old solution plus the solution increment ---*/
      TimeIntegration(geometryFine, solverContainerFine, config, iRKStep, runTimeEqSystem);

      /*--- At iRKStep==0 LinSysRes = R(u_k). ---*/
      if (iRKStep == 0 && needInitialRms) {
        BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
          const passivedouble defect = ComputeLinSysResRMS(solverFine);
          PrePostEarlyExit(iPreSmooth, iMesh, defect, mgOpts, stagTol, earlyExit,
                           lastPreSmoothRMS[iMesh], lastPreSmoothExitReason[iMesh],
                           lastPreSmoothWorstStepRatio[iMesh], lastPreSmoothWorstStep[iMesh]);
        }
        END_SU2_OMP_SAFE_GLOBAL_ACCESS
        if (mgEarlyExitFlag) break;
      }


      /*--- Send-Receive boundary conditions, and postprocessing ---*/
      solverFine->Postprocessing(geometryFine, solverContainerFine, config, iMesh);
    }
    SU2_OMP_SAFE_GLOBAL_ACCESS(lastPreSmoothIters[iMesh] = iPreSmooth + 1;)
    if (mgEarlyExitFlag) break;
  }

  /*--- Record the final pre-smooth defect; MultiGrid_Cycle overwrites it with the exact
   *    d_N on non-coarsest levels. ---*/
  if (nPreSmooth > 0) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      lastPreSmoothRMS[iMesh][1] = mgPrevSmoothRms;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}


void CMultiGridIntegration::PostSmoothing(unsigned short runTimeEqSystem,
                                          CSolver* solverFine,
                                          CNumerics** numericsFine,
                                          CGeometry* geometryFine,
                                          CSolver** solverContainerFine,
                                          CConfig *config,
                                          unsigned short iMesh,
                                          unsigned short iRKLimit) {
  SU2_ZONE_SCOPED

  const auto& mgOpts = config->GetMGOptions();
  const bool classicalRk4 = (config->GetKindTimeIntScheme() == CLASSICAL_RK4_EXPLICIT);
  const unsigned short nPostSmooth = mgOpts.mgPostSmooth[iMesh];
  const unsigned long timeIter = config->GetTimeIter();
  const bool earlyExit = mgOpts.mgSmoothEarlyExit && (nPostSmooth > 1);
  const bool needPerStepRms = earlyExit || mgOpts.mgSmoothOutput;
  const passivedouble stagTol = (mgOpts.mgSmoothStagnationTol > 0.0)
                                 ? SU2_TYPE::GetValue(mgOpts.mgSmoothStagnationTol) : passivedouble(1.0);

  /*--- Reset the shared early-exit flag (master only). ---*/
  SU2_OMP_SAFE_GLOBAL_ACCESS(mgEarlyExitFlag = false;)

  /*--- Do a postsmoothing on the grid iMesh after prolongation from the grid iMesh+1 ---*/
  for (unsigned short iPostSmooth = 0; iPostSmooth < nPostSmooth; iPostSmooth++) {

    for (unsigned short iRKStep = 0; iRKStep < iRKLimit; iRKStep++) {
      solverFine->Preprocessing(geometryFine, solverContainerFine, config, iMesh, iRKStep, runTimeEqSystem, false);
      if (iRKStep == 0) {

        /*--- Set the old solution ---*/
        solverFine->SetOldSolution();

        if (classicalRk4) solverFine->SetNewSolution();
        solverFine->SetTimeStep(geometryFine, solverContainerFine, config, iMesh, timeIter);
      }

      /*--- Space integration ---*/
      SpaceIntegration(geometryFine, solverContainerFine, numericsFine, config, iMesh, iRKStep, runTimeEqSystem);

      /*--- Time integration, update solution using the old solution plus the solution increment ---*/
      TimeIntegration(geometryFine, solverContainerFine, config, iRKStep, runTimeEqSystem);

      /*--- At iRKStep==0 LinSysRes = R(u_k) ---*/
      if (iRKStep == 0 && needPerStepRms) {
        BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
          const passivedouble defect = ComputeLinSysResRMS(solverFine);
          PrePostEarlyExit(iPostSmooth, iMesh, defect, mgOpts, stagTol, earlyExit,
                           lastPostSmoothRMS[iMesh], lastPostSmoothExitReason[iMesh],
                           lastPostSmoothWorstStepRatio[iMesh], lastPostSmoothWorstStep[iMesh]);
        }
        END_SU2_OMP_SAFE_GLOBAL_ACCESS
        if (mgEarlyExitFlag) break;
      }


      /*--- Send-Receive boundary conditions, and postprocessing ---*/
      solverFine->Postprocessing(geometryFine, solverContainerFine, config, iMesh);

    }
    SU2_OMP_SAFE_GLOBAL_ACCESS(lastPostSmoothIters[iMesh] = iPostSmooth + 1;)
    if (mgEarlyExitFlag) break;
  }

  /*--- Record the final post-smooth defect, for display only. ---*/
  if (nPostSmooth > 0) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      lastPostSmoothRMS[iMesh][1] = mgPrevSmoothRms;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}


void CMultiGridIntegration::GetProlongatedCorrection(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                                      CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config) {
  SU2_ZONE_SCOPED

  const unsigned short nVar = solCoarse->GetnVar();

  if (nVar > MAXNVAR) {
    SU2_MPI::Error("nVar larger than expected, increase MAXNVAR.", CURRENT_FUNCTION);
  }

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPointDomain(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPointDomain(); pointCoarse++) {

    su2double solution[MAXNVAR] = {0.0};

    su2double areaParent = geoCoarse->nodes->GetVolume(pointCoarse);

    /*--- Accumulate children contributions with stable ordering ---*/
    /*--- Process all children in sequential order to ensure deterministic FP summation ---*/
    auto nChildren = geoCoarse->nodes->GetnChildrenCV(pointCoarse);
    for (auto iChildren = 0u; iChildren < nChildren; iChildren++) {
      auto pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      su2double areaChildren = geoFine->nodes->GetVolume(pointFine);
      const auto* solutionFine = solFine->GetNodes()->GetSolution(pointFine);
      su2double weight = areaChildren / areaParent;
      for (auto iVar = 0u; iVar < nVar; iVar++)
        solution[iVar] -= solutionFine[iVar] * weight;
    }

    const auto* solutionCoarse = solCoarse->GetNodes()->GetSolution(pointCoarse);

    for (auto iVar = 0u; iVar < nVar; iVar++)
      solution[iVar] += solutionCoarse[iVar];

    solCoarse->GetNodes()->SetSolutionOld(pointCoarse, solution);
  }
  END_SU2_OMP_FOR

  /*--- Enforce Euler wall BC on corrections by projecting to tangent plane ---*/
  solCoarse->MultigridProjectEulerWall(geoCoarse, config, true);

  /*--- Remove any contributions from no-slip walls. ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetViscousWall(iMarker)) {

      SU2_OMP_FOR_STAT(32)
      for (auto iVertex = 0ul; iVertex < geoCoarse->nVertex[iMarker]; iVertex++) {
        auto pointCoarse = geoCoarse->vertex[iMarker][iVertex]->GetNode();

        /*--- For dirichlet boundary conditions, set the correction to zero.
         Note that Solution_Old stores the correction not the actual value ---*/

        su2double zero[3] = {0.0};
        solCoarse->GetNodes()->SetVelocityOld(pointCoarse, zero);

      }
      END_SU2_OMP_FOR
    }
  }

  /*--- MPI the set solution old. ---*/

  solCoarse->InitiateComms(geoCoarse, config, MpiQuantities::SOLUTION_OLD);
  solCoarse->CompleteComms(geoCoarse, config, MpiQuantities::SOLUTION_OLD);

  /*--- Interpolate the coarse-grid correction onto the fine
   *    grid and store in LinSysRes. ---*/

  /*--- Halos too: the correction smoother reads them before its first exchange. ---*/
  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPoint(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPoint(); pointCoarse++) {
    const auto* correction = solCoarse->GetNodes()->GetSolutionOld(pointCoarse);
    for (auto iChildren = 0u; iChildren < geoCoarse->nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      const auto pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      solFine->linSysRes.SetBlock(pointFine, correction);
    }
  }
  END_SU2_OMP_FOR

}

void CMultiGridIntegration::SmoothProlongatedCorrection(unsigned short runTimeEqSystem, CSolver *solver, CGeometry *geometry,
                                                         unsigned short nSmooth, su2double smoothCoeff, CConfig *config,
                                                         unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Check if there is work to do. ---*/
  if (nSmooth == 0) return;

  const unsigned short nVar = solver->GetnVar();

  SU2_OMP_FOR_STAT(roundUpDiv(geometry->GetnPoint(), omp_get_num_threads()))
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
    const auto* residualOld = solver->linSysRes.GetBlock(iPoint);
    solver->GetNodes()->SetResidualOld(iPoint, residualOld);
  }
  END_SU2_OMP_FOR

  /*--- Jacobi iterations (no early exit — Jacobi targets high-frequency modes,
   *    so the global RMS is not a meaningful convergence indicator). ---*/

  for (auto iSmooth = 0u; iSmooth < nSmooth; iSmooth++) {

    /*--- Loop over the domain points, exclude halo points ---*/

    SU2_OMP_FOR_STAT(roundUpDiv(geometry->GetnPointDomain(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {

      solver->GetNodes()->SetResidualSumZero(iPoint);

      for (auto iNeigh = 0u; iNeigh < geometry->nodes->GetnPoint(iPoint); ++iNeigh) {
        auto jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
        const auto* residualJ = solver->linSysRes.GetBlock(jPoint);
        solver->GetNodes()->AddResidualSum(iPoint, residualJ);
      }

    }
    END_SU2_OMP_FOR

    /*--- Loop over the domain points (update residuals with the neighbor averages). ---*/

    SU2_OMP_FOR_STAT(roundUpDiv(geometry->GetnPointDomain(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {

      su2double factor = 1.0/(1.0+smoothCoeff*su2double(geometry->nodes->GetnPoint(iPoint)));

      const auto* residualSum = solver->GetNodes()->GetResidualSum(iPoint);
      const auto* residualOld = solver->GetNodes()->GetResidualOld(iPoint);

      for (auto iVar = 0u; iVar < nVar; iVar++)
        solver->linSysRes(iPoint,iVar) = (residualOld[iVar] + smoothCoeff*residualSum[iVar])*factor;
    }
    END_SU2_OMP_FOR

    /*--- Restore original residuals at physical boundary points. ---*/

    for (auto iMarker = 0u; iMarker < geometry->GetnMarker(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE)) {

        SU2_OMP_FOR_STAT(32)
        for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          const auto* residualOld = solver->GetNodes()->GetResidualOld(iPoint);
          solver->linSysRes.SetBlock(iPoint, residualOld);
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Refresh the halo entries of the correction with the values their owner ranks just
     *    computed. ---*/

    SU2_OMP_BARRIER
    CSysMatrixComms::Initiate(solver->linSysRes, geometry, config);
    CSysMatrixComms::Complete(solver->linSysRes, geometry, config);

  }

  /*--- Record final correction norm for debugging output. ---*/
  if (config->GetMGOptions().mgSmoothOutput) {
    const su2double res = sqrt(solver->linSysRes.squaredNorm() / (nVar * geometry->GetGlobalNPointDomain()));
    SU2_OMP_SAFE_GLOBAL_ACCESS(lastCorrecSmoothRMS[iMesh][1] = SU2_TYPE::GetValue(res);)
  }
}

void CMultiGridIntegration::SetProlongatedCorrection(CSolver *solFine, CGeometry *geoFine,
                                                      CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const unsigned short nVar = solFine->GetnVar();

  /*--- Use the adaptive damping factor uniformly across all prolongation levels. ---*/
  const su2double factor = config->GetDampCorrecProlong();

  SU2_OMP_FOR_STAT(roundUpDiv(geoFine->GetnPointDomain(), omp_get_num_threads()))
  for (auto pointFine = 0ul; pointFine < geoFine->GetnPointDomain(); pointFine++) {
    auto* residualFine = solFine->linSysRes.GetBlock(pointFine);
    auto* solutionFine = solFine->GetNodes()->GetSolution(pointFine);
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      /*--- Prevent a fine grid divergence due to a coarse grid divergence ---*/
      if (residualFine[iVar] != residualFine[iVar])
        residualFine[iVar] = 0.0;

      su2double correction = factor * residualFine[iVar];

      solutionFine[iVar] += correction;
    }
  }
  END_SU2_OMP_FOR

  /*--- MPI the new interpolated solution ---*/

  solFine->InitiateComms(geoFine, config, MpiQuantities::SOLUTION);
  solFine->CompleteComms(geoFine, config, MpiQuantities::SOLUTION);

}

void CMultiGridIntegration::SetProlongatedSolution(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                                    CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config) {
  SU2_ZONE_SCOPED

  const unsigned short solverPosition = config->GetContainerPosition(runTimeEqSystem);
  const bool gridMovement = config->GetGridMovement();

  /*--- Constant injection: every fine child of a coarse CV takes its parent's value. ---*/

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPointDomain(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPointDomain(); pointCoarse++) {
    const auto* solutionCoarse = solCoarse->GetNodes()->GetSolution(pointCoarse);
    for (auto iChildren = 0u; iChildren < geoCoarse->nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      const auto pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      solFine->GetNodes()->SetSolution(pointFine, solutionCoarse);
    }
  }
  END_SU2_OMP_FOR

  /*--- The injected values do not satisfy the fine-grid wall conditions on their own. ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetViscousWall(iMarker)) {

      SU2_OMP_FOR_STAT(32)
      for (auto iVertex = 0ul; iVertex < geoFine->nVertex[iMarker]; iVertex++) {

        const auto pointFine = geoFine->vertex[iMarker][iVertex]->GetNode();

        if (solverPosition == FLOW_SOL) {

          /*--- At moving walls, set the solution based on the new density and wall velocity ---*/

          if (gridMovement) {
            const auto* gridVel = geoFine->nodes->GetGridVel(pointFine);
            solFine->GetNodes()->SetVelSolutionVector(pointFine, gridVel);
          }
          else {
            /*--- For stationary no-slip walls, set the velocity to zero. ---*/
            su2double zero[3] = {0.0};
            solFine->GetNodes()->SetVelSolutionVector(pointFine, zero);
          }

        }

        if (solverPosition == ADJFLOW_SOL) {
          solFine->GetNodes()->SetVelSolutionDVector(pointFine);
        }

      }
      END_SU2_OMP_FOR
    }
  }

  /*--- Project the velocity onto the fine-grid wall tangent plane. ---*/

  solFine->MultigridProjectEulerWall(geoFine, config, false);

  /*--- MPI the new interpolated solution. ---*/

  solFine->InitiateComms(geoFine, config, MpiQuantities::SOLUTION);
  solFine->CompleteComms(geoFine, config, MpiQuantities::SOLUTION);

}

void CMultiGridIntegration::SetProlongatedScalarSolution(CSolver *solFine, CSolver *solCoarse,
                                                          CGeometry *geoFine, CGeometry *geoCoarse,
                                                          CConfig *config, bool eddyViscosity) {
  SU2_ZONE_SCOPED

  /*--- Constant injection: every fine child of a coarse CV takes its parent's value. ---*/

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPointDomain(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPointDomain(); pointCoarse++) {

    const auto* solutionCoarse = solCoarse->GetNodes()->GetSolution(pointCoarse);
    const su2double muTCoarse = eddyViscosity ? solCoarse->GetNodes()->GetmuT(pointCoarse) : su2double(0.0);

    for (auto iChildren = 0u; iChildren < geoCoarse->nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      const auto pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      solFine->GetNodes()->SetSolution(pointFine, solutionCoarse);
      if (eddyViscosity) solFine->GetNodes()->SetmuT(pointFine, muTCoarse);
    }
  }
  END_SU2_OMP_FOR

  /*--- The eddy viscosity is zero on a no-slip wall, the injected value is not. ---*/

  if (eddyViscosity) {
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (!config->GetViscousWall(iMarker)) continue;

      SU2_OMP_FOR_STAT(32)
      for (auto iVertex = 0ul; iVertex < geoFine->nVertex[iMarker]; iVertex++) {
        const auto pointFine = geoFine->vertex[iMarker][iVertex]->GetNode();
        solFine->GetNodes()->SetmuT(pointFine, 0.0);
      }
      END_SU2_OMP_FOR
    }
  }

  /*--- MPI the new interpolated solution, and the eddy viscosity with it. ---*/

  const auto commType = eddyViscosity ? MpiQuantities::SOLUTION_EDDY : MpiQuantities::SOLUTION;
  solFine->InitiateComms(geoFine, config, commType);
  solFine->CompleteComms(geoFine, config, commType);

}

void CMultiGridIntegration::SetForcingTerm(CSolver *solFine, CSolver *solCoarse, CGeometry *geoFine,
                                            CGeometry *geoCoarse, CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const unsigned short nVar = solCoarse->GetnVar();
  const su2double factor = config->GetDampResRestric();

  if (nVar > MAXNVAR) {
    SU2_MPI::Error("nVar larger than expected, increase MAXNVAR.", CURRENT_FUNCTION);
  }

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPointDomain(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPointDomain(); pointCoarse++) {

    solCoarse->GetNodes()->SetResTruncErrorZero(pointCoarse);

    su2double restrictedDefect[MAXNVAR] = {0.0};

    for (auto iChildren = 0u; iChildren < geoCoarse->nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      auto pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      const su2double* residualFine = solFine->linSysRes.GetBlock(pointFine);
      for (auto iVar = 0u; iVar < nVar; iVar++)
        restrictedDefect[iVar] += factor * residualFine[iVar];
    }
    solCoarse->GetNodes()->AddResTruncError(pointCoarse, restrictedDefect);
  }
  END_SU2_OMP_FOR

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetViscousWall(iMarker)) {
      SU2_OMP_FOR_STAT(32)
      for (auto iVertex = 0ul; iVertex < geoCoarse->nVertex[iMarker]; iVertex++) {
        auto pointCoarse = geoCoarse->vertex[iMarker][iVertex]->GetNode();
        solCoarse->GetNodes()->SetVelResTruncErrorZero(pointCoarse);
      }
      END_SU2_OMP_FOR
    }
  }

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPointDomain(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPointDomain(); pointCoarse++) {
    solCoarse->GetNodes()->SubtractResTruncError(pointCoarse, solCoarse->linSysRes.GetBlock(pointCoarse));
  }
  END_SU2_OMP_FOR

}

void CMultiGridIntegration::SetResidualTerm(CGeometry *geometry, CSolver *solver) {
  SU2_ZONE_SCOPED

  AD::StartNoSharedReading();
  SU2_OMP_FOR_STAT(roundUpDiv(geometry->GetnPointDomain(), omp_get_num_threads()))
  for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); iPoint++)
    solver->linSysRes.AddBlock(iPoint, solver->GetNodes()->GetResTruncError(iPoint));
  END_SU2_OMP_FOR
  AD::EndNoSharedReading();

}

void CMultiGridIntegration::SetRestrictedSolution(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                                   CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config) {
  SU2_ZONE_SCOPED

  const unsigned short solverPosition = config->GetContainerPosition(runTimeEqSystem);
  const bool gridMovement = config->GetGridMovement();

  /*--- Compute coarse solution from fine solution ---*/

  CSolver::MultigridRestriction(*geoFine, solFine->GetNodes()->GetSolution(),
                                *geoCoarse, solCoarse->GetNodes()->GetSolution());

  /*--- Update the solution at the no-slip walls ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetViscousWall(iMarker)) {

      SU2_OMP_FOR_STAT(32)
      for (auto iVertex = 0ul; iVertex < geoCoarse->nVertex[iMarker]; iVertex++) {

        const auto pointCoarse = geoCoarse->vertex[iMarker][iVertex]->GetNode();

        if (solverPosition == FLOW_SOL) {

          /*--- At moving walls, set the solution based on the new density and wall velocity ---*/

          if (gridMovement) {
            const auto* gridVel = geoCoarse->nodes->GetGridVel(pointCoarse);
            solCoarse->GetNodes()->SetVelSolutionVector(pointCoarse, gridVel);
          }
          else {
            /*--- For stationary no-slip walls, set the velocity to zero. ---*/
            su2double zero[3] = {0.0};
            solCoarse->GetNodes()->SetVelSolutionVector(pointCoarse, zero);
          }

        }

        if (solverPosition == ADJFLOW_SOL) {
          solCoarse->GetNodes()->SetVelSolutionDVector(pointCoarse);
        }

      }
      END_SU2_OMP_FOR
    }
  }

  /*--- Enforce Euler wall BC by projecting velocity to tangent plane ---*/
  solCoarse->MultigridProjectEulerWall(geoCoarse, config, false);

  /*--- MPI the new interpolated solution ---*/

  solCoarse->InitiateComms(geoCoarse, config, MpiQuantities::SOLUTION);
  solCoarse->CompleteComms(geoCoarse, config, MpiQuantities::SOLUTION);

}

void CMultiGridIntegration::SetRestrictedGradient(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                                   CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config) {
  SU2_ZONE_SCOPED

  const unsigned short nDim = geoCoarse->GetnDim();
  const unsigned short nVar = solCoarse->GetnVar();

  if (nVar > MAXNVAR) {
    SU2_MPI::Error("nVar larger than expected, increase MAXNVAR.", CURRENT_FUNCTION);
  }

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPoint(), omp_get_num_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < geoCoarse->GetnPoint(); pointCoarse++) {

    su2double gradientData[MAXNVAR][MAXNDIM] = {{0.0}};
    su2double* gradient[MAXNVAR];
    for (auto iVar = 0u; iVar < nVar; iVar++) gradient[iVar] = gradientData[iVar];

    su2double areaParent = geoCoarse->nodes->GetVolume(pointCoarse);

    for (auto iChildren = 0u; iChildren < geoCoarse->nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      unsigned long pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      su2double areaChildren = geoFine->nodes->GetVolume(pointFine);
      auto gradientFine = solFine->GetNodes()->GetGradient(pointFine);

      for (auto iVar = 0u; iVar < nVar; iVar++)
        for (auto iDim = 0u; iDim < nDim; iDim++)
          gradient[iVar][iDim] += gradientFine[iVar][iDim]*areaChildren/areaParent;
    }
    solCoarse->GetNodes()->SetGradient(pointCoarse,gradient);
  }
  END_SU2_OMP_FOR

}

void CMultiGridIntegration::NonDimensionalParameters(CGeometry **geometry, CSolver ***solverContainer,
                                                      CNumerics ****numericsContainer, CConfig *config,
                                                      unsigned short finestMesh, unsigned short runTimeEqSystem,
                                                      su2double *monitor) {
  SU2_ZONE_SCOPED

  if (runTimeEqSystem == RUNTIME_FLOW_SYS) {
    /*--- Calculate the inviscid and viscous forces ---*/

    solverContainer[finestMesh][FLOW_SOL]->PressureForces(geometry[finestMesh], config);
    solverContainer[finestMesh][FLOW_SOL]->MomentumForces(geometry[finestMesh], config);
    solverContainer[finestMesh][FLOW_SOL]->FrictionForces(geometry[finestMesh], config);
  }

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
  if (runTimeEqSystem == RUNTIME_ADJFLOW_SYS) {
    /*--- Calculate the inviscid and viscous sensitivities ---*/

    solverContainer[finestMesh][ADJFLOW_SOL]->InviscidSensitivity(geometry[finestMesh], solverContainer[finestMesh],
                                                numericsContainer[finestMesh][ADJFLOW_SOL][CONV_BOUND_TERM], config);

    solverContainer[finestMesh][ADJFLOW_SOL]->ViscousSensitivity(geometry[finestMesh], solverContainer[finestMesh],
                                                numericsContainer[finestMesh][ADJFLOW_SOL][CONV_BOUND_TERM], config);

    /*--- Smooth the inviscid and viscous sensitivities ---*/

    if (config->GetKindSensSmooth() != NONE)
      solverContainer[finestMesh][ADJFLOW_SOL]->SmoothSensitivity(geometry[finestMesh], solverContainer[finestMesh],
                                                  numericsContainer[finestMesh][ADJFLOW_SOL][CONV_BOUND_TERM], config);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CMultiGridIntegration::AdjointSetup(CGeometry ****geometry, CSolver *****solverContainer, CConfig **config,
                                          unsigned short runTimeEqSystem, unsigned long iteration, unsigned short iZone) {
  SU2_ZONE_SCOPED

  if ((runTimeEqSystem != RUNTIME_ADJFLOW_SYS) || (iteration != 0)) return;

  for (unsigned short iMGLevel = 0; iMGLevel <= config[iZone]->GetnMGLevels(); iMGLevel++) {

    /*--- Set the time step in all the MG levels ---*/

    solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL]->SetTimeStep(geometry[iZone][INST_0][iMGLevel],
                                                                      solverContainer[iZone][INST_0][iMGLevel],
                                                                      config[iZone], iMGLevel, iteration);

    /*--- Set the force coefficients ---*/

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    {
      solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL]->SetTotalCD(solverContainer[iZone][INST_0][MESH_0][FLOW_SOL]->GetTotalCD());
      solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL]->SetTotalCL(solverContainer[iZone][INST_0][MESH_0][FLOW_SOL]->GetTotalCL());
      solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL]->SetTotalCT(solverContainer[iZone][INST_0][MESH_0][FLOW_SOL]->GetTotalCT());
      solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL]->SetTotalCQ(solverContainer[iZone][INST_0][MESH_0][FLOW_SOL]->GetTotalCQ());
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    /*--- Restrict solution and gradients to the coarse levels ---*/

    if (iMGLevel != config[iZone]->GetnMGLevels()) {
      SetRestrictedSolution(RUNTIME_FLOW_SYS,
                             solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL],
                             solverContainer[iZone][INST_0][iMGLevel+1][FLOW_SOL],
                             geometry[iZone][INST_0][iMGLevel],
                             geometry[iZone][INST_0][iMGLevel+1],
                             config[iZone]);
//        ToDo: The flow solvers do not use the conservative variable gradients
//        SetRestricted_Gradient(RUNTIME_FLOW_SYS, solverContainer[iZone][INST_0][iMGLevel][FLOW_SOL],
//                               solverContainer[iZone][INST_0][iMGLevel+1][FLOW_SOL],
//                               geometry[iZone][INST_0][iMGLevel],
//                               geometry[iZone][INST_0][iMGLevel+1],
//                               config[iZone]);
    }

  }

}
