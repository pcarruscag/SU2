/*!
 * \file CMultiGridIntegration.hpp
 * \brief Declaration of class for time integration using a multigrid method.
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

#include "CIntegration.hpp"

/*!
 * \class CMultiGridIntegration
 * \ingroup Drivers
 * \brief Class for time integration using a multigrid method.
 * \author F. Palacios
 */
class CMultiGridIntegration final : public CIntegration {
public:
  /*!
   * \brief Constructor of the class.
   */
  CMultiGridIntegration();

  /*!
   * \brief This subroutine calls the MultiGrid_Cycle and also prepare the multigrid levels and the monitoring.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] Iteration - Current iteration.
   */
  void MultiGridIteration(CGeometry ****geometry, CSolver *****solverContainer,
                           CNumerics ******numericsContainer, CConfig **config,
                           unsigned short runTimeEqSystem, unsigned short iZone, unsigned short iInst) override;

  /*!
   * \brief Record CONV_FIELD on the active Full-MG level and decide whether it is done.
   * \param[in] convFields - Name and log10 value of each monitored residual field.
   * \param[in] config - Definition of the particular problem.
   */
  void MonitorFullMGStartup(const vector<pair<string, passivedouble> >& convFields,
                             const CConfig *config) override;

  bool GetFullMGCFLRamp() const override { return mgRampMesh0Active; }

  unsigned long GetLevelStartIter() const override { return mgRampLevelStartIter; }

private:
  /*!
   * \brief Perform a Full-Approximation Storage (FAS) Multigrid.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] mu - Variable for controlling the kind of multigrid algorithm.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] Iteration - Current iteration.
   */
  void MultiGridCycle(CGeometry ****geometry, CSolver *****solverContainer,
                       CNumerics ******numericsContainer, CConfig **config,
                       unsigned short iMesh, unsigned short mu, unsigned short runTimeEqSystem,
                       unsigned short iZone, unsigned short iInst);

  /*!
   * \brief Compute the forcing term.
   * \param[in] solFine - Pointer to the solution on the fine grid.
   * \param[in] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetForcingTerm(CSolver *solFine, CSolver *solCoarse, CGeometry *geoFine,
                       CGeometry *geoCoarse, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Add the truncation error to the residual.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] flow - Flow solution.
   */
  void SetResidualTerm(CGeometry *geometry, CSolver *flow);

  /*!
   * \brief Set the value of the corrected fine grid solution.
   * \param[out] solFine - Pointer to the solution on the fine grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetProlongatedCorrection(CSolver *solFine, CGeometry *geoFine, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Compute the gradient in coarse grid using the fine grid information.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] solFine - Pointer to the solution on the fine grid.
   * \param[out] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetRestrictedGradient(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                              CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config);

  /*!
   * \brief Compute the non-dimensional parameters.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] Iteration - Current iteration.
   * \param[in] monitor - value of the non-dimensional parameters for monitoring the convergence.
   */
  void NonDimensionalParameters(CGeometry **geometry, CSolver ***solverContainer, CNumerics ****numericsContainer,
                                 CConfig *config, unsigned short finestMesh, unsigned short runTimeEqSystem,
                                 su2double *monitor);

  /*!
   * \brief Compute the fine solution from a coarse solution.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[out] solFine - Pointer to the solution on the fine grid.
   * \param[in] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetProlongatedSolution(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                               CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config);


  /*!
   * \brief Apply post-smoothing iterations on the fine grid after prolongation.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] solverFine - Pointer to the solver on the fine grid.
   * \param[in] numericsFine - Description of the numerical method on the fine grid.
   * \param[in] geometryFine - Geometrical definition of the fine grid.
   * \param[in] solverContainerFine - Container with all solvers on the fine grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKLimit - Number of Runge-Kutta steps.
   */
  void PostSmoothing(unsigned short runTimeEqSystem, CSolver* solverFine, CNumerics** numericsFine,
                     CGeometry* geometryFine, CSolver** solverContainerFine, CConfig *config,
                     unsigned short iMesh, unsigned short iRKLimit);

  /*!
   * \brief Apply pre-smoothing iterations on the fine grid before restriction.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] geometry - Geometrical definition of the problem (all levels).
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] configContainer - Definition of the particular problems.
   * \param[in] solverFine - Pointer to the solver on the fine grid.
   * \param[in] numericsFine - Description of the numerical method on the fine grid.
   * \param[in] geometryFine - Geometrical definition of the fine grid.
   * \param[in] solverContainerFine - Container with all solvers on the fine grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iZone - Index of the zone.
   * \param[in] iRKLimit - Number of Runge-Kutta steps.
   */
  void PreSmoothing(unsigned short runTimeEqSystem, CGeometry**** geometry, CSolver***** solverContainer,
                    CConfig **configContainer, CSolver* solverFine, CNumerics** numericsFine,
                    CGeometry* geometryFine, CSolver** solverContainerFine, CConfig *config,
                    unsigned short iMesh, unsigned short iZone, unsigned short iRKLimit);

  /*!
   * \brief Compute the fine grid correction from the coarse solution.
   * \param[out] solFine - Pointer to the solution on the fine grid.
   * \param[in] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void GetProlongatedCorrection(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                 CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config);

  /*!
   * \brief Do an implicit smoothing of the prolongated correction.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] solution - Container vector with all the solutions on the finest grid.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] nSmooth - Number of smoothing iterations.
   * \param[in] smoothCoeff - Relaxation factor.
   * \param[in] config - Definition of the particular problem.
   */
  void SmoothProlongatedCorrection(unsigned short runTimeEqSystem, CSolver *solver, CGeometry *geometry,
                                    unsigned short nSmooth, su2double smoothCoeff, CConfig *config,
                                    unsigned short iMesh);

  /*!
   * \brief Restrict solution from fine grid to a coarse grid.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] solFine - Pointer to the solution on the fine grid.
   * \param[out] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetRestrictedSolution(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                              CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config);

  /*!
   * \brief Initialize the adjoint solution using the primal problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] iteration - Current iteration.
   */
  void AdjointSetup(CGeometry ****geometry, CSolver *****solverContainer, CConfig **config,
                     unsigned short runTimeEqSystem, unsigned long iteration, unsigned short iZone);

  /*!
   * \brief Adapt both restriction and prolongation damping factors from the global-trend signal.
   * \param[in,out] config          - Problem configuration.
   * \param[in]     crossCycleRatio - Current fine_d0 divided by the EMA of fine_d0.
   */
  void AdaptDampingFactors(CConfig* config, passivedouble crossCycleRatio);

  /*!
   * \brief Set the CFL of every coarse multigrid level, ramping level i from the final CFL of
   * level i+1 to its own target, which CFL_NUMBER and MG_CFL_SCALING determine.
   *
   * \param[in]     geometry         - Geometrical definition of the problem.
   * \param[in,out] solverContainer - Container vector with all the solutions.
   * \param[in,out] config           - Definition of the particular problem.
   * \param[in]     runTimeEqSystem - System of equations which is going to be solved.
   * \param[in]     iZone            - Zone index.
   * \param[in]     iInst            - Instance index.
   * \param[in]     finestMesh       - Currently active finest mesh level.
   * \param[in]     fullMG           - Whether the Full-MG cycle is active.
   * \param[in]     mesh0RampWindow - Result of FullMG_Mesh0RampWindow, computed by the caller.
   */
  void SetCoarseGridCFL(CGeometry ****geometry, CSolver *****solverContainer, CConfig **config,
                        unsigned short runTimeEqSystem, unsigned short iZone, unsigned short iInst,
                        unsigned short finestMesh, bool fullMG, bool mesh0RampWindow);

  /*!
   * \brief Whether the finest grid has a Full-MG CFL ramp at all.
   * \param[in] config     - Definition of the particular problem.
   * \param[in] finestMesh - Currently active finest mesh level.
   * \param[in] fullMG     - Whether the Full-MG cycle is active.
   */
  bool FullMGMesh0HasRamp(const CConfig* config, unsigned short finestMesh, bool fullMG) const {
    return fullMG && (finestMesh == MESH_0) && (config->GetMGOptions().mgStartupIter > 0) &&
           (mgRampCflStart > 0.0);
  }

  /*!
   * \brief Whether the level-0 CFL is still climbing towards the configured number.
   */
  bool FullMGMesh0Ramping(const CConfig* config, unsigned short finestMesh, bool fullMG) const {
    return FullMGMesh0HasRamp(config, finestMesh, fullMG) &&
           ((config->GetInnerIter() - mgRampLevelStartIter) < config->GetMGOptions().mgStartupIter);
  }

  /*!
   * \brief The single iteration after the ramp, which writes the configured CFL back.
   */
  bool FullMGMesh0RampRestore(const CConfig* config, unsigned short finestMesh, bool fullMG) const {
    return FullMGMesh0HasRamp(config, finestMesh, fullMG) &&
           ((config->GetInnerIter() - mgRampLevelStartIter) == config->GetMGOptions().mgStartupIter);
  }

  /*!
   * \brief Whether the startup owns the level-0 CFL this iteration.
   */
  bool FullMGMesh0RampWindow(const CConfig* config, unsigned short finestMesh, bool fullMG) const {
    return FullMGMesh0Ramping(config, finestMesh, fullMG) ||
           FullMGMesh0RampRestore(config, finestMesh, fullMG);
  }

  /*!
   * \brief Interpolate a scalar solver's solution onto the newly activated Full-MG level.
   * \param[in,out] solFine       - Solver on the level being activated.
   * \param[in]     solCoarse     - Solver on the level handing over.
   * \param[in]     geoFine       - Geometry of the level being activated.
   * \param[in]     geoCoarse     - Geometry of the level handing over.
   * \param[in]     config         - Definition of the particular problem.
   * \param[in]     eddyViscosity - Carry the eddy viscosity across as well.
   */
  void SetProlongatedScalarSolution(CSolver *solFine, CSolver *solCoarse, CGeometry *geoFine,
                                     CGeometry *geoCoarse, CConfig *config, bool eddyViscosity);

  /*!
   * \brief Helper function for early-exit logic during pre/post-smoothing.
   * \param[in] iSmooth - Current smoothing iteration index.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] defect - Current RMS defect value.
   * \param[in] mgOpts - Reference to multigrid options.
   * \param[in] stagTol - Stagnation tolerance value.
   * \param[in] earlyExit - Whether early exit is enabled.
   * \param[out] lastRMS - Array to store RMS values [start, end].
   * \param[out] exitReason - Character for early exit reason ('T', 'S', 'A', or ' ').
   * \param[out] worstStepRatio - Worst step-to-step ratio seen.
   * \param[out] worstStep - Iteration number of worst step.
   */
  void PrePostEarlyExit(unsigned short iSmooth, unsigned short iMesh,
                        passivedouble defect, const CMGOptions& mgOpts,
                        passivedouble stagTol, bool earlyExit,
                        passivedouble lastRMS[2], char& exitReason,
                        passivedouble& worstStepRatio, unsigned short& worstStep);

  static constexpr int MAX_MG_LEVELS = 10;

  /*--- Bounds the fixed-size stack buffers in the restriction and prolongation kernels,
   *    independently of the CSysMatrix limit of the same name. ---*/
  static constexpr unsigned short MAXNVAR = 25;
  static constexpr unsigned short MAXNDIM = 3;
  static_assert(MAXNVAR >= MAX_TRANSPORTED_SPECIES, "MAXNVAR (size of the multigrid transfer buffers) must be at least MAX_TRANSPORTED_SPECIES.");

  /*--- Early-exit smoothing state (shared across OMP threads via master write + barrier). ---*/
  bool mgEarlyExitFlag = false;           /*!< \brief Shared flag for early exit across OMP threads. */
  passivedouble mgInitialSmoothRms = 0.0; /*!< \brief Initial RMS residual before current smoothing phase (FAS). */
  passivedouble mgPrevSmoothRms = 0.0;    /*!< \brief RMS residual from previous smoothing step; used for stagnation detection. */
  passivedouble mgFineRmsEma = 0.0;       /*!< \brief EMA of fine-grid pre-smooth RMS across cycles; cross-cycle trend signal. */
  passivedouble lastCrossCycleRatio = 1.0;  /*!< \brief crossCycleRatio from the most recent cycle; stored for display only. */

  /*--- Actual iteration counts per MG level, filled each cycle for the compact output summary. ---*/
  unsigned short lastPreSmoothIters[MAX_MG_LEVELS+1] = {};
  unsigned short lastPostSmoothIters[MAX_MG_LEVELS+1] = {};
  unsigned short lastCorrecSmoothIters[MAX_MG_LEVELS+1] = {};
  /*--- Early-exit reason per level: 'T'=threshold, 'S'=stagnation, ' '=ran to completion. ---*/
  char lastPreSmoothExitReason[MAX_MG_LEVELS+1]  = {};
  char lastPostSmoothExitReason[MAX_MG_LEVELS+1] = {};

  /*--- Per-level start/end RMS residual for adaptive damping. ---*/
  passivedouble lastPreSmoothRMS[MAX_MG_LEVELS+1][2] = {};
  passivedouble lastPostSmoothRMS[MAX_MG_LEVELS+1][2] = {};
  passivedouble lastCorrecSmoothRMS[MAX_MG_LEVELS+1][2] = {};

  /*--- Per-level worst step-to-step amplification seen inside a smoothing phase.
   *    step==0 means no intra-smoother ratio was available (fewer than 2 sweeps). ---*/
  passivedouble lastPreSmoothWorstStepRatio[MAX_MG_LEVELS+1] = {};
  passivedouble lastPostSmoothWorstStepRatio[MAX_MG_LEVELS+1] = {};
  unsigned short lastPreSmoothWorstStep[MAX_MG_LEVELS+1] = {};
  unsigned short lastPostSmoothWorstStep[MAX_MG_LEVELS+1] = {};

  /*! \brief FinestMesh observed on the previous call; 0 also serves as the sentinel forcing a
   *  reset on the first call, since a FULL cycle starts at FinestMesh == nMGLevels > 0. */
  unsigned short mgRampLastFinestMesh = 0;
  unsigned long mgRampLevelStartIter = 0; /*!< \brief InnerIter the active FMG level became active at. */
  passivedouble mgRampCflStart = 0.0;      /*!< \brief CFL the level below handed over; 0 before a promotion. */
  bool mgRampMesh0Active = false;          /*!< \brief Whether the level-0 CFL ramp is still climbing. */

  su2double mgDampRestricInitial = -1.0; /*!< \brief MG_DAMP_RESTRICTION as configured; negative if not captured. */
  su2double mgDampProlongInitial = 0.0;  /*!< \brief MG_DAMP_PROLONGATION as configured. */

  /*! \brief Why the active level was last promoted, for the report message. */
  enum class MGStartupPromote { NONE, BUDGET, CONVERGENCE, STAGNATION };
  MGStartupPromote mgStartupPromoteReason = MGStartupPromote::NONE;

  vector<passivedouble> mgStartupConvStart; /*!< \brief Field values when the active level became active. */
  vector<passivedouble> mgStartupConvPrev;  /*!< \brief Field values on the previous iteration. */
  unsigned long mgStartupStallCount = 0;    /*!< \brief Consecutive iterations without useful reduction. */

};
