/*!
 * \file CScalarSolver.inl
 * \brief Main subroutines of CScalarSolver class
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

#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CScalarSolver.hpp"
#include "../../include/variables/CFlowVariable.hpp"

template <class VariableType>
CScalarSolver<VariableType>::CScalarSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver,
                                           bool valConservative, bool valBoundedScalar,
                                           LinearSolverMode linearSolverMode)
    : CSolver(linearSolverMode), conservative(valConservative), boundedScalar(valBoundedScalar),
      primIdx(config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE,
               config->GetNEMOProblem(), geometry->GetnDim(), config->GetnSpecies()) {
  SU2_ZONE_SCOPED

  nDim = geometry->GetnDim();
  nMarker = config->GetnMarkerAll();

  /*--- Store the number of vertices on each marker for deallocation later ---*/
  nVertex.resize(nMarker);
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) nVertex[iMarker] = geometry->nVertex[iMarker];

  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();

#ifdef HAVE_OMP
  /*--- Get the edge coloring, see notes in CEulerSolver's constructor. ---*/
  su2double parallelEff = 1.0;
#ifdef CODI_REVERSE_TYPE
  /*--- For the discrete adjoint, the reducer strategy is costly. Prefer coloring, possibly with reduced edge color
   *    group size. Find the maximum edge color group size that yields an efficient coloring. Also, allow larger numbers
   *    of colors. ---*/
  const bool relax =  config->GetEdgeColoringRelaxDiscAdj();
  const auto& coloring = geometry->GetEdgeColoring(&parallelEff, relax);
#else
  const auto& coloring = geometry->GetEdgeColoring(&parallelEff);
#endif

  reducerStrategy = parallelEff < COLORING_EFF_THRESH;

  if (reducerStrategy && (coloring.GetOuterSize() > 1)) geometry->SetNaturalEdgeColoring();

  if (!coloring.empty()) {
    auto groupSize = static_cast<su2uint>(reducerStrategy ? 1ul : geometry->GetEdgeColorGroupSize());
    auto nColor = coloring.GetOuterSize();
    edgeColoring.reserve(nColor);

    for (auto iColor = 0ul; iColor < nColor; ++iColor)
      edgeColoring.emplace_back(coloring.InnerIdx(iColor), coloring.GetNumNonZeros(iColor), groupSize);
  }

  nPoint = geometry->GetnPoint();
  omp_chunk_size = ComputeStaticChunkSize(nPoint, omp_get_max_threads(), OMP_MAX_SIZE);
#else
  edgeColoring[0] = DummyGridColor<>(geometry->GetnEdge());
#endif

  /*--- Initialize lower and upper limits for solution clipping. Solvers might overwrite these values. ---*/
  for (unsigned int iVar = 0; iVar < MAXNVAR; iVar++) {
    lowerlimit[iVar] = std::numeric_limits<su2double>::lowest();
    upperlimit[iVar] = std::numeric_limits<su2double>::max();
  }

  /*--- Ghost flow states and the per-vertex buffers the boundaries share, sized to the largest
   * marker (see BoundaryFluxResidual) and to the primitive layout of the flow solver. Built here,
   * where only one thread is running: the boundaries are reached inside a parallel region, and
   * allocating there would mean a master region, which a CVariable constructor may not run in
   * (CFlowVariable seeds the BGS solution with an OpenMP work-sharing loop, whose barrier would
   * take an arrival of the team barrier the other threads are waiting on). ---*/
  if (flowSolver != nullptr) {
    unsigned long maxMarkerVertices = 0;
    for (auto iMarker = 0u; iMarker < nMarker; ++iMarker) maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);

    ghostFlowNodes = make_unique<CGhostFlowVariable>(maxMarkerVertices, nDim, flowSolver->GetnVar(),
                                                     flowSolver->GetnPrimVar(), flowSolver->GetnPrimVarGrad(),
                                                     config);
    ghostNormal.resize(maxMarkerVertices, nDim);
    ghostCoord.resize(maxMarkerVertices, nDim);
    ghostSkip.resize(maxMarkerVertices);
  }
}

template <class VariableType>
CScalarSolver<VariableType>::~CScalarSolver() {
  delete nodes;
}

template <class VariableType>
void CScalarSolver<VariableType>::CommonPreprocessing(CGeometry *geometry, const CConfig *config, const bool Output) {
  SU2_ZONE_SCOPED

  /*--- Define booleans that are solver specific through CConfig's GlobalParams which have to be set in CFluidIteration
   * before calling these solver functions. ---*/
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool muscl = config->GetMUSCL();
  const bool limiter = (config->GetKindSlopeLimit() != LIMITER::NONE) &&
                       (config->GetInnerIter() <= config->GetLimiterIter());

  /*--- Clear residual and system matrix, not needed for
   * reducer strategy as we write over the entire matrix. ---*/
  if (!reducerStrategy && !Output) {
    linSysRes.SetValZero();
    if (implicit) {
      jacobian.SetValDiagonalZero();
    } else {
      SU2_OMP_BARRIER
    }
  }

  /*--- Upwind second order reconstruction and gradients ---*/

  if (config->GetReconstructionGradientRequired()) {
    switch(config->GetKindGradientMethodRecon()) {
      case GREEN_GAUSS: SetSolutionGradientGG(geometry, config, -1, true); break;
      case LEAST_SQUARES: SetSolutionGradientLS(geometry, config, -1, true); break;
      case WEIGHTED_LEAST_SQUARES: SetSolutionGradientLS(geometry, config, -1, true); break;
    }
  }

  switch(config->GetKindGradientMethod()) {
    case GREEN_GAUSS: SetSolutionGradientGG(geometry, config, -1); break;
    case WEIGHTED_LEAST_SQUARES: SetSolutionGradientLS(geometry, config, -1); break;
  }

  if (limiter && muscl) SetSolutionLimiter(geometry, config);
}

template <class VariableType>
void CScalarSolver<VariableType>::SumEdgeFluxes(const CGeometry* geometry) {
  SU2_ZONE_SCOPED

  /*--- EdgeFluxes and EdgeFluxesDiff hold the two row contributions of an edge directly,
   * flux_i and flux_j, so each point simply accumulates its own side of every incident edge. ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    linSysRes.SetBlockZero(iPoint);

    for (auto iEdge : geometry->nodes->GetEdges(iPoint)) {
      if (iPoint == geometry->edges->GetNode(iEdge, 0)) {
        linSysRes.AddBlock(iPoint, edgeFluxes.GetBlock(iEdge));
      } else {
        linSysRes.AddBlock(iPoint, edgeFluxesDiff.GetBlock(iEdge));
      }
    }
  }
  END_SU2_OMP_FOR
}

template <class VariableType>
template <class Scheme>
void CScalarSolver<VariableType>::EdgeFluxResidual(const CGeometry* geometry, CSolver** solverContainer,
                                                    const CConfig* config, const ScalarFluxOptions& opt) {
  SU2_ZONE_SCOPED

  using Double = typename Scheme::Double;
  constexpr int nDim = Scheme::N_DIM;

  const Scheme flux(*config);

  /*--- Null for solid heat transfer, which has no flow solver to mirror (see EdgeSide). ---*/
  auto* flowSolver = solverContainer[FLOW_SOL];
  auto* flowNodes = flowSolver ? su2staticcast_p<CFlowVariable*>(flowSolver->GetNodes()) : nullptr;
  const auto* edgeMassFluxes = flowSolver ? flowSolver->GetEdgeMassFluxes() : nullptr;

  const EdgeSide<VariableType> side{*nodes, flowNodes, CMatrixView<const su2double>(geometry->nodes->GetCoord()),
                                    dynamicGrid ? CMatrixView<const su2double>(geometry->nodes->GetGridVel())
                                                 : CMatrixView<const su2double>()};

  const auto updateType = reducerStrategy ? UpdateType::REDUCTION : UpdateType::COLORING;
  auto& target = reducerStrategy ? edgeFluxes : linSysRes;

  /*--- Under the reducer the edges of a thread are not disjoint in their points, so
   * preaccumulation is paused; under coloring they are, and the faster adjoint evaluation
   * mode applies. ---*/
  bool pausePreacc = false;
  if (reducerStrategy) pausePreacc = AD::PausePreaccumulation();
  else AD::StartNoSharedReading();

  for (auto color : edgeColoring) {
    SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
    for (auto k = 0ul; k < color.size; ++k) {
      const unsigned long iEdge = color.indices[k];
      const auto iPoint = geometry->edges->GetNode(iEdge, 0);
      const auto jPoint = geometry->edges->GetNode(iEdge, 1);
      const auto normal = GatherVariables<nDim>(iEdge, geometry->edges->GetNormal());

      const Double massFlux = opt.boundedScalar ? GatherVariables(iEdge, *edgeMassFluxes) : Double(0.0);

      flux.ComputeFlux(opt, iEdge, iPoint, side, jPoint, side, normal, massFlux, updateType, 1.0, target,
                       edgeFluxesDiff, jacobian);

      /*--- Bounded scalar divergence correction, per edge; the ReducerStrategy equivalent runs
       * in a per-point pass below, where the diagonal is not written from the edge loop. ---*/
      if (opt.boundedScalar && !reducerStrategy) {
        linSysRes.AddBlock(iPoint, nodes->GetSolution(iPoint), -massFlux);
        linSysRes.AddBlock(jPoint, nodes->GetSolution(jPoint), massFlux);
        if (opt.implicit) {
          jacobian.AddVal2Diag(iPoint, -massFlux);
          jacobian.AddVal2Diag(jPoint, massFlux);
        }
      }
    }
    END_SU2_OMP_FOR
  }

  AD::ResumePreaccumulation(pausePreacc);
  if (!reducerStrategy) AD::EndNoSharedReading();

  if (reducerStrategy) {
    SumEdgeFluxes(geometry);
    if (opt.implicit) jacobian.SetDiagonalAsColumnSum();

    if (opt.boundedScalar) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
        const auto* valSolution = nodes->GetSolution(iPoint);
        su2double divergence = 0;

        for (auto iEdge : geometry->nodes->GetEdges(iPoint)) {
          const auto sign = (iPoint == geometry->edges->GetNode(iEdge, 0)) ? 1 : -1;
          const su2double edgeMassFlux = sign * (*edgeMassFluxes)[iEdge];
          divergence += edgeMassFlux;
          linSysRes.AddBlock(iPoint, valSolution, -edgeMassFlux);
        }
        if (opt.implicit) jacobian.AddVal2Diag(iPoint, -divergence);
      }
      END_SU2_OMP_FOR
    }
  }
}

template <class VariableType>
template <class Scheme>
void CScalarSolver<VariableType>::BoundaryFluxResidual(const CGeometry* geometry, CSolver** solverContainer,
                                                       const CConfig* config, const ScalarFluxOptions& opt,
                                                       unsigned short marker) {
  using Double = typename Scheme::Double;
  constexpr int nDim = Scheme::N_DIM;

  const Scheme flux(*config);

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

  const EdgeSide<VariableType> sideI{*nodes, flowNodes, CMatrixView<const su2double>(geometry->nodes->GetCoord()),
                                      dynamicGrid ? CMatrixView<const su2double>(geometry->nodes->GetGridVel())
                                                   : CMatrixView<const su2double>()};

  const EdgeSide<VariableType> sideJ{*ghostNodes, ghostFlowNodes.get(), CMatrixView<const su2double>(ghostCoord),
                                      sideI.gridVel};

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (unsigned long iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();
    if (!geometry->nodes->GetDomain(iPoint) || ghostSkip[iVertex]) continue;

    const auto normal = GatherVariables<nDim>(iVertex, ghostNormal);

    Double massFlux = 0.0;
    if (opt.boundedScalar) {
      massFlux = BoundedScalarBCFlux(iPoint, opt.implicit, flowNodes->GetDensity(iPoint),
                                     &ghostFlowNodes->GetPrimitive(iVertex)[primIdx.Velocity()], normal.data());
    }

    const auto res = flux.ComputeFlux(opt, iPoint, sideI, iVertex, sideJ, normal, massFlux);

    /*--- The ghost point has no row, only the contribution to i is assembled. ---*/
    for (auto iVar = 0ul; iVar < res.nVar; ++iVar) linSysRes(iPoint, iVar) += res.fluxI(iVar);
    if (opt.implicit) jacobian.AddBlock2Diag(iPoint, res.jacIi);
  }
  END_SU2_OMP_FOR
}

template <class VariableType>
template <class Scheme, class GhostFunc>
void CScalarSolver<VariableType>::FluidInterfaceFluxResidual(const CGeometry* geometry, CSolver** solverContainer,
                                                             const CConfig* config, const ScalarFluxOptions& optConv,
                                                             const ScalarFluxOptions& optVisc,
                                                             const GhostFunc& fillGhostExtras) {
  constexpr int nDim = Scheme::N_DIM;

  const Scheme flux(*config);

  auto* flowSolver = solverContainer[FLOW_SOL];
  auto* flowNodes = su2staticcast_p<CFlowVariable*>(flowSolver->GetNodes());
  const auto nPrimVar = flowSolver->GetnPrimVar();

  const EdgeSide<VariableType> sideI{*nodes, flowNodes, CMatrixView<const su2double>(geometry->nodes->GetCoord()),
                                      dynamicGrid ? CMatrixView<const su2double>(geometry->nodes->GetGridVel())
                                                   : CMatrixView<const su2double>()};
  const EdgeSide<VariableType> sideJ{*ghostNodes, ghostFlowNodes.get(), CMatrixView<const su2double>(ghostCoord),
                                      sideI.gridVel};

  su2activevector primVarJ(nPrimVar);

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != FLUID_INTERFACE) continue;

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (unsigned long iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      if (!geometry->nodes->GetDomain(iPoint)) continue;

      const auto pointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();
      const auto nDonorVertex = GetnSlidingStates(iMarker, iVertex);

      SetGhostGeometry(geometry, iMarker, iVertex);
      const auto normal = GatherVariables<nDim>(iVertex, ghostNormal);

      /*--- Loop over the donors and accumulate the weighted-average convective residual. ---*/
      for (auto jVertex = 0; jVertex < nDonorVertex; jVertex++) {
        for (auto iVar = 0u; iVar < nPrimVar; iVar++)
          primVarJ[iVar] = flowSolver->GetSlidingState(iMarker, iVertex, iVar, jVertex);

        /*--- Weight computed by the interpolator for this donor vertex. ---*/
        const su2double weight = flowSolver->GetSlidingState(iMarker, iVertex, nPrimVar, jVertex);

        for (auto iVar = 0u; iVar < nVar; iVar++)
          ghostNodes->SetSolution(iVertex, iVar, GetSlidingState(iMarker, iVertex, iVar, jVertex));

        SetGhostPrimitives(iVertex, primVarJ.data());

        su2double massFlux = 0.0;
        if (optConv.boundedScalar) {
          massFlux = BoundedScalarBCFlux(iPoint, optConv.implicit, flowNodes->GetDensity(iPoint),
                                         &primVarJ[primIdx.Velocity()], normal.data());
        }

        const auto res = flux.ComputeFlux(optConv, iPoint, sideI, iVertex, sideJ, normal, massFlux);

        for (auto iVar = 0ul; iVar < res.nVar; ++iVar) linSysRes(iPoint, iVar) += weight * res.fluxI(iVar);
        if (optConv.implicit) jacobian.AddBlock2Diag(iPoint, res.jacIi, weight);
      }

      /*--- Diffusive term, computed once from the ghost state the last donor left behind. ---*/
      SetGhostDiffusionState(geometry, iVertex, iPoint, pointNormal);
      fillGhostExtras(iVertex, iPoint);

      const auto res = flux.ComputeFlux(optVisc, iPoint, sideI, iVertex, sideJ, normal, su2double(0.0));
      for (auto iVar = 0ul; iVar < res.nVar; ++iVar) linSysRes(iPoint, iVar) += res.fluxI(iVar);
      if (optVisc.implicit) jacobian.AddBlock2Diag(iPoint, res.jacIi);
    }
    END_SU2_OMP_FOR
  }
}

template<class VariableType>
void CScalarSolver<VariableType>::BCRiemann(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short valMarker) {
  SU2_ZONE_SCOPED

  string markerTag         = config->GetMarkerAllTagBound(valMarker);

  switch(config->GetKindDataRiemann(markerTag))
  {
  case TOTAL_CONDITIONS_PT: case STATIC_SUPERSONIC_INFLOW_PT: case STATIC_SUPERSONIC_INFLOW_PD: case DENSITY_VELOCITY:
    BCInlet(geometry, solver_container, conv_numerics, visc_numerics, config, valMarker);
    break;
  case STATIC_PRESSURE:
    BCOutlet(geometry, solver_container, conv_numerics, visc_numerics, config, valMarker);
    break;
  }
}

template <class VariableType>
void CScalarSolver<VariableType>::BCPeriodic(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                              CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- Complete residuals for periodic boundary conditions. We loop over
   the periodic BCs in matching pairs so that, in the event that there are
   adjacent periodic markers, the repeated points will have their residuals
   accumulated corectly during the communications. For implicit calculations
   the Jacobians and linear system are also correctly adjusted here. ---*/

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_RESIDUAL);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_RESIDUAL);
  }
}

template <class VariableType>
void CScalarSolver<VariableType>::BCFarField(CGeometry* geometry, CSolver** solverContainer,
                                               CNumerics* convNumerics, CNumerics*, CConfig *config,
                                               unsigned short marker) {
  SU2_ZONE_SCOPED
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Allocate the value at the infinity ---*/

      auto vInfty = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the farfield boundary node ---*/

      auto vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Grid Movement ---*/

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      convNumerics->SetPrimitive(vDomain, vInfty);

      /*--- Set turbulent variable at the wall, and at infinity ---*/

      convNumerics->SetScalarVar(nodes->GetSolution(iPoint), solutionInf);

      /*--- Set Normal (it is necessary to change the sign) ---*/

      su2double normal[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++)
        normal[iDim] = -geometry->vertex[marker][iVertex]->GetNormal(iDim);
      convNumerics->SetNormal(normal);

      if (convNumerics->GetBoundedScalar()) {
        const su2double* velocity = &vInfty[primIdx.Velocity()];
        const su2double density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
        convNumerics->SetMassFlux(BoundedScalarBCFlux(iPoint, implicit, density, velocity, normal));
      }

      /*--- Compute residuals and Jacobians ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Add residuals and Jacobians ---*/

      linSysRes.AddBlock(iPoint, valResidual);
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }
  }
  END_SU2_OMP_FOR
}

template <class VariableType>
void CScalarSolver<VariableType>::SetTimeStep(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                                               unsigned short iMesh, unsigned long iteration) {
  SU2_ZONE_SCOPED

  const auto flowNodes = solver_container[FLOW_SOL]->GetNodes();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    su2double dt = nodes->GetLocalCFL(iPoint) / flowNodes->GetLocalCFL(iPoint) * flowNodes->GetDeltaTime(iPoint);
    nodes->SetDeltaTime(iPoint, dt);
  }
  END_SU2_OMP_FOR
}

template <class VariableType>
void CScalarSolver<VariableType>::PrepareImplicitIteration(CGeometry* geometry, CSolver** solverContainer,
                                                           CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Set shared residual variables to 0 and declare
   *    local ones for current thread to work on. ---*/

  SetResToZero();

  su2double resMax[MAXNVAR] = {0.0}, resRMS[MAXNVAR] = {0.0};
  unsigned long idxMax[MAXNVAR] = {0};

  /*--- Build implicit system ---*/

  SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Modify matrix diagonal to improve diagonal dominance. ---*/
    const su2double dt = nodes->GetDeltaTime(iPoint);

    if (dt != 0.0) {
      su2double vol = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);
      jacobian.AddVal2Diag(iPoint, vol / dt);
    } else {
      jacobian.SetVal2Diag(iPoint, 1.0);
      linSysRes.SetBlockZero(iPoint);
    }

    /*--- Right hand side of the system (-Residual) and initial guess (x = 0) ---*/

    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) = -linSysRes(iPoint, iVar);
      linSysSol(iPoint, iVar) = 0.0;

      /*--- "Add" residual at (iPoint,iVar) to local residual variables. ---*/
      ResidualReductionsPerThread(iPoint, iVar, linSysRes(iPoint, iVar), resRMS, resMax, idxMax);
    }
  }
  END_SU2_OMP_FOR

  /*--- "Add" residuals from all threads to global residual variables. ---*/
  ResidualReductionsFromAllThreads(geometry, config, resRMS, resMax, idxMax);
}

template <class VariableType>
void CScalarSolver<VariableType>::CompleteImplicitIteration(CGeometry* geometry, CSolver** solver_container,
                                                            CConfig* config) {
  SU2_ZONE_SCOPED

  ComputeUnderRelaxationFactor(solver_container, config);

  /*--- Update solution (system written in terms of increments) ---*/

  if (!adjoint) {
    /*--- Update the scalar solution. For transport equations, where Solution is not equivalent with the transported
     * quantity, multiply the respective factor.  ---*/
    if (conservative) {
      const auto flowNodes = solver_container[FLOW_SOL]->GetNodes();

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        /*--- Multiply the Solution var with density to get the conservative transported quantity, if necessary. ---*/
        /* Note that for consistency with residual and jacobian calaulcations, use of current density for conservative variables
        * of the old solution is used. see pull request https://github.com/su2code/SU2/pull/2458*/
        const su2double density = flowNodes->GetDensity(iPoint);

        for (unsigned short iVar = 0; iVar < nVar; iVar++) {
          nodes->AddClippedSolution(iPoint, iVar, nodes->GetUnderRelaxation(iPoint) * linSysSol(iPoint, iVar),
                                    lowerlimit[iVar], upperlimit[iVar], density, density);
        }
      }
      END_SU2_OMP_FOR
    } else {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        for (unsigned short iVar = 0; iVar < nVar; iVar++) {
          nodes->AddClippedSolution(iPoint, iVar, nodes->GetUnderRelaxation(iPoint) * linSysSol(iPoint, iVar),
                                    lowerlimit[iVar], upperlimit[iVar]);
        }
      }
      END_SU2_OMP_FOR
    }
  }

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
  }

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);
}

template <class VariableType>
void CScalarSolver<VariableType>::ImplicitEulerIteration(CGeometry* geometry, CSolver** solver_container,
                                                          CConfig* config) {
  SU2_ZONE_SCOPED

  PrepareImplicitIteration(geometry, solver_container, config);

  /*--- Solve or smooth the linear system. ---*/

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned long iPoint = nPointDomain; iPoint < nPoint; iPoint++) {
    linSysRes.SetBlockZero(iPoint);
    linSysSol.SetBlockZero(iPoint);
  }
  END_SU2_OMP_FOR

  auto iter = system.Solve(jacobian, linSysRes, linSysSol, geometry, config);

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    SetIterLinSolver(iter);
    SetResLinSolver(system.GetResidual());
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  CompleteImplicitIteration(geometry, solver_container, config);
}

template <class VariableType>
void CScalarSolver<VariableType>::ExplicitEulerIteration(CGeometry* geometry, CSolver** solver_container,
                                                          CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Local residual variables for current thread ---*/
  su2double resMax[MAXNVAR] = {0.0}, resRMS[MAXNVAR] = {0.0};
  unsigned long idxMax[MAXNVAR] = {0};

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    const su2double dt = nodes->GetDeltaTime(iPoint);
    const su2double vol = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);

    for (auto iVar = 0u; iVar < nVar; iVar++) {
      /*--- "Add" residual at (iPoint,iVar) to local residual variables. ---*/
      ResidualReductionsPerThread(iPoint, iVar, linSysRes(iPoint, iVar), resRMS, resMax, idxMax);
      /*--- Explicit Euler step: ---*/
      linSysSol(iPoint, iVar) = -dt / vol * linSysRes(iPoint, iVar);
    }
  }
  END_SU2_OMP_FOR

  /*--- "Add" residuals from all threads to global residual variables. ---*/
  ResidualReductionsFromAllThreads(geometry, config, resRMS, resMax, idxMax);

  /*--- Use LinSysSol for solution update. ---*/
  CompleteImplicitIteration(geometry, solver_container, config);
}

template <class VariableType>
void CScalarSolver<VariableType>::SetResidualDualTime(CGeometry* geometry, CSolver** solver_container, CConfig* config,
                                                       unsigned short iRKStep, unsigned short iMesh,
                                                       unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool firstOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  const bool secondOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  const bool valBoundedScalar = boundedScalar;

  /*--- Flow solution, needed to get density. ---*/
  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solver_container[FLOW_SOL]->GetNodes());

  /*--- Store the physical time step ---*/

  const su2double timeStep = config->GetDeltaUnstTimeND();

  /*--- Local variables ---*/

  unsigned short iVar, iMarker, iDim, iNeigh;
  unsigned long iPoint, jPoint, iVertex, iEdge;

  su2double *uTimeNM1 = nullptr, *uTimeN = nullptr, *uTimeNP1 = nullptr;
  /*--- For non-Conservative scalars (e.g. SA), multiply the Primitives with 1.0 instead of Density. ---*/
  su2double densityNM1 = 1.0, densityN = 1.0, densityNP1 = 1.0;
  su2double volumeNM1, volumeNP1;
  const su2double *normal = nullptr, *gridVelI = nullptr, *gridVelJ = nullptr;
  su2double residualGCL;

  /*--- Compute the dual time-stepping source term for static meshes ---*/

  if (!dynamicGrid) {
    /*--- Loop over all nodes (excluding halos) ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      if (conservative) {
        densityNM1 = flowNodes->GetDensityTimeN1(iPoint);
        densityN = flowNodes->GetDensityTimeN(iPoint);
        densityNP1 = flowNodes->GetDensity(iPoint);
      }

      /*--- Retrieve the solution at time levels n-1, n, and n+1. Note that
       we are currently iterating on U^n+1 and that U^n & U^n-1 are fixed,
       previous solutions that are stored in memory. ---*/

      uTimeNM1 = nodes->GetSolutionTimeN1(iPoint);
      uTimeN = nodes->GetSolutionTimeN(iPoint);
      uTimeNP1 = nodes->GetSolution(iPoint);

      /*--- CV volume at time n+1. As we are on a static mesh, the volume
       of the CV will remained fixed for all time steps. ---*/

      volumeNP1 = geometry->nodes->GetVolume(iPoint);

      /*--- Compute the dual time-stepping source term based on the chosen
       time discretization scheme (1st- or 2nd-order).---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        su2double unsteadyTerm = 0.0;
        if (firstOrder)
          unsteadyTerm = (densityNP1 * uTimeNP1[iVar] - densityN * uTimeN[iVar]) * volumeNP1 / timeStep;
        if (secondOrder)
          unsteadyTerm = (3.0 * densityNP1 * uTimeNP1[iVar] - 4.0 * densityN * uTimeN[iVar] +
                                      1.0 * densityNM1 * uTimeNM1[iVar]) *
                                     volumeNP1 / (2.0 * timeStep);

        if (valBoundedScalar) {
          if (firstOrder) unsteadyTerm -= uTimeNP1[iVar] * (densityNP1 - densityN) * volumeNP1 / timeStep;
          if (secondOrder) unsteadyTerm -= uTimeNP1[iVar] * (3.0 * densityNP1 - 4.0 * densityN + 1.0 * densityNM1) * volumeNP1 / (2.0 * timeStep);
        }

        linSysRes(iPoint, iVar) += unsteadyTerm;
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/
      if (implicit) {
        if (firstOrder) jacobian.AddVal2Diag(iPoint, volumeNP1 / timeStep);
        if (secondOrder) jacobian.AddVal2Diag(iPoint, (volumeNP1 * 3.0) / (2.0 * timeStep));
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();

  } else {
    /*--- For unsteady flows on dynamic meshes (rigidly transforming or
     dynamically deforming), the Geometric Conservation Law (GCL) should be
     satisfied in conjunction with the ALE formulation of the governing
     equations. The GCL prevents accuracy issues caused by grid motion, i.e.
     a uniform free-stream should be preserved through a moving grid. First,
     we will loop over the edges and boundaries to compute the GCL component
     of the dual time source term that depends on grid velocities. ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; ++iPoint) {
      gridVelI = geometry->nodes->GetGridVel(iPoint);
      uTimeN = nodes->GetSolutionTimeN(iPoint);

      if (conservative) {
        densityN = flowNodes->GetDensityTimeN(iPoint);
      }

      for (iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {
        iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
        normal = geometry->edges->GetNormal(iEdge);

        jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
        gridVelJ = geometry->nodes->GetGridVel(jPoint);

        /*--- Determine whether to consider the normal outward or inward. ---*/
        su2double dir = (iPoint < jPoint) ? 0.5 : -0.5;

        residualGCL = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) residualGCL += dir * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];

        residualGCL *= densityN;

        for (iVar = 0; iVar < nVar; iVar++) linSysRes(iPoint, iVar) += uTimeN[iVar] * residualGCL;
      }
    }
    END_SU2_OMP_FOR

    /*--- Loop over the boundary edges ---*/

    for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)) {
        SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          /*--- Get the index for node i plus the boundary face normal ---*/

          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          normal = geometry->vertex[iMarker][iVertex]->GetNormal();

          /*--- Grid velocities stored at boundary node i ---*/

          gridVelI = geometry->nodes->GetGridVel(iPoint);

          /*--- Compute the GCL term by dotting the grid velocity with the face
           normal. The normal is negated to match the boundary convention. ---*/

          residualGCL = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) residualGCL -= 0.5 * (gridVelI[iDim] + gridVelI[iDim]) * normal[iDim];

          /*--- Compute the GCL component of the source term for node i ---*/

          uTimeN = nodes->GetSolutionTimeN(iPoint);

          /*--- Multiply by density at node i for the SST model ---*/

          if (conservative) {
            densityN = flowNodes->GetDensityTimeN(iPoint);
          }

          for (iVar = 0; iVar < nVar; iVar++) linSysRes(iPoint, iVar) += densityN * uTimeN[iVar] * residualGCL;
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Loop over all nodes (excluding halos) to compute the remainder
     of the dual time-stepping source term. ---*/

    AD::EndNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      /*--- Retrieve the solution at time levels n-1, n, and n+1. Note that
       we are currently iterating on U^n+1 and that U^n & U^n-1 are fixed,
       previous solutions that are stored in memory. ---*/

      uTimeNM1 = nodes->GetSolutionTimeN1(iPoint);
      uTimeN = nodes->GetSolutionTimeN(iPoint);
      uTimeNP1 = nodes->GetSolution(iPoint);

      /*--- CV volume at time n-1 and n+1. In the case of dynamically deforming
       grids, the volumes will change. On rigidly transforming grids, the
       volumes will remain constant. ---*/

      volumeNM1 = geometry->nodes->GetVolumeNM1(iPoint);
      volumeNP1 = geometry->nodes->GetVolume(iPoint);

      /*--- Compute the dual time-stepping source residual. Due to the
       introduction of the GCL term above, the remainder of the source residual
       due to the time discretization has a new form.---*/

      if (conservative) {
        /*--- Get density at different time levels via virtual methods ---*/
        densityNM1 = flowNodes->GetDensityTimeN1(iPoint);
        densityN = flowNodes->GetDensityTimeN(iPoint);
        densityNP1 = flowNodes->GetDensity(iPoint);
      }

      for (iVar = 0; iVar < nVar; iVar++) {
        su2double unsteadyTerm = 0.0;
        if (firstOrder)
          unsteadyTerm = (densityNP1 * uTimeNP1[iVar] - densityN * uTimeN[iVar]) * (volumeNP1 / timeStep);
        if (secondOrder)
          unsteadyTerm = (densityNP1 * uTimeNP1[iVar] - densityN * uTimeN[iVar]) * (3.0 * volumeNP1 / (2.0 * timeStep)) +
              (densityNM1 * uTimeNM1[iVar] - densityN * uTimeN[iVar]) * (volumeNM1 / (2.0 * timeStep));

        if (valBoundedScalar) {
          if (firstOrder) unsteadyTerm -= uTimeNP1[iVar] * (densityNP1 - densityN) * (volumeNP1 / timeStep);
          if (secondOrder) unsteadyTerm -= uTimeNP1[iVar] * ((densityNP1 - densityN) * (3.0 * volumeNP1 / (2.0 * timeStep)) +
                                                                 (densityNM1 - densityN) * (volumeNM1 / (2.0 * timeStep)));
        }

        linSysRes(iPoint, iVar) += unsteadyTerm;
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/
      if (implicit) {
        su2double diagFactor = 1.0;
        if (conservative) {
          if (valBoundedScalar) {
            if (firstOrder)  diagFactor = densityN;
            if (secondOrder) diagFactor = (4.0 * densityN - densityNM1) / 3.0;
          } else {
            diagFactor = densityNP1;
          }
        }
        if (firstOrder)  jacobian.AddVal2Diag(iPoint, diagFactor * volumeNP1 / timeStep);
        if (secondOrder) jacobian.AddVal2Diag(iPoint, diagFactor * 3.0 * volumeNP1 / (2.0 * timeStep));
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();

  }  // end dynamic grid
}


template <class VariableType>
void CScalarSolver<VariableType>::PushSolutionBackInTime(unsigned long timeIter, bool
                                                         restart,CSolver*** solverContainer,
                                                         CGeometry** geometry, CConfig* config) {
  SU2_ZONE_SCOPED
  const bool dualTime = config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST ||
                         config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND;
  const bool isRestartIter = restart && timeIter == config->GetRestartIter();

  /*--- The value of the solution for the first iteration of the dual time. ---*/

  if (dualTime && (timeIter == 0 || isRestartIter)) {
    /*--- Push back the initial condition to previous solution containers
     for a 1st-order restart or when simply initializing to freestream. ---*/

    nodes->SetSolutionTimeN();
    nodes->SetSolutionTimeN1();

    if (isRestartIter && config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) {
      /*--- Load an additional restart file for a 2nd-order restart ---*/

      LoadRestart(geometry, solverContainer, config, SU2_TYPE::Int(config->GetRestartIter()-1), true);

      /*--- Push back this new solution to time level N. ---*/

      nodes->SetSolutionTimeN();
    }
  }
}
