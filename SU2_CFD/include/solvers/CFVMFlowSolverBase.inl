/*!
 * \file CFVMFlowSolverBase.inl
 * \brief Base class template for all FVM flow solvers.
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

#pragma once

#include "../gradients/computeGradientsGreenGauss.hpp"
#include "../gradients/computeGradientsLeastSquares.hpp"
#include "../limiters/computeLimiters.hpp"
#include "../numerics_simd/CNumericsSIMD.hpp"
#include "../numerics_simd/flow/sides.hpp"
#include "CFVMFlowSolverBase.hpp"

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::AeroCoeffsArray::Allocate(int valSize) {
  size = valSize;
  cd = new su2double[valSize];
  cl = new su2double[valSize];
  csf = new su2double[valSize];
  cEff = new su2double[valSize];
  cFx = new su2double[valSize];
  cFy = new su2double[valSize];
  cFz = new su2double[valSize];
  cMx = new su2double[valSize];
  cMy = new su2double[valSize];
  cMz = new su2double[valSize];
  coPx = new su2double[valSize];
  coPy = new su2double[valSize];
  coPz = new su2double[valSize];
  ct = new su2double[valSize];
  cq = new su2double[valSize];
  cMerit = new su2double[valSize];
  setZero();
}

template <class V, EnumRegime R>
CFVMFlowSolverBase<V, R>::AeroCoeffsArray::~AeroCoeffsArray() {
  delete[] cd;
  delete[] cl;
  delete[] csf;
  delete[] cEff;
  delete[] cFx;
  delete[] cFy;
  delete[] cFz;
  delete[] cMx;
  delete[] cMy;
  delete[] cMz;
  delete[] coPx;
  delete[] coPy;
  delete[] coPz;
  delete[] ct;
  delete[] cq;
  delete[] cMerit;
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::Allocate(const CConfig& config) {
  SU2_ZONE_SCOPED

  /*--- Define some auxiliar vector related with the residual ---*/

  residualRMS.resize(nVar, 0.0);
  residualMax.resize(nVar, 0.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- Define some auxiliar vector related with the undivided lapalacian computation ---*/

  if ((config.GetKindConvNumSchemeFlow() == SPACE_CENTERED && mgLevel == MESH_0) ||
      config.GetKindUpwindFlow() == UPWIND::MSW) {
    iPointUndLapl.resize(nPointDomain);
    jPointUndLapl.resize(nPointDomain);
  }

  /*--- Initialize the solution and right hand side vectors for storing
   the residuals and updating the solution (always needed even for
   explicit schemes). ---*/

  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);

  /*--- LinSysSol will always be init to 0. ---*/
  system.SetxIsZero(true);

  /*--- Store the value of the characteristic primitive variables at the boundaries ---*/

  AllocVectorOfMatrices(nVertex, nPrimVar, characPrimVar);

  /*--- Ghost points of the boundaries, shared by the markers (see BoundaryFluxResidual). ---*/

  const auto maxMarkerVertices = nMarker > 0 ? *max_element(nVertex.begin(), nVertex.end()) : 0ul;
  ghostSkip.resize(maxMarkerVertices);
  ghostPoint.resize(maxMarkerVertices);
  ghostNormal.resize(maxMarkerVertices, nDim);
  ghostCoord.resize(maxMarkerVertices, nDim);

  /*--- Store the value of the Total Pressure at the inlet BC ---*/

  AllocVectorOfVectors(nVertex, inletTtotal);

  /*--- Store the value of the Total Temperature at the inlet BC ---*/

  AllocVectorOfVectors(nVertex, inletPtotal);

  /*--- Store the value of the Flow direction at the inlet BC ---*/

  AllocVectorOfMatrices(nVertex, nDim, inletFlowDir);

  /*--- Force definition and coefficient arrays for all of the markers ---*/

  AllocVectorOfVectors(nVertex, cPressure);
  AllocVectorOfVectors(nVertex, cPressureTarget);

  /*--- Non dimensional aerodynamic coefficients ---*/

  invCoeff.Allocate(nMarker);
  mntCoeff.Allocate(nMarker);
  viscCoeff.Allocate(nMarker);
  surfaceInvCoeff.Allocate(config.GetnMarkerMonitoring());
  surfaceMntCoeff.Allocate(config.GetnMarkerMonitoring());
  surfaceViscCoeff.Allocate(config.GetnMarkerMonitoring());
  surfaceCoeff.Allocate(config.GetnMarkerMonitoring());

  /*--- Heat flux coefficients. ---*/

  hfVisc.resize(nMarker, 0.0);
  maxHFVisc.resize(nMarker, 0.0);

  surfaceHFVisc.resize(config.GetnMarkerMonitoring());
  surfaceMaxHFVisc.resize(config.GetnMarkerMonitoring());

  /*--- Supersonic coefficients ---*/

  cNearFieldOFInv.resize(nMarker, 0.0);

  /*--- Initializate quantities for SlidingMesh Interface ---*/

  slidingState.resize(nMarker);
  slidingStateNodes.resize(nMarker);

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config.GetMarkerAllKindBC(iMarker) == FLUID_INTERFACE) {
      slidingState[iMarker].resize(nVertex[iMarker], nPrimVar + 1) = nullptr;
      slidingStateNodes[iMarker].resize(nVertex[iMarker], 0);
    }
  }

  /*--- Heat flux in all the markers ---*/

  AllocVectorOfVectors(nVertex, heatFlux);
  AllocVectorOfVectors(nVertex, heatFluxTarget);

  /*--- Y plus in all the markers ---*/

  AllocVectorOfVectors(nVertex, yPlus);

  /*--- U Tau in all the markers ---*/

  AllocVectorOfVectors(nVertex, uTau);

  /*--- wall eddy viscosity in all the markers ---*/

  AllocVectorOfVectors(nVertex, eddyViscWall);

  /*--- Skin friction in all the markers ---*/

  AllocVectorOfMatrices(nVertex, nDim, cSkinFriction);

  /*--- Wall Shear Stress in all the markers ---*/

  AllocVectorOfVectors(nVertex, wallShearStress);

  /*--- Store the values of the temperature and the heat flux density at the boundaries,
   used for coupling with a solid donor cell ---*/
  constexpr auto nHeatConjugateVar = 4u;
  AllocVectorOfMatrices(nVertex, nHeatConjugateVar, heatConjugateVar, config.GetTemperatureFreeStreamND());

  if (mgLevel == MESH_0) {
    auto nSolidVertex = nVertex;
    for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
      if (!config.GetSolidWall(iMarker)) nSolidVertex[iMarker] = 0;

    AllocVectorOfMatrices(nSolidVertex, nDim, vertexTraction);

    if (config.GetDiscreteAdjoint()) AllocVectorOfMatrices(nSolidVertex, nDim, vertexTractionAdjoint);
  }

  /*--- Initialize the BGS residuals in FSI problems. ---*/
  if (config.GetMultizoneResidual()) {
    residualBGS.resize(nVar, 1.0);
    residualMaxBGS.resize(nVar, 1.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  }
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::AllocateTerribleLegacyTemporaryVariables() {
  SU2_ZONE_SCOPED

  /*--- Define some auxiliary vectors related to the residual ---*/

  residual = new su2double[nVar]();
  resConv = new su2double[nVar]();
  resVisc = new su2double[nVar]();
  resSour = new su2double[nVar]();

  /*--- Define some auxiliary vectors related to the solution ---*/

  solution = new su2double[nVar]();
  solutionI = new su2double[nVar]();
  solutionJ = new su2double[nVar]();

  /*--- Define some auxiliary vectors related to the geometry ---*/

  auxVector = new su2double[nDim]();
  vectorI = new su2double[nDim]();
  vectorJ = new su2double[nDim]();

  /*--- Jacobian temporaries. ---*/

  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (auto iVar = 0u; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::CommunicateInitialState(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define solver parameters needed for execution of destructor ---*/

  spaceCentered = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  eulerImplicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  leastSquares = (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES);

  /*--- Communicate and store volume and the number of neighbors for
   any dual CVs that lie on on periodic markers. ---*/

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_VOLUME);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_VOLUME);
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_NEIGHBORS);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_NEIGHBORS);
  }
  SetImplicitPeriodic(eulerImplicit);
  SetRotatePeriodic(true);

  /*--- Perform the MPI communication of the solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Store the initial cfl number for all grid points. ---*/

  const auto cfl = config->GetCFL(mgLevel);
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    nodes->SetLocalCFL(iPoint, cfl);
  }
  minCFLLocal = cfl;
  maxCFLLocal = cfl;
  avgCFLLocal = cfl;
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::HybridParallelInitialization(const CConfig& config, CGeometry& geometry) {
  SU2_ZONE_SCOPED

#ifdef HAVE_OMP
  /*--- Get the edge coloring. If the expected parallel efficiency becomes too low setup the
   *    reducer strategy. Where one loop is performed over edges followed by a point loop to
   *    sum the fluxes for each cell and set the diagonal of the system matrix. ---*/

  su2double parallelEff = 1.0;

#ifdef CODI_REVERSE_TYPE
  /*--- For the discrete adjoint, the reducer strategy is costly. Prefer coloring, possibly with reduced edge color
   *    group size. Find the maximum edge color group size that yields an efficient coloring. Also, allow larger numbers
   *    of colors. ---*/
  const bool relax = config.GetEdgeColoringRelaxDiscAdj();
  const auto& coloring = geometry.GetEdgeColoring(&parallelEff, relax);
#else
  const auto& coloring = geometry.GetEdgeColoring(&parallelEff);
#endif

  /*--- The decision to use the strategy is local to each rank. ---*/
  reducerStrategy = parallelEff < COLORING_EFF_THRESH;

  /*--- When using the reducer force a single color to reduce the color loop overhead. ---*/
  if (reducerStrategy && (coloring.GetOuterSize() > 1)) geometry.SetNaturalEdgeColoring();

  if (!coloring.empty()) {
    /*--- If the reducer strategy is used we are not constrained by group
     *    size as we have no other edge loops in the Euler/NS solvers. ---*/
    auto groupSize = static_cast<su2uint>(reducerStrategy ? 1ul : geometry.GetEdgeColorGroupSize());
    auto nColor = coloring.GetOuterSize();
    edgeColoring.reserve(nColor);

    for (auto iColor = 0ul; iColor < nColor; ++iColor)
      edgeColoring.emplace_back(coloring.InnerIdx(iColor), coloring.GetNumNonZeros(iColor), groupSize);
  }

  /*--- If the reducer strategy is not being forced (by EDGE_COLORING_GROUP_SIZE=0) print some messages. ---*/
  if (config.GetEdgeColoringGroupSize() != 1 << 30) {
    su2double minEff = 1.0;
    SU2_MPI::Reduce(&parallelEff, &minEff, 1, MPI_DOUBLE, MPI_MIN, MASTER_NODE, SU2_MPI::GetComm());

    int tmp = reducerStrategy, numRanksUsingReducer = 0;
    SU2_MPI::Reduce(&tmp, &numRanksUsingReducer, 1, MPI_INT, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());

    if (minEff < COLORING_EFF_THRESH) {
      cout << "WARNING: On " << numRanksUsingReducer << " MPI ranks the coloring efficiency was less than "
           << COLORING_EFF_THRESH << " (min value was " << minEff << ").\n"
           << "         Those ranks will now use a fallback strategy, better performance may be possible\n"
           << "         with a different value of config option EDGE_COLORING_GROUP_SIZE (default 512)."
#ifdef HAVE_OPDI
           << "\n         The memory usage of the discrete adjoint solver is higher when using the fallback."
#endif
           << endl;
    } else {
      if (SU2_MPI::GetRank() == MASTER_NODE) {
        cout << "All ranks use edge coloring." << endl;
      }
    }

    const su2double coloredParallelEff = reducerStrategy ? 1.0 : parallelEff;
    su2double minColoredParallelEff = 1.0;
    SU2_MPI::Reduce(&coloredParallelEff, &minColoredParallelEff, 1, MPI_DOUBLE, MPI_MIN, MASTER_NODE,
                    SU2_MPI::GetComm());

    const unsigned long coloredNumColors = reducerStrategy ? 0 : coloring.GetOuterSize();
    unsigned long maxColoredNumColors = 0;
    SU2_MPI::Reduce(&coloredNumColors, &maxColoredNumColors, 1, MPI_UNSIGNED_LONG, MPI_MAX, MASTER_NODE,
                    SU2_MPI::GetComm());

    const unsigned long coloredEdgeColorGroupSize = reducerStrategy ? 1 << 30 : geometry.GetEdgeColorGroupSize();
    unsigned long minColoredEdgeColorGroupSize = 1 << 30;
    SU2_MPI::Reduce(&coloredEdgeColorGroupSize, &minColoredEdgeColorGroupSize, 1, MPI_UNSIGNED_LONG, MPI_MIN,
                    MASTER_NODE, SU2_MPI::GetComm());

    if (SU2_MPI::GetRank() == MASTER_NODE && numRanksUsingReducer != SU2_MPI::GetSize()) {
      cout << "Among the ranks that use edge coloring,\n"
           << "      the minimum efficiency is " << minColoredParallelEff << ",\n"
           << "      the maximum number of colors is " << maxColoredNumColors << ",\n"
           << "      the minimum edge color group size is " << minColoredEdgeColorGroupSize << "." << endl;
    }
  }

  if (reducerStrategy) edgeFluxes.Initialize(geometry.GetnEdge(), geometry.GetnEdge(), nVar, nullptr);

  omp_chunk_size = ComputeStaticChunkSize(nPoint, omp_get_max_threads(), OMP_MAX_SIZE);
#else
  edgeColoring[0] = DummyGridColor<>(geometry.GetnEdge());
#endif
}

template <class V, EnumRegime R>
CFVMFlowSolverBase<V, R>::~CFVMFlowSolverBase() {
  SU2_ZONE_SCOPED

  for (auto& mat : slidingState) {
    for (auto ptr : mat) delete[] ptr;
  }

  delete nodes;
  delete edgeNumerics;
  delete boundaryNumerics;
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetPrimitiveGradientGG(CGeometry* geometry, const CConfig* config, bool reconstruction) {
  SU2_ZONE_SCOPED

  const auto& primitives = nodes->GetPrimitive();
  auto& gradient = reconstruction ? nodes->GetGradientReconstruction() : nodes->GetGradientPrimitive();
  const auto comm = reconstruction ? MpiQuantities::PRIMITIVE_GRAD_REC : MpiQuantities::PRIMITIVE_GRADIENT;
  const auto commPer = reconstruction ? PERIODIC_PRIM_GG_R : PERIODIC_PRIM_GG;

  ComputeGradientsGreenGauss(this, comm, commPer, *geometry, *config, primitives, 0, nPrimVarGrad, primIdx.Velocity(),
                             gradient);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetPrimitiveGradientLS(CGeometry* geometry, const CConfig* config, bool reconstruction) {
  SU2_ZONE_SCOPED

  /*--- Set a flag for unweighted or weighted least-squares. ---*/
  bool weighted;
  PeriodicQuantities commPer;

  if (reconstruction) {
    weighted = (config->GetKindGradientMethodRecon() == WEIGHTED_LEAST_SQUARES);
    commPer = weighted ? PERIODIC_PRIM_LS_R : PERIODIC_PRIM_ULS_R;
  } else {
    weighted = (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES);
    commPer = weighted ? PERIODIC_PRIM_LS : PERIODIC_PRIM_ULS;
  }

  const auto& primitives = nodes->GetPrimitive();
  auto& rmatrix = nodes->GetRmatrix();
  auto& gradient = reconstruction ? nodes->GetGradientReconstruction() : nodes->GetGradientPrimitive();
  const auto comm = reconstruction ? MpiQuantities::PRIMITIVE_GRAD_REC : MpiQuantities::PRIMITIVE_GRADIENT;

  ComputeGradientsLeastSquares(this, comm, commPer, *geometry, *config, weighted, primitives, 0, nPrimVarGrad,
                               primIdx.Velocity(), gradient, rmatrix);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetPrimitiveLimiter(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const auto kindLimiter = config->GetKindSlopeLimitFlow();
  const auto umusclKappa = config->GetMUSCLKappaFlow();
  const auto& primitives = nodes->GetPrimitive();
  const auto& gradient = nodes->GetGradientReconstruction();
  auto& primMin = nodes->GetSolutionMin();
  auto& primMax = nodes->GetSolutionMax();
  auto& limiter = nodes->GetLimiterPrimitive();

  ComputeLimiters(kindLimiter, this, MpiQuantities::PRIMITIVE_LIMITER, PERIODIC_LIM_PRIM_1, PERIODIC_LIM_PRIM_2,
                  *geometry, *config, 0, nPrimVarGrad, umusclKappa, primitives, gradient, primMin, primMax, limiter);
}

template <class V, EnumRegime R>
CNumerics::ResidualType<> CFVMFlowSolverBase<V, R>::ViscousResidualImpl(unsigned long iEdge, CGeometry* geometry,
                                                                        CSolver** solver_container, CNumerics* numerics,
                                                                        CConfig* config) {
  SU2_ZONE_SCOPED

  const bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);
  const bool backscatter = config->GetSBSParam().stochasticBackscatter;
  const bool idealGas = (config->GetKindFluidModel() == STANDARD_AIR) || (config->GetKindFluidModel() == IDEAL_GAS);

  CVariable* turbNodes = nullptr;
  if (tkeNeeded || backscatter) turbNodes = solver_container[TURB_SOL]->GetNodes();

  /*--- Points, coordinates and normal vector in edge ---*/

  auto iPoint = geometry->edges->GetNode(iEdge, 0);
  auto jPoint = geometry->edges->GetNode(iEdge, 1);

  numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(jPoint));

  numerics->SetNormal(geometry->edges->GetNormal(iEdge));

  /*--- Primitive and secondary variables. ---*/

  numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(jPoint));
  if (!idealGas) {
    numerics->SetSecondary(nodes->GetSecondary(iPoint), nodes->GetSecondary(jPoint));
  }
  /*--- Gradients. ---*/

  numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(jPoint));

  /*--- Turbulent kinetic energy. ---*/

  if (tkeNeeded) numerics->SetTurbKineticEnergy(turbNodes->GetSolution(iPoint, 0), turbNodes->GetSolution(jPoint, 0));

  /*--- Stochastic variables from Langevin equations (Stochastic Backscatter Model). ---*/

  if (backscatter) {
    if (config->GetSBSParam().sbsCtau > 0.0) {
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        numerics->SetStochVar(iDim, turbNodes->GetSolution(iPoint, iDim + 1), turbNodes->GetSolution(jPoint, iDim + 1));
    } else {
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        numerics->SetStochVar(iDim, turbNodes->GetLangevinSourceTerms(iPoint, iDim),
                              turbNodes->GetLangevinSourceTerms(jPoint, iDim));
    }
    su2double desLengthI = max(turbNodes->GetDESLengthScale(iPoint), 1e-10);
    su2double desLengthJ = max(turbNodes->GetDESLengthScale(jPoint), 1e-10);
    su2double lesModeI = turbNodes->GetLESMode(iPoint);
    su2double lesModeJ = turbNodes->GetLESMode(jPoint);
    numerics->SetDistance(desLengthI, desLengthJ);
    numerics->SetLESMode(lesModeI, lesModeJ);
  }

  /*--- Wall shear stress values (wall functions) ---*/

  numerics->SetTauWall(nodes->GetTauWall(iPoint), nodes->GetTauWall(jPoint));

  /*--- Compute and update valResidual ---*/

  auto valResidual = numerics->ComputeResidual(config);

  if (reducerStrategy) {
    edgeFluxes.SubtractBlock(iEdge, valResidual);
  } else {
    linSysRes.SubtractBlock(iPoint, valResidual);
    linSysRes.AddBlock(jPoint, valResidual);
  }

  /*--- The Jacobians are applied by the caller, fused with the convective contribution. ---*/
  return valResidual;
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::ComputeVerificationError(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- The errors only need to be computed on the finest grid. ---*/
  if (mgLevel != MESH_0) return;

  /*--- If this is a verification case, we can compute the global
   error metrics by using the difference between the local error
   and the known solution at each DOF. This is then collected into
   RMS (L2) and maximum (Linf) global error norms. From these
   global measures, one can compute the order of accuracy. ---*/

  bool writeHeads =
      ((((config->GetInnerIter() % (config->GetScreenWrtFreq(2) * 40)) == 0) && (config->GetInnerIter() != 0)) ||
       (config->GetInnerIter() == 1));
  if (!writeHeads) return;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Check if there actually is an exact solution for this
          verification case, if computed at all. ---*/
    if (verificationSolution && verificationSolution->ExactSolutionKnown()) {
      /*--- Get the physical time if necessary. ---*/
      su2double time = 0.0;
      if (config->GetTimeMarching() != TimeMarching::STEADY) time = config->GetPhysicalTime();

      /*--- Reset the global error measures to zero. ---*/
      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        verificationSolution->SetErrorRMS(iVar, 0.0);
        verificationSolution->SetErrorMax(iVar, 0.0, 0);
      }

      /*--- Loop over all owned points. ---*/
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        /* Set the pointers to the coordinates and solution of this DOF. */
        const su2double* coor = geometry->nodes->GetCoord(iPoint);
        su2double* solDOF = nodes->GetSolution(iPoint);

        /* Get local error from the verification solution class. */
        vector<su2double> error(nVar, 0.0);
        verificationSolution->GetLocalError(coor, time, solDOF, error.data());

        /* Increment the global error measures */
        for (unsigned short iVar = 0; iVar < nVar; iVar++) {
          verificationSolution->AddErrorRMS(iVar, error[iVar] * error[iVar]);
          verificationSolution->AddErrorMax(iVar, fabs(error[iVar]), geometry->nodes->GetGlobalIndex(iPoint),
                                            geometry->nodes->GetCoord(iPoint));
        }
      }

      /* Finalize the calculation of the global error measures. */
      verificationSolution->SetVerificationError(geometry->GetGlobalNPointDomain(), config);

      /*--- Screen output of the error metrics. This can be improved
       once the new output classes are in place. ---*/

      PrintVerificationError(config);
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::CompleteImplicitIteration(CGeometry* geometry, CSolver**, CConfig* config) {
  SU2_ZONE_SCOPED

  if constexpr (R == EnumRegime::COMPRESSIBLE) ComputeUnderRelaxationFactor(config);

  /*--- Update solution with under-relaxation and communicate it. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      nodes->AddSolution(iPoint, iVar, nodes->GetUnderRelaxation(iPoint) * linSysSol(iPoint, iVar));
    }
  }
  END_SU2_OMP_FOR

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
  }

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- For verification cases, compute the global error metrics. ---*/
  ComputeVerificationError(geometry, config);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::ImplicitEulerIteration(CGeometry* geometry, CSolver**, CConfig* config) {
  SU2_ZONE_SCOPED

  PrepareImplicitIteration(geometry, nullptr, config);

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

  CompleteImplicitIteration(geometry, nullptr, config);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::ComputeVorticityAndStrainMag(const CConfig& config, const CGeometry* geometry,
                                                            unsigned short iMesh) {
  SU2_ZONE_SCOPED

  auto& strainMag = nodes->GetStrainMag();

  OmpMasterAssignBarrier(strainMagMax, 0.0, omegaMax, 0.0);

  su2double strainMax = 0.0, valOmegaMax = 0.0;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    const auto velocityGradient = nodes->GetVelocityGradient(iPoint);
    auto vorticity = nodes->GetVorticity(iPoint);

    /*--- Vorticity ---*/

    vorticity[0] = 0.0;
    vorticity[1] = 0.0;
    vorticity[2] = velocityGradient(1, 0) - velocityGradient(0, 1);

    if (nDim == 3) {
      vorticity[0] = velocityGradient(2, 1) - velocityGradient(1, 2);
      vorticity[1] = -(velocityGradient(2, 0) - velocityGradient(0, 2));
    }

    /*--- Strain Magnitude ---*/

    const su2double vy = nodes->GetVelocity(iPoint, 1);
    const su2double y = geometry->nodes->GetCoord(iPoint, 1);
    AD::StartPreacc();
    AD::SetPreaccIn(velocityGradient, nDim, nDim);
    AD::SetPreaccIn(vy, y);

    strainMag(iPoint) = 0.0;

    /*--- Add diagonal part ---*/

    for (unsigned long iDim = 0; iDim < nDim; iDim++) {
      strainMag(iPoint) += pow(velocityGradient(iDim, iDim), 2);
    }
    if (config.GetAxisymmetric() && y > EPS) {
      strainMag(iPoint) += pow(vy / y, 2);
    }

    /*--- Add off diagonals ---*/

    strainMag(iPoint) += 2.0 * pow(0.5 * (velocityGradient(0, 1) + velocityGradient(1, 0)), 2);

    if (nDim == 3) {
      strainMag(iPoint) += 2.0 * pow(0.5 * (velocityGradient(0, 2) + velocityGradient(2, 0)), 2);
      strainMag(iPoint) += 2.0 * pow(0.5 * (velocityGradient(1, 2) + velocityGradient(2, 1)), 2);
    }

    strainMag(iPoint) = sqrt(2.0 * strainMag(iPoint));
    AD::SetPreaccOut(strainMag(iPoint));
    AD::EndPreacc();

    /*--- The derivative with respect to strainMax and valOmegaMax is not required. ---*/
    bool wa = AD::PauseRecording();
    strainMax = max(strainMax, strainMag(iPoint));
    valOmegaMax = max(valOmegaMax, GeometryToolbox::Norm(3, vorticity));
    AD::ResumeRecording(wa);
  }
  END_SU2_OMP_FOR

  if ((iMesh == MESH_0) && (config.GetCommLevel() == COMM_FULL)) {
    AtomicMax(strainMax, strainMagMax);
    AtomicMax(valOmegaMax, omegaMax);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      su2double myOmegaMax = omegaMax;
      su2double myStrainMagMax = strainMagMax;

      SU2_MPI::Allreduce(&myStrainMagMax, &strainMagMax, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&myOmegaMax, &omegaMax, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetInletAtVertex(const su2double* valInlet, unsigned short iMarker,
                                                unsigned long iVertex) {
  SU2_ZONE_SCOPED

  /*--- Alias positions within inlet file for readability ---*/

  unsigned short tPosition = nDim;
  unsigned short pPosition = nDim + 1;
  unsigned short flowDirPosition = nDim + 2;

  /*--- Note that it is not necessary anymore to use normalized normals for the inlet velocity ---*/

  /*--- Store the values in our inlet data structures. ---*/

  inletTtotal[iMarker][iVertex] = valInlet[tPosition];
  inletPtotal[iMarker][iVertex] = valInlet[pPosition];
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    inletFlowDir[iMarker][iVertex][iDim] = valInlet[flowDirPosition + iDim];
  }
}

template <class V, EnumRegime R>
su2double CFVMFlowSolverBase<V, R>::GetInletAtVertex(unsigned short iMarker, unsigned long iVertex,
                                                     const CGeometry* geometry, su2double* valInlet) const {
  SU2_ZONE_SCOPED

  const auto tPosition = nDim;
  const auto pPosition = nDim + 1;
  const auto flowDirPosition = nDim + 2;
  valInlet[tPosition] = inletTtotal[iMarker][iVertex];
  valInlet[pPosition] = inletPtotal[iMarker][iVertex];
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    valInlet[flowDirPosition + iDim] = inletFlowDir[iMarker][iVertex][iDim];
  }

  /*--- Compute boundary face area for this vertex. ---*/

  su2double normal[MAXNDIM] = {0.0};
  geometry->vertex[iMarker][iVertex]->GetNormal(normal);
  return GeometryToolbox::Norm(nDim, normal);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetUniformInlet(const CConfig* config, unsigned short iMarker) {
  SU2_ZONE_SCOPED

  if (config->GetMarkerAllKindBC(iMarker) == INLET_FLOW) {
    const string markerTag = config->GetMarkerAllTagBound(iMarker);
    const su2double pTotal = config->GetInletPtotal(markerTag);
    const su2double tTotal = config->GetInletTtotal(markerTag);
    const su2double* flowDir = config->GetInletFlowDir(markerTag);

    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      inletTtotal[iMarker][iVertex] = tTotal;
      inletPtotal[iMarker][iVertex] = pTotal;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) inletFlowDir[iMarker][iVertex][iDim] = flowDir[iDim];
    }
  } else if (config->GetMarkerAllKindBC(iMarker) == SUPERSONIC_INLET) {
    const string markerTag = config->GetMarkerAllTagBound(iMarker);
    const su2double p = config->GetInletPressure(markerTag);
    const su2double t = config->GetInletTemperature(markerTag);
    const su2double* vel = config->GetInletVelocity(markerTag);

    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      inletTtotal[iMarker][iVertex] = t;
      inletPtotal[iMarker][iVertex] = p;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) inletFlowDir[iMarker][iVertex][iDim] = vel[iDim];
    }
  } else {
    /*--- For now, non-inlets just get set to zero. In the future, we
     can do more customization for other boundary types here. ---*/
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      inletTtotal[iMarker][iVertex] = 0.0;
      inletPtotal[iMarker][iVertex] = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) inletFlowDir[iMarker][iVertex][iDim] = 0.0;
    }
  }
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::UpdateCustomBoundaryConditions(CGeometry** geometry_container,
                                                              CSolver*** solver_container, CConfig* config) {
  SU2_ZONE_SCOPED

  struct {
    const CSolver* fineSolver{nullptr};
    CSolver* coarseSolver{nullptr};
    unsigned short marker{0};
    unsigned short var{0};

    su2double Get(unsigned long vertex) const {
      if (var == 0) {
        return fineSolver->GetInletTtotal(marker, vertex);
      } else if (var == 1) {
        return fineSolver->GetInletPtotal(marker, vertex);
      }
      return fineSolver->GetInletFlowDir(marker, vertex, var - 2);
    }

    void Set(unsigned long vertex, const su2double& val) const {
      if (var == 0) {
        coarseSolver->SetInletTtotal(marker, vertex, val);
      } else if (var == 1) {
        coarseSolver->SetInletPtotal(marker, vertex, val);
      }
      coarseSolver->SetInletFlowDir(marker, vertex, var - 2, val);
    }
  } inletValues;

  for (auto mgCoarse = 1u; mgCoarse <= config->GetnMGLevels(); ++mgCoarse) {
    const auto mgFine = mgCoarse - 1;
    inletValues.fineSolver = solver_container[mgFine][FLOW_SOL];
    inletValues.coarseSolver = solver_container[mgCoarse][FLOW_SOL];

    for (auto marker = 0u; marker < config->GetnMarkerAll(); ++marker) {
      if (config->GetMarkerAllKindBC(marker) != INLET_FLOW) continue;
      inletValues.marker = marker;
      for (inletValues.var = 0; inletValues.var < 2 + nDim; ++inletValues.var) {
        geometry_container[mgCoarse]->SetMultiGridMarkerQuantity(geometry_container[mgFine], marker, inletValues);
      }
    }
  }
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::LoadRestartImpl(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter,
                                               bool update_geo, su2double* SolutionRestart,
                                               unsigned short nVar_Restart) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/

  string restartFilename = config->GetSolutionFileName();
  const bool staticFsi = ((config->GetTimeMarching() == TimeMarching::STEADY) && config->GetFSISimulation());

  /*--- To make this routine safe to call in parallel most of it can only be executed by one thread. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    if (nVar_Restart == 0) nVar_Restart = nVar;

    /*--- Skip coordinates ---*/

    unsigned short skipVars = nDim;

    /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/
    if (config->GetReadBinaryRestart()) {
      restartFilename = config->GetFilename(restartFilename, ".dat", iter);
      ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
    } else {
      restartFilename = config->GetFilename(restartFilename, ".csv", iter);
      ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
    }

    bool steadyRestart = config->GetSteadyRestart();
    if (update_geo && dynamicGrid) {
      auto notFound = fields.end();
      if (find(fields.begin(), notFound, string("\"Grid_Velocity_x\"")) == notFound) {
        if (rank == MASTER_NODE)
          cout << "\nWARNING: The restart file does not contain grid velocities, these will be set to zero.\n" << endl;
        steadyRestart = true;
      }
    }

    /*--- Load data from the restart into correct containers. ---*/

    unsigned long counter = 0;
    for (auto iPointGlobal = 0ul; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
      /*--- Retrieve local index. If this node from the restart file lives
      on the current processor, we will load and instantiate the vars. ---*/

      const auto iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

      if (iPointLocal > -1) {
        /*--- We need to store this point's data, so jump to the correct
        offset in the buffer of data from the restart file and load it. ---*/

        auto index = counter * restartVars[1] + skipVars;

        if (SolutionRestart == nullptr) {
          for (auto iVar = 0u; iVar < nVar_Restart; iVar++)
            nodes->SetSolution(iPointLocal, iVar, restartData[index + iVar]);
        } else {
          /*--- Used as buffer, allows defaults for nVar > nVar_Restart. ---*/
          for (auto iVar = 0u; iVar < nVar_Restart; iVar++) SolutionRestart[iVar] = restartData[index + iVar];
          nodes->SetSolution(iPointLocal, SolutionRestart);
        }

        /*--- For dynamic meshes, read in and store the
        grid coordinates and grid velocities for each node. ---*/

        if (dynamicGrid && update_geo) {
          /*--- Read in the next 2 or 3 variables which are the grid velocities ---*/
          /*--- If we are restarting the solution from a previously computed static calculation (no grid movement) ---*/
          /*--- the grid velocities are set to 0. This is useful for FSI computations ---*/

          /*--- Rewind the index to retrieve the Coords. ---*/
          index = counter * restartVars[1];
          const auto* coord = &restartData[index];

          su2double gridVel[MAXNDIM] = {0.0};
          if (!steadyRestart) {
            /*--- Move the index forward to get the grid velocities. ---*/
            index += skipVars + nVar_Restart + config->GetnTurbVar();
            for (auto iDim = 0u; iDim < nDim; iDim++) {
              gridVel[iDim] = restartData[index + iDim];
            }
          }

          for (auto iDim = 0u; iDim < nDim; iDim++) {
            geometry[MESH_0]->nodes->SetCoord(iPointLocal, iDim, coord[iDim]);
            geometry[MESH_0]->nodes->SetGridVel(iPointLocal, iDim, gridVel[iDim]);
          }
        }

        /*--- For static FSI problems, grid_movement is 0 but we need to read in and store the
        grid coordinates for each node (but not the grid velocities, as there are none). ---*/

        if (staticFsi && update_geo) {
          /*--- Rewind the index to retrieve the Coords. ---*/
          index = counter * restartVars[1];
          const auto* coord = &restartData[index];

          for (auto iDim = 0u; iDim < nDim; iDim++) {
            geometry[MESH_0]->nodes->SetCoord(iPointLocal, iDim, coord[iDim]);
          }
        }

        /*--- Increment the overall counter for how many points have been loaded. ---*/
        counter++;
      }
    }

    /*--- Detect a wrong solution file ---*/

    if (counter != nPointDomain) {
      SU2_MPI::Error(string("The solution file ") + restartFilename + string(" does not match with the mesh file.\n") +
                         string("This can be caused by empty lines at the end of the file."),
                     CURRENT_FUNCTION);
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Update the geometry for flows on deforming meshes. ---*/

  if ((dynamicGrid || staticFsi) && update_geo) {
    CGeometry::UpdateGeometry(geometry, config);

    if (dynamicGrid) {
      for (auto iMesh = 0u; iMesh <= config->GetnMGLevels(); iMesh++) {
        /*--- Compute the grid velocities on the coarser levels. ---*/
        if (iMesh)
          geometry[iMesh]->SetRestrictedGridVelocity(geometry[iMesh - 1]);
        else {
          geometry[MESH_0]->InitiateComms(geometry[MESH_0], config, MpiQuantities::GRID_VELOCITY);
          geometry[MESH_0]->CompleteComms(geometry[MESH_0], config, MpiQuantities::GRID_VELOCITY);
        }
      }
    }
  }

  /*--- Communicate the loaded solution on the fine grid before we transfer
   it down to the coarse levels. We also call the preprocessing routine
   on the fine level in order to have all necessary quantities updated,
   especially if this is a turbulent simulation (eddy viscosity). ---*/

  solver[MESH_0][FLOW_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][FLOW_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  /*--- For turbulent/species simulations the flow preprocessing is done by the turbulence/species solver
   *    after it loads its variables (they are needed to compute flow primitives). In case turbulence and species, the
   *    species solver does all the Pre-/Postprocessing. ---*/
  if (config->GetKindTurbModel() == TurbModel::NONE && config->GetKindSpeciesModel() == SpeciesModel::NONE) {
    solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                            RUNTIME_FLOW_SYS, true);
  }

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][FLOW_SOL]->GetNodes()->GetSolution(), *geometry[iMesh],
                         solver[iMesh][FLOW_SOL]->GetNodes()->GetSolution());
    solver[iMesh][FLOW_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][FLOW_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

    if (config->GetKindTurbModel() == TurbModel::NONE && config->GetKindSpeciesModel() == SpeciesModel::NONE) {
      solver[iMesh][FLOW_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER,
                                             RUNTIME_FLOW_SYS, true);
    }
  }

  /*--- Update the old geometry (coordinates n and n-1) in dual time-stepping strategy. ---*/
  const bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                         (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));
  if (dualTime && config->GetGridMovement() && !config->GetDeformMesh() &&
      (config->GetKindGridMovement() != RIGID_MOTION)) {
    RestartOldGeometry(geometry[MESH_0], config);
  }

  /*--- Go back to single threaded execution. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Delete the class memory that is used to load the restart. ---*/

    restartVars = decltype(restartVars){};
    restartData = decltype(restartData){};
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter,
                                           bool update_geo) {
  SU2_ZONE_SCOPED
  LoadRestartImpl(geometry, solver, config, iter, update_geo);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetInitialCondition(CGeometry** geometry, CSolver*** solver_container, CConfig* config,
                                                   unsigned long timeIter) {
  SU2_ZONE_SCOPED

  const bool restart = (config->GetRestart() || config->GetRestartFlow());
  const bool rans = (config->GetKindTurbModel() != TurbModel::NONE);
  const bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                         (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    unsigned long iPoint;
    unsigned short iMesh;

    /*--- Check if a verification solution is to be computed. ---*/
    if ((verificationSolution) && (timeIter == 0) && !restart) {
      /*--- Loop over the multigrid levels. ---*/
      for (iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
        /*--- Loop over all grid points. ---*/
        SU2_OMP_FOR_STAT(omp_chunk_size)
        for (iPoint = 0; iPoint < geometry[iMesh]->GetnPoint(); iPoint++) {
          /* Set the pointers to the coordinates and solution of this DOF. */
          const su2double* coor = geometry[iMesh]->nodes->GetCoord(iPoint);
          su2double* solDOF = solver_container[iMesh][FLOW_SOL]->GetNodes()->GetSolution(iPoint);

          /* Set the solution in this DOF to the initial condition provided by
             the verification solution class. This can be the exact solution,
             but this is not necessary. */
          verificationSolution->GetInitialCondition(coor, solDOF);
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- The value of the solution for the first iteration of the dual time ---*/

    if (dualTime && timeIter == config->GetRestartIter()) {
      PushSolutionBackInTime(timeIter, restart, rans, solver_container, geometry, config);
    }
  }
  END_SU2_OMP_PARALLEL
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::PushSolutionBackInTime(unsigned long TimeIter, bool restart, bool rans,
                                                      CSolver*** solver_container, CGeometry** geometry,
                                                      CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Push back the initial condition to previous solution containers
   for a 1st-order restart or when simply initializing to freestream. ---*/

  for (unsigned short iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
    solver_container[iMesh][FLOW_SOL]->GetNodes()->SetSolutionTimeN();
    solver_container[iMesh][FLOW_SOL]->GetNodes()->SetSolutionTimeN1();
    if (rans) {
      solver_container[iMesh][TURB_SOL]->GetNodes()->SetSolutionTimeN();
      solver_container[iMesh][TURB_SOL]->GetNodes()->SetSolutionTimeN1();
    }

    if (dynamicGrid) {
      geometry[iMesh]->nodes->SetVolumeN();
      geometry[iMesh]->nodes->SetVolumeNM1();
    }

    if (config->GetGridMovement()) {
      geometry[iMesh]->nodes->SetCoordN();
      geometry[iMesh]->nodes->SetCoordN1();
    }
  }

  if (restart && (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) {
    /*--- Load an additional restart file for a 2nd-order restart. ---*/

    solver_container[MESH_0][FLOW_SOL]->LoadRestart(geometry, solver_container, config, TimeIter - 1, true);

    /*--- Load an additional restart file for the turbulence model. ---*/
    if (rans) solver_container[MESH_0][TURB_SOL]->LoadRestart(geometry, solver_container, config, TimeIter - 1, false);

    /*--- Push back this new solution to time level N. ---*/

    for (unsigned short iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
      solver_container[iMesh][FLOW_SOL]->GetNodes()->SetSolutionTimeN();
      if (rans) solver_container[iMesh][TURB_SOL]->GetNodes()->SetSolutionTimeN();

      geometry[iMesh]->nodes->SetVolumeN();
      if (config->GetGridMovement()) geometry[iMesh]->nodes->SetCoordN();
    }
  }
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::BCSymPlane(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                                   unsigned short valMarker) {
  SU2_ZONE_SCOPED

  CNumerics* conv_numerics = numericsContainer.Get(CONV_BOUND_TERM);

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool idealGas = (config->GetKindFluidModel() == STANDARD_AIR) || (config->GetKindFluidModel() == IDEAL_GAS);
  const auto iVel = primIdx.Velocity();

  /*--- Blazek chapter 8.:
   * The components of the momentum residual normal to the symmetry plane are zeroed out.
   * The gradients have already been corrected acording to Eq. (8.40).
   * Contrary to Blazek we keep some scalar fluxes computed on the boundary to improve stability (see below). ---*/

  /*--- Loop over all the vertices on this boundary marker. ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[valMarker]; iVertex++) {
    const auto iPoint = geometry->vertex[valMarker][iVertex]->GetNode();

    /*--- Halo points do not need to be considered. ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Get the normal of the current symmetry. This may be the original normal of the vertex
     * or a modified normal if there are intersecting symmetries. ---*/

    su2double normal[MAXNDIM] = {}, unitNormal[MAXNDIM] = {};
    geometry->vertex[valMarker][iVertex]->GetNormal(normal);
    const auto it = geometry->symmetryNormals[valMarker].find(iVertex);

    if (it != geometry->symmetryNormals[valMarker].end()) {
      for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = it->second[iDim];
    } else {
      const su2double area = GeometryToolbox::Norm(nDim, normal);
      for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;
    }

    /*--- Energy terms due to grid movement (aka work of pressure forces). ---*/
    if (dynamicGrid) {
      su2double* vReflected = GetCharacPrimVar(valMarker, iVertex);

      for (auto iVar = 0u; iVar < nPrimVar; iVar++) vReflected[iVar] = nodes->GetPrimitive(iPoint, iVar);

      su2double projVelocityI = nodes->GetProjVel(iPoint, unitNormal);
      /*--- Adjustment to v.n due to grid movement. ---*/
      projVelocityI -= GeometryToolbox::DotProduct(nDim, geometry->nodes->GetGridVel(iPoint), unitNormal);

      for (auto iDim = 0u; iDim < nDim; iDim++)
        vReflected[iDim + iVel] = nodes->GetVelocity(iPoint, iDim) - projVelocityI * unitNormal[iDim];

      /*--- Flux between the interior and the reflected state, from the flux kernel or from CNumerics. ---*/
      su2double flux[MAXNVAR] = {}, fluxJac[MAXNVAR * MAXNVAR] = {};

      if (!BoundaryKernelFlux(geometry, config, valMarker, iVertex, true, false, flux, fluxJac)) {
        conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

        /*--- Normal vector for this vertex (negate for outward convention). ---*/
        for (auto iDim = 0u; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
        conv_numerics->SetNormal(normal);

        /*--- Set Primitive and Secondary for numerics class. ---*/
        conv_numerics->SetPrimitive(nodes->GetPrimitive(iPoint), vReflected);
        if (!idealGas) {
          conv_numerics->SetSecondary(nodes->GetSecondary(iPoint), nodes->GetSecondary(iPoint));
        }

        /*--- Compute the residual using an upwind scheme. ---*/
        auto valResidual = conv_numerics->ComputeResidual(config);
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          flux[iVar] = valResidual.residual[iVar];
          if (!implicit) continue;
          for (auto jVar = 0u; jVar < nVar; jVar++) fluxJac[iVar * nVar + jVar] = valResidual.jacobianI[iVar][jVar];
        }
      }

      /*--- Use just the energy fluxes to update the valResidual, adding the others would
       * increase numerical diffusion which we wish to avoid if possible. ---*/
      for (auto iVar = iVel + nDim; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) += flux[iVar];
      }
      if (implicit) {
        auto* block = jacobian.GetBlock(iPoint, iPoint);
        /*--- But in the Jacobian we also include the mass flux, this allows some cases with
         * motion to use larger CFL, for example pywrapper_translating_naca0012. ---*/
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          if (iVar < iVel || iVar >= iVel + nDim) {
            for (auto jVar = 0u; jVar < nVar; jVar++) {
              block[iVar * nVar + jVar] += SU2_TYPE::GetValue(fluxJac[iVar * nVar + jVar]);
            }
          }
        }
      }
    }

    /*--- Explicitly set the velocity components normal to the symmetry plane to zero.
     * This is necessary because the modification of the residual leaves the problem
     * underconstrained (the normal residual is zero regardless of the normal velocity). ---*/

    su2double* solutionOld = nodes->GetSolutionOld(iPoint);

    su2double gridVel[MAXNDIM] = {};
    if (dynamicGrid) {
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        gridVel[iDim] = geometry->nodes->GetGridVel(iPoint)[iDim];
      }
      if (FlowRegime == EnumRegime::COMPRESSIBLE) {
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          /*--- Multiply by density since we are correcting conservative variables. ---*/
          gridVel[iDim] *= nodes->GetDensity(iPoint);
        }
      }
    }
    su2double vp = 0.0;
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      vp += (solutionOld[iVel + iDim] - gridVel[iDim]) * unitNormal[iDim];
    }
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      solutionOld[iVel + iDim] -= vp * unitNormal[iDim];
    }

    /*--- Keep only the tangential part of the momentum residuals. ---*/
    su2double normalRes = 0.0;
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      normalRes += linSysRes(iPoint, iVel + iDim) * unitNormal[iDim];
    }
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      linSysRes(iPoint, iVel + iDim) -= normalRes * unitNormal[iDim];
    }

    /*--- Jacobian contribution for implicit integration. ---*/
    if (implicit) {
      /*--- Modify the Jacobians according to the modification of the residual
       * J_new = (I - n * n^T) * J where n = {0, nx, ny, nz, 0, ...} ---*/
      su2double mat[MAXNVAR * MAXNVAR] = {};

      for (auto iVar = 0u; iVar < nVar; iVar++) mat[iVar * nVar + iVar] = 1;
      for (auto iDim = 0u; iDim < nDim; iDim++)
        for (auto jDim = 0u; jDim < nDim; jDim++)
          mat[(iDim + iVel) * nVar + jDim + iVel] -= unitNormal[iDim] * unitNormal[jDim];

      auto modifyJacobian = [&](const unsigned long jPoint) {
        su2double jac[MAXNVAR * MAXNVAR], newJac[MAXNVAR * MAXNVAR];
        const auto view = jacobian.GetBlockView(iPoint, jPoint);
        if (!view) return;
        for (auto iVar = 0u; iVar < nVar; iVar++)
          for (auto jVar = 0u; jVar < nVar; jVar++) jac[iVar * nVar + jVar] = view(iVar, jVar);

        CBlasStructure().Gemm(nVar, nVar, nVar, mat, jac, newJac, config);

        jacobian.SetBlock(iPoint, jPoint, newJac);
      };
      modifyJacobian(iPoint);
      for (size_t iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); ++iNeigh) {
        modifyJacobian(geometry->nodes->GetPoint(iPoint, iNeigh));
      }
    }

    /*--- Correction for multigrid. ---*/
    normalRes = 0.0;
    su2double* resTruncError = nodes->GetResTruncError(iPoint);
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      normalRes += resTruncError[iVel + iDim] * unitNormal[iDim];
    }
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      resTruncError[iVel + iDim] -= normalRes * unitNormal[iDim];
    }
  }
  END_SU2_OMP_FOR
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::BCPeriodic(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Complete residuals for periodic boundary conditions. We loop over
   the periodic BCs in matching pairs so that, in the event that there are
   adjacent periodic markers, the repeated points will have their residuals
   accumulated correctly during the communications. For implicit calculations,
   the Jacobians and linear system are also correctly adjusted here. ---*/

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_RESIDUAL);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_RESIDUAL);
  }
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::BCFluidInterface(CGeometry* geometry, CSolver** solver_container,
                                                         CConfig* config) {
  SU2_ZONE_SCOPED

  CNumerics* conv_numerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* visc_numerics = numericsContainer.Get(VISC_BOUND_TERM);

  const bool idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;

  unsigned long iVertex, jVertex, iPoint, pointNormal = 0;
  unsigned short iDim, iVar, jVar, iMarker, nDonorVertex;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool viscous = config->GetViscous();

  su2double normal[MAXNDIM] = {0.0};
  su2double primVarI[MAXNVAR] = {0.0};
  su2double primVarJ[MAXNVAR] = {0.0};
  su2double secondaryJ[MAXNVAR] = {0.0};
  su2double valResidual[MAXNVAR] = {0.0};
  su2double** valJacobianI = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) valJacobianI[iVar] = new su2double[nVar];

  su2double weight;
  su2double pStatic, rhoStatic;

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == FLUID_INTERFACE && HasBoundaryKernel()) {
      /*--- Weighted average of the (convective and viscous) fluxes between the interior and each donor state. ---*/
      SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
      for (auto kVertex = 0ul; kVertex < geometry->nVertex[iMarker]; kVertex++) {
        const auto kPoint = geometry->vertex[iMarker][kVertex]->GetNode();
        if (!geometry->nodes->GetDomain(kPoint)) continue;

        su2double* ghost = GetCharacPrimVar(iMarker, kVertex);
        su2double fluxSum[MAXNVAR] = {}, jacSum[MAXNVAR * MAXNVAR] = {};
        su2double flux[MAXNVAR] = {}, fluxJac[MAXNVAR * MAXNVAR] = {};

        for (auto kDonor = 0; kDonor < GetnSlidingStates(iMarker, kVertex); kDonor++) {
          for (auto kVar = 0u; kVar < nPrimVar; kVar++) ghost[kVar] = GetSlidingState(iMarker, kVertex, kVar, kDonor);
          const su2double donorWeight = GetSlidingState(iMarker, kVertex, nPrimVar, kDonor);

          BoundaryKernelFlux(geometry, config, iMarker, kVertex, true, viscous, flux, fluxJac);

          for (auto kVar = 0u; kVar < nVar; kVar++) fluxSum[kVar] += donorWeight * flux[kVar];
          if (implicit) {
            for (auto k = 0u; k < nVar * nVar; k++) jacSum[k] += donorWeight * fluxJac[k];
          }
        }
        linSysRes.AddBlock(kPoint, fluxSum);
        if (implicit) {
          su2double* rows[MAXNVAR];
          for (auto kVar = 0u; kVar < nVar; kVar++) rows[kVar] = &jacSum[kVar * nVar];
          jacobian.AddBlock2Diag(kPoint, rows);
        }
      }
      END_SU2_OMP_FOR
    } else if (config->GetMarkerAllKindBC(iMarker) == FLUID_INTERFACE) {
      SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          nDonorVertex = GetnSlidingStates(iMarker, iVertex);

          /*--- Initialize valResidual, this will serve to accumulate the average ---*/

          for (iVar = 0; iVar < nVar; iVar++) {
            valResidual[iVar] = 0.0;
            for (jVar = 0; jVar < nVar; jVar++) valJacobianI[iVar][jVar] = 0.0;
          }

          /*--- Loop over the nDonorVertexes and compute the averaged flux ---*/

          for (jVertex = 0; jVertex < nDonorVertex; jVertex++) {
            pointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

            for (iVar = 0; iVar < nPrimVar; iVar++) {
              primVarI[iVar] = nodes->GetPrimitive(iPoint, iVar);
              primVarJ[iVar] = GetSlidingState(iMarker, iVertex, iVar, jVertex);
            }

            /*--- Get the weight computed in the interpolator class for the j-th donor vertex ---*/

            weight = GetSlidingState(iMarker, iVertex, nPrimVar, jVertex);

            /*--- Set primitive variables ---*/

            conv_numerics->SetPrimitive(primVarI, primVarJ);

            if (FlowRegime == EnumRegime::COMPRESSIBLE && !idealGas) {
              pStatic = primVarJ[nDim + 1];
              rhoStatic = primVarJ[nDim + 2];
              GetFluidModel()->SetTDStatePrho(pStatic, rhoStatic);

              secondaryJ[0] = GetFluidModel()->GetdPdrhoE();
              secondaryJ[1] = GetFluidModel()->GetdPdeRho();

              conv_numerics->SetSecondary(nodes->GetSecondary(iPoint), secondaryJ);
            }

            /*--- Set the normal vector ---*/

            geometry->vertex[iMarker][iVertex]->GetNormal(normal);
            for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

            conv_numerics->SetNormal(normal);

            if (dynamicGrid)
              conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

            /*--- Compute the convective residual using an upwind scheme ---*/

            auto valResidual2 = conv_numerics->ComputeResidual(config);

            /*--- Accumulate the residuals to compute the average ---*/

            for (iVar = 0; iVar < nVar; iVar++) {
              valResidual[iVar] += weight * valResidual2[iVar];
              for (jVar = 0; jVar < nVar; jVar++)
                valJacobianI[iVar][jVar] += weight * valResidual2.jacobianI[iVar][jVar];
            }
          }

          /*--- Add Residuals and Jacobians ---*/

          linSysRes.AddBlock(iPoint, valResidual);

          if (implicit) jacobian.AddBlock2Diag(iPoint, valJacobianI);

          if (viscous) {
            /*--- Initialize valResidual, this will serve to accumulate the average ---*/

            for (iVar = 0; iVar < nVar; iVar++) {
              valResidual[iVar] = 0.0;
              for (jVar = 0; jVar < nVar; jVar++) valJacobianI[iVar][jVar] = 0.0;
            }

            /*--- Loop over the nDonorVertexes and compute the averaged flux ---*/

            for (jVertex = 0; jVertex < nDonorVertex; jVertex++) {
              primVarJ[nDim + 5] = GetSlidingState(iMarker, iVertex, nDim + 5, jVertex);
              primVarJ[nDim + 6] = GetSlidingState(iMarker, iVertex, nDim + 6, jVertex);

              /*--- Get the weight computed in the interpolator class for the j-th donor vertex ---*/

              weight = GetSlidingState(iMarker, iVertex, nPrimVar, jVertex);

              /*--- Set the normal vector and the coordinates ---*/

              visc_numerics->SetNormal(normal);
              su2double coordReflected[MAXNDIM];
              GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                                 geometry->nodes->GetCoord(iPoint), coordReflected);
              visc_numerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

              /*--- Primitive variables, and gradient ---*/

              visc_numerics->SetPrimitive(primVarI, primVarJ);
              visc_numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint),
                                                nodes->GetGradientPrimitive(iPoint));

              /*--- Turbulent kinetic energy ---*/

              if (config->GetKindTurbModel() == TurbModel::SST)
                visc_numerics->SetTurbKineticEnergy(solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                                    solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

              /*--- Compute and update residual ---*/

              auto valResidual2 = visc_numerics->ComputeResidual(config);

              /*--- Accumulate the residuals to compute the average ---*/

              for (iVar = 0; iVar < nVar; iVar++) {
                valResidual[iVar] += weight * valResidual2[iVar];
                for (jVar = 0; jVar < nVar; jVar++)
                  valJacobianI[iVar][jVar] += weight * valResidual2.jacobianI[iVar][jVar];
              }
            }

            linSysRes.SubtractBlock(iPoint, valResidual);

            /*--- Jacobian contribution for implicit integration ---*/

            if (implicit) jacobian.SubtractBlock2Diag(iPoint, valJacobianI);
          }
        }
      }
      END_SU2_OMP_FOR
    }
  }

  for (iVar = 0; iVar < nVar; iVar++) delete[] valJacobianI[iVar];
  delete[] valJacobianI;
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::BCCustom(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                        unsigned short valMarker) {
  SU2_ZONE_SCOPED

  /* Check for a verification solution. */

  if (verificationSolution) {
    unsigned short iVar;
    unsigned long iVertex, iPoint;

    bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

    /*--- Get the physical time. ---*/

    su2double time = 0.0;
    if (config->GetTimeMarching() != TimeMarching::STEADY) time = config->GetPhysicalTime();

    /*--- Loop over all the vertices on this boundary marker ---*/

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (iVertex = 0; iVertex < geometry->nVertex[valMarker]; iVertex++) {
      /*--- Get the point index for the current node. ---*/

      iPoint = geometry->vertex[valMarker][iVertex]->GetNode();

      /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

      if (geometry->nodes->GetDomain(iPoint)) {
        /*--- Get the coordinates for the current node. ---*/

        const su2double* coor = geometry->nodes->GetCoord(iPoint);

        /*--- Get the conservative state from the verification solution. ---*/

        su2double valSolution[MAXNVAR] = {0.0};
        verificationSolution->GetBCState(coor, time, valSolution);

        /*--- For verification cases, we will apply a strong Dirichlet
         condition by setting the solution values at the boundary nodes
         directly and setting the residual to zero at those nodes. ---*/

        nodes->SetSolutionOld(iPoint, valSolution);
        nodes->SetSolution(iPoint, valSolution);
        nodes->SetResTruncErrorZero(iPoint);
        linSysRes.SetBlockZero(iPoint);

        /*--- Adjust rows of the Jacobian (includes 1 in the diagonal) ---*/

        if (implicit) {
          for (iVar = 0; iVar < nVar; iVar++) {
            jacobian.DeleteValsRowi(iPoint, iVar);
          }
        }
      }
    }
    END_SU2_OMP_FOR

  } else {
    /* The user must specify the custom BC's here. */
    SU2_MPI::Error("Implement customized boundary conditions here.", CURRENT_FUNCTION);
  }
}

template <class V, EnumRegime R>
CFlowFluxOptions CFVMFlowSolverBase<V, R>::BoundaryFluxOptions(const CConfig* config, bool viscous,
                                                               bool convective) const {
  /*--- First order, no low dissipation, and no gradient correction, as the CNumerics of the boundaries. ---*/
  CFlowFluxOptions opt;
  opt.implicit = config->GetKindTimeIntScheme() == EULER_IMPLICIT;
  opt.muscl = false;
  opt.lowDissipation = false;
  opt.convective = convective;
  opt.viscous = viscous;
  opt.correctGradient = false;
  return opt;
}

template <class V, EnumRegime R>
CFlowBoundarySidesT<V> CFVMFlowSolverBase<V, R>::BoundarySides(const CGeometry* geometry, unsigned short marker) const {
  return {
      *nodes, *geometry, {*nodes, characPrimVar[marker], ghostSecondary, ghostPoint.data()}, ghostNormal, ghostCoord};
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SetGhostState(const CGeometry* geometry, unsigned short marker, unsigned long iVertex) {
  /*--- Outward normal, and the interior point reflected about the boundary. ---*/
  const auto* vertex = geometry->vertex[marker][iVertex];
  const auto iPoint = vertex->GetNode();
  ghostPoint[iVertex] = iPoint;
  for (auto iDim = 0u; iDim < nDim; iDim++) ghostNormal(iVertex, iDim) = -vertex->GetNormal(iDim);
  GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(vertex->GetNormalNeighbor()),
                                     geometry->nodes->GetCoord(iPoint), ghostCoord[iVertex]);

  /*--- Secondary variables of the ghost state (real gas), from the fluid model (the layout of the variables). ---*/
  if constexpr (R == EnumRegime::COMPRESSIBLE) {
    if (ghostSecondary.cols() == 0) return;
    const auto* vGhost = characPrimVar[marker][iVertex];
    auto* fluidModel = GetFluidModel();
    fluidModel->SetTDStatePrho(vGhost[nDim + 1], vGhost[nDim + 2]);
    const su2double sec[] = {fluidModel->GetdPdrhoE(), fluidModel->GetdPdeRho(), fluidModel->GetdTdrhoE(),
                             fluidModel->GetdTdeRho()};
    for (auto iVar = 0ul; iVar < ghostSecondary.cols(); iVar++)
      ghostSecondary(iVertex, iVar) = iVar < 4 ? sec[iVar] : 0.0;
  }
}

template <class V, EnumRegime R>
bool CFVMFlowSolverBase<V, R>::BoundaryKernelFlux(CGeometry* geometry, const CConfig* config, unsigned short marker,
                                                  unsigned long iVertex, bool convective, bool viscous, su2double* flux,
                                                  su2double* jacobian) {
  if (!HasBoundaryKernel()) return false;
  if (!boundaryNumerics) SU2_MPI::Error("The boundary fluxes are computed after the edge fluxes.", CURRENT_FUNCTION);
  SetGhostState(geometry, marker, iVertex);
  boundaryNumerics->ComputeFlux(iVertex, BoundarySides(geometry, marker),
                                BoundaryFluxOptions(config, viscous, convective), flux, jacobian);
  return true;
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::BoundaryFluxResidual(CGeometry* geometry, CSolver**, const CConfig* config,
                                                    unsigned short marker, bool viscousTerm) {
  if (!boundaryNumerics) SU2_MPI::Error("The boundary fluxes are computed after the edge fluxes.", CURRENT_FUNCTION);

  const auto opt = BoundaryFluxOptions(config, viscousTerm);
  const auto sides = BoundarySides(geometry, marker);

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    if (ghostSkip[iVertex]) continue;
    SetGhostState(geometry, marker, iVertex);
    boundaryNumerics->ComputeResidual(iVertex, sides, opt, linSysRes, jacobian);
  }
  END_SU2_OMP_FOR
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::EdgeFluxResidual(const CGeometry* geometry, const CSolver* const* solvers,
                                                CConfig* config) {
  SU2_ZONE_SCOPED

  if (!edgeNumerics) {
    if (!reducerStrategy && (omp_get_max_threads() > 1) && (config->GetEdgeColoringGroupSize() % Double::SIZE != 0)) {
      SU2_MPI::Error(
          "When using vectorization, the EDGE_COLORING_GROUP_SIZE must be divisible "
          "by the SIMD length (2, 4, or 8).",
          CURRENT_FUNCTION);
    }
    InstantiateEdgeNumerics(solvers, config);
  }

  /*--- Non-physical counter. ---*/
  unsigned long counterLocal = 0;
  SU2_OMP_MASTER
  errorCounter = 0;
  END_SU2_OMP_MASTER

  su2activevector* massFluxes = config->GetBoundedScalar() ? &edgeMassFluxes : nullptr;

  /*--- For hybrid parallel AD, pause preaccumulation if there is shared reading of
   * variables, otherwise switch to the faster adjoint evaluation mode. ---*/
  bool pausePreacc = false;
  if (reducerStrategy)
    pausePreacc = AD::PausePreaccumulation();
  else
    AD::StartNoSharedReading();

  /*--- Loop over edge colors. ---*/
  for (auto color : edgeColoring) {
    /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
    SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
    for (auto k = 0ul; k < color.size; k += Double::SIZE) {
      Int iEdge;
      Double mask;
      for (auto j = 0ul; j < Double::SIZE; ++j) {
        bool in = (k + j < color.size);
        mask[j] = in;
        iEdge[j] = color.indices[k + j * in];
      }

      if (reducerStrategy) {
        edgeNumerics->ComputeFlux(iEdge, *config, *geometry, *nodes, UpdateType::REDUCTION, mask, edgeFluxes, jacobian,
                                  massFluxes);
      } else {
        edgeNumerics->ComputeFlux(iEdge, *config, *geometry, *nodes, UpdateType::COLORING, mask, linSysRes, jacobian,
                                  massFluxes);
      }
      if (mgLevel == MESH_0) {
        for (auto j = 0ul; j < Double::SIZE; ++j) counterLocal += (nodes->nonPhysicalEdgeCounter[iEdge[j]] > 0);
      }
    }
    END_SU2_OMP_FOR
  }

  FinalizeResidualComputation(geometry, pausePreacc, counterLocal, config);
}

template <class V, EnumRegime R>
void CFVMFlowSolverBase<V, R>::SumEdgeFluxes(const CGeometry* geometry) {
  SU2_ZONE_SCOPED

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    linSysRes.SetBlockZero(iPoint);

    for (auto iEdge : geometry->nodes->GetEdges(iPoint)) {
      if (iPoint == geometry->edges->GetNode(iEdge, 0))
        linSysRes.AddBlock(iPoint, edgeFluxes.GetBlock(iEdge));
      else
        linSysRes.SubtractBlock(iPoint, edgeFluxes.GetBlock(iEdge));
    }
  }
  END_SU2_OMP_FOR
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::SetResidualDualTime(CGeometry* geometry, CSolver** solverContainer,
                                                            CConfig* config, unsigned short iRKStep,
                                                            unsigned short iMesh, unsigned short runTimeEqSystem) {
  /*--- Local variables ---*/

  unsigned short iVar, iMarker, iDim, iNeigh;
  unsigned long iPoint, jPoint, iEdge, iVertex;

  const su2double *uTimeNM1 = nullptr, *uTimeN = nullptr, *uTimeNP1 = nullptr;
  su2double volumeNM1, volumeNP1, timeStep;
  const su2double *normal = nullptr, *gridVelI = nullptr, *gridVelJ = nullptr;
  su2double residualGCL;

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool firstOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  const bool secondOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  /*--- Store the physical time step ---*/

  timeStep = config->GetDeltaUnstTimeND();

  /*--- Compute the dual time-stepping source term for static meshes ---*/

  if (!dynamicGrid) {
    /*--- Loop over all nodes (excluding halos) ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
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
        if (firstOrder) linSysRes(iPoint, iVar) += (uTimeNP1[iVar] - uTimeN[iVar]) * volumeNP1 / timeStep;
        if (secondOrder)
          linSysRes(iPoint, iVar) +=
              (3.0 * uTimeNP1[iVar] - 4.0 * uTimeN[iVar] + 1.0 * uTimeNM1[iVar]) * volumeNP1 / (2.0 * timeStep);
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/
      if (implicit) {
        if (firstOrder) jacobian.AddVal2Diag(iPoint, volumeNP1 / timeStep);
        if (secondOrder) jacobian.AddVal2Diag(iPoint, (volumeNP1 * 3.0) / (2.0 * timeStep));
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();

  }

  else {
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

      for (iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {
        iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
        normal = geometry->edges->GetNormal(iEdge);

        jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
        gridVelJ = geometry->nodes->GetGridVel(jPoint);

        /*--- Determine whether to consider the normal outward or inward. ---*/
        su2double dir = (iPoint < jPoint) ? 0.5 : -0.5;

        residualGCL = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) residualGCL += dir * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];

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
          for (iVar = 0; iVar < nVar; iVar++) linSysRes(iPoint, iVar) += uTimeN[iVar] * residualGCL;
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Loop over all nodes (excluding halos) to compute the remainder
     of the dual time-stepping source term. ---*/

    AD::StartNoSharedReading();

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

      for (iVar = 0; iVar < nVar; iVar++) {
        if (firstOrder) linSysRes(iPoint, iVar) += (uTimeNP1[iVar] - uTimeN[iVar]) * (volumeNP1 / timeStep);
        if (secondOrder)
          linSysRes(iPoint, iVar) += (uTimeNP1[iVar] - uTimeN[iVar]) * (3.0 * volumeNP1 / (2.0 * timeStep)) +
                                     (uTimeNM1[iVar] - uTimeN[iVar]) * (volumeNM1 / (2.0 * timeStep));
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/
      if (implicit) {
        if (firstOrder) jacobian.AddVal2Diag(iPoint, volumeNP1 / timeStep);
        if (secondOrder) jacobian.AddVal2Diag(iPoint, (volumeNP1 * 3.0) / (2.0 * timeStep));
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }
}

/*--- Helpers shared by Pressure_Forces, Momentum_Forces and Friction_Forces. Free function
 *    templates rather than members: none need instance state, and the AeroCoeffs/AeroCoeffsArray
 *    types are simply deduced from the caller's arguments. ---*/
namespace {

/*!
 * \brief Whether a marker's boundary kind is one of the momentum (inlet/outlet/actuator-disk/
 *        engine) surfaces handled by Momentum_Forces, used both to gate accumulation into
 *        MntCoeff and to gate the later CEff/CMerit derivation from it.
 * \param[in] boundary - Boundary kind of the marker (config->GetMarker_All_KindBC(iMarker)).
 */
inline bool IsMomentumBoundary(unsigned short boundary) {
  return (boundary == INLET_FLOW) || (boundary == OUTLET_FLOW) || (boundary == ACTDISK_INLET) ||
         (boundary == ACTDISK_OUTLET) || (boundary == ENGINE_INFLOW) || (boundary == ENGINE_EXHAUST);
}

/*!
 * \brief Find iMarker's index within the monitoring markers, and its reference origin if found.
 * \param[in] config - Problem definition.
 * \param[in] iMarker - Marker to look up.
 * \param[in] monitoring - config->GetMarker_All_Monitoring(iMarker).
 * \param[in,out] origin - Set to iMarker's reference origin if found, left unchanged otherwise.
 * \return Index within the monitoring markers, or -1 if iMarker is not monitored, or not found
 *         among the monitoring markers.
 */
inline int FindMonitoringIndex(const CConfig* config, unsigned long iMarker, unsigned short monitoring,
                               std::array<su2double, 3>& origin) {
  if (monitoring != YES) return -1;
  const string markerTag = config->GetMarkerAllTagBound(iMarker);
  const auto nMarkerMonitoring = static_cast<int>(config->GetnMarkerMonitoring());
  for (int iMarkerMonitoring = 0; iMarkerMonitoring < nMarkerMonitoring; iMarkerMonitoring++) {
    if (markerTag == config->GetMarkerMonitoringTagBound(iMarkerMonitoring)) {
      origin = config->GetRefOriginMoment(iMarkerMonitoring);
      return iMarkerMonitoring;
    }
  }
  return -1;
}

/*!
 * \brief Fold one thread's partial force/moment coefficient contribution (accumulated over
 *        its share of a marker's vertices) into the per-marker, AllBound and per-surface
 *        aerodynamic coefficient totals, in a single critical section. Does not touch
 *        CEff/CMerit (nonlinear ratios), those are derived once from the fully-reduced totals
 *        after all threads have merged in.
 * \param[in] iMarker - Marker index the contribution belongs to.
 * \param[in] iMarkerMonitoring - If iMarker is monitored, index within the monitoring markers, -1 otherwise.
 * \param[in] partial - This thread's partial coefficients (CD, CL, ..., CQ only).
 * \param[in,out] coeffArray - Per-marker totals to update at iMarker.
 * \param[in,out] allBoundCoeff - Totals over all boundaries to update.
 * \param[in,out] surfaceCoeff - Per-monitoring-surface totals to update.
 */
template <class AeroCoeffsT, class AeroCoeffsArrayT>
void AddCoeffContribution(unsigned long iMarker, int iMarkerMonitoring, const AeroCoeffsT& partial,
                          AeroCoeffsArrayT& coeffArray, AeroCoeffsT& allBoundCoeff, AeroCoeffsArrayT& surfaceCoeff) {
  SU2_OMP_CRITICAL {
    coeffArray.cd[iMarker] += partial.cd;
    coeffArray.cl[iMarker] += partial.cl;
    coeffArray.csf[iMarker] += partial.csf;
    coeffArray.cFx[iMarker] += partial.cFx;
    coeffArray.cFy[iMarker] += partial.cFy;
    coeffArray.cFz[iMarker] += partial.cFz;
    coeffArray.cMx[iMarker] += partial.cMx;
    coeffArray.cMy[iMarker] += partial.cMy;
    coeffArray.cMz[iMarker] += partial.cMz;
    coeffArray.coPx[iMarker] += partial.coPx;
    coeffArray.coPy[iMarker] += partial.coPy;
    coeffArray.coPz[iMarker] += partial.coPz;
    coeffArray.ct[iMarker] += partial.ct;
    coeffArray.cq[iMarker] += partial.cq;

    allBoundCoeff.cd += partial.cd;
    allBoundCoeff.cl += partial.cl;
    allBoundCoeff.csf += partial.csf;
    allBoundCoeff.cFx += partial.cFx;
    allBoundCoeff.cFy += partial.cFy;
    allBoundCoeff.cFz += partial.cFz;
    allBoundCoeff.cMx += partial.cMx;
    allBoundCoeff.cMy += partial.cMy;
    allBoundCoeff.cMz += partial.cMz;
    allBoundCoeff.coPx += partial.coPx;
    allBoundCoeff.coPy += partial.coPy;
    allBoundCoeff.coPz += partial.coPz;
    allBoundCoeff.ct += partial.ct;
    allBoundCoeff.cq += partial.cq;

    /*--- Compute the coefficients per surface ---*/

    if (iMarkerMonitoring >= 0) {
      surfaceCoeff.cl[iMarkerMonitoring] += partial.cl;
      surfaceCoeff.cd[iMarkerMonitoring] += partial.cd;
      surfaceCoeff.csf[iMarkerMonitoring] += partial.csf;
      surfaceCoeff.cFx[iMarkerMonitoring] += partial.cFx;
      surfaceCoeff.cFy[iMarkerMonitoring] += partial.cFy;
      surfaceCoeff.cFz[iMarkerMonitoring] += partial.cFz;
      surfaceCoeff.cMx[iMarkerMonitoring] += partial.cMx;
      surfaceCoeff.cMy[iMarkerMonitoring] += partial.cMy;
      surfaceCoeff.cMz[iMarkerMonitoring] += partial.cMz;
    }
  }
  END_SU2_OMP_CRITICAL
}

/*!
 * \brief Project summed force/moment components onto the wind axes (Alpha, Beta) to get the
 *        standard aerodynamic coefficients. Identical formulas are used by Pressure_Forces,
 *        Momentum_Forces and Friction_Forces, applied respectively to their inviscid,
 *        momentum and viscous force/moment sums. Does not set CEff/CMerit (nonlinear ratios,
 *        derived later from fully-reduced totals) nor CSF/CMx/CMy/CFz/CoPz in 2D (n/a).
 * \param[in] nDim - Number of spatial dimensions (2 or 3).
 * \param[in] cosAlpha, SinAlpha, CosBeta, SinBeta - sin/cos of the angle of attack and sideslip,
 *            precomputed once by the caller (this is called once per monitored marker, redundantly
 *            by every thread, so recomputing the trig functions here would not be free).
 * \param[in] force - Summed force components (size MAXNDIM).
 * \param[in] moment - Summed moment components about Origin (size MAXNDIM).
 * \param[in] momentXForce, MomentY_Force, MomentZ_Force - Summed moment-of-force components
 *            about the coordinate axes, used for the center-of-pressure coordinates.
 * \return The wind-axis aerodynamic coefficients (CD, CL, CSF, CFx..CFz, CMx..CMz, CoPx..CoPz,
 *         CT, CQ). AeroCoeffsT is explicit at the call site (it can't be deduced, since it is
 *         only the return type): ComputeAeroCoeffsFromForceMoment<AeroCoeffs>(...).
 */
template <class AeroCoeffsT>
AeroCoeffsT ComputeAeroCoeffsFromForceMoment(unsigned short nDim, su2double cosAlpha, su2double sinAlpha,
                                             su2double cosBeta, su2double sinBeta, const su2double* force,
                                             const su2double* moment, const su2double* momentXForce,
                                             const su2double* momentYForce, const su2double* momentZForce) {
  AeroCoeffsT c;

  if (nDim == 2) {
    c.cd = force[0] * cosAlpha + force[1] * sinAlpha;
    c.cl = -force[0] * sinAlpha + force[1] * cosAlpha;
    c.cMz = moment[2];
    c.coPx = momentZForce[1];
    c.coPy = -momentZForce[0];
    c.cFx = force[0];
    c.cFy = force[1];
    c.ct = -c.cFx;
    c.cq = -c.cMz;
  }
  if (nDim == 3) {
    c.cd = force[0] * cosAlpha * cosBeta + force[1] * sinBeta + force[2] * sinAlpha * cosBeta;
    c.cl = -force[0] * sinAlpha + force[2] * cosAlpha;
    c.csf = -force[0] * sinBeta * cosAlpha + force[1] * cosBeta - force[2] * sinBeta * sinAlpha;
    c.cMx = moment[0];
    c.cMy = moment[1];
    c.cMz = moment[2];
    c.coPx = -momentYForce[0];
    c.coPz = momentYForce[2];
    c.cFx = force[0];
    c.cFy = force[1];
    c.cFz = force[2];
    c.ct = -c.cFz;
    c.cq = -c.cMz;
  }

  return c;
}

/*!
 * \brief MPI-sum a single value across ranks (identity if not built with MPI).
 * \param[in] x - Value to reduce.
 * \return Sum of x over all ranks.
 */
inline su2double MPIReduceSum(su2double x) {
#ifdef HAVE_MPI
  su2double tmp = x;
  x = 0.0;
  SU2_MPI::Allreduce(&tmp, &x, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
#endif
  return x;
}

/*!
 * \brief MPI-sum an array of per-monitoring-surface values across ranks, in place
 *        (no-op if not built with MPI).
 * \param[in,out] x - Array of size n to reduce in place.
 * \param[in] n - Number of entries in x.
 */
inline void MPIReduceSumInPlace(su2double* x, int n) {
#ifdef HAVE_MPI
  if (SU2_MPI::GetSize() == SINGLE_NODE) return;
  static vector<su2double> buffer;
  buffer.resize(n);
  SU2_MPI::Allreduce(x, buffer.data(), n, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  for (int i = 0; i < n; ++i) x[i] = buffer[i];
#endif
}

/*!
 * \brief MPI-reduce an AllBound/Surface aerodynamic coefficient pair across ranks (no-op if
 *        not built with MPI, or if the comm level does not require it).
 * \param[in] config - Definition of the particular problem.
 * \param[in,out] allBoundCoeff - Totals over all boundaries to reduce.
 * \param[in,out] surfaceCoeff - Per-monitoring-surface totals to reduce.
 */
template <class AeroCoeffsT, class AeroCoeffsArrayT>
void ReduceCoeffsMPI(const CConfig* config, AeroCoeffsT& allBoundCoeff, AeroCoeffsArrayT& surfaceCoeff) {
#ifdef HAVE_MPI
  if (config->GetCommLevel() != COMM_FULL) return;

  /*--- Add AllBound information using all the nodes ---*/

  allBoundCoeff.cd = MPIReduceSum(allBoundCoeff.cd);
  allBoundCoeff.cl = MPIReduceSum(allBoundCoeff.cl);
  allBoundCoeff.csf = MPIReduceSum(allBoundCoeff.csf);
  allBoundCoeff.cEff = allBoundCoeff.cl / (allBoundCoeff.cd + EPS);

  allBoundCoeff.cMx = MPIReduceSum(allBoundCoeff.cMx);
  allBoundCoeff.cMy = MPIReduceSum(allBoundCoeff.cMy);
  allBoundCoeff.cMz = MPIReduceSum(allBoundCoeff.cMz);

  allBoundCoeff.coPx = MPIReduceSum(allBoundCoeff.coPx);
  allBoundCoeff.coPy = MPIReduceSum(allBoundCoeff.coPy);
  allBoundCoeff.coPz = MPIReduceSum(allBoundCoeff.coPz);

  allBoundCoeff.cFx = MPIReduceSum(allBoundCoeff.cFx);
  allBoundCoeff.cFy = MPIReduceSum(allBoundCoeff.cFy);
  allBoundCoeff.cFz = MPIReduceSum(allBoundCoeff.cFz);

  allBoundCoeff.ct = MPIReduceSum(allBoundCoeff.ct);
  allBoundCoeff.cq = MPIReduceSum(allBoundCoeff.cq);
  allBoundCoeff.cMerit = allBoundCoeff.ct / (allBoundCoeff.cq + EPS);

  /*--- Add the forces on the surfaces using all the nodes ---*/

  const int nMarkerMon = config->GetnMarkerMonitoring();

  MPIReduceSumInPlace(surfaceCoeff.cl, nMarkerMon);
  MPIReduceSumInPlace(surfaceCoeff.cd, nMarkerMon);
  MPIReduceSumInPlace(surfaceCoeff.csf, nMarkerMon);

  for (int iMarkerMonitoring = 0; iMarkerMonitoring < nMarkerMon; iMarkerMonitoring++)
    surfaceCoeff.cEff[iMarkerMonitoring] =
        surfaceCoeff.cl[iMarkerMonitoring] / (surfaceCoeff.cd[iMarkerMonitoring] + EPS);

  MPIReduceSumInPlace(surfaceCoeff.cFx, nMarkerMon);
  MPIReduceSumInPlace(surfaceCoeff.cFy, nMarkerMon);
  MPIReduceSumInPlace(surfaceCoeff.cFz, nMarkerMon);

  MPIReduceSumInPlace(surfaceCoeff.cMx, nMarkerMon);
  MPIReduceSumInPlace(surfaceCoeff.cMy, nMarkerMon);
  MPIReduceSumInPlace(surfaceCoeff.cMz, nMarkerMon);
#endif
}

/*!
 * \brief Merge an AllBound/Surface aerodynamic coefficient pair into the running total/
 *        surfaceTotal grand totals.
 * \param[in] config - Definition of the particular problem.
 * \param[in] allBoundCoeff - Totals over all boundaries to merge in (already MPI-reduced).
 * \param[in] surfaceCoeff - Per-monitoring-surface totals to merge in (already MPI-reduced).
 * \param[in,out] total - Grand total to update (e.g. the solver's TotalCoeff).
 * \param[in,out] surfaceTotal - Per-surface grand total to update (e.g. the solver's SurfaceCoeff).
 * \param[in] overwrite - True to overwrite total/surfaceTotal (first contributor, i.e.
 *            Pressure_Forces, which also resets them to zero beforehand), false to add to them.
 */
template <class AeroCoeffsT, class AeroCoeffsArrayT>
void AccumulateTotalCoeffs(const CConfig* config, const AeroCoeffsT& allBoundCoeff,
                           const AeroCoeffsArrayT& surfaceCoeff, AeroCoeffsT& total, AeroCoeffsArrayT& surfaceTotal,
                           bool overwrite) {
  auto update = [overwrite](su2double& dst, su2double src) {
    if (overwrite)
      dst = src;
    else
      dst += src;
  };

  update(total.cd, allBoundCoeff.cd);
  update(total.cl, allBoundCoeff.cl);
  update(total.csf, allBoundCoeff.csf);
  total.cEff = total.cl / (total.cd + EPS);
  update(total.cFx, allBoundCoeff.cFx);
  update(total.cFy, allBoundCoeff.cFy);
  update(total.cFz, allBoundCoeff.cFz);
  update(total.cMx, allBoundCoeff.cMx);
  update(total.cMy, allBoundCoeff.cMy);
  update(total.cMz, allBoundCoeff.cMz);
  update(total.coPx, allBoundCoeff.coPx);
  update(total.coPy, allBoundCoeff.coPy);
  update(total.coPz, allBoundCoeff.coPz);
  update(total.ct, allBoundCoeff.ct);
  update(total.cq, allBoundCoeff.cq);
  total.cMerit = total.ct / (total.cq + EPS);

  /*--- update the total coefficients per surface (note that all the nodes have the same value)---*/

  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    update(surfaceTotal.cl[iMarkerMonitoring], surfaceCoeff.cl[iMarkerMonitoring]);
    update(surfaceTotal.cd[iMarkerMonitoring], surfaceCoeff.cd[iMarkerMonitoring]);
    update(surfaceTotal.csf[iMarkerMonitoring], surfaceCoeff.csf[iMarkerMonitoring]);
    surfaceTotal.cEff[iMarkerMonitoring] =
        surfaceTotal.cl[iMarkerMonitoring] / (surfaceTotal.cd[iMarkerMonitoring] + EPS);
    update(surfaceTotal.cFx[iMarkerMonitoring], surfaceCoeff.cFx[iMarkerMonitoring]);
    update(surfaceTotal.cFy[iMarkerMonitoring], surfaceCoeff.cFy[iMarkerMonitoring]);
    update(surfaceTotal.cFz[iMarkerMonitoring], surfaceCoeff.cFz[iMarkerMonitoring]);
    update(surfaceTotal.cMx[iMarkerMonitoring], surfaceCoeff.cMx[iMarkerMonitoring]);
    update(surfaceTotal.cMy[iMarkerMonitoring], surfaceCoeff.cMy[iMarkerMonitoring]);
    update(surfaceTotal.cMz[iMarkerMonitoring], surfaceCoeff.cMz[iMarkerMonitoring]);
  }
}

/*!
 * \brief Fold one vertex's Force/MomentDist/Coord into the running moment sums. Identical
 *        formulas are used by Pressure_Forces, Momentum_Forces and Friction_Forces, applied
 *        respectively to their inviscid, momentum and viscous force/moment sums.
 * \param[in] nDim - Number of spatial dimensions (2 or 3).
 * \param[in] refLength - Reference length used to non-dimensionalize the moments.
 * \param[in] force, MomentDist, Coord - This vertex's force, moment arm and position (size MAXNDIM).
 * \param[in,out] moment - Running moment sum about Origin.
 * \param[in,out] momentXForce, MomentY_Force, MomentZ_Force - Running moment-of-force sums about
 *                the coordinate axes, used for the center-of-pressure coordinates.
 */
void AccumulateMoment(unsigned short nDim, su2double refLength, const su2double* force, const su2double* momentDist,
                      const su2double* coord, su2double* moment, su2double* momentXForce, su2double* momentYForce,
                      su2double* momentZForce) {
  if (nDim == 3) {
    moment[0] += (force[2] * momentDist[1] - force[1] * momentDist[2]) / refLength;
    momentXForce[1] += (-force[1] * coord[2]);
    momentXForce[2] += (force[2] * coord[1]);

    moment[1] += (force[0] * momentDist[2] - force[2] * momentDist[0]) / refLength;
    momentYForce[2] += (-force[2] * coord[0]);
    momentYForce[0] += (force[0] * coord[2]);
  }
  moment[2] += (force[1] * momentDist[0] - force[0] * momentDist[1]) / refLength;
  momentZForce[0] += (-force[0] * coord[1]);
  momentZForce[1] += (force[1] * coord[0]);
}

}  // namespace

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::PressureForces(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  const su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  /*--- Precomputed once here since ComputeAeroCoeffsFromForceMoment is called once per monitored
   *    marker, redundantly by every thread (see below). ---*/
  const su2double cosAlpha = cos(alpha), sinAlpha = sin(alpha), cosBeta = cos(beta), sinBeta = sin(beta);
  const su2double refArea = config->GetRefArea();
  const su2double refLength = config->GetRefLength();
  auto origin = config->GetRefOriginMoment(0);
  const bool axisymmetric = config->GetAxisymmetric();

  /*--- Variables initialization, and other writes to shared (possibly AD-active) state,
   *    are confined to the master thread, synchronized with a barrier so that the
   *    subsequent parallel loop over markers sees consistent, zeroed accumulators. ---*/

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    SetReferenceValues(*config);
    totalCNearFieldOF = 0.0;
    totalHeat = 0.0;
    totalMaxHeat = 0.0;
    allBoundCNearFieldOFInv = 0.0;
    /*--- AeroCoeffs::setZero is not parallel. ---*/
    allBoundInvCoeff.setZero();
    totalCoeff.setZero();
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  surfaceInvCoeff.setZero();
  surfaceCoeff.setZero();
  invCoeff.setZero();

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) cNearFieldOFInv[iMarker] = 0.0;
  END_SU2_OMP_FOR

  const su2double factor = 1.0 / aeroCoeffForceRef;

  /*--- Reference pressure is always the far-field value. ---*/

  const su2double refPressure = pressureInf;

  /*--- Loop over the Euler and Navier-Stokes markers. Every thread runs this marker loop
   *    redundantly; only the per-vertex loop nested inside it is work-shared (SU2_OMP_FOR_STAT).
   *    Each thread accumulates its own partial force/moment sums and folds them into the shared
   *    per-marker/AllBound/Surface totals via AddCoeffContribution. CEff/CMerit are nonlinear
   *    ratios, so they are derived once after the loop, from the fully-reduced totals. ---*/

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    const auto boundary = config->GetMarkerAllKindBC(iMarker);

    if (config->GetSolidWall(iMarker) || (boundary == NEARFIELD_BOUNDARY) || IsMomentumBoundary(boundary)) {
      /*--- Obtain the origin for the moment computation for a particular marker ---*/

      const auto monitoring = config->GetMarkerAllMonitoring(iMarker);
      const int iMarkerMonitoring = FindMonitoringIndex(config, iMarker, monitoring, origin);

      su2double forceInviscid[MAXNDIM] = {0.0}, momentInviscid[MAXNDIM] = {0.0};
      su2double momentXForce[MAXNDIM] = {0.0}, momentYForce[MAXNDIM] = {0.0}, momentZForce[MAXNDIM] = {0.0};

      su2double nfPressOF = 0.0;

      /*--- Loop over the vertices to compute the forces ---*/

      SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
      for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        const su2double pressure = nodes->GetPressure(iPoint);

        cPressure[iMarker][iVertex] = (pressure - refPressure) * factor * refArea;

        /*--- Note that the pressure coefficient is computed at the
         halo cells (for visualization purposes), but not the forces ---*/

        if ((geometry->nodes->GetDomain(iPoint)) && (monitoring == YES)) {
          const su2double* normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          const su2double* coord = geometry->nodes->GetCoord(iPoint);

          /*--- Quadratic objective function for the near-field.
           This uses the infinity pressure regardless of Mach number. ---*/

          nfPressOF += 0.5 * (pressure - pressureInf) * (pressure - pressureInf) * normal[nDim - 1];

          su2double momentDist[MAXNDIM] = {0.0};
          GeometryToolbox::Distance(nDim, coord, origin.data(), momentDist);

          /*--- Axisymmetric simulations ---*/

          const su2double axiFactor =
              axisymmetric ? su2double(2.0 * PI_NUMBER * geometry->nodes->GetCoord(iPoint, 1)) : su2double(1.0);

          /*--- Force computation, note the minus sign due to the
           orientation of the normal (outward) ---*/

          su2double force[MAXNDIM] = {0.0};
          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            force[iDim] = -(pressure - pressureInf) * normal[iDim] * factor * axiFactor;
            forceInviscid[iDim] += force[iDim];
          }

          /*--- Moment with respect to the reference axis ---*/

          AccumulateMoment(nDim, refLength, force, momentDist, coord, momentInviscid, momentXForce, momentYForce,
                           momentZForce);
        }
      }
      END_SU2_OMP_FOR

      if (monitoring == YES) {
        if (boundary != NEARFIELD_BOUNDARY) {
          const auto partial =
              ComputeAeroCoeffsFromForceMoment<AeroCoeffs>(nDim, cosAlpha, sinAlpha, cosBeta, sinBeta, forceInviscid,
                                                           momentInviscid, momentXForce, momentYForce, momentZForce);

          AddCoeffContribution(iMarker, iMarkerMonitoring, partial, invCoeff, allBoundInvCoeff, surfaceInvCoeff);
        } else {
          /*--- At the Nearfield SU2 only cares about the pressure coeffient ---*/
          SU2_OMP_CRITICAL {
            cNearFieldOFInv[iMarker] += nfPressOF;
            allBoundCNearFieldOFInv += nfPressOF;
          }
          END_SU2_OMP_CRITICAL
        }
      }
    }
  }
  /*--- For the SU2_NOWAIT in the vertex loop. ---*/
  SU2_OMP_BARRIER

  /*--- Derive the (nonlinear) per-marker, AllBound and Surface ratio coefficients from the
   *    now fully-reduced totals. This must happen once, after every thread has finished
   *    folding its partial contributions above (guaranteed by the barrier at the start of
   *    the safe-global-access section). ---*/

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    const auto boundary = config->GetMarkerAllKindBC(iMarker);
    const auto monitoring = config->GetMarkerAllMonitoring(iMarker);
    if (monitoring == YES && boundary != NEARFIELD_BOUNDARY) {
      invCoeff.cEff[iMarker] = invCoeff.cl[iMarker] / (invCoeff.cd[iMarker] + EPS);
      invCoeff.cMerit[iMarker] = invCoeff.ct[iMarker] / (invCoeff.cq[iMarker] + EPS);
    }
  }
  END_SU2_OMP_FOR

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    surfaceInvCoeff.cEff[iMarkerMonitoring] =
        surfaceInvCoeff.cl[iMarkerMonitoring] / (surfaceInvCoeff.cd[iMarkerMonitoring] + EPS);
  }
  END_SU2_OMP_FOR

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    allBoundInvCoeff.cEff = allBoundInvCoeff.cl / (allBoundInvCoeff.cd + EPS);
    allBoundInvCoeff.cMerit = allBoundInvCoeff.ct / (allBoundInvCoeff.cq + EPS);

    ReduceCoeffsMPI(config, allBoundInvCoeff, surfaceInvCoeff);

    /*--- AllBound_CNearFieldOF_Inv, not covered by ReduceCoeffsMPI, is reduced separately. ---*/
    if (config->GetCommLevel() == COMM_FULL) {
      allBoundCNearFieldOFInv = MPIReduceSum(allBoundCNearFieldOFInv);
    }

    AccumulateTotalCoeffs(config, allBoundInvCoeff, surfaceInvCoeff, totalCoeff, surfaceCoeff, /*overwrite=*/true);
    totalCNearFieldOF = allBoundCNearFieldOFInv;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::MomentumForces(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  const su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  const su2double cosAlpha = cos(alpha), sinAlpha = sin(alpha), cosBeta = cos(beta), sinBeta = sin(beta);
  const su2double refLength = config->GetRefLength();
  auto origin = config->GetRefOriginMoment(0);
  const bool axisymmetric = config->GetAxisymmetric();

  const su2double factor = 1.0 / aeroCoeffForceRef;

  SU2_OMP_SAFE_GLOBAL_ACCESS(allBoundMntCoeff.setZero();)
  surfaceMntCoeff.setZero();
  mntCoeff.setZero();

  /*--- Loop over the Inlet-Outlet Markers (see Pressure_Forces for how the parallel
   *    reduction over threads is organized). ---*/

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    const auto boundary = config->GetMarkerAllKindBC(iMarker);
    if (!IsMomentumBoundary(boundary)) continue;

    const auto monitoring = config->GetMarkerAllMonitoring(iMarker);

    /*--- Obtain the origin for the moment computation for a particular marker ---*/

    const int iMarkerMonitoring = FindMonitoringIndex(config, iMarker, monitoring, origin);

    su2double forceMomentum[MAXNDIM] = {0.0}, momentMomentum[MAXNDIM] = {0.0};
    su2double momentXForce[3] = {0.0}, momentYForce[3] = {0.0}, momentZForce[3] = {0.0};

    /*--- Loop over the vertices to compute the forces (work-shared across threads, see
     *    Pressure_Forces for why the chunk size is computed and the barrier skipped). ---*/

    SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
    for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

      /*--- Note that the pressure coefficient is computed at the
        halo cells (for visualization purposes), but not the forces ---*/

      if ((geometry->nodes->GetDomain(iPoint)) && (monitoring == YES)) {
        const su2double* normal = geometry->vertex[iMarker][iVertex]->GetNormal();
        const su2double* coord = geometry->nodes->GetCoord(iPoint);
        const su2double density = nodes->GetDensity(iPoint);
        su2double massFlow = 0.0;
        su2double velocity[MAXNDIM] = {0.0}, momentDist[MAXNDIM] = {0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = nodes->GetVelocity(iPoint, iDim);
          momentDist[iDim] = coord[iDim] - origin[iDim];
          massFlow -= normal[iDim] * velocity[iDim] * density;
        }

        /*--- Axisymmetric simulations ---*/

        const su2double axiFactor =
            axisymmetric ? su2double(2.0 * PI_NUMBER * geometry->nodes->GetCoord(iPoint, 1)) : su2double(1.0);

        /*--- Force computation, note the minus sign due to the
          orientation of the normal (outward) ---*/

        su2double force[MAXNDIM] = {0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          force[iDim] = massFlow * velocity[iDim] * factor * axiFactor;
          forceMomentum[iDim] += force[iDim];
        }

        /*--- Moment with respect to the reference axis ---*/

        AccumulateMoment(nDim, refLength, force, momentDist, coord, momentMomentum, momentXForce, momentYForce,
                         momentZForce);
      }
    }
    END_SU2_OMP_FOR

    if (monitoring == YES) {
      const auto partial =
          ComputeAeroCoeffsFromForceMoment<AeroCoeffs>(nDim, cosAlpha, sinAlpha, cosBeta, sinBeta, forceMomentum,
                                                       momentMomentum, momentXForce, momentYForce, momentZForce);

      AddCoeffContribution(iMarker, iMarkerMonitoring, partial, mntCoeff, allBoundMntCoeff, surfaceMntCoeff);
    }
  }
  /*--- For the SU2_NOWAIT in the vertex loop. ---*/
  SU2_OMP_BARRIER

  /*--- Derive the ratio coefficients from the fully-reduced totals, once. ---*/

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    const auto boundary = config->GetMarkerAllKindBC(iMarker);
    const auto monitoring = config->GetMarkerAllMonitoring(iMarker);
    if (monitoring == YES && IsMomentumBoundary(boundary)) {
      mntCoeff.cEff[iMarker] = mntCoeff.cl[iMarker] / (mntCoeff.cd[iMarker] + EPS);
      mntCoeff.cMerit[iMarker] = mntCoeff.ct[iMarker] / (mntCoeff.cq[iMarker] + EPS);
    }
  }
  END_SU2_OMP_FOR

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    surfaceMntCoeff.cEff[iMarkerMonitoring] =
        surfaceMntCoeff.cl[iMarkerMonitoring] / (surfaceMntCoeff.cd[iMarkerMonitoring] + EPS);
  }
  END_SU2_OMP_FOR

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    allBoundMntCoeff.cEff = allBoundMntCoeff.cl / (allBoundMntCoeff.cd + EPS);
    allBoundMntCoeff.cMerit = allBoundMntCoeff.ct / (allBoundMntCoeff.cq + EPS);

    ReduceCoeffsMPI(config, allBoundMntCoeff, surfaceMntCoeff);
    AccumulateTotalCoeffs(config, allBoundMntCoeff, surfaceMntCoeff, totalCoeff, surfaceCoeff, /*overwrite=*/false);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::FrictionForces(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (!config->GetViscous()) return;

  constexpr int maxNorm = 8;
  const su2double minYPlus = config->GetwallModelMinYPlus();

  const su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  const su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  const su2double cosAlpha = cos(alpha), sinAlpha = sin(alpha), cosBeta = cos(beta), sinBeta = sin(beta);
  const su2double refLength = config->GetRefLength();
  const su2double refHeatFlux = config->GetHeatFluxRef();
  const su2double refTemperature = config->GetTemperatureRef();
  auto origin = config->GetRefOriginMoment(0);

  const bool energy = config->GetEnergyEquation();
  const bool qcr = config->GetSAParsedOptions().qcr2000;
  const bool axisymmetric = config->GetAxisymmetric();
  const bool roughwall = (config->GetnRoughWall() > 0);
  const bool nemo = config->GetNEMOProblem();

  const su2double factor = 1.0 / aeroCoeffForceRef;
  const su2double factorFric = config->GetRefArea() * factor;

  /*--- Variables initialization ---*/

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    allBoundHFVisc = 0.0;
    allBoundMaxHFVisc = 0.0;
    allBoundViscCoeff.setZero();
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  surfaceViscCoeff.setZero();

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    surfaceHFVisc[iMarkerMonitoring] = 0.0;
    surfaceMaxHFVisc[iMarkerMonitoring] = 0.0;
  }
  END_SU2_OMP_FOR

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (!config->GetViscousWall(iMarker)) continue;
    viscCoeff.setZero(iMarker);
    hfVisc[iMarker] = 0.0;
    maxHFVisc[iMarker] = 0.0;
  }
  END_SU2_OMP_FOR

  /*--- Loop over the Navier-Stokes markers (see Pressure_Forces for how the parallel
   *    reduction over threads is organized). The per-vertex loop below is the expensive
   *    part (stress-tensor and heat-flux evaluations) and is work-shared across threads. ---*/

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (!config->GetViscousWall(iMarker)) continue;
    const auto markerTag = config->GetMarkerAllTagBound(iMarker);
    const auto monitoring = config->GetMarkerAllMonitoring(iMarker);
    const bool pyCustom = config->GetMarkerAllPyCustom(iMarker);

    /*--- Obtain the origin for the moment computation for a particular marker ---*/

    const int iMarkerMonitoring = FindMonitoringIndex(config, iMarker, monitoring, origin);

    su2double forceViscous[MAXNDIM] = {0.0}, momentViscous[MAXNDIM] = {0.0};
    su2double momentXForce[MAXNDIM] = {0.0}, momentYForce[MAXNDIM] = {0.0}, momentZForce[MAXNDIM] = {0.0};
    su2double hfViscLocal = 0.0, maxHFViscLocal = 0.0;

    /* --- check if wall functions are used --- */

    const bool wallfunctions = (config->GetWallFunctionTreatment(markerTag) != WallFunctions::NONE);

    /*--- Marker-level lookups hoisted out of the per-vertex loop below: GetWallRoughnessProperties,
     *    GetWall_HeatFlux, GetIsothermal_Temperature and GetCatalytic_Wall all scan over marker
     *    lists (some by string comparison), so evaluating them once per vertex instead of once per
     *    marker was a real cost for markers with many vertices. ---*/

    WallType wallType = WallType::SMOOTH;
    if (roughwall) {
      su2double roughnessHeight;
      tie(wallType, roughnessHeight) = config->GetWallRoughnessProperties(markerTag);
    }

    const auto kindBC = config->GetMarkerAllKindBC(iMarker);
    su2double wallHeatFluxValue = 0.0, twall = 0.0;
    if (!nemo && !pyCustom) {
      if (kindBC == BcType::HEAT_FLUX) {
        wallHeatFluxValue = -config->GetWallHeatFlux(markerTag);
        if (config->GetIntegratedHeatFlux()) wallHeatFluxValue /= geometry->GetSurfaceArea(config, iMarker);
      } else if (kindBC == BcType::ISOTHERMAL) {
        twall = config->GetIsothermalTemperature(markerTag) / refTemperature;
      }
    }
    const bool catalytic = nemo && config->GetCatalyticWall(iMarker);

    /*--- Loop over the vertices to compute the forces (work-shared across threads, see
     *    Pressure_Forces for why the chunk size is computed and the barrier skipped). ---*/

    SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
    for (unsigned long iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

      const su2double* coord = geometry->nodes->GetCoord(iPoint);

      const su2double* normal = geometry->vertex[iMarker][iVertex]->GetNormal();

      /*--- One view covering the whole velocity-gradient block, instead of nDim*nDim separate
       *    single-element lookups (ComputeStressTensor/AddQCR accept any [][]-indexable type). ---*/
      const auto gradVel = nodes->GetVelocityGradient(iPoint);

      su2double gradTemp[3] = {0.0}, gradTempVe[3] = {0.0};
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        gradTemp[iDim] = nodes->GetGradientPrimitive(iPoint, primIdx.Temperature(), iDim);
        if (nemo) gradTempVe[iDim] = nodes->GetGradientPrimitive(iPoint, primIdx.TemperatureVe(), iDim);
      }

      su2double viscosity = nodes->GetLaminarViscosity(iPoint);
      su2double eddyViscosity = 0.0;
      if (wallType == WallType::ROUGH) {
        eddyViscosity = nodes->GetEddyViscosity(iPoint);
        viscosity += eddyViscosity;
      }
      const su2double density = nodes->GetDensity(iPoint);

      const su2double area = GeometryToolbox::Norm(nDim, normal);
      su2double unitNormal[3] = {0.0};
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        unitNormal[iDim] = normal[iDim] / area;
      }

      /*--- Evaluate Tau ---*/
      su2double tau[3][3] = {{0.0}};
      CNumerics::ComputeStressTensor(nDim, tau, gradVel, viscosity);

      /*--- If necessary evaluate the qcr contribution to Tau ---*/

      if (qcr) CNumerics::AddQCR(nDim, gradVel, tau, eddyViscosity / viscosity);

      /*--- Project Tau in each surface element ---*/

      su2double tauElem[3] = {0.0};
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        for (unsigned short jDim = 0; jDim < nDim; jDim++) {
          tauElem[iDim] += tau[iDim][jDim] * unitNormal[jDim];
        }
      }

      /*--- Compute wall shear stress (using the stress tensor). Compute wall skin friction coefficient, and heat flux
       * on the wall ---*/

      su2double tauTangent[MAXNDIM] = {0.0};
      GeometryToolbox::TangentProjection(nDim, tau, unitNormal, tauTangent);

      wallShearStress[iMarker][iVertex] = GeometryToolbox::Norm(int(MAXNDIM), tauTangent);

      /*--- For wall functions, the wall stresses need to be scaled by the wallfunction stress Tau_Wall---*/
      if (wallfunctions && (yPlus[iMarker][iVertex] > minYPlus)) {
        const su2double tauWall = nodes->GetTauWall(iPoint);
        const su2double scale = tauWall / wallShearStress[iMarker][iVertex];
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          tauTangent[iDim] *= scale;
          tauElem[iDim] *= scale;
        }

        wallShearStress[iMarker][iVertex] = tauWall;
      }

      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        cSkinFriction[iMarker](iVertex, iDim) = tauTangent[iDim] * factorFric;
      }

      /*--- Compute non-dimensional velocity and y+ ---*/

      const su2double frictionVel = sqrt(fabs(wallShearStress[iMarker][iVertex]) / density);

      if (!wallfunctions && mgLevel == MESH_0 && geometry->nodes->GetDomain(iPoint)) {
        // for CMultiGridGeometry and halos, the nearest neighbor distance is not set
        const su2double wallDistMod = geometry->vertex[iMarker][iVertex]->GetNearestNeighborDistance();
        yPlus[iMarker][iVertex] = wallDistMod * frictionVel * density / viscosity;
      }

      /*--- Compute total and maximum heat flux on the wall ---*/

      if (!nemo) {
        su2double thermalConductivity = 0.0;
        if ((FlowRegime == EnumRegime::COMPRESSIBLE) || (FlowRegime == EnumRegime::INCOMPRESSIBLE)) {
          thermalConductivity = nodes->GetThermalConductivity(iPoint);
        }

        if (kindBC == BcType::HEAT_FLUX) {
          heatFlux[iMarker][iVertex] =
              pyCustom ? -geometry->GetCustomBoundaryHeatFlux(iMarker, iVertex) : wallHeatFluxValue;
        } else if (kindBC == BcType::ISOTHERMAL) {
          const su2double twallLocal =
              pyCustom ? geometry->GetCustomBoundaryTemperature(iMarker, iVertex) / refTemperature : twall;
          const auto iPointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();
          const su2double* coordNormal = geometry->nodes->GetCoord(iPointNormal);
          const su2double distIj = GeometryToolbox::NormalDistance(nDim, unitNormal, coord, coordNormal);
          const su2double there = nodes->GetTemperature(iPointNormal);
          heatFlux[iMarker][iVertex] = thermalConductivity * (there - twallLocal) / distIj * refHeatFlux;
        } else {
          su2double dTdn = GeometryToolbox::DotProduct(nDim, gradTemp, unitNormal);
          if (FlowRegime == EnumRegime::INCOMPRESSIBLE && !energy) dTdn = 0.0;
          heatFlux[iMarker][iVertex] = thermalConductivity * dTdn * refHeatFlux;
        }
      } else {
        const auto& thermalConductivityTr = nodes->GetThermalConductivity(iPoint);
        const auto& thermalConductivityVe = nodes->GetThermalConductivityVe(iPoint);

        const su2double dTdn = -GeometryToolbox::DotProduct(nDim, gradTemp, unitNormal);
        const su2double dTvedn = -GeometryToolbox::DotProduct(nDim, gradTempVe, unitNormal);

        /*--- Surface energy balance: trans-rot heat flux, vib-el heat flux ---*/
        heatFlux[iMarker][iVertex] = -(thermalConductivityTr * dTdn + thermalConductivityVe * dTvedn);

        /*--- Compute enthalpy transport to surface due to mass diffusion ---*/
        if (catalytic) {
          const auto nSpecies = config->GetnSpecies();
          const auto& gradPrimVar = nodes->GetGradientPrimitive(iPoint);
          const auto& primVar = nodes->GetPrimitive(iPoint);
          const auto& ds = nodes->GetDiffusionCoeff(iPoint);
          const auto& hs = nodes->GetEnthalpys(iPoint);
          const su2double rho = primVar[primIdx.Density()];

          su2double sumJhs = 0.0;
          for (auto iSpecies = 0u; iSpecies < nSpecies; iSpecies++) {
            for (auto iDim = 0u; iDim < nDim; iDim++) {
              su2double dYdn =
                  1.0 / rho *
                  (gradPrimVar[iSpecies][iDim] - primVar[iSpecies] * gradPrimVar[primIdx.Density()][iDim] / rho);
              sumJhs += rho * ds[iSpecies] * hs[iSpecies] * dYdn * unitNormal[iDim];
            }
          }
          /*--- Surface energy balance: mass diffusion ---*/
          heatFlux[iMarker][iVertex] += sumJhs;
        }
      }

      /*--- Note that heat is computed at the
       halo cells (for visualization purposes), but not the forces ---*/

      if ((geometry->nodes->GetDomain(iPoint)) && (monitoring == YES)) {
        /*--- Axisymmetric simulations ---*/

        const su2double axiFactor =
            axisymmetric ? su2double(2.0 * PI_NUMBER * geometry->nodes->GetCoord(iPoint, 1)) : su2double(1.0);

        /*--- Force computation ---*/

        su2double force[MAXNDIM] = {0.0}, momentDist[MAXNDIM] = {0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          force[iDim] = tauElem[iDim] * area * factor * axiFactor;
          forceViscous[iDim] += force[iDim];
          momentDist[iDim] = coord[iDim] - origin[iDim];
        }

        /*--- Moment with respect to the reference axis ---*/

        AccumulateMoment(nDim, refLength, force, momentDist, coord, momentViscous, momentXForce, momentYForce,
                         momentZForce);

        hfViscLocal += heatFlux[iMarker][iVertex] * area;
        maxHFViscLocal += pow(heatFlux[iMarker][iVertex], maxNorm);
      }
    }
    END_SU2_OMP_FOR

    /*--- maxHFViscLocal (and the shared accumulators it feeds below) are left un-rooted,
     *    i.e. still a raw sum of HeatFlux^maxNorm; pow(., 1/maxNorm) is taken once at the end,
     *    which is equivalent since pow(x^(1/n), n) == x. ---*/

    if (monitoring == YES) {
      const auto partial =
          ComputeAeroCoeffsFromForceMoment<AeroCoeffs>(nDim, cosAlpha, sinAlpha, cosBeta, sinBeta, forceViscous,
                                                       momentViscous, momentXForce, momentYForce, momentZForce);

      AddCoeffContribution(iMarker, iMarkerMonitoring, partial, viscCoeff, allBoundViscCoeff, surfaceViscCoeff);

      /*--- Heat flux, not covered by AddCoeffContribution, is folded in its own critical section. ---*/

      SU2_OMP_CRITICAL {
        hfVisc[iMarker] += hfViscLocal;
        allBoundHFVisc += hfViscLocal;
        maxHFVisc[iMarker] += maxHFViscLocal;
        allBoundMaxHFVisc += maxHFViscLocal;

        if (iMarkerMonitoring >= 0) {
          surfaceHFVisc[iMarkerMonitoring] += hfViscLocal;
          surfaceMaxHFVisc[iMarkerMonitoring] += maxHFViscLocal;
        }
      }
      END_SU2_OMP_CRITICAL
    }
  }
  /*--- For the SU2_NOWAIT in the vertex loop. ---*/
  SU2_OMP_BARRIER

  /*--- Derive the ratio coefficients, and root the (still raw) per-marker maximum heat flux,
   *    from the fully-reduced totals, once. Surface_MaxHF_Visc and AllBound_MaxHF_Visc are
   *    rooted later below, after the MPI reduction. ---*/

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (!config->GetViscousWall(iMarker)) continue;
    if (config->GetMarkerAllMonitoring(iMarker) == YES) {
      viscCoeff.cEff[iMarker] = viscCoeff.cl[iMarker] / (viscCoeff.cd[iMarker] + EPS);
      viscCoeff.cMerit[iMarker] = viscCoeff.ct[iMarker] / (viscCoeff.cq[iMarker] + EPS);
      maxHFVisc[iMarker] = pow(maxHFVisc[iMarker], 1.0 / maxNorm);
    }
  }
  END_SU2_OMP_FOR

  SU2_OMP_FOR_(schedule(static, OMP_MIN_SIZE) SU2_NOWAIT)
  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    surfaceViscCoeff.cEff[iMarkerMonitoring] =
        surfaceViscCoeff.cl[iMarkerMonitoring] / (surfaceViscCoeff.cd[iMarkerMonitoring] + EPS);
  }
  END_SU2_OMP_FOR

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    ReduceCoeffsMPI(config, allBoundViscCoeff, surfaceViscCoeff);

    /*--- HF_Visc/MaxHF_Visc, not covered by ReduceCoeffsMPI, are reduced separately. ---*/
    if (config->GetCommLevel() == COMM_FULL) {
      allBoundHFVisc = MPIReduceSum(allBoundHFVisc);
      allBoundMaxHFVisc = MPIReduceSum(allBoundMaxHFVisc);

      const int nMarkerMon = config->GetnMarkerMonitoring();
      MPIReduceSumInPlace(surfaceHFVisc.data(), nMarkerMon);
      MPIReduceSumInPlace(surfaceMaxHFVisc.data(), nMarkerMon);
    }

    /*--- Complete the calculation of maximum heat flux. ---*/

    for (auto& hf : surfaceMaxHFVisc) {
      hf = pow(hf, 1.0 / maxNorm);
    }
    allBoundMaxHFVisc = pow(allBoundMaxHFVisc, 1.0 / maxNorm);

    AccumulateTotalCoeffs(config, allBoundViscCoeff, surfaceViscCoeff, totalCoeff, surfaceCoeff, /*overwrite=*/false);
    totalHeat = allBoundHFVisc;
    totalMaxHeat = allBoundMaxHFVisc;

    /*--- Buffet_Monitoring is not thread-safe, hence confined to the master thread. ---*/

    BuffetMonitoring(geometry, config);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

template <class V, EnumRegime R>
su2double CFVMFlowSolverBase<V, R>::EvaluateCommonObjFunc(const CConfig& config) const {
  su2double objFun = 0.0;

  /*--- Loop over all monitored markers, add to the 'combo' objective ---*/

  for (auto iMarker = 0u; iMarker < config.GetnMarkerMonitoring(); iMarker++) {
    const auto weight = config.GetWeightObjFunc(iMarker);

    switch (config.GetKindObjFunc(iMarker)) {
      case DRAG_COEFFICIENT:
        objFun += weight * surfaceCoeff.cd[iMarker];
        break;
      case LIFT_COEFFICIENT:
        objFun += weight * surfaceCoeff.cl[iMarker];
        break;
      case SIDEFORCE_COEFFICIENT:
        objFun += weight * surfaceCoeff.csf[iMarker];
        break;
      case MOMENT_X_COEFFICIENT:
        objFun += weight * surfaceCoeff.cMx[iMarker];
        break;
      case MOMENT_Y_COEFFICIENT:
        objFun += weight * surfaceCoeff.cMy[iMarker];
        break;
      case MOMENT_Z_COEFFICIENT:
        objFun += weight * surfaceCoeff.cMz[iMarker];
        break;
      case FORCE_X_COEFFICIENT:
        objFun += weight * surfaceCoeff.cFx[iMarker];
        break;
      case FORCE_Y_COEFFICIENT:
        objFun += weight * surfaceCoeff.cFy[iMarker];
        break;
      case FORCE_Z_COEFFICIENT:
        objFun += weight * surfaceCoeff.cFz[iMarker];
        break;
      case TOTAL_HEATFLUX:
        objFun += weight * surfaceHFVisc[iMarker];
        break;
      case MAXIMUM_HEATFLUX:
        objFun += weight * surfaceMaxHFVisc[iMarker];
        break;
      default:
        break;
    }
  }

  /*--- The following are not per-surface, and so to avoid that they are
   double-counted when multiple surfaces are specified, they have been
   placed outside of the loop above. In addition, multi-objective mode is
   also disabled for these objective functions (error thrown at start). ---*/

  const auto weight = config.GetWeightObjFunc(0);

  switch (config.GetKindObjFunc(0)) {
    case EFFICIENCY:
      objFun += weight * totalCoeff.cEff;
      break;
    case INVERSE_DESIGN_PRESSURE:
      objFun += weight * totalCpDiff;
      break;
    case INVERSE_DESIGN_HEATFLUX:
      objFun += weight * totalHeatFluxDiff;
      break;
    case EQUIVALENT_AREA:
      objFun += weight * totalCEquivArea;
      break;
    case THRUST_COEFFICIENT:
      objFun += weight * totalCoeff.ct;
      break;
    case TORQUE_COEFFICIENT:
      objFun += weight * totalCoeff.cq;
      break;
    case FIGURE_OF_MERIT:
      objFun += weight * totalCoeff.cMerit;
      break;
    case SURFACE_TOTAL_PRESSURE:
      objFun += weight * config.GetSurfaceTotalPressure(0);
      break;
    case SURFACE_STATIC_PRESSURE:
      objFun += weight * config.GetSurfacePressure(0);
      break;
    case SURFACE_STATIC_TEMPERATURE:
      objFun += weight * config.GetSurfaceTemperature(0);
      break;
    case SURFACE_MASSFLOW:
      objFun += weight * config.GetSurfaceMassFlow(0);
      break;
    case SURFACE_UNIFORMITY:
      objFun += weight * config.GetSurfaceUniformity(0);
      break;
    case SURFACE_SECONDARY:
      objFun += weight * config.GetSurfaceSecondaryStrength(0);
      break;
    case SURFACE_MOM_DISTORTION:
      objFun += weight * config.GetSurfaceMomentumDistortion(0);
      break;
    case SURFACE_SECOND_OVER_UNIFORM:
      objFun += weight * config.GetSurfaceSecondOverUniform(0);
      break;
    case SURFACE_PRESSURE_DROP:
      objFun += weight * config.GetSurfacePressureDrop(0);
      break;
    case SURFACE_SPECIES_0:
      objFun += weight * config.GetSurfaceSpecies0(0);
      break;
    case SURFACE_SPECIES_VARIANCE:
      objFun += weight * config.GetSurfaceSpeciesVariance(0);
      break;
    case CUSTOM_OBJFUNC:
      objFun += weight * totalCustomObjFunc;
      break;
    default:
      break;
  }

  return objFun;
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::ComputeAxisymmetricAuxGradients(CGeometry* geometry, const CConfig* config) {
  const bool nemo = config->GetNEMOProblem();
  /*--- Loop through all points to set the auxvargrad --*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    su2double yCoord = geometry->nodes->GetCoord(iPoint, 1);
    su2double yVelocity = nodes->GetVelocity(iPoint, 1);
    su2double xVelocity = nodes->GetVelocity(iPoint, 0);
    su2double totalViscosity = nodes->GetLaminarViscosity(iPoint) + nodes->GetEddyViscosity(iPoint);
    const auto velocityGradient = nodes->GetVelocityGradient(iPoint);

    if (yCoord > EPS) {
      su2double nuVOnY = totalViscosity * yVelocity / yCoord;
      nodes->SetAuxVar(iPoint, 0, nuVOnY);
      nodes->SetAuxVar(iPoint, 1, nuVOnY * yVelocity);
      nodes->SetAuxVar(iPoint, 2, nuVOnY * xVelocity);
    } else {
      if (!nemo) {
        /*--- At the axis of symmetry, use L'Hôpital's rule instead of setting each to zero: lim(v/r) = dv/dr ---*/
        su2double dvDr = velocityGradient(1, 1);  // ∂v/∂r
        su2double nuDvDr = totalViscosity * dvDr;
        nodes->SetAuxVar(iPoint, 0, nuDvDr);              // μ(∂v/∂r)
        nodes->SetAuxVar(iPoint, 1, 0.0);                 // μv(∂v/∂r) = 0 since v=0 at axis
        nodes->SetAuxVar(iPoint, 2, nuDvDr * xVelocity);  // μu(∂v/∂r)
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Compute the auxiliary variable gradient with GG or WLS. ---*/
  if (config->GetKindGradientMethod() == GREEN_GAUSS) {
    SetAuxVarGradientGG(geometry, config);
  }
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    SetAuxVarGradientLS(geometry, config);
  }
}

template <class V, EnumRegime FlowRegime>
void CFVMFlowSolverBase<V, FlowRegime>::MultigridProjectEulerWall(CGeometry* geometry, const CConfig* config,
                                                                  bool use_solution_old) {
  const auto iVel = primIdx.Velocity();
  const auto nDim = geometry->GetnDim();

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != EULER_WALL) continue;

    SU2_OMP_FOR_STAT(32)
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

      if (!geometry->nodes->GetDomain(iPoint)) continue;

      /*--- Use the Gram-Schmidt corrected normal for nodes on intersecting walls,
       *    consistent with BC_Sym_Plane.  Fall back to the raw marker normal otherwise. ---*/
      su2double unitNormal[MAXNDIM] = {0.0};
      const auto it = geometry->symmetryNormals[iMarker].find(iVertex);
      if (it != geometry->symmetryNormals[iMarker].end()) {
        for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = it->second[iDim];
      } else {
        su2double normal[MAXNDIM] = {0.0};
        geometry->vertex[iMarker][iVertex]->GetNormal(normal);
        const su2double area = GeometryToolbox::Norm(nDim, normal);
        if (area < EPS) continue;
        for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;
      }

      su2double* sol = use_solution_old ? nodes->GetSolutionOld(iPoint) : nodes->GetSolution(iPoint);

      /*--- Compute normal component of the velocity / momentum vector.
       *    For dynamic grids subtract the grid velocity to enforce (v - v_grid).n = 0,
       *    multiplying by density for compressible flow (conservative variables). ---*/
      su2double gridVel[MAXNDIM] = {};
      if (dynamicGrid && !use_solution_old) {
        for (auto iDim = 0u; iDim < nDim; iDim++) gridVel[iDim] = geometry->nodes->GetGridVel(iPoint)[iDim];
        if constexpr (FlowRegime == EnumRegime::COMPRESSIBLE) {
          for (auto iDim = 0u; iDim < nDim; iDim++) gridVel[iDim] *= nodes->GetDensity(iPoint);
        }
      }

      su2double momentumN = 0.0;
      for (auto iDim = 0u; iDim < nDim; iDim++) momentumN += (sol[iVel + iDim] - gridVel[iDim]) * unitNormal[iDim];

      /*--- Project to tangent plane. ---*/
      for (auto iDim = 0u; iDim < nDim; iDim++) sol[iVel + iDim] -= momentumN * unitNormal[iDim];
    }
    END_SU2_OMP_FOR
  }
}
