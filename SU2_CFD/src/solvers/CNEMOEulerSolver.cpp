/*!
 * \file CNEMOEulerSolver.cpp
 * \brief Headers of the CNEMOEulerSolver class
 * \author S. R. Copeland, F. Palacios, W. Maier, C. Garbacz, J. Needels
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

#include "../../include/solvers/CNEMOEulerSolver.hpp"
#include "../../include/variables/CNEMONSVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../include/fluid/CMutationTCLib.hpp"
#include "../../include/fluid/CSU2TCLib.hpp"
#include "../../include/numerics/NEMO/convection/roe.hpp"
#include "../../include/numerics/NEMO/convection/lax.hpp"
#include "../../include/numerics/NEMO/convection/ausm_slau.hpp"
#include "../../include/numerics/NEMO/convection/msw.hpp"
#include "../../include/numerics/NEMO/NEMO_diffusion.hpp"
#include "../../include/numerics/NEMO/NEMO_sources.hpp"

CNEMOEulerSolver::CNEMOEulerSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh, const bool navierStokes)
    : CFVMFlowSolverBase<CNEMOEulerVariable, EnumRegime::COMPRESSIBLE>(*geometry, *config) {
  SU2_ZONE_SCOPED

  /*--- Based on the navierStokes boolean, determine if this constructor is
   *    being called by itself, or by its derived class CNEMONSSolver. ---*/
  string description;
  if (navierStokes) {
    description = "Navier-Stokes";
  } else {
    description = "Euler";
  }

  const auto nZone = geometry->GetnZone();
  const bool restart = (config->GetRestart() || config->GetRestartFlow());
  const auto directDiff = config->GetDirectDiff();
  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool timeStepping = (config->GetTimeMarching() == TimeMarching::TIME_STEPPING);
  const bool adjoint = config->GetDiscreteAdjoint();

  int unstRestartIter = 0;

  /*--- A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain
   * ---*/
  dynamicGrid = config->GetDynamicGrid();

  /*--- Store the multigrid level. ---*/
  mgLevel = iMesh;

  /*--- Check for a restart file to evaluate if there is a change in the AoA
  before non-dimensionalizing ---*/
  if (restart && (iMesh == MESH_0) && nZone <= 1) {
    /*--- Modify file name for a dual-time unsteady restart ---*/
    if (dualTime) {
      if (adjoint)
        unstRestartIter = SU2_TYPE::Int(config->GetUnstAdjointIter()) - 1;
      else if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST)
        unstRestartIter = SU2_TYPE::Int(config->GetRestartIter()) - 1;
      else
        unstRestartIter = SU2_TYPE::Int(config->GetRestartIter()) - 2;
    }

    /*--- Modify file name for a time stepping unsteady restart ---*/
    if (timeStepping) {
      if (adjoint)
        unstRestartIter = SU2_TYPE::Int(config->GetUnstAdjointIter()) - 1;
      else
        unstRestartIter = SU2_TYPE::Int(config->GetRestartIter()) - 1;
    }

    string filename = "flow";
    filename = config->GetFilename(filename, ".meta", unstRestartIter);

    /*--- Read and store the restart metadata ---*/
    ReadSU2RestartMetadata(geometry, config, false, filename);
  }

  /*--- Define geometric constants in the solver structure ---*/
  nSpecies = config->GetnSpecies();
  nMarker = config->GetnMarkerAll();
  nDim = geometry->GetnDim();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Set size of the conserved and primitive vectors ---*/
  //     U: [rho1, ..., rhoNs, rhou, rhov, rhow, rhoe, rhoeve]^T
  //     V: [rho1, ..., rhoNs, T, Tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^T
  // GradV: [rho1, ..., rhoNs, T, Tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^T
  // Viscous: append [mu, mu_t]^T
  nVar = nSpecies + nDim + 2;
  if (navierStokes) {
    nPrimVar = nSpecies + nDim + 10;
  } else {
    nPrimVar = nSpecies + nDim + 8;
  }
  nPrimVarGrad = nSpecies + nDim + 8;

  /*--- Initialize nVarGrad for deallocation ---*/
  nVarGrad = nPrimVarGrad;

  /*--- Store the number of vertices on each marker for deallocation ---*/
  nVertex.resize(nMarker);
  for (auto iMarker = 0ul; iMarker < nMarker; iMarker++) nVertex[iMarker] = geometry->nVertex[iMarker];

  massFracInf = config->GetGasComposition();

  /*--- Perform the non-dimensionalization for the flow equations using the
    specified reference values. ---*/
  SetNondimensionalization(config, iMesh);

  /// TODO: This type of variables will be replaced.

  AllocateTerribleLegacyTemporaryVariables();

  /*--- Allocate base class members. ---*/

  Allocate(*config);

  /*--- Allocate Jacobians for implicit time-stepping ---*/
  if (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT) {
    /*--- Jacobians and vector  structures for implicit computations ---*/
    if (rank == MASTER_NODE)
      cout << "Initialize Jacobian structure (" << description << "). MG level: " << iMesh << "." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);
  } else {
    if (rank == MASTER_NODE)
      cout << "Explicit Scheme. No Jacobian structure (" << description << "). MG level: " << iMesh << "." << endl;
  }

  /*--- Read farfield conditions from the config file ---*/
  machInf = config->GetMach();
  densityInf = config->GetDensityFreeStreamND();
  pressureInf = config->GetPressureFreeStreamND();
  velocityInf = config->GetVelocityFreeStreamND();
  temperatureInf = config->GetTemperatureFreeStreamND();
  temperatureVeInf = config->GetTemperatureVeFreeStreamND();

  /*--- Initialize the secondary values for direct derivative approximations ---*/
  switch (directDiff) {
    case NO_DERIVATIVE:
      /*--- Default ---*/
      break;
    case D_DENSITY:
      SU2_TYPE::SetDerivative(densityInf, 1.0);
      break;
    case D_PRESSURE:
      SU2_TYPE::SetDerivative(pressureInf, 1.0);
      break;
    case D_TEMPERATURE:
      SU2_TYPE::SetDerivative(temperatureInf, 1.0);
      break;
    case D_MACH:
    case D_AOA:
    case D_SIDESLIP:
    case D_REYNOLDS:
    case D_TURB2LAM:
    case D_DESIGN:
      /*--- Already done in postprocessing of config ---*/
      break;
    default:
      break;
  }

  SetReferenceValues(*config);

  /*--- Vectorize free stream Mach number based on AoA & AoS ---*/
  su2double* mvecInf;
  mvecInf = new su2double[nDim];
  const su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  const su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  if (nDim == 2) {
    mvecInf[0] = cos(alpha) * machInf;
    mvecInf[1] = sin(alpha) * machInf;
  }
  if (nDim == 3) {
    mvecInf[0] = cos(alpha) * cos(beta) * machInf;
    mvecInf[1] = sin(beta) * machInf;
    mvecInf[2] = sin(alpha) * cos(beta) * machInf;
  }

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  if (navierStokes) {
    nodes = new CNEMONSVariable(pressureInf, massFracInf, mvecInf, temperatureInf, temperatureVeInf, nPoint, nDim, nVar,
                                nPrimVar, nPrimVarGrad, config, fluidModel);
    nodeInfty = new CNEMONSVariable(pressureInf, massFracInf, mvecInf, temperatureInf, temperatureVeInf, 1, nDim, nVar,
                                    nPrimVar, nPrimVarGrad, config, fluidModel);
  } else {
    nodes = new CNEMOEulerVariable(pressureInf, massFracInf, mvecInf, temperatureInf, temperatureVeInf, nPoint, nDim,
                                   nVar, nPrimVar, nPrimVarGrad, config, fluidModel);
    nodeInfty = new CNEMOEulerVariable(pressureInf, massFracInf, mvecInf, temperatureInf, temperatureVeInf, 1, nDim,
                                       nVar, nPrimVar, nPrimVarGrad, config, fluidModel);
  }
  SetBaseClassPointerToNodes();

  nodeInfty->SetPrimVar(0, fluidModel);

  /*--- Initial comms. ---*/

  CommunicateInitialState(geometry, config);

  /*--- Add the solver name. ---*/
  solverName = "NEMO.FLOW";

  /*--- Finally, check that the static arrays will be large enough (keep this
   *    check at the bottom to make sure we consider the "final" values). ---*/
  if ((nDim > MAXNDIM) || (nPrimVar > MAXNVAR))
    SU2_MPI::Error("Oops! The CNEMOEulerSolver static array sizes are not large enough.", CURRENT_FUNCTION);

  /*--- Deallocate arrays ---*/
  delete[] mvecInf;
}

CNEMOEulerSolver::~CNEMOEulerSolver() {
  SU2_ZONE_SCOPED

  delete nodeInfty;
  delete fluidModel;
}

void CNEMOEulerSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short iMesh) {
  /*--- Definition of the convective scheme. ---*/
  switch (config->GetKindConvNumSchemeFlow()) {
    case NO_CONVECTIVE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_FLOW option.", CURRENT_FUNCTION);
      break;

    case SPACE_CENTERED:
      /*--- Lax-Friedrichs, the only centered scheme (also on the coarse meshes). ---*/
      if (iMesh == MESH_0 && config->GetKindCenteredFlow() != CENTERED::LAX) {
        SU2_MPI::Error("Invalid centered scheme or not implemented.", CURRENT_FUNCTION);
      }
      numericsContainer.Set(CONV_TERM, [&]() { return new CCentLaxNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
      numericsContainer.Set(CONV_BOUND_TERM,
                            [&]() { return new CUpwRoeNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
      break;

    case SPACE_UPWIND:
      /*--- The same scheme for the edges and the boundaries. ---*/
      switch (config->GetKindUpwindFlow()) {
        case UPWIND::ROE:
          numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM},
                                [&]() { return new CUpwRoeNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
          break;
        case UPWIND::AUSM:
          numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM},
                                [&]() { return new CUpwAUSMNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
          break;
        case UPWIND::AUSMPLUSUP2:
          numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM},
                                [&]() { return new CUpwAUSMPLUSUP2NEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
          break;
        case UPWIND::AUSMPLUSM:
          numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM},
                                [&]() { return new CUpwAUSMPLUSMNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
          break;
        case UPWIND::MSW:
          numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM},
                                [&]() { return new CUpwMSWNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
          break;
        default:
          SU2_MPI::Error("Invalid upwind scheme or not implemented.", CURRENT_FUNCTION);
          break;
      }
      break;

    default:
      SU2_MPI::Error("Invalid convective scheme for the NEMO Euler / Navier-Stokes equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the viscous scheme, with the gradient correction on the finest mesh. ---*/
  if (iMesh == MESH_0) {
    numericsContainer.Set(VISC_TERM,
                          [&]() { return new CAvgGradCorrectedNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
  } else {
    numericsContainer.Set(VISC_TERM, [&]() { return new CAvgGradNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
  }
  numericsContainer.Set(VISC_BOUND_TERM,
                        [&]() { return new CAvgGradNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });

  /*--- Definition of the source terms. ---*/
  numericsContainer.Set(SOURCE_FIRST_TERM,
                        [&]() { return new CSourceNEMO(nDim, nVar, nPrimVar, nPrimVarGrad, config); });
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() { return new CSourceNothing(nDim, nVar, config); });
}

void CNEMOEulerSolver::CommonPreprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                           unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                           bool output) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  const bool centerJst = (config->GetKindCenteredFlow() == CENTERED::JST) && (iMesh == MESH_0);
  const bool centerJstKe = (config->GetKindCenteredFlow() == CENTERED::JST_KE) && (iMesh == MESH_0);

  /*--- Set the primitive variables ---*/
  OmpMasterAssignBarrier(errorCounter, 0);
  SU2_OMP_ATOMIC
  errorCounter += SetPrimitiveVariables(solverContainer, config, output);

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS { /*--- Ops that are not OpenMP parallel go in this block. ---*/

    if ((iMesh == MESH_0) && (config->GetCommLevel() == COMM_FULL)) {
      unsigned long tmp = errorCounter;
      SU2_MPI::Allreduce(&tmp, &errorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      config->SetNonphysicalPoints(errorCounter);

      if ((rank == MASTER_NODE) && (errorCounter != 0))
        cout << "Warning. The initial solution contains " << errorCounter << " points that are not physical." << endl;
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Artificial dissipation ---*/

  if (center && !output) {
    SetMaxEigenvalue(geometry, config);
    if (centerJst) SetUndivided_Laplacian(geometry, config);
    if (centerJst || centerJstKe) SetCenteredDissipationSensor(geometry, config);
  }

  /*--- Set Pressure diffusion sensor ---*/
  if (config->GetKindUpwindFlow() == UPWIND::AUSMPLUSM) SetPressureDiffusionSensor(geometry, config);

  /*--- Initialize the Jacobian matrix and residual, not needed for the reducer strategy
   *    as we set blocks (including diagonal ones) and completely overwrite. ---*/

  if (!reducerStrategy && !output) {
    linSysRes.SetValZero();
    if (implicit) jacobian.SetValDiagonalZero();
  }
}

void CNEMOEulerSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                     unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                     bool output) {
  SU2_ZONE_SCOPED
  const unsigned long innerIter = config->GetInnerIter();
  const bool muscl = config->GetMUSCLFlow() && (iMesh == MESH_0);
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE) && (innerIter <= config->GetLimiterIter());
  const bool center = config->GetKindConvNumSchemeFlow() == SPACE_CENTERED;
  const bool vanAlbada = config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE;

  /*--- Common preprocessing steps ---*/
  CommonPreprocessing(geometry, solverContainer, config, iMesh, iRKStep, runTimeEqSystem, output);

  /*--- Upwind second order reconstruction ---*/
  if (muscl && !center && !output) {
    /*--- Calculate the gradients ---*/
    if (config->GetKindGradientMethod() == GREEN_GAUSS) {
      SetPrimitiveGradientGG(geometry, config, true);
    }
    if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
      SetPrimitiveGradientLS(geometry, config, true);
    }

    /*--- Limiter computation ---*/
    if (limiter && !vanAlbada) {
      SetPrimitiveLimiter(geometry, config);
    }
  }
}

unsigned long CNEMOEulerSolver::SetPrimitiveVariables(CSolver** solverContainer, CConfig* config, bool output) {
  SU2_ZONE_SCOPED

  unsigned long nonPhysicalPoints = 0;
  bool nonphysical = true;

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    /*--- Incompressible flow, primitive variables ---*/

    nonphysical = nodes->SetPrimVar(iPoint, fluidModel);

    /* Check for non-realizable states for reporting. */

    if (nonphysical) nonPhysicalPoints++;

    /*--- Initialize the convective, source and viscous residual vector ---*/

    if (!output) linSysRes.SetBlockZero(iPoint);
  }

  return nonPhysicalPoints;
}

void CNEMOEulerSolver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh, unsigned long iteration) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator()(const CNEMOEulerVariable& nodes, unsigned long iPoint,
                                     unsigned long jPoint) const {
      return 0.5 * (nodes.GetSoundSpeed(iPoint) + nodes.GetSoundSpeed(jPoint));
    }

    FORCEINLINE su2double operator()(const CNEMOEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetSoundSpeed(iPoint);
    }

  } soundSpeed;

  /*--- Define an object to compute the viscous eigenvalue. ---*/
  struct LambdaVisc {
    FORCEINLINE su2double Lambda(su2double lamVisc, su2double eddyVisc, su2double rho, su2double k,
                                 su2double cv) const {
      /*--- Determine the viscous spectral radius and apply it to the control volume ---*/
      const su2double lambda1 = (4.0 / 3.0) * (lamVisc + eddyVisc);
      return (lambda1 + k / cv) / rho;
    }

    FORCEINLINE su2double operator()(const CNEMOEulerVariable& nodes, unsigned long iPoint,
                                     unsigned long jPoint) const {
      const su2double lamVisc = 0.5 * (nodes.GetLaminarViscosity(iPoint) + nodes.GetLaminarViscosity(jPoint));
      const su2double eddyVisc = 0.5 * (nodes.GetEddyViscosity(iPoint) + nodes.GetEddyViscosity(jPoint));
      const su2double thermalCond =
          0.5 * (nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivity(jPoint) +
                 nodes.GetThermalConductivityVe(iPoint) + nodes.GetThermalConductivityVe(jPoint));
      const su2double density = 0.5 * (nodes.GetDensity(iPoint) + nodes.GetDensity(jPoint));
      const su2double cv =
          0.5 *
          (nodes.GetRhoCvTr(iPoint) + nodes.GetRhoCvVe(iPoint) + nodes.GetRhoCvTr(jPoint) + nodes.GetRhoCvVe(jPoint)) /
          density;
      return Lambda(lamVisc, eddyVisc, density, thermalCond, cv);
    }

    FORCEINLINE su2double operator()(const CNEMOEulerVariable& nodes, unsigned long iPoint) const {
      const su2double lamVisc = nodes.GetLaminarViscosity(iPoint);
      const su2double eddyVisc = nodes.GetEddyViscosity(iPoint);
      const su2double thermalCond = nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivityVe(iPoint);
      const su2double density = nodes.GetDensity(iPoint);
      const su2double cv = (nodes.GetRhoCvTr(iPoint) + nodes.GetRhoCvVe(iPoint)) / density;
      return Lambda(lamVisc, eddyVisc, density, thermalCond, cv);
    }

  } lambdaVisc;

  /*--- Now instantiate the generic implementation with the two functors above. ---*/

  SetTimeStepImpl(soundSpeed, lambdaVisc, geometry, solverContainer, config, iMesh, iteration);
}

void CNEMOEulerSolver::SetMaxEigenvalue(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator()(const CNEMOEulerVariable& nodes, unsigned long iPoint,
                                     unsigned long jPoint) const {
      return 0.5 * (nodes.GetSoundSpeed(iPoint) + nodes.GetSoundSpeed(jPoint));
    }

    FORCEINLINE su2double operator()(const CNEMOEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetSoundSpeed(iPoint);
    }

  } soundSpeed;

  /*--- Instantiate generic implementation. ---*/

  SetMaxEigenvalueImpl(soundSpeed, geometry, config);
}

void CNEMOEulerSolver::CenteredResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                        unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer.Get(CONV_TERM);

  /*--- Set booleans based on config settings ---*/
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge, set normal vectors, and number of neighbors ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));
    numerics->SetNeighbor(geometry->nodes->GetnNeighbor(iPoint), geometry->nodes->GetnNeighbor(jPoint));

    /*--- Pass conservative & primitive variables w/o reconstruction to CNumerics ---*/
    numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(jPoint));
    numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(jPoint));

    /*--- Pass supplementary information to CNumerics ---*/
    numerics->SetdPdU(nodes->GetdPdU(iPoint), nodes->GetdPdU(jPoint));
    numerics->SetdTdU(nodes->GetdTdU(iPoint), nodes->GetdTdU(jPoint));
    numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
    numerics->SetEve(nodes->GetEve(iPoint), nodes->GetEve(jPoint));
    numerics->SetCvve(nodes->GetCvve(iPoint), nodes->GetCvve(jPoint));
    numerics->SetGamma(nodes->GetGamma(iPoint), nodes->GetGamma(jPoint));

    /*--- Set the largest convective eigenvalue ---*/
    numerics->SetLambda(nodes->GetLambda(iPoint), nodes->GetLambda(jPoint));

    /*--- Compute residuals, and Jacobians ---*/
    auto valResidual = numerics->ComputeResidual(config);

    /*--- Check residuals/Jacobians --*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, valResidual);

    /*--- Update the valResidual and Jacobian ---*/
    if (!err) {
      linSysRes.AddBlock(iPoint, valResidual);
      linSysRes.SubtractBlock(jPoint, valResidual);
      if (implicit) {
        jacobian.UpdateBlocks<true>(iEdge, iPoint, jPoint, valResidual.jacobianI, valResidual.jacobianJ);
      }
    }
  }
}

void CNEMOEulerSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                      unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Set booleans based on config settings ---*/
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool muscl = (config->GetMUSCLFlow() && (iMesh == MESH_0));
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE);
  const bool vanAlbada = (config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE);

  const su2double kappa = config->GetMUSCLKappaFlow();
  const su2double musclRamp = config->GetMUSCLRampValue() * config->GetNewtonKrylovRelaxation();

  /*--- Non-physical counter. ---*/
  unsigned long counterLocal = 0;
  SU2_OMP_MASTER
  errorCounter = 0;
  END_SU2_OMP_MASTER

  /*--- Pick one numerics object per thread. ---*/
  CNumerics* numerics = numericsContainer.Get(CONV_TERM);

  /*--- Static arrays for MUSCL reconstructed variables ---*/
  su2double primitiveI[MAXNVAR] = {0.0}, primitiveJ[MAXNVAR] = {0.0};
  su2double conservedI[MAXNVAR] = {0.0}, conservedJ[MAXNVAR] = {0.0};
  su2double dPdUI[MAXNVAR] = {0.0}, dPdUJ[MAXNVAR] = {0.0};
  su2double dTdUI[MAXNVAR] = {0.0}, dTdUJ[MAXNVAR] = {0.0};
  su2double dTvedUI[MAXNVAR] = {0.0}, dTvedUJ[MAXNVAR] = {0.0};
  su2double eveI[MAXNVAR] = {0.0}, eveJ[MAXNVAR] = {0.0};
  su2double cvveI[MAXNVAR] = {0.0}, cvveJ[MAXNVAR] = {0.0};
  su2double projectGradI[MAXNVAR] = {0.0}, projectGradJ[MAXNVAR] = {0.0};
  su2double gammaI = 0.0, gammaJ = 0.0;

  /*--- Loop over edges and calculate convective fluxes ---*/
  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Retrieve node numbers and pass edge normal to CNumerics ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);

    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    const auto coordI = geometry->nodes->GetCoord(iPoint);
    const auto coordJ = geometry->nodes->GetCoord(jPoint);

    /*--- Get conserved & primitive variables from CVariable ---*/
    auto uI = nodes->GetSolution(iPoint);
    auto uJ = nodes->GetSolution(jPoint);
    auto vI = nodes->GetPrimitive(iPoint);
    auto vJ = nodes->GetPrimitive(jPoint);

    /*--- Set them with or without high order reconstruction using MUSCL strategy. ---*/
    if (!muscl) {
      numerics->SetPrimitive(vI, vJ);
      numerics->SetConservative(uI, uJ);
      numerics->SetdPdU(nodes->GetdPdU(iPoint), nodes->GetdPdU(jPoint));
      numerics->SetdTdU(nodes->GetdTdU(iPoint), nodes->GetdTdU(jPoint));
      numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
      numerics->SetEve(nodes->GetEve(iPoint), nodes->GetEve(jPoint));
      numerics->SetCvve(nodes->GetCvve(iPoint), nodes->GetCvve(jPoint));
      numerics->SetGamma(nodes->GetGamma(iPoint), nodes->GetGamma(jPoint));

    } else {
      /*--- High order reconstruction using MUSCL strategy ---*/
      su2double vectorIj[MAXNDIM] = {0.0};
      GeometryToolbox::Distance(nDim, coordJ, coordI, vectorIj);

      /*--- Retrieve gradient information ---*/
      auto gradientI = nodes->GetGradientReconstruction(iPoint);
      auto gradientJ = nodes->GetGradientReconstruction(jPoint);

      /*--- Set and extract limiters ---*/
      su2double *limiterI = nullptr, *limiterJ = nullptr;

      if (limiter && !vanAlbada) {
        limiterI = nodes->GetLimiterPrimitive(iPoint);
        limiterJ = nodes->GetLimiterPrimitive(jPoint);
      }

      su2double limI = 2.0;
      su2double limJ = 2.0;

      for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++) {
        const su2double vIj = vJ[iVar] - vI[iVar];

        projectGradI[iVar] = MUSCLReconstruction(gradientI[iVar], vectorIj, vIj, kappa, musclRamp);
        projectGradJ[iVar] = MUSCLReconstruction(gradientJ[iVar], vectorIj, vIj, kappa, musclRamp);

        if (limiter) {
          if (vanAlbada) {
            su2double vaLimI = LimiterHelpers<>::VanAlbadaFunction(projectGradI[iVar], vIj, EPS);
            su2double vaLimJ = LimiterHelpers<>::VanAlbadaFunction(projectGradJ[iVar], vIj, EPS);
            limI = min(limI, vaLimI);
            limJ = min(limJ, vaLimJ);
          } else {
            limI = min(limI, limiterI[iVar]);
            limJ = min(limJ, limiterJ[iVar]);
          }
        } else {
          limI = limJ = 1.0;
        }
      }
      su2double limIj = min(limI, limJ);

      for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++) {
        primitiveI[iVar] = vI[iVar] + 0.5 * limIj * projectGradI[iVar];
        primitiveJ[iVar] = vJ[iVar] - 0.5 * limIj * projectGradJ[iVar];
      }

      /*--- Check for non-physical solutions after reconstruction. If found, use the
       cell-average value of the solution. This is a locally 1st order approximation,
       which is typically only active during the start-up of a calculation. ---*/
      bool chkErrI = CheckNonPhys(primitiveI);
      bool chkErrJ = CheckNonPhys(primitiveJ);

      nodes->SetNonPhysical(iPoint, chkErrI);
      nodes->SetNonPhysical(jPoint, chkErrJ);

      /*--- Get updated state, in case the point recovered after the set. ---*/
      chkErrI = nodes->GetNonPhysical(iPoint);
      chkErrJ = nodes->GetNonPhysical(jPoint);

      counterLocal += chkErrI + chkErrJ;

      /*--- Compute Secondary variables in a thermaodynamically consistent way. ---*/
      if (!chkErrI)
        gammaI =
            ComputeConsistentExtrapolation(GetFluidModel(), nSpecies, primitiveI, dPdUI, dTdUI, dTvedUI, eveI, cvveI);
      if (!chkErrJ)
        gammaJ =
            ComputeConsistentExtrapolation(GetFluidModel(), nSpecies, primitiveJ, dPdUJ, dTdUJ, dTvedUJ, eveJ, cvveJ);

      /*--- Recompute Conserved variables if Roe or MSW scheme ---*/
      if ((config->GetKindUpwindFlow() == UPWIND::ROE) || (config->GetKindUpwindFlow() == UPWIND::MSW)) {
        if (!chkErrI) RecomputeConservativeVector(conservedI, primitiveI);
        if (!chkErrJ) RecomputeConservativeVector(conservedJ, primitiveJ);
      }

      /*--- If non-physical, revert to first order ---*/
      numerics->SetConservative(chkErrI ? uI : conservedI, chkErrJ ? uJ : conservedJ);
      numerics->SetPrimitive(chkErrI ? vI : primitiveI, chkErrJ ? vJ : primitiveJ);
      numerics->SetdPdU(chkErrI ? nodes->GetdPdU(iPoint) : dPdUI, chkErrJ ? nodes->GetdPdU(jPoint) : dPdUJ);
      numerics->SetdTdU(chkErrI ? nodes->GetdTdU(iPoint) : dTdUI, chkErrJ ? nodes->GetdTdU(jPoint) : dTdUJ);
      numerics->SetdTvedU(chkErrI ? nodes->GetdTvedU(iPoint) : dTvedUI, chkErrJ ? nodes->GetdTvedU(jPoint) : dTvedUJ);
      numerics->SetEve(chkErrI ? nodes->GetEve(iPoint) : eveI, chkErrJ ? nodes->GetEve(jPoint) : eveJ);
      numerics->SetCvve(chkErrI ? nodes->GetCvve(iPoint) : cvveI, chkErrJ ? nodes->GetCvve(jPoint) : cvveJ);
      numerics->SetGamma(chkErrI ? nodes->GetGamma(iPoint) : gammaI, chkErrJ ? nodes->GetGamma(jPoint) : gammaJ);
    }
    if (config->GetKindUpwindFlow() == UPWIND::AUSMPLUSM)
      numerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(jPoint));

    /*--- Compute the valResidual ---*/
    auto valResidual = numerics->ComputeResidual(config);

    /*--- Check for NaNs before applying the valResidual to the linear system ---*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, valResidual);

    /*--- Update the valResidual and Jacobian ---*/
    if (!err) {
      linSysRes.AddBlock(iPoint, valResidual);
      linSysRes.SubtractBlock(jPoint, valResidual);
      if (implicit) {
        jacobian.UpdateBlocks<true>(iEdge, iPoint, jPoint, valResidual.jacobianI, valResidual.jacobianJ);
      }
    }
  }

  /*--- Warning message about non-physical reconstructions. ---*/
  if ((iMesh == MESH_0) && (config->GetCommLevel() == COMM_FULL)) {
    /*--- Add counter results for all threads. ---*/
    AtomicAdd(counterLocal, errorCounter);

    /*--- Add counter results for all ranks. ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      counterLocal = errorCounter;
      SU2_MPI::Reduce(&counterLocal, &errorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
      config->SetNonphysicalReconstr(errorCounter);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}

su2double CNEMOEulerSolver::ComputeConsistentExtrapolation(CNEMOGas* fluidmodel, unsigned short nSpecies,
                                                           su2double* capV, su2double* dPdU, su2double* dTdU,
                                                           su2double* dTvedU, su2double* eves, su2double* cvves) {
  SU2_ZONE_SCOPED

  // NOTE: TODO - this doesnt compute Cvves/ dPdU,etc.yet

  /*--- Rename index information ---*/
  const unsigned short tIndex = nSpecies;
  const unsigned short tveIndex = nSpecies + 1;

  /*--- Rename density vector ---*/
  vector<su2double> rhos;
  rhos.resize(nSpecies, 0.0);
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    rhos[iSpecies] = capV[iSpecies];
  }

  /*--- Set new fluid state ---*/
  fluidmodel->SetTDStateRhosTTv(rhos, capV[tIndex], capV[tveIndex]);

  /*---Compute the secondary values ---*/
  // This block of code copies a vector to corresponding pointer.
  auto it = eves;
  auto& ref = fluidmodel->ComputeSpeciesEve(capV[tveIndex]);
  for (const auto& v : ref) {
    *it = v;
    ++it;
  }

  const su2double valGamma = fluidmodel->ComputeGamma();

  return valGamma;
}

void CNEMOEulerSolver::RecomputeConservativeVector(su2double* u, const su2double* v) const {
  SU2_ZONE_SCOPED

  /*---Useful variables ---*/
  vector<su2double> rhos;
  rhos.resize(nSpecies, 0.0);

  /*--- Set Indices ---*/
  // TODO: Move these to a general location
  const unsigned short rhoIndex = nodes->GetRhoIndex();
  const unsigned short tIndex = nodes->GetTIndex();
  const unsigned short tveIndex = nodes->GetTveIndex();
  const unsigned short velIndex = nodes->GetVelIndex();

  /*--- Set densities and mass fraction ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    u[iSpecies] = v[iSpecies];
    rhos[iSpecies] = v[iSpecies];
  }

  /*--- Set momentum and compute v^2 ---*/
  su2double sqvel = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    u[nSpecies + iDim] = v[rhoIndex] * v[velIndex + iDim];
    sqvel += v[velIndex + iDim] * v[velIndex + iDim];
  }

  /*--- Set the fluidmodel and recompute energies ---*/
  fluidModel->SetTDStateRhosTTv(rhos, v[tIndex], v[tveIndex]);
  const auto& energies = fluidModel->ComputeMixtureEnergies();

  /*--- Set conservative energies ---*/
  u[nSpecies + nDim] = v[rhoIndex] * (energies[0] + 0.5 * sqvel);
  u[nSpecies + nDim + 1] = v[rhoIndex] * (energies[1]);
}

bool CNEMOEulerSolver::CheckNonPhys(const su2double* v) const {
  SU2_ZONE_SCOPED

  /*--- Set booleans ---*/
  bool nonPhys = false;

  /*--- Set Indices ---*/
  // TODO: Move these to a general location
  const unsigned short rhosIndex = nodes->GetRhosIndex();
  const unsigned short tIndex = nodes->GetTIndex();
  const unsigned short tveIndex = nodes->GetTveIndex();
  const unsigned short pIndex = nodes->GetPIndex();
  const unsigned short aIndex = nodes->GetAIndex();

  /*--- Set temperature clipping values ---*/
  const su2double tmin = 50.0;
  const su2double tmax = 8E4;
  const su2double tvemin = 50.0;
  const su2double tvemax = 8E4;

  /*--- Check whether state makes sense ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    if (v[rhosIndex + iSpecies] < 0.0) nonPhys = true;

  if (v[pIndex] < 0.0) nonPhys = true;

  if (v[tIndex] < tmin || v[tIndex] > tmax) nonPhys = true;

  if (v[tveIndex] < tvemin || v[tveIndex] > tvemax) nonPhys = true;

  if (v[aIndex] < 0.0) nonPhys = true;

  return nonPhys;
}

void CNEMOEulerSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                      unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Assign booleans ---*/
  bool err = false;
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool frozen = config->GetFrozen();
  const bool monoatomic = config->GetMonoatomic();
  const bool axisymm = config->GetAxisymmetric();
  const bool viscous = config->GetViscous();
  const bool rans = (config->GetKindTurbModel() != TurbModel::NONE);

  CNumerics* numerics = numericsContainer.Get(SOURCE_FIRST_TERM);

  /*--- Initialize the error counter ---*/
  unsigned long eAxiLocal = 0;
  unsigned long eChmLocal = 0;
  unsigned long eVibLocal = 0;

  /*--- Initialize the source residual to zero ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) residual[iVar] = 0.0;

  /*--- Preprocess viscous axisymm variables (if necessary) ---*/
  if (axisymm && viscous) {
    ComputeAxisymmetricAuxGradients(geometry, config);
  }

  AD::StartNoSharedReading();

  /*--- loop over interior points ---*/
  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    /*--- Set conserved & primitive variables  ---*/
    numerics->SetConservative(nodes->GetSolution(iPoint), nullptr);
    numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

    /*--- Pass supplementary information to CNumerics ---*/
    numerics->SetdPdU(nodes->GetdPdU(iPoint), nullptr);
    numerics->SetdTdU(nodes->GetdTdU(iPoint), nullptr);
    numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nullptr);
    numerics->SetEve(nodes->GetEve(iPoint), nullptr);
    numerics->SetCvve(nodes->GetCvve(iPoint), nullptr);

    /*--- Set volume of the dual grid cell ---*/
    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));
    numerics->SetCoord(geometry->nodes->GetCoord(iPoint), nullptr);

    /*--- Compute finite rate chemistry ---*/

    if (!monoatomic) {
      if (!frozen) {
        /*--- Compute the non-equilibrium chemistry ---*/
        auto valResidual = numerics->ComputeChemistry(config);

        /*--- Check for errors before applying source to the linear system ---*/
        err = CNumerics::CheckResidualNaNs(implicit, nVar, valResidual);

        /*--- Apply the chemical sources to the linear system ---*/
        if (!err) {
          linSysRes.SubtractBlock(iPoint, valResidual);
          if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
        } else
          eChmLocal++;
      }
    }

    /*--- Compute vibrational energy relaxation ---*/
    /// NOTE: Jacobians don't account for relaxation time derivatives

    if (!monoatomic) {
      auto valResidual = numerics->ComputeVibRelaxation(config);

      /*--- Check for errors before applying source to the linear system ---*/
      err = CNumerics::CheckResidualNaNs(implicit, nVar, valResidual);

      /*--- Apply the vibrational relaxation terms to the linear system ---*/
      if (!err) {
        linSysRes.SubtractBlock(iPoint, valResidual);
        if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
      } else
        eVibLocal++;
    }

    /*--- Compute axisymmetric source terms (if needed) ---*/
    if (axisymm) {
      /*--- If necessary, set variables needed for viscous computation ---*/
      if (viscous) {
        /*--- Set gradient of primitive variables ---*/
        numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nullptr);

        /*--- Set gradient of auxillary variables ---*/
        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

        /*--- Set diffusion coefficient ---*/
        numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint), nullptr);

        /*--- Laminar viscosity ---*/
        numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint), 0.0);

        /*--- Eddy viscosity ---*/
        numerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint), 0.0);

        /*--- Thermal conductivity ---*/
        numerics->SetThermalConductivity(nodes->GetThermalConductivity(iPoint), 0.0);

        /*--- Vib-el. thermal conductivity ---*/
        numerics->SetThermalConductivityVe(nodes->GetThermalConductivityVe(iPoint), 0.0);

        /*--- Set turbulence kinetic energy ---*/
        if (rans) {
          CVariable* turbNodes = solverContainer[TURB_SOL]->GetNodes();
          numerics->SetTurbKineticEnergy(turbNodes->GetSolution(iPoint, 0), 0.0);
        }
      }

      auto valResidual = numerics->ComputeAxisymmetric(config);

      /*--- Check for errors before applying source to the linear system ---*/
      err = CNumerics::CheckResidualNaNs(implicit, nVar, valResidual);

      /*--- Apply the update to the linear system ---*/
      if (!err) {
        linSysRes.AddBlock(iPoint, valResidual);
        if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
      } else
        eAxiLocal++;
    }
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  /*--- Checking for NaN ---*/
  unsigned long eAxiGlobal = eAxiLocal;
  unsigned long eChmGlobal = eChmLocal;
  unsigned long eVibGlobal = eVibLocal;

  // THIS IS NO FUN
  if ((eAxiGlobal != 0) || (eChmGlobal != 0) || (eVibGlobal != 0)) {
    cout << "Warning!! Instances of NaN in the following source terms: " << endl;
    cout << "Axisymmetry: " << eAxiGlobal << endl;
    cout << "Chemical:    " << eChmGlobal << endl;
    cout << "Vib. Relax:  " << eVibGlobal << endl;
  }
}

void CNEMOEulerSolver::ExplicitRKIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                           unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  ExplicitIteration<RUNGE_KUTTA_EXPLICIT>(geometry, solverContainer, config, iRKStep);
}

void CNEMOEulerSolver::ClassicalRK4Iteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                             unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  ExplicitIteration<CLASSICAL_RK4_EXPLICIT>(geometry, solverContainer, config, iRKStep);
}

void CNEMOEulerSolver::ExplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  ExplicitIteration<EULER_EXPLICIT>(geometry, solverContainer, config, 0);
}

void CNEMOEulerSolver::PrepareImplicitIteration(CGeometry* geometry, CSolver**, CConfig* config) {
  SU2_ZONE_SCOPED

  struct DummyPrec {
    const bool active = false;
    FORCEINLINE su2double** operator()(const CConfig*, unsigned long, su2double) const { return nullptr; }
  } precond;

  PrepareImplicitIterationImpl(precond, geometry, config);
}

su2double CNEMOEulerSolver::ComputeUnderRelaxationFactor(unsigned short nSpecies, unsigned short nVar,
                                                         const su2double* valSolution, const su2double* update,
                                                         su2double allowableRatio) {
  su2double localUnderRelaxation = 1.0;
  su2double num = 0.0;
  su2double denom = 0.0;

  for (auto iVar = 0; iVar < nVar; iVar++) {
    /*--- Limit the sum of the species updates relative to the mixture density. ---*/
    if (iVar < nSpecies) {
      num += fabs(update[iVar]);
      denom += fabs(valSolution[iVar]);

      if (iVar == nSpecies - 1) {
        su2double ratio = num / (denom + EPS);
        if (ratio > allowableRatio) {
          localUnderRelaxation = min(allowableRatio / ratio, localUnderRelaxation);
        }
      }
    }

    /*--- Total energy must be checked independently of the species block. ---*/
    if (iVar == nVar - 2) {
      su2double ratio = fabs(update[iVar]) / (fabs(valSolution[iVar]) + EPS);
      if (ratio > allowableRatio) {
        localUnderRelaxation = min(allowableRatio / ratio, localUnderRelaxation);
      }
    }
  }

  /*--- Cancel very small updates to avoid non-realizable states. ---*/
  if (localUnderRelaxation < 1e-10) localUnderRelaxation = 0.0;
  return localUnderRelaxation;
}

void CNEMOEulerSolver::ComputeUnderRelaxationFactor(const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double allowableRatio = config->GetMaxUpdateFractionFlow();
  const unsigned short nSpecies = config->GetnSpecies();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    const su2double localUnderRelaxation = ComputeUnderRelaxationFactor(nSpecies, nVar, nodes->GetSolution(iPoint),
                                                                        linSysSol.GetBlock(iPoint), allowableRatio);
    nodes->SetUnderRelaxation(iPoint, localUnderRelaxation);
  }
  END_SU2_OMP_FOR
}

void CNEMOEulerSolver::SetNondimensionalization(CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  su2double temperatureFreeStream = 0.0, temperatureVeFreeStream = 0.0, mach2VelFreeStream = 0.0,
            modVelFreeStream = 0.0, energyFreeStream = 0.0, modVelFreeStreamND = 0.0, velocityReynolds = 0.0,
            omegaFreeStream = 0.0, omegaFreeStreamND = 0.0, viscosityFreeStream = 0.0, densityFreeStream = 0.0,
            pressureFreeStream = 0.0, tkeFreeStream = 0.0, lengthRef = 0.0, densityRef = 0.0, pressureRef = 0.0,
            velocityRef = 0.0, temperatureRef = 0.0, temperatureVeRef = 0.0, timeRef = 0.0, omegaRef = 0.0,
            forceRef = 0.0, gasConstantRef = 0.0, viscosityRef = 0.0, conductivityRef = 0.0, energyRef = 0.0,
            pressureFreeStreamND = 0.0, energyFreeStreamND = 0.0, temperatureFreeStreamND = 0.0,
            temperatureVeFreeStreamND = 0.0, gasConstantND = 0.0, viscosityFreeStreamND = 0.0, sqvel = 0.0,
            tkeFreeStreamND = 0.0, totalUnstTimeND = 0.0, deltaUnstTimeND = 0.0, soundspeed = 0.0, gasConstantInf = 0.0,
            froude = 0.0, densityFreeStreamND = 0.0, heatFluxRef = 0.0;

  su2double velocityFreeStreamND[3] = {0.0, 0.0, 0.0};

  /*--- Local variables ---*/
  const su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  const su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  const su2double mach = config->GetMach();

  const bool unsteady = (config->GetTimeMarching() != TimeMarching::STEADY);
  const bool viscous = config->GetViscous();
  const bool gravity = config->GetGravityForce();
  const bool turbulent = false;
  const bool tkeNeeded = ((turbulent) && (config->GetKindTurbModel() == TurbModel::SST));
  const bool reynoldsInit = (config->GetKindInitOption() == REYNOLDS);

  /*--- The dimensional viscosity is needed to determine the free-stream conditions.
        To accomplish this, simply set the non-dimensional coefficients to the
        dimensional ones. This will be overruled later.---*/

  config->SetTemperatureRef(1.0);
  config->SetViscosityRef(1.0);
  config->SetConductivityRef(1.0);

  /*--- Instatiate the fluid model ---*/
  switch (config->GetKindFluidModel()) {
    case MUTATIONPP:
#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)
      fluidModel = new CMutationTCLib(config, nDim);
#else
      SU2_MPI::Error(string("Either 1) Mutation++ has not been configured/compiled (add '-Denable-mpp=true' to your "
                            "meson string) or 2) CODI must be deactivated since it is not compatible with Mutation++."),
                     CURRENT_FUNCTION);
#endif
      break;
    case SU2_NONEQ:
      fluidModel = new CSU2TCLib(config, nDim, viscous);
      break;
  }

  /*--- Compute the Free Stream Pressure, Temperatrue, and Density ---*/
  pressureFreeStream = config->GetPressureFreeStream();
  temperatureFreeStream = config->GetTemperatureFreeStream();
  temperatureVeFreeStream = config->GetTemperatureVeFreeStream();

  /*---                                     ---*/
  /*--- Compressible non dimensionalization ---*/
  /*---                                     ---*/

  /*--- Set mixture state based on pressure, mass fractions and temperatures ---*/
  fluidModel->SetTDStatePTTv(pressureFreeStream, massFracInf, temperatureFreeStream, temperatureVeFreeStream);

  /*--- Compute Gas Constant ---*/
  gasConstantInf = fluidModel->ComputeGasConstant();
  config->SetGasConstant(gasConstantInf);

  /*--- Compute the freestream density, soundspeed ---*/
  densityFreeStream = fluidModel->GetDensity();
  soundspeed = fluidModel->ComputeSoundSpeed();
  gamma = fluidModel->ComputeGamma();

  /*--- Compute the Free Stream velocity, using the mach number ---*/
  if (nDim == 2) {
    config->GetVelocityFreeStream()[0] = cos(alpha) * mach * soundspeed;
    config->GetVelocityFreeStream()[1] = sin(alpha) * mach * soundspeed;
  }
  if (nDim == 3) {
    config->GetVelocityFreeStream()[0] = cos(alpha) * cos(beta) * mach * soundspeed;
    config->GetVelocityFreeStream()[1] = sin(beta) * mach * soundspeed;
    config->GetVelocityFreeStream()[2] = sin(alpha) * cos(beta) * mach * soundspeed;
  }

  /*--- Compute the modulus of the free stream velocity ---*/
  modVelFreeStream = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    modVelFreeStream += config->GetVelocityFreeStream()[iDim] * config->GetVelocityFreeStream()[iDim];
  }
  sqvel = modVelFreeStream;
  modVelFreeStream = sqrt(modVelFreeStream);
  config->SetModVelFreeStream(modVelFreeStream);

  /*--- Calculate energies ---*/
  const auto& energies = fluidModel->ComputeMixtureEnergies();

  /*--- Viscous initialization ---*/
  if (viscous) {
    /*--- First, check if there is mesh motion. If yes, use the mach
         number relative to the body to initialize the flow. ---*/

    if (dynamicGrid)
      velocityReynolds = config->GetMachMotion() * mach2VelFreeStream;
    else
      velocityReynolds = modVelFreeStream;

    if (!reynoldsInit) {
      /*--- Thermodynamics quantities based initialization ---*/
      viscosityFreeStream = fluidModel->GetViscosity();
      energyFreeStream = energies[0] + 0.5 * sqvel;

    } else {
      /*--- reynolds based initialization not present in NEMO ---*/
      SU2_MPI::Error(
          "Only thermodynamics quantities based initialization: set pressure, temperatures and flag INIT_OPTION= "
          "TD_CONDITIONS.",
          CURRENT_FUNCTION);
    }

    config->SetViscosityFreeStream(viscosityFreeStream);

    /*--- Compute reynolds number ---*/
    const su2double reynolds =
        (densityFreeStream * velocityReynolds * config->GetLengthReynolds()) / viscosityFreeStream;
    config->SetReynolds(reynolds);

    /*--- Turbulence kinetic energy ---*/
    tkeFreeStream = 3.0 / 2.0 *
                    (modVelFreeStream * modVelFreeStream * config->GetTurbulenceIntensityFreeStream() *
                     config->GetTurbulenceIntensityFreeStream());

  } else {
    /*--- For inviscid flow, energy is calculated from the specified
       FreeStream quantities using the proper gas law. ---*/
    energyFreeStream = energies[0] + 0.5 * sqvel;
  }

  config->SetDensityFreeStream(densityFreeStream);

  /*-- Compute the freestream energy. ---*/
  if (tkeNeeded) {
    energyFreeStream += tkeFreeStream;
  };
  config->SetEnergyFreeStream(energyFreeStream);

  /*--- Compute non dimensional quantities. By definition,
     Lref is one because we have converted the grid to meters. ---*/

  if (config->GetRefNonDim() == DIMENSIONAL) {
    pressureRef = 1.0;
    densityRef = 1.0;
    temperatureRef = 1.0;
    temperatureVeRef = 1.0;
  } else if (config->GetRefNonDim() == FREESTREAM_PRESS_EQ_ONE) {
    pressureRef = pressureFreeStream;            // pressureFreeStream = 1.0
    densityRef = densityFreeStream;              // densityFreeStream = 1.0
    temperatureRef = temperatureFreeStream;      // temperatureFreeStream = 1.0
    temperatureVeRef = temperatureVeFreeStream;  // temperatureVeFreeStream = 1.0
  } else if (config->GetRefNonDim() == FREESTREAM_VEL_EQ_MACH) {
    pressureRef = gamma * pressureFreeStream;    // pressureFreeStream = 1.0/Gamma
    densityRef = densityFreeStream;              // densityFreeStream = 1.0
    temperatureRef = temperatureFreeStream;      // Temp_FreeStream = 1.0
    temperatureVeRef = temperatureVeFreeStream;  // Temp_ve_FreeStream = 1.0
  } else if (config->GetRefNonDim() == FREESTREAM_VEL_EQ_ONE) {
    pressureRef = mach * mach * gamma * pressureFreeStream;  // pressureFreeStream = 1.0/(Gamma*(M_inf)^2)
    densityRef = densityFreeStream;                          // densityFreeStream = 1.0
    temperatureRef = temperatureFreeStream;                  // Temp_FreeStream = 1.0
    temperatureVeRef = temperatureVeFreeStream;              // Temp_ve_FreeStream = 1.0
  }
  config->SetPressureRef(pressureRef);
  config->SetDensityRef(densityRef);
  config->SetTemperatureRef(temperatureRef);
  config->SetTemperatureVeRef(temperatureVeRef);

  lengthRef = 1.0;
  config->SetLengthRef(lengthRef);
  velocityRef = sqrt(config->GetPressureRef() / config->GetDensityRef());
  config->SetVelocityRef(velocityRef);
  timeRef = lengthRef / velocityRef;
  config->SetTimeRef(timeRef);
  omegaRef = velocityRef / lengthRef;
  config->SetOmegaRef(omegaRef);
  forceRef = config->GetDensityRef() * velocityRef * velocityRef * lengthRef * lengthRef;
  config->SetForceRef(forceRef);
  heatFluxRef = densityRef * velocityRef * velocityRef * velocityRef;
  config->SetHeatFluxRef(heatFluxRef);
  gasConstantRef = velocityRef * velocityRef / config->GetTemperatureRef();
  config->SetGasConstantRef(gasConstantRef);
  viscosityRef = config->GetDensityRef() * velocityRef * lengthRef;
  config->SetViscosityRef(viscosityRef);
  conductivityRef = viscosityRef * gasConstantRef;
  config->SetConductivityRef(conductivityRef);
  froude = modVelFreeStream / sqrt(STANDARD_GRAVITY * lengthRef);
  config->SetFroude(froude);

  /*--- Divide by reference values, to compute the non-dimensional free-stream values ---*/

  pressureFreeStreamND = pressureFreeStream / config->GetPressureRef();
  config->SetPressureFreeStreamND(pressureFreeStreamND);
  densityFreeStreamND = densityFreeStream / config->GetDensityRef();
  config->SetDensityFreeStreamND(densityFreeStreamND);

  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    velocityFreeStreamND[iDim] = config->GetVelocityFreeStream()[iDim] / velocityRef;
    config->SetVelocityFreeStreamND(velocityFreeStreamND[iDim], iDim);
  }

  temperatureFreeStreamND = temperatureFreeStream / config->GetTemperatureRef();
  config->SetTemperatureFreeStreamND(temperatureFreeStreamND);
  temperatureVeFreeStreamND = temperatureVeFreeStream / config->GetTemperatureVeRef();
  config->SetTemperatureVeFreeStreamND(temperatureVeFreeStreamND);
  gasConstantND = config->GetGasConstant() / gasConstantRef;
  config->SetGasConstantND(gasConstantND);

  modVelFreeStreamND = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++)
    modVelFreeStreamND += velocityFreeStreamND[iDim] * velocityFreeStreamND[iDim];
  modVelFreeStreamND = sqrt(modVelFreeStreamND);
  config->SetModVelFreeStreamND(modVelFreeStreamND);

  viscosityFreeStreamND = viscosityFreeStream / viscosityRef;
  config->SetViscosityFreeStreamND(viscosityFreeStreamND);

  tkeFreeStream = 3.0 / 2.0 *
                  (modVelFreeStream * modVelFreeStream * config->GetTurbulenceIntensityFreeStream() *
                   config->GetTurbulenceIntensityFreeStream());
  config->SetTkeFreeStream(tkeFreeStream);

  tkeFreeStreamND = 3.0 / 2.0 *
                    (modVelFreeStreamND * modVelFreeStreamND * config->GetTurbulenceIntensityFreeStream() *
                     config->GetTurbulenceIntensityFreeStream());
  config->SetTkeFreeStreamND(tkeFreeStreamND);

  omegaFreeStream =
      densityFreeStream * tkeFreeStream / max(viscosityFreeStream * config->GetTurb2LamViscRatioFreeStream(), EPS);
  config->SetOmegaFreeStream(omegaFreeStream);

  omegaFreeStreamND = densityFreeStreamND * tkeFreeStreamND /
                      max(viscosityFreeStreamND * config->GetTurb2LamViscRatioFreeStream(), EPS);
  config->SetOmegaFreeStreamND(omegaFreeStreamND);

  /*--- Initialize the dimensionless Fluid Model that will be used to solve the dimensionless problem ---*/

  energyFreeStreamND = energies[0] + 0.5 * modVelFreeStreamND * modVelFreeStreamND;

  if (tkeNeeded) {
    energyFreeStreamND += tkeFreeStreamND;
  };
  config->SetEnergyFreeStreamND(energyFreeStreamND);

  energyRef = energyFreeStream / energyFreeStreamND;
  config->SetEnergyRef(energyRef);

  totalUnstTimeND = config->GetTotalUnstTime() / timeRef;
  config->SetTotalUnstTimeND(totalUnstTimeND);
  deltaUnstTimeND = config->GetDeltaUnstTime() / timeRef;
  config->SetDeltaUnstTimeND(deltaUnstTimeND);

  /*--- Write output to the console if this is the master node and first domain ---*/

  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
    cout.precision(6);

    if (viscous) {
      if (reynoldsInit) {
        cout << "Viscous flow: Computing pressure using the equation of state for multi-species and multi-temperatures"
             << endl;
        cout << "based on the free-stream temperatures and a density computed" << endl;
        cout << "from the Reynolds number." << endl;
      } else {
        cout << "Viscous flow: Computing density using the equation of state for multi-species and multi-temperatures"
             << endl;
        cout << "based on the free-stream temperatures and pressure." << endl;
      }
    } else {
      cout << "Inviscid flow: Computing density based on free-stream" << endl;
      cout << "and pressure using the the equation of state for multi-species and multi-temperatures." << endl;
    }

    if (dynamicGrid)
      cout << "Force coefficients computed using MACH_MOTION." << endl;
    else
      cout << "Force coefficients computed using free-stream values." << endl;

    stringstream nonDimTableOut, modelTableOut;
    stringstream unit;

    cout << endl;
    PrintingToolbox::CTablePrinter modelTable(&modelTableOut);
    modelTableOut << "-- Models:" << endl;

    modelTable.AddColumn("Mixture", 25);
    modelTable.AddColumn("Fluid Model", 25);
    modelTable.AddColumn("Transport Model", 25);
    modelTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
    modelTable.PrintHeader();

    PrintingToolbox::CTablePrinter nonDimTable(&nonDimTableOut);
    nonDimTable.AddColumn("Name", 22);
    nonDimTable.AddColumn("Dim. value", 14);
    nonDimTable.AddColumn("Ref. value", 14);
    nonDimTable.AddColumn("Unit", 10);
    nonDimTable.AddColumn("Non-dim. value", 14);
    nonDimTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);

    nonDimTableOut << "-- Fluid properties:" << endl;

    nonDimTable.PrintHeader();

    if (config->GetSystemMeasurements() == SI)
      unit << "N.m/kg.K";
    else if (config->GetSystemMeasurements() == US)
      unit << "lbf.ft/slug.R";
    nonDimTable << "Gas Constant" << config->GetGasConstant() << config->GetGasConstantRef() << unit.str()
                << config->GetGasConstantND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "N.m/kg.K";
    else if (config->GetSystemMeasurements() == US)
      unit << "lbf.ft/slug.R";
    nonDimTable << "Spec. Heat Ratio"
                << "-"
                << "-"
                << "-" << gamma;
    unit.str("");

    modelTable << config->GetGasModel();

    switch (config->GetKindFluidModel()) {
      case SU2_NONEQ:
        modelTable << "SU2 NonEq";
        break;
      case MUTATIONPP:
        modelTable << "Mutation++ NonEq";
        break;
    }

    if (viscous) {
      switch (config->GetKindTransCoeffModel()) {
        case TRANSCOEFFMODEL::SUTHERLAND:
          modelTable << "Sutherland + WBE";
          nonDimTable.PrintFooter();
          break;

        case TRANSCOEFFMODEL::WILKE:
          modelTable << "Wilke-Blottner-Eucken";
          nonDimTable.PrintFooter();
          break;

        case TRANSCOEFFMODEL::GUPTAYOS:
          modelTable << "Gupta-Yos";
          nonDimTable.PrintFooter();
          break;

        case TRANSCOEFFMODEL::CHAPMANN_ENSKOG:
          modelTable << "CHAPMANN-ENSKOG_LDLT";
          nonDimTable.PrintFooter();
          break;

        default:
          break;
      }
    } else {
      modelTable << "-";
    }

    nonDimTable.PrintFooter();
    nonDimTableOut << "-- Initial and free-stream conditions:" << endl;
    nonDimTable.PrintHeader();

    if (config->GetSystemMeasurements() == SI)
      unit << "Pa";
    else if (config->GetSystemMeasurements() == US)
      unit << "psf";
    nonDimTable << "Static Pressure" << config->GetPressureFreeStream() << config->GetPressureRef() << unit.str()
                << config->GetPressureFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "kg/m^3";
    else if (config->GetSystemMeasurements() == US)
      unit << "slug/ft^3";
    nonDimTable << "Density" << config->GetDensityFreeStream() << config->GetDensityRef() << unit.str()
                << config->GetDensityFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "K";
    else if (config->GetSystemMeasurements() == US)
      unit << "R";
    nonDimTable << " T-R Temperature" << config->GetTemperatureFreeStream() << config->GetTemperatureRef() << unit.str()
                << config->GetTemperatureFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "K";
    else if (config->GetSystemMeasurements() == US)
      unit << "R";
    nonDimTable << " V-E Temperature" << config->GetTemperatureVeFreeStream() << config->GetTemperatureVeRef()
                << unit.str() << config->GetTemperatureVeFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "m^2/s^2";
    else if (config->GetSystemMeasurements() == US)
      unit << "ft^2/s^2";
    nonDimTable << "Total Energy" << config->GetEnergyFreeStream() << config->GetEnergyRef() << unit.str()
                << config->GetEnergyFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "m/s";
    else if (config->GetSystemMeasurements() == US)
      unit << "ft/s";
    nonDimTable << "Velocity-X" << config->GetVelocityFreeStream()[0] << config->GetVelocityRef() << unit.str()
                << config->GetVelocityFreeStreamND()[0];
    nonDimTable << "Velocity-Y" << config->GetVelocityFreeStream()[1] << config->GetVelocityRef() << unit.str()
                << config->GetVelocityFreeStreamND()[1];
    if (nDim == 3) {
      nonDimTable << "Velocity-Z" << config->GetVelocityFreeStream()[2] << config->GetVelocityRef() << unit.str()
                  << config->GetVelocityFreeStreamND()[2];
    }
    nonDimTable << "Velocity Magnitude" << config->GetModVelFreeStream() << config->GetVelocityRef() << unit.str()
                << config->GetModVelFreeStreamND();
    unit.str("");

    if (viscous) {
      nonDimTable.PrintFooter();
      if (config->GetSystemMeasurements() == SI)
        unit << "N.s/m^2";
      else if (config->GetSystemMeasurements() == US)
        unit << "lbf.s/ft^2";
      nonDimTable << "Viscosity" << config->GetViscosityFreeStream() << config->GetViscosityRef() << unit.str()
                  << config->GetViscosityFreeStreamND();
      unit.str("");
      if (turbulent) {
        if (config->GetSystemMeasurements() == SI)
          unit << "m^2/s^2";
        else if (config->GetSystemMeasurements() == US)
          unit << "ft^2/s^2";
        nonDimTable << "Turb. Kin. Energy" << config->GetTkeFreeStream()
                    << config->GetTkeFreeStream() / config->GetTkeFreeStreamND() << unit.str()
                    << config->GetTkeFreeStreamND();
        unit.str("");
        if (config->GetSystemMeasurements() == SI)
          unit << "1/s";
        else if (config->GetSystemMeasurements() == US)
          unit << "1/s";
        nonDimTable << "Spec. Dissipation" << config->GetOmegaFreeStream()
                    << config->GetOmegaFreeStream() / config->GetOmegaFreeStreamND() << unit.str()
                    << config->GetOmegaFreeStreamND();
        unit.str("");
      }
    }

    nonDimTable.PrintFooter();
    nonDimTable << "Mach Number"
                << "-"
                << "-"
                << "-" << config->GetMach();
    if (viscous) {
      nonDimTable << "Reynolds Number"
                  << "-"
                  << "-"
                  << "-" << config->GetReynolds();
    }
    if (gravity) {
      nonDimTable << "Froude Number"
                  << "-"
                  << "-"
                  << "-" << froude;
      nonDimTable << "Wave Length"
                  << "-"
                  << "-"
                  << "-" << 2.0 * PI_NUMBER * froude * froude;
    }
    nonDimTable.PrintFooter();
    modelTable.PrintFooter();

    if (unsteady) {
      nonDimTableOut << "-- Unsteady conditions" << endl;
      nonDimTable.PrintHeader();
      nonDimTable << "Total Time" << config->GetMaxTime() << config->GetTimeRef() << "s"
                  << config->GetMaxTime() / config->GetTimeRef();
      unit.str("");
      nonDimTable << "Time Step" << config->GetTimeStep() << config->GetTimeRef() << "s"
                  << config->GetDeltaUnstTimeND();
      unit.str("");
      nonDimTable.PrintFooter();
    }

    cout << modelTableOut.str();
    cout << nonDimTableOut.str();
  }
}

void CNEMOEulerSolver::SetReferenceValues(const CConfig& config) {
  SU2_ZONE_SCOPED

  dynamicPressureRef = 0.5 * densityInf * GeometryToolbox::SquaredNorm(nDim, velocityInf);

  if (dynamicPressureRef < EPS) {
    dynamicPressureRef = 1.0;
  }

  aeroCoeffForceRef = dynamicPressureRef * config.GetRefArea();
}

void CNEMOEulerSolver::BCSymPlane(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- Allocate the necessary vector structures ---*/
  su2double normal[MAXNDIM] = {0.0}, unitNormal[MAXNDIM] = {0.0};

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Loop over all the vertices on this boundary (marker) ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negative for outward convention) ---*/
      geometry->vertex[marker][iVertex]->GetNormal(normal);

      /*--- Calculate parameters from the geometry ---*/
      const su2double area = GeometryToolbox::Norm(nDim, normal);

      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        unitNormal[iDim] = -normal[iDim] / area;
      }

      /*--- Retrieve the pressure on the vertex ---*/
      const su2double p = nodes->GetPressure(iPoint);

      /*--- Apply the flow-tangency b.c. to the convective flux ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) residual[iSpecies] = 0.0;
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        residual[nSpecies + iDim] = p * unitNormal[iDim] * area;
      }
      residual[nSpecies + nDim] = 0.0;
      residual[nSpecies + nDim + 1] = 0.0;

      /*--- Add value to the residual ---*/
      linSysRes.AddBlock(iPoint, residual);

      /*--- If using implicit time-stepping, calculate b.c. contribution to Jacobian ---*/
      if (implicit) {
        /*--- Allocate arrays needed for implicit solver ---*/
        su2double velocity[MAXNDIM] = {0.0};

        /*--- Get species molar mass ---*/
        auto& ms = fluidModel->GetSpeciesMolarMass();

        /*--- Initialize Jacobian ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++)
          for (auto jVar = 0ul; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;

        /*--- Calculate state i ---*/
        const su2double rho = nodes->GetDensity(iPoint);
        const su2double rhoE = nodes->GetSolution(iPoint, nSpecies + nDim);
        const su2double rhoEve = nodes->GetSolution(iPoint, nSpecies + nDim + 1);
        const auto dPdU = nodes->GetdPdU(iPoint);
        for (auto iDim = 0ul; iDim < nDim; iDim++) velocity[iDim] = nodes->GetVelocity(iPoint, iDim);

        su2double conc = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          const su2double cs = nodes->GetMassFraction(iPoint, iSpecies);
          conc += cs * rho / ms[iSpecies];

          for (auto iDim = 0ul; iDim < nDim; iDim++) {
            jacobianI[nSpecies + iDim][iSpecies] = dPdU[iSpecies] * unitNormal[iDim];
            jacobianI[iSpecies][nSpecies + iDim] = cs * unitNormal[iDim];
          }
        }

        for (auto iDim = 0ul; iDim < nDim; iDim++) {
          for (auto jDim = 0ul; jDim < nDim; jDim++) {
            jacobianI[nSpecies + iDim][nSpecies + jDim] =
                velocity[iDim] * unitNormal[jDim] + dPdU[nSpecies + jDim] * unitNormal[iDim];
          }
          jacobianI[nSpecies + iDim][nSpecies + nDim] = dPdU[nSpecies + nDim] * unitNormal[iDim];
          jacobianI[nSpecies + iDim][nSpecies + nDim + 1] = dPdU[nSpecies + nDim + 1] * unitNormal[iDim];

          jacobianI[nSpecies + nDim][nSpecies + iDim] = (rhoE + p) / rho * unitNormal[iDim];
          jacobianI[nSpecies + nDim + 1][nSpecies + iDim] = rhoEve / rho * unitNormal[iDim];
        }

        /*--- Integrate over the dual-grid area ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++)
          for (auto jVar = 0ul; jVar < nVar; jVar++) jacobianI[iVar][jVar] = jacobianI[iVar][jVar] * area;

        /*--- Apply the contribution to the system ---*/
        jacobian.AddBlock2Diag(iPoint, jacobianI);
      }
    }
  }
}

void CNEMOEulerSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  /*--- Allocate arrays ---*/
  su2double normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary (marker) ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Retrieve index of the closest interior node ---*/
      const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();  // only used for implicit

      /*--- Pass boundary node normal to CNumerics ---*/
      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (auto iDim = 0ul; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Pass conserved & primitive variables to CNumerics ---*/
      convNumerics->SetConservative(nodes->GetSolution(iPoint), nodeInfty->GetSolution(0));
      convNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodeInfty->GetPrimitive(0));

      /*--- Pass supplementary information to CNumerics ---*/
      convNumerics->SetdPdU(nodes->GetdPdU(iPoint), nodeInfty->GetdPdU(0));
      convNumerics->SetdTdU(nodes->GetdTdU(iPoint), nodeInfty->GetdTdU(0));
      convNumerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodeInfty->GetdTvedU(0));
      convNumerics->SetEve(nodes->GetEve(iPoint), nodeInfty->GetEve(0));
      convNumerics->SetCvve(nodes->GetCvve(iPoint), nodeInfty->GetCvve(0));
      convNumerics->SetGamma(nodes->GetGamma(iPoint), nodeInfty->GetGamma(0));
      if (config->GetKindUpwindFlow() == UPWIND::AUSMPLUSM)
        convNumerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(iPoint));

      /*--- Compute the convective valResidual (and Jacobian) ---*/
      // Note: This uses the specified boundary num. method specified in
      // driver_structure.cpp
      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Apply contribution to the linear system ---*/
      linSysRes.AddBlock(iPoint, valResidual);

      const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      /*--- Viscous contribution ---*/
      const bool viscous = config->GetViscous();
      if (viscous) {
        su2double coordReflected[MAXNDIM];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetNormal(normal);

        /*--- Primitive variables, and gradient ---*/
        viscNumerics->SetConservative(nodes->GetSolution(iPoint), nodeInfty->GetSolution(0));
        viscNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodeInfty->GetPrimitive(0));
        viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodeInfty->GetGradientPrimitive(0));

        /*--- Pass supplementary information to CNumerics ---*/
        viscNumerics->SetdPdU(nodes->GetdPdU(iPoint), nodeInfty->GetdPdU(0));
        viscNumerics->SetdTdU(nodes->GetdTdU(iPoint), nodeInfty->GetdTdU(0));
        viscNumerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodeInfty->GetdTvedU(0));
        viscNumerics->SetEve(nodes->GetEve(iPoint), nodeInfty->GetEve(0));
        viscNumerics->SetCvve(nodes->GetCvve(iPoint), nodeInfty->GetCvve(0));

        /*--- Species diffusion coefficients ---*/
        viscNumerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint), nodes->GetDiffusionCoeff(iPoint));

        /*--- Laminar viscosity ---*/
        viscNumerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint), nodes->GetLaminarViscosity(iPoint));

        /*--- Eddy viscosity ---*/
        viscNumerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint), nodes->GetEddyViscosity(iPoint));

        /*--- Thermal conductivity ---*/
        viscNumerics->SetThermalConductivity(nodes->GetThermalConductivity(iPoint),
                                             nodes->GetThermalConductivity(iPoint));

        /*--- Vib-el. thermal conductivity ---*/
        viscNumerics->SetThermalConductivityVe(nodes->GetThermalConductivityVe(iPoint),
                                               nodes->GetThermalConductivityVe(iPoint));

        /*--- Compute and update valResidual ---*/
        auto valResidual = viscNumerics->ComputeResidual(config);

        linSysRes.SubtractBlock(iPoint, valResidual);
        if (implicit) {
          jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
        }
      }
    }
  }
}

void CNEMOEulerSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  SU2_MPI::Error("BC_INLET: Not operational in NEMO.", CURRENT_FUNCTION);

  unsigned short rhoIndex, nSpecies;

  su2double tTotal, pTotal, velocity[3], velocity2, hTotal, temperature, riemann, pressure, density, energy, mach2,
      soundSpeed2, soundSpeedTotal2, velMag, alpha, aa, bb, cc, dd, area, unitNormal[3] = {0.0};

  su2double flowDir[MAXNDIM] = {};
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  bool valDynamicGrid = config->GetGridMovement();
  su2double twoGammaM1 = 2.0 / gammaMinusOne;
  su2double gasConstant = config->GetGasConstantND();
  InletType kindInlet = config->GetKindInlet();

  auto* uDomain = new su2double[nVar];
  auto* uInlet = new su2double[nVar];
  auto* vDomain = new su2double[nPrimVar];
  auto* vInlet = new su2double[nPrimVar];
  auto* normal = new su2double[nDim];

  nSpecies = config->GetnSpecies();
  auto* specDensity = new su2double[nSpecies];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    specDensity[iSpecies] = 0.0; /*--- To avoid a compiler warning. ---*/

  rhoIndex = nodes->GetRhoIndex();

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/
      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (auto iDim = 0ul; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);

      for (auto iDim = 0ul; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Retrieve solution at this boundary node ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) uDomain[iVar] = nodes->GetSolution(iPoint, iVar);
      for (auto iVar = 0ul; iVar < nPrimVar; iVar++) vDomain[iVar] = nodes->GetPrimitive(iPoint, iVar);

      const su2double* dir = inletFlowDir[marker][iVertex];
      const su2double mag = GeometryToolbox::Norm(nDim, dir);
      if (config->GetInletUseNormal()) {
        for (auto iDim = 0u; iDim < nDim; iDim++) flowDir[iDim] = -unitNormal[iDim];
      } else {
        for (auto iDim = 0u; iDim < nDim; iDim++) flowDir[iDim] = dir[iDim] / mag;
      }

      /*--- Build the fictitious intlet state based on characteristics ---*/

      /*--- Subsonic inflow: there is one outgoing characteristic (u-c),
       therefore we can specify all but one state variable at the inlet.
       The outgoing riemann invariant provides the final piece of info.
       Adapted from an original implementation in the Stanford University
       multi-block (SUmb) solver in the routine bcSubsonicInflow.f90
       written by Edwin van der Weide, last modified 04-20-2009. ---*/

      switch (kindInlet) {
        /*--- Total properties have been specified at the inlet. ---*/
        case InletType::TOTAL_CONDITIONS:

          /*--- Retrieve the specified total conditions for this inlet. ---*/
          pTotal = inletPtotal[marker][iVertex];
          tTotal = inletTtotal[marker][iVertex];

          /*--- Non-dim. the inputs if necessary. ---*/
          pTotal /= config->GetPressureRef();
          tTotal /= config->GetTemperatureRef();

          /*--- Store primitives and set some variables for clarity. ---*/
          density = vDomain[rhoIndex];
          for (auto iDim = 0ul; iDim < nDim; iDim++) velocity[iDim] = uDomain[nSpecies + iDim] / density;

          velocity2 = GeometryToolbox::SquaredNorm(nDim, velocity);
          energy = uDomain[nVar - 2] / density;
          pressure = gammaMinusOne * density * (energy - 0.5 * velocity2);
          hTotal = (gamma * gasConstant / gammaMinusOne) * tTotal;
          soundSpeed2 = gamma * pressure / density;

          /*--- Compute the acoustic riemann invariant that is extrapolated
             from the domain interior. ---*/
          riemann = 2.0 * sqrt(soundSpeed2) / gammaMinusOne;
          for (auto iDim = 0ul; iDim < nDim; iDim++) riemann += velocity[iDim] * unitNormal[iDim];

          /*--- Total speed of sound ---*/
          soundSpeedTotal2 = gammaMinusOne * (hTotal - (energy + pressure / density) + 0.5 * velocity2) + soundSpeed2;

          /*--- Dot product of normal and flow direction. This should
             be negative due to outward facing boundary normal convention. ---*/
          alpha = GeometryToolbox::DotProduct(nDim, unitNormal, flowDir);

          /*--- Coefficients in the quadratic equation for the velocity ---*/
          aa = 1.0 + 0.5 * gammaMinusOne * alpha * alpha;
          bb = -1.0 * gammaMinusOne * alpha * riemann;
          cc = 0.5 * gammaMinusOne * riemann * riemann - 2.0 * soundSpeedTotal2 / gammaMinusOne;

          /*--- Solve quadratic equation for velocity magnitude. Value must
             be positive, so the choice of root is clear. ---*/
          dd = bb * bb - 4.0 * aa * cc;
          dd = sqrt(max(0.0, dd));
          velMag = (-bb + dd) / (2.0 * aa);
          velMag = max(0.0, velMag);
          velocity2 = velMag * velMag;

          /*--- Compute speed of sound from total speed of sound eqn. ---*/
          soundSpeed2 = soundSpeedTotal2 - 0.5 * gammaMinusOne * velocity2;

          /*--- Mach squared (cut between 0-1), use to adapt velocity ---*/
          mach2 = velocity2 / soundSpeed2;
          mach2 = min(1.0, mach2);
          velocity2 = mach2 * soundSpeed2;
          velMag = sqrt(velocity2);
          soundSpeed2 = soundSpeedTotal2 - 0.5 * gammaMinusOne * velocity2;

          /*--- Compute new velocity vector at the inlet ---*/
          for (auto iDim = 0ul; iDim < nDim; iDim++) velocity[iDim] = velMag * flowDir[iDim];

          /*--- Static temperature from the speed of sound relation ---*/
          temperature = soundSpeed2 / (gamma * gasConstant);
          // NEED TVE AS WELL

          /*--- Static pressure using isentropic relation at a point ---*/
          pressure = pTotal * pow((temperature / tTotal), gamma / gammaMinusOne);

          /*--- density at the inlet from the gas law ---*/
          density = pressure / (gasConstant * temperature);
          // NEED SPECIES DENSITIES

          /*--- Using pressure, density, & velocity, compute the energy ---*/
          energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
          // NEED EVE AS WELL

          /*--- Conservative variables, using the derived quantities ---*/
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) uInlet[iSpecies] = specDensity[iSpecies];
          for (auto iDim = 0ul; iDim < nDim; iDim++) uInlet[nSpecies + iDim] = velocity[iDim] * density;
          uInlet[nVar - 2] = energy * density;
          // uInlet[nVar-1]=Eve

          /*--- Primitive variables, using the derived quantities ---*/
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) vInlet[iSpecies] = specDensity[iSpecies];
          vInlet[nSpecies] = temperature;
          // vInlet[nSpecies+1] = Tve
          for (auto iDim = 0ul; iDim < nDim; iDim++) vInlet[nSpecies + 2] = velocity[iDim];
          vInlet[nSpecies + nDim + 2] = pressure;
          vInlet[rhoIndex] = density;
          // vInlet[H_INDEX] = H;
          // vInlet[A_INDEX] = A;
          // vInlet[RHO_CVTR_INDEX] = rcvtr;
          // vInlet[RHO_CVVE_INDEX] = rcvve;

          break;

        /*--- Mass flow has been specified at the inlet. ---*/
        case InletType::MASS_FLOW:

          /*--- Retrieve the specified mass flow for the inlet. ---*/
          velMag = inletPtotal[marker][iVertex];
          density = inletTtotal[marker][iVertex];

          /*--- Non-dim. the inputs if necessary. ---*/
          density /= config->GetDensityRef();
          velMag /= config->GetVelocityRef();

          /*--- Get primitives from current inlet state. ---*/
          for (auto iDim = 0ul; iDim < nDim; iDim++) velocity[iDim] = nodes->GetVelocity(iPoint, iDim);
          pressure = nodes->GetPressure(iPoint);
          soundSpeed2 = gamma * pressure / uDomain[0];

          /*--- Compute the acoustic riemann invariant that is extrapolated
             from the domain interior. ---*/
          riemann = twoGammaM1 * sqrt(soundSpeed2);
          for (auto iDim = 0ul; iDim < nDim; iDim++) riemann += velocity[iDim] * unitNormal[iDim];

          /*--- Speed of sound squared for fictitious inlet state ---*/
          soundSpeed2 = riemann;
          for (auto iDim = 0ul; iDim < nDim; iDim++) soundSpeed2 -= velMag * flowDir[iDim] * unitNormal[iDim];

          soundSpeed2 = max(0.0, 0.5 * gammaMinusOne * soundSpeed2);
          soundSpeed2 = soundSpeed2 * soundSpeed2;

          /*--- pressure for the fictitious inlet state ---*/
          pressure = soundSpeed2 * density / gamma;

          /*--- energy for the fictitious inlet state ---*/
          energy = pressure / (density * gammaMinusOne) + 0.5 * velMag * velMag;

          /*--- Conservative variables, using the derived quantities ---*/
          uInlet[0] = density;
          for (auto iDim = 0ul; iDim < nDim; iDim++) uInlet[iDim + 1] = velMag * flowDir[iDim] * density;
          uInlet[nDim + 1] = energy * density;

          /*--- Primitive variables, using the derived quantities ---*/
          vInlet[0] = pressure / (gasConstant * density);
          for (auto iDim = 0ul; iDim < nDim; iDim++) vInlet[iDim + 1] = velMag * flowDir[iDim];
          vInlet[nDim + 1] = pressure;
          vInlet[nDim + 2] = density;

          break;

        default:
          SU2_MPI::Error("Unsupported INLET_TYPE.", CURRENT_FUNCTION);
          break;
      }

      /*--- Set various quantities in the solver class ---*/
      convNumerics->SetConservative(uDomain, uInlet);

      if (valDynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the valResidual using an upwind scheme ---*/
      auto valResidual = convNumerics->ComputeResidual(config);

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      //      /*--- Viscous contribution ---*/
      //      if (viscous) {

      //        /*--- Set the normal vector and the coordinates ---*/
      //        viscNumerics->SetNormal(normal);
      //        su2double Coord_Reflected[MAXNDIM];
      //        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
      //                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //        viscNumerics->SetCoord(geometry->nodes->GetCoord(), Coord_Reflected);

      //        /*--- Primitive variables, and gradient ---*/
      //        viscNumerics->SetPrimitive(vDomain, vInlet);
      //        viscNumerics->SetPrimVarGradient(nodes->GetGradient_Primitive(), nodes->GetGradient_Primitive());

      //        /*--- Laminar viscosity ---*/
      //        viscNumerics->SetLaminarViscosity(nodes->GetLaminarViscosity(), nodes->GetLaminarViscosity());

      //        /*--- Compute and update valResidual ---*/
      //        viscNumerics->ComputeResidual(Residual, Jacobian_i, Jacobian_j, config);
      //        LinSysRes.SubtractBlock(iPoint, Residual);

      //        /*--- Jacobian contribution for implicit integration ---*/
      //        if (implicit)
      //          Jacobian.SubtractBlock2Diag(iPoint, Jacobian_i);
      //      }
    }
  }

  /*--- Free locally allocated memory ---*/
  delete[] uDomain;
  delete[] uInlet;
  delete[] vDomain;
  delete[] vInlet;
  delete[] normal;
  delete[] specDensity;
}

void CNEMOEulerSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  su2double unitNormal[MAXNDIM] = {0.0};
  vector<su2double> rhos;
  rhos.resize(nSpecies, 0.0);

  string markerTag = config->GetMarkerAllTagBound(marker);
  const bool valDynamicGrid = config->GetGridMovement();
  const bool gravity = config->GetGravityForce();
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  su2double* uDomain;
  auto* uOutlet = new su2double[nVar];
  su2double *vDomain, *vOutlet;
  auto* normal = new su2double[nDim];
  auto* ys = new su2double[nSpecies];

  const unsigned short tIndex = nodes->GetTIndex();
  const unsigned short tveIndex = nodes->GetTveIndex();
  const unsigned short velIndex = nodes->GetVelIndex();
  const unsigned short pIndex = nodes->GetPIndex();
  const unsigned short rhoIndex = nodes->GetRhoIndex();
  const unsigned short hIndex = nodes->GetHIndex();
  const unsigned short aIndex = nodes->GetAIndex();
  const unsigned short rhocvtrIndex = nodes->GetRhoCvtrIndex();
  const unsigned short rhocvveIndex = nodes->GetRhoCvveIndex();

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Allocate the value at the outlet ---*/
    vOutlet = GetCharacPrimVar(marker, iVertex);

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/
      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (auto iDim = 0ul; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      const su2double area = GeometryToolbox::Norm(nDim, normal);

      for (auto iDim = 0ul; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Current solution at this boundary node ---*/
      uDomain = nodes->GetSolution(iPoint);
      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Initialize solution at outlet ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) uOutlet[iVar] = 0.0;
      for (auto iVar = 0ul; iVar < nPrimVar; iVar++) vOutlet[iVar] = 0.0;

      /*--- Build the fictitious intlet state based on characteristics ---*/

      /*--- Compute Gamma using domain state ---*/
      gamma = nodes->GetGamma(iPoint);
      gammaMinusOne = gamma - 1.0;

      /*--- Retrieve the specified back pressure for this outlet. ---*/
      su2double pExit;
      if (gravity)
        pExit = config->GetOutletPressure(markerTag) - geometry->nodes->GetCoord(iPoint, nDim - 1) * STANDARD_GRAVITY;
      else
        pExit = config->GetOutletPressure(markerTag);

      /*--- Non-dim. the inputs if necessary. ---*/
      pExit = pExit / config->GetPressureRef();

      /*--- Check whether the flow is supersonic at the exit. The type
       of boundary update depends on this. ---*/
      su2double density = vDomain[rhoIndex];
      su2double velocity2 = 0.0;
      su2double vn = 0.0;
      su2double velocity[MAXNDIM] = {0.0};
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        velocity[iDim] = vDomain[velIndex + iDim];
        velocity2 += velocity[iDim] * velocity[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
      }
      su2double temperature = vDomain[tIndex];
      su2double tve = vDomain[tveIndex];
      su2double pressure = vDomain[pIndex];
      su2double soundSpeed = vDomain[aIndex];
      su2double machExit = sqrt(velocity2) / soundSpeed;

      /*--- Compute Species Concentrations ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
        ys[iSpecies] = vDomain[iSpecies] / density;
      }

      /*--- Recompute boundary state depending Mach number ---*/
      if (machExit >= 1.0) {
        /*--- Supersonic exit flow: there are no incoming characteristics,
         so no boundary condition is necessary. Set outlet state to current
         state so that upwinding handles the direction of propagation. ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++) uOutlet[iVar] = uDomain[iVar];
        for (auto iVar = 0ul; iVar < nPrimVar; iVar++) vOutlet[iVar] = vDomain[iVar];

      } else {
        /*--- Subsonic exit flow: there is one incoming characteristic,
         therefore one variable can be specified (back pressure) and is used
         to update the conservative variables. Compute the entropy and the
         acoustic riemann variable. These invariants, as well as the
         tangential velocity components, are extrapolated. The Temperatures
         (T and tve) and species concentraition are also assumed to be extrapolated.
         ---*/

        const su2double entropy = pressure * pow(1.0 / density, gamma);
        const su2double riemann = vn + 2.0 * soundSpeed / gammaMinusOne;

        /*--- Compute the new fictious state at the outlet ---*/
        //     U: [rho1, ..., rhoNs, rhou, rhov, rhow, rhoe, rhoeve]^T
        //     V: [rho1, ..., rhoNs, T, tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^T
        density = pow(pExit / entropy, 1.0 / gamma);
        pressure = pExit;
        soundSpeed = sqrt(gamma * pExit / density);
        const su2double vnExit = riemann - 2.0 * soundSpeed / gammaMinusOne;
        velocity2 = 0.0;
        for (auto iDim = 0ul; iDim < nDim; iDim++) {
          velocity[iDim] = velocity[iDim] + (vnExit - vn) * unitNormal[iDim];
          velocity2 += velocity[iDim] * velocity[iDim];
        }

        /*--- Primitive variables, using the derived quantities ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          vOutlet[iSpecies] = ys[iSpecies] * density;
          rhos[iSpecies] = vOutlet[iSpecies];
        }

        vOutlet[tIndex] = vDomain[tIndex];
        vOutlet[tveIndex] = vDomain[tveIndex];

        for (auto iDim = 0ul; iDim < nDim; iDim++) {
          vOutlet[velIndex + iDim] = velocity[iDim];
        }

        vOutlet[pIndex] = pressure;
        vOutlet[rhoIndex] = density;
        vOutlet[aIndex] = soundSpeed;

        /*--- Set mixture state and compute quantities ---*/
        fluidModel->SetTDStateRhosTTv(rhos, temperature, tve);
        vOutlet[rhocvtrIndex] = fluidModel->ComputerhoCvtr();
        vOutlet[rhocvveIndex] = fluidModel->ComputerhoCvve();

        const auto& energies = fluidModel->ComputeMixtureEnergies();

        /*--- Conservative variables, using the derived quantities ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          uOutlet[iSpecies] = vOutlet[iSpecies];
        }

        for (auto iDim = 0ul; iDim < nDim; iDim++) uOutlet[nSpecies + iDim] = velocity[iDim] * density;

        uOutlet[nVar - 2] = (energies[0] + 0.5 * velocity2) * density;
        uOutlet[nVar - 1] = energies[1] * density;
      }

      /*--- Setting Last remaining variables ---*/
      vOutlet[hIndex] = (uOutlet[nVar - 2] + pressure) / density;

      /*--- Set various quantities in the solver class ---*/
      convNumerics->SetConservative(uDomain, uOutlet);
      convNumerics->SetPrimitive(vDomain, vOutlet);

      if (valDynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Passing supplementary information to CNumerics ---*/
      convNumerics->SetdPdU(nodes->GetdPdU(iPoint), nodeInfty->GetdPdU(0));
      convNumerics->SetdTdU(nodes->GetdTdU(iPoint), nodeInfty->GetdTdU(0));
      convNumerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodeInfty->GetdTvedU(0));
      convNumerics->SetEve(nodes->GetEve(iPoint), nodeInfty->GetEve(0));
      convNumerics->SetCvve(nodes->GetCvve(iPoint), nodeInfty->GetCvve(0));
      convNumerics->SetGamma(nodes->GetGamma(iPoint), nodeInfty->GetGamma(0));
      if (config->GetKindUpwindFlow() == UPWIND::AUSMPLUSM)
        convNumerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(iPoint));

      /*--- Compute the valResidual using an upwind scheme ---*/
      auto valResidual = convNumerics->ComputeResidual(config);
      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      /*--- Viscous contribution ---*/
      //      if (viscous) {

      //        /*--- Set the normal vector and the coordinates ---*/
      //        viscNumerics->SetNormal(normal);
      //        su2double Coord_Reflected[MAXNDIM];
      //        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
      //                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //        viscNumerics->SetCoord(geometry->nodes->GetCoord(), Coord_Reflected);

      //        /*--- Primitive variables, and gradient ---*/
      //        viscNumerics->SetPrimitive(vDomain, vOutlet);
      //        viscNumerics->SetPrimVarGradient(nodes->GetGradient_Primitive(), nodes->GetGradient_Primitive());

      //        /*--- Conservative variables, and gradient ---*/
      //        viscNumerics->SetConservative(uDomain, uOutlet);

      //        /*--- Pass supplementary information to CNumerics ---*/
      //        viscNumerics->SetdPdU(nodes->GetdPdU(), node_infty->GetdPdU());
      //        viscNumerics->SetdTdU(nodes->GetdTdU(), node_infty->GetdTdU());
      //        viscNumerics->SetdTvedU(nodes->GetdTvedU(), node_infty->GetdTvedU());

      //        /*--- Species diffusion coefficients ---*/
      //        viscNumerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(),
      //                                         node_infty->GetDiffusionCoeff() );

      //        /*--- Laminar viscosity ---*/
      //        viscNumerics->SetLaminarViscosity(nodes->GetLaminarViscosity(),
      //                                           node_infty->GetLaminarViscosity() );

      //        /*--- Thermal conductivity ---*/
      //        viscNumerics->SetThermalConductivity(nodes->GetThermalConductivity(),
      //                                              node_infty->GetThermalConductivity());

      //        /*--- Vib-el. thermal conductivity ---*/
      //        viscNumerics->SetThermalConductivity_ve(nodes->GetThermalConductivity_ve(),
      //                                                 node_infty->GetThermalConductivity_ve() );

      //        /*--- Laminar viscosity ---*/
      //        viscNumerics->SetLaminarViscosity(nodes->GetLaminarViscosity(), nodes->GetLaminarViscosity());

      //        /*--- Compute and update valResidual ---*/
      //        viscNumerics->ComputeResidual(Residual, Jacobian_i, Jacobian_j, config);
      //        LinSysRes.SubtractBlock(iPoint, Residual);

      //        /*--- Jacobian contribution for implicit integration ---*/
      //        if (implicit)
      //          Jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobian_i);
      //      }
    }
  }

  /*--- Free locally allocated memory ---*/
  delete[] uOutlet;
  delete[] normal;
  delete[] ys;
}

void CNEMOEulerSolver::BCSupersonicInlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                         unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  /*--- Supersonic inlet flow: there are no outgoing characteristics,
   so all flow variables can be imposed at the inlet.
   First, retrieve the specified values for the primitive variables. ---*/

  const string markerTag = config->GetMarkerAllTagBound(marker);

  const su2double temperature = config->GetInletTemperature(markerTag);
  const su2double pressure = config->GetInletPressure(markerTag);
  const su2double* velocity = config->GetInletVelocity(markerTag);
  const su2double* massFrac = config->GetInletMassFrac();
  su2double temperatureVe = config->GetInletTemperatureVe();

  /*--- If no Tve value specified (left as 0 K default), set to Ttr value ---*/
  if (temperatureVe == 0.0) {
    temperatureVe = temperature;
  }

  /*--- Set mixture state ---*/
  fluidModel->SetTDStatePTTv(pressure, massFrac, temperature, temperatureVe);

  /*--- Compute Ma vector for flow direction ---*/
  const su2double soundspeed = fluidModel->ComputeSoundSpeed();

  su2double mvec[MAXNDIM] = {0.0};

  for (auto iDim = 0ul; iDim < nDim; iDim++) mvec[iDim] = velocity[iDim] / soundspeed;

  /*--- Allocate inlet node to compute gradients for numerics ---*/
  CNEMOEulerVariable nodeInlet(pressure, massFrac, mvec, temperature, temperatureVe, 1, nDim, nVar, nPrimVar,
                               nPrimVarGrad, config, fluidModel);
  nodeInlet.SetPrimVar(0, fluidModel);

  su2double normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Index of the closest interior node ---*/
    const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- normal vector for this vertex (negate for outward convention) ---*/
    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (auto iDim = 0ul; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

    /*--- Set various quantities in the solver class ---*/
    convNumerics->SetNormal(normal);
    convNumerics->SetConservative(nodes->GetSolution(iPoint), nodeInlet.GetSolution(0));
    convNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodeInlet.GetPrimitive(0));

    /*--- Pass supplementary info to CNumerics ---*/
    convNumerics->SetdPdU(nodes->GetdPdU(iPoint), nodeInlet.GetdPdU(0));
    convNumerics->SetdTdU(nodes->GetdTdU(iPoint), nodeInlet.GetdTdU(0));
    convNumerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodeInlet.GetdTvedU(0));
    convNumerics->SetEve(nodes->GetEve(iPoint), nodeInlet.GetEve(0));
    convNumerics->SetCvve(nodes->GetCvve(iPoint), nodeInlet.GetCvve(0));

    const bool valDynamicGrid = config->GetGridMovement();
    if (valDynamicGrid)
      convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

    /*--- Compute the valResidual using an upwind scheme ---*/
    auto valResidual = convNumerics->ComputeResidual(config);
    linSysRes.AddBlock(iPoint, valResidual);

    /*--- Jacobian contribution for implicit integration ---*/
    const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
    if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

    /*--- Viscous contribution ---*/
    const bool viscous = config->GetViscous();
    if (viscous) {
      /*--- Set the normal vector and the coordinates ---*/
      su2double coordReflected[MAXNDIM];
      GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                         geometry->nodes->GetCoord(iPoint), coordReflected);
      viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);
      viscNumerics->SetNormal(normal);

      /*--- Primitive variables, and gradient ---*/
      viscNumerics->SetConservative(nodes->GetSolution(iPoint), nodeInlet.GetSolution(0));
      viscNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodeInlet.GetPrimitive(0));
      viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodeInlet.GetGradientPrimitive(0));

      /*--- Pass supplementary information to CNumerics ---*/
      viscNumerics->SetdPdU(nodes->GetdPdU(iPoint), nodeInlet.GetdPdU(0));
      viscNumerics->SetdTdU(nodes->GetdTdU(iPoint), nodeInlet.GetdTdU(0));
      viscNumerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodeInlet.GetdTvedU(0));
      viscNumerics->SetEve(nodes->GetEve(iPoint), nodeInlet.GetEve(0));
      viscNumerics->SetCvve(nodes->GetCvve(iPoint), nodeInlet.GetCvve(0));

      /*--- Species diffusion coefficients ---*/
      viscNumerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint), nodes->GetDiffusionCoeff(iPoint));
      /*--- Laminar viscosity ---*/
      viscNumerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint), nodes->GetLaminarViscosity(iPoint));
      /*--- Eddy viscosity ---*/
      viscNumerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint), nodes->GetEddyViscosity(iPoint));
      /*--- Thermal conductivity ---*/
      viscNumerics->SetThermalConductivity(nodes->GetThermalConductivity(iPoint),
                                           nodes->GetThermalConductivity(iPoint));
      /*--- Vib-el. thermal conductivity ---*/
      viscNumerics->SetThermalConductivityVe(nodes->GetThermalConductivityVe(iPoint),
                                             nodes->GetThermalConductivityVe(iPoint));

      /*--- Compute and update valResidual ---*/
      auto valResidual = viscNumerics->ComputeResidual(config);
      linSysRes.SubtractBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
    }
  }
}

void CNEMOEulerSolver::BCSupersonicOutlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                          unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);

  /*--- Supersonic outlet flow: there are no ingoing characteristics,
   so all flow variables can should be interpolated from the domain. ---*/

  su2double normal[MAXNDIM] = {0.0};

  const string markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- normal vector for this vertex (negate for outward convention) ---*/
    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (auto iDim = 0ul; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

    /*--- Set various quantities in the solver class, outlet properties are
     * equal to domain properties ---*/
    convNumerics->SetNormal(normal);
    convNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(iPoint));
    convNumerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

    /*--- Pass supplementary information to CNumerics ---*/
    convNumerics->SetdPdU(nodes->GetdPdU(iPoint), nodes->GetdPdU(iPoint));
    convNumerics->SetdTdU(nodes->GetdTdU(iPoint), nodes->GetdTdU(iPoint));
    convNumerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(iPoint));
    convNumerics->SetEve(nodes->GetEve(iPoint), nodes->GetEve(iPoint));
    convNumerics->SetCvve(nodes->GetCvve(iPoint), nodes->GetCvve(iPoint));
    convNumerics->SetGamma(nodes->GetGamma(iPoint), nodes->GetGamma(iPoint));

    const bool valDynamicGrid = config->GetGridMovement();
    if (valDynamicGrid)
      convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

    /*--- Compute the valResidual using an upwind scheme ---*/
    auto valResidual = convNumerics->ComputeResidual(config);
    linSysRes.AddBlock(iPoint, valResidual);

    /*--- Jacobian contribution for implicit integration ---*/
    const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
    if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
  }
}

void CNEMOEulerSolver::SetPressureDiffusionSensor(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const auto pIndex = nodes->GetPIndex();

  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    su2double sensor = 1.0;

    for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {
      const su2double pK = nodes->GetPrimitive(jPoint, pIndex) / nodes->GetPrimitive(iPoint, pIndex);
      sensor = min(sensor, min(pK, 1.0 / pK));
    }

    nodes->SetSensor(iPoint, sensor);
  }

  /*--- MPI parallelization ---*/

  InitiateComms(geometry, config, MpiQuantities::SENSOR);
  CompleteComms(geometry, config, MpiQuantities::SENSOR);
}
