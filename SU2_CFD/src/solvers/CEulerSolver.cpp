/*!
 * \file CEulerSolver.cpp
 * \brief Main subroutines for solving Finite-Volume Euler flow problems.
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

#include "../../include/solvers/CEulerSolver.hpp"
#include "../../include/variables/CNSVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../include/fluid/CIdealGas.hpp"
#include "../../include/fluid/CVanDerWaalsGas.hpp"
#include "../../include/fluid/CPengRobinson.hpp"
#include "../../include/fluid/CDataDrivenFluid.hpp"
#include "../../include/fluid/CCoolProp.hpp"
#include "../../include/numerics_simd/CNumericsSIMD.hpp"
#include "../../include/numerics/flow/convection/roe.hpp"
#include "../../include/numerics/flow/convection/fvs.hpp"
#include "../../include/numerics/flow/convection/hllc.hpp"
#include "../../include/numerics/flow/convection/ausm_slau.hpp"
#include "../../include/numerics/flow/flow_diffusion.hpp"
#include "../../include/numerics/flow/flow_sources.hpp"
#include "../../include/limiters/CLimiterDetails.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/output/CTurboOutput.hpp"

CEulerSolver::CEulerSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh, const bool navierStokes)
    : CFVMFlowSolverBase<CEulerVariable, EnumRegime::COMPRESSIBLE>(*geometry, *config) {
  SU2_ZONE_SCOPED

  /*--- Based on the navierStokes boolean, determine if this constructor is
   *    being called by itself, or by its derived class CNSSolver. ---*/
  string description;
  unsigned short nSecVar;
  if (navierStokes) {
    description = "Navier-Stokes";
    nSecVar = 8;
  } else {
    description = "Euler";
    nSecVar = 2;
  }

  const auto nZone = geometry->GetnZone();
  const bool restart = (config->GetRestart() || config->GetRestartFlow());
  const bool rans = (config->GetKindTurbModel() != TurbModel::NONE);
  const auto directDiff = config->GetDirectDiff();
  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool timeStepping = (config->GetTimeMarching() == TimeMarching::TIME_STEPPING);
  const bool adjoint = config->GetDiscreteAdjoint();

  int unstRestartIter = 0;
  unsigned long iPoint, iMarker, counterLocal = 0, counterGlobal = 0;
  unsigned short iDim;
  su2double staticEnergy, density, velocity2, pressure, temperature;

  /*--- A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain
   * ---*/
  dynamicGrid = config->GetDynamicGrid();

  /*--- Store the multigrid level. ---*/
  mgLevel = iMesh;

  /*--- Check for a restart file to evaluate if there is a change in the angle of attack
   before computing all the non-dimesional quantities. ---*/

  if (restart && (iMesh == MESH_0) && nZone <= 1 && config->GetFixedCLMode()) {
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

    /*--- Read and store the restart metadata. ---*/

    string filename = "flow";
    filename = config->GetFilename(filename, ".meta", unstRestartIter);
    ReadSU2RestartMetadata(geometry, config, adjoint, filename);
  }

  /*--- Set the gamma value ---*/

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  /*--- Define geometry constants in the solver structure
   Compressible flow, primitive variables (T, vx, vy, vz, P, rho, h, c, lamMu, EddyMu, ThCond, Cp).
   ---*/

  nDim = geometry->GetnDim();

  nVar = nDim + 2;
  nPrimVar = nDim + 9;
  /*--- Centered schemes only need gradients for viscous fluxes (T and v). ---*/
  nPrimVarGrad = EulerNPrimVarGrad(config, nDim);
  nSecondaryVar = nSecVar;

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nPrimVarGrad;

  nMarker = config->GetnMarkerAll();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Store the number of vertices on each marker for deallocation later ---*/

  nVertex.resize(nMarker);
  for (iMarker = 0; iMarker < nMarker; iMarker++) nVertex[iMarker] = geometry->nVertex[iMarker];

  /*--- Perform the non-dimensionalization for the flow equations using the
   specified reference values. ---*/

  SetNondimensionalization(config, iMesh);

  /*--- Check if we are executing a verification case. If so, the
   VerificationSolution object will be instantiated for a particular
   option from the available library of verification solutions. Note
   that this is done after SetNondim(), as problem-specific initial
   parameters are needed by the solution constructors. ---*/

  SetVerificationSolution(nDim, nVar, config);

  /*--- Allocate base class members. ---*/

  Allocate(*config);

  /*--- MPI + OpenMP initialization. ---*/

  HybridParallelInitialization(*config, *geometry);

  /*--- Jacobians and vector structures for implicit computations ---*/

  if (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT) {
    if (rank == MASTER_NODE)
      cout << "Initialize Jacobian structure (" << description << "). MG level: " << iMesh << "." << endl;

    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, reducerStrategy, true);
  } else {
    if (rank == MASTER_NODE)
      cout << "Explicit scheme. No Jacobian structure (" << description << "). MG level: " << iMesh << "." << endl;
  }

  /*--- Store the value of the primitive variables + 2 turb variables at the boundaries,
   used for IO with a donor cell ---*/

  AllocVectorOfMatrices(nVertex, (rans ? nPrimVar + 2 : nPrimVar), donorPrimVar);

  /*--- Store the value of the characteristic primitive variables index at the boundaries ---*/

  donorGlobalIndex.resize(nMarker);
  for (iMarker = 0; iMarker < nMarker; iMarker++) donorGlobalIndex[iMarker].resize(nVertex[iMarker], 0);

  /*--- Actuator Disk Radius allocation ---*/
  actDiskR.resize(nMarker);

  /*--- Actuator Disk Center allocation ---*/
  actDiskC.resize(nMarker, MAXNDIM);

  /*--- Actuator Disk Axis allocation ---*/
  actDiskAxis.resize(nMarker, MAXNDIM);

  /*--- Actuator Disk Fa, Fx, Fy and Fz allocations ---*/
  AllocVectorOfVectors(nVertex, actDiskFa);
  AllocVectorOfVectors(nVertex, actDiskFx);
  AllocVectorOfVectors(nVertex, actDiskFy);
  AllocVectorOfVectors(nVertex, actDiskFz);

  /*--- Actuator Disk BEM Fa, Fx, Fy and Fz allocations ---*/

  AllocVectorOfVectors(nVertex, actDiskFaBEM);
  AllocVectorOfVectors(nVertex, actDiskFxBEM);
  AllocVectorOfVectors(nVertex, actDiskFyBEM);
  AllocVectorOfVectors(nVertex, actDiskFzBEM);

  /*--- Store the value of the Delta P at the Actuator Disk ---*/

  AllocVectorOfVectors(nVertex, actDiskDeltaP);

  /*--- Store the value of DeltaP_r, Thrust_r and Torque_r at the Actuator Disk for BEM ---*/

  AllocVectorOfVectors(nVertex, actDiskDeltaPR);
  AllocVectorOfVectors(nVertex, actDiskThrustR);
  AllocVectorOfVectors(nVertex, actDiskTorqueR);

  /*--- Store the value of the Delta T at the Actuator Disk ---*/

  AllocVectorOfVectors(nVertex, actDiskDeltaT);

  /*--- Supersonic coefficients ---*/

  cEquivAreaInv.resize(nMarker);

  /*--- Engine simulation ---*/

  inflowMassFlow.resize(nMarker);
  inflowPressure.resize(nMarker);
  inflowMach.resize(nMarker);
  inflowArea.resize(nMarker);

  exhaustTemperature.resize(nMarker);
  exhaustMassFlow.resize(nMarker);
  exhaustPressure.resize(nMarker);
  exhaustArea.resize(nMarker);

  /*--- Turbomachinery simulation ---*/
  averageMassFlowRate.resize(nMarker);

  /*--- Read farfield conditions from config ---*/

  temperatureInf = config->GetTemperatureFreeStreamND();
  velocityInf = config->GetVelocityFreeStreamND();
  pressureInf = config->GetPressureFreeStreamND();
  densityInf = config->GetDensityFreeStreamND();
  energyInf = config->GetEnergyFreeStreamND();
  machInf = config->GetMach();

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

  /*--- Initialize fan face pressure, fan face mach number, and mass flow rate ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    inflowMassFlow[iMarker] = 0.0;
    inflowMach[iMarker] = machInf;
    inflowPressure[iMarker] = pressureInf;
    inflowArea[iMarker] = 0.0;

    exhaustMassFlow[iMarker] = 0.0;
    exhaustTemperature[iMarker] = temperatureInf;
    exhaustPressure[iMarker] = pressureInf;
    exhaustArea[iMarker] = 0.0;

    averageMassFlowRate[iMarker] = 0.0;
  }

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  if (navierStokes) {
    nodes = new CNSVariable(densityInf, velocityInf, energyInf, nPoint, nDim, nVar, config);
  } else {
    nodes = new CEulerVariable(densityInf, velocityInf, energyInf, nPoint, nDim, nVar, config);
  }
  SetBaseClassPointerToNodes();

  if (iMesh == MESH_0) {
    nodes->nonPhysicalEdgeCounter.resize(geometry->GetnEdge()) = 0;
  }

  /*--- Check that the initial solution is physical, report any non-physical nodes ---*/

  counterLocal = 0;

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    density = nodes->GetDensity(iPoint);

    velocity2 = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) velocity2 += pow(nodes->GetSolution(iPoint, iDim + 1) / density, 2);

    staticEnergy = nodes->GetEnergy(iPoint) - 0.5 * velocity2;

    GetFluidModel()->SetTDStateRhoe(density, staticEnergy);
    pressure = GetFluidModel()->GetPressure();
    temperature = GetFluidModel()->GetTemperature();

    /*--- Use the values at the infinity ---*/

    su2double valSolution[MAXNVAR] = {0.0};
    if ((pressure < 0.0) || (density < 0.0) || (temperature < 0.0)) {
      valSolution[0] = densityInf;
      for (iDim = 0; iDim < nDim; iDim++) valSolution[iDim + 1] = velocityInf[iDim] * densityInf;
      valSolution[nDim + 1] = energyInf * densityInf;
      nodes->SetSolution(iPoint, valSolution);
      nodes->SetSolutionOld(iPoint, valSolution);
      counterLocal++;
    }
  }

  /*--- Warning message about non-physical points ---*/

  if (config->GetCommLevel() == COMM_FULL) {
    SU2_MPI::Reduce(&counterLocal, &counterGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());

    if ((rank == MASTER_NODE) && (counterGlobal != 0))
      cout << "Warning. The original solution contains " << counterGlobal << " points that are not physical." << endl;
  }

  /*--- Initial comms. ---*/

  CommunicateInitialState(geometry, config);

  /*--- Sizing edge mass flux array, padded to a multiple of the SIMD size since the vectorized
   *    numerics write to it with contiguous (unmasked) SIMD stores, same as CEdge's Normal. ---*/
  if (config->GetBoundedScalar()) {
    edgeMassFluxes.resize(NextMultiple(geometry->GetnEdge(), simd::PreferredLen<su2double>())) = su2double(0.0);
  }

  /*--- Add the solver name.. ---*/
  solverName = "C.FLOW";

  /*--- Finally, check that the static arrays will be large enough (keep this
   *    check at the bottom to make sure we consider the "final" values). ---*/
  if ((nDim > MAXNDIM) || (nPrimVar > MAXNVAR) || (nSecondaryVar > MAXNVAR))
    SU2_MPI::Error("Oops! The CEulerSolver static array sizes are not large enough.", CURRENT_FUNCTION);
}

CEulerSolver::~CEulerSolver() {
  for (auto& model : fluidModel) delete model;
}

void CEulerSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short iMesh) {
  const bool idealGas = (config->GetKindFluidModel() == STANDARD_AIR) || (config->GetKindFluidModel() == IDEAL_GAS);
  const bool roeLowDissipation = (config->GetKindRoeLowDiss() != NO_ROELOWDISS);

  /*--- The same scheme for the edges and the boundaries. ---*/
  auto setConvective = [&](const auto& factory) {
    numericsContainer.Set(CONV_TERM, factory);
    numericsContainer.Set(CONV_BOUND_TERM, factory);
  };

  /*--- Definition of the convective scheme. ---*/
  switch (config->GetKindConvNumSchemeFlow()) {
    case NO_CONVECTIVE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_FLOW option.", CURRENT_FUNCTION);
      break;

    case SPACE_CENTERED:
      /*--- CONV_TERM is not instantiated as all compressible centered schemes are vectorized. ---*/
      numericsContainer.Set(CONV_BOUND_TERM, [&]() { return new CUpwRoeFlow(nDim, nVar, config, false); });
      break;

    case SPACE_UPWIND:
      switch (config->GetKindUpwindFlow()) {
        case UPWIND::ROE:
          if (idealGas) {
            numericsContainer.Set(CONV_TERM, [&]() { return new CUpwRoeFlow(nDim, nVar, config, roeLowDissipation); });
            numericsContainer.Set(CONV_BOUND_TERM, [&]() { return new CUpwRoeFlow(nDim, nVar, config, false); });
          } else {
            setConvective([&]() { return new CUpwGeneralRoeFlow(nDim, nVar, config); });
          }
          break;
        case UPWIND::AUSM:
          setConvective([&]() { return new CUpwAUSMFlow(nDim, nVar, config); });
          break;
        case UPWIND::AUSMPLUSUP:
          setConvective([&]() { return new CUpwAUSMPLUSUPFlow(nDim, nVar, config); });
          break;
        case UPWIND::AUSMPLUSUP2:
          setConvective([&]() { return new CUpwAUSMPLUSUP2Flow(nDim, nVar, config); });
          break;
        case UPWIND::TURKEL:
          setConvective([&]() { return new CUpwTurkelFlow(nDim, nVar, config); });
          break;
        case UPWIND::L2ROE:
          setConvective([&]() { return new CUpwL2RoeFlow(nDim, nVar, config); });
          break;
        case UPWIND::LMROE:
          setConvective([&]() { return new CUpwLMRoeFlow(nDim, nVar, config); });
          break;
        case UPWIND::SLAU:
          numericsContainer.Set(CONV_TERM, [&]() { return new CUpwSLAUFlow(nDim, nVar, config, roeLowDissipation); });
          numericsContainer.Set(CONV_BOUND_TERM, [&]() { return new CUpwSLAUFlow(nDim, nVar, config, false); });
          break;
        case UPWIND::SLAU2:
          numericsContainer.Set(CONV_TERM, [&]() { return new CUpwSLAU2Flow(nDim, nVar, config, roeLowDissipation); });
          numericsContainer.Set(CONV_BOUND_TERM, [&]() { return new CUpwSLAU2Flow(nDim, nVar, config, false); });
          break;
        case UPWIND::HLLC:
          if (idealGas) {
            setConvective([&]() { return new CUpwHLLCFlow(nDim, nVar, config); });
          } else {
            setConvective([&]() { return new CUpwGeneralHLLCFlow(nDim, nVar, config); });
          }
          break;
        case UPWIND::MSW:
          setConvective([&]() { return new CUpwMSWFlow(nDim, nVar, config); });
          break;
        default:
          SU2_MPI::Error("Invalid upwind scheme or not implemented.", CURRENT_FUNCTION);
          break;
      }
      break;

    default:
      SU2_MPI::Error("Invalid convective scheme for the Euler / Navier-Stokes equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the viscous scheme, with the gradient correction on the finest mesh. ---*/
  const bool correct = (iMesh == MESH_0);
  if (idealGas) {
    numericsContainer.Set(VISC_TERM, [&]() { return new CAvgGradFlow(nDim, nVar, correct, config); });
    numericsContainer.Set(VISC_BOUND_TERM, [&]() { return new CAvgGradFlow(nDim, nVar, false, config); });
  } else {
    numericsContainer.Set(VISC_TERM, [&]() { return new CGeneralAvgGradFlow(nDim, nVar, correct, config); });
    numericsContainer.Set(VISC_BOUND_TERM, [&]() { return new CGeneralAvgGradFlow(nDim, nVar, false, config); });
  }

  /*--- Definition of the source terms. ---*/
  numericsContainer.Set(SOURCE_FIRST_TERM, [&]() -> CNumerics* {
    if (config->GetBodyForce() == YES) return new CSourceBodyForce(nDim, nVar, config);
    if (config->GetRotatingFrame() == YES) return new CSourceRotatingFrameFlow(nDim, nVar, config);
    if (config->GetAxisymmetric() == YES) {
      if (idealGas) return new CSourceAxisymmetricFlow(nDim, nVar, config);
      return new CSourceGeneralAxisymmetricFlow(nDim, nVar, config);
    }
    if (config->GetGravityForce() == YES) return new CSourceGravity(nDim, nVar, config);
    return new CSourceNothing(nDim, nVar, config);
  });

  /*--- At the moment it is necessary to have the RHT equation in order to have a volumetric heat source.
   * The vorticity confinement is a second source term to allow its use along with the other source terms. ---*/
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() -> CNumerics* {
    if (config->AddRadiation()) return new CSourceRadiation(nDim, nVar, config);
    if (config->GetVorticityConfinement() == YES) return new CSourceVorticityConfinement(nDim, nVar, config);
    return new CSourceNothing(nDim, nVar, config);
  });
}

void CEulerSolver::InstantiateEdgeNumerics(const CSolver* const* solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    if (config->LowMachCorrection())
      SU2_MPI::Error("Low-Mach correction is not supported with vectorization.", CURRENT_FUNCTION);

    if (solverContainer[TURB_SOL])
      edgeNumerics = CNumericsSIMD::CreateNumerics(*config, nDim, mgLevel, solverContainer[TURB_SOL]->GetNodes());
    else
      edgeNumerics = CNumericsSIMD::CreateNumerics(*config, nDim, mgLevel);

    if (!edgeNumerics)
      SU2_MPI::Error(
          "The numerical scheme + gas model in use do not "
          "support vectorization.",
          CURRENT_FUNCTION);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CEulerSolver::InitTurboContainers(CGeometry* geometry, CConfig** configContainer, unsigned short iZone) {
  auto config = configContainer[iZone];

  /*--- Initialize quantities for the average process for internal flow ---*/
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  averageVelocity.resize(nMarker);
  averageTurboVelocity.resize(nMarker);
  oldAverageTurboVelocity.resize(nMarker);
  averageFlux.resize(nMarker);
  spanTotalFlux.resize(nMarker);
  averagePressure.resize(nMarker, nSpanWiseSections + 1) = su2double(0.0);
  oldAveragePressure = averagePressure;
  radialEquilibriumPressure = averagePressure;
  averageDensity = averagePressure;
  oldAverageDensity = averagePressure;
  averageNu = averagePressure;
  averageKine = averagePressure;
  averageOmega = averagePressure;
  averageRelTangVelocity = averagePressure;

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    averageVelocity[iMarker].resize(nSpanWiseSections + 1, nDim) = su2double(0.0);
    averageTurboVelocity[iMarker].resize(nSpanWiseSections + 1, nDim) = su2double(0.0);
    oldAverageTurboVelocity[iMarker].resize(nSpanWiseSections + 1, nDim) = su2double(0.0);
    averageFlux[iMarker].resize(nSpanWiseSections + 1, nVar) = su2double(0.0);
    spanTotalFlux[iMarker].resize(nSpanWiseSections + 1, nVar) = su2double(0.0);
  }

  /*--- Initialize primitive quantities for turboperformace ---*/

  const auto nMarkerTurboPerf = config->GetnMarkerTurboPerformance();
  const auto nSpanMax = config->GetnSpanMaxAllZones();

  densityIn.resize(nMarkerTurboPerf, nSpanMax + 1) = su2double(0.0);
  pressureIn = densityIn;
  turboVelocityIn.resize(nMarkerTurboPerf);
  densityOut = densityIn;
  pressureOut = densityIn;
  turboVelocityOut.resize(nMarkerTurboPerf);
  kineIn = densityIn;
  omegaIn = densityIn;
  nuIn = densityIn;
  kineOut = densityIn;
  omegaOut = densityIn;
  nuOut = densityIn;
  relTangVelocityIn = densityIn;
  relTangVelocityOut = densityIn;

  for (unsigned long iMarker = 0; iMarker < nMarkerTurboPerf; iMarker++) {
    turboVelocityIn[iMarker].resize(nSpanMax + 1, nDim) = su2double(0.0);
    turboVelocityOut[iMarker].resize(nSpanMax + 1, nDim) = su2double(0.0);
  }

  /*--- Initialize quantities for NR BC ---*/

  if (config->GetBoolGiles()) {
    ckInflow.resize(nMarker);
    ckOutflow1.resize(nMarker);
    ckOutflow2.resize(nMarker);

    for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
      ckInflow[iMarker].resize(nSpanWiseSections, 2 * geometry->GetnFreqSpanMax(INFLOW) + 1) =
          complex<su2double>(0.0, 0.0);
      ckOutflow1[iMarker].resize(nSpanWiseSections, 2 * geometry->GetnFreqSpanMax(OUTFLOW) + 1) =
          complex<su2double>(0.0, 0.0);
      ckOutflow2[iMarker] = ckOutflow1[iMarker];
    }
  }

  /*--- Initialise donor quantities ---*/
  extAverageDensity = su2double(0.0);
  extAveragePressure = su2double(0.0);
  extAverageTurboVelocity.resize(nDim);
  for (auto iDim = 0u; iDim < nDim; iDim++) extAverageTurboVelocity[iDim] = su2double(0.0);

  mixingState.resize(nMarker);

  for (auto iMarkerInt = 1; iMarkerInt < config->GetnMarkerMixingPlaneInterface() / 2 + 1; iMarkerInt++) {
    auto iMarkerMP = config->FindMixingPlaneInterfaceMarker(geometry->GetnMarker(), iMarkerInt);
    if (iMarkerMP != -1) {
      mixingState[iMarkerMP].resize(nSpanWiseSections + 1, N_MIXING_STATE_VARS) = su2double(0.0);
    }
  }

  turbomachineryPerformance = std::make_shared<CTurboOutput>(configContainer, *geometry, *GetFluidModel(), iZone);
}

void CEulerSolver::SetMPIActDisk(CSolver** solverContainer, CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iter, iPoint, iVertex, jVertex, iPointTotal, bufferSendNPointTotal = 0;
  long iGlobalIndex, iGlobal;
  unsigned short iVar, iMarker, jMarker;
  long nDomain = 0, iDomain, jDomain;
  // bool ActDisk_Perimeter;
  bool rans = (config->GetKindTurbModel() != TurbModel::NONE) && (solverContainer[TURB_SOL] != nullptr);

  unsigned short valNPrimVar = nPrimVar;
  if (rans) valNPrimVar += 2;  // Add two extra variables for the turbulence.

  /*--- MPI status and request arrays for non-blocking communications ---*/

  SU2_MPI::Status status;
  SU2_MPI::Request req;

  /*--- Define buffer vector interior domain ---*/

  su2double* bufferSendPrimVar = nullptr;
  long* bufferSendData = nullptr;

  auto* nPointTotalS = new unsigned long[size];
  auto* nPointTotalR = new unsigned long[size];
  auto* iPrimVar = new su2double[valNPrimVar];

  unsigned long bufferSizePrimVar = 0;
  unsigned long bufferSizeData = 0;

  unsigned long pointTotalCounter = 0;

  /*--- Allocate the memory that we only need if we have MPI support ---*/

  su2double* bufferReceivePrimVar = nullptr;
  long* bufferReceiveData = nullptr;

  /*--- Basic dimensionalization ---*/

  nDomain = size;

  /*--- This loop gets the array sizes of points for each
   rank to send to each other rank. ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- Loop over the markers to perform the dimensionalizaton
     of the domain variables ---*/

    bufferSendNPointTotal = 0;

    /*--- Loop over all of the markers and count the number of each
     type of point and element that needs to be sent. ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          // ActDisk_Perimeter = geometry->vertex[iMarker][iVertex]->GetActDisk_Perimeter();
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          jDomain = geometry->vertex[iMarker][iVertex]->GetDonorProcessor();
          //          if ((iDomain == jDomain) && (geometry->nodes->GetDomain(iPoint)) && (!ActDisk_Perimeter)) {
          if ((iDomain == jDomain) && (geometry->nodes->GetDomain(iPoint))) {
            bufferSendNPointTotal++;
          }
        }
      }
    }

    /*--- Store the counts on a partition by partition basis. ---*/

    nPointTotalS[iDomain] = bufferSendNPointTotal;

    /*--- Total counts for allocating send buffers below ---*/

    bufferSizePrimVar += nPointTotalS[iDomain] * (valNPrimVar);
    bufferSizeData += nPointTotalS[iDomain] * (3);
  }

  /*--- Allocate the buffer vectors in the appropiate domain (master, iDomain) ---*/

  bufferSendPrimVar = new su2double[bufferSizePrimVar];
  bufferSendData = new long[bufferSizeData];

  /*--- Now that we know the sizes of the point, we can
   allocate and send the information in large chunks to all processors. ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- A rank does not communicate with itself through MPI ---*/

    if (rank != iDomain) {
      /*--- Communicate the counts to iDomain with non-blocking sends ---*/

      SU2_MPI::Isend(&nPointTotalS[iDomain], 1, MPI_UNSIGNED_LONG, iDomain, iDomain, SU2_MPI::GetComm(), &req);
      SU2_MPI::RequestFree(&req);

    } else {
      /*--- If iDomain = rank, we simply copy values into place in memory ---*/

      nPointTotalR[iDomain] = nPointTotalS[iDomain];
    }

    /*--- Receive the counts. All processors are sending their counters to
     iDomain up above, so only iDomain needs to perform the recv here from
     all other ranks. ---*/

    if (rank == iDomain) {
      for (jDomain = 0; jDomain < size; jDomain++) {
        /*--- A rank does not communicate with itself through MPI ---*/

        if (rank != jDomain) {
          /*--- Recv the data by probing for the current sender, jDomain,
           first and then receiving the values from it. ---*/

          SU2_MPI::Recv(&nPointTotalR[jDomain], 1, MPI_UNSIGNED_LONG, jDomain, rank, SU2_MPI::GetComm(), &status);
        }
      }
    }
  }

  /*--- Wait for the non-blocking sends to complete. ---*/

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Initialize the counters for the larger send buffers (by domain) ---*/

  pointTotalCounter = 0;

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- Set the value of the interior geometry. Initialize counters. ---*/

    iPointTotal = 0;

    /*--- Load up the actual values into the buffers for sending. ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          jDomain = geometry->vertex[iMarker][iVertex]->GetDonorProcessor();
          // ActDisk_Perimeter = geometry->vertex[iMarker][iVertex]->GetActDisk_Perimeter();

          //          if ((iDomain == jDomain) && (geometry->nodes->GetDomain(iPoint)) && (!ActDisk_Perimeter)) {
          if ((iDomain == jDomain) && (geometry->nodes->GetDomain(iPoint))) {
            for (iVar = 0; iVar < nPrimVar; iVar++) {
              bufferSendPrimVar[(valNPrimVar) * (pointTotalCounter + iPointTotal) + iVar] =
                  nodes->GetPrimitive(iPoint, iVar);
            }
            if (rans) {
              bufferSendPrimVar[(valNPrimVar) * (pointTotalCounter + iPointTotal) + nPrimVar] =
                  solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0);
              bufferSendPrimVar[(valNPrimVar) * (pointTotalCounter + iPointTotal) + (nPrimVar + 1)] = 0.0;
            }

            iGlobalIndex = geometry->nodes->GetGlobalIndex(iPoint);
            jVertex = geometry->vertex[iMarker][iVertex]->GetDonorVertex();
            jMarker = geometry->vertex[iMarker][iVertex]->GetDonorMarker();

            bufferSendData[(3) * (pointTotalCounter + iPointTotal) + (0)] = iGlobalIndex;
            bufferSendData[(3) * (pointTotalCounter + iPointTotal) + (1)] = jVertex;
            bufferSendData[(3) * (pointTotalCounter + iPointTotal) + (2)] = jMarker;

            iPointTotal++;
          }
        }
      }
    }

    /*--- Send the buffers with the geometrical information ---*/

    if (iDomain != rank) {
      /*--- Communicate the coordinates, global index, colors, and element
       date to iDomain with non-blocking sends. ---*/

      SU2_MPI::Isend(&bufferSendPrimVar[pointTotalCounter * (valNPrimVar)], nPointTotalS[iDomain] * (valNPrimVar),
                     MPI_DOUBLE, iDomain, iDomain, SU2_MPI::GetComm(), &req);
      SU2_MPI::RequestFree(&req);

      SU2_MPI::Isend(&bufferSendData[pointTotalCounter * (3)], nPointTotalS[iDomain] * (3), MPI_LONG, iDomain,
                     iDomain + nDomain, SU2_MPI::GetComm(), &req);
      SU2_MPI::RequestFree(&req);
    }

    else {
      /*--- Allocate local memory for the local recv of the elements ---*/

      bufferReceivePrimVar = new su2double[nPointTotalS[iDomain] * (valNPrimVar)];
      bufferReceiveData = new long[nPointTotalS[iDomain] * (3)];

      for (iter = 0; iter < nPointTotalS[iDomain] * (valNPrimVar); iter++)
        bufferReceivePrimVar[iter] = bufferSendPrimVar[pointTotalCounter * (valNPrimVar) + iter];

      for (iter = 0; iter < nPointTotalS[iDomain] * (3); iter++)
        bufferReceiveData[iter] = bufferSendData[pointTotalCounter * (3) + iter];

      /*--- Recv the point data from ourselves (same procedure as above) ---*/

      for (iPoint = 0; iPoint < nPointTotalR[iDomain]; iPoint++) {
        for (iVar = 0; iVar < valNPrimVar; iVar++) iPrimVar[iVar] = bufferReceivePrimVar[iPoint * (valNPrimVar) + iVar];

        iGlobal = bufferReceiveData[iPoint * (3) + (0)];
        iVertex = bufferReceiveData[iPoint * (3) + (1)];
        iMarker = bufferReceiveData[iPoint * (3) + (2)];

        for (iVar = 0; iVar < valNPrimVar; iVar++) donorPrimVar[iMarker][iVertex][iVar] = iPrimVar[iVar];

        SetDonorGlobalIndex(iMarker, iVertex, iGlobal);
      }

      /*--- Delete memory for recv the point stuff ---*/

      delete[] bufferReceivePrimVar;
      delete[] bufferReceiveData;
    }

    /*--- Increment the counters for the send buffers (iDomain loop) ---*/

    pointTotalCounter += iPointTotal;
  }

  /*--- Wait for the non-blocking sends to complete. ---*/

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- The next section begins the recv of all data for the interior
   points/elements in the mesh. First, create the domain structures for
   the points on this rank. First, we recv all of the point data ---*/

  for (iDomain = 0; iDomain < size; iDomain++) {
    if (rank != iDomain) {
#ifdef HAVE_MPI

      /*--- Allocate the receive buffer vector. Send the colors so that we
       know whether what we recv is an owned or halo node. ---*/

      bufferReceivePrimVar = new su2double[nPointTotalR[iDomain] * (valNPrimVar)];
      bufferReceiveData = new long[nPointTotalR[iDomain] * (3)];

      /*--- Receive the buffers with the coords, global index, and colors ---*/

      SU2_MPI::Recv(bufferReceivePrimVar, nPointTotalR[iDomain] * (valNPrimVar), MPI_DOUBLE, iDomain, rank,
                    SU2_MPI::GetComm(), &status);

      SU2_MPI::Recv(bufferReceiveData, nPointTotalR[iDomain] * (3), MPI_LONG, iDomain, rank + nDomain,
                    SU2_MPI::GetComm(), &status);

      /*--- Loop over all of the points that we have recv'd and store the
       coords, global index vertex and markers ---*/

      for (iPoint = 0; iPoint < nPointTotalR[iDomain]; iPoint++) {
        iGlobal = bufferReceiveData[iPoint * (3) + (0)];
        iVertex = bufferReceiveData[iPoint * (3) + (1)];
        iMarker = bufferReceiveData[iPoint * (3) + (2)];

        for (iVar = 0; iVar < valNPrimVar; iVar++) iPrimVar[iVar] = bufferReceivePrimVar[iPoint * (valNPrimVar) + iVar];

        for (iVar = 0; iVar < valNPrimVar; iVar++) {
          donorPrimVar[iMarker][iVertex][iVar] = iPrimVar[iVar];
        }

        SetDonorGlobalIndex(iMarker, iVertex, iGlobal);
      }

      /*--- Delete memory for recv the point stuff ---*/

      delete[] bufferReceivePrimVar;
      delete[] bufferReceiveData;

#endif
    }
  }

  /*--- Wait for the non-blocking sends to complete. ---*/

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Free all of the memory used for communicating points and elements ---*/

  delete[] bufferSendPrimVar;
  delete[] bufferSendData;

  /*--- Release all of the temporary memory ---*/

  delete[] nPointTotalS;
  delete[] nPointTotalR;
  delete[] iPrimVar;
}

void CEulerSolver::SetNondimensionalization(CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  su2double temperatureFreeStream = 0.0, mach2VelFreeStream = 0.0, modVelFreeStream = 0.0, energyFreeStream = 0.0,
            modVelFreeStreamND = 0.0, velocityReynolds = 0.0, omegaFreeStream = 0.0, omegaFreeStreamND = 0.0,
            viscosityFreeStream = 0.0, thermalConductivityFreeStream = 0.0, specificHeatCpFreeStream = 0.0,
            densityFreeStream = 0.0, pressureFreeStream = 0.0, tkeFreeStream = 0.0, reThetaTFreeStream = 0.0,
            lengthRef = 0.0, densityRef = 0.0, pressureRef = 0.0, velocityRef = 0.0, temperatureRef = 0.0,
            timeRef = 0.0, omegaRef = 0.0, forceRef = 0.0, gasConstantRef = 0.0, viscosityRef = 0.0,
            conductivityRef = 0.0, energyRef = 0.0, froude = 0.0, pressureFreeStreamND = 0.0, densityFreeStreamND = 0.0,
            temperatureFreeStreamND = 0.0, gasConstantND = 0.0, velocityFreeStreamND[3] = {0.0, 0.0, 0.0},
            viscosityFreeStreamND = 0.0, thermalConductivityFreeStreamND = 0.0, specificHeatCpFreeStreamND = 0.0,
            tkeFreeStreamND = 0.0, energyFreeStreamND = 0.0, totalUnstTimeND = 0.0, deltaUnstTimeND = 0.0,
            tgammaR = 0.0, heatFluxRef = 0.0;

  unsigned short iDim;

  /*--- Local variables ---*/

  su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  su2double mach = config->GetMach();
  su2double reynolds = config->GetReynolds();
  bool unsteady = (config->GetTimeMarching() != TimeMarching::STEADY);
  bool viscous = config->GetViscous();
  bool gravity = config->GetGravityForce();
  bool turbulent = (config->GetKindTurbModel() != TurbModel::NONE);
  bool tkeNeeded = (turbulent && config->GetKindTurbModel() == TurbModel::SST);
  bool freeStreamTemp = (config->GetKindFreeStreamOption() == FreestreamOption::TEMPERATURE_FS);
  bool reynoldsInit = (config->GetKindInitOption() == REYNOLDS);
  bool aeroelastic = config->GetAeroelasticSimulation();

  /*--- Set temperature via the flutter speed index ---*/
  if (aeroelastic) {
    su2double vf = config->GetAeroelasticFlutterSpeedIndex();
    su2double wAlpha = config->GetAeroelasticFrequencyPitch();
    su2double b = config->GetLengthReynolds() / 2.0;  // airfoil semichord, reynolds length is by defaul 1.0
    su2double mu = config->GetAeroelasticAirfoilMassRatio();
    // The temperature times gamma times the gas constant. Depending on the FluidModel temp is calculated below.
    tgammaR = ((vf * vf) * (b * b) * (wAlpha * wAlpha) * mu) / (mach * mach);
  }

  /*--- Compressible non dimensionalization ---*/

  /*--- Compute the Free Stream velocity, using the mach number ---*/

  pressureFreeStream = config->GetPressureFreeStream();
  densityFreeStream = config->GetDensityFreeStream();
  temperatureFreeStream = config->GetTemperatureFreeStream();

  /*--- The dimensional viscosity is needed to determine the free-stream conditions.
        To accomplish this, simply set the non-dimensional coefficients to the
        dimensional ones. This will be overruled later.---*/

  config->SetTemperatureRef(1.0);
  config->SetViscosityRef(1.0);
  config->SetConductivityRef(1.0);

  CFluidModel* auxFluidModel = nullptr;

  switch (config->GetKindFluidModel()) {
    case STANDARD_AIR:

      switch (config->GetSystemMeasurements()) {
        case SI:
          config->SetGasConstant(287.058);
          break;
        case US:
          config->SetGasConstant(1716.49);
          break;
      }

      auxFluidModel = new CIdealGas(1.4, config->GetGasConstant());

      if (freeStreamTemp && aeroelastic) {
        temperatureFreeStream = tgammaR / (config->GetGasConstant() * 1.4);
        config->SetTemperatureFreeStream(temperatureFreeStream);
      }
      break;

    case IDEAL_GAS:

      auxFluidModel = new CIdealGas(gamma, config->GetGasConstant());
      break;

    case VW_GAS:

      auxFluidModel = new CVanDerWaalsGas(gamma, config->GetGasConstant(), config->GetPressureCritical(),
                                          config->GetTemperatureCritical());
      break;

    case PR_GAS:

      auxFluidModel = new CPengRobinson(gamma, config->GetGasConstant(), config->GetPressureCritical(),
                                        config->GetTemperatureCritical(), config->GetAcentricFactor());
      break;

    case DATADRIVEN_FLUID:

      auxFluidModel = new CDataDrivenFluid(config);

      break;
    case COOLPROP:

      auxFluidModel = new CCoolProp(config->GetFluidName());
      break;

    default:
      SU2_MPI::Error("Unknown fluid model.", CURRENT_FUNCTION);
      break;
  }

  if (freeStreamTemp) {
    auxFluidModel->SetTDStatePT(pressureFreeStream, temperatureFreeStream);
    densityFreeStream = auxFluidModel->GetDensity();
    config->SetDensityFreeStream(densityFreeStream);
  } else {
    auxFluidModel->SetTDStatePrho(pressureFreeStream, densityFreeStream);
    temperatureFreeStream = auxFluidModel->GetTemperature();
    config->SetTemperatureFreeStream(temperatureFreeStream);
  }

  mach2VelFreeStream = auxFluidModel->GetSoundSpeed();

  /*--- Compute the Free Stream velocity, using the mach number ---*/

  if (nDim == 2) {
    config->GetVelocityFreeStream()[0] = cos(alpha) * mach * mach2VelFreeStream;
    config->GetVelocityFreeStream()[1] = sin(alpha) * mach * mach2VelFreeStream;
  }
  if (nDim == 3) {
    config->GetVelocityFreeStream()[0] = cos(alpha) * cos(beta) * mach * mach2VelFreeStream;
    config->GetVelocityFreeStream()[1] = sin(beta) * mach * mach2VelFreeStream;
    config->GetVelocityFreeStream()[2] = sin(alpha) * cos(beta) * mach * mach2VelFreeStream;
  }

  /*--- Compute the modulus of the free stream velocity ---*/

  modVelFreeStream = 0.0;
  for (iDim = 0; iDim < nDim; iDim++)
    modVelFreeStream += config->GetVelocityFreeStream()[iDim] * config->GetVelocityFreeStream()[iDim];
  modVelFreeStream = sqrt(modVelFreeStream);
  config->SetModVelFreeStream(modVelFreeStream);

  /*--- Viscous initialization ---*/

  if (viscous) {
    /*--- Check if there is mesh motion. If yes, use the mach
       number relative to the body to initialize the flow. ---*/

    if (dynamicGrid)
      velocityReynolds = config->GetMachMotion() * mach2VelFreeStream;
    else
      velocityReynolds = modVelFreeStream;

    /*--- reynolds based initialization ---*/

    if (reynoldsInit) {
      /*--- For viscous flows, pressure will be computed from a density
            that is found from the reynolds number. The viscosity is computed
            from the dimensional version of Sutherland's law or the constant
            viscosity, depending on the input option.---*/

      auxFluidModel->SetLaminarViscosityModel(config);
      auxFluidModel->SetThermalConductivityModel(config);

      viscosityFreeStream = auxFluidModel->GetLaminarViscosity();
      thermalConductivityFreeStream = auxFluidModel->GetThermalConductivity();
      specificHeatCpFreeStream = auxFluidModel->GetCp();

      config->SetViscosityFreeStream(viscosityFreeStream);
      config->SetThermalConductivityFreeStream(thermalConductivityFreeStream);
      config->SetSpecificHeatCpFreeStream(specificHeatCpFreeStream);

      densityFreeStream = reynolds * viscosityFreeStream / (velocityReynolds * config->GetLengthReynolds());
      config->SetDensityFreeStream(densityFreeStream);
      auxFluidModel->SetTDStateRhoT(densityFreeStream, temperatureFreeStream);
      pressureFreeStream = auxFluidModel->GetPressure();
      config->SetPressureFreeStream(pressureFreeStream);
      energyFreeStream = auxFluidModel->GetStaticEnergy() + 0.5 * modVelFreeStream * modVelFreeStream;

    }

    /*--- Thermodynamics quantities based initialization ---*/

    else {
      auxFluidModel->SetLaminarViscosityModel(config);
      auxFluidModel->SetThermalConductivityModel(config);
      viscosityFreeStream = auxFluidModel->GetLaminarViscosity();
      thermalConductivityFreeStream = auxFluidModel->GetThermalConductivity();
      specificHeatCpFreeStream = auxFluidModel->GetCp();
      config->SetViscosityFreeStream(viscosityFreeStream);
      config->SetThermalConductivityFreeStream(thermalConductivityFreeStream);
      config->SetSpecificHeatCpFreeStream(specificHeatCpFreeStream);
      energyFreeStream = auxFluidModel->GetStaticEnergy() + 0.5 * modVelFreeStream * modVelFreeStream;

      /*--- Compute reynolds number ---*/
      reynolds = (densityFreeStream * velocityReynolds * config->GetLengthReynolds()) / viscosityFreeStream;
      config->SetReynolds(reynolds);
    }

    /*--- Turbulence kinetic energy ---*/

    tkeFreeStream = 3.0 / 2.0 *
                    (modVelFreeStream * modVelFreeStream * config->GetTurbulenceIntensityFreeStream() *
                     config->GetTurbulenceIntensityFreeStream());

  } else {
    /*--- For inviscid flow, energy is calculated from the specified
       FreeStream quantities using the proper gas law. ---*/

    energyFreeStream = auxFluidModel->GetStaticEnergy() + 0.5 * modVelFreeStream * modVelFreeStream;
  }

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
  } else if (config->GetRefNonDim() == FREESTREAM_PRESS_EQ_ONE) {
    pressureRef = pressureFreeStream;        // pressureFreeStream = 1.0
    densityRef = densityFreeStream;          // densityFreeStream = 1.0
    temperatureRef = temperatureFreeStream;  // temperatureFreeStream = 1.0
  } else if (config->GetRefNonDim() == FREESTREAM_VEL_EQ_MACH) {
    pressureRef = gamma * pressureFreeStream;  // pressureFreeStream = 1.0/Gamma
    densityRef = densityFreeStream;            // densityFreeStream = 1.0
    temperatureRef = temperatureFreeStream;    // Temp_FreeStream = 1.0
  } else if (config->GetRefNonDim() == FREESTREAM_VEL_EQ_ONE) {
    pressureRef = mach * mach * gamma * pressureFreeStream;  // pressureFreeStream = 1.0/(Gamma*(M_inf)^2)
    densityRef = densityFreeStream;                          // densityFreeStream = 1.0
    temperatureRef = temperatureFreeStream;                  // Temp_FreeStream = 1.0
  }
  config->SetPressureRef(pressureRef);
  config->SetDensityRef(densityRef);
  config->SetTemperatureRef(temperatureRef);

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

  for (iDim = 0; iDim < nDim; iDim++) {
    velocityFreeStreamND[iDim] = config->GetVelocityFreeStream()[iDim] / velocityRef;
    config->SetVelocityFreeStreamND(velocityFreeStreamND[iDim], iDim);
  }

  temperatureFreeStreamND = temperatureFreeStream / config->GetTemperatureRef();
  config->SetTemperatureFreeStreamND(temperatureFreeStreamND);

  gasConstantND = config->GetGasConstant() / gasConstantRef;
  config->SetGasConstantND(gasConstantND);

  modVelFreeStreamND = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) modVelFreeStreamND += velocityFreeStreamND[iDim] * velocityFreeStreamND[iDim];
  modVelFreeStreamND = sqrt(modVelFreeStreamND);
  config->SetModVelFreeStreamND(modVelFreeStreamND);

  viscosityFreeStreamND = viscosityFreeStream / viscosityRef;
  config->SetViscosityFreeStreamND(viscosityFreeStreamND);
  thermalConductivityFreeStreamND = thermalConductivityFreeStream / conductivityRef;
  config->SetThermalConductivityFreeStreamND(thermalConductivityFreeStreamND);
  specificHeatCpFreeStreamND = specificHeatCpFreeStream / gasConstantRef;
  config->SetSpecificHeatCpFreeStreamND(specificHeatCpFreeStreamND);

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

  if (config->GetTurbulenceIntensityFreeStream() * 100 <= 1.3) {
    if (config->GetTurbulenceIntensityFreeStream() * 100 >= 0.027) {
      reThetaTFreeStream = (1173.51 - 589.428 * config->GetTurbulenceIntensityFreeStream() * 100 +
                            0.2196 / (config->GetTurbulenceIntensityFreeStream() * 100 *
                                      config->GetTurbulenceIntensityFreeStream() * 100));
    } else {
      reThetaTFreeStream =
          (1173.51 - 589.428 * config->GetTurbulenceIntensityFreeStream() * 100 + 0.2196 / (0.27 * 0.27));
    }
  } else {
    reThetaTFreeStream = 331.5 * pow(config->GetTurbulenceIntensityFreeStream() * 100 - 0.5658, -0.671);
  }
  config->SetReThetaTFreeStream(reThetaTFreeStream);

  const su2double massDiffusivityND = config->GetDiffusivityConstant() / (velocityRef * lengthRef);
  config->SetDiffusivityConstantND(massDiffusivityND);

  /*--- Initialize the dimensionless Fluid Model that will be used to solve the dimensionless problem ---*/

  /*--- Auxilary (dimensional) FluidModel no longer needed. ---*/
  delete auxFluidModel;

  /*--- Create one final fluid model object per OpenMP thread to be able to use them in parallel.
   *    GetFluidModel() should be used to automatically access the "right" object of each thread. ---*/

  assert(fluidModel.empty() && "Potential memory leak!");
  fluidModel.resize(omp_get_max_threads());

  SU2_OMP_PARALLEL {
    const int thread = omp_get_thread_num();

    switch (config->GetKindFluidModel()) {
      case STANDARD_AIR:
        fluidModel[thread] = new CIdealGas(1.4, gasConstantND);
        break;

      case IDEAL_GAS:
        fluidModel[thread] = new CIdealGas(gamma, gasConstantND);
        break;

      case VW_GAS:
        fluidModel[thread] =
            new CVanDerWaalsGas(gamma, gasConstantND, config->GetPressureCritical() / config->GetPressureRef(),
                                config->GetTemperatureCritical() / config->GetTemperatureRef());
        break;

      case PR_GAS:
        fluidModel[thread] = new CPengRobinson(
            gamma, gasConstantND, config->GetPressureCritical() / config->GetPressureRef(),
            config->GetTemperatureCritical() / config->GetTemperatureRef(), config->GetAcentricFactor());
        break;

      case DATADRIVEN_FLUID:
        fluidModel[thread] = new CDataDrivenFluid(config, false);
        break;

      case COOLPROP:
        fluidModel[thread] = new CCoolProp(config->GetFluidName());
        break;
    }

    GetFluidModel()->SetEnergyPrho(pressureFreeStreamND, densityFreeStreamND);
    if (viscous) {
      GetFluidModel()->SetLaminarViscosityModel(config);
      GetFluidModel()->SetThermalConductivityModel(config);
      GetFluidModel()->SetMassDiffusivityModel(config);
    }
  }
  END_SU2_OMP_PARALLEL

  energyFreeStreamND = GetFluidModel()->GetStaticEnergy() + 0.5 * modVelFreeStreamND * modVelFreeStreamND;

  if (tkeNeeded) energyFreeStreamND += tkeFreeStreamND;

  config->SetEnergyFreeStreamND(energyFreeStreamND);

  energyRef = energyFreeStream / energyFreeStreamND;
  config->SetEnergyRef(energyRef);

  totalUnstTimeND = config->GetTotalUnstTime() / timeRef;
  config->SetTotalUnstTimeND(totalUnstTimeND);
  deltaUnstTimeND = config->GetDeltaUnstTime() / timeRef;
  config->SetDeltaUnstTimeND(deltaUnstTimeND);

  /*--- Write output to the console if this is the master node and first domain ---*/

  if ((rank == MASTER_NODE) && (mgLevel == MESH_0)) {
    cout.precision(6);

    if (viscous) {
      cout << "Viscous flow: Computing pressure using the ideal gas law" << endl;
      cout << "based on the free-stream temperature and a density computed" << endl;
      cout << "from the Reynolds number." << endl;
    } else {
      cout << "Inviscid flow: Computing density based on free-stream" << endl;
      cout << "temperature and pressure using the ideal gas law." << endl;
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

    modelTable.AddColumn("Viscosity Model", 25);
    modelTable.AddColumn("Conductivity Model", 26);
    modelTable.AddColumn("Fluid Model", 25);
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

    if (viscous) {
      switch (config->GetKindViscosityModel()) {
        case VISCOSITYMODEL::CONSTANT:
          modelTable << "CONSTANT_VISCOSITY";
          if (config->GetSystemMeasurements() == SI)
            unit << "N.s/m^2";
          else if (config->GetSystemMeasurements() == US)
            unit << "lbf.s/ft^2";
          nonDimTable << "Viscosity" << config->GetMuConstant() << config->GetMuConstant() / config->GetMuConstantND()
                      << unit.str() << config->GetMuConstantND();
          unit.str("");
          nonDimTable.PrintFooter();
          break;

        case VISCOSITYMODEL::COOLPROP:
          modelTable << "COOLPROP";
          if (config->GetSystemMeasurements() == SI)
            unit << "N.s/m^2";
          else if (config->GetSystemMeasurements() == US)
            unit << "lbf.s/ft^2";
          nonDimTable << "Viscosity"
                      << "--"
                      << "--" << unit.str() << config->GetMuConstantND();
          unit.str("");
          nonDimTable.PrintFooter();
          break;

        case VISCOSITYMODEL::SUTHERLAND:
          modelTable << "SUTHERLAND";
          if (config->GetSystemMeasurements() == SI)
            unit << "N.s/m^2";
          else if (config->GetSystemMeasurements() == US)
            unit << "lbf.s/ft^2";
          nonDimTable << "Ref. Viscosity" << config->GetMuRef() << config->GetViscosityRef() << unit.str()
                      << config->GetMuRefND();
          unit.str("");
          if (config->GetSystemMeasurements() == SI)
            unit << "K";
          else if (config->GetSystemMeasurements() == US)
            unit << "R";
          nonDimTable << "Sutherland Temp." << config->GetMuTemperatureRef() << config->GetTemperatureRef()
                      << unit.str() << config->GetMuTemperatureRefND();
          unit.str("");
          if (config->GetSystemMeasurements() == SI)
            unit << "K";
          else if (config->GetSystemMeasurements() == US)
            unit << "R";
          nonDimTable << "Sutherland Const." << config->GetMuS() << config->GetTemperatureRef() << unit.str()
                      << config->GetMuSND();
          unit.str("");
          nonDimTable.PrintFooter();
          break;

        default:
          break;
      }
      switch (config->GetKindConductivityModel()) {
        case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
          modelTable << "CONSTANT_PRANDTL";
          nonDimTable << "Prandtl (Lam.)"
                      << "-"
                      << "-"
                      << "-" << config->GetPrandtlLam();
          unit.str("");
          nonDimTable << "Prandtl (Turb.)"
                      << "-"
                      << "-"
                      << "-" << config->GetPrandtlTurb();
          unit.str("");
          nonDimTable.PrintFooter();
          break;

        case CONDUCTIVITYMODEL::CONSTANT:
          modelTable << "CONSTANT";
          unit << "W/m^2.K";
          nonDimTable << "Molecular Cond." << config->GetThermalConductivityConstant()
                      << config->GetThermalConductivityConstant() / config->GetThermalConductivityConstantND()
                      << unit.str() << config->GetThermalConductivityConstantND();
          unit.str("");
          nonDimTable.PrintFooter();
          break;

        case CONDUCTIVITYMODEL::COOLPROP:
          modelTable << "COOLPROP";
          unit << "W/m^2.K";
          nonDimTable << "Molecular Cond."
                      << "--"
                      << "--" << unit.str() << config->GetThermalConductivityConstantND();
          unit.str("");
          nonDimTable.PrintFooter();
          break;

        default:
          break;
      }
    } else {
      modelTable << "-"
                 << "-";
    }

    if (config->GetSystemMeasurements() == SI)
      unit << "N.m/kg.K";
    else if (config->GetSystemMeasurements() == US)
      unit << "lbf.ft/slug.R";
    if (config->GetKindFluidModel() == COOLPROP) {
      CCoolProp auxFluidModel(config->GetFluidName());
      nonDimTable << "Gas Constant" << auxFluidModel.GetGasConstant() << config->GetGasConstantRef() << unit.str()
                  << auxFluidModel.GetGasConstant() / config->GetGasConstantRef();
    } else {
      nonDimTable << "Gas Constant" << config->GetGasConstant() << config->GetGasConstantRef() << unit.str()
                  << config->GetGasConstantND();
    }
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "N.m/kg.K";
    else if (config->GetSystemMeasurements() == US)
      unit << "lbf.ft/slug.R";
    if (config->GetKindFluidModel() == COOLPROP) {
      nonDimTable << "Spec. Heat Ratio"
                  << "-"
                  << "-"
                  << "-"
                  << "-";
    } else {
      nonDimTable << "Spec. Heat Ratio"
                  << "-"
                  << "-"
                  << "-" << gamma;
    }
    unit.str("");

    switch (config->GetKindFluidModel()) {
      case STANDARD_AIR:
        modelTable << "STANDARD_AIR";
        break;
      case IDEAL_GAS:
        modelTable << "IDEAL_GAS";
        break;
      case VW_GAS:
        modelTable << "VW_GAS";
        break;
      case PR_GAS:
        modelTable << "PR_GAS";
        break;
      case COOLPROP:
        modelTable << "CoolProp library";
        break;
    }

    if (config->GetKindFluidModel() == VW_GAS || config->GetKindFluidModel() == PR_GAS) {
      nonDimTable << "Critical Pressure" << config->GetPressureCritical() << config->GetPressureRef() << unit.str()
                  << config->GetPressureCritical() / config->GetPressureRef();
      unit.str("");
      unit << "K";
      nonDimTable << "Critical Temperature" << config->GetTemperatureCritical() << config->GetTemperatureRef()
                  << unit.str() << config->GetTemperatureCritical() / config->GetTemperatureRef();
      unit.str("");
    }
    if (config->GetKindFluidModel() == COOLPROP) {
      CCoolProp auxFluidModel(config->GetFluidName());
      nonDimTable << "Critical Pressure" << auxFluidModel.GetPressureCritical() << config->GetPressureRef()
                  << unit.str() << auxFluidModel.GetPressureCritical() / config->GetPressureRef();
      unit.str("");
      unit << "K";
      nonDimTable << "Critical Temperature" << auxFluidModel.GetTemperatureCritical() << config->GetTemperatureRef()
                  << unit.str() << auxFluidModel.GetTemperatureCritical() / config->GetTemperatureRef();
      unit.str("");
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
    nonDimTable << "Temperature" << config->GetTemperatureFreeStream() << config->GetTemperatureRef() << unit.str()
                << config->GetTemperatureFreeStreamND();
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
      if (config->GetSystemMeasurements() == SI)
        unit << "W/m^2.K";
      else if (config->GetSystemMeasurements() == US)
        unit << "lbf/ft.s.R";
      nonDimTable << "Conductivity"
                  << "-" << config->GetThermalConductivityRef() << unit.str() << "-";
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
        if (config->GetKindTransModel() == TurbTransModel::LM) {
          nonDimTable << "Intermittency"
                      << "-"
                      << "-"
                      << "-" << config->GetIntermittencyFreeStream();
          unit.str("");
          nonDimTable << "Moment. Thick. Re"
                      << "-"
                      << "-"
                      << "-" << config->GetReThetaTFreeStream();
          unit.str("");
        }
      }
      if (config->GetKindSpeciesModel() != SpeciesModel::NONE) {
        if (config->GetSystemMeasurements() == SI)
          unit << "m^2/s";
        else if (config->GetSystemMeasurements() == US)
          unit << "ft^2/s";
        nonDimTable << "Mass Diffusivity" << config->GetDiffusivityConstant()
                    << config->GetDiffusivityConstant() / config->GetDiffusivityConstantND() << unit.str()
                    << config->GetDiffusivityConstantND();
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

void CEulerSolver::SetReferenceValues(const CConfig& config) {
  SU2_ZONE_SCOPED

  /*--- Evaluate reference values for non-dimensionalization. For dynamic meshes,
   use the motion Mach number as a reference value for computing the force coefficients.
   Otherwise, use the freestream values, which is the standard convention. ---*/

  su2double refVel2;

  if (dynamicGrid && !config.GetFSISimulation()) {
    su2double gasConstant = config.GetGasConstantND();
    su2double mach2Vel = sqrt(gamma * gasConstant * temperatureInf);
    su2double machMotion = config.GetMachMotion();
    refVel2 = pow(machMotion * mach2Vel, 2);
  } else {
    refVel2 = GeometryToolbox::SquaredNorm(nDim, velocityInf);
  }

  dynamicPressureRef = 0.5 * densityInf * refVel2;

  if (dynamicPressureRef < EPS) {
    dynamicPressureRef = 1.0;
  }

  aeroCoeffForceRef = dynamicPressureRef * config.GetRefArea();
}

void CEulerSolver::SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                                       unsigned long timeIter) {
  SU2_ZONE_SCOPED

  const bool restart = (config->GetRestart() || config->GetRestartFlow());
  const bool subsonicEngine = config->GetSubsonicEngine();

  /*--- Use default implementation, then add solver-specifics. ---*/

  BaseClass::SetInitialCondition(geometry, solverContainer, config, timeIter);

  /*--- Set subsonic initial condition for engine intakes at iteration 0 ---*/

  if (!subsonicEngine || (timeIter != 0) || restart) return;

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    unsigned long iPoint;
    unsigned short iMesh, iDim;
    su2double x0[MAXNDIM] = {0.0}, x1[MAXNDIM] = {0.0}, x2[MAXNDIM] = {0.0}, x1X0[MAXNDIM] = {0.0},
              x2X0[MAXNDIM] = {0.0}, x2X1[MAXNDIM] = {0.0}, cp[MAXNDIM] = {0.0}, distance, dotCheck, radius;

    su2double velocityCyl[MAXNDIM] = {0.0}, velocityCylND[MAXNDIM] = {0.0}, viscosityCyl, densityCyl, densityCylND,
              pressureCylND, modVelCyl, modVelCylND, energyCylND, tRef = 0.0, s = 0.0, muRef = 0.0;
    const su2double *coord, *subsonicEngineCyl, *subsonicEngineValues;

    subsonicEngineValues = config->GetSubsonicEngineValues();
    su2double machCyl = subsonicEngineValues[0];
    su2double alphaCyl = subsonicEngineValues[1];
    su2double betaCyl = subsonicEngineValues[2];
    su2double pressureCyl = subsonicEngineValues[3];
    su2double temperatureCyl = subsonicEngineValues[4];

    su2double alpha = alphaCyl * PI_NUMBER / 180.0;
    su2double beta = betaCyl * PI_NUMBER / 180.0;

    su2double valGammaMinusOne = gamma - 1.0;
    su2double gasConstant = config->GetGasConstant();

    su2double mach2VelCyl = sqrt(gamma * gasConstant * temperatureCyl);

    for (iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
      auto flowNodes = solverContainer[iMesh][FLOW_SOL]->GetNodes();

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < geometry[iMesh]->GetnPoint(); iPoint++) {
        velocityCyl[0] = cos(alpha) * cos(beta) * machCyl * mach2VelCyl;
        velocityCyl[1] = sin(beta) * machCyl * mach2VelCyl;
        velocityCyl[2] = sin(alpha) * cos(beta) * machCyl * mach2VelCyl;

        modVelCyl = GeometryToolbox::Norm(3, velocityCyl);

        if (config->GetViscous()) {
          if (config->GetSystemMeasurements() == SI) {
            tRef = 273.15;
            s = 110.4;
            muRef = 1.716E-5;
          }
          if (config->GetSystemMeasurements() == US) {
            tRef = (273.15 - 273.15) * 1.8 + 491.67;
            s = (110.4 - 273.15) * 1.8 + 491.67;
            muRef = 1.716E-5 / 47.88025898;
          }
          viscosityCyl = muRef * (pow(temperatureCyl / tRef, 1.5) * (tRef + s) / (temperatureCyl + s));
          densityCyl = config->GetReynolds() * viscosityCyl / (modVelCyl * config->GetLengthReynolds());
          pressureCyl = densityCyl * gasConstant * temperatureCyl;
        } else {
          densityCyl = pressureCyl / (gasConstant * temperatureCyl);
        }

        densityCylND = densityCyl / config->GetDensityRef();
        pressureCylND = pressureCyl / config->GetPressureRef();

        for (iDim = 0; iDim < nDim; iDim++) {
          velocityCylND[iDim] = velocityCyl[iDim] / config->GetVelocityRef();
        }

        modVelCylND = GeometryToolbox::Norm(nDim, velocityCylND);

        energyCylND = pressureCylND / (densityCylND * valGammaMinusOne) + 0.5 * modVelCylND * modVelCylND;

        coord = geometry[iMesh]->nodes->GetCoord(iPoint);

        subsonicEngineCyl = config->GetSubsonicEngineCyl();

        x0[0] = coord[0];
        x0[1] = coord[1];
        if (nDim == 3) x0[2] = coord[2];
        x1[0] = subsonicEngineCyl[0];
        x1[1] = subsonicEngineCyl[1];
        x1[2] = subsonicEngineCyl[2];
        x2[0] = subsonicEngineCyl[3];
        x2[1] = subsonicEngineCyl[4];
        x2[2] = subsonicEngineCyl[5];
        radius = subsonicEngineCyl[6];

        GeometryToolbox::Distance(3, x1, x2, x2X1);
        GeometryToolbox::Distance(3, x0, x1, x1X0);
        GeometryToolbox::Distance(3, x0, x2, x2X0);

        GeometryToolbox::CrossProduct(x2X1, x1X0, cp);

        distance = sqrt(GeometryToolbox::SquaredNorm(3, cp) / GeometryToolbox::SquaredNorm(3, x2X1));

        dotCheck = -GeometryToolbox::DotProduct(3, x1X0, x2X1);
        if (dotCheck < 0.0) distance = GeometryToolbox::Norm(3, x1X0);

        dotCheck = GeometryToolbox::DotProduct(3, x2X0, x2X1);
        if (dotCheck < 0.0) distance = GeometryToolbox::Norm(3, x2X0);

        if (distance < radius) {
          flowNodes->SetSolution(iPoint, 0, densityCylND);
          for (iDim = 0; iDim < nDim; iDim++)
            flowNodes->SetSolution(iPoint, iDim + 1, densityCylND * velocityCylND[iDim]);
          flowNodes->SetSolution(iPoint, nVar - 1, densityCylND * energyCylND);
        }
      }
      END_SU2_OMP_FOR

      flowNodes->SetOldSolution();
    }
  }
  END_SU2_OMP_PARALLEL
}

void CEulerSolver::CommonPreprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                       unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                       bool output) {
  SU2_ZONE_SCOPED

  bool discAdjoint = config->GetDiscreteAdjoint();
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  bool centerJst = (config->GetKindCenteredFlow() == CENTERED::JST) && (iMesh == MESH_0);
  bool centerJstKe = (config->GetKindCenteredFlow() == CENTERED::JST_KE) && (iMesh == MESH_0);
  bool centerJstMat = (config->GetKindCenteredFlow() == CENTERED::JST_MAT) && (iMesh == MESH_0);
  bool engine = ((config->GetnMarkerEngineInflow() != 0) || (config->GetnMarkerEngineExhaust() != 0));
  bool actuatorDisk = ((config->GetnMarkerActDiskInlet() != 0) || (config->GetnMarkerActDiskOutlet() != 0));
  bool fixedCl = config->GetFixedCLMode();
  unsigned short kindRowDissipation = config->GetKindRoeLowDiss();
  bool roeLowDissipation = (kindRowDissipation != NO_ROELOWDISS) &&
                           (config->GetKindUpwindFlow() == UPWIND::ROE || config->GetKindUpwindFlow() == UPWIND::SLAU ||
                            config->GetKindUpwindFlow() == UPWIND::SLAU2);

  /*--- Set the primitive variables ---*/

  OmpMasterAssignBarrier(errorCounter, 0);

  SU2_OMP_ATOMIC
  errorCounter += SetPrimitiveVariables(solverContainer, config);

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS { /*--- Ops that are not OpenMP parallel go in this block. ---*/

    if ((iMesh == MESH_0) && (config->GetCommLevel() == COMM_FULL)) {
      unsigned long tmp = errorCounter;
      SU2_MPI::Allreduce(&tmp, &errorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      config->SetNonphysicalPoints(errorCounter);
    }

    /*--- Update the angle of attack at the far-field for fixed CL calculations (only direct problem). ---*/

    if (fixedCl && !discAdjoint) {
      SetFarfieldAoA(geometry, solverContainer, config, iMesh, output);
    }

    /*--- Compute the engine properties ---*/

    if (engine) GetPowerProperties(geometry, config, iMesh, output);

    /*--- Compute the actuator disk properties and distortion levels ---*/

    if (actuatorDisk) {
      SetMPIActDisk(solverContainer, geometry, config);
      GetPowerProperties(geometry, config, iMesh, output);
      SetActDiskBCThrust(geometry, solverContainer, config, iMesh, output);
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Artificial dissipation ---*/

  if (center && !output) {
    if (!centerJstMat) SetMaxEigenvalue(geometry, config);
    if (centerJst || centerJstKe || centerJstMat) {
      SetCenteredDissipationSensor(geometry, config);
      if (!centerJstKe) SetUndivided_Laplacian(geometry, config);
    }
  }
  if (config->GetKindUpwindFlow() == UPWIND::MSW && !output) {
    SetCenteredDissipationSensor(geometry, config);
  }

  /*--- Roe Low Dissipation Sensor ---*/

  if (roeLowDissipation) {
    SetRoeDissipation(geometry, config);
    if (kindRowDissipation == FD_DUCROS || kindRowDissipation == NTS_DUCROS) {
      SetUpwindDucrosSensor(geometry, config);
    }
  }

  /*--- Initialize the Jacobian matrix and residual, not needed for the reducer strategy
   *    as we set blocks (including diagonal ones) and completely overwrite. ---*/

  if (!reducerStrategy && !output) {
    linSysRes.SetValZero();
    if (implicit)
      jacobian.SetValDiagonalZero();
    else {
      SU2_OMP_BARRIER
    }  // because of "nowait" in LinSysRes
  }
}

void CEulerSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                 unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED
  const auto innerIter = config->GetInnerIter();
  const bool muscl = config->GetMUSCLFlow() && (iMesh == MESH_0);
  const bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE) && (innerIter <= config->GetLimiterIter());
  const bool vanAlbada = (config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE);

  /*--- Common preprocessing steps. ---*/

  CommonPreprocessing(geometry, solverContainer, config, iMesh, iRKStep, runTimeEqSystem, output);

  /*--- Upwind second order reconstruction ---*/

  if (!output && muscl && !center) {
    /*--- Gradient computation for MUSCL reconstruction. ---*/

    switch (config->GetKindGradientMethodRecon()) {
      case GREEN_GAUSS:
        SetPrimitiveGradientGG(geometry, config, true);
        break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES:
        SetPrimitiveGradientLS(geometry, config, true);
        break;
      default:
        break;
    }

    /*--- Limiter computation ---*/

    if (limiter && !vanAlbada) SetPrimitiveLimiter(geometry, config);
  }
}

unsigned long CEulerSolver::SetPrimitiveVariables(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Number of non-physical points, local to the thread, needs
   *    further reduction if function is called in parallel ---*/
  unsigned long nonPhysicalPoints = 0;

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Compressible flow, primitive variables nDim+9, (T, vx, vy, vz, P, rho, h, c, lamMu, eddyMu, ThCond, Cp) ---*/

    bool physical = nodes->SetPrimVar(iPoint, GetFluidModel());
    nodes->SetSecondaryVar(iPoint, GetFluidModel());

    /* Check for non-realizable states for reporting. */

    if (!physical) nonPhysicalPoints++;
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  return nonPhysicalPoints;
}

void CEulerSolver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                               unsigned long iteration) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      return 0.5 * (nodes.GetSoundSpeed(iPoint) + nodes.GetSoundSpeed(jPoint));
    }

    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetSoundSpeed(iPoint);
    }

  } soundSpeed;

  /*--- Define an object to compute the viscous eigenvalue. ---*/
  struct LambdaVisc {
    const su2double gamma, prandtlTurb;

    LambdaVisc(su2double g, su2double pt) : gamma(g), prandtlTurb(pt) {}

    FORCEINLINE su2double Lambda(su2double laminarVisc, su2double eddyVisc, su2double density, su2double cp,
                                 su2double thermalCond) const {
      su2double lambda1 = (4.0 / 3.0) * (laminarVisc + eddyVisc);
      /// TODO: (REAL_GAS) removing gamma as it cannot work with FLUIDPROP
      su2double lambda2 = (thermalCond / cp + eddyVisc / prandtlTurb) * gamma;
      return (lambda1 + lambda2) / density;
    }

    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      su2double laminarVisc = 0.5 * (nodes.GetLaminarViscosity(iPoint) + nodes.GetLaminarViscosity(jPoint));
      su2double eddyVisc = 0.5 * (nodes.GetEddyViscosity(iPoint) + nodes.GetEddyViscosity(jPoint));
      su2double density = 0.5 * (nodes.GetDensity(iPoint) + nodes.GetDensity(jPoint));
      su2double thermalCond = 0.5 * (nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivity(jPoint));
      su2double cp = 0.5 * (nodes.GetSpecificHeatCp(iPoint) + nodes.GetSpecificHeatCp(jPoint));
      return Lambda(laminarVisc, eddyVisc, density, cp, thermalCond);
    }

    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint) const {
      su2double laminarVisc = nodes.GetLaminarViscosity(iPoint);
      su2double eddyVisc = nodes.GetEddyViscosity(iPoint);
      su2double density = nodes.GetDensity(iPoint);
      su2double thermalCond = nodes.GetThermalConductivity(iPoint);
      su2double cp = nodes.GetSpecificHeatCp(iPoint);
      return Lambda(laminarVisc, eddyVisc, density, cp, thermalCond);
    }

  } lambdaVisc(gamma, prandtlTurb);

  /*--- Now instantiate the generic implementation with the two functors above. ---*/

  SetTimeStepImpl(soundSpeed, lambdaVisc, geometry, solverContainer, config, iMesh, iteration);
}

void CEulerSolver::CenteredResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                    unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  EdgeFluxResidual(geometry, solverContainer, config);
}

void CEulerSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool idealGas = (config->GetKindFluidModel() == STANDARD_AIR) || (config->GetKindFluidModel() == IDEAL_GAS);
  const bool lowMachCorr = config->LowMachCorrection();

  /*--- Use vectorization if the scheme supports it. ---*/
  if (idealGas && !lowMachCorr) {
    if (config->GetKindUpwindFlow() == UPWIND::ROE || config->GetKindUpwindFlow() == UPWIND::MSW) {
      EdgeFluxResidual(geometry, solverContainer, config);
      return;
    }
  }

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool boundedScalar = config->GetBoundedScalar();

  const bool msw = (config->GetKindUpwindFlow() == UPWIND::MSW);
  const bool roeTurkel = (config->GetKindUpwindFlow() == UPWIND::TURKEL);
  const auto kindDissipation = config->GetKindRoeLowDiss();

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

  /*--- Static arrays of MUSCL-reconstructed primitives and secondaries (thread safety). ---*/
  su2double primitiveI[MAXNVAR] = {0.0}, primitiveJ[MAXNVAR] = {0.0};
  su2double secondaryI[MAXNVAR] = {0.0}, secondaryJ[MAXNVAR] = {0.0};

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
    for (auto k = 0ul; k < color.size; ++k) {
      auto iEdge = color.indices[k];

      /*--- Points in edge and normal vectors ---*/

      auto iPoint = geometry->edges->GetNode(iEdge, 0);
      auto jPoint = geometry->edges->GetNode(iEdge, 1);

      numerics->SetNormal(geometry->edges->GetNormal(iEdge));

      auto coordI = geometry->nodes->GetCoord(iPoint);
      auto coordJ = geometry->nodes->GetCoord(jPoint);

      /*--- Roe Turkel preconditioning ---*/

      if (roeTurkel) {
        numerics->SetVelocity2Inf(GeometryToolbox::SquaredNorm(nDim, config->GetVelocityFreeStream()));
      }

      /*--- Grid movement ---*/

      if (dynamicGrid) {
        numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));
      }

      /*--- Get primitive and secondary variables ---*/

      auto vI = nodes->GetPrimitive(iPoint);
      auto vJ = nodes->GetPrimitive(jPoint);

      const su2double* sI = idealGas ? nullptr : nodes->GetSecondary(iPoint);
      const su2double* sJ = idealGas ? nullptr : nodes->GetSecondary(jPoint);

      /*--- Set them with or without high order reconstruction using MUSCL strategy. ---*/

      if (!muscl) {
        numerics->SetPrimitive(vI, vJ);
        numerics->SetSecondary(sI, sJ);

      } else {
        /*--- Reconstruction ---*/

        su2double vectorIj[MAXNDIM] = {0.0};
        GeometryToolbox::Distance(nDim, coordJ, coordI, vectorIj);

        auto gradientI = nodes->GetGradientReconstruction(iPoint);
        auto gradientJ = nodes->GetGradientReconstruction(jPoint);

        for (auto iVar = 0u; iVar < nPrimVarGrad; iVar++) {
          const su2double vIj = vJ[iVar] - vI[iVar];

          const su2double projectGradI = MUSCLReconstruction(gradientI[iVar], vectorIj, vIj, kappa, musclRamp);
          const su2double projectGradJ = MUSCLReconstruction(gradientJ[iVar], vectorIj, vIj, kappa, musclRamp);

          su2double limI = 1.0;
          su2double limJ = 1.0;
          if (vanAlbada) {
            limI = LimiterHelpers<>::VanAlbadaFunction(projectGradI, vIj, EPS);
            limJ = LimiterHelpers<>::VanAlbadaFunction(projectGradJ, vIj, EPS);
          } else if (limiter) {
            limI = nodes->GetLimiterPrimitive(iPoint, iVar);
            limJ = nodes->GetLimiterPrimitive(jPoint, iVar);
          }
          limI *= (1 - static_cast<passivedouble>(nodes->outlierMitigation(iPoint)) /
                           CEulerVariable::MAX_OUTLIER_MITIGATION);
          limJ *= (1 - static_cast<passivedouble>(nodes->outlierMitigation(jPoint)) /
                           CEulerVariable::MAX_OUTLIER_MITIGATION);

          primitiveI[iVar] = vI[iVar] + 0.5 * limI * projectGradI;
          primitiveJ[iVar] = vJ[iVar] - 0.5 * limJ * projectGradJ;
        }

        /*--- Recompute the reconstructed quantities in a thermodynamically consistent way. ---*/

        if (!idealGas || lowMachCorr) {
          ComputeConsistentExtrapolation(GetFluidModel(), nDim, primitiveI, secondaryI);
          ComputeConsistentExtrapolation(GetFluidModel(), nDim, primitiveJ, secondaryJ);
        }

        /*--- Low-Mach number correction. ---*/

        if (lowMachCorr) {
          LowMachPrimitiveCorrection(GetFluidModel(), nDim, primitiveI, primitiveJ);
        }

        /*--- Check for non-physical solutions after reconstruction. If found, use the
         cell-average value of the solution. This is a locally 1st order approximation,
         which is typically only active during the start-up of a calculation. ---*/

        bool negPresOrRhoI = (primitiveI[primIdx.Pressure()] < 0.0) || (primitiveI[primIdx.Density()] < 0.0);
        bool negPresOrRhoJ = (primitiveJ[primIdx.Pressure()] < 0.0) || (primitiveJ[primIdx.Density()] < 0.0);

        su2double r = sqrt(fabs(primitiveJ[primIdx.Density()] / primitiveI[primIdx.Density()]));
        su2double sqVel = 0.0;
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          su2double roeVelocity =
              (r * primitiveJ[iDim + primIdx.Velocity()] + primitiveI[iDim + primIdx.Velocity()]) / (r + 1);
          sqVel += pow(roeVelocity, 2);
        }
        su2double roeEnthalpy = (r * primitiveJ[primIdx.Enthalpy()] + primitiveI[primIdx.Enthalpy()]) / (r + 1);

        const bool negSoundSpeed = ((gamma - 1) * (roeEnthalpy - 0.5 * sqVel) < 0.0);
        bool badRecon = negSoundSpeed || negPresOrRhoI || negPresOrRhoJ;
        badRecon = nodes->UpdateNonPhysicalEdgeCounter(iEdge, badRecon);
        counterLocal += badRecon;

        numerics->SetPrimitive(badRecon ? vI : primitiveI, badRecon ? vJ : primitiveJ);
        numerics->SetSecondary(badRecon ? sI : secondaryI, badRecon ? sJ : secondaryJ);
      }

      /*--- Roe Low Dissipation Scheme ---*/

      if (kindDissipation != NO_ROELOWDISS) {
        numerics->SetDissipation(nodes->GetRoeDissipation(iPoint), nodes->GetRoeDissipation(jPoint));
      }
      if (msw || kindDissipation == FD_DUCROS || kindDissipation == NTS_DUCROS) {
        numerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(jPoint));
      }
      if (kindDissipation == NTS || kindDissipation == NTS_DUCROS) {
        numerics->SetCoord(coordI, coordJ);
      }

      /*--- Compute the residual ---*/

      auto convResidual = numerics->ComputeResidual(config);

      if (boundedScalar) edgeMassFluxes[iEdge] = convResidual[0];

      /*--- Set the final value of the Roe dissipation coefficient ---*/

      if ((kindDissipation != NO_ROELOWDISS) && (mgLevel != MESH_0)) {
        nodes->SetRoeDissipation(iPoint, numerics->GetDissipation());
        nodes->SetRoeDissipation(jPoint, numerics->GetDissipation());
      }

      /*--- Update residual value ---*/

      if (reducerStrategy) {
        edgeFluxes.SetBlock(iEdge, convResidual);
      } else {
        linSysRes.AddBlock(iPoint, convResidual);
        linSysRes.SubtractBlock(jPoint, convResidual);
      }

      /*--- Viscous contribution, returns its Jacobians so that the matrix is updated once. ---*/

      const auto viscResidual =
          Viscous_Residual(iEdge, geometry, solverContainer, numericsContainer.Get(VISC_TERM), config);

      if (implicit) UpdateJacobian(iEdge, iPoint, jPoint, convResidual, viscResidual);
    }
    END_SU2_OMP_FOR
  }  // end color loop

  FinalizeResidualComputation(geometry, pausePreacc, counterLocal, config);
}

void CEulerSolver::ComputeConsistentExtrapolation(CFluidModel* valFluidModel, unsigned short nDim, su2double* primitive,
                                                  su2double* secondary) {
  SU2_ZONE_SCOPED
  const CEulerVariable::CIndices<unsigned short> valPrimIdx(nDim, 0);
  const su2double density = primitive[valPrimIdx.Density()];
  const su2double pressure = primitive[valPrimIdx.Pressure()];
  const su2double velocity2 = GeometryToolbox::SquaredNorm(nDim, &primitive[valPrimIdx.Velocity()]);

  valFluidModel->SetTDStatePrho(pressure, density);

  primitive[valPrimIdx.Temperature()] = valFluidModel->GetTemperature();
  primitive[valPrimIdx.Enthalpy()] = valFluidModel->GetStaticEnergy() + pressure / density + 0.5 * velocity2;
  primitive[valPrimIdx.SoundSpeed()] = valFluidModel->GetSoundSpeed();
  secondary[0] = valFluidModel->GetdPdrhoE();
  secondary[1] = valFluidModel->GetdPdeRho();
}

void CEulerSolver::LowMachPrimitiveCorrection(CFluidModel* valFluidModel, unsigned short nDim, su2double* primitiveI,
                                              su2double* primitiveJ) {
  SU2_ZONE_SCOPED
  unsigned short iDim;

  su2double velocity2I = 0.0;
  su2double velocity2J = 0.0;

  for (iDim = 0; iDim < nDim; iDim++) {
    velocity2I += pow(primitiveI[iDim + 1], 2);
    velocity2J += pow(primitiveJ[iDim + 1], 2);
  }
  su2double machI = sqrt(velocity2I) / primitiveI[nDim + 4];
  su2double machJ = sqrt(velocity2J) / primitiveJ[nDim + 4];

  su2double z = min(max(machI, machJ), 1.0);
  velocity2I = 0.0;
  velocity2J = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    su2double velICorr =
        (primitiveI[iDim + 1] + primitiveJ[iDim + 1]) / 2.0 + z * (primitiveI[iDim + 1] - primitiveJ[iDim + 1]) / 2.0;
    su2double velJCorr =
        (primitiveI[iDim + 1] + primitiveJ[iDim + 1]) / 2.0 + z * (primitiveJ[iDim + 1] - primitiveI[iDim + 1]) / 2.0;

    velocity2I += pow(velICorr, 2);
    velocity2J += pow(velJCorr, 2);

    primitiveI[iDim + 1] = velICorr;
    primitiveJ[iDim + 1] = velJCorr;
  }

  valFluidModel->SetEnergyPrho(primitiveI[nDim + 1], primitiveI[nDim + 2]);
  primitiveI[nDim + 3] =
      valFluidModel->GetStaticEnergy() + primitiveI[nDim + 1] / primitiveI[nDim + 2] + 0.5 * velocity2I;

  valFluidModel->SetEnergyPrho(primitiveJ[nDim + 1], primitiveJ[nDim + 2]);
  primitiveJ[nDim + 3] =
      valFluidModel->GetStaticEnergy() + primitiveJ[nDim + 1] / primitiveJ[nDim + 2] + 0.5 * velocity2J;
}

void CEulerSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool implicit = config->GetKindTimeIntScheme() == EULER_IMPLICIT;
  const bool viscous = config->GetViscous();
  const bool rotatingFrame = config->GetRotatingFrame();
  const bool axisymmetric = config->GetAxisymmetric();
  const bool gravity = (config->GetGravityForce() == YES);
  const bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  const bool bodyForce = config->GetBodyForce();
  const bool vorticityConfinement = config->GetVorticityConfinement();
  const bool idealGas = (config->GetKindFluidModel() == STANDARD_AIR) || (config->GetKindFluidModel() == IDEAL_GAS);
  const bool rans = (config->GetKindTurbModel() != TurbModel::NONE);

  /*--- Pick one numerics object per thread. ---*/
  CNumerics* numerics = numericsContainer.Get(SOURCE_FIRST_TERM);

  if (bodyForce) {
    /*--- Loop over all points ---*/
    AD::StartNoSharedReading();
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Load the conservative variables ---*/
      numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the rotating frame source residual ---*/
      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add the source valResidual to the total ---*/
      linSysRes.AddBlock(iPoint, valResidual);
    }
    END_SU2_OMP_FOR
    AD::EndNoSharedReading();
  }

  if (rotatingFrame) {
    /*--- Include the residual contribution from GCL due to the static
     mesh movement that is set for rotating frame. ---*/

    SetRotatingFrameGCL(geometry, config);

    /*--- Loop over all points ---*/
    AD::StartNoSharedReading();
    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Load the conservative variables ---*/
      numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the rotating frame source residual ---*/
      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add the source valResidual to the total ---*/
      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Add the implicit Jacobian contribution ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }
    END_SU2_OMP_FOR
    AD::EndNoSharedReading();
  }

  if (axisymmetric) {
    /*--- For viscous problems, we need an additional gradient. ---*/
    if (viscous) {
      ComputeAxisymmetricAuxGradients(geometry, config);
    }

    /*--- loop over points ---*/
    AD::StartNoSharedReading();
    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Set solution  ---*/
      numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Set control volume ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Set y coordinate ---*/
      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));

      /*--- Set primitive variables for viscous terms and/or generalised source ---*/
      if (!idealGas || viscous) numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(iPoint));

      /*--- Set secondary variables for generalised source ---*/
      if (!idealGas) numerics->SetSecondary(nodes->GetSecondary(iPoint), nodes->GetSecondary(iPoint));

      if (viscous) {
        /*--- Set gradient of primitive variables ---*/
        numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

        /*--- Set gradient of auxillary variables ---*/
        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

        /*--- Set turbulence kinetic energy ---*/
        if (rans) {
          CVariable* turbNodes = solverContainer[TURB_SOL]->GetNodes();
          numerics->SetTurbKineticEnergy(turbNodes->GetSolution(iPoint, 0), turbNodes->GetSolution(iPoint, 0));
        }
      }

      /*--- Compute Source term Residual ---*/
      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add Residual ---*/
      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Implicit part ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }

  AD::StartNoSharedReading();

  if (gravity) {
    /*--- loop over points ---*/
    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Set solution  ---*/
      numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Set control volume ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute Source term Residual ---*/
      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add Residual ---*/
      linSysRes.AddBlock(iPoint, valResidual);
    }
    END_SU2_OMP_FOR
  }

  if (harmonicBalance) {
    /*--- loop over points ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Get control volume ---*/
      su2double volume = geometry->nodes->GetVolume(iPoint);

      /*--- Get stored time spectral source term and add to residual ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) += volume * nodes->GetHarmonicBalanceSource(iPoint, iVar);
      }
    }
    END_SU2_OMP_FOR
  }

  if (vorticityConfinement) {
    CNumerics* secondNumerics = numericsContainer.Get(SOURCE_SECOND_TERM);

    /*--- calculate and set the average volume ---*/
    const su2double avgVolume = config->GetDomainVolume() / geometry->GetGlobalNPointDomain();
    secondNumerics->SetAvgVolume(avgVolume);

    /*--- set vorticity magnitude as auxilliary variable ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      const su2double vorticityMag = max(GeometryToolbox::Norm(3, nodes->GetVorticity(iPoint)), 1e-12);
      nodes->SetAuxVar(iPoint, 0, vorticityMag);
    }
    END_SU2_OMP_FOR

    /*--- calculate the gradient of the vorticity magnitude (AuxVarGradient) ---*/
    SetAuxVarGradientGG(geometry, config);

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      secondNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);
      secondNumerics->SetVorticity(nodes->GetVorticity(iPoint), nullptr);
      secondNumerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);
      secondNumerics->SetDistance(geometry->nodes->GetWallDistance(iPoint), 0);
      secondNumerics->SetVolume(geometry->nodes->GetVolume(iPoint));
      auto valResidual = secondNumerics->ComputeResidual(config);

      linSysRes.AddBlock(iPoint, valResidual);

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }
    END_SU2_OMP_FOR
  }

  /*--- Check if a verification solution is to be computed. ---*/

  if (verificationSolution) {
    if (verificationSolution->IsManufacturedSolution()) {
      /*--- Get the physical time. ---*/
      su2double time = 0.0;
      if (config->GetTimeMarching() != TimeMarching::STEADY) time = config->GetPhysicalTime();

      /*--- Loop over points ---*/
      SU2_OMP_FOR_DYN(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        /*--- Get control volume size. ---*/
        su2double volume = geometry->nodes->GetVolume(iPoint);

        /*--- Get the current point coordinates. ---*/
        const su2double* coor = geometry->nodes->GetCoord(iPoint);

        /*--- Get the MMS source term. ---*/
        vector<su2double> sourceMan(nVar, 0.0);
        verificationSolution->GetMMSSourceTerm(coor, time, sourceMan.data());

        /*--- Compute the residual for this control volume and subtract. ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++) {
          linSysRes(iPoint, iVar) -= sourceMan[iVar] * volume;
        }
      }
      END_SU2_OMP_FOR
    }
  }

  AD::EndNoSharedReading();

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, config, iMesh);
  }
}

void CEulerSolver::SetMaxEigenvalue(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      return 0.5 * (nodes.GetSoundSpeed(iPoint) + nodes.GetSoundSpeed(jPoint));
    }

    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetSoundSpeed(iPoint);
    }

  } soundSpeed;

  /*--- Instantiate generic implementation. ---*/

  SetMaxEigenvalueImpl(soundSpeed, geometry, config);
}

void CEulerSolver::SetUndivided_Laplacian(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Loop domain points. ---*/

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {
    const bool boundaryI = geometry->nodes->GetPhysicalBoundary(iPoint);
    const su2double pressureI = nodes->GetPressure(iPoint);

    /*--- Initialize. ---*/
    for (unsigned short iVar = 0; iVar < nVar; iVar++) nodes->SetUndLapl(iPoint, iVar, 0.0);

    /*--- Loop over the neighbors of point i. ---*/
    for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {
      bool boundaryJ = geometry->nodes->GetPhysicalBoundary(jPoint);

      /*--- If iPoint is boundary it only takes contributions from other boundary points. ---*/
      if (boundaryI && !boundaryJ) continue;

      /*--- Add solution differences, with correction for compressible flows which use the enthalpy. ---*/

      for (unsigned short iVar = 0; iVar < nVar; iVar++)
        nodes->AddUndLapl(iPoint, iVar, nodes->GetSolution(jPoint, iVar) - nodes->GetSolution(iPoint, iVar));

      su2double pressureJ = nodes->GetPressure(jPoint);
      nodes->AddUndLapl(iPoint, nVar - 1, pressureJ - pressureI);
    }
  }
  END_SU2_OMP_FOR

  /*--- Correct the Laplacian across any periodic boundaries. ---*/

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_LAPLACIAN);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_LAPLACIAN);
  }

  /*--- MPI parallelization ---*/

  InitiateComms(geometry, config, MpiQuantities::UNDIVIDED_LAPLACIAN);
  CompleteComms(geometry, config, MpiQuantities::UNDIVIDED_LAPLACIAN);
}

void CEulerSolver::SetCenteredDissipationSensor(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define an object for the sensor variable, pressure. ---*/
  struct SensVar {
    FORCEINLINE su2double operator()(const CEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetPressure(iPoint);
    }
  } sensVar;

  /*--- Instantiate generic implementation. ---*/
  SetCenteredDissipationSensorImpl(sensVar, geometry, config);
}

void CEulerSolver::SetUpwindDucrosSensor(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*---- Ducros sensor for iPoint and its neighbor points to avoid lower dissipation near shocks. ---*/

    su2double ducrosI = 0.0;
    const auto nNeigh = geometry->nodes->GetnPoint(iPoint);

    for (unsigned short iNeigh = 0; iNeigh <= nNeigh; iNeigh++) {
      auto jPoint = iPoint;  // when iNeigh == nNeigh
      if (iNeigh < nNeigh) jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);

      /*---- Dilatation for jPoint ---*/

      su2double uixi = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        uixi += nodes->GetGradientPrimitive(jPoint, iDim + 1, iDim);
      }

      /*--- Compute norm of vorticity ---*/

      const su2double* vorticity = nodes->GetVorticity(jPoint);
      su2double omega = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        omega += pow(vorticity[iDim], 2);
      }
      omega = sqrt(omega);

      su2double ducrosJ = 0.0;

      if (config->GetKindRoeLowDiss() == FD_DUCROS) {
        ducrosJ = -uixi / (fabs(uixi) + omega + 1e-20);
      } else if (config->GetKindRoeLowDiss() == NTS_DUCROS) {
        ducrosJ = pow(uixi, 2.0) / (pow(uixi, 2.0) + pow(omega, 2.0) + 1e-20);
      }
      ducrosI = max(ducrosI, ducrosJ);
    }

    nodes->SetSensor(iPoint, ducrosI);
  }
  END_SU2_OMP_FOR

  InitiateComms(geometry, config, MpiQuantities::SENSOR);
  CompleteComms(geometry, config, MpiQuantities::SENSOR);
}

void CEulerSolver::ExplicitRKIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                       unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  ExplicitIteration<RUNGE_KUTTA_EXPLICIT>(geometry, solverContainer, config, iRKStep);
}

void CEulerSolver::ClassicalRK4Iteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                         unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  ExplicitIteration<CLASSICAL_RK4_EXPLICIT>(geometry, solverContainer, config, iRKStep);
}

void CEulerSolver::ExplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  ExplicitIteration<EULER_EXPLICIT>(geometry, solverContainer, config, 0);
}

void CEulerSolver::PrepareImplicitIteration(CGeometry* geometry, CSolver**, CConfig* config) {
  SU2_ZONE_SCOPED

  struct LowMachPrec {
    const CEulerSolver* solver;
    const bool active;
    su2activematrix matrix;

    LowMachPrec(const CEulerSolver* s, bool a, unsigned short nVar) : solver(s), active(a) {
      if (active) matrix.resize(nVar, nVar);
    }

    FORCEINLINE const su2activematrix& operator()(const CConfig* config, unsigned long iPoint, su2double delta) {
      solver->SetPreconditioner(config, iPoint, delta, matrix);
      return matrix;
    }

  } precond(this, config->LowMachPreconditioning() || (config->GetKindUpwindFlow() == UPWIND::TURKEL), nVar);

  PrepareImplicitIterationImpl(precond, geometry, config);
}

void CEulerSolver::ComputeUnderRelaxationFactor(const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Loop over the solution update given by relaxing the linear system for this
   * nonlinear iteration and impose a limit on the maximum percentage that the
   * density and static energy can change. */

  const su2double allowableRatio = config->GetMaxUpdateFractionFlow();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    su2double ratio = fabs(linSysSol(iPoint, 0)) / max(nodes->GetSolution(iPoint, 0), EPS);
    su2double eOld = nodes->GetSolution(iPoint, nVar - 1);
    su2double eNew = eOld + linSysSol(iPoint, nVar - 1);
    /*--- rho*e = rho*E - |rho*u|^2 / (2*rho), with the old and the proposed new density. ---*/
    /*--- Materialize CoDi expressions: GetSolution returns temporary active scalars. ---*/
    const su2double rhoOld = max(nodes->GetSolution(iPoint, 0), EPS);
    const su2double rhoNew = max(rhoOld + linSysSol(iPoint, 0), EPS);
    for (auto jVar = 1u; jVar <= nDim; jVar++) {
      eOld -= 0.5 * pow(nodes->GetSolution(iPoint, jVar), 2) / rhoOld;
      eNew -= 0.5 * pow(nodes->GetSolution(iPoint, jVar) + linSysSol(iPoint, jVar), 2) / rhoNew;
    }
    ratio = fmax(ratio, fabs(eNew - eOld) / max(eOld, EPS));

    su2double localUnderRelaxation = fmin(allowableRatio / fmax(ratio, EPS), 1);

    /* Threshold the relaxation factor in the event that there is
     a very small value. This helps avoid catastrophic crashes due
     to non-realizable states by canceling the update. */

    if (localUnderRelaxation < 1e-10) localUnderRelaxation = 0.0;

    nodes->SetUnderRelaxation(iPoint, localUnderRelaxation);
  }
  END_SU2_OMP_FOR
}

void CEulerSolver::IdentifySolutionOutliers(const CConfig* config, unsigned long iter) {
  SU2_ZONE_SCOPED

  const unsigned long startIteration = config->GetOutlierMitigationParam()[0];
  const unsigned long updateFrequency = config->GetOutlierMitigationParam()[1];
  const unsigned long printFrequency = config->GetOutlierMitigationParam()[2];
  const int nSigma = config->GetOutlierMitigationParam()[3];

  if (iter < startIteration) return;

  auto determineBinAndUpdatePoint = [&](const unsigned long iPoint) {
    const su2double t = nodes->GetTemperature(iPoint);
    const auto i =
        nSigma + min(max(-nSigma, SU2_TYPE::Int((t - meanTemperature) / max(stdDevTemperature, EPS))), nSigma);
    if (i == 0 || i == 2 * nSigma) {
      if (nodes->outlierMitigation(iPoint) == 0) {
        /*--- Start mitigating with maximum strength if the point was just identified as outlier. ---*/
        nodes->outlierMitigation(iPoint) = CEulerVariable::MAX_OUTLIER_MITIGATION;
      } else if (nodes->outlierMitigation(iPoint) < CEulerVariable::MAX_OUTLIER_MITIGATION) {
        /*--- The point became an outlier again after reducing mitigations (below), increase them slowly. ---*/
        ++nodes->outlierMitigation(iPoint);
      }
    } else if (nodes->outlierMitigation(iPoint) > 0) {
      /*--- Not an outlier anymore, try to slowly reduce the mitigations. ---*/
      --nodes->outlierMitigation(iPoint);
    }
    return i;
  };

  /*--- Recompute mean and std deviation of temperature or use the stored values. ---*/
  if (iter == startIteration || iter % updateFrequency == 0) {
    su2double localSum = 0;
    static unsigned long nPointGlobal;
    SU2_OMP_MASTER
    meanTemperature = 0;
    END_SU2_OMP_MASTER

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {
      localSum += nodes->GetTemperature(iPoint);
    }
    END_SU2_OMP_FOR

    AtomicAdd(localSum, meanTemperature);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      su2double tmp[2] = {meanTemperature, static_cast<su2double>(nPointDomain)}, global[2];
      SU2_MPI::Allreduce(tmp, global, 2, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      nPointGlobal = static_cast<unsigned long>(SU2_TYPE::GetValue(global[1]));
      meanTemperature = global[0] / global[1];
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    localSum = 0;
    SU2_OMP_MASTER
    stdDevTemperature = 0;
    END_SU2_OMP_MASTER

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
      localSum += pow(meanTemperature - nodes->GetTemperature(iPoint), 2);
    }
    END_SU2_OMP_FOR

    AtomicAdd(localSum, stdDevTemperature);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      SU2_MPI::Allreduce(&stdDevTemperature, &localSum, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      stdDevTemperature = sqrt(localSum / nPointGlobal);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    const auto nBins = 2 * nSigma + 2;
    std::vector<unsigned long> bins(nBins, 0);
    unsigned long nPointLocal = 0;
    SU2_OMP_MASTER
    nPointGlobal = 0;
    END_SU2_OMP_MASTER

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
      const auto i = determineBinAndUpdatePoint(iPoint);
      if (iPoint < nPointDomain) {
        nPointLocal += static_cast<unsigned long>(nodes->outlierMitigation(iPoint) > 0);

        SU2_OMP_ATOMIC
        ++bins[i];
      }
    }
    END_SU2_OMP_FOR

    AtomicAdd(nPointLocal, nPointGlobal);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    if (iter == 0 || iter % (updateFrequency * printFrequency) == 0) {
      bins.back() = nPointGlobal;
      std::vector<unsigned long> global(nBins);
      SU2_MPI::Reduce(bins.data(), global.data(), nBins, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
      if (rank == MASTER_NODE) {
        PrintingToolbox::CTablePrinter outlierTable(&std::cout);
        outlierTable.AddColumn("Mean T", 12);
        outlierTable.AddColumn("StdDev", 12);
        outlierTable.AddColumn("< -" + std::to_string(nSigma), 12);
        for (int i = -nSigma; i < nSigma; ++i) {
          const int jump = (i == -1);
          outlierTable.AddColumn(std::to_string(i) + " to " + std::to_string(i + 1 + jump), 12);
          i += jump;
        }
        outlierTable.AddColumn("> " + std::to_string(nSigma), 12);
        outlierTable.AddColumn("#Mitig.", 12);
        outlierTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
        outlierTable.PrintHeader();
        outlierTable << meanTemperature << stdDevTemperature;
        for (const auto n : global) outlierTable << n;
        outlierTable.PrintFooter();
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

  } else {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
      (void)determineBinAndUpdatePoint(iPoint);
    }
    END_SU2_OMP_FOR
  }
}

void CEulerSolver::SetPreconditioner(const CConfig* config, unsigned long iPoint, su2double delta,
                                     su2activematrix& preconditioner) const {
  SU2_ZONE_SCOPED

  unsigned short iDim, jDim, iVar, jVar;
  su2double localMach, rho, enthalpy, soundspeed, sqVel;
  su2double* uI = nullptr;
  su2double betaMax = config->GetmaxTurkelBeta();
  su2double machInfty2, machLim2, aux, parameter;

  /*--- Variables to calculate the preconditioner parameter Beta ---*/
  localMach = sqrt(nodes->GetVelocity2(iPoint)) / nodes->GetSoundSpeed(iPoint);

  /*--- Weiss and Smith Preconditioning---*/
  machInfty2 = pow(config->GetMach(), 2.0);
  machLim2 = pow(0.00001, 2.0);
  aux = max(pow(localMach, 2.0), machLim2);
  parameter = min(1.0, max(aux, betaMax * machInfty2));

  uI = nodes->GetSolution(iPoint);

  rho = uI[0];
  enthalpy = nodes->GetEnthalpy(iPoint);
  soundspeed = nodes->GetSoundSpeed(iPoint);
  sqVel = nodes->GetVelocity2(iPoint);

  /*---Calculating the inverse of the preconditioning matrix that multiplies the time derivative  */
  preconditioner[0][0] = 0.5 * sqVel;
  preconditioner[0][nVar - 1] = 1.0;
  for (iDim = 0; iDim < nDim; iDim++) preconditioner[0][1 + iDim] = -1.0 * uI[iDim + 1] / rho;

  for (iDim = 0; iDim < nDim; iDim++) {
    preconditioner[iDim + 1][0] = 0.5 * sqVel * uI[iDim + 1] / rho;
    preconditioner[iDim + 1][nVar - 1] = uI[iDim + 1] / rho;
    for (jDim = 0; jDim < nDim; jDim++) {
      preconditioner[iDim + 1][1 + jDim] = -1.0 * uI[jDim + 1] / rho * uI[iDim + 1] / rho;
    }
  }

  preconditioner[nVar - 1][0] = 0.5 * sqVel * enthalpy;
  preconditioner[nVar - 1][nVar - 1] = enthalpy;
  for (iDim = 0; iDim < nDim; iDim++) preconditioner[nVar - 1][1 + iDim] = -1.0 * uI[iDim + 1] / rho * enthalpy;

  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      preconditioner[iVar][jVar] =
          (parameter - 1.0) * ((gamma - 1.0) / (soundspeed * soundspeed)) * preconditioner[iVar][jVar];
      if (iVar == jVar) preconditioner[iVar][iVar] += 1.0;

      preconditioner[iVar][jVar] *= delta;
    }
  }
}

void CEulerSolver::GetPowerProperties(CGeometry* geometry, CConfig* config, unsigned short iMesh, bool output) {
  SU2_ZONE_SCOPED

  unsigned short iDim, iMarker, jMarker;
  unsigned long iVertex, iPoint;
  su2double *vInlet = nullptr, *vOutlet = nullptr, pressure, temperature, velocity[3], vn, velocity2, density, area,
            soundSpeed, totalPressure, velInfty2, ramDrag, totalTemperature, velocityJet, velInfty, maxPressure,
            minPressure, mfr, infVel2;
  su2double deltaPressure = 0.0, deltaThrust = 0.0, deltaTorque = 0.0;
  unsigned short iMarkerInlet, iMarkerOutlet, nMarkerInlet, nMarkerOutlet;
  string inletTagBound, outletTagBound;
  su2double deltaPress = 0.0, deltaTemp = 0.0, totalPressRatio = 0.0, totalTempRatio = 0.0, staticPressRatio = 0.0,
            staticTempRatio = 0.0, netThrust = 0.0, grossThrust = 0.0, power = 0.0, massFlow = 0.0, mach = 0.0,
            force = 0.0;
  bool reverseFlow, engine = false, pair = true;
  su2double auxVector[MAXNDIM] = {0.0};

  su2double gasConstant = config->GetGasConstantND();
  su2double cp = gasConstant * gamma / (gamma - 1.0);
  su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  su2double beta = config->GetAoS() * PI_NUMBER / 180.0;
  bool writeHeads =
      ((((config->GetInnerIter() % (config->GetScreenWrtFreq(2) * 40)) == 0) && (config->GetInnerIter() != 0)) ||
       (config->GetInnerIter() == 1));
  bool evaluateBC = ((((config->GetInnerIter() % (config->GetBcEvalFreq())) == 0)) || (config->GetInnerIter() == 1) ||
                     (config->GetDiscreteAdjoint()));

  if ((config->GetnMarkerEngineInflow() != 0) || (config->GetnMarkerEngineExhaust() != 0)) engine = true;
  if ((config->GetnMarkerActDiskInlet() != 0) || (config->GetnMarkerActDiskOutlet() != 0)) engine = false;
  if ((config->GetnMarkerEngineInflow()) != (config->GetnMarkerEngineExhaust())) pair = false;

  if (engine) {
    nMarkerInlet = config->GetnMarkerEngineInflow();
    nMarkerOutlet = config->GetnMarkerEngineExhaust();
  } else {
    nMarkerInlet = config->GetnMarkerActDiskInlet();
    nMarkerOutlet = config->GetnMarkerActDiskOutlet();
  }

  /*--- Evaluate the MPI for the actuator disk IO ---*/

  if (evaluateBC) {
    auto* inletMassFlow = new su2double[config->GetnMarkerAll()]();
    auto* inletReverseMassFlow = new su2double[config->GetnMarkerAll()]();
    auto* inletPressure = new su2double[config->GetnMarkerAll()]();
    auto* inletMach = new su2double[config->GetnMarkerAll()]();
    auto* inletMaxPressure = new su2double[config->GetnMarkerAll()]();
    auto* inletMinPressure = new su2double[config->GetnMarkerAll()]();
    auto* inletTotalPressure = new su2double[config->GetnMarkerAll()]();
    auto* inletTemperature = new su2double[config->GetnMarkerAll()]();
    auto* inletTotalTemperature = new su2double[config->GetnMarkerAll()]();
    auto* inletArea = new su2double[config->GetnMarkerAll()]();
    auto* inletRamDrag = new su2double[config->GetnMarkerAll()]();
    auto* inletForce = new su2double[config->GetnMarkerAll()]();
    auto* inletPower = new su2double[config->GetnMarkerAll()]();
    auto* inletXCG = new su2double[config->GetnMarkerAll()]();
    auto* inletYCG = new su2double[config->GetnMarkerAll()]();
    auto* inletZCG = new su2double[config->GetnMarkerAll()]();

    auto* outletMassFlow = new su2double[config->GetnMarkerAll()]();
    auto* outletPressure = new su2double[config->GetnMarkerAll()]();
    auto* outletTotalPressure = new su2double[config->GetnMarkerAll()]();
    auto* outletTemperature = new su2double[config->GetnMarkerAll()]();
    auto* outletTotalTemperature = new su2double[config->GetnMarkerAll()]();
    auto* outletArea = new su2double[config->GetnMarkerAll()]();
    auto* outletGrossThrust = new su2double[config->GetnMarkerAll()]();
    auto* outletForce = new su2double[config->GetnMarkerAll()]();
    auto* outletPower = new su2double[config->GetnMarkerAll()]();

    auto* outletDeltaP = new su2double[config->GetnMarkerAll()]();
    auto* outletThrust = new su2double[config->GetnMarkerAll()]();
    auto* outletTorque = new su2double[config->GetnMarkerAll()]();

    /*--- Comute massFlow, average temp, press, etc. ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      minPressure = +1E10;
      maxPressure = -1E10;

      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ENGINE_INFLOW)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (geometry->nodes->GetDomain(iPoint)) {
            vInlet = nodes->GetPrimitive(iPoint);

            geometry->vertex[iMarker][iVertex]->GetNormal(auxVector);

            temperature = vInlet[0];
            pressure = vInlet[nDim + 1];

            density = vInlet[nDim + 2];
            soundSpeed = sqrt(gamma * pressure / density);

            velocity2 = 0.0;
            massFlow = 0.0;
            velInfty2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocity[iDim] = vInlet[iDim + 1];
              velocity2 += velocity[iDim] * velocity[iDim];
              velInfty2 += GetVelocityInf(iDim) * GetVelocityInf(iDim);
              massFlow -= auxVector[iDim] * velocity[iDim] * density;
            }

            area = GeometryToolbox::Norm(nDim, auxVector);
            vn = 0.0;
            reverseFlow = false;
            for (iDim = 0; iDim < nDim; iDim++) {
              vn -= velocity[iDim] * auxVector[iDim] / area;
            }
            if (vn < 0.0) {
              reverseFlow = true;
            }

            velInfty = sqrt(velInfty2);
            mach = sqrt(velocity2) / soundSpeed;
            totalPressure = pressure * pow(1.0 + mach * mach * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0));
            totalTemperature = temperature * (1.0 + mach * mach * 0.5 * (gamma - 1.0));
            minPressure = min(minPressure, totalPressure);
            maxPressure = max(maxPressure, totalPressure);

            ramDrag = massFlow * velInfty;

            inletMassFlow[iMarker] += massFlow;
            inletPressure[iMarker] += pressure * massFlow;
            inletMach[iMarker] += mach * massFlow;
            inletMinPressure[iMarker] = min(minPressure, inletMinPressure[iMarker]);
            inletMaxPressure[iMarker] = max(maxPressure, inletMaxPressure[iMarker]);
            inletTotalPressure[iMarker] += totalPressure * massFlow;
            inletTemperature[iMarker] += temperature * massFlow;
            inletTotalTemperature[iMarker] += totalTemperature * massFlow;
            inletArea[iMarker] += area;
            inletRamDrag[iMarker] += ramDrag;
            inletPower[iMarker] += massFlow * cp * totalTemperature;
            if (reverseFlow) inletReverseMassFlow[iMarker] += massFlow;

            su2double inletForceX = -(pressure - pressureInf) * auxVector[0] + massFlow * velocity[0];
            su2double inletForceY = -(pressure - pressureInf) * auxVector[1] + massFlow * velocity[1];
            su2double inletForceZ = 0.0;
            if (nDim == 3) inletForceZ = -(pressure - pressureInf) * auxVector[2] + massFlow * velocity[2];
            inletForce[iMarker] +=
                inletForceX * cos(alpha) * cos(beta) + inletForceY * sin(beta) + inletForceZ * sin(alpha) * cos(beta);

            inletXCG[iMarker] += geometry->nodes->GetCoord(iPoint, 0) * area;
            inletYCG[iMarker] += geometry->nodes->GetCoord(iPoint, 1) * area;
            if (nDim == 3) inletZCG[iMarker] += geometry->nodes->GetCoord(iPoint, 2) * area;
          }
        }
      }

      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ENGINE_EXHAUST)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (geometry->nodes->GetDomain(iPoint)) {
            vOutlet = nodes->GetPrimitive(iPoint);

            geometry->vertex[iMarker][iVertex]->GetNormal(auxVector);

            temperature = vOutlet[0];
            pressure = vOutlet[nDim + 1];

            density = vOutlet[nDim + 2];
            soundSpeed = sqrt(gamma * pressure / density);

            velocity2 = 0.0;
            massFlow = 0.0;
            velInfty2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocity[iDim] = vOutlet[iDim + 1];
              velocity2 += velocity[iDim] * velocity[iDim];
              velInfty2 += GetVelocityInf(iDim) * GetVelocityInf(iDim);
              massFlow += auxVector[iDim] * velocity[iDim] * density;
            }

            velInfty = sqrt(velInfty2);
            area = GeometryToolbox::Norm(nDim, auxVector);
            mach = sqrt(velocity2) / soundSpeed;
            totalPressure = pressure * pow(1.0 + mach * mach * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0));
            totalTemperature = temperature * (1.0 + mach * mach * 0.5 * (gamma - 1.0));
            velocityJet = sqrt(velocity2);
            deltaPressure = actDiskDeltaPR[iMarker][iVertex];
            deltaThrust = actDiskThrustR[iMarker][iVertex];
            deltaTorque = actDiskTorqueR[iMarker][iVertex];

            grossThrust = massFlow * velocityJet;

            outletMassFlow[iMarker] += massFlow;
            outletPressure[iMarker] += pressure * massFlow;
            outletTotalPressure[iMarker] += totalPressure * massFlow;
            outletTemperature[iMarker] += temperature * massFlow;
            outletTotalTemperature[iMarker] += totalTemperature * massFlow;
            outletArea[iMarker] += area;
            outletGrossThrust[iMarker] += grossThrust;
            outletPower[iMarker] += massFlow * cp * totalTemperature;
            outletDeltaP[iMarker] += deltaPressure * area;
            outletThrust[iMarker] += deltaThrust * area;
            outletTorque[iMarker] += deltaTorque * area;

            su2double outletForceX = -(pressure - pressureInf) * auxVector[0] - massFlow * velocity[0];
            su2double outletForceY = -(pressure - pressureInf) * auxVector[1] - massFlow * velocity[1];
            su2double outletForceZ = 0.0;
            if (nDim == 3) outletForceZ = -(pressure - pressureInf) * auxVector[2] - massFlow * velocity[2];

            if (nDim == 2) outletForce[iMarker] += outletForceX * cos(alpha) + outletForceY * sin(alpha);
            if (nDim == 3)
              outletForce[iMarker] += outletForceX * cos(alpha) * cos(beta) + outletForceY * sin(beta) +
                                      outletForceZ * sin(alpha) * cos(beta);
          }
        }
      }
    }

    /*--- Copy to the appropriate structure ---*/

    auto* inletMassFlowLocal = new su2double[nMarkerInlet]();
    auto* inletReverseMassFlowLocal = new su2double[nMarkerInlet]();
    auto* inletTemperatureLocal = new su2double[nMarkerInlet]();
    auto* inletTotalTemperatureLocal = new su2double[nMarkerInlet]();
    auto* inletPressureLocal = new su2double[nMarkerInlet]();
    auto* inletMachLocal = new su2double[nMarkerInlet]();
    auto* inletMinPressureLocal = new su2double[nMarkerInlet]();
    auto* inletMaxPressureLocal = new su2double[nMarkerInlet]();
    auto* inletPowerLocal = new su2double[nMarkerInlet]();
    auto* inletTotalPressureLocal = new su2double[nMarkerInlet]();
    auto* inletRamDragLocal = new su2double[nMarkerInlet]();
    auto* inletForceLocal = new su2double[nMarkerInlet]();
    auto* inletAreaLocal = new su2double[nMarkerInlet]();
    auto* inletXCGLocal = new su2double[nMarkerInlet]();
    auto* inletYCGLocal = new su2double[nMarkerInlet]();
    auto* inletZCGLocal = new su2double[nMarkerInlet]();

    auto* inletMassFlowTotal = new su2double[nMarkerInlet]();
    auto* inletReverseMassFlowTotal = new su2double[nMarkerInlet]();
    auto* inletPressureTotal = new su2double[nMarkerInlet]();
    auto* inletMachTotal = new su2double[nMarkerInlet]();
    auto* inletMinPressureTotal = new su2double[nMarkerInlet]();
    auto* inletMaxPressureTotal = new su2double[nMarkerInlet]();
    auto* inletPowerTotal = new su2double[nMarkerInlet]();
    auto* inletTotalPressureTotal = new su2double[nMarkerInlet]();
    auto* inletTemperatureTotal = new su2double[nMarkerInlet]();
    auto* inletTotalTemperatureTotal = new su2double[nMarkerInlet]();
    auto* inletRamDragTotal = new su2double[nMarkerInlet]();
    auto* inletForceTotal = new su2double[nMarkerInlet]();
    auto* inletAreaTotal = new su2double[nMarkerInlet]();
    auto* inletXCGTotal = new su2double[nMarkerInlet]();
    auto* inletYCGTotal = new su2double[nMarkerInlet]();
    auto* inletZCGTotal = new su2double[nMarkerInlet]();

    auto* outletMassFlowLocal = new su2double[nMarkerOutlet]();
    auto* outletPressureLocal = new su2double[nMarkerOutlet]();
    auto* outletTotalPressureLocal = new su2double[nMarkerOutlet]();
    auto* outletTemperatureLocal = new su2double[nMarkerOutlet]();
    auto* outletTotalTemperatureLocal = new su2double[nMarkerOutlet]();
    auto* outletGrossThrustLocal = new su2double[nMarkerOutlet]();
    auto* outletForceLocal = new su2double[nMarkerOutlet]();
    auto* outletPowerLocal = new su2double[nMarkerOutlet]();
    auto* outletAreaLocal = new su2double[nMarkerOutlet]();
    auto* outletDeltaPLocal = new su2double[nMarkerOutlet]();
    auto* outletThrustLocal = new su2double[nMarkerOutlet]();
    auto* outletTorqueLocal = new su2double[nMarkerOutlet]();

    auto* outletMassFlowTotal = new su2double[nMarkerOutlet]();
    auto* outletPressureTotal = new su2double[nMarkerOutlet]();
    auto* outletTotalPressureTotal = new su2double[nMarkerOutlet]();
    auto* outletTemperatureTotal = new su2double[nMarkerOutlet]();
    auto* outletTotalTemperatureTotal = new su2double[nMarkerOutlet]();
    auto* outletGrossThrustTotal = new su2double[nMarkerOutlet]();
    auto* outletForceTotal = new su2double[nMarkerOutlet]();
    auto* outletPowerTotal = new su2double[nMarkerOutlet]();
    auto* outletAreaTotal = new su2double[nMarkerOutlet]();
    auto* outletDeltaPTotal = new su2double[nMarkerOutlet]();
    auto* outletThrustTotal = new su2double[nMarkerOutlet]();
    auto* outletTorqueTotal = new su2double[nMarkerOutlet]();

    /*--- Copy the values to the local array for MPI ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ENGINE_INFLOW)) {
        for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
          if (config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET)
            inletTagBound = config->GetMarkerActDiskInletTagBound(iMarkerInlet);
          if (config->GetMarkerAllKindBC(iMarker) == ENGINE_INFLOW)
            inletTagBound = config->GetMarkerEngineInflowTagBound(iMarkerInlet);

          if (config->GetMarkerAllTagBound(iMarker) == inletTagBound) {
            inletMassFlowLocal[iMarkerInlet] += inletMassFlow[iMarker];
            inletReverseMassFlowLocal[iMarkerInlet] += inletReverseMassFlow[iMarker];
            inletPressureLocal[iMarkerInlet] += inletPressure[iMarker];
            inletMachLocal[iMarkerInlet] += inletMach[iMarker];
            inletMinPressureLocal[iMarkerInlet] += inletMinPressure[iMarker];
            inletMaxPressureLocal[iMarkerInlet] += inletMaxPressure[iMarker];
            inletTotalPressureLocal[iMarkerInlet] += inletTotalPressure[iMarker];
            inletTemperatureLocal[iMarkerInlet] += inletTemperature[iMarker];
            inletTotalTemperatureLocal[iMarkerInlet] += inletTotalTemperature[iMarker];
            inletRamDragLocal[iMarkerInlet] += inletRamDrag[iMarker];
            inletForceLocal[iMarkerInlet] += inletForce[iMarker];
            inletPowerLocal[iMarkerInlet] += inletPower[iMarker];
            inletAreaLocal[iMarkerInlet] += inletArea[iMarker];
            inletXCGLocal[iMarkerInlet] += inletXCG[iMarker];
            inletYCGLocal[iMarkerInlet] += inletYCG[iMarker];
            if (nDim == 3) inletZCGLocal[iMarkerInlet] += inletZCG[iMarker];
          }
        }
      }

      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ENGINE_EXHAUST)) {
        for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
          if (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)
            outletTagBound = config->GetMarkerActDiskOutletTagBound(iMarkerOutlet);
          if (config->GetMarkerAllKindBC(iMarker) == ENGINE_EXHAUST)
            outletTagBound = config->GetMarkerEngineExhaustTagBound(iMarkerOutlet);

          if (config->GetMarkerAllTagBound(iMarker) == outletTagBound) {
            outletMassFlowLocal[iMarkerOutlet] += outletMassFlow[iMarker];
            outletPressureLocal[iMarkerOutlet] += outletPressure[iMarker];
            outletTotalPressureLocal[iMarkerOutlet] += outletTotalPressure[iMarker];
            outletTemperatureLocal[iMarkerOutlet] += outletTemperature[iMarker];
            outletTotalTemperatureLocal[iMarkerOutlet] += outletTotalTemperature[iMarker];
            outletGrossThrustLocal[iMarkerOutlet] += outletGrossThrust[iMarker];
            outletForceLocal[iMarkerOutlet] += outletForce[iMarker];
            outletPowerLocal[iMarkerOutlet] += outletPower[iMarker];
            outletAreaLocal[iMarkerOutlet] += outletArea[iMarker];
            outletDeltaPLocal[iMarkerOutlet] += outletDeltaP[iMarker];
            outletThrustLocal[iMarkerOutlet] += outletThrust[iMarker];
            outletTorqueLocal[iMarkerOutlet] += outletTorque[iMarker];
          }
        }
      }
    }

    /*--- Correct the min max values for the MPI ---*/

    bool actDisk = false;
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ENGINE_INFLOW)) {
        actDisk = true;
        break;
      }
    }

    if (!actDisk) {
      for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
        inletMinPressureLocal[iMarkerInlet] = 1E10;
        inletMaxPressureLocal[iMarkerInlet] = -1E10;
      }
    }

    /*--- All the ranks to compute the total value ---*/

    SU2_MPI::Allreduce(inletMassFlowLocal, inletMassFlowTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletReverseMassFlowLocal, inletReverseMassFlowTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletPressureLocal, inletPressureTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletMachLocal, inletMachTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletMinPressureLocal, inletMinPressureTotal, nMarkerInlet, MPI_DOUBLE, MPI_MIN,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletMaxPressureLocal, inletMaxPressureTotal, nMarkerInlet, MPI_DOUBLE, MPI_MAX,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletTotalPressureLocal, inletTotalPressureTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletTemperatureLocal, inletTemperatureTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletTotalTemperatureLocal, inletTotalTemperatureTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletRamDragLocal, inletRamDragTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletForceLocal, inletForceTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletPowerLocal, inletPowerTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletAreaLocal, inletAreaTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletXCGLocal, inletXCGTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(inletYCGLocal, inletYCGTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    if (nDim == 3)
      SU2_MPI::Allreduce(inletZCGLocal, inletZCGTotal, nMarkerInlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    SU2_MPI::Allreduce(outletMassFlowLocal, outletMassFlowTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletPressureLocal, outletPressureTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletTotalPressureLocal, outletTotalPressureTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletTemperatureLocal, outletTemperatureTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletTotalTemperatureLocal, outletTotalTemperatureTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletGrossThrustLocal, outletGrossThrustTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletForceLocal, outletForceTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletPowerLocal, outletPowerTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletAreaLocal, outletAreaTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletDeltaPLocal, outletDeltaPTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletThrustLocal, outletThrustTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletTorqueLocal, outletTorqueTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    /*--- Compute the value of the average surface temperature and pressure and
     set the value in the config structure for future use ---*/

    for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
      if (inletAreaTotal[iMarkerInlet] != 0.0) {
        inletPressureTotal[iMarkerInlet] /= inletMassFlowTotal[iMarkerInlet];
        inletMachTotal[iMarkerInlet] /= inletMassFlowTotal[iMarkerInlet];
        inletTotalPressureTotal[iMarkerInlet] /= inletMassFlowTotal[iMarkerInlet];
        inletTemperatureTotal[iMarkerInlet] /= inletMassFlowTotal[iMarkerInlet];
        inletTotalTemperatureTotal[iMarkerInlet] /= inletMassFlowTotal[iMarkerInlet];
        inletXCGTotal[iMarkerInlet] /= inletAreaTotal[iMarkerInlet];
        inletYCGTotal[iMarkerInlet] /= inletAreaTotal[iMarkerInlet];
        if (nDim == 3) inletZCGTotal[iMarkerInlet] /= inletAreaTotal[iMarkerInlet];
      } else {
        inletPressureTotal[iMarkerInlet] = 0.0;
        inletMachTotal[iMarkerInlet] = 0.0;
        inletTotalPressureTotal[iMarkerInlet] = 0.0;
        inletTemperatureTotal[iMarkerInlet] = 0.0;
        inletTotalTemperatureTotal[iMarkerInlet] = 0.0;
        inletXCGTotal[iMarkerInlet] = 0.0;
        inletYCGTotal[iMarkerInlet] = 0.0;
        if (nDim == 3) inletZCGTotal[iMarkerInlet] = 0.0;
      }

      if (iMesh == MESH_0) {
        if (engine) {
          config->SetInflowMassFlow(iMarkerInlet, inletMassFlowTotal[iMarkerInlet]);
          config->SetInflowReverseMassFlow(iMarkerInlet, inletReverseMassFlowTotal[iMarkerInlet]);
          config->SetInflowPressure(iMarkerInlet, inletPressureTotal[iMarkerInlet]);
          config->SetInflowTotalPressure(iMarkerInlet, inletTotalPressureTotal[iMarkerInlet]);
          config->SetInflowTemperature(iMarkerInlet, inletTemperatureTotal[iMarkerInlet]);
          config->SetInflowTotalTemperature(iMarkerInlet, inletTotalTemperatureTotal[iMarkerInlet]);
          config->SetInflowRamDrag(iMarkerInlet, inletRamDragTotal[iMarkerInlet]);
          config->SetInflowForce(iMarkerInlet, inletForceTotal[iMarkerInlet]);
          config->SetInflowPower(iMarkerInlet, inletPowerTotal[iMarkerInlet]);
          config->SetInflowMach(iMarkerInlet, inletMachTotal[iMarkerInlet]);
        } else {
          config->SetActDiskInletMassFlow(iMarkerInlet, inletMassFlowTotal[iMarkerInlet]);
          config->SetActDiskInletReverseMassFlow(iMarkerInlet, inletReverseMassFlowTotal[iMarkerInlet]);
          config->SetActDiskInletPressure(iMarkerInlet, inletPressureTotal[iMarkerInlet]);
          config->SetActDiskInletTotalPressure(iMarkerInlet, inletTotalPressureTotal[iMarkerInlet]);
          config->SetActDiskInletTemperature(iMarkerInlet, inletTemperatureTotal[iMarkerInlet]);
          config->SetActDiskInletTotalTemperature(iMarkerInlet, inletTotalTemperatureTotal[iMarkerInlet]);
          config->SetActDiskInletRamDrag(iMarkerInlet, inletRamDragTotal[iMarkerInlet]);
          config->SetActDiskInletForce(iMarkerInlet, inletForceTotal[iMarkerInlet]);
          config->SetActDiskInletPower(iMarkerInlet, inletPowerTotal[iMarkerInlet]);
        }
      }
    }

    for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
      if (outletAreaTotal[iMarkerOutlet] != 0.0) {
        outletPressureTotal[iMarkerOutlet] /= outletMassFlowTotal[iMarkerOutlet];
        outletTotalPressureTotal[iMarkerOutlet] /= outletMassFlowTotal[iMarkerOutlet];
        outletTemperatureTotal[iMarkerOutlet] /= outletMassFlowTotal[iMarkerOutlet];
        outletTotalTemperatureTotal[iMarkerOutlet] /= outletMassFlowTotal[iMarkerOutlet];
      } else {
        outletPressureTotal[iMarkerOutlet] = 0.0;
        outletTotalPressureTotal[iMarkerOutlet] = 0.0;
        outletTemperatureTotal[iMarkerOutlet] = 0.0;
        outletTotalTemperatureTotal[iMarkerOutlet] = 0.0;
      }

      if (iMesh == MESH_0) {
        if (engine) {
          config->SetExhaustMassFlow(iMarkerOutlet, outletMassFlowTotal[iMarkerOutlet]);
          config->SetExhaustPressure(iMarkerOutlet, outletPressureTotal[iMarkerOutlet]);
          config->SetExhaustTotalPressure(iMarkerOutlet, outletTotalPressureTotal[iMarkerOutlet]);
          config->SetExhaustTemperature(iMarkerOutlet, outletTemperatureTotal[iMarkerOutlet]);
          config->SetExhaustTotalTemperature(iMarkerOutlet, outletTotalTemperatureTotal[iMarkerOutlet]);
          config->SetExhaustGrossThrust(iMarkerOutlet, outletGrossThrustTotal[iMarkerOutlet]);
          config->SetExhaustForce(iMarkerOutlet, outletForceTotal[iMarkerOutlet]);
          config->SetExhaustPower(iMarkerOutlet, outletPowerTotal[iMarkerOutlet]);
        } else {
          config->SetActDiskOutletMassFlow(iMarkerOutlet, outletMassFlowTotal[iMarkerOutlet]);
          config->SetActDiskOutletPressure(iMarkerOutlet, outletPressureTotal[iMarkerOutlet]);
          config->SetActDiskOutletTotalPressure(iMarkerOutlet, outletTotalPressureTotal[iMarkerOutlet]);
          config->SetActDiskOutletTemperature(iMarkerOutlet, outletTemperatureTotal[iMarkerOutlet]);
          config->SetActDiskOutletTotalTemperature(iMarkerOutlet, outletTotalTemperatureTotal[iMarkerOutlet]);
          config->SetActDiskOutletGrossThrust(iMarkerOutlet, outletGrossThrustTotal[iMarkerOutlet]);
          config->SetActDiskOutletForce(iMarkerOutlet, outletForceTotal[iMarkerOutlet]);
          config->SetActDiskOutletPower(iMarkerOutlet, outletPowerTotal[iMarkerOutlet]);
          config->SetActDiskOutletThrustBEM(iMarkerOutlet, outletThrustTotal[iMarkerOutlet]);
          config->SetActDiskOutletTorqueBEM(iMarkerOutlet, outletTorqueTotal[iMarkerOutlet]);
        }
      }
    }

    if (pair) {
      /*--- Store delta pressure, temperature, thrust, and area ---*/

      for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
        if (engine) {
          inletTagBound = config->GetMarkerEngineInflowTagBound(iMarkerInlet);
          jMarker = config->GetMarkerCfgFileEngineExhaust(inletTagBound);
          outletTagBound = config->GetMarkerCfgFileTagBound(jMarker);
        } else {
          inletTagBound = config->GetMarkerActDiskInletTagBound(iMarkerInlet);
          jMarker = config->GetMarkerCfgFileActDiskOutlet(inletTagBound);
          outletTagBound = config->GetMarkerCfgFileTagBound(jMarker);
        }

        su2double deltaPress = 0.0, deltaTemp = 0.0, netThrust = 0.0, grossThrust = 0.0, totalPressRatio = 0.0,
                  totalTempRatio = 0.0, staticPressRatio = 0.0, staticTempRatio = 0.0;

        if (engine) {
          deltaPress = config->GetExhaustPressure(outletTagBound) - config->GetInflowPressure(inletTagBound);
          deltaTemp = config->GetExhaustTemperature(outletTagBound) - config->GetInflowTemperature(inletTagBound);
          netThrust = config->GetExhaustGrossThrust(outletTagBound) - config->GetInflowRamDrag(inletTagBound);
          grossThrust = config->GetExhaustGrossThrust(outletTagBound);
          totalPressRatio =
              config->GetExhaustTotalPressure(outletTagBound) / config->GetInflowTotalPressure(inletTagBound);
          totalTempRatio =
              config->GetExhaustTotalTemperature(outletTagBound) / config->GetInflowTotalTemperature(inletTagBound);
          staticPressRatio = config->GetExhaustPressure(outletTagBound) / config->GetInflowPressure(inletTagBound);
          staticTempRatio = config->GetExhaustTemperature(outletTagBound) / config->GetInflowTemperature(inletTagBound);
          force = config->GetInflowForce(inletTagBound) + config->GetExhaustForce(outletTagBound);
          power = config->GetExhaustPower(outletTagBound) - config->GetInflowPower(inletTagBound);
        } else {
          deltaPress =
              config->GetActDiskOutletPressure(outletTagBound) - config->GetActDiskInletPressure(inletTagBound);
          deltaTemp =
              config->GetActDiskOutletTemperature(outletTagBound) - config->GetActDiskInletTemperature(inletTagBound);
          netThrust =
              config->GetActDiskOutletGrossThrust(outletTagBound) - config->GetActDiskInletRamDrag(inletTagBound);
          grossThrust = config->GetActDiskOutletGrossThrust(outletTagBound);
          totalPressRatio = config->GetActDiskOutletTotalPressure(outletTagBound) /
                            config->GetActDiskInletTotalPressure(inletTagBound);
          totalTempRatio = config->GetActDiskOutletTotalTemperature(outletTagBound) /
                           config->GetActDiskInletTotalTemperature(inletTagBound);
          staticPressRatio =
              config->GetActDiskOutletPressure(outletTagBound) / config->GetActDiskInletPressure(inletTagBound);
          staticTempRatio =
              config->GetActDiskOutletTemperature(outletTagBound) / config->GetActDiskInletTemperature(inletTagBound);
          force = config->GetActDiskInletForce(inletTagBound) + config->GetActDiskOutletForce(outletTagBound);
          power = config->GetActDiskOutletPower(outletTagBound) - config->GetActDiskInletPower(inletTagBound);
          massFlow = config->GetActDiskInletMassFlow(inletTagBound);
        }

        mach = inletMachTotal[iMarkerInlet];
        area = inletAreaTotal[iMarkerInlet];

        if (engine) {
          config->SetEngineMach(iMarkerInlet, mach);
          config->SetEngineForce(iMarkerInlet, force);
          config->SetEnginePower(iMarkerInlet, power);
          config->SetEngineNetThrust(iMarkerInlet, netThrust);
          config->SetEngineGrossThrust(iMarkerInlet, grossThrust);
          config->SetEngineArea(iMarkerInlet, area);
        } else {
          config->SetActDiskDeltaPress(iMarkerInlet, deltaPress);
          config->SetActDiskDeltaTemp(iMarkerInlet, deltaTemp);
          config->SetActDiskMach(iMarkerInlet, mach);
          config->SetActDiskForce(iMarkerInlet, force);
          config->SetActDiskPower(iMarkerInlet, power);
          config->SetActDiskMassFlow(iMarkerInlet, massFlow);
          config->SetActDiskTotalPressRatio(iMarkerInlet, totalPressRatio);
          config->SetActDiskTotalTempRatio(iMarkerInlet, totalTempRatio);
          config->SetActDiskStaticPressRatio(iMarkerInlet, staticPressRatio);
          config->SetActDiskStaticTempRatio(iMarkerInlet, staticTempRatio);
          config->SetActDiskNetThrust(iMarkerInlet, netThrust);
          config->SetActDiskGrossThrust(iMarkerInlet, grossThrust);
          config->SetActDiskArea(iMarkerInlet, area);
        }
      }

      /*--- Screen output using the values already stored in the config container ---*/

      if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
        cout.precision(5);
        cout.setf(ios::fixed, ios::floatfield);

        if (writeHeads && output && !config->GetDiscreteAdjoint()) {
          if (engine)
            cout << endl << "---------------------------- Engine properties --------------------------" << endl;
          else
            cout << endl << "------------------------ Actuator Disk properties -----------------------" << endl;
        }

        for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
          if (engine) {
            inletTagBound = config->GetMarkerEngineInflowTagBound(iMarkerInlet);
            jMarker = config->GetMarkerCfgFileEngineExhaust(inletTagBound);
            outletTagBound = config->GetMarkerCfgFileTagBound(jMarker);
          } else {
            inletTagBound = config->GetMarkerActDiskInletTagBound(iMarkerInlet);
            jMarker = config->GetMarkerCfgFileActDiskOutlet(inletTagBound);
            outletTagBound = config->GetMarkerCfgFileTagBound(jMarker);
          }

          if (engine) {
            netThrust = config->GetEngineNetThrust(iMarkerInlet);
            grossThrust = config->GetEngineGrossThrust(iMarkerInlet);
            power = config->GetEnginePower(iMarkerInlet);
            mach = config->GetEngineMach(iMarkerInlet);
            force = config->GetEngineForce(iMarkerInlet);
          } else {
            deltaPress = config->GetActDiskDeltaPress(iMarkerInlet);
            deltaTemp = config->GetActDiskDeltaTemp(iMarkerInlet);
            totalPressRatio = config->GetActDiskTotalPressRatio(iMarkerInlet);
            totalTempRatio = config->GetActDiskTotalTempRatio(iMarkerInlet);
            staticPressRatio = config->GetActDiskStaticPressRatio(iMarkerInlet);
            staticTempRatio = config->GetActDiskStaticTempRatio(iMarkerInlet);
            netThrust = config->GetActDiskNetThrust(iMarkerInlet);
            grossThrust = config->GetActDiskGrossThrust(iMarkerInlet);
            power = config->GetActDiskPower(iMarkerInlet);
            mach = config->GetActDiskMach(iMarkerInlet);
            force = config->GetActDiskForce(iMarkerInlet);
          }

          su2double valMachInf = config->GetMach();
          su2double valPressureInf = config->GetPressureFreeStreamND();

          su2double totalPressureInf =
              valPressureInf * pow(1.0 + valMachInf * valMachInf * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0));

          su2double minPressure = inletMinPressureTotal[iMarkerInlet] / totalPressureInf;
          su2double maxPressure = inletMaxPressureTotal[iMarkerInlet] / totalPressureInf;
          su2double avePressure = inletTotalPressureTotal[iMarkerInlet] / totalPressureInf;

          su2double refDensity = densityInf;
          su2double refArea = config->GetRefArea();
          su2double refVel2 = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) refVel2 += velocityInf[iDim] * velocityInf[iDim];

          su2double factor = (0.5 * refDensity * refArea * refVel2);
          su2double ref = config->GetDensityRef() * config->GetVelocityRef() * config->GetVelocityRef() * 1.0 * 1.0;
          su2double dmT = GetTotalCD() * factor;

          //          su2double ModDmT = 0.0;
          //          if (nDim == 2) ModDmT = sqrt(GetTotal_CFx()*GetTotal_CFx() +
          //                                       GetTotal_CFy()*GetTotal_CFy());
          //
          //          if (nDim == 3) ModDmT = sqrt(GetTotal_CFx()*GetTotal_CFx() +
          //                                       GetTotal_CFy()*GetTotal_CFy() +
          //                                       GetTotal_CFz()*GetTotal_CFz());
          //
          //          DmTVector[0] = GetTotal_CFx()/ModDmT;
          //          DmTVector[1] = GetTotal_CFy()/ModDmT;
          //          if (nDim == 3)  DmTVector[2] = GetTotal_CFz()/ModDmT;

          /*--- Set the aero drag ---*/

          su2double aeroDrag = dmT - force;
          su2double aeroCD = aeroDrag / factor;

          SetTotalAeroCD(aeroCD);

          /*--- Set the solid surface drag ---*/

          su2double solidDrag = dmT - force;
          su2double solidCD = solidDrag / factor;

          SetTotalSolidCD(solidCD);

          /*--- Set the net thrust value---*/

          su2double ct = netThrust / factor;

          SetTotalNetThrust(ct);

          /*--- Set the total power ---*/

          su2double powerHP = power * ref * config->GetVelocityRef() / 550.0;

          SetTotalPower(powerHP);

          /*--- Set the total reverseFlow ---*/

          su2double reverseFlow;
          if (engine)
            reverseFlow =
                fabs(config->GetInflowReverseMassFlow(iMarkerInlet) / config->GetInflowMassFlow(inletTagBound));
          else
            reverseFlow =
                fabs(config->GetActDiskReverseMassFlow(iMarkerInlet) / config->GetActDiskInletMassFlow(inletTagBound));

          SetTotalReverseFlow(reverseFlow);

          /*--- Set the total mass flow ratio ---*/

          infVel2 = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) infVel2 += velocityInf[iDim] * velocityInf[iDim];
          if (engine)
            mfr = fabs(config->GetInflowMassFlow(inletTagBound)) /
                  (densityInf * sqrt(infVel2) * config->GetHighliteArea());
          else
            mfr = fabs(config->GetActDiskInletMassFlow(inletTagBound)) /
                  (densityInf * sqrt(infVel2) * config->GetHighliteArea());
          SetTotalMFR(mfr);

          /*--- Evaluate shaft power and adiabatic efficiency (average) ---*/

          su2double pstatic1, p1, p2, t1, t2;
          if (engine) {
            pstatic1 = config->GetInflowPressure(inletTagBound);
            p1 = config->GetInflowTotalPressure(inletTagBound);
            p2 = config->GetExhaustTotalPressure(outletTagBound);
            t1 = config->GetInflowTotalTemperature(inletTagBound);
            t2 = config->GetExhaustTotalTemperature(outletTagBound);
          } else {
            pstatic1 = config->GetActDiskInletPressure(inletTagBound);
            p1 = config->GetActDiskInletTotalPressure(inletTagBound);
            p2 = config->GetActDiskOutletTotalPressure(outletTagBound);
            t1 = config->GetActDiskInletTotalTemperature(inletTagBound);
            t2 = config->GetActDiskOutletTotalTemperature(outletTagBound);
          }

          /*-- Set the propulsive efficiency ---*/

          su2double muProp = fabs(dmT) * sqrt(refVel2) / power;
          SetTotalPropEff(muProp);

          /*-- Set the bypass propulsive efficiency ---*/

          su2double muBypassProp = netThrust * sqrt(refVel2) / power;
          SetTotalByPassPropEff(muBypassProp);

          /*-- Set the fan adiabatic efficiency ---*/

          su2double muIsentropic = 0.0;
          if ((p2 / p1) > 0.0) muIsentropic = (t1 / (t2 - t1)) * (pow((p2 / p1), (gamma - 1.0) / gamma) - 1.0);
          SetTotalAdiabEff(muIsentropic);

          /*-- Set the polytropic efficiency ---*/

          su2double polyCoeff = 1.0 / (1.0 - log(t2 / t1) / log(p2 / p1));
          su2double muPolytropic = ((gamma - 1.0) / gamma) / ((polyCoeff - 1.0) / polyCoeff);
          SetTotalPolyEff(muPolytropic);

          if (writeHeads && output && !config->GetDiscreteAdjoint()) {
            if (iMarkerInlet > 0) cout << endl;

            /*--- Geometry defintion ---*/

            if (engine)
              cout << "Engine surfaces: " << inletTagBound << ", " << outletTagBound << "." << endl;
            else
              cout << "Actuator disk surfaces: " << inletTagBound << ", " << outletTagBound << "." << endl;

            if (nDim == 2) {
              if (config->GetSystemMeasurements() == SI)
                cout << "CG (m): (" << inletXCGTotal[iMarkerInlet] << ", " << inletYCGTotal[iMarkerInlet]
                     << "). Length (m): " << inletAreaTotal[iMarkerInlet] << "." << endl;
              else if (config->GetSystemMeasurements() == US)
                cout << "CG (in): (" << inletXCGTotal[iMarkerInlet] * 12.0 << ", " << inletYCGTotal[iMarkerInlet] * 12.0
                     << "). Length (in): " << inletAreaTotal[iMarkerInlet] * 12.0 << "." << endl;
              cout << endl;
            }

            if (nDim == 3) {
              if (config->GetSystemMeasurements() == SI)
                cout << "CG (m): (" << inletXCGTotal[iMarkerInlet] << ", " << inletYCGTotal[iMarkerInlet] << ", "
                     << inletZCGTotal[iMarkerInlet] << "). Area (m^2): " << inletAreaTotal[iMarkerInlet]
                     << ". Radius (m): " << sqrt(inletAreaTotal[iMarkerInlet] / PI_NUMBER) << "." << endl;
              else if (config->GetSystemMeasurements() == US)
                cout << "CG (in): (" << inletXCGTotal[iMarkerInlet] * 12.0 << ", " << inletYCGTotal[iMarkerInlet] * 12.0
                     << ", " << inletZCGTotal[iMarkerInlet] * 12.0
                     << "). Area (in^2): " << inletAreaTotal[iMarkerInlet] * 12.0 * 12.0 << "." << endl;
              cout << endl;
            }

            /*--- Flow field descritption  ---*/

            if (config->GetSystemMeasurements() == SI) {
              cout << setprecision(2) << "Inlet Ave. P (Pa): " << pstatic1 * config->GetPressureRef() << setprecision(3)
                   << ". Inlet Ave. Mach: " << mach << "." << endl;
              cout << setprecision(2) << "Outlet Ave. PT (Pa): " << p2 * config->GetPressureRef()
                   << ". Outlet Ave. TT (K): " << t2 * config->GetTemperatureRef() << "." << endl;
            } else if (config->GetSystemMeasurements() == US) {
              cout << setprecision(2) << "Inlet Ave. P (psf): " << pstatic1 * config->GetPressureRef()
                   << setprecision(3) << ". Inlet Ave. Mach: " << mach << "." << endl;
              cout << setprecision(2) << "Outlet Ave. PT (psf): " << p2 * config->GetPressureRef()
                   << ". Outlet Ave. TT (R): " << t2 * config->GetTemperatureRef() << "." << endl;
            }

            cout << "Inlet min. PT/PTinf: " << minPressure << ". Inlet max. PT/PTinf: " << maxPressure
                 << ". Inlet Ave. PT/PTinf: " << avePressure << endl;

            su2double infVel2, inletMassFlow, outletMassFlow;

            if (engine)
              inletMassFlow =
                  fabs(config->GetInflowMassFlow(inletTagBound)) * config->GetDensityRef() * config->GetVelocityRef();
            else
              inletMassFlow = fabs(config->GetActDiskInletMassFlow(inletTagBound)) * config->GetDensityRef() *
                              config->GetVelocityRef();

            if (config->GetSystemMeasurements() == SI) {
              cout << "Inlet mass flow (kg/s): ";
              cout << setprecision(2) << inletMassFlow;
            } else if (config->GetSystemMeasurements() == US) {
              cout << "Inlet mass flow (lbs/s): ";
              cout << setprecision(2) << inletMassFlow * 32.174;
            }

            if (engine)
              outletMassFlow =
                  fabs(config->GetExhaustMassFlow(outletTagBound)) * config->GetDensityRef() * config->GetVelocityRef();
            else
              outletMassFlow = fabs(config->GetActDiskOutletMassFlow(outletTagBound)) * config->GetDensityRef() *
                               config->GetVelocityRef();

            //          if (config->GetSystemMeasurements() == SI) { cout << ". Outlet mass flow (kg/s): "; cout <<
            //          setprecision(2) << outletMassFlow; } else if (config->GetSystemMeasurements() == US) { cout <<
            //          ". Outlet mass flow (lbs/s): "; cout << setprecision(2) << outletMassFlow * 32.174; }

            if (inletMassFlow > outletMassFlow)
              cout << ". I/O diff.: " << setprecision(2) << 100.0 * fabs(1.0 - (outletMassFlow / inletMassFlow)) << "%";
            else
              cout << ". I/O diff.: " << setprecision(2) << -100.0 * fabs(1.0 - (inletMassFlow / outletMassFlow))
                   << "%";

            infVel2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) infVel2 += velocityInf[iDim] * velocityInf[iDim];
            cout << setprecision(2) << ". MFR: " << mfr << "." << endl;

            if (!engine) {
              cout << setprecision(3) << "PT in/out ratio: " << totalPressRatio
                   << ". TT in/out ratio: " << totalTempRatio << "." << endl;

              if (config->GetActDiskJump() == VARIABLES_JUMP) {
                if (config->GetSystemMeasurements() == SI)
                  cout << setprecision(3) << "P in/out jump (Pa): ";
                else if (config->GetSystemMeasurements() == US)
                  cout << setprecision(3) << "P in/out jump (psf): ";
                cout << setprecision(3) << deltaPress * config->GetPressureRef();
                if (config->GetSystemMeasurements() == SI)
                  cout << setprecision(3) << ". T in/out jump (K): ";
                else if (config->GetSystemMeasurements() == US)
                  cout << setprecision(3) << ". T in/out jump (R): ";
                cout << setprecision(3) << deltaTemp * config->GetTemperatureRef() << "." << endl;
              } else if (config->GetActDiskJump() == RATIO) {
                cout << setprecision(3) << "P in/out ratio: ";
                cout << setprecision(3) << staticPressRatio;
                cout << setprecision(3) << ". T in/out ratio: ";
                cout << setprecision(3) << staticTempRatio << "." << endl;
              }
            }

            cout << setprecision(1) << "\nProp. eff. (D-T.V/Shaft P): " << 100 * muProp
                 << "%. By-pass prop. eff. (NetT.V/Shaft P): " << 100 * muBypassProp << "%." << endl;
            cout << setprecision(1) << "Fan adiabatic eff.: " << 100 * muIsentropic
                 << "%. Fan poly. eff.: " << 100 * muPolytropic << "%. Poly coeff. (n): " << setprecision(4)
                 << polyCoeff << "." << endl;

            cout << endl;

            /*--- Forces descritption  ---*/

            if (config->GetSystemMeasurements() == SI)
              cout << setprecision(1) << "Ram Drag (N): ";
            else if (config->GetSystemMeasurements() == US)
              cout << setprecision(1) << "Ram Drag (lbf): ";
            cout << (grossThrust - netThrust) * ref;

            if (config->GetSystemMeasurements() == SI)
              cout << setprecision(1) << ". Gross Thrust (N): ";
            else if (config->GetSystemMeasurements() == US)
              cout << setprecision(1) << ". Gross Thrust (lbf): ";
            cout << -grossThrust * ref << "." << endl;

            if (config->GetSystemMeasurements() == SI)
              cout << setprecision(1) << "Open surfaces Thurst (N): ";
            else if (config->GetSystemMeasurements() == US)
              cout << setprecision(1) << "Open surfaces Thrust (lbf): ";
            cout << setprecision(1) << force * ref << ". Open surfaces CT: " << setprecision(5) << -force / factor
                 << "." << endl;

            if (config->GetSystemMeasurements() == SI)
              cout << "Solid surfaces Drag (N): ";
            else if (config->GetSystemMeasurements() == US)
              cout << "Solid surfaces Drag (lbf): ";
            cout << setprecision(1) << solidDrag * ref << ". Solid surfaces CD: " << setprecision(5) << solidCD << "."
                 << endl;

            if (config->GetSystemMeasurements() == SI)
              cout << setprecision(1) << "Net Thrust (N): ";
            else if (config->GetSystemMeasurements() == US)
              cout << setprecision(1) << "Net Thrust (lbf): ";
            cout << setprecision(5) << -netThrust * ref << ". Net CT: " << ct;

            if (config->GetSystemMeasurements() == SI) {
              cout << ". Power (W): ";
              cout << setprecision(1) << power * ref * config->GetVelocityRef() << "." << endl;
            } else if (config->GetSystemMeasurements() == US) {
              cout << ". Power (HP): ";
              cout << setprecision(1) << power * ref * config->GetVelocityRef() / 550.0 << "." << endl;
            }

            if (config->GetKindActDisk() == BLADE_ELEMENT) {
              cout << setprecision(5);
              cout << "Thrust_BEM (N): " << config->GetActDiskOutletThrustBEM(outletTagBound) << ". ";
              cout << "Torque_BEM (N-m): " << config->GetActDiskOutletTorqueBEM(outletTagBound) << "." << endl;
            }
          }
        }

        if (writeHeads && output && !config->GetDiscreteAdjoint())
          cout << "-------------------------------------------------------------------------" << endl << endl;
      }
    }

    delete[] outletMassFlowLocal;
    delete[] outletTemperatureLocal;
    delete[] outletTotalTemperatureLocal;
    delete[] outletPressureLocal;
    delete[] outletTotalPressureLocal;
    delete[] outletAreaLocal;
    delete[] outletGrossThrustLocal;
    delete[] outletForceLocal;
    delete[] outletPowerLocal;
    delete[] outletDeltaPLocal;
    delete[] outletThrustLocal;
    delete[] outletTorqueLocal;

    delete[] outletMassFlowTotal;
    delete[] outletTemperatureTotal;
    delete[] outletTotalTemperatureTotal;
    delete[] outletPressureTotal;
    delete[] outletTotalPressureTotal;
    delete[] outletAreaTotal;
    delete[] outletGrossThrustTotal;
    delete[] outletForceTotal;
    delete[] outletPowerTotal;
    delete[] outletDeltaPTotal;
    delete[] outletThrustTotal;
    delete[] outletTorqueTotal;

    delete[] inletMassFlowLocal;
    delete[] inletReverseMassFlowLocal;
    delete[] inletTemperatureLocal;
    delete[] inletTotalTemperatureLocal;
    delete[] inletPressureLocal;
    delete[] inletMachLocal;
    delete[] inletMinPressureLocal;
    delete[] inletMaxPressureLocal;
    delete[] inletTotalPressureLocal;
    delete[] inletAreaLocal;
    delete[] inletRamDragLocal;
    delete[] inletForceLocal;
    delete[] inletPowerLocal;
    delete[] inletXCGLocal;
    delete[] inletYCGLocal;
    delete[] inletZCGLocal;

    delete[] inletMassFlowTotal;
    delete[] inletReverseMassFlowTotal;
    delete[] inletTemperatureTotal;
    delete[] inletTotalTemperatureTotal;
    delete[] inletPressureTotal;
    delete[] inletMachTotal;
    delete[] inletMinPressureTotal;
    delete[] inletMaxPressureTotal;
    delete[] inletTotalPressureTotal;
    delete[] inletAreaTotal;
    delete[] inletRamDragTotal;
    delete[] inletForceTotal;
    delete[] inletPowerTotal;
    delete[] inletXCGTotal;
    delete[] inletYCGTotal;
    delete[] inletZCGTotal;

    delete[] inletMassFlow;
    delete[] inletMach;
    delete[] inletMinPressure;
    delete[] inletMaxPressure;
    delete[] inletReverseMassFlow;
    delete[] inletPressure;
    delete[] inletTotalPressure;
    delete[] inletTemperature;
    delete[] inletTotalTemperature;
    delete[] inletArea;
    delete[] inletRamDrag;
    delete[] inletForce;
    delete[] inletPower;
    delete[] inletXCG;
    delete[] inletYCG;
    delete[] inletZCG;

    delete[] outletMassFlow;
    delete[] outletPressure;
    delete[] outletTotalPressure;
    delete[] outletTemperature;
    delete[] outletTotalTemperature;
    delete[] outletArea;
    delete[] outletGrossThrust;
    delete[] outletForce;
    delete[] outletPower;
    delete[] outletDeltaP;
    delete[] outletThrust;
    delete[] outletTorque;
  }
}

void CEulerSolver::SetActDiskBCThrust(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                      unsigned short iMesh, bool output) {
  SU2_ZONE_SCOPED

  su2double massflow = 0.0, targetMassflow = 0.0, dragMinusThrust = 0.0, targetDragMinusThrust = 0.0,
            targetNetThrust = 0.0, bcThrust = 0.0, bcThrustInc = 0.0;
  unsigned short iDim, iMarker;
  unsigned long iVertex, iPoint;
  su2double *vInlet = nullptr, pressure, density, t0Ti, aTerm, bTerm, lhs, rhs, rhsPDelta, rhsMDelta, f, dfDLa, cTerm,
            dTerm, eTerm, la, laOld, totalArea, toTi, deltaT, poPi, deltaP, area, velocityNormal, soundSpeed2,
            forceNormal, refDensity, refArea, refVel2, factor, ref;
  unsigned short iter;
  string markerTag;
  su2double targetForce, force, targetPower, power, netThrust, bcThrustOld, initialBCThrust;
  bool actDiskInfo;
  su2double myBCThrust, bcThrustInit;
  su2double auxVector[MAXNDIM] = {0.0};

  su2double dNetThrustDBCThrust = config->GetdNetThrustDBCThrust();
  unsigned short kindActDisk = config->GetKindActDisk();
  bool ratio = (config->GetActDiskJump() == RATIO);
  unsigned long updateBCThrust = config->GetUpdateBCThrust();
  unsigned long iterFixedNetThrust = config->GetIterFixedNetThrust();
  unsigned long innerIter = config->GetInnerIter();
  bool updateBCThrustBool = false;
  bool restart = (config->GetRestart() || config->GetRestartFlow());
  su2double fanPolyEff = config->GetFanPolyEff();
  su2double polyCoeff = 1.0 / (1.0 - ((gamma - 1.0) / gamma) / fanPolyEff);

  refDensity = densityInf;
  refArea = config->GetRefArea();
  refVel2 = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) refVel2 += velocityInf[iDim] * velocityInf[iDim];

  factor = (0.5 * refDensity * refArea * refVel2);
  ref = config->GetDensityRef() * config->GetVelocityRef() * config->GetVelocityRef() * 1.0 * 1.0;

  /*--- Blade element distribution is in input file. ---*/
  if (kindActDisk == BLADE_ELEMENT) {
    SetActDiskBEMVLAD(geometry, solverContainer, config, iMesh, output);
  }

  /*--- Variable load distribution is in input file. ---*/
  if (kindActDisk == VARIABLE_LOAD) {
    if (innerIter == 0) {
      ReadActDiskInputFile(geometry, solverContainer, config, iMesh, output);
    }
  }
  /*--- Delta P and delta T are inputs ---*/

  else if (kindActDisk == VARIABLES_JUMP) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
        markerTag = config->GetMarkerAllTagBound(iMarker);

        if (ratio) {
          if (config->GetMach() < 0.5) {
            deltaP = config->GetActDiskPressJump(markerTag, 0);
            deltaT = config->GetActDiskTempJump(markerTag, 0);
          } else {
            deltaP = config->GetActDiskPressJump(markerTag, 1);
            deltaT = config->GetActDiskTempJump(markerTag, 1);
          }
        } else {
          if (config->GetMach() < 0.5) {
            deltaP = max(0.0, config->GetActDiskPressJump(markerTag, 0) / config->GetPressureRef());
            deltaT = max(0.0, config->GetActDiskTempJump(markerTag, 0) / config->GetTemperatureRef());
          } else {
            deltaP = max(0.0, config->GetActDiskPressJump(markerTag, 1) / config->GetPressureRef());
            deltaT = max(0.0, config->GetActDiskTempJump(markerTag, 1) / config->GetTemperatureRef());
          }
        }

        /*--- Set the Delta P, Delta T values at each discrete point (uniform distribution)  ---*/

        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          actDiskDeltaP[iMarker][iVertex] = deltaP;
          actDiskDeltaT[iMarker][iVertex] = deltaT;
        }
      }
    }
  }

  /*--- Iteration using bcThrust ---*/

  else {
    if (innerIter == 0) bcThrustCounter = 0;

    /*--- Only the fine mesh level should check the convergence criteria ---*/

    if ((iMesh == MESH_0) && output) {
      /*--- Initialize the update flag to false ---*/

      updateBCThrustBool = false;

      /*--- Reevaluate bcThrust at a fix number of iterations ---*/

      if ((innerIter % iterFixedNetThrust == 0) && (innerIter != 0)) {
        bcThrustCounter++;
        updateBCThrustBool = (bcThrustCounter != 0) && (bcThrustCounter != 1) && (bcThrustCounter != updateBCThrust) &&
                             (bcThrustCounter != updateBCThrust + 2) && (bcThrustCounter != updateBCThrust + 4);
      }

      /*--- Store the update boolean for use on other mesh levels in the MG ---*/

      config->SetUpdateBCThrustBool(updateBCThrustBool);

    }

    else {
      updateBCThrustBool = config->GetUpdateBCThrustBool();
    }

    /*--- If it is the first iteration, set the bcThrust to a meaning full target value,
     * this can be done at an initialization level, for the time being it is OK here ---*/

    if (innerIter == 0) {
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
            (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
          markerTag = config->GetMarkerAllTagBound(iMarker);

          if (kindActDisk == NET_THRUST) {
            if (restart)
              initialBCThrust = config->GetInitialBCThrust() / ref;
            else {
              if (config->GetMach() < 0.5)
                initialBCThrust = fabs(config->GetActDiskPressJump(markerTag, 0) / ref);
              else
                initialBCThrust = fabs(config->GetActDiskPressJump(markerTag, 1) / ref);
            }
            config->SetActDiskBCThrust(markerTag, initialBCThrust);
            config->SetActDiskBCThrustOld(markerTag, initialBCThrust);
          }

          if (kindActDisk == BC_THRUST) {
            if (restart)
              initialBCThrust = config->GetInitialBCThrust() / ref;
            else {
              if (config->GetMach() < 0.5)
                initialBCThrust = fabs(config->GetActDiskPressJump(markerTag, 0) / ref);
              else
                initialBCThrust = fabs(config->GetActDiskPressJump(markerTag, 1) / ref);
            }
            config->SetActDiskBCThrust(markerTag, initialBCThrust);
            config->SetActDiskBCThrustOld(markerTag, initialBCThrust);
          }

          if (kindActDisk == POWER) {
            initialBCThrust = config->GetInitialBCThrust() / ref;
            config->SetActDiskBCThrust(markerTag, initialBCThrust);
            config->SetActDiskBCThrustOld(markerTag, initialBCThrust);
          }

          if (kindActDisk == DRAG_MINUS_THRUST) {
            initialBCThrust = config->GetInitialBCThrust() / ref;
            config->SetActDiskBCThrust(markerTag, initialBCThrust);
            config->SetActDiskBCThrustOld(markerTag, initialBCThrust);
          }

          if (kindActDisk == MASSFLOW) {
            initialBCThrust = config->GetInitialBCThrust() / ref;
            config->SetActDiskBCThrust(markerTag, initialBCThrust);
            config->SetActDiskBCThrustOld(markerTag, initialBCThrust);
          }
        }
      }
    }

    /*--- Typical iteration to set the value of BC Thrust at each actuator disk ---*/

    if (updateBCThrustBool && output) {
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
            (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
          markerTag = config->GetMarkerAllTagBound(iMarker);

          if (kindActDisk == NET_THRUST) {
            if (config->GetMach() < 0.5)
              targetNetThrust = fabs(config->GetActDiskPressJump(markerTag, 0) / ref);
            else
              targetNetThrust = fabs(config->GetActDiskPressJump(markerTag, 1) / ref);
            netThrust = config->GetActDiskNetThrust(markerTag);
            bcThrustOld = config->GetActDiskBCThrustOld(markerTag);
            bcThrustInc = (1.0 / dNetThrustDBCThrust) * (targetNetThrust - netThrust);

            if (iMesh == MESH_0)
              bcThrust = max(0.0, (bcThrustOld + bcThrustInc));
            else
              bcThrust = config->GetActDiskBCThrust(markerTag);

            if (iMesh == MESH_0) {
              config->SetActDiskBCThrust(markerTag, bcThrust);
              bcThrustInit = bcThrust * ref;
              config->SetInitialBCThrust(bcThrustInit);
            }
          }

          if (kindActDisk == BC_THRUST) {
            if (config->GetMach() < 0.5)
              targetForce = fabs(config->GetActDiskPressJump(markerTag, 0) / ref);
            else
              targetForce = fabs(config->GetActDiskPressJump(markerTag, 1) / ref);
            force = -config->GetActDiskForce(markerTag);
            bcThrustOld = config->GetActDiskBCThrustOld(markerTag);
            bcThrustInc = (1.0 / dNetThrustDBCThrust) * (targetForce - force);

            if (iMesh == MESH_0)
              bcThrust = max(0.0, (bcThrustOld + bcThrustInc));
            else
              bcThrust = config->GetActDiskBCThrust(markerTag);

            if (iMesh == MESH_0) {
              config->SetActDiskBCThrust(markerTag, bcThrust);
              bcThrustInit = bcThrust * ref;
              config->SetInitialBCThrust(bcThrustInit);
            }
          }

          if (kindActDisk == POWER) {
            if (config->GetMach() < 0.5)
              targetPower = fabs(config->GetActDiskPressJump(markerTag, 0) / (ref * config->GetVelocityRef() / 550.0));
            else
              targetPower = fabs(config->GetActDiskPressJump(markerTag, 1) / (ref * config->GetVelocityRef() / 550.0));
            power = config->GetActDiskPower(markerTag);
            bcThrustOld = config->GetActDiskBCThrustOld(markerTag);
            bcThrustInc = (1.0 / dNetThrustDBCThrust) * (targetPower - power);

            if (iMesh == MESH_0)
              bcThrust = max(0.0, (bcThrustOld + bcThrustInc));
            else
              bcThrust = config->GetActDiskBCThrust(markerTag);

            if (iMesh == MESH_0) {
              config->SetActDiskBCThrust(markerTag, bcThrust);
              bcThrustInit = bcThrust * ref;
              config->SetInitialBCThrust(bcThrustInit);
            }
          }

          if (kindActDisk == DRAG_MINUS_THRUST) {
            if (config->GetMach() < 0.5)
              targetDragMinusThrust = -fabs(config->GetActDiskPressJump(markerTag, 0)) * factor;
            else
              targetDragMinusThrust = -fabs(config->GetActDiskPressJump(markerTag, 1)) * factor;
            dragMinusThrust = GetTotalCD() * factor;
            bcThrustOld = config->GetActDiskBCThrustOld(markerTag);
            bcThrustInc = -(1.0 / dNetThrustDBCThrust) * (targetDragMinusThrust - dragMinusThrust);

            if (iMesh == MESH_0)
              bcThrust = max(0.0, (bcThrustOld + bcThrustInc));
            else
              bcThrust = config->GetActDiskBCThrust(markerTag);

            if (iMesh == MESH_0) {
              config->SetActDiskBCThrust(markerTag, bcThrust);
              bcThrustInit = bcThrust * ref;
              config->SetInitialBCThrust(bcThrustInit);
            }
          }

          if (kindActDisk == MASSFLOW) {
            if (config->GetMach() < 0.5) {
              targetMassflow = fabs(config->GetActDiskPressJump(markerTag, 0) /
                                    (config->GetDensityRef() * config->GetVelocityRef()));
              if (config->GetSystemMeasurements() == US) targetMassflow /= 32.174;
            } else {
              targetMassflow = fabs(config->GetActDiskPressJump(markerTag, 1) /
                                    (config->GetDensityRef() * config->GetVelocityRef()));
              if (config->GetSystemMeasurements() == US) targetMassflow /= 32.174;
            }

            massflow = config->GetActDiskMassFlow(markerTag);
            bcThrustOld = config->GetActDiskBCThrustOld(markerTag);
            bcThrustInc = (1.0 / dNetThrustDBCThrust) * (targetMassflow - massflow);
            if (iMesh == MESH_0)
              bcThrust = max(0.0, (bcThrustOld + bcThrustInc));
            else
              bcThrust = config->GetActDiskBCThrust(markerTag);
            if (iMesh == MESH_0) {
              config->SetActDiskBCThrust(markerTag, bcThrust);
              bcThrustInit = bcThrust * ref;
              config->SetInitialBCThrust(bcThrustInit);
            }
          }
        }
      }

      /*--- After a complete update of BC_Thrust
       update the value of BC Thrust (old) for future iterations ---*/

      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
            (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
          markerTag = config->GetMarkerAllTagBound(iMarker);
          if ((kindActDisk == NET_THRUST) || (kindActDisk == BC_THRUST) || (kindActDisk == POWER) ||
              (kindActDisk == DRAG_MINUS_THRUST) || (kindActDisk == MASSFLOW)) {
            bcThrust = config->GetActDiskBCThrust(markerTag);
            config->SetActDiskBCThrustOld(markerTag, bcThrust);
          }
        }
      }
    }

    /*--- Evaluate the pressure jump at each node using the total thrust ---*/

    if ((updateBCThrustBool && output) || (innerIter == 0)) {
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
            (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
          markerTag = config->GetMarkerAllTagBound(iMarker);
          refDensity = densityInf;
          refArea = config->GetRefArea();
          refVel2 = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) refVel2 += velocityInf[iDim] * velocityInf[iDim];

          factor = (0.5 * refDensity * refArea * refVel2);
          ref = config->GetDensityRef() * config->GetVelocityRef() * config->GetVelocityRef() * 1.0 * 1.0;
          bcThrust = config->GetActDiskBCThrust(markerTag);

          for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
            iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

            if (geometry->nodes->GetDomain(iPoint)) {
              geometry->vertex[iMarker][iVertex]->GetNormal(auxVector);

              if (config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) {
                for (iDim = 0; iDim < nDim; iDim++) {
                  auxVector[iDim] = -auxVector[iDim];
                }
              }

              area = GeometryToolbox::Norm(nDim, auxVector);

              /*--- Use the inlet state to compute the pressure and Temperature jumps ---*/

              if (config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) vInlet = nodes->GetPrimitive(iPoint);
              if (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET) vInlet = donorPrimVar[iMarker][iVertex];

              density = vInlet[nDim + 2];
              pressure = vInlet[nDim + 1];
              soundSpeed2 = pressure * gamma / density;
              totalArea = config->GetActDiskArea(markerTag);
              forceNormal = area * (bcThrust / totalArea);

              velocityNormal = 0.0;
              for (iDim = 0; iDim < nDim; iDim++) {
                velocityNormal += vInlet[iDim + 1] * auxVector[iDim] / area;
              }

              if (velocityNormal > EPS) {
                /*--- Ratio of the total temperature to the temperature at the inflow ---*/

                t0Ti = 1.0 + ((gamma - 1.0) / soundSpeed2) *
                                 (0.5 * velocityNormal * velocityNormal + forceNormal / (density * area));

                aTerm = 2.0 * t0Ti / (gamma + 1.0);
                bTerm = 0.5 * (gamma + 1.0) / (gamma - 1.0);
                lhs = fabs(velocityNormal) / (sqrt(soundSpeed2) * pow(aTerm, bTerm));

                cTerm = (polyCoeff - 1.0) / (polyCoeff + 1.0);
                dTerm = 1.0 / (polyCoeff - 1.0);

                la = EPS;
                laOld = EPS;

                for (iter = 0; iter < 100; iter++) {
                  eTerm = ((1.0 - cTerm * la * la) / (1.0 - cTerm + EPS));

                  rhs = la * pow(eTerm, dTerm);

                  eTerm = ((1.0 - cTerm * (la + 1E-6) * (la + 1E-6)) / (1.0 - cTerm + EPS));
                  rhsPDelta = (la + 1E-6) * pow(eTerm, dTerm);

                  eTerm = ((1.0 - cTerm * (la - 1E-6) * (la - 1E-6)) / (1.0 - cTerm + EPS));
                  rhsMDelta = (la - 1E-6) * pow(eTerm, dTerm);

                  /*--- Objective function and finitte differences derivative ---*/

                  f = rhs - lhs;
                  dfDLa = (rhsPDelta - rhsMDelta) / 2E-6;

                  /*--- Newton's step ---*/

                  laOld = la;
                  la = laOld - 0.75 * (f / dfDLa);

                  if (fabs(f) < 1E-10) break;
                }

                if (iter == 99) cout << "The laval number evaluation is not converging." << endl;

                /*--- Laval is bounded ---*/

                la = min(la, sqrt(6.0));
                la = max(la, 0.0);

                toTi = max(1.0, t0Ti * (1.0 - cTerm * la * la));
                actDiskDeltaT[iMarker][iVertex] = toTi;

                poPi = max(1.0, pow(toTi, polyCoeff * dTerm));
                actDiskDeltaP[iMarker][iVertex] = poPi;

              } else {
                actDiskDeltaT[iMarker][iVertex] = 1.0;
                actDiskDeltaP[iMarker][iVertex] = 1.0;
              }
            }
          }
        }
      }
    }
  }

  /*--- Broadcast some information to the master node ---*/

  actDiskInfo = false;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
        (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
      actDiskInfo = true;
    }
  }
  if (!actDiskInfo) config->SetInitialBCThrust(0.0);

  myBCThrust = config->GetInitialBCThrust();
  SU2_MPI::Allreduce(&myBCThrust, &bcThrust, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  config->SetInitialBCThrust(bcThrust);
}

void CEulerSolver::ReadActDiskInputFile(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                        unsigned short iMesh, bool output) {
  SU2_ZONE_SCOPED
  /*--- Input file provides force coefficients distributions along disk radius. Initialization
        necessary only at initial iteration. ---*/

  unsigned short iDim, iMarker;
  unsigned long iVertex, iPoint;
  string markerTag;
  int iRow, nRow, iEl;
  std::vector<su2double> radV, dCtV, dCpV, dCrV;
  su2double r2 = 0.0, r[MAXNDIM] = {0.0}, adCenter[MAXNDIM] = {0.0}, adAxis[MAXNDIM] = {0.0}, adRadius = 0.0, adJ = 0.0;
  std::vector<su2double> fa, ft, fr;
  su2double fx = 0.0, fy = 0.0, fz = 0.0, fxInf = 0.0, fyInf = 0.0, fzInf = 0.0, fxSup = 0.0, fySup = 0.0, fzSup = 0.0,
            h = 0.0;
  const su2double* p = nullptr;

  su2double densFreeStream = config->GetDensityFreeStream();
  const su2double* velFreeStream = config->GetVelocityFreeStream();

  /*--- Get the file name that contains the propeller data. ---*/
  string actDiskFilename = config->GetActDiskFileName();
  /*--- Loop over the markers. ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
        (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
      /*--- Get the marker tag of the current BC marker. ---*/
      markerTag = config->GetMarkerAllTagBound(iMarker);
      ifstream actDiskFile;
      /*--- Open the file that contains the propeller data. ---*/
      actDiskFile.open(actDiskFilename.data(), ios::in);

      /*--- Error message if the propeller data input file fails to open. ---*/
      if (actDiskFile.fail()) SU2_MPI::Error("Unable to open Actuator Disk Input File", CURRENT_FUNCTION);

      string textLine, textLineAppo, name[2];
      string::size_type position;

      while (getline(actDiskFile, textLine)) {
        /*--- Check if there is the "MARKER_ACTDISK=" string in the current line. If not keep on reading. ---*/
        position = textLine.find("MARKER_ACTDISK=");
        if (position == string::npos) {
          continue;
        }
        textLine.erase(0, 15);
        /*--- Read the names of the two faces of the actuator disk and assign them to the name[] array. ---*/
        istringstream nameID(textLine);
        for (int i = 0; i < 2; i++) {
          nameID >> name[i];
        }

        /*--- Check if the propeller data correspond to the actual BC marker. ---*/
        if (markerTag == name[0] || markerTag == name[1]) {
          /*--- Read and assign the coordinates of the actuator disk center. ---*/
          getline(actDiskFile, textLineAppo);
          textLineAppo.erase(0, 7);
          istringstream cValue(textLineAppo);
          for (iDim = 0; iDim < nDim; iDim++) {
            cValue >> adCenter[iDim];
          }

          /*--- Read and assign the components of the actuator disk axis versor pointing backward. ---*/
          getline(actDiskFile, textLineAppo);
          textLineAppo.erase(0, 5);
          istringstream axisValue(textLineAppo);
          for (iDim = 0; iDim < nDim; iDim++) {
            axisValue >> adAxis[iDim];
          }

          /*--- Read and assign the value of the actuator disk radius. ---*/
          getline(actDiskFile, textLineAppo);
          textLineAppo.erase(0, 7);
          istringstream rValue(textLineAppo);
          rValue >> adRadius;

          /*--- Read and assign the value of the actuator disk advance ratio. ---*/
          getline(actDiskFile, textLineAppo);
          textLineAppo.erase(0, 10);
          istringstream jValue(textLineAppo);
          jValue >> adJ;

          /*--- Read and assign the number of radial stations contained in the propeller data file. ---*/
          getline(actDiskFile, textLineAppo);
          textLineAppo.erase(0, 5);
          istringstream rowValue(textLineAppo);
          rowValue >> nRow;

          /*--- Assign the vectors dimension. ---*/
          radV.resize(nRow);
          dCtV.resize(nRow);
          dCpV.resize(nRow);
          dCrV.resize(nRow);

          fa.resize(nRow);
          ft.resize(nRow);
          fr.resize(nRow);

          /*--- Read and assign the values of the non-dimensional radius, thrust coefficient, power coefficient
                and radial force coefficient. ---*/
          getline(actDiskFile, textLineAppo);
          for (iRow = 0; iRow < nRow; iRow++) {
            getline(actDiskFile, textLineAppo);
            istringstream rowValValue(textLineAppo);
            rowValValue >> radV[iRow] >> dCtV[iRow] >> dCpV[iRow] >> dCrV[iRow];
          }

          /*--- Set the actuator disk radius value, center coordiantes values and axis coordinates values. ---*/
          actDiskR(iMarker) = adRadius;
          for (iDim = 0; iDim < nDim; iDim++) {
            actDiskC(iMarker, iDim) = adCenter[iDim];
            actDiskAxis(iMarker, iDim) = adAxis[iDim];
          }

          /*--- If the first radial station corresponds to the actuator disk center, the radial and tangential forces
                per unit area (fr and ft) are equal to zero, while the axial force per unit area (fa) is computed using
                a linear interpolation in order to avoid a mathematical singularity at actuator disk center. ---*/
          if (radV[0] == 0.0) {
            fa[0] = (((2 * densFreeStream * pow(velFreeStream[0], 2)) / (pow(adJ, 2) * PI_NUMBER)) *
                     ((dCtV[1] - dCtV[0]) / radV[1])) /
                    config->GetPressureRef();
            ft[0] = 0.0;
            fr[0] = 0.0;
          } else {
            fa[0] = (dCtV[0] * (2 * densFreeStream * pow(velFreeStream[0], 2)) / (pow(adJ, 2) * PI_NUMBER * radV[0])) /
                    config->GetPressureRef();
            ft[0] = (dCpV[0] * (2 * densFreeStream * pow(velFreeStream[0], 2)) /
                     ((adJ * PI_NUMBER * radV[0]) * (adJ * PI_NUMBER * radV[0]))) /
                    config->GetPressureRef();
            fr[0] = (dCrV[0] * (2 * densFreeStream * pow(velFreeStream[0], 2)) / (pow(adJ, 2) * PI_NUMBER * radV[0])) /
                    config->GetPressureRef();
          }

          /*--- Loop over the radial stations. Computation of fa (axial force per unit area), ft (tangential force per
             unit area) and fr (radial force per unit area). These equations are not valid if the freestream velocity is
             equal to zero (hovering condition not enabled yet). ---*/
          for (iEl = 1; iEl < nRow; iEl++) {
            fa[iEl] =
                (dCtV[iEl] * (2 * densFreeStream * pow(velFreeStream[0], 2)) / (pow(adJ, 2) * PI_NUMBER * radV[iEl])) /
                config->GetPressureRef();
            ft[iEl] = (dCpV[iEl] * (2 * densFreeStream * pow(velFreeStream[0], 2)) /
                       ((adJ * PI_NUMBER * radV[iEl]) * (adJ * PI_NUMBER * radV[iEl]))) /
                      config->GetPressureRef();
            fr[iEl] =
                (dCrV[iEl] * (2 * densFreeStream * pow(velFreeStream[0], 2)) / (pow(adJ, 2) * PI_NUMBER * radV[iEl])) /
                config->GetPressureRef();
          }

          /*--- Loop over the marker nodes. ---*/
          for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
            /*--- Get the coordinates of the current node. ---*/
            iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
            p = geometry->nodes->GetCoord(iPoint);

            /*--- Computation of the radius coordinates for the current node. ---*/
            GeometryToolbox::Distance(nDim, p, adCenter, r);

            /*--- Computation of the non-dimensional radius for the current node. ---*/
            r2 = GeometryToolbox::Norm(nDim, r) / adRadius;

            /*--- Loop over the actuator disk radial stations. ---*/
            for (iEl = 0; iEl < nRow; iEl++) {
              /*--- Check if the current node is located between radV[iEl] and radV[iEl-1]. ---*/
              if (r2 <= radV[iEl]) {
                /*--- h is the dinstance of the current node from the previous radial element (iEl-1)
                      divided by the length of the radial element in which the node is contained. ---*/
                h = (r2 - radV[iEl - 1]) / (radV[iEl] - radV[iEl - 1]);
                /*--- fx, fy and fz are the x, y and z components of the tangential and radial forces
                      per unit area resultant. ---*/
                if (r2 == 0.0) {
                  fx = 0.0;
                  fy = 0.0;
                  fz = 0.0;
                }
                /*--- _inf is the value of the previous radial element. _sup is the value of the
                      following radial element. ---*/
                else {
                  fxInf = (ft[iEl - 1] + fr[iEl - 1]) * (r[0] / (r2 * adRadius));
                  fyInf = (ft[iEl - 1] + fr[iEl - 1]) * (r[2] / (r2 * adRadius));
                  fzInf = -(ft[iEl - 1] + fr[iEl - 1]) * (r[1] / (r2 * adRadius));
                  fxSup = (ft[iEl] + fr[iEl]) * (r[0] / (r2 * adRadius));
                  fySup = (ft[iEl] + fr[iEl]) * (r[2] / (r2 * adRadius));
                  fzSup = -(ft[iEl] + fr[iEl]) * (r[1] / (r2 * adRadius));

                  /*--- fx, fy and fz at the current node are evaluated using a linear interpolation between
                        the end vaues of the radial element in which the current node is contained. ---*/
                  fx = fxInf + (fxSup - fxInf) * h;
                  fy = fyInf + (fySup - fyInf) * h;
                  fz = fzInf + (fzSup - fzInf) * h;
                }
                /*--- Set the values of fa, fx, fy and fz. Fa is evaluated using a linear interpolation. ---*/
                actDiskFa[iMarker][iVertex] = fa[iEl - 1] + (fa[iEl] - fa[iEl - 1]) * h;
                actDiskFx[iMarker][iVertex] = fx;
                actDiskFy[iMarker][iVertex] = fy;
                actDiskFz[iMarker][iVertex] = fz;

                break;
              }
            }
          }
        }
      }
    }
  }
}

void CEulerSolver::SetActDiskBEMVLAD(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                     unsigned short iMesh, bool output) {
  SU2_ZONE_SCOPED

  /*!
   * \function SetActDisk_BEM_VLAD
   * \brief Actuator disk model with Blade Element Method (BEM)
   * \author: Chandukrishna Y., t. N. Venkatesh and Josy Pullockara
   * Institution: Computational and Theoretical Fluid Dynamics (CTFD),
   *            CSIR - National Aerospace Laboratories, Bangalore
   *            Academy of Scientific and Innovative Research, Ghaziabad
   * \version 8.5.0 "Harrier"
   * First release date : September 26 2023
   * modified on:
   *
   * Section properties of the propeller given in an input file.
   * Cl, Cd of propeller sections need to be generated earlier and saved in this file
   * Actuator disk data initialized in function SetActDisk_BCThrust.
   * Propeller load calculated with Blade Element Method
   * Interpolated load at each point on the actuator disk is set in SetActDisk_BEM_VLAD function
   * Rest calculations follows the Variable Load (BC_ActDisk_VariableLoad) approach
   *
   */

  /*--- InputFile reading ---*/
  static int adBemNBlade = 0, adBemNSection = 0, adBemNAlpha = 0;
  static su2double adBemDiameter = 0.0, adBemHubRadius = 0.0, adBemAngle75R = 0.0;
  static std::vector<su2double> iV, radiusV, chordV, angle75rV;
  static std::vector<std::vector<su2double> > alphaM, clM, cdM;

  static su2double adBemOmega = 0.0;
  static su2double adBemCG[MAXNDIM] = {0.0, 0.0, 0.0};
  static su2double adBemAxis[MAXNDIM] = {0.0}, adBemJ = 0.0;
  static unsigned short adBemFrequency = 0;

  /*--- BEM VLAD ---*/
  const int bemMaxIter = 20;

  unsigned long innerIter = config->GetInnerIter();
  su2double densFreeStream = config->GetDensityFreeStream();
  const su2double* velFreeStream = config->GetVelocityFreeStream();

  /*--- Input file provides force coefficients distributions along disk radius.
        Initialization necessary only at initial iteration (innerIter == 0)
        when the tables (radiusV, chordV, ...) are empty. ---*/
  if (radiusV.empty()) {
    /*--- Get the rpm, CG, Axis and Frequency from config. ---*/
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
        const string markerTag = config->GetMarkerAllTagBound(iMarker);
        adBemOmega = config->GetActDiskOmega(markerTag, 0);
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          adBemCG[iDim] = config->GetActDiskBemCG(iDim, markerTag, 0);
          adBemAxis[iDim] = config->GetActDiskBemAxis(iDim, markerTag, 0);
        }
      }
    }
    adBemFrequency = config->GetActDiskBemFrequency();

    /*--- Get the file name that contains the propeller data. ---*/
    string actDiskBemFilename = config->GetBEMPropFilename();
    ifstream actDiskBemFile;

    /*--- Open the file that contains the propeller data. ---*/
    actDiskBemFile.open(actDiskBemFilename.data(), ios::in);

    /*--- Error message if the propeller data input file fails to open. ---*/
    if (actDiskBemFile.fail()) SU2_MPI::Error("Unable to open Actuator Disk BEM Input File", CURRENT_FUNCTION);

    string textLineAppo;

    getline(actDiskBemFile, textLineAppo);
    /*--- Read and assign the value of the number of propeller blades. ---*/
    getline(actDiskBemFile, textLineAppo);
    istringstream nBladeValue(textLineAppo);
    nBladeValue >> adBemNBlade;

    /*--- Read and assign the value of the propeller diameter. ---*/
    getline(actDiskBemFile, textLineAppo);
    istringstream diameterValue(textLineAppo);
    diameterValue >> adBemDiameter;

    /*--- Read and assign the value of the propeller hub radius. ---*/
    getline(actDiskBemFile, textLineAppo);
    istringstream hubRValue(textLineAppo);
    hubRValue >> adBemHubRadius;

    /*--- Read and assign the value of the blade angle at 75% of R. ---*/
    getline(actDiskBemFile, textLineAppo);
    istringstream angle75RValue(textLineAppo);
    angle75RValue >> adBemAngle75R;

    getline(actDiskBemFile, textLineAppo);
    /*--- Read and assign the value of the number of radial propeller blade sections and alphas for each. ---*/
    getline(actDiskBemFile, textLineAppo);
    istringstream nSectionNAlphaValue(textLineAppo);
    nSectionNAlphaValue >> adBemNSection >> adBemNAlpha;

    /*--- Assign the vector dimensions. ---*/
    iV.resize(adBemNSection, 0.0);
    radiusV.resize(adBemNSection, 0.0);
    chordV.resize(adBemNSection, 0.0);
    angle75rV.resize(adBemNSection, 0.0);

    getline(actDiskBemFile, textLineAppo);
    /*--- Read and assign the values of the propeller blade section's id, radius, chord, angle75R. ---*/
    for (int iSection = 0; iSection < adBemNSection; iSection++) {
      getline(actDiskBemFile, textLineAppo);
      istringstream sectionStream(textLineAppo);
      sectionStream >> iV[iSection] >> radiusV[iSection] >> chordV[iSection] >> angle75rV[iSection];
    }

    /*--- Assign the matrix dimensions. ---*/
    alphaM.resize(adBemNAlpha, std::vector<su2double>(adBemNSection, 0.0));
    clM.resize(adBemNAlpha, std::vector<su2double>(adBemNSection, 0.0));
    cdM.resize(adBemNAlpha, std::vector<su2double>(adBemNSection, 0.0));

    /*--- Read and assign the values for each of the propeller blade section's alpha, cl, cd. ---*/
    for (int iSection = 0; iSection < adBemNSection; iSection++) {
      getline(actDiskBemFile, textLineAppo);
      for (int iAlpha = 0; iAlpha < adBemNAlpha; iAlpha++) {
        getline(actDiskBemFile, textLineAppo);
        istringstream alphaStream(textLineAppo);
        alphaStream >> alphaM[iAlpha][iSection] >> clM[iAlpha][iSection] >> cdM[iAlpha][iSection];
      }
    }
  }

  /*--- Update the propeller load according to the modified flow field after every adBemFrequency inner iterations.
   * ---*/
  if (innerIter % adBemFrequency != 0) return;
  const su2double dia = adBemDiameter;
  const su2double rTip = 0.5 * dia;
  su2double locTorque = 0.0;
  su2double locThrust = 0.0;
  su2double totArea = 0.0, totTq = 0.0;

  su2double normal[MAXNDIM];
  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
        (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
      for (unsigned long iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const unsigned long iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Read Swirl params. ---*/
        const su2double omegaRPM = adBemOmega;
        const su2double omegaRef = config->GetOmegaRef();
        const su2double lref = config->GetLengthRef();
        const su2double omegaSw = omegaRPM * (PI_NUMBER / 30.0) / (omegaRef);  // Swirl rate

        /*--- Center of the rotor ---*/
        su2double origin[3] = {0.0, 0.0, 0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          origin[iDim] = adBemCG[iDim] / lref;
        }

        /*--- Compute the distance to the center of the rotor ---*/
        geometry->vertex[iMarker][iVertex]->GetNormal(normal);
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          normal[iDim] = -normal[iDim];
        }

        /*--- Get propeller axis from config file. ---*/
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          actDiskAxis(iMarker, iDim) = adBemAxis[iDim];
        }
        su2double area = 0.0;
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          area += normal[iDim] * normal[iDim];
        }
        area = sqrt(area);

        su2double unitNormal[3] = {0.0, 0.0, 0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          unitNormal[iDim] = normal[iDim] / area;
        }

        const su2double* coord = geometry->nodes->GetCoord(iPoint);

        su2double radius = 0.0;
        su2double radius2[3] = {0.0, 0.0, 0.0};
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          radius += (coord[iDim] - origin[iDim]) * (coord[iDim] - origin[iDim]);
          radius2[iDim] = (coord[iDim] - origin[iDim]);
        }
        radius = sqrt(radius);

        /*--- Current solution at this boundary node and jumps values ---*/
        const su2double* vDomain = nodes->GetPrimitive(iPoint);

        if (abs(omegaSw) > 1.0e-1) {
          su2double vn = 0.0;
          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            vn += vDomain[iDim + 1] * unitNormal[iDim];
          }

          const su2double rpm = abs(omegaRPM);
          const su2double rps = rpm / 60.0;
          adBemJ = velFreeStream[0] / (rps * dia);
          const su2double rho = vDomain[nDim + 2];
          const su2double t = vDomain[0];
          const su2double bladeAngle = config->GetBEMBladeAngle();
          const su2double v = fabs(vn);

          /*--- BEM model without parameter 'a' (ref?) ---*/
          su2double capTorque = 0.0, dpAv = 0.0, dpAtR = 0.0;
          {
            std::vector<su2double> dtDr(adBemNSection, 0.0);

            int sPropNblades = adBemNBlade;
            int spropSecNalf = adBemNAlpha;
            int spropSecNrad = adBemNSection;
            std::vector<su2double>& spropSecR1 = radiusV;
            std::vector<su2double>& spropSecChord = chordV;
            std::vector<su2double>& spropSecSetangle = angle75rV;
            std::vector<std::vector<su2double> >& spropSecAlf = alphaM;
            std::vector<std::vector<su2double> >& spropSecClArr = clM;
            std::vector<std::vector<su2double> >& spropSecCdArr = cdM;

            su2double radP = radius;

            int j, isec, converged, nIter;
            int nr = spropSecNrad;
            su2double rHub, alphaCorr, clCorrFac;
            su2double baseMach, sMach, bNum, thrust, torque;
            su2double rDash, tLoss, cPhi, rad, phi, alpha, radtodeg;
            su2double bnew, v0, v2, cl = 0.0, cd = 0.0, vlocal, dqDr = 0.0, tem1, tem2, q;
            std::vector<su2double> deltaR(adBemNSection, 0.0);
            std::vector<su2double> b(adBemNSection, 0.0);
            static std::vector<su2double> dtorq(adBemNSection, 0.0);

            su2double n, omega, a0, den;
            su2double angOffset = 0.0;

            radtodeg = 180.0 / PI_NUMBER;
            rHub = adBemHubRadius;
            angOffset = bladeAngle - adBemAngle75R;

            alphaCorr = 0.0;
            baseMach = 0.22;
            bNum = sqrt(1.0 - baseMach * baseMach);
            a0 = sqrt(1.4 * 287 * t);
            /*--- Change pitch by angOffset and calculate deltaR for integration by trapezoidal rule. ---*/
            n = rpm / 60.0;
            omega = n * 2.0 * PI_NUMBER;

            for (j = 0; j < nr; j++) {
              if (j < 1) {
                deltaR[j] = spropSecR1[j + 1] - rHub;
              } else {
                if (j < nr - 1) {
                  deltaR[j] = spropSecR1[j + 1] - spropSecR1[j - 1];
                } else {
                  deltaR[j] = rTip - spropSecR1[j - 1];
                }
              }
              deltaR[j] *= 0.5;
            }

            thrust = 0.0;
            torque = 0.0;

            for (j = 0; j < nr; j++) {
              b[j] = 0.01;
              converged = 0;
              nIter = 1;
              while (converged == 0) {
                v2 = omega * spropSecR1[j] * (1 - b[j]);
                v0 = v;

                phi = atan2(v0, v2);

                alpha = spropSecSetangle[j] + angOffset - radtodeg * phi + alphaCorr;
                rad = spropSecR1[j];

                /*--- get cl, cd from lookup table. ---*/
                isec = j + 1;
                {
                  int i, salf = 0;
                  su2double fact;

                  /*--- interpolating values of cl and cd for given alpha. ---*/
                  if (alpha >= spropSecAlf[salf][isec - 1] && alpha <= spropSecAlf[spropSecNalf - 1][isec - 1]) {
                    for (i = 0; i < spropSecNalf - 1; i++) {
                      if (alpha >= spropSecAlf[i][isec - 1] && alpha <= spropSecAlf[i + 1][isec - 1]) {
                        fact = (alpha - spropSecAlf[i][isec - 1]) /
                               (spropSecAlf[i + 1][isec - 1] - spropSecAlf[i][isec - 1]);
                        cl = spropSecClArr[i][isec - 1] +
                             fact * (spropSecClArr[i + 1][isec - 1] - spropSecClArr[i][isec - 1]);
                        cd = spropSecCdArr[i][isec - 1] +
                             fact * (spropSecCdArr[i + 1][isec - 1] - spropSecCdArr[i][isec - 1]);
                      }
                    }
                  } else {
                    if (alpha < spropSecAlf[salf][isec - 1]) {
                      cl = spropSecClArr[0][isec - 1];
                      cd = spropSecCdArr[0][isec - 1];
                    }
                    if (alpha > spropSecAlf[spropSecNalf - 1][isec - 1]) {
                      cl = spropSecClArr[spropSecNalf - 1][isec - 1];
                      cd = spropSecCdArr[spropSecNalf - 1][isec - 1];
                    }
                  }
                }

                vlocal = sqrt(v0 * v0 + v2 * v2);
                q = 0.5 * rho * vlocal * vlocal;
                sMach = vlocal / a0;
                clCorrFac = 1.0;
                if (sMach > baseMach) {
                  den = 1.0 - sMach * sMach;
                  if (den > 0.0) clCorrFac = bNum / sqrt(den);
                }
                cl *= clCorrFac;

                /*--- tip loss factor. ---*/
                rDash = rad / rTip + 1.0e-5;
                cPhi = cos(phi);
                tLoss = 1.0;
                if (rDash > 0.90) {
                  tLoss = (2.0 / PI_NUMBER) * acos(exp(-(1.0 * sPropNblades * (1 - rDash) / (rDash * cPhi))));
                }

                dtDr[j] = q * sPropNblades * spropSecChord[j] * (cl * cos(phi) - cd * sin(phi));
                dqDr = q * sPropNblades * spropSecChord[j] * rad * (cd * cos(phi) + cl * sin(phi));

                dtDr[j] *= tLoss;
                dqDr *= tLoss;

                tem2 = dqDr / (4.0 * PI_NUMBER * rad * rad * rad * rho * v * omega);
                bnew = 0.6 * b[j] + 0.4 * tem2;
                if (bnew > 0.9) bnew = 0.9;
                if (fabs(bnew - b[j]) < 1.0e-5) {
                  converged = 1;
                }
                if (bnew < 0.1) {
                  b[j] = bnew;
                }
                nIter++;
                if (nIter > bemMaxIter) {
                  converged = 1;
                }
              }
              thrust = thrust + dtDr[j] * deltaR[j];
              torque = torque + dqDr * deltaR[j];
              dtorq[j] = dqDr;
            }

            tem1 = rho * n * n * dia * dia * dia * dia;
            tem2 = tem1 * dia;

            capTorque = 2.0 * PI_NUMBER * torque;
            dpAv = 2.0 * PI_NUMBER * torque;

            for (j = 0; j < nr; j++) {
              dtDr[j] /= (2.0 * PI_NUMBER * spropSecR1[j]);
              dtorq[j] = dtorq[j];
            }

            if (radP < spropSecR1[0]) {
              tem2 = spropSecR1[0] - rHub;
              tem1 = (radP - rHub) / tem2;
              tem2 = 1.0 - tem1;
              dpAtR = dtDr[0] * tem1;
              capTorque = dtorq[0] * tem1;
            } else {
              if (radP > rTip) {
                dpAtR = 0.0;
                capTorque = 0.0;
              } else {
                if (radP > spropSecR1[nr - 1]) {
                  tem2 = rTip - spropSecR1[nr - 1];
                  tem1 = (radP - spropSecR1[nr - 1]) / tem2;
                  tem2 = 1.0 - tem1;
                  dpAtR = dtDr[nr - 1] * tem2;
                  capTorque = dtorq[nr - 1] * tem2;
                } else {
                  for (j = 0; j < nr - 1; j++) {
                    if ((spropSecR1[j] < radP) && (spropSecR1[j + 1] >= radP)) {
                      tem2 = spropSecR1[j + 1] - spropSecR1[j];
                      tem1 = (radP - spropSecR1[j]) / tem2;
                      tem2 = 1.0 - tem1;
                      dpAtR = dtDr[j] * tem2 + dtDr[j + 1] * tem1;
                      capTorque = dtorq[j] * tem2 + dtorq[j + 1] * tem1;
                    }
                  }
                }
              }
            }
          }

          totArea += area;
          locTorque += capTorque * area;
          totTq += dpAv;
          locThrust += dpAtR * area;
          const su2double targetPressJump = dpAtR;

          actDiskDeltaPR[iMarker][iVertex] = targetPressJump;
          actDiskThrustR[iMarker][iVertex] = dpAtR;
          actDiskTorqueR[iMarker][iVertex] = capTorque / (2 * PI_NUMBER * radius);
          /*--- Non-dimensionalize the elemental load. ---*/
          const su2double dCpV = capTorque * ((omegaSw * rTip) / (rho * rps * rps * rps * pow(dia, 5)));
          /*--- Force radial load to 0 as there is no information of radial load from BEM. ---*/
          const su2double dCrV = 0.0;
          const su2double radV = radius / rTip;
          const su2double fa = dpAtR;
          const su2double ft = (dCpV * (2 * densFreeStream * pow(velFreeStream[0], 2)) /
                                ((adBemJ * PI_NUMBER * radV) * (adBemJ * PI_NUMBER * radV))) /
                               config->GetPressureRef();
          const su2double fr =
              (dCrV * (2 * densFreeStream * pow(velFreeStream[0], 2)) / (pow(adBemJ, 2) * PI_NUMBER * radV)) /
              config->GetPressureRef();
          const su2double fx = (ft + fr) * (radius2[0] / (radius));
          const su2double fy = (ft + fr) * (radius2[2] / (radius));
          const su2double fz = -(ft + fr) * (radius2[1] / (radius));
          actDiskFaBEM[iMarker][iVertex] = fa;
          actDiskFxBEM[iMarker][iVertex] = fx;
          actDiskFyBEM[iMarker][iVertex] = fy;
          actDiskFzBEM[iMarker][iVertex] = fz;
        }
      }
    }
  }
}

void CEulerSolver::SetFarfieldAoA(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                  bool output) {
  SU2_ZONE_SCOPED

  const auto innerIter = config->GetInnerIter();
  /* --- Initialize values at first iteration --- */

  if (innerIter == 0) {
    totalCDPrev = 0.0;
    totalCLPrev = 0.0;
    totalCMxPrev = 0.0;
    totalCMyPrev = 0.0;
    totalCMzPrev = 0.0;
    aoAPrev = config->GetAoA();
    dCLDAlpha = config->GetdCLDAlpha();
    aoAInc = 0.0;
  }

  /*--- Retrieve the aoA (degrees) ---*/

  su2double aoA = config->GetAoA();

  /* --- Set new aoA if needed --- */

  if (fabs(aoAInc) > 0.0 && output) {
    /* --- Update *_Prev values with current coefficients --- */

    SetCoefficientGradients(config);

    totalCDPrev = totalCoeff.cd;
    totalCLPrev = totalCoeff.cl;
    totalCMxPrev = totalCoeff.cMx;
    totalCMyPrev = totalCoeff.cMy;
    totalCMzPrev = totalCoeff.cMz;
    aoAPrev = aoA;

    /*--- Compute a new value for aoA on the fine mesh only (degrees)---*/

    if (iMesh == MESH_0) {
      aoA = aoA + aoAInc;
      config->SetAoA(aoA);
    }
    UpdateFarfieldVelocity(config);
  }
}

bool CEulerSolver::FixedCLConvergence(CConfig* config, bool convergence) {
  SU2_ZONE_SCOPED
  const su2double targetCL = config->GetTargetCL();
  const auto currIter = config->GetInnerIter();
  const auto iterDCLDAlpha = config->GetIterDCLDAlpha();
  bool fixedClConv = false;
  aoAInc = 0.0;

  /*--- if in Fixed CL mode, before finite differencing --- */

  if (!startAoAFD) {
    if (convergence) {
      /* --- C_L and solution are converged, start finite differencing --- */

      if (fabs(totalCoeff.cl - targetCL) < (config->GetCauchyEps() / 2)) {
        /* --- If no finite differencing required --- */

        if (iterDCLDAlpha == 0) {
          fixedClConv = true;
          return fixedClConv;
        }

        /* --- Else, set up finite differencing routine ---*/

        iterUpdateAoA = currIter;
        startAoAFD = true;
        fixedClConv = false;
        aoAInc = 0.001;
      }

      /* --- C_L is not converged to target value and some iterations
          have passed since last update, so update AoA --- */

      else if ((currIter - iterUpdateAoA) > config->GetStartConvIter()) {
        iterUpdateAoA = currIter;
        fixedClConv = false;
        if (fabs(totalCoeff.cl - targetCL) > (config->GetCauchyEps() / 2)) {
          aoAInc = (1.0 / dCLDAlpha) * (targetCL - totalCoeff.cl);
        }
      }
    }

    /* --- If the iteration limit between AoA updates is met, so update AoA --- */

    else if ((currIter - iterUpdateAoA) == config->GetUpdateAoAIterLimit()) {
      iterUpdateAoA = currIter;
      fixedClConv = false;
      if (fabs(totalCoeff.cl - targetCL) > (config->GetCauchyEps() / 2)) {
        aoAInc = (1.0 / dCLDAlpha) * (targetCL - totalCoeff.cl);
      }
    }

    /* --- If the total iteration limit is reached, start finite differencing --- */

    if (currIter == config->GetnInnerIter() - iterDCLDAlpha) {
      if (iterDCLDAlpha == 0) {
        endAoAFD = true;
      }
      iterUpdateAoA = currIter;
      startAoAFD = true;
      fixedClConv = false;
      aoAInc = 0.001;
    }
  }

  /* --- If Finite Difference Mode has ended, end simulation --- */

  if (endAoAFD) {
    // fixedClConv = true;
    return true;
  }

  /* --- If starting Finite Difference Mode --- */

  if (startAoAFD) {
    /* --- Disable history writing --- */

    config->SetHistoryWrtFreq(2, 0);

    /* --- End Finite Difference Mode if iteration limit is reached, so simualtion is converged --- */

    endAoAFD = ((currIter - iterUpdateAoA - 2) == iterDCLDAlpha || currIter == config->GetnInnerIter() - 2);

    if (convergence && (currIter - iterUpdateAoA) > config->GetStartConvIter()) endAoAFD = true;

    /* --- If Finite Difference mode is ending, reset AoA and calculate Coefficient Gradients --- */

    if (endAoAFD) {
      SetCoefficientGradients(config);
      config->SetAoA(aoAPrev);
    }
  }

  return fixedClConv;
}

void CEulerSolver::SetCoefficientGradients(CConfig* config) const {
  SU2_ZONE_SCOPED

  const su2double aoA = config->GetAoA();

  if (aoA == aoAPrev) return;

  /*--- Calculate gradients of coefficients w.r.t. CL ---*/

  const su2double dCL = totalCoeff.cl - totalCLPrev;
  const su2double valDCLDAlpha = dCL / (aoA - aoAPrev);
  const su2double dCDDCL = (totalCoeff.cd - totalCDPrev) / dCL;
  const su2double dCMxDCL = (totalCoeff.cMx - totalCMxPrev) / dCL;
  const su2double dCMyDCL = (totalCoeff.cMy - totalCMyPrev) / dCL;
  const su2double dCMzDCL = (totalCoeff.cMz - totalCMzPrev) / dCL;

  /*--- Set the value of the  dOF/dCL in the config file ---*/

  config->SetdCDDCL(dCDDCL);
  config->SetdCMxDCL(dCMxDCL);
  config->SetdCMyDCL(dCMyDCL);
  config->SetdCMzDCL(dCMzDCL);
  config->SetdCLDAlpha(valDCLDAlpha);
}

void CEulerSolver::EvaluateObjFunc(const CConfig* config, CSolver**) {
  SU2_ZONE_SCOPED

  unsigned short iMarkerMonitoring, kindObjFunc;
  su2double weightObjFunc;

  totalComboObj = EvaluateCommonObjFunc(*config);

  /*--- Loop over all monitored markers, add to the 'combo' objective ---*/

  if (config->GetFixedCLMode()) {
    for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
      weightObjFunc = config->GetWeightObjFunc(iMarkerMonitoring);
      kindObjFunc = config->GetKindObjFunc(iMarkerMonitoring);

      switch (kindObjFunc) {
        case DRAG_COEFFICIENT:
          totalComboObj -= weightObjFunc * config->GetdCDDCL() * (surfaceCoeff.cl[iMarkerMonitoring]);
          break;
        case MOMENT_X_COEFFICIENT:
          totalComboObj -= weightObjFunc * config->GetdCMxDCL() * (surfaceCoeff.cl[iMarkerMonitoring]);
          break;
        case MOMENT_Y_COEFFICIENT:
          totalComboObj -= weightObjFunc * config->GetdCMyDCL() * (surfaceCoeff.cl[iMarkerMonitoring]);
          break;
        case MOMENT_Z_COEFFICIENT:
          totalComboObj -= weightObjFunc * config->GetdCMzDCL() * (surfaceCoeff.cl[iMarkerMonitoring]);
          break;
        default:
          break;
      }
    }
  }

  /*--- The following are not per-surface, and so to avoid that they are
   double-counted when multiple surfaces are specified, they have been
   placed outside of the loop above. In addition, multi-objective mode is
   also disabled for these objective functions (error thrown at start). ---*/

  weightObjFunc = config->GetWeightObjFunc(0);
  kindObjFunc = config->GetKindObjFunc(0);

  /*--- Turbomachinery specific objective functions ---*/
  if (turbomachineryPerformance && CTurboOutput::IsTurboObjective(kindObjFunc))
    totalComboObj += weightObjFunc * turbomachineryPerformance->GetObjectiveValue(kindObjFunc);

  switch (kindObjFunc) {
    case NEARFIELD_PRESSURE:
      totalComboObj += weightObjFunc * totalCNearFieldOF;
      break;
    case SURFACE_MACH:
      totalComboObj += weightObjFunc * config->GetSurfaceMach(0);
      break;
    default:
      break;
  }
}

void CEulerSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint, pointNormal;

  su2double* gridVel;
  su2double area, unitNormal[MAXNDIM] = {0.0};
  su2double density, pressure, energy, velocity[MAXNDIM] = {0.0};
  su2double densityBound, pressureBound, velBound[MAXNDIM] = {0.0};
  su2double densityInfty, pressureInfty, velInfty[MAXNDIM] = {0.0};
  su2double soundSpeed, entropy, velocity2, vn;
  su2double soundSpeedBound, entropyBound, vel2Bound, vnBound;
  su2double soundSpeedInfty, entropyInfty, vel2Infty, vnInfty, qnInfty;
  su2double riemannPlus, riemannMinus;
  su2double *vInfty, *vDomain;

  su2double gasConstant = config->GetGasConstantND();

  bool implicit = config->GetKindTimeIntScheme() == EULER_IMPLICIT;
  bool viscous = config->GetViscous();
  bool tkeNeeded = config->GetKindTurbModel() == TurbModel::SST;

  auto* normal = new su2double[nDim];

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Allocate the value at the infinity ---*/
    vInfty = GetCharacPrimVar(marker, iVertex);

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Index of the closest interior node ---*/

      pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Retrieve solution at the farfield boundary node ---*/
      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Construct solution state at infinity for compressible flow by
         using Riemann invariants, and then impose a weak boundary condition
         by computing the flux using this new state for U. See CFD texts by
         Hirsch or Blazek for more detail. Adapted from an original
         implementation in the Stanford University multi-block (SUmb) solver
         in the routine bcFarfield.f90 written by Edwin van der Weide,
         last modified 06-12-2005. First, compute the unit normal at the
         boundary nodes. ---*/

      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Store primitive variables (density, velocities, velocity squared,
         energy, pressure, and sound speed) at the boundary node, and set some
         other quantities for clarity. Project the current flow velocity vector
         at this boundary node into the local normal direction, i.e. compute
         v_bound.n.  ---*/

      densityBound = vDomain[nDim + 2];
      vel2Bound = 0.0;
      vnBound = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velBound[iDim] = vDomain[iDim + 1];
        vel2Bound += velBound[iDim] * velBound[iDim];
        vnBound += velBound[iDim] * unitNormal[iDim];
      }
      pressureBound = nodes->GetPressure(iPoint);
      soundSpeedBound = sqrt(gamma * pressureBound / densityBound);
      entropyBound = pow(densityBound, gamma) / pressureBound;

      /*--- Store the primitive variable state for the freestream. Project
         the freestream velocity vector into the local normal direction,
         i.e. compute v_infty.n. ---*/

      densityInfty = GetDensityInf();
      vel2Infty = 0.0;
      vnInfty = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velInfty[iDim] = GetVelocityInf(iDim);
        vel2Infty += velInfty[iDim] * velInfty[iDim];
        vnInfty += velInfty[iDim] * unitNormal[iDim];
      }
      pressureInfty = GetPressureInf();
      soundSpeedInfty = sqrt(gamma * pressureInfty / densityInfty);
      entropyInfty = pow(densityInfty, gamma) / pressureInfty;

      /*--- Adjust the normal freestream velocity for grid movement ---*/

      qnInfty = vnInfty;
      if (dynamicGrid) {
        gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) qnInfty -= gridVel[iDim] * unitNormal[iDim];
      }

      /*--- Compute acoustic Riemann invariants: R = u.n +/- 2c/(gamma-1).
         These correspond with the eigenvalues (u+c) and (u-c), respectively,
         which represent the acoustic waves. Positive characteristics are
         incoming, and a physical boundary condition is imposed (freestream
         state). This occurs when either (u.n+c) > 0 or (u.n-c) > 0. Negative
         characteristics are leaving the domain, and numerical boundary
         conditions are required by extrapolating from the interior state
         using the Riemann invariants. This occurs when (u.n+c) < 0 or
         (u.n-c) < 0. Note that grid movement is taken into account when
         checking the sign of the eigenvalue. ---*/

      /*--- Check whether (u.n+c) is greater or less than zero ---*/

      if (qnInfty > -soundSpeedInfty) {
        /*--- Subsonic inflow or outflow ---*/
        riemannPlus = vnBound + 2.0 * soundSpeedBound / gammaMinusOne;
      } else {
        /*--- Supersonic inflow ---*/
        riemannPlus = vnInfty + 2.0 * soundSpeedInfty / gammaMinusOne;
      }

      /*--- Check whether (u.n-c) is greater or less than zero ---*/

      if (qnInfty > soundSpeedInfty) {
        /*--- Supersonic outflow ---*/
        riemannMinus = vnBound - 2.0 * soundSpeedBound / gammaMinusOne;
      } else {
        /*--- Subsonic outflow ---*/
        riemannMinus = vnInfty - 2.0 * soundSpeedInfty / gammaMinusOne;
      }

      /*--- Compute a new value for the local normal velocity and speed of
         sound from the Riemann invariants. ---*/

      vn = 0.5 * (riemannPlus + riemannMinus);
      soundSpeed = 0.25 * (riemannPlus - riemannMinus) * gammaMinusOne;

      /*--- Construct the primitive variable state at the boundary for
         computing the flux for the weak boundary condition. The values
         that we choose to construct the solution (boundary or freestream)
         depend on whether we are at an inflow or outflow. At an outflow, we
         choose boundary information (at most one characteristic is incoming),
         while at an inflow, we choose infinity values (at most one
         characteristic is outgoing). ---*/

      if (qnInfty > 0.0) {
        /*--- Outflow conditions ---*/
        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = velBound[iDim] + (vn - vnBound) * unitNormal[iDim];
        entropy = entropyBound;
      } else {
        /*--- Inflow conditions ---*/
        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = velInfty[iDim] + (vn - vnInfty) * unitNormal[iDim];
        entropy = entropyInfty;
      }

      /*--- Recompute the primitive variables. ---*/

      density = pow(entropy * soundSpeed * soundSpeed / gamma, 1.0 / gammaMinusOne);
      velocity2 = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity2 += velocity[iDim] * velocity[iDim];
      }
      pressure = density * soundSpeed * soundSpeed / gamma;
      energy = pressure / (gammaMinusOne * density) + 0.5 * velocity2;
      if (tkeNeeded) energy += GetTkeInf();

      /*--- Store new primitive state for computing the flux. ---*/

      vInfty[0] = pressure / (gasConstant * density);
      for (iDim = 0; iDim < nDim; iDim++) vInfty[iDim + 1] = velocity[iDim];
      vInfty[nDim + 1] = pressure;
      vInfty[nDim + 2] = density;
      vInfty[nDim + 3] = energy + pressure / density;

      /*--- Set various quantities in the numerics class ---*/

      convNumerics->SetPrimitive(vDomain, vInfty);

      if (dynamicGrid) {
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));
      }

      /*--- Compute the convective residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Update valResidual value ---*/

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Convective Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      /*--- Viscous valResidual contribution ---*/

      if (viscous) {
        /*--- Set laminar and eddy viscosity at the infinity ---*/

        vInfty[nDim + 5] = nodes->GetLaminarViscosity(iPoint);
        vInfty[nDim + 6] = nodes->GetEddyViscosity(iPoint);

        /*--- Set the normal vector and the coordinates ---*/

        viscNumerics->SetNormal(normal);
        su2double coordReflected[MAXNDIM];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

        /*--- Primitive variables, and gradient ---*/

        viscNumerics->SetPrimitive(vDomain, vInfty);
        viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

        /*--- Turbulent kinetic energy ---*/

        if (config->GetKindTurbModel() == TurbModel::SST)
          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                             solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

        /*--- Compute and update viscous valResidual ---*/

        auto valResidual = viscNumerics->ComputeResidual(config);
        linSysRes.SubtractBlock(iPoint, valResidual);

        /*--- Viscous Jacobian contribution for implicit integration ---*/

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Free locally allocated memory ---*/
  delete[] normal;
}

void CEulerSolver::BCRiemann(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  const string markerTag = config->GetMarkerAllTagBound(marker);
  const bool viscous = config->GetViscous(), implicit = config->GetKindTimeIntScheme() == EULER_IMPLICIT,
             gravity = config->GetGravityForce(), tkeNeeded = config->GetKindTurbModel() == TurbModel::SST,
             idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;

  su2double **pTensor = new su2double *[nVar], **invPTensor = new su2double *[nVar];
  for (auto iVar = 0u; iVar < nVar; iVar++) {
    pTensor[iVar] = new su2double[nVar];
    invPTensor[iVar] = new su2double[nVar];
  }

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Index of the closest interior node ---*/
      const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      /*--- Normal vector for this vertex (negate for outward convention) ---*/
      su2double normal[MAXNDIM] = {0};
      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (auto iDim = 0u; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      const auto area = GeometryToolbox::Norm(nDim, normal);

      su2double unitNormal[MAXNDIM] = {0};
      for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Retrieve solution at this boundary node ---*/
      const auto vDomain = nodes->GetPrimitive(iPoint);

      /*--- Compute the internal state u_i ---*/
      su2double velocityI[MAXNDIM] = {0};
      for (auto iDim = 0u; iDim < nDim; iDim++) velocityI[iDim] = nodes->GetVelocity(iPoint, iDim);

      const auto velocity2I = GeometryToolbox::SquaredNorm(nDim, velocityI);

      const auto densityI = nodes->GetDensity(iPoint);

      const auto energyI = nodes->GetEnergy(iPoint);
      const su2double staticEnergyI = energyI - 0.5 * velocity2I;

      GetFluidModel()->SetTDStateRhoe(densityI, staticEnergyI);

      const auto pressureI = GetFluidModel()->GetPressure();
      const su2double enthalpyI = energyI + pressureI / densityI;

      const auto soundSpeedI = GetFluidModel()->GetSoundSpeed();

      const su2double kappaI = GetFluidModel()->GetdPdeRho() / densityI;
      const su2double chiI = GetFluidModel()->GetdPdrhoE() - kappaI * staticEnergyI;

      /*--- Build the external state u_e from boundary data and internal node ---*/
      su2double tStatic{0}, pStatic{0}, pressureE{0}, densityStatic{0}, enthalpyE{0}, energyE{0}, entropyE{0},
          tTotal{0}, pTotal{0}, densityE{0}, staticEnthalpyE{0}, staticEnergyE{0};

      su2double velocity2E{0}, normalVelocity{0}, tangVelocity{0}, velMagE{0};
      su2double velocityE[MAXNDIM] = {0};
      const su2double *flowDir, *mach;
      switch (config->GetKindDataRiemann(markerTag)) {
        case TOTAL_CONDITIONS_PT:

          /*--- Retrieve the specified total conditions for this boundary. ---*/
          if (gravity)
            pTotal = config->GetRiemannVar1(markerTag) -
                     geometry->nodes->GetCoord(iPoint, nDim - 1) *
                         STANDARD_GRAVITY;  /// check in which case is true (only freesurface?)
          else
            pTotal = config->GetRiemannVar1(markerTag);
          tTotal = config->GetRiemannVar2(markerTag);
          flowDir = config->GetRiemannFlowDir(markerTag);

          /*--- Non-dim. the inputs if necessary. ---*/
          pTotal /= config->GetPressureRef();
          tTotal /= config->GetTemperatureRef();

          /* --- Computes the total state --- */
          GetFluidModel()->SetTDStatePT(pTotal, tTotal);
          enthalpyE =
              GetFluidModel()->GetStaticEnergy() + GetFluidModel()->GetPressure() / GetFluidModel()->GetDensity();
          entropyE = GetFluidModel()->GetEntropy();

          /* --- Compute the boundary state u_e --- */
          velocity2E = velocity2I;
          if (nDim == 2) {
            normalVelocity = -sqrt(velocity2E) * flowDir[0];
            tangVelocity = -sqrt(velocity2E) * flowDir[1];
            velocityE[0] = unitNormal[0] * normalVelocity - unitNormal[1] * tangVelocity;
            velocityE[1] = unitNormal[1] * normalVelocity + unitNormal[0] * tangVelocity;
          } else {
            for (auto iDim = 0u; iDim < nDim; iDim++) velocityE[iDim] = sqrt(velocity2E) * flowDir[iDim];
          }
          staticEnthalpyE = enthalpyE - 0.5 * velocity2E;
          GetFluidModel()->SetTDStateHs(staticEnthalpyE, entropyE);
          densityE = GetFluidModel()->GetDensity();
          staticEnergyE = GetFluidModel()->GetStaticEnergy();
          energyE = staticEnergyE + 0.5 * velocity2E;
          if (tkeNeeded) energyE += GetTkeInf();
          break;

        case STATIC_SUPERSONIC_INFLOW_PT:

          /*--- Retrieve the specified total conditions for this boundary. ---*/
          if (gravity)
            pStatic = config->GetRiemannVar1(markerTag) -
                      geometry->nodes->GetCoord(iPoint, nDim - 1) *
                          STANDARD_GRAVITY;  /// check in which case is true (only freesurface?)
          else
            pStatic = config->GetRiemannVar1(markerTag);
          tStatic = config->GetRiemannVar2(markerTag);
          mach = config->GetRiemannFlowDir(markerTag);

          /*--- Non-dim. the inputs if necessary. ---*/
          pStatic /= config->GetPressureRef();
          tStatic /= config->GetTemperatureRef();

          /* --- Computes the total state --- */
          GetFluidModel()->SetTDStatePT(pStatic, tStatic);

          /* --- Compute the boundary state u_e --- */
          for (auto iDim = 0u; iDim < nDim; iDim++) velocityE[iDim] = mach[iDim] * GetFluidModel()->GetSoundSpeed();

          velocity2E = GeometryToolbox::SquaredNorm(nDim, velocityE);
          densityE = GetFluidModel()->GetDensity();
          staticEnergyE = GetFluidModel()->GetStaticEnergy();
          energyE = staticEnergyE + 0.5 * velocity2E;
          if (tkeNeeded) energyE += GetTkeInf();
          break;

        case STATIC_SUPERSONIC_INFLOW_PD:

          /*--- Retrieve the specified total conditions for this boundary. ---*/

          if (gravity)
            pStatic = config->GetRiemannVar1(markerTag) -
                      geometry->nodes->GetCoord(iPoint, nDim - 1) *
                          STANDARD_GRAVITY;  /// check in which case is true (only freesurface?)
          else
            pStatic = config->GetRiemannVar1(markerTag);
          densityStatic = config->GetRiemannVar2(markerTag);
          mach = config->GetRiemannFlowDir(markerTag);

          /*--- Non-dim. the inputs if necessary. ---*/
          pStatic /= config->GetPressureRef();
          densityStatic /= config->GetDensityRef();

          /* --- Computes the total state --- */
          GetFluidModel()->SetTDStatePrho(pStatic, densityStatic);

          /* --- Compute the boundary state u_e --- */
          for (auto iDim = 0u; iDim < nDim; iDim++) velocityE[iDim] = mach[iDim] * GetFluidModel()->GetSoundSpeed();

          velocity2E = GeometryToolbox::SquaredNorm(nDim, velocityE);
          densityE = GetFluidModel()->GetDensity();
          staticEnergyE = GetFluidModel()->GetStaticEnergy();
          energyE = staticEnergyE + 0.5 * velocity2E;
          if (tkeNeeded) energyE += GetTkeInf();
          break;

        case DENSITY_VELOCITY:

          /*--- Retrieve the specified density and velocity magnitude ---*/
          densityE = config->GetRiemannVar1(markerTag);
          velMagE = config->GetRiemannVar2(markerTag);
          flowDir = config->GetRiemannFlowDir(markerTag);

          /*--- Non-dim. the inputs if necessary. ---*/
          densityE /= config->GetDensityRef();
          velMagE /= config->GetVelocityRef();

          for (auto iDim = 0u; iDim < nDim; iDim++) velocityE[iDim] = velMagE * flowDir[iDim];
          energyE = energyI;
          break;

        case STATIC_PRESSURE:

          /*--- Retrieve the static pressure for this boundary. ---*/
          pressureE = config->GetRiemannVar1(markerTag);
          pressureE /= config->GetPressureRef();
          densityE = densityI;

          /* --- Compute the boundary state u_e --- */
          GetFluidModel()->SetTDStatePrho(pressureE, densityE);
          for (auto iDim = 0u; iDim < nDim; iDim++) velocityE[iDim] = velocityI[iDim];

          velocity2E = GeometryToolbox::SquaredNorm(nDim, velocityE);
          energyE = GetFluidModel()->GetStaticEnergy() + 0.5 * velocity2E;
          break;

        default:
          SU2_MPI::Error("Invalid Riemann input!", CURRENT_FUNCTION);
          break;
      }

      /*--- Compute P (matrix of right eigenvectors) ---*/
      convNumerics->GetPMatrix(&densityI, velocityI, &soundSpeedI, &enthalpyI, &chiI, &kappaI, unitNormal, pTensor);

      /*--- Compute inverse P (matrix of left eigenvectors)---*/
      convNumerics->GetPMatrixInv(invPTensor, &densityI, velocityI, &soundSpeedI, &chiI, &kappaI, unitNormal);

      /*--- eigenvalues contribution due to grid motion ---*/
      su2double projVelocityI = GeometryToolbox::DotProduct(nDim, velocityI, unitNormal);
      if (dynamicGrid) {
        const auto gridVel = geometry->nodes->GetGridVel(iPoint);
        const su2double projGridVel = GeometryToolbox::DotProduct(nDim, gridVel, unitNormal);
        projVelocityI -= projGridVel;
      }

      /*--- Flow eigenvalues, boundary state u_e and u_i ---*/
      su2double lambdaI[MAXNVAR] = {0}, uE[MAXNVAR] = {0}, uI[MAXNVAR] = {0}, uB[MAXNVAR] = {0}, dw[MAXNVAR] = {0};
      uE[0] = densityE;
      uI[0] = densityI;
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        lambdaI[iDim] = projVelocityI;
        uE[iDim + 1] = velocityE[iDim] * densityE;
        uI[iDim + 1] = velocityI[iDim] * densityI;
      }
      lambdaI[nVar - 2] = projVelocityI + soundSpeedI;
      lambdaI[nVar - 1] = projVelocityI - soundSpeedI;
      uE[nVar - 1] = energyE * densityE;
      uI[nVar - 1] = energyI * densityI;

      /*--- Compute the characteristic jumps ---*/
      for (auto iVar = 0u; iVar < nVar; iVar++) {
        dw[iVar] = 0;
        for (auto jVar = 0u; jVar < nVar; jVar++) dw[iVar] += invPTensor[iVar][jVar] * (uE[jVar] - uI[jVar]);
      }

      /*--- Compute the boundary state u_b using characteristics ---*/
      for (auto iVar = 0u; iVar < nVar; iVar++) {
        uB[iVar] = uI[iVar];
        for (auto jVar = 0u; jVar < nVar; jVar++) {
          if (lambdaI[jVar] < 0) uB[iVar] += pTensor[iVar][jVar] * dw[jVar];
        }
      }

      /*--- Compute the thermodynamic state in u_b ---*/
      su2double velocityB[MAXNDIM] = {0};
      const auto densityB = uB[0];
      for (auto iDim = 0u; iDim < nDim; iDim++) velocityB[iDim] = uB[iDim + 1] / densityB;
      const auto velocity2B = GeometryToolbox::SquaredNorm(nDim, velocityB);

      const su2double energyB = uB[nVar - 1] / densityB;
      const su2double staticEnergyB = energyB - 0.5 * velocity2B;
      GetFluidModel()->SetTDStateRhoe(densityB, staticEnergyB);

      /*--- Store number of Newton iterations at BC ---*/
      if (config->GetKindFluidModel() == DATADRIVEN_FLUID)
        nodes->SetNewtonSolverIterations(iPoint, GetFluidModel()->GetnIterNewton());

      const auto pressureB = GetFluidModel()->GetPressure();
      const auto temperatureB = GetFluidModel()->GetTemperature();
      const su2double enthalpyB = energyB + pressureB / densityB;
      const su2double kappaB = GetFluidModel()->GetdPdeRho() / densityB;
      const su2double chiB = GetFluidModel()->GetdPdrhoE() - kappaB * staticEnergyB;

      /*--- Compute the residuals ---*/
      su2double valResidual[MAXNVAR] = {0};
      convNumerics->GetInviscidProjFlux(&densityB, velocityB, &pressureB, &enthalpyB, normal, valResidual);

      /*--- valResidual contribution due to grid motion ---*/
      if (dynamicGrid) {
        const auto gridVel = geometry->nodes->GetGridVel(iPoint);
        const auto projVelocity = GeometryToolbox::DotProduct(nDim, gridVel, normal);
        for (auto iVar = 0u; iVar < nVar; iVar++) valResidual[iVar] -= projVelocity * uB[iVar];
      }

      /*--- Update residual value ---*/
      linSysRes.AddBlock(iPoint, valResidual);

      if (implicit) {
        su2double **jacobianB = new su2double *[nVar], **valJacobianI = new su2double *[nVar];
        su2double** dubDu = new su2double*[nVar];
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          jacobianB[iVar] = new su2double[nVar];
          valJacobianI[iVar] = new su2double[nVar];
          /*--- Initialize DubDu to unit matrix---*/
          dubDu[iVar] = new su2double[nVar];
          for (auto jVar = 0u; jVar < nVar; jVar++) dubDu[iVar][jVar] = 0;

          dubDu[iVar][iVar] = 1;
        }

        /*--- Compute DubDu -= RNL---*/
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          for (auto jVar = 0u; jVar < nVar; jVar++) {
            for (auto kVar = 0u; kVar < nVar; kVar++) {
              if (lambdaI[kVar] < 0) dubDu[iVar][jVar] -= pTensor[iVar][kVar] * invPTensor[kVar][jVar];
            }
          }
        }

        /*--- Compute flux Jacobian in state b ---*/
        convNumerics->GetInviscidProjJac(velocityB, &enthalpyB, &chiB, &kappaB, normal, 1.0, jacobianB);

        /*--- Jacobian contribution due to grid motion ---*/
        if (dynamicGrid) {
          const auto gridVel = geometry->nodes->GetGridVel(iPoint);
          const auto projVelocity = GeometryToolbox::DotProduct(nDim, gridVel, normal);
          for (auto iVar = 0u; iVar < nVar; iVar++) jacobianB[iVar][iVar] -= projVelocity;
        }

        /*--- initiate valJacobianI to zero matrix ---*/
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          for (auto jVar = 0u; jVar < nVar; jVar++) {
            valJacobianI[iVar][jVar] = 0.0;
            /*--- Compute numerical flux Jacobian at node i ---*/
            for (auto kVar = 0u; kVar < nVar; kVar++)
              valJacobianI[iVar][jVar] += jacobianB[iVar][kVar] * dubDu[kVar][jVar];
          }
        }

        /*--- Jacobian contribution for implicit integration ---*/
        jacobian.AddBlock2Diag(iPoint, valJacobianI);

        for (auto iVar = 0u; iVar < nVar; iVar++) {
          delete[] jacobianB[iVar];
          delete[] dubDu[iVar];
          delete[] valJacobianI[iVar];
        }
        delete[] jacobianB;
        delete[] dubDu;
        delete[] valJacobianI;
      }

      /*--- Viscous contribution ---*/

      if (viscous) {
        /*--- Primitive variables, using the derived quantities ---*/
        auto vBoundary = GetCharacPrimVar(marker, iVertex);
        vBoundary[primIdx.Temperature()] = temperatureB;
        for (auto iDim = 0u; iDim < nDim; iDim++) vBoundary[primIdx.Velocity() + iDim] = velocityB[iDim];
        vBoundary[primIdx.Pressure()] = pressureB;
        vBoundary[primIdx.Density()] = densityB;
        vBoundary[primIdx.Enthalpy()] = enthalpyB;

        /*--- Set laminar and eddy viscosity at the infinity ---*/

        vBoundary[primIdx.LaminarViscosity()] = GetFluidModel()->GetLaminarViscosity();
        vBoundary[primIdx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
        vBoundary[primIdx.ThermalConductivity()] = GetFluidModel()->GetThermalConductivity();
        vBoundary[primIdx.CpTotal()] = GetFluidModel()->GetCp();

        /*--- Set the normal vector and the coordinates ---*/

        viscNumerics->SetNormal(normal);
        su2double coordReflected[MAXNDIM];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

        /*--- Primitive variables, and gradient ---*/

        viscNumerics->SetPrimitive(vDomain, vBoundary);
        viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

        /*--- Secondary variables ---*/

        const su2double* sDomain = idealGas ? nullptr : nodes->GetSecondary(iPoint);

        /*--- Compute secondary thermodynamic properties (partial derivatives...) ---*/
        su2double sBoundary[8];
        sBoundary[0] = GetFluidModel()->GetdPdrhoE();
        sBoundary[1] = GetFluidModel()->GetdPdeRho();

        sBoundary[2] = GetFluidModel()->GetdTdrhoE();
        sBoundary[3] = GetFluidModel()->GetdTdeRho();

        /*--- Compute secondary thermo-physical properties (partial derivatives...) ---*/

        sBoundary[4] = GetFluidModel()->GetdmudrhoT();
        sBoundary[5] = GetFluidModel()->GetdmudTRho();

        sBoundary[6] = GetFluidModel()->GetdktdrhoT();
        sBoundary[7] = GetFluidModel()->GetdktdTRho();

        viscNumerics->SetSecondary(sDomain, sBoundary);

        /*--- Turbulent kinetic energy ---*/

        if (config->GetKindTurbModel() == TurbModel::SST)
          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                             solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

        /*--- Compute and update residual ---*/
        auto valResidual = viscNumerics->ComputeResidual(config);
        linSysRes.SubtractBlock(iPoint, valResidual);

        /*--- Jacobian contribution for implicit integration ---*/
        if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
      }
      /*--- Store number of Newton iterations at BC ---*/
      if (config->GetKindFluidModel() == DATADRIVEN_FLUID)
        nodes->SetNewtonSolverIterations(iPoint, GetFluidModel()->GetnIterNewton());
    }
  }
  END_SU2_OMP_FOR

  for (auto iVar = 0u; iVar < nVar; iVar++) {
    delete[] pTensor[iVar];
    delete[] invPTensor[iVar];
  }
  delete[] pTensor;
  delete[] invPTensor;
}

void CEulerSolver::BCTurboRiemann(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim, iVar, jVar, kVar, iSpan;
  unsigned long iPoint, pointNormal, oldVertex, iVertex;
  const su2double* flowDir;
  su2double pTotal, tTotal;
  su2double *velocityB, velocity2B, enthalpyB, energyB, staticEnergyB, densityB, kappaB, chiB, pressureB, temperatureB;
  su2double *velocityE, velocity2E, enthalpyE, entropyE, energyE = 0.0, staticEnthalpyE, staticEnergyE, densityE = 0.0,
                                                         pressureE;
  su2double *velocityI, velocity2I, enthalpyI, energyI, staticEnergyI, densityI, kappaI, chiI, pressureI, soundSpeedI;
  su2double projVelocityI;
  su2double **pTensor, **invPTensor, *lambdaI, **jacobianB, **valJacobianI, **dubDu, *dw, *uE, *uI, *uB;
  su2double *gridVel, *valResidual;
  su2double *vBoundary, *vDomain, *sBoundary, *sDomain;
  su2double averageEnthalpy, averageEntropy;
  unsigned short iZone = config->GetiZone();
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  string markerTag = config->GetMarkerAllTagBound(marker);
  unsigned short nSpanWiseSections = geometry->GetnSpanWiseSections(config->GetMarkerAllTurbomachineryFlag(marker));
  bool viscous = config->GetViscous();
  bool gravity = (config->GetGravityForce());
  bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);
  const bool idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;

  su2double *normal, *turboNormal, *unitNormal, *flowDirMix, flowDirMixMag, *turboVelocity;
  normal = new su2double[nDim];
  turboNormal = new su2double[nDim];
  unitNormal = new su2double[nDim];

  velocityI = new su2double[nDim];
  velocityB = new su2double[nDim];
  velocityE = new su2double[nDim];
  turboVelocity = new su2double[nDim];
  flowDirMix = new su2double[nDim];
  lambdaI = new su2double[nVar];
  uI = new su2double[nVar];
  uE = new su2double[nVar];
  uB = new su2double[nVar];
  dw = new su2double[nVar];

  valResidual = new su2double[nVar];

  sBoundary = new su2double[8];

  pTensor = new su2double*[nVar];
  invPTensor = new su2double*[nVar];
  valJacobianI = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    pTensor[iVar] = new su2double[nVar];
    invPTensor[iVar] = new su2double[nVar];
    valJacobianI[iVar] = new su2double[nVar];
  }

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (iSpan = 0; iSpan < nSpanWiseSections; iSpan++) {
    SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
    for (iVertex = 0; iVertex < geometry->GetnVertexSpan(marker, iSpan); iVertex++) {
      /*--- using the other vertex information for retrieving some information ---*/
      oldVertex = geometry->turbovertex[marker][iSpan][iVertex]->GetOldVertex();
      vBoundary = GetCharacPrimVar(marker, oldVertex);

      /*--- Index of the closest interior node ---*/
      pointNormal = geometry->vertex[marker][oldVertex]->GetNormalNeighbor();

      /*--- normal vector for this vertex (negate for outward convention),
       *    this normal is scaled with the area of the face of the element  ---*/
      geometry->vertex[marker][oldVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- find the node related to the vertex ---*/
      iPoint = geometry->turbovertex[marker][iSpan][iVertex]->GetNode();
      if (geometry->nodes->GetDomain(iPoint)) {
        /*--- Normalize normal vector for this vertex (already for outward convention) ---*/
        geometry->turbovertex[marker][iSpan][iVertex]->GetNormal(unitNormal);
        geometry->turbovertex[marker][iSpan][iVertex]->GetTurboNormal(turboNormal);

        /*--- Retrieve solution at this boundary node ---*/
        vDomain = nodes->GetPrimitive(iPoint);

        /* --- Compute the internal state uI --- */
        velocity2I = 0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocityI[iDim] = nodes->GetVelocity(iPoint, iDim);
          velocity2I += velocityI[iDim] * velocityI[iDim];
        }

        densityI = nodes->GetDensity(iPoint);

        energyI = nodes->GetEnergy(iPoint);
        staticEnergyI = energyI - 0.5 * velocity2I;

        GetFluidModel()->SetTDStateRhoe(densityI, staticEnergyI);

        pressureI = GetFluidModel()->GetPressure();
        enthalpyI = energyI + pressureI / densityI;

        soundSpeedI = GetFluidModel()->GetSoundSpeed();

        kappaI = GetFluidModel()->GetdPdeRho() / densityI;
        chiI = GetFluidModel()->GetdPdrhoE() - kappaI * staticEnergyI;

        projVelocityI = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) projVelocityI += velocityI[iDim] * unitNormal[iDim];

        su2double donorAverages[5] = {0.0};
        switch (config->GetKindDataGiles(markerTag)) {
          case MIXING_IN:
          case MIXING_IN_1D:
          case MIXING_OUT:
          case MIXING_OUT_1D:
            for (auto mixVar = 0u; mixVar < 5; mixVar++) donorAverages[mixVar] = GetMixingState(marker, iSpan, mixVar);
            break;
          default:
            break;
        }
        extAverageDensity = donorAverages[0];
        extAveragePressure = donorAverages[1];
        extAverageTurboVelocity[0] = donorAverages[2];
        extAverageTurboVelocity[1] = donorAverages[3];
        if (nDim == 3) extAverageTurboVelocity[2] = donorAverages[4];

        /*--- Build the external state uE from boundary data and internal node ---*/

        switch (config->GetKindDataRiemann(markerTag)) {
          // TODO(turbo), generalize for 3D case
          // TODO(turbo), generalize for Inlet and Outlet in for backflow treatment
          // TODO(turbo), implement not uniform inlet and radial equilibrium for the outlet
          case TOTAL_CONDITIONS_PT:

            /*--- Retrieve the specified total conditions for this boundary. ---*/
            if (gravity)
              pTotal = config->GetRiemannVar1(markerTag) -
                       geometry->nodes->GetCoord(iPoint, nDim - 1) *
                           STANDARD_GRAVITY;  /// check in which case is true (only freesurface?)
            else
              pTotal = config->GetRiemannVar1(markerTag);
            tTotal = config->GetRiemannVar2(markerTag);
            flowDir = config->GetRiemannFlowDir(markerTag);

            /*--- Non-dim. the inputs if necessary. ---*/
            pTotal /= config->GetPressureRef();
            tTotal /= config->GetTemperatureRef();

            /* --- Computes the total state --- */
            GetFluidModel()->SetTDStatePT(pTotal, tTotal);
            enthalpyE =
                GetFluidModel()->GetStaticEnergy() + GetFluidModel()->GetPressure() / GetFluidModel()->GetDensity();
            entropyE = GetFluidModel()->GetEntropy();

            /* --- Compute the boundary state uE --- */
            velocity2E = velocity2I;
            for (iDim = 0; iDim < nDim; iDim++) turboVelocity[iDim] = sqrt(velocity2E) * flowDir[iDim];
            ComputeBackVelocity(turboVelocity, turboNormal, velocityE, config->GetMarkerAllTurbomachineryFlag(marker),
                                config->GetKindTurboMachinery(iZone));
            staticEnthalpyE = enthalpyE - 0.5 * velocity2E;
            GetFluidModel()->SetTDStateHs(staticEnthalpyE, entropyE);
            densityE = GetFluidModel()->GetDensity();
            staticEnergyE = GetFluidModel()->GetStaticEnergy();
            energyE = staticEnergyE + 0.5 * velocity2E;
            if (tkeNeeded) energyE += GetTkeInf();
            break;

          case MIXING_IN:

            /* --- compute total averaged quantities ---*/
            GetFluidModel()->SetTDStatePrho(extAveragePressure, extAverageDensity);
            averageEnthalpy = GetFluidModel()->GetStaticEnergy() + extAveragePressure / extAverageDensity;
            averageEntropy = GetFluidModel()->GetEntropy();

            flowDirMixMag = 0;
            for (iDim = 0; iDim < nDim; iDim++)
              flowDirMixMag += extAverageTurboVelocity[iDim] * extAverageTurboVelocity[iDim];
            for (iDim = 0; iDim < nDim; iDim++) {
              flowDirMix[iDim] = extAverageTurboVelocity[iDim] / sqrt(flowDirMixMag);
            }

            /* --- Computes the total state --- */
            enthalpyE = averageEnthalpy;
            entropyE = averageEntropy;

            /* --- Compute the boundary state uE --- */
            velocity2E = velocity2I;
            for (iDim = 0; iDim < nDim; iDim++) {
              turboVelocity[iDim] = sqrt(velocity2E) * flowDirMix[iDim];
            }
            ComputeBackVelocity(turboVelocity, turboNormal, velocityE, config->GetMarkerAllTurbomachineryFlag(marker),
                                config->GetKindTurboMachinery(iZone));

            staticEnthalpyE = enthalpyE - 0.5 * velocity2E;
            GetFluidModel()->SetTDStateHs(staticEnthalpyE, entropyE);
            densityE = GetFluidModel()->GetDensity();
            staticEnergyE = GetFluidModel()->GetStaticEnergy();
            energyE = staticEnergyE + 0.5 * velocity2E;
            // if (tkeNeeded) energyE += GetTke_Inf();
            break;

          case MIXING_OUT:

            /*--- Retrieve the static pressure for this boundary. ---*/
            pressureE = extAveragePressure;
            densityE = densityI;

            /* --- Compute the boundary state uE --- */
            GetFluidModel()->SetTDStatePrho(pressureE, densityE);
            velocity2E = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocityE[iDim] = velocityI[iDim];
              velocity2E += velocityE[iDim] * velocityE[iDim];
            }
            energyE = GetFluidModel()->GetStaticEnergy() + 0.5 * velocity2E;
            break;

          case STATIC_PRESSURE:

            /*--- Retrieve the static pressure for this boundary. ---*/
            pressureE = config->GetRiemannVar1(markerTag);
            pressureE /= config->GetPressureRef();
            densityE = densityI;

            /* --- Compute the boundary state uE --- */
            GetFluidModel()->SetTDStatePrho(pressureE, densityE);
            velocity2E = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocityE[iDim] = velocityI[iDim];
              velocity2E += velocityE[iDim] * velocityE[iDim];
            }
            energyE = GetFluidModel()->GetStaticEnergy() + 0.5 * velocity2E;
            break;

          case RADIAL_EQUILIBRIUM:

            /*--- Retrieve the static pressure for this boundary. ---*/
            pressureE = radialEquilibriumPressure[marker][iSpan];
            densityE = densityI;

            /* --- Compute the boundary state uE --- */
            GetFluidModel()->SetTDStatePrho(pressureE, densityE);
            velocity2E = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocityE[iDim] = velocityI[iDim];
              velocity2E += velocityE[iDim] * velocityE[iDim];
            }
            energyE = GetFluidModel()->GetStaticEnergy() + 0.5 * velocity2E;
            break;

          default:
            SU2_MPI::Error("Invalid Riemann input!", CURRENT_FUNCTION);
            break;
        }

        /*--- Compute P (matrix of right eigenvectors) ---*/
        convNumerics->GetPMatrix(&densityI, velocityI, &soundSpeedI, &enthalpyI, &chiI, &kappaI, unitNormal, pTensor);

        /*--- Compute inverse P (matrix of left eigenvectors)---*/
        convNumerics->GetPMatrixInv(invPTensor, &densityI, velocityI, &soundSpeedI, &chiI, &kappaI, unitNormal);

        /*--- eigenvalues contribution due to grid motion ---*/
        if (dynamicGrid) {
          gridVel = geometry->nodes->GetGridVel(iPoint);

          su2double projGridVel = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) projGridVel += gridVel[iDim] * unitNormal[iDim];
          projVelocityI -= projGridVel;
        }

        /*--- Flow eigenvalues ---*/
        for (iDim = 0; iDim < nDim; iDim++) lambdaI[iDim] = projVelocityI;
        lambdaI[nVar - 2] = projVelocityI + soundSpeedI;
        lambdaI[nVar - 1] = projVelocityI - soundSpeedI;

        /* --- Compute the boundary state uE --- */
        uE[0] = densityE;
        for (iDim = 0; iDim < nDim; iDim++) uE[iDim + 1] = velocityE[iDim] * densityE;
        uE[nVar - 1] = energyE * densityE;

        /* --- Compute the boundary state uI --- */
        uI[0] = densityI;
        for (iDim = 0; iDim < nDim; iDim++) uI[iDim + 1] = velocityI[iDim] * densityI;
        uI[nVar - 1] = energyI * densityI;

        /*--- Compute the characteristic jumps ---*/
        for (iVar = 0; iVar < nVar; iVar++) {
          dw[iVar] = 0;
          for (jVar = 0; jVar < nVar; jVar++) dw[iVar] += invPTensor[iVar][jVar] * (uE[jVar] - uI[jVar]);
        }

        /*--- Compute the boundary state uB using characteristics ---*/
        for (iVar = 0; iVar < nVar; iVar++) {
          uB[iVar] = uI[iVar];

          for (jVar = 0; jVar < nVar; jVar++) {
            if (lambdaI[jVar] < 0) {
              uB[iVar] += pTensor[iVar][jVar] * dw[jVar];
            }
          }
        }

        /*--- Compute the thermodynamic state in uB ---*/
        densityB = uB[0];
        velocity2B = 0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocityB[iDim] = uB[iDim + 1] / densityB;
          velocity2B += velocityB[iDim] * velocityB[iDim];
        }
        energyB = uB[nVar - 1] / densityB;
        staticEnergyB = energyB - 0.5 * velocity2B;
        GetFluidModel()->SetTDStateRhoe(densityB, staticEnergyB);
        pressureB = GetFluidModel()->GetPressure();
        temperatureB = GetFluidModel()->GetTemperature();
        enthalpyB = energyB + pressureB / densityB;
        kappaB = GetFluidModel()->GetdPdeRho() / densityB;
        chiB = GetFluidModel()->GetdPdrhoE() - kappaB * staticEnergyB;

        /*--- Compute the residuals ---*/
        convNumerics->GetInviscidProjFlux(&densityB, velocityB, &pressureB, &enthalpyB, normal, valResidual);

        /*--- valResidual contribution due to grid motion ---*/
        if (dynamicGrid) {
          gridVel = geometry->nodes->GetGridVel(iPoint);
          su2double projVelocity = 0.0;

          for (iDim = 0; iDim < nDim; iDim++) projVelocity += gridVel[iDim] * normal[iDim];
          for (iVar = 0; iVar < nVar; iVar++) valResidual[iVar] -= projVelocity * (uB[iVar]);
        }

        if (implicit) {
          jacobianB = new su2double*[nVar];
          dubDu = new su2double*[nVar];
          for (iVar = 0; iVar < nVar; iVar++) {
            jacobianB[iVar] = new su2double[nVar];
            dubDu[iVar] = new su2double[nVar];
          }

          /*--- Initialize dubDu to unit matrix---*/

          for (iVar = 0; iVar < nVar; iVar++) {
            for (jVar = 0; jVar < nVar; jVar++) dubDu[iVar][jVar] = 0;

            dubDu[iVar][iVar] = 1;
          }

          /*--- Compute dubDu -= RNL---*/
          for (iVar = 0; iVar < nVar; iVar++) {
            for (jVar = 0; jVar < nVar; jVar++) {
              for (kVar = 0; kVar < nVar; kVar++) {
                if (lambdaI[kVar] < 0) dubDu[iVar][jVar] -= pTensor[iVar][kVar] * invPTensor[kVar][jVar];
              }
            }
          }

          /*--- Compute flux Jacobian in state b ---*/
          convNumerics->GetInviscidProjJac(velocityB, &enthalpyB, &chiB, &kappaB, normal, 1.0, jacobianB);

          /*--- Jacobian contribution due to grid motion ---*/
          if (dynamicGrid) {
            gridVel = geometry->nodes->GetGridVel(iPoint);
            su2double projVelocity = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) projVelocity += gridVel[iDim] * normal[iDim];
            for (iVar = 0; iVar < nVar; iVar++) {
              valResidual[iVar] -= projVelocity * (uB[iVar]);
              jacobianB[iVar][iVar] -= projVelocity;
            }
          }

          /*--- initiate valJacobianI to zero matrix ---*/
          for (iVar = 0; iVar < nVar; iVar++)
            for (jVar = 0; jVar < nVar; jVar++) valJacobianI[iVar][jVar] = 0.0;

          /*--- Compute numerical flux Jacobian at node i ---*/
          for (iVar = 0; iVar < nVar; iVar++) {
            for (jVar = 0; jVar < nVar; jVar++) {
              for (kVar = 0; kVar < nVar; kVar++) {
                valJacobianI[iVar][jVar] += jacobianB[iVar][kVar] * dubDu[kVar][jVar];
              }
            }
          }

          for (iVar = 0; iVar < nVar; iVar++) {
            delete[] jacobianB[iVar];
            delete[] dubDu[iVar];
          }
          delete[] jacobianB;
          delete[] dubDu;
        }

        /*--- Update residual value ---*/
        linSysRes.AddBlock(iPoint, valResidual);

        /*--- Jacobian contribution for implicit integration ---*/
        if (implicit) jacobian.AddBlock2Diag(iPoint, valJacobianI);

        /*--- Viscous contribution ---*/

        if (viscous) {
          /*--- Primitive variables, using the derived quantities ---*/

          vBoundary[0] = temperatureB;
          for (iDim = 0; iDim < nDim; iDim++) vBoundary[iDim + 1] = velocityB[iDim];
          vBoundary[nDim + 1] = pressureB;
          vBoundary[nDim + 2] = densityB;
          vBoundary[nDim + 3] = enthalpyB;

          /*--- Set laminar and eddy viscosity at the infinity ---*/

          vBoundary[nDim + 5] = GetFluidModel()->GetLaminarViscosity();
          vBoundary[nDim + 6] = nodes->GetEddyViscosity(iPoint);
          vBoundary[nDim + 7] = GetFluidModel()->GetThermalConductivity();
          vBoundary[nDim + 8] = GetFluidModel()->GetCp();

          /*--- Set the normal vector and the coordinates ---*/

          viscNumerics->SetNormal(normal);
          su2double coordReflected[MAXNDIM];
          GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                             geometry->nodes->GetCoord(iPoint), coordReflected);
          viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

          /*--- Primitive variables, and gradient ---*/

          viscNumerics->SetPrimitive(vDomain, vBoundary);
          viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

          /*--- Secondary variables ---*/

          sDomain = idealGas ? nullptr : nodes->GetSecondary(iPoint);

          /*--- Compute secondary thermodynamic properties (partial derivatives...) ---*/

          sBoundary[0] = GetFluidModel()->GetdPdrhoE();
          sBoundary[1] = GetFluidModel()->GetdPdeRho();

          sBoundary[2] = GetFluidModel()->GetdTdrhoE();
          sBoundary[3] = GetFluidModel()->GetdTdeRho();

          /*--- Compute secondary thermo-physical properties (partial derivatives...) ---*/

          sBoundary[4] = GetFluidModel()->GetdmudrhoT();
          sBoundary[5] = GetFluidModel()->GetdmudTRho();

          sBoundary[6] = GetFluidModel()->GetdktdrhoT();
          sBoundary[7] = GetFluidModel()->GetdktdTRho();

          viscNumerics->SetSecondary(sDomain, sBoundary);

          /*--- Turbulent kinetic energy ---*/

          if (config->GetKindTurbModel() == TurbModel::SST)
            viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                               solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

          /*--- Compute and update residual ---*/

          auto residual = viscNumerics->ComputeResidual(config);
          linSysRes.SubtractBlock(iPoint, residual);

          /*--- Jacobian contribution for implicit integration ---*/

          if (implicit) jacobian.SubtractBlock2Diag(iPoint, residual.jacobianI);
        }
      }
    }
    END_SU2_OMP_FOR
  }

  /*--- Free locally allocated memory ---*/
  delete[] normal;
  delete[] unitNormal;
  delete[] turboNormal;
  delete[] turboVelocity;
  delete[] velocityE;
  delete[] velocityB;
  delete[] velocityI;
  delete[] flowDirMix;

  delete[] sBoundary;
  delete[] lambdaI;
  delete[] uI;
  delete[] uE;
  delete[] uB;
  delete[] dw;

  delete[] valResidual;

  for (iVar = 0; iVar < nVar; iVar++) {
    delete[] pTensor[iVar];
    delete[] invPTensor[iVar];
    delete[] valJacobianI[iVar];
  }
  delete[] pTensor;
  delete[] invPTensor;
  delete[] valJacobianI;
}

void CEulerSolver::PreprocessBCGiles(CGeometry* geometry, CConfig* config, unsigned short markerFlag) {
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);

  /* Implementation of Fourier Transformations for non-reflecting BC will come soon */
  su2double cjInf, cjOut1, cjOut2, densityI, pressureI, *turboNormal, *turboVelocity, *velocityI, averageSoundSpeed;
  su2double *deltaprim, *cj, twoPiThetaFreqPitch, pitch, theta, deltaTheta;
  unsigned short iMarker, iSpan, iMarkerTP, iDim;
  unsigned long iPoint, kendMax, k, iVertex;
  long freq;
  unsigned short iZone = config->GetiZone();
  unsigned short nSpanWiseSections = geometry->GetnSpanWiseSections(markerFlag);
  turboNormal = new su2double[nDim];
  turboVelocity = new su2double[nDim];
  velocityI = new su2double[nDim];
  deltaprim = new su2double[nVar];
  cj = new su2double[nVar];
  complex<su2double> i, expArg;
  static complex<su2double> cktempInf, cktempOut1, cktempOut2;
  i = complex<su2double>(0.0, 1.0);

  kendMax = geometry->GetnFreqSpanMax(markerFlag);
  for (iSpan = 0; iSpan < nSpanWiseSections; iSpan++) {
    for (k = 0; k < 2 * kendMax + 1; k++) {
      freq = k - kendMax;
      SU2_OMP_MASTER {
        cktempInf = complex<su2double>(0.0, 0.0);
        cktempOut1 = complex<su2double>(0.0, 0.0);
        cktempOut2 = complex<su2double>(0.0, 0.0);
      }
      END_SU2_OMP_MASTER
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
          if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
            if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
              complex<su2double> cktempInfLocal{0., 0.}, cktempOut1Local{0., 0.}, cktempOut2Local{0., 0.};
              SU2_OMP_FOR_DYN(roundUpDiv(geometry->GetnVertexSpan(iMarker, iSpan), 2 * omp_get_max_threads()))
              for (iVertex = 0; iVertex < geometry->GetnVertexSpan(iMarker, iSpan); iVertex++) {
                /*--- find the node related to the vertex ---*/
                iPoint = geometry->turbovertex[iMarker][iSpan][iVertex]->GetNode();

                geometry->turbovertex[iMarker][iSpan][iVertex]->GetTurboNormal(turboNormal);
                /*--- Compute the internal state _i ---*/

                pressureI = nodes->GetPressure(iPoint);
                densityI = nodes->GetDensity(iPoint);
                for (iDim = 0; iDim < nDim; iDim++) {
                  velocityI[iDim] = nodes->GetVelocity(iPoint, iDim);
                }

                ComputeTurboVelocity(velocityI, turboNormal, turboVelocity, markerFlag,
                                     config->GetKindTurboMachinery(iZone));

                if (nDim == 2) {
                  deltaprim[0] = densityI - averageDensity[iMarker][iSpan];
                  deltaprim[1] = turboVelocity[0] - averageTurboVelocity[iMarker][iSpan][0];
                  deltaprim[2] = turboVelocity[1] - averageTurboVelocity[iMarker][iSpan][1];
                  deltaprim[3] = pressureI - averagePressure[iMarker][iSpan];
                } else {
                  // Here 3d
                  deltaprim[0] = densityI - averageDensity[iMarker][iSpan];
                  deltaprim[1] = turboVelocity[0] - averageTurboVelocity[iMarker][iSpan][0];
                  deltaprim[2] = turboVelocity[1] - averageTurboVelocity[iMarker][iSpan][1];
                  deltaprim[3] = turboVelocity[2] - averageTurboVelocity[iMarker][iSpan][2];  // New char
                  deltaprim[4] = pressureI - averagePressure[iMarker][iSpan];
                }

                GetFluidModel()->SetTDStatePrho(averagePressure[iMarker][iSpan], averageDensity[iMarker][iSpan]);
                averageSoundSpeed = GetFluidModel()->GetSoundSpeed();
                convNumerics->GetCharJump(averageSoundSpeed, averageDensity[iMarker][iSpan], deltaprim, cj);

                /*-----this is only valid 2D ----*/
                if (nDim == 2) {
                  cjOut1 = cj[1];
                  cjOut2 = cj[2];
                  cjInf = cj[3];
                } else {
                  // Here 3D
                  cjOut1 = cj[1];
                  cjOut2 = cj[3];
                  cjInf = cj[4];
                }
                pitch = geometry->GetMaxAngularCoord(iMarker, iSpan) - geometry->GetMinAngularCoord(iMarker, iSpan);
                theta = geometry->turbovertex[iMarker][iSpan][iVertex]->GetRelAngularCoord();
                deltaTheta = geometry->turbovertex[iMarker][iSpan][iVertex]->GetDeltaAngularCoord();
                twoPiThetaFreqPitch = 2 * PI_NUMBER * freq * theta / pitch;

                expArg =
                    complex<su2double>(cos(twoPiThetaFreqPitch)) - i * complex<su2double>(sin(twoPiThetaFreqPitch));
                if (freq != 0) {
                  cktempOut1Local += cjOut1 * expArg * deltaTheta / pitch;
                  cktempOut2Local += cjOut2 * expArg * deltaTheta / pitch;
                  cktempInfLocal += cjInf * expArg * deltaTheta / pitch;
                } else {
                  cktempInfLocal += complex<su2double>(0.0, 0.0);
                  cktempOut1Local += complex<su2double>(0.0, 0.0);
                  cktempOut2Local += complex<su2double>(0.0, 0.0);
                }
              }
              END_SU2_OMP_FOR
              SU2_OMP_CRITICAL {
                cktempInf += cktempInfLocal;
                cktempOut1 += cktempOut1Local;
                cktempOut2 += cktempOut2Local;
              }
              END_SU2_OMP_CRITICAL
            }
          }
        }
      }

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
#ifdef HAVE_MPI
        su2double myReInf = cktempInf.real();
        su2double reInf = 0.0;
        su2double myImInf = cktempInf.imag();
        su2double imInf = 0.0;
        cktempInf = complex<su2double>(0.0, 0.0);

        su2double myReOut1 = cktempOut1.real();
        su2double reOut1 = 0.0;
        su2double myImOut1 = cktempOut1.imag();
        su2double imOut1 = 0.0;
        cktempOut1 = complex<su2double>(0.0, 0.0);

        su2double myReOut2 = cktempOut2.real();
        su2double reOut2 = 0.0;
        su2double myImOut2 = cktempOut2.imag();
        su2double imOut2 = 0.0;
        cktempOut2 = complex<su2double>(0.0, 0.0);

        SU2_MPI::Allreduce(&myReInf, &reInf, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myImInf, &imInf, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myReOut1, &reOut1, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myImOut1, &imOut1, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myReOut2, &reOut2, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myImOut2, &imOut2, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

        cktempInf = complex<su2double>(reInf, imInf);
        cktempOut1 = complex<su2double>(reOut1, imOut1);
        cktempOut2 = complex<su2double>(reOut2, imOut2);
#endif

        for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
          for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
            if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
              if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
                /*-----this is only valid 2D ----*/
                if (markerFlag == INFLOW) {
                  ckInflow[iMarker][iSpan][k] = cktempInf;
                } else {
                  ckOutflow1[iMarker][iSpan][k] = cktempOut1;
                  ckOutflow2[iMarker][iSpan][k] = cktempOut2;
                }
              }
            }
          }
        }
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    }
  }

  delete[] turboVelocity;
  delete[] turboNormal;
  delete[] velocityI;
  delete[] deltaprim;
  delete[] cj;
}

void CEulerSolver::BCGiles(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim, iVar, jVar, iSpan;
  unsigned long iPoint, pointNormal, oldVertex, k, kend, kendMax, iVertex;
  su2double *unitNormal, *turboVelocity, *turboNormal;

  su2double *velocityB, velocity2B, enthalpyB, energyB, densityB, pressureB, temperatureB;
  su2double *velocityI, velocity2I, energyI, staticEnergyI, densityI, pressureI;
  su2double pressureE;
  su2double *vBoundary, *vDomain, *sBoundary, *sDomain;
  unsigned short iZone = config->GetiZone();
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  string markerTag = config->GetMarkerAllTagBound(marker);
  bool viscous = config->GetViscous();
  const bool idealGas = config->GetKindFluidModel() == STANDARD_AIR || config->GetKindFluidModel() == IDEAL_GAS;
  unsigned short nSpanWiseSections = geometry->GetnSpanWiseSections(config->GetMarkerAllTurbomachineryFlag(marker));
  su2double relfacAvgCfg = config->GetGilesRelaxFactorAverage(markerTag);
  su2double relfacFouCfg = config->GetGilesRelaxFactorFourier(markerTag);
  su2double* normal;
  su2double twoPiThetaFreqPitch, pitch, theta;
  const su2double *spanWiseValues = nullptr, *flowDir;
  su2double spanPercent, extrarelfacAvg = 0.0, deltaSpan = 0.0, relfacAvg, relfacFou, coeffrelfacAvg = 0.0;
  unsigned short turboFlag;

  normal = new su2double[nDim];
  turboNormal = new su2double[nDim];
  unitNormal = new su2double[nDim];
  turboVelocity = new su2double[nDim];
  velocityI = new su2double[nDim];
  velocityB = new su2double[nDim];

  su2double averageSoundSpeed, *averageTurboMach, averageEntropy, averageEnthalpy;
  averageTurboMach = new su2double[nDim];
  sBoundary = new su2double[8];

  su2double avgMach, *cj, gilesBeta, *deltaC, **rMatrix, *deltaprim, **rCInv, **rC, alphaInBC,
      gammaInBC = 0, pTotal, tTotal, enthalpyBC, entropyBC, *r, *cAvg, *dcjs, betaInf2, c2jsRe, c3jsRe, cOutjsRe,
      avgVel2 = 0.0;

  long freq;

  deltaC = new su2double[nVar];
  deltaprim = new su2double[nVar];
  cj = new su2double[nVar];
  rMatrix = new su2double*[nVar];
  rC = new su2double*[nVar - 1];
  rCInv = new su2double*[nVar - 1];
  r = new su2double[nVar - 1];
  cAvg = new su2double[nVar];
  dcjs = new su2double[nVar];

  for (iVar = 0; iVar < nVar; iVar++) {
    rMatrix[iVar] = new su2double[nVar];
    cAvg[iVar] = 0.0;
    dcjs[iVar] = 0.0;
  }
  for (iVar = 0; iVar < nVar - 1; iVar++) {
    rC[iVar] = new su2double[nVar - 1];
    rCInv[iVar] = new su2double[nVar - 1];
  }

  complex<su2double> i, c2ks, c2js, c3ks, c3js, cOutks, cOutjs, betaInf;
  i = complex<su2double>(0.0, 1.0);

  /*--- Compute coeff for under relaxation of Avg and Fourier Coefficient for hub and shroud---*/
  if (nDim == 3) {
    extrarelfacAvg = config->GetExtraRelFacGiles(0);
    spanPercent = config->GetExtraRelFacGiles(1);
    turboFlag = config->GetMarkerAllTurbomachineryFlag(marker);
    spanWiseValues = geometry->GetSpanWiseValue(turboFlag);
    deltaSpan = spanWiseValues[nSpanWiseSections - 1] * spanPercent;
    coeffrelfacAvg = (relfacAvgCfg - extrarelfacAvg) / deltaSpan;
  }
  for (iSpan = 0; iSpan < nSpanWiseSections; iSpan++) {
    /*--- Compute under relaxation for the Hub and Shroud Avg and Fourier Coefficient---*/
    if (nDim == 3) {
      if (spanWiseValues[iSpan] <= spanWiseValues[0] + deltaSpan) {
        relfacAvg = extrarelfacAvg + coeffrelfacAvg * (spanWiseValues[iSpan] - spanWiseValues[0]);
        relfacFou = 0.0;
      } else if (spanWiseValues[iSpan] >= spanWiseValues[nSpanWiseSections - 1] - deltaSpan) {
        relfacAvg = extrarelfacAvg - coeffrelfacAvg * (spanWiseValues[iSpan] - spanWiseValues[nSpanWiseSections - 1]);
        relfacFou = 0.0;
      } else {
        relfacAvg = relfacAvgCfg;
        relfacFou = relfacFouCfg;
      }
    } else {
      {
        relfacAvg = relfacAvgCfg;
        relfacFou = relfacFouCfg;
      }
    }

    GetFluidModel()->SetTDStatePrho(averagePressure[marker][iSpan], averageDensity[marker][iSpan]);
    averageSoundSpeed = GetFluidModel()->GetSoundSpeed();
    averageTurboMach[0] = averageTurboVelocity[marker][iSpan][0] / averageSoundSpeed;
    averageTurboMach[1] = averageTurboVelocity[marker][iSpan][1] / averageSoundSpeed;

    if (dynamicGrid) {
      averageTurboMach[1] = averageRelTangVelocity[marker][iSpan] / averageSoundSpeed;
    }

    avgMach = averageTurboMach[0] * averageTurboMach[0] + averageTurboMach[1] * averageTurboMach[1];

    kend = geometry->GetnFreqSpan(marker, iSpan);
    kendMax = geometry->GetnFreqSpanMax(config->GetMarkerAllTurbomachineryFlag(marker));
    convNumerics->GetRMatrix(averageSoundSpeed, averageDensity[marker][iSpan], rMatrix);

    su2double donorAverages[5] = {0.0};
    switch (config->GetKindDataGiles(markerTag)) {
      case MIXING_IN:
      case MIXING_IN_1D:
      case MIXING_OUT:
      case MIXING_OUT_1D:
        for (auto mixVar = 0u; mixVar < 5; mixVar++) donorAverages[mixVar] = GetMixingState(marker, iSpan, mixVar);
        break;
      default:
        break;
    }
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      extAverageDensity = donorAverages[0];
      extAveragePressure = donorAverages[1];
      extAverageTurboVelocity[0] = donorAverages[2];
      extAverageTurboVelocity[1] = donorAverages[3];
      if (nDim == 3) extAverageTurboVelocity[2] = donorAverages[4];
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    switch (config->GetKindDataGiles(markerTag)) {
      case TOTAL_CONDITIONS_PT:

        /*--- Retrieve the specified total conditions for this inlet. ---*/
        pTotal = config->GetGilesVar1(markerTag);
        tTotal = config->GetGilesVar2(markerTag);
        flowDir = config->GetGilesFlowDir(markerTag);
        alphaInBC = atan(flowDir[1] / flowDir[0]);

        gammaInBC = 0;
        if (nDim == 3) {
          gammaInBC = flowDir[2];  // atan(flowDir[2]/flowDir[0]);
        }

        /*--- Non-dim. the inputs---*/
        pTotal /= config->GetPressureRef();
        tTotal /= config->GetTemperatureRef();

        /* --- Computes the total state --- */
        GetFluidModel()->SetTDStatePT(pTotal, tTotal);
        enthalpyBC =
            GetFluidModel()->GetStaticEnergy() + GetFluidModel()->GetPressure() / GetFluidModel()->GetDensity();
        entropyBC = GetFluidModel()->GetEntropy();

        /* --- Computes the inverse matrix rC --- */
        convNumerics->ComputeResJacobianGiles(GetFluidModel(), averagePressure[marker][iSpan],
                                              averageDensity[marker][iSpan], averageTurboVelocity[marker][iSpan],
                                              alphaInBC, gammaInBC, rC, rCInv);

        GetFluidModel()->SetTDStatePrho(averagePressure[marker][iSpan], averageDensity[marker][iSpan]);
        averageEnthalpy =
            GetFluidModel()->GetStaticEnergy() + averagePressure[marker][iSpan] / averageDensity[marker][iSpan];
        averageEntropy = GetFluidModel()->GetEntropy();

        avgVel2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++)
          avgVel2 += averageVelocity[marker][iSpan][iDim] * averageVelocity[marker][iSpan][iDim];
        if (nDim == 2) {
          r[0] = -(averageEntropy - entropyBC);
          r[1] = -(averageTurboVelocity[marker][iSpan][1] - tan(alphaInBC) * averageTurboVelocity[marker][iSpan][0]);
          r[2] = -(averageEnthalpy + 0.5 * avgVel2 - enthalpyBC);
        }

        else {
          r[0] = -(averageEntropy - entropyBC);
          r[1] = -(averageTurboVelocity[marker][iSpan][1] - tan(alphaInBC) * averageTurboVelocity[marker][iSpan][0]);
          r[2] = -(averageTurboVelocity[marker][iSpan][2] - tan(gammaInBC) * averageTurboVelocity[marker][iSpan][0]);
          r[3] = -(averageEnthalpy + 0.5 * avgVel2 - enthalpyBC);
        }
        /* --- Compute the avg component  cAvg = rC^-1 * r --- */
        for (iVar = 0; iVar < nVar - 1; iVar++) {
          cAvg[iVar] = 0.0;
          for (jVar = 0; jVar < nVar - 1; jVar++) {
            cAvg[iVar] += rCInv[iVar][jVar] * r[jVar];
          }
        }
        break;

      case TOTAL_CONDITIONS_PT_1D:

        /*--- Retrieve the specified total conditions for this inlet. ---*/
        pTotal = config->GetGilesVar1(markerTag);
        tTotal = config->GetGilesVar2(markerTag);
        flowDir = config->GetGilesFlowDir(markerTag);
        alphaInBC = atan(flowDir[1] / flowDir[0]);

        gammaInBC = 0;
        if (nDim == 3) {
          // Review definition of angle
          gammaInBC = flowDir[2];  // atan(flowDir[2]/flowDir[0]);
        }

        /*--- Non-dim. the inputs---*/
        pTotal /= config->GetPressureRef();
        tTotal /= config->GetTemperatureRef();

        /* --- Computes the total state --- */
        GetFluidModel()->SetTDStatePT(pTotal, tTotal);
        enthalpyBC =
            GetFluidModel()->GetStaticEnergy() + GetFluidModel()->GetPressure() / GetFluidModel()->GetDensity();
        entropyBC = GetFluidModel()->GetEntropy();

        /* --- Computes the inverse matrix rC --- */
        convNumerics->ComputeResJacobianGiles(GetFluidModel(), averagePressure[marker][iSpan],
                                              averageDensity[marker][iSpan], averageTurboVelocity[marker][iSpan],
                                              alphaInBC, gammaInBC, rC, rCInv);

        GetFluidModel()->SetTDStatePrho(averagePressure[marker][nSpanWiseSections],
                                        averageDensity[marker][nSpanWiseSections]);
        averageEnthalpy = GetFluidModel()->GetStaticEnergy() +
                          averagePressure[marker][nSpanWiseSections] / averageDensity[marker][nSpanWiseSections];
        averageEntropy = GetFluidModel()->GetEntropy();

        avgVel2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++)
          avgVel2 += averageVelocity[marker][iSpan][iDim] * averageVelocity[marker][iSpan][iDim];
        if (nDim == 2) {
          r[0] = -(averageEntropy - entropyBC);
          r[1] = -(averageTurboVelocity[marker][nSpanWiseSections][1] -
                   tan(alphaInBC) * averageTurboVelocity[marker][nSpanWiseSections][0]);
          r[2] = -(averageEnthalpy + 0.5 * avgVel2 - enthalpyBC);
        }

        else {
          r[0] = -(averageEntropy - entropyBC);
          r[1] = -(averageTurboVelocity[marker][nSpanWiseSections][1] -
                   tan(alphaInBC) * averageTurboVelocity[marker][nSpanWiseSections][0]);
          r[2] = -(averageTurboVelocity[marker][nSpanWiseSections][2] -
                   tan(gammaInBC) * averageTurboVelocity[marker][nSpanWiseSections][0]);
          r[3] = -(averageEnthalpy + 0.5 * avgVel2 - enthalpyBC);
        }
        /* --- Compute the avg component  cAvg = rC^-1 * r --- */
        for (iVar = 0; iVar < nVar - 1; iVar++) {
          cAvg[iVar] = 0.0;
          for (jVar = 0; jVar < nVar - 1; jVar++) {
            cAvg[iVar] += rCInv[iVar][jVar] * r[jVar];
          }
        }
        break;

      case MIXING_IN:
      case MIXING_OUT:

        /* --- Compute average jump of primitive at the mixing-plane interface--- */
        deltaprim[0] = extAverageDensity - averageDensity[marker][iSpan];
        deltaprim[1] = extAverageTurboVelocity[0] - averageTurboVelocity[marker][iSpan][0];
        deltaprim[2] = extAverageTurboVelocity[1] - averageTurboVelocity[marker][iSpan][1];
        if (nDim == 2) {
          deltaprim[3] = extAveragePressure - averagePressure[marker][iSpan];
        } else {
          deltaprim[3] = extAverageTurboVelocity[2] - averageTurboVelocity[marker][iSpan][2];
          deltaprim[4] = extAveragePressure - averagePressure[marker][iSpan];
        }

        /* --- Compute average jump of charachteristic variable at the mixing-plane interface--- */
        GetFluidModel()->SetTDStatePrho(averagePressure[marker][iSpan], averageDensity[marker][iSpan]);
        averageSoundSpeed = GetFluidModel()->GetSoundSpeed();
        convNumerics->GetCharJump(averageSoundSpeed, averageDensity[marker][iSpan], deltaprim, cAvg);
        break;

      case MIXING_IN_1D:
      case MIXING_OUT_1D:

        /* --- Compute average jump of primitive at the mixing-plane interface--- */
        deltaprim[0] = extAverageDensity - averageDensity[marker][nSpanWiseSections];
        deltaprim[1] = extAverageTurboVelocity[0] - averageTurboVelocity[marker][nSpanWiseSections][0];
        deltaprim[2] = extAverageTurboVelocity[1] - averageTurboVelocity[marker][nSpanWiseSections][1];
        if (nDim == 2) {
          deltaprim[3] = extAveragePressure - averagePressure[marker][nSpanWiseSections];
        } else {
          deltaprim[3] = extAverageTurboVelocity[2] - averageTurboVelocity[marker][nSpanWiseSections][2];
          deltaprim[4] = extAveragePressure - averagePressure[marker][nSpanWiseSections];
        }

        /* --- Compute average jump of charachteristic variable at the mixing-plane interface--- */
        GetFluidModel()->SetTDStatePrho(averagePressure[marker][nSpanWiseSections],
                                        averageDensity[marker][nSpanWiseSections]);
        averageSoundSpeed = GetFluidModel()->GetSoundSpeed();
        convNumerics->GetCharJump(averageSoundSpeed, averageDensity[marker][nSpanWiseSections], deltaprim, cAvg);
        break;

      case STATIC_PRESSURE:
        pressureE = config->GetGilesVar1(markerTag);
        pressureE /= config->GetPressureRef();

        /* --- Compute avg characteristic jump  --- */
        if (nDim == 2) {
          cAvg[3] = -2.0 * (averagePressure[marker][iSpan] - pressureE);
        } else {
          cAvg[4] = -2.0 * (averagePressure[marker][iSpan] - pressureE);
        }
        break;

      case STATIC_PRESSURE_1D:
        pressureE = config->GetGilesVar1(markerTag);
        pressureE /= config->GetPressureRef();

        /* --- Compute avg characteristic jump  --- */
        if (nDim == 2) {
          cAvg[3] = -2.0 * (averagePressure[marker][nSpanWiseSections] - pressureE);
        } else {
          cAvg[4] = -2.0 * (averagePressure[marker][nSpanWiseSections] - pressureE);
        }
        break;

      case RADIAL_EQUILIBRIUM:
        pressureE = radialEquilibriumPressure[marker][iSpan];

        /* --- Compute avg characteristic jump  --- */
        cAvg[4] = -2.0 * (averagePressure[marker][iSpan] - pressureE);

        break;

      case MASS_FLOW_OUTLET:
        auto const massFlowRateE = config->GetGilesVar1(markerTag);
        auto const relFacMassFlowRate = config->GetGilesVar2(markerTag);

        pressureE = averagePressure[marker][nSpanWiseSections] +
                    relFacMassFlowRate * GetFluidModel()->GetdPdrhoE() * (averageMassFlowRate[marker] - massFlowRateE);

        /*--- Compute avg characteristic jump  ---*/
        cAvg[nDim + 1] = -2.0 * (averagePressure[marker][iSpan] - pressureE);
        break;
    }

    /*--- Loop over all the vertices on this boundary marker ---*/

    SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
    for (iVertex = 0; iVertex < geometry->GetnVertexSpan(marker, iSpan); iVertex++) {
      /*--- using the other vertex information for retrieving some information ---*/
      oldVertex = geometry->turbovertex[marker][iSpan][iVertex]->GetOldVertex();
      vBoundary = GetCharacPrimVar(marker, oldVertex);

      /*--- Index of the closest interior node ---*/
      pointNormal = geometry->vertex[marker][oldVertex]->GetNormalNeighbor();

      /*--- normal vector for this vertex (negate for outward convention),
       *    this normal is scaled with the area of the face of the element  ---*/
      geometry->vertex[marker][oldVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- find the node related to the vertex ---*/
      iPoint = geometry->turbovertex[marker][iSpan][iVertex]->GetNode();

      /*--- Normalize normal vector for this vertex (already for outward convention) ---*/
      geometry->turbovertex[marker][iSpan][iVertex]->GetNormal(unitNormal);
      geometry->turbovertex[marker][iSpan][iVertex]->GetTurboNormal(turboNormal);

      /*--- Retrieve solution at this boundary node ---*/
      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Retrieve domain Secondary variables ---*/
      sDomain = idealGas ? nullptr : nodes->GetSecondary(iPoint);

      /*--- Compute the internal state u_i ---*/
      velocity2I = 0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocityI[iDim] = nodes->GetVelocity(iPoint, iDim);
        velocity2I += velocityI[iDim] * velocityI[iDim];
      }

      densityI = nodes->GetDensity(iPoint);

      energyI = nodes->GetEnergy(iPoint);
      staticEnergyI = energyI - 0.5 * velocity2I;

      GetFluidModel()->SetTDStateRhoe(densityI, staticEnergyI);

      pressureI = GetFluidModel()->GetPressure();

      ComputeTurboVelocity(velocityI, turboNormal, turboVelocity, config->GetMarkerAllTurbomachineryFlag(marker),
                           config->GetKindTurboMachinery(iZone));
      if (nDim == 2) {
        deltaprim[0] = densityI - averageDensity[marker][iSpan];
        deltaprim[1] = turboVelocity[0] - averageTurboVelocity[marker][iSpan][0];
        deltaprim[2] = turboVelocity[1] - averageTurboVelocity[marker][iSpan][1];
        deltaprim[3] = pressureI - averagePressure[marker][iSpan];
      } else {
        deltaprim[0] = densityI - averageDensity[marker][iSpan];
        deltaprim[1] = turboVelocity[0] - averageTurboVelocity[marker][iSpan][0];
        deltaprim[2] = turboVelocity[1] - averageTurboVelocity[marker][iSpan][1];
        deltaprim[3] = turboVelocity[2] - averageTurboVelocity[marker][iSpan][2];
        deltaprim[4] = pressureI - averagePressure[marker][iSpan];
      }

      GetFluidModel()->SetTDStatePrho(averagePressure[marker][iSpan], averageDensity[marker][iSpan]);
      averageSoundSpeed = GetFluidModel()->GetSoundSpeed();
      convNumerics->GetCharJump(averageSoundSpeed, averageDensity[marker][iSpan], deltaprim, cj);

      pitch = geometry->GetMaxAngularCoord(marker, iSpan) - geometry->GetMinAngularCoord(marker, iSpan);
      theta = geometry->turbovertex[marker][iSpan][iVertex]->GetRelAngularCoord();

      switch (config->GetKindDataGiles(markerTag)) {
          // Done, generalize for 3D case
          // TODO(turbo), generalize for Inlet and Outlet in for backflow treatment

        case TOTAL_CONDITIONS_PT:
        case MIXING_IN:
        case TOTAL_CONDITIONS_PT_1D:
        case MIXING_IN_1D:
          if (config->GetSpatialFourier()) {
            if (avgMach <= 1.0) {
              betaInf = i * complex<su2double>(sqrt(1.0 - avgMach));
              c2js = complex<su2double>(0.0, 0.0);
              c3js = complex<su2double>(0.0, 0.0);
              for (k = 0; k < 2 * kendMax + 1; k++) {
                freq = k - kendMax;
                if (freq >= (long)(-kend) && freq <= (long)(kend) &&
                    averageTurboMach[0] > config->GetAverageMachLimit()) {
                  twoPiThetaFreqPitch = 2 * PI_NUMBER * freq * theta / pitch;

                  c2ks = -ckInflow[marker][iSpan][k] * complex<su2double>(betaInf + averageTurboMach[1]) /
                         complex<su2double>(1.0 + averageTurboMach[0]);
                  c3ks = ckInflow[marker][iSpan][k] * complex<su2double>(betaInf + averageTurboMach[1]) /
                         complex<su2double>(1.0 + averageTurboMach[0]);
                  c3ks *=
                      complex<su2double>(betaInf + averageTurboMach[1]) / complex<su2double>(1.0 + averageTurboMach[0]);
                  c2js += c2ks * (complex<su2double>(cos(twoPiThetaFreqPitch)) +
                                  i * complex<su2double>(sin(twoPiThetaFreqPitch)));
                  c3js += c3ks * (complex<su2double>(cos(twoPiThetaFreqPitch)) +
                                  i * complex<su2double>(sin(twoPiThetaFreqPitch)));
                } else {
                  c2js += complex<su2double>(0.0, 0.0);
                  c3js += complex<su2double>(0.0, 0.0);
                }
              }
              c2jsRe = c2js.real();
              c3jsRe = c3js.real();

              if (nDim == 2) {
                dcjs[0] = 0.0 - cj[0];
                dcjs[1] = c2jsRe - cj[1];
                dcjs[2] = c3jsRe - cj[2];
              } else {
                dcjs[0] = 0.0 - cj[0];
                dcjs[1] = c2jsRe - cj[1];
                dcjs[2] = 0.0 - cj[2];
                dcjs[3] = c3jsRe - cj[3];
              }

            } else {
              if (averageTurboVelocity[marker][iSpan][1] >= 0.0) {
                betaInf2 = -sqrt(avgMach - 1.0);
              } else {
                betaInf2 = sqrt(avgMach - 1.0);
              }
              if (nDim == 2) {
                c2jsRe = -cj[3] * (betaInf2 + averageTurboMach[1]) / (1.0 + averageTurboMach[0]);
                c3jsRe = cj[3] * (betaInf2 + averageTurboMach[1]) / (1.0 + averageTurboMach[0]);
                c3jsRe *= (betaInf2 + averageTurboMach[1]) / (1.0 + averageTurboMach[0]);
              } else {
                c2jsRe = -cj[4] * (betaInf2 + averageTurboMach[1]) / (1.0 + averageTurboMach[0]);
                c3jsRe = cj[4] * (betaInf2 + averageTurboMach[1]) / (1.0 + averageTurboMach[0]);
                c3jsRe *= (betaInf2 + averageTurboMach[1]) / (1.0 + averageTurboMach[0]);
              }

              if (nDim == 2) {
                dcjs[0] = 0.0 - cj[0];
                dcjs[1] = c2jsRe - cj[1];
                dcjs[2] = c3jsRe - cj[2];
              } else {
                dcjs[0] = 0.0 - cj[0];
                dcjs[1] = c2jsRe - cj[1];
                dcjs[2] = 0.0 - cj[2];
                dcjs[3] = c3jsRe - cj[3];
              }
            }
          } else {
            if (nDim == 2) {
              dcjs[0] = 0.0;
              dcjs[1] = 0.0;
              dcjs[2] = 0.0;
            } else {
              dcjs[0] = 0.0;
              dcjs[1] = 0.0;
              dcjs[2] = 0.0;
              dcjs[3] = 0.0;
            }
          }
          /* --- Impose Inlet BC Reflecting--- */
          deltaC[0] = relfacAvg * cAvg[0] + relfacFou * dcjs[0];
          deltaC[1] = relfacAvg * cAvg[1] + relfacFou * dcjs[1];
          deltaC[2] = relfacAvg * cAvg[2] + relfacFou * dcjs[2];
          if (nDim == 2) {
            deltaC[3] = cj[3];
          } else {
            deltaC[3] = relfacAvg * cAvg[3] + relfacFou * dcjs[3];
            deltaC[4] = cj[4];
          }
          break;

        case STATIC_PRESSURE:
        case STATIC_PRESSURE_1D:
        case MIXING_OUT:
        case RADIAL_EQUILIBRIUM:
        case MIXING_OUT_1D:
        case MASS_FLOW_OUTLET:

          /* --- implementation of Giles BC---*/
          if (config->GetSpatialFourier()) {
            if (avgMach > 1.0) {
              /* --- supersonic Giles implementation ---*/
              if (averageTurboVelocity[marker][iSpan][1] >= 0.0) {
                gilesBeta = -sqrt(avgMach - 1.0);

              } else {
                gilesBeta = sqrt(avgMach - 1.0);
              }
              if (nDim == 2) {
                cOutjsRe = (2.0 * averageTurboMach[0]) / (gilesBeta - averageTurboMach[1]) * cj[1] -
                           (gilesBeta + averageTurboMach[1]) / (gilesBeta - averageTurboMach[1]) * cj[2];
              } else {
                cOutjsRe = (2.0 * averageTurboMach[0]) / (gilesBeta - averageTurboMach[1]) * cj[1] -
                           (gilesBeta + averageTurboMach[1]) / (gilesBeta - averageTurboMach[1]) * cj[3];
              }
              if (nDim == 2) {
                dcjs[3] = cOutjsRe - cj[3];
              } else {
                dcjs[4] = cOutjsRe - cj[4];
              }
            } else {
              /* --- subsonic Giles implementation ---*/
              betaInf = i * complex<su2double>(sqrt(1.0 - avgMach));
              cOutjs = complex<su2double>(0.0, 0.0);
              for (k = 0; k < 2 * kendMax + 1; k++) {
                freq = k - kendMax;
                if (freq >= (long)(-kend) && freq <= (long)(kend) &&
                    averageTurboMach[0] > config->GetAverageMachLimit()) {
                  twoPiThetaFreqPitch = 2 * PI_NUMBER * freq * theta / pitch;
                  cOutks = complex<su2double>(2.0 * averageTurboMach[0]) /
                           complex<su2double>(betaInf - averageTurboMach[1]) * ckOutflow1[marker][iSpan][k];
                  cOutks -= complex<su2double>(betaInf + averageTurboMach[1]) /
                            complex<su2double>(betaInf - averageTurboMach[1]) * ckOutflow2[marker][iSpan][k];

                  cOutjs += cOutks * (complex<su2double>(cos(twoPiThetaFreqPitch)) +
                                      i * complex<su2double>(sin(twoPiThetaFreqPitch)));
                } else {
                  cOutjs += complex<su2double>(0.0, 0.0);
                }
              }
              cOutjsRe = cOutjs.real();

              if (nDim == 2) {
                dcjs[3] = cOutjsRe - cj[3];
              } else {
                dcjs[4] = cOutjsRe - cj[4];
              }
            }
          } else {
            if (nDim == 2) {
              dcjs[3] = 0.0;
            } else {
              dcjs[4] = 0.0;
            }
          }
          /* --- Impose Outlet BC Non-Reflecting  --- */
          deltaC[0] = cj[0];
          deltaC[1] = cj[1];
          deltaC[2] = cj[2];
          if (nDim == 2) {
            deltaC[3] = relfacAvg * cAvg[3] + relfacFou * dcjs[3];
          } else {
            deltaC[3] = cj[3];
            deltaC[4] = relfacAvg * cAvg[4] + relfacFou * dcjs[4];
          }

          /*--- Automatically impose supersonic autoflow ---*/
          if (abs(averageTurboMach[0]) > 1.0000) {
            deltaC[0] = 0.0;
            deltaC[1] = 0.0;
            deltaC[2] = 0.0;
            deltaC[2] = 0.0;
            if (nDim == 3) deltaC[4] = 0.0;
          }

          break;

        default:
          SU2_MPI::Error("Invalid Giles input!", CURRENT_FUNCTION);
          break;
      }

      /*--- Compute primitive jump from characteristic variables  ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        deltaprim[iVar] = 0.0;
        for (jVar = 0; jVar < nVar; jVar++) {
          deltaprim[iVar] += rMatrix[iVar][jVar] * deltaC[jVar];
        }
      }

      /*--- retrieve boundary variables ---*/
      densityB = averageDensity[marker][iSpan] + deltaprim[0];
      turboVelocity[0] = averageTurboVelocity[marker][iSpan][0] + deltaprim[1];
      turboVelocity[1] = averageTurboVelocity[marker][iSpan][1] + deltaprim[2];
      if (nDim == 2) {
        pressureB = averagePressure[marker][iSpan] + deltaprim[3];
      } else {
        turboVelocity[2] = averageTurboVelocity[marker][iSpan][2] + deltaprim[3];
        pressureB = averagePressure[marker][iSpan] + deltaprim[4];
      }

      ComputeBackVelocity(turboVelocity, turboNormal, velocityB, config->GetMarkerAllTurbomachineryFlag(marker),
                          config->GetKindTurboMachinery(iZone));
      velocity2B = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity2B += velocityB[iDim] * velocityB[iDim];
      }

      if (pressureB <= 0.0 || densityB <= 0.0) {
        pressureB = pressureI;
        densityB = densityI;
        velocity2B = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocityB[iDim] = velocityI[iDim];
          velocity2B += velocityB[iDim] * velocityB[iDim];
        }
      }

      GetFluidModel()->SetTDStatePrho(pressureB, densityB);
      energyB = GetFluidModel()->GetStaticEnergy() + 0.5 * velocity2B;
      temperatureB = GetFluidModel()->GetTemperature();
      enthalpyB = energyB + pressureB / densityB;

      /*--- Primitive variables, using the derived quantities ---*/
      vBoundary[0] = temperatureB;
      for (iDim = 0; iDim < nDim; iDim++) vBoundary[iDim + 1] = velocityB[iDim];
      vBoundary[nDim + 1] = pressureB;
      vBoundary[nDim + 2] = densityB;
      vBoundary[nDim + 3] = enthalpyB;

      sBoundary[0] = GetFluidModel()->GetdPdrhoE();
      sBoundary[1] = GetFluidModel()->GetdPdeRho();

      /*--- Set various quantities in the solver class ---*/

      convNumerics->SetPrimitive(vDomain, vBoundary);
      convNumerics->SetSecondary(sDomain, sBoundary);

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Update valResidual value ---*/
      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      /*--- Viscous contribution ---*/

      if (viscous) {
        /*--- Set laminar and eddy viscosity at the infinity ---*/

        vBoundary[nDim + 5] = GetFluidModel()->GetLaminarViscosity();
        vBoundary[nDim + 6] = nodes->GetEddyViscosity(iPoint);
        vBoundary[nDim + 7] = GetFluidModel()->GetThermalConductivity();
        vBoundary[nDim + 8] = GetFluidModel()->GetCp();

        /*--- Set the normal vector and the coordinates ---*/

        viscNumerics->SetNormal(normal);
        su2double coordReflected[MAXNDIM];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

        /*--- Primitive variables, and gradient ---*/

        viscNumerics->SetPrimitive(vDomain, vBoundary);
        viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

        /*--- Compute secondary thermodynamic properties (partial derivatives...) ---*/

        sBoundary[0] = GetFluidModel()->GetdPdrhoE();
        sBoundary[1] = GetFluidModel()->GetdPdeRho();

        sBoundary[2] = GetFluidModel()->GetdTdrhoE();
        sBoundary[3] = GetFluidModel()->GetdTdeRho();

        /*--- Compute secondary thermo-physical properties (partial derivatives...) ---*/

        sBoundary[4] = GetFluidModel()->GetdmudrhoT();
        sBoundary[5] = GetFluidModel()->GetdmudTRho();

        sBoundary[6] = GetFluidModel()->GetdktdrhoT();
        sBoundary[7] = GetFluidModel()->GetdktdTRho();

        viscNumerics->SetSecondary(sDomain, sBoundary);

        /*--- Turbulent kinetic energy ---*/

        if (config->GetKindTurbModel() == TurbModel::SST)
          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                             solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

        /*--- Compute and update valResidual ---*/

        auto valResidual = viscNumerics->ComputeResidual(config);
        linSysRes.SubtractBlock(iPoint, valResidual);

        /*--- Jacobian contribution for implicit integration ---*/

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
      }
      /*--- Store number of Newton iterations at BC ---*/
      if (config->GetKindFluidModel() == DATADRIVEN_FLUID)
        nodes->SetNewtonSolverIterations(iPoint, GetFluidModel()->GetnIterNewton());
    }
    END_SU2_OMP_FOR
  }

  /*--- Free locally allocated memory ---*/
  delete[] normal;

  delete[] velocityB;
  delete[] velocityI;

  delete[] sBoundary;
  delete[] deltaC;
  delete[] deltaprim;
  delete[] cj;
  for (iVar = 0; iVar < nVar; iVar++) {
    delete[] rMatrix[iVar];
  }
  for (iVar = 0; iVar < nVar - 1; iVar++) {
    delete[] rCInv[iVar];
    delete[] rC[iVar];
  }
  delete[] rMatrix;
  delete[] rC;
  delete[] rCInv;
  delete[] r;
  delete[] cAvg;
  delete[] dcjs;

  delete[] averageTurboMach;
  delete[] unitNormal;
  delete[] turboNormal;
  delete[] turboVelocity;
}

void CEulerSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);

  unsigned short iDim;
  su2double pTotal, tTotal, velocity[MAXNDIM], velocity2, hTotal, temperature, riemann, pressure, density, energy,
      flowDir[MAXNDIM], mach2, soundSpeed2, soundSpeedTotal2, velMag, alpha, aa, bb, cc, dd, area, unitNormal[MAXNDIM],
      normal[MAXNDIM];
  su2double *vInlet, *vDomain;

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const su2double twoGammaM1 = 2.0 / gammaMinusOne;
  const su2double gasConstant = config->GetGasConstantND();
  const auto kindInletCfg = config->GetKindInlet();
  const auto markerTag = config->GetMarkerAllTagBound(marker);
  const bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Allocate the value at the inlet ---*/

    vInlet = GetCharacPrimVar(marker, iVertex);

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
    convNumerics->SetNormal(normal);

    area = GeometryToolbox::Norm(nDim, normal);
    for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

    /*--- Retrieve solution at this boundary node ---*/

    vDomain = nodes->GetPrimitive(iPoint);

    /*--- On intersections with viscous walls we set the total conditions equal to
        the static conditions of the wall point. This avoids a jump in pressure,
        energy, etc. at this location. ---*/

    const auto kindInlet = geometry->nodes->GetViscousBoundary(iPoint) ? InletType::TOTAL_CONDITIONS : kindInletCfg;

    /*--- Build the fictitious inlet state based on characteristics ---*/

    /*--- Subsonic inflow: there is one outgoing characteristic (u-c),
        therefore we can specify all but one state variable at the inlet.
        The outgoing riemann invariant provides the final piece of info.
        Adapted from an original implementation in the Stanford University
        multi-block (SUmb) solver in the routine bcSubsonicInflow.f90
        written by Edwin van der Weide, last modified 04-20-2009. ---*/

    switch (kindInlet) {
        /*--- Total properties have been specified at the inlet. ---*/

      case InletType::TOTAL_CONDITIONS: {
        /*--- Retrieve the specified total conditions for this inlet. ---*/

        pTotal = inletPtotal[marker][iVertex];
        tTotal = inletTtotal[marker][iVertex];
        const su2double* dir = inletFlowDir[marker][iVertex];
        const su2double mag = GeometryToolbox::Norm(nDim, dir);

        /*--- Store the unit flow direction vector.
         If requested, use the local boundary normal (negative),
         instead of the prescribed flow direction in the config. ---*/

        if (config->GetInletUseNormal()) {
          for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = -unitNormal[iDim];
        } else {
          for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = dir[iDim] / mag;
        }

        /*--- Non-dim. the inputs if necessary. ---*/

        pTotal /= config->GetPressureRef();
        tTotal /= config->GetTemperatureRef();

        if (geometry->nodes->GetViscousBoundary(iPoint)) {
          pTotal = nodes->GetPressure(iPoint);
          tTotal = nodes->GetTemperature(iPoint);
        }

        /*--- Store primitives and set some variables for clarity. ---*/

        density = vDomain[nDim + 2];
        velocity2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = vDomain[iDim + 1];
          velocity2 += velocity[iDim] * velocity[iDim];
        }
        energy = vDomain[nDim + 3] - vDomain[nDim + 1] / vDomain[nDim + 2];
        pressure = vDomain[nDim + 1];
        hTotal = (gamma * gasConstant / gammaMinusOne) * tTotal;
        soundSpeed2 = gamma * pressure / density;

        /*--- Compute the acoustic riemann invariant that is extrapolated
            from the domain interior. ---*/

        riemann = 2.0 * sqrt(soundSpeed2) / gammaMinusOne;
        for (iDim = 0; iDim < nDim; iDim++) riemann += velocity[iDim] * unitNormal[iDim];

        /*--- Total speed of sound ---*/

        soundSpeedTotal2 = gammaMinusOne * (hTotal - (energy + pressure / density) + 0.5 * velocity2) + soundSpeed2;

        /*--- Dot product of normal and flow direction. This should
            be negative due to outward facing boundary normal convention. ---*/

        alpha = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) alpha += unitNormal[iDim] * flowDir[iDim];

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

        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = velMag * flowDir[iDim];

        /*--- Static temperature from the speed of sound relation ---*/

        temperature = soundSpeed2 / (gamma * gasConstant);

        /*--- Static pressure using isentropic relation at a point ---*/

        pressure = pTotal * pow((temperature / tTotal), gamma / gammaMinusOne);

        /*--- density at the inlet from the gas law ---*/

        density = pressure / (gasConstant * temperature);

        /*--- Using pressure, density, & velocity, compute the energy ---*/

        energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Primitive variables, using the derived quantities ---*/

        vInlet[0] = temperature;
        for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + 1] = velocity[iDim];
        vInlet[nDim + 1] = pressure;
        vInlet[nDim + 2] = density;
        vInlet[nDim + 3] = energy + pressure / density;

        break;
      }
        /*--- Mass flow has been specified at the inlet. ---*/

      case InletType::MASS_FLOW: {
        /*--- Retrieve the specified mass flow for the inlet. ---*/

        density = inletTtotal[marker][iVertex];
        velMag = inletPtotal[marker][iVertex];
        const su2double* dir = inletFlowDir[marker][iVertex];
        const su2double mag = GeometryToolbox::Norm(nDim, dir);

        /*--- Store the unit flow direction vector.
         If requested, use the local boundary normal (negative),
         instead of the prescribed flow direction in the config. ---*/

        if (config->GetInletUseNormal()) {
          for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = -unitNormal[iDim];
        } else {
          for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = dir[iDim] / mag;
        }

        /*--- Non-dim. the inputs if necessary. ---*/

        density /= config->GetDensityRef();
        velMag /= config->GetVelocityRef();

        /*--- Get primitives from current inlet state. ---*/

        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = nodes->GetVelocity(iPoint, iDim);
        pressure = nodes->GetPressure(iPoint);
        soundSpeed2 = gamma * pressure / vDomain[nDim + 2];

        /*--- Compute the acoustic riemann invariant that is extrapolated
            from the domain interior. ---*/

        riemann = twoGammaM1 * sqrt(soundSpeed2);
        for (iDim = 0; iDim < nDim; iDim++) riemann += velocity[iDim] * unitNormal[iDim];

        /*--- Speed of sound squared for fictitious inlet state ---*/

        soundSpeed2 = riemann;
        for (iDim = 0; iDim < nDim; iDim++) soundSpeed2 -= velMag * flowDir[iDim] * unitNormal[iDim];

        soundSpeed2 = max(0.0, 0.5 * gammaMinusOne * soundSpeed2);
        soundSpeed2 = soundSpeed2 * soundSpeed2;

        /*--- pressure for the fictitious inlet state ---*/

        pressure = soundSpeed2 * density / gamma;

        /*--- energy for the fictitious inlet state ---*/

        energy = pressure / (density * gammaMinusOne) + 0.5 * velMag * velMag;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Primitive variables, using the derived quantities ---*/
        temperature = pressure / (gasConstant * density);
        vInlet[0] = temperature;
        for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + 1] = velMag * flowDir[iDim];
        vInlet[nDim + 1] = pressure;
        vInlet[nDim + 2] = density;
        vInlet[nDim + 3] = energy + pressure / density;

        break;
      }
      default:
        SU2_MPI::Error("Unsupported INLET_TYPE.", CURRENT_FUNCTION);
        break;
    }

    /*--- Set various quantities in the solver class ---*/

    convNumerics->SetPrimitive(vDomain, vInlet);

    if (dynamicGrid) convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

    /*--- Compute the residual using an upwind scheme ---*/

    auto valResidual = convNumerics->ComputeResidual(config);

    /*--- Update valResidual value ---*/

    linSysRes.AddBlock(iPoint, valResidual);

    /*--- Jacobian contribution for implicit integration ---*/

    if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
  }
  END_SU2_OMP_FOR
}

void CEulerSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint;
  su2double pressure, pExit, velocity[3], velocity2, entropy, density, energy, riemann, vn, soundSpeed, machExit,
      vnExit, area, unitNormal[3];
  su2double *vOutlet, *vDomain;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  su2double gasConstant = config->GetGasConstantND();
  string markerTag = config->GetMarkerAllTagBound(marker);
  bool gravity = (config->GetGravityForce());
  bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);

  auto* normal = new su2double[nDim];

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Allocate the value at the outlet ---*/
    vOutlet = GetCharacPrimVar(marker, iVertex);

    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/
      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Current solution at this boundary node ---*/
      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Build the fictitious inlet state based on characteristics ---*/

      /*--- Retrieve the specified back pressure for this outlet. ---*/
      if (gravity)
        pExit = config->GetOutletPressure(markerTag) - geometry->nodes->GetCoord(iPoint, nDim - 1) * STANDARD_GRAVITY;
      else
        pExit = config->GetOutletPressure(markerTag);

      /*--- Non-dim. the inputs if necessary. ---*/
      pExit = pExit / config->GetPressureRef();

      /*--- Check whether the flow is supersonic at the exit. The type
         of boundary update depends on this. ---*/
      density = vDomain[nDim + 2];
      velocity2 = 0.0;
      vn = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity[iDim] = vDomain[iDim + 1];
        velocity2 += velocity[iDim] * velocity[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
      }
      pressure = vDomain[nDim + 1];
      soundSpeed = sqrt(gamma * pressure / density);
      machExit = sqrt(velocity2) / soundSpeed;

      if (machExit >= 1.0) {
        /*--- Supersonic exit flow: there are no incoming characteristics,
           so no boundary condition is necessary. Set outlet state to current
           state so that upwinding handles the direction of propagation. ---*/
        for (iVar = 0; iVar < nPrimVar; iVar++) vOutlet[iVar] = vDomain[iVar];

      } else {
        /*--- Subsonic exit flow: there is one incoming characteristic,
           therefore one variable can be specified (back pressure) and is used
           to update the conservative variables. Compute the entropy and the
           acoustic riemann variable. These invariants, as well as the
           tangential velocity components, are extrapolated. Adapted from an
           original implementation in the Stanford University multi-block
           (SUmb) solver in the routine bcSubsonicOutflow.f90 by Edwin van
           der Weide, last modified 09-10-2007. ---*/

        entropy = pressure * pow(1.0 / density, gamma);
        riemann = vn + 2.0 * soundSpeed / gammaMinusOne;

        /*--- Compute the new fictious state at the outlet ---*/
        density = pow(pExit / entropy, 1.0 / gamma);
        pressure = pExit;
        soundSpeed = sqrt(gamma * pExit / density);
        vnExit = riemann - 2.0 * soundSpeed / gammaMinusOne;
        velocity2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = velocity[iDim] + (vnExit - vn) * unitNormal[iDim];
          velocity2 += velocity[iDim] * velocity[iDim];
        }
        energy = pExit / (density * gammaMinusOne) + 0.5 * velocity2;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Conservative variables, using the derived quantities ---*/
        vOutlet[0] = pressure / (gasConstant * density);
        for (iDim = 0; iDim < nDim; iDim++) vOutlet[iDim + 1] = velocity[iDim];
        vOutlet[nDim + 1] = pressure;
        vOutlet[nDim + 2] = density;
        vOutlet[nDim + 3] = energy + pressure / density;
      }

      /*--- Set various quantities in the solver class ---*/
      convNumerics->SetPrimitive(vDomain, vOutlet);

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Add Residuals and Jacobians ---*/

      linSysRes.AddBlock(iPoint, valResidual);
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      //      /*--- Viscous contribution, commented out because serious convergence problems  ---*/
      //
      //      if (viscous) {
      //
      //        /*--- Set laminar and eddy viscosity at the infinity ---*/
      //
      //        vOutlet[nDim+5] = nodes->GetLaminarViscosity(iPoint);
      //        vOutlet[nDim+6] = nodes->GetEddyViscosity(iPoint);
      //
      //        /*--- Set the normal vector and the coordinates ---*/
      //
      //        viscNumerics->SetNormal(normal);
      //        su2double Coord_Reflected[MAXNDIM];
      //        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
      //                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //
      //        /*--- Primitive variables, and gradient ---*/
      //
      //        viscNumerics->SetPrimitive(vDomain, vOutlet);
      //        viscNumerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
      //        nodes->GetGradient_Primitive(iPoint));
      //
      //        /*--- Turbulent kinetic energy ---*/
      //
      //        if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
      //          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
      //                                              solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));
      //
      //        /*--- Compute and update valResidual ---*/
      //
      //        auto valResidual = viscNumerics->ComputeResidual(config);
      //        LinSysRes.SubtractBlock(iPoint, valResidual);
      //
      //        /*--- Jacobian contribution for implicit integration ---*/
      //
      //        if (implicit)
      //         Jacobian.SubtractBlock2Diag(iPoint, valResidual.acobian_i);
      //
      //      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Free locally allocated memory ---*/
  delete[] normal;
}

void CEulerSolver::BCSupersonicInlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                     unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);

  const su2double gasConstant = config->GetGasConstantND();
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const auto markerTag = config->GetMarkerAllTagBound(marker);
  const bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);

  /*--- Supersonic inlet flow: there are no outgoing characteristics,
   so all flow variables can be imposed at the inlet. ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Retrieve the inlet profile, note that total conditions are reused as static. ---*/

    const su2double temperature = inletTtotal[marker][iVertex] / config->GetTemperatureRef();
    const su2double pressure = inletPtotal[marker][iVertex] / config->GetPressureRef();
    su2double velocity[MAXNDIM] = {0.0};
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      velocity[iDim] = inletFlowDir[marker][iVertex][iDim] / config->GetVelocityRef();
    }

    /*--- Density at the inlet from the gas law. ---*/

    const su2double density = pressure / (gasConstant * temperature);

    /*--- Compute the energy from the specified state. ---*/

    const su2double velocity2 = GeometryToolbox::SquaredNorm(int(MAXNDIM), velocity);
    su2double energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
    if (tkeNeeded) {
      const su2double* turbProperties = config->GetInletTurbVal(markerTag);
      const su2double intensity = turbProperties[0];
      const su2double tke = 3.0 / 2.0 * (velocity2 * pow(intensity, 2));
      energy += tke;
    }

    /*--- Primitive variables, using the derived quantities. ---*/

    auto* vInlet = GetCharacPrimVar(marker, iVertex);
    vInlet[primIdx.Temperature()] = temperature;
    vInlet[primIdx.Pressure()] = pressure;
    vInlet[primIdx.Density()] = density;
    vInlet[primIdx.Enthalpy()] = energy + pressure / density;
    for (unsigned short iDim = 0; iDim < nDim; iDim++) vInlet[iDim + primIdx.Velocity()] = velocity[iDim];

    /*--- Current solution at this boundary node. ---*/

    const auto* vDomain = nodes->GetPrimitive(iPoint);

    /*--- Normal vector for this vertex (negate for outward convention). ---*/

    su2double normal[MAXNDIM] = {0.0};
    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (unsigned short iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

    /*--- Set various quantities in the solver class. ---*/

    convNumerics->SetNormal(normal);
    convNumerics->SetPrimitive(vDomain, vInlet);

    if (dynamicGrid) convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

    /*--- Compute the residual using an upwind scheme. ---*/

    auto valResidual = convNumerics->ComputeResidual(config);

    linSysRes.AddBlock(iPoint, valResidual);

    /*--- Jacobian contribution for implicit integration. ---*/

    if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

    /*--- Viscous contribution, omited to improve convergence. ---*/
  }
  END_SU2_OMP_FOR
}

void CEulerSolver::BCSupersonicOutlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                      unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint;
  su2double *vOutlet, *vDomain;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool viscous = config->GetViscous();
  string markerTag = config->GetMarkerAllTagBound(marker);

  auto* normal = new su2double[nDim];

  /*--- Supersonic outlet flow: there are no ingoing characteristics,
   so all flow variables can should be interpolated from the domain. ---*/

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Current solution at this boundary node ---*/

      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Allocate the value at the outlet ---*/

      vOutlet = GetCharacPrimVar(marker, iVertex);

      /*--- Primitive variables, using the derived quantities ---*/

      vOutlet[0] = vDomain[0];
      for (iDim = 0; iDim < nDim; iDim++) vOutlet[iDim + 1] = vDomain[iDim + 1];
      vOutlet[nDim + 1] = vDomain[nDim + 1];
      vOutlet[nDim + 2] = vDomain[nDim + 2];
      vOutlet[nDim + 3] = vDomain[nDim + 3];

      /*--- Current solution at this boundary node ---*/

      vDomain = nodes->GetPrimitive(iPoint);

      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

      /*--- Set various quantities in the solver class ---*/

      convNumerics->SetNormal(normal);
      convNumerics->SetPrimitive(vDomain, vOutlet);

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      /*--- Viscous contribution, commented out because serious convergence problems ---*/

      if (viscous) {
        /*--- Set laminar and eddy viscosity at the infinity ---*/

        vOutlet[nDim + 5] = nodes->GetLaminarViscosity(iPoint);
        vOutlet[nDim + 6] = nodes->GetEddyViscosity(iPoint);

        /*--- Set the normal vector and the coordinates ---*/

        viscNumerics->SetNormal(normal);
        su2double coordReflected[MAXNDIM];
        unsigned long pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

        /*--- Primitive variables, and gradient ---*/

        viscNumerics->SetPrimitive(vDomain, vDomain);
        viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

        /*--- Turbulent kinetic energy ---*/

        if (config->GetKindTurbModel() == TurbModel::SST)
          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                             solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

        /*--- Compute and update valResidual ---*/

        auto valResidual = viscNumerics->ComputeResidual(config);
        linSysRes.SubtractBlock(iPoint, valResidual);

        /*--- Jacobian contribution for implicit integration ---*/

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Free locally allocated memory ---*/

  delete[] normal;
}

void CEulerSolver::BCEngineInflow(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint;
  su2double pressure, valInflowPressure = 0.0, velocity[3], velocity2, entropy, targetInflowMassFlow = 0.0,
                      targetInflowMach = 0.0, density, energy, riemann, area, unitNormal[3], vn, soundSpeed, vnExit,
                      inflowPressureInc, inflowPressureOld, inflowMachOld, inflowMassFlowOld;
  su2double *vInflow, *vDomain;

  su2double dampingFactor = config->GetDampEngineInflow();
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  unsigned short kindEngineInflow = config->GetKindEngineInflow();
  su2double gasConstant = config->GetGasConstantND();
  string markerTag = config->GetMarkerAllTagBound(marker);
  bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);
  su2double baselinePress = 0.75 * config->GetPressureFreeStreamND();
  bool engineHalfModel = config->GetEngineHalfModel();

  auto* normal = new su2double[nDim];

  if (kindEngineInflow == FAN_FACE_MACH) {
    /*--- Retrieve the specified target fan face mach at the nacelle. ---*/

    targetInflowMach = config->GetEngineInflowTarget(markerTag);

    /*--- Retrieve the old fan face pressure and mach number in the nacelle (this has been computed in a preprocessing).
     * ---*/

    inflowPressureOld =
        config->GetInflowPressure(markerTag);  // Note that has been computed by the code (non-dimensional).
    inflowMachOld = config->GetInflowMach(markerTag);

    /*--- Compute the pressure increment (note that increasing pressure decreases flow speed) ---*/

    inflowPressureInc = -(1.0 - (inflowMachOld / targetInflowMach)) * baselinePress;

    /*--- Estimate the new fan face pressure ---*/

    valInflowPressure =
        (1.0 - dampingFactor) * inflowPressureOld + dampingFactor * (inflowPressureOld + inflowPressureInc);
  }

  if (kindEngineInflow == FAN_FACE_MDOT) {
    /*--- Retrieve the specified target mass flow (non-dimensional) at the nacelle. ---*/

    targetInflowMassFlow =
        config->GetEngineInflowTarget(markerTag) / (config->GetDensityRef() * config->GetVelocityRef());

    if (config->GetExhaustToInletEngine()) {
      su2double outletMF = 0.0;
      unsigned short nMarkerGlobal = config->GetnMarkerCfgFile();
      for (unsigned short iMarkerGlobal = 0; iMarkerGlobal < nMarkerGlobal; iMarkerGlobal++) {
        if (config->GetMarkerCfgFileKindBC(config->GetMarkerCfgFileTagBound(iMarkerGlobal)) == ENGINE_EXHAUST) {
          outletMF = outletMF + config->GetExhaustMassFlow(config->GetMarkerCfgFileTagBound(iMarkerGlobal));
        }
      }
      targetInflowMassFlow = outletMF;
    }

    if (config->GetSystemMeasurements() == US) targetInflowMassFlow /= 32.174;

    if (engineHalfModel) targetInflowMassFlow /= 2.0;

    /*--- Retrieve the old fan face pressure and mach number in the nacelle (this has been computed in a preprocessing).
     * ---*/

    inflowPressureOld =
        config->GetInflowPressure(markerTag);  // Note that has been computed by the code (non-dimensional).
    inflowMassFlowOld = config->GetInflowMassFlow(markerTag);  // same here... it is a non dimensional value

    /*--- Compute the pressure increment (note that increasing pressure decreases flow speed) ---*/

    inflowPressureInc = -(1.0 - (inflowMassFlowOld / targetInflowMassFlow)) * baselinePress;

    /*--- Estimate the new fan face pressure ---*/

    valInflowPressure =
        (1.0 - dampingFactor) * inflowPressureOld + dampingFactor * (inflowPressureOld + inflowPressureInc);
  }

  /*--- No iterative scheme if we provide the static pressure ---*/

  if (kindEngineInflow == FAN_FACE_PRESSURE) {
    /*--- Retrieve the specified pressure (non-dimensional) at the nacelle. ---*/

    valInflowPressure = config->GetEngineInflowTarget(markerTag) / config->GetPressureRef();
  }

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Allocate the value at the outlet ---*/

    vInflow = GetCharacPrimVar(marker, iVertex);

    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Current solution at this boundary node ---*/

      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Subsonic nacelle inflow: there is one incoming characteristic,
       therefore one variable can be specified (back pressure) and is used
       to update the conservative variables.

       Compute the entropy and the acoustic variable. These
       riemann invariants, as well as the tangential velocity components,
       are extrapolated. ---*/

      density = vDomain[nDim + 2];
      velocity2 = 0.0;
      vn = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity[iDim] = vDomain[iDim + 1];
        velocity2 += velocity[iDim] * velocity[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
      }
      pressure = vDomain[nDim + 1];
      soundSpeed = sqrt(gamma * pressure / density);
      entropy = pressure * pow(1.0 / density, gamma);
      riemann = vn + 2.0 * soundSpeed / gammaMinusOne;

      /*--- Compute the new fictious state at the outlet ---*/

      density = pow(valInflowPressure / entropy, 1.0 / gamma);
      pressure = valInflowPressure;
      soundSpeed = sqrt(gamma * valInflowPressure / density);
      vnExit = riemann - 2.0 * soundSpeed / gammaMinusOne;
      velocity2 = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity[iDim] = velocity[iDim] + (vnExit - vn) * unitNormal[iDim];
        velocity2 += velocity[iDim] * velocity[iDim];
      }

      energy = valInflowPressure / (density * gammaMinusOne) + 0.5 * velocity2;
      if (tkeNeeded) energy += GetTkeInf();

      /*--- Conservative variables, using the derived quantities ---*/

      vInflow[0] = pressure / (gasConstant * density);
      for (iDim = 0; iDim < nDim; iDim++) vInflow[iDim + 1] = velocity[iDim];
      vInflow[nDim + 1] = pressure;
      vInflow[nDim + 2] = density;
      vInflow[nDim + 3] = energy + pressure / density;
      vInflow[nDim + 4] = soundSpeed;

      /*--- Set various quantities in the solver class ---*/

      convNumerics->SetNormal(normal);
      convNumerics->SetPrimitive(vDomain, vInflow);

      /*--- Set grid movement ---*/

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      //      /*--- Viscous contribution, commented out because serious convergence problems ---*/
      //
      //      if (viscous) {
      //
      //        /*--- Set laminar and eddy viscosity at the infinity ---*/
      //
      //        vInflow[nDim+5] = nodes->GetLaminarViscosity(iPoint);
      //        vInflow[nDim+6] = nodes->GetEddyViscosity(iPoint);
      //
      //        /*--- Set the normal vector and the coordinates ---*/
      //
      //        viscNumerics->SetNormal(normal);
      //        su2double Coord_Reflected[MAXNDIM];
      //        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
      //                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //
      //        /*--- Primitive variables, and gradient ---*/
      //
      //        viscNumerics->SetPrimitive(vDomain, vInflow);
      //        viscNumerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
      //        nodes->GetGradient_Primitive(iPoint));
      //
      //        /*--- Turbulent kinetic energy ---*/
      //
      //        if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
      //          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
      //                                              solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));
      //
      //        /*--- Compute and update valResidual ---*/
      //
      //        auto valResidual = viscNumerics->ComputeResidual(config);
      //        LinSysRes.SubtractBlock(iPoint, valResidual);
      //
      //        /*--- Jacobian contribution for implicit integration ---*/
      //
      //        if (implicit)
      //          Jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobian_i);
      //
      //      }
    }
  }
  END_SU2_OMP_FOR

  delete[] normal;
}

void CEulerSolver::BCEngineExhaust(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint;
  su2double valExhaustPressure, valExhaustTemperature, velocity[3], velocity2, hExhaust, temperature, riemann, area,
      unitNormal[3], pressure, density, energy, mach2, soundSpeed2, soundSpeedExhaust2, velMag, alpha, aa, bb, cc, dd,
      flowDir[3];
  su2double *vExhaust, *vDomain, targetExhaustPressure, exhaustPressureOld, exhaustPressureInc;

  su2double gasConstant = config->GetGasConstantND();
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  string markerTag = config->GetMarkerAllTagBound(marker);
  bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);
  su2double dampingFactor = config->GetDampEngineExhaust();
  su2double baselinePress = 0.75 * config->GetPressureFreeStreamND();

  auto* normal = new su2double[nDim];

  /*--- Retrieve the specified exhaust pressure in the engine (non-dimensional). ---*/

  targetExhaustPressure = config->GetExhaustPressureTarget(markerTag) / config->GetPressureRef();

  /*--- Retrieve the old exhaust pressure in the engine exhaust (this has been computed in a preprocessing). ---*/

  exhaustPressureOld = config->GetExhaustPressure(markerTag);

  /*--- Compute the pressure increment ---*/

  exhaustPressureInc = (1.0 - (exhaustPressureOld / targetExhaustPressure)) * baselinePress;

  /*--- Estimate the new exhaust pressure ---*/

  valExhaustPressure =
      (1.0 - dampingFactor) * exhaustPressureOld + dampingFactor * (exhaustPressureOld + exhaustPressureInc);

  /*--- The temperature is given (no iteration is required) ---*/

  valExhaustTemperature = config->GetExhaustTemperatureTarget(markerTag);
  valExhaustTemperature /= config->GetTemperatureRef();

  /*--- The pressure is given (no iteration is required) ---*/

  valExhaustPressure = config->GetExhaustPressureTarget(markerTag);
  valExhaustPressure /= config->GetPressureRef();

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Allocate the value at the exhaust ---*/

    vExhaust = GetCharacPrimVar(marker, iVertex);

    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Current solution at this boundary node ---*/

      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Subsonic inflow: there is one outgoing characteristic (u-c),
       therefore we can specify all but one state variable at the inlet.
       The outgoing riemann invariant provides the final piece of info. ---*/

      /*--- Store primitives and set some variables for clarity. ---*/

      density = vDomain[nDim + 2];
      velocity2 = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity[iDim] = vDomain[iDim + 1];
        velocity2 += velocity[iDim] * velocity[iDim];
      }
      energy = vDomain[nDim + 3] - vDomain[nDim + 1] / vDomain[nDim + 2];
      pressure = vDomain[nDim + 1];
      hExhaust = (gamma * gasConstant / gammaMinusOne) * valExhaustTemperature;
      soundSpeed2 = gamma * pressure / density;

      /*--- Compute the acoustic riemann invariant that is extrapolated
       from the domain interior. ---*/

      riemann = 2.0 * sqrt(soundSpeed2) / gammaMinusOne;
      for (iDim = 0; iDim < nDim; iDim++) riemann += velocity[iDim] * unitNormal[iDim];

      /*--- Total speed of sound ---*/

      soundSpeedExhaust2 = gammaMinusOne * (hExhaust - (energy + pressure / density) + 0.5 * velocity2) + soundSpeed2;

      /*--- The flow direction is defined by the surface normal ---*/

      for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = -unitNormal[iDim];

      /*--- Dot product of normal and flow direction. This should
       be negative due to outward facing boundary normal convention. ---*/

      alpha = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) alpha += unitNormal[iDim] * flowDir[iDim];

      /*--- Coefficients in the quadratic equation for the velocity ---*/

      aa = 1.0 + 0.5 * gammaMinusOne * alpha * alpha;
      bb = -1.0 * gammaMinusOne * alpha * riemann;
      cc = 0.5 * gammaMinusOne * riemann * riemann - 2.0 * soundSpeedExhaust2 / gammaMinusOne;

      /*--- Solve quadratic equation for velocity magnitude. Value must
       be positive, so the choice of root is clear. ---*/

      dd = bb * bb - 4.0 * aa * cc;
      dd = sqrt(max(0.0, dd));
      velMag = (-bb + dd) / (2.0 * aa);

      if (velMag >= 0.0) {
        velocity2 = velMag * velMag;

        /*--- Compute speed of sound from total speed of sound eqn. ---*/

        soundSpeed2 = soundSpeedExhaust2 - 0.5 * gammaMinusOne * velocity2;
        mach2 = velocity2 / soundSpeed2;
        velocity2 = mach2 * soundSpeed2;
        velMag = sqrt(velocity2);
        soundSpeed2 = soundSpeedExhaust2 - 0.5 * gammaMinusOne * velocity2;

        /*--- Compute new velocity vector at the inlet ---*/

        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = velMag * flowDir[iDim];

        /*--- Static temperature from the speed of sound relation ---*/

        temperature = soundSpeed2 / (gamma * gasConstant);

        /*--- Static pressure using isentropic relation at a point ---*/

        pressure = valExhaustPressure * pow((temperature / valExhaustTemperature), gamma / gammaMinusOne);

        /*--- density at the exhaust from the gas law ---*/

        density = pressure / (gasConstant * temperature);

        /*--- Using pressure, density, & velocity, compute the energy ---*/

        energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Primitive variables, using the derived quantities ---*/

        vExhaust[0] = temperature;
        for (iDim = 0; iDim < nDim; iDim++) vExhaust[iDim + 1] = velocity[iDim];
        vExhaust[nDim + 1] = pressure;
        vExhaust[nDim + 2] = density;
        vExhaust[nDim + 3] = energy + pressure / density;
        vExhaust[nDim + 4] = sqrt(soundSpeed2);

      }
      /*--- The flow goes in the wrong direction ---*/

      else {
        vExhaust[0] = vDomain[0];
        for (iDim = 0; iDim < nDim; iDim++) vExhaust[iDim + 1] = vDomain[iDim + 1];
        vExhaust[nDim + 1] = vDomain[nDim + 1];
        vExhaust[nDim + 2] = vDomain[nDim + 2];
        vExhaust[nDim + 3] = vDomain[nDim + 3];
        vExhaust[nDim + 4] = vDomain[nDim + 4];
      }

      /*--- Set various quantities in the solver class ---*/

      convNumerics->SetNormal(normal);
      convNumerics->SetPrimitive(vDomain, vExhaust);

      /*--- Set grid movement ---*/

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      //      /*--- Viscous contribution, commented out because serious convergence problems ---*/
      //
      //      if (viscous) {
      //
      //        /*--- Set laminar and eddy viscosity at the infinity ---*/
      //
      //        vExhaust[nDim+5] = nodes->GetLaminarViscosity(iPoint);
      //        vExhaust[nDim+6] = nodes->GetEddyViscosity(iPoint);
      //
      //        /*--- Set the normal vector and the coordinates ---*/
      //
      //        viscNumerics->SetNormal(normal);
      //        su2double Coord_Reflected[MAXNDIM];
      //        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
      //                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //
      //        /*--- Primitive variables, and gradient ---*/
      //
      //        viscNumerics->SetPrimitive(vDomain, vExhaust);
      //        viscNumerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
      //        nodes->GetGradient_Primitive(iPoint));
      //
      //        /*--- Turbulent kinetic energy ---*/
      //
      //        if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
      //          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
      //                                              solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));
      //
      //        /*--- Compute and update valResidual ---*/
      //
      //        auto valResidual = viscNumerics->ComputeResidual(config)
      //        LinSysRes.SubtractBlock(iPoint, valResidual);
      //
      //        /*--- Jacobian contribution for implicit integration ---*/
      //
      //        if (implicit)
      //          Jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobian_i);
      //
      //      }
    }
  }
  END_SU2_OMP_FOR

  delete[] normal;
}

void CEulerSolver::BCActDiskInlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short kindActDisk = config->GetKindActDisk();

  if (kindActDisk == VARIABLE_LOAD || kindActDisk == BLADE_ELEMENT) {
    BCActDiskVariableLoad(geometry, solverContainer, config, marker, true);
  } else {
    BCActDisk(geometry, solverContainer, config, marker, true);
  }
}

void CEulerSolver::BCActDiskOutlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short kindActDisk = config->GetKindActDisk();

  if (kindActDisk == VARIABLE_LOAD || kindActDisk == BLADE_ELEMENT) {
    BCActDiskVariableLoad(geometry, solverContainer, config, marker, false);
  } else {
    BCActDisk(geometry, solverContainer, config, marker, false);
  }
}

void CEulerSolver::BCActDisk(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker,
                             bool inletSurface) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint, globalIndexDonor, globalIndex;
  su2double pressure, velocity[3], targetPressJump, targetTempJump, velocity2, entropy, density, energy, riemann, vn,
      soundSpeed, vnInlet, machOutlet, area, unitNormal[3], *vOutlet, *vDomain, *vInlet, pTotal, tTotal, hTotal,
      temperature, mach2, soundSpeed2, soundSpeedTotal2, velMag, alpha, aa, bb, cc, dd;
  su2double factor, pStatic, tStatic, soSOutlet, rhoOutlet, rhoInlet;
  su2double velNormalInlet[3], velTangentInlet[3], velInlet[3];
  su2double velNormalOutlet[3], velTangentOutlet[3], velOutlet[3];
  su2double velNormalInlet2, velTangentInlet2, velInlet2;
  su2double velNormalOutlet2, velOutlet2;

  su2double valPressureOut, valDensityOut, soundSpeedOut, velocity2Out, machOut, valPressureIn, valDensityIn,
      soundSpeedIn, velocity2In, machIn, pressureAdj, temperatureAdj;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  su2double gasConstant = config->GetGasConstantND();
  bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);
  bool ratio = (config->GetActDiskJump() == RATIO);
  su2double secondaryFlow = config->GetSecondaryFlowActDisk();

  auto* normal = new su2double[nDim];
  auto* flowDir = new su2double[nDim];

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();
    globalIndex = geometry->nodes->GetGlobalIndex(iPoint);
    globalIndexDonor = GetDonorGlobalIndex(marker, iVertex);

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if ((geometry->nodes->GetDomain(iPoint)) && (globalIndex != globalIndexDonor)) {
      /*--- normal vector for this vertex (negative for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Current solution at this boundary node and jumps values ---*/

      vDomain = nodes->GetPrimitive(iPoint);
      targetPressJump = actDiskDeltaP[marker][iVertex];
      targetTempJump = actDiskDeltaT[marker][iVertex];

      if (inletSurface) {
        vInlet = nodes->GetPrimitive(iPoint);
        vOutlet = donorPrimVar[marker][iVertex];

        valPressureOut = vOutlet[nDim + 1];
        valDensityOut = vOutlet[nDim + 2];
        soundSpeedOut = sqrt(gamma * valPressureOut / valDensityOut);

        valPressureIn = vInlet[nDim + 1];
        valDensityIn = vInlet[nDim + 2];
        soundSpeedIn = sqrt(gamma * valPressureIn / valDensityIn);

        velocity2Out = 0.0;
        velocity2In = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity2Out += vOutlet[iDim + 1] * vOutlet[iDim + 1];
          velocity2In += vInlet[iDim + 1] * vInlet[iDim + 1];
        }

        pressureAdj = 1.0;
        temperatureAdj = 1.0;
        if ((velocity2Out > 0.0) && (velocity2In > 0.0)) {
          machOut = sqrt(velocity2Out) / soundSpeedOut;
          machIn = sqrt(velocity2In) / soundSpeedIn;

          pressureAdj = pow(1.0 + machOut * machOut * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0)) /
                        pow(1.0 + machIn * machIn * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0));
          temperatureAdj =
              (1.0 + machOut * machOut * 0.5 * (gamma - 1.0)) / (1.0 + machIn * machIn * 0.5 * (gamma - 1.0));
        }

        if (ratio) {
          pStatic = vOutlet[nDim + 1] / (targetPressJump / pressureAdj);
          tStatic = vOutlet[0] / (targetTempJump / temperatureAdj);
        } else {
          pStatic = vOutlet[nDim + 1] - targetPressJump;
          tStatic = vOutlet[0] - targetTempJump;
        }
      } else {
        vOutlet = nodes->GetPrimitive(iPoint);
        vInlet = donorPrimVar[marker][iVertex];

        valPressureOut = vOutlet[nDim + 1];
        valDensityOut = vOutlet[nDim + 2];
        soundSpeedOut = sqrt(gamma * valPressureOut / valDensityOut);

        valPressureIn = vInlet[nDim + 1];
        valDensityIn = vInlet[nDim + 2];
        soundSpeedIn = sqrt(gamma * valPressureIn / valDensityIn);

        velocity2Out = 0.0;
        velocity2In = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity2Out += vOutlet[iDim + 1] * vOutlet[iDim + 1];
          velocity2In += vInlet[iDim + 1] * vInlet[iDim + 1];
        }

        pressureAdj = 1.0;
        temperatureAdj = 1.0;
        if ((velocity2Out > 0.0) && (velocity2In > 0.0)) {
          machOut = sqrt(velocity2Out) / soundSpeedOut;
          machIn = sqrt(velocity2In) / soundSpeedIn;

          pressureAdj = pow(1.0 + machOut * machOut * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0)) /
                        pow(1.0 + machIn * machIn * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0));
          temperatureAdj =
              (1.0 + machOut * machOut * 0.5 * (gamma - 1.0)) / (1.0 + machIn * machIn * 0.5 * (gamma - 1.0));
        }

        if (ratio) {
          pStatic = vInlet[nDim + 1] * (targetPressJump / pressureAdj);
          tStatic = vInlet[0] * (targetTempJump / temperatureAdj);
        } else {
          pStatic = vInlet[nDim + 1] + targetPressJump;
          tStatic = vInlet[0] + targetTempJump;
        }
      }

      /*--- Subsonic inlet ---*/

      if (inletSurface) {
        /*--- Build the fictitious intlet state based on characteristics.
         Retrieve the specified back pressure for this inlet ---*/

        density = vDomain[nDim + 2];
        velocity2 = 0.0;
        vn = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = vDomain[iDim + 1];
          velocity2 += velocity[iDim] * velocity[iDim];
          vn += velocity[iDim] * unitNormal[iDim];
        }
        pressure = vDomain[nDim + 1];
        soundSpeed = sqrt(gamma * pressure / density);

        entropy = pressure * pow(1.0 / density, gamma);
        riemann = vn + 2.0 * soundSpeed / gammaMinusOne;

        /*--- Compute the new fictious state at the outlet ---*/

        pressure = pStatic;
        density = pow(pressure / entropy, 1.0 / gamma);
        soundSpeed = sqrt(gamma * pressure / density);
        vnInlet = riemann - 2.0 * soundSpeed / gammaMinusOne;

        velocity2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = velocity[iDim] + (vnInlet - vn) * unitNormal[iDim];
          velocity2 += velocity[iDim] * velocity[iDim];
        }
        energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Conservative variables, using the derived quantities ---*/

        vInlet[0] = pressure / (gasConstant * density);
        for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + 1] = velocity[iDim];
        vInlet[nDim + 1] = pressure;
        vInlet[nDim + 2] = density;
        vInlet[nDim + 3] = energy + pressure / density;
        vInlet[nDim + 4] = soundSpeed;
        convNumerics->SetPrimitive(vDomain, vInlet);

      }

      /*--- Subsonic outlet ---*/

      else {
        GetFluidModel()->SetTDStatePT(pStatic, tStatic);
        soSOutlet = GetFluidModel()->GetSoundSpeed();
        rhoOutlet = GetFluidModel()->GetDensity();

        /*--- We use the velocity and the density from the flow inlet
         to evaluate flow direction and mass flow ---*/

        rhoInlet = vInlet[nDim + 2];
        for (iDim = 0; iDim < nDim; iDim++) velInlet[iDim] = vInlet[iDim + 1];

        velNormalInlet2 = 0.0;
        velInlet2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velNormalInlet[iDim] = -velInlet[iDim] * unitNormal[iDim];
          velNormalInlet2 += velNormalInlet[iDim] * velNormalInlet[iDim];
          velInlet2 += velInlet[iDim] * velInlet[iDim];
        }
        velInlet2 = sqrt(velInlet2);
        velNormalInlet2 = sqrt(velNormalInlet2);

        velTangentInlet2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velTangentInlet[iDim] = velInlet[iDim] - velNormalInlet[iDim];
          velTangentInlet2 += velTangentInlet[iDim] * velTangentInlet[iDim];
        }
        velTangentInlet2 = sqrt(velTangentInlet2);

        /*--- Mass flow conservation (normal direction) and
         no jump in the tangential velocity ---*/

        velNormalOutlet2 = (1.0 - secondaryFlow / 100.0) * (rhoInlet * velNormalInlet2) / rhoOutlet;

        velOutlet2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velNormalOutlet[iDim] = -velNormalOutlet2 * unitNormal[iDim];
          velTangentOutlet[iDim] = velTangentInlet[iDim];
          velOutlet[iDim] = velNormalOutlet[iDim] + velTangentOutlet[iDim];
          velOutlet2 += velOutlet[iDim] * velOutlet[iDim];
        }
        velOutlet2 = sqrt(velOutlet2);

        machOutlet = min(velOutlet2 / soSOutlet, 1.0);

        /*--- Reevaluate the Total pressure and Total temperature using the
         Fan Face Mach number and the static values from the jum condition ---*/

        factor = 1.0 + 0.5 * machOutlet * machOutlet * gammaMinusOne;
        pTotal = pStatic * pow(factor, gamma / gammaMinusOne);
        tTotal = tStatic * factor;

        /*--- Flow direction using the velocity direction at the outlet  ---*/

        if (velOutlet2 != 0.0) {
          for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = velOutlet[iDim] / velOutlet2;
        } else {
          for (iDim = 0; iDim < nDim; iDim++) flowDir[iDim] = 0.0;
        }

        /*--- Store primitives and set some variables for clarity. ---*/

        density = vDomain[nDim + 2];
        velocity2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = vDomain[iDim + 1];
          velocity2 += velocity[iDim] * velocity[iDim];
        }
        energy = vDomain[nDim + 3] - vDomain[nDim + 1] / vDomain[nDim + 2];
        pressure = vDomain[nDim + 1];
        hTotal = (gamma * gasConstant / gammaMinusOne) * tTotal;
        soundSpeed2 = gamma * pressure / density;

        /*--- Compute the acoustic riemann invariant that is extrapolated
         from the domain interior. ---*/

        riemann = 2.0 * sqrt(soundSpeed2) / gammaMinusOne;
        for (iDim = 0; iDim < nDim; iDim++) riemann += velocity[iDim] * unitNormal[iDim];

        /*--- Total speed of sound ---*/

        soundSpeedTotal2 = gammaMinusOne * (hTotal - (energy + pressure / density) + 0.5 * velocity2) + soundSpeed2;

        /*--- Dot product of normal and flow direction. This should
         be negative due to outward facing boundary normal convention. ---*/

        alpha = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) alpha += unitNormal[iDim] * flowDir[iDim];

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

        mach2 = min(1.0, velocity2 / soundSpeed2);
        velocity2 = mach2 * soundSpeed2;
        velMag = sqrt(velocity2);
        soundSpeed2 = soundSpeedTotal2 - 0.5 * gammaMinusOne * velocity2;

        /*--- Compute new velocity vector at the exit ---*/

        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = velMag * flowDir[iDim];

        /*--- Static temperature from the speed of sound relation ---*/

        temperature = soundSpeed2 / (gamma * gasConstant);

        /*--- Static pressure using isentropic relation at a point ---*/

        pressure = pTotal * pow((temperature / tTotal), gamma / gammaMinusOne);

        /*--- density at the inlet from the gas law ---*/

        density = pressure / (gasConstant * temperature);

        /*--- Using pressure, density, & velocity, compute the energy ---*/

        energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Primitive variables, using the derived quantities ---*/

        vOutlet[0] = temperature;
        for (iDim = 0; iDim < nDim; iDim++) vOutlet[iDim + 1] = velocity[iDim];
        vOutlet[nDim + 1] = pressure;
        vOutlet[nDim + 2] = density;
        vOutlet[nDim + 3] = energy + pressure / density;
        vOutlet[nDim + 4] = sqrt(soundSpeed2);
        convNumerics->SetPrimitive(vDomain, vOutlet);
      }

      /*--- Grid Movement ---*/

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Update valResidual value ---*/

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      //      /*--- Viscous contribution, commented out because serious convergence problems ---*/
      //
      //      if (viscous) {
      //
      //        /*--- Set laminar and eddy viscosity at the infinity ---*/
      //
      //        if (inletSurface) {
      //          vInlet[nDim+5] = nodes->GetLaminarViscosity(iPoint);
      //          vInlet[nDim+6] = nodes->GetEddyViscosity(iPoint);
      //        }
      //        else {
      //          vOutlet[nDim+5] = nodes->GetLaminarViscosity(iPoint);
      //          vOutlet[nDim+6] = nodes->GetEddyViscosity(iPoint);
      //        }
      //
      //        /*--- Set the normal vector and the coordinates ---*/
      //
      //        viscNumerics->SetNormal(normal);
      //        su2double Coord_Reflected[MAXNDIM];
      //        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
      //                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      //
      //        /*--- Primitive variables, and gradient ---*/
      //
      //        if (inletSurface) viscNumerics->SetPrimitive(vDomain, vInlet);
      //        else viscNumerics->SetPrimitive(vDomain, vOutlet);
      //
      //        viscNumerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
      //        nodes->GetGradient_Primitive(iPoint));
      //
      //        /*--- Turbulent kinetic energy ---*/
      //
      //        if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
      //          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
      //                                              solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));
      //
      //        /*--- Compute and update valResidual ---*/
      //
      //        auto valResidual = viscNumerics->ComputeResidual(config);
      //        LinSysRes.SubtractBlock(iPoint, valResidual);
      //
      //        /*--- Jacobian contribution for implicit integration ---*/
      //
      //        if (implicit) Jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobian_i);
      //
      //      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] flowDir;
}

void CEulerSolver::BCActDiskVariableLoad(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                         unsigned short marker, bool inletSurface) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);

  /*!
   * \function BC_ActDisk_VariableLoad
   * \brief Actuator disk model with variable load along disk radius.
   * \author: E. Saetta, L. Russo, R. Tognaccini (GitHub references EttoreSaetta, lorenzorusso07, rtogna).
   * Theoretical and Applied Aerodynamics Research Group (TAARG), University of Naples Federico II.
   * First release date : July 1st 2020
   * modified on:
   *
   * Force coefficients distribution given in an input file. Actuator disk data initialized in function
   * SetActDisk_BCThrust. entropy, acoustic riemann invariant R+ and  tangential velocity extrapolated  from upstream
   * flow; acoustic riemann invariant R- is extrapolated from downstream. Hovering condition simulation not available
   * yet: freestream velocity must be different than zero.
   */

  unsigned short iDim;
  unsigned long iVertex, iPoint, globalIndexDonor, globalIndex;
  su2double pressure, velocity[MAXNDIM], velocity2, entropy, density, energy, riemann, vn, soundSpeed, vnInlet, area,
      unitNormal[MAXNDIM] = {0.0}, *vOutlet, *vDomain, *vInlet;

  su2double valPressureOut, valDensityOut, valPressureIn, valDensityIn;

  su2double propAxis[MAXNDIM];
  su2double fa, fx, fy, fz;
  su2double uIn, vIn, wIn, uOut, vOut, wOut, uJ, vJ, wJ;
  su2double temperatureOut, hIn, hOut;
  su2double fq, qOut, densityDisk;
  su2double soSextr, vnextr[MAXNDIM], vnextr2, riemannExtr, qdMnorm[MAXNDIM], qdMnorm2, appo2, soSOut;
  su2double normal[MAXNDIM];

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const auto gasConstant = config->GetGasConstantND();
  const bool tkeNeeded = (config->GetKindTurbModel() == TurbModel::SST);

  unsigned short kindActDisk = config->GetKindActDisk();

  /*--- Get the actuator disk center and axis coordinates for the current marker. ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    propAxis[iDim] = actDiskAxis(marker, iDim);
  }

  /*--- Loop over all the vertices on this boundary marker. ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();
    globalIndex = geometry->nodes->GetGlobalIndex(iPoint);
    globalIndexDonor = GetDonorGlobalIndex(marker, iVertex);

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if ((geometry->nodes->GetDomain(iPoint)) && (globalIndex != globalIndexDonor)) {
      /*--- normal vector for this vertex (negative for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Current solution at this boundary node. ---*/

      vDomain = nodes->GetPrimitive(iPoint);

      /*--- Get the values of fa (axial force per unit area), fx, fy and fz (x, y and z components of the tangential and
            radial forces per unit area resultant). ---*/
      if (kindActDisk == BLADE_ELEMENT) {
        fa = actDiskFaBEM[marker][iVertex];
        fx = actDiskFxBEM[marker][iVertex];
        fy = actDiskFyBEM[marker][iVertex];
        fz = actDiskFzBEM[marker][iVertex];
      } else { /*--- default (kindActDisk == VARIABLE_LOAD) ---*/
        fa = actDiskFa[marker][iVertex];
        fx = actDiskFx[marker][iVertex];
        fy = actDiskFy[marker][iVertex];
        fz = actDiskFz[marker][iVertex];
      }

      /*--- Get the primitive variables and the extrapolated variables. ---*/
      if (inletSurface) {
        vInlet = nodes->GetPrimitive(iPoint);
        vOutlet = donorPrimVar[marker][iVertex];
      } else {
        vOutlet = nodes->GetPrimitive(iPoint);
        vInlet = donorPrimVar[marker][iVertex];
      }

      /*--- u, v and w are the three momentum components. ---*/
      valPressureOut = vOutlet[nDim + 1];
      valDensityOut = vOutlet[nDim + 2];
      uOut = vOutlet[1] * vOutlet[nDim + 2];
      vOut = vOutlet[2] * vOutlet[nDim + 2];
      wOut = vOutlet[3] * vOutlet[nDim + 2];

      valPressureIn = vInlet[nDim + 1];
      valDensityIn = vInlet[nDim + 2];
      uIn = vInlet[1] * valDensityIn;
      vIn = vInlet[2] * valDensityIn;
      wIn = vInlet[3] * valDensityIn;
      hIn = vInlet[nDim + 3] * valDensityIn;

      /*--- density on the disk is computed as an everage value between the inlet and outlet values. ---*/
      densityDisk = 0.5 * (valDensityIn + valDensityOut);

      /*--- Computation of the normal momentum flowing through the disk. ---*/
      qOut = 0.5 * ((uIn + uOut) * propAxis[0] + (vIn + vOut) * propAxis[1] + (wIn + wOut) * propAxis[2]);

      fq = qOut / densityDisk;

      /*--- Computation of the momentum jumps due to the tnagential and radial forces per unit area. ---*/
      if (fq < EPS) {
        uJ = 0.0;
        vJ = 0.0;
        wJ = 0.0;
      } else {
        uJ = fx / fq;
        vJ = fy / fq;
        wJ = fz / fq;
      }

      if (inletSurface) {
        /*--- Build the fictitious intlet state based on characteristics.
              Retrieve the specified back pressure for this inlet ---*/

        density = vDomain[nDim + 2];
        velocity2 = 0.0;
        vn = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = vDomain[iDim + 1];
          velocity2 += velocity[iDim] * velocity[iDim];
          vn += velocity[iDim] * unitNormal[iDim];
        }
        pressure = vDomain[nDim + 1];
        soundSpeed = sqrt(gamma * pressure / density);

        entropy = pressure * pow(1.0 / density, gamma);
        riemann = vn + 2.0 * soundSpeed / gammaMinusOne;

        /*--- Compute the new fictious state at the outlet ---*/

        pressure = valPressureOut - fa;
        density = pow(pressure / entropy, 1.0 / gamma);
        soundSpeed = sqrt(gamma * pressure / density);
        vnInlet = riemann - 2.0 * soundSpeed / gammaMinusOne;

        velocity2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = velocity[iDim] + (vnInlet - vn) * unitNormal[iDim];
          velocity2 += velocity[iDim] * velocity[iDim];
        }
        energy = pressure / (density * gammaMinusOne) + 0.5 * velocity2;
        if (tkeNeeded) energy += GetTkeInf();

        /*--- Conservative variables, using the derived quantities ---*/

        vInlet[0] = pressure / (gasConstant * density);
        for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + 1] = velocity[iDim];
        vInlet[nDim + 1] = pressure;
        vInlet[nDim + 2] = density;
        vInlet[nDim + 3] = energy + pressure / density;
        vInlet[nDim + 4] = soundSpeed;
        convNumerics->SetPrimitive(vDomain, vInlet);
      } else {
        /*--- Acoustic riemann invariant extrapolation form the interior domain. ---*/
        soSextr = vDomain[nDim + 4];

        vnextr2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          vnextr[iDim] = vDomain[iDim + 1] * propAxis[iDim];
          vnextr2 += vnextr[iDim] * vnextr[iDim];
        }
        vnextr2 = sqrt(max(0.0, vnextr2));
        riemannExtr = vnextr2 - ((2 * soSextr) / (gammaMinusOne));

        /*--- Assigning the momentum in tangential direction jump and the pressure jump. ---*/
        velocity[0] = uIn + uJ;
        velocity[1] = vIn + vJ;
        velocity[2] = wIn + wJ;
        valPressureOut = valPressureIn + fa;

        /*--- Computation of the momentum normal to the disk plane. ---*/
        qdMnorm[0] = uIn * propAxis[0];
        qdMnorm[1] = vIn * propAxis[1];
        qdMnorm[2] = wIn * propAxis[2];

        qdMnorm2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) qdMnorm2 += qdMnorm[iDim] * qdMnorm[iDim];

        /*--- Resolving the second grade equation for the density. ---*/
        appo2 = -((2 * sqrt(qdMnorm2) * riemannExtr) + ((4 * gamma * valPressureOut) / (pow(gammaMinusOne, 2))));
        valDensityOut =
            (-appo2 + sqrt(max(0.0, pow(appo2, 2) - 4 * qdMnorm2 * pow(riemannExtr, 2)))) / (2 * pow(riemannExtr, 2));

        velocity2 = 0;
        for (iDim = 0; iDim < nDim; iDim++) velocity2 += (velocity[iDim] * velocity[iDim]);

        /*--- Computation of the enthalpy, total energy, temperature and speed of sound. ---*/
        hOut = hIn / valDensityIn + fa / valDensityOut;
        energy = hOut - valPressureOut / valDensityOut;
        if (tkeNeeded) energy += GetTkeInf();
        temperatureOut = (energy - 0.5 * velocity2 / (pow(valDensityOut, 2))) * (gammaMinusOne / gasConstant);

        soSOut = sqrt(gamma * gasConstant * temperatureOut);

        /*--- Set the primitive variables. ---*/
        vOutlet[0] = temperatureOut;
        for (iDim = 0; iDim < nDim; iDim++) vOutlet[iDim + 1] = velocity[iDim] / valDensityOut;
        vOutlet[nDim + 1] = valPressureOut;
        vOutlet[nDim + 2] = valDensityOut;
        vOutlet[nDim + 3] = hOut;
        vOutlet[nDim + 4] = soSOut;
        convNumerics->SetPrimitive(vDomain, vOutlet);
      }

      /*--- Grid Movement (NOT TESTED!)---*/

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Update valResidual value ---*/

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }
  }
  END_SU2_OMP_FOR
}

void CEulerSolver::PrintVerificationError(const CConfig* config) const {
  SU2_ZONE_SCOPED

  if ((rank != MASTER_NODE) || (mgLevel != MESH_0)) return;

  if (config && !config->GetDiscreteAdjoint()) {
    cout.precision(5);
    cout.setf(ios::scientific, ios::floatfield);

    cout << endl << "------------------------ Global Error Analysis --------------------------" << endl;

    cout << setw(20) << "RMS Error  [Rho]: " << setw(12) << verificationSolution->GetErrorRMS(0) << "     | ";
    cout << setw(20) << "Max Error  [Rho]: " << setw(12) << verificationSolution->GetErrorMax(0);
    cout << endl;

    cout << setw(20) << "RMS Error [RhoU]: " << setw(12) << verificationSolution->GetErrorRMS(1) << "     | ";
    cout << setw(20) << "Max Error [RhoU]: " << setw(12) << verificationSolution->GetErrorMax(1);
    cout << endl;

    cout << setw(20) << "RMS Error [RhoV]: " << setw(12) << verificationSolution->GetErrorRMS(2) << "     | ";
    cout << setw(20) << "Max Error [RhoV]: " << setw(12) << verificationSolution->GetErrorMax(2);
    cout << endl;

    if (nDim == 3) {
      cout << setw(20) << "RMS Error [RhoW]: " << setw(12) << verificationSolution->GetErrorRMS(3) << "     | ";
      cout << setw(20) << "Max Error [RhoW]: " << setw(12) << verificationSolution->GetErrorMax(3);
      cout << endl;
    }

    cout << setw(20) << "RMS Error [RhoE]: " << setw(12) << verificationSolution->GetErrorRMS(nDim + 1) << "     | ";
    cout << setw(20) << "Max Error [RhoE]: " << setw(12) << verificationSolution->GetErrorMax(nDim + 1);
    cout << endl;

    cout << "-------------------------------------------------------------------------" << endl << endl;
    cout.unsetf(ios_base::floatfield);
  }
}

void CEulerSolver::SetFreeStreamSolution(const CConfig* config) {
  SU2_ZONE_SCOPED
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPoint; iPoint++) {
    nodes->SetSolution(iPoint, 0, densityInf);
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      nodes->SetSolution(iPoint, iDim + 1, densityInf * velocityInf[iDim]);
    }
    nodes->SetSolution(iPoint, nVar - 1, densityInf * energyInf);
  }
  END_SU2_OMP_FOR
}

void CEulerSolver::SetFreeStreamTurboSolution(CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double alpha = config->GetAoA() * PI_NUMBER / 180.0;
  const auto mach = config->GetMach();

  su2double turboVelocity[MAXNDIM] = {0}, cartVelocity[MAXNDIM] = {0};

  auto turboNormal = config->GetFreeStreamTurboNormal();

  GetFluidModel()->SetTDStatePrho(pressureInf, densityInf);
  const auto soundSpeed = GetFluidModel()->GetSoundSpeed();

  /*--- Compute the Free Stream velocity, using the mach number ---*/
  turboVelocity[0] = cos(alpha) * mach * soundSpeed;
  turboVelocity[1] = sin(alpha) * mach * soundSpeed;

  const auto iZone = config->GetiZone();
  ComputeBackVelocity(turboVelocity, turboNormal, cartVelocity, INFLOW, config->GetKindTurboMachinery(iZone));

  for (auto iPoint = 0u; iPoint < nPoint; iPoint++) {
    nodes->SetSolution(iPoint, 0, densityInf);
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      nodes->SetSolution(iPoint, iDim + 1, densityInf * cartVelocity[iDim]);
    }
    nodes->SetSolution(iPoint, nVar - 1, densityInf * energyInf);

    nodes->SetPrimVar(iPoint, GetFluidModel());
    nodes->SetSecondaryVar(iPoint, GetFluidModel());
  }
}

void CEulerSolver::PreprocessAverage(CSolver** solver, CGeometry* geometry, CConfig* config,
                                     unsigned short markerFlag) {
  SU2_ZONE_SCOPED

  const auto nSpanWiseSections = config->GetnSpanWiseSections();
  const auto iZone = config->GetiZone();
  const bool spalartAllmaras = (config->GetKindTurbModel() == TurbModel::SA);
  const bool menterSst = (config->GetKindTurbModel() == TurbModel::SST);

  for (auto iSpan = 0u; iSpan < nSpanWiseSections; iSpan++) {
    su2double totalAreaVelocity[MAXNDIM] = {0.0}, totalAreaPressure{0}, totalAreaDensity{0}, totalAreaNu{0},
              totalAreaKine{0}, totalAreaOmega{0};
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (auto iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            /*--- Retrieve Old Solution ---*/

            /*--- Loop over the vertices to sum all the quantities pithc-wise ---*/
            for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(iMarker, iSpan); iVertex++) {
              auto iPoint = geometry->turbovertex[iMarker][iSpan][iVertex]->GetNode();
              if (geometry->nodes->GetDomain(iPoint)) {
                /*--- Compute the integral fluxes for the boundaries ---*/

                auto pressure = nodes->GetPressure(iPoint);
                auto density = nodes->GetDensity(iPoint);

                /*--- This is in Euler, however we also need to average the turbulent variables so we do it here too
                 * ---*/
                su2double kine{0}, omega{0}, nu{0};
                if (menterSst) {
                  kine = solver[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0);
                  omega = solver[TURB_SOL]->GetNodes()->GetSolution(iPoint, 1);
                }
                if (spalartAllmaras) {
                  nu = solver[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0);
                }

                su2double unitNormal[MAXNDIM] = {0}, turboNormal[MAXNDIM] = {0}, turboVelocity[MAXNDIM], area;
                /*--- Normal vector for this vertex (negate for outward convention) ---*/
                geometry->turbovertex[iMarker][iSpan][iVertex]->GetNormal(unitNormal);
                geometry->turbovertex[iMarker][iSpan][iVertex]->GetTurboNormal(turboNormal);
                area = geometry->turbovertex[iMarker][iSpan][iVertex]->GetArea();

                su2double velocity[MAXNDIM] = {0};
                for (auto iDim = 0u; iDim < nDim; iDim++) velocity[iDim] = nodes->GetVelocity(iPoint, iDim);

                ComputeTurboVelocity(velocity, turboNormal, turboVelocity, markerFlag,
                                     config->GetKindTurboMachinery(iZone));

                /*--- Compute different integral quantities for the boundary of interest ---*/

                totalAreaPressure += area * pressure;
                totalAreaDensity += area * density;
                for (auto iDim = 0u; iDim < nDim; iDim++) totalAreaVelocity[iDim] += area * velocity[iDim];
                totalAreaNu += area * nu;
                totalAreaKine += area * kine;
                totalAreaOmega += area * omega;
              }
            }
          }
        }
      }  // iMarkerTP
    }    // iMarker

#ifdef HAVE_MPI

    auto allreduce = [](su2double x) {
      su2double tmp = x;
      x = 0.0;
      SU2_MPI::Allreduce(&tmp, &x, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      return x;
    };

    /*--- Add information using all the nodes ---*/

    totalAreaDensity = allreduce(totalAreaDensity);
    totalAreaPressure = allreduce(totalAreaPressure);
    totalAreaNu = allreduce(totalAreaNu);
    totalAreaKine = allreduce(totalAreaKine);
    totalAreaOmega = allreduce(totalAreaOmega);

    auto* buffer = new su2double[nDim];

    auto allreduceInplace = [buffer](int size, su2double* x) {
      SU2_MPI::Allreduce(x, buffer, size, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      for (int i = 0; i < size; ++i) x[i] = buffer[i];
    };

    allreduceInplace(nDim, totalAreaVelocity);

    delete[] buffer;

#endif

    /*--- initialize spanwise average quantities ---*/
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (auto iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
            auto totalArea = geometry->GetSpanArea(iMarker, iSpan);
            auto averageTurboNormal = geometry->GetAverageTurboNormal(iMarker, iSpan);

            /*--- Compute the averaged value for the boundary of interest for the span of interest ---*/

            averageDensity[iMarker][iSpan] = totalAreaDensity / totalArea;
            averagePressure[iMarker][iSpan] = totalAreaPressure / totalArea;
            for (auto iDim = 0u; iDim < nDim; iDim++)
              averageVelocity[iMarker][iSpan][iDim] = totalAreaVelocity[iDim] / totalArea;

            averageNu[iMarker][iSpan] = totalAreaNu / totalArea;
            averageKine[iMarker][iSpan] = totalAreaKine / totalArea;
            averageOmega[iMarker][iSpan] = totalAreaOmega / totalArea;

            /* --- compute static averaged quantities ---*/
            ComputeTurboVelocity(averageVelocity[iMarker][iSpan], averageTurboNormal,
                                 averageTurboVelocity[iMarker][iSpan], markerFlag,
                                 config->GetKindTurboMachinery(iZone));

            oldAverageDensity[iMarker][iSpan] = averageDensity[iMarker][iSpan];
            oldAveragePressure[iMarker][iSpan] = averagePressure[iMarker][iSpan];
            for (auto iDim = 0u; iDim < nDim; iDim++)
              oldAverageTurboVelocity[iMarker][iSpan][iDim] = averageTurboVelocity[iMarker][iSpan][iDim];
          }
        }
      }  // iMarkerTP
    }    // iMarker
  }      // iSpan

  /*--- initialize 1D average quantities ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (auto iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == markerFlag) {
          auto averageTurboNormal = geometry->GetAverageTurboNormal(iMarker, nSpanWiseSections);

          /*--- Compute the averaged value for the boundary of interest for the span of interest ---*/

          averageDensity[iMarker][nSpanWiseSections] = averageDensity[iMarker][nSpanWiseSections / 2];
          averagePressure[iMarker][nSpanWiseSections] = averagePressure[iMarker][nSpanWiseSections / 2];
          for (auto iDim = 0u; iDim < nDim; iDim++)
            averageVelocity[iMarker][nSpanWiseSections][iDim] = averageVelocity[iMarker][nSpanWiseSections / 2][iDim];

          averageNu[iMarker][nSpanWiseSections] = averageNu[iMarker][nSpanWiseSections / 2];
          averageKine[iMarker][nSpanWiseSections] = averageKine[iMarker][nSpanWiseSections / 2];
          averageOmega[iMarker][nSpanWiseSections] = averageOmega[iMarker][nSpanWiseSections / 2];

          /* --- compute static averaged quantities ---*/
          ComputeTurboVelocity(averageVelocity[iMarker][nSpanWiseSections], averageTurboNormal,
                               averageTurboVelocity[iMarker][nSpanWiseSections], markerFlag,
                               config->GetKindTurboMachinery(iZone));

          oldAverageDensity[iMarker][nSpanWiseSections] = averageDensity[iMarker][nSpanWiseSections];
          oldAveragePressure[iMarker][nSpanWiseSections] = averagePressure[iMarker][nSpanWiseSections];
          for (auto iDim = 0u; iDim < nDim; iDim++)
            oldAverageTurboVelocity[iMarker][nSpanWiseSections][iDim] =
                averageTurboVelocity[iMarker][nSpanWiseSections][iDim];
        }
      }
    }  // iMarkerTP
  }    // iMarker
}

void CEulerSolver::TurboAverageProcess(CSolver** solver, CGeometry* geometry, CConfig* config,
                                       unsigned short marker_flag) {
  SU2_ZONE_SCOPED

  const auto averageProcess = config->GetKindAverageProcess();
  const auto performanceAverageProcess = config->GetKindPerformanceAverageProcess();
  const auto iZone = config->GetiZone();
  const bool turbulent = (config->GetKindTurbModel() != TurbModel::NONE);
  const bool spalart_allmaras = (config->GetKindTurbModel() == TurbModel::SA);
  const bool menter_sst = (config->GetKindTurbModel() == TurbModel::SST);
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  for (auto iSpan = 0; iSpan < nSpanWiseSections + 1; iSpan++) {
    su2double TotalDensity{0}, TotalPressure{0}, TotalNu{0}, TotalOmega{0}, TotalKine{0}, TotalVelocity[MAXNDIM],
        TotalAreaDensity{0}, TotalAreaPressure{0}, TotalAreaNu{0}, TotalAreaOmega{0}, TotalAreaKine{0},
        TotalAreaVelocity[MAXNDIM], TotalMassDensity{0}, TotalMassPressure{0}, TotalMassNu{0}, TotalMassOmega{0},
        TotalMassKine{0}, TotalMassVelocity[MAXNDIM], TotalRelTangVel{0}, TotalTangFlux{0}, TotalAreaRelTangVel{0},
        TotalAbsTangVel{0}, TotalAreaAbsTangVel{0}, TotalMassAbsTangVel{0};

    su2double totalFluxes[MAXNVAR];
    /*--- Forces initialization for contenitors ---*/
    for (auto iVar = 0u; iVar < nVar; iVar++) totalFluxes[iVar] = 0.0;
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      TotalVelocity[iDim] = 0.0;
      TotalAreaVelocity[iDim] = 0.0;
      TotalMassVelocity[iDim] = 0.0;
    }

    auto updateTotalQuantities = [&](const size_t iMarker, const size_t iSpan, const size_t iVertex) {
      /*--- Increment integral quantities for averaging ---*/

      const auto iPoint = geometry->turbovertex[iMarker][iSpan][iVertex]->GetNode();

      /*--- Retrieve local quantities ---*/
      const auto pressure = nodes->GetPressure(iPoint);
      const auto density = nodes->GetDensity(iPoint);
      const auto enthalpy = nodes->GetEnthalpy(iPoint);

      su2double velocity[MAXNDIM] = {0}, unitNormal[MAXNDIM] = {0}, turboNormal[MAXNDIM] = {0},
                turboVelocity[MAXNDIM] = {0}, turboGridVelocity[MAXNDIM] = {0};
      geometry->turbovertex[iMarker][iSpan][iVertex]->GetNormal(unitNormal);
      geometry->turbovertex[iMarker][iSpan][iVertex]->GetTurboNormal(turboNormal);
      const auto area = geometry->turbovertex[iMarker][iSpan][iVertex]->GetArea();

      for (auto iDim = 0u; iDim < nDim; iDim++) velocity[iDim] = nodes->GetVelocity(iPoint, iDim);

      ComputeTurboVelocity(velocity, turboNormal, turboVelocity, marker_flag, config->GetKindTurboMachinery(iZone));

      /*--- Compute different integral quantities for the boundary of interest ---*/
      TotalDensity += density;
      TotalPressure += pressure;

      TotalAreaPressure += area * pressure;
      TotalAreaDensity += area * density;

      TotalMassPressure += area * (density * turboVelocity[0]) * pressure;
      TotalMassDensity += area * (density * turboVelocity[0]) * density;

      for (auto iDim = 0u; iDim < nDim; iDim++) {
        TotalVelocity[iDim] += velocity[iDim];
        TotalAreaVelocity[iDim] += area * velocity[iDim];
        TotalMassVelocity[iDim] += area * (density * turboVelocity[0]) * velocity[iDim];
      }

      totalFluxes[0] += area * (density * turboVelocity[0]);
      totalFluxes[1] += area * (density * turboVelocity[0] * turboVelocity[0] + pressure);
      for (auto iDim = 2; iDim < nDim + 1; iDim++)
        totalFluxes[iDim] += area * (density * turboVelocity[0] * turboVelocity[iDim - 1]);
      totalFluxes[nDim + 1] += area * (density * turboVelocity[0] * enthalpy);

      /*--- Compute relative tangential velocity ---*/
      if (dynamicGrid) {
        auto gridVel = geometry->nodes->GetGridVel(iPoint);
        ComputeTurboVelocity(gridVel, turboNormal, turboGridVelocity, marker_flag,
                             config->GetKindTurboMachinery(iZone));
      }

      TotalRelTangVel += (turboVelocity[1] - turboGridVelocity[1]);
      TotalAreaRelTangVel += area * (turboVelocity[1] - turboGridVelocity[1]);
      TotalTangFlux += area * density * turboVelocity[0] * (turboVelocity[1] - turboGridVelocity[1]);

      TotalAbsTangVel += turboVelocity[1];
      TotalAreaAbsTangVel += area * turboVelocity[1];
      TotalMassAbsTangVel += area * density * turboVelocity[0] * turboVelocity[1];

      /*--- Compute turbulent integral quantities for the boundary of interest ---*/

      if (turbulent) {
        su2double kine{0}, omega{0}, nu{0};
        if (menter_sst) {
          kine = solver[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0);
          omega = solver[TURB_SOL]->GetNodes()->GetSolution(iPoint, 1);
        }
        if (spalart_allmaras) {
          nu = solver[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0);
        }

        TotalKine += kine;
        TotalOmega += omega;
        TotalNu += nu;

        TotalAreaKine += area * kine;
        TotalAreaOmega += area * omega;
        TotalAreaNu += area * nu;

        TotalMassKine += area * (density * turboVelocity[0]) * kine;
        TotalMassOmega += area * (density * turboVelocity[0]) * omega;
        TotalMassNu += area * (density * turboVelocity[0]) * nu;
      }
    };

    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (auto iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == marker_flag) {
            /*--- Loop over the vertices to sum all the quantities pitch-wise ---*/
            if (iSpan < nSpanWiseSections) {
              for (auto iVertex = 0ul; iVertex < geometry->GetnVertexSpan(iMarker, iSpan); iVertex++) {
                updateTotalQuantities(iMarker, iSpan, iVertex);
              }
            } else {
              for (auto jSpan = 0u; jSpan < nSpanWiseSections; jSpan++) {
                for (auto iVertex = 0ul; iVertex < geometry->GetnVertexSpan(iMarker, jSpan); iVertex++) {
                  updateTotalQuantities(iMarker, jSpan, iVertex);
                }
              }
            }

          }  // marker_flag match
        }    // iMarkerTP match
      }      // iMarkerTP
    }        // iMarker

#ifdef HAVE_MPI

    /*--- Add information using all the nodes ---*/

    auto allreduce = [](su2double x) {
      su2double tmp = x;
      x = 0.0;
      SU2_MPI::Allreduce(&tmp, &x, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      return x;
    };

    TotalDensity = allreduce(TotalDensity);
    TotalPressure = allreduce(TotalPressure);
    TotalAreaDensity = allreduce(TotalAreaDensity);
    TotalAreaPressure = allreduce(TotalAreaPressure);
    TotalMassDensity = allreduce(TotalMassDensity);
    TotalMassPressure = allreduce(TotalMassPressure);

    TotalNu = allreduce(TotalNu);
    TotalKine = allreduce(TotalKine);
    TotalOmega = allreduce(TotalOmega);
    TotalAreaNu = allreduce(TotalAreaNu);
    TotalAreaKine = allreduce(TotalAreaKine);
    TotalAreaOmega = allreduce(TotalAreaOmega);

    TotalMassNu = allreduce(TotalMassNu);
    TotalMassKine = allreduce(TotalMassKine);
    TotalMassOmega = allreduce(TotalMassOmega);

    TotalRelTangVel = allreduce(TotalRelTangVel);
    TotalAreaRelTangVel = allreduce(TotalAreaRelTangVel);
    TotalTangFlux = allreduce(TotalTangFlux);

    TotalAbsTangVel = allreduce(TotalAbsTangVel);
    TotalAreaAbsTangVel = allreduce(TotalAreaAbsTangVel);
    TotalMassAbsTangVel = allreduce(TotalMassAbsTangVel);

    auto* buffer = new su2double[max(nVar, nDim)];

    auto allreduceInplace = [buffer](int size, su2double* x) {
      SU2_MPI::Allreduce(x, buffer, size, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      for (int i = 0; i < size; ++i) x[i] = buffer[i];
    };

    allreduceInplace(nVar, totalFluxes);
    allreduceInplace(nDim, TotalVelocity);
    allreduceInplace(nDim, TotalAreaVelocity);
    allreduceInplace(nDim, TotalMassVelocity);

    delete[] buffer;

#endif

    /*--- Compute pitch-wise averaged quantities ---*/
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (auto iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == marker_flag) {
            const auto totalArea = geometry->GetSpanArea(iMarker, iSpan);
            const auto averageTurboNormal = geometry->GetAverageTurboNormal(iMarker, iSpan);
            const auto nVert = geometry->GetnTotVertexSpan(iMarker, iSpan);

            /*--- compute normal Mach number as a check for massflow average and mixedout average ---*/
            GetFluidModel()->SetTDStatePrho(TotalAreaPressure / totalArea, TotalAreaDensity / totalArea);
            const su2double soundSpeed = GetFluidModel()->GetSoundSpeed(),
                            machTest = totalFluxes[0] / (TotalAreaDensity * soundSpeed);

            /*--- Compute the averaged value for the boundary of interest for the span of interest ---*/

            const bool belowMachLimit = (abs(machTest) < config->GetAverageMachLimit());
            su2double avgDensity{0}, avgPressure{0}, avgKine{0}, avgOmega{0}, avgNu{0},
                avgVelocity[MAXNDIM] = {0}, avgRelTangVel{0}, avgAbsTangVel{0};
            for (auto iVar = 0u; iVar < nVar; iVar++) {
              averageFlux[iMarker][iSpan][iVar] = totalFluxes[iVar] / totalArea;
              spanTotalFlux[iMarker][iSpan][iVar] = totalFluxes[iVar];
            }

            switch (averageProcess) {
              case ALGEBRAIC:
                /*--- compute algebraic average ---*/
                avgDensity = TotalDensity / nVert;
                avgPressure = TotalPressure / nVert;
                for (auto iDim = 0u; iDim < nDim; iDim++) avgVelocity[iDim] = TotalVelocity[iDim] / nVert;
                if (turbulent) {
                  avgKine = TotalKine / nVert;
                  avgOmega = TotalOmega / nVert;
                  avgNu = TotalNu / nVert;
                }
                avgRelTangVel = TotalRelTangVel / nVert;
                avgAbsTangVel = TotalAbsTangVel / nVert;
                break;
              case AREA:
                /*--- compute area average ---*/
                avgDensity = TotalAreaDensity / totalArea;
                avgPressure = TotalAreaPressure / totalArea;
                for (auto iDim = 0u; iDim < nDim; iDim++) avgVelocity[iDim] = TotalAreaVelocity[iDim] / totalArea;
                if (turbulent) {
                  avgKine = TotalAreaKine / totalArea;
                  avgOmega = TotalAreaOmega / totalArea;
                  avgNu = TotalAreaNu / totalArea;
                }
                avgRelTangVel = TotalAreaRelTangVel / totalArea;
                avgAbsTangVel = TotalAreaAbsTangVel / totalArea;
                break;
              case MASSFLUX:
                /*--- compute mass-flux average ---*/
                if (belowMachLimit) {
                  avgDensity = TotalAreaDensity / totalArea;
                  avgPressure = TotalAreaPressure / totalArea;
                  for (auto iDim = 0u; iDim < nDim; iDim++) avgVelocity[iDim] = TotalAreaVelocity[iDim] / totalArea;
                  if (turbulent) {
                    avgKine = TotalAreaKine / totalArea;
                    avgOmega = TotalAreaOmega / totalArea;
                    avgNu = TotalAreaNu / totalArea;
                  }
                  avgRelTangVel = TotalAreaRelTangVel / totalArea;
                  avgAbsTangVel = TotalAreaAbsTangVel / totalArea;
                } else {
                  avgDensity = TotalMassDensity / totalFluxes[0];
                  avgPressure = TotalMassPressure / totalFluxes[0];
                  for (auto iDim = 0u; iDim < nDim; iDim++)
                    avgVelocity[iDim] = TotalMassVelocity[iDim] / totalFluxes[0];
                  if (turbulent) {
                    avgKine = TotalMassKine / totalFluxes[0];
                    avgOmega = TotalMassOmega / totalFluxes[0];
                    avgNu = TotalMassNu / totalFluxes[0];
                  }
                  avgRelTangVel = TotalTangFlux / totalFluxes[0];
                  avgAbsTangVel = TotalMassAbsTangVel / totalFluxes[0];
                }
                break;
              case MIXEDOUT:
                /*--- compute mixed-out average ---*/
                avgDensity = TotalAreaDensity / totalArea;
                avgPressure = TotalAreaPressure / totalArea;
                if (belowMachLimit) {
                  for (auto iDim = 0u; iDim < nDim; iDim++) avgVelocity[iDim] = TotalAreaVelocity[iDim] / totalArea;
                  if (turbulent) {
                    avgKine = TotalAreaKine / totalArea;
                    avgOmega = TotalAreaOmega / totalArea;
                    avgNu = TotalAreaNu / totalArea;
                  }
                  avgRelTangVel = TotalAreaRelTangVel / totalArea;
                  avgAbsTangVel = TotalAreaAbsTangVel / totalArea;
                } else {
                  auto valInitPressure = oldAveragePressure[iMarker][iSpan];
                  MixedOutAverage(config, valInitPressure, averageFlux[iMarker][iSpan], averageTurboNormal, avgPressure,
                                  avgDensity);
                  avgVelocity[0] = (averageFlux[iMarker][iSpan][1] - avgPressure) / averageFlux[iMarker][iSpan][0];
                  for (auto iDim = 2; iDim < nDim + 1; iDim++)
                    avgVelocity[iDim - 1] = averageFlux[iMarker][iSpan][iDim] / averageFlux[iMarker][iSpan][0];

                  if (std::isnan(avgDensity) || std::isnan(avgPressure) || avgPressure < 0.0 || avgDensity < 0.0) {
                    valInitPressure = TotalAreaPressure / totalArea;
                    MixedOutAverage(config, valInitPressure, averageFlux[iMarker][iSpan], averageTurboNormal,
                                    avgPressure, avgDensity);
                    avgVelocity[0] = (averageFlux[iMarker][iSpan][1] - avgPressure) / averageFlux[iMarker][iSpan][0];
                    for (auto iDim = 2; iDim < nDim + 1; iDim++)
                      avgVelocity[iDim - 1] = averageFlux[iMarker][iSpan][iDim] / averageFlux[iMarker][iSpan][0];
                  }
                  avgRelTangVel = TotalTangFlux / totalFluxes[0];
                  avgAbsTangVel = TotalMassAbsTangVel / totalFluxes[0];
                  if (turbulent) {
                    avgKine = TotalMassKine / totalFluxes[0];
                    avgOmega = TotalMassOmega / totalFluxes[0];
                    avgNu = TotalMassNu / totalFluxes[0];
                  }
                }

                if (iSpan == nSpanWiseSections) {
                  averageMassFlowRate[iMarker] = totalFluxes[0];
                }

                break;
              default:
                SU2_MPI::Error(" Invalid AVERAGE PROCESS input!", CURRENT_FUNCTION);
                break;
            }
            averageDensity[iMarker][iSpan] = avgDensity;
            averagePressure[iMarker][iSpan] = avgPressure;
            if ((averageProcess == MIXEDOUT) && !belowMachLimit) {
              for (auto iDim = 0u; iDim < nDim; iDim++) averageTurboVelocity[iMarker][iSpan][iDim] = avgVelocity[iDim];
            } else {
              ComputeTurboVelocity(avgVelocity, averageTurboNormal, averageTurboVelocity[iMarker][iSpan], marker_flag,
                                   config->GetKindTurboMachinery(iZone));
            }
            if (turbulent) {
              averageKine[iMarker][iSpan] = avgKine;
              averageOmega[iMarker][iSpan] = avgOmega;
              averageNu[iMarker][iSpan] = avgNu;
            }
            averageRelTangVelocity[iMarker][iSpan] = avgRelTangVel;

            /* --- check if averaged quantities are correct otherwise reset the old quantities ---*/
            const bool nanSolution =
                (std::isnan(averageDensity[iMarker][iSpan]) || std::isnan(averagePressure[iMarker][iSpan]));
            const bool negSolution = (averageDensity[iMarker][iSpan] < 0.0 || averagePressure[iMarker][iSpan] < 0.0);
            if (nanSolution || negSolution) {
              if (nanSolution)
                cout << "nan in mixing process routine for iSpan: " << iSpan << " in marker "
                     << config->GetMarkerAllTagBound(iMarker) << endl;
              else
                cout << " negative density or pressure in mixing process routine for iSpan: " << iSpan << " in marker "
                     << config->GetMarkerAllTagBound(iMarker) << endl;
              averageDensity[iMarker][iSpan] = oldAverageDensity[iMarker][iSpan];
              averagePressure[iMarker][iSpan] = oldAveragePressure[iMarker][iSpan];
              for (auto iDim = 0u; iDim < nDim; iDim++)
                averageTurboVelocity[iMarker][iSpan][iDim] = oldAverageTurboVelocity[iMarker][iSpan][iDim];
            } else {
              /* --- update old average solution ---*/
              oldAverageDensity[iMarker][iSpan] = averageDensity[iMarker][iSpan];
              oldAveragePressure[iMarker][iSpan] = averagePressure[iMarker][iSpan];
              for (auto iDim = 0u; iDim < nDim; iDim++)
                oldAverageTurboVelocity[iMarker][iSpan][iDim] = averageTurboVelocity[iMarker][iSpan][iDim];
            }

            /*--- to avoid back flow ---*/
            if (averageTurboVelocity[iMarker][iSpan][0] < 0.0) {
              averageTurboVelocity[iMarker][iSpan][0] = soundSpeed * config->GetAverageMachLimit();
            }

            /*--- compute cartesian average velocity ---*/
            ComputeBackVelocity(averageTurboVelocity[iMarker][iSpan], averageTurboNormal,
                                averageVelocity[iMarker][iSpan], marker_flag, config->GetKindTurboMachinery(iZone));

            /*--- Store averaged performance value for the selected average method ---*/
            if (marker_flag == INFLOW) {
              densityIn[iMarkerTP - 1][iSpan] = averageDensity[iMarker][iSpan];
              pressureIn[iMarkerTP - 1][iSpan] = averagePressure[iMarker][iSpan];
              kineIn[iMarkerTP - 1][iSpan] = averageKine[iMarker][iSpan];
              omegaIn[iMarkerTP - 1][iSpan] = averageOmega[iMarker][iSpan];
              nuIn[iMarkerTP - 1][iSpan] = averageNu[iMarker][iSpan];
              relTangVelocityIn[iMarkerTP - 1][iSpan] = averageRelTangVelocity[iMarker][iSpan];
            } else {
              densityOut[iMarkerTP - 1][iSpan] = averageDensity[iMarker][iSpan];
              pressureOut[iMarkerTP - 1][iSpan] = averagePressure[iMarker][iSpan];
              kineOut[iMarkerTP - 1][iSpan] = averageKine[iMarker][iSpan];
              omegaOut[iMarkerTP - 1][iSpan] = averageOmega[iMarker][iSpan];
              nuOut[iMarkerTP - 1][iSpan] = averageNu[iMarker][iSpan];
              relTangVelocityOut[iMarkerTP - 1][iSpan] = averageRelTangVelocity[iMarker][iSpan];
            }

            auto turboVel = (marker_flag == INFLOW) ? turboVelocityIn[iMarkerTP - 1][iSpan]
                                                    : turboVelocityOut[iMarkerTP - 1][iSpan];

            if (performanceAverageProcess == MIXEDOUT) {
              for (auto iDim = 0u; iDim < nDim; iDim++) turboVel[iDim] = avgVelocity[iDim];
            } else {
              ComputeTurboVelocity(avgVelocity, averageTurboNormal, turboVel, marker_flag,
                                   config->GetKindTurboMachinery(iZone));
            }
            /*--- Override the tangential component with the direct per-vertex turbo-frame average
             *    so that turboVel[1] - RelTangVelocity = avg(grid tang. vel.) ---*/
            turboVel[1] = avgAbsTangVel;
          }
        }
      }  // iMarkerTP
    }    // iMarker
  }      // iSpan

  /*--- Compute Outlet Static pressure if Radial equilibrium is imposed ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    for (auto iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
      if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
        if (config->GetMarkerAllTurbomachineryFlag(iMarker) == marker_flag) {
          auto markerTag = config->GetMarkerAllTagBound(iMarker);
          if (config->GetMarkerAllGiles(iMarker) ||
              config->GetBoolRiemann()) {  // May have to implement something similar for Riemann?
            if (config->GetBoolRiemann()) {
              if (config->GetKindDataRiemann(markerTag) == RADIAL_EQUILIBRIUM) {
                radialEquilibriumPressure[iMarker][nSpanWiseSections / 2] =
                    config->GetRiemannVar1(markerTag) / config->GetPressureRef();
              }
            } else {
              if (config->GetKindDataGiles(markerTag) == RADIAL_EQUILIBRIUM) {
                radialEquilibriumPressure[iMarker][nSpanWiseSections / 2] =
                    config->GetGilesVar1(markerTag) / config->GetPressureRef();
              }
            }
            for (auto iSpan = nSpanWiseSections / 2; iSpan < nSpanWiseSections - 1; iSpan++) {
              const auto radius2 = geometry->GetTurboRadius(iMarker, iSpan + 1);
              const auto radius1 = geometry->GetTurboRadius(iMarker, iSpan);
              const su2double vt2 =
                  averageTurboVelocity[iMarker][iSpan + 1][1] * averageTurboVelocity[iMarker][iSpan + 1][1];
              radialEquilibriumPressure[iMarker][iSpan + 1] =
                  radialEquilibriumPressure[iMarker][iSpan] +
                  averageDensity[iMarker][iSpan + 1] * vt2 / radius2 * (radius2 - radius1);
            }
            for (auto iSpan = nSpanWiseSections / 2; iSpan > 0; iSpan--) {
              const su2double radius2 = geometry->GetTurboRadius(iMarker, iSpan);
              su2double radius1 = geometry->GetTurboRadius(iMarker, iSpan - 1);
              const su2double vt2 =
                  averageTurboVelocity[iMarker][iSpan - 1][1] * averageTurboVelocity[iMarker][iSpan - 1][1];
              radius1 = (radius1 > EPS) ? radius1 : radius2;
              radialEquilibriumPressure[iMarker][iSpan - 1] =
                  radialEquilibriumPressure[iMarker][iSpan] -
                  averageDensity[iMarker][iSpan - 1] * vt2 / radius1 * (radius2 - radius1);
            }
          }  // Giles or Riemann
        }    // marker_flag
      }      // iMarkerTP
    }        // iMarker is iMarkerTP
  }          // iMarker
}

void CEulerSolver::MixedOutAverage(CConfig* config, su2double initPressure, const su2double* averagedFlux,
                                   const su2double* normal, su2double& pressureMix, su2double& densityMix) {
  SU2_ZONE_SCOPED

  const auto relaxFactor = config->GetMixedoutCoeff(0);
  const auto toll = config->GetMixedoutCoeff(1);
  unsigned short maxiter = SU2_TYPE::Int(config->GetMixedoutCoeff(2));

  pressureMix = initPressure;

  /*--- Newton-Raphson's method with central difference formula ---*/
  unsigned short iter{0};
  while (iter <= maxiter) {
    const su2double densityMix = averagedFlux[0] * averagedFlux[0] / (averagedFlux[1] - pressureMix);
    GetFluidModel()->SetTDStatePrho(pressureMix, densityMix);
    const su2double enthalpyMix = GetFluidModel()->GetStaticEnergy() + (pressureMix) / (densityMix);

    GetFluidModel()->ComputeDerivativeNRBCPrho(pressureMix, densityMix);
    const su2double dhdP = GetFluidModel()->GetdhdPRho();
    const su2double dhdrho = GetFluidModel()->GetdhdrhoP();

    su2double vel[MAXNDIM] = {0};
    vel[0] = (averagedFlux[1] - pressureMix) / averagedFlux[0];
    for (auto iDim = 1u; iDim < nDim; iDim++) vel[iDim] = averagedFlux[iDim + 1] / averagedFlux[0];

    const su2double velsq = GeometryToolbox::DotProduct(nDim, vel, vel);

    const su2double f = averagedFlux[nDim + 1] - averagedFlux[0] * (enthalpyMix + velsq / 2);
    const su2double df =
        -averagedFlux[0] * (dhdP - 1 / densityMix) - dhdrho * densityMix * densityMix / averagedFlux[0];
    const su2double dx = -f / df;
    const su2double resdl = dx / initPressure;
    pressureMix += relaxFactor * dx;

    iter += 1;
    if (abs(resdl) <= toll) {
      break;
    }
  }
  densityMix = averagedFlux[0] * averagedFlux[0] / (averagedFlux[1] - pressureMix);
}

void CEulerSolver::GatherInOutAverageValues(CConfig* config, CGeometry* geometry) {
  SU2_ZONE_SCOPED

  unsigned short iMarker, iMarkerTP;
  unsigned short iSpan;
  int markerTP;
  su2double valDensityIn, valPressureIn, normalVelocityIn, tangVelocityIn, radialVelocityIn, valRelTangVelocityIn;
  su2double valDensityOut, valPressureOut, normalVelocityOut, tangVelocityOut, radialVelocityOut, valRelTangVelocityOut;
  su2double valKineIn, valOmegaIn, valNuIn, valKineOut, valOmegaOut, valNuOut;
  // TODO (turbo) implement interpolation so that Inflow and Outflow spanwise section can be different

  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  for (iSpan = 0; iSpan < nSpanWiseSections + 1; iSpan++) {
#ifdef HAVE_MPI
    unsigned short i, n1, n2, n1t, n2t;
    su2double *turbPerfIn = nullptr, *turbPerfOut = nullptr;
    su2double *totTurbPerfIn = nullptr, *totTurbPerfOut = nullptr;
    int* totMarkerTP = nullptr;

    n1 = 9;
    n2 = 9;
    n1t = n1 * size;
    n2t = n2 * size;
    turbPerfIn = new su2double[n1];
    turbPerfOut = new su2double[n2];

    for (i = 0; i < n1; i++) turbPerfIn[i] = -1.0;
    for (i = 0; i < n2; i++) turbPerfOut[i] = -1.0;
#endif

    valDensityIn = -1.0;
    valPressureIn = -1.0;
    normalVelocityIn = -1.0;
    tangVelocityIn = -1.0;
    radialVelocityIn = -1.0;
    valRelTangVelocityIn = -1.0;
    valDensityOut = -1.0;
    valPressureOut = -1.0;
    normalVelocityOut = -1.0;
    tangVelocityOut = -1.0;
    radialVelocityOut = -1.0;
    valRelTangVelocityOut = -1.0;
    valKineIn = -1.0;
    valOmegaIn = -1.0;
    valNuIn = -1.0;
    valKineOut = -1.0;
    valOmegaOut = -1.0;
    valNuOut = -1.0;

    markerTP = -1;

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      for (iMarkerTP = 1; iMarkerTP < config->GetnMarkerTurbomachinery() + 1; iMarkerTP++) {
        if (config->GetMarkerAllTurbomachinery(iMarker) == iMarkerTP) {
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == INFLOW) {
            markerTP = iMarkerTP;
            valDensityIn = densityIn[iMarkerTP - 1][iSpan];
            valPressureIn = pressureIn[iMarkerTP - 1][iSpan];
            normalVelocityIn = turboVelocityIn[iMarkerTP - 1][iSpan][0];
            tangVelocityIn = turboVelocityIn[iMarkerTP - 1][iSpan][1];
            if (nDim == 3) {
              radialVelocityIn = turboVelocityIn[iMarkerTP - 1][iSpan][2];
            }
            valKineIn = kineIn[iMarkerTP - 1][iSpan];
            valOmegaIn = omegaIn[iMarkerTP - 1][iSpan];
            valNuIn = nuIn[iMarkerTP - 1][iSpan];
            valRelTangVelocityIn = relTangVelocityIn[iMarkerTP - 1][iSpan];

#ifdef HAVE_MPI
            turbPerfIn[0] = valDensityIn;
            turbPerfIn[1] = valPressureIn;
            turbPerfIn[2] = normalVelocityIn;
            turbPerfIn[3] = tangVelocityIn;
            turbPerfIn[4] = radialVelocityIn;
            turbPerfIn[5] = valKineIn;
            turbPerfIn[6] = valOmegaIn;
            turbPerfIn[7] = valNuIn;
            turbPerfIn[8] = valRelTangVelocityIn;
#endif
          }

          /*--- retrieve outlet information ---*/
          if (config->GetMarkerAllTurbomachineryFlag(iMarker) == OUTFLOW) {
            valDensityOut = densityOut[iMarkerTP - 1][iSpan];
            valPressureOut = pressureOut[iMarkerTP - 1][iSpan];
            normalVelocityOut = turboVelocityOut[iMarkerTP - 1][iSpan][0];
            tangVelocityOut = turboVelocityOut[iMarkerTP - 1][iSpan][1];
            if (nDim == 3) {
              radialVelocityOut = turboVelocityOut[iMarkerTP - 1][iSpan][2];
            }
            valKineOut = kineOut[iMarkerTP - 1][iSpan];
            valOmegaOut = omegaOut[iMarkerTP - 1][iSpan];
            valNuOut = nuOut[iMarkerTP - 1][iSpan];
            valRelTangVelocityOut = relTangVelocityOut[iMarkerTP - 1][iSpan];

#ifdef HAVE_MPI
            turbPerfOut[0] = valDensityOut;
            turbPerfOut[1] = valPressureOut;
            turbPerfOut[2] = normalVelocityOut;
            turbPerfOut[3] = tangVelocityOut;
            turbPerfOut[4] = radialVelocityOut;
            turbPerfOut[5] = valKineOut;
            turbPerfOut[6] = valOmegaOut;
            turbPerfOut[7] = valNuOut;
            turbPerfOut[8] = valRelTangVelocityOut;
#endif
          }
        }
      }
    }

#ifdef HAVE_MPI
    if (rank == MASTER_NODE) {
      totTurbPerfIn = new su2double[n1t];
      totTurbPerfOut = new su2double[n2t];
      for (i = 0; i < n1t; i++) totTurbPerfIn[i] = -1.0;
      for (i = 0; i < n2t; i++) totTurbPerfOut[i] = -1.0;
      totMarkerTP = new int[size];
      for (int i = 0; i < size; i++) {
        totMarkerTP[i] = -1;
      }
    }
    SU2_MPI::Gather(turbPerfIn, n1, MPI_DOUBLE, totTurbPerfIn, n1, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
    SU2_MPI::Gather(turbPerfOut, n2, MPI_DOUBLE, totTurbPerfOut, n2, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
    SU2_MPI::Gather(&markerTP, 1, MPI_INT, totMarkerTP, 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());
    if (rank == MASTER_NODE) {
      delete[] turbPerfIn, delete[] turbPerfOut;
    }

    if (rank == MASTER_NODE) {
      for (int i = 0; i < size; i++) {
        if (totTurbPerfIn[n1 * i] > 0.0) {
          valDensityIn = totTurbPerfIn[n1 * i];
          valPressureIn = totTurbPerfIn[n1 * i + 1];
          normalVelocityIn = totTurbPerfIn[n1 * i + 2];
          tangVelocityIn = totTurbPerfIn[n1 * i + 3];
          radialVelocityIn = totTurbPerfIn[n1 * i + 4];
          valKineIn = totTurbPerfIn[n1 * i + 5];
          valOmegaIn = totTurbPerfIn[n1 * i + 6];
          valNuIn = totTurbPerfIn[n1 * i + 7];
          valRelTangVelocityIn = totTurbPerfIn[n1 * i + 8];
          markerTP = totMarkerTP[i];
        }

        if (totTurbPerfOut[n2 * i] > 0.0) {
          valDensityOut = totTurbPerfOut[n2 * i];
          valPressureOut = totTurbPerfOut[n2 * i + 1];
          normalVelocityOut = totTurbPerfOut[n2 * i + 2];
          tangVelocityOut = totTurbPerfOut[n2 * i + 3];
          radialVelocityOut = totTurbPerfOut[n2 * i + 4];
          valKineOut = totTurbPerfOut[n2 * i + 5];
          valOmegaOut = totTurbPerfOut[n2 * i + 6];
          valNuOut = totTurbPerfOut[n2 * i + 7];
          valRelTangVelocityOut = totTurbPerfOut[n2 * i + 8];
        }
      }

      delete[] totTurbPerfIn, delete[] totTurbPerfOut;
      delete[] totMarkerTP;
    }

#endif

    if (rank == MASTER_NODE && markerTP > -1) {
      /*----Quantities needed for computing the turbomachinery performance -----*/
      densityIn[markerTP - 1][iSpan] = valDensityIn;
      pressureIn[markerTP - 1][iSpan] = valPressureIn;
      turboVelocityIn[markerTP - 1][iSpan][0] = normalVelocityIn;
      turboVelocityIn[markerTP - 1][iSpan][1] = tangVelocityIn;
      if (nDim == 3) turboVelocityIn[markerTP - 1][iSpan][2] = radialVelocityIn;
      kineIn[markerTP - 1][iSpan] = valKineIn;
      omegaIn[markerTP - 1][iSpan] = valOmegaIn;
      nuIn[markerTP - 1][iSpan] = valNuIn;
      relTangVelocityIn[markerTP - 1][iSpan] = valRelTangVelocityIn;

      densityOut[markerTP - 1][iSpan] = valDensityOut;
      pressureOut[markerTP - 1][iSpan] = valPressureOut;
      turboVelocityOut[markerTP - 1][iSpan][0] = normalVelocityOut;
      turboVelocityOut[markerTP - 1][iSpan][1] = tangVelocityOut;
      if (nDim == 3) turboVelocityOut[markerTP - 1][iSpan][2] = radialVelocityOut;
      kineOut[markerTP - 1][iSpan] = valKineOut;
      omegaOut[markerTP - 1][iSpan] = valOmegaOut;
      nuOut[markerTP - 1][iSpan] = valNuOut;
      relTangVelocityOut[markerTP - 1][iSpan] = valRelTangVelocityOut;
    }
  }
}

void CEulerSolver::ComputeTurboBladePerformance(CGeometry* geometry, CConfig* config, unsigned short iBlade) {
  // Computes the turboperformance per blade in zone iBlade and stores the results in TurbomachineryPerformance.
  const auto nDim = geometry->GetnDim();
  vector<su2double> turboPrimitiveIn, turboPrimitiveOut;
  if (rank == MASTER_NODE) {
    std::vector<CTurbomachineryCombinedPrimitiveStates> bladePrimitives;
    auto nSpan = config->GetnSpanWiseSections();
    for (auto iSpan = 0; iSpan < nSpan + 1; iSpan++) {
      turboPrimitiveIn = GetTurboPrimitive(iBlade, iSpan, true);
      turboPrimitiveOut = GetTurboPrimitive(iBlade, iSpan, false);
      auto spanInletPrimitive = CTurbomachineryPrimitiveState(turboPrimitiveIn, nDim, GetTangGridVelIn(iBlade, iSpan));
      auto spanOutletPrimitive =
          CTurbomachineryPrimitiveState(turboPrimitiveOut, nDim, GetTangGridVelOut(iBlade, iSpan));
      bladePrimitives.push_back(CTurbomachineryCombinedPrimitiveStates(spanInletPrimitive, spanOutletPrimitive));
    }
    turbomachineryPerformance->ComputeTurbomachineryPerformance(bladePrimitives, iBlade);
  }
}
