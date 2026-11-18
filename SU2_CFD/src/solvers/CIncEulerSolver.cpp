/*!
 * \file CIncEulerSolver.cpp
 * \brief Main subroutines for solving incompressible flow (Euler, Navier-Stokes, etc.).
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

#include "../../include/solvers/CIncEulerSolver.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../include/fluid/CConstantDensity.hpp"
#include "../../include/fluid/CIncIdealGas.hpp"
#include "../../include/fluid/CIncIdealGasPolynomial.hpp"
#include "../../include/variables/CIncNSVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/fluid/CFluidScalar.hpp"
#include "../../include/fluid/CFluidCantera.hpp"
#include "../../include/fluid/CFluidFlamelet.hpp"
#include "../../include/fluid/CFluidModel.hpp"
#include "../../include/numerics/flow/convection/centered.hpp"
#include "../../include/numerics/flow/convection/fds.hpp"
#include "../../include/numerics/flow/convection/pressure_based.hpp"
#include "../../include/numerics/flow/flow_diffusion.hpp"
#include "../../include/numerics/flow/flow_sources.hpp"
#include "../../include/numerics/flow/incompressible_flow.hpp"
#include "../../include/numerics_simd/CNumericsSIMD.hpp"
#include "../../include/numerics_simd/flow/sides.hpp"

CIncEulerSolver::CIncEulerSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh, const bool navierStokes)
    : CFVMFlowSolverBase<CIncEulerVariable, EnumRegime::INCOMPRESSIBLE>(*geometry, *config),
      pressureBased(config->GetKindIncompSystem() == IncompSystem::PRESSURE_BASED) {
  SU2_ZONE_SCOPED

  /*--- Based on the navierStokes boolean, determine if this constructor is
   *    being called by itself, or by its derived class CIncNSSolver. ---*/
  const string description = navierStokes ? "Navier-Stokes" : "Euler";

  unsigned short iMarker;
  ifstream restartFile;
  bool restart = (config->GetRestart() || config->GetRestartFlow());
  int unstRestartIter = 0;
  bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                   (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));
  bool timeStepping = config->GetTimeMarching() == TimeMarching::TIME_STEPPING;
  bool adjoint = config->GetDiscreteAdjoint();
  const bool centered = config->GetKindConvNumSchemeFlow() == SPACE_CENTERED;
  const su2double* scalarInit = nullptr;

  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();

  /*--- Store the multigrid level. ---*/
  mgLevel = iMesh;

  /*--- Check for a restart file to evaluate if there is a change in the angle of attack
   before computing all the non-dimesional quantities. ---*/

  if (restart) {
    if (iMesh == MESH_0) {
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
    }

    if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
      if (rank == MASTER_NODE) cout << "Setting streamwise periodic pressure drop from restart metadata file." << endl;
    }

    auto filename = config->GetFilename("flow", ".meta", unstRestartIter);
    ReadSU2RestartMetadata(geometry, config, adjoint, filename);
  }

  /*--- Set the gamma value ---*/

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  /*--- Define geometry constants in the solver structure.
   * Incompressible flow, primitive variables (P, vx, vy, vz, T, rho, beta, lamMu, EddyMu, Kt_eff, Cp, Cv) ---*/

  nDim = geometry->GetnDim();

  /*--- Make sure to align the sizes with the constructor of CIncEulerVariable. ---*/
  nVar = nDim + 2;
  nPrimVar = nDim + 10;
  /*--- Centered schemes only need gradients for viscous fluxes (T and v, but we need also to include P). ---*/
  nPrimVarGrad = nDim + (centered ? 2 : 4);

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

  /*--- Read farfield conditions ---*/

  densityInf = config->GetDensityFreeStreamND();
  pressureInf = config->GetPressureFreeStreamND();
  velocityInf = config->GetVelocityFreeStreamND();
  temperatureInf = config->GetTemperatureFreeStreamND();
  if (config->GetKindSpeciesModel() != SpeciesModel::NONE) scalarInit = config->GetSpeciesInit();
  GetFluidModel()->SetTDStateT(temperatureInf, scalarInit);
  enthalpyInf = GetFluidModel()->GetEnthalpy();

  /*--- Initialize the secondary values for direct derivative approximations ---*/

  switch (config->GetDirectDiff()) {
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

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  if (navierStokes) {
    nodes = new CIncNSVariable(pressureInf, velocityInf, enthalpyInf, nPoint, nDim, nVar, config);
  } else {
    nodes = new CIncEulerVariable(pressureInf, velocityInf, enthalpyInf, nPoint, nDim, nVar, config);
  }
  SetBaseClassPointerToNodes();

  if (iMesh == MESH_0) {
    nodes->nonPhysicalEdgeCounter.resize(geometry->GetnEdge()) = 0;
  }

  /*--- Initial comms. ---*/

  CommunicateInitialState(geometry, config);

  /*--- Sizing edge mass flux array ---*/
  if (config->GetBoundedScalar() || pressureBased) edgeMassFluxes.resize(geometry->GetnEdge()) = su2double(0.0);

  /*--- Pressure based solver specific allocations ---*/
  if (pressureBased) {
    /*--- Initialize the edge mass flux array ---*/

    for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
      edgeMassFluxes[iEdge] = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        edgeMassFluxes[iEdge] += densityInf * velocityInf[iDim] * geometry->edges->GetNormal(iEdge)[iDim];
    }

    /*--- Allocate corrections and relaxation ---*/

    pressureCorrection.resize(nPointDomain) = su2double(0.0);
    momentumCorrection.resize(nPointDomain, nDim) = su2double(0.0);
    edgeMassFluxCorrection.resize(geometry->GetnEdge()) = su2double(0.0);
    alphaP.resize(nPointDomain) = su2double(1.0);
  }

  /*--- Add the solver name. ---*/
  solverName = "INC.FLOW";

  /*--- Finally, check that the static arrays will be large enough (keep this
   *    check at the bottom to make sure we consider the "final" values). ---*/
  if ((nDim > MAXNDIM) || (nPrimVar > MAXNVAR))
    SU2_MPI::Error("Oops! The CIncEulerSolver static array sizes are not large enough.", CURRENT_FUNCTION);
}

CIncEulerSolver::~CIncEulerSolver() {
  SU2_ZONE_SCOPED

  for (auto& model : fluidModel) delete model;
}

void CIncEulerSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short iMesh) {
  const bool pressureBased = (config->GetKindIncompSystem() == IncompSystem::PRESSURE_BASED);

  /*--- Definition of the convective scheme. ---*/
  switch (config->GetKindConvNumSchemeFlow()) {
    case NO_CONVECTIVE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_FLOW option.", CURRENT_FUNCTION);
      break;

    case SPACE_CENTERED:
      if (!pressureBased) {
        /*--- Use the preconditioning method, with the Lax-Friedrichs scheme on the coarse meshes. ---*/
        switch (iMesh == MESH_0 ? config->GetKindCenteredFlow() : CENTERED::LAX) {
          case CENTERED::LAX:
            numericsContainer.Set(CONV_TERM, [&]() { return new CCentLaxIncFlow(nDim, nVar, config); });
            break;
          case CENTERED::LD2:
          case CENTERED::JST:
            numericsContainer.Set(CONV_TERM, [&]() { return new CCentJSTIncFlow(nDim, nVar, config); });
            break;
          default:
            SU2_MPI::Error(
                "Invalid centered scheme or not implemented.\n Currently, only JST and LAX-FRIEDRICH are "
                "available for density based incompressible flows.",
                CURRENT_FUNCTION);
            break;
        }
        numericsContainer.Set(CONV_BOUND_TERM, [&]() { return new CUpwFDSIncFlow(nDim, nVar, config); });
      } else {
        /*--- Use the pressure-based method. ---*/
        if (config->GetKindCenteredFlow() != CENTERED::CDS) {
          SU2_MPI::Error(
              "Invalid centered scheme or not implemented.\n Currently, only CDS is available for pressure "
              "based incompressible flows.",
              CURRENT_FUNCTION);
        }
        numericsContainer.Set(CONV_TERM, [&]() { return new CPBConvectionCentral(nDim, nVar, config); });
        numericsContainer.Set(CONV_BOUND_TERM, [&]() { return new CPBConvectionUpwind(nDim, nVar, config); });
      }
      break;

    case SPACE_UPWIND:
      if (!pressureBased) {
        /*--- Use the artificial compressibility method. ---*/
        if (config->GetKindUpwindFlow() != UPWIND::FDS) {
          SU2_MPI::Error(
              "Invalid upwind scheme or not implemented.\n Currently, only FDS is available for density based "
              "incompressible flows.",
              CURRENT_FUNCTION);
        }
        numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM}, [&]() { return new CUpwFDSIncFlow(nDim, nVar, config); });
      } else {
        /*--- Use the pressure-based method. ---*/
        if (config->GetKindUpwindFlow() != UPWIND::UDS) {
          SU2_MPI::Error(
              "Invalid upwind scheme or not implemented.\n Currently, only UDS is available for pressure based "
              "incompressible flows.",
              CURRENT_FUNCTION);
        }
        numericsContainer.Set({CONV_TERM, CONV_BOUND_TERM},
                              [&]() { return new CPBConvectionUpwind(nDim, nVar, config); });
      }
      break;

    default:
      SU2_MPI::Error("Invalid convective scheme for the Euler / Navier-Stokes equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the viscous scheme, with the gradient correction on the finest mesh. ---*/
  const bool correct = (iMesh == MESH_0);
  numericsContainer.Set(VISC_TERM, [&]() { return new CAvgGradIncFlow(nDim, nVar, correct, config); });
  numericsContainer.Set(VISC_BOUND_TERM, [&]() { return new CAvgGradIncFlow(nDim, nVar, false, config); });

  /*--- Definition of the source terms. ---*/
  const bool streamwisePeriodic = (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE);

  numericsContainer.Set(SOURCE_FIRST_TERM, [&]() -> CNumerics* {
    if (config->GetBodyForce() == YES) return new CSourceIncBodyForce(nDim, nVar, config);
    if (streamwisePeriodic) return new CSourceIncStreamwisePeriodic(nDim, nVar, config);
    if (config->GetKindDensityModel() == IncDensitymodel::BOUSSINESQ) return new CSourceBoussinesq(nDim, nVar, config);
    if (config->GetRotatingFrame() == YES) return new CSourceIncRotatingFrameFlow(nDim, nVar, config);
    if (config->GetAxisymmetric() == YES) return new CSourceIncAxisymmetricFlow(nDim, nVar, config);
    if (config->GetGravityForce() == YES) return new CSourceGravity(nDim, nVar, config);
    return new CSourceNothing(nDim, nVar, config);
  });

  /*--- At the moment it is necessary to have the RHT equation in order to have a volumetric heat source.
   * The vorticity confinement is a second source term to allow its use along with the other source terms. ---*/
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() -> CNumerics* {
    if (config->AddRadiation()) return new CSourceRadiation(nDim, nVar, config);
    if (streamwisePeriodic && config->GetEnergyEquation() && !config->GetStreamwisePeriodicTemperature())
      return new CSourceIncStreamwisePeriodicOutlet(nDim, nVar, config);
    if (config->GetVorticityConfinement() == YES) return new CSourceVorticityConfinement(nDim, nVar, config);
    return new CSourceNothing(nDim, nVar, config);
  });
}

void CIncEulerSolver::SetNondimensionalization(CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  su2double temperatureFreeStream = 0.0, modVelFreeStream = 0.0, energyFreeStream = 0.0, modVelFreeStreamND = 0.0,
            omegaFreeStream = 0.0, omegaFreeStreamND = 0.0, viscosityFreeStream = 0.0,
            thermalConductivityFreeStream = 0.0, specificHeatCpFreeStream = 0.0, densityFreeStream = 0.0,
            pressureFreeStream = 0.0, pressureThermodynamic = 0.0, tkeFreeStream = 0.0, lengthRef = 0.0,
            densityRef = 0.0, pressureRef = 0.0, temperatureRef = 0.0, velocityRef = 0.0, timeRef = 0.0,
            gasConstantRef = 0.0, omegaRef = 0.0, forceRef = 0.0, viscosityRef = 0.0, conductivityRef = 0.0,
            heatFluxRef = 0.0, energyRef = 0.0, pressureFreeStreamND = 0.0, pressureThermodynamicND = 0.0,
            densityFreeStreamND = 0.0, temperatureFreeStreamND = 0.0, gasConstantND = 0.0, specificHeatCpND = 0.0,
            thermalExpansionCoeffND = 0.0, velocityFreeStreamND[3] = {0.0, 0.0, 0.0}, viscosityFreeStreamND = 0.0,
            thermalConductivityFreeStreamND = 0.0, specificHeatCpFreeStreamND = 0.0, tkeFreeStreamND = 0.0,
            energyFreeStreamND = 0.0, totalUnstTimeND = 0.0, deltaUnstTimeND = 0.0;

  unsigned short iDim, iVar;

  /*--- Local variables ---*/

  su2double mach = config->GetMach();
  su2double reynolds = config->GetReynolds();

  bool unsteady = (config->GetTimeMarching() != TimeMarching::STEADY);
  bool viscous = config->GetViscous();
  bool turbulent =
      ((config->GetKindSolver() == MainSolver::INC_RANS) || (config->GetKindSolver() == MainSolver::DISC_ADJ_INC_RANS));
  bool tkeNeeded = ((turbulent) && ((config->GetKindTurbModel() == TurbModel::SST)));
  bool energy = config->GetEnergyEquation();
  bool boussinesq = (config->GetKindDensityModel() == IncDensitymodel::BOUSSINESQ);
  bool densityInit = (config->GetKindInitOptionInc() == InitOptionInc::DENSITY_INIT);

  /*--- Compute dimensional free-stream values. ---*/

  densityFreeStream = config->GetIncDensityInit();
  config->SetDensityFreeStream(densityFreeStream);
  temperatureFreeStream = config->GetIncTemperatureInit();
  config->SetTemperatureFreeStream(temperatureFreeStream);
  pressureFreeStream = 0.0;
  config->SetPressureFreeStream(pressureFreeStream);

  /*--- The dimensional viscosity is needed to determine the free-stream conditions.
    To accomplish this, simply set the non-dimensional coefficients to the
    dimensional ones. This will be overruled later.---*/

  config->SetTemperatureRef(1.0);
  config->SetViscosityRef(1.0);
  config->SetConductivityRef(1.0);
  config->SetGasConstantRef(1.0);

  modVelFreeStream = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    modVelFreeStream += config->GetIncVelocityInit()[iDim] * config->GetIncVelocityInit()[iDim];
    config->SetVelocityFreeStream(config->GetIncVelocityInit()[iDim], iDim);
  }
  modVelFreeStream = sqrt(modVelFreeStream);
  config->SetModVelFreeStream(modVelFreeStream);

  const su2double* scalarInit = nullptr;
  if (config->GetKindSpeciesModel() != SpeciesModel::NONE) scalarInit = config->GetSpeciesInit();

  /*--- Build the fluid model at the operating pressure, it is rescaled below for density initialization. ---*/

  const bool constantDensity = (config->GetKindFluidModel() == CONSTANT_DENSITY);
  if (!constantDensity) {
    config->SetGasConstant(UNIVERSAL_GAS_CONSTANT / (config->GetMolecularWeight() / 1000.0));
    pressureThermodynamic = config->GetPressureThermodynamic();
  }

  CFluidModel* auxFluidModel = nullptr;

  switch (config->GetKindFluidModel()) {
    case CONSTANT_DENSITY:

      auxFluidModel = new CConstantDensity(densityFreeStream, config->GetSpecificHeatCp(), temperatureFreeStream);
      break;

    case INC_IDEAL_GAS:

      auxFluidModel =
          new CIncIdealGas(config->GetSpecificHeatCp(), config->GetGasConstant(), pressureThermodynamic, STD_REF_TEMP);
      break;

    case INC_IDEAL_GAS_POLY:

      auxFluidModel =
          new CIncIdealGasPolynomial<N_POLY_COEFFS>(config->GetGasConstant(), pressureThermodynamic, STD_REF_TEMP);
      if (viscous) {
        /*--- Variable Cp model via polynomial. ---*/
        for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++)
          config->SetCpPolyCoeffND(config->GetCpPolyCoeff(iVar), iVar);
        auxFluidModel->SetCpModel(config, temperatureFreeStream);
      }
      break;

    case FLUID_MIXTURE:

      auxFluidModel = new CFluidScalar(pressureThermodynamic, config);
      break;

    case FLUID_FLAMELET:

      auxFluidModel = new CFluidFlamelet(config, pressureThermodynamic);
      break;

    case FLUID_CANTERA:

      auxFluidModel = new CFluidCantera(pressureThermodynamic, config);
      auxFluidModel->SetTDStateT(temperatureFreeStream, config->GetSpeciesInit());
      break;

    default:

      SU2_MPI::Error("Fluid model not implemented for incompressible solver.", CURRENT_FUNCTION);
      break;
  }

  auxFluidModel->SetTDStateT(temperatureFreeStream, scalarInit);

  /*--- Density is proportional to the thermodynamic pressure, match one of the two to the initial value.
        The flamelet manifold tabulates the density, there the pressure cannot change it. ---*/

  const bool tabulatedDensity = (config->GetKindDensityModel() == IncDensitymodel::FLAMELET);

  if (!constantDensity) {
    if (densityInit && !tabulatedDensity) {
      pressureThermodynamic *= densityFreeStream / auxFluidModel->GetDensity();
      auxFluidModel->SetPressure(pressureThermodynamic);
      auxFluidModel->SetTDStateT(temperatureFreeStream, scalarInit);
    } else {
      densityFreeStream = auxFluidModel->GetDensity();
      config->SetDensityFreeStream(densityFreeStream);
    }
    config->SetPressureThermodynamic(pressureThermodynamic);
  }

  if (viscous) {
    for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++)
      config->SetMuPolyCoeffND(config->GetMuPolyCoeff(iVar), iVar);

    /*--- Use the fluid model to compute the dimensional viscosity/conductivity. ---*/

    auxFluidModel->SetLaminarViscosityModel(config);
    auxFluidModel->SetThermalConductivityModel(config);
    viscosityFreeStream = auxFluidModel->GetLaminarViscosity();
    config->SetViscosityFreeStream(viscosityFreeStream);
    thermalConductivityFreeStream = auxFluidModel->GetThermalConductivity();
    config->SetThermalConductivityFreeStream(thermalConductivityFreeStream);
    specificHeatCpFreeStream = auxFluidModel->GetCp();
    config->SetSpecificHeatCpFreeStream(specificHeatCpFreeStream);

    reynolds = densityFreeStream * modVelFreeStream / viscosityFreeStream;
    config->SetReynolds(reynolds);

    /*--- Turbulence kinetic energy ---*/

    tkeFreeStream = 3.0 / 2.0 *
                    (modVelFreeStream * modVelFreeStream * config->GetTurbulenceIntensityFreeStream() *
                     config->GetTurbulenceIntensityFreeStream());
  }

  /*--- The non-dim. scheme for incompressible flows uses the following ref. values:
     Reference length      = 1 m (fixed by default, grid in meters)
     Reference density     = liquid density or freestream (input)
     Reference velocity    = liquid velocity or freestream (input)
     Reference temperature = liquid temperature or freestream (input)
     Reference pressure    = Reference density * Reference velocity * Reference velocity
     Reference viscosity   = Reference Density * Reference velocity * Reference length
     This is the same non-dim. scheme as in the compressible solver.
     Note that the Re and Re Length are not used as part of initialization. ---*/

  if (config->GetRefIncNonDim() == DIMENSIONAL) {
    densityRef = 1.0;
    velocityRef = 1.0;
    temperatureRef = 1.0;
    pressureRef = 1.0;
  } else if (config->GetRefIncNonDim() == INITIAL_VALUES) {
    densityRef = densityFreeStream;
    velocityRef = modVelFreeStream;
    temperatureRef = temperatureFreeStream;
    pressureRef = densityRef * velocityRef * velocityRef;
  } else if (config->GetRefIncNonDim() == REFERENCE_VALUES) {
    densityRef = config->GetIncDensityRef();
    velocityRef = config->GetIncVelocityRef();
    temperatureRef = config->GetIncTemperatureRef();
    pressureRef = densityRef * velocityRef * velocityRef;
  }
  config->SetDensityRef(densityRef);
  config->SetVelocityRef(velocityRef);
  config->SetTemperatureRef(temperatureRef);
  config->SetPressureRef(pressureRef);

  /*--- More derived reference values ---*/

  lengthRef = 1.0;
  config->SetLengthRef(lengthRef);
  timeRef = lengthRef / velocityRef;
  config->SetTimeRef(timeRef);
  omegaRef = velocityRef / lengthRef;
  config->SetOmegaRef(omegaRef);
  forceRef = velocityRef * velocityRef / lengthRef;
  config->SetForceRef(forceRef);
  heatFluxRef = densityRef * velocityRef * velocityRef * velocityRef;
  config->SetHeatFluxRef(heatFluxRef);
  gasConstantRef = velocityRef * velocityRef / temperatureRef;
  config->SetGasConstantRef(gasConstantRef);
  viscosityRef = densityRef * velocityRef * lengthRef;
  config->SetViscosityRef(viscosityRef);
  conductivityRef = viscosityRef * gasConstantRef;
  config->SetConductivityRef(conductivityRef);

  /*--- Get the freestream energy. Only useful if energy equation is active. ---*/

  energyFreeStream = auxFluidModel->GetStaticEnergy() + 0.5 * modVelFreeStream * modVelFreeStream;
  if (tkeNeeded) {
    energyFreeStream += tkeFreeStream;
  };
  config->SetEnergyFreeStream(energyFreeStream);

  /*--- Auxilary (dimensional) FluidModel no longer needed. ---*/
  delete auxFluidModel;

  /*--- Compute mach number ---*/

  if (config->GetKindFluidModel() == CONSTANT_DENSITY) {
    mach = modVelFreeStream / sqrt(config->GetBulkModulus() / densityFreeStream);
  } else {
    mach = 0.0;
  }
  config->SetMach(mach);

  /*--- Divide by reference values, to compute the non-dimensional free-stream values ---*/

  pressureFreeStreamND = pressureFreeStream / config->GetPressureRef();
  config->SetPressureFreeStreamND(pressureFreeStreamND);
  pressureThermodynamicND = pressureThermodynamic / config->GetPressureRef();
  config->SetPressureThermodynamicND(pressureThermodynamicND);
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
  specificHeatCpND = config->GetSpecificHeatCpND();

  thermalExpansionCoeffND = config->GetThermalExpansionCoeff() * config->GetTemperatureRef();
  config->SetThermalExpansionCoeffND(thermalExpansionCoeffND);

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

  const su2double massDiffusivityND = config->GetDiffusivityConstant() / (velocityRef * lengthRef);
  config->SetDiffusivityConstantND(massDiffusivityND);

  /*--- Create one final fluid model object per OpenMP thread to be able to use them in parallel.
   *    GetFluidModel() should be used to automatically access the "right" object of each thread. ---*/

  assert(fluidModel.empty() && "Potential memory leak!");
  fluidModel.resize(omp_get_max_threads());

  for (auto& valFluidModel : fluidModel) {
    switch (config->GetKindFluidModel()) {
      case CONSTANT_DENSITY:
        valFluidModel =
            new CConstantDensity(densityFreeStreamND, specificHeatCpND, STD_REF_TEMP / config->GetTemperatureRef());
        break;

      case INC_IDEAL_GAS:
        valFluidModel = new CIncIdealGas(specificHeatCpND, gasConstantND, pressureThermodynamicND,
                                         STD_REF_TEMP / config->GetTemperatureRef());
        valFluidModel->SetTDStateT(temperatureFreeStreamND);
        break;

      case FLUID_MIXTURE:
        valFluidModel = new CFluidScalar(pressureThermodynamicND, config);
        valFluidModel->SetTDStateT(temperatureFreeStreamND, config->GetSpeciesInit());
        break;

      case FLUID_FLAMELET:
        valFluidModel = new CFluidFlamelet(config, pressureThermodynamic);
        valFluidModel->SetTDStateT(temperatureFreeStreamND, config->GetSpeciesInit());
        break;

      case FLUID_CANTERA:
        valFluidModel = new CFluidCantera(pressureThermodynamicND, config);
        valFluidModel->SetTDStateT(temperatureFreeStreamND, config->GetSpeciesInit());
        break;

      case INC_IDEAL_GAS_POLY:
        valFluidModel = new CIncIdealGasPolynomial<N_POLY_COEFFS>(gasConstantND, pressureThermodynamicND,
                                                                  STD_REF_TEMP / config->GetTemperatureRef());
        if (viscous) {
          /*--- Variable Cp model via polynomial. ---*/
          config->SetCpPolyCoeffND(config->GetCpPolyCoeff(0) / gasConstantRef, 0);
          for (iVar = 1; iVar < config->GetnPolyCoeffs(); iVar++)
            config->SetCpPolyCoeffND(config->GetCpPolyCoeff(iVar) * pow(temperatureRef, iVar) / gasConstantRef, iVar);
          valFluidModel->SetCpModel(config, temperatureFreeStreamND);
        }
        valFluidModel->SetTDStateT(temperatureFreeStreamND);
        break;
    }

    if (viscous) {
      /*--- Viscosity model via polynomial. ---*/

      config->SetMuPolyCoeffND(config->GetMuPolyCoeff(0) / viscosityRef, 0);
      for (iVar = 1; iVar < config->GetnPolyCoeffs(); iVar++)
        config->SetMuPolyCoeffND(config->GetMuPolyCoeff(iVar) * pow(temperatureRef, iVar) / viscosityRef, iVar);

      /*--- Conductivity model via polynomial. ---*/

      config->SetKtPolyCoeffND(config->GetKtPolyCoeff(0) / conductivityRef, 0);
      for (iVar = 1; iVar < config->GetnPolyCoeffs(); iVar++)
        config->SetKtPolyCoeffND(config->GetKtPolyCoeff(iVar) * pow(temperatureRef, iVar) / conductivityRef, iVar);

      /*--- Set up the transport property models. ---*/

      valFluidModel->SetLaminarViscosityModel(config);
      valFluidModel->SetThermalConductivityModel(config);
      valFluidModel->SetMassDiffusivityModel(config);
    }
  }

  energyFreeStreamND = GetFluidModel()->GetStaticEnergy() + 0.5 * modVelFreeStreamND * modVelFreeStreamND;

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

    if (config->GetRefIncNonDim() == DIMENSIONAL) {
      cout << "Incompressible flow: rho_ref, vel_ref, temp_ref, p_ref" << endl;
      cout << "are set to 1.0 in order to perform a dimensional calculation." << endl;
      if (dynamicGrid)
        cout << "Force coefficients computed using MACH_MOTION." << endl;
      else
        cout << "Force coefficients computed using initial values." << endl;
    } else if (config->GetRefIncNonDim() == INITIAL_VALUES) {
      cout << "Incompressible flow: rho_ref, vel_ref, and temp_ref" << endl;
      cout << "are based on the initial values, p_ref = rho_ref*vel_ref^2." << endl;
      if (dynamicGrid)
        cout << "Force coefficients computed using MACH_MOTION." << endl;
      else
        cout << "Force coefficients computed using initial values." << endl;
    } else if (config->GetRefIncNonDim() == REFERENCE_VALUES) {
      cout << "Incompressible flow: rho_ref, vel_ref, and temp_ref" << endl;
      cout << "are user-provided reference values, p_ref = rho_ref*vel_ref^2." << endl;
      if (dynamicGrid)
        cout << "Force coefficients computed using MACH_MOTION." << endl;
      else
        cout << "Force coefficients computed using reference values." << endl;
    }
    cout << "The reference area for force coeffs. is " << config->GetRefArea() << " m^2." << endl;
    cout << "The reference length for force coeffs. is " << config->GetRefLength() << " m." << endl;

    cout << "The pressure is decomposed into thermodynamic and dynamic components." << endl;
    cout << "The initial value of the dynamic pressure is 0." << endl;

    cout << "Mach number: " << config->GetMach();
    if (config->GetKindFluidModel() == CONSTANT_DENSITY) {
      cout << ", computed using the Bulk modulus." << endl;
    } else {
      cout << ", computed using fluid speed of sound." << endl;
    }

    cout << "For external flows, the initial state is imposed at the far-field." << endl;
    cout << "Angle of attack (deg): " << config->GetAoA() << ", computed using the initial velocity." << endl;
    cout << "Side slip angle (deg): " << config->GetAoS() << ", computed using the initial velocity." << endl;

    if (viscous) {
      cout << "Reynolds number per meter: " << config->GetReynolds() << ", computed using initial values." << endl;
      cout << "Reynolds number is a byproduct of inputs only (not used internally)." << endl;
    }
    cout << "SI units only. The grid should be dimensional (meters)." << endl;

    switch (config->GetKindDensityModel()) {
      case IncDensitymodel::CONSTANT:
        if (energy)
          cout << "Energy equation is active and decoupled." << endl;
        else
          cout << "No energy equation." << endl;
        break;

      case IncDensitymodel::BOUSSINESQ:
        if (energy) cout << "Energy equation is active and coupled through Boussinesq approx." << endl;
        break;

      case IncDensitymodel::VARIABLE:
        if (energy) cout << "Energy equation is active and coupled for variable density." << endl;
        break;

      case IncDensitymodel::FLAMELET:
        cout << "Energy equation is disabled and density is obtained through flamelet manifold." << endl;
        if (config->OptionIsSet("INIT_OPTION_INC"))
          cout << "INIT_OPTION_INC is not used, the density is looked up in the flamelet manifold." << endl;
        break;
    }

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

        case VISCOSITYMODEL::FLAMELET:
          modelTable << "FLAMELET";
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

        case VISCOSITYMODEL::COOLPROP:
          modelTable << "COOLPROP_VISCOSITY";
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

        case VISCOSITYMODEL::CANTERA:
          modelTable << "CANTERA";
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

        case VISCOSITYMODEL::POLYNOMIAL:
          modelTable << "POLYNOMIAL_VISCOSITY";
          for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
            stringstream ss;
            ss << iVar;
            if (config->GetMuPolyCoeff(iVar) != 0.0)
              nonDimTable << "Mu(T) Poly. Coeff. " + ss.str() << config->GetMuPolyCoeff(iVar)
                          << config->GetMuPolyCoeff(iVar) / config->GetMuPolyCoeffND(iVar) << "-"
                          << config->GetMuPolyCoeffND(iVar);
          }
          unit.str("");
          nonDimTable.PrintFooter();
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

        case CONDUCTIVITYMODEL::FLAMELET:
          modelTable << "FLAMELET";
          unit << "W/m^2.K";
          nonDimTable << "Molecular Cond."
                      << "--"
                      << "--" << unit.str() << config->GetThermalConductivityConstantND();
          unit.str("");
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

        case CONDUCTIVITYMODEL::CANTERA:
          modelTable << "CANTERA";
          unit << "W/m^2.K";
          nonDimTable << "Molecular Cond."
                      << "--"
                      << "--" << unit.str() << config->GetThermalConductivityConstantND();
          unit.str("");
          break;

        case CONDUCTIVITYMODEL::POLYNOMIAL:
          modelTable << "POLYNOMIAL";
          for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
            stringstream ss;
            ss << iVar;
            if (config->GetKtPolyCoeff(iVar) != 0.0)
              nonDimTable << "Kt(T) Poly. Coeff. " + ss.str() << config->GetKtPolyCoeff(iVar)
                          << config->GetKtPolyCoeff(iVar) / config->GetKtPolyCoeffND(iVar) << "-"
                          << config->GetKtPolyCoeffND(iVar);
          }
          unit.str("");
          nonDimTable.PrintFooter();
          break;
      }
    } else {
      modelTable << "-"
                 << "-";
    }

    switch (config->GetKindFluidModel()) {
      case CONSTANT_DENSITY:
        modelTable << "CONSTANT_DENSITY";
        if (energy) {
          unit << "N.m/kg.K";
          nonDimTable << "Spec. Heat (Cp)" << config->GetSpecificHeatCp()
                      << config->GetSpecificHeatCp() / config->GetSpecificHeatCpND() << unit.str()
                      << config->GetSpecificHeatCpND();
          unit.str("");
        }
        if (boussinesq) {
          unit << "K^-1";
          nonDimTable << "Thermal Exp." << config->GetThermalExpansionCoeff()
                      << config->GetThermalExpansionCoeff() / config->GetThermalExpansionCoeffND() << unit.str()
                      << config->GetThermalExpansionCoeffND();
          unit.str("");
        }
        unit << "Pa";
        nonDimTable << "Bulk Modulus" << config->GetBulkModulus() << 1.0 << unit.str() << config->GetBulkModulus();
        unit.str("");
        nonDimTable.PrintFooter();
        break;

      case INC_IDEAL_GAS:
        modelTable << "INC_IDEAL_GAS";
        unit << "N.m/kg.K";
        nonDimTable << "Spec. Heat (Cp)" << config->GetSpecificHeatCp()
                    << config->GetSpecificHeatCp() / config->GetSpecificHeatCpND() << unit.str()
                    << config->GetSpecificHeatCpND();
        unit.str("");
        unit << "g/mol";
        nonDimTable << "Molecular weight" << config->GetMolecularWeight() << 1.0 << unit.str()
                    << config->GetMolecularWeight();
        unit.str("");
        unit << "N.m/kg.K";
        nonDimTable << "Gas Constant" << config->GetGasConstant() << config->GetGasConstantRef() << unit.str()
                    << config->GetGasConstantND();
        unit.str("");
        unit << "Pa";
        nonDimTable << "Therm. Pressure" << config->GetPressureThermodynamic() << config->GetPressureRef() << unit.str()
                    << config->GetPressureThermodynamicND();
        unit.str("");
        nonDimTable.PrintFooter();
        break;

      case FLUID_MIXTURE:
        modelTable << "FLUID_MIXTURE";
        unit << "N.m/kg.K";
        nonDimTable << "Spec. Heat (Cp)" << config->GetSpecificHeatCp()
                    << config->GetSpecificHeatCp() / config->GetSpecificHeatCpND() << unit.str()
                    << config->GetSpecificHeatCpND();
        unit.str("");
        unit << "g/mol";
        nonDimTable << "Molecular weight" << config->GetMolecularWeight() << 1.0 << unit.str()
                    << config->GetMolecularWeight();
        unit.str("");
        unit << "N.m/kg.K";
        nonDimTable << "Gas Constant" << config->GetGasConstant() << config->GetGasConstantRef() << unit.str()
                    << config->GetGasConstantND();
        unit.str("");
        unit << "Pa";
        nonDimTable << "Therm. Pressure" << config->GetPressureThermodynamic() << config->GetPressureRef() << unit.str()
                    << config->GetPressureThermodynamicND();
        unit.str("");
        nonDimTable.PrintFooter();
        break;

      case FLUID_FLAMELET:
        modelTable << "FLAMELET";
        unit << "N.m/kg.K";
        nonDimTable << "Spec. Heat (Cp)"
                    << "--"
                    << "--" << unit.str() << config->GetSpecificHeatCpND();
        unit.str("");
        unit << "g/mol";
        nonDimTable << "Molecular weight"
                    << "--"
                    << "--" << unit.str() << config->GetMolecularWeight();
        unit.str("");
        unit << "N.m/kg.K";
        nonDimTable << "Gas Constant"
                    << "--" << config->GetGasConstantRef() << unit.str() << config->GetGasConstantND();
        unit.str("");
        unit << "Pa";
        nonDimTable << "Therm. Pressure" << config->GetPressureThermodynamic() << config->GetPressureRef() << unit.str()
                    << config->GetPressureThermodynamicND();
        unit.str("");
        nonDimTable.PrintFooter();
        break;

      case FLUID_CANTERA:
        modelTable << "CANTERA";
        if (viscous) {
          unit << "N.m/kg.K";
          nonDimTable << "Spec. Heat (Cp)" << config->GetSpecificHeatCpFreeStream() << 1.0 << unit.str()
                      << config->GetSpecificHeatCpFreeStream();
          unit.str("");
        }
        unit << "Pa";
        nonDimTable << "Therm. Pressure" << config->GetPressureThermodynamic() << config->GetPressureRef() << unit.str()
                    << config->GetPressureThermodynamicND();
        unit.str("");
        nonDimTable.PrintFooter();
        break;

      case INC_IDEAL_GAS_POLY:
        modelTable << "INC_IDEAL_GAS_POLY";
        unit.str("");
        unit << "g/mol";
        nonDimTable << "Molecular weight" << config->GetMolecularWeight() << 1.0 << unit.str()
                    << config->GetMolecularWeight();
        unit.str("");
        unit << "N.m/kg.K";
        nonDimTable << "Gas Constant" << config->GetGasConstant() << config->GetGasConstantRef() << unit.str()
                    << config->GetGasConstantND();
        unit.str("");
        unit << "Pa";
        nonDimTable << "Therm. Pressure" << config->GetPressureThermodynamic() << config->GetPressureRef() << unit.str()
                    << config->GetPressureThermodynamicND();
        unit.str("");
        for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
          stringstream ss;
          ss << iVar;
          if (config->GetCpPolyCoeff(iVar) != 0.0)
            nonDimTable << "Cp(T) Poly. Coeff. " + ss.str() << config->GetCpPolyCoeff(iVar)
                        << config->GetCpPolyCoeff(iVar) / config->GetCpPolyCoeffND(iVar) << "-"
                        << config->GetCpPolyCoeffND(iVar);
        }
        unit.str("");
        nonDimTable.PrintFooter();
        break;
    }

    nonDimTableOut << "-- Initial and free-stream conditions:" << endl;
    nonDimTable.PrintHeader();

    if (config->GetSystemMeasurements() == SI)
      unit << "Pa";
    else if (config->GetSystemMeasurements() == US)
      unit << "psf";
    nonDimTable << "Dynamic Pressure" << config->GetPressureFreeStream() << config->GetPressureRef() << unit.str()
                << config->GetPressureFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "Pa";
    else if (config->GetSystemMeasurements() == US)
      unit << "psf";
    nonDimTable << "Total Pressure"
                << config->GetPressureFreeStream() + 0.5 * config->GetDensityFreeStream() *
                                                         config->GetModVelFreeStream() * config->GetModVelFreeStream()
                << config->GetPressureRef() << unit.str()
                << config->GetPressureFreeStreamND() + 0.5 * config->GetDensityFreeStreamND() *
                                                           config->GetModVelFreeStreamND() *
                                                           config->GetModVelFreeStreamND();
    unit.str("");
    if (config->GetSystemMeasurements() == SI)
      unit << "kg/m^3";
    else if (config->GetSystemMeasurements() == US)
      unit << "slug/ft^3";
    nonDimTable << "Density" << config->GetDensityFreeStream() << config->GetDensityRef() << unit.str()
                << config->GetDensityFreeStreamND();
    unit.str("");
    if (energy) {
      if (config->GetSystemMeasurements() == SI)
        unit << "K";
      else if (config->GetSystemMeasurements() == US)
        unit << "R";
      nonDimTable << "Temperature" << config->GetTemperatureFreeStream() << config->GetTemperatureRef() << unit.str()
                  << config->GetTemperatureFreeStreamND();
      unit.str("");
    }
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

void CIncEulerSolver::SetReferenceValues(const CConfig& config) {
  SU2_ZONE_SCOPED

  /*--- Evaluate reference values for non-dimensionalization. For dimensional or non-dim
   based on initial values, use the far-field state (inf). For a custom non-dim based
   on user-provided reference values, use the ref values to compute the forces. ---*/

  su2double refDensity, refVel2;

  if ((config.GetRefIncNonDim() == DIMENSIONAL) || (config.GetRefIncNonDim() == INITIAL_VALUES)) {
    refDensity = densityInf;
    refVel2 = GeometryToolbox::SquaredNorm(nDim, velocityInf);
  } else {
    refDensity = config.GetIncDensityRef();
    refVel2 = pow(config.GetIncVelocityRef(), 2);
  }

  dynamicPressureRef = 0.5 * refDensity * refVel2;

  if (dynamicPressureRef < EPS) {
    dynamicPressureRef = 1.0;
  }

  aeroCoeffForceRef = dynamicPressureRef * config.GetRefArea();
}

void CIncEulerSolver::CommonPreprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                          unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                          bool output) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  const bool centerJst =
      (config->GetKindCenteredFlow() == CENTERED::JST || config->GetKindCenteredFlow() == CENTERED::LD2) &&
      (iMesh == MESH_0);
  const bool outlet = (config->GetnMarkerOutlet() != 0);
  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  /*--- Set the primitive variables ---*/

  OmpMasterAssignBarrier(errorCounter, 0);

  SU2_OMP_ATOMIC
  errorCounter += SetPrimitiveVariables(solverContainer, config);

  /*--- InnerIter is not reset while recording the discrete adjoint tape. ---*/
  if (dualTime && (config->GetInnerIter() == 0 || AD::TapeActive())) {
    RecomputeDensityTimeN(solverContainer, config);
  }

  if ((iMesh == MESH_0) && (config->GetCommLevel() == COMM_FULL)) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      unsigned long tmp = errorCounter;
      SU2_MPI::Allreduce(&tmp, &errorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      config->SetNonphysicalPoints(errorCounter);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Artificial dissipation ---*/

  if (center && !output) {
    SetMaxEigenvalue(geometry, config);
    if (centerJst) {
      SetCenteredDissipationSensor(geometry, config);
      SetUndividedLaplacian(geometry, config);
    }
  }

  /*--- Update the beta value based on the maximum velocity. ---*/

  if (!pressureBased) SetBetaParameter(geometry, solverContainer, config, iMesh);

  /*--- Update the pressure range in the domain for target outflow mass flow rate. ---*/

  SetRangePressure(geometry, solverContainer, config, iMesh);

  /*--- Compute properties needed for mass flow BCs. ---*/

  if (outlet) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(GetOutletProperties(geometry, config, iMesh, output);)
  }

  /*--- Reset flag for strong BCs. Not on the output call at the end of the momentum iteration: the
   *    flags set by the BCs are used afterwards by the momentum coefficients and the corrections. ---*/
  if (pressureBased && !output) {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) nodes->ResetStrongBC(iPoint);
    END_SU2_OMP_FOR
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

void CIncEulerSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                    unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                    bool output) {
  SU2_ZONE_SCOPED
  const auto innerIter = config->GetInnerIter();
  const bool muscl = config->GetMUSCLFlow() && (iMesh == MESH_0);
  const bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE) && (innerIter <= config->GetLimiterIter());
  const bool vanAlbada = (config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE);

  /*--- Common preprocessing steps. ---*/

  CommonPreprocessing(geometry, solverContainer, config, iMesh, iRKStep, runTimeEqSystem, output);

  /*--- Source_Residual needs the pressure gradient to build the pressure-based solver's
  momentum source term. For a viscous run CIncNSSolver::Preprocessing computes it unconditionally,
  but this inviscid path otherwise only computes Gradient_Reconstruction, and only when MUSCL is
  on - which silently leaves the pressure gradient at zero for an inviscid PB run with
  MUSCL_FLOW=NO, or with mismatched reconstruction/base gradient methods. ---*/

  if (pressureBased) {
    switch (config->GetKindGradientMethod()) {
      case GREEN_GAUSS:
        SetPrimitiveGradientGG(geometry, config);
        break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES:
        SetPrimitiveGradientLS(geometry, config);
        break;
      default:
        break;
    }
  }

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

unsigned long CIncEulerSolver::SetPrimitiveVariables(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, nonPhysicalPoints = 0;

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Incompressible flow, primitive variables ---*/

    auto physical = nodes->SetPrimVar(iPoint, GetFluidModel());

    /* Check for non-realizable states for reporting. */

    if (!physical) nonPhysicalPoints++;
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  return nonPhysicalPoints;
}

void CIncEulerSolver::RecomputeDensityTimeN(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Only variable-density (non-constant) cases allocate the density history. ---*/
  if (config->GetKindDensityModel() == IncDensitymodel::CONSTANT) return;

  const bool secondOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  CVariable* speciesNodes =
      (solverContainer[SPECIES_SOL] != nullptr) ? solverContainer[SPECIES_SOL]->GetNodes() : nullptr;

  /*--- The species solver only exists on the fine grid; MG with scalar-dependent density is rejected in CConfig. ---*/
  const bool needsScalars = (config->GetKindSpeciesModel() != SpeciesModel::NONE);
  if (needsScalars && speciesNodes == nullptr) return;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Per-thread fluid model, mirroring the recipe in SetPrimitive_Variables. ---*/
    CFluidModel* valFluidModel = GetFluidModel();

    const su2double* scalarN = speciesNodes ? speciesNodes->GetSolutionTimeN(iPoint) : nullptr;
    const su2double enthalpyN = nodes->GetSolutionTimeN(iPoint, nDim + 1);
    valFluidModel->SetTDStateH(enthalpyN, scalarN);
    nodes->SetDensityTimeN(iPoint, valFluidModel->GetDensity());

    if (secondOrder) {
      const su2double* scalarN1 = speciesNodes ? speciesNodes->GetSolutionTimeN1(iPoint) : nullptr;
      const su2double enthalpyN1 = nodes->GetSolutionTimeN1(iPoint, nDim + 1);
      valFluidModel->SetTDStateH(enthalpyN1, scalarN1);
      nodes->SetDensityTimeN1(iPoint, valFluidModel->GetDensity());
    }
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                  unsigned long iteration) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the viscous eigenvalue. ---*/
  struct LambdaVisc {
    const bool energy;

    LambdaVisc(bool e) : energy(e) {}

    FORCEINLINE su2double Lambda(su2double lamVisc, su2double eddyVisc, su2double rho, su2double k,
                                 su2double cv) const {
      su2double lambda1 = (4.0 / 3.0) * (lamVisc + eddyVisc);
      su2double lambda2 = 0.0;
      if (energy) lambda2 = k / cv;
      return (lambda1 + lambda2) / rho;
    }

    FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      su2double thermalCond = 0.5 * (nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivity(jPoint));
      su2double laminarVisc = 0.5 * (nodes.GetLaminarViscosity(iPoint) + nodes.GetLaminarViscosity(jPoint));
      su2double eddyVisc = 0.5 * (nodes.GetEddyViscosity(iPoint) + nodes.GetEddyViscosity(jPoint));
      su2double density = 0.5 * (nodes.GetDensity(iPoint) + nodes.GetDensity(jPoint));
      su2double cv = 0.5 * (nodes.GetSpecificHeatCv(iPoint) + nodes.GetSpecificHeatCv(jPoint));
      return Lambda(laminarVisc, eddyVisc, density, thermalCond, cv);
    }

    FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint) const {
      su2double thermalCond = nodes.GetThermalConductivity(iPoint);
      su2double laminarVisc = nodes.GetLaminarViscosity(iPoint);
      su2double eddyVisc = nodes.GetEddyViscosity(iPoint);
      su2double density = nodes.GetDensity(iPoint);
      su2double cv = nodes.GetSpecificHeatCv(iPoint);
      return Lambda(laminarVisc, eddyVisc, density, thermalCond, cv);
    }

  } lambdaVisc(config->GetEnergyEquation());

  if (pressureBased) {
    /* Define an object to compute the speed of sound, as the speed of sound is theoretically infinite,
    this makes no sense. However to be able to reuse the time step routine we artificially define the speed of sound
    to be zero such that a regular advective time step is computed */
    struct SoundSpeed {
      FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint,
                                       unsigned long jPoint = 0) const {
        return 0.0;
      }

    } soundSpeed;

    /*--- Now instantiate the generic implementation with the two functors above. ---*/

    SetTimeStepImpl(soundSpeed, lambdaVisc, geometry, solverContainer, config, iMesh, iteration);

  } else {
    /*--- Define an object to compute the speed of sound. ---*/
    struct SoundSpeed {
      FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint,
                                       unsigned long jPoint) const {
        return sqrt(0.5 * (nodes.GetBetaInc2(iPoint) + nodes.GetBetaInc2(jPoint)));
      }

      FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint) const {
        return sqrt(nodes.GetBetaInc2(iPoint));
      }

    } soundSpeed;

    /*--- Now instantiate the generic implementation with the two functors above. ---*/

    SetTimeStepImpl(soundSpeed, lambdaVisc, geometry, solverContainer, config, iMesh, iteration);
  }
}

void CIncEulerSolver::CenteredResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                       unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer.Get(CONV_TERM);

  unsigned long iPoint, jPoint;

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool jstScheme =
      ((config->GetKindCenteredFlow() == CENTERED::JST || config->GetKindCenteredFlow() == CENTERED::LD2) &&
       (iMesh == MESH_0));
  const bool boundedScalar = config->GetBoundedScalar();
  const bool ld2Scheme = (config->GetKindCenteredFlow() == CENTERED::LD2);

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

      /*--- Points in edge, set normal vectors, and number of neighbors ---*/

      iPoint = geometry->edges->GetNode(iEdge, 0);
      jPoint = geometry->edges->GetNode(iEdge, 1);
      numerics->SetNormal(geometry->edges->GetNormal(iEdge));
      numerics->SetNeighbor(geometry->nodes->GetnNeighbor(iPoint), geometry->nodes->GetnNeighbor(jPoint));

      /*--- Set primitive variables w/o reconstruction ---*/

      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(jPoint));

      /*--- Set the largest convective eigenvalue ---*/

      numerics->SetLambda(nodes->GetLambda(iPoint), nodes->GetLambda(jPoint));

      /*--- Set undivided laplacian and pressure-based sensor ---*/

      if (jstScheme) {
        numerics->SetUndividedLaplacian(nodes->GetUndividedLaplacian(iPoint), nodes->GetUndividedLaplacian(jPoint));
        numerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(jPoint));
      }

      if (ld2Scheme) {
        numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(jPoint));
        if (!geometry->nodes->GetPeriodicBoundary(iPoint) ||
            (geometry->nodes->GetPeriodicBoundary(iPoint) && !geometry->nodes->GetPeriodicBoundary(jPoint))) {
          numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(jPoint));
        } else {
          numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));
        }
      }

      /*--- Grid movement ---*/

      if (dynamicGrid) {
        numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));
      }

      /*--- Set the edge mass flux ---*/

      if (pressureBased) numerics->SetMassFlux(edgeMassFluxes[iEdge]);

      /*--- Compute residuals, and Jacobians ---*/

      auto convResidual = numerics->ComputeResidual(config);

      if (boundedScalar) edgeMassFluxes[iEdge] = convResidual[0];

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

  /*--- Restore preaccumulation and adjoint evaluation state. ---*/
  AD::ResumePreaccumulation(pausePreacc);
  if (!reducerStrategy) AD::EndNoSharedReading();

  if (reducerStrategy) {
    SumEdgeFluxes(geometry);
    if (implicit) jacobian.SetDiagonalAsColumnSum();
  }
}

CIncFluxData CIncEulerSolver::GetIncFluxData(const CSolver* const* solvers) const {
  CIncFluxData data;
  if (solvers[TURB_SOL]) data.turbVars = solvers[TURB_SOL]->GetNodes();
  if (solvers[SPECIES_SOL]) data.speciesVars = solvers[SPECIES_SOL]->GetNodes();
  data.fluidModels = fluidModel.data();
  return data;
}

void CIncEulerSolver::InstantiateEdgeNumerics(const CSolver* const* solvers, const CConfig* config) {
  SU2_ZONE_SCOPED

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    edgeNumerics = CNumericsSIMD::CreateIncNumerics(*config, nDim, mgLevel, GetIncFluxData(solvers));
    if (!edgeNumerics) SU2_MPI::Error("The numerical scheme has no flux kernel.", CURRENT_FUNCTION);
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CIncEulerSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                     unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- The upwind scheme of the artificial compressibility method (FDS) is implemented by a flux kernel. ---*/
  if (!pressureBased) {
    EdgeFluxResidual(geometry, solverContainer, config);
    return;
  }

  CNumerics* numerics = numericsContainer.Get(CONV_TERM);

  /*--- Static arrays of MUSCL-reconstructed primitives and secondaries (thread safety). ---*/
  su2double primitiveI[MAXNVAR] = {0.0}, primitiveJ[MAXNVAR] = {0.0};

  unsigned long iPoint, jPoint, counterLocal = 0;

  SU2_OMP_MASTER
  errorCounter = 0;
  END_SU2_OMP_MASTER

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool muscl = (config->GetMUSCLFlow() && (iMesh == MESH_0));
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE);
  const bool vanAlbada = (config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE);
  const bool boundedScalar = config->GetBoundedScalar();
  const bool multicomponent = config->GetMulticomponentFluid();

  const su2double kappa = config->GetMUSCLKappaFlow();
  const su2double musclRamp = config->GetMUSCLRampValue() * config->GetNewtonKrylovRelaxation();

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

      iPoint = geometry->edges->GetNode(iEdge, 0);
      jPoint = geometry->edges->GetNode(iEdge, 1);
      numerics->SetNormal(geometry->edges->GetNormal(iEdge));

      /*--- Grid movement ---*/

      if (dynamicGrid) numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));

      /*--- Get primitive variables ---*/

      auto vI = nodes->GetPrimitive(iPoint);
      auto vJ = nodes->GetPrimitive(jPoint);

      /*--- High order reconstruction using MUSCL strategy ---*/

      if (muscl) {
        auto coordI = geometry->nodes->GetCoord(iPoint);
        auto coordJ = geometry->nodes->GetCoord(jPoint);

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

          primitiveI[iVar] = vI[iVar] + 0.5 * limI * projectGradI;
          primitiveJ[iVar] = vJ[iVar] - 0.5 * limJ * projectGradJ;
        }

        for (auto iVar = nPrimVarGrad; iVar < nPrimVar; iVar++) {
          primitiveI[iVar] = vI[iVar];
          primitiveJ[iVar] = vJ[iVar];
        }
        /*--- A failed evaluation of the fluid state is a non-physical reconstruction, like a negative temperature.
         * ---*/
        bool temperatureFailed = false;
        if (multicomponent) {
          const su2double* scalarI = solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(iPoint);
          const su2double* scalarJ = solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(jPoint);
          const bool failedI = IncompressibleFlow::ConsistentExtrapolation(GetFluidModel(), nDim, scalarI, primitiveI);
          const bool failedJ = IncompressibleFlow::ConsistentExtrapolation(GetFluidModel(), nDim, scalarJ, primitiveJ);
          temperatureFailed = failedI || failedJ;
        }

        /*--- Check for non-physical solutions after reconstruction. If found,
         use the cell-average value of the solution. This results in a locally
         first-order approximation, but this is typically only active
         during the start-up of a calculation or difficult transients. For
         incompressible flow, only the temperature and density need to be
         checked. Pressure is the dynamic pressure (can be negative). ---*/

        if (config->GetEnergyEquation() || temperatureFailed) {
          bool badRecon = temperatureFailed;
          if (config->GetEnergyEquation()) {
            const bool negTemperatureI = (primitiveI[primIdx.Temperature()] < 0.0);
            const bool negTemperatureJ = (primitiveJ[primIdx.Temperature()] < 0.0);

            const bool negDensityI = (primitiveI[primIdx.Density()] < 0.0);
            const bool negDensityJ = (primitiveJ[primIdx.Density()] < 0.0);

            badRecon = badRecon || negTemperatureI || negTemperatureJ || negDensityI || negDensityJ;
          }
          badRecon = nodes->UpdateNonPhysicalEdgeCounter(iEdge, badRecon);
          counterLocal += badRecon;

          if (badRecon) {
            for (auto iVar = 0u; iVar < nPrimVar; iVar++) {
              primitiveI[iVar] = vI[iVar];
              primitiveJ[iVar] = vJ[iVar];
            }
          }
        }

        numerics->SetPrimitive(primitiveI, primitiveJ);

      } else {
        /*--- Set primitive variables without reconstruction ---*/

        numerics->SetPrimitive(vI, vJ);
      }

      /*--- Set the edge mass flux ---*/

      if (pressureBased) numerics->SetMassFlux(edgeMassFluxes[iEdge]);

      /*--- Compute the residual ---*/

      auto convResidual = numerics->ComputeResidual(config);

      if (boundedScalar) edgeMassFluxes[iEdge] = convResidual[0];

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

void CIncEulerSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                     unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Pick one numerics object per thread. ---*/
  CNumerics* numerics = numericsContainer.Get(SOURCE_FIRST_TERM);

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool rotatingFrame = config->GetRotatingFrame();
  const bool axisymmetric = config->GetAxisymmetric();
  const bool bodyForce = config->GetBodyForce();
  const bool boussinesq = (config->GetKindDensityModel() == IncDensitymodel::BOUSSINESQ);
  const bool viscous = config->GetViscous();
  const bool radiation = config->AddRadiation();
  const bool volHeat = config->GetHeatSource();
  const bool turbulent = (config->GetKindTurbModel() != TurbModel::NONE);
  const bool energy = config->GetEnergyEquation();
  const bool streamwisePeriodic = (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE);
  const bool streamwisePeriodicTemperature = config->GetStreamwisePeriodicTemperature();
  const bool multicomponent = config->GetMulticomponentFluid();

  AD::StartNoSharedReading();

  if (pressureBased) {
    /*--- Add pressure source term (V * gradp) ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        linSysRes(iPoint, iDim + 1) +=
            geometry->nodes->GetVolume(iPoint) * nodes->GetGradientPrimitive(iPoint, primIdx.Pressure(), iDim);
    }
    END_SU2_OMP_FOR
  }

  if (bodyForce) {
    /*--- Loop over all points ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Load the conservative variables ---*/

      numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Set incompressible density  ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint), nodes->GetDensity(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the body force source residual ---*/

      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add the source valResidual to the total ---*/

      linSysRes.AddBlock(iPoint, valResidual);
    }
    END_SU2_OMP_FOR
  }

  if (boussinesq) {
    /*--- Loop over all points ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Load the conservative variables ---*/

      numerics->SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Set incompressible density  ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint), nodes->GetDensity(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the boussinesq source residual ---*/

      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add the source valResidual to the total ---*/

      linSysRes.AddBlock(iPoint, valResidual);
    }
    END_SU2_OMP_FOR
  }

  if (rotatingFrame) {
    /*--- Loop over all points ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Load the primitive variables ---*/

      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

      /*--- Set incompressible density ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint), 0.0);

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
  }

  AD::EndNoSharedReading();

  if (axisymmetric) {
    /*--- For viscous problems, we need an additional gradient. ---*/

    if (viscous) {
      AD::StartNoSharedReading();

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
        su2double yCoord = geometry->nodes->GetCoord(iPoint, 1);
        su2double yVelocity = nodes->GetVelocity(iPoint, 1);
        su2double totalViscosity = (nodes->GetLaminarViscosity(iPoint) + nodes->GetEddyViscosity(iPoint));
        su2double auxVar = 0.0;
        if (yCoord > EPS) auxVar = totalViscosity * yVelocity / yCoord;

        /*--- Set the auxiliary variable for this node. ---*/

        nodes->SetAuxVar(iPoint, 0, auxVar);
      }
      END_SU2_OMP_FOR

      AD::EndNoSharedReading();

      /*--- Compute the auxiliary variable gradient with GG or WLS. ---*/

      if (config->GetKindGradientMethod() == GREEN_GAUSS) {
        SetAuxVarGradientGG(geometry, config);
      }
      if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
        SetAuxVarGradientLS(geometry, config);
      }
    }

    /*--- loop over points ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Conservative variables w/o reconstruction ---*/

      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

      /*--- Set incompressible density  ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint), nodes->GetDensity(iPoint));

      /*--- Set control volume ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Set y coordinate ---*/

      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));

      /*--- If viscous, we need gradients for extra terms. ---*/

      if (viscous) {
        /*--- Gradient of the primitive variables ---*/

        numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nullptr);

        /*--- Load the aux variable gradient that we already computed. ---*/

        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

        if (multicomponent && energy) {
          /*--- retrieve number of species that are solved and set maximum static array ---*/
          int nSpecies = config->GetnSpecies();
          /*--- Obtain fluid model for computing the enthalpy diffusion terms. ---*/
          CFluidModel* valFluidModel = solverContainer[FLOW_SOL]->GetFluidModel();
          /*--- retrieve species gradient needed for multicomponent. ---*/
          CMatrixView<const su2double> speciesGradI = solverContainer[SPECIES_SOL]->GetNodes()->GetGradient(iPoint);
          /*--- Set thermodynamic state. ---*/
          valFluidModel->SetTDStateT(nodes->GetTemperature(iPoint),
                                     solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(iPoint));
          /*--- Get enthalpy diffusion terms and its gradients(for implicit). ---*/
          su2double enthalpyDiffusionI[MAX_TRANSPORTED_SPECIES]{0.0};
          su2double gradEnthalpyDiffusionI[MAX_TRANSPORTED_SPECIES]{0.0};
          valFluidModel->GetEnthalpyDiffusivity(enthalpyDiffusionI);
          if (implicit) valFluidModel->GetGradEnthalpyDiffusivity(gradEnthalpyDiffusionI);
          /*--- Compute Enthalpy diffusion flux and its jacobian (for implicit iterations) ---*/
          su2double fluxEnthalpyDiffusion = 0.0;
          su2double jacFluxEnthalpyDiffusion = 0.0;
          for (int iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
            fluxEnthalpyDiffusion += enthalpyDiffusionI[iSpecies] * speciesGradI[iSpecies][1];
            if (implicit) jacFluxEnthalpyDiffusion += gradEnthalpyDiffusionI[iSpecies] * speciesGradI[iSpecies][1];
          }

          /*--- Set heat flux and jacobian (for implicit) due to enthalpy diffusion ---*/

          numerics->SetHeatFluxDiffusion(fluxEnthalpyDiffusion);
          if (implicit) numerics->SetJacHeatFluxDiffusion(jacFluxEnthalpyDiffusion);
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

  if (radiation) {
    AD::StartNoSharedReading();

    CNumerics* secondNumerics = numericsContainer.Get(SOURCE_SECOND_TERM);

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Store the radiation source term ---*/

      secondNumerics->SetRadVarSource(solverContainer[RAD_SOL]->GetNodes()->GetRadiativeSourceTerm(iPoint));

      /*--- Set control volume ---*/

      secondNumerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Set Cp (for implicit) ---*/

      if (implicit) secondNumerics->SetSpecificHeat(nodes->GetSpecificHeatCp(iPoint), 0.0);

      /*--- Compute the residual ---*/

      auto valResidual = secondNumerics->ComputeResidual(config);

      /*--- Add Residual ---*/

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Implicit part ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      if (volHeat) {
        if (solverContainer[RAD_SOL]->GetNodes()->GetVolHeatSource(iPoint)) {
          auto volume = geometry->nodes->GetVolume(iPoint);

          /*--- Subtract integrated source from the valResidual. ---*/
          linSysRes(iPoint, nDim + 1) -= config->GetHeatSourceVal() * volume;
        }
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }

  if (streamwisePeriodic) {
    /*--- For turbulent streamwise periodic problems w/ energy eq, we need an additional gradient of Eddy viscosity.
     * ---*/
    if (streamwisePeriodicTemperature && turbulent) {
      AD::StartNoSharedReading();

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
        /*--- Set the auxiliary variable, Eddy viscosity mu_t, for this node. ---*/
        nodes->SetAuxVar(iPoint, 0, nodes->GetEddyViscosity(iPoint));
      }
      END_SU2_OMP_FOR

      AD::EndNoSharedReading();

      /*--- Compute the auxiliary variable gradient with GG or WLS. ---*/
      if (config->GetKindGradientMethod() == GREEN_GAUSS) {
        SetAuxVarGradientGG(geometry, config);
      }
      if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
        SetAuxVarGradientLS(geometry, config);
      }

    }  // if turbulent

    if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
      /*---------------------------------------------------------------------------------------------*/
      /*--- Update the Pressure Drop [Pa] for the Momentum source term if Massflow is prescribed. ---*/
      /*--- The Pressure drop is iteratively adapted to result in the prescribed Target-Massflow. ---*/
      /*---------------------------------------------------------------------------------------------*/

      /*--- Compute update to Delta p based on massflow-difference ---*/
      const su2double averageDensityGlobal = sPvals.streamwisePeriodicAvgDensity;
      const su2double areaGlobal = sPvals.streamwisePeriodicBoundaryArea;
      const su2double targetMassFlow =
          config->GetStreamwisePeriodicTargetMassFlow() / (config->GetDensityRef() * config->GetVelocityRef());
      const su2double massFlowGlobal = sPvals.streamwisePeriodicMassFlow;
      const su2double ddP =
          0.5 / (averageDensityGlobal * pow(areaGlobal, 2)) * (pow(targetMassFlow, 2) - pow(massFlowGlobal, 2));

      /*--- Store updated pressure difference ---*/
      const su2double dampingFactor = config->GetIncOutletDamping();
      sPvalsUpdated = sPvals;
      sPvalsUpdated.streamwisePeriodicPressureDrop += dampingFactor * ddP;
      if (!config->GetDiscreteAdjoint()) sPvals = sPvalsUpdated;

      /*--- Set delta_p, m_dot, inlet_T, integrated_heat ---*/
      numerics->SetStreamwisePeriodicValues(sPvalsUpdated);
    } else {
      numerics->SetStreamwisePeriodicValues(sPvals);
    }

    AD::StartNoSharedReading();

    /*--- Loop over all points ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      /*--- Load the primitive variables ---*/
      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

      /*--- Set incompressible density ---*/
      numerics->SetDensity(nodes->GetDensity(iPoint), 0.0);

      /*--- Load the volume of the dual mesh cell ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Load the aux variable gradient that we already computed. ---*/
      if (streamwisePeriodicTemperature && turbulent)
        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

      /*--- Compute the streamwise periodic source residual and add to the total ---*/
      auto valResidual = numerics->ComputeResidual(config);
      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Add the implicit Jacobian contribution ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

    }  // for iPoint
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();

    if (!streamwisePeriodicTemperature && energy) {
      CNumerics* secondNumerics = numericsContainer.Get(SOURCE_SECOND_TERM);

      /*--- Set delta_p, m_dot, inlet_T, integrated_heat ---*/
      secondNumerics->SetStreamwisePeriodicValues(sPvals);

      /*--- This bit acts as a boundary condition rather than a source term. But logically it fits better here. ---*/
      for (auto iMarker = 0ul; iMarker < config->GetnMarkerAll(); iMarker++) {
        /*--- Only "inlet"/donor periodic marker ---*/
        if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY && config->GetMarkerAllPerBound(iMarker) == 1) {
          SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
          for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
            auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

            if (!geometry->nodes->GetDomain(iPoint)) continue;

            /*--- Load the primitive variables ---*/
            secondNumerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

            /*--- Set incompressible density ---*/
            secondNumerics->SetDensity(nodes->GetDensity(iPoint), 0.0);

            /*--- Set the specific heat ---*/
            secondNumerics->SetSpecificHeat(nodes->GetSpecificHeatCp(iPoint), 0.0);

            /*--- Set the area normal ---*/
            secondNumerics->SetNormal(geometry->vertex[iMarker][iVertex]->GetNormal());

            /*--- Compute the streamwise periodic source residual and add to the total ---*/
            auto valResidual = secondNumerics->ComputeResidual(config);
            linSysRes.AddBlock(iPoint, valResidual);

          }  // for iVertex
          END_SU2_OMP_FOR
        }  // if periodic inlet boundary
      }    // for iMarker
    }      // if !streamwisePeriodicTemperature
  }        // if streamwisePeriodic

  /*--- Check if a verification solution is to be computed. ---*/

  if (verificationSolution) {
    if (verificationSolution->IsManufacturedSolution()) {
      /*--- Get the physical time. ---*/
      su2double time = 0.0;
      if (config->GetTimeMarching() != TimeMarching::STEADY) time = config->GetPhysicalTime();

      AD::StartNoSharedReading();

      /*--- Loop over points ---*/
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        /*--- Get control volume size. ---*/
        su2double volume = geometry->nodes->GetVolume(iPoint);

        /*--- Get the current point coordinates. ---*/
        const su2double* coor = geometry->nodes->GetCoord(iPoint);

        /*--- Get the MMS source term. ---*/
        vector<su2double> sourceMan(nVar, 0.0);
        verificationSolution->GetMMSSourceTerm(coor, time, sourceMan.data());

        /*--- Compute the residual for this control volume and subtract. ---*/
        for (auto iVar = 0; iVar < nVar; iVar++) {
          linSysRes[iPoint * nVar + iVar] -= sourceMan[iVar] * volume;
        }
      }
      END_SU2_OMP_FOR

      AD::EndNoSharedReading();
    }
  }

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, config, iMesh);
  }
}

void CIncEulerSolver::SetMaxEigenvalue(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      return sqrt(0.5 * (nodes.GetBetaInc2(iPoint) + nodes.GetBetaInc2(jPoint)));
    }

    FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint) const {
      return sqrt(nodes.GetBetaInc2(iPoint));
    }

  } soundSpeed;

  /*--- Instantiate generic implementation. ---*/

  SetMaxEigenvalueImpl(soundSpeed, geometry, config);
}

void CIncEulerSolver::SetCenteredDissipationSensor(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Define an object for the sensor variable, density. ---*/
  struct SensVar {
    FORCEINLINE su2double operator()(const CIncEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetDensity(iPoint);
    }
  } sensVar;

  /*--- Instantiate generic implementation. ---*/
  SetCenteredDissipationSensorImpl(sensVar, geometry, config);
}

template <EnumTimeInt IntegrationType>
FORCEINLINE void CIncEulerSolver::ExplicitIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                                    unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  if (pressureBased) {
    CFVMFlowSolverBase<CIncEulerVariable, EnumRegime::INCOMPRESSIBLE>::ExplicitIteration<IntegrationType>(
        geometry, solverContainer, config, iRKStep);
    return;
  }

  struct Precond {
    const CIncEulerSolver* solver;
    su2activematrix matrix;
    unsigned short nVar;

    Precond(const CIncEulerSolver* s, unsigned short n) : solver(s), nVar(n) { matrix.resize(nVar, nVar); }

    FORCEINLINE void Compute(const CConfig* config, unsigned long iPoint) {
      solver->SetPreconditioner(config, iPoint, 1.0, matrix);
    }

    FORCEINLINE su2double Apply(unsigned short iVar, const su2double* res, const su2double* resTrunc) const {
      su2double resPrec = 0.0;
      for (unsigned short jVar = 0; jVar < nVar; ++jVar) resPrec += matrix(iVar, jVar) * (res[jVar] + resTrunc[jVar]);
      return resPrec;
    }
  } precond(this, nVar);

  ExplicitIterationImpl<IntegrationType>(precond, geometry, solverContainer, config, iRKStep);
}

void CIncEulerSolver::ExplicitRKIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                          unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  ExplicitIteration<RUNGE_KUTTA_EXPLICIT>(geometry, solverContainer, config, iRKStep);
}

void CIncEulerSolver::ClassicalRK4Iteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                            unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  ExplicitIteration<CLASSICAL_RK4_EXPLICIT>(geometry, solverContainer, config, iRKStep);
}

void CIncEulerSolver::ExplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  ExplicitIteration<EULER_EXPLICIT>(geometry, solverContainer, config, 0);
}

void CIncEulerSolver::PrepareImplicitIteration(CGeometry* geometry, CSolver**, CConfig* config) {
  SU2_ZONE_SCOPED

  struct IncPrec {
    const CIncEulerSolver* solver;
    const bool active = true;
    su2activematrix matrix;

    IncPrec(const CIncEulerSolver* s, unsigned short nVar) : solver(s) { matrix.resize(nVar, nVar); }

    FORCEINLINE const su2activematrix& operator()(const CConfig* config, unsigned long iPoint, su2double delta) {
      if (solver->pressureBased) {
        /*--- The Jacobian of the pressure-based solver is per unit velocity and enthalpy, the
         *    pseudo-time term is rho*V/dt (the continuity row is deleted below). ---*/
        matrix = su2double(0.0);
        matrix(0, 0) = delta;
        for (auto iVar = 1ul; iVar < matrix.rows(); iVar++)
          matrix(iVar, iVar) = solver->nodes->GetDensity(iPoint) * delta;
      } else {
        solver->SetPreconditioner(config, iPoint, delta, matrix);
      }
      return matrix;
    }

  } precond(this, nVar);

  PrepareImplicitIterationImpl(precond, geometry, config);

  /*--- Delete pressure rows for segregated solver type. ---*/
  if (pressureBased) {
    SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
      jacobian.DeleteValsRowi(iPoint, 0);
      linSysRes(iPoint, 0) = 0.0;
      linSysSol(iPoint, 0) = 0.0;
    }
    END_SU2_OMP_FOR
  }
}

void CIncEulerSolver::SetBetaParameter(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                       unsigned short iMesh) {
  SU2_ZONE_SCOPED
  static su2double capMaxVel2;
  const su2double epsilon2Default = 4.1;

  /*--- For now, only the finest active mesh level stores the Beta for all levels. ---*/

  if (iMesh == config->GetFinestMesh()) {
    SU2_OMP_MASTER
    capMaxVel2 = 0.0;
    END_SU2_OMP_MASTER
    su2double maxVel2 = 0.0;

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) maxVel2 = max(maxVel2, nodes->GetVelocity2(iPoint));
    END_SU2_OMP_FOR

    AtomicMax(maxVel2, capMaxVel2);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      maxVel2 = capMaxVel2;
      SU2_MPI::Allreduce(&maxVel2, &capMaxVel2, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

      config->SetMaxVel2(max(1e-10, capMaxVel2));
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Allow an override if user supplies a large epsilon^2. ---*/

  su2double betaInc2 = max(epsilon2Default, config->GetBetaFactor()) * config->GetMaxVel2();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) nodes->SetBetaInc2(iPoint, betaInc2);
  END_SU2_OMP_FOR
}

void CIncEulerSolver::SetRangePressure(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                       unsigned short iMesh) {
  SU2_ZONE_SCOPED
  static su2double capMinP, capMaxP;

  if (iMesh == MESH_0) {
    SU2_OMP_MASTER {
      capMinP = std::numeric_limits<su2double>::max();
      capMaxP = std::numeric_limits<su2double>::lowest();
    }
    END_SU2_OMP_MASTER
    su2double minP = std::numeric_limits<su2double>::max();
    su2double maxP = std::numeric_limits<su2double>::lowest();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      minP = min(minP, nodes->GetPressure(iPoint));
      maxP = max(maxP, nodes->GetPressure(iPoint));
    }
    END_SU2_OMP_FOR

    AtomicMin(minP, capMinP);
    AtomicMax(maxP, capMaxP);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      minP = capMinP;
      SU2_MPI::Allreduce(&minP, &capMinP, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
      maxP = capMaxP;
      SU2_MPI::Allreduce(&maxP, &capMaxP, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

      config->SetRangePressure(capMinP, capMaxP);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}

void CIncEulerSolver::SetPreconditioner(const CConfig* config, unsigned long iPoint, su2double delta,
                                        su2activematrix& preconditioner) const {
  SU2_ZONE_SCOPED

  unsigned short iDim, jDim, iVar, jVar;

  su2double betaInc2, density, dRhodh, temperature, cp, enthalpy;
  su2double velocity[MAXNDIM] = {0.0};

  bool variableDensity = (config->GetVariableDensityModel());
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool energy = config->GetEnergyEquation();

  /*--- Access the primitive variables at this node. ---*/

  density = nodes->GetDensity(iPoint);
  betaInc2 = nodes->GetBetaInc2(iPoint);
  cp = nodes->GetSpecificHeatCp(iPoint);
  temperature = nodes->GetTemperature(iPoint);
  enthalpy = nodes->GetEnthalpy(iPoint);

  for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = nodes->GetVelocity(iPoint, iDim);

  /*--- We need the derivative of the equation of state to build the
   preconditioning matrix. For now, the only option is the ideal gas
   law, but in the future, dRhodh should be in the fluid model. ---*/

  if (variableDensity) {
    dRhodh = -density / (cp * temperature);
  } else {
    dRhodh = 0.0;
  }

  /*--- Calculating the inverse of the preconditioning matrix
   that multiplies the time derivative during time integration. ---*/

  if (implicit) {
    /*--- For implicit calculations, we multiply the preconditioner
     by the cell volume over the time step and add to the Jac diagonal. ---*/

    preconditioner[0][0] = 1.0 / betaInc2;
    for (iDim = 0; iDim < nDim; iDim++) preconditioner[iDim + 1][0] = velocity[iDim] / betaInc2;

    if (energy) {
      preconditioner[nDim + 1][0] = enthalpy / betaInc2;
    } else {
      preconditioner[nDim + 1][0] = 0.0;
    }

    for (jDim = 0; jDim < nDim; jDim++) {
      preconditioner[0][jDim + 1] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        if (iDim == jDim)
          preconditioner[iDim + 1][jDim + 1] = density;
        else
          preconditioner[iDim + 1][jDim + 1] = 0.0;
      }
      preconditioner[nDim + 1][jDim + 1] = 0.0;
    }

    preconditioner[0][nDim + 1] = dRhodh;
    for (iDim = 0; iDim < nDim; iDim++) preconditioner[iDim + 1][nDim + 1] = velocity[iDim] * dRhodh;

    if (energy) {
      preconditioner[nDim + 1][nDim + 1] = dRhodh * enthalpy + density;
    } else {
      preconditioner[nDim + 1][nDim + 1] = 1.0;
    }

    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++) preconditioner[iVar][jVar] = delta * preconditioner[iVar][jVar];

  } else {
    /*--- For explicit calculations, we move the residual to the
     right-hand side and pre-multiply by the preconditioner inverse.
     Therefore, we build inv(Precon) here and multiply by the residual
     later in the R-K and Euler Explicit time integration schemes. ---*/

    preconditioner[0][0] = enthalpy * betaInc2 * dRhodh / density + betaInc2;

    for (iDim = 0; iDim < nDim; iDim++) preconditioner[iDim + 1][0] = -1.0 * velocity[iDim] / density;

    if (energy) {
      preconditioner[nDim + 1][0] = -1.0 * enthalpy / density;
    } else {
      preconditioner[nDim + 1][0] = 0.0;
    }

    for (jDim = 0; jDim < nDim; jDim++) {
      preconditioner[0][jDim + 1] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        if (iDim == jDim)
          preconditioner[iDim + 1][jDim + 1] = 1.0 / density;
        else
          preconditioner[iDim + 1][jDim + 1] = 0.0;
      }
      preconditioner[nDim + 1][jDim + 1] = 0.0;
    }

    preconditioner[0][nDim + 1] = -1.0 * betaInc2 * dRhodh / density;
    for (iDim = 0; iDim < nDim; iDim++) preconditioner[iDim + 1][nDim + 1] = 0.0;

    if (energy) {
      preconditioner[nDim + 1][nDim + 1] = 1 / density;
    } else {
      preconditioner[nDim + 1][nDim + 1] = 0.0;
    }
  }
}

void CIncEulerSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                 unsigned short marker) {
  SU2_ZONE_SCOPED

  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint, pointNormal;

  const bool implicit = config->GetKindTimeIntScheme() == EULER_IMPLICIT;
  const bool viscous = config->GetViscous();
  const bool energyMulticomponent = config->GetMulticomponentFluid() && config->GetEnergyEquation();
  const bool speciesModel = config->GetKindSpeciesModel() != SpeciesModel::NONE;

  su2double normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Allocate the value at the infinity ---*/

    auto vInfty = GetCharacPrimVar(marker, iVertex);

    /*--- Index of the closest interior node ---*/

    pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
    convNumerics->SetNormal(normal);

    /*--- Retrieve solution at the farfield boundary node ---*/

    auto vDomain = nodes->GetPrimitive(iPoint);

    /*--- Recompute and store the velocity in the primitive variable vector. ---*/

    for (iDim = 0; iDim < nDim; iDim++) vInfty[iDim + primIdx.Velocity()] = GetVelocityInf(iDim);

    /*--- Far-field pressure set to static pressure (0.0). ---*/

    vInfty[primIdx.Pressure()] = GetPressureInf();

    /*--- Dirichlet condition for temperature at far-field (if energy is active). ---*/
    vInfty[primIdx.Temperature()] = GetTemperatureInf();

    /*-- Enthalpy at far-field. ---*/
    const su2double* scalarInfty = nullptr;
    if (speciesModel) scalarInfty = config->GetSpeciesInit();
    CFluidModel* auxFluidModel = solverContainer[FLOW_SOL]->GetFluidModel();
    auxFluidModel->SetTDStateT(vInfty[primIdx.Temperature()], scalarInfty);
    vInfty[primIdx.Enthalpy()] = auxFluidModel->GetEnthalpy();

    /*--- Store the density.  ---*/

    vInfty[primIdx.Density()] = GetDensityInf();

    /*--- Beta coefficient stored at the node ---*/

    if (!pressureBased) vInfty[primIdx.Beta()] = nodes->GetBetaInc2(iPoint);

    /*--- Cp is needed for Temperature equation. ---*/

    vInfty[primIdx.CpTotal()] = nodes->GetSpecificHeatCp(iPoint);

    /*--- Set various quantities in the numerics class ---*/

    convNumerics->SetPrimitive(vDomain, vInfty);

    if (dynamicGrid) convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

    if (pressureBased) {
      /*--- Decide if the boundary should be an inlet or an outlet ---*/

      su2double faceFlux = 0.0;
      if (dynamicGrid)
        for (iDim = 0; iDim < nDim; iDim++)
          faceFlux += nodes->GetDensity(iPoint) * (vDomain[iDim + 1] - geometry->nodes->GetGridVel(iPoint)[iDim]) *
                      normal[iDim];
      else
        for (iDim = 0; iDim < nDim; iDim++) faceFlux += nodes->GetDensity(iPoint) * vDomain[iDim + 1] * normal[iDim];

      bool inflow = false;
      if ((faceFlux < 0.0) && (fabs(faceFlux) > EPS)) inflow = true;

      if (inflow) {
        /*--- Set this face as an inlet via a strong BC, the free-stream velocity and enthalpy are imposed. ---*/

        nodes->SetVelocityOld(iPoint, vInfty + primIdx.Velocity());
        if (config->GetEnergyEquation()) nodes->SetSolutionOld(iPoint, nDim + 1, vInfty[primIdx.Enthalpy()]);

        linSysRes.SetBlockZero(iPoint);

        /*--- Mark as a strong BC which is important for deciding if a velocity correction should be applied ---*/

        nodes->SetStrongBC(iPoint);

        if (implicit) {
          for (iDim = 0; iDim < nDim; iDim++) jacobian.DeleteValsRowi(iPoint, iDim + 1);
          if (config->GetEnergyEquation()) jacobian.DeleteValsRowi(iPoint, nDim + 1);
        }

      } else {
        /*--- Set the edge mass flux ---*/

        convNumerics->SetMassFlux(faceFlux);

        /*--- Compute the residual using an upwind scheme ---*/

        convNumerics->SetPrimitive(vDomain, vDomain);

        auto valResidual = convNumerics->ComputeResidual(config);

        linSysRes.AddBlock(iPoint, valResidual);
        nodes->SetSolution(iPoint, 0, GetPressureInf());
        nodes->SetPressure(iPoint);

        if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
      }
    } else {
      /*--- Compute the convective residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Update valResidual value ---*/

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Convective Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }

    /*--- Viscous residual contribution ---*/

    if (!viscous || energyMulticomponent || pressureBased) continue;

    /*--- Set transport properties at infinity. ---*/

    vInfty[primIdx.LaminarViscosity()] = nodes->GetLaminarViscosity(iPoint);
    vInfty[primIdx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
    vInfty[primIdx.ThermalConductivity()] = nodes->GetThermalConductivity(iPoint);

    /*--- Set the normal vector and the coordinates ---*/

    viscNumerics->SetNormal(normal);
    su2double coordReflected[MAXNDIM];
    GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal), geometry->nodes->GetCoord(iPoint),
                                       coordReflected);
    viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

    /*--- Primitive variables, and gradient ---*/

    viscNumerics->SetPrimitive(vDomain, vInfty);
    viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

    /*--- Turbulent kinetic energy ---*/

    if (config->GetKindTurbModel() == TurbModel::SST)
      viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                         solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

    /*--- Compute and update viscous residual ---*/

    auto residualV = viscNumerics->ComputeResidual(config);
    linSysRes.SubtractBlock(iPoint, residualV);

    /*--- Viscous Jacobian contribution for implicit integration ---*/

    if (implicit) jacobian.SubtractBlock2Diag(iPoint, residualV.jacobianI);
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint;
  unsigned long pointNormal;
  su2double *flowDir, flowDirMag, velMag, area, pTotal, pDomain, vn;
  su2double *vInlet, *vDomain;
  su2double unitFlowDir[MAXNDIM] = {0.0}, dV[MAXNDIM] = {0.0};
  su2double damping = config->GetIncInletDamping();

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool viscous = config->GetViscous();
  const bool energyMulticomponent = config->GetMulticomponentFluid() && config->GetEnergyEquation();
  const bool speciesModel = config->GetKindSpeciesModel() != SpeciesModel::NONE;

  string markerTag = config->GetMarkerAllTagBound(marker);

  InletType kindInlet = config->GetKindIncInlet(markerTag);

  su2double normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Allocate the value at the inlet ---*/

    vInlet = GetCharacPrimVar(marker, iVertex);

    /*--- Index of the closest interior node ---*/

    pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
    convNumerics->SetNormal(normal);

    area = GeometryToolbox::Norm(nDim, normal);

    /*--- Both types of inlets may use the prescribed flow direction.
     Ensure that the flow direction is a unit vector. ---*/

    flowDir = inletFlowDir[marker][iVertex];
    flowDirMag = GeometryToolbox::Norm(nDim, flowDir);

    /*--- Store the unit flow direction vector.
     If requested, use the local boundary normal (negative),
     instead of the prescribed flow direction in the config. ---*/

    if (config->GetInletUseNormal()) {
      for (iDim = 0; iDim < nDim; iDim++) unitFlowDir[iDim] = -normal[iDim] / area;
    } else {
      for (iDim = 0; iDim < nDim; iDim++) unitFlowDir[iDim] = flowDir[iDim] / flowDirMag;
    }

    /*--- Retrieve solution at this boundary node. ---*/

    vDomain = nodes->GetPrimitive(iPoint);

    /*--- Neumann condition for dynamic pressure ---*/

    vInlet[primIdx.Pressure()] = nodes->GetPressure(iPoint);

    /*--- The velocity is either prescribed or computed from total pressure. ---*/

    switch (kindInlet) {
        /*--- Velocity and temperature (if required) been specified at the inlet. ---*/

      case InletType::VELOCITY_INLET:

        /*--- Retrieve the specified velocity and temperature for the inlet. ---*/

        velMag = inletPtotal[marker][iVertex] / config->GetVelocityRef();

        /*--- Store the velocity in the primitive variable vector. ---*/

        for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + primIdx.Velocity()] = velMag * unitFlowDir[iDim];

        /*--- Dirichlet condition for temperature (if energy is active) ---*/

        vInlet[primIdx.Temperature()] = inletTtotal[marker][iVertex] / config->GetTemperatureRef();

        break;

        /*--- Stagnation pressure has been specified at the inlet. ---*/

      case InletType::PRESSURE_INLET:

        if (pressureBased)
          SU2_MPI::Error("Pressure Inlet is currently an unsupported INC_INLET_TYPE for pressure based solver.",
                         CURRENT_FUNCTION);

        /*--- Retrieve the specified total pressure for the inlet. ---*/

        pTotal = inletPtotal[marker][iVertex] / config->GetPressureRef();

        /*--- Store the current static pressure for clarity. ---*/

        pDomain = nodes->GetPressure(iPoint);

        /*--- Check for back flow through the inlet. ---*/

        vn = -GeometryToolbox::DotProduct(nDim, &vDomain[primIdx.Velocity()], normal) / area;

        /*--- If the local static pressure is larger than the specified
         total pressure or the velocity is directed upstream, we have a
         back flow situation. The specified total pressure should be used
         as a static pressure condition and the velocity from the domain
         is used for the BC. ---*/

        if ((pDomain > pTotal) || (vn < 0.0)) {
          /*--- Back flow: use the prescribed pTotal as static pressure. ---*/

          vInlet[primIdx.Pressure()] = inletPtotal[marker][iVertex] / config->GetPressureRef();

          /*--- Neumann condition for velocity. ---*/

          for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + primIdx.Velocity()] = vDomain[iDim + primIdx.Velocity()];

          /*--- Neumann condition for the temperature. ---*/

          vInlet[primIdx.Temperature()] = nodes->GetTemperature(iPoint);

        } else {
          /*--- Update the velocity magnitude using the total pressure. ---*/

          velMag = sqrt((pTotal - pDomain) / (0.5 * nodes->GetDensity(iPoint)));

          /*--- Compute the delta change in velocity in each direction. ---*/

          for (iDim = 0; iDim < nDim; iDim++)
            dV[iDim] = velMag * unitFlowDir[iDim] - vDomain[iDim + primIdx.Velocity()];

          /*--- Update the velocity in the primitive variable vector.
           Note we use damping here to improve stability/convergence. ---*/

          for (iDim = 0; iDim < nDim; iDim++)
            vInlet[iDim + primIdx.Velocity()] = vDomain[iDim + primIdx.Velocity()] + damping * dV[iDim];

          /*--- Dirichlet condition for temperature (if energy is active) ---*/

          vInlet[primIdx.Temperature()] = inletTtotal[marker][iVertex] / config->GetTemperatureRef();
        }

        break;

      default:
        SU2_MPI::Error("Unsupported INC_INLET_TYPE.", CURRENT_FUNCTION);
        break;
    }

    /*--- check if the inlet node is shared with a viscous wall ---*/

    if (geometry->nodes->GetViscousBoundary(iPoint)) {
      /*--- match the velocity and pressure for the viscous wall---*/

      for (iDim = 0; iDim < nDim; iDim++) vInlet[iDim + primIdx.Velocity()] = nodes->GetVelocity(iPoint, iDim);

      /*--- pressure obtained from interior ---*/

      vInlet[primIdx.Pressure()] = nodes->GetPressure(iPoint);
    }

    if (pressureBased) {
      /*--- Directly overwrite the velocity at the boundary nodes as a dirichlet boundary condition ---*/

      nodes->SetVelocityOld(iPoint, vInlet + primIdx.Velocity());

      /*--- Same for the enthalpy, from the inlet temperature. ---*/

      const bool inletEnthalpy =
          config->GetEnergyEquation() && !(config->GetKindSpeciesModel() == SpeciesModel::FLAMELET &&
                                           config->GetFlameletEnthalpyBC() == FlameletEnthalpyBc::FLOW_MARKERS);
      if (inletEnthalpy) {
        const su2double* scalarInlet = nullptr;
        if (speciesModel) scalarInlet = config->GetInletSpeciesVal(config->GetMarkerAllTagBound(marker));
        CFluidModel* auxFluidModel = solverContainer[FLOW_SOL]->GetFluidModel();
        auxFluidModel->SetTDStateT(vInlet[primIdx.Temperature()], scalarInlet);
        nodes->SetSolutionOld(iPoint, nDim + 1, auxFluidModel->GetEnthalpy());
      }

      linSysRes.SetBlockZero(iPoint);

      if (pressureBased) nodes->SetStrongBC(iPoint);

      if (implicit) {
        for (iDim = 0; iDim < nDim; iDim++) jacobian.DeleteValsRowi(iPoint, iDim + 1);
        if (inletEnthalpy) jacobian.DeleteValsRowi(iPoint, nDim + 1);
      }

    } else {
      /*-- Enthalpy is needed for energy equation. ---*/
      const su2double* scalarInlet = nullptr;
      if (speciesModel) scalarInlet = config->GetInletSpeciesVal(config->GetMarkerAllTagBound(marker));
      CFluidModel* auxFluidModel = solverContainer[FLOW_SOL]->GetFluidModel();
      auxFluidModel->SetTDStateT(vInlet[primIdx.Temperature()], scalarInlet);

      /*--- For the flamelet model with FLOW_MARKERS enthalpy BC, we obtain the inlet enthalpy
      from the flamelet species solver  With SPECIES_MARKERS, the enthalpy in MARKER_INLET_SPECIES
      is used directly. ---*/
      if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET &&
          config->GetFlameletEnthalpyBC() == FlameletEnthalpyBc::FLOW_MARKERS)
        vInlet[primIdx.Enthalpy()] = nodes->GetEnthalpy(iPoint);
      else
        vInlet[primIdx.Enthalpy()] = auxFluidModel->GetEnthalpy();

      /*--- Access density at the node. This is either constant by
      construction, or will be set fixed implicitly by the temperature
      and equation of state. ---*/

      vInlet[primIdx.Density()] = nodes->GetDensity(iPoint);

      /*--- Beta coefficient from the config file ---*/

      vInlet[primIdx.Beta()] = nodes->GetBetaInc2(iPoint);

      /*--- Cp is needed for Temperature equation. ---*/

      vInlet[primIdx.CpTotal()] = nodes->GetSpecificHeatCp(iPoint);

      /*--- Set various quantities in the solver class ---*/

      convNumerics->SetPrimitive(vDomain, vInlet);

      if (dynamicGrid)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto valResidual = convNumerics->ComputeResidual(config);

      /*--- Update valResidual value ---*/

      linSysRes.AddBlock(iPoint, valResidual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);

      /*--- Viscous contribution, commented out because serious convergence problems ---*/

      if (!viscous || energyMulticomponent) continue;

      /*--- Set transport properties at the inlet ---*/

      vInlet[primIdx.LaminarViscosity()] = nodes->GetLaminarViscosity(iPoint);
      vInlet[primIdx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
      vInlet[primIdx.ThermalConductivity()] = nodes->GetThermalConductivity(iPoint);

      /*--- Set the normal vector and the coordinates ---*/

      viscNumerics->SetNormal(normal);
      su2double coordReflected[MAXNDIM];
      GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                         geometry->nodes->GetCoord(iPoint), coordReflected);
      viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

      /*--- Primitive variables, and gradient ---*/

      viscNumerics->SetPrimitive(vDomain, vInlet);
      viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

      /*--- Turbulent kinetic energy ---*/

      if (config->GetKindTurbModel() == TurbModel::SST)
        viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                           solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

      /*--- Compute and update valResidual ---*/

      auto residualV = viscNumerics->ComputeResidual(config);

      linSysRes.SubtractBlock(iPoint, residualV);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, residualV.jacobianI);
    }
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  CNumerics* convNumerics = numericsContainer.Get(CONV_BOUND_TERM);
  CNumerics* viscNumerics = numericsContainer.Get(VISC_BOUND_TERM);

  unsigned short iDim;
  unsigned long iVertex, iPoint, pointNormal;
  su2double *vOutlet, *vDomain, pOutlet = 0.0, pDomain;
  su2double mDotTarget, mDotOld, dP, densityAvg, areaOutlet;
  su2double damping = config->GetIncOutletDamping();

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool viscous = config->GetViscous();
  const bool energyMulticomponent = config->GetMulticomponentFluid() && config->GetEnergyEquation();
  string markerTag = config->GetMarkerAllTagBound(marker);

  su2double normal[MAXNDIM] = {0.0};

  IncOutletType kindOutlet = config->GetKindIncOutlet(markerTag);

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Allocate the value at the outlet ---*/

    vOutlet = GetCharacPrimVar(marker, iVertex);

    /*--- Index of the closest interior node ---*/

    pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[marker][iVertex]->GetNormal(normal);
    for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
    convNumerics->SetNormal(normal);

    /*--- Current solution at this boundary node ---*/

    vDomain = nodes->GetPrimitive(iPoint);

    /*--- Store the current static pressure for clarity. ---*/

    pDomain = nodes->GetPressure(iPoint);

    /*--- Compute a boundary value for the pressure depending on whether
     we are prescribing a back pressure or a mass flow target. ---*/

    switch (kindOutlet) {
        /*--- Velocity and temperature (if required) been specified at the inlet. ---*/

      case IncOutletType::PRESSURE_OUTLET:

        /*--- Retrieve the specified back pressure for this outlet. ---*/

        pOutlet = config->GetOutletPressure(markerTag) / config->GetPressureRef();

        /*--- The pressure is prescribed at the outlet. ---*/

        vOutlet[primIdx.Pressure()] = pOutlet;

        /*--- Neumann condition for the velocity. ---*/

        for (iDim = 0; iDim < nDim; iDim++) {
          vOutlet[iDim + primIdx.Velocity()] = nodes->GetVelocity(iPoint, iDim);
        }

        break;

        /*--- A mass flow target has been specified for the outlet. ---*/

      case IncOutletType::MASS_FLOW_OUTLET:

        if (pressureBased)
          SU2_MPI::Error("Mass Flow Outlet is currently an unsupported INC_OUTLET_TYPE for pressure based solver.",
                         CURRENT_FUNCTION);

        /*--- Retrieve the specified target mass flow at the outlet. ---*/

        mDotTarget = config->GetOutletPressure(markerTag) / (config->GetDensityRef() * config->GetVelocityRef());

        /*--- Retrieve the old mass flow, density, and area of the outlet,
         which has been computed in a preprocessing step. These values
         were stored in non-dim. form in the config container. ---*/

        mDotOld = config->GetOutletMassFlow(markerTag);
        densityAvg = config->GetOutletDensity(markerTag);
        areaOutlet = config->GetOutletArea(markerTag);

        /*--- Compute the pressure increment based on the difference
         between the current and target mass flow. Note that increasing
         pressure decreases flow speed. ---*/

        dP = 0.5 * densityAvg * (mDotOld * mDotOld - mDotTarget * mDotTarget) /
             ((densityAvg * areaOutlet) * (densityAvg * areaOutlet));

        su2double pDomainMin = config->GetRangePressure(0);

        /*--- Do not relax when dP is relatively small compared to the pressure range dp = (P-P_min). ---*/

        if (abs(dP) < abs(damping * (pDomain - pDomainMin))) damping = 1.0;

        pOutlet = pDomain + damping * dP;

        /*--- The pressure is prescribed at the outlet. ---*/

        vOutlet[primIdx.Pressure()] = pOutlet;

        /*--- Neumann condition for the velocity ---*/

        for (iDim = 0; iDim < nDim; iDim++) {
          vOutlet[iDim + primIdx.Velocity()] = nodes->GetVelocity(iPoint, iDim);
        }

        break;
    }

    /*--- Neumann condition for the temperature. ---*/

    vOutlet[primIdx.Temperature()] = nodes->GetTemperature(iPoint);

    /*--- Access density at the interior node. This is either constant by
      construction, or will be set fixed implicitly by the temperature
      and equation of state. ---*/

    vOutlet[primIdx.Density()] = nodes->GetDensity(iPoint);

    /*--- Beta coefficient from the config file ---*/

    if (!pressureBased) vOutlet[primIdx.Beta()] = nodes->GetBetaInc2(iPoint);

    /*--- Cp is needed for Temperature equation. ---*/

    vOutlet[primIdx.CpTotal()] = nodes->GetSpecificHeatCp(iPoint);

    /*-- Neumann condition for Enthalpy in energy equation. ---*/
    vOutlet[primIdx.Enthalpy()] = nodes->GetEnthalpy(iPoint);

    /*--- Set various quantities in the solver class ---*/

    convNumerics->SetPrimitive(vDomain, vOutlet);

    if (dynamicGrid) convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

    /*--- Set the edge mass flux ---*/

    if (pressureBased) {
      su2double projVelocity = 0.0;
      if (dynamicGrid)
        for (iDim = 0; iDim < nDim; iDim++)
          projVelocity +=
              (vDomain[iDim + primIdx.Velocity()] - geometry->nodes->GetGridVel(iPoint)[iDim]) * normal[iDim];
      else
        for (iDim = 0; iDim < nDim; iDim++) projVelocity += vDomain[iDim + primIdx.Velocity()] * normal[iDim];
      su2double meanDensity = 0.5 * (vDomain[primIdx.Density()] + vOutlet[primIdx.Density()]);
      su2double massFlux = meanDensity * projVelocity;
      convNumerics->SetMassFlux(massFlux);
    }

    /*--- Compute the residual using an upwind scheme ---*/

    auto valResidual = convNumerics->ComputeResidual(config);

    /*--- Update valResidual value ---*/

    linSysRes.AddBlock(iPoint, valResidual);

    /*--- Jacobian contribution for implicit integration ---*/

    if (implicit) {
      jacobian.AddBlock2Diag(iPoint, valResidual.jacobianI);
    }

    /*--- Viscous contribution, commented out because serious convergence problems ---*/

    if (!viscous || energyMulticomponent) continue;

    /*--- Set transport properties at the outlet. ---*/

    vOutlet[primIdx.LaminarViscosity()] = nodes->GetLaminarViscosity(iPoint);
    vOutlet[primIdx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
    vOutlet[primIdx.ThermalConductivity()] = nodes->GetThermalConductivity(iPoint);

    /*--- Set the normal vector and the coordinates ---*/

    viscNumerics->SetNormal(normal);
    su2double coordReflected[MAXNDIM];
    GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal), geometry->nodes->GetCoord(iPoint),
                                       coordReflected);
    viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

    /*--- Primitive variables, and gradient ---*/

    viscNumerics->SetPrimitive(vDomain, vOutlet);
    viscNumerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint), nodes->GetGradientPrimitive(iPoint));

    /*--- Turbulent kinetic energy ---*/

    if (config->GetKindTurbModel() == TurbModel::SST)
      viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                         solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

    /*--- Compute and update valResidual ---*/

    auto residualV = viscNumerics->ComputeResidual(config);

    linSysRes.SubtractBlock(iPoint, residualV);

    /*--- Jacobian contribution for implicit integration ---*/
    if (implicit) jacobian.SubtractBlock2Diag(iPoint, residualV.jacobianI);
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::SetResidualDualTime(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                          unsigned short iRKStep, unsigned short iMesh,
                                          unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/

  unsigned short iVar, iMarker, iDim, iNeigh;
  unsigned long iPoint, jPoint, iEdge, iVertex;

  const su2double *vTimeNM1 = nullptr, *vTimeN = nullptr, *vTimeNP1 = nullptr;
  su2double uTimeNM1[MAXNVAR], uTimeN[MAXNVAR], uTimeNP1[MAXNVAR];
  su2double volumeNM1, volumeNP1, timeStep;
  const su2double *normal = nullptr, *gridVelI = nullptr, *gridVelJ = nullptr;
  su2double density;

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool firstOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  const bool secondOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool energy = config->GetEnergyEquation();

  const int nvar = nVar;
  auto v2u = [nvar](su2double density, const su2double* v, su2double* u) {
    u[0] = density;
    for (int iVar = 1; iVar < nvar; ++iVar) u[iVar] = density * v[iVar];
  };

  /*--- Store the physical time step ---*/

  timeStep = config->GetDeltaUnstTimeND();

  /*--- Compute the dual time-stepping source term for static meshes ---*/

  if (!dynamicGrid) {
    /*--- Loop over all nodes (excluding halos) ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      /*--- Retrieve the solution at time levels n-1, n, and n+1. Note that
       we are currently iterating on u^n+1 and that u^n & u^n-1 are fixed,
       previous solutions that are stored in memory. These are actually
       the primitive values, but we will convert to conservatives. ---*/

      vTimeNM1 = nodes->GetSolutionTimeN1(iPoint);
      vTimeN = nodes->GetSolutionTimeN(iPoint);
      vTimeNP1 = nodes->GetSolution(iPoint);

      /*--- Access the density at different time levels for non-constant density. ---*/

      su2double densityNM1 = nodes->GetDensityTimeN1(iPoint);
      su2double densityN = nodes->GetDensityTimeN(iPoint);
      density = nodes->GetDensity(iPoint);  // density at n+1

      /*--- Compute the conservative variable vector for all time levels.
       Use the density from the corresponding time level. ---*/

      v2u(densityNM1, vTimeNM1, uTimeNM1);
      v2u(densityN, vTimeN, uTimeN);
      v2u(density, vTimeNP1, uTimeNP1);

      /*--- CV volume at time n+1. As we are on a static mesh, the volume
       of the CV will remained fixed for all time steps. ---*/

      volumeNP1 = geometry->nodes->GetVolume(iPoint);

      /*--- Compute the dual time-stepping source term based on the chosen
       time discretization scheme (1st- or 2nd-order).---*/

      for (iVar = 0; iVar < nVar - !energy; iVar++) {
        if (firstOrder) linSysRes(iPoint, iVar) += (uTimeNP1[iVar] - uTimeN[iVar]) * volumeNP1 / timeStep;
        if (secondOrder)
          linSysRes(iPoint, iVar) +=
              (3.0 * uTimeNP1[iVar] - 4.0 * uTimeN[iVar] + 1.0 * uTimeNM1[iVar]) * volumeNP1 / (2.0 * timeStep);
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/

      if (implicit) {
        su2double delta = (secondOrder ? 1.5 : 1.0) * volumeNP1 * density / timeStep;

        for (iVar = 1; iVar < nVar; ++iVar) jacobian.AddVal2Diag(iPoint, iVar, delta);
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
      /*--- Compute the conservative variables. ---*/

      vTimeN = nodes->GetSolutionTimeN(iPoint);
      su2double densityN = nodes->GetDensityTimeN(iPoint);
      v2u(densityN, vTimeN, uTimeN);

      gridVelI = geometry->nodes->GetGridVel(iPoint);

      for (iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {
        iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
        normal = geometry->edges->GetNormal(iEdge);

        jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
        gridVelJ = geometry->nodes->GetGridVel(jPoint);

        /*--- Determine whether to consider the normal outward or inward. ---*/
        su2double dir = (iPoint < jPoint) ? 0.5 : -0.5;

        su2double residualGCL = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) residualGCL += dir * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];

        for (iVar = 0; iVar < nVar - !energy; iVar++) linSysRes(iPoint, iVar) += uTimeN[iVar] * residualGCL;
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

          su2double residualGCL = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) residualGCL -= 0.5 * (gridVelI[iDim] + gridVelI[iDim]) * normal[iDim];

          /*--- Compute the GCL component of the source term for node i ---*/

          vTimeN = nodes->GetSolutionTimeN(iPoint);
          su2double densityN = nodes->GetDensityTimeN(iPoint);
          v2u(densityN, vTimeN, uTimeN);

          for (iVar = 0; iVar < nVar - !energy; iVar++) linSysRes(iPoint, iVar) += uTimeN[iVar] * residualGCL;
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
       we are currently iterating on u^n+1 and that u^n & u^n-1 are fixed,
       previous solutions that are stored in memory. These are actually
       the primitive values, but we will convert to conservatives. ---*/

      vTimeNM1 = nodes->GetSolutionTimeN1(iPoint);
      vTimeN = nodes->GetSolutionTimeN(iPoint);
      vTimeNP1 = nodes->GetSolution(iPoint);

      /*--- Access the density at different time levels for non-constant density. ---*/

      su2double densityNM1 = nodes->GetDensityTimeN1(iPoint);
      su2double densityN = nodes->GetDensityTimeN(iPoint);
      density = nodes->GetDensity(iPoint);  // density at n+1

      /*--- Compute the conservative variable vector for all time levels.
       Use the density from the corresponding time level. ---*/

      v2u(densityNM1, vTimeNM1, uTimeNM1);
      v2u(densityN, vTimeN, uTimeN);
      v2u(density, vTimeNP1, uTimeNP1);

      /*--- CV volume at time n-1 and n+1. In the case of dynamically deforming
       grids, the volumes will change. On rigidly transforming grids, the
       volumes will remain constant. ---*/

      volumeNM1 = geometry->nodes->GetVolumeNM1(iPoint);
      volumeNP1 = geometry->nodes->GetVolume(iPoint);

      /*--- Compute the dual time-stepping source residual. Due to the
       introduction of the GCL term above, the remainder of the source residual
       due to the time discretization has a new form.---*/

      for (iVar = 0; iVar < nVar - !energy; iVar++) {
        if (firstOrder) linSysRes(iPoint, iVar) += (uTimeNP1[iVar] - uTimeN[iVar]) * (volumeNP1 / timeStep);
        if (secondOrder)
          linSysRes(iPoint, iVar) += (uTimeNP1[iVar] - uTimeN[iVar]) * (3.0 * volumeNP1 / (2.0 * timeStep)) +
                                     (uTimeNM1[iVar] - uTimeN[iVar]) * (volumeNM1 / (2.0 * timeStep));
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/

      if (implicit) {
        su2double delta = (secondOrder ? 1.5 : 1.0) * volumeNP1 * density / timeStep;

        for (iVar = 1; iVar < nVar; ++iVar) jacobian.AddVal2Diag(iPoint, iVar, delta);
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }
}

void CIncEulerSolver::GetOutletProperties(CGeometry* geometry, CConfig* config, unsigned short iMesh, bool output) {
  SU2_ZONE_SCOPED

  unsigned short iDim, iMarker;
  unsigned long iVertex, iPoint;
  su2double *vOutlet = nullptr, velocity[3], massFlow, velocity2, density, area;
  unsigned short iMarkerOutlet, nMarkerOutlet;
  string inletTagBound, outletTagBound;
  su2double auxVector[MAXNDIM] = {0.0};

  bool axisymmetric = config->GetAxisymmetric();

  bool writeHeads =
      ((((config->GetInnerIter() % (config->GetScreenWrtFreq(2) * 40)) == 0) && (config->GetInnerIter() != 0)) ||
       (config->GetInnerIter() == 1));

  /*--- Get the number of outlet markers and check for any mass flow BCs. ---*/

  nMarkerOutlet = config->GetnMarkerOutlet();
  bool evaluateBC = false;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
    outletTagBound = config->GetMarkerOutletTagBound(iMarkerOutlet);
    if (config->GetKindIncOutlet(outletTagBound) == IncOutletType::MASS_FLOW_OUTLET) evaluateBC = true;
  }

  /*--- If we have a massflow outlet BC, then we need to compute and
   communicate the total massflow, density, and area through each outlet
   boundary, so that it can be used in the iterative procedure to update
   the back pressure until we converge to the desired mass flow. This
   routine is called only once per iteration as a preprocessing and the
   values for all outlets are stored and retrieved later in the BC_Outlet
   routines. ---*/

  if (evaluateBC) {
    auto* outletMassFlow = new su2double[config->GetnMarkerAll()];
    auto* outletDensity = new su2double[config->GetnMarkerAll()];
    auto* outletArea = new su2double[config->GetnMarkerAll()];

    /*--- Comute massFlow, average temp, press, etc. ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      outletMassFlow[iMarker] = 0.0;
      outletDensity[iMarker] = 0.0;
      outletArea[iMarker] = 0.0;

      if ((config->GetMarkerAllKindBC(iMarker) == OUTLET_FLOW)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (geometry->nodes->GetDomain(iPoint)) {
            geometry->vertex[iMarker][iVertex]->GetNormal(auxVector);

            su2double axiFactor = 1.0;
            if (axisymmetric) {
              if (geometry->nodes->GetCoord(iPoint, 1) > EPS)
                axiFactor = 2.0 * PI_NUMBER * geometry->nodes->GetCoord(iPoint, 1);
              else {
                for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
                  if (geometry->nodes->GetVertex(jPoint, iMarker) >= 0) {
                    axiFactor = PI_NUMBER * geometry->nodes->GetCoord(jPoint, 1);
                  }
                }
              }
            }

            vOutlet = nodes->GetPrimitive(iPoint);

            density = vOutlet[primIdx.Density()];

            velocity2 = 0.0;
            area = 0.0;
            massFlow = 0.0;

            for (iDim = 0; iDim < nDim; iDim++) {
              area += (auxVector[iDim] * axiFactor) * (auxVector[iDim] * axiFactor);
              velocity[iDim] = vOutlet[iDim + 1];
              velocity2 += velocity[iDim] * velocity[iDim];
              massFlow += auxVector[iDim] * axiFactor * density * velocity[iDim];
            }

            area = sqrt(area);

            outletMassFlow[iMarker] += massFlow;
            outletDensity[iMarker] += density * area;
            outletArea[iMarker] += area;
          }
        }
      }
    }

    /*--- Copy to the appropriate structure ---*/

    auto* outletMassFlowLocal = new su2double[nMarkerOutlet];
    auto* outletDensityLocal = new su2double[nMarkerOutlet];
    auto* outletAreaLocal = new su2double[nMarkerOutlet];

    auto* outletMassFlowTotal = new su2double[nMarkerOutlet];
    auto* outletDensityTotal = new su2double[nMarkerOutlet];
    auto* outletAreaTotal = new su2double[nMarkerOutlet];

    for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
      outletMassFlowLocal[iMarkerOutlet] = 0.0;
      outletDensityLocal[iMarkerOutlet] = 0.0;
      outletAreaLocal[iMarkerOutlet] = 0.0;

      outletMassFlowTotal[iMarkerOutlet] = 0.0;
      outletDensityTotal[iMarkerOutlet] = 0.0;
      outletAreaTotal[iMarkerOutlet] = 0.0;
    }

    /*--- Copy the values to the local array for MPI ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == OUTLET_FLOW)) {
        for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
          outletTagBound = config->GetMarkerOutletTagBound(iMarkerOutlet);
          if (config->GetMarkerAllTagBound(iMarker) == outletTagBound) {
            outletMassFlowLocal[iMarkerOutlet] += outletMassFlow[iMarker];
            outletDensityLocal[iMarkerOutlet] += outletDensity[iMarker];
            outletAreaLocal[iMarkerOutlet] += outletArea[iMarker];
          }
        }
      }
    }

    /*--- All the ranks to compute the total value ---*/

    SU2_MPI::Allreduce(outletMassFlowLocal, outletMassFlowTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletDensityLocal, outletDensityTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(outletAreaLocal, outletAreaTotal, nMarkerOutlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
      if (outletAreaTotal[iMarkerOutlet] != 0.0) {
        outletDensityTotal[iMarkerOutlet] /= outletAreaTotal[iMarkerOutlet];
      } else {
        outletDensityTotal[iMarkerOutlet] = 0.0;
      }

      if (iMesh == MESH_0) {
        config->SetOutletMassFlow(iMarkerOutlet, outletMassFlowTotal[iMarkerOutlet]);
        config->SetOutletDensity(iMarkerOutlet, outletDensityTotal[iMarkerOutlet]);
        config->SetOutletArea(iMarkerOutlet, outletAreaTotal[iMarkerOutlet]);
      }
    }

    /*--- Screen output using the values already stored in the config container ---*/

    if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
      cout.precision(5);
      cout.setf(ios::fixed, ios::floatfield);

      if (writeHeads && output && !config->GetDiscreteAdjoint()) {
        cout << endl << "---------------------------- Outlet properties --------------------------" << endl;
      }

      for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
        outletTagBound = config->GetMarkerOutletTagBound(iMarkerOutlet);
        if (writeHeads && output && !config->GetDiscreteAdjoint()) {
          /*--- Geometry defintion ---*/

          cout << "Outlet surface: " << outletTagBound << "." << endl;

          if ((nDim == 3) || axisymmetric) {
            cout << "Area (m^2): " << config->GetOutletArea(outletTagBound) << endl;
          }
          if (nDim == 2) {
            cout << "Length (m): " << config->GetOutletArea(outletTagBound) << "." << endl;
          }

          cout << setprecision(5)
               << "Outlet Avg. Density (kg/m^3): " << config->GetOutletDensity(outletTagBound) * config->GetDensityRef()
               << endl;
          su2double outletMDot =
              fabs(config->GetOutletMassFlow(outletTagBound)) * config->GetDensityRef() * config->GetVelocityRef();
          su2double outletMDotTarget =
              fabs(config->GetOutletPressure(outletTagBound)) / (config->GetDensityRef() * config->GetVelocityRef());
          cout << "Outlet mass flow (kg/s): " << setprecision(5) << outletMDot << endl;
          cout << "target mass flow (kg/s): " << setprecision(5) << outletMDotTarget << endl;
          su2double goal = 100.0 * outletMDot / outletMDotTarget;
          cout << "Target achieved:" << setprecision(5) << goal << " % " << endl;
        }
      }

      if (writeHeads && output && !config->GetDiscreteAdjoint()) {
        cout << endl;
        cout << "-------------------------------------------------------------------------" << endl << endl;
      }

      cout.unsetf(ios_base::floatfield);
    }

    delete[] outletMassFlowLocal;
    delete[] outletDensityLocal;
    delete[] outletAreaLocal;

    delete[] outletMassFlowTotal;
    delete[] outletDensityTotal;
    delete[] outletAreaTotal;

    delete[] outletMassFlow;
    delete[] outletDensity;
    delete[] outletArea;
  }
}

void CIncEulerSolver::PrintVerificationError(const CConfig* config) const {
  SU2_ZONE_SCOPED

  if ((rank != MASTER_NODE) || (mgLevel != MESH_0)) return;

  if (config && !config->GetDiscreteAdjoint()) {
    cout.precision(6);
    cout.setf(ios::scientific, ios::floatfield);

    cout << endl << "------------------------ Global Error Analysis --------------------------" << endl;

    cout << setw(20) << "RMS Error [P]: " << setw(12) << verificationSolution->GetErrorRMS(0) << "     | ";
    cout << setw(20) << "Max Error [P]: " << setw(12) << verificationSolution->GetErrorMax(0);
    cout << endl;

    cout << setw(20) << "RMS Error [U]: " << setw(12) << verificationSolution->GetErrorRMS(1) << "     | ";
    cout << setw(20) << "Max Error [U]: " << setw(12) << verificationSolution->GetErrorMax(1);
    cout << endl;

    cout << setw(20) << "RMS Error [V]: " << setw(12) << verificationSolution->GetErrorRMS(2) << "     | ";
    cout << setw(20) << "Max Error [V]: " << setw(12) << verificationSolution->GetErrorMax(2);
    cout << endl;

    if (nDim == 3) {
      cout << setw(20) << "RMS Error [W]: " << setw(12) << verificationSolution->GetErrorRMS(3) << "     | ";
      cout << setw(20) << "Max Error [W]: " << setw(12) << verificationSolution->GetErrorMax(3);
      cout << endl;
    }

    if (config->GetEnergyEquation()) {
      cout << setw(20) << "RMS Error [T]: " << setw(12) << verificationSolution->GetErrorRMS(nDim + 1) << "     | ";
      cout << setw(20) << "Max Error [T]: " << setw(12) << verificationSolution->GetErrorMax(nDim + 1);
      cout << endl;
    }

    cout << "-------------------------------------------------------------------------" << endl << endl;
    cout.unsetf(ios_base::floatfield);
  }
}

void CIncEulerSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Adjust the number of solution variables in the restart. We always
   carry a space in nVar for the energy equation in the solver, but we only
   write it to the restart if it is active. Therefore, we must reduce nVar
   here if energy is inactive so that the restart is read correctly. ---*/

  su2double valSolution[MAXNVAR] = {0.0};

  auto nVarRestart = nVar;
  if (!(config->GetEnergyEquation() || config->GetWeaklyCoupledHeat())) {
    nVarRestart--;
    valSolution[nVar - 1] = GetTemperatureInf();
  }

  LoadRestartImpl(geometry, solver, config, iter, updateGeo, valSolution, nVarRestart);

  if (pressureBased) {
    /*--- Initialize the edge mass flux array ---*/

    unsigned long iEdge, iPoint, jPoint;
    su2double meanVelocity[MAXNDIM], meanDensity;

    for (iEdge = 0; iEdge < geometry[MESH_0]->GetnEdge(); iEdge++) {
      iPoint = geometry[MESH_0]->edges->GetNode(iEdge, 0);
      jPoint = geometry[MESH_0]->edges->GetNode(iEdge, 1);

      /*--- Compute average velocities and density between two nodes ---*/

      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        meanVelocity[iDim] = 0.5 * (nodes->GetVelocity(iPoint, iDim) + nodes->GetVelocity(jPoint, iDim));

      meanDensity = 0.5 * (nodes->GetDensity(iPoint) + nodes->GetDensity(jPoint));

      /*--- Initialize the edge mass flux ---*/

      edgeMassFluxes[iEdge] = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        edgeMassFluxes[iEdge] += meanDensity * meanVelocity[iDim] * geometry[MESH_0]->edges->GetNormal(iEdge)[iDim];
    }
  }
}

void CIncEulerSolver::SetFreeStreamSolution(const CConfig* config) {
  SU2_ZONE_SCOPED
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    nodes->SetSolution(iPoint, 0, pressureInf);
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      nodes->SetSolution(iPoint, iDim + 1, velocityInf[iDim]);
    }
    nodes->SetSolution(iPoint, nDim + 1, temperatureInf);
  }
  END_SU2_OMP_FOR
}

unsigned long CIncEulerSolver::RegisterSolutionExtra(bool input, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
    if (input)
      AD::RegisterInput(sPvals.streamwisePeriodicPressureDrop);
    else
      AD::RegisterOutput(sPvalsUpdated.streamwisePeriodicPressureDrop);
    return 1;
  }
  return 0;
}

void CIncEulerSolver::SetAdjointSolutionExtra(const su2activevector& adjSol, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
    SU2_TYPE::SetDerivative(sPvalsUpdated.streamwisePeriodicPressureDrop, SU2_TYPE::GetValue(adjSol[0]));
  }
}

void CIncEulerSolver::ExtractAdjointSolutionExtra(su2activevector& adjSol, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
    adjSol[0] = SU2_TYPE::GetDerivative(sPvals.streamwisePeriodicPressureDrop);
  }
}

void CIncEulerSolver::CorrectPressureGradient(su2double* correctedGradPressure, const su2double* avgGradPressure,
                                              const su2double pressureI, const su2double pressureJ,
                                              const su2double* edgeVector, const su2double distIj2) {
  /*--- Eq 15.62 F Moukalled, L Mangani M. Darwish OpenFOAM and uFVM book. ---*/
  su2double projMeanGradPressureEdge = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    projMeanGradPressureEdge += avgGradPressure[iDim] * edgeVector[iDim];
  }
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    correctedGradPressure[iDim] =
        avgGradPressure[iDim] - (projMeanGradPressureEdge - (pressureJ - pressureI)) * edgeVector[iDim] / distIj2;
  }
}

void CIncEulerSolver::ComputeEdgeMassFluxesRhieChow(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Compute gradients to be used in Rhie Chow interpolation ---*/

  if (config->GetKindGradientMethod() == GREEN_GAUSS) {
    SetPrimitiveGradientGG(geometry, config);
  }
  if (config->GetKindGradientMethod() == LEAST_SQUARES || config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    SetPrimitiveGradientLS(geometry, config);
  }

  unsigned short iDim;
  unsigned long iPoint, jPoint;
  const su2double *normal = nullptr, *coordI, *coordJ, *gridVelI, *gridVelJ;
  su2double gradPressureF[MAXNDIM], gradPressureAvg[MAXNDIM], edgeVector[MAXNDIM], distIj2, coeffMom;

  CSolver* poissonSolver = solverContainer[POISSON_SOL];
  CVariable* poissonNodes = poissonSolver->GetNodes();

  /*--- Mass flux is computed over all edges. Each edge writes only its own slot of
  EdgeMassFluxes, so no coloring is needed to avoid races between edges sharing a point. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    normal = geometry->edges->GetNormal(iEdge);

    if (dynamicGrid) {
      gridVelI = geometry->nodes->GetGridVel(iPoint);
      gridVelJ = geometry->nodes->GetGridVel(jPoint);
    }

    /*--- Correct pressure gradient ---*/

    coordI = geometry->nodes->GetCoord(iPoint);
    coordJ = geometry->nodes->GetCoord(jPoint);
    distIj2 = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      edgeVector[iDim] = coordJ[iDim] - coordI[iDim];
      distIj2 += edgeVector[iDim] * edgeVector[iDim];
    }

    /*--- 1. Interpolate the pressure gradient based on node values ---*/

    for (iDim = 0; iDim < nDim; iDim++)
      gradPressureAvg[iDim] = 0.5 * (nodes->GetGradientPrimitive(iPoint, primIdx.Pressure(), iDim) +
                                     nodes->GetGradientPrimitive(jPoint, primIdx.Pressure(), iDim));

    /*--- 2. Compute pressure gradient at the face ---*/

    CorrectPressureGradient(gradPressureF, gradPressureAvg, nodes->GetPressure(iPoint), nodes->GetPressure(jPoint),
                            edgeVector, distIj2);

    /*--- Linearly interpolated coefficient. ---*/

    coeffMom = 0.5 * (poissonNodes->GetMomCoeff(iPoint) + poissonNodes->GetMomCoeff(jPoint));

    /*--- Initialize mass flux ---*/

    edgeMassFluxes[iEdge] = 0.0;

    for (iDim = 0; iDim < nDim; iDim++) {
      /*--- Face average mass flux. ---*/

      su2double meanMassFlux = 0.5 * (nodes->GetDensity(iPoint) * nodes->GetVelocity(iPoint, iDim) +
                                      nodes->GetDensity(jPoint) * nodes->GetVelocity(jPoint, iDim));

      if (dynamicGrid) {
        meanMassFlux -= 0.5 * (nodes->GetDensity(iPoint) * gridVelI[iDim] + nodes->GetDensity(jPoint) * gridVelJ[iDim]);
      }

      /*--- Correction based on Rhie-Chow. ---*/

      su2double rhieChowCorrection = coeffMom * (gradPressureF[iDim] - gradPressureAvg[iDim]);

      su2double correctedMassFlux = meanMassFlux - rhieChowCorrection;

      /*--- Update edge mass flux ---*/

      edgeMassFluxes[iEdge] += correctedMassFlux * normal[iDim];
    }
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::ApplyPressureVelocityCorrection(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Start of computing the corrections ---*/
  unsigned long iPoint, jPoint, iMarker, iVertex;
  unsigned short iDim, kindBC;
  su2double currentPressure, factor, pCorrRef, vol, delT;
  string markerTag;
  const su2double* normal = nullptr;

  bool automaticURF = config->GetSIMPLEOptions().automaticRelaxationFactors;

  CSolver* poissonSolver = solverContainer[POISSON_SOL];
  CVariable* poissonNodes = poissonSolver->GetNodes();

  /*--- Combine all pressure corrections into a vector for easy access ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    pressureCorrection[iPoint] = poissonNodes->GetSolution(iPoint, 0);
  }
  END_SU2_OMP_FOR

  /*--- Define a reference pressure. Fixed at 0 for now: for a domain with at least one
  Dirichlet pressure boundary (an outlet or a far-field with outflow) this reference is
  unused (the boundary loop below overwrites pressureCorrection at those points instead),
  but for a fully closed domain (walls only) the Poisson system is pure-Neumann and has no
  pressure datum, so pinning a single point's correction to a real reference value would be
  needed there instead of leaving it at 0. ---*/

  pCorrRef = 0.0;

  /*--- Compute Velocity Corrections and under relaxation factor for the pressure. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      momentumCorrection[iPoint][iDim] =
          -poissonNodes->GetMomCoeff(iPoint) * poissonNodes->GetGradient(iPoint, 0, iDim);
    }

    if (automaticURF) {
      /*--- a_P = dR/d(rho u) has mass/time units, so it needs the same /density SetMomCoeff
       * applies for the same reason. Block row 0 is the continuity/pressure row, not a velocity
       * direction - starting the diagonal sum from iDim=0 mixed it into a_P, and summing every
       * velocity direction's diagonal made alpha_p dimension-dependent. Use the x-momentum row
       * alone, matching SetMomCoeff's own convention that this coefficient is the same in every
       * direction. ---*/
      const auto view = jacobian.GetBlockView(iPoint, iPoint);
      factor = view(1, 1) / nodes->GetDensity(iPoint);
      vol = geometry->nodes->GetVolume(iPoint);
      delT = nodes->GetDeltaTime(iPoint);
      alphaP[iPoint] = (vol / delT) / (factor + (vol / delT));
    } else {
      alphaP[iPoint] = config->GetSIMPLEOptions().relaxationFactorPressure;
    }
  }
  END_SU2_OMP_FOR

  // TODO: The HbyA correction is always zero during the first PISO correction, therefore this can be skipped.
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      momentumCorrection[iPoint][iDim] += poissonNodes->GetHbyACorrection(iPoint, iDim);
    }
  }
  END_SU2_OMP_FOR

  /*--- Compute the edge corrections based on the average of the momentum coefficients and the average of the p'
   * gradient. ---*/

  su2double *coordI, *coordJ;
  su2double gradPressureF[MAXNDIM], gradPressureAvg[MAXNDIM], edgeVector[MAXNDIM], distIj2;
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    normal = geometry->edges->GetNormal(iEdge);

    /*--- Correct pressure deviation (p') gradient ---*/

    coordI = geometry->nodes->GetCoord(iPoint);
    coordJ = geometry->nodes->GetCoord(jPoint);
    distIj2 = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      edgeVector[iDim] = coordJ[iDim] - coordI[iDim];
      distIj2 += edgeVector[iDim] * edgeVector[iDim];
    }

    /*--- 1. Interpolate the p' gradient based on node values - deliberately zero: this is a
    compact (orthogonal-only) mass-flux correction, not an oversight. Feeding the real,
    node-averaged p' gradient here (available via GetGradient(), already used correctly a few
    lines above for the interior velocity correction) was tried and measured to reintroduce
    checkerboard-style pressure-velocity decoupling - the 3D sphere case diverges from the first
    iteration regardless of CFL, with the same sign-flipping, magnitude-growing oscillation
    signature as the unrelated broken-SIMPLEC finding. A node-averaged gradient is exactly the
    kind of quantity Rhie-Chow interpolation exists to avoid using directly in a face mass flux.
    Kept explicitly zero (rather than reachable only by accident through
    GetGradient_Primitive's unrelated always-0.0 base-class stub) so a future refactor cannot
    silently reintroduce this instability by "fixing" what looks like a missing override. ---*/

    for (iDim = 0; iDim < nDim; iDim++) gradPressureAvg[iDim] = 0.0;

    /*--- 2. Compute p' at the face ---*/

    CorrectPressureGradient(gradPressureF, gradPressureAvg, poissonNodes->GetSolution(iPoint, 0),
                            poissonNodes->GetSolution(jPoint, 0), edgeVector, distIj2);

    /*--- Initialize projected velocity and density ---*/

    su2double projMassFluxCorrection = 0.0;

    for (iDim = 0; iDim < nDim; iDim++) {
      su2double massFluxCorrection =
          -0.5 * (poissonNodes->GetMomCoeff(iPoint) + poissonNodes->GetMomCoeff(jPoint)) * gradPressureF[iDim];

      /*--- 2nd piso correction term (HbyA') --- (TODO: this is zero for the first correction and can thus also be
       * skipped) ---*/

      massFluxCorrection +=
          0.5 * (poissonNodes->GetHbyACorrection(iPoint, iDim) + poissonNodes->GetHbyACorrection(jPoint, iDim));

      /*--- Accumulate into the edge mass flux correction ---*/

      projMassFluxCorrection += massFluxCorrection * normal[iDim];
    }

    /*--- Set the mass flux correction ---*/

    edgeMassFluxCorrection[iEdge] = projMassFluxCorrection;
  }
  END_SU2_OMP_FOR

  /*--- Reassign strong boundary conditions ---*/
  /*--- For now I only have velocity inlet and fully developed outlet. Will need to add other types of inlet/outlet
   * conditions where different treatment of pressure might be needed. Symmetry and Euler wall are weak BCs. ---*/
  for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
    kindBC = config->GetMarkerAllKindBC(iMarker);
    markerTag = config->GetMarkerAllTagBound(iMarker);
    switch (kindBC) {
      case EULER_WALL:
      case SYMMETRY_PLANE:
        break;

      /*--- Nothing at MPI boundaries ---*/
      case SEND_RECEIVE:
        break;

      /*--- Only a fully developed outlet is implemented. For pressure, a dirichlet
            BC has to be applied and no correction is necessary. Velocity has a neumann BC. ---*/
      case OUTLET_FLOW: {
        auto kindOutlet = config->GetKindIncOutlet(markerTag);
        switch (kindOutlet) {
          case IncOutletType::PRESSURE_OUTLET: {
            SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
            for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
              iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
              if (geometry->nodes->GetDomain(iPoint)) pressureCorrection[iPoint] = pCorrRef;
            }
            END_SU2_OMP_FOR
            break;
          }
          // TODO: other outlet types
          default:
            SU2_MPI::Error(
                "The requested outflow boundary condition has not yet been implemented for the pressure based poisson "
                "solver",
                CURRENT_FUNCTION);
            break;
        }
        break;
      }

      /*--- Only a fixed velocity inlet is implemented now. Along with the wall boundaries,
       * the velocity is known and thus no correction is necessary.---*/
      case ISOTHERMAL:
      case HEAT_FLUX:
      case INLET_FLOW: {
        SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (geometry->nodes->GetDomain(iPoint)) {
            for (iDim = 0; iDim < nDim; iDim++) momentumCorrection[iPoint][iDim] = 0.0;
            alphaP[iPoint] = 1.0;
          }
        }
        END_SU2_OMP_FOR
        break;
      }

        /*--- Farfield is treated as a fully developed flow for pressure and a fixed pressure is
         * used, thus no correction is necessary. The treatment for velocity depends on whether the
         * flow is into the domain or out. If flow is in, a dirichlet bc is applied and no correction
         * is made, otherwise a Neumann BC is used and velocity is adjusted. ---*/

      case FAR_FIELD:
        SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (geometry->nodes->GetDomain(iPoint)) {
            // Check if the boundary condition is an inlet or not
            if (nodes->GetStrongBC(iPoint)) {
              for (iDim = 0; iDim < nDim; iDim++) momentumCorrection[iPoint][iDim] = 0.0;
            }
            pressureCorrection[iPoint] = pCorrRef;
          }
        }
        END_SU2_OMP_FOR
        break;

      default:
        SU2_MPI::Error(
            "The requested boundary condition has not yet been implemented for the pressure based poisson solver",
            CURRENT_FUNCTION);
        break;
    }
  }

  /*--- Apply corrections to the nodal solution ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Pressure corrections ---*/

    currentPressure = nodes->GetPressure(iPoint);
    currentPressure += alphaP[iPoint] * (pressureCorrection[iPoint] - pCorrRef);
    nodes->SetSolution(iPoint, 0, currentPressure);

    /*--- Velocity corrections ---*/

    for (iDim = 0; iDim < nDim; ++iDim) {
      nodes->SetSolution(
          iPoint, iDim + 1,
          nodes->GetSolution(iPoint, iDim + 1) + momentumCorrection[iPoint][iDim] / nodes->GetDensity(iPoint));
      poissonNodes->SetMomentumCorrection(iPoint, iDim, momentumCorrection[iPoint][iDim]);
    }

    /*--- Update primitive variables ---*/

    nodes->SetPressure(iPoint);
    nodes->SetVelocity(iPoint);
  }
  END_SU2_OMP_FOR

  /*--- Add corrections to the edge velocities. Each edge accumulates only into its own slot,
  so partitioning by edge index is race-free. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++)
    edgeMassFluxes[iEdge] += edgeMassFluxCorrection[iEdge];
  END_SU2_OMP_FOR

  /*--- Reset HbyA for next iteration ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) poissonNodes->SetHbyACorrection(iPoint, iDim, 0.0);
  }
  END_SU2_OMP_FOR

  /*--- periodic communication for both the momentum and the poisson equations as both are now updated ---*/
  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
  }

  /*--- Communicate updated velocities and pressure ---*/
  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);
}
