/*!
 * \file CIncNSSolver.cpp
 * \brief Main subroutines for solving Navier-Stokes incompressible flow.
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

#include "../../include/solvers/CIncNSSolver.hpp"
#include "../../include/variables/CIncNSVariable.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../include/solvers/CFVMFlowSolverBase.inl"
#include "../../include/numerics_simd/flow/sides.hpp"

/*--- Explicit instantiation of the parent class of CIncEulerSolver,
 *    to spread the compilation over two cpp files. ---*/
template class CFVMFlowSolverBase<CIncEulerVariable, EnumRegime::INCOMPRESSIBLE>;

CIncNSSolver::CIncNSSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh)
    : CIncEulerSolver(geometry, config, iMesh, true) {
  SU2_ZONE_SCOPED

  /*--- Read farfield conditions from config ---*/

  viscosityInf = config->GetViscosityFreeStreamND();
  tkeInf = config->GetTkeFreeStreamND();
  temperatureLimits[0] = config->GetTemperatureLimits(0);
  temperatureLimits[1] = config->GetTemperatureLimits(1);

  /*--- Initialize the secondary values for direct derivative approximations ---*/

  switch (config->GetDirectDiff()) {
    case D_VISCOSITY:
      SU2_TYPE::SetDerivative(viscosityInf, 1.0);
      break;
    default:
      break;
  }

  if (config->GetMulticomponentFluid() && config->GetEnergyEquation()) {
    enthalpyDiffusion.resize(nPoint, config->GetnSpecies()) = su2double(0.0);
    gradEnthalpyDiffusion.resize(nPoint, config->GetnSpecies()) = su2double(0.0);
  }

  /*--- Set the initial Streamwise periodic pressure drop value. ---*/

  if (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE)
    // Note during restarts, the flow.meta is read first. But that sets the cfg-value so we are good here.
    sPvals.streamwisePeriodicPressureDrop = config->GetStreamwisePeriodicPressureDrop();
}

void CIncNSSolver::ApplySpark(CGeometry* geometry, CSolver** solverContainer, const CConfig* config) {
  CFluidModel* fluidModelLocal = solverContainer[FLOW_SOL]->GetFluidModel();
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPoint; iPoint++) {
    if (!InSpark(config, geometry->nodes->GetCoord(iPoint))) continue;
    const su2double* scalars = solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(iPoint);
    nodes->SetTemperature(iPoint, config->GetSparkTemperature(), temperatureLimits);
    fluidModelLocal->SetTDStateT(config->GetSparkTemperature(), scalars);
    nodes->SetSolution(iPoint, nDim + 1, fluidModelLocal->GetEnthalpy());
    nodes->SetDensity(iPoint, fluidModelLocal->GetDensity());
    nodes->SetSpecificHeatCp(iPoint, fluidModelLocal->GetCp());
    nodes->SetSpecificHeatCv(iPoint, fluidModelLocal->GetCv());
    nodes->SetThermalConductivity(iPoint, fluidModelLocal->GetThermalConductivity());
    nodes->SetLaminarViscosity(iPoint, fluidModelLocal->GetLaminarViscosity());
  }
  END_SU2_OMP_FOR
}

void CIncNSSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                 unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED

  const auto innerIter = config->GetInnerIter();
  const bool muscl = config->GetMUSCLFlow() && (iMesh == MESH_0);
  const bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE) && (innerIter <= config->GetLimiterIter());
  const bool vanAlbada = (config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE);
  const bool wallFunctions = config->GetWallFunctions();
  const bool energy = config->GetEnergyEquation();
  const bool combustion = config->GetCanteraCombustion();

  if (energy && combustion) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);)
    if (SparkActive(config)) ApplySpark(geometry, solverContainer, config);
  }

  /*--- Common preprocessing steps (implemented by CEulerSolver) ---*/

  CommonPreprocessing(geometry, solverContainer, config, iMesh, iRKStep, runTimeEqSystem, output);

  if (enthalpyDiffusion.rows() > 0) ComputeEnthalpyDiffusionTerms(solverContainer, config);

  /*--- Compute gradient for MUSCL reconstruction ---*/

  if (config->GetReconstructionGradientRequired() && muscl && !center) {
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
  }

  /*--- Compute gradient of the primitive variables ---*/

  if (config->GetKindGradientMethod() == GREEN_GAUSS) {
    SetPrimitiveGradientGG(geometry, config);
  } else if (config->GetKindGradientMethod() == LEAST_SQUARES ||
             config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    SetPrimitiveGradientLS(geometry, config);
  }

  /*--- Compute the limiters ---*/

  if (muscl && !center && limiter && !vanAlbada && !output) {
    SetPrimitiveLimiter(geometry, config);
  }

  if (output) ComputeVorticityAndStrainMag(*config, geometry, iMesh);

  /*--- Compute the TauWall from the wall functions ---*/

  if (wallFunctions) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(SetTauWallWF(geometry, solverContainer, config);)
  }

  /*--- Compute recovered pressure and temperature for streamwise periodic flow ---*/
  if (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE)
    ComputeStreamwisePeriodicRecoveredValues(config, geometry, iMesh);
}

void CIncNSSolver::GetStreamwisePeriodicProperties(const CGeometry* geometry, CConfig* config,
                                                   const unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*---------------------------------------------------------------------------------------------*/
  // 1. Evaluate massflow, area avg density & Temperature and Area at streamwise periodic outlet.
  // 2. Update delta_p is target massflow is chosen.
  // 3. Loop Heatflux markers and integrate heat across the boundary. Only if energy equation is on.
  /*---------------------------------------------------------------------------------------------*/

  /*-------------------------------------------------------------------------------------------------*/
  /*--- 1. Evaluate Massflow [kg/s], area-averaged density [kg/m^3] and Area [m^2] at the         ---*/
  /*---    (there can be only one) streamwise periodic outlet/donor marker. Massflow is obviously ---*/
  /*---    needed for prescribed massflow but also for the additional source and heatflux         ---*/
  /*---    boundary terms of the energy equation. Area and the avg-density are used for the       ---*/
  /*---    Pressure-Drop update in case of a prescribed massflow.                                 ---*/
  /*-------------------------------------------------------------------------------------------------*/

  su2double areaLocal = 0.0, massFlowLocal = 0.0, averageDensityLocal = 0.0, temperatureLocal = 0.0;

  for (auto iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    /*--- Only "outlet"/donor periodic marker. GetnMarker_Periodic counts from 1: First all the inlet marker from
          the periodic marker pairs and then the all the outlets. I.e. in order to get the outlet of the first pair
          we need to divide the number of periodic markers by 2 and add 1 (because count starts at 1). ---*/
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY &&
        config->GetMarkerAllPerBound(iMarker) == (config->GetnMarkerPeriodic() / 2 + 1)) {
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          /*--- A = dot_prod(n_A*n_A), with n_A beeing the area-normal. ---*/

          const auto areaNormal = geometry->vertex[iMarker][iVertex]->GetNormal();

          const su2double faceArea = GeometryToolbox::Norm(nDim, areaNormal);

          /*--- m_dot = dot_prod(n*v) * A * rho, with n beeing unit normal. ---*/
          massFlowLocal += nodes->GetProjVel(iPoint, areaNormal) * nodes->GetDensity(iPoint);

          areaLocal += faceArea;

          averageDensityLocal += faceArea * nodes->GetDensity(iPoint);

          /*--- Due to periodicity, temperatures are equal one the inlet(1) and outlet(2) ---*/
          temperatureLocal += faceArea * nodes->GetTemperature(iPoint);

        }  // if domain
      }    // loop vertices
    }      // loop periodic boundaries
  }        // loop MarkerAll

  // MPI Communication: Sum Area, Sum rho*A & T*A and divide by AreaGlobal, sum massflow
  su2double areaGlobal(0), averageDensityGlobal(0), massFlowGlobal(0), temperatureGlobal(0);
  SU2_MPI::Allreduce(&areaLocal, &areaGlobal, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&averageDensityLocal, &averageDensityGlobal, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&massFlowLocal, &massFlowGlobal, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&temperatureLocal, &temperatureGlobal, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  averageDensityGlobal /= areaGlobal;
  temperatureGlobal /= areaGlobal;

  /*--- Set solver variables ---*/
  sPvals.streamwisePeriodicMassFlow = massFlowGlobal;
  sPvals.streamwisePeriodicInletTemperature = temperatureGlobal;
  sPvals.streamwisePeriodicBoundaryArea = areaGlobal;
  sPvals.streamwisePeriodicAvgDensity = averageDensityGlobal;

  if (config->GetEnergyEquation()) {
    /*---------------------------------------------------------------------------------------------*/
    /*--- 3. Compute the integrated Heatflow [W] for the energy equation source term, heatflux  ---*/
    /*---    boundary term and recovered Temperature. The computation is not completely clear.  ---*/
    /*---    Here the Heatflux from all Boundary markers in the config-file is used.            ---*/
    /*---------------------------------------------------------------------------------------------*/

    su2double heatFlowLocal = 0.0, heatFlowGlobal = 0.0;

    /*--- Loop over all heatflux Markers ---*/
    for (auto iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) == HEAT_FLUX) {
        /*--- Identify the boundary by string name and retrive heatflux from config ---*/
        const auto markerStringTag = config->GetMarkerAllTagBound(iMarker);
        const su2double wallHeatFlux = config->GetWallHeatFlux(markerStringTag);

        for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (!geometry->nodes->GetDomain(iPoint)) continue;

          const auto areaNormal = geometry->vertex[iMarker][iVertex]->GetNormal();

          const su2double faceArea = GeometryToolbox::Norm(nDim, areaNormal);

          heatFlowLocal += faceArea * (-1.0) * wallHeatFlux / config->GetHeatFluxRef();
        }  // loop Vertices
      }    // loop Heatflux marker
    }      // loop AllMarker

    /*--- MPI Communication sum up integrated Heatflux from all processes ---*/
    SU2_MPI::Allreduce(&heatFlowLocal, &heatFlowGlobal, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    /*--- Set the solver variable Integrated Heatflux ---*/
    sPvals.streamwisePeriodicIntegratedHeatFlow = heatFlowGlobal;
  }  // if energy
}

void CIncNSSolver::ComputeStreamwisePeriodicRecoveredValues(CConfig* config, const CGeometry* geometry,
                                                            const unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool energy = (config->GetEnergyEquation() && config->GetStreamwisePeriodicTemperature());
  const auto innerIter = config->GetInnerIter();

  /*--- Reference node on inlet periodic marker to compute relative distance along periodic translation vector. ---*/
  const auto referenceNode = geometry->GetStreamwisePeriodicRefNode();

  /*--- Compute square of the distance between the 2 periodic surfaces. ---*/
  const su2double norm2Translation = GeometryToolbox::SquaredNorm(nDim, config->GetPeriodicTranslation(0));

  /*--- Compute recoverd pressure and temperature for all points ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    /*--- First, compute helping terms based on relative distance (0,l) between periodic markers ---*/
    su2double dotProduct = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      dotProduct += fabs((geometry->nodes->GetCoord(iPoint, iDim) - referenceNode[iDim]) *
                         config->GetPeriodicTranslation(0)[iDim]);

    /*--- Second, substract/add correction from reduced pressure/temperature to get recoverd pressure/temperature ---*/
    const su2double pressureRecovered =
        nodes->GetPressure(iPoint) - sPvals.streamwisePeriodicPressureDrop / norm2Translation * dotProduct;
    nodes->SetStreamwisePeriodicRecoveredPressure(iPoint, pressureRecovered);

    /*--- innerIter > 0 as otherwise MassFlow in the denominator would be zero ---*/
    if (energy && innerIter > 0) {
      su2double temperatureRecovered = nodes->GetTemperature(iPoint);
      temperatureRecovered +=
          sPvals.streamwisePeriodicIntegratedHeatFlow /
          (sPvals.streamwisePeriodicMassFlow * nodes->GetSpecificHeatCp(iPoint) * norm2Translation) * dotProduct;
      nodes->SetStreamwisePeriodicRecoveredTemperature(iPoint, temperatureRecovered);
    }
  }  // for iPoint
  END_SU2_OMP_FOR

  /*--- Compute the integrated Heatflux Q into the domain, and massflow over periodic markers ---*/
  SU2_OMP_SAFE_GLOBAL_ACCESS(GetStreamwisePeriodicProperties(geometry, config, iMesh);)
}

CNumerics::ResidualType<> CIncNSSolver::Viscous_Residual(unsigned long iEdge, CGeometry* geometry,
                                                         CSolver** solverContainer, CNumerics* numerics,
                                                         CConfig* config) {
  const bool energyMulticomponent = config->GetMulticomponentFluid() && config->GetEnergyEquation();

  /*--- Contribution to heat flux due to enthalpy diffusion for multicomponent and reacting flows ---*/
  if (energyMulticomponent) {
    const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
    const int nSpecies = config->GetnSpecies();
    ComputeEnthalpyDiffusion(iEdge, geometry, solverContainer, numerics, nSpecies, implicit);
  }

  return ViscousResidualImpl(iEdge, geometry, solverContainer, numerics, config);
}

CIncFluxData CIncNSSolver::GetIncFluxData(const CSolver* const* solvers) const {
  auto data = CIncEulerSolver::GetIncFluxData(solvers);
  if (enthalpyDiffusion.rows() > 0) {
    data.enthalpyDiffusion = &enthalpyDiffusion;
    data.gradEnthalpyDiffusion = &gradEnthalpyDiffusion;
  }
  return data;
}

void CIncNSSolver::ComputeEnthalpyDiffusion(unsigned long iEdge, CGeometry* geometry, CSolver** solverContainer,
                                            CNumerics* numerics, const int nSpecies, const bool implicit) {
  SU2_ZONE_SCOPED

  CVariable* speciesNodes = solverContainer[SPECIES_SOL]->GetNodes();
  /*--- Points in edge ---*/

  auto iPoint = geometry->edges->GetNode(iEdge, 0);
  auto jPoint = geometry->edges->GetNode(iEdge, 1);

  /*--- Points coordinates, and normal vector ---*/

  const su2double* normal = geometry->edges->GetNormal(iEdge);
  const su2double* coordI = geometry->nodes->GetCoord(iPoint);
  const su2double* coordJ = geometry->nodes->GetCoord(jPoint);

  /*--- set maximum static array ---*/

  /*--- Species variables, and its gradients ---*/
  const su2double* speciesI = speciesNodes->GetSolution(iPoint);
  const su2double* speciesJ = speciesNodes->GetSolution(jPoint);
  CMatrixView<const su2double> speciesGradI = speciesNodes->GetGradient(iPoint);
  CMatrixView<const su2double> speciesGradJ = speciesNodes->GetGradient(jPoint);

  /*--- Compute Projected gradient for species variables ---*/
  su2double projGradScalarVarNoCorr[MAX_TRANSPORTED_SPECIES]{0.0};
  su2double projMeanGradScalarVar[MAX_TRANSPORTED_SPECIES]{0.0};
  numerics->ComputeProjectedGradient(nDim, nSpecies, normal, coordI, coordJ, speciesGradI, speciesGradJ, true, speciesI,
                                     speciesJ, projGradScalarVarNoCorr, projMeanGradScalarVar);

  /*--- Enthalpy diffusion terms and their gradient (for implicit) were stored per point in Preprocessing. ---*/

  const su2double* enthalpyDiffusionI = enthalpyDiffusion[iPoint];
  const su2double* enthalpyDiffusionJ = enthalpyDiffusion[jPoint];
  const su2double* gradEnthalpyDiffusionI = gradEnthalpyDiffusion[iPoint];
  const su2double* gradEnthalpyDiffusionJ = gradEnthalpyDiffusion[jPoint];

  /*--- Compute Enthalpy diffusion flux and its jacobian (for implicit iterations) ---*/
  su2double fluxEnthalpyDiffusion = 0.0;
  su2double jacFluxEnthalpyDiffusion = 0.0;
  for (int iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    fluxEnthalpyDiffusion +=
        0.5 * (enthalpyDiffusionI[iSpecies] + enthalpyDiffusionJ[iSpecies]) * projMeanGradScalarVar[iSpecies];
    if (implicit)
      jacFluxEnthalpyDiffusion +=
          0.5 * (gradEnthalpyDiffusionI[iSpecies] + gradEnthalpyDiffusionJ[iSpecies]) * projMeanGradScalarVar[iSpecies];
  }

  /*--- Set heat flux and jacobian (for implicit) due to enthalpy diffusion ---*/

  numerics->SetHeatFluxDiffusion(fluxEnthalpyDiffusion);
  if (implicit) numerics->SetJacHeatFluxDiffusion(jacFluxEnthalpyDiffusion);
}

void CIncNSSolver::ComputeEnthalpyDiffusionTerms(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  CFluidModel* valFluidModel = GetFluidModel();
  CVariable* speciesNodes = solverContainer[SPECIES_SOL]->GetNodes();
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Mass diffusivities are evaluated here and stored in the flow variables, from where the species solver copies
   *    them (CSpeciesSolver::Preprocessing), instead of being computed again. ---*/
  const bool storeDiffusivity = (config->GetKindFluidModel() == FLUID_CANTERA);
  auto* flowNodes = static_cast<CIncNSVariable*>(nodes);
  const unsigned short nSpecies = config->GetnSpecies();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    valFluidModel->SetTDStateT(nodes->GetPrimitive(iPoint)[primIdx.Temperature()], speciesNodes->GetSolution(iPoint));
    valFluidModel->SetEddyViscosity(nodes->GetPrimitive(iPoint)[primIdx.EddyViscosity()]);
    valFluidModel->GetEnthalpyDiffusivity(enthalpyDiffusion[iPoint]);
    if (implicit) valFluidModel->GetGradEnthalpyDiffusivity(gradEnthalpyDiffusion[iPoint]);
    if (storeDiffusivity) {
      for (unsigned short iVar = 0; iVar <= nSpecies; iVar++)
        flowNodes->SetMassDiffusivity(iPoint, valFluidModel->GetMassDiffusivity(iVar), iVar);
    }
  }
  END_SU2_OMP_FOR
}

unsigned long CIncNSSolver::SetPrimitiveVariables(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, nonPhysicalPoints = 0;
  su2double eddyVisc = 0.0, turbKe = 0.0, desLengthScale = 0.0, lesMode = 0.0;
  const su2double* scalar = nullptr;
  const TurbModel turbModel = config->GetKindTurbModel();
  const SpeciesModel speciesModel = config->GetKindSpeciesModel();

  bool tkeNeeded = (turbModel == TurbModel::SST);

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Retrieve the value of the kinetic energy (if needed) ---*/

    if (turbModel != TurbModel::NONE && solverContainer[TURB_SOL] != nullptr) {
      eddyVisc = solverContainer[TURB_SOL]->GetNodes()->GetmuT(iPoint);
      if (tkeNeeded) turbKe = solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0);

      if (config->GetKindHybridRANSLES() != NO_HYBRIDRANSLES) {
        desLengthScale = solverContainer[TURB_SOL]->GetNodes()->GetDESLengthScale(iPoint);
        lesMode = solverContainer[TURB_SOL]->GetNodes()->GetLESMode(iPoint);
      }
    }

    /*--- Retrieve scalar values (if needed) ---*/
    if (speciesModel != SpeciesModel::NONE && solverContainer[SPECIES_SOL] != nullptr) {
      scalar = solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(iPoint);
    }

    /*--- Incompressible flow, primitive variables --- */

    bool physical = static_cast<CIncNSVariable*>(nodes)->SetPrimVar(iPoint, eddyVisc, turbKe, GetFluidModel(), scalar);

    /* Check for non-realizable states for reporting. */

    if (!physical) nonPhysicalPoints++;

    /*--- Set the DES length scale ---*/

    nodes->SetDESLengthScale(iPoint, desLengthScale);

    /*--- Set the LES sensor ---*/

    nodes->SetLESMode(iPoint, lesMode);
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  return nonPhysicalPoints;
}

void CIncNSSolver::BCWallGeneric(const CGeometry* geometry, const CConfig* config, unsigned short marker,
                                 unsigned short kindBoundary) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool energy = config->GetEnergyEquation();
  const bool pyCustom = config->GetMarkerAllPyCustom(marker);

  /*--- Variables for streamwise periodicity ---*/
  const bool streamwisePeriodic = (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE);
  const bool streamwisePeriodicTemperature = config->GetStreamwisePeriodicTemperature();

  /*--- Identify the boundary by string name ---*/

  const auto markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Get the specified wall heat flux, temperature or heat transfer coefficient from config ---*/

  su2double wallHeatFlux = 0.0, twall = 0.0, tinfinity = 0.0, transferCoefficient = 0.0;

  switch (kindBoundary) {
    case HEAT_FLUX:
      wallHeatFlux = config->GetWallHeatFlux(markerTag) / config->GetHeatFluxRef();
      if (config->GetIntegratedHeatFlux()) {
        wallHeatFlux /= geometry->GetSurfaceArea(config, marker);
      }
      break;
    case ISOTHERMAL:
      twall = config->GetIsothermalTemperature(markerTag) / config->GetTemperatureRef();
      break;
    case HEAT_TRANSFER:
      transferCoefficient =
          config->GetWallHeatTransferCoefficient(markerTag) * config->GetTemperatureRef() / config->GetHeatFluxRef();
      tinfinity = config->GetWallHeatTransferTemperature(markerTag) / config->GetTemperatureRef();
      break;
    default:
      SU2_MPI::Error("Unknown type of boundary condition.", CURRENT_FUNCTION);
      break;
  }

  /*--- Get wall function treatment from config. ---*/

  // const auto Wall_Function = config->GetWallFunction_Treatment(markerTag);
  //  nijso: we do not have a special treatment yet for heated walls
  //  the wall function model is written for heat flux, we have to implement isothermal wall conditions
  // if (Wall_Function != WALL_FUNCTIONS::NONE)
  //   SU2_MPI::Error("Wall function treatment not implemented yet.", CURRENT_FUNCTION);

  /*--- Loop over all of the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/

    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();

    const su2double area = GeometryToolbox::Norm(nDim, normal);

    /*--- Impose the value of the velocity as a strong boundary
     condition (Dirichlet). Fix the velocity and remove any
     contribution to the residual at this node. ---*/

    if (dynamicGrid) {
      nodes->SetVelocityOld(iPoint, geometry->nodes->GetGridVel(iPoint));
    } else {
      su2double zero[MAXNDIM] = {0.0};
      nodes->SetVelocityOld(iPoint, zero);
    }

    for (unsigned short iDim = 0; iDim < nDim; iDim++) linSysRes(iPoint, iDim + 1) = 0.0;
    nodes->SetVelResTruncErrorZero(iPoint);

    if (pressureBased) nodes->SetStrongBC(iPoint);

    /*--- Enforce the no-slip boundary condition in a strong way by
     modifying the velocity-rows of the Jacobian (1 on the diagonal). ---*/

    if (implicit) {
      for (unsigned short iVar = 1; iVar <= nDim; iVar++) jacobian.DeleteValsRowi(iPoint, iVar);
    }

    if (!energy) continue;

    switch (kindBoundary) {
      case HEAT_FLUX:

        /*--- Apply a weak boundary condition for the energy equation.
        Compute the residual due to the prescribed heat flux. ---*/

        if (pyCustom) {
          wallHeatFlux = geometry->GetCustomBoundaryHeatFlux(marker, iVertex) / config->GetHeatFluxRef();
        }
        linSysRes(iPoint, nDim + 1) -= wallHeatFlux * area;

        /*--- With streamwise periodic flow and heatflux walls an additional term is introduced in the boundary
         * formulation ---*/
        if (streamwisePeriodic && streamwisePeriodicTemperature) {
          const su2double cp = nodes->GetSpecificHeatCp(iPoint);
          const su2double thermalConductivity = nodes->GetThermalConductivity(iPoint);

          /*--- Scalar factor of the residual contribution ---*/
          const su2double norm2Translation = GeometryToolbox::SquaredNorm(nDim, config->GetPeriodicTranslation(0));
          const su2double scalarFactor = sPvals.streamwisePeriodicIntegratedHeatFlow * thermalConductivity /
                                         (sPvals.streamwisePeriodicMassFlow * cp * norm2Translation);

          /*--- Dot product ---*/
          const su2double dotProduct = GeometryToolbox::DotProduct(nDim, config->GetPeriodicTranslation(0), normal);

          linSysRes(iPoint, nDim + 1) += scalarFactor * dotProduct;
        }  // if streamwisePeriodic
        break;

      case HEAT_TRANSFER:
        twall = nodes->GetTemperature(iPoint);
        wallHeatFlux = transferCoefficient * (tinfinity - twall);

        /*--- Apply a weak boundary condition for the energy equation.
        Compute the residual due to the prescribed temperature and transfer coefficient.
        Note that for the Heat_Transfer wall, basically a heatflux wall that depends on the local Temperature is
        applied. ---*/
        linSysRes(iPoint, nDim + 1) -= wallHeatFlux * area;

        if (implicit) {
          const su2double cp = nodes->GetSpecificHeatCp(iPoint);
          jacobian.AddVal2Diag(iPoint, nDim + 1, transferCoefficient * area / cp);
        }
        break;

      case ISOTHERMAL:
        if (pyCustom) {
          twall = geometry->GetCustomBoundaryTemperature(marker, iVertex) / config->GetTemperatureRef();
        }
        const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

        /*--- Get coordinates of i & nearest normal and compute distance ---*/

        const auto coordI = geometry->nodes->GetCoord(iPoint);
        const auto coordJ = geometry->nodes->GetCoord(pointNormal);
        su2double unitNormal[MAXNDIM] = {0.0};
        for (auto iDim = 0u; iDim < nDim; ++iDim) unitNormal[iDim] = normal[iDim] / area;
        const su2double distIj = GeometryToolbox::NormalDistance(nDim, unitNormal, coordI, coordJ);

        /*--- Compute the normal gradient in temperature using twall ---*/

        const su2double dTdn = -(nodes->GetTemperature(pointNormal) - twall) / distIj;

        /*--- Get thermal conductivity ---*/
        const su2double thermalConductivity = nodes->GetThermalConductivity(iPoint);

        /*--- Apply a weak boundary condition for the energy equation.
        Compute the residual due to the prescribed heat flux. ---*/

        linSysRes(iPoint, nDim + 1) -= thermalConductivity * dTdn * area;

        /*--- Jacobian contribution for temperature equation. ---*/

        if (implicit) {
          const su2double cp = nodes->GetSpecificHeatCp(iPoint);
          jacobian.AddVal2Diag(iPoint, nDim + 1, thermalConductivity * area / (distIj * cp));
        }
        break;
    }  // switch
  }
  END_SU2_OMP_FOR
}

void CIncNSSolver::BCHeatFluxWall(CGeometry* geometry, CSolver**, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCWallGeneric(geometry, config, marker, HEAT_FLUX);
}

void CIncNSSolver::BCIsothermalWall(CGeometry* geometry, CSolver**, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCWallGeneric(geometry, config, marker, ISOTHERMAL);
}

void CIncNSSolver::BCHeatTransferWall(const CGeometry* geometry, const CConfig* config, const unsigned short marker) {
  SU2_ZONE_SCOPED

  BCWallGeneric(geometry, config, marker, HEAT_TRANSFER);
}

void CIncNSSolver::BCConjugateHeatInterface(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                            unsigned short marker) {
  SU2_ZONE_SCOPED

  const su2double temperatureRef = config->GetTemperatureRef();
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool energy = config->GetEnergyEquation();
  const su2double* scalars = nullptr;

  /*--- Identify the boundary ---*/

  const auto markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Retrieve the specified wall function treatment.---*/

  if (config->GetWallFunctionTreatment(markerTag) != WallFunctions::NONE) {
    SU2_MPI::Error("Wall function treatment not implemented yet.", CURRENT_FUNCTION);
  }

  /*--- Loop over boundary points ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Impose the value of the velocity as a strong boundary
     condition (Dirichlet). Fix the velocity and remove any
     contribution to the residual at this node. ---*/

    if (dynamicGrid) {
      nodes->SetVelocityOld(iPoint, geometry->nodes->GetGridVel(iPoint));
    } else {
      su2double zero[MAXNDIM] = {0.0};
      nodes->SetVelocityOld(iPoint, zero);
    }

    for (unsigned short iDim = 0; iDim < nDim; iDim++) linSysRes(iPoint, iDim + 1) = 0.0;
    nodes->SetVelResTruncErrorZero(iPoint);

    if (pressureBased) nodes->SetStrongBC(iPoint);

    /*--- Enforce the no-slip boundary condition in a strong way by
     modifying the velocity-rows of the Jacobian (1 on the diagonal). ---*/

    if (implicit) {
      for (unsigned short iVar = 1; iVar <= nDim; iVar++) jacobian.DeleteValsRowi(iPoint, iVar);
      if (energy) jacobian.DeleteValsRowi(iPoint, nDim + 1);
    }

    if (!energy) continue;

    su2double tconjugate = GetConjugateHeatVariable(marker, iVertex, 0) / temperatureRef;
    su2double twall = 0.0;

    if ((config->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_NEUMANN_HEATFLUX) ||
        (config->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {
      /*--- Compute closest normal neighbor ---*/

      const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      /*--- Get coordinates of i & nearest normal and compute distance ---*/

      const auto coordI = geometry->nodes->GetCoord(iPoint);
      const auto coordJ = geometry->nodes->GetCoord(pointNormal);
      su2double distIj = GeometryToolbox::Distance(nDim, coordJ, coordI);

      /*--- Compute wall temperature from both temperatures ---*/

      su2double thermalConductivity = nodes->GetThermalConductivity(iPoint);
      su2double there = nodes->GetTemperature(pointNormal);
      su2double hfFactorHere = thermalConductivity * config->GetViscosityRef() / distIj;
      su2double hfFactorConjugate = GetConjugateHeatVariable(marker, iVertex, 2);

      twall = (there * hfFactorHere + tconjugate * hfFactorConjugate) / (hfFactorHere + hfFactorConjugate);
    } else if ((config->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_NEUMANN_HEATFLUX) ||
               (config->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX)) {
      /*--- (Directly) Set wall temperature to conjugate temperature. ---*/

      twall = tconjugate;
    } else {
      SU2_MPI::Error("Unknown CHT coupling method.", CURRENT_FUNCTION);
    }

    /*--- Strong imposition of the temperature on the fluid zone. ---*/

    linSysRes(iPoint, nDim + 1) = 0.0;

    /*--- Retrieve scalars at wall node. ---*/
    if (config->GetKindSpeciesModel() != SpeciesModel::NONE && solverContainer[SPECIES_SOL] != nullptr) {
      scalars = solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(iPoint);
    }
    /*--- Retrieve fluid model. ---*/
    CFluidModel* fluidModelLocal = solverContainer[FLOW_SOL]->GetFluidModel();
    /*--- Set thermodynamic state given wall temperature and species composition. ---*/
    fluidModelLocal->SetTDStateT(twall, scalars);
    /*--- Set enthalpy obtained from fluid model. ---*/
    nodes->SetSolutionOld(iPoint, nDim + 1, fluidModelLocal->GetEnthalpy());
    nodes->SetEnergyResTruncErrorZero(iPoint);
  }
  END_SU2_OMP_FOR
}

void CIncNSSolver::SetTauWallWF(CGeometry* geometry, CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- The wall function implemented herein is based on Nichols and Nelson, AIAA J. v32 n6 2004. ---*/

  unsigned long notConvergedCounter = 0; /*--- Counts the number of wall cells that are not converged ---*/
  unsigned long smallYPlusCounter = 0;   /*--- Counts the number of wall cells where y+ < 5 ---*/

  const auto maxIter = config->GetwallModelMaxIter();
  const su2double relax = config->GetwallModelRelFac();

  /*--- Typical constants from boundary layer theory ---*/

  const su2double kappa = config->GetwallModelKappa();
  const su2double b = config->GetwallModelB();

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (!config->GetViscousWall(iMarker)) continue;

    /*--- Identify the boundary by string name ---*/

    const auto markerTag = config->GetMarkerAllTagBound(iMarker);

    /*--- Jump to another BC if it is not wall function ---*/

    if (config->GetWallFunctionTreatment(markerTag) != WallFunctions::STANDARD_FUNCTION) continue;

    /*--- Loop over all of the vertices on this boundary marker ---*/

    SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      const auto pointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

      /*--- On the finest mesh compute also on halo nodes to avoid communication of tau wall. ---*/
      if ((!geometry->nodes->GetDomain(iPoint)) && !(mgLevel == MESH_0)) continue;

      /*--- Get coordinates of the current vertex and nearest normal point ---*/

      const auto coord = geometry->nodes->GetCoord(iPoint);
      const auto coordNormal = geometry->nodes->GetCoord(pointNormal);

      /*--- Compute dual-grid area and boundary normal ---*/

      const auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();

      const su2double area = GeometryToolbox::Norm(nDim, normal);

      su2double unitNormal[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = -normal[iDim] / area;

      /*--- Get the velocity, pressure, and temperature at the nearest
       (normal) interior point. ---*/

      su2double vel[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++) vel[iDim] = nodes->GetVelocity(pointNormal, iDim);

      /*--- Compute the wall-parallel velocity at first point off the wall ---*/

      const su2double velNormal = GeometryToolbox::DotProduct(int(MAXNDIM), vel, unitNormal);

      su2double velTang[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++) velTang[iDim] = vel[iDim] - velNormal * unitNormal[iDim];

      const su2double velTangMod = GeometryToolbox::Norm(int(MAXNDIM), velTang);

      /*--- Compute normal distance of the interior point from the wall ---*/
      const su2double wallDistMod = GeometryToolbox::Distance(nDim, coord, coordNormal);

      su2double densityWall = nodes->GetDensity(iPoint);

      /*--- Compute the shear stress at the wall in the regular fashion
       *    by using the stress tensor on the surface ---*/

      su2double tau[MAXNDIM][MAXNDIM] = {{0.0}};
      const su2double lamViscWall = nodes->GetLaminarViscosity(iPoint);
      su2double valEddyViscWall = nodes->GetEddyViscosity(iPoint);

      CNumerics::ComputeStressTensor(nDim, tau, nodes->GetVelocityGradient(iPoint), lamViscWall);

      su2double tauTangent[MAXNDIM] = {0.0};
      GeometryToolbox::TangentProjection(nDim, tau, unitNormal, tauTangent);

      const su2double valWallShearStress = GeometryToolbox::Norm(int(MAXNDIM), tauTangent);

      /*--- Calculate the quantities from boundary layer theory and
       *    iteratively solve for a new wall shear stress. Use the current wall
       *    shear stress as a starting guess for the wall function. ---*/

      unsigned long counter = 0;
      su2double diff = 1.0;
      su2double valUTau = max(1.0e-6, sqrt(valWallShearStress / densityWall));
      /*--- Use minimum y+ as defined in the config, in case the routine below for computing y+ does not converge ---*/
      su2double valYPlus = 0.99 * config->GetwallModelMinYPlus();

      const su2double yPlusStart = densityWall * valUTau * wallDistMod / lamViscWall;

      /*--- Automatic switch off when y+ < "limit" according to Nichols & Nelson (2004) ---*/

      if (yPlusStart < config->GetwallModelMinYPlus()) {
        smallYPlusCounter++;
        continue;
      }

      /*--- Convergence criterium for the Newton solver, note that 1e-10 is too large ---*/
      const su2double tol = 1e-12;
      while (fabs(diff) > tol) {
        /*--- Friction velocity and u+ ---*/

        const su2double uPlus = velTangMod / valUTau;

        /*--- Y+ defined by White & Christoph ---*/

        const su2double kUp = kappa * uPlus;

        // incompressible adiabatic result
        const su2double yPlusWhite = exp(kUp) * exp(-kappa * b);

        /*--- Spalding's universal form for the BL velocity with the
         *    outer velocity form of White & Christoph above. ---*/
        valYPlus = uPlus + yPlusWhite - (exp(-kappa * b) * (1.0 + kUp + 0.5 * kUp * kUp + kUp * kUp * kUp / 6.0));

        /*--- incompressible formulation ---*/
        valEddyViscWall = lamViscWall * kappa * exp(-kappa * b) * (exp(kUp) - 1.0 - kUp - kUp * kUp / 2.0);

        valEddyViscWall = max(1.0e-6, valEddyViscWall);

        /* --- Define function for Newton method to zero --- */

        diff = (densityWall * valUTau * wallDistMod / lamViscWall) - valYPlus;

        /* --- Gradient of function defined above wrt valUTau --- */

        const su2double dypDup = 1.0 + kappa * exp(-kappa * b) * (exp(kUp) - 1.0 - kUp - 0.5 * kUp * kUp);
        const su2double dupDutau = -uPlus / valUTau;
        const su2double gradDiff = densityWall * wallDistMod / lamViscWall - dypDup * dupDutau;

        /* --- Newton Step --- */

        valUTau = valUTau - relax * (diff / gradDiff);

        counter++;
        if (counter > maxIter) {
          notConvergedCounter++;
          // use some safe values for convergence
          valYPlus = 30.0;
          valEddyViscWall = 1.0;
          valUTau = 1.0;
          break;
        }
      }

      /*--- Calculate an updated value for the wall shear stress
       *    using the y+ value, the definition of y+, and the definition of
       *    the friction velocity. ---*/
      yPlus[iMarker][iVertex] = valYPlus;
      eddyViscWall[iMarker][iVertex] = valEddyViscWall;
      uTau[iMarker][iVertex] = valUTau;

      const su2double tauWall = (1.0 / densityWall) * pow(valYPlus * lamViscWall / wallDistMod, 2.0);

      /*--- Store this value for the wall shear stress at the node.  ---*/
      nodes->SetTauWall(iPoint, tauWall);
    }
    END_SU2_OMP_FOR
  }

  if (config->GetCommLevel() == COMM_FULL) {
    static unsigned long globalCounter1, globalCounter2;

    OmpMasterAssignBarrier(globalCounter1, 0, globalCounter2, 0);

    AtomicAdd(notConvergedCounter, globalCounter1);
    AtomicAdd(smallYPlusCounter, globalCounter2);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      SU2_MPI::Allreduce(&globalCounter1, &notConvergedCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&globalCounter2, &smallYPlusCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

      const bool writeIter = (config->GetTimeIter() % config->GetVolumeOutputFrequency(0) == 0);
      if (rank == MASTER_NODE && writeIter) {
        if (notConvergedCounter)
          cout << "Warning: Computation of wall coefficients (y+) did not converge in " << notConvergedCounter
               << " points." << endl;

        if (smallYPlusCounter)
          cout << "y+ < " << config->GetwallModelMinYPlus() << " in " << smallYPlusCounter
               << " points. No problem, but you can increase your near-wall mesh size." << endl;
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}
