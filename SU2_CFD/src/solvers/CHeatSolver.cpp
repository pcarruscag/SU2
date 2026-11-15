/*!
 * \file CHeatSolver.cpp
 * \brief Main subroutines for solving the heat equation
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

#include "../../include/solvers/CHeatSolver.hpp"
#include <cstddef>
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/numerics/heat_edge_flux.hpp"

/*--- Explicit instantiation of the parent class of CHeatSolver. ---*/
template class CScalarSolver<CHeatVariable>;

CHeatSolver::CHeatSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, unsigned short iMesh)
    : CScalarSolver<CHeatVariable>(geometry, config, config->GetFluidProblem() ? flowSolver : nullptr, false, false),
      flow(config->GetFluidProblem()) {
  SU2_ZONE_SCOPED

  /*--- Dimension of the problem --> temperature is the only conservative variable ---*/

  nVar = 1;
  nPrimVar = 1;
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  /*--- Define some structures for locating max residuals ---*/

  residualRMS.resize(nVar, 0.0);
  residualMax.resize(nVar, 0.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- Initialization of the structure of the whole Jacobian ---*/

  if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (heat equation) MG level: " << iMesh << "." << endl;
  jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, reducerStrategy);
  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
  if (reducerStrategy) {
    edgeFluxes.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
    edgeFluxesDiff.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
  }

  if (config->GetExtraOutput()) {
    if (nDim == 2) {
      nOutputVariables = 13;
    } else if (nDim == 3) {
      nOutputVariables = 19;
    }
    outputVariables.Initialize(nPoint, nPointDomain, nOutputVariables, 0.0);
    outputHeadingNames = new string[nOutputVariables];
  }

  heatFluxPerMarker.resize(nMarker, 0.0);
  averageTPerMarker.resize(nMarker, 0.0);
  surfaceAreas.resize(config->GetnMarkerHeatFlux(), 0.0);

  SetHeatfluxAreas(geometry, config);

  /*--- Set the reference values for temperature ---*/

  su2double temperatureFreeStream = config->GetTemperatureFreeStream();
  su2double temperatureRef = 0.0;

  if (config->GetRefIncNonDim() == DIMENSIONAL) {
    temperatureRef = 1.0;
  } else if (config->GetRefIncNonDim() == INITIAL_VALUES) {
    temperatureRef = temperatureFreeStream;
  } else if (config->GetRefIncNonDim() == REFERENCE_VALUES) {
    temperatureRef = config->GetIncTemperatureRef();
  }
  config->SetTemperatureRef(temperatureRef);
  config->SetTemperatureFreeStreamND(temperatureFreeStream / temperatureRef);
  solutionInf[0] = config->GetTemperatureFreeStreamND();

  /*--- Set the reference values for heat fluxes. If the heat solver runs stand-alone,
   *    thermal conductivity is read directly from config file ---*/

  if (!flow) {
    su2double rhoCp = config->GetMaterialDensity(0) * config->GetSpecificHeatCp();
    config->SetThermalDiffusivity(config->GetThermalConductivityConstant() / rhoCp);

    /*--- Fluxes are computed via thermal diffusivity (not conductivity), so we have to divide by rho*cp ---*/
    config->SetHeatFluxRef(rhoCp * temperatureRef);
  } else {
    config->SetHeatFluxRef(config->GetViscosityRef() * config->GetSpecificHeatCp());
  }

  config->SetDeltaUnstTimeND(config->GetDeltaUnstTime() / config->GetTimeRef());

  /*--- Store the value of the temperature and the heat flux density at the boundaries,
   used for communications with donor cells ---*/

  const unsigned short nConjVariables = 4;
  AllocVectorOfMatrices(nVertex, nConjVariables, conjugateVar, solutionInf[0]);

  /*--- Heat flux in all the markers ---*/

  AllocVectorOfVectors(nVertex, heatFlux);

  if (config->GetMultizoneProblem()) {
    /*--- Initialize the BGS residuals. ---*/
    residualBGS.resize(nVar, 1.0);
    residualMaxBGS.resize(nVar, 1.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  }

  /*--- Initialize the nodes vector. ---*/

  nodes = new CHeatVariable(solutionInf[0], nPoint, nDim, nVar, config);

  SetBaseClassPointerToNodes();

  /*--- Ghost states for boundary conditions, sized to the largest marker (see BoundaryFluxResidual).
   * Only the weakly-coupled fluid case reaches a boundary that reads them; solid conduction's
   * BC_Inlet/BC_Outlet/BC_Far_Field/BC_Fluid_Interface all return before touching ghostNodes. ---*/
  if (flow) {
    unsigned long maxMarkerVertices = 0;
    for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
      maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);
    ghostNodes = make_unique<CHeatVariable>(solutionInf[0], maxMarkerVertices, nDim, nVar, config);
  }

  /*--- Communicate and store volume and the number of neighbors for any dual CVs that lie on on periodic markers. ---*/
  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_VOLUME);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_VOLUME);
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_NEIGHBORS);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_NEIGHBORS);
  }
  /*--- Store if implicit scheme is used. This has implications on the Residual and Jacobian handling for periodic
   * boundaries  ---*/
  const bool eulerImplicit = (config->GetKindTimeIntSchemeHeat() == EULER_IMPLICIT);
  SetImplicitPeriodic(eulerImplicit);

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Store the initial cfl number for all grid points. ---*/

  const su2double cfl = config->GetCFL(mgLevel) * config->GetCFLRedCoeffTurb();
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    nodes->SetLocalCFL(iPoint, cfl);
  }
  END_SU2_OMP_FOR
  minCFLLocal = cfl;
  maxCFLLocal = cfl;
  avgCFLLocal = cfl;

  /*--- Add the solver name. ---*/

  solverName = "HEAT";
}

void CHeatSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED
  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);)
  CommonPreprocessing(geometry, config, output);

  /*--- Need to clear EdgeFluxes, EdgeFluxesDiff and Jacobian when only the viscous part is called for
   * solid heat transfer, for the weakly coupled energy equation the convection part does this by
   * setting instead of incrementing. ---*/
  if (!output && !flow) {
    if (reducerStrategy) {
      edgeFluxes.SetValZero();
      edgeFluxesDiff.SetValZero();
    }
    if (config->GetKindTimeIntScheme() == EULER_IMPLICIT) jacobian.SetValZero();

    SU2_OMP_BARRIER
  }
}

void CHeatSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED
  string restartFilename = config->GetSolutionFileName();

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Skip coordinates ---*/

    unsigned short skipVars = nDim;

    if (flow) {
      // P, vx, vy (,vz)
      skipVars += 1 + nDim;
    }
    if (config->GetStructuralProblem() && config->GetWeaklyCoupledHeat()) {
      skipVars += nDim;
      if (config->GetTimeDomain()) skipVars += 2 * nDim;
    }

    /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

    if (config->GetReadBinaryRestart()) {
      restartFilename = config->GetFilename(restartFilename, ".dat", iter);
      ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
    } else {
      restartFilename = config->GetFilename(restartFilename, ".csv", iter);
      ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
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

        const auto index = counter * restartVars[1] + skipVars;
        for (auto iVar = 0u; iVar < nVar; iVar++) nodes->SetSolution(iPointLocal, iVar, restartData[index + iVar]);

        /*--- Increment the overall counter for how many points have been loaded. ---*/
        counter++;
      }
    }

    /*--- Detect a wrong solution file ---*/

    if (counter != nPointDomain) {
      SU2_MPI::Error(string("The solution file ") + restartFilename + string(" does not match with the mesh file!\n") +
                         string("This can be caused by empty lines at the end of the file."),
                     CURRENT_FUNCTION);
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Communicate the loaded solution on the fine grid before we transfer
   it down to the coarse levels. We alo call the preprocessing routine
   on the fine level in order to have all necessary quantities updated,
   especially if this is a turbulent simulation (eddy viscosity). ---*/

  solver[MESH_0][HEAT_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][HEAT_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(MainSolver::HEAT_EQUATION, RUNTIME_HEAT_SYS);)
  solver[MESH_0][HEAT_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                          RUNTIME_HEAT_SYS, false);

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][HEAT_SOL]->GetNodes()->GetSolution(), *geometry[iMesh],
                         solver[iMesh][HEAT_SOL]->GetNodes()->GetSolution());
    solver[iMesh][HEAT_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][HEAT_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

    solver[iMesh][HEAT_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER, RUNTIME_HEAT_SYS,
                                           false);
  }

  /*--- Delete the class memory that is used to load the restart. ---*/

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    restartVars = decltype(restartVars){};
    restartData = decltype(restartData){};
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CHeatSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                 CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Only reached for the weakly coupled energy equation on a fluid zone: solid conduction has
   * no CONV_NUM_METHOD_HEAT scheme configured, so CIntegration::Space_Integration's switch never
   * calls this. Convection and diffusion are both handled together here in that case. ---*/
  const auto opt = ScalarFluxOptions::Interior(*config, false);

  DispatchScheme<CScalarFluxHeat, 1>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

void CHeatSolver::BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                               const ScalarFluxOptions& opt, unsigned short valMarker) {
  DispatchScheme<CScalarFluxHeat, 1>(config, [&](auto tag) {
    BoundaryFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt, valMarker);
  });
}

void CHeatSolver::ViscousResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics**, CConfig* config,
                                  unsigned short iMesh, unsigned short) {
  SU2_ZONE_SCOPED
  /*--- Called unconditionally by CIntegration::Space_Integration, unlike Upwind_Residual. For a
   * fluid zone the diffusion term was already computed together with convection above. ---*/
  if (flow) return;

  auto opt = ScalarFluxOptions::Interior(*config, false);
  opt.convective = false;

  DispatchScheme<CScalarFluxHeat, 1>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

void CHeatSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                 CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Regular source terms go here. ---*/
  /*--- ... ---*/

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, numericsContainer, config, iMesh);
  }
}

void CHeatSolver::SetHeatfluxAreas(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    string heatFluxTag, markerTag;

    su2double *localSurfaceAreas, localHeatFluxAreasMonitor, area, *normal;
    localSurfaceAreas = new su2double[config->GetnMarkerHeatFlux()];

    for (auto iMarkerHeatFlux = 0u; iMarkerHeatFlux < config->GetnMarkerHeatFlux(); iMarkerHeatFlux++) {
      localSurfaceAreas[iMarkerHeatFlux] = 0.0;
    }
    localHeatFluxAreasMonitor = 0.0;

    for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
      const auto monitoring = config->GetMarkerAllMonitoring(iMarker);

      for (auto iMarkerHeatFlux = 0u; iMarkerHeatFlux < config->GetnMarkerHeatFlux(); iMarkerHeatFlux++) {
        heatFluxTag = config->GetMarkerHeatFluxTagBound(iMarkerHeatFlux);
        markerTag = config->GetMarkerAllTagBound(iMarker);

        if (markerTag == heatFluxTag) {
          localSurfaceAreas[iMarkerHeatFlux] = 0.0;

          for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
            const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

            if (!geometry->nodes->GetDomain(iPoint)) continue;

            normal = geometry->vertex[iMarker][iVertex]->GetNormal();
            area = GeometryToolbox::Norm(nDim, normal);

            localSurfaceAreas[iMarkerHeatFlux] += area;

            if (monitoring == YES) localHeatFluxAreasMonitor += area;
          }
        }
      }
    }

    SU2_MPI::Allreduce(localSurfaceAreas, surfaceAreas.data(), surfaceAreas.size(), MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&localHeatFluxAreasMonitor, &totalHeatFluxAreasMonitor, 1, MPI_DOUBLE, MPI_SUM,
                       SU2_MPI::GetComm());

    totalHeatFluxAreas = 0.0;
    for (auto iMarkerHeatFlux = 0u; iMarkerHeatFlux < config->GetnMarkerHeatFlux(); iMarkerHeatFlux++) {
      totalHeatFluxAreas += surfaceAreas[iMarkerHeatFlux];
    }

    delete[] localSurfaceAreas;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CHeatSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                   CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  const auto markerTag = config->GetMarkerAllTagBound(marker);
  su2double twall = config->GetIsothermalTemperature(markerTag) / config->GetTemperatureRef();
  const bool isPyCustom = config->GetMarkerAllPyCustom(marker);

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    if (isPyCustom) {
      twall = geometry->GetCustomBoundaryTemperature(marker, iVertex) / config->GetTemperatureRef();
    }
    IsothermalBoundaryCondition(geometry, solverContainer[FLOW_SOL], config, marker, iVertex, twall);
  }
  END_SU2_OMP_FOR
}

void CHeatSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                 CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  const auto markerTag = config->GetMarkerAllTagBound(marker);
  const bool isPyCustom = config->GetMarkerAllPyCustom(marker);

  su2double wallHeatFlux = config->GetWallHeatFlux(markerTag) / config->GetHeatFluxRef();
  if (config->GetIntegratedHeatFlux()) {
    wallHeatFlux /= geometry->GetSurfaceArea(config, marker);
  }

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    if (isPyCustom) {
      wallHeatFlux = geometry->GetCustomBoundaryHeatFlux(marker, iVertex) / config->GetHeatFluxRef();
    }
    /*--- Viscous contribution to the residual at the wall. ---*/
    const auto* normal = geometry->vertex[marker][iVertex]->GetNormal();
    const su2double area = GeometryToolbox::Norm(nDim, normal);
    const su2double flux = wallHeatFlux * area;
    linSysRes(iPoint, 0) -= flux;
  }
  END_SU2_OMP_FOR
}

void CHeatSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                          CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  if (!flow) return;

  const bool viscous = config->GetViscous();
  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto* vInlet = flowSolver->GetCharacPrimVar(marker, iVertex);
    const su2double tempJ = vInlet[primIdx.Temperature()];

    ghostNodes->SetSolution(iVertex, 0, tempJ);
    SetGhostPrimitives(iVertex, vInlet);
    SetGhostGeometry(geometry, marker, iVertex);

    /*--- Viscous contribution ---*/

    if (viscous) {
      IsothermalBoundaryCondition(geometry, flowSolver, config, marker, iVertex, tempJ);
    }
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryConvective(*config, false), marker);
}

void CHeatSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                           CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  if (!flow) return;

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    ghostNodes->SetSolution(iVertex, 0, nodes->GetTemperature(pointNormal));
    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));
    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryConvective(*config, false), marker);
}

void CHeatSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                             CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  if (!flow) return;

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    ghostNodes->SetSolution(iVertex, 0, solutionInf[0]);
    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));
    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryConvective(*config, false), marker);
}

void CHeatSolver::BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                   CConfig* config) {
  SU2_ZONE_SCOPED

  if (solverContainer[FLOW_SOL] == nullptr) return;

  const auto optConv = ScalarFluxOptions::BoundaryConvective(*config, false);
  const auto optVisc = ScalarFluxOptions::BoundaryDiffusive(*config, true);

  /*--- The diffusion coefficients read the ghost row's own thermal conductivity, specific heat
   * and eddy viscosity, already part of what SetGhostPrimitives copies from the donor state. ---*/
  const auto fillGhostExtras = [](unsigned long, unsigned long) {};

  DispatchScheme<CScalarFluxHeat, 1>(config, [&](auto tag) {
    FluidInterfaceFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, optConv, optVisc,
                                                             fillGhostExtras);
  });
}

void CHeatSolver::BCConjugateHeatInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                           CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const su2double temperatureRef = config->GetTemperatureRef();
  const su2double rhoCpSolid = config->GetMaterialDensity(0) * config->GetSpecificHeatCp();

  if (flow) {
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
      const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

      if (geometry->nodes->GetDomain(iPoint)) {
        const su2double tConjugate = GetConjugateHeatVariable(marker, iVertex, 0) / temperatureRef;

        nodes->SetSolutionOld(iPoint, &tConjugate);
        linSysRes(iPoint, 0) = 0.0;
        nodes->SetResTruncErrorZero(iPoint);

        if (implicit) jacobian.DeleteValsRowi(iPoint, 0);
      }
    }
    END_SU2_OMP_FOR
  } else {
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
      const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

      if (geometry->nodes->GetDomain(iPoint)) {
        su2double const* normal = geometry->vertex[marker][iVertex]->GetNormal();
        const su2double area = GeometryToolbox::Norm(nDim, normal);

        const su2double thermalDiffusivity = GetConjugateHeatVariable(marker, iVertex, 2) / rhoCpSolid;
        su2double valHeatFlux = 0;

        if ((config->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
            (config->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {
          const su2double tinterface = nodes->GetTemperature(iPoint);
          const su2double tnormalConjugate = GetConjugateHeatVariable(marker, iVertex, 3) / temperatureRef;

          const su2double heatFluxDensity = thermalDiffusivity * (tinterface - tnormalConjugate);
          valHeatFlux = heatFluxDensity * area;

          if (implicit) {
            su2double valJacobianI[1][1] = {{-thermalDiffusivity * area}};
            jacobian.SubtractBlock2Diag(iPoint, valJacobianI);
          }
        } else {
          const su2double heatFluxDensity = GetConjugateHeatVariable(marker, iVertex, 1) / config->GetHeatFluxRef();
          valHeatFlux = heatFluxDensity * area;
        }

        linSysRes(iPoint, 0) += valHeatFlux;
      }
    }
    END_SU2_OMP_FOR
  }
}

void CHeatSolver::HeatFluxes(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iPointNormal;
  unsigned short boundary, monitoring;
  su2double *coord, *coordNormal, *normal, area, dist, twall, dTdn;
  string markerTag, heatFluxTag;

  const su2double thermalDiffusivity =
      flow ? config->GetThermalConductivityFreeStreamND() / config->GetSpecificHeatCpFreeStreamND()
           : config->GetThermalDiffusivity();

  allBoundHeatFlux = 0.0;
  allBoundAverageT = 0.0;

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    averageTPerMarker[iMarker] = 0.0;
    heatFluxPerMarker[iMarker] = 0.0;

    boundary = config->GetMarkerAllKindBC(iMarker);
    markerTag = config->GetMarkerAllTagBound(iMarker);
    monitoring = config->GetMarkerAllMonitoring(iMarker);

    if (boundary == ISOTHERMAL) {
      twall = config->GetIsothermalTemperature(markerTag) / config->GetTemperatureRef();

      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          iPointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

          coord = geometry->nodes->GetCoord(iPoint);
          coordNormal = geometry->nodes->GetCoord(iPointNormal);

          normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          area = GeometryToolbox::Norm(nDim, normal);

          dist = 0.0;
          for (auto iDim = 0u; iDim < nDim; iDim++)
            dist += (coordNormal[iDim] - coord[iDim]) * (coordNormal[iDim] - coord[iDim]);
          dist = sqrt(dist);

          dTdn = (twall - nodes->GetTemperature(iPointNormal)) / dist;

          heatFlux[iMarker][iVertex] = thermalDiffusivity * dTdn * config->GetHeatFluxRef();

          heatFluxPerMarker[iMarker] += heatFlux[iMarker][iVertex] * area;
        }
      }
    } else if (boundary == CHT_WALL_INTERFACE || boundary == HEAT_FLUX) {
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          iPointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

          twall = nodes->GetTemperature(iPoint);

          coord = geometry->nodes->GetCoord(iPoint);
          coordNormal = geometry->nodes->GetCoord(iPointNormal);

          normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          area = GeometryToolbox::Norm(nDim, normal);

          dist = 0.0;
          for (auto iDim = 0u; iDim < nDim; iDim++)
            dist += (coordNormal[iDim] - coord[iDim]) * (coordNormal[iDim] - coord[iDim]);
          dist = sqrt(dist);

          dTdn = (twall - nodes->GetTemperature(iPointNormal)) / dist;

          heatFlux[iMarker][iVertex] = thermalDiffusivity * dTdn * config->GetHeatFluxRef();

          heatFluxPerMarker[iMarker] += heatFlux[iMarker][iVertex] * area;

          /*--- We do only aim to compute averaged temperatures on the (interesting) heat flux walls ---*/

          if (boundary == HEAT_FLUX) {
            averageTPerMarker[iMarker] += twall * config->GetTemperatureRef() * area;
          }
        }
      }
    }

    if (monitoring == YES) {
      allBoundHeatFlux += heatFluxPerMarker[iMarker];
      allBoundAverageT += averageTPerMarker[iMarker];
    }
  }

  su2double sendBoundHeatFlux = allBoundHeatFlux;
  su2double sendBoundAverageT = allBoundAverageT;
  SU2_MPI::Allreduce(&sendBoundHeatFlux, &allBoundHeatFlux, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&sendBoundAverageT, &allBoundAverageT, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  if (totalHeatFluxAreasMonitor != 0.0) {
    totalAverageT = allBoundAverageT / totalHeatFluxAreasMonitor;
  } else {
    totalAverageT = 0.0;
  }

  totalHeatFlux = allBoundHeatFlux;
}

void CHeatSolver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                              unsigned long iteration) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool timeStepping = (config->GetTimeMarching() == TimeMarching::TIME_STEPPING);
  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const su2double kV = 0.25;

  const su2double prandtlTurb = config->GetPrandtlTurb();
  const su2double constantThermalDiffusivity = config->GetThermalDiffusivity();

  const CVariable* flowNodes = solverContainer[FLOW_SOL] ? solverContainer[FLOW_SOL]->GetNodes() : nullptr;

  /*--- Init thread-shared variables to compute min/max values.
   *    Critical sections are used for this instead of reduction
   *    clauses for compatibility with OpenMP 2.0 (Windows...). ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    minDeltaTime = 1e30;
    maxDeltaTime = 0.0;
    globalDeltaUnstTimeND = 1e30;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Loop domain points. ---*/

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint) {
    /*--- Set maximum eigenvalues to zero. ---*/

    nodes->SetMaxLambdaVisc(iPoint, 0.0);

    /*--- Loop over the neighbors of point i. ---*/

    for (unsigned short iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); ++iNeigh) {
      const auto jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
      const auto iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
      const auto* normal = geometry->edges->GetNormal(iEdge);
      const su2double area2 = GeometryToolbox::SquaredNorm(nDim, normal);

      if (flow) {
        const su2double thermalConductivity =
            0.5 * (flowNodes->GetThermalConductivity(iPoint) + flowNodes->GetThermalConductivity(jPoint));
        const su2double heatCapacityCp =
            0.5 * (flowNodes->GetSpecificHeatCp(iPoint) + flowNodes->GetSpecificHeatCp(jPoint));
        const su2double eddyViscosity =
            0.5 * (flowNodes->GetEddyViscosity(iPoint) + flowNodes->GetEddyViscosity(jPoint));

        const su2double thermalDiffusivity = thermalConductivity / heatCapacityCp + eddyViscosity / prandtlTurb;
        nodes->AddMaxLambdaVisc(iPoint, thermalDiffusivity * area2);
      } else {
        nodes->AddMaxLambdaVisc(iPoint, constantThermalDiffusivity * area2);
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Loop boundary edges ---*/

  for (unsigned short iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
        (config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) &&
        (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)) {
      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
        /*--- Point identification, Normal vector and area ---*/

        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (!geometry->nodes->GetDomain(iPoint)) continue;

        const auto* normal = geometry->vertex[iMarker][iVertex]->GetNormal();
        const su2double area2 = GeometryToolbox::SquaredNorm(nDim, normal);

        if (flow) {
          const su2double thermalDiffusivity =
              flowNodes->GetThermalConductivity(iPoint) / flowNodes->GetSpecificHeatCp(iPoint) +
              flowNodes->GetEddyViscosity(iPoint) / prandtlTurb;
          nodes->AddMaxLambdaVisc(iPoint, thermalDiffusivity * area2);
        } else {
          nodes->AddMaxLambdaVisc(iPoint, constantThermalDiffusivity * area2);
        }
      }
      END_SU2_OMP_FOR
    }
  }

  /*--- Each element uses their own speed, steady state simulation. ---*/
  {
    /*--- Thread-local variables for min/max reduction. ---*/
    su2double minDt = 1e30, maxDt = 0.0;

    SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      su2double localDeltaTime = 0.0;

      const su2double vol = geometry->nodes->GetVolume(iPoint);
      if (vol != 0.0) {
        localDeltaTime = nodes->GetLocalCFL(iPoint) * kV * pow(vol, 2) / nodes->GetMaxLambdaVisc(iPoint);
        if (flow) {
          switch (config->GetKindTimeStepHeat()) {
            case BYFLOW:
            case CONVECTIVE:
              localDeltaTime = flowNodes->GetDeltaTime(iPoint);
              break;
            case MINIMUM:
              localDeltaTime = min(localDeltaTime, flowNodes->GetDeltaTime(iPoint));
              break;
            case VISCOUS:
              break;
            default:
              break;
          }
        }
        minDt = min(minDt, localDeltaTime);
        maxDt = max(maxDt, localDeltaTime);
      }
      nodes->SetDeltaTime(iPoint, localDeltaTime);
    }
    END_SU2_OMP_FOR
    /*--- Min/max over threads. ---*/
    AtomicMin(minDt, minDeltaTime);
    AtomicMax(maxDt, maxDeltaTime);
  }

  /*--- Compute the min/max dt (in parallel, now over mpi ranks). ---*/

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    if (config->GetCommLevel() == COMM_FULL) {
      su2double rbufTime;
      SU2_MPI::Allreduce(&minDeltaTime, &rbufTime, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
      minDeltaTime = rbufTime;

      SU2_MPI::Allreduce(&maxDeltaTime, &rbufTime, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
      maxDeltaTime = rbufTime;
    }
    globalDeltaTime = minDeltaTime;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- For exact time solution use the minimum delta time of the whole mesh. ---*/
  if (timeStepping) {
    /*--- If the unsteady CFL is set to zero, it uses the defined unsteady time step,
     *    otherwise it computes the time step based on the unsteady CFL. ---*/

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      if (config->GetUnstCFL() == 0.0) {
        globalDeltaTime = config->GetDeltaUnstTime();
      } else {
        globalDeltaTime = minDeltaTime;
      }
      maxDeltaTime = globalDeltaTime;

      config->SetDeltaUnstTimeND(globalDeltaTime);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    /*--- Sets the regular CFL equal to the unsteady CFL. ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      nodes->SetLocalCFL(iPoint, config->GetUnstCFL());
      nodes->SetDeltaTime(iPoint, globalDeltaTime);
    }
    END_SU2_OMP_FOR
  }

  /*--- Recompute the unsteady time step for the dual time strategy if the unsteady CFL is diferent from 0.
   * This is only done once because in dual time the time step cannot be variable. ---*/

  if (dualTime && (iteration == config->GetRestartIter()) && (config->GetUnstCFL() != 0.0) && (iMesh == MESH_0)) {
    /*--- Thread-local variable for reduction. ---*/
    su2double glbDtND = 1e30;

    SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      glbDtND = min(glbDtND, config->GetUnstCFL() * globalDeltaTime / nodes->GetLocalCFL(iPoint));
    }
    END_SU2_OMP_FOR
    AtomicMin(glbDtND, globalDeltaUnstTimeND);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      SU2_MPI::Allreduce(&globalDeltaUnstTimeND, &glbDtND, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
      globalDeltaUnstTimeND = glbDtND;

      config->SetDeltaUnstTimeND(globalDeltaUnstTimeND);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- The pseudo local time (explicit integration) cannot be greater than the physical time ---*/

  if (dualTime && !implicit) {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      su2double dt = min((2.0 / 3.0) * config->GetDeltaUnstTimeND(), nodes->GetDeltaTime(iPoint));
      nodes->SetDeltaTime(iPoint, dt);
    }
    END_SU2_OMP_FOR
  }
}

void CHeatSolver::SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                                      unsigned long timeIter) {
  SU2_ZONE_SCOPED

  const bool restart = (config->GetRestart() || config->GetRestartFlow());
  const bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                         (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));

  /*--- If restart solution, then interpolate the flow solution to
   all the multigrid levels, this is important with the dual time strategy ---*/

  if (restart && (timeIter == 0)) {
    for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
      MultigridRestriction(*geometry[iMesh - 1], solverContainer[iMesh - 1][HEAT_SOL]->GetNodes()->GetSolution(),
                           *geometry[iMesh], solverContainer[iMesh][HEAT_SOL]->GetNodes()->GetSolution());
      solverContainer[iMesh][HEAT_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
      solverContainer[iMesh][HEAT_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    }
  }

  /*--- The value of the solution for the first iteration of the dual time ---*/

  if (dualTime && (timeIter == 0 || (restart && (long)timeIter == (long)config->GetRestartIter()))) {
    /*--- Push back the initial condition to previous solution containers
     for a 1st-order restart or when simply intitializing to freestream. ---*/

    for (auto iMesh = 0u; iMesh <= config->GetnMGLevels(); iMesh++) {
      solverContainer[iMesh][HEAT_SOL]->GetNodes()->SetSolutionTimeN();
      solverContainer[iMesh][HEAT_SOL]->GetNodes()->SetSolutionTimeN1();
    }

    if ((restart && (long)timeIter == (long)config->GetRestartIter()) &&
        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)) {
      /*--- Load an additional restart file for a 2nd-order restart ---*/

      solverContainer[MESH_0][HEAT_SOL]->LoadRestart(geometry, solverContainer, config,
                                                     SU2_TYPE::Int(config->GetRestartIter() - 1), true);

      /*--- Push back this new solution to time level N. ---*/

      for (auto iMesh = 0u; iMesh <= config->GetnMGLevels(); iMesh++) {
        solverContainer[iMesh][HEAT_SOL]->GetNodes()->SetSolutionTimeN();
      }
    }
  }
}

void CHeatSolver::SetResidualDualTime(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                      unsigned short iRKStep, unsigned short iMesh, unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED
  if (flow) {
    CScalarSolver<CHeatVariable>::SetResidualDualTime(geometry, solverContainer, config, iRKStep, iMesh,
                                                      runTimeEqSystem);
    return;
  }
  const bool firstOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST);
  const bool secondOrder = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Store the physical time step ---*/

  const su2double timeStep = config->GetDeltaUnstTimeND();

  /*--- Compute the dual time-stepping source term ---*/
  /*--- Loop over all nodes (excluding halos) ---*/

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    /*--- Retrieve the solution at time levels n-1, n, and n+1. Note that
      we are currently iterating on U^n+1 and that U^n & U^n-1 are fixed,
      previous solutions that are stored in memory. ---*/

    const auto* uTimeNM1 = nodes->GetSolutionTimeN1(iPoint);
    const auto* uTimeN = nodes->GetSolutionTimeN(iPoint);
    const auto* uTimeNP1 = nodes->GetSolution(iPoint);

    /*--- CV volume at time n+1. As we are on a static mesh, the volume
      of the CV will remained fixed for all time steps. ---*/

    const su2double volumeNP1 = geometry->nodes->GetVolume(iPoint);

    /*--- Compute the dual time-stepping source term based on the chosen
      time discretization scheme (1st- or 2nd-order).---*/

    for (auto iVar = 0u; iVar < nVar; iVar++) {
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

void CHeatSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short) {
  /*--- The interior and the boundaries use the CScalarFlux_Heat edge kernel, only the scheme is checked. ---*/
  if (config->GetKindConvNumSchemeHeat() != SPACE_UPWIND) {
    SU2_MPI::Error("Invalid convective scheme for the heat transfer equations.", CURRENT_FUNCTION);
  }
}
