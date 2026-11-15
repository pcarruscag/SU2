/*!
 * \file CSpeciesSolver.cpp
 * \brief Main subroutines of CSpeciesSolver class
 * \author T. Kattmann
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

#include "../../include/solvers/CSpeciesSolver.hpp"

#include "../../../Common/include/option_structure.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/numerics/species/species_sources.hpp"
#include "../../include/numerics/species/species_edge_flux.hpp"

/*--- Explicit instantiation of the parent class of CSpeciesSolver. ---*/
template class CScalarSolver<CSpeciesVariable>;

CSpeciesSolver::CSpeciesSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, unsigned short iMesh)
    : CScalarSolver<CSpeciesVariable>(geometry, config, flowSolver, true, config->GetBoundedSpecies()) {
  SU2_ZONE_SCOPED

  /*--- Dimension of the problem. ---*/

  nVar = config->GetnSpecies();

  Initialize(geometry, config, iMesh, nVar);

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  nodes = new CSpeciesVariable(solutionInf, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Ghost states for boundary conditions, sized to the largest marker (see BoundaryFluxResidual). ---*/
  unsigned long maxMarkerVertices = 0;
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
    maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);
  ghostNodes = make_unique<CSpeciesVariable>(solutionInf, maxMarkerVertices, nDim, nVar, config);

  /*--- Initialize the mass diffusivity. Nondimensionalization done in the flow solver. ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    for (auto iVar = 0u; iVar <= nVar; iVar++) {
      const auto massDiffusivity = config->GetDiffusivityConstantND();
      nodes->SetDiffusivity(iPoint, massDiffusivity, iVar);
    }
  }
  END_SU2_OMP_FOR

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  slidingState.resize(nMarker);
  slidingStateNodes.resize(nMarker);

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == FLUID_INTERFACE) {
      slidingState[iMarker].resize(nVertex[iMarker], nPrimVar + 1) = nullptr;
      slidingStateNodes[iMarker].resize(nVertex[iMarker], 0);
    }
  }

  /*--- Store the initial cfl number for all grid points. ---*/

  const su2double cfl = config->GetCFL(mgLevel) * config->GetCFLRedCoeffSpecies();
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPoint; iPoint++) {
    nodes->SetLocalCFL(iPoint, cfl);
  }
  END_SU2_OMP_FOR
  minCFLLocal = cfl;
  maxCFLLocal = cfl;
  avgCFLLocal = cfl;

  /*--- Add the solver name. ---*/
  solverName = "SPECIES";
}

void CSpeciesSolver::Initialize(CGeometry* geometry, CConfig* config, unsigned short iMesh, unsigned short nVar) {
  SU2_ZONE_SCOPED
  /*--- Store if an implicit scheme is used, for use during periodic boundary conditions. ---*/
  SetImplicitPeriodic(config->GetKindTimeIntSchemeSpecies() == EULER_IMPLICIT);

  nPrimVar = nVar;

  if (nVar > MAXNVAR)
    SU2_MPI::Error(
        "The number of species equations exceeds MAX_TRANSPORTED_SPECIES. Increase it in\n"
        "Common/include/option_structure.hpp and recompile.",
        CURRENT_FUNCTION);

  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  AllocVectorOfMatrices(nVertex, nVar, customBoundaryScalar);

  if (iMesh == MESH_0 || config->GetMGCycle() == MgCycle::FULL) {
    /*--- Define some auxiliary vector related with the residual ---*/

    residualRMS.resize(nVar, 0.0);
    residualMax.resize(nVar, 0.0);
    pointMax.resize(nVar, 0);
    pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

    /*--- Initialize the BGS residuals in multizone problems. ---*/
    if (config->GetMultizoneProblem()) {
      residualBGS.resize(nVar, 0.0);
      residualMaxBGS.resize(nVar, 0.0);
      pointMaxBGS.resize(nVar, 0);
      pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
    }

    /*--- Initialization of the structure of the whole Jacobian ---*/

    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (species transport model)." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, reducerStrategy);
    linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
    linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
    system.SetxIsZero(true);

    if (reducerStrategy) {
      edgeFluxes.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
      edgeFluxesDiff.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
    }
  }

  /*--- Initialize lower and upper limits---*/

  if (config->GetSpeciesClipping()) {
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      lowerlimit[iVar] = config->GetSpeciesClippingMin(iVar);
      upperlimit[iVar] = config->GetSpeciesClippingMax(iVar);
    }
  } else {
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      lowerlimit[iVar] = -1.0e15;
      upperlimit[iVar] = 1.0e15;
    }
  }

  /*--- Scalar variable state at the far-field. ---*/

  for (auto iVar = 0u; iVar < nVar; iVar++) {
    solutionInf[iVar] = config->GetSpeciesInit()[iVar];
  }

  /*--- Set the column number for species in inlet-files.
   * e.g. Coords(nDim), Temp(1), VelMag(1), Normal(nDim), Turb(1 or 2), Species(arbitrary) ---*/
  inletPosition = nDim + 2 + nDim + config->GetnTurbVar();

  /*-- Allocation of inlet-values. Will be filled either by an inlet file,
   * or uniformly by a uniform boundary condition. ---*/

  inletSpeciesVars.resize(nMarker);
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    inletSpeciesVars[iMarker].resize(nVertex[iMarker], nVar);
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; ++iVertex) {
      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        inletSpeciesVars[iMarker](iVertex, iVar) = solutionInf[iVar];
      }
    }
  }

  wallSpeciesVars.resize(nMarker);
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    wallSpeciesVars[iMarker].resize(nVertex[iMarker], nVar);
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; ++iVertex) {
      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        wallSpeciesVars[iMarker](iVertex, iVar) = solutionInf[iVar];
      }
    }
  }
}

void CSpeciesSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED
  /*--- Restart the solution from file information ---*/

  string restartFilename = config->GetSolutionFileName();

  /*--- To make this routine safe to call in parallel most of it can only be executed by one thread. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

    if (config->GetReadBinaryRestart()) {
      restartFilename = config->GetFilename(restartFilename, ".dat", iter);
      ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
    } else {
      restartFilename = config->GetFilename(restartFilename, ".csv", iter);
      ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
    }

    /*--- Skip flow variables and turbulence variables. ---*/

    unsigned short skipVars = nDim + solver[MESH_0][FLOW_SOL]->GetnVar() + config->GetnTurbVar();

    /*--- Adjust the number of solution variables in the incompressible
     restart. We always carry a space in nVar for the energy equation in the
     mean flow solver, but we only write it to the restart if it is active.
     Therefore, we must reduce skipVars here if energy is inactive so that
     the turbulent variables are read correctly. ---*/

    const bool incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);
    const bool energy = config->GetEnergyEquation();
    const bool weaklyCoupledHeat = config->GetWeaklyCoupledHeat();

    /*--- for the flamelet model, the temperature is saved to file, but the energy equation is off ---*/

    if (incompressible && ((!energy) && (!weaklyCoupledHeat))) skipVars--;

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
      SU2_MPI::Error(string("The solution file ") + restartFilename + string(" doesn't match with the mesh file!\n") +
                         string("It could be empty lines at the end of the file."),
                     CURRENT_FUNCTION);
    }

  }  // end safe global access, pre and postprocessing are thread-safe.
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- MPI solution and compute the eddy viscosity ---*/

  solver[MESH_0][SPECIES_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][SPECIES_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  // Flow-Pre computes/sets mixture properties
  solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                          RUNTIME_FLOW_SYS, true);
  // Update eddy-visc which needs correct mixture density and mixture lam-visc. Note that after this, another Flow-Pre
  // at the start of the Iteration sets the updated eddy-visc into the Flow-Solvers Primitives.
  if (config->GetKindTurbModel() != TurbModel::NONE)
    solver[MESH_0][TURB_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);
  // For feature_multicomp this Scalar-Pre only computes the laminar contribution to mass diffusivity
  solver[MESH_0][SPECIES_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                             RUNTIME_SPECIES_SYS, false);

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][SPECIES_SOL]->GetNodes()->GetSolution(),
                         *geometry[iMesh], solver[iMesh][SPECIES_SOL]->GetNodes()->GetSolution());
    solver[iMesh][SPECIES_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][SPECIES_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

    solver[iMesh][FLOW_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER, RUNTIME_FLOW_SYS,
                                           true);

    if (config->GetKindTurbModel() != TurbModel::NONE)
      solver[iMesh][TURB_SOL]->Postprocessing(geometry[iMesh], solver[iMesh], config, iMesh);

    solver[iMesh][SPECIES_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER,
                                              RUNTIME_SPECIES_SYS, false);
  }

  /*--- Go back to single threaded execution. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Delete the class memory that is used to load the restart. ---*/

    restartVars = decltype(restartVars){};
    restartData = decltype(restartData){};
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CSpeciesSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                   bool output) {
  SU2_ZONE_SCOPED
  const bool combustion = config->GetCanteraCombustion();
  const bool ignition = SparkActive(config);
  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);)

  CFluidModel* fluidModel = solverContainer[FLOW_SOL]->GetFluidModel();
  fluidModel->SetMassDiffusivityModel(config);

  /*--- The flow solver evaluates the Cantera mass diffusivities together with the enthalpy diffusion
   *    (CIncNSSolver::ComputeEnthalpyDiffusionTerms) and stores them in its variables. ---*/
  const bool diffusivityFromFlow = (config->GetKindFluidModel() == FLUID_CANTERA) && config->GetEnergyEquation();
  const CVariable* flowNodes = solverContainer[FLOW_SOL]->GetNodes();

  /*--- Set the laminar mass Diffusivity and chemical source term for the species solver. ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPoint; iPoint++) {
    /*--- Chemical source terms are only used by the residual of the points owned by this rank. ---*/
    const bool chemistry = combustion && (iPoint < nPointDomain);
    if (diffusivityFromFlow) {
      for (auto iVar = 0u; iVar <= nVar; iVar++)
        nodes->SetDiffusivity(iPoint, flowNodes->GetDiffusivity(iPoint, iVar), iVar);
      if (!chemistry) continue;
    }

    su2double temperature = solverContainer[FLOW_SOL]->GetNodes()->GetTemperature(iPoint);
    if (ignition && InSpark(config, geometry->nodes->GetCoord(iPoint))) {
      /*--- Apply ignition temperature within spark radius. ---*/
      temperature = config->GetSparkTemperature();
    }
    const su2double* scalar = solverContainer[SPECIES_SOL]->GetNodes()->GetSolution(iPoint);
    fluidModel->SetTDStateT(temperature, scalar);

    if (chemistry) {
      fluidModel->ComputeChemicalSourceTerm();
      nodes->SetHeatRelease(iPoint, fluidModel->GetHeatRelease());
      for (auto iVar = 0u; iVar <= nVar; iVar++) {
        nodes->SetChemicalSourceTerm(iPoint, fluidModel->GetChemicalSourceTerm(iVar), iVar);
        nodes->SetChemicalSourceJacobian(iPoint, fluidModel->GetChemicalSourceJacobian(iVar), iVar);
      }
    }
    if (!diffusivityFromFlow) {
      /*--- Recompute viscosity, important  to get diffusivity correct across MPI ranks. ---*/
      nodes->SetLaminarViscosity(iPoint, fluidModel->GetLaminarViscosity());
      /*--- Set the laminar mass Diffusivity for the species solver. ---*/
      for (auto iVar = 0u; iVar <= nVar; iVar++)
        nodes->SetDiffusivity(iPoint, fluidModel->GetMassDiffusivity(iVar), iVar);
    }
  }  // iPoint
  END_SU2_OMP_FOR

  /*--- Clear Residual and Jacobian. Upwind second order reconstruction and gradients. ---*/
  CommonPreprocessing(geometry, config, output);
}

void CSpeciesSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics**, CConfig* config,
                                    unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- The diffusion coefficient does not depend on the species mass fractions, so there is no
   * accurate-Jacobian correction to apply. ---*/
  const auto opt = ScalarFluxOptions::Interior(*config, config->GetBoundedSpecies());

  DispatchScheme<CScalarFluxSpecies, DYNAMIC>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

void CSpeciesSolver::BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  const ScalarFluxOptions& opt, unsigned short valMarker) {
  DispatchScheme<CScalarFluxSpecies, DYNAMIC>(config, [&](auto tag) {
    BoundaryFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt, valMarker);
  });
}

void CSpeciesSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                             unsigned short marker) {
  SU2_ZONE_SCOPED

  const string markerTag = config->GetMarkerAllTagBound(marker);

  if (config->GetMarkerStrongBC(markerTag)) {
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
      const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

      if (geometry->nodes->GetDomain(iPoint)) {
        nodes->SetSolutionOld(iPoint, inletSpeciesVars[marker][iVertex]);

        linSysRes.SetBlockZero(iPoint);

        /*--- Includes 1 in the diagonal ---*/
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }
    }
    END_SU2_OMP_FOR
    return;
  }

  /*--- Weak BC: fill the ghost row from the inlet species state, then let the edge kernel
   * compute the purely convective flux. ---*/

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    for (auto iVar = 0u; iVar < nVar; iVar++)
      ghostNodes->SetSolution(iVertex, iVar, inletSpeciesVars[marker][iVertex][iVar]);

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- This site imposes a convective flux alone; a diffusive one has not been validated. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedSpecies()), marker);
}

void CSpeciesSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                      CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  BCWallGeneric(geometry, solverContainer, config, marker);
}

void CSpeciesSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  BCWallGeneric(geometry, solverContainer, config, marker);
}

void CSpeciesSolver::BCWallGeneric(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short marker) {
  SU2_ZONE_SCOPED
  const bool implicit = config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT;
  const bool pyCustom = config->GetMarkerAllPyCustom(marker);

  string markerTag = config->GetMarkerAllTagBound(marker);

  for (auto iVar = 0u; iVar < nVar; iVar++) {
    // Get wall species boundary condition type and value for this marker and species
    const su2double wallSpeciesValue = config->GetWallSpeciesVal(markerTag, iVar);
    const WallSpeciesType wallspeciestype = config->GetWallSpeciesType(markerTag, iVar);

    SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
      const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

      if (!geometry->nodes->GetDomain(iPoint)) continue;

      const auto normal = geometry->vertex[marker][iVertex]->GetNormal();

      su2double area = GeometryToolbox::Norm(nDim, normal);

      su2double wallSpecies = wallSpeciesValue;

      /*--- Get the scalar values from the python wrapper. ---*/
      if (pyCustom) {
        wallSpecies = customBoundaryScalar[marker](iVertex, iVar);
      }

      switch (wallspeciestype) {
        case WallSpeciesType::FLUX:
          // Flux Boundary condition
          linSysRes(iPoint, iVar) -= wallSpecies * area;
          break;
        case WallSpeciesType::VALUE:
          // Dirichlet Strong Boundary Condition
          nodes->SetSolution(iPoint, iVar, wallSpecies);
          nodes->SetSolutionOld(iPoint, iVar, wallSpecies);
          linSysRes(iPoint, iVar) = 0.0;
          if (implicit) {
            jacobian.DeleteValsRowi(iPoint, iVar);
          }
          break;
      }
    }
    END_SU2_OMP_FOR
  }
}

void CSpeciesSolver::SetInletAtVertex(const su2double* inlet, unsigned short iMarker, unsigned long iVertex) {
  SU2_ZONE_SCOPED

  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    inletSpeciesVars[iMarker][iVertex][iVar] = inlet[inletPosition + iVar];
}

su2double CSpeciesSolver::GetInletAtVertex(unsigned short iMarker, unsigned long iVertex, const CGeometry* geometry,
                                           su2double* inlet) const {
  SU2_ZONE_SCOPED
  for (unsigned short iVar = 0; iVar < nVar; iVar++)
    inlet[inletPosition + iVar] = inletSpeciesVars[iMarker][iVertex][iVar];

  /*--- Compute boundary face area for this vertex. ---*/

  su2double normal[MAXNDIM] = {0.0};
  geometry->vertex[iMarker][iVertex]->GetNormal(normal);
  return GeometryToolbox::Norm(nDim, normal);
}

void CSpeciesSolver::SetUniformInlet(const CConfig* config, unsigned short iMarker) {
  SU2_ZONE_SCOPED
  bool riemannInlet = false;

  const string markerTag = config->GetMarkerAllTagBound(iMarker);
  if (config->GetMarkerAllKindBC(iMarker) == RIEMANN_BOUNDARY) {
    switch (config->GetKindDataRiemann(markerTag)) {
      case TOTAL_CONDITIONS_PT:
      case STATIC_SUPERSONIC_INFLOW_PT:
      case STATIC_SUPERSONIC_INFLOW_PD:
      case DENSITY_VELOCITY:
        riemannInlet = true;
        break;
    }
  }
  /*--- Find BC string to the numeric-identifier. ---*/
  if (config->GetMarkerAllKindBC(iMarker) == INLET_FLOW || config->GetMarkerAllKindBC(iMarker) == SUPERSONIC_INLET ||
      riemannInlet) {
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        inletSpeciesVars[iMarker][iVertex][iVar] = config->GetInletSpeciesVal(markerTag)[iVar];
      }
    }
  }
}

void CSpeciesSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                              unsigned short marker) {
  SU2_ZONE_SCOPED

  const string markerTag = config->GetMarkerAllTagBound(marker);

  if (config->GetMarkerStrongBC(markerTag)) {
    /*--- Strong zero flux Neumann boundary condition at the outlet ---*/
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
      const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

      if (geometry->nodes->GetDomain(iPoint)) {
        const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

        nodes->SetSolutionOld(iPoint, nodes->GetSolution(pointNormal));

        linSysRes.SetBlockZero(iPoint);

        /*--- Includes 1 on the diagonal ---*/
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }
    }
    END_SU2_OMP_FOR
    return;
  }

  /*--- Weak BC: Neumann, the species variable is copied from the interior of the domain to the
   * ghost row before the edge kernel computes the purely convective flux. ---*/

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, nodes->GetSolution(iPoint, iVar));

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- This site imposes a convective flux alone; a diffusive one has not been validated. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedSpecies()), marker);
}

void CSpeciesSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                                unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, solutionInf[iVar]);

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedSpecies()), marker);
}

void CSpeciesSolver::BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                      CConfig* config) {
  SU2_ZONE_SCOPED

  if (solverContainer[FLOW_SOL] == nullptr) return;

  const auto optConv = ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedSpecies());
  const auto optVisc = ScalarFluxOptions::BoundaryDiffusive(*config, false);

  /*--- The diffusion coefficients read the interior point's own diffusivity on both sides of the
   * edge, so the ghost row takes it too. ---*/
  const auto fillGhostExtras = [&](unsigned long iVertex, unsigned long iPoint) {
    for (auto iVar = 0u; iVar < nVar; iVar++)
      ghostNodes->SetDiffusivity(iVertex, nodes->GetDiffusivity(iPoint, iVar), iVar);
  };

  DispatchScheme<CScalarFluxSpecies, DYNAMIC>(config, [&](auto tag) {
    FluidInterfaceFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, optConv, optVisc,
                                                             fillGhostExtras);
  });
}

void CSpeciesSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                    CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool axisymmetric = config->GetAxisymmetric();
  const bool combustion = config->GetCanteraCombustion();

  if (axisymmetric) {
    CNumerics* numerics = numericsContainer[SOURCE_FIRST_TERM + omp_get_thread_num() * MAX_TERMS];

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0u; iPoint < nPointDomain; iPoint++) {
      /*--- Set primitive variables w/o reconstruction ---*/

      numerics->SetPrimitive(solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint), nullptr);

      /*--- Set scalar variables w/o reconstruction ---*/

      numerics->SetScalarVar(nodes->GetSolution(iPoint), nullptr);

      numerics->SetDiffusionCoeff(nodes->GetDiffusivity(iPoint), nullptr);

      /*--- Set volume of the dual cell. ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Update scalar sources in the fluidmodel ---*/

      /*--- Axisymmetry source term for the scalar equation. ---*/
      /*--- Set y coordinate ---*/

      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), nullptr);

      /*--- Set gradients ---*/

      numerics->SetScalarVarGradient(nodes->GetGradient(iPoint), nullptr);

      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add Residual ---*/

      linSysRes.SubtractBlock(iPoint, valResidual);

      /*--- Implicit part ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
    }
    END_SU2_OMP_FOR
  }

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, numericsContainer, config, iMesh);
  }

  if (combustion) {
    CNumerics* numerics = numericsContainer[SOURCE_SECOND_TERM + omp_get_thread_num() * MAX_TERMS];

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0u; iPoint < nPointDomain; iPoint++) {
      /*--- Set Chemical Source Term  ---*/

      numerics->SetChemicalSourceTerm(nodes->GetChemicalSourceTerm(iPoint));
      numerics->SetChemicalSourceJacobian(nodes->GetChemicalSourceJacobian(iPoint));

      /*--- Set volume of the dual cell. ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Update scalar sources in the fluidmodel ---*/

      auto valResidual = numerics->ComputeResidual(config);

      /*--- Add Residual ---*/

      linSysRes.SubtractBlock(iPoint, valResidual);

      /*--- Implicit part ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
    }
    END_SU2_OMP_FOR
  }
}

void CSpeciesSolver::SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                                         unsigned long timeIter) {
  SU2_ZONE_SCOPED

  const bool restart = config->GetRestart() || config->GetRestartFlow();

  PushSolutionBackInTime(timeIter, restart, solverContainer, geometry, config);
}

void CSpeciesSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short) {
  /*--- The interior and the boundaries use the edge kernel of the solver, only the scheme is checked. ---*/
  switch (config->GetKindConvNumSchemeSpecies()) {
    case NONE:
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the species transport equations. Use SCALAR_UPWIND.",
                     CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the source terms. ---*/
  const bool incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);
  if (config->GetNEMOProblem() || config->GetKindRegime() == EnumRegime::NO_FLOW) {
    SU2_MPI::Error("Species transport only available for standard compressible and incompressible flow.",
                   CURRENT_FUNCTION);
  }

  numericsContainer.Set(SOURCE_FIRST_TERM, [&]() -> CNumerics* {
    if (config->GetAxisymmetric() != YES) return new CSourceNothing(nDim, nVar, config);
    if (incompressible)
      return new CSourceAxisymmetricSpecies<CIncEulerVariable::CIndices<unsigned short>>(nDim, nVar, config);
    return new CSourceAxisymmetricSpecies<CEulerVariable::CIndices<unsigned short>>(nDim, nVar, config);
  });
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() -> CNumerics* {
    if (config->GetCanteraCombustion()) return new CSourceCombustionSpecies(nDim, nVar, config);
    return new CSourceNothing(nDim, nVar, config);
  });
}
