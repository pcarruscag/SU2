/*!
 * \file CSpeciesFlameletSolver.cpp
 * \brief Main subroutines of CSpeciesFlameletSolver class
 * \author D. Mayer, T. Economon, N. Beishuizen, E. Bunschoten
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

#include "../../include/solvers/CSpeciesFlameletSolver.hpp"

#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/fluid/CFluidFlamelet.hpp"
#include "../../include/solvers/CSpeciesSolver.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/variables/CFlowVariable.hpp"
#include "../../include/variables/CSpeciesFlameletVariable.hpp"
#include "../../include/numerics/species/flamelet_edge_flux.hpp"

CSpeciesFlameletSolver::CSpeciesFlameletSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver,
                                               unsigned short iMesh)
    : CSpeciesSolver(geometry, config, flowSolver, true) {
  SU2_ZONE_SCOPED

  /*--- Retrieve options from config. ---*/
  flameletConfigOptions = config->GetFlameletParsedOptions();
  globalFlameThickness = defaultFlameThickness;
  calcFlameThickness = flameletConfigOptions.thickenedflameCorrection;

  /*--- Dimension of the problem. ---*/
  nVar = flameletConfigOptions.nScalars;
  includeMixtureFraction = (flameletConfigOptions.nControlVars == 3);

  Initialize(geometry, config, iMesh, nVar);

  /*--- Initialize the solution to the far-field state everywhere. The constructor of CSpeciesSolver
   already allocated species variables, these are replaced by the flamelet ones. ---*/

  delete nodes;
  nodes = new CSpeciesFlameletVariable(solutionInf, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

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
  solverName = "FLAMELET";

  if (calcFlameThickness && rank == MASTER_NODE) {
    cout << "Applying thickened flame source and diffusion correction." << endl;
  }
}

void CSpeciesFlameletSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                           unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                           bool output) {
  SU2_ZONE_SCOPED
  unsigned long nNotInDomainGlobal = 0;
  vector<su2double> scalarsVector(nVar);

  const bool ignition = SparkActive(config);
  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem); nNotInDomainLocal = 0;)

  /* Update global flame thickness value. */
  if (calcFlameThickness) {
    /*--- Every thread takes part in this, it reduces over the points of the rank and over ranks,
     * and so returns the same value on all of them. ---*/
    const su2double calcThickness = GetOverallFlameThickness(geometry, solverContainer);
    const su2double testThickness = min(defaultFlameThickness, calcThickness);

    /*--- Only one thread relaxes the stored value: the others would race on it, and would each
     * apply the relaxation below again, so the result would depend on the size of the team. ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      if (testThickness < globalFlameThickness) {
        globalFlameThickness = testThickness;
      } else {
        globalFlameThickness = 0.95 * globalFlameThickness + 0.05 * testThickness;
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /* Flame thickness correction factors */
  su2double f{1.0}, fSource{1.0};

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPoint; iPoint++) {
    CFluidModel* fluidModelLocal = solverContainer[FLOW_SOL]->GetFluidModel();
    su2double* scalars = nodes->GetSolution(iPoint);

    /*--- Calculate correction factor for flame propagation on coarse grids. ---*/
    if (calcFlameThickness) {
      f = ThickenedFlameCorrection(geometry, iPoint);
      fSource = 1.0 / f;
    }

    for (auto iVar = 0u; iVar < nVar; iVar++) scalarsVector[iVar] = scalars[iVar];

    /*--- Only apply thickened flame correction factor to sources for steady problems. ---*/
    unsigned long misses = SetScalarSources(config, fluidModelLocal, iPoint, scalarsVector, fSource);

    if (ignition) {
      /*--- Apply source terms within spark radius. ---*/
      su2double tLocal = flowNodes->GetTemperature(iPoint);
      if (InSpark(config, geometry->nodes->GetCoord(iPoint)) && tLocal < flameletConfigOptions.flameTIgnition) {
        /*--- Add spark reaction rates to the sources that were just set by SetScalarSources ---*/
        const su2double* currentSources = nodes->GetScalarSources(iPoint);
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          nodes->SetScalarSource(iPoint, iVar,
                                 currentSources[iVar] + fSource * flameletConfigOptions.sparkReactionRates[iVar]);
        }
      }
    }

    nodes->SetTableMisses(iPoint, misses);
    SU2_OMP_ATOMIC
    nNotInDomainLocal += misses;
    /*--- Obtain passive look-up scalars. ---*/
    SetScalarLookUps(fluidModelLocal, iPoint, scalarsVector);

    /*--- Set mass diffusivity based on thermodynamic state. ---*/
    auto t = flowNodes->GetTemperature(iPoint);
    fluidModelLocal->SetTDStateT(t, scalars);
    /*--- set the diffusivity in the fluid model to the diffusivity obtained from the lookup table, multiplied by flame
     * thickness correction factor ---*/
    for (auto iScalar = 0u; iScalar < nVar; ++iScalar) {
      nodes->SetDiffusivity(iPoint, f * (fluidModelLocal->GetMassDiffusivity(iScalar)), iScalar);
    }

    /*--- Obtain preferential diffusion scalar values. ---*/
    if (flameletConfigOptions.preferentialDiffusion)
      SetPreferentialDiffusionScalars(fluidModelLocal, iPoint, scalarsVector);

    if (!output) linSysRes.SetBlockZero(iPoint);
  }
  END_SU2_OMP_FOR
  /* --- Sum up some global counters over processes. --- */
  SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Reduce(&nNotInDomainLocal, &nNotInDomainGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM,
                                             MASTER_NODE, SU2_MPI::GetComm());
                             if ((rank == MASTER_NODE) && (nNotInDomainGlobal > 0)) cout
                             << "Number of points outside manifold domain: " << nNotInDomainGlobal << endl;)

  /*--- Compute preferential diffusion scalar gradients. ---*/
  if (flameletConfigOptions.preferentialDiffusion) {
    switch (config->GetKindGradientMethod()) {
      case GREEN_GAUSS:
        SetAuxVarGradientGG(geometry, config);
        break;
      case WEIGHTED_LEAST_SQUARES:
        SetAuxVarGradientLS(geometry, config);
        break;
      default:
        break;
    }
  }
  /*--- Clear Residual and Jacobian. Upwind second order reconstruction and gradients ---*/
  CommonPreprocessing(geometry, config, output);
}

void CSpeciesFlameletSolver::SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                                                 unsigned long extIter) {
  SU2_ZONE_SCOPED
  const bool restart = (config->GetRestart() || config->GetRestartFlow());

  bool flameFrontIgnition = (flameletConfigOptions.ignitionMethod == FlameletInitType::FLAME_FRONT);

  /*--- Also allow flame ignition when restarting. ---*/
  if (((!restart) && extIter == 0) || (restart && (flameletConfigOptions.ignitionMethod != FlameletInitType::NONE))) {
    if (rank == MASTER_NODE) {
      cout << "Initializing progress variable and total enthalpy (using temperature)" << endl;
    }

    su2double flameOffset[3] = {0, 0, 0}, flameNormal[3] = {0, 0, 0}, flameThickness = 0, flameBurntThickness = 0,
              flamenorm = 0;

    if (flameFrontIgnition) {
      /*--- Collect flame front ignition parameters. ---*/
      auto flameInit = flameletConfigOptions.flameInit;
      for (auto iDim = 0u; iDim < 3; ++iDim) {
        flameOffset[iDim] = flameInit[iDim];
        flameNormal[iDim] = flameInit[3 + iDim];
      }
      flameThickness = flameInit[6];
      flameBurntThickness = flameInit[7];
      flamenorm = GeometryToolbox::Norm(nDim, flameNormal);
    }

    const su2double tempInlet = config->GetIncTemperatureInit();
    su2double enthInlet = config->GetSpeciesInit()[I_ENTH];

    su2double progBurnt = 0, progUnburnt, pointLoc;
    su2double scalarInit[MAXNVAR] = {0.0};

    if (rank == MASTER_NODE) {
      cout << "initial condition: T = " << tempInlet << endl;
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        cout << "initial condition: " << cvName << " = " << config->GetSpeciesInit()[iCV] << endl;
      }
      switch (flameletConfigOptions.ignitionMethod) {
        case FlameletInitType::FLAME_FRONT:
          cout << "Ignition with a straight flame front" << endl;
          break;
        case FlameletInitType::SPARK:
          cout << "Ignition with an artificial spark at iteration " << flameletConfigOptions.sparkInit[4]
               << " for a duration of " << flameletConfigOptions.sparkInit[5] << " iterations." << endl;
          break;
        case FlameletInitType::NONE:
          cout << "No solution ignition (cold flow or restart)" << endl;
          break;
        default:
          break;
      }
    }

    CFluidModel* fluidModelLocal;

    unsigned long nNotIteratedLocal = 0, valNNotInDomainLocal = 0, nPointsUnburntLocal = 0, nPointsBurntLocal = 0,
                  nPointsFlameLocal = 0, nNotIteratedGlobal, nNotInDomainGlobal, nPointsBurntGlobal, nPointsFlameGlobal,
                  nPointsUnburntGlobal;

    for (unsigned long iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
      fluidModelLocal = solverContainer[iMesh][FLOW_SOL]->GetFluidModel();
      for (auto iVar = 0u; iVar < nVar; iVar++) scalarInit[iVar] = config->GetSpeciesInit()[iVar];

      /*--- Set enthalpy based on initial temperature and scalars. ---*/
      nNotIteratedLocal += GetEnthFromTemp(fluidModelLocal, tempInlet, config->GetSpeciesInit(), &enthInlet);
      scalarInit[I_ENTH] = enthInlet;

      if (flameFrontIgnition)
        progBurnt = GetBurntProgressVariable(fluidModelLocal, scalarInit, flameletConfigOptions.flameTIgnition);

      progUnburnt = config->GetSpeciesInit()[I_PROGVAR];
      const auto nPointIMesh = geometry[iMesh]->GetnPoint();
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPointIMesh; iPoint++) {
        auto coords = geometry[iMesh]->nodes->GetCoord(iPoint);

        if (flameFrontIgnition) {
          /*--- Determine if point is above or below the plane, assuming the normal
            is pointing towards the burned region. ---*/
          pointLoc = 0.0;
          for (unsigned short iDim = 0; iDim < geometry[iMesh]->GetnDim(); iDim++) {
            pointLoc += flameNormal[iDim] * (coords[iDim] - flameOffset[iDim]);
          }

          /*--- Compute the exact distance from point to plane. ---*/
          pointLoc = pointLoc / flamenorm;

          /* --- Unburnt region upstream of the flame. --- */
          if (pointLoc <= 0) {
            scalarInit[I_PROGVAR] = progUnburnt;
            nPointsUnburntLocal++;

            /* --- Flame zone where we lineary increase from unburnt to burnt conditions. --- */
          } else if ((pointLoc > 0) && (pointLoc <= flameThickness)) {
            scalarInit[I_PROGVAR] = progUnburnt + pointLoc * (progBurnt - progUnburnt) / flameThickness;
            nPointsFlameLocal++;

            /* --- Burnt region behind the flame zone. --- */
          } else if ((pointLoc > flameThickness) && (pointLoc <= flameThickness + flameBurntThickness)) {
            scalarInit[I_PROGVAR] = progBurnt;
            nPointsBurntLocal++;

            /* --- Unburnt region downstream of the flame and burnt region. --- */
          } else {
            scalarInit[I_PROGVAR] = progUnburnt;
            nPointsUnburntLocal++;
          }
        } else {
          scalarInit[I_PROGVAR] = progUnburnt;
        }
        /* --- Perform manifold evaluation to check whether initial scalar is out-of-bounds. --- */
        fluidModelLocal->SetTDStateT(tempInlet, scalarInit);
        valNNotInDomainLocal += fluidModelLocal->GetExtrapolation();

        /* --- Initialize the auxiliary transported scalars  (not controlling variables). --- */
        for (int iScalar = flameletConfigOptions.nControlVars; iScalar < flameletConfigOptions.nScalars; ++iScalar) {
          scalarInit[iScalar] = config->GetSpeciesInit()[iScalar];
        }

        solverContainer[iMesh][SPECIES_SOL]->GetNodes()->SetSolution(iPoint, scalarInit);
      }
      END_SU2_OMP_FOR

      solverContainer[iMesh][SPECIES_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
      solverContainer[iMesh][SPECIES_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

      solverContainer[iMesh][FLOW_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
      solverContainer[iMesh][FLOW_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

      solverContainer[iMesh][FLOW_SOL]->Preprocessing(geometry[iMesh], solverContainer[iMesh], config, iMesh,
                                                      NO_RK_ITER, RUNTIME_FLOW_SYS, true);
    }

    /* --- Sum up some global counters over processes. --- */
    SU2_MPI::Reduce(&valNNotInDomainLocal, &nNotInDomainGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Reduce(&nNotIteratedLocal, &nNotIteratedGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Reduce(&nPointsUnburntLocal, &nPointsUnburntGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Reduce(&nPointsBurntLocal, &nPointsBurntGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE,
                    SU2_MPI::GetComm());
    SU2_MPI::Reduce(&nPointsFlameLocal, &nPointsFlameGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE,
                    SU2_MPI::GetComm());

    if (rank == MASTER_NODE) {
      cout << endl;
      if (flameFrontIgnition) {
        cout << " Number of points in unburnt region: " << nPointsUnburntGlobal << "." << endl;
        cout << " Number of points in burnt region  : " << nPointsBurntGlobal << "." << endl;
        cout << " Number of points in flame zone    : " << nPointsFlameGlobal << "." << endl;
        cout << " Burnt progress Variable           : " << progBurnt << "." << endl;
      }

      if (nNotInDomainGlobal > 0)
        cout << " Initial condition: Number of points outside of table domain: " << nNotInDomainGlobal << " !!!"
             << endl;

      if (nNotIteratedGlobal > 0)
        cout << " Initial condition: Number of points in which enthalpy could not be iterated: " << nNotIteratedGlobal
             << " !!!" << endl;
    }
  }

  /*--- All the unsteady initialization ---*/
  PushSolutionBackInTime(extIter, restart, solverContainer, geometry, config);
}

void CSpeciesFlameletSolver::SetPreconditioner(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED
  const bool variableDensity = (config->GetVariableDensityModel());
  const bool implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPointDomain; iPoint++) {
    /*--- Access the primitive variables at this node. ---*/

    su2double density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
    su2double betaInc2 = solverContainer[FLOW_SOL]->GetNodes()->GetBetaInc2(iPoint);
    su2double temperature = solverContainer[FLOW_SOL]->GetNodes()->GetTemperature(iPoint);

    su2double solP = solverContainer[FLOW_SOL]->linSysSol(iPoint, primIdx.Pressure());
    su2double solT = solverContainer[FLOW_SOL]->linSysSol(iPoint, primIdx.Temperature());

    /*--- We need the derivative of the equation of state to build the
     preconditioning matrix. For now, the only option is the ideal gas
     law, but in the future, dRhodT should be in the fluid model. ---*/

    su2double dRhodT = 0.0;
    if (variableDensity) {
      dRhodT = -density / temperature;
    }

    /*--- Passive scalars have no impact on the density. ---*/

    su2double dRhodC = 0.0;

    /*--- Modify matrix diagonal with term including volume and time step. ---*/

    su2double vol = geometry->nodes->GetVolume(iPoint);
    su2double delta =
        vol / (config->GetCFLRedCoeffSpecies() * solverContainer[FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint));

    /*--- Calculating the inverse of the preconditioning matrix
     that multiplies the time derivative during time integration. ---*/

    if (implicit) {
      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        su2double scalar = nodes->GetSolution(iPoint, iVar);

        /*--- Compute the lag terms for the decoupled linear system from
         the mean flow equations and add to the residual for the scalar.
         In short, we are effectively making these terms explicit. ---*/

        su2double artcompc1 = solP * scalar / (density * betaInc2);
        su2double artcompc2 = solT * dRhodT * scalar / (density);

        linSysRes(iPoint, iVar) += artcompc1 + artcompc2;

        /*--- Add the extra Jacobian term to the scalar system. ---*/

        su2double jaccomp = scalar * dRhodC + density;
        su2double jacTerm = jaccomp * delta;

        jacobian.AddVal2Diag(iPoint, iVar, jacTerm);
      }
    }
  }
  END_SU2_OMP_FOR
}

void CSpeciesFlameletSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer,
                                            CNumerics** numericsContainer, CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const auto nCV = flameletConfigOptions.nControlVars;
  const auto nAux = flameletConfigOptions.nUserScalars;
  const auto* fn = static_cast<const CSpeciesFlameletVariable*>(nodes);

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0u; iPoint < nPointDomain; iPoint++) {
    const su2double volume = geometry->nodes->GetVolume(iPoint);

    /*--- Add source terms from the lookup table directly to the residual. ---*/
    for (auto iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) -= nodes->GetScalarSources(iPoint)[iVar] * volume;
    }

    /*--- Implicit: analytic Jacobian for auxiliary species from the split source form.
     *   S_aux_i = source_prod_i + source_cons_i * Y_aux_i
     *   dS_aux_i/dY_aux_i = source_cons_i
     *   J_ii += -source_cons_i * V ---*/
    if (implicit) {
      for (auto iAux = 0u; iAux < nAux; iAux++) {
        jacobian.AddVal2Diag(iPoint, nCV + iAux, -fn->GetAuxSourceCons(iPoint, iAux) * volume);
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- call the species solver for the shared sources (axisymmetric and custom python source term) ---*/
  CSpeciesSolver::SourceResidual(geometry, solverContainer, numericsContainer, config, iMesh);
}

void CSpeciesFlameletSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                            CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- In FLOW_MARKERS mode: read MARKER_HEATFLUX.
   In SPECIES_MARKERS mode: read flux/value from MARKER_WALL_SPECIES. ---*/

  if (config->GetFlameletEnthalpyBC() != FlameletEnthalpyBc::FLOW_MARKERS) {
    CSpeciesSolver::BCHeatFluxWall(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
    return;
  }

  const string markerTag = config->GetMarkerAllTagBound(marker);
  const bool pyCustom = config->GetMarkerAllPyCustom(marker);

  su2double wallHeatFlux = config->GetWallHeatFlux(markerTag);
  /*--- Integrated heat flux requires area normalization only when using the config value.
   When pyCustom is active the per-vertex flux density is set directly by the Python wrapper. ---*/
  if (config->GetIntegratedHeatFlux() && !pyCustom) wallHeatFlux /= geometry->GetSurfaceArea(config, marker);

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();
    const su2double area = GeometryToolbox::Norm(nDim, normal);

    /*--- Override with the per-vertex value set by driver.SetMarkerCustomNormalHeatFlux(). ---*/
    if (pyCustom) wallHeatFlux = geometry->GetCustomBoundaryHeatFlux(marker, iVertex);

    /*--- Neumann condition: q_wall is the prescribed heat flux (W/m^2, positive into domain).
     This adds a source term dH/dn * lambda = q_wall to the enthalpy residual. ---*/
    linSysRes(iPoint, I_ENTH) -= wallHeatFlux * area;
  }
  END_SU2_OMP_FOR
}

void CSpeciesFlameletSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                     CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  string markerTag = config->GetMarkerAllTagBound(marker);

  su2double enthInlet;
  if (config->GetFlameletEnthalpyBC() == FlameletEnthalpyBc::FLOW_MARKERS) {
    /*--- Derive inlet enthalpy from MARKER_INLET temperature via Newton iteration on the LUT.
     This ensures the enthalpy is thermodynamically consistent with the prescribed temperature,
     regardless of the value given in MARKER_INLET_SPECIES. ---*/
    su2double tempInlet = config->GetInletTtotal(markerTag);
    GetEnthFromTemp(solverContainer[FLOW_SOL]->GetFluidModel(), tempInlet, config->GetInletSpeciesVal(markerTag),
                    &enthInlet);
  } else {
    /*--- Use the enthalpy value directly from MARKER_INLET_SPECIES (default).
     The user is responsible for providing a thermodynamically consistent value. ---*/
    enthInlet = config->GetInletSpeciesVal(markerTag)[I_ENTH];
  }

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    inletSpeciesVars[marker][iVertex][I_ENTH] = enthInlet;
  }
  END_SU2_OMP_FOR

  /*--- Call the general inlet boundary condition implementation. ---*/
  CSpeciesSolver::BCInlet(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CSpeciesFlameletSolver::BCIsothermalWallGeneric(CGeometry* geometry, CSolver** solverContainer,
                                                     CNumerics* convNumerics, CNumerics* viscNumerics, CConfig* config,
                                                     unsigned short marker, bool chtMode) {
  SU2_ZONE_SCOPED
  const bool implicit = config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT;
  const string markerTag = config->GetMarkerAllTagBound(marker);
  CFluidModel* fluidModelLocal = solverContainer[FLOW_SOL]->GetFluidModel();
  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());
  unsigned long nNotIterated = 0;

  /*--- Loop over all the vertices on this boundary marker. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (unsigned long iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    unsigned long iPoint = geometry->vertex[marker][iVertex]->GetNode();

    su2double tempWall, enthWall;
    if (chtMode)
      tempWall = solverContainer[FLOW_SOL]->GetConjugateHeatVariable(marker, iVertex, 0);
    else
      tempWall = config->GetIsothermalTemperature(markerTag);

    /*--- Check if the node belongs to the domain (i.e., not a halo node). ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      if (config->GetMarkerStrongBC(markerTag)) {
        /*--- Initial guess for enthalpy value. ---*/
        enthWall = nodes->GetSolution(iPoint, I_ENTH);

        /*--- Set enthalpy on the wall. ---*/
        nNotIterated += GetEnthFromTemp(fluidModelLocal, tempWall, nodes->GetSolution(iPoint), &enthWall);

        /*--- Impose the value of the enthalpy as a strong boundary
        condition (Dirichlet) and remove any
        contribution to the residual at this node. ---*/

        nodes->SetSolution(iPoint, I_ENTH, enthWall);
        nodes->SetSolutionOld(iPoint, I_ENTH, enthWall);

        linSysRes(iPoint, I_ENTH) = 0.0;

        nodes->SetValResTruncErrorZero(iPoint, I_ENTH);

        if (implicit) {
          jacobian.DeleteValsRowi(iPoint, I_ENTH);
        }
      } else {
        /*--- Weak BC formulation. ---*/
        const auto normal = geometry->vertex[marker][iVertex]->GetNormal();

        const su2double area = GeometryToolbox::Norm(nDim, normal);

        const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

        /*--- Get coordinates of i & nearest normal and compute distance. ---*/

        const auto coordI = geometry->nodes->GetCoord(iPoint);
        const auto coordJ = geometry->nodes->GetCoord(pointNormal);
        su2double edgeVector[MAXNDIM];
        GeometryToolbox::Distance(nDim, coordJ, coordI, edgeVector);
        su2double distIj2 = GeometryToolbox::SquaredNorm(nDim, edgeVector);
        su2double distIj = sqrt(distIj2);

        /*--- Compute the normal gradient in temperature using Twall. ---*/
        /// TODO: Account for preferential diffusion in computation of the heat flux
        su2double dTdn = -(flowNodes->GetTemperature(pointNormal) - tempWall) / distIj;

        /*--- Get thermal conductivity. ---*/

        su2double thermalConductivity = flowNodes->GetThermalConductivity(iPoint);

        /*--- Apply a weak boundary condition for the energy equation.
        Compute the residual due to the prescribed heat flux. ---*/

        linSysRes(iPoint, I_ENTH) -= thermalConductivity * dTdn * area;
      }
    }
  }
  END_SU2_OMP_FOR

  if (rank == MASTER_NODE && nNotIterated > 0) {
    cout << " !!! Wall bc (" << markerTag
         << "): Number of points in which enthalpy could not be iterated: " << nNotIterated << " !!!" << endl;
  }
}

void CSpeciesFlameletSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                              CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- In FLOW_MARKERS mode: temperature comes from MARKER_ISOTHERMAL and is
   converted to enthalpy via GetEnthFromTemp (thermodynamically consistent).
   In SPECIES_MARKERS mode: enthalpy is taken directly from MARKER_WALL_SPECIES,
   handled by the base class BC_Wall_Generic. ---*/

  if (config->GetFlameletEnthalpyBC() != FlameletEnthalpyBc::FLOW_MARKERS) {
    CSpeciesSolver::BCIsothermalWall(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
    return;
  }

  BCIsothermalWallGeneric(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CSpeciesFlameletSolver::BCConjugateHeatInterface(CGeometry* geometry, CSolver** solverContainer,
                                                      CNumerics* convNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  BCIsothermalWallGeneric(geometry, solverContainer, convNumerics, nullptr, config, marker, true);
}

unsigned long CSpeciesFlameletSolver::SetScalarSources(const CConfig* config, CFluidModel* fluidModelLocal,
                                                       unsigned long iPoint, const vector<su2double>& scalars,
                                                       const su2double f) {
  SU2_ZONE_SCOPED
  /*--- Compute total source terms from the production and consumption. ---*/

  vector<su2double> tableSources(flameletConfigOptions.nControlVars + 2 * flameletConfigOptions.nUserScalars);
  unsigned long misses = fluidModelLocal->EvaluateDataSet(scalars, FlameletLookupOps::SOURCES, tableSources);
  tableSources[I_PROGVAR] = fmax(0, tableSources[I_PROGVAR]);
  nodes->SetTableMisses(iPoint, misses);

  /*--- The source term for progress variable is always positive, we clip from below to make sure. --- */

  vector<su2double> sourceScalar(flameletConfigOptions.nScalars);
  for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) sourceScalar[iCV] = tableSources[iCV];

  /*--- Source term for the auxiliary species transport equations. ---*/
  for (size_t iAux = 0; iAux < flameletConfigOptions.nUserScalars; iAux++) {
    /*--- The source term for the auxiliary equations consists of a production term and a consumption term:
          S_TOT = S_PROD + S_CONS * Y ---*/
    su2double yAux = scalars[flameletConfigOptions.nControlVars + iAux];
    su2double sourceProd = tableSources[flameletConfigOptions.nControlVars + 2 * iAux];
    su2double sourceCons = tableSources[flameletConfigOptions.nControlVars + 2 * iAux + 1];
    sourceScalar[flameletConfigOptions.nControlVars + iAux] = sourceProd + sourceCons * yAux;
    /*--- Store the analytic Jacobian dS_aux/dY_aux = sourceCons for implicit treatment. ---*/
    static_cast<CSpeciesFlameletVariable*>(nodes)->SetAuxSourceCons(iPoint, iAux, sourceCons);
  }
  /*--- Source term is divided by flame thickness correction factor to improve stability on coarse grids. ---*/
  for (auto iScalar = 0u; iScalar < nVar; iScalar++) nodes->SetScalarSource(iPoint, iScalar, f * sourceScalar[iScalar]);
  return misses;
}

unsigned long CSpeciesFlameletSolver::SetScalarLookUps(CFluidModel* fluidModelLocal, unsigned long iPoint,
                                                       const vector<su2double>& scalars) {
  SU2_ZONE_SCOPED
  /*--- Retrieve the passive look-up variables from the manifold. ---*/
  unsigned long misses{0};
  /*--- Skip if no passive look-ups are listed ---*/
  if (flameletConfigOptions.nLookups > 0) {
    vector<su2double> lookupScalar(flameletConfigOptions.nLookups);
    misses = fluidModelLocal->EvaluateDataSet(scalars, FlameletLookupOps::LOOKUP, lookupScalar);

    for (auto iLookup = 0u; iLookup < flameletConfigOptions.nLookups; iLookup++) {
      nodes->SetLookupScalar(iPoint, lookupScalar[iLookup], iLookup);
    }
  }

  return misses;
}

unsigned long CSpeciesFlameletSolver::SetPreferentialDiffusionScalars(CFluidModel* fluidModelLocal,
                                                                      unsigned long iPoint,
                                                                      const vector<su2double>& scalars) {
  SU2_ZONE_SCOPED
  /*--- Retrieve the preferential diffusion scalar values from the manifold. ---*/

  vector<su2double> betaScalar(FlameletPrefDiffScalars::N_BETA_TERMS);
  unsigned long misses = fluidModelLocal->EvaluateDataSet(scalars, FlameletLookupOps::PREFDIF, betaScalar);

  for (auto iBeta = 0u; iBeta < FlameletPrefDiffScalars::N_BETA_TERMS; iBeta++) {
    nodes->SetAuxVar(iPoint, iBeta, betaScalar[iBeta]);
  }
  return misses;
}

void CSpeciesFlameletSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics**,
                                            CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const auto opt = ScalarFluxOptions::Interior(*config, config->GetBoundedSpecies());

  DispatchScheme<CScalarFluxFlamelet, DYNAMIC>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

unsigned long CSpeciesFlameletSolver::GetEnthFromTemp(CFluidModel* fluidModel, su2double const temp,
                                                      const su2double* scalarSolution, su2double* valEnth) {
  SU2_ZONE_SCOPED
  /*--- convergence criterion for temperature in [K], high accuracy needed for restarts. ---*/
  su2double deltaTempFinal = 0.001;
  su2double enthIter = scalarSolution[I_ENTH];
  su2double deltaEnth;
  su2double deltaTempIter = 1e10;
  unsigned long exitCode = 0;
  const int counterLimit = 1000;
  /*--- Relaxation factor for Newton iterations. ---*/
  const su2double relaxAlpha = 0.75;

  int counter = 0;

  su2double valScalars[MAXNVAR];
  for (auto iVar = 0u; iVar < nVar; iVar++) valScalars[iVar] = scalarSolution[iVar];

  while ((abs(deltaTempIter) > deltaTempFinal) && (counter++ < counterLimit)) {
    /*--- Add all quantities and their names to the look up vectors. ---*/
    valScalars[I_ENTH] = enthIter;
    fluidModel->SetTDStateT(temp, valScalars);

    su2double temperature = fluidModel->GetTemperature();
    su2double cp = fluidModel->GetCp();

    deltaTempIter = temp - temperature;

    deltaEnth = relaxAlpha * cp * deltaTempIter;

    enthIter += deltaEnth;
  }

  *valEnth = enthIter;

  if (counter >= counterLimit) {
    exitCode = 1;
  }

  return exitCode;
}

su2double CSpeciesFlameletSolver::GetBurntProgressVariable(CFluidModel* fluidModel, const su2double* scalarSolution,
                                                           const su2double tIgnition) {
  SU2_ZONE_SCOPED
  su2double scalars[MAXNVAR], delta = 1e-3;
  for (auto iVar = 0u; iVar < nVar; iVar++) scalars[iVar] = scalarSolution[iVar];
  bool outside = false;
  scalars[I_PROGVAR] += delta;
  while (!outside) {
    /*--- Note that 300.0 is a dummy temperature here and not used. ---*/
    fluidModel->SetTDStateT(300.0, scalars);
    if ((fluidModel->GetExtrapolation() == 1) || fluidModel->GetTemperature() > tIgnition) outside = true;
    scalars[I_PROGVAR] += delta;
  }
  su2double pvBurnt = scalars[I_PROGVAR] - delta;
  if (rank == MASTER_NODE) {
    cout << "Burnt progress variable determined from flamelet table: " << pvBurnt << endl;
    cout << "Burnt temperature from flamelet table: " << fluidModel->GetTemperature() << endl;
  }
  return pvBurnt;
}

su2double CSpeciesFlameletSolver::ThickenedFlameCorrection(const CGeometry* geometry, unsigned long iPoint) const {
  su2double f{1.0};
  if (fabs(globalFlameThickness - defaultFlameThickness) > EPS * max(1.0, fabs(defaultFlameThickness))) {
    su2double maxFlameVol = pow(globalFlameThickness, nDim);
    f = max(1.0, geometry->nodes->GetVolume(iPoint) / maxFlameVol);
  }
  return f;
}

su2double CSpeciesFlameletSolver::GetOverallFlameThickness(CGeometry* geometry, CSolver** solverContainer) const {
  SU2_ZONE_SCOPED

  const CFlowVariable* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());
  su2double pvmaxLocal{-1e3}, pvminLocal{1e3}, gradpvLocal{0.0}, tmaxLocal{-1e6};

  static su2double pvmaxGlobal, pvminGlobal, gradpvGlobal, tmaxGlobal;
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    pvmaxGlobal = -1e3;
    pvminGlobal = 1e3;
    gradpvGlobal = 0.0;
    tmaxGlobal = 0.0;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
  for (auto iPoint = 0u; iPoint < nPointDomain; iPoint++) {
    su2double pvLocal = nodes->GetSolution(iPoint, I_PROGVAR);
    su2double tLocal = solverContainer[FLOW_SOL]->GetNodes()->GetTemperature(iPoint);

    /* Parallel projection of progress variable gradient against velocity */
    su2double projGradPvU[MAXNDIM] = {0};
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      su2double gradpv = nodes->GetGradient(iPoint, I_PROGVAR, iDim);
      su2double valU = flowNodes->GetVelocity(iPoint, iDim);
      projGradPvU[iDim] = gradpv * valU * valU / (flowNodes->GetVelocity2(iPoint) + EPS);
    }

    /* Parallel projection of temperature gradient against projected progress variable gradient */
    su2double gradT[MAXNDIM] = {0};
    for (auto iDim = 0u; iDim < nDim; iDim++)
      gradT[iDim] = flowNodes->GetGradientPrimitive(iPoint, primIdx.Temperature(), iDim);

    su2double projGradTU = GeometryToolbox::DotProduct(nDim, gradT, projGradPvU);
    su2double magGradT = GeometryToolbox::Norm(nDim, gradT);

    projGradTU /= max(magGradT, EPS);

    /* Update minimum and maximum values. */
    gradpvLocal = max(gradpvLocal, projGradTU);
    pvmaxLocal = max(pvmaxLocal, pvLocal);
    pvminLocal = min(pvminLocal, pvLocal);
    tmaxLocal = max(tmaxLocal, tLocal);
  }
  END_SU2_OMP_FOR

  AtomicMax(pvmaxLocal, pvmaxGlobal);
  AtomicMax(tmaxLocal, tmaxGlobal);
  AtomicMin(pvminLocal, pvminGlobal);

  su2double myFlameThickness[3] = {}, totalFlameThickness[3] = {};
  myFlameThickness[0] = gradpvLocal;
  myFlameThickness[1] = pvmaxLocal;
  myFlameThickness[2] = tmaxLocal;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    SU2_MPI::Allreduce(myFlameThickness, totalFlameThickness, 3, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&pvminLocal, &pvminGlobal, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
    gradpvGlobal = totalFlameThickness[0];
    pvmaxGlobal = totalFlameThickness[1];
    tmaxGlobal = totalFlameThickness[2];
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /* Update flame thickness value. */
  su2double flameThickness{defaultFlameThickness};
  if (tmaxGlobal > flameletConfigOptions.flameTIgnition)
    flameThickness = (pvmaxGlobal - pvminGlobal) / (gradpvGlobal + EPS);

  return flameThickness;
}
