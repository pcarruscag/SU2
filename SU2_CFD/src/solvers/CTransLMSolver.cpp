/*!
 * \file CTransLMSolver.cpp
 * \brief Main subroutines for Langtry-Menter Transition model solver.
 * \author A. Aranake, S. Kang.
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

#include "../../include/solvers/CTransLMSolver.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/numerics/turbulent/transition/trans_sources.hpp"
#include "../../include/variables/CTransLMVariable.hpp"
#include "../../include/variables/CFlowVariable.hpp"
#include "../../include/variables/CTurbSAVariable.hpp"
#include "../../include/numerics/turbulent/transition/trans_edge_flux.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

/*---  This is the implementation of the Langtry-Menter transition model.
       The main reference for this model is:Langtry, Menter, AIAA J. 47(12) 2009
       DOI: https://doi.org/10.2514/1.42362 ---*/

// Note: TransLM seems to use rho*gamma, rho*Re_sigma as Solution variables, thus Conservative=true

CTransLMSolver::CTransLMSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, unsigned short iMesh)
    : CTurbSolver(geometry, config, flowSolver, true) {
  SU2_ZONE_SCOPED
  unsigned long iPoint;
  ifstream restartFile;
  string textLine;

  bool multizone = config->GetMultizoneProblem();

  /*--- Dimension of the problem --> 2 Transport equations (intermittency, Reth) ---*/
  nVar = 2;
  nPrimVar = 2;
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  /*--- Define variables needed for transition from config file */
  options = config->GetLMParsedOptions();
  transCorrelations.SetOptions(options);
  turbFamily = TurbModelFamily(config->GetKindTurbModel());

  /*--- Single grid simulation, and every level of a Full-MG startup, which solves the transition
   *    equations on whichever grid the flow solver is currently on. ---*/

  if (iMesh == MESH_0 || config->GetMGCycle() == MgCycle::FULL) {
    /*--- Define some auxiliary vector related with the residual ---*/

    residualRMS.resize(nVar, 0.0);
    residualMax.resize(nVar, 0.0);
    pointMax.resize(nVar, 0);
    pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

    /*--- Initialization of the structure of the whole Jacobian ---*/

    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (LM transition model)." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, reducerStrategy);
    linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
    linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
    system.SetxIsZero(true);

    if (reducerStrategy) {
      edgeFluxes.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
      edgeFluxesDiff.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
    }

    /*--- Initialize the BGS residuals in multizone problems. ---*/
    if (multizone) {
      residualBGS.resize(nVar, 0.0);
      residualMaxBGS.resize(nVar, 0.0);
      pointMaxBGS.resize(nVar, 0);
      pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
    }
  }

  /*--- Initialize lower and upper limits---*/
  lowerlimit[0] = 1.0e-4;
  upperlimit[0] = 5.0;

  lowerlimit[1] = 1.0e-4;
  upperlimit[1] = 1.0e15;

  /*--- Far-field flow state quantities and initialization. ---*/
  const su2double intensity = config->GetTurbulenceIntensityFreeStream() * 100.0;

  const su2double intermittencyInf = 1.0;
  su2double reThetaTInf = 100.0;

  /*--- Momentum thickness Reynolds number, initialized from freestream turbulent intensity*/
  if (intensity <= 1.3) {
    if (intensity >= 0.027) {
      reThetaTInf = (1173.51 - 589.428 * intensity + 0.2196 / (intensity * intensity));
    } else {
      reThetaTInf = (1173.51 - 589.428 * intensity + 0.2196 / (0.27 * 0.27));
    }
  } else if (intensity > 1.3) {
    reThetaTInf = 331.5 * pow(intensity - 0.5658, -0.671);
  }

  solutionInf[0] = intermittencyInf;
  solutionInf[1] = reThetaTInf;

  /*--- Initialize the solution to the far-field state everywhere. ---*/
  nodes = new CTransLMVariable(intermittencyInf, reThetaTInf, 1.0, 1.0, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Ghost states for boundary conditions, sized to the largest marker (see BoundaryFluxResidual). ---*/
  unsigned long maxMarkerVertices = 0;
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
    maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);
  ghostNodes =
      make_unique<CTransLMVariable>(intermittencyInf, reThetaTInf, 1.0, 1.0, maxMarkerVertices, nDim, nVar, config);

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Initializate quantities for SlidingMesh Interface ---*/

  slidingState.resize(nMarker);
  slidingStateNodes.resize(nMarker);

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == FLUID_INTERFACE) {
      slidingState[iMarker].resize(nVertex[iMarker], nPrimVar + 1) = nullptr;
      slidingStateNodes[iMarker].resize(nVertex[iMarker], 0);
    }
  }

  /*-- Allocation of inlets has to happen in derived classes (not CTurbSolver),
    due to arbitrary number of turbulence variables ---*/

  inletTurbVars.resize(nMarker);
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    inletTurbVars[iMarker].resize(nVertex[iMarker], nVar);
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; ++iVertex) {
      inletTurbVars[iMarker](iVertex, 0) = intermittencyInf;
      inletTurbVars[iMarker](iVertex, 1) = reThetaTInf;
    }
  }

  const su2double cfl = config->GetCFL(mgLevel) * config->GetCFLRedCoeffTurb();
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    nodes->SetLocalCFL(iPoint, cfl);
  }
  minCFLLocal = cfl;
  maxCFLLocal = cfl;
  avgCFLLocal = cfl;

  /*--- Add the solver name. ---*/
  solverName = "LM model";
}

void CTransLMSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                   bool output) {
  SU2_ZONE_SCOPED
  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);)

  /*--- Upwind second order reconstruction and gradients ---*/
  CommonPreprocessing(geometry, config, output);
}

void CTransLMSolver::Postprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                    unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Compute LM model gradients. ---*/

  if (config->GetKindGradientMethod() == GREEN_GAUSS) {
    SetSolutionGradientGG(geometry, config, -1);
  }
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    SetSolutionGradientLS(geometry, config, -1);
  }

  AD::StartNoSharedReading();
  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());
  auto* turbNodes = su2staticcast_p<CTurbVariable*>(solverContainer[TURB_SOL]->GetNodes());

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    // Here the nodes already have the new solution, thus I have to compute everything from scratch

    const su2double rho = flowNodes->GetDensity(iPoint);
    const su2double mu = flowNodes->GetLaminarViscosity(iPoint);
    const su2double muT = turbNodes->GetmuT(iPoint);
    const su2double dist = geometry->nodes->GetWallDistance(iPoint);
    su2double vorticityMag = GeometryToolbox::Norm(3, flowNodes->GetVorticity(iPoint));
    su2double strainMag = flowNodes->GetStrainMag(iPoint);
    vorticityMag = max(vorticityMag, 1e-12);
    strainMag = max(strainMag, 1e-12);  // safety against division by zero
    const su2double intermittency = nodes->GetSolution(iPoint, 0);
    const su2double reT = nodes->GetSolution(iPoint, 1);
    const su2double reV = rho * dist * dist * strainMag / mu;
    const su2double velU = flowNodes->GetVelocity(iPoint, 0);
    const su2double velV = flowNodes->GetVelocity(iPoint, 1);
    const su2double velW = (nDim == 3) ? flowNodes->GetVelocity(iPoint, 2) : 0.0;
    const su2double velocityMag = max(sqrt(pow(velU, 2) + pow(velV, 2) + pow(velW, 2)), EPS);
    su2double omega = 0.0;
    su2double k = 0.0;
    if (turbFamily == TurbFamily::KW) {
      omega = turbNodes->GetSolution(iPoint, 1);
      k = turbNodes->GetSolution(iPoint, 0);
    }
    su2double tu = 1.0;
    if (turbFamily == TurbFamily::KW) tu = max(100.0 * sqrt(2.0 * k / 3.0) / velocityMag, 0.027);
    if (turbFamily == TurbFamily::SA) tu = config->GetTurbulenceIntensityFreeStream() * 100;

    const su2double corrRec = transCorrelations.ReThetaCCorrelations(tu, reT);

    su2double rT = 1.0;
    if (turbFamily == TurbFamily::KW) rT = rho * k / mu / omega;
    if (turbFamily == TurbFamily::SA) rT = muT / mu;

    const su2double fReattach = exp(-pow(rT / 20, 4));
    su2double fWake = 0.0;
    if (turbFamily == TurbFamily::KW) {
      const su2double reOmega = rho * omega * dist * dist / mu;
      fWake = exp(-pow(reOmega / (1.0e+05), 2));
    }
    if (turbFamily == TurbFamily::SA) fWake = 1.0;

    const su2double thetaBl = reT * mu / rho / velocityMag;
    const su2double deltaBl = 7.5 * thetaBl;
    const su2double delta = 50.0 * vorticityMag * dist / velocityMag * deltaBl + 1e-20;
    const su2double var1 = (intermittency - 1.0 / 50.0) / (1.0 - 1.0 / 50.0);
    const su2double var2 = 1.0 - pow(var1, 2.0);
    const su2double fTheta = min(max(fWake * exp(-pow(dist / delta, 4)), var2), 1.0);
    su2double intermittencySep = 2.0 * max(0.0, reV / (3.235 * corrRec) - 1.0) * fReattach;
    intermittencySep = min(intermittencySep, 2.0) * fTheta;
    intermittencySep = min(max(0.0, intermittencySep), 2.0);
    nodes->SetIntermittencySep(iPoint, intermittencySep);
    nodes->SetIntermittencyEff(iPoint, intermittencySep);
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();
}

void CTransLMSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics**, CConfig* config,
                                    unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- LM's diffusion coefficients depend on the flow's mu and mu_t, not on gamma or Re_theta,
   * so there is no accurate-Jacobian correction to apply. ---*/
  const auto opt = ScalarFluxOptions::Interior(*config, config->GetBoundedTurb());

  DispatchScheme<CScalarFluxTransLM, 2>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

void CTransLMSolver::BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  const ScalarFluxOptions& opt, unsigned short valMarker) {
  DispatchScheme<CScalarFluxTransLM, 2>(config, [&](auto tag) {
    BoundaryFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt, valMarker);
  });
}

void CTransLMSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                    CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());
  CVariable* turbNodes = solverContainer[TURB_SOL]->GetNodes();

  /*--- Pick one numerics object per thread. ---*/
  auto* numerics = numericsContainer[SOURCE_FIRST_TERM + omp_get_thread_num() * MAX_TERMS];

  /*--- Loop over all points. ---*/

  AD::StartNoSharedReading();

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Conservative variables w/o reconstruction ---*/

    numerics->SetPrimitive(flowNodes->GetPrimitive(iPoint), nullptr);

    /*--- Gradient of the primitive and conservative variables ---*/

    numerics->SetPrimVarGradient(flowNodes->GetGradientPrimitive(iPoint), nullptr);

    /*--- Turbulent variables w/o reconstruction, and its gradient ---*/
    /*--- ScalarVar & ScalarVarGradient : Turbulence model solution(k&w) ---*/

    numerics->SetScalarVar(turbNodes->GetSolution(iPoint), nullptr);
    numerics->SetScalarVarGradient(turbNodes->GetGradient(iPoint), nullptr);

    /*--- Transition variables w/o reconstruction, and its gradient ---*/

    numerics->SetTransVar(nodes->GetSolution(iPoint), nullptr);
    numerics->SetTransVarGradient(nodes->GetGradient(iPoint), nullptr);

    /*--- Set volume ---*/

    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

    /*--- Set distance to the surface ---*/

    numerics->SetDistance(geometry->nodes->GetWallDistance(iPoint), 0.0);

    /*--- Set vorticity and strain rate magnitude ---*/

    numerics->SetVorticity(flowNodes->GetVorticity(iPoint), nullptr);

    numerics->SetStrainMag(flowNodes->GetStrainMag(iPoint), 0.0);

    /*--- Set coordinate (for debugging) ---*/
    numerics->SetCoord(geometry->nodes->GetCoord(iPoint), nullptr);

    if (options.lm2015) {
      /*--- Set local grid length (for LM2015)*/
      numerics->SetLocalGridLength(geometry->nodes->GetMaxLength(iPoint));
    }

    /*--- Compute the source term ---*/

    auto valResidual = numerics->ComputeResidual(config);

    /*--- Subtract valResidual and the Jacobian ---*/

    linSysRes.SubtractBlock(iPoint, valResidual);
    if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, numericsContainer, config, iMesh);
  }
}

void CTransLMSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  /*--- The ghost row is the far-field state; wall-normal zero flux, convective only. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto* vInfty = flowSolver->GetCharacPrimVar(marker, iVertex);

    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, solutionInf[iVar]);

    SetGhostPrimitives(iVertex, vInfty);

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryConvective(*config, false), marker);
}

void CTransLMSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                      CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCHeatFluxWall(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CTransLMSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                             unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto* vInlet = flowSolver->GetCharacPrimVar(marker, iVertex);

    /*--- Non-dimensionalize Inlet_TurbVars if Inlet-Files are used. ---*/
    su2double inletVars[MAXNVAR];
    inletVars[0] = inletTurbVars[marker][iVertex][0];
    inletVars[1] = inletTurbVars[marker][iVertex][1];
    if (config->GetInletProfileFromFile()) {
      inletVars[0] /= pow(config->GetVelocityRef(), 2);
      inletVars[1] *= config->GetViscosityRef() / (config->GetDensityRef() * pow(config->GetVelocityRef(), 2));
    }

    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, inletVars[iVar]);

    SetGhostPrimitives(iVertex, vInlet);

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryConvective(*config, false), marker);
}

void CTransLMSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                              CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  BCFarField(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CTransLMSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                                unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  /*--- Ghost row is the far-field state. Unlike the wall and inlet sites of this solver, this
   * one applies the bounded scheme's mass-flux correction. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto* vInfty = flowSolver->GetCharacPrimVar(marker, iVertex);

    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, solutionInf[iVar]);

    SetGhostPrimitives(iVertex, vInfty);

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTransLMSolver::BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                      CConfig* config) {
  SU2_ZONE_SCOPED

  if (solverContainer[FLOW_SOL] == nullptr) return;

  const auto optConv = ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb());
  const auto optVisc = ScalarFluxOptions::BoundaryDiffusive(*config, true);

  /*--- LM's diffusion coefficients read no auxiliary ghost field. ---*/
  const auto fillGhostExtras = [](unsigned long, unsigned long) {};

  DispatchScheme<CScalarFluxTransLM, 2>(config, [&](auto tag) {
    FluidInterfaceFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, optConv, optVisc,
                                                             fillGhostExtras);
  });
}

void CTransLMSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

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

    /*--- Skip flow variables ---*/

    unsigned short skipVars = nDim + solver[MESH_0][FLOW_SOL]->GetnVar() + solver[MESH_0][TURB_SOL]->GetnVar();

    /*--- Adjust the number of solution variables in the incompressible
     restart. We always carry a space in nVar for the energy equation in the
     mean flow solver, but we only write it to the restart if it is active.
     Therefore, we must reduce skipVars here if energy is inactive so that
     the turbulent variables are read correctly. ---*/

    const bool incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);
    const bool energy = config->GetEnergyEquation();
    const bool weaklyCoupledHeat = config->GetWeaklyCoupledHeat();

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
        nodes->SetIntermittencySep(iPointLocal, restartData[index + 2]);
        nodes->SetIntermittencyEff(iPointLocal, restartData[index + 3]);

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

  }  // end SU2_OMP_MASTER, pre and postprocessing are thread-safe.
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- MPI solution and compute the eddy viscosity ---*/

  solver[MESH_0][TRANS_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][TRANS_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  /*--- For turbulent+species simulations the solver Pre-/Postprocessing is done by the species solver. ---*/
  if (config->GetKindSpeciesModel() == SpeciesModel::NONE) {
    solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                            RUNTIME_FLOW_SYS, true);
    solver[MESH_0][TURB_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);
    solver[MESH_0][TRANS_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);
  }

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][TRANS_SOL]->GetNodes()->GetSolution(),
                         *geometry[iMesh], solver[iMesh][TRANS_SOL]->GetNodes()->GetSolution());
    solver[iMesh][TRANS_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][TRANS_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

    if (config->GetKindSpeciesModel() == SpeciesModel::NONE) {
      solver[iMesh][FLOW_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER,
                                             RUNTIME_FLOW_SYS, true);
      solver[iMesh][TRANS_SOL]->Postprocessing(geometry[iMesh], solver[iMesh], config, iMesh);
    }
  }

  /*--- Go back to single threaded execution. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Delete the class memory that is used to load the restart. ---*/

    restartVars.clear();
    restartData.clear();
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CTransLMSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short) {
  /*--- The interior and the boundaries use the edge kernel of the solver, only the scheme is checked. ---*/
  switch (config->GetKindConvNumSchemeTurb()) {
    case NONE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_TURB option.", CURRENT_FUNCTION);
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the transition equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the source terms. ---*/
  if (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) {
    numericsContainer.Set(SOURCE_FIRST_TERM, [&]() {
      return new CSourcePieceWiseTransLM<CIncEulerVariable::CIndices<unsigned short>>(nDim, nVar, config);
    });
  } else {
    numericsContainer.Set(SOURCE_FIRST_TERM, [&]() {
      return new CSourcePieceWiseTransLM<CEulerVariable::CIndices<unsigned short>>(nDim, nVar, config);
    });
  }
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() { return new CSourceNothing(nDim, nVar, config); });
}
