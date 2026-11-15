/*!
 * \file CTurbSSTSolver.cpp
 * \brief Main subroutines of CTurbSSTSolver class
 * \author F. Palacios, A. Bueno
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

#include "../../include/solvers/CTurbSSTSolver.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/numerics/turbulent/turb_sources.hpp"
#include "../../include/variables/CTurbSSTVariable.hpp"
#include "../../include/variables/CFlowVariable.hpp"
#include "../../include/numerics/turbulent/turb_sst_edge_flux.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

CTurbSSTSolver::CTurbSSTSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, unsigned short iMesh)
    : CTurbSolver(geometry, config, flowSolver, true) {
  SU2_ZONE_SCOPED
  unsigned long iPoint;
  ifstream restartFile;
  string textLine;

  bool multizone = config->GetMultizoneProblem();
  sstParsedOptions = config->GetSSTParsedOptions();

  /*--- Dimension of the problem --> dependent on the turbulence model. ---*/

  nVar = 2;
  nPrimVar = 2;
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  /*--- Single grid simulation ---*/

  if (iMesh == MESH_0 || config->GetMGCycle() == MgCycle::FULL) {
    /*--- Define some auxiliary vector related with the residual ---*/

    residualRMS.resize(nVar, 0.0);
    residualMax.resize(nVar, 0.0);
    pointMax.resize(nVar, 0);
    pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

    /*--- Initialization of the structure of the whole Jacobian ---*/

    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (SST model)." << endl;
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

  /*--- Initialize value for model constants ---*/
  constants[0] = 0.85;    // sigma_k1
  constants[1] = 1.0;     // sigma_k2
  constants[2] = 0.5;     // sigma_om1
  constants[3] = 0.856;   // sigma_om2
  constants[4] = 0.075;   // beta_1
  constants[5] = 0.0828;  // beta_2
  constants[6] = 0.09;    // betaStar
  constants[7] = 0.31;    // a1
  if (sstParsedOptions.version == SstOptions::V1994) {
    constants[8] = constants[4] / constants[6] - constants[2] * 0.41 * 0.41 / sqrt(constants[6]);  // alfa_1
    constants[9] = constants[5] / constants[6] - constants[3] * 0.41 * 0.41 / sqrt(constants[6]);  // alfa_2
    constants[10] = 20.0;  // production limiter constant
  } else {
    /* SST-V2003 */
    constants[8] = 5.0 / 9.0;  // gamma_1
    constants[9] = 0.44;       // gamma_2
    constants[10] = 10.0;      // production limiter constant
  }

  /*--- Far-field flow state quantities and initialization. ---*/
  su2double rhoInf, *velInf, muLamInf, intensity, viscRatio, muTInf;

  rhoInf = config->GetDensityFreeStreamND();
  velInf = config->GetVelocityFreeStreamND();
  muLamInf = config->GetViscosityFreeStreamND();
  intensity = config->GetTurbulenceIntensityFreeStream();
  viscRatio = config->GetTurb2LamViscRatioFreeStream();

  su2double velMag2 = GeometryToolbox::SquaredNorm(nDim, velInf);

  su2double kineInf = 3.0 / 2.0 * (velMag2 * intensity * intensity);
  su2double omegaInf = rhoInf * kineInf / (muLamInf * viscRatio);

  solutionInf[0] = kineInf;
  solutionInf[1] = omegaInf;

  /*--- Constants to use for lower limit of turbulence variable. ---*/
  su2double ck = config->GetKFactorLowerLimit();
  su2double cw = config->GetOmegaFactorLowerLimit();

  /*--- Initialize lower and upper limits. ---*/
  if (sstParsedOptions.dll) {
    lowerlimit[0] = ck * kineInf;
    lowerlimit[1] = cw * omegaInf;
  } else {
    lowerlimit[0] = 1.0e-10;
    lowerlimit[1] = 1.0e-4;
  }

  upperlimit[0] = 1.0e10;
  upperlimit[1] = 1.0e15;

  /*--- Eddy viscosity, initialized without stress limiter at the infinity ---*/
  muTInf = rhoInf * kineInf / omegaInf;

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  nodes = new CTurbSSTVariable(kineInf, omegaInf, muTInf, nPoint, nDim, nVar, constants, config);
  SetBaseClassPointerToNodes();

  /*--- Ghost states for boundary conditions, sized to the largest marker (see BoundaryFluxResidual). ---*/
  unsigned long maxMarkerVertices = 0;
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
    maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);
  ghostNodes =
      make_unique<CTurbSSTVariable>(kineInf, omegaInf, muTInf, maxMarkerVertices, nDim, nVar, constants, config);

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION_EDDY);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION_EDDY);

  /*--- Initialize quantities for SlidingMesh Interface ---*/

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
      inletTurbVars[iMarker](iVertex, 0) = kineInf;
      inletTurbVars[iMarker](iVertex, 1) = omegaInf;
    }
  }

  /*--- Store the initial cfl number for all grid points. ---*/

  const su2double cfl = config->GetCFL(mgLevel) * config->GetCFLRedCoeffTurb();
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    nodes->SetLocalCFL(iPoint, cfl);
  }
  minCFLLocal = cfl;
  maxCFLLocal = cfl;
  avgCFLLocal = cfl;

  /*--- Add the solver name. ---*/
  solverName = "SST";
}

void CTurbSSTSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                   bool output) {
  SU2_ZONE_SCOPED
  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);)

  /*--- Upwind second order reconstruction and gradients ---*/
  CommonPreprocessing(geometry, config, output);
}

void CTurbSSTSolver::Postprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                    unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const su2double a1 = constants[7];

  /*--- Compute turbulence gradients. ---*/

  if (config->GetKindGradientMethod() == GREEN_GAUSS) {
    SetSolutionGradientGG(geometry, config, -1);
  }
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    SetSolutionGradientLS(geometry, config, -1);
  }

  AD::StartNoSharedReading();

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Compute blending functions and cross diffusion ---*/

    const su2double rho = flowNodes->GetDensity(iPoint);
    const su2double mu = flowNodes->GetLaminarViscosity(iPoint);

    const su2double dist = geometry->nodes->GetWallDistance(iPoint);

    const su2double vorticityMag = max(GeometryToolbox::Norm(3, flowNodes->GetVorticity(iPoint)), 1e-12);
    const su2double strainMag = max(flowNodes->GetStrainMag(iPoint), 1e-12);
    nodes->SetBlendingFunc(iPoint, mu, dist, rho, config->GetKindTransModel());

    const su2double f2 = nodes->GetF2blending(iPoint);

    /*--- Compute the eddy viscosity ---*/

    const su2double kine = nodes->GetSolution(iPoint, 0);
    const su2double omega = nodes->GetSolution(iPoint, 1);

    const auto& eddyViscVar = sstParsedOptions.version == SstOptions::V1994 ? vorticityMag : strainMag;
    const su2double muT = max(0.0, rho * a1 * kine / max(a1 * omega, eddyViscVar * f2));

    nodes->SetmuT(iPoint, muT);
  }
  END_SU2_OMP_FOR

  /*--- Compute turbulence index ---*/
  if (config->GetKindTransModel() != TurbTransModel::NONE) {
    for (auto iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (!config->GetViscousWall(iMarker)) continue;

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

        if (!geometry->nodes->GetDomain(iPoint)) continue;

        const auto jPoint = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

        su2double shearStress = 0.0;
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          shearStress += pow(solverContainer[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, iDim), 2.0);
        }
        shearStress = sqrt(shearStress);

        const su2double frictionVelocity = max(sqrt(shearStress / flowNodes->GetDensity(iPoint)), EPS);
        const su2double wallDist = geometry->vertex[iMarker][iVertex]->GetNearestNeighborDistance();

        const su2double derivative =
            flowNodes->GetLaminarViscosity(jPoint) * pow(nodes->GetSolution(jPoint, 0), 0.673) / wallDist;
        const su2double turbulenceIndex = 6.1 * derivative / pow(frictionVelocity, 2.346);

        nodes->SetTurbIndex(iPoint, turbulenceIndex);
      }
      END_SU2_OMP_FOR
    }
  }

  AD::EndNoSharedReading();
}

void CTurbSSTSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics**, CConfig* config,
                                    unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const auto opt =
      ScalarFluxOptions::Interior(*config, config->GetBoundedTurb(), config->GetUseAccurateTurbJacobians());

  DispatchScheme<CScalarFluxSST, 2>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

void CTurbSSTSolver::BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  const ScalarFluxOptions& opt, unsigned short valMarker) {
  DispatchScheme<CScalarFluxSST, 2>(config, [&](auto tag) {
    BoundaryFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt, valMarker);
  });
}

void CTurbSSTSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                    CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  bool axisymmetric = config->GetAxisymmetric();

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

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

    numerics->SetScalarVar(nodes->GetSolution(iPoint), nullptr);
    numerics->SetScalarVarGradient(nodes->GetGradient(iPoint), nullptr);

    /*--- Set volume ---*/

    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

    /*--- Set distance to the surface ---*/

    numerics->SetDistance(geometry->nodes->GetWallDistance(iPoint), 0.0);

    /*--- Menter's first blending function ---*/

    numerics->SetF1blending(nodes->GetF1blending(iPoint), 0.0);

    /*--- Menter's second blending function ---*/

    numerics->SetF2blending(nodes->GetF2blending(iPoint));

    /*--- Set vorticity and strain rate magnitude ---*/

    numerics->SetVorticity(flowNodes->GetVorticity(iPoint), nullptr);

    numerics->SetStrainMag(flowNodes->GetStrainMag(iPoint), 0.0);

    /*--- Cross diffusion ---*/

    numerics->SetCrossDiff(nodes->GetCrossDiff(iPoint));

    /*--- Effective Intermittency ---*/
    if (config->GetKindTransModel() == TurbTransModel::LM) {
      numerics->SetIntermittencyEff(solverContainer[TRANS_SOL]->GetNodes()->GetIntermittencyEff(iPoint));
    }

    if (axisymmetric) {
      /*--- Set y coordinate ---*/
      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));
    }

    /*--- Compute the source term ---*/

    auto valResidual = numerics->ComputeResidual(config);

    /*--- Store the intermittency ---*/

    if (config->GetKindTransModel() != TurbTransModel::NONE) {
      nodes->SetIntermittency(iPoint, numerics->GetIntermittencyEff());
    }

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

void CTurbSSTSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  string markerTag = config->GetMarkerAllTagBound(marker);
  WallType wallType;
  su2double roughnessHeight;
  tie(wallType, roughnessHeight) = config->GetWallRoughnessProperties(markerTag);
  const bool roughWall = wallType == WallType::ROUGH;

  /*--- Evaluate nu tilde at the closest point to the surface using the wall functions. ---*/

  if (config->GetWallFunctions()) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(SetTurbVarsWF(geometry, solverContainer, config, marker);)
    return;
  }

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- distance to closest neighbor ---*/
    su2double wallDist = geometry->vertex[marker][iVertex]->GetNearestNeighborDistance();

    su2double valSolution[MAXNVAR];

    if (roughWall) {
      /*--- Set wall values ---*/
      su2double density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      su2double laminarViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
      su2double wallShearStress = solverContainer[FLOW_SOL]->GetWallShearStress(marker, iVertex);

      /*--- Compute non-dimensional velocity ---*/
      su2double frictionVel = sqrt(fabs(wallShearStress) / density);

      /*--- Compute roughness in wall units. ---*/
      su2double kPlus = frictionVel * roughnessHeight * density / laminarViscosity;

      /*--- Modify the omega and k to account for a rough wall. ---*/

      switch (config->GetKindRoughSSTModel()) {
        /*--- Reference 1 original Wilcox (1998). ---*/
        case RoughsstModel::WILCOX1998: {
          su2double sR = 0.0;
          if (kPlus <= 25)
            sR = pow(50 / (kPlus + EPS), 2);
          else
            sR = 100 / (kPlus + EPS);

          valSolution[0] = 0.0;
          valSolution[1] = frictionVel * frictionVel * sR / (laminarViscosity / density);
        } break;
        /*--- Reference 2 from D.C. Wilcox Turbulence Modeling for CFD (2006) ---*/
        case RoughsstModel::WILCOX2006: {
          su2double sR = 0.0;
          if (kPlus <= 5)
            sR = pow(200 / (kPlus + EPS), 2);
          else
            sR = 100 / (kPlus + EPS) + (pow(200 / (kPlus + EPS), 2) - 100 / (kPlus + EPS)) * exp(5 - kPlus);

          valSolution[0] = 0.0;
          valSolution[1] = frictionVel * frictionVel * sR / (laminarViscosity / density);
        } break;
        /*--- Knopp eddy viscosity limiter ---*/
        case RoughsstModel::LIMITER_KNOPP: {
          su2double d0 = 0.03 * roughnessHeight * min(1.0, pow((kPlus + EPS) / 30.0, 2.0 / 3.0)) *
                         min(1.0, pow((kPlus + EPS) / 45.0, 0.25)) * min(1.0, pow((kPlus + EPS) / 60, 0.25));
          valSolution[0] = (frictionVel * frictionVel / sqrt(constants[6])) * min(1.0, kPlus / 90.0);

          const su2double kappa = config->GetwallModelKappa();
          su2double beta1 = constants[4];
          valSolution[1] = min(frictionVel / (sqrt(constants[6]) * d0 * kappa),
                               60.0 * laminarViscosity / (density * beta1 * pow(wallDist, 2)));
        } break;
        /*--- Aupoix eddy viscosity limiter ---*/
        case (RoughsstModel::LIMITER_AUPOIX): {
          su2double k0Plus = (1.0 / sqrt(constants[6])) *
                             tanh((log10((kPlus + EPS) / 30.0) + 1.0 - 1.0 * tanh((kPlus + EPS) / 125.0)) *
                                  tanh((kPlus + EPS) / 125.0));
          su2double kwallPlus = max(0.0, k0Plus);
          su2double kwall = kwallPlus * frictionVel * frictionVel;

          su2double omegawallPlus = (300.0 / pow(kPlus + EPS, 2.0)) * pow(tanh(15.0 / (4.0 * kPlus)), -1.0) +
                                    (191.0 / (kPlus + EPS)) * (1.0 - exp(-kPlus / 250.0));

          valSolution[0] = kwall;
          valSolution[1] = omegawallPlus * frictionVel * frictionVel * density / laminarViscosity;
        } break;
      }
    } else {  // smooth wall
      /*--- Set wall values ---*/
      su2double density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      su2double laminarViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);

      su2double beta1 = constants[4];
      valSolution[0] = 0.0;
      valSolution[1] = 60.0 * laminarViscosity / (density * beta1 * pow(wallDist, 2));
    }

    /*--- Set the valSolution values and zero the residual ---*/
    nodes->SetSolutionOld(iPoint, valSolution);
    nodes->SetSolution(iPoint, valSolution);
    linSysRes.SetBlockZero(iPoint);

    if (implicit) {
      /*--- Change rows of the Jacobian (includes 1 in the diagonal) ---*/
      jacobian.DeleteValsRowi(iPoint, 0);
      jacobian.DeleteValsRowi(iPoint, 1);
    }
  }
  END_SU2_OMP_FOR
}

void CTurbSSTSolver::SetTurbVarsWF(CGeometry* geometry, CSolver** solverContainer, const CConfig* config,
                                   unsigned short marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- von Karman constant from boundary layer theory ---*/
  const su2double kappa = config->GetwallModelKappa();
  const su2double minYPlus = config->GetwallModelMinYPlus();
  /*--- relaxation factor for k-omega values ---*/
  const su2double relax = config->GetwallModelRelFac();

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();
    const auto iPointNeighbor = geometry->vertex[marker][iVertex]->GetNormalNeighbor();
    if (!geometry->nodes->GetDomain(iPointNeighbor)) continue;

    su2double yPlus = solverContainer[FLOW_SOL]->GetYPlus(marker, iVertex);
    su2double lamViscWall = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);

    /*--- Do not use wall model at the ipoint when y+ < "limit", use zero flux (Neumann) conditions. ---*/

    if (yPlus < minYPlus) {
      /* --- Use zero flux (Neumann) conditions, i.e. nothing has to be done. --- */
      continue;
    }

    su2double eddyVisc = solverContainer[FLOW_SOL]->GetEddyViscWall(marker, iVertex);
    su2double k = nodes->GetSolution(iPointNeighbor, 0);
    su2double omega = nodes->GetSolution(iPointNeighbor, 1);
    su2double densityWall = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
    su2double uTau = solverContainer[FLOW_SOL]->GetUTau(marker, iVertex);
    su2double y = yPlus * lamViscWall / (densityWall * uTau);

    su2double omega1 = 6.0 * lamViscWall / (0.075 * densityWall * y * y);  // eq. 19
    su2double omega0 = uTau / (sqrt(0.09) * kappa * y);                    // eq. 20
    su2double omegaNew = sqrt(omega0 * omega0 + omega1 * omega1);          // eq. 21 Nichols & Nelson
    su2double kNew = omegaNew * eddyVisc / densityWall;                    // eq. 22 Nichols & Nelson
                                                         // (is this the correct density? paper says rho and not rho_w)

    /*--- put some relaxation factor on the k-omega values ---*/
    k += relax * (kNew - k);
    omega += relax * (omegaNew - omega);

    su2double valSolution[MAXNVAR] = {k, omega};

    nodes->SetSolutionOld(iPointNeighbor, valSolution);
    nodes->SetSolution(iPoint, valSolution);

    linSysRes.SetBlockZero(iPointNeighbor);

    if (implicit) {
      /*--- includes 1 in the diagonal ---*/
      jacobian.DeleteValsRowi(iPointNeighbor, 0);
      jacobian.DeleteValsRowi(iPointNeighbor, 1);
    }
  }
}

void CTurbSSTSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                      CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCHeatFluxWall(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CTurbSSTSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                             unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto* vInlet = flowSolver->GetCharacPrimVar(marker, iVertex);

    su2double inletVars[MAXNVAR];
    if (config->GetInletProfileFromFile()) {
      /*--- Non-dimensionalize Inlet_TurbVars if Inlet-Files are used. ---*/
      inletVars[0] = inletTurbVars[marker][iVertex][0] / pow(config->GetVelocityRef(), 2);
      inletVars[1] = inletTurbVars[marker][iVertex][1] * config->GetViscosityRef() /
                     (config->GetDensityRef() * pow(config->GetVelocityRef(), 2));
    } else {
      /*--- Obtain fluid model for computing the  kine and omega to impose at the inlet boundary. ---*/
      CFluidModel* fluidModel = flowSolver->GetFluidModel();

      /*--- Obtain flow velocity vector at inlet boundary node ---*/

      const su2double* velocityInlet = &vInlet[primIdx.Velocity()];
      su2double densityInlet;
      if (config->GetKindRegime() == EnumRegime::COMPRESSIBLE) {
        densityInlet = vInlet[primIdx.Density()];
        fluidModel->SetTDStatePrho(vInlet[primIdx.Pressure()], densityInlet);
      } else {
        const su2double* scalarInlet = nullptr;
        if (config->GetKindSpeciesModel() != SpeciesModel::NONE) {
          scalarInlet = config->GetInletSpeciesVal(config->GetMarkerAllTagBound(marker));
        }
        fluidModel->SetTDStateT(vInlet[primIdx.Temperature()], scalarInlet);
        densityInlet = fluidModel->GetDensity();
      }
      const su2double laminarViscosityInlet = fluidModel->GetLaminarViscosity();
      const su2double* turbProperties = config->GetInletTurbVal(config->GetMarkerAllTagBound(marker));
      const su2double intensity = turbProperties[0];
      const su2double viscRatio = turbProperties[1];
      const su2double velMag2 = GeometryToolbox::SquaredNorm(nDim, velocityInlet);

      inletVars[0] = 3.0 / 2.0 * (velMag2 * pow(intensity, 2));
      inletVars[1] = densityInlet * inletVars[0] / (laminarViscosityInlet * viscRatio);
    }
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, inletVars[iVar]);

    SetGhostPrimitives(iVertex, vInlet);

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTurbSSTSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                              unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Neumann: the turbulent variable is copied from the interior before computing the flux. ---*/
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, nodes->GetSolution(iPoint, iVar));

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTurbSSTSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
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
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTurbSSTSolver::BCInletMixingPlane(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                        CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  /*--- The span loop below reaches a vertex of marker through GetOldVertex, which need not
   * cover every one of them, so every vertex starts skipped and only the ones actually filled
   * are cleared. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) ghostSkip[iVertex] = true;
  END_SU2_OMP_FOR

  for (auto iSpan = 0u; iSpan < nSpanWiseSections; iSpan++) {
    const auto extAverageKine = flowSolver->GetMixingState(marker, iSpan, 6);
    const auto extAverageOmega = flowSolver->GetMixingState(marker, iSpan, 7);
    const su2double valSolutionJ[] = {extAverageKine, extAverageOmega};

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(marker, iSpan); iVertex++) {
      /*--- find the node related to the vertex ---*/
      const auto iPoint = geometry->turbovertex[marker][iSpan][iVertex]->GetNode();

      /*--- using the other vertex information for retrieving some information ---*/
      const auto oldVertex = geometry->turbovertex[marker][iSpan][iVertex]->GetOldVertex();

      /*--- Index of the closest interior node ---*/
      const auto pointNormal = geometry->vertex[marker][oldVertex]->GetNormalNeighbor();

      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(oldVertex, iVar, valSolutionJ[iVar]);

      SetGhostPrimitives(oldVertex, flowSolver->GetCharacPrimVar(marker, oldVertex));

      SetGhostGeometry(geometry, marker, oldVertex);

      SetGhostDiffusionState(geometry, oldVertex, iPoint, pointNormal);

      /*--- SetBlendingFunc derives F1 from the wall distance and the viscous state, neither of
       * which a ghost point has, so its row takes the interior point's own value. ---*/
      ghostNodes->SetF1blending(oldVertex, nodes->GetF1blending(iPoint));
    }
    END_SU2_OMP_FOR
  }

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryFull(*config), marker);
}

void CTurbSSTSolver::BCInletTurbo(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                  CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  /*--- Quantities for computing the  kine and omega to impose at the inlet boundary. ---*/
  CFluidModel* fluidModel = flowSolver->GetFluidModel();

  su2double intensity = config->GetTurbulenceIntensityFreeStream();
  su2double viscRatio = config->GetTurb2LamViscRatioFreeStream();

  /*--- The span loop below reaches a vertex of marker through GetOldVertex, which need not
   * cover every one of them, so every vertex starts skipped and only the ones actually filled
   * are cleared. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) ghostSkip[iVertex] = true;
  END_SU2_OMP_FOR

  for (auto iSpan = 0u; iSpan < nSpanWiseSections; iSpan++) {
    /*--- Compute the inflow kine and omega using the span wise averge quntities---*/

    su2double rho = flowSolver->GetAverageDensity(marker, iSpan);
    su2double pressure = flowSolver->GetAveragePressure(marker, iSpan);
    su2double kine = flowSolver->GetAverageKine(marker, iSpan);

    fluidModel->SetTDStatePrho(pressure, rho);
    su2double muLam = fluidModel->GetLaminarViscosity();

    su2double velMag2 = GeometryToolbox::SquaredNorm(nDim, flowSolver->GetAverageTurboVelocity(marker, iSpan));

    su2double kineB = 3.0 / 2.0 * (velMag2 * intensity * intensity);
    su2double omegaB = rho * kine / (muLam * viscRatio);

    const su2double valSolutionJ[] = {kineB, omegaB};

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(marker, iSpan); iVertex++) {
      /*--- find the node related to the vertex ---*/
      const auto iPoint = geometry->turbovertex[marker][iSpan][iVertex]->GetNode();

      /*--- using the other vertex information for retrieving some information ---*/
      const auto oldVertex = geometry->turbovertex[marker][iSpan][iVertex]->GetOldVertex();

      /*--- Index of the closest interior node ---*/
      const auto pointNormal = geometry->vertex[marker][oldVertex]->GetNormalNeighbor();

      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(oldVertex, iVar, valSolutionJ[iVar]);

      SetGhostPrimitives(oldVertex, flowSolver->GetCharacPrimVar(marker, oldVertex));

      SetGhostGeometry(geometry, marker, oldVertex);

      SetGhostDiffusionState(geometry, oldVertex, iPoint, pointNormal);

      /*--- SetBlendingFunc derives F1 from the wall distance and the viscous state, neither of
       * which a ghost point has, so its row takes the interior point's own value. ---*/
      ghostNodes->SetF1blending(oldVertex, nodes->GetF1blending(iPoint));
    }
    END_SU2_OMP_FOR
  }

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryFull(*config), marker);
}

void CTurbSSTSolver::BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                      CConfig* config) {
  SU2_ZONE_SCOPED

  if (solverContainer[FLOW_SOL] == nullptr) return;

  const auto optConv = ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb());
  const auto optVisc = ScalarFluxOptions::BoundaryDiffusive(*config, true);

  /*--- SetBlendingFunc derives F1 from the wall distance and the viscous state, neither of which
   * a ghost point has, so its row takes the interior point's own value. ---*/
  const auto fillGhostExtras = [&](unsigned long iVertex, unsigned long iPoint) {
    ghostNodes->SetF1blending(iVertex, nodes->GetF1blending(iPoint));
  };

  DispatchScheme<CScalarFluxSST, 2>(config, [&](auto tag) {
    FluidInterfaceFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, optConv, optVisc,
                                                             fillGhostExtras);
  });
}

void CTurbSSTSolver::SetInletAtVertex(const su2double* inlet, unsigned short iMarker, unsigned long iVertex) {
  SU2_ZONE_SCOPED

  inletTurbVars[iMarker][iVertex][0] = inlet[nDim + 2 + nDim];
  inletTurbVars[iMarker][iVertex][1] = inlet[nDim + 2 + nDim + 1];
}

su2double CTurbSSTSolver::GetInletAtVertex(unsigned short iMarker, unsigned long iVertex, const CGeometry* geometry,
                                           su2double* inlet) const {
  SU2_ZONE_SCOPED
  const auto tkePosition = nDim + 2 + nDim;
  const auto omegaPosition = tkePosition + 1;
  inlet[tkePosition] = inletTurbVars[iMarker][iVertex][0];
  inlet[omegaPosition] = inletTurbVars[iMarker][iVertex][1];

  /*--- Compute boundary face area for this vertex. ---*/

  su2double normal[MAXNDIM] = {0.0};
  geometry->vertex[iMarker][iVertex]->GetNormal(normal);
  return GeometryToolbox::Norm(nDim, normal);
}

void CTurbSSTSolver::SetUniformInlet(const CConfig* config, unsigned short iMarker) {
  SU2_ZONE_SCOPED
  if (config->GetMarkerAllKindBC(iMarker) == INLET_FLOW) {
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      inletTurbVars[iMarker][iVertex][0] = GetTkeInf();
      inletTurbVars[iMarker][iVertex][1] = GetOmegaInf();
    }
  }
}

void CTurbSSTSolver::ComputeUnderRelaxationFactor(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double allowableRatio = config->GetMaxUpdateFractionSST();

  ComputeUnderRelaxationFactorHelper(solverContainer, allowableRatio);
}

void CTurbSSTSolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short) {
  /*--- The interior and the boundaries use the edge kernel of the solver, only the scheme is checked. ---*/
  switch (config->GetKindConvNumSchemeTurb()) {
    case NO_CONVECTIVE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_TURB option.", CURRENT_FUNCTION);
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the turbulence equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the source terms, with the constants of the model and the free stream values of the
   * turbulent kinetic energy and of the dissipation rate. ---*/
  const su2double kineInf = GetTkeInf(), omegaInf = GetOmegaInf();

  if (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) {
    numericsContainer.Set(SOURCE_FIRST_TERM, [&]() {
      return new CSourcePieceWiseTurbSST<CIncEulerVariable::CIndices<unsigned short>>(nDim, nVar, constants, kineInf,
                                                                                      omegaInf, config);
    });
  } else {
    numericsContainer.Set(SOURCE_FIRST_TERM, [&]() {
      return new CSourcePieceWiseTurbSST<CEulerVariable::CIndices<unsigned short>>(nDim, nVar, constants, kineInf,
                                                                                   omegaInf, config);
    });
  }
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() { return new CSourceNothing(nDim, nVar, config); });
}
