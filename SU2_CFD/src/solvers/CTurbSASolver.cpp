/*!
 * \file CTurbSASolver.cpp
 * \brief Main subroutines of CTurbSASolver class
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

#include "../../include/solvers/CTurbSASolver.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/numerics/turbulent/turb_sources.hpp"
#include "../../include/variables/CTurbSAVariable.hpp"
#include "../../include/variables/CFlowVariable.hpp"
#include "../../include/numerics/turbulent/turb_sa_edge_flux.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/toolboxes/random_toolbox.hpp"

CTurbSASolver::CTurbSASolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, unsigned short iMesh,
                             CFluidModel* fluidModel)
    : CTurbSolver(geometry, config, flowSolver, false) {
  SU2_ZONE_SCOPED
  unsigned long iPoint;
  su2double densityInf, viscosityInf, factorNuInf, factorNuEngine, factorNuActDisk;

  bool multizone = config->GetMultizoneProblem();

  /*--- Dimension of the problem --> dependent of the turbulent model ---*/

  nVar = 1;
  nPrimVar = 1;
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  /*--- Add Langevin equations if the Stochastic Backscatter Model is used ---*/

  if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
    nVar += 3;
    nVarGrad = nPrimVar = nVar;
  }

  /*--- Single grid simulation ---*/

  if (iMesh == MESH_0 || config->GetMGCycle() == MgCycle::FULL) {
    /*--- Define some auxiliar vector related with the residual ---*/

    residualRMS.resize(nVar, 0.0);
    residualMax.resize(nVar, 0.0);
    pointMax.resize(nVar, 0);
    pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

    /*--- Initialization of the structure of the whole Jacobian ---*/

    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (SA model)." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, reducerStrategy);
    linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
    linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
    system.SetxIsZero(true);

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

    /*--- Initialize the BGS residuals in multizone problems. ---*/
    if (multizone) {
      residualBGS.resize(nVar, 0.0);
      residualMaxBGS.resize(nVar, 0.0);
      pointMaxBGS.resize(nVar, 0);
      pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
    }
  }

  /*--- Read farfield conditions from config ---*/

  densityInf = config->GetDensityFreeStreamND();
  viscosityInf = config->GetViscosityFreeStreamND();

  /*--- factorNuInf in [3.0, 5.0] ---*/

  factorNuInf = config->GetNuFactorFreeStream();
  su2double nuTildeInf = factorNuInf * viscosityInf / densityInf;
  if (config->GetSAParsedOptions().bc) {
    nuTildeInf = 0.005 * factorNuInf * viscosityInf / densityInf;
  }

  solutionInf[0] = nuTildeInf;
  if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
    for (unsigned short iVar = 1; iVar < nVar; iVar++) {
      solutionInf[iVar] = 0.0;
    }
  }

  /*--- factorNuEngine ---*/
  factorNuEngine = config->GetNuFactorEngine();
  nuTildeEngine[0] = factorNuEngine * viscosityInf / densityInf;
  if (config->GetSAParsedOptions().bc) {
    nuTildeEngine[0] = 0.005 * factorNuEngine * viscosityInf / densityInf;
  }

  /*--- factorNuActDisk ---*/
  factorNuActDisk = config->GetNuFactorEngine();
  nuTildeActDisk[0] = factorNuActDisk * viscosityInf / densityInf;

  /*--- Eddy viscosity at infinity ---*/
  su2double ji, ji3, fv1, cv13 = 7.1 * 7.1 * 7.1;
  su2double muTInf;
  ji = nuTildeInf / viscosityInf * densityInf;
  ji3 = ji * ji * ji;
  fv1 = ji3 / (ji3 + cv13);
  muTInf = densityInf * fv1 * nuTildeInf;

  if (config->GetSAParsedOptions().version != SaOptions::NEG) {
    lowerlimit[0] = EPS;
  }

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  nodes = new CTurbSAVariable(nuTildeInf, muTInf, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Ghost states for boundary conditions, sized to the largest marker (see BoundaryFluxResidual). ---*/
  unsigned long maxMarkerVertices = 0;
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
    maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);
  ghostNodes = make_unique<CTurbSAVariable>(nuTildeInf, muTInf, maxMarkerVertices, nDim, nVar, config);

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION_EDDY);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION_EDDY);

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
   * due to arbitrary number of turbulence variables ---*/

  inletTurbVars.resize(nMarker);
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    inletTurbVars[iMarker].resize(nVertex[iMarker], nVar) = nuTildeInf;
    if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
      for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
        for (unsigned short iVar = 1; iVar < nVar; iVar++) {
          inletTurbVars[iMarker](iVertex, iVar) = 0.0;
        }
      }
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
  solverName = "SA";
}

void CTurbSASolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                  unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED
  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);)

  const auto kindHybridRANSLES = config->GetKindHybridRANSLES();

  /*--- Clear Residual and Jacobian. Upwind second order reconstruction and gradients ---*/
  CommonPreprocessing(geometry, config, output);

  if (kindHybridRANSLES != NO_HYBRIDRANSLES) {
    /*--- Set the vortex tilting coefficient at every node if required ---*/

    if (kindHybridRANSLES == SA_EDDES) {
      auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
        auto vorticity = flowNodes->GetVorticity(iPoint);
        auto primGradFlow = flowNodes->GetGradientPrimitive(iPoint);
        auto laminarViscosity = flowNodes->GetLaminarViscosity(iPoint);
        nodes->SetVortexTilting(iPoint, primGradFlow, vorticity, laminarViscosity);
      }
      END_SU2_OMP_FOR
    }

    /*--- Compute the DES length scale ---*/

    SetDESLengthScale(solverContainer, geometry, config);

    InitiateComms(geometry, config, MpiQuantities::DES_LENGTHSCALE);
    CompleteComms(geometry, config, MpiQuantities::DES_LENGTHSCALE);

    /*--- Compute source terms for Langevin equations ---*/

    bool backscatter = config->GetSBSParam().stochasticBackscatter;
    unsigned long innerIter = config->GetInnerIter();
    if (backscatter && innerIter == 0) {
      bool backscatterInBox = config->GetSBSParam().stochBackscatterInBox;
      unsigned long timeIter = config->GetTimeIter();
      unsigned long restartIter = config->GetRestartIter();
      if (backscatterInBox && timeIter == restartIter) SetBackscatterInBox(config, geometry);
      SetLangevinSourceTerms(config, geometry);
      const unsigned short maxIter = config->GetSBSParam().sbsMaxIterSmooth;
      if (maxIter > 0) SmoothLangevinSourceTerms(config, geometry);
    }
  }
}

void CTurbSASolver::Postprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const su2double cv13 = 7.1 * 7.1 * 7.1, cR1 = 0.5, roughConst = 0.03;

  const bool negSpalartAllmaras = config->GetSAParsedOptions().version == SaOptions::NEG;

  /*--- Compute eddy viscosity ---*/

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    const su2double rho = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
    const su2double mu = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);

    const su2double nu = mu / rho;
    const su2double nuHat = nodes->GetSolution(iPoint, 0);
    const su2double roughness = geometry->nodes->GetRoughnessHeight(iPoint);
    const su2double dist = geometry->nodes->GetWallDistance(iPoint) + roughConst * roughness;

    su2double ji = nuHat / nu;
    if (roughness > 1.0e-10) ji += cR1 * roughness / (dist + EPS);

    const su2double ji3 = ji * ji * ji;
    const su2double fv1 = ji3 / (ji3 + cv13);

    su2double muT = rho * fv1 * nuHat;

    if (negSpalartAllmaras && nuHat < 0) muT = 0.0;

    nodes->SetmuT(iPoint, muT);
  }
  END_SU2_OMP_FOR

  /*--- Compute turbulence index ---*/
  if (config->GetKindTransModel() != TurbTransModel::NONE || config->GetSAParsedOptions().bc) {
    auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

    for (auto iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetViscousWall(iMarker)) {
        SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
        for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

          if (geometry->nodes->GetDomain(iPoint)) {
            const auto jPoint = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

            su2double frictionVelocity = 0.0;
            /*--- Formulation varies for 2D and 3D problems: in 3D the friction velocity is assumed to be sqrt(mu *
            |Omega|) (provided by the reference paper https://doi.org/10.2514/6.1992-439), whereas in 2D we have to use
            the standard definition sqrt(c_f / rho) since Omega = 0.  ---*/
            if (nDim == 2) {
              su2double shearStress = 0.0;
              for (auto iDim = 0u; iDim < nDim; iDim++) {
                shearStress += pow(solverContainer[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, iDim), 2.0);
              }
              shearStress = sqrt(shearStress);

              frictionVelocity = sqrt(shearStress / flowNodes->GetDensity(iPoint));
            } else {
              su2double vorticityMag = max(GeometryToolbox::Norm(3, flowNodes->GetVorticity(iPoint)), 1e-12);
              frictionVelocity = sqrt(flowNodes->GetLaminarViscosity(iPoint) * vorticityMag);
            }

            const su2double wallDist = geometry->nodes->GetWallDistance(jPoint);
            const su2double derivative = nodes->GetSolution(jPoint, 0) / wallDist;
            const su2double turbulenceIndex = derivative / (frictionVelocity * 0.41);

            nodes->SetTurbIndex(iPoint, turbulenceIndex);
          }
        }
        END_SU2_OMP_FOR
      }
    }
  }

  AD::EndNoSharedReading();
}

void CTurbSASolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics**, CConfig* config,
                                   unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const auto opt =
      ScalarFluxOptions::Interior(*config, config->GetBoundedTurb(), config->GetUseAccurateTurbJacobians());

  /*--- nVar is 1, or 4 with the three Langevin equations of stochastic backscatter. ---*/
  DispatchScheme<CScalarFluxSA, 1, 4>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt);
  });
}

void CTurbSASolver::BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                 const ScalarFluxOptions& opt, unsigned short valMarker) {
  DispatchScheme<CScalarFluxSA, 1, 4>(config, [&](auto tag) {
    BoundaryFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, opt, valMarker);
  });
}

void CTurbSASolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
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

void CTurbSASolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                   CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  bool axisymmetric = config->GetAxisymmetric();

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  const bool transitionBC = config->GetSAParsedOptions().bc;

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solverContainer[FLOW_SOL]->GetNodes());

  /*--- Pick one numerics object per thread. ---*/
  auto* numerics = numericsContainer[SOURCE_FIRST_TERM + omp_get_thread_num() * MAX_TERMS];

  AD::StartNoSharedReading();

  /*--- Loop over all points. ---*/

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Conservative variables w/o reconstruction ---*/

    numerics->SetPrimitive(flowNodes->GetPrimitive(iPoint), nullptr);

    /*--- Gradient of the primitive and conservative variables ---*/

    numerics->SetPrimVarGradient(flowNodes->GetGradientPrimitive(iPoint), nullptr);

    /*--- Set vorticity and strain rate magnitude ---*/

    numerics->SetVorticity(flowNodes->GetVorticity(iPoint), nullptr);

    numerics->SetStrainMag(flowNodes->GetStrainMag(iPoint), 0.0);

    /*--- Turbulent variables w/o reconstruction, and its gradient ---*/

    numerics->SetScalarVar(nodes->GetSolution(iPoint), nullptr);
    numerics->SetScalarVarGradient(nodes->GetGradient(iPoint), nullptr);

    /*--- Set volume ---*/

    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

    /*--- Get Hybrid RANS/LES Type and set the appropriate wall distance ---*/

    if (config->GetKindHybridRANSLES() == NO_HYBRIDRANSLES) {
      /*--- For the SA model, wall roughness is accounted by modifying the computed wall distance
       *                              d_new = d + 0.03 k_s
       *    where k_s is the equivalent sand grain roughness height that is specified in cfg file.
       *    For smooth walls, wall roughness is zero and computed wall distance remains the same. */

      su2double modifiedWallDistance = geometry->nodes->GetWallDistance(iPoint);

      modifiedWallDistance += 0.03 * geometry->nodes->GetRoughnessHeight(iPoint);

      /*--- Set distance to the surface ---*/

      numerics->SetDistance(modifiedWallDistance, 0.0);

      /*--- Set the roughness of the closest wall. ---*/

      numerics->SetRoughness(geometry->nodes->GetRoughnessHeight(iPoint), 0.0);

    } else {
      /*--- Set DES length scale ---*/

      numerics->SetDistance(nodes->GetDESLengthScale(iPoint), 0.0);

      /*--- Compute source terms in Langevin equations (Stochastic Basckscatter Model) ---*/

      if (config->GetSBSParam().stochasticBackscatter) {
        for (unsigned short iDim = 0; iDim < nDim; iDim++)
          numerics->SetStochSource(nodes->GetLangevinSourceTerms(iPoint, iDim), iDim);
        numerics->SetLESMode(nodes->GetLESMode(iPoint), 0.0);
        numerics->SetSbsInBoxSensor(nodes->GetSbsInBox(iPoint));
      }
    }

    /*--- Effective Intermittency ---*/

    if (config->GetKindTransModel() != TurbTransModel::NONE) {
      numerics->SetIntermittencyEff(solverContainer[TRANS_SOL]->GetNodes()->GetIntermittencyEff(iPoint));
      numerics->SetIntermittency(solverContainer[TRANS_SOL]->GetNodes()->GetSolution(iPoint, 0));
    }

    if (axisymmetric) {
      /*--- Set y coordinate ---*/
      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));
    }

    /*--- Compute the source term ---*/

    auto valResidual = numerics->ComputeResidual(config);

    /*--- Store the intermittency ---*/

    if (transitionBC || config->GetKindTransModel() != TurbTransModel::NONE) {
      nodes->SetIntermittency(iPoint, numerics->GetIntermittencyEff());
    }

    /*--- Subtract valResidual and the Jacobian ---*/

    linSysRes.SubtractBlock(iPoint, valResidual);

    if (implicit) jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
  }
  END_SU2_OMP_FOR

  if (harmonicBalance) {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
      su2double volume = geometry->nodes->GetVolume(iPoint);

      /*--- Access stored harmonic balance source term ---*/

      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        su2double source = nodes->GetHarmonicBalanceSource(iPoint, iVar);
        linSysRes(iPoint, iVar) += source * volume;
      }
    }
    END_SU2_OMP_FOR
  }

  AD::EndNoSharedReading();

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, numericsContainer, config, iMesh);
  }
}

void CTurbSASolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                   CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- Evaluate nu tilde at the closest point to the surface using the wall functions. ---*/

  if (config->GetWallFunctions()) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(SetTurbVarsWF(geometry, solverContainer, config, marker);)
    return;
  }

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  string markerTag = config->GetMarkerAllTagBound(marker);
  WallType wallType;
  su2double roughnessHeight;
  tie(wallType, roughnessHeight) = config->GetWallRoughnessProperties(markerTag);
  roughnessHeight = max(roughnessHeight, EPS);

  /*--- The dirichlet condition is used only without wall function, otherwise the
   convergence is compromised as we are providing nu tilde values for the
   first point of the wall  ---*/

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    if (wallType == WallType::SMOOTH) {
      for (auto iVar = 0u; iVar < nVar; iVar++) nodes->SetSolutionOld(iPoint, iVar, 0.0);

      linSysRes.SetBlockZero(iPoint);

      /*--- Includes 1 in the diagonal ---*/

      if (implicit) jacobian.DeleteValsRowi(iPoint, 0);
      continue;
    }

    /*--- For rough walls, the boundary condition is given by
     * (\frac{\partial \nu}{\partial n})_wall = \frac{\nu}{0.03*k_s}
     * where \nu is the solution variable, $n$ is the wall normal direction
     * and k_s is the equivalent sand grain roughness specified. ---*/

    /*--- Compute dual-grid area and boundary normal ---*/
    su2double normal[MAXNDIM] = {0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++) normal[iDim] = -geometry->vertex[marker][iVertex]->GetNormal(iDim);

    su2double area = GeometryToolbox::Norm(nDim, normal);

    /*--- Get laminar_viscosity and density ---*/
    su2double sigma = 2.0 / 3.0;
    su2double laminarViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
    su2double density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
    su2double nuLam = laminarViscosity / density;

    su2double denom = sigma * 0.03 * roughnessHeight;
    su2double coeff = (nuLam + nodes->GetSolution(iPoint, 0)) / denom;

    su2double resWall = area * coeff * nodes->GetSolution(iPoint, 0);
    linSysRes(iPoint, 0) -= resWall;

    su2double jacWall = area * (coeff + nodes->GetSolution(iPoint, 0) / denom);
    if (implicit) jacobian.AddVal2Diag(iPoint, 0, -jacWall);
  }
  END_SU2_OMP_FOR
}

void CTurbSASolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                     CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCHeatFluxWall(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CTurbSASolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                            unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];
  CFluidModel* fluidModel = flowSolver->GetFluidModel();
  const su2double* turbProperties = config->GetInletTurbVal(config->GetMarkerAllTagBound(marker));
  const su2double nuFactor = turbProperties[0];
  const su2double* scalarInlet = config->GetKindSpeciesModel() != SpeciesModel::NONE
                                     ? config->GetInletSpeciesVal(config->GetMarkerAllTagBound(marker))
                                     : nullptr;

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    su2double nuTilde = inletTurbVars[marker][iVertex][0];
    const auto* vInlet = flowSolver->GetCharacPrimVar(marker, iVertex);

    /*--- Non-dimensionalize Inlet_TurbVars if Inlet-Files are used. ---*/
    if (config->GetInletProfileFromFile()) {
      nuTilde *= config->GetDensityRef() / config->GetViscosityRef();
    } else {
      /*--- Fluid model evaluation of the inlet nu tilde. ---*/
      su2double densityInlet;
      if (config->GetKindRegime() == EnumRegime::COMPRESSIBLE) {
        densityInlet = vInlet[primIdx.Density()];
        fluidModel->SetTDStatePrho(vInlet[primIdx.Pressure()], densityInlet);
      } else {
        fluidModel->SetTDStateT(vInlet[primIdx.Temperature()], scalarInlet);
        densityInlet = fluidModel->GetDensity();
      }
      const su2double laminarViscosityInlet = fluidModel->GetLaminarViscosity();
      nuTilde = nuFactor * laminarViscosityInlet / densityInlet;
      if (config->GetSAParsedOptions().bc) nuTilde *= 0.005;
    }
    ghostNodes->SetSolution(iVertex, 0, nuTilde);

    SetGhostPrimitives(iVertex, vInlet);

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTurbSASolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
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

void CTurbSASolver::BCEngineInflow(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                   CConfig* config, unsigned short marker) {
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

void CTurbSASolver::BCEngineExhaust(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                    CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Prescribed turbulent state for an inflow. ---*/
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, nuTildeEngine[iVar]);

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));

    SetGhostGeometry(geometry, marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTurbSASolver::BCActDiskInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                   CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCActDisk(geometry, solverContainer, convNumerics, viscNumerics, config, marker, true);
}

void CTurbSASolver::BCActDiskOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCActDisk(geometry, solverContainer, convNumerics, viscNumerics, config, marker, false);
}

void CTurbSASolver::BCActDisk(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*, CConfig* config,
                              unsigned short marker, bool inletSurface) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();
    const auto globalIndexDonor = flowSolver->GetDonorGlobalIndex(marker, iVertex);
    const auto globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

    /*--- No flux at a vertex whose donor is the point itself. ---*/
    if (globalIndex == globalIndexDonor) {
      ghostSkip[iVertex] = true;
      continue;
    }

    /*--- Normal vector for this vertex (negate for outward convention) ---*/

    su2double normal[MAXNDIM] = {0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++) normal[iDim] = -geometry->vertex[marker][iVertex]->GetNormal(iDim);

    su2double area = GeometryToolbox::Norm(nDim, normal);

    su2double unitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

    const auto* vDomain = flowSolver->GetNodes()->GetPrimitive(iPoint);

    /*--- Check the flow direction. Project the flow into the normal to the inlet face ---*/

    su2double vn = GeometryToolbox::DotProduct(nDim, &vDomain[1], unitNormal);

    bool reverseFlow = false;
    if ((inletSurface) && (vn < 0.0)) {
      reverseFlow = true;
    }
    if ((!inletSurface) && (vn > 0.0)) {
      reverseFlow = true;
    }

    /*--- No flux at all if there is a reverse flow, Euler b.c. for the direct problem. ---*/

    if (reverseFlow) {
      ghostSkip[iVertex] = true;
      continue;
    }

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(marker, iVertex));

    /*--- Inflow analysis (interior extrapolation, a Neumann BC) or outflow analysis
     * (prescribed for an inflow), depending on which side marker is. ReverseFlow is always
     * false here (the other case returned above), so this reduces to inletSurface. ---*/

    if (inletSurface) {
      for (auto iVar = 0u; iVar < nVar; iVar++)
        ghostNodes->SetSolution(iVertex, iVar, nodes->GetSolution(iPoint, iVar));
    } else {
      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, nuTildeActDisk[iVar]);
    }

    for (auto iDim = 0u; iDim < nDim; iDim++) ghostNormal(iVertex, iDim) = normal[iDim];

    ghostSkip[iVertex] = false;
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solverContainer, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb()), marker);
}

void CTurbSASolver::BCInletMixingPlane(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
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
    su2double extAverageNu[MAXNVAR] = {0.0};
    extAverageNu[0] = flowSolver->GetMixingState(marker, iSpan, 5);

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(marker, iSpan); iVertex++) {
      /*--- find the node related to the vertex ---*/
      const auto iPoint = geometry->turbovertex[marker][iSpan][iVertex]->GetNode();

      /*--- using the other vertex information for retrieving some information ---*/
      const auto oldVertex = geometry->turbovertex[marker][iSpan][iVertex]->GetOldVertex();

      /*--- Index of the closest interior node ---*/
      const auto pointNormal = geometry->vertex[marker][oldVertex]->GetNormalNeighbor();

      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(oldVertex, iVar, extAverageNu[iVar]);

      SetGhostPrimitives(oldVertex, flowSolver->GetCharacPrimVar(marker, oldVertex));

      SetGhostGeometry(geometry, marker, oldVertex);

      SetGhostDiffusionState(geometry, oldVertex, iPoint, pointNormal);
    }
    END_SU2_OMP_FOR
  }

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryFull(*config), marker);
}

void CTurbSASolver::BCInletTurbo(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                 CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solverContainer[FLOW_SOL];
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  CFluidModel* fluidModel = flowSolver->GetFluidModel();

  su2double factorNuInf = config->GetNuFactorFreeStream();

  /*--- The span loop below reaches a vertex of marker through GetOldVertex, which need not
   * cover every one of them, so every vertex starts skipped and only the ones actually filled
   * are cleared. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) ghostSkip[iVertex] = true;
  END_SU2_OMP_FOR

  /*--- Loop over all the spans on this boundary marker ---*/
  for (auto iSpan = 0; iSpan < nSpanWiseSections; iSpan++) {
    su2double rho = flowSolver->GetAverageDensity(marker, iSpan);
    su2double pressure = flowSolver->GetAveragePressure(marker, iSpan);

    fluidModel->SetTDStatePrho(pressure, rho);
    su2double muLam = fluidModel->GetLaminarViscosity();

    su2double nuTilde[MAXNVAR] = {0.0};
    nuTilde[0] = factorNuInf * muLam / rho;

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(marker, iSpan); iVertex++) {
      /*--- find the node related to the vertex ---*/
      const auto iPoint = geometry->turbovertex[marker][iSpan][iVertex]->GetNode();

      /*--- using the other vertex information for retrieving some information ---*/
      const auto oldVertex = geometry->turbovertex[marker][iSpan][iVertex]->GetOldVertex();

      /*--- Index of the closest interior node ---*/
      const auto pointNormal = geometry->vertex[marker][oldVertex]->GetNormalNeighbor();

      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(oldVertex, iVar, nuTilde[iVar]);

      SetGhostPrimitives(oldVertex, flowSolver->GetCharacPrimVar(marker, oldVertex));

      SetGhostGeometry(geometry, marker, oldVertex);

      SetGhostDiffusionState(geometry, oldVertex, iPoint, pointNormal);
    }
    END_SU2_OMP_FOR
  }

  BoundaryFlux(geometry, solverContainer, config, ScalarFluxOptions::BoundaryFull(*config), marker);
}

void CTurbSASolver::BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics*, CNumerics*,
                                     CConfig* config) {
  SU2_ZONE_SCOPED

  if (solverContainer[FLOW_SOL] == nullptr) return;

  const auto optConv = ScalarFluxOptions::BoundaryConvective(*config, config->GetBoundedTurb());
  const auto optVisc = ScalarFluxOptions::BoundaryDiffusive(*config, true);

  /*--- SA's diffusion coefficients read no auxiliary ghost field. ---*/
  const auto fillGhostExtras = [](unsigned long, unsigned long) {};

  DispatchScheme<CScalarFluxSA, 1, 4>(config, [&](auto tag) {
    FluidInterfaceFluxResidual<typename decltype(tag)::type>(geometry, solverContainer, config, optConv, optVisc,
                                                             fillGhostExtras);
  });
}

void CTurbSASolver::SetTurbVarsWF(CGeometry* geometry, CSolver** solverContainer, const CConfig* config,
                                  unsigned short marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- We use a very high max nr of iterations, but we only need this the first couple of iterations ---*/
  const unsigned short maxIter = config->GetwallModelMaxIter();

  /* --- tolerance has LARGE impact on convergence, do not increase this value! --- */
  const su2double tol = 1e-12;

  /*--- Typical constants from boundary layer theory ---*/

  const su2double cv13 = 7.1 * 7.1 * 7.1;

  CVariable* flowNodes = solverContainer[FLOW_SOL]->GetNodes();

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();
    const auto iPointNeighbor = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPointNeighbor)) {
      su2double yPlus = solverContainer[FLOW_SOL]->GetYPlus(marker, iVertex);

      /*--- Do not use wall model at the ipoint when y+ < "limit" ---*/

      if (yPlus < config->GetwallModelMinYPlus()) continue;

      su2double lamViscNormal = flowNodes->GetLaminarViscosity(iPointNeighbor);
      su2double densityNormal = flowNodes->GetDensity(iPointNeighbor);
      su2double kinViscNormal = lamViscNormal / densityNormal;

      su2double eddyVisc = solverContainer[FLOW_SOL]->GetEddyViscWall(marker, iVertex);

      /*--- Solve for the new value of nu_tilde given the eddy viscosity and using a Newton method.
       * f(nuTil2) = nuTil2^4 - nu_t*(nuTil2^3 + cv1^3*nu^3) has a single positive root, which is larger than nu_t,
       * and f is increasing and convex for nuTil2 > nu_t, so the iteration converges from any start >= nu_t.
       * Start from the value imposed at the previous iteration, not from the wall node: with wall functions the
       * wall value is free and tends to zero (f' = 0) or below, e.g. after a restart without wall functions. ---*/

      const su2double nuTilStart = max(nodes->GetSolution(iPointNeighbor, 0), eddyVisc / densityNormal);
      su2double nuTil2 = 0.0;
      su2double nuTilOld = nuTilStart;

      unsigned short counter = 0;
      su2double diff = 1.0;
      su2double relax = config->GetwallModelRelFac();
      while (diff > tol) {
        // note the error in Nichols and Nelson
        su2double func =
            pow(nuTilOld, 4) - (eddyVisc / densityNormal) * (pow(nuTilOld, 3) + pow(kinViscNormal, 3) * cv13);
        su2double funcPrim = 4.0 * pow(nuTilOld, 3) - 3.0 * (eddyVisc / densityNormal) * pow(nuTilOld, 2);

        // damped Newton method
        nuTil2 = nuTilOld - relax * (func / funcPrim);

        diff = fabs(nuTil2 - nuTilOld);
        nuTilOld = nuTil2;

        // sometimes we get negative values when the solution has not converged yet, we just reset the nu_tilde in that
        // case.
        if (nuTilOld < tol) {
          relax /= 2.0;
          nuTilOld = nuTilStart / relax;
        }

        counter++;
        if (counter > maxIter) break;
      }

      su2double nuTil[MAXNVAR] = {0.0};
      nuTil[0] = nuTil2;
      nodes->SetSolutionOld(iPointNeighbor, nuTil);
      linSysRes.SetBlockZero(iPointNeighbor);

      /*--- includes 1 in the diagonal ---*/

      if (implicit) jacobian.DeleteValsRowi(iPointNeighbor, 0);
    }
  }
}

void CTurbSASolver::SetDESLengthScale(CSolver** solver, CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const auto kindHybridRANSLES = config->GetKindHybridRANSLES();

  const su2double constDES = config->GetConstDES();

  const su2double fwStar = 0.424, cv13 = pow(7.1, 3), k2 = pow(0.41, 2);
  const su2double cb1 = 0.1355, ct3 = 1.2, ct4 = 0.5;
  const su2double sigma = 2. / 3., cb2 = 0.622, fMax = 1.0, fMin = 0.1, a1 = 0.15, a2 = 0.3;

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solver[FLOW_SOL]->GetNodes());

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    const auto coordI = geometry->nodes->GetCoord(iPoint);
    const auto nNeigh = geometry->nodes->GetnPoint(iPoint);
    const auto wallDistance = geometry->nodes->GetWallDistance(iPoint);
    const auto velocityGrad = flowNodes->GetVelocityGradient(iPoint);
    const auto vorticity = flowNodes->GetVorticity(iPoint);
    const auto density = flowNodes->GetDensity(iPoint);
    const auto laminarViscosity = flowNodes->GetLaminarViscosity(iPoint);
    const auto eddyViscosity = nodes->GetmuT(iPoint);
    const su2double kinematicViscosity = laminarViscosity / density;
    const su2double kinematicViscosityTurb = eddyViscosity / density;

    su2double uijuij = 0.0;
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      for (auto jDim = 0u; jDim < nDim; jDim++) {
        uijuij += pow(velocityGrad[iDim][jDim], 2);
      }
    }
    uijuij = sqrt(fabs(uijuij));
    uijuij = max(uijuij, 1e-10);

    /*--- Low Reynolds number correction term ---*/

    const su2double nuHat = nodes->GetSolution(iPoint, 0);
    const su2double ji = nuHat / kinematicViscosity;
    const su2double ji2 = ji * ji;
    const su2double ji3 = ji * ji * ji;
    const su2double fv1 = ji3 / (ji3 + cv13);
    const su2double fv2 = 1.0 - ji / (1.0 + ji * fv1);
    const su2double ft2 = ct3 * exp(-ct4 * ji2);
    const su2double cw1 = cb1 / k2 + (1.0 + cb2) / sigma;

    su2double psi2 = (1.0 - (cb1 / (cw1 * k2 * fwStar)) * (ft2 + (1.0 - ft2) * fv2)) / (fv1 * max(1.0e-10, 1.0 - ft2));
    psi2 = min(100.0, psi2);

    su2double lengthScale = 0.0, lesSensor = 0.0;

    const su2double lesFilterWidth = config->GetLESFilterWidth();

    switch (kindHybridRANSLES) {
      case SA_DES: {
        /*--- Original Detached Eddy Simulation (DES97)
        Spalart
        1997
        ---*/

        su2double maxDelta = geometry->nodes->GetMaxLength(iPoint);
        if (lesFilterWidth > 0.0) {
          maxDelta = lesFilterWidth;
        }
        const su2double distDES = constDES * maxDelta;
        lengthScale = min(distDES, wallDistance);
        lesSensor = (wallDistance <= distDES) ? 0.0 : 1.0;

        if (config->GetEnforceLES()) {
          lengthScale = distDES;
          lesSensor = 1.0;
        }

        break;
      }
      case SA_DDES: {
        /*--- A New Version of Detached-eddy Simulation, Resistant to Ambiguous Grid Densities.
         Spalart et al.
         Theoretical and Computational Fluid Dynamics - 2006
         ---*/

        su2double maxDelta = geometry->nodes->GetMaxLength(iPoint);
        if (lesFilterWidth > 0.0) {
          maxDelta = lesFilterWidth;
        }

        const su2double rD = (kinematicViscosityTurb + kinematicViscosity) / (uijuij * k2 * pow(wallDistance, 2.0));
        const su2double fD = 1.0 - tanh(pow(8.0 * rD, 3.0));

        const su2double distDES = constDES * maxDelta;
        lengthScale = wallDistance - fD * max(0.0, (wallDistance - distDES));
        lesSensor = (wallDistance <= distDES) ? 0.0 : fD;

        if (config->GetEnforceLES()) {
          lengthScale = distDES;
          lesSensor = 1.0;
        }

        break;
      }
      case SA_ZDES: {
        /*--- Recent improvements in the Zonal Detached Eddy Simulation (ZDES) formulation.
         Deck
         Theoretical and Computational Fluid Dynamics - 2012
         ---*/

        const su2double deltaDDES = geometry->nodes->GetMaxLength(iPoint);

        su2double delta[MAXNDIM] = {}, ratioOmega[MAXNDIM] = {};

        for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
          const auto coordJ = geometry->nodes->GetCoord(jPoint);
          for (auto iDim = 0u; iDim < nDim; iDim++) {
            const su2double deltaAux = abs(coordJ[iDim] - coordI[iDim]);
            delta[iDim] = max(delta[iDim], deltaAux);
          }
        }

        const su2double omega = GeometryToolbox::Norm(3, vorticity);

        for (auto iDim = 0u; iDim < 3; iDim++) {
          ratioOmega[iDim] = vorticity[iDim] / omega;
        }

        su2double maxDelta =
            sqrt(pow(ratioOmega[0], 2) * delta[1] * delta[2] + pow(ratioOmega[1], 2) * delta[0] * delta[2] +
                 pow(ratioOmega[2], 2) * delta[0] * delta[1]);

        const su2double rD = (kinematicViscosityTurb + kinematicViscosity) / (uijuij * k2 * pow(wallDistance, 2.0));
        const su2double fD = 1.0 - tanh(pow(8.0 * rD, 3.0));

        if (fD < 0.99) {
          maxDelta = deltaDDES;
        }

        if (lesFilterWidth > 0.0) {
          maxDelta = lesFilterWidth;
        }
        const su2double distDES = constDES * maxDelta;
        lengthScale = wallDistance - fD * max(0.0, (wallDistance - distDES));
        lesSensor = (wallDistance <= distDES) ? 0.0 : fD;

        if (config->GetEnforceLES()) {
          lengthScale = distDES;
          lesSensor = 1.0;
        }

        break;
      }
      case SA_EDDES: {
        /*--- An Enhanced Version of DES with Rapid Transition from RANS to LES in Separated Flows.
         Shur et al.
         Flow Turbulence Combust - 2015
         ---*/

        su2double vortexTiltingMeasure = nodes->GetVortexTilting(iPoint);

        const su2double omega = GeometryToolbox::Norm(3, vorticity);

        su2double ratioOmega[MAXNDIM] = {};

        for (auto iDim = 0; iDim < 3; iDim++) {
          ratioOmega[iDim] = vorticity[iDim] / omega;
        }

        const su2double deltaDDES = geometry->nodes->GetMaxLength(iPoint);

        su2double lnMax = 0.0;
        for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
          const auto coordJ = geometry->nodes->GetCoord(jPoint);
          su2double delta[MAXNDIM] = {};
          for (auto iDim = 0u; iDim < nDim; iDim++) {
            delta[iDim] = fabs(coordJ[iDim] - coordI[iDim]);
          }
          su2double ln[3];
          ln[0] = delta[1] * ratioOmega[2] - delta[2] * ratioOmega[1];
          ln[1] = delta[2] * ratioOmega[0] - delta[0] * ratioOmega[2];
          ln[2] = delta[0] * ratioOmega[1] - delta[1] * ratioOmega[0];
          const su2double auxLn = sqrt(ln[0] * ln[0] + ln[1] * ln[1] + ln[2] * ln[2]);
          lnMax = max(lnMax, auxLn);
          vortexTiltingMeasure += nodes->GetVortexTilting(jPoint);
        }
        vortexTiltingMeasure /= (nNeigh + 1);

        const su2double fKh = max(fMin, min(fMax, fMin + ((fMax - fMin) / (a2 - a1)) * (vortexTiltingMeasure - a1)));

        const su2double rD = (kinematicViscosityTurb + kinematicViscosity) / (uijuij * k2 * pow(wallDistance, 2.0));
        const su2double fD = 1.0 - tanh(pow(8.0 * rD, 3.0));

        su2double maxDelta = (lnMax / sqrt(3.0)) * fKh;
        if (fD < 0.999) {
          maxDelta = deltaDDES;
        }

        if (lesFilterWidth > 0.0) {
          maxDelta = lesFilterWidth;
        }
        const su2double distDES = constDES * maxDelta;
        lengthScale = wallDistance - fD * max(0.0, (wallDistance - distDES));
        lesSensor = (wallDistance <= distDES) ? 0.0 : fD;

        if (config->GetEnforceLES()) {
          lengthScale = distDES;
          lesSensor = 1.0;
        }

        break;
      }
    }

    nodes->SetDESLengthScale(iPoint, lengthScale);
    nodes->SetLESMode(iPoint, lesSensor);
  }
  END_SU2_OMP_FOR
}

void CTurbSASolver::SetBackscatterInBox(CConfig* config, CGeometry* geometry) {
  SU2_ZONE_SCOPED

  auto sbsBoxBounds = config->GetSBSParam().stochBackscatterBoxBounds;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    const auto coord = geometry->nodes->GetCoord(iPoint);
    bool outOfBoxX = (coord[0] < sbsBoxBounds[0] || coord[0] > sbsBoxBounds[1]);
    bool outOfBoxY = (coord[1] < sbsBoxBounds[2] || coord[1] > sbsBoxBounds[3]);
    bool outOfBoxZ = (coord[2] < sbsBoxBounds[4] || coord[2] > sbsBoxBounds[5]);
    bool outOfBox = (outOfBoxX || outOfBoxY || outOfBoxZ);
    nodes->SetSbsInBox(iPoint, outOfBox ? 0 : 1);
  }
  END_SU2_OMP_FOR
}

void CTurbSASolver::SetLangevinSourceTerms(CConfig* config, CGeometry* geometry) {
  SU2_ZONE_SCOPED

  const su2double threshold = config->GetSBSParam().stochFdThreshold;
  const su2double dummySource = 1e3;
  unsigned long timeIter = config->GetTimeIter();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    unsigned long iPointGlobal = geometry->nodes->GetGlobalIndex(iPoint);
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      su2double lesSensor = nodes->GetLESMode(iPoint);
      su2double inBoxSensor = nodes->GetSbsInBox(iPoint);
      bool insideBox = (inBoxSensor == 1);
      if (lesSensor > threshold && insideBox) {
        su2double rnd = RandomToolbox::GetNormal(iPointGlobal, iDim, timeIter);
        nodes->SetLangevinSourceTermsOld(iPoint, iDim, rnd);
        nodes->SetLangevinSourceTerms(iPoint, iDim, rnd);
      } else {
        nodes->SetLangevinSourceTermsOld(iPoint, iDim, dummySource);
        nodes->SetLangevinSourceTerms(iPoint, iDim, 0.0);
      }
    }
  }
  END_SU2_OMP_FOR

  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (unsigned long iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      unsigned long iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          nodes->SetLangevinSourceTermsOld(iPoint, iDim, dummySource);
          nodes->SetLangevinSourceTerms(iPoint, iDim, 0.0);
        }
      }
    }
    END_SU2_OMP_FOR
  }

  InitiateComms(geometry, config, MpiQuantities::STOCH_SOURCE_LANG);
  CompleteComms(geometry, config, MpiQuantities::STOCH_SOURCE_LANG);
}

void CTurbSASolver::SmoothLangevinSourceTerms(CConfig* config, CGeometry* geometry) {
  SU2_ZONE_SCOPED

  static su2double globalResNorm;
  static unsigned long globalNPointLES;
  static std::array<su2double, 6> globalChecks;

  const su2double lesFilterWidth = config->GetLESFilterWidth();
  const su2double cDelta = config->GetSBSParam().sbsCdelta;
  const unsigned short maxIter = config->GetSBSParam().sbsMaxIterSmooth;
  const su2double tol = -5.0;
  const su2double sourceLim = 3.0;
  const su2double omega = 0.8;
  unsigned long timeIter = config->GetTimeIter();
  unsigned long restartIter = config->GetRestartIter();

  /*--- Start SOR algorithm for the Laplacian smoothing. ---*/

  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    for (unsigned short iter = 0; iter < maxIter; iter++) {
      /*--- MPI communication. ---*/

      InitiateComms(geometry, config, MpiQuantities::STOCH_SOURCE_LANG);
      CompleteComms(geometry, config, MpiQuantities::STOCH_SOURCE_LANG);

      su2double localResNorm = 0.0;
      unsigned long localNPointLES = 0;

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        su2double sourceIOld = nodes->GetLangevinSourceTermsOld(iPoint, iDim);
        if (sourceIOld > 3.0 * sourceLim) continue;
        localNPointLES += 1;
        su2double maxDelta = geometry->nodes->GetMaxLength(iPoint);
        if (lesFilterWidth > 0.0) maxDelta = lesFilterWidth;
        su2double b2 = cDelta * pow(maxDelta, 2);
        su2double volumeIPoint = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);
        su2double sourceI = nodes->GetLangevinSourceTerms(iPoint, iDim);
        auto coordI = geometry->nodes->GetCoord(iPoint);

        /*--- Assemble system matrix. ---*/

        su2double diag = 1.0;
        su2double sum = 0.0;
        for (unsigned short iNode = 0; iNode < geometry->nodes->GetnPoint(iPoint); iNode++) {
          auto jPoint = geometry->nodes->GetPoint(iPoint, iNode);
          auto coordJ = geometry->nodes->GetCoord(jPoint);
          auto iEdge = geometry->nodes->GetEdge(iPoint, iNode);
          auto* normal = geometry->edges->GetNormal(iEdge);
          su2double area = GeometryToolbox::Norm(nDim, normal);
          su2double dxIj = GeometryToolbox::Distance(nDim, coordI, coordJ);
          su2double sourceJ = nodes->GetLangevinSourceTerms(jPoint, iDim);
          su2double aIj = area / volumeIPoint * b2 / dxIj;
          diag += aIj;
          sum += aIj * sourceJ;
        }

        /*--- Update the solution. ---*/

        su2double sourceTmp = (sourceIOld + sum) / diag;
        localResNorm += pow(omega * (sourceTmp - sourceI), 2);
        sourceI = (1.0 - omega) * sourceI + omega * sourceTmp;
        nodes->SetLangevinSourceTerms(iPoint, iDim, sourceI);
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS

      /*--- Stop integration if residual drops below tolerance. ---*/

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        SU2_MPI::Allreduce(&localNPointLES, &globalNPointLES, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&localResNorm, &globalResNorm, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        globalResNorm = (globalNPointLES == 0) ? su2double(0.0) : sqrt(globalResNorm / globalNPointLES);
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS

      SU2_OMP_MASTER
      if (rank == MASTER_NODE) {
        if (iter == 0) {
          cout << "\nResidual of Laplacian smoothing along dimension " << iDim + 1
               << "\n---------------------------------"
               << "\n   Iter       RMS Residual"
               << "\n---------------------------------" << endl;
        }
        if (iter % 10 == 0) {
          cout << "  " << std::setw(5) << iter << "       " << std::setw(12) << std::fixed << std::setprecision(6)
               << log10(globalResNorm) << endl;
        }
      }
      END_SU2_OMP_MASTER

      if (log10(globalResNorm) < tol || iter == maxIter - 1) {
        SU2_OMP_MASTER
        if (rank == MASTER_NODE) {
          cout << "  " << std::setw(5) << iter << "       " << std::setw(12) << std::fixed << ::setprecision(6)
               << log10(globalResNorm) << endl;
          cout << "---------------------------------" << endl;
        }
        END_SU2_OMP_MASTER

        /*--- Scale source terms for variance preservation. ---*/

        su2double meanCheckOld = 0.0, varCheckOld = 0.0;
        su2double meanCheckNew = 0.0, varCheckNew = 0.0;
        su2double meanCheckNotSmoothed = 0.0, varCheckNotSmoothed = 0.0;

        SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
        for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
          su2double sourceNotSmoothed = nodes->GetLangevinSourceTermsOld(iPoint, iDim);
          if (sourceNotSmoothed > 3.0 * sourceLim) continue;
          su2double source = nodes->GetLangevinSourceTerms(iPoint, iDim);
          meanCheckOld += source;
          varCheckOld += pow(source, 2);
          meanCheckNotSmoothed += sourceNotSmoothed;
          varCheckNotSmoothed += pow(sourceNotSmoothed, 2);
          su2double integral = 0.0;
          if (timeIter == restartIter) {
            su2double maxDelta = geometry->nodes->GetMaxLength(iPoint);
            if (lesFilterWidth > 0.0) maxDelta = lesFilterWidth;
            su2double b2 = cDelta * pow(maxDelta, 2);
            auto coordI = geometry->nodes->GetCoord(iPoint);
            su2double maxDeltaVec[MAXNDIM] = {0.0};
            su2double maxDelta2Tmp = 0.0;
            for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
              auto coordJ = geometry->nodes->GetCoord(jPoint);
              su2double dist2Ij = GeometryToolbox::SquaredDistance(nDim, coordJ, coordI);
              if (dist2Ij > maxDelta2Tmp) {
                maxDelta2Tmp = dist2Ij;
                GeometryToolbox::Distance(nDim, coordJ, coordI, maxDeltaVec);
              }
            }
            su2double maxDistIjNormal = 0.0;
            for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
              auto coordJ = geometry->nodes->GetCoord(jPoint);
              su2double distIjVec[MAXNDIM] = {0.0};
              GeometryToolbox::Distance(nDim, coordJ, coordI, distIjVec);
              su2double dist2Ij = GeometryToolbox::SquaredNorm(nDim, distIjVec);
              su2double distIjParallel = GeometryToolbox::DotProduct(nDim, distIjVec, maxDeltaVec);
              distIjParallel /= maxDelta;
              su2double distIjNormal = sqrt(max(dist2Ij - pow(distIjParallel, 2), 0.0));
              maxDistIjNormal = max(maxDistIjNormal, distIjNormal);
            }
            su2double dI = maxDelta;
            su2double dJ = maxDistIjNormal;
            su2double dK = geometry->nodes->GetVolume(iPoint) / (dI * dJ);
            su2double dI2 = dI * dI;
            su2double dJ2 = dJ * dJ;
            su2double dK2 = dK * dK;
            su2double bI = b2 / dI2;
            su2double bJ = b2 / dJ2;
            su2double bK = b2 / dK2;
            integral = RandomToolbox::GetBesselIntegral(bI, bJ, bK);
            nodes->SetBesselIntegral(iPoint, integral);
          } else {
            integral = nodes->GetBesselIntegral(iPoint);
          }
          su2double scaleFactor = 1.0 / sqrt(max(integral, 1e-10));
          source *= scaleFactor;
          if (source < -sourceLim || source > sourceLim) source = 0.0;
          meanCheckNew += source;
          varCheckNew += pow(source, 2);
          nodes->SetLangevinSourceTerms(iPoint, iDim, source);
        }
        END_SU2_OMP_FOR

        SU2_OMP_SAFE_GLOBAL_ACCESS(globalChecks = {0, 0, 0, 0, 0, 0};)

        AtomicAdd(meanCheckOld, globalChecks[0]);
        AtomicAdd(varCheckOld, globalChecks[1]);
        AtomicAdd(meanCheckNotSmoothed, globalChecks[2]);
        AtomicAdd(varCheckNotSmoothed, globalChecks[3]);
        AtomicAdd(meanCheckNew, globalChecks[4]);
        AtomicAdd(varCheckNew, globalChecks[5]);

        BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
          auto tmp = globalChecks;
          SU2_MPI::Allreduce(tmp.data(), globalChecks.data(), tmp.size(), MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        }
        END_SU2_OMP_SAFE_GLOBAL_ACCESS

        const auto invDenom = 1.0 / max(globalNPointLES, 1ul);
        meanCheckNew = globalChecks[4] * invDenom;

        SU2_OMP_FOR_STAT(omp_chunk_size)
        for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
          su2double sourceNotSmoothed = nodes->GetLangevinSourceTermsOld(iPoint, iDim);
          su2double source = nodes->GetLangevinSourceTerms(iPoint, iDim);
          if (sourceNotSmoothed > 3.0 * sourceLim) continue;
          nodes->SetLangevinSourceTerms(iPoint, iDim, source - meanCheckNew);
        }
        END_SU2_OMP_FOR

        SU2_OMP_MASTER
        if (rank == MASTER_NODE && config->GetSBSParam().stochSourceDiagnostics) {
          meanCheckOld = globalChecks[0] * invDenom;
          varCheckOld = globalChecks[1] * invDenom - pow(meanCheckOld, 2);
          meanCheckNotSmoothed = globalChecks[2] * invDenom;
          varCheckNotSmoothed = globalChecks[3] * invDenom - pow(meanCheckNotSmoothed, 2);
          varCheckNew = globalChecks[5] * invDenom - pow(meanCheckNew, 2);

          cout << "Mean of stochastic source term in Langevin equations:";
          cout << "\n   Uncorrelated            --> " << meanCheckNotSmoothed;
          cout << "\n   Smoothed before scaling --> " << meanCheckOld;
          cout << "\n   Smoothed after scaling  --> " << meanCheckNew
               << " (subtracted from stochastic field to guarantee zero mean)";
          cout << "\nVariance of stochastic source term in Langevin equations:";
          cout << "\n   Uncorrelated            --> " << varCheckNotSmoothed;
          cout << "\n   Smoothed before scaling --> " << varCheckOld;
          cout << "\n   Smoothed after scaling  --> " << varCheckNew << '\n' << endl;
        }
        END_SU2_OMP_MASTER

        /*--- Converged or maximum number of iterations reached. ---*/
        break;
      }
    }
  }
}

void CTurbSASolver::SetInletAtVertex(const su2double* inlet, unsigned short iMarker, unsigned long iVertex) {
  SU2_ZONE_SCOPED

  inletTurbVars[iMarker][iVertex][0] = inlet[nDim + 2 + nDim];
}

su2double CTurbSASolver::GetInletAtVertex(unsigned short iMarker, unsigned long iVertex, const CGeometry* geometry,
                                          su2double* inlet) const {
  SU2_ZONE_SCOPED
  const auto position = nDim + 2 + nDim;
  inlet[position] = inletTurbVars[iMarker][iVertex][0];

  /*--- Compute boundary face area for this vertex. ---*/

  su2double normal[MAXNDIM] = {0.0};
  geometry->vertex[iMarker][iVertex]->GetNormal(normal);
  return GeometryToolbox::Norm(nDim, normal);
}

void CTurbSASolver::SetUniformInlet(const CConfig* config, unsigned short iMarker) {
  SU2_ZONE_SCOPED
  if (config->GetMarkerAllKindBC(iMarker) == INLET_FLOW) {
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      inletTurbVars[iMarker][iVertex][0] = GetNuTildeInf();
    }
  }
}

void CTurbSASolver::ComputeUnderRelaxationFactor(CSolver** solverContainer, const CConfig* config) {
  SU2_ZONE_SCOPED

  /* Apply the turbulent under-relaxation to the SA variants. The
   SA_NEG model is more robust due to allowing for negative nu_tilde,
   so the under-relaxation is not applied to that variant. */

  if (config->GetSAParsedOptions().version == SaOptions::NEG || config->GetSBSParam().stochasticBackscatter) return;

  /* Loop over the solution update given by relaxing the linear
   system for this nonlinear iteration. */

  const su2double allowableRatio = config->GetMaxUpdateFractionSA();

  ComputeUnderRelaxationFactorHelper(solverContainer, allowableRatio);
}

void CTurbSASolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short) {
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

  /*--- Definition of the source terms. ---*/
  if (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) {
    numericsContainer.Set(SOURCE_FIRST_TERM,
                          [&]() { return SAFactory<CIncEulerVariable::CIndices<unsigned short>>(nDim, config); });
  } else {
    numericsContainer.Set(SOURCE_FIRST_TERM,
                          [&]() { return SAFactory<CEulerVariable::CIndices<unsigned short>>(nDim, config); });
  }
  numericsContainer.Set(SOURCE_SECOND_TERM, [&]() { return new CSourceNothing(nDim, nVar, config); });
}
