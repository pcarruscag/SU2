/*!
 * \file CRadP1Solver.cpp
 * \brief Main subroutines for solving P1 radiation problems.
 * \author Ruben Sanchez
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

#include "../../include/solvers/CRadP1Solver.hpp"
#include "../../include/variables/CRadP1Variable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

CRadP1Solver::CRadP1Solver()
    : CRadSolver(){SU2_ZONE_SCOPED

      }

      CRadP1Solver::CRadP1Solver(CGeometry * geometry, CConfig * config)
    : CRadSolver(geometry, config) {
  SU2_ZONE_SCOPED

  unsigned short iVar;
  unsigned short directDiff = config->GetDirectDiff();
  bool multizone = config->GetMultizoneProblem();

  nDim = geometry->GetnDim();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();
  nVar = 1;

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  residual = new su2double[nVar];
  solution = new su2double[nVar];

  resVisc = new su2double[nVar];

  /*--- Define some structures for locating max residuals ---*/

  residualRMS.resize(nVar, 0.0);
  residualMax.resize(nVar, 0.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- Jacobians and vector structures for implicit computations ---*/

  if (config->GetKindTimeIntSchemeRadiation() == EULER_IMPLICIT) {
    jacobianI = new su2double*[nVar];
    jacobianJ = new su2double*[nVar];
    for (iVar = 0; iVar < nVar; iVar++) {
      jacobianI[iVar] = new su2double[nVar];
      jacobianJ[iVar] = new su2double[nVar];
    }

    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (P1 radiation equation)." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);
  }

  /*--- Solution and residual vectors ---*/

  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);

  /*--- Read farfield conditions from config ---*/
  temperatureInf = config->GetTemperatureFreeStreamND();

  /*--- Initialize the secondary values for direct derivative approximations ---*/

  switch (directDiff) {
    case NO_DERIVATIVE:
    case D_DENSITY:
    case D_PRESSURE:
    case D_VISCOSITY:
    case D_MACH:
    case D_AOA:
    case D_SIDESLIP:
    case D_REYNOLDS:
    case D_TURB2LAM:
    case D_DESIGN:
      /*--- Not necessary here ---*/
      break;
    case D_TEMPERATURE:
      SU2_TYPE::SetDerivative(temperatureInf, 1.0);
      break;
    default:
      break;
  }

  SetTemperatureInf(temperatureInf);

  /*--- Initialize the BGS residuals. ---*/
  if (multizone) {
    residualBGS.resize(nVar, 1.0);
    residualMaxBGS.resize(nVar, 1.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  }

  /*--- Always instantiate and initialize the variable to a zero value. ---*/
  su2double initVal;
  switch (config->GetKindP1Init()) {
    case P1Init::ZERO:
      initVal = 0.0;
      break;
    case P1Init::TEMPERATURE:
      initVal = 4.0 * STEFAN_BOLTZMANN * pow(config->GetIncTemperatureInit(), 4.0);
      break;
    default:
      initVal = 0.0;
      break;
  }

  nodes = new CRadP1Variable(initVal, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Initialize the structure for volumetric heat source ---*/
  if (config->GetHeatSource()) {
    SetVolumetricHeatSource(geometry, config);
  }

  solverName = "RAD";
}

void CRadP1Solver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short iMesh) {
  /*--- The radiation equation is only solved on the finest mesh. ---*/
  if (iMesh != MESH_0) return;

  numericsContainer.Set(VISC_TERM, [&]() { return new CAvgGradCorrectedP1(nDim, nVar, config); });
  numericsContainer.Set(SOURCE_FIRST_TERM, [&]() { return new CSourceP1(nDim, nVar, config); });
  numericsContainer.Set(VISC_BOUND_TERM, [&]() { return new CAvgGradCorrectedP1(nDim, nVar, config); });
}

CRadP1Solver::~CRadP1Solver() {
  SU2_ZONE_SCOPED

  delete nodes;
}

void CRadP1Solver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                 unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED

  unsigned long iPoint;

  /*--- Initialize the residual vector ---*/
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    linSysRes.SetBlockZero(iPoint);
  }

  /*--- Initialize the Jacobian matrix ---*/
  jacobian.SetValZero();

  /*--- Compute the Solution gradients ---*/
  if (config->GetReconstructionGradientRequired()) {
    if (config->GetKindGradientMethodRecon() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, -1, true);
    if (config->GetKindGradientMethodRecon() == LEAST_SQUARES) SetSolutionGradientLS(geometry, config, -1, true);
    if (config->GetKindGradientMethodRecon() == WEIGHTED_LEAST_SQUARES)
      SetSolutionGradientLS(geometry, config, -1, true);
  }
  if (config->GetKindGradientMethod() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, -1);
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) SetSolutionGradientLS(geometry, config, -1);
}

void CRadP1Solver::Postprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                  unsigned short iMesh) {
  SU2_ZONE_SCOPED

  unsigned long iPoint;
  su2double energy, temperature;
  su2double sourceTerm, sourceTermDerivative;

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Retrieve the radiative energy ---*/
    energy = nodes->GetSolution(iPoint, 0);

    /*--- Retrieve temperature from the flow solver ---*/
    temperature = solverContainer[FLOW_SOL]->GetNodes()->GetTemperature(iPoint);

    /*--- Compute the divergence of the radiative flux ---*/
    sourceTerm = absorptionCoeff * (energy - 4.0 * STEFAN_BOLTZMANN * pow(temperature, 4.0));

    /*--- Compute the derivative of the source term with respect to the temperature ---*/
    sourceTermDerivative = -16.0 * absorptionCoeff * STEFAN_BOLTZMANN * pow(temperature, 3.0);

    /*--- Store the source term and its derivative ---*/
    nodes->SetRadiativeSourceTerm(iPoint, 0, sourceTerm);
    nodes->SetRadiativeSourceTerm(iPoint, 1, sourceTermDerivative);
  }
}

void CRadP1Solver::ViscousResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                   CConfig* config, unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[VISC_TERM];

  unsigned long iEdge, iPoint, jPoint;

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge ---*/

    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    /*--- Points coordinates, and normal vector ---*/

    numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(jPoint));
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Radiation variables w/o reconstruction, and its gradients ---*/

    numerics->SetRadVar(nodes->GetSolution(iPoint), nodes->GetSolution(jPoint));
    numerics->SetRadVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(jPoint));

    /*--- Compute residual, and Jacobians ---*/

    numerics->ComputeResidual(residual, jacobianI, jacobianJ, config);

    /*--- Add and subtract residual, and update Jacobian ---*/

    linSysRes.SubtractBlock(iPoint, residual);
    linSysRes.AddBlock(jPoint, residual);
    jacobian.UpdateBlocksSub(iEdge, iPoint, jPoint, jacobianI, jacobianJ);
  }
}

void CRadP1Solver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                  CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[SOURCE_FIRST_TERM];

  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Conservative variables w/o reconstruction ---*/

    numerics->SetPrimitive(solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint), nullptr);

    /*--- Radiation variables w/o reconstruction ---*/

    numerics->SetRadVar(nodes->GetSolution(iPoint), nullptr);

    /*--- Set volume ---*/

    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

    /*--- Compute the source term ---*/

    numerics->ComputeResidual(residual, jacobianI, config);

    /*--- Subtract residual and the Jacobian ---*/

    linSysRes.SubtractBlock(iPoint, residual);
    jacobian.SubtractBlock2Diag(iPoint, jacobianI);
  }

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solverContainer, numericsContainer, config, iMesh);
  }
}

void CRadP1Solver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iVar, jVar;
  unsigned long iVertex, iPoint;

  su2double theta, ibW, radiativeEnergy;
  su2double *normal, area, wallEmissivity;
  su2double radiativeHeatFlux;
  su2double twall;

  bool implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /*--- Identify the boundary by string name ---*/
  string markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Get the specified wall emissivity from config ---*/
  wallEmissivity = config->GetWallEmissivity(markerTag);

  /*--- Compute the constant for the wall theta ---*/
  theta = wallEmissivity / (2.0 * (2.0 - wallEmissivity));

  /*--- Retrieve the specified wall temperature ---*/
  twall = config->GetIsothermalTemperature(markerTag) / config->GetTemperatureRef();

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Compute dual-grid area and boundary normal ---*/
      normal = geometry->vertex[marker][iVertex]->GetNormal();

      area = GeometryToolbox::Norm(nDim, normal);

      // Weak application of the boundary condition

      /*--- Initialize the viscous residuals to zero ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        resVisc[iVar] = 0.0;
        if (implicit) {
          for (jVar = 0; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;
        }
      }

      /*--- Apply a weak boundary condition for the radiative transfer equation. ---*/

      /*--- Compute the blackbody intensity at the wall. ---*/
      ibW = 4.0 * STEFAN_BOLTZMANN * pow(twall, 4.0);

      /*--- Compute the radiative heat flux. ---*/
      radiativeEnergy = nodes->GetSolution(iPoint, 0);
      radiativeHeatFlux = theta * (ibW - radiativeEnergy);

      /*--- Compute the Viscous contribution to the residual ---*/
      resVisc[0] = radiativeHeatFlux * area;

      /*--- Apply to the residual vector ---*/
      linSysRes.SubtractBlock(iPoint, resVisc);

      /*--- Compute the Jacobian contribution. ---*/
      if (implicit) {
        jacobianI[0][0] = -theta;
        jacobian.SubtractBlock2Diag(iPoint, jacobianI);
      }
    }
  }
}

void CRadP1Solver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                              CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iVar, jVar;
  unsigned long iVertex, iPoint;

  su2double theta, ibW, radiativeEnergy;
  su2double *normal, area, wallEmissivity;
  su2double radiativeHeatFlux;
  su2double twall;

  bool implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /*--- Identify the boundary by string name ---*/
  string markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Get the specified wall emissivity from config ---*/
  wallEmissivity = config->GetWallEmissivity(markerTag);

  /*--- Compute the constant for the wall theta ---*/
  theta = wallEmissivity / (2.0 * (2.0 - wallEmissivity));

  /*--- Retrieve the specified wall temperature ---*/
  twall = GetTemperatureInf();

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Compute dual-grid area and boundary normal ---*/
      normal = geometry->vertex[marker][iVertex]->GetNormal();

      area = GeometryToolbox::Norm(nDim, normal);

      // Weak application of the boundary condition

      /*--- Initialize the viscous residuals to zero ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        resVisc[iVar] = 0.0;
        if (implicit) {
          for (jVar = 0; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;
        }
      }

      /*--- Apply a weak boundary condition for the radiative transfer equation. ---*/

      /*--- Compute the blackbody intensity at the wall. ---*/
      ibW = 4.0 * STEFAN_BOLTZMANN * pow(twall, 4.0);

      /*--- Compute the radiative heat flux. ---*/
      radiativeEnergy = nodes->GetSolution(iPoint, 0);
      radiativeHeatFlux = theta * (ibW - radiativeEnergy);

      /*--- Compute the Viscous contribution to the residual ---*/
      resVisc[0] = radiativeHeatFlux * area;

      /*--- Apply to the residual vector ---*/
      linSysRes.SubtractBlock(iPoint, resVisc);

      /*--- Compute the Jacobian contribution. ---*/
      if (implicit) {
        jacobianI[0][0] = -theta;
        jacobian.SubtractBlock2Diag(iPoint, jacobianI);
      }
    }
  }
}

void CRadP1Solver::BCMarshak(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iVar, jVar;
  unsigned long iVertex, iPoint;

  su2double theta, ibW, temperature, radiativeEnergy;
  su2double *normal, area, wallEmissivity;
  su2double radiativeHeatFlux;

  bool implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /*--- Identify the boundary by string name ---*/
  string markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Get the specified wall emissivity from config ---*/
  wallEmissivity = config->GetWallEmissivity(markerTag);

  /*--- Compute the constant for the wall theta ---*/
  theta = wallEmissivity / (2.0 * (2.0 - wallEmissivity));

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Compute dual-grid area and boundary normal ---*/
      normal = geometry->vertex[marker][iVertex]->GetNormal();

      area = GeometryToolbox::Norm(nDim, normal);

      // Weak application of the boundary condition

      /*--- Initialize the viscous residuals to zero ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        resVisc[iVar] = 0.0;
        if (implicit) {
          for (jVar = 0; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;
        }
      }

      /*--- Apply a weak boundary condition for the radiative transfer equation. ---*/

      /*--- Retrieve temperature from the flow solver ---*/
      temperature = solverContainer[FLOW_SOL]->GetNodes()->GetTemperature(iPoint);

      /*--- Compute the blackbody intensity at the wall. ---*/
      ibW = 4.0 * STEFAN_BOLTZMANN * pow(temperature, 4.0);

      /*--- Compute the radiative heat flux. ---*/
      radiativeEnergy = nodes->GetSolution(iPoint, 0);
      radiativeHeatFlux = theta * (ibW - radiativeEnergy);

      /*--- Compute the Viscous contribution to the residual ---*/
      resVisc[0] = radiativeHeatFlux * area;

      /*--- Apply to the residual vector ---*/
      linSysRes.SubtractBlock(iPoint, resVisc);

      /*--- Compute the Jacobian contribution. ---*/
      if (implicit) {
        jacobianI[0][0] = -theta;
        jacobian.SubtractBlock2Diag(iPoint, jacobianI);
      }
    }
  }
}

void CRadP1Solver::ImplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned short iVar;
  unsigned long iPoint, iterLinSol = 0;
  su2double vol;
  su2double delta;

  /*--- Set maximum residual to zero ---*/

  SetResToZero();

  /*--- Build implicit system ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Read the volume ---*/

    vol = geometry->nodes->GetVolume(iPoint);

    /*--- Modify matrix diagonal to assure diagonal dominance ---*/

    if (nodes->GetDeltaTime(iPoint) != 0.0) {
      delta = vol / nodes->GetDeltaTime(iPoint);
      jacobian.AddVal2Diag(iPoint, delta);
    } else {
      jacobian.SetVal2Diag(iPoint, 1.0);
      for (iVar = 0; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) = 0.0;
      }
    }

    /*--- Right hand side of the system (-Residual) and initial guess (x = 0) ---*/

    for (iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) = -linSysRes(iPoint, iVar);
      linSysSol(iPoint, iVar) = 0.0;
      residualRMS[iVar] += linSysRes(iPoint, iVar) * linSysRes(iPoint, iVar);
      AddResMax(iVar, fabs(linSysRes(iPoint, iVar)), geometry->nodes->GetGlobalIndex(iPoint),
                geometry->nodes->GetCoord(iPoint));
    }
  }

  /*--- Initialize residual and solution at the ghost points ---*/

  for (iPoint = nPointDomain; iPoint < nPoint; iPoint++) {
    for (iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) = 0.0;
      linSysSol(iPoint, iVar) = 0.0;
    }
  }

  /*--- Solve or smooth the linear system ---*/

  iterLinSol = system.Solve(jacobian, linSysRes, linSysSol, geometry, config);

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (iVar = 0; iVar < nVar; iVar++) {
      nodes->AddSolution(iPoint, iVar, linSysSol[iPoint * nVar + iVar]);
    }
  }

  /*--- The the number of iterations of the linear solver ---*/

  SetIterLinSolver(iterLinSol);

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Compute the root mean square residual ---*/

  SetResidualRMS(geometry, config);
}

void CRadP1Solver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                               unsigned long iteration) {
  SU2_ZONE_SCOPED

  unsigned short iMarker;
  unsigned long iEdge, iVertex, iPoint = 0, jPoint = 0;
  su2double area, vol, lambda;
  su2double globalDeltaTime = 1E6, localDeltaTime = 0.0, kV = 0.25;
  su2double cfl = config->GetCFLRad();
  su2double gammaP1 = 1.0 / (3.0 * fmax(absorptionCoeff + scatteringCoeff, EPS));
  const su2double* normal;

  /*--- Compute spectral radius based on thermal conductivity ---*/

  minDeltaTime = 1.E6;
  maxDeltaTime = 0.0;

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    nodes->SetMaxLambdaVisc(iPoint, 0.0);
  }

  /*--- Loop interior edges ---*/

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    /*--- Get the edge's normal vector to compute the edge's area ---*/
    normal = geometry->edges->GetNormal(iEdge);
    area = GeometryToolbox::Norm(nDim, normal);

    /*--- Viscous contribution ---*/

    lambda = gammaP1 * area * area;
    if (geometry->nodes->GetDomain(iPoint)) nodes->AddMaxLambdaVisc(iPoint, lambda);
    if (geometry->nodes->GetDomain(jPoint)) nodes->AddMaxLambdaVisc(jPoint, lambda);
  }

  /*--- Loop boundary edges ---*/

  for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
    for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
      /*--- Point identification, normal vector and area ---*/

      iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      normal = geometry->vertex[iMarker][iVertex]->GetNormal();
      area = GeometryToolbox::Norm(nDim, normal);

      /*--- Viscous contribution ---*/

      lambda = gammaP1 * area * area;
      if (geometry->nodes->GetDomain(iPoint)) nodes->AddMaxLambdaVisc(iPoint, lambda);
    }
  }

  /*--- Each element uses their own speed, steady state simulation ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    vol = geometry->nodes->GetVolume(iPoint);

    if (vol != 0.0) {
      /*--- Time step setting method ---*/

      localDeltaTime = cfl * kV * vol * vol / nodes->GetMaxLambdaVisc(iPoint);

      /*--- Min-Max-Logic ---*/

      globalDeltaTime = min(globalDeltaTime, localDeltaTime);
      minDeltaTime = min(minDeltaTime, localDeltaTime);
      maxDeltaTime = max(maxDeltaTime, localDeltaTime);
      if (localDeltaTime > config->GetMaxDeltaTime()) localDeltaTime = config->GetMaxDeltaTime();

      nodes->SetDeltaTime(iPoint, localDeltaTime);
    } else {
      nodes->SetDeltaTime(iPoint, 0.0);
    }
  }

  /*--- Compute the max and the min dt (in parallel) ---*/
  if (config->GetCommLevel() == COMM_FULL) {
    su2double sbufTime;
    sbufTime = minDeltaTime;
    SU2_MPI::Allreduce(&sbufTime, &minDeltaTime, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());

    sbufTime = maxDeltaTime;
    SU2_MPI::Allreduce(&sbufTime, &maxDeltaTime, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  }
}
