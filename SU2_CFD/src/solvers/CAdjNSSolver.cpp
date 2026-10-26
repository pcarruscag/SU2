/*!
 * \file CAdjNSSolver.cpp
 * \brief Main subroutines for solving Navier-Stokes adjoint problems.
 * \author F. Palacios, T. Economon, H. Kline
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

#include "../../include/solvers/CAdjNSSolver.hpp"
#include "../../include/variables/CAdjNSVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

CAdjNSSolver::CAdjNSSolver() : CAdjEulerSolver() {}

CAdjNSSolver::CAdjNSSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh) : CAdjEulerSolver() {
  SU2_ZONE_SCOPED
  unsigned long iPoint, iVertex;
  string textLine, meshFilename;
  unsigned short iDim, iVar, iMarker;
  ifstream restartFile;
  string filename, adjExt;

  adjoint = true;

  su2double refArea = config->GetRefArea();
  su2double refDensity = config->GetDensityFreeStreamND();
  su2double gasConstant = config->GetGasConstantND();
  su2double machMotion = config->GetMachMotion();
  su2double *normal = nullptr, myAreaMonitored;
  su2double refVel2, mach2Vel, weightObjFunc, factor;
  su2double* velocityInf;

  string markerTag, monitoringTag;
  unsigned short iMarkerMonitoring, jMarker, objFunc;
  bool gridMovement = config->GetGridMovement();
  bool restart = config->GetRestart();

  /*--- Norm heat flux objective test ---*/
  pnorm = 1.0;
  if (config->GetKindObjFunc() == MAXIMUM_HEATFLUX) pnorm = 8.0;  // Matches MaxNorm defined in solver_direct_mean.

  /*--- Set the gamma value ---*/

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  /*--- Define geometry constants in the solver structure ---*/

  nDim = geometry->GetnDim();
  nMarker = config->GetnMarkerAll();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  nVar = nDim + 2;

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  residualRMS.resize(nVar, 0.0);
  residualMax.resize(nVar, 0.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- Define some auxiliary arrays related to the residual ---*/

  residual = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) residual[iVar] = 0.0;
  residualI = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) residualI[iVar] = 0.0;
  residualJ = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) residualJ[iVar] = 0.0;
  resConvI = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) resConvI[iVar] = 0.0;
  resViscI = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) resViscI[iVar] = 0.0;
  resConvJ = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) resConvJ[iVar] = 0.0;
  resViscJ = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) resViscJ[iVar] = 0.0;

  /*--- Define some auxiliary arrays related to the solution ---*/

  solution = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) solution[iVar] = 0.0;
  solutionI = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) solutionI[iVar] = 0.0;
  solutionJ = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) solutionJ[iVar] = 0.0;

  /*--- Define some auxiliary arrays related to the flow solution ---*/

  flowPrimVarI = new su2double[nDim + 7];
  for (iVar = 0; iVar < nDim + 7; iVar++) flowPrimVarI[iVar] = 0.0;
  flowPrimVarJ = new su2double[nDim + 7];
  for (iVar = 0; iVar < nDim + 7; iVar++) flowPrimVarJ[iVar] = 0.0;

  /*--- Define some auxiliary vectors related to the geometry ---*/

  auxVector = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) auxVector[iDim] = 0.0;
  vectorI = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) vectorI[iDim] = 0.0;
  vectorJ = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) vectorJ[iDim] = 0.0;

  /*--- Point to point Jacobians. These are always defined because
   they are also used for sensitivity calculations. ---*/

  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }

  /*--- Solution and residual vectors ---*/

  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);

  /*--- Jacobians and vector structures for implicit computations ---*/

  if (config->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT) {
    jacobianIi = new su2double*[nVar];
    jacobianIj = new su2double*[nVar];
    jacobianJi = new su2double*[nVar];
    jacobianJj = new su2double*[nVar];
    for (iVar = 0; iVar < nVar; iVar++) {
      jacobianIi[iVar] = new su2double[nVar];
      jacobianIj[iVar] = new su2double[nVar];
      jacobianJi[iVar] = new su2double[nVar];
      jacobianJj[iVar] = new su2double[nVar];
    }
    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (Adjoint N-S). MG level: " << iMesh << "." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);

  } else {
    if (rank == MASTER_NODE)
      cout << "Explicit scheme. No Jacobian structure (Adjoint N-S). MG level: " << iMesh << "." << endl;
  }

  /*--- Sensitivity definition and coefficient on all markers ---*/
  cSensitivity = new su2double*[nMarker];
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    cSensitivity[iMarker] = new su2double[geometry->nVertex[iMarker]];
  }

  /*--- Store the value of the characteristic primitive variables at the boundaries ---*/

  donorAdjVar.resize(nMarker);
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    donorAdjVar[iMarker].resize(geometry->nVertex[iMarker]);
    for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      donorAdjVar[iMarker][iVertex].resize(nVar, 0.0);
    }
  }

  /*--- Store the value of the characteristic primitive variables at the boundaries ---*/

  donorGlobalIndex.resize(nMarker);
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    donorGlobalIndex[iMarker].resize(geometry->nVertex[iMarker], 0);
  }

  sensGeo = new su2double[nMarker];
  sensMach = new su2double[nMarker];
  sensAoA = new su2double[nMarker];
  sensPress = new su2double[nMarker];
  sensTemp = new su2double[nMarker];
  sensBPress = new su2double[nMarker];

  /*--- Initialize sensitivities to zero ---*/
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    sensGeo[iMarker] = 0.0;
    sensMach[iMarker] = 0.0;
    sensAoA[iMarker] = 0.0;
    sensPress[iMarker] = 0.0;
    sensTemp[iMarker] = 0.0;
    sensBPress[iMarker] = 0.0;
    for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) cSensitivity[iMarker][iVertex] = 0.0;
  }

  /*--- Initialize the adjoint variables to zero (infinity state) ---*/
  psiRhoInf = 0.0;
  if ((config->GetKindObjFunc() == TOTAL_HEATFLUX) || (config->GetKindObjFunc() == MAXIMUM_HEATFLUX) ||
      (config->GetKindObjFunc() == INVERSE_DESIGN_HEATFLUX))
    psiEInf = 1.0;
  else
    psiEInf = 0.0;
  phiInf = new su2double[nDim];
  phiInf[0] = 0.0;
  phiInf[1] = 0.0;
  if (nDim == 3) phiInf[2] = 0.0;

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  nodes = new CAdjNSVariable(psiRhoInf, phiInf, psiEInf, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Read the restart metadata. ---*/

  if (restart && (iMesh == MESH_0)) {
    meshFilename = config->GetSolutionAdjFileName();
    filename = config->GetObjFuncExtension(meshFilename);
    //    Read_SU2_Restart_Metadata(geometry, config, true, filename);
  }

  /*--- Calculate area monitored for area-averaged-outflow-quantity-based objectives ---*/
  myAreaMonitored = 0.0;
  for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    if (config->GetKindObjFunc(iMarkerMonitoring) == SURFACE_TOTAL_PRESSURE ||
        config->GetKindObjFunc(iMarkerMonitoring) == SURFACE_STATIC_PRESSURE) {
      monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
      /*-- Find the marker index ---*/
      iMarker = 0;
      for (jMarker = 0; jMarker < config->GetnMarkerAll(); jMarker++) {
        markerTag = config->GetMarkerAllTagBound(jMarker);
        if (markerTag == monitoringTag) {
          iMarker = jMarker;
          for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
            iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
            if (geometry->nodes->GetDomain(iPoint)) {
              normal = geometry->vertex[iMarker][iVertex]->GetNormal();
              myAreaMonitored += GeometryToolbox::Norm(nDim, normal);
            }
          }
          break;
        }
      }
    }
  }

#ifdef HAVE_MPI
  areaMonitored = 0.0;
  SU2_MPI::Allreduce(&myAreaMonitored, &areaMonitored, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
#else
  areaMonitored = myAreaMonitored;
#endif

  if (config->GetnObj() > 1 && iMesh == MESH_0) {
    if (gridMovement) {
      mach2Vel = sqrt(gamma * gasConstant * config->GetTemperatureFreeStreamND());
      refVel2 = (machMotion * mach2Vel) * (machMotion * mach2Vel);
    } else {
      velocityInf = config->GetVelocityFreeStreamND();
      refVel2 = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) refVel2 += velocityInf[iDim] * velocityInf[iDim];
    }

    /*--- Objective scaling: a factor must be applied to certain objectives ---*/
    for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
      weightObjFunc = config->GetWeightObjFunc(iMarkerMonitoring);

      factor = 1.0 / (0.5 * refDensity * refArea * refVel2);

      objFunc = config->GetKindObjFunc(iMarkerMonitoring);
      if ((objFunc == INVERSE_DESIGN_HEATFLUX) || (objFunc == TOTAL_HEATFLUX) || (objFunc == MAXIMUM_HEATFLUX) ||
          (objFunc == SURFACE_MASSFLOW))
        factor = 1.0;

      if ((objFunc == SURFACE_TOTAL_PRESSURE) || (objFunc == SURFACE_STATIC_PRESSURE)) factor = 1.0 / areaMonitored;

      weightObjFunc = weightObjFunc * factor;
      config->SetWeightObjFunc(iMarkerMonitoring, weightObjFunc);
    }
  }

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);
}

CAdjNSSolver::~CAdjNSSolver() = default;

void CAdjNSSolver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                               unsigned long iteration) {
  SU2_ZONE_SCOPED

  /*--- Use the flow solution to update the time step
   *    The time step depends on the characteristic velocity, which is the same
   *    for the adjoint and flow solutions, albeit in the opposite direction. ---*/
  solverContainer[FLOW_SOL]->SetTimeStep(geometry, solverContainer, config, iMesh, iteration);
}

void CAdjNSSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                 unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, nonPhysicalPoints = 0;
  su2double sharpEdgeDistance;
  bool physical = true;

  /*--- Retrieve information about the spatial and temporal integration for the
   adjoint equations (note that the flow problem may use different methods). ---*/

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool limiter = (config->GetKindSlopeLimitAdjFlow() != LIMITER::NONE);
  bool centerJst = (config->GetKindCenteredAdjFlow() == CENTERED::JST);
  bool fixedCl = config->GetFixedCLMode();
  bool evalDofDcx = config->GetEvalDOFDCX();

  /*--- Update the objective function coefficient to guarantee zero gradient. ---*/

  if (fixedCl && evalDofDcx) {
    SetFarfieldAoA(geometry, solverContainer, config, iMesh, output);
  }

  /*--- Residual initialization ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Get the distance form a sharp edge ---*/

    sharpEdgeDistance = geometry->nodes->GetSharpEdgeDistance(iPoint);

    /*--- Set the primitive variables compressible
     adjoint variables ---*/

    physical = nodes->SetPrimVar(iPoint, sharpEdgeDistance, false, config);

    /* Check for non-realizable states for reporting. */

    if (!physical) nonPhysicalPoints++;

    /*--- Initialize the convective residual vector ---*/

    if (!output) linSysRes.SetBlockZero(iPoint);
  }

  /*--- Compute gradients adj for solution reconstruction and viscous term ---*/

  if (config->GetReconstructionGradientRequired()) {
    if (config->GetKindGradientMethodRecon() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, 1, true);
    if (config->GetKindGradientMethodRecon() == LEAST_SQUARES) SetSolutionGradientLS(geometry, config, 1, true);
    if (config->GetKindGradientMethodRecon() == WEIGHTED_LEAST_SQUARES)
      SetSolutionGradientLS(geometry, config, 1, true);
  }
  if (config->GetKindGradientMethod() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, 1);
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) SetSolutionGradientLS(geometry, config, 1);

  /*--- Limiter computation (upwind reconstruction) ---*/

  if (limiter && !output) SetSolutionLimiter(geometry, config);

  /*--- Compute gradients adj for viscous term coupling ---*/

  if ((config->GetKindSolver() == MainSolver::ADJ_RANS) && (!config->GetFrozenViscCont())) {
    if (config->GetKindGradientMethod() == GREEN_GAUSS)
      solverContainer[ADJTURB_SOL]->SetSolutionGradientGG(geometry, config, 1);
    if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES)
      solverContainer[ADJTURB_SOL]->SetSolutionGradientLS(geometry, config, 1);
  }

  /*--- Artificial dissipation for centered schemes ---*/

  if (centerJst && (iMesh == MESH_0)) {
    SetCenteredDissipationSensor(geometry, config);
    SetUndividedLaplacian(geometry, config);
  }

  /*--- Initialize the Jacobian for implicit integration ---*/

  if (implicit) jacobian.SetValZero();

  /*--- Error message ---*/

  if (config->GetCommLevel() == COMM_FULL) {
#ifdef HAVE_MPI
    unsigned long myErrorCounter = nonPhysicalPoints;
    nonPhysicalPoints = 0;
    SU2_MPI::Allreduce(&myErrorCounter, &nonPhysicalPoints, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
#endif
    if (iMesh == MESH_0) config->SetNonphysicalPoints(nonPhysicalPoints);
  }
}

void CAdjNSSolver::ViscousResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                   CConfig* config, unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[VISC_TERM];

  unsigned long iPoint, jPoint, iEdge;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge, coordinates and normal vector---*/

    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(jPoint));
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Primitive variables w/o reconstruction and adjoint variables w/o reconstruction---*/

    numerics->SetPrimitive(solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint),
                           solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(jPoint));

    numerics->SetAdjointVar(nodes->GetSolution(iPoint), nodes->GetSolution(jPoint));

    /*--- Gradient and limiter of Adjoint Variables ---*/

    numerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(jPoint));

    /*--- Compute residual ---*/

    numerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

    /*--- Update adjoint viscous residual ---*/

    linSysRes.SubtractBlock(iPoint, residualI);
    linSysRes.AddBlock(jPoint, residualJ);

    if (implicit) {
      jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      jacobian.SubtractBlock(iPoint, jPoint, jacobianIj);
      jacobian.AddBlock(jPoint, iPoint, jacobianJi);
      jacobian.AddBlock2Diag(jPoint, jacobianJj);
    }
  }
}

void CAdjNSSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                  CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[SOURCE_FIRST_TERM];
  CNumerics* secondNumerics = numericsContainer[SOURCE_SECOND_TERM];

  unsigned long iPoint, jPoint, iEdge;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool rotatingFrame = config->GetRotatingFrame();

  /*--- Loop over all the points, note that we are supposing that primitive and
   adjoint gradients have been computed previously ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Primitive variables w/o reconstruction, and its gradient ---*/

    numerics->SetPrimitive(solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint), nullptr);

    numerics->SetPrimVarGradient(solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint), nullptr);

    /*--- Gradient of adjoint variables ---*/

    numerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nullptr);

    /*--- Set volume ---*/

    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

    /*--- If turbulence computation we must add some coupling terms to the NS adjoint eq. ---*/

    if ((config->GetKindSolver() == MainSolver::ADJ_RANS) && (!config->GetFrozenViscCont())) {
      /*--- Turbulent variables w/o reconstruction and its gradient ---*/

      numerics->SetScalarVar(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint), nullptr);

      numerics->SetScalarVarGradient(solverContainer[TURB_SOL]->GetNodes()->GetGradient(iPoint), nullptr);

      /*--- Turbulent adjoint variables w/o reconstruction and its gradient ---*/

      numerics->SetTurbAdjointVar(solverContainer[ADJTURB_SOL]->GetNodes()->GetSolution(iPoint), nullptr);

      numerics->SetTurbAdjointGradient(solverContainer[ADJTURB_SOL]->GetNodes()->GetGradient(iPoint), nullptr);

      /*--- Set distance to the surface ---*/

      numerics->SetDistance(geometry->nodes->GetWallDistance(iPoint), 0.0);
    }

    /*--- Compute residual ---*/

    numerics->ComputeResidual(residual, config);

    /*--- Add to the residual ---*/

    linSysRes.AddBlock(iPoint, residual);
  }

  /*--- If turbulence computation we must add some coupling terms to the NS adjoint eq. ---*/

  if ((config->GetKindSolver() == MainSolver::ADJ_RANS) && (!config->GetFrozenViscCont())) {
    for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
      /*--- Points in edge, and normal vector ---*/

      iPoint = geometry->edges->GetNode(iEdge, 0);
      jPoint = geometry->edges->GetNode(iEdge, 1);
      secondNumerics->SetNormal(geometry->edges->GetNormal(iEdge));

      /*--- Conservative variables w/o reconstruction ---*/

      secondNumerics->SetConservative(solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint),
                                      solverContainer[FLOW_SOL]->GetNodes()->GetSolution(jPoint));

      /*--- Gradient of primitive variables w/o reconstruction ---*/

      secondNumerics->SetPrimVarGradient(solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint),
                                         solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(jPoint));

      /*--- Viscosity ---*/

      secondNumerics->SetLaminarViscosity(solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint),
                                          solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(jPoint));

      /*--- Turbulent variables w/o reconstruction ---*/

      secondNumerics->SetScalarVar(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint),
                                   solverContainer[TURB_SOL]->GetNodes()->GetSolution(jPoint));

      /*--- Turbulent adjoint variables w/o reconstruction ---*/

      secondNumerics->SetTurbAdjointVar(solverContainer[ADJTURB_SOL]->GetNodes()->GetSolution(iPoint),
                                        solverContainer[ADJTURB_SOL]->GetNodes()->GetSolution(jPoint));

      /*--- Set distance to the surface ---*/

      secondNumerics->SetDistance(geometry->nodes->GetWallDistance(iPoint), geometry->nodes->GetWallDistance(jPoint));

      /*--- Update adjoint viscous residual ---*/

      secondNumerics->ComputeResidual(residual, config);

      linSysRes.AddBlock(iPoint, residual);
      linSysRes.SubtractBlock(jPoint, residual);
    }
  }

  // WARNING: The rotating frame source term has been placed in the second
  // source term container since the section below is commented. This needs a
  // permanent fix asap!

  if (rotatingFrame) {
    /*--- Loop over all points ---*/
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      /*--- Load the adjoint variables ---*/
      secondNumerics->SetAdjointVar(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/
      secondNumerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the adjoint rotating frame source residual ---*/
      secondNumerics->ComputeResidual(residual, jacobianI, config);

      /*--- Add the source residual to the total ---*/
      linSysRes.AddBlock(iPoint, residual);

      /*--- Add the implicit Jacobian contribution ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, jacobianI);
    }
  }
}

void CAdjNSSolver::ViscousSensitivity(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                      CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint;
  unsigned short iDim, jDim, iMarker, iPos, jPos;
  su2double *d = nullptr, divPhi, *normal = nullptr, area, normalGradPsi5, normalGradT, sigmaPartial,
            laminarViscosity = 0.0, heatFluxFactor, tempSens = 0.0, *psi = nullptr, *u = nullptr, enthalpy, gradPsi5V,
            psi5TauPartial, psi5TauGradVel, sourceV1, density, pressure = 0.0, divVel, valTurbKe, vartheta,
            varthetaPartial, psi5PDivVel, omega[3], rhoV[3] = {0.0, 0.0, 0.0}, crossProduct[3], r, ru, rv, rw, rE, p, t,
            dpDr, dpDru, dpDrv, dpDrw, dpDrE, dHDr, dHDru, dHDrv, dHDrw, dHDrE, h, capD[3][3], dd[3], machInf, eps,
            scale = 1.0, refVel2, refDensity, mach2Vel, *velocityInf, factor;

  auto* uSens = new su2double[nVar];
  auto* unitNormal = new su2double[nDim];
  auto* normalGradVel = new su2double[nDim];
  auto* tangDerivPsi5 = new su2double[nDim];
  auto* tangDerivT = new su2double[nDim];
  auto** sigma = new su2double*[nDim];

  for (iDim = 0; iDim < nDim; iDim++) sigma[iDim] = new su2double[nDim];

  auto* normalGradGridvel = new su2double[nDim];
  auto* normalGradVUx = new su2double[nDim];
  auto** sigmaPsi5v = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) sigmaPsi5v[iDim] = new su2double[nDim];
  auto** tau = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) tau[iDim] = new su2double[nDim];
  auto* velocity = new su2double[nDim];

  bool rotatingFrame = config->GetRotatingFrame();
  bool gridMovement = config->GetGridMovement();
  su2double refArea = config->GetRefArea();
  su2double machMotion = config->GetMachMotion();
  unsigned short objFunc = config->GetKindObjFunc();
  su2double gasConstant = config->GetGasConstantND();

  if (config->GetSystemMeasurements() == US)
    scale = 1.0 / 12.0;
  else
    scale = 1.0;

  /*--- Compute non-dimensional factor. For dynamic meshes, use the motion Mach
   number as a reference value for computing the force coefficients.
   Otherwise, use the freestream values,
   which is the standard convention. ---*/

  if (gridMovement) {
    mach2Vel = sqrt(gamma * gasConstant * config->GetTemperatureFreeStreamND());
    refVel2 = (machMotion * mach2Vel) * (machMotion * mach2Vel);
  } else {
    velocityInf = config->GetVelocityFreeStreamND();
    refVel2 = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) refVel2 += velocityInf[iDim] * velocityInf[iDim];
  }

  refDensity = config->GetDensityFreeStreamND();

  factor = 1.0;
  /*-- For multi-objective problems these scaling factors are applied before solution ---*/
  if (config->GetnObj() == 1) {
    factor = 1.0 / (0.5 * refDensity * refArea * refVel2);

    if ((objFunc == INVERSE_DESIGN_HEATFLUX) || (objFunc == TOTAL_HEATFLUX) || (objFunc == MAXIMUM_HEATFLUX) ||
        (objFunc == SURFACE_MASSFLOW))
      factor = 1.0;

    if ((objFunc == SURFACE_TOTAL_PRESSURE) || (objFunc == SURFACE_STATIC_PRESSURE)) factor = 1.0 / areaMonitored;
  }

  /*--- Compute gradient of the grid velocity, if applicable ---*/

  if (gridMovement) SetGridVelGradient(geometry, config);

  totalSensGeo = 0.0;
  totalSensMach = 0.0;
  totalSensAoA = 0.0;
  totalSensPress = 0.0;
  totalSensTemp = 0.0;

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    sensGeo[iMarker] = 0.0;

    if ((config->GetMarkerAllKindBC(iMarker) == HEAT_FLUX) || (config->GetMarkerAllKindBC(iMarker) == ISOTHERMAL)) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          const auto psiVarGrad = nodes->GetGradient(iPoint);
          const auto primVarGrad = solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint);

          laminarViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);

          heatFluxFactor = solverContainer[FLOW_SOL]->GetNodes()->GetThermalConductivity(iPoint);

          /*--- Compute face area and the unit normal to the surface ---*/

          normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          area = GeometryToolbox::Norm(nDim, normal);
          for (iDim = 0; iDim < nDim; iDim++) {
            unitNormal[iDim] = normal[iDim] / area;
          }

          /*--- Compute the sensitivity related to the temperature ---*/

          normalGradPsi5 = 0.0;
          normalGradT = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            normalGradPsi5 += psiVarGrad[nVar - 1][iDim] * unitNormal[iDim];
            normalGradT += primVarGrad[0][iDim] * unitNormal[iDim];
          }

          tempSens = 0.0;
          if (config->GetMarkerAllKindBC(iMarker) == HEAT_FLUX) {
            /*--- Heat Flux Term: tempSens = (\partial_tg \psi_5)\cdot (k \partial_tg t) ---*/

            for (iDim = 0; iDim < nDim; iDim++) {
              tangDerivPsi5[iDim] = psiVarGrad[nVar - 1][iDim] - normalGradPsi5 * unitNormal[iDim];
              tangDerivT[iDim] = primVarGrad[0][iDim] - normalGradT * unitNormal[iDim];
            }
            for (iDim = 0; iDim < nDim; iDim++) tempSens += heatFluxFactor * tangDerivPsi5[iDim] * tangDerivT[iDim];

          } else if (config->GetMarkerAllKindBC(iMarker) == ISOTHERMAL) {
            /*--- Isothermal Term: tempSens = - k * \partial_n(\psi_5) * \partial_n(t) ---*/

            tempSens = -heatFluxFactor * normalGradPsi5 * normalGradT;
          }

          /*--- Term: sigmaPartial = \Sigma_{ji} n_i \partial_n v_j ---*/

          divPhi = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            divPhi += psiVarGrad[iDim + 1][iDim];
            for (jDim = 0; jDim < nDim; jDim++)
              sigma[iDim][jDim] = laminarViscosity * (psiVarGrad[iDim + 1][jDim] + psiVarGrad[jDim + 1][iDim]);
          }
          for (iDim = 0; iDim < nDim; iDim++) sigma[iDim][iDim] -= TWO3 * laminarViscosity * divPhi;

          for (iDim = 0; iDim < nDim; iDim++) {
            normalGradVel[iDim] = 0.0;
            for (jDim = 0; jDim < nDim; jDim++) normalGradVel[iDim] += primVarGrad[iDim + 1][jDim] * unitNormal[jDim];
          }

          sigmaPartial = 0.0;
          for (iDim = 0; iDim < nDim; iDim++)
            for (jDim = 0; jDim < nDim; jDim++)
              sigmaPartial += unitNormal[iDim] * sigma[iDim][jDim] * normalGradVel[jDim];

          /*--- Compute additional terms in the surface sensitivity for
           moving walls in a rotating frame or dynamic mesh problem. ---*/

          if (gridMovement) {
            psi = nodes->GetSolution(iPoint);
            u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
            density = u[0];
            pressure = solverContainer[FLOW_SOL]->GetNodes()->GetPressure(iPoint);
            enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint);

            /*--- Turbulent kinetic energy ---*/
            // turb_ke is not considered in the stress tensor, see #797
            valTurbKe = 0.0;
            CNumerics::ComputeStressTensor(nDim, tau, primVarGrad + 1, laminarViscosity, density, valTurbKe);

            /*--- Form normalGradGridvel = \partial_n (u_omega) ---*/

            const auto gridVelGrad = geometry->nodes->GetGridVelGrad(iPoint);
            for (iDim = 0; iDim < nDim; iDim++) {
              normalGradGridvel[iDim] = 0.0;
              for (jDim = 0; jDim < nDim; jDim++) normalGradGridvel[iDim] += gridVelGrad[iDim][jDim] * unitNormal[jDim];
            }

            /*--- Form normalGradVUx = \partial_n (v - u_omega) ---*/

            for (iDim = 0; iDim < nDim; iDim++) normalGradVUx[iDim] = normalGradVel[iDim] - normalGradGridvel[iDim];

            /*--- Form sigmaPsi5v ---*/

            divVel = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocity[iDim] = u[iDim + 1] / density;
              divVel += primVarGrad[iDim + 1][iDim];
            }

            gradPsi5V = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              gradPsi5V += psiVarGrad[nDim + 1][iDim] * velocity[iDim];
              for (jDim = 0; jDim < nDim; jDim++)
                sigmaPsi5v[iDim][jDim] = laminarViscosity * (psiVarGrad[nDim + 1][iDim] * velocity[jDim] +
                                                             psiVarGrad[nDim + 1][jDim] * velocity[iDim]);
            }
            for (iDim = 0; iDim < nDim; iDim++) sigmaPsi5v[iDim][iDim] -= TWO3 * laminarViscosity * gradPsi5V;

            /*--- Now compute terms of the surface sensitivity ---*/

            /*--- Form varthetaPartial = \vartheta * \partial_n (v - u_x) . n ---*/
            vartheta = density * psi[0] + density * enthalpy * psi[nDim + 1];
            for (iDim = 0; iDim < nDim; iDim++) {
              vartheta += u[iDim + 1] * psi[iDim + 1];
            }
            varthetaPartial = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) varthetaPartial += vartheta * normalGradVUx[iDim] * unitNormal[iDim];

            /*--- Form sigmaPartial = n_i ( \Sigma_Phi_{ij} + \Sigma_Psi5v_{ij} ) \partial_n (v - u_x)_j ---*/

            sigmaPartial = 0.0;
            for (iDim = 0; iDim < nDim; iDim++)
              for (jDim = 0; jDim < nDim; jDim++)
                sigmaPartial += unitNormal[iDim] * (sigma[iDim][jDim] + sigmaPsi5v[iDim][jDim]) * normalGradVUx[jDim];

            /*--- Form psi5TauPartial = \Psi_5 * \partial_n (v - u_x)_i * tau_{ij} * n_j ---*/

            psi5TauPartial = 0.0;
            for (iDim = 0; iDim < nDim; iDim++)
              for (jDim = 0; jDim < nDim; jDim++)
                psi5TauPartial -= psi[nDim + 1] * normalGradVUx[iDim] * tau[iDim][jDim] * unitNormal[jDim];

            /*--- Form psi5PDivVel = ---*/

            psi5PDivVel = -psi[nDim + 1] * pressure * divVel;

            /*--- Form psi5TauGradVel = \Psi_5 * tau_{ij} : \nabla( v ) ---*/

            psi5TauGradVel = 0.0;
            for (iDim = 0; iDim < nDim; iDim++)
              for (jDim = 0; jDim < nDim; jDim++)
                psi5TauGradVel += psi[nDim + 1] * tau[iDim][jDim] * primVarGrad[iDim + 1][jDim];

            /*--- Retrieve the angular velocity vector ---*/

            sourceV1 = 0.0;
            if (rotatingFrame) {
              for (iDim = 0; iDim < 3; iDim++) {
                omega[iDim] = config->GetRotationRate(iDim) / config->GetOmegaRef();
              }

              /*--- Calculate momentum source terms as: rho * ( omega X V ) ---*/

              for (iDim = 0; iDim < nDim; iDim++) rhoV[iDim] = u[iDim + 1];
              if (nDim == 2) rhoV[2] = 0.0;

              crossProduct[0] = omega[1] * rhoV[2] - omega[2] * rhoV[1];
              crossProduct[1] = omega[2] * rhoV[0] - omega[0] * rhoV[2];
              crossProduct[2] = omega[0] * rhoV[1] - omega[1] * rhoV[0];

              for (iDim = 0; iDim < nDim; iDim++) {
                sourceV1 += psi[iDim + 1] * crossProduct[iDim];
              }
            }

            /*--- For simplicity, store all additional terms within sigmaPartial ---*/

            sigmaPartial = sigmaPartial + varthetaPartial + psi5TauPartial + psi5PDivVel + psi5TauGradVel + sourceV1;
          }

          /*--- Compute sensitivity for each surface point ---*/

          cSensitivity[iMarker][iVertex] = (sigmaPartial - tempSens) * area * scale * factor;

          /*--- If sharp edge, set the sensitivity to 0 on that region ---*/

          if (config->GetSensRemoveSharp()) {
            eps = config->GetVenkatLimiterCoeff() * config->GetRefElemLength();
            if (geometry->nodes->GetSharpEdgeDistance(iPoint) < config->GetAdjSharpLimiterCoeff() * eps)
              cSensitivity[iMarker][iVertex] = 0.0;
          }

          sensGeo[iMarker] -= cSensitivity[iMarker][iVertex];
        }
      }

      totalSensGeo += sensGeo[iMarker];
    }
  }

  /*--- Farfield Sensitivity (Mach, AoA, Press, Temp), only for compressible flows ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == FAR_FIELD || config->GetMarkerAllKindBC(iMarker) == INLET_FLOW ||
        config->GetMarkerAllKindBC(iMarker) == SUPERSONIC_INLET ||
        config->GetMarkerAllKindBC(iMarker) == SUPERSONIC_OUTLET ||
        config->GetMarkerAllKindBC(iMarker) == ENGINE_INFLOW) {
      sensMach[iMarker] = 0.0;
      sensAoA[iMarker] = 0.0;
      sensPress[iMarker] = 0.0;
      sensTemp[iMarker] = 0.0;
      sensBPress[iMarker] = 0.0;

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          psi = nodes->GetSolution(iPoint);
          u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
          normal = geometry->vertex[iMarker][iVertex]->GetNormal();

          machInf = config->GetMach();
          if (gridMovement) machInf = config->GetMachMotion();

          r = u[0];
          ru = u[1];
          rv = u[2];
          if (nDim == 2) {
            rw = 0.0;
            rE = u[3];
          } else {
            rw = u[3];
            rE = u[4];
          }
          p = gammaMinusOne * (rE - (ru * ru + rv * rv + rw * rw) / (2 * r));

          area = GeometryToolbox::Norm(nDim, normal);
          for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = -normal[iDim] / area;

          h = (rE + p) / r;

          dpDr = gammaMinusOne * (ru * ru + rv * rv + rw * rw) / (2 * r * r);
          dpDru = -gammaMinusOne * ru / r;
          dpDrv = -gammaMinusOne * rv / r;
          if (nDim == 2) {
            dpDrw = 0.0;
            dpDrE = gammaMinusOne;
          } else {
            dpDrw = -gammaMinusOne * rw / r;
            dpDrE = gammaMinusOne;
          }

          dHDr = (-h + dpDr) / r;
          dHDru = dpDru / r;
          dHDrv = dpDrv / r;
          if (nDim == 2) {
            dHDrw = 0.0;
            dHDrE = (1 + dpDrE) / r;
          } else {
            dHDrw = dpDrw / r;
            dHDrE = (1 + dpDrE) / r;
          }

          if (nDim == 2) {
            jacobianJ[0][0] = 0.0;
            jacobianJ[1][0] = area * unitNormal[0];
            jacobianJ[2][0] = area * unitNormal[1];
            jacobianJ[3][0] = 0.0;

            jacobianJ[0][1] =
                (-(ru * ru) / (r * r) + dpDr) * area * unitNormal[0] + (-(ru * rv) / (r * r)) * area * unitNormal[1];
            jacobianJ[1][1] = (2 * ru / r + dpDru) * area * unitNormal[0] + (rv / r) * area * unitNormal[1];
            jacobianJ[2][1] = (dpDrv)*area * unitNormal[0] + (ru / r) * area * unitNormal[1];
            jacobianJ[3][1] = (dpDrE)*area * unitNormal[0];

            jacobianJ[0][2] =
                (-(ru * rv) / (r * r)) * area * unitNormal[0] + (-(rv * rv) / (r * r) + dpDr) * area * unitNormal[1];
            jacobianJ[1][2] = (rv / r) * area * unitNormal[0] + (dpDru)*area * unitNormal[1];
            jacobianJ[2][2] = (ru / r) * area * unitNormal[0] + (2 * rv / r + dpDrv) * area * unitNormal[1];
            jacobianJ[3][2] = (dpDrE)*area * unitNormal[1];

            jacobianJ[0][3] = (ru * dHDr) * area * unitNormal[0] + (rv * dHDr) * area * unitNormal[1];
            jacobianJ[1][3] = (h + ru * dHDru) * area * unitNormal[0] + (rv * dHDru) * area * unitNormal[1];
            jacobianJ[2][3] = (ru * dHDrv) * area * unitNormal[0] + (h + rv * dHDrv) * area * unitNormal[1];
            jacobianJ[3][3] = (ru * dHDrE) * area * unitNormal[0] + (rv * dHDrE) * area * unitNormal[1];
          } else {
            jacobianJ[0][0] = 0.0;
            jacobianJ[1][0] = area * unitNormal[0];
            jacobianJ[2][0] = area * unitNormal[1];
            jacobianJ[3][0] = area * unitNormal[2];
            jacobianJ[4][0] = 0.0;

            jacobianJ[0][1] = (-(ru * ru) / (r * r) + dpDr) * area * unitNormal[0] +
                              (-(ru * rv) / (r * r)) * area * unitNormal[1] +
                              (-(ru * rw) / (r * r)) * area * unitNormal[2];
            jacobianJ[1][1] = (2 * ru / r + dpDru) * area * unitNormal[0] + (rv / r) * area * unitNormal[1] +
                              (rw / r) * area * unitNormal[2];
            jacobianJ[2][1] = (dpDrv)*area * unitNormal[0] + (ru / r) * area * unitNormal[1];
            jacobianJ[3][1] = (dpDrw)*area * unitNormal[0] + (ru / r) * area * unitNormal[2];
            jacobianJ[4][1] = (dpDrE)*area * unitNormal[0];

            jacobianJ[0][2] = (-(ru * rv) / (r * r)) * area * unitNormal[0] +
                              (-(rv * rv) / (r * r) + dpDr) * area * unitNormal[1] +
                              (-(rv * rw) / (r * r)) * area * unitNormal[2];
            jacobianJ[1][2] = (rv / r) * area * unitNormal[0] + (dpDru)*area * unitNormal[1];
            jacobianJ[2][2] = (ru / r) * area * unitNormal[0] + (2 * rv / r + dpDrv) * area * unitNormal[1] +
                              (rw / r) * area * unitNormal[2];
            jacobianJ[3][2] = (dpDrw)*area * unitNormal[1] + (rv / r) * area * unitNormal[2];
            jacobianJ[4][2] = (dpDrE)*area * unitNormal[1];

            jacobianJ[0][3] = (-(ru * rw) / (r * r)) * area * unitNormal[0] +
                              (-(rv * rw) / (r * r)) * area * unitNormal[1] +
                              (-(rw * rw) / (r * r) + dpDr) * area * unitNormal[2];
            jacobianJ[1][3] = (rw / r) * area * unitNormal[0] + (dpDru)*area * unitNormal[2];
            jacobianJ[2][3] = (rw / r) * area * unitNormal[1] + (dpDrv)*area * unitNormal[2];
            jacobianJ[3][3] = (ru / r) * area * unitNormal[0] + (rv / r) * area * unitNormal[1] +
                              (2 * rw / r + dpDrw) * area * unitNormal[2];
            jacobianJ[4][3] = (dpDrE)*area * unitNormal[2];

            jacobianJ[0][4] = (ru * dHDr) * area * unitNormal[0] + (rv * dHDr) * area * unitNormal[1] +
                              (rw * dHDr) * area * unitNormal[2];
            jacobianJ[1][4] = (h + ru * dHDru) * area * unitNormal[0] + (rv * dHDru) * area * unitNormal[1] +
                              (rw * dHDru) * area * unitNormal[2];
            jacobianJ[2][4] = (ru * dHDrv) * area * unitNormal[0] + (h + rv * dHDrv) * area * unitNormal[1] +
                              (rw * dHDrv) * area * unitNormal[2];
            jacobianJ[3][4] = (ru * dHDrw) * area * unitNormal[0] + (rv * dHDrw) * area * unitNormal[1] +
                              (h + rw * dHDrw) * area * unitNormal[2];
            jacobianJ[4][4] = (ru * dHDrE) * area * unitNormal[0] + (rv * dHDrE) * area * unitNormal[1] +
                              (rw * dHDrE) * area * unitNormal[2];
          }

          /*--- Mach number sensitivity ---*/

          uSens[0] = 0.0;
          uSens[1] = ru / machInf;
          uSens[2] = rv / machInf;
          if (nDim == 2) {
            uSens[3] = gamma * machInf * p;
          } else {
            uSens[3] = rw / machInf;
            uSens[4] = gamma * machInf * p;
          }
          for (iPos = 0; iPos < nVar; iPos++) {
            for (jPos = 0; jPos < nVar; jPos++) {
              sensMach[iMarker] += psi[iPos] * jacobianJ[jPos][iPos] * uSens[jPos];
            }
          }

          /*--- AoA sensitivity ---*/

          uSens[0] = 0.0;
          if (nDim == 2) {
            uSens[1] = -rv;
            uSens[2] = ru;
            uSens[3] = 0.0;
          } else {
            uSens[1] = -rw;
            uSens[2] = 0.0;
            uSens[3] = ru;
            uSens[4] = 0.0;
          }
          for (iPos = 0; iPos < nVar; iPos++) {
            for (jPos = 0; jPos < nVar; jPos++) {
              sensAoA[iMarker] += psi[iPos] * jacobianJ[jPos][iPos] * uSens[jPos];
            }
          }

          /*--- pressure sensitivity ---*/

          uSens[0] = r / p;
          uSens[1] = ru / p;
          uSens[2] = rv / p;
          if (nDim == 2) {
            uSens[3] = rE / p;
          } else {
            uSens[3] = rw / p;
            uSens[4] = rE / p;
          }
          for (iPos = 0; iPos < nVar; iPos++) {
            for (jPos = 0; jPos < nVar; jPos++) {
              sensPress[iMarker] += psi[iPos] * jacobianJ[jPos][iPos] * uSens[jPos];
            }
          }

          /*--- Temperature sensitivity ---*/

          t = p / (r * gasConstant);
          uSens[0] = -r / t;
          uSens[1] = 0.5 * ru / t;
          uSens[2] = 0.5 * rv / t;
          if (nDim == 2) {
            uSens[3] = (ru * ru + rv * rv + rw * rw) / (r * t);
          } else {
            uSens[3] = 0.5 * rw / t;
            uSens[4] = (ru * ru + rv * rv + rw * rw) / (r * t);
          }
          for (iPos = 0; iPos < nVar; iPos++) {
            for (jPos = 0; jPos < nVar; jPos++) {
              sensTemp[iMarker] += psi[iPos] * jacobianJ[jPos][iPos] * uSens[jPos];
            }
          }
        }
      }

      totalSensMach -= sensMach[iMarker] * scale * factor;
      totalSensAoA -= sensAoA[iMarker] * scale * factor;
      totalSensPress -= sensPress[iMarker] * scale * factor;
      totalSensTemp -= sensTemp[iMarker] * scale * factor;
    }
  }

  /*--- Explicit contribution from objective function quantity ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == HEAT_FLUX) || (config->GetMarkerAllKindBC(iMarker) == ISOTHERMAL)) {
      sensMach[iMarker] = 0.0;
      sensAoA[iMarker] = 0.0;
      sensPress[iMarker] = 0.0;
      sensTemp[iMarker] = 0.0;
      sensBPress[iMarker] = 0.0;

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          p = solverContainer[FLOW_SOL]->GetNodes()->GetPressure(iPoint);

          machInf = config->GetMach();
          if (gridMovement) machInf = config->GetMachMotion();

          d = nodes->GetForceProjVector(iPoint);
          area = GeometryToolbox::Norm(nDim, normal);
          for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = -normal[iDim] / area;

          /*--- Mach number sensitivity ---*/

          for (iPos = 0; iPos < nDim; iPos++) dd[iPos] = -(2.0 / machInf) * d[iPos];
          for (iPos = 0; iPos < nDim; iPos++) sensMach[iMarker] += p * dd[iPos] * area * unitNormal[iPos];

          /*--- AoA sensitivity ---*/

          if (config->GetKindObjFunc() == DRAG_COEFFICIENT || config->GetKindObjFunc() == LIFT_COEFFICIENT ||
              config->GetKindObjFunc() == SIDEFORCE_COEFFICIENT || config->GetKindObjFunc() == EQUIVALENT_AREA ||
              config->GetKindObjFunc() == NEARFIELD_PRESSURE) {
            if (nDim == 2) {
              capD[0][0] = 0.0;
              capD[0][1] = -1.0;
              capD[1][0] = 1.0;
              capD[1][1] = 0.0;
            } else {
              capD[0][0] = 0.0;
              capD[0][1] = 0.0;
              capD[0][2] = -1.0;
              capD[1][0] = 0.0;
              capD[1][1] = 0.0;
              capD[1][2] = 0.0;
              capD[2][0] = 1.0;
              capD[2][1] = 0.0;
              capD[2][2] = 0.0;
            }
            for (iPos = 0; iPos < nDim; iPos++) dd[iPos] = 0.0;
            for (iPos = 0; iPos < nDim; iPos++) {
              for (jPos = 0; jPos < nDim; jPos++) dd[iPos] += capD[iPos][jPos] * d[jPos];
            }
          }

          /*--- Coefficients with no explicit AoA dependece ---*/

          else {
            for (iPos = 0; iPos < nDim; iPos++) dd[iPos] = 0.0;
          }

          for (iPos = 0; iPos < nDim; iPos++) sensAoA[iMarker] += p * dd[iPos] * area * unitNormal[iPos];

          /*--- pressure sensitivity ---*/

          for (iPos = 0; iPos < nDim; iPos++) dd[iPos] = -(1 / p) * d[iPos];
          for (iPos = 0; iPos < nDim; iPos++) sensPress[iMarker] += p * dd[iPos] * area * unitNormal[iPos];

          /*--- Temperature sensitivity ---*/

          for (iPos = 0; iPos < nDim; iPos++) dd[iPos] = 0.0;
          for (iPos = 0; iPos < nDim; iPos++) sensTemp[iMarker] += p * dd[iPos] * area * unitNormal[iPos];
        }
      }

      totalSensMach += sensMach[iMarker] * scale * factor;
      totalSensAoA += sensAoA[iMarker] * scale * factor;
      totalSensPress += sensPress[iMarker] * scale * factor;
      totalSensTemp += sensTemp[iMarker] * scale * factor;
    }
  }

#ifdef HAVE_MPI

  su2double myTotalSensGeo = totalSensGeo;
  totalSensGeo = 0.0;
  su2double myTotalSensMach = totalSensMach;
  totalSensMach = 0.0;
  su2double myTotalSensAoA = totalSensAoA;
  totalSensAoA = 0.0;
  su2double myTotalSensPress = totalSensPress;
  totalSensPress = 0.0;
  su2double myTotalSensTemp = totalSensTemp;
  totalSensTemp = 0.0;

  SU2_MPI::Allreduce(&myTotalSensGeo, &totalSensGeo, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensMach, &totalSensMach, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensAoA, &totalSensAoA, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensPress, &totalSensPress, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensTemp, &totalSensTemp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

#endif

  delete[] uSens;
  delete[] unitNormal;
  delete[] normalGradVel;
  delete[] tangDerivPsi5;
  delete[] tangDerivT;
  for (iDim = 0; iDim < nDim; iDim++) delete[] sigma[iDim];
  delete[] sigma;
  delete[] normalGradGridvel;
  delete[] normalGradVUx;
  for (iDim = 0; iDim < nDim; iDim++) delete[] sigmaPsi5v[iDim];
  delete[] sigmaPsi5v;
  for (iDim = 0; iDim < nDim; iDim++) delete[] tau[iDim];
  delete[] tau;
  delete[] velocity;
}

void CAdjNSSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                  CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iDim, iVar, jVar, jDim;
  unsigned long iVertex, iPoint, pointNormal;

  su2double *d, l1psi, vartheta, sigma5, phi[3] = {};
  su2double sqVel, projGridVel, enthalpy = 0.0, *gridVel;
  su2double viscDens, xiDens, density, pressure = 0.0, dPhiEDn;
  su2double laminarViscosity = 0.0, eddyViscosity = 0.0, thermalConductivity = 0.0, cp = 0.0;
  su2double sigmaXx, sigmaYy, sigmaZz, sigmaXy, sigmaXz, sigmaYz;
  su2double sigmaXx5, sigmaYy5, sigmaZz5, sigmaXy5, sigmaXz5;
  su2double sigmaYz5, etaXx, etaYy, etaZz, etaXy, etaXz, etaYz;
  su2double *coordI, *coordJ, distIj2;
  su2double dSigmaxxPhi1, dSigmayyPhi1, dSigmazzPhi1, dSigmaxyPhi1, dSigmaxzPhi1, dSigmayzPhi1;
  su2double dSigmaxxPhi2, dSigmayyPhi2, dSigmazzPhi2, dSigmaxyPhi2, dSigmaxzPhi2, dSigmayzPhi2;
  su2double dSigmaxxPhi3, dSigmayyPhi3, dSigmazzPhi3, dSigmaxyPhi3, dSigmaxzPhi3, dSigmayzPhi3;
  su2double dSigma5Psi5;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();

  su2double prandtlTurb = config->GetPrandtlTurb();

  auto* psi = new su2double[nVar];
  auto** tau = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) tau[iDim] = new su2double[nDim];
  auto* velocity = new su2double[nDim];
  auto* normal = new su2double[nDim];
  auto* edgeVector = new su2double[nDim];
  auto** gradPhi = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) gradPhi[iDim] = new su2double[nDim];
  auto* gradPsiE = new su2double[nDim];

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

      /*--- Initialize the convective & viscous residuals to zero ---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        resConvI[iVar] = 0.0;
        resViscI[iVar] = 0.0;
        if (implicit) {
          for (jVar = 0; jVar < nVar; jVar++) jacobianIi[iVar][jVar] = 0.0;
        }
      }

      /*--- Retrieve adjoint solution at the wall boundary node ---*/

      for (iVar = 0; iVar < nVar; iVar++) psi[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Get the force projection vector (based on the objective function) ---*/

      d = nodes->GetForceProjVector(iPoint);

      /*--- Set the adjoint velocity BC ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        phi[iDim] = d[iDim];
      }

      /*--- Correct the adjoint velocity BC for dynamic meshes ---*/

      if (gridMovement) {
        gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) phi[iDim] -= psi[nDim + 1] * gridVel[iDim];
      }

      /*--- Impose the value of the adjoint velocity as a strong boundary
       condition (Dirichlet). Fix the adjoint velocity and remove any addtional
       contribution to the residual at this node. ---*/

      for (iDim = 0; iDim < nDim; iDim++) nodes->SetSolutionOld(iPoint, iDim + 1, phi[iDim]);

      for (iDim = 0; iDim < nDim; iDim++) linSysRes(iPoint, iDim + 1) = 0.0;
      nodes->SetVelResTruncErrorZero(iPoint);

      /*--- Compute additional contributions to the adjoint density and energy
       equations which will be added to the residual (weak imposition) ---*/

      /*--- Energy residual due to the convective term ---*/

      l1psi = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) l1psi += normal[iDim] * d[iDim];
      resConvI[nDim + 1] = l1psi * gammaMinusOne;

      /*--- Flux contribution and Jacobian contributions for moving
         walls. Note that these are only for the adjoint density and
         adjoint energy equations (the adjoint vel. uses a strong BC). ---*/

      if (gridMovement) {
        /*--- Get the grid velocity at this node and impose v = u_wall ---*/

        gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = gridVel[iDim];

        /*--- Get some additional quantities from the flow solution ---*/

        density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
        pressure = solverContainer[FLOW_SOL]->GetNodes()->GetPressure(iPoint);
        enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint);
        laminarViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
        eddyViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetEddyViscosity(iPoint);  // Should be zero at the wall
        thermalConductivity = solverContainer[FLOW_SOL]->GetNodes()->GetThermalConductivity(iPoint);
        cp = solverContainer[FLOW_SOL]->GetNodes()->GetSpecificHeatCp(iPoint);

        viscDens = (laminarViscosity + eddyViscosity) / density;
        xiDens = gamma * (thermalConductivity / cp + eddyViscosity / prandtlTurb) / density;

        /*--- Compute projections, velocity squared divided by two, and
           other inner products. Note that we are imposing v = u_wall from
           the direct problem and that phi = d - \psi_5 * v ---*/

        projGridVel = 0.0;
        sqVel = 0.0;
        vartheta = psi[0] + psi[nDim + 1] * enthalpy;
        for (iDim = 0; iDim < nDim; iDim++) {
          projGridVel += gridVel[iDim] * normal[iDim];
          sqVel += 0.5 * gridVel[iDim] * gridVel[iDim];
          vartheta += gridVel[iDim] * phi[iDim];
        }

        /*--- Convective flux at the wall node (adjoint density) ---*/

        resConvI[0] = -vartheta * projGridVel + l1psi * gammaMinusOne * sqVel;

        /*--- Implicit contributions from convective part ---*/

        if (implicit) {
          jacobianIi[0][0] += -projGridVel;
          jacobianIi[0][nVar - 1] += -projGridVel * enthalpy;
        }

        /*--- Viscous flux contributions at the wall node. Impose dPhiEDn = 0
           (adiabatic walls with frozen viscosity). ---*/

        dPhiEDn = 0.0;

        /*--- Store the adjoint velocity and energy gradients for clarity ---*/

        const auto psiVarGrad = nodes->GetGradient(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) {
          gradPsiE[iDim] = psiVarGrad[nVar - 1][iDim];
          for (jDim = 0; jDim < nDim; jDim++) gradPhi[iDim][jDim] = psiVarGrad[iDim + 1][jDim];
        }

        if (nDim == 2) {
          /*--- Compute the adjoint stress tensor ---*/

          sigmaXx = viscDens * (FOUR3 * gradPhi[0][0] - TWO3 * gradPhi[1][1]);
          sigmaYy = viscDens * (-TWO3 * gradPhi[0][0] + FOUR3 * gradPhi[1][1]);
          sigmaXy = viscDens * (gradPhi[1][0] + gradPhi[0][1]);
          sigmaXx5 = viscDens * (FOUR3 * velocity[0] * gradPsiE[0] - TWO3 * velocity[1] * gradPsiE[1]);
          sigmaYy5 = viscDens * (-TWO3 * velocity[0] * gradPsiE[0] + FOUR3 * velocity[1] * gradPsiE[1]);
          sigmaXy5 = viscDens * (velocity[0] * gradPsiE[1] + velocity[1] * gradPsiE[0]);
          sigma5 = xiDens * dPhiEDn;
          etaXx = sigmaXx + sigmaXx5;
          etaYy = sigmaYy + sigmaYy5;
          etaXy = sigmaXy + sigmaXy5;

          /*--- Viscous flux at the wall node (adjoint density & energy only) ---*/

          resViscI[0] = -(velocity[0] * normal[0] * etaXx + velocity[1] * normal[1] * etaYy +
                          (velocity[0] * normal[1] + velocity[1] * normal[0]) * etaXy -
                          (sqVel - pressure / (density * gammaMinusOne)) * sigma5);
          resViscI[nDim + 1] = sigma5;

          /*--- Computation of the Jacobians at Point i---*/

          if (implicit) {
            /*--- Compute closest normal neighbor ---*/

            pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

            /*--- Get coordinates of i & nearest normal and compute distance ---*/

            coordI = geometry->nodes->GetCoord(iPoint);
            coordJ = geometry->nodes->GetCoord(pointNormal);
            distIj2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              edgeVector[iDim] = coordJ[iDim] - coordI[iDim];
              distIj2 += edgeVector[iDim] * edgeVector[iDim];
            }

            dSigmaxxPhi1 = -FOUR3 * viscDens * edgeVector[0] / distIj2;
            dSigmaxxPhi2 = TWO3 * viscDens * edgeVector[1] / distIj2;
            dSigmayyPhi1 = TWO3 * viscDens * edgeVector[0] / distIj2;
            dSigmayyPhi2 = -FOUR3 * viscDens * edgeVector[1] / distIj2;
            dSigmaxyPhi1 = -viscDens * edgeVector[1] / distIj2;
            dSigmaxyPhi2 = -viscDens * edgeVector[0] / distIj2;

            //              dSigmaxx5_psi5 = -viscDens * ( FOUR3*velocity[0]*edgeVector[0] -
            //              TWO3*velocity[1]*edgeVector[1] )/distIj2; dSigmayy5_psi5 = -viscDens * (-
            //              TWO3*velocity[0]*edgeVector[0] + FOUR3*velocity[1]*edgeVector[1] )/distIj2; dSigmaxy5_psi5 =
            //              -viscDens * ( velocity[0]*edgeVector[1] + velocity[1]*edgeVector[0] )/distIj2;
            dSigma5Psi5 = -xiDens * (edgeVector[0] * normal[0] + edgeVector[1] * normal[1]) / distIj2;

            jacobianIi[0][0] += 0.0;
            jacobianIi[0][1] += -(velocity[0] * normal[0] * dSigmaxxPhi1 + velocity[1] * normal[1] * dSigmayyPhi1 +
                                  (velocity[0] * normal[1] + velocity[1] * normal[0]) * dSigmaxyPhi1);
            jacobianIi[0][2] += -(velocity[0] * normal[0] * dSigmaxxPhi2 + velocity[1] * normal[1] * dSigmayyPhi2 +
                                  (velocity[0] * normal[1] + velocity[1] * normal[0]) * dSigmaxyPhi2);
            jacobianIi[0][3] += (sqVel - pressure / (density * gammaMinusOne)) * dSigma5Psi5;

            jacobianIi[3][0] += 0.0;
            jacobianIi[3][1] += 0.0;
            jacobianIi[3][2] += 0.0;
            jacobianIi[3][3] += dSigma5Psi5;
          }

        } else if (nDim == 3) {
          /*--- Compute the adjoint stress tensor ---*/
          sigmaXx = viscDens * (FOUR3 * gradPhi[0][0] - TWO3 * gradPhi[1][1] - TWO3 * gradPhi[2][2]);
          sigmaYy = viscDens * (-TWO3 * gradPhi[0][0] + FOUR3 * gradPhi[1][1] - TWO3 * gradPhi[2][2]);
          sigmaZz = viscDens * (-TWO3 * gradPhi[0][0] - TWO3 * gradPhi[1][1] + FOUR3 * gradPhi[2][2]);
          sigmaXy = viscDens * (gradPhi[1][0] + gradPhi[0][1]);
          sigmaXz = viscDens * (gradPhi[2][0] + gradPhi[0][2]);
          sigmaYz = viscDens * (gradPhi[2][1] + gradPhi[1][2]);
          sigmaXx5 = viscDens * (FOUR3 * velocity[0] * gradPsiE[0] - TWO3 * velocity[1] * gradPsiE[1] -
                                 TWO3 * velocity[2] * gradPsiE[2]);
          sigmaYy5 = viscDens * (-TWO3 * velocity[0] * gradPsiE[0] + FOUR3 * velocity[1] * gradPsiE[1] -
                                 TWO3 * velocity[2] * gradPsiE[2]);
          sigmaZz5 = viscDens * (-TWO3 * velocity[0] * gradPsiE[0] - TWO3 * velocity[1] * gradPsiE[1] +
                                 FOUR3 * velocity[2] * gradPsiE[2]);
          sigmaXy5 = viscDens * (velocity[0] * gradPsiE[1] + velocity[1] * gradPsiE[0]);
          sigmaXz5 = viscDens * (velocity[0] * gradPsiE[2] + velocity[2] * gradPsiE[0]);
          sigmaYz5 = viscDens * (velocity[1] * gradPsiE[2] + velocity[2] * gradPsiE[1]);
          sigma5 = xiDens * dPhiEDn;
          etaXx = sigmaXx + sigmaXx5;
          etaYy = sigmaYy + sigmaYy5;
          etaZz = sigmaZz + sigmaZz5;
          etaXy = sigmaXy + sigmaXy5;
          etaXz = sigmaXz + sigmaXz5;
          etaYz = sigmaYz + sigmaYz5;

          /*--- Viscous flux at the wall node (adjoint density & energy only) ---*/

          resViscI[0] =
              -(velocity[0] * normal[0] * etaXx + velocity[1] * normal[1] * etaYy + velocity[2] * normal[2] * etaZz +
                (velocity[0] * normal[1] + velocity[1] * normal[0]) * etaXy +
                (velocity[0] * normal[2] + velocity[2] * normal[0]) * etaXz +
                (velocity[2] * normal[1] + velocity[1] * normal[2]) * etaYz -
                (sqVel - pressure / (density * gammaMinusOne)) * sigma5);
          resViscI[nDim + 1] = sigma5;

          /*--- Computation of the Jacobians at Point i---*/

          if (implicit) {
            /*--- Compute closest normal neighbor ---*/

            pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

            /*--- Get coordinates of i & nearest normal and compute distance ---*/

            coordI = geometry->nodes->GetCoord(iPoint);
            coordJ = geometry->nodes->GetCoord(pointNormal);
            distIj2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              edgeVector[iDim] = coordJ[iDim] - coordI[iDim];
              distIj2 += edgeVector[iDim] * edgeVector[iDim];
            }

            dSigmaxxPhi1 = -FOUR3 * viscDens * edgeVector[0] / distIj2;
            dSigmaxxPhi2 = TWO3 * viscDens * edgeVector[1] / distIj2;
            dSigmaxxPhi3 = TWO3 * viscDens * edgeVector[2] / distIj2;
            dSigmayyPhi1 = TWO3 * viscDens * edgeVector[0] / distIj2;
            dSigmayyPhi2 = -FOUR3 * viscDens * edgeVector[1] / distIj2;
            dSigmayyPhi3 = TWO3 * viscDens * edgeVector[2] / distIj2;
            dSigmazzPhi1 = TWO3 * viscDens * edgeVector[0] / distIj2;
            dSigmazzPhi2 = TWO3 * viscDens * edgeVector[1] / distIj2;
            dSigmazzPhi3 = -FOUR3 * viscDens * edgeVector[2] / distIj2;
            dSigmaxyPhi1 = -viscDens * edgeVector[1] / distIj2;
            dSigmaxyPhi2 = -viscDens * edgeVector[0] / distIj2;
            dSigmaxyPhi3 = 0;
            dSigmaxzPhi1 = -viscDens * edgeVector[2] / distIj2;
            dSigmaxzPhi2 = 0;
            dSigmaxzPhi3 = -viscDens * edgeVector[0] / distIj2;
            dSigmayzPhi1 = 0;
            dSigmayzPhi2 = -viscDens * edgeVector[2] / distIj2;
            dSigmayzPhi3 = -viscDens * edgeVector[1] / distIj2;

            //              dSigmaxx5_psi5 = -viscDens * ( FOUR3*velocity[0]*edgeVector[0] -
            //              TWO3*velocity[1]*edgeVector[1] -  TWO3*velocity[2]*edgeVector[2])/distIj2; dSigmayy5_psi5 =
            //              -viscDens * (- TWO3*velocity[0]*edgeVector[0] + FOUR3*velocity[1]*edgeVector[1] -
            //              TWO3*velocity[2]*edgeVector[2])/distIj2; dSigmazz5_psi5 = -viscDens * (-
            //              TWO3*velocity[0]*edgeVector[0] -  TWO3*velocity[1]*edgeVector[1] +
            //              FOUR3*velocity[2]*edgeVector[2])/distIj2; dSigmaxy5_psi5 = -viscDens * (
            //              velocity[0]*edgeVector[1] + velocity[1]*edgeVector[0] )/distIj2; dSigmaxz5_psi5 = -viscDens
            //              * ( velocity[0]*edgeVector[2] + velocity[2]*edgeVector[0] )/distIj2; dSigmayz5_psi5 =
            //              -viscDens * ( velocity[1]*edgeVector[2] + velocity[2]*edgeVector[1] )/distIj2;
            dSigma5Psi5 =
                -xiDens * (edgeVector[0] * normal[0] + edgeVector[1] * normal[1] + edgeVector[2] * normal[2]) / distIj2;

            jacobianIi[0][0] += 0.0;
            jacobianIi[0][1] += -(velocity[0] * normal[0] * dSigmaxxPhi1 + velocity[1] * normal[1] * dSigmayyPhi1 +
                                  velocity[2] * normal[2] * dSigmazzPhi1 +
                                  (velocity[0] * normal[1] + velocity[1] * normal[0]) * dSigmaxyPhi1 +
                                  (velocity[0] * normal[2] + velocity[2] * normal[0]) * dSigmaxzPhi1 +
                                  (velocity[2] * normal[1] + velocity[1] * normal[2]) * dSigmayzPhi1);
            jacobianIi[0][2] += -(velocity[0] * normal[0] * dSigmaxxPhi2 + velocity[1] * normal[1] * dSigmayyPhi2 +
                                  velocity[2] * normal[2] * dSigmazzPhi2 +
                                  (velocity[0] * normal[1] + velocity[1] * normal[0]) * dSigmaxyPhi2 +
                                  (velocity[0] * normal[2] + velocity[2] * normal[0]) * dSigmaxzPhi2 +
                                  (velocity[2] * normal[1] + velocity[1] * normal[2]) * dSigmayzPhi2);
            jacobianIi[0][3] += -(velocity[0] * normal[0] * dSigmaxxPhi3 + velocity[1] * normal[1] * dSigmayyPhi3 +
                                  velocity[2] * normal[2] * dSigmazzPhi3 +
                                  (velocity[0] * normal[1] + velocity[1] * normal[0]) * dSigmaxyPhi3 +
                                  (velocity[0] * normal[2] + velocity[2] * normal[0]) * dSigmaxzPhi3 +
                                  (velocity[2] * normal[1] + velocity[1] * normal[2]) * dSigmayzPhi3);
            jacobianIi[0][4] += (sqVel - pressure / (density * gammaMinusOne)) * dSigma5Psi5;

            jacobianIi[4][0] += 0.0;
            jacobianIi[4][1] += 0.0;
            jacobianIi[4][2] += 0.0;
            jacobianIi[4][3] += 0.0;
            jacobianIi[4][4] += dSigma5Psi5;
          }
        }
      }

      /*--- Convective contribution to the residual at the wall ---*/

      linSysRes.SubtractBlock(iPoint, resConvI);

      /*--- Viscous contribution to the residual at the wall ---*/

      linSysRes.SubtractBlock(iPoint, resViscI);

      /*--- Enforce the no-slip boundary condition in a strong way by
       modifying the velocity-rows of the Jacobian (1 on the diagonal). ---*/

      if (implicit) {
        jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
        for (iVar = 1; iVar <= nDim; iVar++) {
          jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }
    }
  }

  for (iDim = 0; iDim < nDim; iDim++) delete[] tau[iDim];
  delete[] tau;
  delete[] psi;
  delete[] velocity;
  delete[] normal;
  delete[] edgeVector;
  delete[] gradPsiE;
  for (iDim = 0; iDim < nDim; iDim++) delete[] gradPhi[iDim];
  delete[] gradPhi;
}

void CAdjNSSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint;
  unsigned short iDim, iVar, jVar, jDim;
  su2double *d, q, *u, dViscT, rho, pressure, divPhi, forceStress, sigma5, phi[3] = {0.0, 0.0, 0.0};
  su2double phis1, phis2, sqVel, projVel, enthalpy, *gridVel, phiU, dN;
  su2double energy, viscDens, xiDens, density, soundSpeed, capPressure, dPhiEDn, laminarViscosity, eddyViscosity,
      sigmaXx, sigmaYy, sigmaZz, sigmaXy, sigmaXz, sigmaYz, sigmaXx5, sigmaYy5, sigmaZz5, sigmaXy5, sigmaXz5, sigmaYz5,
      etaXx, etaYy, etaZz, etaXy, etaXz, etaYz;
  su2double kGTdotn = 0.0, area = 0.0, xi = 0.0;

  auto* psi = new su2double[nVar];
  auto** tau = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) tau[iDim] = new su2double[nDim];
  auto* velocity = new su2double[nDim];
  auto* normal = new su2double[nDim];

  auto** gradPhi = new su2double*[nDim];
  for (iDim = 0; iDim < nDim; iDim++) gradPhi[iDim] = new su2double[nDim];
  auto* gradPsiE = new su2double[nDim];
  su2double* gradT;  // = new su2double[nDim];
  su2double* gradP;
  su2double* gradDens;
  auto* dPoRho2 = new su2double[nDim];

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();
  bool heatFluxObj;

  su2double prandtlTurb = config->GetPrandtlTurb();
  su2double cp;
  su2double thermalConductivity;
  su2double invrho3;
  su2double volume;
  su2double mu2;
  su2double gpsiAv2;
  su2double gpsi5n;

  string markerTag = config->GetMarkerAllTagBound(marker);
  string monitoringTag;
  unsigned short jMarker, iMarkerMonitoring = 0;
  su2double weightObjFunc = 1.0;

  /*--- Identify marker monitoring index ---*/
  for (jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    monitoringTag = config->GetMarkerMonitoringTagBound(jMarker);
    if (monitoringTag == markerTag) iMarkerMonitoring = jMarker;
  }
  /*-- Get objective weight --*/
  weightObjFunc = config->GetWeightObjFunc(iMarkerMonitoring);
  heatFluxObj = ((config->GetKindObjFunc(iMarkerMonitoring) == TOTAL_HEATFLUX) ||
                 (config->GetKindObjFunc(iMarkerMonitoring) == MAXIMUM_HEATFLUX) ||
                 (config->GetKindObjFunc(iMarkerMonitoring) == INVERSE_DESIGN_HEATFLUX));

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Initialize the convective & viscous residuals to zero ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        resConvI[iVar] = 0.0;
        resViscI[iVar] = 0.0;
        if (implicit) {
          for (jVar = 0; jVar < nVar; jVar++) jacobianIi[iVar][jVar] = 0.0;
        }
      }

      /*--- Retrieve adjoint solution at the wall boundary node ---*/
      for (iVar = 0; iVar < nVar; iVar++) psi[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- normal vector for this vertex (negate for outward convention) ---*/
      geometry->vertex[marker][iVertex]->GetNormal(normal);
      volume = geometry->nodes->GetVolume(iPoint);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];

      /*--- Get the force projection vector (based on the objective function) ---*/
      d = nodes->GetForceProjVector(iPoint);

      /*--- Adjustments to strong boundary condition for dynamic meshes ---*/
      if (gridMovement) {
        gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) {
          phi[iDim] = d[iDim] - psi[nVar - 1] * gridVel[iDim];
        }
      } else {
        for (iDim = 0; iDim < nDim; iDim++) {
          phi[iDim] = d[iDim];
        }
      }

      /*--- Strong BC imposition for the adjoint velocity equations ---*/
      for (iDim = 0; iDim < nDim; iDim++) linSysRes(iPoint, iDim + 1) = 0.0;
      nodes->SetVelResTruncErrorZero(iPoint);
      for (iDim = 0; iDim < nDim; iDim++) nodes->SetSolutionOld(iPoint, iDim + 1, phi[iDim]);
      if (implicit) {
        for (iVar = 1; iVar <= nDim; iVar++) {
          jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }

      /*--- Get transport coefficient information ---*/
      eddyViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetEddyViscosity(iPoint);
      cp = solverContainer[FLOW_SOL]->GetNodes()->GetSpecificHeatCp(iPoint);
      thermalConductivity =
          solverContainer[FLOW_SOL]->GetNodes()->GetThermalConductivity(iPoint) + cp * eddyViscosity / prandtlTurb;

      //      GradV = solverContainer[FLOW_SOL]->GetNodes()->GetGradient_Primitive(iPoint);

      /*--- Calculate Dirichlet condition for energy equation ---*/
      if (!heatFluxObj) {
        q = 0.0;
      } else {
        area = GeometryToolbox::Norm(nDim, normal);

        /*--- Temperature gradient term ---*/
        gradT = solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint)[0];
        kGTdotn = 0.0;
        for (iDim = 0; iDim < nDim; iDim++)
          kGTdotn +=
              solverContainer[FLOW_SOL]->GetNodes()->GetThermalConductivity(iPoint) * gradT[iDim] * normal[iDim] / area;
        /*--- constant term to multiply max heat flux objective ---*/
        xi = solverContainer[FLOW_SOL]->GetTotalHeatFlux();  // versions for max heat flux
        xi = pow(xi, 1.0 / pnorm - 1.0) / pnorm;

        /*--- Boundary condition value ---*/
        q = xi * pnorm * pow(kGTdotn, pnorm - 1.0) * area * weightObjFunc;
      }

      /*--- Strong BC enforcement of the energy equation ---*/
      linSysRes(iPoint, nVar - 1) = 0.0;
      nodes->SetEnergyResTruncErrorZero(iPoint);
      nodes->SetSolutionOld(iPoint, nDim + 1, q);
      if (implicit) {
        iVar = nDim + 1;
        jacobian.DeleteValsRowi(iPoint, iVar);
      }

      /*--- Additional contributions to adjoint density (weak imposition) ---*/

      /*--- Acquire gradient information ---*/
      auto psiVarGrad = nodes->GetGradient(iPoint);
      gradP = solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint)[nVar - 1];
      gradDens = solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint)[nVar];

      /*--- Acqure flow information ---*/
      rho = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      pressure = solverContainer[FLOW_SOL]->GetNodes()->GetPressure(iPoint);
      invrho3 = (1.0 / rho) * (1.0 / rho) * (1.0 / rho);

      /*--- Calculate supporting quantities ---*/
      mu2 = thermalConductivity / cp;
      gpsiAv2 = 0.0;
      gpsi5n = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        dPoRho2[iDim] = (gradP[iDim] * rho - 2.0 * gradDens[iDim] * pressure) * invrho3;
        gpsiAv2 += -mu2 * gamma / gammaMinusOne * psiVarGrad[nVar - 1][iDim] * dPoRho2[iDim];
        gpsi5n += psiVarGrad[nVar - 1][iDim] * normal[iDim];
      }

      /*--- Apply first order term to boundary ---*/
      resConvI[0] = gpsiAv2 * volume;

      /*--- Apply second order term to boundary ---*/
      resViscI[0] = -mu2 * gamma / (rho * gammaMinusOne) * (pressure / rho) * gpsi5n;

      /*--- Components of the effective and adjoint stress tensors ---*/
      psiVarGrad = nodes->GetGradient(iPoint);
      divPhi = 0;
      for (iDim = 0; iDim < nDim; iDim++) {
        divPhi += psiVarGrad[iDim + 1][iDim];
        for (jDim = 0; jDim < nDim; jDim++) tau[iDim][jDim] = (psiVarGrad[iDim + 1][jDim] + psiVarGrad[jDim + 1][iDim]);
      }
      for (iDim = 0; iDim < nDim; iDim++) tau[iDim][iDim] -= TWO3 * divPhi;

      /*--- forceStress = n_i \Tau_{ij} d_j ---*/
      forceStress = 0.0;
      for (iDim = 0; iDim < nDim; iDim++)
        for (jDim = 0; jDim < nDim; jDim++) forceStress += normal[iDim] * tau[iDim][jDim] * d[jDim];

      /*--- \partial \mu_dyn \partial T ---*/
      //        mu_dyn = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
      //        Temp = solverContainer[FLOW_SOL]->GetNodes()->GetTemperature(iPoint);
      dViscT = 0.0;  // dViscT = mu_dyn*(Temp+3.0*mu2)/(2.0*Temp*(Temp+mu2));

      /*--- \sigma5 Check area computation for Res_Conv[0] ---*/
      sigma5 = (gamma / cp) * dViscT * forceStress;

      /*--- Imposition of residuals ---*/
      rho = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      pressure = solverContainer[FLOW_SOL]->GetNodes()->GetPressure(iPoint);
      resConvI[0] = pressure * sigma5 / (gammaMinusOne * rho * rho);

      /*--- Flux contribution and Jacobian contributions for moving
         walls. Note that these are only for the adjoint density and
         adjoint energy equations (the adjoint vel. uses a strong BC). ---*/
      if (gridMovement) {
        /*--- Get the appropriate grid velocity at this node ---*/
        gridVel = geometry->nodes->GetGridVel(iPoint);

        /*--- Get the enthalpy from the direct solution ---*/
        enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint);

        /*--- Compute projections, velocity squared divided by two, and
           other inner products. Note that we are imposing v = u_wall from
           the direct problem and that phi = d - \psi_5 * v ---*/
        projVel = 0.0;
        sqVel = 0.0;
        phiU = 0.0;
        dN = 0.0;
        phis1 = 0.0;
        phis2 = psi[0] + enthalpy * psi[nVar - 1];
        for (iDim = 0; iDim < nDim; iDim++) {
          projVel += gridVel[iDim] * normal[iDim];
          sqVel += 0.5 * gridVel[iDim] * gridVel[iDim];
          phis1 += normal[iDim] * phi[iDim];
          phis2 += gridVel[iDim] * phi[iDim];
          phiU += gridVel[iDim] * phi[iDim];
          dN += d[iDim] * normal[iDim];
        }
        //          phis1 += projVel * psi[nVar-1];

        /*--- Convective flux at the wall node (adjoint density & energy only) ---*/

        /*--- Version 1 (full) ---*/
        // Res_Conv_i[0] = projVel * psi[0] - phis2 * projVel + phis1 * Gamma_Minus_One * sqVel - projVel*psi[0];
        // Res_Conv_i[nVar-1] = projVel * psi[nVar-1] + phis1 * Gamma_Minus_One - projVel*psi[nVar-1];

        /*--- Simplified version ---*/
        resConvI[0] = -(psi[0] + phiU + psi[nVar - 1] * enthalpy) * projVel + dN * gammaMinusOne * sqVel;

        /*--- TO DO: Implicit contributions for convective part ---*/

        /*--- Viscous flux contributions at the wall node ---*/
        u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
        laminarViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
        eddyViscosity = solverContainer[FLOW_SOL]->GetNodes()->GetEddyViscosity(iPoint);  // Should be zero at the wall
        thermalConductivity = solverContainer[FLOW_SOL]->GetNodes()->GetThermalConductivity(iPoint);
        cp = solverContainer[FLOW_SOL]->GetNodes()->GetSpecificHeatCp(iPoint);
        density = u[0];
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = gridVel[iDim];
        }
        energy = u[nDim + 1] / density;
        soundSpeed = sqrt(gamma * gammaMinusOne * (energy - sqVel));
        capPressure = (soundSpeed * soundSpeed * density) / gamma;
        viscDens = (laminarViscosity + eddyViscosity) / density;
        xiDens = gamma * (thermalConductivity / cp + eddyViscosity / prandtlTurb) / density;

        /*--- Average of the derivatives of the adjoint variables ---*/
        psiVarGrad = nodes->GetGradient(iPoint);

        for (iDim = 0; iDim < nDim; iDim++) {
          gradPsiE[iDim] = psiVarGrad[nVar - 1][iDim];
          for (jDim = 0; jDim < nDim; jDim++) gradPhi[iDim][jDim] = psiVarGrad[iDim + 1][jDim];
        }

        /*--- Impose dPhiEDn = 0 (adiabatic walls with frozen viscosity). Note
           that this is where a different adjoint boundary condition for temperature
           could be imposed. ---*/
        dPhiEDn = 0.0;

        if (nDim == 2) {
          /*--- Compute the adjoint stress tensor ---*/
          sigmaXx = viscDens * (FOUR3 * gradPhi[0][0] - TWO3 * gradPhi[1][1]);
          sigmaYy = viscDens * (-TWO3 * gradPhi[0][0] + FOUR3 * gradPhi[1][1]);
          sigmaXy = viscDens * (gradPhi[1][0] + gradPhi[0][1]);
          sigmaXx5 = viscDens * (FOUR3 * velocity[0] * gradPsiE[0] - TWO3 * velocity[1] * gradPsiE[1]);
          sigmaYy5 = viscDens * (-TWO3 * velocity[0] * gradPsiE[0] + FOUR3 * velocity[1] * gradPsiE[1]);
          sigmaXy5 = viscDens * (velocity[0] * gradPsiE[1] + velocity[1] * gradPsiE[0]);
          sigma5 = xiDens * dPhiEDn;
          etaXx = sigmaXx + sigmaXx5;
          etaYy = sigmaYy + sigmaYy5;
          etaXy = sigmaXy + sigmaXy5;

          /*--- Viscous flux at the wall node (adjoint density & energy only) ---*/
          resViscI[0] = -(velocity[0] * normal[0] * etaXx + velocity[1] * normal[1] * etaYy +
                          (velocity[0] * normal[1] + velocity[1] * normal[0]) * etaXy -
                          (sqVel - capPressure / (density * gammaMinusOne)) * sigma5);
          resViscI[1] = 0.0;
          resViscI[2] = 0.0;

        } else if (nDim == 3) {
          /*--- Compute the adjoint stress tensor ---*/
          sigmaXx = viscDens * (FOUR3 * gradPhi[0][0] - TWO3 * gradPhi[1][1] - TWO3 * gradPhi[2][2]);
          sigmaYy = viscDens * (-TWO3 * gradPhi[0][0] + FOUR3 * gradPhi[1][1] - TWO3 * gradPhi[2][2]);
          sigmaZz = viscDens * (-TWO3 * gradPhi[0][0] - TWO3 * gradPhi[1][1] + FOUR3 * gradPhi[2][2]);
          sigmaXy = viscDens * (gradPhi[1][0] + gradPhi[0][1]);
          sigmaXz = viscDens * (gradPhi[2][0] + gradPhi[0][2]);
          sigmaYz = viscDens * (gradPhi[2][1] + gradPhi[1][2]);
          sigmaXx5 = viscDens * (FOUR3 * velocity[0] * gradPsiE[0] - TWO3 * velocity[1] * gradPsiE[1] -
                                 TWO3 * velocity[2] * gradPsiE[2]);
          sigmaYy5 = viscDens * (-TWO3 * velocity[0] * gradPsiE[0] + FOUR3 * velocity[1] * gradPsiE[1] -
                                 TWO3 * velocity[2] * gradPsiE[2]);
          sigmaZz5 = viscDens * (-TWO3 * velocity[0] * gradPsiE[0] - TWO3 * velocity[1] * gradPsiE[1] +
                                 FOUR3 * velocity[2] * gradPsiE[2]);
          sigmaXy5 = viscDens * (velocity[0] * gradPsiE[1] + velocity[1] * gradPsiE[0]);
          sigmaXz5 = viscDens * (velocity[0] * gradPsiE[2] + velocity[2] * gradPsiE[0]);
          sigmaYz5 = viscDens * (velocity[1] * gradPsiE[2] + velocity[2] * gradPsiE[1]);
          sigma5 = xiDens * dPhiEDn;
          etaXx = sigmaXx + sigmaXx5;
          etaYy = sigmaYy + sigmaYy5;
          etaZz = sigmaZz + sigmaZz5;
          etaXy = sigmaXy + sigmaXy5;
          etaXz = sigmaXz + sigmaXz5;
          etaYz = sigmaYz + sigmaYz5;

          /*--- Viscous flux at the wall node (adjoint density & energy only) ---*/
          resViscI[0] =
              -(velocity[0] * normal[0] * etaXx + velocity[1] * normal[1] * etaYy + velocity[2] * normal[2] * etaZz +
                (velocity[0] * normal[1] + velocity[1] * normal[0]) * etaXy +
                (velocity[0] * normal[2] + velocity[2] * normal[0]) * etaXz +
                (velocity[2] * normal[1] + velocity[1] * normal[2]) * etaYz -
                (sqVel - capPressure / (density * gammaMinusOne)) * sigma5);
          resViscI[1] = 0.0;
          resViscI[2] = 0.0;
          resViscI[3] = 0.0;
        }
      }

      /*--- Update convective and viscous residuals ---*/
      linSysRes.AddBlock(iPoint, resConvI);
      linSysRes.SubtractBlock(iPoint, resViscI);
      if (implicit) {
        jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  for (iDim = 0; iDim < nDim; iDim++) delete[] tau[iDim];
  delete[] tau;
  delete[] psi;
  delete[] velocity;
  delete[] normal;
  delete[] gradPsiE;
  for (iDim = 0; iDim < nDim; iDim++) delete[] gradPhi[iDim];
  delete[] gradPhi;
  delete[] dPoRho2;
}
