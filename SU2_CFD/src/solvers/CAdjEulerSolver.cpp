/*!
 * \file CAdjEulerSolver.cpp
 * \brief Main subroutines for solving Euler adjoint problems.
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

#include "../../include/solvers/CAdjEulerSolver.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

CAdjEulerSolver::CAdjEulerSolver() : CSolver() {
  SU2_ZONE_SCOPED

  /*--- Array initialization ---*/
  phiInf = nullptr;
  sensMach = nullptr;
  sensAoA = nullptr;
  sensGeo = nullptr;
  sensPress = nullptr;
  sensTemp = nullptr;
  sensBPress = nullptr;
  jacobianAxisymmetric = nullptr;
  cSensitivity = nullptr;
  flowPrimVarI = nullptr;
  flowPrimVarJ = nullptr;
}

CAdjEulerSolver::CAdjEulerSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh) : CSolver() {
  SU2_ZONE_SCOPED
  unsigned long iPoint, iVertex, iMarker, jMarker;
  string textLine, meshFilename;
  unsigned short iDim, iVar;
  ifstream restartFile;
  string filename, adjExt;
  su2double myAreaMonitored, *normal;

  adjoint = true;

  bool restart = config->GetRestart();

  bool axisymmetric = config->GetAxisymmetric();

  su2double refArea = config->GetRefArea();
  su2double refDensity = config->GetDensityFreeStreamND();
  su2double gasConstant = config->GetGasConstantND();
  su2double machMotion = config->GetMachMotion();
  su2double refVel2, mach2Vel, weightObjFunc, factor;
  su2double* velocityInf;
  string markerTag, monitoringTag;
  unsigned short iMarkerMonitoring, objFunc;
  bool gridMovement = config->GetGridMovement();

  /*--- Array initialization ---*/

  phiInf = nullptr;
  sensMach = nullptr;
  sensAoA = nullptr;
  sensGeo = nullptr;
  sensPress = nullptr;
  sensTemp = nullptr;
  sensBPress = nullptr;
  jacobianAxisymmetric = nullptr;
  cSensitivity = nullptr;
  flowPrimVarI = nullptr;
  flowPrimVarJ = nullptr;

  /*--- Set the gamma value ---*/
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  /*--- Define geometry constans in the solver structure ---*/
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

  /*--- Define some auxiliary vectors related to the residual ---*/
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

  /*--- Define some auxiliary vectors related to the solution ---*/
  solution = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) solution[iVar] = 0.0;
  solutionI = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) solutionI[iVar] = 0.0;
  solutionJ = new su2double[nVar];
  for (iVar = 0; iVar < nVar; iVar++) solutionJ[iVar] = 0.0;

  /*--- Define some auxiliary arrays related to the flow solution ---*/
  flowPrimVarI = new su2double[nDim + 7]();
  flowPrimVarJ = new su2double[nDim + 7]();

  /*--- Define some auxiliary vectors related to the geometry ---*/
  auxVector = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) auxVector[iDim] = 0.0;
  vectorI = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) vectorI[iDim] = 0.0;
  vectorJ = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) vectorJ[iDim] = 0.0;

  /*--- Define some auxiliary vectors related to the undivided lapalacian ---*/
  if (config->GetKindConvNumSchemeAdjFlow() == SPACE_CENTERED) {
    iPointUndLapl.resize(nPoint);
    jPointUndLapl.resize(nPoint);
  }

  /*--- Point to point Jacobians. These are always defined because
   they are also used for sensitivity calculations. ---*/
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }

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

    if (rank == MASTER_NODE)
      cout << "Initialize Jacobian structure (Adjoint Euler). MG level: " << iMesh << "." << endl;
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);

    if (axisymmetric) {
      jacobianAxisymmetric = new su2double*[nVar];
      for (iVar = 0; iVar < nVar; iVar++) jacobianAxisymmetric[iVar] = new su2double[nVar];
    }
  } else {
    if (rank == MASTER_NODE)
      cout << "Explicit scheme. No Jacobian structure (Adjoint Euler). MG level: " << iMesh << "." << endl;
  }

  /*--- Sensitivity definition and coefficient in all the markers ---*/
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

  /*--- Store the value of the characteristic primitive variables index at the boundaries ---*/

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

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    sensGeo[iMarker] = 0.0;
    sensMach[iMarker] = 0.0;
    sensAoA[iMarker] = 0.0;
    sensPress[iMarker] = 0.0;
    sensTemp[iMarker] = 0.0;
    sensBPress[iMarker] = 0.0;
    for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) cSensitivity[iMarker][iVertex] = 0.0;
  }

  /*--- Adjoint flow at the inifinity, initialization stuff ---*/
  psiRhoInf = 0.0;
  psiEInf = 0.0;
  phiInf = new su2double[nDim];
  phiInf[0] = 0.0;
  phiInf[1] = 0.0;
  if (nDim == 3) phiInf[2] = 0.0;

  /*--- If outflow objective, nonzero initialization ---*/
  if ((config->GetKindObjFunc() == SURFACE_TOTAL_PRESSURE)) {
    su2double soundSpeed, *velInf, r, vel2, vel;
    r = config->GetGasConstantND();
    velInf = config->GetVelocityFreeStreamND();
    vel2 = 0;
    for (iDim = 0; iDim < nDim; iDim++) vel2 += velInf[iDim] * velInf[iDim];
    vel = pow(vel2, 0.5);
    soundSpeed = pow(gamma * config->GetTemperatureFreeStreamND() * r, 0.5);
    psiEInf = gammaMinusOne * vel2 / (vel2 - pow(soundSpeed, 2.0)) * 0.5 / vel;
    psiRhoInf += psiEInf * (2 * soundSpeed * soundSpeed + vel2 * gammaMinusOne) / (2.0 * gammaMinusOne);
    // Assumes +x flow direction
    // Assume v.n = |v|, n = -v/|v|

    for (iDim = 0; iDim < nDim; iDim++) {
      phiInf[iDim] += psiEInf * (soundSpeed * soundSpeed / gammaMinusOne / vel2 - 1) * velInf[iDim];
      // Assumes n in direction of v
      phiInf[iDim] += velInf[iDim] / vel * (0.5);
    }
  }

  /*--- Initialize the solution with the far-field state everywhere. ---*/

  nodes = new CAdjEulerVariable(psiRhoInf, phiInf, psiEInf, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Read the restart metadata. ---*/

  if (restart && (iMesh == MESH_0)) {
    meshFilename = config->GetSolutionAdjFileName();
    filename = config->GetObjFuncExtension(meshFilename);
    //    Read_SU2_Restart_Metadata(geometry, config, true, filename);
  }

  /*--- Define solver parameters needed for execution of destructor ---*/

  spaceCentered = config->GetKindConvNumSchemeAdjFlow() == SPACE_CENTERED;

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

  solverName = "ADJ.FLOW";
}

CAdjEulerSolver::~CAdjEulerSolver() {
  SU2_ZONE_SCOPED
  unsigned short iVar, iMarker;

  delete[] phiInf;
  delete[] sensMach;
  delete[] sensAoA;
  delete[] sensGeo;
  delete[] sensPress;
  delete[] sensTemp;
  delete[] sensBPress;
  delete[] flowPrimVarI;
  delete[] flowPrimVarJ;

  if (jacobianAxisymmetric != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++) delete jacobianAxisymmetric[iVar];
    delete[] jacobianAxisymmetric;
  }

  if (cSensitivity != nullptr) {
    for (iMarker = 0; iMarker < nMarker; iMarker++) delete[] cSensitivity[iMarker];
    delete[] cSensitivity;
  }

  delete nodes;
}

void CAdjEulerSolver::SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                                  unsigned long iteration) {
  SU2_ZONE_SCOPED

  /*--- Use the flow solution to update the time step
   *    The time step depends on the characteristic velocity, which is the same
   *    for the adjoint and flow solutions, albeit in the opposite direction. ---*/
  solverContainer[FLOW_SOL]->SetTimeStep(geometry, solverContainer, config, iMesh, iteration);
}

void CAdjEulerSolver::SetMPIActDisk(CSolver** solverContainer, CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iter, iPoint, iVertex, jVertex, iPointTotal, bufferSendNPointTotal = 0, iGlobalIndex, iGlobal;
  unsigned short iVar, iMarker, jMarker;
  long nDomain = 0, iDomain, jDomain;

  /*--- MPI status and request arrays for non-blocking communications ---*/

  SU2_MPI::Status status;
  SU2_MPI::Request req;

  /*--- Define buffer vector interior domain ---*/

  su2double* bufferSendAdjVar = nullptr;
  auto* iAdjVar = new su2double[nVar];

  auto* nPointTotalS = new unsigned long[size];
  auto* nPointTotalR = new unsigned long[size];

  unsigned long bufferSizeAdjVar = 0;
  unsigned long pointTotalCounter = 0;

  /*--- Allocate the memory that we only need if we have MPI support ---*/

  su2double* bufferReceiveAdjVar = nullptr;

  /*--- Basic dimensionalization ---*/

  nDomain = size;

  /*--- This loop gets the array sizes of points for each
   rank to send to each other rank. ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- Loop over the markers to perform the dimensionalizaton
     of the domain variables ---*/

    bufferSendNPointTotal = 0;

    /*--- Loop over all of the markers and count the number of each
     type of point and element that needs to be sent. ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          jDomain = geometry->vertex[iMarker][iVertex]->GetDonorProcessor();
          if ((iDomain == jDomain) && (geometry->nodes->GetDomain(iPoint))) {
            bufferSendNPointTotal++;
          }
        }
      }
    }

    /*--- Store the counts on a partition by partition basis. ---*/

    nPointTotalS[iDomain] = bufferSendNPointTotal;

    /*--- Total counts for allocating send buffers below ---*/

    bufferSizeAdjVar += nPointTotalS[iDomain] * (nVar + 3);
  }

  /*--- Allocate the buffer vectors in the appropiate domain (master, iDomain) ---*/

  bufferSendAdjVar = new su2double[bufferSizeAdjVar];

  /*--- Now that we know the sizes of the point, we can
   allocate and send the information in large chunks to all processors. ---*/

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- A rank does not communicate with itself through MPI ---*/

    if (rank != iDomain) {
      /*--- Communicate the counts to iDomain with non-blocking sends ---*/

      SU2_MPI::Isend(&nPointTotalS[iDomain], 1, MPI_UNSIGNED_LONG, iDomain, iDomain, SU2_MPI::GetComm(), &req);
      SU2_MPI::RequestFree(&req);

    } else {
      /*--- If iDomain = rank, we simply copy values into place in memory ---*/

      nPointTotalR[iDomain] = nPointTotalS[iDomain];
    }

    /*--- Receive the counts. All processors are sending their counters to
     iDomain up above, so only iDomain needs to perform the recv here from
     all other ranks. ---*/

    if (rank == iDomain) {
      for (jDomain = 0; jDomain < size; jDomain++) {
        /*--- A rank does not communicate with itself through MPI ---*/

        if (rank != jDomain) {
          /*--- Recv the data by probing for the current sender, jDomain,
           first and then receiving the values from it. ---*/

          SU2_MPI::Recv(&nPointTotalR[jDomain], 1, MPI_UNSIGNED_LONG, jDomain, rank, SU2_MPI::GetComm(), &status);
        }
      }
    }
  }

  /*--- Wait for the non-blocking sends to complete. ---*/

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Initialize the counters for the larger send buffers (by domain) ---*/

  pointTotalCounter = 0;

  for (iDomain = 0; iDomain < nDomain; iDomain++) {
    /*--- Set the value of the interior geometry. Initialize counters. ---*/

    iPointTotal = 0;

    /*--- Load up the actual values into the buffers for sending. ---*/

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
          (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          jDomain = geometry->vertex[iMarker][iVertex]->GetDonorProcessor();
          if ((iDomain == jDomain) && (geometry->nodes->GetDomain(iPoint))) {
            iGlobalIndex = geometry->nodes->GetGlobalIndex(iPoint);
            jVertex = geometry->vertex[iMarker][iVertex]->GetDonorVertex();
            jMarker = geometry->vertex[iMarker][iVertex]->GetDonorMarker();

            for (iVar = 0; iVar < nVar; iVar++) {
              bufferSendAdjVar[(nVar + 3) * (pointTotalCounter + iPointTotal) + iVar] =
                  nodes->GetSolution(iPoint, iVar);
            }
            bufferSendAdjVar[(nVar + 3) * (pointTotalCounter + iPointTotal) + (nVar + 0)] = su2double(iGlobalIndex);
            bufferSendAdjVar[(nVar + 3) * (pointTotalCounter + iPointTotal) + (nVar + 1)] = su2double(jVertex);
            bufferSendAdjVar[(nVar + 3) * (pointTotalCounter + iPointTotal) + (nVar + 2)] = su2double(jMarker);

            iPointTotal++;
          }
        }
      }
    }

    /*--- Send the buffers with the geometrical information ---*/

    if (iDomain != rank) {
      /*--- Communicate the coordinates, global index, colors, and element
       date to iDomain with non-blocking sends. ---*/

      SU2_MPI::Isend(&bufferSendAdjVar[pointTotalCounter * (nVar + 3)], nPointTotalS[iDomain] * (nVar + 3), MPI_DOUBLE,
                     iDomain, iDomain, SU2_MPI::GetComm(), &req);
      SU2_MPI::RequestFree(&req);
    }

    else {
      /*--- Allocate local memory for the local recv of the elements ---*/

      bufferReceiveAdjVar = new su2double[nPointTotalS[iDomain] * (nVar + 3)];

      for (iter = 0; iter < nPointTotalS[iDomain] * (nVar + 3); iter++)
        bufferReceiveAdjVar[iter] = bufferSendAdjVar[pointTotalCounter * (nVar + 3) + iter];

      /*--- Recv the point data from ourselves (same procedure as above) ---*/

      for (iPoint = 0; iPoint < nPointTotalR[iDomain]; iPoint++) {
        iGlobal = SU2_TYPE::Int(bufferReceiveAdjVar[iPoint * (nVar + 3) + (nVar + 0)]);
        iVertex = SU2_TYPE::Int(bufferReceiveAdjVar[iPoint * (nVar + 3) + (nVar + 1)]);
        iMarker = SU2_TYPE::Int(bufferReceiveAdjVar[iPoint * (nVar + 3) + (nVar + 2)]);
        for (iVar = 0; iVar < nVar; iVar++) iAdjVar[iVar] = bufferReceiveAdjVar[iPoint * (nVar + 3) + iVar];

        for (iVar = 0; iVar < nVar; iVar++) SetDonorAdjVar(iMarker, iVertex, iVar, iAdjVar[iVar]);

        SetDonorGlobalIndex(iMarker, iVertex, iGlobal);
      }

      /*--- Delete memory for recv the point stuff ---*/

      delete[] bufferReceiveAdjVar;
    }

    /*--- Increment the counters for the send buffers (iDomain loop) ---*/

    pointTotalCounter += iPointTotal;
  }

  /*--- Wait for the non-blocking sends to complete. ---*/

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- The next section begins the recv of all data for the interior
   points/elements in the mesh. First, create the domain structures for
   the points on this rank. First, we recv all of the point data ---*/

  for (iDomain = 0; iDomain < size; iDomain++) {
    if (rank != iDomain) {
#ifdef HAVE_MPI

      /*--- Allocate the receive buffer vector. Send the colors so that we
       know whether what we recv is an owned or halo node. ---*/

      bufferReceiveAdjVar = new su2double[nPointTotalR[iDomain] * nVar];

      /*--- Receive the buffers with the coords, global index, and colors ---*/

      SU2_MPI::Recv(bufferReceiveAdjVar, nPointTotalR[iDomain] * (nVar + 3), MPI_DOUBLE, iDomain, rank,
                    SU2_MPI::GetComm(), &status);

      /*--- Loop over all of the points that we have recv'd and store the
       coords, global index vertex and markers ---*/

      for (iPoint = 0; iPoint < nPointTotalR[iDomain]; iPoint++) {
        iGlobal = SU2_TYPE::Int(bufferReceiveAdjVar[iPoint * (nVar + 3) + (nVar + 0)]);
        iVertex = SU2_TYPE::Int(bufferReceiveAdjVar[iPoint * (nVar + 3) + (nVar + 1)]);
        iMarker = SU2_TYPE::Int(bufferReceiveAdjVar[iPoint * (nVar + 3) + (nVar + 2)]);
        for (iVar = 0; iVar < nVar; iVar++) iAdjVar[iVar] = bufferReceiveAdjVar[iPoint * (nVar + 3) + iVar];

        for (iVar = 0; iVar < nVar; iVar++) SetDonorAdjVar(iMarker, iVertex, iVar, iAdjVar[iVar]);

        SetDonorGlobalIndex(iMarker, iVertex, iGlobal);
      }

      /*--- Delete memory for recv the point stuff ---*/

      delete[] bufferReceiveAdjVar;

#endif
    }
  }

  /*--- Wait for the non-blocking sends to complete. ---*/

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Free all of the memory used for communicating points and elements ---*/

  delete[] bufferSendAdjVar;

  /*--- Release all of the temporary memory ---*/

  delete[] nPointTotalS;
  delete[] nPointTotalR;
  delete[] iAdjVar;
}

void CAdjEulerSolver::SetForceProjVector(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  su2double *forceProjVector, x = 0.0, y = 0.0, z = 0.0, *normal, cd, cl, cp, cpTarget, ct, cq, xOrigin, yOrigin,
                              zOrigin, wDrag, area, invCD, clcd2, invCQ, ctrcq2;
  unsigned short iMarker, jMarker, iMarkerMonitoring, iDim;
  unsigned long iVertex, iPoint;
  string markerTag, monitoringTag;
  su2double weightObjFunc = 1.0;
  su2double* forceProjVector2;

  su2double alpha = (config->GetAoA() * PI_NUMBER) / 180.0;
  su2double beta = (config->GetAoS() * PI_NUMBER) / 180.0;
  su2double refLength = config->GetRefLength();
  const auto refOriginMoment = config->GetRefOriginMoment(0);
  su2double dCDDCL = config->GetdCDDCL();
  su2double dCMxDCL = config->GetdCMxDCL();
  su2double dCMyDCL = config->GetdCMyDCL();
  su2double dCMzDCL = config->GetdCMzDCL();
  bool fixedCL = config->GetFixedCLMode();

  forceProjVector = new su2double[nDim];

  /*--- Compute coefficients needed for objective function evaluation. ---*/

  cd = solverContainer[FLOW_SOL]->GetTotalCD();
  cl = solverContainer[FLOW_SOL]->GetTotalCL();
  ct = solverContainer[FLOW_SOL]->GetTotalCT();
  cq = solverContainer[FLOW_SOL]->GetTotalCQ();
  invCD = 1.0 / cd;
  clcd2 = cl / (cd * cd);
  invCQ = 1.0 / cq;
  ctrcq2 = ct / (refLength * cq * cq);

  xOrigin = refOriginMoment[0];
  yOrigin = refOriginMoment[1];
  zOrigin = refOriginMoment[2];

  /*--- Evaluate the boundary condition coefficients,
   Since there may be more than one objective per marker, first we have to set all Force projection vectors to 0 ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) && (config->GetMarkerAllMonitoring(iMarker) == YES))
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        for (iDim = 0; iDim < nDim; iDim++) forceProjVector[iDim] = 0.0;
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        nodes->SetForceProjVector(iPoint, forceProjVector);
      }
  }

  /*--- Find the matching iMarker ---*/

  for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    weightObjFunc = config->GetWeightObjFunc(iMarkerMonitoring);
    monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
    for (jMarker = 0; jMarker < nMarker; jMarker++) {
      markerTag = config->GetMarkerAllTagBound(jMarker);
      if (monitoringTag == markerTag) iMarker = jMarker;
    }

    if ((iMarker < nMarker) && (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) &&
        (config->GetMarkerAllMonitoring(iMarker) == YES)) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        x = geometry->nodes->GetCoord(iPoint, 0);
        y = geometry->nodes->GetCoord(iPoint, 1);
        if (nDim == 3) z = geometry->nodes->GetCoord(iPoint, 2);

        normal = geometry->vertex[iMarker][iVertex]->GetNormal();
        forceProjVector2 = nodes->GetForceProjVector(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) forceProjVector[iDim] = forceProjVector2[iDim];

        switch (config->GetKindObjFunc(iMarkerMonitoring)) {
          case DRAG_COEFFICIENT:
            if (nDim == 2) {
              forceProjVector[0] += weightObjFunc * cos(alpha);
              forceProjVector[1] += weightObjFunc * sin(alpha);

              /*--- Modification to run at a fixed cl and CM value ---*/

              if (fixedCL) {
                forceProjVector[0] += dCDDCL * weightObjFunc * sin(alpha);
                forceProjVector[1] -= dCDDCL * weightObjFunc * cos(alpha);
              }
            }
            if (nDim == 3) {
              forceProjVector[0] += weightObjFunc * cos(alpha) * cos(beta);
              forceProjVector[1] += weightObjFunc * sin(beta);
              forceProjVector[2] += weightObjFunc * sin(alpha) * cos(beta);

              /*--- Modification to run at a fixed cl value ---*/

              if (fixedCL) {
                forceProjVector[0] += dCDDCL * weightObjFunc * sin(alpha);
                forceProjVector[1] -= 0.0;
                forceProjVector[2] -= dCDDCL * weightObjFunc * cos(alpha);
              }
            }
            break;
          case LIFT_COEFFICIENT:
            if (nDim == 2) {
              forceProjVector[0] += -weightObjFunc * sin(alpha);
              forceProjVector[1] += weightObjFunc * cos(alpha);
            }
            if (nDim == 3) {
              forceProjVector[0] += -weightObjFunc * sin(alpha);
              forceProjVector[1] = 0.0;
              forceProjVector[2] += weightObjFunc * cos(alpha);
            }
            break;
          case SIDEFORCE_COEFFICIENT:
            if (nDim == 2) {
              SU2_MPI::Error("This functional is not possible in 2D!!", CURRENT_FUNCTION);
            }
            if (nDim == 3) {
              forceProjVector[0] += -weightObjFunc * sin(beta) * cos(alpha);
              forceProjVector[1] += weightObjFunc * cos(beta);
              forceProjVector[2] += -weightObjFunc * sin(beta) * sin(alpha);
            }
            break;
          case INVERSE_DESIGN_PRESSURE:
            cp = solverContainer[FLOW_SOL]->GetCPressure(iMarker, iVertex);
            cpTarget = solverContainer[FLOW_SOL]->GetCPressureTarget(iMarker, iVertex);
            area = sqrt(normal[0] * normal[0] + normal[1] * normal[1]);
            if (nDim == 3) area = sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
            forceProjVector[0] += -weightObjFunc * 2.0 * (cp - cpTarget) * normal[0] / area;
            forceProjVector[1] += -weightObjFunc * 2.0 * (cp - cpTarget) * normal[1] / area;
            if (nDim == 3) forceProjVector[2] += -weightObjFunc * 2.0 * (cp - cpTarget) * normal[2] / area;
            break;
          case MOMENT_X_COEFFICIENT:
            if (nDim == 2) {
              SU2_MPI::Error("This functional is not possible in 2D!!", CURRENT_FUNCTION);
            }
            if (nDim == 3) {
              forceProjVector[0] += 0.0;
              forceProjVector[1] += -weightObjFunc * (z - zOrigin) / refLength;
              forceProjVector[2] += weightObjFunc * (y - yOrigin) / refLength;

              /*--- Modification to run at a fixed cl value ---*/

              if (fixedCL) {
                forceProjVector[0] += dCMxDCL * weightObjFunc * sin(alpha);
                forceProjVector[1] -= 0.0;
                forceProjVector[2] -= dCMxDCL * weightObjFunc * cos(alpha);
              }
            }
            break;
          case MOMENT_Y_COEFFICIENT:
            if (nDim == 2) {
              SU2_MPI::Error("This functional is not possible in 2D!!", CURRENT_FUNCTION);
            }
            if (nDim == 3) {
              forceProjVector[0] += weightObjFunc * (z - zOrigin) / refLength;
              forceProjVector[1] += 0.0;
              forceProjVector[2] += -weightObjFunc * (x - xOrigin) / refLength;

              /*--- Modification to run at a fixed cl value ---*/

              if (fixedCL) {
                forceProjVector[0] += dCMyDCL * weightObjFunc * sin(alpha);
                forceProjVector[1] -= 0.0;
                forceProjVector[2] -= dCMyDCL * weightObjFunc * cos(alpha);
              }
            }
            break;
          case MOMENT_Z_COEFFICIENT:
            if (nDim == 2) {
              forceProjVector[0] += -weightObjFunc * (y - yOrigin) / refLength;
              forceProjVector[1] += weightObjFunc * (x - xOrigin) / refLength;

              /*--- Modification to run at a fixed cl and CM value ---*/

              if (fixedCL) {
                forceProjVector[0] += dCMzDCL * weightObjFunc * sin(alpha);
                forceProjVector[1] -= dCMzDCL * weightObjFunc * cos(alpha);
              }
            }
            if (nDim == 3) {
              forceProjVector[0] += -weightObjFunc * (y - yOrigin) / refLength;
              forceProjVector[1] += weightObjFunc * (x - xOrigin) / refLength;
              forceProjVector[2] += 0;

              /*--- Modification to run at a fixed cl value ---*/

              if (fixedCL) {
                forceProjVector[0] += dCMzDCL * weightObjFunc * sin(alpha);
                forceProjVector[1] -= 0.0;
                forceProjVector[2] -= dCMzDCL * weightObjFunc * cos(alpha);
              }
            }
            break;
          case EFFICIENCY:
            if (nDim == 2) {
              forceProjVector[0] += -weightObjFunc * (invCD * sin(alpha) + clcd2 * cos(alpha));
              forceProjVector[1] += weightObjFunc * (invCD * cos(alpha) - clcd2 * sin(alpha));
            }
            if (nDim == 3) {
              forceProjVector[0] += -weightObjFunc * (invCD * sin(alpha) + clcd2 * cos(alpha) * cos(beta));
              forceProjVector[1] += -weightObjFunc * clcd2 * sin(beta);
              forceProjVector[2] += weightObjFunc * (invCD * cos(alpha) - clcd2 * sin(alpha) * cos(beta));
            }
            break;
          case EQUIVALENT_AREA:
            wDrag = weightObjFunc * config->GetWeightCd();
            if (nDim == 2) {
              forceProjVector[0] = cos(alpha) * wDrag;
              forceProjVector[1] = sin(alpha) * wDrag;
            }
            if (nDim == 3) {
              forceProjVector[0] = cos(alpha) * cos(beta) * wDrag;
              forceProjVector[1] = sin(beta) * wDrag;
              forceProjVector[2] = sin(alpha) * cos(beta) * wDrag;
            }
            break;
          case NEARFIELD_PRESSURE:
            wDrag = weightObjFunc * config->GetWeightCd();
            if (nDim == 2) {
              forceProjVector[0] = cos(alpha) * wDrag;
              forceProjVector[1] = sin(alpha) * wDrag;
            }
            if (nDim == 3) {
              forceProjVector[0] = cos(alpha) * cos(beta) * wDrag;
              forceProjVector[1] = sin(beta) * wDrag;
              forceProjVector[2] = sin(alpha) * cos(beta) * wDrag;
            }
            break;
          case FORCE_X_COEFFICIENT:
            if (nDim == 2) {
              forceProjVector[0] += weightObjFunc * 1.0;
              forceProjVector[1] += 0.0;
            }
            if (nDim == 3) {
              forceProjVector[0] += weightObjFunc * 1.0;
              forceProjVector[1] += 0.0;
              forceProjVector[2] += 0.0;
            }
            break;
          case FORCE_Y_COEFFICIENT:
            if (nDim == 2) {
              forceProjVector[0] += 0.0;
              forceProjVector[1] += weightObjFunc * 1.0;
            }
            if (nDim == 3) {
              forceProjVector[0] += 0.0;
              forceProjVector[1] += weightObjFunc * 1.0;
              forceProjVector[2] += 0.0;
            }
            break;
          case FORCE_Z_COEFFICIENT:
            if (nDim == 2) {
              SU2_MPI::Error("This functional is not possible in 2D!!", CURRENT_FUNCTION);
            }
            if (nDim == 3) {
              forceProjVector[0] += 0.0;
              forceProjVector[1] += 0.0;
              forceProjVector[2] += weightObjFunc * 1.0;
            }
            break;
          case THRUST_COEFFICIENT:
            if (nDim == 2) {
              SU2_MPI::Error("This functional is not possible in 2D!!", CURRENT_FUNCTION);
            }
            if (nDim == 3) {
              forceProjVector[0] += 0.0;
              forceProjVector[1] += 0.0;
              forceProjVector[2] += weightObjFunc * 1.0;
            }
            break;
          case TORQUE_COEFFICIENT:
            if (nDim == 2) {
              forceProjVector[0] += weightObjFunc * (y - yOrigin) / refLength;
              forceProjVector[1] += -weightObjFunc * (x - xOrigin) / refLength;
            }
            if (nDim == 3) {
              forceProjVector[0] += weightObjFunc * (y - yOrigin) / refLength;
              forceProjVector[1] += -weightObjFunc * (x - xOrigin) / refLength;
              forceProjVector[2] += 0;
            }
            break;
          case FIGURE_OF_MERIT:
            if (nDim == 2) {
              SU2_MPI::Error("This functional is not possible in 2D!!", CURRENT_FUNCTION);
            }
            if (nDim == 3) {
              forceProjVector[0] += -weightObjFunc * invCQ;
              forceProjVector[1] += -weightObjFunc * ctrcq2 * (z - zOrigin);
              forceProjVector[2] += weightObjFunc * ctrcq2 * (y - yOrigin);
            }
            break;

          default:
            break;
        }

        /*--- Store the force projection vector at this node ---*/

        nodes->SetForceProjVector(iPoint, forceProjVector);
      }
    }
  }
  delete[] forceProjVector;
}

void CAdjEulerSolver::SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                                          unsigned long timeIter) {
  SU2_ZONE_SCOPED

  const bool restart = config->GetRestart();
  const bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                         (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));

  /*--- If restart solution, then interpolate the flow solution to
   all the multigrid levels, this is important with the dual time strategy ---*/
  if (restart) {
    for (auto iMesh = 1ul; iMesh <= config->GetnMGLevels(); iMesh++) {
      MultigridRestriction(*geometry[iMesh - 1], solverContainer[iMesh - 1][ADJFLOW_SOL]->GetNodes()->GetSolution(),
                           *geometry[iMesh], solverContainer[iMesh][ADJFLOW_SOL]->GetNodes()->GetSolution());
      solverContainer[iMesh][ADJFLOW_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
      solverContainer[iMesh][ADJFLOW_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    }
  }

  /*--- The value of the solution for the first iteration of the dual time ---*/
  for (auto iMesh = 0ul; iMesh <= config->GetnMGLevels(); iMesh++) {
    if ((timeIter == 0) && (dualTime)) {
      solverContainer[iMesh][ADJFLOW_SOL]->GetNodes()->SetSolutionTimeN();
      solverContainer[iMesh][ADJFLOW_SOL]->GetNodes()->SetSolutionTimeN1();
    }
  }
}

void CAdjEulerSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                    unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                    bool output) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, nonPhysicalPoints = 0;
  su2double sharpEdgeDistance;
  bool physical = true;

  /*--- Retrieve information about the spatial and temporal integration for the
   adjoint equations (note that the flow problem may use different methods). ---*/

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool muscl = config->GetMUSCLAdjFlow();
  bool limiter = (config->GetKindSlopeLimitAdjFlow() != LIMITER::NONE);
  bool center = (config->GetKindConvNumSchemeAdjFlow() == SPACE_CENTERED);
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

  if ((muscl) && (iMesh == MESH_0)) {
    /*--- Gradient computation for MUSCL reconstruction. ---*/

    if (config->GetKindGradientMethodRecon() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, 1, true);
    if (config->GetKindGradientMethodRecon() == LEAST_SQUARES) SetSolutionGradientLS(geometry, config, 1, true);
    if (config->GetKindGradientMethodRecon() == WEIGHTED_LEAST_SQUARES)
      SetSolutionGradientLS(geometry, config, 1, true);

    /*--- Limiter computation ---*/

    if (limiter && !output) SetSolutionLimiter(geometry, config);
  }

  /*--- Artificial dissipation for centered schemes ---*/

  if (center) {
    if ((centerJst) && (iMesh == MESH_0)) {
      SetCenteredDissipationSensor(geometry, config);
      SetUndividedLaplacian(geometry, config);
      if (config->GetKindGradientMethod() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, 1);
      if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) SetSolutionGradientLS(geometry, config, 1);
    }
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

void CAdjEulerSolver::CenteredResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                       CConfig* config, unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[CONV_TERM];

  unsigned long iEdge, iPoint, jPoint;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool jstScheme = ((config->GetKindCenteredAdjFlow() == CENTERED::JST) && (iMesh == MESH_0));
  bool gridMovement = config->GetGridMovement();

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge, normal, and neighbors---*/

    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));
    numerics->SetNeighbor(geometry->nodes->GetnNeighbor(iPoint), geometry->nodes->GetnNeighbor(jPoint));

    /*--- Adjoint variables w/o reconstruction ---*/

    numerics->SetAdjointVar(nodes->GetSolution(iPoint), nodes->GetSolution(jPoint));

    /*--- Conservative variables w/o reconstruction ---*/

    numerics->SetConservative(solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint),
                              solverContainer[FLOW_SOL]->GetNodes()->GetSolution(jPoint));

    numerics->SetSoundSpeed(solverContainer[FLOW_SOL]->GetNodes()->GetSoundSpeed(iPoint),
                            solverContainer[FLOW_SOL]->GetNodes()->GetSoundSpeed(jPoint));
    numerics->SetEnthalpy(solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint),
                          solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(jPoint));

    numerics->SetLambda(solverContainer[FLOW_SOL]->GetNodes()->GetLambda(iPoint),
                        solverContainer[FLOW_SOL]->GetNodes()->GetLambda(jPoint));

    if (jstScheme) {
      numerics->SetUndividedLaplacian(nodes->GetUndividedLaplacian(iPoint), nodes->GetUndividedLaplacian(jPoint));
      numerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(jPoint));
    }

    /*--- Mesh motion ---*/

    if (gridMovement) {
      numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));
    }

    /*--- Compute residuals ---*/

    numerics->ComputeResidual(resConvI, resViscI, resConvJ, resViscJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj,
                              config);

    /*--- Update convective and artificial dissipation residuals ---*/

    linSysRes.SubtractBlock(iPoint, resConvI);
    linSysRes.SubtractBlock(jPoint, resConvJ);
    linSysRes.SubtractBlock(iPoint, resViscI);
    linSysRes.SubtractBlock(jPoint, resViscJ);

    /*--- Implicit contribution to the residual ---*/

    if (implicit) {
      jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      jacobian.SubtractBlock(iPoint, jPoint, jacobianIj);
      jacobian.SubtractBlock(jPoint, iPoint, jacobianJi);
      jacobian.SubtractBlock2Diag(jPoint, jacobianJj);
    }
  }
}

void CAdjEulerSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                     CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[CONV_TERM];

  su2double projectGradI, projectGradJ, *limiterI = nullptr, *limiterJ = nullptr, *psiI = nullptr, *psiJ = nullptr, *vI,
                                        *vJ;
  unsigned long iEdge, iPoint, jPoint, counterLocal = 0, counterGlobal = 0;
  unsigned short iDim, iVar;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool muscl = (config->GetMUSCLAdjFlow() && (iMesh == MESH_0));
  bool limiter = (config->GetKindSlopeLimitAdjFlow() != LIMITER::NONE);
  bool gridMovement = config->GetGridMovement();

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge and normal vectors ---*/

    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Adjoint variables w/o reconstruction ---*/

    psiI = nodes->GetSolution(iPoint);
    psiJ = nodes->GetSolution(jPoint);
    numerics->SetAdjointVar(psiI, psiJ);

    /*--- Primitive variables w/o reconstruction ---*/

    vI = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);
    vJ = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(jPoint);
    numerics->SetPrimitive(vI, vJ);

    /*--- Grid velocities for dynamic meshes ---*/

    if (gridMovement) {
      numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));
    }

    /*--- High order reconstruction using MUSCL strategy ---*/

    if (muscl) {
      for (iDim = 0; iDim < nDim; iDim++) {
        vectorI[iDim] = 0.5 * (geometry->nodes->GetCoord(jPoint, iDim) - geometry->nodes->GetCoord(iPoint, iDim));
        vectorJ[iDim] = 0.5 * (geometry->nodes->GetCoord(iPoint, iDim) - geometry->nodes->GetCoord(jPoint, iDim));
      }

      /*--- Adjoint variables using gradient reconstruction and limiters ---*/

      const auto gradientI = nodes->GetGradientReconstruction(iPoint);
      const auto gradientJ = nodes->GetGradientReconstruction(jPoint);

      if (limiter) {
        limiterI = nodes->GetLimiter(iPoint);
        limiterJ = nodes->GetLimiter(jPoint);
      }

      for (iVar = 0; iVar < nVar; iVar++) {
        projectGradI = 0;
        projectGradJ = 0;
        for (iDim = 0; iDim < nDim; iDim++) {
          projectGradI += vectorI[iDim] * gradientI[iVar][iDim];
          projectGradJ += vectorJ[iDim] * gradientJ[iVar][iDim];
        }
        if (limiter) {
          solutionI[iVar] = psiI[iVar] + projectGradI * limiterI[iDim];
          solutionJ[iVar] = psiJ[iVar] + projectGradJ * limiterJ[iDim];
        } else {
          solutionI[iVar] = psiI[iVar] + projectGradI;
          solutionJ[iVar] = psiJ[iVar] + projectGradJ;
        }
      }

      /* Check our reconstruction for exceeding bounds on the
       adjoint density. */

      su2double adjLimit = config->GetAdjointLimit();
      bool phiBoundI = (fabs(solutionI[0]) > adjLimit);
      bool phiBoundJ = (fabs(solutionJ[0]) > adjLimit);

      if (phiBoundI)
        nodes->SetNonPhysical(iPoint, true);
      else
        nodes->SetNonPhysical(iPoint, false);

      if (phiBoundJ)
        nodes->SetNonPhysical(jPoint, true);
      else
        nodes->SetNonPhysical(jPoint, false);

      /* Lastly, check for existing first-order points still active
       from previous iterations. */

      if (nodes->GetNonPhysical(iPoint)) {
        counterLocal++;
        for (iVar = 0; iVar < nVar; iVar++) solutionI[iVar] = psiI[iVar];
      }
      if (nodes->GetNonPhysical(jPoint)) {
        counterLocal++;
        for (iVar = 0; iVar < nVar; iVar++) solutionJ[iVar] = psiJ[iVar];
      }

      numerics->SetAdjointVar(solutionI, solutionJ);
    }

    /*--- Compute the residual---*/

    numerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

    /*--- Add and Subtract Residual ---*/

    linSysRes.SubtractBlock(iPoint, residualI);
    linSysRes.SubtractBlock(jPoint, residualJ);

    /*--- Implicit contribution to the residual ---*/

    if (implicit) {
      jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      jacobian.SubtractBlock(iPoint, jPoint, jacobianIj);
      jacobian.SubtractBlock(jPoint, iPoint, jacobianJi);
      jacobian.SubtractBlock2Diag(jPoint, jacobianJj);
    }
  }

  /*--- Warning message about non-physical reconstructions. ---*/

  if (config->GetCommLevel() == COMM_FULL) {
#ifdef HAVE_MPI
    SU2_MPI::Reduce(&counterLocal, &counterGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
#else
    counterGlobal = counterLocal;
#endif
    if (iMesh == MESH_0) config->SetNonphysicalReconstr(counterGlobal);
  }
}

void CAdjEulerSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                     CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[SOURCE_FIRST_TERM];

  unsigned short iVar;
  unsigned long iPoint;
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool rotatingFrame = config->GetRotatingFrame();
  bool axisymmetric = config->GetAxisymmetric();
  //  bool gravity        = (config->GetGravityForce() == YES);
  bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);

  /*--- Initialize the source residual to zero ---*/
  for (iVar = 0; iVar < nVar; iVar++) residual[iVar] = 0.0;

  if (rotatingFrame) {
    /*--- Loop over all points ---*/
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      /*--- Load the adjoint variables ---*/
      numerics->SetAdjointVar(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the adjoint rotating frame source residual ---*/
      numerics->ComputeResidual(residual, jacobianI, config);

      /*--- Add the source residual to the total ---*/
      linSysRes.AddBlock(iPoint, residual);

      /*--- Add the implicit Jacobian contribution ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, jacobianI);
    }
  }

  if (harmonicBalance) {
    su2double volume, source;

    /*--- loop over points ---*/
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      /*--- Get control volume ---*/
      volume = geometry->nodes->GetVolume(iPoint);

      /*--- Get stored harmonic balance source term ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        source = nodes->GetHarmonicBalanceSource(iPoint, iVar);
        residual[iVar] = source * volume;
      }

      /*--- Add Residual ---*/
      linSysRes.AddBlock(iPoint, residual);
    }
  }

  if (axisymmetric) {
    /*--- Zero out Jacobian structure ---*/
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++)
        for (unsigned short jVar = 0; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;
    }

    /*--- loop over points ---*/
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
      /*--- Set solution ---*/
      numerics->SetConservative(solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint),
                                solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint));

      /*--- Set adjoint variables ---*/
      numerics->SetAdjointVar(nodes->GetSolution(iPoint), nodes->GetSolution(iPoint));

      /*--- Set control volume ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Set coordinate ---*/
      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));

      /*--- Compute source term Residual ---*/
      numerics->ComputeResidual(residual, jacobianI, config);

      /*--- Add Residual ---*/
      linSysRes.AddBlock(iPoint, residual);

      /*--- Implicit part ---*/
      if (implicit) jacobian.AddBlock2Diag(iPoint, jacobianI);
    }
  }

  //  if (gravity) {
  //
  //  }
}

void CAdjEulerSolver::SourceTemplate(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                     CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED
}

void CAdjEulerSolver::SetCenteredDissipationSensor(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iPoint;
  su2double sharpEdgeDistance, eps, ds, scale, sensor, paramKappa2, paramKappa4;

  eps = config->GetVenkatLimiterCoeff() * config->GetRefElemLength();
  paramKappa2 = config->GetKappa2ndAdjFlow();
  paramKappa4 = config->GetKappa4thAdjFlow();

  if (paramKappa2 != 0.0)
    scale = 2.0 * paramKappa4 / paramKappa2;
  else
    scale = 0.0;

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    sharpEdgeDistance = (geometry->nodes->GetSharpEdgeDistance(iPoint) - config->GetAdjSharpLimiterCoeff() * eps);

    ds = 0.0;
    if (sharpEdgeDistance < -eps) ds = 1.0;
    if (fabs(sharpEdgeDistance) <= eps)
      ds = 1.0 -
           (0.5 * (1.0 + (sharpEdgeDistance / eps) + (1.0 / PI_NUMBER) * sin(PI_NUMBER * sharpEdgeDistance / eps)));
    if (sharpEdgeDistance > eps) ds = 0.0;

    sensor = scale * ds;

    nodes->SetSensor(iPoint, sensor);
  }

  /*--- MPI parallelization ---*/

  InitiateComms(geometry, config, MpiQuantities::SENSOR);
  CompleteComms(geometry, config, MpiQuantities::SENSOR);
}

void CAdjEulerSolver::ExplicitRKIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                          unsigned short iRKStep) {
  SU2_ZONE_SCOPED
  su2double *valResidual, *resTruncError, vol, delta, res;
  unsigned short iVar;
  unsigned long iPoint;

  su2double rkAlphaCoeff = config->GetAlphaRKStep(iRKStep);

  SetResToZero();

  /*--- Update the solution ---*/
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    vol = geometry->nodes->GetVolume(iPoint);
    delta = solverContainer[FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint) / vol;

    resTruncError = nodes->GetResTruncError(iPoint);
    valResidual = linSysRes.GetBlock(iPoint);

    for (iVar = 0; iVar < nVar; iVar++) {
      res = valResidual[iVar] + resTruncError[iVar];
      nodes->AddSolution(iPoint, iVar, -res * delta * rkAlphaCoeff);
      residualRMS[iVar] += res * res;
      AddResMax(iVar, fabs(res), geometry->nodes->GetGlobalIndex(iPoint), geometry->nodes->GetCoord(iPoint));
    }
  }

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Compute the root mean square residual ---*/
  SetResidualRMS(geometry, config);
}

void CAdjEulerSolver::ExplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED
  su2double *localResidual, *localResTruncError, vol, delta, res;
  unsigned short iVar;
  unsigned long iPoint;

  SetResToZero();

  /*--- Update the solution ---*/
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    vol = geometry->nodes->GetVolume(iPoint);
    delta = solverContainer[FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint) / vol;

    localResTruncError = nodes->GetResTruncError(iPoint);
    localResidual = linSysRes.GetBlock(iPoint);

    for (iVar = 0; iVar < nVar; iVar++) {
      res = localResidual[iVar] + localResTruncError[iVar];
      nodes->AddSolution(iPoint, iVar, -res * delta);
      residualRMS[iVar] += res * res;
      AddResMax(iVar, fabs(res), geometry->nodes->GetGlobalIndex(iPoint), geometry->nodes->GetCoord(iPoint));
    }
  }

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Compute the root mean square residual ---*/
  SetResidualRMS(geometry, config);
}

void CAdjEulerSolver::ImplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned short iVar;
  unsigned long iPoint;
  su2double delta, *localResTruncError, vol;

  /*--- Set maximum residual to zero ---*/

  SetResToZero();

  /*--- Build implicit system ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Read the residual ---*/

    localResTruncError = nodes->GetResTruncError(iPoint);

    /*--- Read the volume ---*/

    vol = geometry->nodes->GetVolume(iPoint);

    /*--- Modify matrix diagonal to assure diagonal dominance ---*/

    if (solverContainer[FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint) != 0.0) {
      delta = vol / solverContainer[FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint);
      jacobian.AddVal2Diag(iPoint, delta);
    } else {
      jacobian.SetVal2Diag(iPoint, 1.0);
      for (iVar = 0; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) = 0.0;
        localResTruncError[iVar] = 0.0;
      }
    }

    /*--- Right hand side of the system (-Residual) and initial guess (x = 0) ---*/

    for (iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) = -(linSysRes(iPoint, iVar) + localResTruncError[iVar]);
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

  system.Solve(jacobian, linSysRes, linSysSol, geometry, config);

  /*--- Update solution (system written in terms of increments) ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++)
    for (iVar = 0; iVar < nVar; iVar++) {
      nodes->AddSolution(iPoint, iVar, config->GetRelaxationFactorAdjoint() * linSysSol[iPoint * nVar + iVar]);
    }

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Compute the root mean square residual ---*/

  SetResidualRMS(geometry, config);
}

void CAdjEulerSolver::InviscidSensitivity(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                          CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint, neigh;
  unsigned short iPos, jPos;
  unsigned short iDim, iMarker, iNeigh;
  su2double *d = nullptr, *normal = nullptr, *psi = nullptr, *u = nullptr, enthalpy, conspsi = 0.0, machInf, area,
            *consPsiGrad = nullptr, consPsi, dPress, gradV, vGradconspsi, unitNormal[3], *gridVel = nullptr, eps, r, ru,
            rv, rw, rE, p, t, dpDr, dpDru, dpDrv, dpDrw, dpDrE, dHDr, dHDru, dHDrv, dHDrw, dHDrE, h, *uSens, capD[3][3],
            dd[3], scale = 1.0;
  su2double refVel2, refDensity, mach2Vel, *velocityInf, factor;
  su2double vn, soundSpeed, *velocity;

  uSens = new su2double[nVar];
  velocity = new su2double[nDim];

  su2double gasConstant = config->GetGasConstantND();
  bool gridMovement = config->GetGridMovement();
  su2double refArea = config->GetRefArea();
  su2double machMotion = config->GetMachMotion();
  unsigned short objFunc = config->GetKindObjFunc();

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

  /*--- Initialize sensitivities to zero ---*/

  totalSensGeo = 0.0;
  totalSensMach = 0.0;
  totalSensAoA = 0.0;
  totalSensPress = 0.0;
  totalSensTemp = 0.0;
  totalSensBPress = 0.0;

  /*--- Loop over boundary markers to select those for Euler walls ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++)

    if (config->GetMarkerAllKindBC(iMarker) == EULER_WALL)

      /*--- Loop over points on the surface to store the auxiliary variable ---*/

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        if (geometry->nodes->GetDomain(iPoint)) {
          psi = nodes->GetSolution(iPoint);
          u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
          enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint);
          conspsi = u[0] * psi[0] + u[0] * enthalpy * psi[nDim + 1];
          for (iDim = 0; iDim < nDim; iDim++) conspsi += u[iDim + 1] * psi[iDim + 1];

          nodes->SetAuxVar(iPoint, 0, conspsi);

          /*--- Also load the auxiliary variable for first neighbors ---*/

          for (iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {
            neigh = geometry->nodes->GetPoint(iPoint, iNeigh);
            psi = nodes->GetSolution(neigh);
            u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(neigh);
            enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(neigh);
            conspsi = u[0] * psi[0] + u[0] * enthalpy * psi[nDim + 1];
            for (iDim = 0; iDim < nDim; iDim++) conspsi += u[iDim + 1] * psi[iDim + 1];
            nodes->SetAuxVar(neigh, 0, conspsi);
          }
        }
      }

  /*--- Compute surface gradients of the auxiliary variable ---*/

  SetAuxVarSurfaceGradient(geometry, config);

  /*--- Evaluate the shape sensitivity ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    sensGeo[iMarker] = 0.0;

    if (config->GetMarkerAllKindBC(iMarker) == EULER_WALL) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        if (geometry->nodes->GetDomain(iPoint)) {
          d = nodes->GetForceProjVector(iPoint);
          normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          area = GeometryToolbox::Norm(nDim, normal);

          const auto primVarGrad = solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint);
          consPsiGrad = nodes->GetAuxVarGradient(iPoint)[0];
          consPsi = nodes->GetAuxVar(iPoint);

          dPress = 0.0;
          gradV = 0.0;
          vGradconspsi = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            /*-- Retrieve the value of the pressure gradient ---*/

            dPress += d[iDim] * primVarGrad[nDim + 1][iDim];

            /*-- Retrieve the value of the velocity gradient ---*/

            gradV += primVarGrad[iDim + 1][iDim] * consPsi;

            /*-- Retrieve the value of the theta gradient ---*/

            vGradconspsi += solverContainer[FLOW_SOL]->GetNodes()->GetVelocity(iPoint, iDim) * consPsiGrad[iDim];

            /*--- Additional sensitivity term for grid movement ---*/

            if (gridMovement) {
              gridVel = geometry->nodes->GetGridVel(iPoint);
              vGradconspsi -= gridVel[iDim] * consPsiGrad[iDim];
            }
          }

          /*--- Compute sensitivity for each surface point ---*/

          cSensitivity[iMarker][iVertex] = (dPress + gradV + vGradconspsi) * area * scale * factor;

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
    sensBPress[iMarker] = 0.0;
    if (config->GetMarkerAllKindBC(iMarker) == OUTLET_FLOW) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          psi = nodes->GetSolution(iPoint);
          u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
          normal = geometry->vertex[iMarker][iVertex]->GetNormal();

          machInf = config->GetMach();
          if (gridMovement) machInf = config->GetMachMotion();

          area = GeometryToolbox::Norm(nDim, normal);

          for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = -normal[iDim] / area;

          vn = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            velocity[iDim] = u[iDim + 1] / u[0];
            vn += unitNormal[iDim] * velocity[iDim];
          }

          soundSpeed = solverContainer[FLOW_SOL]->GetNodes()->GetSoundSpeed(iPoint);
          if (vn < soundSpeed && vn > 0) {
            /*TODO: MDO compatible*/
            sensBPress[iMarker] += psi[nDim + 1] * (soundSpeed * soundSpeed - vn * vn) / (vn * gammaMinusOne);
            if (config->GetKindObjFunc() == SURFACE_STATIC_PRESSURE) sensBPress[iMarker] += 1;
            if (config->GetKindObjFunc() == SURFACE_TOTAL_PRESSURE) {
              for (iDim = 0; iDim < nDim; iDim++)
                sensBPress[iMarker] += 0.5 * velocity[iDim] * velocity[iDim] / (vn * vn);
            }
          }
        }
        totalSensBPress += sensBPress[iMarker] * scale * factor;
      }
    }

    if (config->GetMarkerAllKindBC(iMarker) == FAR_FIELD || config->GetMarkerAllKindBC(iMarker) == INLET_FLOW ||
        config->GetMarkerAllKindBC(iMarker) == SUPERSONIC_INLET ||
        config->GetMarkerAllKindBC(iMarker) == SUPERSONIC_OUTLET ||
        config->GetMarkerAllKindBC(iMarker) == ENGINE_INFLOW) {
      sensMach[iMarker] = 0.0;
      sensAoA[iMarker] = 0.0;
      sensPress[iMarker] = 0.0;
      sensTemp[iMarker] = 0.0;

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

          /*--- Pressure sensitivity ---*/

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
    if (config->GetMarkerAllKindBC(iMarker) == EULER_WALL) {
      sensMach[iMarker] = 0.0;
      sensAoA[iMarker] = 0.0;
      sensPress[iMarker] = 0.0;
      sensTemp[iMarker] = 0.0;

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

          /*--- Pressure sensitivity ---*/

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
  su2double myTotalSensBPress = totalSensBPress;
  totalSensBPress = 0.0;

  SU2_MPI::Allreduce(&myTotalSensGeo, &totalSensGeo, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensMach, &totalSensMach, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensAoA, &totalSensAoA, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensPress, &totalSensPress, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensTemp, &totalSensTemp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&myTotalSensBPress, &totalSensBPress, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

#endif

  delete[] uSens;
  delete[] velocity;
}

void CAdjEulerSolver::SmoothSensitivity(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                        CConfig* config) {
  SU2_ZONE_SCOPED
  unsigned short iMarker;
  unsigned long iVertex, jVertex, nVertex, iPoint;
  su2double **a, *b, sens, *archLength, *coordBegin, *coordEnd, dist;

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == EULER_WALL) {
      nVertex = geometry->nVertex[iMarker];

      /*--- Allocate the linear system ---*/

      a = new su2double*[nVertex];
      b = new su2double[nVertex];
      archLength = new su2double[nVertex];
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        a[iVertex] = new su2double[nVertex];
      }

      /*--- Initialization ---*/

      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        b[iVertex] = 0.0;
        archLength[iVertex] = 0.0;
        for (jVertex = 0; jVertex < nVertex; jVertex++) a[iVertex][jVertex] = 0.0;
      }

      /*--- Set the arch length ---*/

      archLength[0] = 0.0;
      for (iVertex = 1; iVertex < nVertex; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex - 1]->GetNode();
        coordBegin = geometry->nodes->GetCoord(iPoint);
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        coordEnd = geometry->nodes->GetCoord(iPoint);
        dist = sqrt(pow(coordEnd[0] - coordBegin[0], 2.0) + pow(coordEnd[1] - coordBegin[1], 2.0));
        archLength[iVertex] = archLength[iVertex - 1] + dist;
      }

      /*--- Remove the trailing edge effect ---*/

      su2double minPosSens = 0.0;
      su2double minNegSens = 0.0;
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        sens = cSensitivity[iMarker][iVertex];
        if (archLength[iVertex] > archLength[nVertex - 1] * 0.01) {
          minNegSens = sens;
          break;
        }
      }

      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        sens = cSensitivity[iMarker][iVertex];
        if (archLength[iVertex] > archLength[nVertex - 1] * 0.99) {
          minPosSens = sens;
          break;
        }
      }

      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        if (archLength[iVertex] < archLength[nVertex - 1] * 0.01) cSensitivity[iMarker][iVertex] = minNegSens;
        if (archLength[iVertex] > archLength[nVertex - 1] * 0.99) cSensitivity[iMarker][iVertex] = minPosSens;
      }

      /*--- Set the right hand side of the system ---*/

      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        b[iVertex] = cSensitivity[iMarker][iVertex];
      }

      /*--- Set the mass matrix ---*/

      su2double coeff = 0.0, backDiff = 0.0, forwDiff = 0.0, centDiff = 0.0;
      su2double epsilon = 5E-5;
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        if ((iVertex != nVertex - 1) && (iVertex != 0)) {
          backDiff = (archLength[iVertex] - archLength[iVertex - 1]);
          forwDiff = (archLength[iVertex + 1] - archLength[iVertex]);
          centDiff = (archLength[iVertex + 1] - archLength[iVertex - 1]);
        }
        if (iVertex == nVertex - 1) {
          backDiff = (archLength[nVertex - 1] - archLength[nVertex - 2]);
          forwDiff = (archLength[0] - archLength[nVertex - 1]);
          centDiff = (archLength[0] - archLength[nVertex - 2]);
        }
        if (iVertex == 0) {
          backDiff = (archLength[0] - archLength[nVertex - 1]);
          forwDiff = (archLength[1] - archLength[0]);
          centDiff = (archLength[1] - archLength[nVertex - 1]);
        }

        coeff = epsilon * 2.0 / (backDiff * forwDiff * centDiff);

        a[iVertex][iVertex] = coeff * centDiff;

        if (iVertex != 0)
          a[iVertex][iVertex - 1] = -coeff * forwDiff;
        else
          a[iVertex][nVertex - 1] = -coeff * forwDiff;

        if (iVertex != nVertex - 1)
          a[iVertex][iVertex + 1] = -coeff * backDiff;
        else
          a[iVertex][0] = -coeff * backDiff;
      }

      /*--- Add the gradient value in the main diagonal ---*/

      for (iVertex = 0; iVertex < nVertex; iVertex++) a[iVertex][iVertex] += 1.0;

      /*--- Dirichlet boundary condition ---*/

      unsigned long iVertex = SU2_TYPE::Int(nVertex / 2);
      a[iVertex][iVertex] = 1.0;
      a[iVertex][iVertex + 1] = 0.0;
      a[iVertex][iVertex - 1] = 0.0;

      GaussElimination(a, b, (unsigned short)nVertex);

      /*--- Set the new value of the sensitiviy ---*/

      for (iVertex = 0; iVertex < nVertex; iVertex++) cSensitivity[iMarker][iVertex] = b[iVertex];

      /*--- Deallocate the linear system ---*/

      for (iVertex = 0; iVertex < nVertex; iVertex++) delete[] a[iVertex];
      delete[] a;
      delete[] b;
      delete[] archLength;
    }
  }
}

void CAdjEulerSolver::SetFarfieldAoA(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                     unsigned short iMesh, bool output) {
  SU2_ZONE_SCOPED

  unsigned long iterFixedCL = config->GetUpdateAoAIterLimit();
  unsigned long innerIter = config->GetInnerIter();
  bool updateAoA = false;
  su2double dCLDAlpha = config->GetdCLDAlpha() * 180.0 / PI_NUMBER;
  // unsigned long Update_Alpha  = config->GetUpdate_Alpha();

  // if (ExtIter == 0) AoA_Counter = 0;

  /*--- Only the fine mesh level should check the convergence criteria ---*/

  if ((iMesh == MESH_0) && output) {
    /*--- Initialize the update flag to false ---*/

    updateAoA = false;

    /*--- Reevaluate the lift derivative with respect to Angle of Attack
     at a fix number of iterations ---*/

    if ((innerIter % iterFixedCL == 0) && (innerIter != 0)) {
      // AoA_Counter++;
      // if ((AoA_Counter <= Update_Alpha)) updateAoA = true;
      updateAoA = true;
    }

    /*--- Store the update boolean for use on other mesh levels in the MG ---*/

    config->SetUpdateAoA(updateAoA);

  }

  else {
    updateAoA = config->GetUpdateAoA();
  }

  /*--- If we are within two digits of convergence in the CL coefficient,
   compute an updated value for the AoA at the farfield. We are iterating
   on the AoA in order to match the specified fixed lift coefficient. ---*/

  if (updateAoA && output) {
    /*--- Retrieve the old ACoeff ---*/

    if (config->GetKindObjFunc() == DRAG_COEFFICIENT)
      aCoeffOld = config->GetdCDDCL();
    else if (config->GetKindObjFunc() == MOMENT_X_COEFFICIENT)
      aCoeffOld = config->GetdCMxDCL();
    else if (config->GetKindObjFunc() == MOMENT_Y_COEFFICIENT)
      aCoeffOld = config->GetdCMyDCL();
    else if (config->GetKindObjFunc() == MOMENT_Z_COEFFICIENT)
      aCoeffOld = config->GetdCMzDCL();
    else
      aCoeffOld = 0.0;

    /*--- Estimate the increment in the A coeff, (note that the slope is negative, a decrease in
     *   the CL derivative requires an increase in the A coeff ---*/

    /*--- A good estimation to d(dOF/dalpha)/dA_coeff is dCLDAlpha ---*/

    aCoeffInc = (1.0 / dCLDAlpha) * totalSensAoA;

    /*--- Compute a new value for the A coeff based on the fine mesh only (radians)---*/

    if (iMesh == MESH_0) {
      aCoeff = aCoeffOld + aCoeffInc;
    } else {
      if (config->GetKindObjFunc() == DRAG_COEFFICIENT)
        aCoeff = config->GetdCDDCL();
      else if (config->GetKindObjFunc() == MOMENT_X_COEFFICIENT)
        aCoeff = config->GetdCMxDCL();
      else if (config->GetKindObjFunc() == MOMENT_Y_COEFFICIENT)
        aCoeff = config->GetdCMyDCL();
      else if (config->GetKindObjFunc() == MOMENT_Z_COEFFICIENT)
        aCoeff = config->GetdCMzDCL();
      else
        aCoeff = 0.0;
    }

    /*--- Only the fine mesh stores the updated values for ACoeff in config ---*/

    if (iMesh == MESH_0) {
      if (config->GetKindObjFunc() == DRAG_COEFFICIENT)
        config->SetdCDDCL(aCoeff);
      else if (config->GetKindObjFunc() == MOMENT_X_COEFFICIENT)
        config->SetdCMxDCL(aCoeff);
      else if (config->GetKindObjFunc() == MOMENT_Y_COEFFICIENT)
        config->SetdCMyDCL(aCoeff);
      else if (config->GetKindObjFunc() == MOMENT_Z_COEFFICIENT)
        config->SetdCMzDCL(aCoeff);
      else {
        config->SetdCDDCL(0.0);
        config->SetdCMxDCL(0.0);
        config->SetdCMyDCL(0.0);
        config->SetdCMzDCL(0.0);
      }
    }

    /*--- Compute the adjoint boundary condition ---*/

    SetForceProjVector(geometry, solverContainer, config);
  }

  /*--- output some information to the console with the headers ---*/

  bool writeHeads = ((innerIter % iterFixedCL == 0) && (innerIter != 0));
  if ((rank == MASTER_NODE) && (iMesh == MESH_0) && writeHeads && output) {
    cout.precision(7);
    cout.setf(ios::fixed, ios::floatfield);
    cout << endl << "-------------------------- Adjoint Fixed CL Mode -------------------------" << endl;
    cout << "Target dCL/dAlpha: 0.0 (1/deg), current dCL/dAlpha: " << totalSensAoA * PI_NUMBER / 180;
    if (config->GetKindObjFunc() == DRAG_COEFFICIENT)
      cout << " (1/deg), current dCD/dCL: " << config->GetdCDDCL() << " " << endl;
    else if (config->GetKindObjFunc() == MOMENT_X_COEFFICIENT)
      cout << " (1/deg), current dCMx/dCL: " << config->GetdCMxDCL() << " " << endl;
    else if (config->GetKindObjFunc() == MOMENT_Y_COEFFICIENT)
      cout << " (1/deg), current dCMy/dCL: " << config->GetdCMyDCL() << " " << endl;
    else if (config->GetKindObjFunc() == MOMENT_Z_COEFFICIENT)
      cout << " (1/deg), current dCMz/dCL: " << config->GetdCMzDCL() << " " << endl;
    else
      cout << endl;
    cout << "-------------------------------------------------------------------------" << endl << endl;
  }
}

void CAdjEulerSolver::BCEulerWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                  CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint;
  su2double *d = nullptr, *normal, *u, *psiAux, projVel = 0.0, bcn, vn = 0.0, area, *unitNormal;
  su2double *velocity, *psi, enthalpy = 0.0, sqVel, phin, phis1, phis2;
  unsigned short iDim, iVar, jDim;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();

  unitNormal = new su2double[nDim];
  velocity = new su2double[nDim];
  psi = new su2double[nVar];

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (geometry->nodes->GetDomain(iPoint)) {
      normal = geometry->vertex[marker][iVertex]->GetNormal();

      /*--- Create a copy of the adjoint solution ---*/
      psiAux = nodes->GetSolution(iPoint);
      for (iVar = 0; iVar < nVar; iVar++) psi[iVar] = psiAux[iVar];

      /*--- Flow solution ---*/
      u = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);

      /*--- Read the value of the objective function ---*/
      d = nodes->GetForceProjVector(iPoint);

      /*--- normal vector computation ---*/
      area = GeometryToolbox::Norm(nDim, normal);
      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = -normal[iDim] / area;

      for (iDim = 0; iDim < nDim; iDim++) velocity[iDim] = u[iDim + 1] / u[0];

      enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint);
      sqVel = 0.5 * solverContainer[FLOW_SOL]->GetNodes()->GetVelocity2(iPoint);

      /*--- Compute projections ---*/
      projVel = 0.0;
      bcn = 0.0;
      vn = 0.0;
      phin = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        projVel -= velocity[iDim] * normal[iDim];
        bcn += d[iDim] * unitNormal[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
        phin += psi[iDim + 1] * unitNormal[iDim];
      }

      /*--- Extra boundary term for grid movement ---*/
      if (gridMovement) {
        su2double projGridVel = 0.0;
        su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) projGridVel += gridVel[iDim] * unitNormal[iDim];
        phin -= psi[nVar - 1] * projGridVel;
      }

      /*--- Introduce the boundary condition ---*/
      for (iDim = 0; iDim < nDim; iDim++) psi[iDim + 1] -= (phin - bcn) * unitNormal[iDim];

      /*--- Inner products after introducing BC (psi has changed) ---*/
      phis1 = 0.0;
      phis2 = psi[0] + enthalpy * psi[nVar - 1];
      for (iDim = 0; iDim < nDim; iDim++) {
        phis1 -= normal[iDim] * psi[iDim + 1];
        phis2 += velocity[iDim] * psi[iDim + 1];
      }

      /*--- Flux of the Euler wall ---*/
      residual[0] = projVel * psi[0] - phis2 * projVel + phis1 * gammaMinusOne * sqVel;
      for (iDim = 0; iDim < nDim; iDim++)
        residual[iDim + 1] = projVel * psi[iDim + 1] - phis2 * normal[iDim] - phis1 * gammaMinusOne * velocity[iDim];
      residual[nVar - 1] = projVel * psi[nVar - 1] + phis1 * gammaMinusOne;

      /*--- Flux adjustment for grid movement ---*/
      if (gridMovement) {
        su2double projGridVel = 0.0;
        su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) projGridVel -= gridVel[iDim] * normal[iDim];
        residual[0] -= projGridVel * psi[0];
        for (iDim = 0; iDim < nDim; iDim++) residual[iDim + 1] -= projGridVel * psi[iDim + 1];
        residual[nVar - 1] -= projGridVel * psi[nVar - 1];
      }

      if (implicit) {
        /*--- Adjoint density ---*/
        jacobianIi[0][0] = 0.0;
        for (iDim = 0; iDim < nDim; iDim++)
          jacobianIi[0][iDim + 1] = -projVel * (velocity[iDim] - unitNormal[iDim] * vn);
        jacobianIi[0][nVar - 1] = -projVel * enthalpy;

        /*--- Adjoint velocities ---*/
        for (iDim = 0; iDim < nDim; iDim++) {
          jacobianIi[iDim + 1][0] = -normal[iDim];
          for (jDim = 0; jDim < nDim; jDim++)
            jacobianIi[iDim + 1][jDim + 1] = -projVel * (unitNormal[jDim] * unitNormal[iDim] -
                                                         normal[iDim] * (velocity[jDim] - unitNormal[jDim] * vn));
          jacobianIi[iDim + 1][iDim + 1] += projVel;
          jacobianIi[iDim + 1][nVar - 1] = -normal[iDim] * enthalpy;
        }

        /*--- Adjoint energy ---*/
        jacobianIi[nVar - 1][0] = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) jacobianIi[nVar - 1][iDim + 1] = 0.0;
        jacobianIi[nVar - 1][nVar - 1] = projVel;

        /*--- Jacobian contribution due to grid movement ---*/
        if (gridMovement) {
          su2double projGridVel = 0.0;
          su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
          for (iDim = 0; iDim < nDim; iDim++) projGridVel -= gridVel[iDim] * normal[iDim];
          jacobianIi[0][0] -= projGridVel;
          for (iDim = 0; iDim < nDim; iDim++) jacobianIi[iDim + 1][iDim + 1] -= projGridVel;
          jacobianIi[nVar - 1][nVar - 1] -= projGridVel;
        }

        jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }

      /*--- Update residual ---*/
      linSysRes.SubtractBlock(iPoint, residual);
    }
  }

  delete[] velocity;
  delete[] unitNormal;
  delete[] psi;
}

void CAdjEulerSolver::BCSymPlane(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                 CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint;
  su2double *normal, projVel = 0.0, vn = 0.0, area, *unitNormal, *psiDomain, *psiSym, *velocity, enthalpy = 0.0, sqVel,
                     phin, phis1, phis2;
  unsigned short iDim, iVar, jDim;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();

  normal = new su2double[nDim];
  unitNormal = new su2double[nDim];
  velocity = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiSym = new su2double[nVar];

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (geometry->nodes->GetDomain(iPoint)) {
      geometry->vertex[marker][iVertex]->GetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);

      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = -normal[iDim] / area;

      /*--- Create a copy of the adjoint solution ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Retrieve flow variables ---*/

      for (iDim = 0; iDim < nDim; iDim++)
        velocity[iDim] = solverContainer[FLOW_SOL]->GetNodes()->GetVelocity(iPoint, iDim);

      enthalpy = solverContainer[FLOW_SOL]->GetNodes()->GetEnthalpy(iPoint);
      sqVel = 0.5 * solverContainer[FLOW_SOL]->GetNodes()->GetVelocity2(iPoint);

      /*--- Compute projections ---*/

      projVel = 0.0;
      vn = 0.0;
      phin = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        projVel -= velocity[iDim] * normal[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
        phin += psiDomain[iDim + 1] * unitNormal[iDim];
      }

      /*--- Grid Movement ---*/

      if (gridMovement) {
        su2double projGridVel = 0.0;
        su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) {
          projGridVel += gridVel[iDim] * unitNormal[iDim];
        }
        phin -= psiDomain[nVar - 1] * projGridVel;
      }

      /*--- Introduce the boundary condition ---*/

      for (iDim = 0; iDim < nDim; iDim++) psiDomain[iDim + 1] -= phin * unitNormal[iDim];

      /*--- Inner products after introducing BC (Psi has changed) ---*/

      phis1 = 0.0;
      phis2 = psiDomain[0] + enthalpy * psiDomain[nVar - 1];
      for (iDim = 0; iDim < nDim; iDim++) {
        phis1 -= normal[iDim] * psiDomain[iDim + 1];
        phis2 += velocity[iDim] * psiDomain[iDim + 1];
      }

      /*--- Flux of the Euler wall ---*/

      residualI[0] = projVel * psiDomain[0] - phis2 * projVel + phis1 * gammaMinusOne * sqVel;
      for (iDim = 0; iDim < nDim; iDim++)
        residualI[iDim + 1] =
            projVel * psiDomain[iDim + 1] - phis2 * normal[iDim] - phis1 * gammaMinusOne * velocity[iDim];
      residualI[nVar - 1] = projVel * psiDomain[nVar - 1] + phis1 * gammaMinusOne;

      /*--- Grid Movement ---*/

      if (gridMovement) {
        su2double projGridVel = 0.0;
        su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) projGridVel -= gridVel[iDim] * normal[iDim];
        residualI[0] -= projGridVel * psiDomain[0];
        for (iDim = 0; iDim < nDim; iDim++) residualI[iDim + 1] -= projGridVel * psiDomain[iDim + 1];
        residualI[nVar - 1] -= projGridVel * psiDomain[nVar - 1];
      }

      /*--- Update residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit stuff ---*/

      if (implicit) {
        /*--- Adjoint density ---*/

        jacobianIi[0][0] = 0.0;
        for (iDim = 0; iDim < nDim; iDim++)
          jacobianIi[0][iDim + 1] = -projVel * (velocity[iDim] - unitNormal[iDim] * vn);
        jacobianIi[0][nVar - 1] = -projVel * enthalpy;

        /*--- Adjoint velocities ---*/

        for (iDim = 0; iDim < nDim; iDim++) {
          jacobianIi[iDim + 1][0] = -normal[iDim];
          for (jDim = 0; jDim < nDim; jDim++)
            jacobianIi[iDim + 1][jDim + 1] = -projVel * (unitNormal[jDim] * unitNormal[iDim] -
                                                         normal[iDim] * (velocity[jDim] - unitNormal[jDim] * vn));
          jacobianIi[iDim + 1][iDim + 1] += projVel;
          jacobianIi[iDim + 1][nVar - 1] = -normal[iDim] * enthalpy;
        }

        /*--- Adjoint energy ---*/

        jacobianIi[nVar - 1][0] = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) jacobianIi[nVar - 1][iDim + 1] = 0.0;
        jacobianIi[nVar - 1][nVar - 1] = projVel;

        /*--- Contribution from grid movement ---*/

        if (gridMovement) {
          su2double projGridVel = 0.0;
          su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
          for (iDim = 0; iDim < nDim; iDim++) projGridVel -= gridVel[iDim] * normal[iDim];
          jacobianIi[0][0] -= projGridVel;
          for (iDim = 0; iDim < nDim; iDim++) jacobianIi[iDim + 1][iDim + 1] -= projGridVel;
          jacobianIi[nVar - 1][nVar - 1] -= projGridVel;
        }

        /*--- Update jacobian ---*/

        jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  delete[] velocity;
  delete[] psiDomain;
  delete[] psiSym;
  delete[] normal;
  delete[] unitNormal;
}

void CAdjEulerSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                 CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint, pointNormal;
  unsigned short iVar, iDim;
  su2double *normal, *vDomain, *vInfty, *psiDomain, *psiInfty;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiInfty = new su2double[nVar];

  /*--- Loop over all the vertices ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- If the node belongs to the domain ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- Index of the closest interior node ---*/

      pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      /*--- Set the normal vector ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Allocate the value at the infinity ---*/

      vInfty = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the farfield boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      convNumerics->SetPrimitive(vDomain, vInfty);

      /*--- Adjoint flow solution at the wall ---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);
        psiInfty[iVar] = 0.0;
      }
      convNumerics->SetAdjointVar(psiDomain, psiInfty);

      /*--- Grid Movement ---*/

      if (gridMovement)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the upwind flux ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);

      /*--- Viscous residual contribution, it doesn't work ---*/

      if (config->GetViscous()) {
        /*--- Points in edge, coordinates and normal vector---*/
        su2double coordReflected[3];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetNormal(normal);

        /*--- Conservative variables w/o reconstruction and adjoint variables w/o reconstruction---*/

        viscNumerics->SetPrimitive(vDomain, vInfty);
        viscNumerics->SetAdjointVar(psiDomain, psiInfty);

        /*--- Gradient and limiter of Adjoint Variables ---*/

        viscNumerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(iPoint));

        /*--- Compute residual ---*/

        viscNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

        /*--- Update adjoint viscous residual ---*/

        linSysRes.SubtractBlock(iPoint, residualI);

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  delete[] normal;
  delete[] psiDomain;
  delete[] psiInfty;
}

void CAdjEulerSolver::BCSupersonicInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                        CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint, pointNormal;
  su2double *vInlet, *vDomain, *normal, *psiDomain, *psiInlet;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();
  string markerTag = config->GetMarkerAllTagBound(marker);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiInlet = new su2double[nVar];

  /*--- Loop over all the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check that the node belongs to the domain (i.e., not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Allocate the value at the inlet ---*/

      vInlet = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Construct the flow & adjoint states at the inlet ---*/
      /*--- Supersonic Inlet: All characteristic are exiting: using nearest neighbor to set value ---*/
      for (iVar = 0; iVar < nVar; iVar++) psiInlet[iVar] = psiDomain[iVar];

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vInlet);
      convNumerics->SetAdjointVar(psiDomain, psiInlet);

      /*--- Grid Movement ---*/

      if (gridMovement)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);

      /*--- Viscous residual contribution, it doesn't work ---*/

      if (config->GetViscous()) {
        /*--- Index of the closest interior node ---*/

        pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

        /*--- Points in edge, coordinates and normal vector---*/

        su2double coordReflected[3];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetNormal(normal);

        /*--- Conservative variables w/o reconstruction and adjoint variables w/o reconstruction---*/

        viscNumerics->SetPrimitive(vDomain, vInlet);
        viscNumerics->SetAdjointVar(psiDomain, psiInlet);

        /*--- Gradient and limiter of Adjoint Variables ---*/

        viscNumerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(iPoint));

        /*--- Compute residual ---*/

        viscNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

        /*--- Update adjoint viscous residual ---*/

        linSysRes.SubtractBlock(iPoint, residualI);

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] psiDomain;
  delete[] psiInlet;
}

void CAdjEulerSolver::BCSupersonicOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                         CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint, pointNormal;
  su2double *vOutlet, *vDomain, *normal, *psiDomain, *psiOutlet;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();
  string markerTag = config->GetMarkerAllTagBound(marker);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiOutlet = new su2double[nVar];

  /*--- Loop over all the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check that the node belongs to the domain (i.e., not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Allocate the value at the inlet ---*/

      vOutlet = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Construct the flow & adjoint states at the inlet ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiOutlet[iVar] = 0.0;

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vOutlet);
      convNumerics->SetAdjointVar(psiDomain, psiOutlet);

      /*--- Grid Movement ---*/

      if (gridMovement)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);

      /*--- Viscous residual contribution (check again, pointNormal was not being initialized before) ---*/

      if (config->GetViscous()) {
        /*--- Index of the closest interior node ---*/

        pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

        /*--- Points in edge, coordinates and normal vector---*/

        su2double coordReflected[3];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetNormal(normal);

        /*--- Conservative variables w/o reconstruction and adjoint variables w/o reconstruction---*/

        viscNumerics->SetPrimitive(vDomain, vOutlet);
        viscNumerics->SetAdjointVar(psiDomain, psiOutlet);

        /*--- Gradient and limiter of Adjoint Variables ---*/

        viscNumerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(iPoint));

        /*--- Compute residual ---*/

        viscNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

        /*--- Update adjoint viscous residual ---*/

        linSysRes.SubtractBlock(iPoint, residualI);

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] psiDomain;
  delete[] psiOutlet;
}

void CAdjEulerSolver::BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                              CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint, pointNormal;
  su2double velocity[3], bcn, phin, area, unitNormal[3], projGridVel, *gridVel;
  su2double *vInlet, *vDomain, *normal, *psiDomain, *psiInlet;

  InletType kindInlet = config->GetKindInlet();
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();
  string markerTag = config->GetMarkerAllTagBound(marker);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiInlet = new su2double[nVar];

  /*--- Loop over all the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check that the node belongs to the domain (i.e., not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);

      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Allocate the value at the inlet ---*/

      vInlet = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Construct the flow & adjoint states at the inlet ---*/

      /*--- Subsonic, compressible inflow: first build the flow state
         using the same method as the direct problem. Then, based on
         those conservative values, compute the characteristic-based
         adjoint boundary condition. The boundary update to be applied
         depends on whether total conditions or mass flow are specified. ---*/

      switch (kindInlet) {
        /*--- Total properties have been specified at the inlet. ---*/
        case InletType::TOTAL_CONDITIONS:

          /*--- Adjoint solution at the inlet. Set to zero for now
               but should be replaced with derived expression for this type of
               inlet. ---*/
          for (iVar = 0; iVar < nVar; iVar++) psiInlet[iVar] = 0.0;

          break;

          /*--- Mass flow has been specified at the inlet. ---*/
        case InletType::MASS_FLOW:

          /*--- Get primitives from current inlet state. ---*/
          for (iDim = 0; iDim < nDim; iDim++)
            velocity[iDim] = solverContainer[FLOW_SOL]->GetNodes()->GetVelocity(iPoint, iDim);

          /*--- Retrieve current adjoint solution values at the boundary ---*/
          for (iVar = 0; iVar < nVar; iVar++) psiInlet[iVar] = nodes->GetSolution(iPoint, iVar);

          /*--- Some terms needed for the adjoint BC ---*/
          bcn = 0.0;
          phin = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) {
            bcn -= (gamma / gammaMinusOne) * velocity[iDim] * unitNormal[iDim];
            phin += psiDomain[iDim + 1] * unitNormal[iDim];
          }

          /*--- Extra boundary term for grid movement ---*/
          if (gridMovement) {
            projGridVel = 0.0;
            gridVel = geometry->nodes->GetGridVel(iPoint);
            for (iDim = 0; iDim < nDim; iDim++) projGridVel += gridVel[iDim] * unitNormal[iDim];
            bcn -= (1.0 / gammaMinusOne) * projGridVel;
          }

          /*--- Impose value for PsiE based on hand-derived expression. ---*/
          psiInlet[nVar - 1] = -phin * (1.0 / bcn);

          break;

        default:
          SU2_MPI::Error("Unsupported INLET_TYPE.", CURRENT_FUNCTION);
          break;
      }

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vInlet);
      convNumerics->SetAdjointVar(psiDomain, psiInlet);

      /*--- Grid Movement ---*/

      if (gridMovement)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);

      /*--- Viscous residual contribution, it doesn't work ---*/

      if (config->GetViscous()) {
        /*--- Index of the closest interior node ---*/

        pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

        /*--- Points in edge, coordinates and normal vector---*/

        su2double coordReflected[3];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetNormal(normal);

        /*--- Conservative variables w/o reconstruction and adjoint variables w/o reconstruction---*/

        viscNumerics->SetPrimitive(vDomain, vInlet);
        viscNumerics->SetAdjointVar(psiDomain, psiInlet);

        /*--- Gradient and limiter of Adjoint Variables ---*/

        viscNumerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(iPoint));

        /*--- Compute residual ---*/

        viscNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

        /*--- Update adjoint viscous residual ---*/

        linSysRes.SubtractBlock(iPoint, residualI);

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] psiDomain;
  delete[] psiInlet;
}

void CAdjEulerSolver::BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                               CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint, pointNormal;
  su2double pressure = 0.0, pExit = 0.0, velocity2 = 0.0, area = 0.0, density = 0.0, vn = 0.0, soundSpeed = 0.0,
            vnExit = 0.0, projGridVel = 0.0, riemann = 0.0, entropy = 0.0, vnRel = 0.0;
  su2double velocity[3], unitNormal[3];
  su2double *vOutlet, *vDomain, *psiDomain, *psiOutlet, *normal;
  su2double a1 = 0.0, a2 = 0.0; /*Placeholder terms to simplify expressions/ repeated terms*/
  /*Gradient terms for the generalized boundary */
  su2double densityGradient = 0.0, pressureGradient = 0.0, velocityGradient = 0.0;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();
  su2double weightObjFunc = 1.0;
  string markerTag = config->GetMarkerAllTagBound(marker);
  string monitoringTag;
  unsigned short jMarker = 0, iMarkerMonitoring = 0;

  psiDomain = new su2double[nVar];
  psiOutlet = new su2double[nVar];
  normal = new su2double[nDim];

  /*--- Identify marker monitoring index ---*/
  for (jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    monitoringTag = config->GetMarkerMonitoringTagBound(jMarker);
    if (monitoringTag == markerTag) iMarkerMonitoring = jMarker;
  }

  weightObjFunc = config->GetWeightObjFunc(iMarkerMonitoring);

  /*--- Loop over all the vertices ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- If the node belong to the domain ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);

      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Set the normal point ---*/

      pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      su2double coordReflected[3];
      GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                         geometry->nodes->GetCoord(iPoint), coordReflected);
      convNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

      /*--- Allocate the value at the outlet ---*/

      vOutlet = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Construct the flow & adjoint states at the outlet ---*/

      /*--- Retrieve the specified back pressure for this outlet, Non-dim. the inputs if necessary. ---*/

      pExit = config->GetOutletPressure(markerTag);
      pExit = pExit / config->GetPressureRef();

      /*--- Check whether the flow is supersonic at the exit. The type
         of boundary update depends on this. ---*/

      density = vDomain[nDim + 2];
      velocity2 = 0.0;
      vn = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity[iDim] = vDomain[iDim + 1];
        velocity2 += velocity[iDim] * velocity[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
      }
      /*--- Extra boundary term for grid movement ---*/
      if (gridMovement) {
        su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
        for (iDim = 0; iDim < nDim; iDim++) projGridVel += gridVel[iDim] * unitNormal[iDim];
      }

      pressure = vDomain[nDim + 1];
      soundSpeed = sqrt(pressure * gamma / density);

      /*--- Set Adjoint variables to 0 initially ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        psiOutlet[iVar] = 0.0;
      }

      if (vn > soundSpeed) {
        /*--- Objective-dependent additions to energy term ---*/
        vnExit = vn; /* vnExit comes from Reiman conditions in subsonic case*/
        vnRel = vnExit - projGridVel;
        /* Repeated term */
        a1 = gammaMinusOne / (vnRel * vnRel - soundSpeed * soundSpeed);

        switch (config->GetKindObjFunc(iMarkerMonitoring)) {
          case SURFACE_TOTAL_PRESSURE:
            /*--- Total pressure term. NOTE: this is AREA averaged
             * Additional terms are added later (as they are common between subsonic,
             * supersonic equations) ---*/
            velocity2 = 0.0;
            for (iDim = 0; iDim < nDim; iDim++) {
              velocity2 += velocity[iDim] * velocity[iDim];
            }
            a2 = pressure * (gamma / gammaMinusOne) *
                 pow((1.0 + gammaMinusOne * density * velocity2 / (2.0 * gamma * pressure)), 1.0 / gammaMinusOne);
            densityGradient = a2 * (gammaMinusOne * velocity2 / (2.0 * gamma * pressure));
            velocityGradient = 0.0;
            for (iDim = 0; iDim < nDim; iDim++)
              velocityGradient += a2 * gammaMinusOne * density / (gamma * pressure) * velocity[iDim] * unitNormal[iDim];
            pressureGradient =
                a2 * (-gammaMinusOne * density * velocity2 / (2.0 * gamma * pow(pressure, 2.0))) +
                pow((1.0 + gammaMinusOne * density * velocity2 / (2.0 * gamma * pressure)), (gamma / gammaMinusOne));
            psiOutlet[nDim + 1] +=
                weightObjFunc * a1 * (densityGradient / vnRel + pressureGradient * vnRel - velocityGradient / density);
            break;
          case SURFACE_STATIC_PRESSURE:
            /*area averaged static pressure*/
            /*--- Note: further terms are NOT added later for this case, only energy term is modified ---*/
            psiOutlet[nDim + 1] += weightObjFunc * (a1 * vnExit);
            break;
          default:
            break;
        }
      } else {
        /*---Subsonic Case: Psi-rho E term from volume, objective-specific terms which are common
         * between subsonic and supersonic cases are added later  ---*/
        /*--- Compute riemann constant ---*/
        entropy = pressure * pow(1.0 / density, gamma);
        riemann = vn + 2.0 * soundSpeed / gammaMinusOne;

        /*--- Compute the new fictious state at the outlet ---*/
        density = pow(pExit / entropy, 1.0 / gamma);
        soundSpeed = sqrt(gamma * pExit / density);
        vnExit = riemann - 2.0 * soundSpeed / gammaMinusOne;
        /*--- Update velocity terms ---*/
        vnRel = vnExit - projGridVel;

        velocity2 = 0.0;
        for (iDim = 0; iDim < nDim; iDim++) {
          velocity[iDim] = velocity[iDim] + (vnExit - vn) * unitNormal[iDim];
          velocity2 += velocity[iDim] * velocity[iDim];
        }

        /*--- Extra boundary term for grid movement ---*/

        if (gridMovement) {
          projGridVel = 0.0;
          su2double* gridVel = geometry->nodes->GetGridVel(iPoint);
          for (iDim = 0; iDim < nDim; iDim++) projGridVel += gridVel[iDim] * unitNormal[iDim];
        }

        /*--- Impose values for PsiRho & Phi using PsiE from domain. ---*/

        psiOutlet[nVar - 1] = psiDomain[nVar - 1];
      }

      /*--- When psiOutlet[nVar-1] is not 0, the other terms of psiOutlet must be updated
  This occurs when subsonic, or for certain objective functions ---*/
      if (psiOutlet[nVar - 1] != 0.0) {
        /*--- Shorthand for repeated term in the boundary conditions ---*/
        a1 = 0.0;
        if (vn != 0.0) a1 = soundSpeed * soundSpeed / gammaMinusOne / vn;
        psiOutlet[0] += psiOutlet[nVar - 1] * (velocity2 * 0.5 + vnRel * a1);
        for (iDim = 0; iDim < nDim; iDim++) {
          psiOutlet[iDim + 1] += -psiOutlet[nVar - 1] * (a1 * unitNormal[iDim] + velocity[iDim]);
        }
      }

      /*--- Add terms for objective functions where additions are needed outside the energy term
       *     Terms which are added to the energy term are taken care of in the supersonic section above ---*/
      switch (config->GetKindObjFunc(iMarkerMonitoring)) {
        case SURFACE_MASSFLOW:
          psiOutlet[0] += weightObjFunc;
          break;
        case SURFACE_TOTAL_PRESSURE:
          /*--- For total pressure objective function. NOTE: this is AREA averaged term---*/
          velocity2 = 0.0;
          for (iDim = 0; iDim < nDim; iDim++) velocity2 += velocity[iDim] * velocity[iDim];
          if (vnExit != 0.0) {
            a2 = pressure * (gamma / gammaMinusOne) *
                 pow((1.0 + gammaMinusOne * density * velocity2 / (2.0 * gamma * pressure)), 1.0 / (gammaMinusOne));
            densityGradient = a2 * (gammaMinusOne * velocity2 / (2.0 * gamma * pressure));
            velocityGradient = a2 * gammaMinusOne * density /
                               (gamma * pressure);  // re-using variable as the constant multiplying V[i] for dj/dvi
            psiOutlet[0] += weightObjFunc * (densityGradient * 2.0 / vnExit);
            for (iDim = 0; iDim < nDim; iDim++) {
              psiOutlet[0] -= weightObjFunc * (velocityGradient * velocity[iDim] * velocity[iDim] / (density * vnExit));
              psiOutlet[iDim + 1] += weightObjFunc * (velocityGradient * velocity[iDim] / (density * vnExit) -
                                                      unitNormal[iDim] * densityGradient / (vnExit * vnExit));
            }
          }
          break;
        case SURFACE_STATIC_PRESSURE:
          /*0.0*/
          break;
        default:
          break;
      }

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vOutlet);
      convNumerics->SetAdjointVar(psiDomain, psiOutlet);

      /*--- Grid Movement ---*/

      if (gridMovement)
        convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);

      /*--- Viscous residual contribution, it doesn't work ---*/

      if (config->GetViscous()) {
        /*--- Set laminar and eddy viscosity at the infinity ---*/
        vOutlet[nDim + 5] = solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
        vOutlet[nDim + 6] = solverContainer[FLOW_SOL]->GetNodes()->GetEddyViscosity(iPoint);

        /*--- Points in edge, coordinates and normal vector---*/
        viscNumerics->SetNormal(normal);
        su2double coordReflected[3];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

        /*--- Conservative variables w/o reconstruction and adjoint variables w/o reconstruction---*/

        viscNumerics->SetPrimitive(vDomain, vOutlet);
        viscNumerics->SetAdjointVar(psiDomain, psiOutlet);

        /*--- Turbulent kinetic energy ---*/

        if (config->GetKindTurbModel() == TurbModel::SST)
          viscNumerics->SetTurbKineticEnergy(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0),
                                             solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint, 0));

        /*--- Gradient and limiter of Adjoint Variables ---*/

        viscNumerics->SetAdjointVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(iPoint));

        /*--- Compute residual ---*/

        viscNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

        /*--- Update adjoint viscous residual ---*/

        linSysRes.SubtractBlock(iPoint, residualI);

        if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
      }
    }
  }

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] psiDomain;
  delete[] psiOutlet;
}

void CAdjEulerSolver::BCEngineInflow(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                     CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  su2double *normal, *vDomain, *vInflow, *psiDomain, *psiInflow, pFan, velocity[3], velocity2, density, vn,
      unitNormal[3], area, a1;
  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  string markerTag = config->GetMarkerAllTagBound(marker);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiInflow = new su2double[nVar];

  /*--- Loop over all the vertices ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- If the node belong to the domain ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      area = GeometryToolbox::Norm(nDim, normal);

      for (iDim = 0; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

      /*--- Allocate the value at the inflow ---*/

      vInflow = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Subsonic flow is assumed, note that there is no non-dimensionalization. ---*/

      pFan = config->GetInflowPressure(markerTag);

      density = vDomain[nDim + 2];
      velocity2 = 0.0;
      vn = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        velocity[iDim] = vDomain[iDim + 1];
        velocity2 += velocity[iDim] * velocity[iDim];
        vn += velocity[iDim] * unitNormal[iDim];
      }

      /*---Subsonic Case(s) using Riemann invariants ---*/

      //      Pressure = vDomain[nDim+1];
      //      SoundSpeed = sqrt(Pressure*Gamma/density);
      //      Mach_Fan  = sqrt(velocity2)/SoundSpeed;
      //      Entropy = Pressure*pow(1.0/density, Gamma);
      //      Riemann = vn + 2.0*SoundSpeed/Gamma_Minus_One;

      //      /*--- Compute (vn - Ubn).n term for use in the BC.
      //      Compute the new fictious state at the outlet ---*/

      //      density    = pow(pFan/Entropy,1.0/Gamma);
      //      SoundSpeed = sqrt(Gamma*pFan/density);
      //      Vn_Fan    = Riemann - 2.0*SoundSpeed/Gamma_Minus_One;
      //      velocity2  = 0.0;
      //      for (iDim = 0; iDim < nDim; iDim++) {
      //        velocity[iDim] = velocity[iDim] + (Vn_Fan-vn)*unitNormal[iDim];
      //        velocity2 += velocity[iDim]*velocity[iDim];
      //      }

      /*--- Shorthand for repeated term in the boundary conditions ---*/

      a1 = sqrt(gamma * pFan / density) / (gammaMinusOne);

      /*--- Impose values for PsiRho & Phi using PsiE from domain. ---*/

      psiInflow[nVar - 1] = psiDomain[nVar - 1];
      psiInflow[0] = 0.5 * psiInflow[nVar - 1] * velocity2;
      for (iDim = 0; iDim < nDim; iDim++) {
        psiInflow[0] += psiInflow[nVar - 1] * a1 * velocity[iDim] * unitNormal[iDim];
        psiInflow[iDim + 1] = -psiInflow[nVar - 1] * (a1 * unitNormal[iDim] + velocity[iDim]);
      }

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vInflow);
      convNumerics->SetAdjointVar(psiDomain, psiInflow);

      /*--- Compute the residual ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
    }
  }

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] psiDomain;
  delete[] psiInflow;
}

void CAdjEulerSolver::BCEngineExhaust(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                      CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint, pointNormal;
  su2double *normal, *vDomain, *vExhaust, *psiDomain, *psiExhaust;
  unsigned short iVar, iDim;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  string markerTag = config->GetMarkerAllTagBound(marker);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiExhaust = new su2double[nVar];

  /*--- Loop over all the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check that the node belongs to the domain (i.e., not a halo node) ---*/

    if (geometry->nodes->GetDomain(iPoint)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Index of the closest interior node ---*/

      pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      /*--- Allocate the value at the exhaust ---*/

      vExhaust = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);

      /*--- Adjoint flow solution at the exhaust (this should be improved using characteristics bc) ---*/

      psiExhaust[0] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) psiExhaust[iDim + 1] = nodes->GetSolution(pointNormal, iDim + 1);
      psiExhaust[nDim + 1] = 0.0;

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vExhaust);
      convNumerics->SetAdjointVar(psiDomain, psiExhaust);

      /*--- Compute the residual using an upwind scheme ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
    }
  }

  delete[] normal;
  delete[] psiDomain;
  delete[] psiExhaust;
}

void CAdjEulerSolver::BCActDiskInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                     CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  su2double *normal, *vDomain, *vInlet, *psiDomain, *psiInlet;
  unsigned short iVar, iDim;
  unsigned long iVertex, iPoint, globalIndexInlet, globalIndex;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiInlet = new su2double[nVar];

  /*--- Loop over all the vertices ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    globalIndexInlet = solverContainer[FLOW_SOL]->GetDonorGlobalIndex(marker, iVertex);

    iPoint = geometry->vertex[marker][iVertex]->GetNode();
    globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

    /*--- If the node belong to the domain ---*/

    if ((geometry->nodes->GetDomain(iPoint)) && (globalIndex != globalIndexInlet)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Allocate the value at the inlet ---*/

      vInlet = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);
        psiInlet[iVar] = 0.0;  // nodes->GetSolution(iPoint,iVar);
      }

#ifdef CHECK
      su2double UnitNormal[3];

      Area = GeometryToolbox::Norm(nDim, normal);

      for (iDim = 0; iDim < nDim; iDim++) UnitNormal[iDim] = normal[iDim] / Area;

      /*--- Subsonic flow is assumed, note that there is no non-dimensionalization. ---*/

      P_Fan = vDomain[nDim + 1];

      Density = vDomain[nDim + 2];
      Velocity2 = 0.0;
      Vn = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        Velocity[iDim] = vDomain[iDim + 1];
        Velocity2 += Velocity[iDim] * Velocity[iDim];
        Vn += Velocity[iDim] * UnitNormal[iDim];
      }

      /*---Subsonic Case(s) using Riemann invariants ---*/

      Pressure = vDomain[nDim + 1];
      SoundSpeed = sqrt(Pressure * Gamma / Density);

      Entropy = Pressure * pow(1.0 / Density, Gamma);
      Riemann = Vn + 2.0 * SoundSpeed / Gamma_Minus_One;

      /*--- Compute (Vn - Ubn).n term for use in the BC.
       Compute the new fictious state at the outlet ---*/

      Density = pow(P_Fan / Entropy, 1.0 / Gamma);
      SoundSpeed = sqrt(Gamma * P_Fan / Density);
      Vn_Fan = Riemann - 2.0 * SoundSpeed / Gamma_Minus_One;

      Velocity2 = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        Velocity[iDim] = Velocity[iDim] + (Vn_Fan - Vn) * UnitNormal[iDim];
        Velocity2 += Velocity[iDim] * Velocity[iDim];
      }

      /*--- Impose values for PsiRho & Phi using PsiE from domain. ---*/

      psiInlet[nVar - 1] = psiDomain[nVar - 1];

      a1 = SoundSpeed * SoundSpeed / Gamma_Minus_One / Vn;

      psiInlet[0] = psiInlet[nVar - 1] * (Velocity2 * 0.5 + Vn_Fan * a1);
      psiInlet[iDim + 1] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        psiInlet[iDim + 1] += -psiInlet[nVar - 1] * (a1 * UnitNormal[iDim] + Velocity[iDim]);
      }

#endif

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vInlet);
      convNumerics->SetAdjointVar(psiDomain, psiInlet);

      /*--- Compute the residual ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
    }
  }

  /*--- Free locally allocated memory ---*/

  delete[] normal;
  delete[] psiDomain;
  delete[] psiInlet;
}

void CAdjEulerSolver::BCActDiskOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                      CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iPoint, globalIndexInlet, globalIndex;
  su2double *normal, *vDomain, *vOutlet, *psiDomain, *psiOutlet;
  unsigned short iVar, iDim;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  normal = new su2double[nDim];
  psiDomain = new su2double[nVar];
  psiOutlet = new su2double[nVar];

  /*--- Loop over all the vertices on this boundary marker ---*/

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    globalIndexInlet = solverContainer[FLOW_SOL]->GetDonorGlobalIndex(marker, iVertex);

    iPoint = geometry->vertex[marker][iVertex]->GetNode();
    globalIndex = geometry->nodes->GetGlobalIndex(iPoint);

    /*--- Check that the node belongs to the domain (i.e., not a halo node) and to discard the perimeter ---*/

    if ((geometry->nodes->GetDomain(iPoint)) && (globalIndex != globalIndexInlet)) {
      /*--- normal vector for this vertex (negate for outward convention) ---*/

      geometry->vertex[marker][iVertex]->GetNormal(normal);
      for (iDim = 0; iDim < nDim; iDim++) normal[iDim] = -normal[iDim];
      convNumerics->SetNormal(normal);

      /*--- Allocate the value at the outlet ---*/

      vOutlet = solverContainer[FLOW_SOL]->GetCharacPrimVar(marker, iVertex);

      /*--- Retrieve solution at the boundary node ---*/

      vDomain = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

      /*--- Adjoint flow solution at the boundary ---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        psiDomain[iVar] = nodes->GetSolution(iPoint, iVar);
        psiOutlet[iVar] = 0.0;  // nodes->GetSolution(iPoint,iVar);
      }

#ifdef CHECK
      unsigned long Point_Normal;
      /*--- Index of the closest interior node ---*/

      Point_Normal = geometry->vertex[marker][iVertex]->GetNormal_Neighbor();

      /*--- Adjoint flow solution at the outlet (this should be improved using characteristics bc) ---*/

      psiOutlet[0] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) psiOutlet[iDim + 1] = nodes->GetSolution(Point_Normal, iDim + 1);
      psiOutlet[nDim + 1] = 0.0;

#endif

      /*--- Set the flow and adjoint states in the solver ---*/

      convNumerics->SetPrimitive(vDomain, vOutlet);
      convNumerics->SetAdjointVar(psiDomain, psiOutlet);

      /*--- Compute the residual using an upwind scheme ---*/

      convNumerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

      /*--- Add and Subtract Residual ---*/

      linSysRes.SubtractBlock(iPoint, residualI);

      /*--- Implicit contribution to the residual ---*/

      if (implicit) jacobian.SubtractBlock2Diag(iPoint, jacobianIi);
    }
  }

  delete[] normal;
  delete[] psiDomain;
  delete[] psiOutlet;
}

void CAdjEulerSolver::BCActDisk(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                CNumerics* viscNumerics, CConfig* config, unsigned short marker, bool inletSurface) {
  SU2_ZONE_SCOPED
}

void CAdjEulerSolver::SetResidualDualTime(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                          unsigned short iRKStep, unsigned short iMesh,
                                          unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED
  unsigned short iVar, jVar;
  unsigned long iPoint;
  su2double *uTimeNM1, *uTimeN, *uTimeNP1, volumeNM1, volumeN, volumeNP1, timeStep;

  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool gridMovement = config->GetGridMovement();

  /*--- loop over points ---*/
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Solution at time n-1, n and n+1 ---*/
    uTimeNM1 = nodes->GetSolutionTimeN1(iPoint);
    uTimeN = nodes->GetSolutionTimeN(iPoint);
    uTimeNP1 = nodes->GetSolution(iPoint);

    /*--- Volume at time n-1 and n ---*/
    if (gridMovement) {
      volumeNM1 = geometry->nodes->GetVolumeNM1(iPoint);
      volumeN = geometry->nodes->GetVolumeN(iPoint);
      volumeNP1 = geometry->nodes->GetVolume(iPoint);
    } else {
      volumeNM1 = geometry->nodes->GetVolume(iPoint);
      volumeN = geometry->nodes->GetVolume(iPoint);
      volumeNP1 = geometry->nodes->GetVolume(iPoint);
    }

    /*--- Time Step ---*/
    timeStep = config->GetDeltaUnstTimeND();

    /*--- Compute Residual ---*/
    for (iVar = 0; iVar < nVar; iVar++) {
      if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST)
        residual[iVar] = (uTimeNP1[iVar] * volumeNP1 - uTimeN[iVar] * volumeN) / timeStep;
      if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)
        residual[iVar] =
            (3.0 * uTimeNP1[iVar] * volumeNP1 - 4.0 * uTimeN[iVar] * volumeN + 1.0 * uTimeNM1[iVar] * volumeNM1) /
            (2.0 * timeStep);
    }

    /*--- Add Residual ---*/
    linSysRes.AddBlock(iPoint, residual);

    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        for (jVar = 0; jVar < nVar; jVar++) jacobianI[iVar][jVar] = 0.0;

        if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) jacobianI[iVar][iVar] = volumeNP1 / timeStep;
        if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)
          jacobianI[iVar][iVar] = (volumeNP1 * 3.0) / (2.0 * timeStep);
      }
      jacobian.AddBlock2Diag(iPoint, jacobianI);
    }
  }
}

void CAdjEulerSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/
  unsigned short iDim, iVar, iMesh;
  unsigned long index;
  su2double* coord;
  string filename, restartFilename;

  /*--- Restart the solution from file information ---*/

  filename = config->GetSolutionAdjFileName();
  restartFilename = config->GetObjFuncExtension(filename);

  coord = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) coord[iDim] = 0.0;

  /*--- Skip coordinates ---*/

  unsigned short skipVars = geometry[MESH_0]->GetnDim();

  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  if (config->GetReadBinaryRestart()) {
    restartFilename = config->GetFilename(restartFilename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
  } else {
    restartFilename = config->GetFilename(restartFilename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
  }

  /*--- Load data from the restart into correct containers. ---*/

  int counter = 0;
  long iPointLocal = 0;
  unsigned long iPointGlobal = 0;
  unsigned long iPointGlobalLocal = 0;
  unsigned short rbufNotMatching = 0, sbufNotMatching = 0;

  for (iPointGlobal = 0; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      index = counter * restartVars[1] + skipVars;
      for (iVar = 0; iVar < nVar; iVar++) solution[iVar] = restartData[index + iVar];

      nodes->SetSolution(iPointLocal, solution);
      iPointGlobalLocal++;

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- Detect a wrong solution file ---*/

  if (iPointGlobalLocal < nPointDomain) {
    sbufNotMatching = 1;
  }

#ifndef HAVE_MPI
  rbufNotMatching = sbufNotMatching;
#else
  SU2_MPI::Allreduce(&sbufNotMatching, &rbufNotMatching, 1, MPI_UNSIGNED_SHORT, MPI_SUM, SU2_MPI::GetComm());
#endif
  if (rbufNotMatching != 0) {
    SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                       string("It could be empty lines at the end of the file."),
                   CURRENT_FUNCTION);
  }

  /*--- Communicate the loaded solution on the fine grid before we transfer
   it down to the coarse levels. We also call the preprocessing routine
   on the fine level in order to have all necessary quantities updated. ---*/

  solver[MESH_0][ADJFLOW_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][ADJFLOW_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][ADJFLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                             RUNTIME_FLOW_SYS, false);

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (iMesh = 1; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][ADJFLOW_SOL]->GetNodes()->GetSolution(),
                         *geometry[iMesh], solver[iMesh][ADJFLOW_SOL]->GetNodes()->GetSolution());
    solver[iMesh][ADJFLOW_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][ADJFLOW_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][ADJFLOW_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER,
                                              RUNTIME_FLOW_SYS, false);
  }

  delete[] coord;

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};
}

void CAdjEulerSolver::SetAuxVarSurfaceGradient(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned short iDim, jDim, iNeigh, iMarker;
  unsigned short nDim = geometry->GetnDim();
  unsigned long iPoint, jPoint, iVertex;
  su2double *coordI, *coordJ, auxVarI, auxVarJ;
  su2double **smatrix, *cvector;

  smatrix = new su2double*[nDim];
  cvector = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) smatrix[iDim] = new su2double[nDim];

  /*--- Loop over boundary markers to select those for Euler or NS walls ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetSolidWall(iMarker)) {
      /*--- Loop over points on the surface (Least-Squares approximation) ---*/
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        if (geometry->nodes->GetDomain(iPoint)) {
          coordI = geometry->nodes->GetCoord(iPoint);
          auxVarI = nodes->GetAuxVar(iPoint);

          /*--- Inizialization of variables ---*/
          for (iDim = 0; iDim < nDim; iDim++) cvector[iDim] = 0.0;
          su2double r11 = 0.0, r12 = 0.0, r13 = 0.0, r22 = 0.0, r23 = 0.0, r23A = 0.0, r23B = 0.0, r33 = 0.0;

          for (iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {
            jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
            coordJ = geometry->nodes->GetCoord(jPoint);
            auxVarJ = nodes->GetAuxVar(jPoint);

            su2double weight = 0;
            for (iDim = 0; iDim < nDim; iDim++) weight += (coordJ[iDim] - coordI[iDim]) * (coordJ[iDim] - coordI[iDim]);

            /*--- Sumations for entries of upper triangular matrix R ---*/
            r11 += (coordJ[0] - coordI[0]) * (coordJ[0] - coordI[0]) / weight;
            r12 += (coordJ[0] - coordI[0]) * (coordJ[1] - coordI[1]) / weight;
            r22 += (coordJ[1] - coordI[1]) * (coordJ[1] - coordI[1]) / weight;
            if (nDim == 3) {
              r13 += (coordJ[0] - coordI[0]) * (coordJ[2] - coordI[2]) / weight;
              r23A += (coordJ[1] - coordI[1]) * (coordJ[2] - coordI[2]) / weight;
              r23B += (coordJ[0] - coordI[0]) * (coordJ[2] - coordI[2]) / weight;
              r33 += (coordJ[2] - coordI[2]) * (coordJ[2] - coordI[2]) / weight;
            }

            /*--- Entries of c:= transpose(A)*b ---*/
            for (iDim = 0; iDim < nDim; iDim++)
              cvector[iDim] += (coordJ[iDim] - coordI[iDim]) * (auxVarJ - auxVarI) / weight;
          }

          /*--- Entries of upper triangular matrix R ---*/
          r11 = sqrt(r11);
          r12 = r12 / r11;
          r22 = sqrt(r22 - r12 * r12);
          if (nDim == 3) {
            r13 = r13 / r11;
            r23 = r23A / r22 - r23B * r12 / (r11 * r22);
            r33 = sqrt(r33 - r23 * r23 - r13 * r13);
          }
          /*--- S matrix := inv(R)*traspose(inv(R)) ---*/
          if (nDim == 2) {
            su2double detR2 = (r11 * r22) * (r11 * r22);
            smatrix[0][0] = (r12 * r12 + r22 * r22) / detR2;
            smatrix[0][1] = -r11 * r12 / detR2;
            smatrix[1][0] = smatrix[0][1];
            smatrix[1][1] = r11 * r11 / detR2;
          } else {
            su2double detR2 = (r11 * r22 * r33) * (r11 * r22 * r33);
            su2double z11, z12, z13, z22, z23, z33;  // aux vars
            z11 = r22 * r33;
            z12 = -r12 * r33;
            z13 = r12 * r23 - r13 * r22;
            z22 = r11 * r33;
            z23 = -r11 * r23;
            z33 = r11 * r22;
            smatrix[0][0] = (z11 * z11 + z12 * z12 + z13 * z13) / detR2;
            smatrix[0][1] = (z12 * z22 + z13 * z23) / detR2;
            smatrix[0][2] = (z13 * z33) / detR2;
            smatrix[1][0] = smatrix[0][1];
            smatrix[1][1] = (z22 * z22 + z23 * z23) / detR2;
            smatrix[1][2] = (z23 * z33) / detR2;
            smatrix[2][0] = smatrix[0][2];
            smatrix[2][1] = smatrix[1][2];
            smatrix[2][2] = (z33 * z33) / detR2;
          }
          /*--- Computation of the gradient: S*c ---*/
          su2double product;
          for (iDim = 0; iDim < nDim; iDim++) {
            product = 0.0;
            for (jDim = 0; jDim < nDim; jDim++) product += smatrix[iDim][jDim] * cvector[jDim];
            nodes->SetAuxVarGradient(iPoint, 0, iDim, product);
          }
        }
      } /*--- End of loop over surface points ---*/
    }
  }

  /*--- Memory deallocation ---*/
  for (iDim = 0; iDim < nDim; iDim++) delete[] smatrix[iDim];
  delete[] cvector;
  delete[] smatrix;
}
