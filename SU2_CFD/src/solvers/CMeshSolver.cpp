/*!
 * \file CMeshSolver.cpp
 * \brief Main subroutines to solve moving meshes using a pseudo-linear elastic approach.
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

#include "../../../Common/include/adt/CADTPointsOnlyClass.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../include/solvers/CMeshSolver.hpp"
#include "../../include/numerics/elasticity/CFEALinearElasticity.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

using namespace GeometryToolbox;

CMeshSolver::CMeshSolver(CGeometry* geometry, CConfig* config) : CFEASolver(LinearSolverMode::MESH_DEFORM) {
  SU2_ZONE_SCOPED

  /*--- Initialize some booleans that determine the kind of problem at hand. ---*/

  timeDomain = config->GetTimeDomain();
  multizone = config->GetMultizoneProblem();

  /*--- Determine if the stiffness per-element is set ---*/
  switch (config->GetDeformStiffnessType()) {
    case INVERSE_VOLUME:
    case SOLID_WALL_DISTANCE:
      stiffnessSet = false;
      break;
    case CONSTANT_STIFFNESS:
      stiffnessSet = true;
      break;
  }

  /*--- Initialize the number of spatial dimensions, length of the state
   vector (same as spatial dimensions for grid deformation), and grid nodes. ---*/

  unsigned short iDim;
  unsigned long iPoint, iElem;

  nDim = geometry->GetnDim();
  nVar = geometry->GetnDim();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();
  nElement = geometry->GetnElem();

  minVolumeRef = 0.0;
  minVolumeCurr = 0.0;

  maxVolumeRef = 0.0;
  maxVolumeCurr = 0.0;

  /*--- Initialize the node structure ---*/

  nodes = new CMeshBoundVariable(nPoint, nDim, config);
  SetBaseClassPointerToNodes();

  /*--- Set which points are vertices and allocate boundary data. ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; ++iDim) nodes->SetMeshCoord(iPoint, iDim, geometry->nodes->GetCoord(iPoint, iDim));

    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      long iVertex = geometry->nodes->GetVertex(iPoint, iMarker);
      if (iVertex >= 0) {
        nodes->SetIsVertex(iPoint, true);
        break;
      }
    }
  }
  static_cast<CMeshBoundVariable*>(nodes)->AllocateBoundaryVariables(config);

  /*--- Initialize the element structure ---*/

  element.resize(nElement);

  /*--- Initialize matrix, solution, and r.h.s. structures for the linear solver. ---*/

  if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (Mesh Deformation)." << endl;

  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
  jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, false, geometry, config);

  /*--- Initialize structures for hybrid-parallel mode. ---*/

  HybridParallelInitialization(geometry);

  /*--- Element container structure. ---*/

  if (nDim == 2) {
    for (int thread = 0; thread < omp_get_max_threads(); ++thread) {
      const int offset = thread * MAX_FE_KINDS;
      elementContainer[FEA_TERM][EL_TRIA + offset] = new CTRIA1();
      elementContainer[FEA_TERM][EL_QUAD + offset] = new CQUAD4();
    }
  } else {
    for (int thread = 0; thread < omp_get_max_threads(); ++thread) {
      const int offset = thread * MAX_FE_KINDS;
      elementContainer[FEA_TERM][EL_TETRA + offset] = new CTETRA1();
      elementContainer[FEA_TERM][EL_HEXA + offset] = new CHEXA8();
      elementContainer[FEA_TERM][EL_PYRAM + offset] = new CPYRAM5();
      elementContainer[FEA_TERM][EL_PRISM + offset] = new CPRISM6();
    }
  }

  /*--- Initialize the BGS residuals in multizone problems. ---*/
  if (config->GetMultizoneResidual()) {
    residualBGS.resize(nVar, 0.0);
    residualMaxBGS.resize(nVar, 0.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  }

  /*--- Allocate element properties - only the index, to allow further integration with CFEASolver on a later stage
   * ---*/
  elementProperties = new CProperty*[nElement];
  for (iElem = 0; iElem < nElement; iElem++) {
    elementProperties[iElem] = new CProperty(iElem);
  }

  /*--- Compute the element volumes using the reference coordinates ---*/
  SU2_OMP_PARALLEL { SetMinMaxVolume(geometry, config, false); }
  END_SU2_OMP_PARALLEL

  /*--- Compute the wall distance using the reference coordinates ---*/
  SetWallDistance(geometry, config);

  if (size != SINGLE_NODE) {
    vector<unsigned short> essentialMarkers;
    /*--- Markers types covered in SetBoundaryDisplacements. ---*/
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (((config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) &&
           (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)) ||
          (config->GetMarkerAllDeformMesh(iMarker) == YES) || (config->GetMarkerAllMoving(iMarker) == YES)) {
        essentialMarkers.push_back(iMarker);
      }
    }
    SetVertexEliminationSchedule(geometry, essentialMarkers);
  }

  solverName = "MESH";
}

void CMeshSolver::SetMinMaxVolume(CGeometry* geometry, CConfig* config, bool updated) {
  SU2_ZONE_SCOPED

  /*--- This routine is for post processing, it does not need to be recorded. ---*/
  const bool wasActive = AD::BeginPassive();

  /*--- Initialize shared reduction variables. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    maxVolume = -1E22;
    minVolume = 1E22;
    elemCounter = 0;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Local min/max, final reduction outside loop. ---*/
  su2double maxVol = -1E22, minVol = 1E22;
  unsigned long elCount = 0;

  /*--- Loop over the elements in the domain. ---*/

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (unsigned long iElem = 0; iElem < nElement; iElem++) {
    int thread = omp_get_thread_num();

    int elKind;
    unsigned short iNode, nNodes, iDim;

    GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

    CElement* feaElem = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

    /*--- For the number of nodes, we get the coordinates from
     *    the connectivity matrix and the geometry structure. ---*/

    for (iNode = 0; iNode < nNodes; iNode++) {
      auto indexNode = geometry->elem[iElem]->GetNode(iNode);

      /*--- Compute the volume with the reference or current coordinates. ---*/
      for (iDim = 0; iDim < nDim; iDim++) {
        su2double valCoord = nodes->GetMeshCoord(indexNode, iDim);
        if (updated) valCoord += nodes->GetSolution(indexNode, iDim);

        feaElem->SetRefCoord(iNode, iDim, valCoord);
      }
    }

    /*--- Compute the volume of the element (or the area in 2D cases ). ---*/

    su2double elemVolume;
    if (nDim == 2)
      elemVolume = feaElem->ComputeArea();
    else
      elemVolume = feaElem->ComputeVolume();

    maxVol = max(maxVol, elemVolume);
    minVol = min(minVol, elemVolume);

    if (updated)
      element[iElem].SetCurrVolume(elemVolume);
    else
      element[iElem].SetRefVolume(elemVolume);

    /*--- Count distorted elements. ---*/
    if (elemVolume <= 0.0) elCount++;
  }
  END_SU2_OMP_FOR
  AtomicMax(maxVol, maxVolume);
  AtomicMin(minVol, minVolume);
  AtomicAdd(elCount, elemCounter);

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    elCount = elemCounter;
    maxVol = maxVolume;
    minVol = minVolume;
    SU2_MPI::Allreduce(&elCount, &elemCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&maxVol, &maxVolume, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&minVol, &minVolume, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Volume from 0 to 1 ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iElem = 0; iElem < nElement; iElem++) {
    if (updated) {
      su2double elemVolume = element[iElem].GetCurrVolume() / maxVolume;
      element[iElem].SetCurrVolume(elemVolume);
    } else {
      su2double elemVolume = element[iElem].GetRefVolume() / maxVolume;
      element[iElem].SetRefVolume(elemVolume);
    }
  }
  END_SU2_OMP_FOR

  /*--- Store the maximum and minimum volume. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    if (updated) {
      maxVolumeCurr = maxVolume;
      minVolumeCurr = minVolume;
    } else {
      maxVolumeRef = maxVolume;
      minVolumeRef = minVolume;
    }

    if ((elemCounter != 0) && (rank == MASTER_NODE))
      cout << "There are " << elemCounter << " elements with negative volume.\n" << endl;
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  AD::EndPassive(wasActive);
}

void CMeshSolver::SetWallDistance(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Initialize min and max distance ---*/

  maxDistance = -1E22;
  minDistance = 1E22;

  /*--- Compute the total number of nodes on no-slip boundaries ---*/

  unsigned long nVertexSolidWall = 0;
  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); ++iMarker) {
    if (config->GetSolidWall(iMarker) && !config->GetMarkerAllDeformMeshSymPlane(iMarker)) {
      nVertexSolidWall += geometry->GetnVertex(iMarker);
    }
  }

  /*--- Allocate the vectors to hold boundary node coordinates
   and its local ID. ---*/

  vector<su2double> coordBound(nDim * nVertexSolidWall);
  vector<unsigned long> pointIDs(nVertexSolidWall);

  /*--- Retrieve and store the coordinates of the no-slip boundary nodes
   and their local point IDs. ---*/

  for (unsigned long iMarker = 0, ii = 0, jj = 0; iMarker < config->GetnMarkerAll(); ++iMarker) {
    if (!config->GetSolidWall(iMarker) || config->GetMarkerAllDeformMeshSymPlane(iMarker)) continue;

    for (auto iVertex = 0u; iVertex < geometry->GetnVertex(iMarker); ++iVertex) {
      auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      pointIDs[jj++] = iPoint;
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        coordBound[ii++] = nodes->GetMeshCoord(iPoint, iDim);
      }
    }
  }

  /*--- Build the ADT of the boundary nodes. ---*/

  CADTPointsOnlyClass wallADT(nDim, nVertexSolidWall, coordBound.data(), pointIDs.data(), true);

  SU2_OMP_PARALLEL {
    /*--- Loop over all interior mesh nodes and compute the distances to each
     of the no-slip boundary nodes. Store the minimum distance to the wall
     for each interior mesh node. ---*/

    if (wallADT.IsEmpty()) {
      /*--- No solid wall boundary nodes in the entire mesh. Set the
       wall distance to MaxDistance so we get stiffness of 1. ---*/

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
        nodes->SetWallDistance(iPoint, maxDistance);
      }
      END_SU2_OMP_FOR
    } else {
      su2double maxDistanceLocal = -1E22, minDistanceLocal = 1E22;

      /*--- Solid wall boundary nodes are present. Compute the wall
       distance for all nodes. ---*/
      SU2_OMP_FOR_DYN(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
        su2double dist;
        unsigned long pointID;
        int rankID;
        wallADT.DetermineNearestNode(nodes->GetMeshCoord(iPoint), dist, pointID, rankID);
        nodes->SetWallDistance(iPoint, dist);

        maxDistanceLocal = max(maxDistanceLocal, dist);

        /*--- To discard points on the surface we use > EPS ---*/

        if (dist > EPS) minDistanceLocal = min(minDistanceLocal, dist);
      }
      END_SU2_OMP_FOR

      AtomicMax(maxDistanceLocal, maxDistance);
      AtomicMin(minDistanceLocal, minDistance);

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        maxDistanceLocal = maxDistance;
        minDistanceLocal = minDistance;
        SU2_MPI::Allreduce(&maxDistanceLocal, &maxDistance, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&minDistanceLocal, &minDistance, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    }

    /*--- Normalize distance from 0 to 1 ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      su2double nodeDist = nodes->GetWallDistance(iPoint) / maxDistance;
      nodes->SetWallDistance(iPoint, nodeDist);
    }
    END_SU2_OMP_FOR

    /*--- Compute the element distances ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iElem = 0ul; iElem < nElement; iElem++) {
      int elKind;
      unsigned short nNodes = 0;
      GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

      /*--- Average the distance of the nodes in the element ---*/

      su2double elemDist = 0.0;
      for (auto iNode = 0u; iNode < nNodes; iNode++) {
        auto iPoint = geometry->elem[iElem]->GetNode(iNode);
        elemDist += nodes->GetWallDistance(iPoint);
      }
      elemDist = elemDist / su2double(nNodes);

      element[iElem].SetWallDistance(elemDist);
    }
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL
}

void CMeshSolver::InstantiateNumerics(const CGeometry* geometry, CConfig* config, unsigned short iMesh) {
  /*--- The mesh deformation is only solved on the finest mesh. ---*/
  if (iMesh != MESH_0) return;

  numericsContainer.Set(FEA_TERM, [&]() { return new CFEAMeshElasticity(nDim, nDim, geometry->GetnElem(), config); });
}

void CMeshSolver::SetMeshStiffness(CNumerics** numerics, CConfig* config) {
  SU2_ZONE_SCOPED

  if (stiffnessSet) return;

  /*--- Use the config option as an upper bound on elasticity modulus.
   *    For RANS meshes the range of element volume or wall distance is
   *    very large and leads to an ill-conditioned stiffness matrix.
   *    Absolute values of elasticity modulus are not important for
   *    mesh deformation, since linear elasticity is used and all
   *    boundary conditions are essential (Dirichlet). ---*/
  const su2double maxE = config->GetDeformElasticityMod();

  /*--- All threads must execute the entire loop (no worksharing),
   *    each sets the stiffnesses for its numerics instance. ---*/
  SU2_OMP_PARALLEL {
    CNumerics* myNumerics = numerics[FEA_TERM + omp_get_thread_num() * MAX_TERMS];

    switch (config->GetDeformStiffnessType()) {
      /*--- Stiffness inverse of the volume of the element. ---*/
      case INVERSE_VOLUME:
        for (unsigned long iElem = 0; iElem < nElement; iElem++) {
          su2double e = 1.0 / element[iElem].GetRefVolume();
          myNumerics->SetMeshElasticProperties(iElem, min(e, maxE));
        }
        break;

      /*--- Stiffness inverse of the distance of the element to the closest wall. ---*/
      case SOLID_WALL_DISTANCE: {
        const su2double offset = config->GetDeformStiffLayerSize();
        if (fabs(offset) > 0.0) {
          /*--- With prescribed layer of maximum stiffness (reaches max and holds). ---*/
          su2double d0 = offset / maxDistance;
          su2double dmin = 1.0 / maxE;
          su2double scale = 1.0 / (1.0 - d0);
          for (unsigned long iElem = 0; iElem < nElement; iElem++) {
            su2double e = 1.0 / max(dmin, (element[iElem].GetWallDistance() - d0) * scale);
            myNumerics->SetMeshElasticProperties(iElem, e);
          }
        } else {
          /*--- Without prescribed layer of maximum stiffness (may not reach max). ---*/
          for (unsigned long iElem = 0; iElem < nElement; iElem++) {
            su2double e = 1.0 / element[iElem].GetWallDistance();
            myNumerics->SetMeshElasticProperties(iElem, min(e, maxE));
          }
        }
      } break;
    }
  }
  END_SU2_OMP_PARALLEL

  stiffnessSet = true;
}

void CMeshSolver::DeformMesh(CGeometry** geometry, CNumerics** numerics, CConfig* config) {
  SU2_ZONE_SCOPED

  if (multizone) nodes->SetBGSSolutionK();

  /*--- Capture a few MPI dependencies for AD. ---*/
  geometry[MESH_0]->InitiateComms(geometry[MESH_0], config, MpiQuantities::COORDINATES);
  geometry[MESH_0]->CompleteComms(geometry[MESH_0], config, MpiQuantities::COORDINATES);

  InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  InitiateComms(geometry[MESH_0], config, MpiQuantities::MESH_DISPLACEMENTS);
  CompleteComms(geometry[MESH_0], config, MpiQuantities::MESH_DISPLACEMENTS);

  /*--- Compute the stiffness matrix, no point recording because we clear the residual. ---*/

  const bool wasActive = AD::BeginPassive();

  ComputeStiffMatrix(geometry[MESH_0], numerics, config);

  AD::EndPassive(wasActive);

  /*--- Clear residual (loses AD info), we do not want an incremental solution. ---*/
  SU2_OMP_PARALLEL {
    linSysRes.SetValZero();

    if (timeDomain && config->GetFSISimulation()) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint)
        for (unsigned short iDim = 0; iDim < nDim; ++iDim) linSysSol(iPoint, iDim) = nodes->GetSolution(iPoint, iDim);
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL

  /*--- Impose boundary conditions (all of them are ESSENTIAL BC's - displacements). ---*/
  SetBoundaryDisplacements(geometry[MESH_0], config, false);

  /*--- Solve the linear system. ---*/
  SolveSystem(geometry[MESH_0], config);

  SU2_OMP_PARALLEL {
    /*--- Update the grid coordinates and cell volumes using the solution
       of the linear system (usol contains the x, y, z displacements). ---*/
    UpdateGridCoord(geometry[MESH_0], config);

    /*--- Update the dual grid. ---*/
    CGeometry::UpdateGeometry(geometry, config);

    /*--- Check for failed deformation (negative volumes). ---*/
    SetMinMaxVolume(geometry[MESH_0], config, true);

    /*--- The Grid Velocity is only computed if the problem is time domain ---*/
    if (timeDomain && !config->GetFSISimulation()) ComputeGridVelocity(geometry, config);
  }
  END_SU2_OMP_PARALLEL

  if (timeDomain && config->GetFSISimulation()) {
    ComputeGridVelocityFromBoundary(geometry, numerics, config);
  }
}

void CMeshSolver::UpdateGridCoord(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Update the grid coordinates using the solution of the linear system ---*/

  /*--- LinSysSol contains the absolute x, y, z displacements. ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      /*--- Retrieve the displacement from the solution of the linear system ---*/
      su2double valDisp = linSysSol(iPoint, iDim);
      /*--- Store the displacement of the mesh node ---*/
      nodes->SetSolution(iPoint, iDim, valDisp);
      /*--- Compute the current coordinate as Mesh_Coord + Displacement ---*/
      su2double valCoord = nodes->GetMeshCoord(iPoint, iDim) + valDisp;
      /*--- Update the geometry container ---*/
      geometry->nodes->SetCoord(iPoint, iDim, valCoord);
    }
  }
  END_SU2_OMP_FOR

  /*--- Communicate the updated displacements and mesh coordinates. ---*/
  geometry->InitiateComms(geometry, config, MpiQuantities::COORDINATES);
  geometry->CompleteComms(geometry, config, MpiQuantities::COORDINATES);
}

void CMeshSolver::ComputeGridVelocityFromBoundary(CGeometry** geometry, CNumerics** numerics, CConfig* config) {
  SU2_ZONE_SCOPED

  if (config->GetnZone() == 1)
    SU2_MPI::Error(
        "It is not possible to compute grid velocity from boundary velocity for single zone problems.\n"
        "MARKER_FLUID_LOAD should only be used for structural boundaries.",
        CURRENT_FUNCTION);

  /*--- Compute the stiffness matrix, no point recording because we clear the residual. ---*/

  const bool wasActive = AD::BeginPassive();

  ComputeStiffMatrix(geometry[MESH_0], numerics, config);

  AD::EndPassive(wasActive);

  const su2double velRef = config->GetVelocityRef();
  const su2double invVelRef = 1.0 / velRef;

  /*--- Clear residual (loses AD info), we do not want an incremental solution. ---*/
  SU2_OMP_PARALLEL {
    linSysRes.SetValZero();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++)
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        linSysSol(iPoint, iDim) = geometry[MESH_0]->nodes->GetGridVel(iPoint)[iDim] * velRef;
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL

  /*--- Impose boundary conditions including boundary velocity ---*/
  SetBoundaryDisplacements(geometry[MESH_0], config, true);

  /*--- Solve the linear system. ---*/
  SolveSystem(geometry[MESH_0], config);

  SU2_OMP_PARALLEL {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++)
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        geometry[MESH_0]->nodes->SetGridVel(iPoint, iDim, linSysSol(iPoint, iDim) * invVelRef);
    END_SU2_OMP_FOR

    for (auto iMGlevel = 1u; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
      geometry[iMGlevel]->SetRestrictedGridVelocity(geometry[iMGlevel - 1]);
  }
  END_SU2_OMP_PARALLEL
}

void CMeshSolver::ComputeGridVelocity(CGeometry** geometry, const CConfig* config) const {
  SU2_ZONE_SCOPED

  /*--- Compute the velocity of each node. ---*/

  const bool firstOrder = config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST;
  const bool secondOrder = config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND;
  const su2double invTimeStep = 1.0 / config->GetDeltaUnstTimeND();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Coordinates of the current point at n+1, n, & n-1 time levels. ---*/

    const su2double* dispNM1 = nodes->GetSolutionTimeN1(iPoint);
    const su2double* dispN = nodes->GetSolutionTimeN(iPoint);
    const su2double* dispNP1 = nodes->GetSolution(iPoint);

    /*--- Compute mesh velocity for this point with 1st or 2nd-order approximation. ---*/

    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      su2double gridVel = 0.0;
      if (firstOrder)
        gridVel = (dispNP1[iDim] - dispN[iDim]) * invTimeStep;
      else if (secondOrder)
        gridVel = (1.5 * dispNP1[iDim] - 2.0 * dispN[iDim] + 0.5 * dispNM1[iDim]) * invTimeStep;

      geometry[MESH_0]->nodes->SetGridVel(iPoint, iDim, gridVel);
    }
  }
  END_SU2_OMP_FOR

  for (auto iMGlevel = 1u; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
    geometry[iMGlevel]->SetRestrictedGridVelocity(geometry[iMGlevel - 1]);
}

void CMeshSolver::BCDeforming(CGeometry* geometry, const CConfig* config, unsigned short marker, bool velocity) {
  SU2_ZONE_SCOPED

  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Retrieve the boundary displacement or velocity ---*/
    su2double sol[MAXNVAR] = {0.0};
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      if (velocity)
        sol[iDim] = nodes->GetBoundVel(iPoint, iDim);
      else
        sol[iDim] = nodes->GetBoundDisp(iPoint, iDim);
    }
    linSysSol.SetBlock(iPoint, sol);
    jacobian.EnforceSolutionAtNode(iPoint, sol, linSysRes);
  }
}

void CMeshSolver::SetBoundaryDisplacements(CGeometry* geometry, CConfig* config, bool velocityTransfer) {
  SU2_ZONE_SCOPED

  /* Surface motions are not applied during discrete adjoint runs as the corresponding
   * boundary displacements are computed when loading the primal solution, and it
   * would be complex to account for the incremental nature of these motions.
   * The derivatives are still correct since the motion does not depend on the solution,
   * but this means that (for now) we cannot get derivatives w.r.t. motion parameters. */

  if (config->GetSurfaceMovement(DEFORMING) && !config->GetDiscreteAdjoint()) {
    if (velocityTransfer) SU2_MPI::Error("Forced motions are not compatible with FSI simulations.", CURRENT_FUNCTION);

    if (rank == MASTER_NODE) cout << endl << " Updating surface positions." << endl;

    SurfaceTranslating(geometry, config, config->GetTimeIter());
    SurfacePlunging(geometry, config, config->GetTimeIter());
    SurfacePitching(geometry, config, config->GetTimeIter());
    SurfaceRotating(geometry, config, config->GetTimeIter());
  }

  unsigned short iMarker;

  /*--- Impose zero displacements of all non-moving surfaces that are not MARKER_DEFORM_SYM_PLANE. ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllDeformMesh(iMarker) == NO) && (config->GetMarkerAllDeformMeshSymPlane(iMarker) == NO) &&
        (config->GetMarkerAllMoving(iMarker) == NO) && (config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
        (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE)) {
      BCClamped(geometry, config, iMarker);
    }
  }

  /*--- Impose displacement boundary conditions and symmetry. ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllDeformMesh(iMarker) == YES) || (config->GetMarkerAllMoving(iMarker) == YES)) {
      BCDeforming(geometry, config, iMarker, velocityTransfer);
    } else if (config->GetMarkerAllDeformMeshSymPlane(iMarker) == YES) {
      BCSymPlane(geometry, config, iMarker);
    }
  }

  /*--- Clamp far away nodes according to deform limit. ---*/
  if ((config->GetDeformStiffnessType() == SOLID_WALL_DISTANCE) && (config->GetDeformLimit() < maxDistance)) {
    const su2double limit = config->GetDeformLimit() / maxDistance;

    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      if (nodes->GetWallDistance(iPoint) <= limit) continue;

      su2double zeros[MAXNVAR] = {0.0};
      nodes->SetSolution(iPoint, zeros);
      linSysSol.SetBlock(iPoint, zeros);
      jacobian.EnforceSolutionAtNode(iPoint, zeros, linSysRes);
    }
  }

  /*--- Clamp nodes outside of a given area. ---*/
  if (config->GetHoldGridFixed()) {
    auto minCoordValues = config->GetHoldGridFixedCoord();
    auto maxCoordValues = &config->GetHoldGridFixedCoord()[3];

    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
      auto coord = geometry->nodes->GetCoord(iPoint);
      for (auto iDim = 0; iDim < nDim; iDim++) {
        if ((coord[iDim] < minCoordValues[iDim]) || (coord[iDim] > maxCoordValues[iDim])) {
          su2double zeros[MAXNVAR] = {0.0};
          nodes->SetSolution(iPoint, zeros);
          linSysSol.SetBlock(iPoint, zeros);
          jacobian.EnforceSolutionAtNode(iPoint, zeros, linSysRes);
          break;
        }
      }
    }
  }
}

void CMeshSolver::SetDualTimeMesh() {
  SU2_ZONE_SCOPED

  nodes->SetSolutionTimeN1();
  nodes->SetSolutionTimeN();
}

void CMeshSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  string filename = config->GetSolutionFileName();

  if (config->GetReadBinaryRestart()) {
    filename = config->GetFilename(filename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, filename);
  } else {
    filename = config->GetFilename(filename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, filename);
  }

  /*--- Load data from the restart into correct containers. ---*/

  unsigned long iPointGlobal, counter = 0;

  for (iPointGlobal = 0; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    auto iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal >= 0) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      auto index = counter * restartVars[1];

      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        /*--- Update the coordinates of the mesh ---*/
        su2double currCoord = restartData[index + iDim];
        /// TODO: "Double deformation" in multizone adjoint if this is set here?
        ///       In any case it should not be needed as deformation is called before other solvers
        /// geometry[MESH_0]->nodes->SetCoord(iPointLocal, iDim, currCoord);

        /*--- Store the displacements computed as the current coordinates
         minus the coordinates of the reference mesh file ---*/
        su2double displ = currCoord - nodes->GetMeshCoord(iPointLocal, iDim);
        nodes->SetSolution(iPointLocal, iDim, displ);
      }

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- Detect a wrong solution file ---*/

  if (counter != nPointDomain) {
    SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                       string("It could be empty lines at the end of the file."),
                   CURRENT_FUNCTION);
  }

  /*--- Communicate the loaded displacements. ---*/
  solver[MESH_0][MESH_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][MESH_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  /*--- Init the linear system solution. ---*/
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      linSysSol(iPoint, iDim) = nodes->GetSolution(iPoint, iDim);
    }
  }

  /*--- For time-domain problems, we need to compute the grid velocities. ---*/
  if (timeDomain && !config->GetFSISimulation()) {
    /*--- Update the old geometry (coordinates n and n-1) ---*/
    RestartOldGeometry(geometry[MESH_0], config);

    /*--- Once Displacement_n and Displacement_n1 are filled we can compute the Grid Velocity ---*/
    ComputeGridVelocity(geometry, config);
  }

  /*--- Store the boundary displacements at the Bound_Disp variable. ---*/

  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllDeformMesh(iMarker) == YES) || (config->GetMarkerAllMoving(iMarker) == YES)) {
      for (unsigned long iVertex = 0; iVertex < geometry[MESH_0]->nVertex[iMarker]; iVertex++) {
        /*--- Get node index. ---*/
        auto iNode = geometry[MESH_0]->vertex[iMarker][iVertex]->GetNode();

        /*--- Set boundary solution. ---*/
        nodes->SetBoundDisp(iNode, nodes->GetSolution(iNode));
      }
    }
  }

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};
}

void CMeshSolver::RestartOldGeometry(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- This function is intended for dual time simulations ---*/

  /*--- Determine how many files need to be read. ---*/

  unsigned short nSteps = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) ? 2 : 1;

  for (unsigned short iStep = 1; iStep <= nSteps; ++iStep) {
    MpiQuantities commType = (iStep == 1) ? MpiQuantities::SOLUTION_TIME_N : MpiQuantities::SOLUTION_TIME_N1;

    /*--- Modify file name for an unsteady restart ---*/
    int unstRestartIter;
    if (!config->GetDiscreteAdjoint())
      unstRestartIter = static_cast<int>(config->GetRestartIter()) - iStep;
    else
      unstRestartIter = static_cast<int>(config->GetUnstAdjointIter()) - config->GetTimeIter() - iStep - 1;

    if (unstRestartIter < 0) {
      if (rank == MASTER_NODE) cout << "Requested mesh restart filename is negative. Setting zero displacement" << endl;

      for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          if (iStep == 1)
            nodes->SetSolutionTimeN(iPoint, iDim, 0.0);
          else
            nodes->SetSolutionTimeN1(iPoint, iDim, 0.0);
        }
      }
    } else {
      /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/
      string restartFilename = config->GetSolutionFileName();

      if (config->GetReadBinaryRestart()) {
        restartFilename = config->GetFilename(restartFilename, ".dat", unstRestartIter);
        ReadSU2RestartBinary(geometry, config, restartFilename);
      } else {
        restartFilename = config->GetFilename(restartFilename, ".csv", unstRestartIter);
        ReadSU2RestartASCII(geometry, config, restartFilename);
      }

      /*--- Load data from the restart into correct containers. ---*/

      unsigned long iPointGlobal, counter = 0;

      for (iPointGlobal = 0; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++) {
        /*--- Retrieve local index. If this node from the restart file lives
         on the current processor, we will load and instantiate the vars. ---*/

        auto iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

        if (iPointLocal >= 0) {
          /*--- We need to store this point's data, so jump to the correct
           offset in the buffer of data from the restart file and load it. ---*/

          auto index = counter * restartVars[1];

          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            su2double currCoord = restartData[index + iDim];
            su2double displ = currCoord - nodes->GetMeshCoord(iPointLocal, iDim);

            if (iStep == 1)
              nodes->SetSolutionTimeN(iPointLocal, iDim, displ);
            else
              nodes->SetSolutionTimeN1(iPointLocal, iDim, displ);
          }

          /*--- Increment the overall counter for how many points have been loaded. ---*/
          counter++;
        }
      }

      /*--- Detect a wrong solution file. ---*/

      if (counter != nPointDomain) {
        SU2_MPI::Error(string("The solution file ") + restartFilename + string(" doesn't match with the mesh file!\n") +
                           string("It could be empty lines at the end of the file."),
                       CURRENT_FUNCTION);
      }
    }

    /*--- Delete the class memory that is used to load the restart. ---*/

    restartVars = decltype(restartVars){};
    restartData = decltype(restartData){};

    InitiateComms(geometry, config, commType);
    CompleteComms(geometry, config, commType);

  }  // iStep
}

void CMeshSolver::SurfacePitching(CGeometry* geometry, CConfig* config, unsigned long iter) {
  SU2_ZONE_SCOPED

  su2double deltaT, timeNew, timeOld, lref;
  su2double center[3] = {0.0}, varCoord[3] = {0.0}, omega[3] = {0.0}, ampl[3] = {0.0}, phase[3] = {0.0};
  su2double varCoordAbs[3] = {0.0};
  su2double rotCoord[3] = {0.0}, r[3] = {0.0};
  su2double rotMatrix[3][3] = {{0.0}};
  su2double dtheta, dphi, dpsi;
  const su2double deg2rad = PI_NUMBER / 180.0;
  unsigned short iMarker, jMarker, iDim;
  unsigned long iPoint, iVertex;
  string markerTag, movingTag;

  /*--- Keep track of points that have been moved to avoid double
   * deformation on points that appear on multiple markers. ---*/

  const auto& vertexMap = static_cast<const CMeshBoundVariable*>(nodes)->GetVertexMap();
  std::vector<uint8_t> iPointMoved(vertexMap.GetnVertex(), false);

  /*--- Retrieve values from the config file ---*/

  deltaT = config->GetDeltaUnstTimeND();
  lref = config->GetLengthRef();

  /*--- Compute delta time based on physical time step ---*/

  timeNew = iter * deltaT;
  if (iter == 0)
    timeOld = timeNew;
  else
    timeOld = (iter - 1) * deltaT;

  /*--- Store displacement of each node on the pitching surface ---*/
  /*--- Loop over markers and find the particular marker(s) (surface) to pitch ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllMoving(iMarker) != YES) continue;

    markerTag = config->GetMarkerAllTagBound(iMarker);

    for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
      movingTag = config->GetMarkerMovingTagBound(jMarker);

      if ((markerTag != movingTag) || (config->GetKindSurfaceMovement(jMarker) != DEFORMING)) {
        continue;
      }

      /*--- Pitching origin, frequency, and amplitude from config. ---*/

      for (iDim = 0; iDim < 3; iDim++) {
        ampl[iDim] = config->GetMarkerPitchingAmpl(jMarker, iDim) * deg2rad;
        omega[iDim] = config->GetMarkerPitchingOmega(jMarker, iDim) / config->GetOmegaRef();
        phase[iDim] = config->GetMarkerPitchingPhase(jMarker, iDim) * deg2rad;
        center[iDim] = config->GetMarkerMotionOrigin(jMarker, iDim);
      }
      /*--- Print some information to the console. Be verbose at the first
       iteration only (mostly for debugging purposes). ---*/
      // Note that the MASTER_NODE might not contain all the markers being moved.

      if (rank == MASTER_NODE) {
        cout << " Storing pitching displacement for marker: ";
        cout << markerTag << "." << endl;
        if (iter == 0) {
          cout << " Pitching frequency: (" << omega[0] << ", " << omega[1];
          cout << ", " << omega[2] << ") rad/s about origin: (" << center[0];
          cout << ", " << center[1] << ", " << center[2] << ")." << endl;
          cout << " Pitching amplitude about origin: (" << ampl[0] / deg2rad;
          cout << ", " << ampl[1] / deg2rad << ", " << ampl[2] / deg2rad;
          cout << ") degrees." << endl;
          cout << " Pitching phase lag about origin: (" << phase[0] / deg2rad;
          cout << ", " << phase[1] / deg2rad << ", " << phase[2] / deg2rad;
          cout << ") degrees." << endl;
        }
      }

      /*--- Compute delta change in the angle about the x, y, & z axes. ---*/

      dtheta = -ampl[0] * (sin(omega[0] * timeNew + phase[0]) - sin(omega[0] * timeOld + phase[0]));
      dphi = -ampl[1] * (sin(omega[1] * timeNew + phase[1]) - sin(omega[1] * timeOld + phase[1]));
      dpsi = -ampl[2] * (sin(omega[2] * timeNew + phase[2]) - sin(omega[2] * timeOld + phase[2]));

      /*--- Compute rotation matrix. ---*/

      RotationMatrix(dtheta, dphi, dpsi, rotMatrix);

      /*--- Apply rotation to the vertices. ---*/

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Index and coordinates of the current point accounting for other
         * motions that may be applied, e.g. plunging. ---*/

        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Avoid moving points twice. ---*/
        auto vertexIndex = iPoint;
        vertexMap.GetVertexIndex(vertexIndex);
        if (iPointMoved[vertexIndex]) continue;
        iPointMoved[vertexIndex] = true;

        su2double coord[3] = {0.0};
        for (iDim = 0; iDim < nDim; ++iDim) {
          coord[iDim] = nodes->GetMeshCoord(iPoint, iDim) + nodes->GetBoundDisp(iPoint, iDim);
        }

        /*--- Calculate non-dim. position from rotation center ---*/

        for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (coord[iDim] - center[iDim]) / lref;

        /*--- Compute transformed point coordinates ---*/

        Rotate(rotMatrix, center, r, rotCoord);

        /*--- Calculate delta change in the x, y, & z directions ---*/
        for (iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = (rotCoord[iDim] - coord[iDim]) / lref;

        /*--- Set node displacement for volume deformation ---*/

        for (iDim = 0; iDim < nDim; iDim++) varCoordAbs[iDim] = nodes->GetBoundDisp(iPoint, iDim) + varCoord[iDim];

        nodes->SetBoundDisp(iPoint, varCoordAbs);
      }
    }
  }
  /*--- For pitching we don't update the motion origin and moment reference origin. ---*/
}

void CMeshSolver::SurfaceRotating(CGeometry* geometry, CConfig* config, unsigned long iter) {
  SU2_ZONE_SCOPED

  su2double deltaT, timeNew, timeOld, lref;
  su2double varCoordAbs[3] = {0.0};
  su2double center[3] = {0.0}, varCoord[3] = {0.0}, omega[3] = {0.0}, rotCoord[3] = {0.0}, r[3] = {0.0},
            centerAux[3] = {0.0};
  su2double rotMatrix[3][3] = {{0.0}};
  su2double dtheta, dphi, dpsi;
  unsigned short iMarker, jMarker, iDim;
  unsigned long iPoint, iVertex;
  string markerTag, movingTag;

  /*--- Keep track of points that have been moved to avoid double
   * deformation on points that appear on multiple markers. ---*/

  const auto& vertexMap = static_cast<const CMeshBoundVariable*>(nodes)->GetVertexMap();
  std::vector<uint8_t> iPointMoved(vertexMap.GetnVertex(), false);

  /*--- Retrieve values from the config file ---*/

  deltaT = config->GetDeltaUnstTimeND();
  lref = config->GetLengthRef();

  /*--- Compute delta time based on physical time step ---*/

  timeNew = iter * deltaT;
  if (iter == 0)
    timeOld = timeNew;
  else
    timeOld = (iter - 1) * deltaT;

  /*--- Store displacement of each node on the rotating surface ---*/
  /*--- Loop over markers and find the particular marker(s) (surface) to rotate ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllMoving(iMarker) != YES) continue;

    markerTag = config->GetMarkerAllTagBound(iMarker);

    for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
      movingTag = config->GetMarkerMovingTagBound(jMarker);

      if ((markerTag != movingTag) || (config->GetKindSurfaceMovement(jMarker) != DEFORMING)) {
        continue;
      }

      /*--- Rotation origin and angular velocity from config. ---*/

      for (iDim = 0; iDim < 3; iDim++) {
        omega[iDim] = config->GetMarkerRotationRate(jMarker, iDim) / config->GetOmegaRef();
        center[iDim] = config->GetMarkerMotionOrigin(jMarker, iDim);
      }

      /*--- Print some information to the console. Be verbose at the first
       iteration only (mostly for debugging purposes). ---*/
      // Note that the MASTER_NODE might not contain all the markers being moved.

      if (rank == MASTER_NODE) {
        cout << " Storing rotating displacement for marker: ";
        cout << markerTag << "." << endl;
        if (iter == 0) {
          cout << " Angular velocity: (" << omega[0] << ", " << omega[1];
          cout << ", " << omega[2] << ") rad/s about origin: (" << center[0];
          cout << ", " << center[1] << ", " << center[2] << ")." << endl;
        }
      }

      /*--- Compute delta change in the angle about the x, y, & z axes. ---*/

      dtheta = omega[0] * (timeNew - timeOld);
      dphi = omega[1] * (timeNew - timeOld);
      dpsi = omega[2] * (timeNew - timeOld);

      /*--- Compute rotation matrix. ---*/

      RotationMatrix(dtheta, dphi, dpsi, rotMatrix);

      /*--- Apply rotation to the vertices. ---*/

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Index and coordinates of the current point accounting for other
         * motions that may be applied, e.g. plunging. ---*/

        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Avoid moving points twice. ---*/
        auto vertexIndex = iPoint;
        vertexMap.GetVertexIndex(vertexIndex);
        if (iPointMoved[vertexIndex]) continue;
        iPointMoved[vertexIndex] = true;

        su2double coord[3] = {0.0};
        for (iDim = 0; iDim < nDim; ++iDim) {
          coord[iDim] = nodes->GetMeshCoord(iPoint, iDim) + nodes->GetBoundDisp(iPoint, iDim);
        }

        /*--- Calculate non-dim. position from rotation center ---*/

        for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (coord[iDim] - center[iDim]) / lref;

        /*--- Compute transformed point coordinates ---*/

        Rotate(rotMatrix, center, r, rotCoord);

        /*--- Calculate delta change in the x, y, & z directions ---*/
        for (iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = (rotCoord[iDim] - coord[iDim]) / lref;

        /*--- Set node displacement for volume deformation ---*/
        for (iDim = 0; iDim < nDim; iDim++) varCoordAbs[iDim] = nodes->GetBoundDisp(iPoint, iDim) + varCoord[iDim];

        nodes->SetBoundDisp(iPoint, varCoordAbs);
      }
    }
  }

  /*--- When updating the origins it is assumed that all markers have the
   same rotation movement, because we use the last markers rotation matrix and center ---*/

  /*--- Set the mesh motion center to the new location after
   incrementing the position with the rotation. This new
   location will be used for subsequent mesh motion for the given marker.---*/

  for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
    /*-- Check if we want to update the motion origin for the given marker ---*/

    if (config->GetMoveMotionOrigin(jMarker) != YES) continue;

    for (iDim = 0; iDim < 3; iDim++) centerAux[iDim] = config->GetMarkerMotionOrigin(jMarker, iDim);

    /*--- Calculate non-dim. position from rotation center ---*/

    for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (centerAux[iDim] - center[iDim]) / lref;

    /*--- Compute transformed point coordinates ---*/

    Rotate(rotMatrix, center, r, rotCoord);

    /*--- Calculate delta change in the x, y, & z directions ---*/
    for (iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = (rotCoord[iDim] - centerAux[iDim]) / lref;

    for (iDim = 0; iDim < 3; iDim++) centerAux[iDim] += varCoord[iDim];

    config->SetMarkerMotionOrigin(centerAux, jMarker);
  }

  /*--- Set the moment computation center to the new location after
   incrementing the position with the rotation. ---*/

  for (jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    centerAux[0] = config->GetRefOriginMomentX(jMarker);
    centerAux[1] = config->GetRefOriginMomentY(jMarker);
    centerAux[2] = config->GetRefOriginMomentZ(jMarker);

    /*--- Calculate non-dim. position from rotation center ---*/

    for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (centerAux[iDim] - center[iDim]) / lref;

    /*--- Compute transformed point coordinates ---*/

    Rotate(rotMatrix, center, r, rotCoord);

    /*--- Calculate delta change in the x, y, & z directions ---*/
    for (iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = (rotCoord[iDim] - centerAux[iDim]) / lref;

    config->SetRefOriginMomentX(jMarker, centerAux[0] + varCoord[0]);
    config->SetRefOriginMomentY(jMarker, centerAux[1] + varCoord[1]);
    config->SetRefOriginMomentZ(jMarker, centerAux[2] + varCoord[2]);
  }
}

void CMeshSolver::SurfacePlunging(CGeometry* geometry, CConfig* config, unsigned long iter) {
  SU2_ZONE_SCOPED

  su2double deltaT, timeNew, timeOld, lref;
  su2double center[3] = {0.0}, varCoord[3] = {0.0}, omega[3] = {0.0}, ampl[3] = {0.0};
  su2double varCoordAbs[3] = {0.0};
  const su2double deg2rad = PI_NUMBER / 180.0;
  unsigned short iMarker, jMarker;
  unsigned long iPoint, iVertex;
  string markerTag, movingTag;
  unsigned short iDim;

  /*--- Keep track of points that have been moved to avoid double
   * deformation on points that appear on multiple markers. ---*/

  const auto& vertexMap = static_cast<const CMeshBoundVariable*>(nodes)->GetVertexMap();
  std::vector<uint8_t> iPointMoved(vertexMap.GetnVertex(), false);

  /*--- Retrieve values from the config file ---*/

  deltaT = config->GetDeltaUnstTimeND();
  lref = config->GetLengthRef();

  /*--- Compute delta time based on physical time step ---*/

  timeNew = iter * deltaT;
  if (iter == 0)
    timeOld = timeNew;
  else
    timeOld = (iter - 1) * deltaT;

  /*--- Store displacement of each node on the plunging surface ---*/
  /*--- Loop over markers and find the particular marker(s) (surface) to plunge ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllMoving(iMarker) != YES) continue;

    markerTag = config->GetMarkerAllTagBound(iMarker);

    for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
      movingTag = config->GetMarkerMovingTagBound(jMarker);

      if ((markerTag != movingTag) || (config->GetKindSurfaceMovement(jMarker) != DEFORMING)) {
        continue;
      }

      /*--- Plunging frequency and amplitude from config. ---*/

      for (iDim = 0; iDim < 3; iDim++) {
        ampl[iDim] = config->GetMarkerPlungingAmpl(jMarker, iDim) / lref;
        omega[iDim] = config->GetMarkerPlungingOmega(jMarker, iDim) / config->GetOmegaRef();
        center[iDim] = config->GetMarkerMotionOrigin(jMarker, iDim);
      }

      /*--- Print some information to the console. Be verbose at the first
       iteration only (mostly for debugging purposes). ---*/
      // Note that the MASTER_NODE might not contain all the markers being moved.

      if (rank == MASTER_NODE) {
        cout << " Storing plunging displacement for marker: ";
        cout << markerTag << "." << endl;
        if (iter == 0) {
          cout << " Plunging frequency: (" << omega[0] << ", " << omega[1];
          cout << ", " << omega[2] << ") rad/s." << endl;
          cout << " Plunging amplitude: (" << ampl[0] / deg2rad;
          cout << ", " << ampl[1] / deg2rad << ", " << ampl[2] / deg2rad;
          cout << ") degrees." << endl;
        }
      }

      /*--- Compute delta change in the position in the x, y, & z directions. ---*/

      varCoord[0] = -ampl[0] * (sin(omega[0] * timeNew) - sin(omega[0] * timeOld));
      varCoord[1] = -ampl[1] * (sin(omega[1] * timeNew) - sin(omega[1] * timeOld));
      varCoord[2] = -ampl[2] * (sin(omega[2] * timeNew) - sin(omega[2] * timeOld));

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Set node displacement for volume deformation ---*/

        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Avoid moving points twice. ---*/
        auto vertexIndex = iPoint;
        vertexMap.GetVertexIndex(vertexIndex);
        if (iPointMoved[vertexIndex]) continue;
        iPointMoved[vertexIndex] = true;

        for (iDim = 0; iDim < nDim; iDim++) varCoordAbs[iDim] = nodes->GetBoundDisp(iPoint, iDim) + varCoord[iDim];

        nodes->SetBoundDisp(iPoint, varCoordAbs);
      }
    }
  }

  /*--- When updating the origins it is assumed that all markers have the
   same plunging movement, because we use the last varCoord set ---*/

  /*--- Set the mesh motion center to the new location after
   incrementing the position with the translation. This new
   location will be used for subsequent mesh motion for the given marker.---*/

  for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
    /*-- Check if we want to update the motion origin for the given marker ---*/

    if (config->GetMoveMotionOrigin(jMarker) == YES) {
      for (iDim = 0; iDim < 3; iDim++) center[iDim] += varCoord[iDim];

      config->SetMarkerMotionOrigin(center, jMarker);
    }
  }

  /*--- Set the moment computation center to the new location after
   incrementing the position with the plunging. ---*/

  for (jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    center[0] = config->GetRefOriginMomentX(jMarker) + varCoord[0];
    center[1] = config->GetRefOriginMomentY(jMarker) + varCoord[1];
    center[2] = config->GetRefOriginMomentZ(jMarker) + varCoord[2];
    config->SetRefOriginMomentX(jMarker, center[0]);
    config->SetRefOriginMomentY(jMarker, center[1]);
    config->SetRefOriginMomentZ(jMarker, center[2]);
  }
}

void CMeshSolver::SurfaceTranslating(CGeometry* geometry, CConfig* config, unsigned long iter) {
  SU2_ZONE_SCOPED

  su2double deltaT, timeNew, timeOld;
  su2double center[3] = {0.0}, varCoord[3] = {0.0};
  su2double varCoordAbs[3] = {0.0};
  su2double xDot[3] = {0.0};
  unsigned short iMarker, jMarker;
  unsigned long iPoint, iVertex;
  string markerTag, movingTag;
  unsigned short iDim;

  /*--- Keep track of points that have been moved to avoid double
   * deformation on points that appear on multiple markers. ---*/

  const auto& vertexMap = static_cast<const CMeshBoundVariable*>(nodes)->GetVertexMap();
  std::vector<uint8_t> iPointMoved(vertexMap.GetnVertex(), false);

  /*--- Retrieve values from the config file ---*/

  deltaT = config->GetDeltaUnstTimeND();

  /*--- Compute delta time based on physical time step ---*/

  timeNew = iter * deltaT;
  if (iter == 0)
    timeOld = timeNew;
  else
    timeOld = (iter - 1) * deltaT;

  /*--- Store displacement of each node on the translating surface ---*/
  /*--- Loop over markers and find the particular marker(s) (surface) to translate ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllMoving(iMarker) != YES) continue;

    markerTag = config->GetMarkerAllTagBound(iMarker);

    for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
      movingTag = config->GetMarkerMovingTagBound(jMarker);

      if ((markerTag != movingTag) || (config->GetKindSurfaceMovement(jMarker) != DEFORMING)) {
        continue;
      }

      for (iDim = 0; iDim < 3; iDim++) {
        xDot[iDim] = config->GetMarkerTranslationRate(jMarker, iDim) / config->GetVelocityRef();
        center[iDim] = config->GetMarkerMotionOrigin(jMarker, iDim);
      }

      /*--- Print some information to the console. Be verbose at the first
       iteration only (mostly for debugging purposes). ---*/
      // Note that the MASTER_NODE might not contain all the markers being moved.

      if (rank == MASTER_NODE) {
        cout << " Storing translating displacement for marker: ";
        cout << markerTag << "." << endl;
        if (iter == 0) {
          cout << " Translational velocity: (" << xDot[0] * config->GetVelocityRef() << ", "
               << xDot[1] * config->GetVelocityRef();
          cout << ", " << xDot[2] * config->GetVelocityRef();
          if (config->GetSystemMeasurements() == SI)
            cout << ") m/s." << endl;
          else
            cout << ") ft/s." << endl;
        }
      }

      /*--- Compute delta change in the position in the x, y, & z directions. ---*/

      varCoord[0] = xDot[0] * (timeNew - timeOld);
      varCoord[1] = xDot[1] * (timeNew - timeOld);
      varCoord[2] = xDot[2] * (timeNew - timeOld);

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Set node displacement for volume deformation ---*/

        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Avoid moving points twice. ---*/
        auto vertexIndex = iPoint;
        vertexMap.GetVertexIndex(vertexIndex);
        if (iPointMoved[vertexIndex]) continue;
        iPointMoved[vertexIndex] = true;

        for (iDim = 0; iDim < nDim; iDim++) varCoordAbs[iDim] = nodes->GetBoundDisp(iPoint, iDim) + varCoord[iDim];

        nodes->SetBoundDisp(iPoint, varCoordAbs);
      }
    }
  }

  /*--- When updating the origins it is assumed that all markers have the
        same translational velocity, because we use the last varCoord set ---*/

  /*--- Set the mesh motion center to the new location after
   incrementing the position with the translation. This new
   location will be used for subsequent mesh motion for the given marker.---*/

  for (jMarker = 0; jMarker < config->GetnMarkerMoving(); jMarker++) {
    /*-- Check if we want to update the motion origin for the given marker ---*/

    if (config->GetMoveMotionOrigin(jMarker) == YES) {
      for (iDim = 0; iDim < 3; iDim++) center[iDim] += varCoord[iDim];

      config->SetMarkerMotionOrigin(center, jMarker);
    }
  }

  /*--- Set the moment computation center to the new location after
   incrementing the position with the translation. ---*/

  for (jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    center[0] = config->GetRefOriginMomentX(jMarker) + varCoord[0];
    center[1] = config->GetRefOriginMomentY(jMarker) + varCoord[1];
    center[2] = config->GetRefOriginMomentZ(jMarker) + varCoord[2];
    config->SetRefOriginMomentX(jMarker, center[0]);
    config->SetRefOriginMomentY(jMarker, center[1]);
    config->SetRefOriginMomentZ(jMarker, center[2]);
  }
}
