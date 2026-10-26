/*!
 * \file CLinearElasticity.cpp
 * \brief Subroutines for moving mesh volume elements using the linear elasticity analogy
 * \author F. Palacios, T. Economon, S. Padron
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

#include "../../include/grid_movement/CLinearElasticity.hpp"
#include "../../include/adt/CADTPointsOnlyClass.hpp"

CLinearElasticity::CLinearElasticity(CGeometry* geometry, CConfig* config)
    : CVolumetricMovement(geometry), system(LinearSolverMode::MESH_DEFORM) {
  /*--- Initialize the number of spatial dimensions, length of the state
   vector (same as spatial dimensions for grid deformation), and grid nodes. ---*/

  nVar = geometry->GetnDim();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  nIterMesh = 0;

  /*--- Initialize matrix, solution, and r.h.s. structures for the linear solver. ---*/
  if (config->GetVolumetricMovement() || config->GetSmoothGradient()) {
    linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
    linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
    stiffMatrix.Initialize(nPoint, nPointDomain, nVar, nVar, false, geometry, config);
  }
}

CLinearElasticity::~CLinearElasticity(void) = default;

void CLinearElasticity::SetVolumeDeformation(CGeometry* geometry, CConfig* config, bool updateGeo, bool derivative,
                                             bool forwardProjectionDerivative) {
  unsigned long totIter = 0;
  su2double minVolume, maxVolume;

  /*--- Retrieve number or iterations, tol, output, etc. from config ---*/

  auto screenOutput = config->GetDeformOutput();
  auto nonlinearIter = config->GetGridDefNonlinearIter();

  /*--- Disable the screen output if we're running SU2_CFD ---*/

  if (config->GetKindSU2() == Su2Component::SU2_CFD && !derivative) screenOutput = false;
  if (config->GetSmoothGradient()) screenOutput = true;

  /*--- Set the number of nonlinear iterations to 1 if derivative computation is enabled ---*/

  if (derivative) nonlinearIter = 1;

  /*--- Loop over the total number of grid deformation iterations. The surface
deformation can be divided into increments to help with stability. In
particular, the linear elasticity equations hold only for small deformations. ---*/

  for (auto iNonlinearIter = 0ul; iNonlinearIter < nonlinearIter; iNonlinearIter++) {
    /*--- Initialize vector and sparse matrix ---*/
    linSysSol.SetValZero();
    linSysRes.SetValZero();
    stiffMatrix.SetValZero();

    /*--- Compute the stiffness matrix entries for all nodes/elements in the
    mesh. FEA uses a finite element method discretization of the linear
    elasticity equations (transfers element stiffnesses to point-to-point). ---*/

    minVolume = SetFEAMethodContributionsElem(geometry, config);

    /*--- Set the boundary and volume displacements (as prescribed by the
    design variable perturbations controlling the surface shape)
    as a Dirichlet BC. ---*/

    SetBoundaryDisplacements(geometry, config);

    /*--- Fix the location of any points in the domain, if requested. ---*/

    SetDomainDisplacements(geometry, config);

    /*--- Set the boundary derivatives (overrides the actual displacements) ---*/

    if (derivative) {
      SetBoundaryDerivatives(geometry, config, forwardProjectionDerivative);
    }

    /*--- Communicate any prescribed boundary displacements via MPI,
    so that all nodes have the same solution and r.h.s. entries
    across all partitions. ---*/

    CSysMatrixComms::Initiate(linSysSol, geometry, config);
    CSysMatrixComms::Complete(linSysSol, geometry, config);

    CSysMatrixComms::Initiate(linSysRes, geometry, config);
    CSysMatrixComms::Complete(linSysRes, geometry, config);

    /*--- Definition of the preconditioner matrix vector multiplication, and linear solver ---*/

    /*--- To keep legacy behavior ---*/
    system.SetToleranceType(LinearToleranceType::RELATIVE);

    /*--- If we want no derivatives or the direct derivatives, we solve the system using the
     * normal matrix vector product and preconditioner. For the mesh sensitivities using
     * the discrete adjoint method we solve the system using the transposed matrix. ---*/
    if (!derivative || ((config->GetKindSU2() == Su2Component::SU2_CFD) && derivative) ||
        (config->GetSmoothGradient() && forwardProjectionDerivative)) {
      totIter = system.Solve(stiffMatrix, linSysRes, linSysSol, geometry, config);
    } else if (derivative && (config->GetKindSU2() == Su2Component::SU2_DOT)) {
      totIter = system.SolveB(stiffMatrix, linSysRes, linSysSol, geometry, config);
    }
    su2double residual = system.GetResidual();

    /*--- Update the grid coordinates and cell volumes using the solution
    of the linear system (usol contains the x, y, z displacements). ---*/

    if (!derivative) {
      UpdateGridCoord(geometry, config);
    } else {
      UpdateGridCoordDerivatives(geometry, config, forwardProjectionDerivative);
    }
    if (updateGeo) {
      UpdateDualGrid(geometry, config);
    }

    if (!derivative) {
      /*--- Check for failed deformation (negative volumes). ---*/

      ComputeDeformingElementVolume(geometry, minVolume, maxVolume, screenOutput);

      /*--- Calculate amount of nonconvex elements ---*/

      ComputenNonconvexElements(geometry, screenOutput);
    }

    /*--- Set number of iterations in the mesh update. ---*/

    nIterMesh = totIter;

    if (rank == MASTER_NODE && screenOutput) {
      cout << "Non-linear iter.: " << iNonlinearIter + 1 << "/" << nonlinearIter << ". Linear iter.: " << totIter
           << ". ";
      if (nDim == 2)
        cout << "Min. area: " << minVolume << ". Error: " << residual << "." << endl;
      else
        cout << "Min. volume: " << minVolume << ". Error: " << residual << "." << endl;
    }
  }
}

void CLinearElasticity::UpdateGridCoord(CGeometry* geometry, CConfig* config) {
  /*--- Update the grid coordinates using the solution of the linear system
   after grid deformation (LinSysSol contains the x, y, z displacements). ---*/

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      su2double newCoord = geometry->nodes->GetCoord(iPoint, iDim) + linSysSol(iPoint, iDim);
      if (fabs(newCoord) < EPS * EPS) newCoord = 0.0;
      geometry->nodes->SetCoord(iPoint, iDim, newCoord);
    }

  /*--- LinSysSol contains the non-transformed displacements in the periodic halo cells.
   * Hence we still need a communication of the transformed coordinates, otherwise periodicity
   * is not maintained. ---*/

  geometry->InitiateComms(geometry, config, MpiQuantities::COORDINATES);
  geometry->CompleteComms(geometry, config, MpiQuantities::COORDINATES);
}

void CLinearElasticity::UpdateGridCoordDerivatives(CGeometry* geometry, CConfig* config,
                                                   bool forwardProjectionDerivative) {
  unsigned short iDim, iMarker;
  unsigned long iPoint, iVertex;

  Su2Component kindSU2 = config->GetKindSU2();

  /*--- Update derivatives of the grid coordinates using the solution of the linear system
     after grid deformation (LinSysSol contains the derivatives of the x, y, z displacements). ---*/
  if ((config->GetDirectDiff() == D_DESIGN) && (kindSU2 == Su2Component::SU2_CFD)) {
    for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
      su2double newCoord[3] = {};
      for (iDim = 0; iDim < nDim; iDim++) {
        newCoord[iDim] = geometry->nodes->GetCoord(iPoint, iDim);
        SU2_TYPE::SetDerivative(newCoord[iDim], SU2_TYPE::GetValue(linSysSol(iPoint, iDim)));
      }
      geometry->nodes->SetCoord(iPoint, newCoord);
    }
  } else if ((kindSU2 == Su2Component::SU2_DOT) && !forwardProjectionDerivative) {
    // need to reset here, since we read out the whole vector, but are only interested in boundary derivatives.
    if (config->GetSmoothGradient()) {
      for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
        for (iDim = 0; iDim < nDim; iDim++) {
          geometry->SetSensitivity(iPoint, iDim, 0.0);
        }
      }
    }
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetSolidWall(iMarker) || (config->GetMarkerAllDV(iMarker) == YES)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (geometry->nodes->GetDomain(iPoint)) {
            for (iDim = 0; iDim < nDim; iDim++) {
              geometry->SetSensitivity(iPoint, iDim, linSysSol(iPoint, iDim));
            }
          }
        }
      }
    }
  } else if (config->GetSmoothGradient() && forwardProjectionDerivative) {
    for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        geometry->SetSensitivity(iPoint, iDim, linSysSol(iPoint, iDim));
      }
    }
  }
}

void CLinearElasticity::ComputeSolidWallDistance(CGeometry* geometry, CConfig* config, su2double& minDistance,
                                                 su2double& maxDistance) const {
  unsigned long nVertexSolidWall, ii, jj, iVertex, iPoint, pointID;
  unsigned short iMarker, iDim;
  su2double dist, maxDistanceLocal, minDistanceLocal;
  int rankID;

  /*--- Initialize min and max distance ---*/

  maxDistance = -1E22;
  minDistance = 1E22;

  /*--- Compute the total number of nodes on no-slip boundaries ---*/

  nVertexSolidWall = 0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); ++iMarker) {
    if (config->GetSolidWall(iMarker)) nVertexSolidWall += geometry->GetnVertex(iMarker);
  }

  /*--- Allocate the vectors to hold boundary node coordinates
   and its local ID. ---*/

  vector<su2double> coordBound(nDim * nVertexSolidWall);
  vector<unsigned long> pointIDs(nVertexSolidWall);

  /*--- Retrieve and store the coordinates of the no-slip boundary nodes
   and their local point IDs. ---*/

  ii = 0;
  jj = 0;
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); ++iMarker) {
    if (config->GetSolidWall(iMarker)) {
      for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); ++iVertex) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        pointIDs[jj++] = iPoint;
        for (iDim = 0; iDim < nDim; ++iDim) coordBound[ii++] = geometry->nodes->GetCoord(iPoint, iDim);
      }
    }
  }

  /*--- Build the ADT of the boundary nodes. ---*/

  CADTPointsOnlyClass wallADT(nDim, nVertexSolidWall, coordBound.data(), pointIDs.data(), true);

  /*--- Loop over all interior mesh nodes and compute the distances to each
   of the no-slip boundary nodes. Store the minimum distance to the wall
   for each interior mesh node. ---*/

  if (wallADT.IsEmpty()) {
    /*--- No solid wall boundary nodes in the entire mesh.
     Set the wall distance to zero for all nodes. ---*/

    for (iPoint = 0; iPoint < geometry->GetnPoint(); ++iPoint) geometry->nodes->SetWallDistance(iPoint, 0.0);
  } else {
    /*--- Solid wall boundary nodes are present. Compute the wall
     distance for all nodes. ---*/

    for (iPoint = 0; iPoint < geometry->GetnPoint(); ++iPoint) {
      wallADT.DetermineNearestNode(geometry->nodes->GetCoord(iPoint), dist, pointID, rankID);
      geometry->nodes->SetWallDistance(iPoint, dist);

      maxDistance = max(maxDistance, dist);

      /*--- To discard points on the surface we use > EPS ---*/

      if (sqrt(dist) > EPS) minDistance = min(minDistance, dist);
    }

    maxDistanceLocal = maxDistance;
    maxDistance = 0.0;
    minDistanceLocal = minDistance;
    minDistance = 0.0;

#ifdef HAVE_MPI
    SU2_MPI::Allreduce(&maxDistanceLocal, &maxDistance, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&minDistanceLocal, &minDistance, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
#else
    maxDistance = maxDistanceLocal;
    minDistance = minDistanceLocal;
#endif
  }
}

su2double CLinearElasticity::SetFEAMethodContributionsElem(CGeometry* geometry, CConfig* config) {
  unsigned short iVar, iDim, nNodes = 0, iNodes, stiffMatrixNElem = 0;
  unsigned long iElem, pointCorners[8];
  su2double **stiffMatrixElem = nullptr, coordCorners[8][3];
  su2double minVolume = 0.0, maxVolume = 0.0, minDistance = 0.0, maxDistance = 0.0, elemVolume = 0.0,
            elemDistance = 0.0;

  bool screenOutput = config->GetDeformOutput();

  /*--- Allocate maximum size (quadrilateral and hexahedron) ---*/

  if (nDim == 2)
    stiffMatrixNElem = 8;
  else
    stiffMatrixNElem = 24;

  stiffMatrixElem = new su2double*[stiffMatrixNElem];
  for (iVar = 0; iVar < stiffMatrixNElem; iVar++) stiffMatrixElem[iVar] = new su2double[stiffMatrixNElem];

  /*--- Compute min volume in the entire mesh. ---*/

  ComputeDeformingElementVolume(geometry, minVolume, maxVolume, screenOutput);
  if (rank == MASTER_NODE && screenOutput)
    cout << "Min. volume: " << minVolume << ", max. volume: " << maxVolume << "." << endl;

  /*--- Compute the distance to the nearest surface if needed
   as part of the stiffness calculation.. ---*/

  if ((config->GetDeformStiffnessType() == SOLID_WALL_DISTANCE) || (config->GetDeformLimit() < 1E6)) {
    ComputeSolidWallDistance(geometry, config, minDistance, maxDistance);
    if (rank == MASTER_NODE && screenOutput)
      cout << "Min. distance: " << minDistance << ", max. distance: " << maxDistance << "." << endl;
  }

  /*--- Compute contributions from each element by forming the stiffness matrix (FEA) ---*/

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    if (geometry->elem[iElem]->GetVTKType() == TRIANGLE) nNodes = 3;
    if (geometry->elem[iElem]->GetVTKType() == QUADRILATERAL) nNodes = 4;
    if (geometry->elem[iElem]->GetVTKType() == TETRAHEDRON) nNodes = 4;
    if (geometry->elem[iElem]->GetVTKType() == PYRAMID) nNodes = 5;
    if (geometry->elem[iElem]->GetVTKType() == PRISM) nNodes = 6;
    if (geometry->elem[iElem]->GetVTKType() == HEXAHEDRON) nNodes = 8;

    for (iNodes = 0; iNodes < nNodes; iNodes++) {
      pointCorners[iNodes] = geometry->elem[iElem]->GetNode(iNodes);
      for (iDim = 0; iDim < nDim; iDim++) {
        coordCorners[iNodes][iDim] = geometry->nodes->GetCoord(pointCorners[iNodes], iDim);
      }
    }

    /*--- Extract Element volume and distance to compute the stiffness ---*/

    elemVolume = geometry->elem[iElem]->GetVolume();

    if ((config->GetDeformStiffnessType() == SOLID_WALL_DISTANCE)) {
      elemDistance = 0.0;
      for (iNodes = 0; iNodes < nNodes; iNodes++)
        elemDistance += geometry->nodes->GetWallDistance(pointCorners[iNodes]);
      elemDistance = elemDistance / (su2double)nNodes;
    }

    if (nDim == 2)
      SetFEAStiffMatrix2D(geometry, config, stiffMatrixElem, pointCorners, coordCorners, nNodes, elemVolume,
                          elemDistance);
    if (nDim == 3)
      SetFEAStiffMatrix3D(geometry, config, stiffMatrixElem, pointCorners, coordCorners, nNodes, elemVolume,
                          elemDistance);

    AddFEAStiffMatrix(geometry, stiffMatrixElem, pointCorners, nNodes);
  }

  /*--- Deallocate memory and exit ---*/

  for (iVar = 0; iVar < stiffMatrixNElem; iVar++) delete[] stiffMatrixElem[iVar];
  delete[] stiffMatrixElem;

  return minVolume;
}

void CLinearElasticity::SetFEAStiffMatrix2D(CGeometry* geometry, CConfig* config, su2double** stiffMatrixElem,
                                            unsigned long pointCorners[8], su2double coordCorners[8][3],
                                            unsigned short nNodes, su2double elemVolume, su2double elemDistance) {
  su2double bMatrix[3][8], dMatrix[3][3], auxMatrix[8][3];
  su2double xi = 0.0, eta = 0.0, det = 0.0, e = 1 / EPS, lambda = 0.0, mu = 0.0, nu = 0.0;
  unsigned short iNode, iVar, jVar, kVar, iGauss, nGauss = 0;
  su2double dShapeFunction[8][4] = {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
                                    {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
                                    {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
  su2double location[4][3], weight[4];
  unsigned short nVar = geometry->GetnDim();

  for (iVar = 0; iVar < static_cast<unsigned short>(nNodes * nVar); iVar++) {
    for (jVar = 0; jVar < static_cast<unsigned short>(nNodes * nVar); jVar++) {
      stiffMatrixElem[iVar][jVar] = 0.0;
    }
  }

  /*--- Integration formulae from "Shape functions and points of
   integration of the Résumé" by Josselin DELMAS (2013) ---*/

  /*--- Triangle. Nodes of numerical integration at 1 point (order 1). ---*/

  if (nNodes == 3) {
    nGauss = 1;
    location[0][0] = 0.333333333333333;
    location[0][1] = 0.333333333333333;
    weight[0] = 0.5;
  }

  /*--- Quadrilateral. Nodes of numerical integration at 4 points (order 2). ---*/

  if (nNodes == 4) {
    nGauss = 4;
    location[0][0] = -0.577350269189626;
    location[0][1] = -0.577350269189626;
    weight[0] = 1.0;
    location[1][0] = 0.577350269189626;
    location[1][1] = -0.577350269189626;
    weight[1] = 1.0;
    location[2][0] = 0.577350269189626;
    location[2][1] = 0.577350269189626;
    weight[2] = 1.0;
    location[3][0] = -0.577350269189626;
    location[3][1] = 0.577350269189626;
    weight[3] = 1.0;
  }

  for (iGauss = 0; iGauss < nGauss; iGauss++) {
    xi = location[iGauss][0];
    eta = location[iGauss][1];

    if (nNodes == 3) det = ShapeFuncTriangle(xi, eta, coordCorners, dShapeFunction);
    if (nNodes == 4) det = ShapeFuncQuadrilateral(xi, eta, coordCorners, dShapeFunction);

    /*--- Compute the B Matrix ---*/

    for (iVar = 0; iVar < 3; iVar++)
      for (jVar = 0; jVar < static_cast<unsigned short>(nNodes * nVar); jVar++) bMatrix[iVar][jVar] = 0.0;

    for (iNode = 0; iNode < nNodes; iNode++) {
      bMatrix[0][0 + iNode * nVar] = dShapeFunction[iNode][0];
      bMatrix[1][1 + iNode * nVar] = dShapeFunction[iNode][1];

      bMatrix[2][0 + iNode * nVar] = dShapeFunction[iNode][1];
      bMatrix[2][1 + iNode * nVar] = dShapeFunction[iNode][0];
    }

    /*--- Impose a type of stiffness for each element ---*/

    switch (config->GetDeformStiffnessType()) {
      case INVERSE_VOLUME:
        e = 1.0 / elemVolume;
        break;
      case SOLID_WALL_DISTANCE:
        e = 1.0 / elemDistance;
        break;
      case CONSTANT_STIFFNESS:
        e = 1.0 / EPS;
        break;
    }

    nu = config->GetDeformCoeff();
    mu = e / (2.0 * (1.0 + nu));
    lambda = nu * e / ((1.0 + nu) * (1.0 - 2.0 * nu));

    /*--- Compute the D Matrix (for plane strain and 3-D)---*/

    dMatrix[0][0] = lambda + 2.0 * mu;
    dMatrix[0][1] = lambda;
    dMatrix[0][2] = 0.0;
    dMatrix[1][0] = lambda;
    dMatrix[1][1] = lambda + 2.0 * mu;
    dMatrix[1][2] = 0.0;
    dMatrix[2][0] = 0.0;
    dMatrix[2][1] = 0.0;
    dMatrix[2][2] = mu;

    /*--- Compute the BT.D Matrix ---*/

    for (iVar = 0; iVar < static_cast<unsigned short>(nNodes * nVar); iVar++) {
      for (jVar = 0; jVar < 3; jVar++) {
        auxMatrix[iVar][jVar] = 0.0;
        for (kVar = 0; kVar < 3; kVar++) auxMatrix[iVar][jVar] += bMatrix[kVar][iVar] * dMatrix[kVar][jVar];
      }
    }

    /*--- Compute the BT.D.B Matrix (stiffness matrix), and add to the original
     matrix using Gauss integration ---*/

    for (iVar = 0; iVar < static_cast<unsigned short>(nNodes * nVar); iVar++) {
      for (jVar = 0; jVar < static_cast<unsigned short>(nNodes * nVar); jVar++) {
        for (kVar = 0; kVar < 3; kVar++) {
          stiffMatrixElem[iVar][jVar] += weight[iGauss] * auxMatrix[iVar][kVar] * bMatrix[kVar][jVar] * fabs(det);
        }
      }
    }
  }
}

void CLinearElasticity::SetFEAStiffMatrix3D(CGeometry* geometry, CConfig* config, su2double** stiffMatrixElem,
                                            unsigned long pointCorners[8], su2double coordCorners[8][3],
                                            unsigned short nNodes, su2double elemVolume, su2double elemDistance) {
  su2double bMatrix[6][24],
      dMatrix[6][6] = {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                       {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}},
      auxMatrix[24][6];
  su2double xi = 0.0, eta = 0.0, zeta = 0.0, det = 0.0, mu = 0.0, e = 0.0, lambda = 0.0, nu = 0.0;
  unsigned short iNode, iVar, jVar, kVar, iGauss, nGauss = 0;
  su2double dShapeFunction[8][4] = {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
                                    {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
                                    {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
  su2double location[8][3], weight[8];
  unsigned short nVar = geometry->GetnDim();

  for (iVar = 0; iVar < static_cast<unsigned short>(nNodes * nVar); iVar++) {
    for (jVar = 0; jVar < static_cast<unsigned short>(nNodes * nVar); jVar++) {
      stiffMatrixElem[iVar][jVar] = 0.0;
    }
  }

  /*--- Integration formulae from "Shape functions and points of
   integration of the Résumé" by Josselin Delmas (2013) ---*/

  /*--- Tetrahedrons. Nodes of numerical integration at 1 point (order 1). ---*/

  if (nNodes == 4) {
    nGauss = 1;
    location[0][0] = 0.25;
    location[0][1] = 0.25;
    location[0][2] = 0.25;
    weight[0] = 0.166666666666666;
  }

  /*--- Pyramids. Nodes numerical integration at 5 points. ---*/

  if (nNodes == 5) {
    nGauss = 5;
    location[0][0] = 0.5;
    location[0][1] = 0.0;
    location[0][2] = 0.1531754163448146;
    weight[0] = 0.133333333333333;
    location[1][0] = 0.0;
    location[1][1] = 0.5;
    location[1][2] = 0.1531754163448146;
    weight[1] = 0.133333333333333;
    location[2][0] = -0.5;
    location[2][1] = 0.0;
    location[2][2] = 0.1531754163448146;
    weight[2] = 0.133333333333333;
    location[3][0] = 0.0;
    location[3][1] = -0.5;
    location[3][2] = 0.1531754163448146;
    weight[3] = 0.133333333333333;
    location[4][0] = 0.0;
    location[4][1] = 0.0;
    location[4][2] = 0.6372983346207416;
    weight[4] = 0.133333333333333;
  }

  /*--- Prism. Nodes of numerical integration at 6 points (order 3 in xi, order 2 in eta and mu ). ---*/

  if (nNodes == 6) {
    nGauss = 6;
    location[0][0] = -0.577350269189626;
    location[0][1] = 0.166666666666667;
    location[0][2] = 0.166666666666667;
    weight[0] = 0.166666666666667;
    location[1][0] = -0.577350269189626;
    location[1][1] = 0.666666666666667;
    location[1][2] = 0.166666666666667;
    weight[1] = 0.166666666666667;
    location[2][0] = -0.577350269189626;
    location[2][1] = 0.166666666666667;
    location[2][2] = 0.666666666666667;
    weight[2] = 0.166666666666667;
    location[3][0] = 0.577350269189626;
    location[3][1] = 0.166666666666667;
    location[3][2] = 0.166666666666667;
    weight[3] = 0.166666666666667;
    location[4][0] = 0.577350269189626;
    location[4][1] = 0.666666666666667;
    location[4][2] = 0.166666666666667;
    weight[4] = 0.166666666666667;
    location[5][0] = 0.577350269189626;
    location[5][1] = 0.166666666666667;
    location[5][2] = 0.666666666666667;
    weight[5] = 0.166666666666667;
  }

  /*--- Hexahedrons. Nodes of numerical integration at 6 points (order 3). ---*/

  if (nNodes == 8) {
    nGauss = 8;
    location[0][0] = -0.577350269189626;
    location[0][1] = -0.577350269189626;
    location[0][2] = -0.577350269189626;
    weight[0] = 1.0;
    location[1][0] = -0.577350269189626;
    location[1][1] = -0.577350269189626;
    location[1][2] = 0.577350269189626;
    weight[1] = 1.0;
    location[2][0] = -0.577350269189626;
    location[2][1] = 0.577350269189626;
    location[2][2] = -0.577350269189626;
    weight[2] = 1.0;
    location[3][0] = -0.577350269189626;
    location[3][1] = 0.577350269189626;
    location[3][2] = 0.577350269189626;
    weight[3] = 1.0;
    location[4][0] = 0.577350269189626;
    location[4][1] = -0.577350269189626;
    location[4][2] = -0.577350269189626;
    weight[4] = 1.0;
    location[5][0] = 0.577350269189626;
    location[5][1] = -0.577350269189626;
    location[5][2] = 0.577350269189626;
    weight[5] = 1.0;
    location[6][0] = 0.577350269189626;
    location[6][1] = 0.577350269189626;
    location[6][2] = -0.577350269189626;
    weight[6] = 1.0;
    location[7][0] = 0.577350269189626;
    location[7][1] = 0.577350269189626;
    location[7][2] = 0.577350269189626;
    weight[7] = 1.0;
  }

  for (iGauss = 0; iGauss < nGauss; iGauss++) {
    xi = location[iGauss][0];
    eta = location[iGauss][1];
    zeta = location[iGauss][2];

    if (nNodes == 4) det = ShapeFuncTetra(xi, eta, zeta, coordCorners, dShapeFunction);
    if (nNodes == 5) det = ShapeFuncPyram(xi, eta, zeta, coordCorners, dShapeFunction);
    if (nNodes == 6) det = ShapeFuncPrism(xi, eta, zeta, coordCorners, dShapeFunction);
    if (nNodes == 8) det = ShapeFuncHexa(xi, eta, zeta, coordCorners, dShapeFunction);

    /*--- Compute the B Matrix ---*/

    for (iVar = 0; iVar < 6; iVar++)
      for (jVar = 0; jVar < static_cast<unsigned short>(nNodes * nVar); jVar++) bMatrix[iVar][jVar] = 0.0;

    for (iNode = 0; iNode < nNodes; iNode++) {
      bMatrix[0][0 + iNode * nVar] = dShapeFunction[iNode][0];
      bMatrix[1][1 + iNode * nVar] = dShapeFunction[iNode][1];
      bMatrix[2][2 + iNode * nVar] = dShapeFunction[iNode][2];

      bMatrix[3][0 + iNode * nVar] = dShapeFunction[iNode][1];
      bMatrix[3][1 + iNode * nVar] = dShapeFunction[iNode][0];

      bMatrix[4][1 + iNode * nVar] = dShapeFunction[iNode][2];
      bMatrix[4][2 + iNode * nVar] = dShapeFunction[iNode][1];

      bMatrix[5][0 + iNode * nVar] = dShapeFunction[iNode][2];
      bMatrix[5][2 + iNode * nVar] = dShapeFunction[iNode][0];
    }

    /*--- Impose a type of stiffness for each element ---*/

    switch (config->GetDeformStiffnessType()) {
      case INVERSE_VOLUME:
        e = 1.0 / elemVolume;
        break;
      case SOLID_WALL_DISTANCE:
        e = 1.0 / elemDistance;
        break;
      case CONSTANT_STIFFNESS:
        e = 1.0 / EPS;
        break;
    }

    nu = config->GetDeformCoeff();
    mu = e / (2.0 * (1.0 + nu));
    lambda = nu * e / ((1.0 + nu) * (1.0 - 2.0 * nu));

    /*--- Compute the D Matrix (for plane strain and 3-D)---*/

    dMatrix[0][0] = lambda + 2.0 * mu;
    dMatrix[0][1] = lambda;
    dMatrix[0][2] = lambda;
    dMatrix[1][0] = lambda;
    dMatrix[1][1] = lambda + 2.0 * mu;
    dMatrix[1][2] = lambda;
    dMatrix[2][0] = lambda;
    dMatrix[2][1] = lambda;
    dMatrix[2][2] = lambda + 2.0 * mu;
    dMatrix[3][3] = mu;
    dMatrix[4][4] = mu;
    dMatrix[5][5] = mu;

    /*--- Compute the BT.D Matrix ---*/

    for (iVar = 0; iVar < static_cast<unsigned short>(nNodes * nVar); iVar++) {
      for (jVar = 0; jVar < 6; jVar++) {
        auxMatrix[iVar][jVar] = 0.0;
        for (kVar = 0; kVar < 6; kVar++) auxMatrix[iVar][jVar] += bMatrix[kVar][iVar] * dMatrix[kVar][jVar];
      }
    }

    /*--- Compute the BT.D.B Matrix (stiffness matrix), and add to the original
     matrix using Gauss integration ---*/

    for (iVar = 0; iVar < static_cast<unsigned short>(nNodes * nVar); iVar++) {
      for (jVar = 0; jVar < static_cast<unsigned short>(nNodes * nVar); jVar++) {
        for (kVar = 0; kVar < 6; kVar++) {
          stiffMatrixElem[iVar][jVar] += weight[iGauss] * auxMatrix[iVar][kVar] * bMatrix[kVar][jVar] * fabs(det);
        }
      }
    }
  }
}

void CLinearElasticity::AddFEAStiffMatrix(CGeometry* geometry, su2double** stiffMatrixElem,
                                          unsigned long pointCorners[8], unsigned short nNodes) {
  unsigned short iVar, jVar, iDim, jDim;

  unsigned short nVar = geometry->GetnDim();

  su2double** stiffMatrixNode;
  stiffMatrixNode = new su2double*[nVar];
  for (iVar = 0; iVar < nVar; iVar++) stiffMatrixNode[iVar] = new su2double[nVar];

  for (iVar = 0; iVar < nVar; iVar++)
    for (jVar = 0; jVar < nVar; jVar++) stiffMatrixNode[iVar][jVar] = 0.0;

  /*--- Transform the stiffness matrix for the hexahedral element into the
   contributions for the individual nodes relative to each other. ---*/

  for (iVar = 0; iVar < nNodes; iVar++) {
    for (jVar = 0; jVar < nNodes; jVar++) {
      for (iDim = 0; iDim < nVar; iDim++) {
        for (jDim = 0; jDim < nVar; jDim++) {
          stiffMatrixNode[iDim][jDim] = stiffMatrixElem[(iVar * nVar) + iDim][(jVar * nVar) + jDim];
        }
      }

      stiffMatrix.AddBlock(pointCorners[iVar], pointCorners[jVar], stiffMatrixNode);
    }
  }

  /*--- Deallocate memory and exit ---*/

  for (iVar = 0; iVar < nVar; iVar++) delete[] stiffMatrixNode[iVar];
  delete[] stiffMatrixNode;
}

su2double CLinearElasticity::ShapeFuncTriangle(su2double xi, su2double eta, su2double coordCorners[8][3],
                                               su2double dShapeFunction[8][4]) {
  int i, j, k;
  su2double c0, c1, xsj;
  su2double xs[3][3], ad[3][3];

  /*--- Shape functions ---*/

  dShapeFunction[0][3] = xi;
  dShapeFunction[1][3] = eta;
  dShapeFunction[2][3] = 1 - xi - eta;

  /*--- dN/d xi, dN/d eta ---*/

  dShapeFunction[0][0] = 1.0;
  dShapeFunction[0][1] = 0.0;
  dShapeFunction[1][0] = 0.0;
  dShapeFunction[1][1] = 1.0;
  dShapeFunction[2][0] = -1.0;
  dShapeFunction[2][1] = -1.0;

  /*--- Jacobian transformation ---*/

  for (i = 0; i < 2; i++) {
    for (j = 0; j < 2; j++) {
      xs[i][j] = 0.0;
      for (k = 0; k < 3; k++) {
        xs[i][j] = xs[i][j] + coordCorners[k][j] * dShapeFunction[k][i];
      }
    }
  }

  /*--- Adjoint to Jacobian ---*/

  ad[0][0] = xs[1][1];
  ad[0][1] = -xs[0][1];
  ad[1][0] = -xs[1][0];
  ad[1][1] = xs[0][0];

  /*--- Determinant of Jacobian ---*/

  xsj = ad[0][0] * ad[1][1] - ad[0][1] * ad[1][0];

  /*--- Jacobian inverse ---*/

  for (i = 0; i < 2; i++) {
    for (j = 0; j < 2; j++) {
      xs[i][j] = ad[i][j] / xsj;
    }
  }

  /*--- Derivatives with repect to global coordinates ---*/

  for (k = 0; k < 3; k++) {
    c0 = xs[0][0] * dShapeFunction[k][0] + xs[0][1] * dShapeFunction[k][1];  // dN/dx
    c1 = xs[1][0] * dShapeFunction[k][0] + xs[1][1] * dShapeFunction[k][1];  // dN/dy
    dShapeFunction[k][0] = c0;                                               // store dN/dx instead of dN/d xi
    dShapeFunction[k][1] = c1;                                               // store dN/dy instead of dN/d eta
  }

  return xsj;
}

su2double CLinearElasticity::ShapeFuncQuadrilateral(su2double xi, su2double eta, su2double coordCorners[8][3],
                                                    su2double dShapeFunction[8][4]) {
  int i, j, k;
  su2double c0, c1, xsj;
  su2double xs[3][3], ad[3][3];

  /*--- Shape functions ---*/

  dShapeFunction[0][3] = 0.25 * (1.0 - xi) * (1.0 - eta);
  dShapeFunction[1][3] = 0.25 * (1.0 + xi) * (1.0 - eta);
  dShapeFunction[2][3] = 0.25 * (1.0 + xi) * (1.0 + eta);
  dShapeFunction[3][3] = 0.25 * (1.0 - xi) * (1.0 + eta);

  /*--- dN/d xi, dN/d eta ---*/

  dShapeFunction[0][0] = -0.25 * (1.0 - eta);
  dShapeFunction[0][1] = -0.25 * (1.0 - xi);
  dShapeFunction[1][0] = 0.25 * (1.0 - eta);
  dShapeFunction[1][1] = -0.25 * (1.0 + xi);
  dShapeFunction[2][0] = 0.25 * (1.0 + eta);
  dShapeFunction[2][1] = 0.25 * (1.0 + xi);
  dShapeFunction[3][0] = -0.25 * (1.0 + eta);
  dShapeFunction[3][1] = 0.25 * (1.0 - xi);

  /*--- Jacobian transformation ---*/

  for (i = 0; i < 2; i++) {
    for (j = 0; j < 2; j++) {
      xs[i][j] = 0.0;
      for (k = 0; k < 4; k++) {
        xs[i][j] = xs[i][j] + coordCorners[k][j] * dShapeFunction[k][i];
      }
    }
  }

  /*--- Adjoint to Jacobian ---*/

  ad[0][0] = xs[1][1];
  ad[0][1] = -xs[0][1];
  ad[1][0] = -xs[1][0];
  ad[1][1] = xs[0][0];

  /*--- Determinant of Jacobian ---*/

  xsj = ad[0][0] * ad[1][1] - ad[0][1] * ad[1][0];

  /*--- Jacobian inverse ---*/

  for (i = 0; i < 2; i++) {
    for (j = 0; j < 2; j++) {
      xs[i][j] = ad[i][j] / xsj;
    }
  }

  /*--- Derivatives with repect to global coordinates ---*/

  for (k = 0; k < 4; k++) {
    c0 = xs[0][0] * dShapeFunction[k][0] + xs[0][1] * dShapeFunction[k][1];  // dN/dx
    c1 = xs[1][0] * dShapeFunction[k][0] + xs[1][1] * dShapeFunction[k][1];  // dN/dy
    dShapeFunction[k][0] = c0;                                               // store dN/dx instead of dN/d xi
    dShapeFunction[k][1] = c1;                                               // store dN/dy instead of dN/d eta
  }

  return xsj;
}

su2double CLinearElasticity::ShapeFuncTetra(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                                            su2double dShapeFunction[8][4]) {
  int i, j, k;
  su2double c0, c1, c2, xsj;
  su2double xs[3][3], ad[3][3];

  /*--- Shape functions ---*/

  dShapeFunction[0][3] = xi;
  dShapeFunction[1][3] = zeta;
  dShapeFunction[2][3] = 1.0 - xi - eta - zeta;
  dShapeFunction[3][3] = eta;

  /*--- dN/d xi, dN/d eta, dN/d zeta ---*/

  dShapeFunction[0][0] = 1.0;
  dShapeFunction[0][1] = 0.0;
  dShapeFunction[0][2] = 0.0;
  dShapeFunction[1][0] = 0.0;
  dShapeFunction[1][1] = 0.0;
  dShapeFunction[1][2] = 1.0;
  dShapeFunction[2][0] = -1.0;
  dShapeFunction[2][1] = -1.0;
  dShapeFunction[2][2] = -1.0;
  dShapeFunction[3][0] = 0.0;
  dShapeFunction[3][1] = 1.0;
  dShapeFunction[3][2] = 0.0;

  /*--- Jacobian transformation ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = 0.0;
      for (k = 0; k < 4; k++) {
        xs[i][j] = xs[i][j] + coordCorners[k][j] * dShapeFunction[k][i];
      }
    }
  }

  /*--- Adjoint to Jacobian ---*/

  ad[0][0] = xs[1][1] * xs[2][2] - xs[1][2] * xs[2][1];
  ad[0][1] = xs[0][2] * xs[2][1] - xs[0][1] * xs[2][2];
  ad[0][2] = xs[0][1] * xs[1][2] - xs[0][2] * xs[1][1];
  ad[1][0] = xs[1][2] * xs[2][0] - xs[1][0] * xs[2][2];
  ad[1][1] = xs[0][0] * xs[2][2] - xs[0][2] * xs[2][0];
  ad[1][2] = xs[0][2] * xs[1][0] - xs[0][0] * xs[1][2];
  ad[2][0] = xs[1][0] * xs[2][1] - xs[1][1] * xs[2][0];
  ad[2][1] = xs[0][1] * xs[2][0] - xs[0][0] * xs[2][1];
  ad[2][2] = xs[0][0] * xs[1][1] - xs[0][1] * xs[1][0];

  /*--- Determinant of Jacobian ---*/

  xsj = xs[0][0] * ad[0][0] + xs[0][1] * ad[1][0] + xs[0][2] * ad[2][0];

  /*--- Jacobian inverse ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = ad[i][j] / xsj;
    }
  }

  /*--- Derivatives with repect to global coordinates ---*/

  for (k = 0; k < 4; k++) {
    c0 = xs[0][0] * dShapeFunction[k][0] + xs[0][1] * dShapeFunction[k][1] + xs[0][2] * dShapeFunction[k][2];  // dN/dx
    c1 = xs[1][0] * dShapeFunction[k][0] + xs[1][1] * dShapeFunction[k][1] + xs[1][2] * dShapeFunction[k][2];  // dN/dy
    c2 = xs[2][0] * dShapeFunction[k][0] + xs[2][1] * dShapeFunction[k][1] + xs[2][2] * dShapeFunction[k][2];  // dN/dz
    dShapeFunction[k][0] = c0;  // store dN/dx instead of dN/d xi
    dShapeFunction[k][1] = c1;  // store dN/dy instead of dN/d eta
    dShapeFunction[k][2] = c2;  // store dN/dz instead of dN/d zeta
  }

  return xsj;
}

su2double CLinearElasticity::ShapeFuncPyram(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                                            su2double dShapeFunction[8][4]) {
  int i, j, k;
  su2double c0, c1, c2, xsj;
  su2double xs[3][3], ad[3][3];

  /*--- Shape functions ---*/

  dShapeFunction[0][3] = 0.25 * (-xi + eta + zeta - 1.0) * (-xi - eta + zeta - 1.0) / (1.0 - zeta);
  dShapeFunction[1][3] = 0.25 * (-xi - eta + zeta - 1.0) * (xi - eta + zeta - 1.0) / (1.0 - zeta);
  dShapeFunction[2][3] = 0.25 * (xi + eta + zeta - 1.0) * (xi - eta + zeta - 1.0) / (1.0 - zeta);
  dShapeFunction[3][3] = 0.25 * (xi + eta + zeta - 1.0) * (-xi + eta + zeta - 1.0) / (1.0 - zeta);
  dShapeFunction[4][3] = zeta;

  /*--- dN/d xi ---*/

  dShapeFunction[0][0] = 0.5 * (zeta - xi - 1.0) / (zeta - 1.0);
  dShapeFunction[1][0] = 0.5 * xi / (zeta - 1.0);
  dShapeFunction[2][0] = 0.5 * (1.0 - zeta - xi) / (zeta - 1.0);
  dShapeFunction[3][0] = dShapeFunction[1][0];
  dShapeFunction[4][0] = 0.0;

  /*--- dN/d eta ---*/

  dShapeFunction[0][1] = 0.5 * eta / (zeta - 1.0);
  dShapeFunction[1][1] = 0.5 * (zeta - eta - 1.0) / (zeta - 1.0);
  dShapeFunction[2][1] = dShapeFunction[0][1];
  dShapeFunction[3][1] = 0.5 * (1.0 - zeta - eta) / (zeta - 1.0);
  dShapeFunction[4][1] = 0.0;

  /*--- dN/d zeta ---*/

  dShapeFunction[0][2] = 0.25 * (-1.0 + 2.0 * zeta - zeta * zeta - eta * eta + xi * xi) / ((1.0 - zeta) * (1.0 - zeta));
  dShapeFunction[1][2] = 0.25 * (-1.0 + 2.0 * zeta - zeta * zeta + eta * eta - xi * xi) / ((1.0 - zeta) * (1.0 - zeta));
  dShapeFunction[2][2] = dShapeFunction[0][2];
  dShapeFunction[3][2] = dShapeFunction[1][2];
  dShapeFunction[4][2] = 1.0;

  /*--- Jacobian transformation ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = 0.0;
      for (k = 0; k < 5; k++) {
        xs[i][j] = xs[i][j] + coordCorners[k][j] * dShapeFunction[k][i];
      }
    }
  }

  /*--- Adjoint to Jacobian ---*/

  ad[0][0] = xs[1][1] * xs[2][2] - xs[1][2] * xs[2][1];
  ad[0][1] = xs[0][2] * xs[2][1] - xs[0][1] * xs[2][2];
  ad[0][2] = xs[0][1] * xs[1][2] - xs[0][2] * xs[1][1];
  ad[1][0] = xs[1][2] * xs[2][0] - xs[1][0] * xs[2][2];
  ad[1][1] = xs[0][0] * xs[2][2] - xs[0][2] * xs[2][0];
  ad[1][2] = xs[0][2] * xs[1][0] - xs[0][0] * xs[1][2];
  ad[2][0] = xs[1][0] * xs[2][1] - xs[1][1] * xs[2][0];
  ad[2][1] = xs[0][1] * xs[2][0] - xs[0][0] * xs[2][1];
  ad[2][2] = xs[0][0] * xs[1][1] - xs[0][1] * xs[1][0];

  /*--- Determinant of Jacobian ---*/

  xsj = xs[0][0] * ad[0][0] + xs[0][1] * ad[1][0] + xs[0][2] * ad[2][0];

  /*--- Jacobian inverse ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = ad[i][j] / xsj;
    }
  }

  /*--- Derivatives with repect to global coordinates ---*/

  for (k = 0; k < 5; k++) {
    c0 = xs[0][0] * dShapeFunction[k][0] + xs[0][1] * dShapeFunction[k][1] + xs[0][2] * dShapeFunction[k][2];  // dN/dx
    c1 = xs[1][0] * dShapeFunction[k][0] + xs[1][1] * dShapeFunction[k][1] + xs[1][2] * dShapeFunction[k][2];  // dN/dy
    c2 = xs[2][0] * dShapeFunction[k][0] + xs[2][1] * dShapeFunction[k][1] + xs[2][2] * dShapeFunction[k][2];  // dN/dz
    dShapeFunction[k][0] = c0;  // store dN/dx instead of dN/d xi
    dShapeFunction[k][1] = c1;  // store dN/dy instead of dN/d eta
    dShapeFunction[k][2] = c2;  // store dN/dz instead of dN/d zeta
  }

  return xsj;
}

su2double CLinearElasticity::ShapeFuncPrism(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                                            su2double dShapeFunction[8][4]) {
  int i, j, k;
  su2double c0, c1, c2, xsj;
  su2double xs[3][3], ad[3][3];

  /*--- Shape functions ---*/

  dShapeFunction[0][3] = 0.5 * eta * (1.0 - xi);
  dShapeFunction[1][3] = 0.5 * zeta * (1.0 - xi);
  dShapeFunction[2][3] = 0.5 * (1.0 - eta - zeta) * (1.0 - xi);
  dShapeFunction[3][3] = 0.5 * eta * (xi + 1.0);
  dShapeFunction[4][3] = 0.5 * zeta * (xi + 1.0);
  dShapeFunction[5][3] = 0.5 * (1.0 - eta - zeta) * (xi + 1.0);

  /*--- dN/d xi, dN/d eta, dN/d zeta ---*/

  dShapeFunction[0][0] = -0.5 * eta;
  dShapeFunction[0][1] = 0.5 * (1.0 - xi);
  dShapeFunction[0][2] = 0.0;
  dShapeFunction[1][0] = -0.5 * zeta;
  dShapeFunction[1][1] = 0.0;
  dShapeFunction[1][2] = 0.5 * (1.0 - xi);
  dShapeFunction[2][0] = -0.5 * (1.0 - eta - zeta);
  dShapeFunction[2][1] = -0.5 * (1.0 - xi);
  dShapeFunction[2][2] = -0.5 * (1.0 - xi);
  dShapeFunction[3][0] = 0.5 * eta;
  dShapeFunction[3][1] = 0.5 * (xi + 1.0);
  dShapeFunction[3][2] = 0.0;
  dShapeFunction[4][0] = 0.5 * zeta;
  dShapeFunction[4][1] = 0.0;
  dShapeFunction[4][2] = 0.5 * (xi + 1.0);
  dShapeFunction[5][0] = 0.5 * (1.0 - eta - zeta);
  dShapeFunction[5][1] = -0.5 * (xi + 1.0);
  dShapeFunction[5][2] = -0.5 * (xi + 1.0);

  /*--- Jacobian transformation ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = 0.0;
      for (k = 0; k < 6; k++) {
        xs[i][j] = xs[i][j] + coordCorners[k][j] * dShapeFunction[k][i];
      }
    }
  }

  /*--- Adjoint to Jacobian ---*/

  ad[0][0] = xs[1][1] * xs[2][2] - xs[1][2] * xs[2][1];
  ad[0][1] = xs[0][2] * xs[2][1] - xs[0][1] * xs[2][2];
  ad[0][2] = xs[0][1] * xs[1][2] - xs[0][2] * xs[1][1];
  ad[1][0] = xs[1][2] * xs[2][0] - xs[1][0] * xs[2][2];
  ad[1][1] = xs[0][0] * xs[2][2] - xs[0][2] * xs[2][0];
  ad[1][2] = xs[0][2] * xs[1][0] - xs[0][0] * xs[1][2];
  ad[2][0] = xs[1][0] * xs[2][1] - xs[1][1] * xs[2][0];
  ad[2][1] = xs[0][1] * xs[2][0] - xs[0][0] * xs[2][1];
  ad[2][2] = xs[0][0] * xs[1][1] - xs[0][1] * xs[1][0];

  /*--- Determinant of Jacobian ---*/

  xsj = xs[0][0] * ad[0][0] + xs[0][1] * ad[1][0] + xs[0][2] * ad[2][0];

  /*--- Jacobian inverse ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = ad[i][j] / xsj;
    }
  }

  /*--- Derivatives with repect to global coordinates ---*/

  for (k = 0; k < 6; k++) {
    c0 = xs[0][0] * dShapeFunction[k][0] + xs[0][1] * dShapeFunction[k][1] + xs[0][2] * dShapeFunction[k][2];  // dN/dx
    c1 = xs[1][0] * dShapeFunction[k][0] + xs[1][1] * dShapeFunction[k][1] + xs[1][2] * dShapeFunction[k][2];  // dN/dy
    c2 = xs[2][0] * dShapeFunction[k][0] + xs[2][1] * dShapeFunction[k][1] + xs[2][2] * dShapeFunction[k][2];  // dN/dz
    dShapeFunction[k][0] = c0;  // store dN/dx instead of dN/d xi
    dShapeFunction[k][1] = c1;  // store dN/dy instead of dN/d eta
    dShapeFunction[k][2] = c2;  // store dN/dz instead of dN/d zeta
  }

  return xsj;
}

su2double CLinearElasticity::ShapeFuncHexa(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                                           su2double dShapeFunction[8][4]) {
  int i, j, k;
  su2double c0, c1, c2, xsj;
  su2double xs[3][3], ad[3][3];

  /*--- Shape functions ---*/

  dShapeFunction[0][3] = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 - zeta);
  dShapeFunction[1][3] = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 - zeta);
  dShapeFunction[2][3] = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 - zeta);
  dShapeFunction[3][3] = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 - zeta);
  dShapeFunction[4][3] = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 + zeta);
  dShapeFunction[5][3] = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 + zeta);
  dShapeFunction[6][3] = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 + zeta);
  dShapeFunction[7][3] = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 + zeta);

  /*--- dN/d xi ---*/

  dShapeFunction[0][0] = -0.125 * (1.0 - eta) * (1.0 - zeta);
  dShapeFunction[1][0] = 0.125 * (1.0 - eta) * (1.0 - zeta);
  dShapeFunction[2][0] = 0.125 * (1.0 + eta) * (1.0 - zeta);
  dShapeFunction[3][0] = -0.125 * (1.0 + eta) * (1.0 - zeta);
  dShapeFunction[4][0] = -0.125 * (1.0 - eta) * (1.0 + zeta);
  dShapeFunction[5][0] = 0.125 * (1.0 - eta) * (1.0 + zeta);
  dShapeFunction[6][0] = 0.125 * (1.0 + eta) * (1.0 + zeta);
  dShapeFunction[7][0] = -0.125 * (1.0 + eta) * (1.0 + zeta);

  /*--- dN/d eta ---*/

  dShapeFunction[0][1] = -0.125 * (1.0 - xi) * (1.0 - zeta);
  dShapeFunction[1][1] = -0.125 * (1.0 + xi) * (1.0 - zeta);
  dShapeFunction[2][1] = 0.125 * (1.0 + xi) * (1.0 - zeta);
  dShapeFunction[3][1] = 0.125 * (1.0 - xi) * (1.0 - zeta);
  dShapeFunction[4][1] = -0.125 * (1.0 - xi) * (1.0 + zeta);
  dShapeFunction[5][1] = -0.125 * (1.0 + xi) * (1.0 + zeta);
  dShapeFunction[6][1] = 0.125 * (1.0 + xi) * (1.0 + zeta);
  dShapeFunction[7][1] = 0.125 * (1.0 - xi) * (1.0 + zeta);

  /*--- dN/d zeta ---*/

  dShapeFunction[0][2] = -0.125 * (1.0 - xi) * (1.0 - eta);
  dShapeFunction[1][2] = -0.125 * (1.0 + xi) * (1.0 - eta);
  dShapeFunction[2][2] = -0.125 * (1.0 + xi) * (1.0 + eta);
  dShapeFunction[3][2] = -0.125 * (1.0 - xi) * (1.0 + eta);
  dShapeFunction[4][2] = 0.125 * (1.0 - xi) * (1.0 - eta);
  dShapeFunction[5][2] = 0.125 * (1.0 + xi) * (1.0 - eta);
  dShapeFunction[6][2] = 0.125 * (1.0 + xi) * (1.0 + eta);
  dShapeFunction[7][2] = 0.125 * (1.0 - xi) * (1.0 + eta);

  /*--- Jacobian transformation ---*/

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = 0.0;
      for (k = 0; k < 8; k++) {
        xs[i][j] = xs[i][j] + coordCorners[k][j] * dShapeFunction[k][i];
      }
    }
  }

  /*--- Adjoint to Jacobian ---*/

  ad[0][0] = xs[1][1] * xs[2][2] - xs[1][2] * xs[2][1];
  ad[0][1] = xs[0][2] * xs[2][1] - xs[0][1] * xs[2][2];
  ad[0][2] = xs[0][1] * xs[1][2] - xs[0][2] * xs[1][1];
  ad[1][0] = xs[1][2] * xs[2][0] - xs[1][0] * xs[2][2];
  ad[1][1] = xs[0][0] * xs[2][2] - xs[0][2] * xs[2][0];
  ad[1][2] = xs[0][2] * xs[1][0] - xs[0][0] * xs[1][2];
  ad[2][0] = xs[1][0] * xs[2][1] - xs[1][1] * xs[2][0];
  ad[2][1] = xs[0][1] * xs[2][0] - xs[0][0] * xs[2][1];
  ad[2][2] = xs[0][0] * xs[1][1] - xs[0][1] * xs[1][0];

  /*--- Determinant of Jacobian ---*/

  xsj = xs[0][0] * ad[0][0] + xs[0][1] * ad[1][0] + xs[0][2] * ad[2][0];

  /*--- Jacobian inverse ---*/
  for (i = 0; i < 3; i++) {
    for (j = 0; j < 3; j++) {
      xs[i][j] = ad[i][j] / xsj;
    }
  }

  /*--- Derivatives with repect to global coordinates ---*/

  for (k = 0; k < 8; k++) {
    c0 = xs[0][0] * dShapeFunction[k][0] + xs[0][1] * dShapeFunction[k][1] + xs[0][2] * dShapeFunction[k][2];  // dN/dx
    c1 = xs[1][0] * dShapeFunction[k][0] + xs[1][1] * dShapeFunction[k][1] + xs[1][2] * dShapeFunction[k][2];  // dN/dy
    c2 = xs[2][0] * dShapeFunction[k][0] + xs[2][1] * dShapeFunction[k][1] + xs[2][2] * dShapeFunction[k][2];  // dN/dz
    dShapeFunction[k][0] = c0;  // store dN/dx instead of dN/d xi
    dShapeFunction[k][1] = c1;  // store dN/dy instead of dN/d eta
    dShapeFunction[k][2] = c2;  // store dN/dz instead of dN/d zeta
  }

  return xsj;
}

void CLinearElasticity::SetDomainDisplacements(CGeometry* geometry, CConfig* config) {
  unsigned short iDim, nDim = geometry->GetnDim();
  unsigned long iPoint;

  if (config->GetHoldGridFixed()) {
    auto minCoordValues = config->GetHoldGridFixedCoord();
    auto maxCoordValues = &config->GetHoldGridFixedCoord()[3];

    /*--- Set to zero displacements of all the points that are not going to be moved
     except the surfaces ---*/

    for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
      auto coord = geometry->nodes->GetCoord(iPoint);
      for (iDim = 0; iDim < nDim; iDim++) {
        if ((coord[iDim] < minCoordValues[iDim]) || (coord[iDim] > maxCoordValues[iDim])) {
          linSysRes(iPoint, iDim) = 0.0;
          linSysSol(iPoint, iDim) = 0.0;
          stiffMatrix.DeleteValsRowi(iPoint, iDim);
        }
      }
    }
  }

  /*--- Don't move the volume grid outside the limits based
   on the distance to the solid surface ---*/

  if (config->GetDeformLimit() < 1E6) {
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      if (geometry->nodes->GetWallDistance(iPoint) >= config->GetDeformLimit()) {
        for (iDim = 0; iDim < nDim; iDim++) {
          linSysRes(iPoint, iDim) = 0.0;
          linSysSol(iPoint, iDim) = 0.0;
          stiffMatrix.DeleteValsRowi(iPoint, iDim);
        }
      }
    }
  }
}

void CLinearElasticity::SetBoundaryDisplacements(CGeometry* geometry, CConfig* config) {
  unsigned short iDim, nDim = geometry->GetnDim(), iMarker, axis = 0;
  unsigned long iPoint, iVertex;
  su2double *varCoord, meanCoord[3] = {0.0, 0.0, 0.0}, varIncrement = 1.0;

  /*--- If requested (no by default) impose the surface deflections in
   increments and solve the grid deformation equations iteratively with
   successive small deformations. ---*/

  varIncrement = 1.0 / ((su2double)config->GetGridDefNonlinearIter());

  /*--- As initialization, set to zero displacements of all the surfaces except the symmetry
   plane (which is treated specially, see below), internal and the send-receive boundaries ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (((config->GetMarkerAllKindBC(iMarker) != SYMMETRY_PLANE) &&
         (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) &&
         (config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY))) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        for (iDim = 0; iDim < nDim; iDim++) {
          linSysRes(iPoint, iDim) = 0.0;
          linSysSol(iPoint, iDim) = 0.0;
          stiffMatrix.DeleteValsRowi(iPoint, iDim);
        }
      }
    }
  }

  /*--- Set the known displacements, note that some points of the moving surfaces
   could be on on the symmetry plane, we should specify DeleteValsRowi again (just in case) ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (IsDeformationMarker(config, iMarker)) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();

        for (iDim = 0; iDim < nDim; iDim++) {
          linSysRes(iPoint, iDim) = SU2_TYPE::GetValue(varCoord[iDim] * varIncrement);
          linSysSol(iPoint, iDim) = SU2_TYPE::GetValue(varCoord[iDim] * varIncrement);
          stiffMatrix.DeleteValsRowi(iPoint, iDim);
        }
      }
    }
  }

  /*--- Set to zero displacements of the normal component for the symmetry plane condition ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == SYMMETRY_PLANE)) {
      su2double* coord0 = nullptr;

      for (iDim = 0; iDim < nDim; iDim++) meanCoord[iDim] = 0.0;

      /*--- Store the coord of the first point to help identify the axis. ---*/

      iPoint = geometry->vertex[iMarker][0]->GetNode();
      coord0 = geometry->nodes->GetCoord(iPoint);

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        varCoord = geometry->nodes->GetCoord(iPoint);
        for (iDim = 0; iDim < nDim; iDim++)
          meanCoord[iDim] += (varCoord[iDim] - coord0[iDim]) * (varCoord[iDim] - coord0[iDim]);
      }
      for (iDim = 0; iDim < nDim; iDim++) meanCoord[iDim] = sqrt(meanCoord[iDim]);
      if (nDim == 3) {
        if ((meanCoord[0] <= meanCoord[1]) && (meanCoord[0] <= meanCoord[2])) axis = 0;
        if ((meanCoord[1] <= meanCoord[0]) && (meanCoord[1] <= meanCoord[2])) axis = 1;
        if ((meanCoord[2] <= meanCoord[0]) && (meanCoord[2] <= meanCoord[1])) axis = 2;
      } else {
        if ((meanCoord[0] <= meanCoord[1])) axis = 0;
        if ((meanCoord[1] <= meanCoord[0])) axis = 1;
      }

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        linSysRes(iPoint, axis) = 0.0;
        linSysSol(iPoint, axis) = 0.0;
        stiffMatrix.DeleteValsRowi(iPoint, axis);
      }
    }
  }

  /*--- Don't move the nearfield plane ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == NEARFIELD_BOUNDARY) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        for (iDim = 0; iDim < nDim; iDim++) {
          linSysRes(iPoint, axis) = 0.0;
          linSysSol(iPoint, axis) = 0.0;
          stiffMatrix.DeleteValsRowi(iPoint, axis);
        }
      }
    }
  }

  /*--- Move the FSI interfaces ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllZoneInterface(iMarker) == YES) && (config->GetKindSU2() == Su2Component::SU2_CFD)) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();
        for (iDim = 0; iDim < nDim; iDim++) {
          linSysRes(iPoint, iDim) = SU2_TYPE::GetValue(varCoord[iDim] * varIncrement);
          linSysSol(iPoint, iDim) = SU2_TYPE::GetValue(varCoord[iDim] * varIncrement);
          stiffMatrix.DeleteValsRowi(iPoint, iDim);
        }
      }
    }
  }
}

void CLinearElasticity::SetBoundaryDerivatives(CGeometry* geometry, CConfig* config, bool forwardProjectionDerivative) {
  unsigned short iDim, iMarker;
  unsigned long iPoint, iVertex;

  su2double* varCoord;
  Su2Component kindSU2 = config->GetKindSU2();
  if ((config->GetDirectDiff() == D_DESIGN) && (kindSU2 == Su2Component::SU2_CFD)) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllDV(iMarker) == YES)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();
          for (iDim = 0; iDim < nDim; iDim++) {
            linSysRes(iPoint, iDim) = SU2_TYPE::GetDerivative(varCoord[iDim]);
            linSysSol(iPoint, iDim) = SU2_TYPE::GetDerivative(varCoord[iDim]);
          }
        }
      }
    }
    if (linSysRes.norm() == 0.0) cout << "Warning: Derivatives are zero!" << endl;
  } else if ((kindSU2 == Su2Component::SU2_DOT) && !forwardProjectionDerivative) {
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        linSysRes(iPoint, iDim) = SU2_TYPE::GetValue(geometry->GetSensitivity(iPoint, iDim));
        linSysSol(iPoint, iDim) = SU2_TYPE::GetValue(geometry->GetSensitivity(iPoint, iDim));
      }
    }
  } else if (config->GetSmoothGradient() && forwardProjectionDerivative) {
    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if ((config->GetMarkerAllDV(iMarker) == YES)) {
        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          for (iDim = 0; iDim < nDim; iDim++) {
            linSysRes(iPoint, iDim) = SU2_TYPE::GetValue(geometry->GetSensitivity(iPoint, iDim));
            linSysSol(iPoint, iDim) = SU2_TYPE::GetValue(geometry->GetSensitivity(iPoint, iDim));
          }
        }
      }
    }
    if (linSysRes.norm() == 0.0) cout << "Warning: Derivatives are zero!" << endl;
  }
}
