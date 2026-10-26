/*!
 * \file CVolumetricMovement.cpp
 * \brief Subroutines for moving mesh volume elements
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

#include "../../include/grid_movement/CVolumetricMovement.hpp"

CVolumetricMovement::CVolumetricMovement() : CGridMovement() {}

CVolumetricMovement::CVolumetricMovement(CGeometry* geometry) : CGridMovement() {
  size = SU2_MPI::GetSize();
  rank = SU2_MPI::GetRank();

  nDim = geometry->GetnDim();
}

CVolumetricMovement::~CVolumetricMovement() = default;

void CVolumetricMovement::UpdateDualGrid(CGeometry* geometry, CConfig* config) {
  /*--- After moving all nodes, update the dual mesh. Recompute the edges and
dual mesh control volumes in the domain and on the boundaries. ---*/

  geometry->SetControlVolume(config, UPDATE);
  geometry->SetBoundControlVolume(config, UPDATE);
  geometry->SetMaxLength(config);
}

void CVolumetricMovement::UpdateMultiGrid(CGeometry** geometry, CConfig* config) {
  unsigned short iMGfine, iMGlevel, nMGlevel = config->GetnMGLevels();

  /*--- Update the multigrid structure after moving the finest grid,
including computing the grid velocities on the coarser levels. ---*/

  for (iMGlevel = 1; iMGlevel <= nMGlevel; iMGlevel++) {
    iMGfine = iMGlevel - 1;
    geometry[iMGlevel]->SetControlVolume(geometry[iMGfine], UPDATE);
    geometry[iMGlevel]->SetBoundControlVolume(geometry[iMGfine], config, UPDATE);
    geometry[iMGlevel]->SetCoord(geometry[iMGfine]);
    if (config->GetGridMovement()) geometry[iMGlevel]->SetRestrictedGridVelocity(geometry[iMGfine]);
  }
}

void CVolumetricMovement::ComputeDeformingElementVolume(CGeometry* geometry, su2double& minVolume, su2double& maxVolume,
                                                        bool screenOutput) {
  unsigned long iElem, elemCounter = 0, pointCorners[8];
  su2double volume = 0.0, coordCorners[8][3];
  unsigned short nNodes = 0, iNodes, iDim;
  bool rightVol = true;

  if (rank == MASTER_NODE && screenOutput) cout << "Computing volumes of the grid elements." << endl;

  maxVolume = -1E22;
  minVolume = 1E22;

  /*--- Load up each triangle and tetrahedron to check for negative volumes. ---*/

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

    /*--- 2D elements ---*/

    if (nDim == 2) {
      if (nNodes == 3) volume = GetTriangleArea(coordCorners);
      if (nNodes == 4) volume = GetQuadrilateralArea(coordCorners);
    }

    /*--- 3D Elementes ---*/

    if (nDim == 3) {
      if (nNodes == 4) volume = GetTetraVolume(coordCorners);
      if (nNodes == 5) volume = GetPyramVolume(coordCorners);
      if (nNodes == 6) volume = GetPrismVolume(coordCorners);
      if (nNodes == 8) volume = GetHexaVolume(coordCorners);
    }

    rightVol = true;
    if (volume < 0.0) rightVol = false;

    maxVolume = max(maxVolume, volume);
    minVolume = min(minVolume, volume);
    geometry->elem[iElem]->SetVolume(volume);

    if (!rightVol) elemCounter++;
  }

#ifdef HAVE_MPI
  unsigned long elemCounterLocal = elemCounter;
  elemCounter = 0;
  su2double maxVolumeLocal = maxVolume;
  maxVolume = 0.0;
  su2double minVolumeLocal = minVolume;
  minVolume = 0.0;
  SU2_MPI::Allreduce(&elemCounterLocal, &elemCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&maxVolumeLocal, &maxVolume, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&minVolumeLocal, &minVolume, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
#endif

  /*--- volume from  0 to 1 ---*/

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    volume = geometry->elem[iElem]->GetVolume() / maxVolume;
    geometry->elem[iElem]->SetVolume(volume);
  }

  if ((elemCounter != 0) && (rank == MASTER_NODE) && (screenOutput))
    cout << "There are " << elemCounter << " elements with negative volume.\n" << endl;
}

void CVolumetricMovement::ComputenNonconvexElements(CGeometry* geometry, bool screenOutput) {
  unsigned long iElem;
  unsigned short iDim;
  unsigned long nNonconvexElements = 0;

  /*--- Load up each tetrahedron to check for convex properties. ---*/
  if (nDim == 2) {
    for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
      su2double minCrossProduct = 1.e6, maxCrossProduct = -1.e6;

      const auto nNodes = geometry->elem[iElem]->GetnNodes();

      /*--- Get coordinates of corner points ---*/
      unsigned short iNodes;
      unsigned long pointCorners[8];
      const su2double* coordCorners[8];

      for (iNodes = 0; iNodes < nNodes; iNodes++) {
        pointCorners[iNodes] = geometry->elem[iElem]->GetNode(iNodes);
        coordCorners[iNodes] = geometry->nodes->GetCoord(pointCorners[iNodes]);
      }

      /*--- Determine whether element is convex ---*/
      for (iNodes = 0; iNodes < nNodes; iNodes++) {
        /*--- Calculate minimum and maximum angle between edge vectors adjacent to each node ---*/
        su2double edgeVectorI[3], edgeVectorJ[3];

        for (iDim = 0; iDim < nDim; iDim++) {
          if (iNodes == 0) {
            edgeVectorI[iDim] = coordCorners[nNodes - 1][iDim] - coordCorners[iNodes][iDim];
          } else {
            edgeVectorI[iDim] = coordCorners[iNodes - 1][iDim] - coordCorners[iNodes][iDim];
          }

          if (iNodes == nNodes - 1) {
            edgeVectorJ[iDim] = coordCorners[0][iDim] - coordCorners[iNodes][iDim];
          } else {
            edgeVectorJ[iDim] = coordCorners[iNodes + 1][iDim] - coordCorners[iNodes][iDim];
          }
        }

        /*--- Calculate cross product of edge vectors ---*/
        su2double crossProduct;
        crossProduct = edgeVectorI[1] * edgeVectorJ[0] - edgeVectorI[0] * edgeVectorJ[1];

        if (crossProduct < minCrossProduct) minCrossProduct = crossProduct;
        if (crossProduct > maxCrossProduct) maxCrossProduct = crossProduct;
      }

      /*--- Element is nonconvex if cross product of at least one set of adjacent edges is negative ---*/
      if (minCrossProduct < 0 && maxCrossProduct > 0) {
        nNonconvexElements++;
      }
    }
  } else if (rank == MASTER_NODE) {
    cout << "\nWARNING: Convexity is not checked for 3D elements (issue #1171).\n" << endl;
  }

  unsigned long nNonconvexElementsLocal = nNonconvexElements;
  nNonconvexElements = 0;
  SU2_MPI::Allreduce(&nNonconvexElementsLocal, &nNonconvexElements, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  /*--- Set number of nonconvex elements in geometry ---*/
  geometry->SetnNonconvexElements(nNonconvexElements);
}

su2double CVolumetricMovement::GetTriangleArea(su2double coordCorners[8][3]) const {
  unsigned short iDim;
  su2double a[3] = {0.0, 0.0, 0.0}, b[3] = {0.0, 0.0, 0.0};
  su2double *coord0, *coord1, *coord2, area;

  coord0 = coordCorners[0];
  coord1 = coordCorners[1];
  coord2 = coordCorners[2];

  for (iDim = 0; iDim < nDim; iDim++) {
    a[iDim] = coord0[iDim] - coord2[iDim];
    b[iDim] = coord1[iDim] - coord2[iDim];
  }

  area = 0.5 * fabs(a[0] * b[1] - a[1] * b[0]);

  return area;
}

su2double CVolumetricMovement::GetQuadrilateralArea(su2double coordCorners[8][3]) const {
  unsigned short iDim;
  su2double a[3] = {0.0, 0.0, 0.0}, b[3] = {0.0, 0.0, 0.0};
  su2double *coord0, *coord1, *coord2, area;

  coord0 = coordCorners[0];
  coord1 = coordCorners[1];
  coord2 = coordCorners[2];

  for (iDim = 0; iDim < nDim; iDim++) {
    a[iDim] = coord0[iDim] - coord2[iDim];
    b[iDim] = coord1[iDim] - coord2[iDim];
  }

  area = 0.5 * fabs(a[0] * b[1] - a[1] * b[0]);

  coord0 = coordCorners[0];
  coord1 = coordCorners[2];
  coord2 = coordCorners[3];

  for (iDim = 0; iDim < nDim; iDim++) {
    a[iDim] = coord0[iDim] - coord2[iDim];
    b[iDim] = coord1[iDim] - coord2[iDim];
  }

  area += 0.5 * fabs(a[0] * b[1] - a[1] * b[0]);

  return area;
}

su2double CVolumetricMovement::GetTetraVolume(su2double coordCorners[8][3]) const {
  unsigned short iDim;
  su2double *coord0, *coord1, *coord2, *coord3;
  su2double r1[3] = {0.0, 0.0, 0.0}, r2[3] = {0.0, 0.0, 0.0}, r3[3] = {0.0, 0.0, 0.0},
            crossProduct[3] = {0.0, 0.0, 0.0}, volume;

  coord0 = coordCorners[0];
  coord1 = coordCorners[1];
  coord2 = coordCorners[2];
  coord3 = coordCorners[3];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume = fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  return volume;
}

su2double CVolumetricMovement::GetPyramVolume(su2double coordCorners[8][3]) const {
  unsigned short iDim;
  su2double *coord0, *coord1, *coord2, *coord3;
  su2double r1[3] = {0.0, 0.0, 0.0}, r2[3] = {0.0, 0.0, 0.0}, r3[3] = {0.0, 0.0, 0.0},
            crossProduct[3] = {0.0, 0.0, 0.0}, volume;

  coord0 = coordCorners[0];
  coord1 = coordCorners[1];
  coord2 = coordCorners[2];
  coord3 = coordCorners[4];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume = fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[0];
  coord1 = coordCorners[2];
  coord2 = coordCorners[3];
  coord3 = coordCorners[4];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  return volume;
}

su2double CVolumetricMovement::GetPrismVolume(su2double coordCorners[8][3]) const {
  unsigned short iDim;
  su2double *coord0, *coord1, *coord2, *coord3;
  su2double r1[3] = {0.0, 0.0, 0.0}, r2[3] = {0.0, 0.0, 0.0}, r3[3] = {0.0, 0.0, 0.0},
            crossProduct[3] = {0.0, 0.0, 0.0}, volume;

  coord0 = coordCorners[0];
  coord1 = coordCorners[2];
  coord2 = coordCorners[1];
  coord3 = coordCorners[5];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume = fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[0];
  coord1 = coordCorners[5];
  coord2 = coordCorners[1];
  coord3 = coordCorners[4];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[0];
  coord1 = coordCorners[5];
  coord2 = coordCorners[4];
  coord3 = coordCorners[3];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  return volume;
}

su2double CVolumetricMovement::GetHexaVolume(su2double coordCorners[8][3]) const {
  unsigned short iDim;
  su2double *coord0, *coord1, *coord2, *coord3;
  su2double r1[3] = {0.0, 0.0, 0.0}, r2[3] = {0.0, 0.0, 0.0}, r3[3] = {0.0, 0.0, 0.0},
            crossProduct[3] = {0.0, 0.0, 0.0}, volume;

  coord0 = coordCorners[0];
  coord1 = coordCorners[1];
  coord2 = coordCorners[2];
  coord3 = coordCorners[5];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume = fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[0];
  coord1 = coordCorners[2];
  coord2 = coordCorners[7];
  coord3 = coordCorners[5];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[0];
  coord1 = coordCorners[2];
  coord2 = coordCorners[3];
  coord3 = coordCorners[7];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[0];
  coord1 = coordCorners[5];
  coord2 = coordCorners[7];
  coord3 = coordCorners[4];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  coord0 = coordCorners[2];
  coord1 = coordCorners[7];
  coord2 = coordCorners[5];
  coord3 = coordCorners[6];

  for (iDim = 0; iDim < nDim; iDim++) {
    r1[iDim] = coord1[iDim] - coord0[iDim];
    r2[iDim] = coord2[iDim] - coord0[iDim];
    r3[iDim] = coord3[iDim] - coord0[iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  return volume;
}

void CVolumetricMovement::RigidRotation(CGeometry* geometry, CConfig* config, unsigned short iZone,
                                        unsigned long iter) {
  /*--- Local variables ---*/
  unsigned short iDim, nDim;
  unsigned long iPoint;
  su2double r[3] = {0.0, 0.0, 0.0}, rotCoord[3] = {0.0, 0.0, 0.0}, *coord;
  su2double center[3] = {0.0, 0.0, 0.0}, omega[3] = {0.0, 0.0, 0.0}, lref;
  su2double dt, centerMoment[3] = {0.0, 0.0, 0.0};
  su2double *gridVel, newGridVel[3] = {0.0, 0.0, 0.0};
  su2double rotMatrix[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  su2double dtheta, dphi, dpsi, cosTheta, sinTheta;
  su2double cosPhi, sinPhi, cosPsi, sinPsi;
  bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());

  /*--- Problem dimension and physical time step ---*/
  nDim = geometry->GetnDim();
  dt = config->GetDeltaUnstTimeND();
  lref = config->GetLengthRef();

  /*--- For the unsteady adjoint, use reverse time ---*/
  if (adjoint) {
    /*--- Set the first adjoint mesh position to the final direct one ---*/
    if (iter == 0) dt = ((su2double)config->GetnTimeIter() - 1) * dt;
    /*--- Reverse the rotation direction for the adjoint ---*/
    else
      dt = -1.0 * dt;
  } else {
    /*--- No rotation at all for the first direct solution ---*/
    if (iter == 0) dt = 0;
  }

  /*--- center of rotation & angular velocity vector from config ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim);
    omega[iDim] = config->GetRotationRate(iDim) / config->GetOmegaRef();
  }

  /*-- Set dt for harmonic balance cases ---*/
  if (harmonicBalance) {
    /*--- period of oscillation & compute time interval using nTimeInstances ---*/
    su2double period = config->GetHarmonicBalancePeriod();
    period /= config->GetTimeRef();
    dt = period * (su2double)iter / (su2double)(config->GetnTimeInstances());
  }

  /*--- Compute delta change in the angle about the x, y, & z axes. ---*/

  dtheta = omega[0] * dt;
  dphi = omega[1] * dt;
  dpsi = omega[2] * dt;

  if (rank == MASTER_NODE && iter == 0) {
    cout << " Angular velocity: (" << omega[0] << ", " << omega[1];
    cout << ", " << omega[2] << ") rad/s." << endl;
  }

  /*--- Store angles separately for clarity. Compute sines/cosines. ---*/

  cosTheta = cos(dtheta);
  cosPhi = cos(dphi);
  cosPsi = cos(dpsi);
  sinTheta = sin(dtheta);
  sinPhi = sin(dphi);
  sinPsi = sin(dpsi);

  /*--- Compute the rotation matrix. Note that the implicit
   ordering is rotation about the x-axis, y-axis, then z-axis. ---*/

  rotMatrix[0][0] = cosPhi * cosPsi;
  rotMatrix[1][0] = cosPhi * sinPsi;
  rotMatrix[2][0] = -sinPhi;

  rotMatrix[0][1] = sinTheta * sinPhi * cosPsi - cosTheta * sinPsi;
  rotMatrix[1][1] = sinTheta * sinPhi * sinPsi + cosTheta * cosPsi;
  rotMatrix[2][1] = sinTheta * cosPhi;

  rotMatrix[0][2] = cosTheta * sinPhi * cosPsi + sinTheta * sinPsi;
  rotMatrix[1][2] = cosTheta * sinPhi * sinPsi - sinTheta * cosPsi;
  rotMatrix[2][2] = cosTheta * cosPhi;

  /*--- Loop over and rotate each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);
    gridVel = geometry->nodes->GetGridVel(iPoint);

    /*--- Calculate non-dim. position from rotation center ---*/
    r[0] = (coord[0] - center[0]) / lref;
    r[1] = (coord[1] - center[1]) / lref;
    if (nDim == 3) r[2] = (coord[2] - center[2]) / lref;

    /*--- Compute transformed point coordinates ---*/
    rotCoord[0] = rotMatrix[0][0] * r[0] + rotMatrix[0][1] * r[1] + rotMatrix[0][2] * r[2];

    rotCoord[1] = rotMatrix[1][0] * r[0] + rotMatrix[1][1] * r[1] + rotMatrix[1][2] * r[2];

    rotCoord[2] = rotMatrix[2][0] * r[0] + rotMatrix[2][1] * r[1] + rotMatrix[2][2] * r[2];

    /*--- Cross Product of angular velocity and distance from center.
     Note that we have assumed the grid velocities have been set to
     an initial value in the plunging routine. ---*/

    newGridVel[0] = gridVel[0] + omega[1] * rotCoord[2] - omega[2] * rotCoord[1];
    newGridVel[1] = gridVel[1] + omega[2] * rotCoord[0] - omega[0] * rotCoord[2];
    if (nDim == 3) newGridVel[2] = gridVel[2] + omega[0] * rotCoord[1] - omega[1] * rotCoord[0];

    /*--- Store new node location & grid velocity. Add center.
     Do not store the grid velocity if this is an adjoint calculation.---*/

    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, rotCoord[iDim] + center[iDim]);
      if (!adjoint) geometry->nodes->SetGridVel(iPoint, iDim, newGridVel[iDim]);
    }
  }

  /*--- Set the moment computation center to the new location after
   incrementing the position with the rotation. ---*/

  for (unsigned short jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    centerMoment[0] = config->GetRefOriginMomentX(jMarker);
    centerMoment[1] = config->GetRefOriginMomentY(jMarker);
    centerMoment[2] = config->GetRefOriginMomentZ(jMarker);

    /*--- Calculate non-dim. position from rotation center ---*/

    for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (centerMoment[iDim] - center[iDim]) / lref;
    if (nDim == 2) r[nDim] = 0.0;

    /*--- Compute transformed point coordinates ---*/

    rotCoord[0] = rotMatrix[0][0] * r[0] + rotMatrix[0][1] * r[1] + rotMatrix[0][2] * r[2];

    rotCoord[1] = rotMatrix[1][0] * r[0] + rotMatrix[1][1] * r[1] + rotMatrix[1][2] * r[2];

    rotCoord[2] = rotMatrix[2][0] * r[0] + rotMatrix[2][1] * r[1] + rotMatrix[2][2] * r[2];

    config->SetRefOriginMomentX(jMarker, center[0] + rotCoord[0]);
    config->SetRefOriginMomentY(jMarker, center[1] + rotCoord[1]);
    config->SetRefOriginMomentZ(jMarker, center[2] + rotCoord[2]);
  }

  /*--- After moving all nodes, update geometry class ---*/

  UpdateDualGrid(geometry, config);
}

void CVolumetricMovement::RigidPitching(CGeometry* geometry, CConfig* config, unsigned short iZone,
                                        unsigned long iter) {
  /*--- Local variables ---*/
  su2double r[3] = {0.0, 0.0, 0.0}, rotCoord[3] = {0.0, 0.0, 0.0}, *coord, center[3] = {0.0, 0.0, 0.0},
            omega[3] = {0.0, 0.0, 0.0}, ampl[3] = {0.0, 0.0, 0.0}, phase[3] = {0.0, 0.0, 0.0};
  su2double lref, deltaT, alphaDot[3], *gridVel, newGridVel[3] = {0.0, 0.0, 0.0};
  su2double rotMatrix[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  su2double dtheta, dphi, dpsi, cosTheta, sinTheta;
  su2double cosPhi, sinPhi, cosPsi, sinPsi;
  su2double timeNew, timeOld;
  su2double deg2rad = PI_NUMBER / 180.0;
  unsigned short iDim;
  unsigned short nDim = geometry->GetnDim();
  unsigned long iPoint;
  bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());

  /*--- Retrieve values from the config file ---*/
  deltaT = config->GetDeltaUnstTimeND();
  lref = config->GetLengthRef();

  /*--- Pitching origin, frequency, and amplitude from config. ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim);
    omega[iDim] = config->GetPitchingOmega(iDim) / config->GetOmegaRef();
    ampl[iDim] = config->GetPitchingAmpl(iDim) * deg2rad;
    phase[iDim] = config->GetPitchingPhase(iDim) * deg2rad;
  }

  if (harmonicBalance) {
    /*--- period of oscillation & compute time interval using nTimeInstances ---*/
    su2double period = config->GetHarmonicBalancePeriod();
    period /= config->GetTimeRef();
    deltaT = period / (su2double)(config->GetnTimeInstances());
  }

  /*--- Compute delta time based on physical time step ---*/
  if (adjoint) {
    /*--- For the unsteady adjoint, we integrate backwards through
     physical time, so perform mesh motion in reverse. ---*/
    unsigned long nFlowIter = config->GetnTimeIter();
    unsigned long directIter = nFlowIter - iter - 1;
    timeNew = static_cast<su2double>(directIter) * deltaT;
    timeOld = timeNew;
    if (iter != 0) timeOld = (static_cast<su2double>(directIter) + 1.0) * deltaT;
  } else {
    /*--- Forward time for the direct problem ---*/
    timeNew = static_cast<su2double>(iter) * deltaT;
    if (harmonicBalance) {
      /*--- For harmonic balance, begin movement from the zero position ---*/
      timeOld = 0.0;
    } else {
      timeOld = timeNew;
      if (iter != 0) timeOld = (static_cast<su2double>(iter) - 1.0) * deltaT;
    }
  }

  /*--- Compute delta change in the angle about the x, y, & z axes. ---*/

  dtheta = -ampl[0] * (sin(omega[0] * timeNew + phase[0]) - sin(omega[0] * timeOld + phase[0]));
  dphi = -ampl[1] * (sin(omega[1] * timeNew + phase[1]) - sin(omega[1] * timeOld + phase[1]));
  dpsi = -ampl[2] * (sin(omega[2] * timeNew + phase[2]) - sin(omega[2] * timeOld + phase[2]));

  /*--- Angular velocity at the new time ---*/

  alphaDot[0] = -omega[0] * ampl[0] * cos(omega[0] * timeNew + phase[0]);
  alphaDot[1] = -omega[1] * ampl[1] * cos(omega[1] * timeNew + phase[1]);
  alphaDot[2] = -omega[2] * ampl[2] * cos(omega[2] * timeNew + phase[2]);

  if (rank == MASTER_NODE && iter == 0) {
    cout << " Pitching frequency: (" << omega[0] << ", " << omega[1];
    cout << ", " << omega[2] << ") rad/s." << endl;
    cout << " Pitching amplitude: (" << ampl[0] / deg2rad << ", ";
    cout << ampl[1] / deg2rad << ", " << ampl[2] / deg2rad;
    cout << ") degrees." << endl;
    cout << " Pitching phase lag: (" << phase[0] / deg2rad << ", ";
    cout << phase[1] / deg2rad << ", " << phase[2] / deg2rad;
    cout << ") degrees." << endl;
  }

  /*--- Store angles separately for clarity. Compute sines/cosines. ---*/

  cosTheta = cos(dtheta);
  cosPhi = cos(dphi);
  cosPsi = cos(dpsi);
  sinTheta = sin(dtheta);
  sinPhi = sin(dphi);
  sinPsi = sin(dpsi);

  /*--- Compute the rotation matrix. Note that the implicit
   ordering is rotation about the x-axis, y-axis, then z-axis. ---*/

  rotMatrix[0][0] = cosPhi * cosPsi;
  rotMatrix[1][0] = cosPhi * sinPsi;
  rotMatrix[2][0] = -sinPhi;

  rotMatrix[0][1] = sinTheta * sinPhi * cosPsi - cosTheta * sinPsi;
  rotMatrix[1][1] = sinTheta * sinPhi * sinPsi + cosTheta * cosPsi;
  rotMatrix[2][1] = sinTheta * cosPhi;

  rotMatrix[0][2] = cosTheta * sinPhi * cosPsi + sinTheta * sinPsi;
  rotMatrix[1][2] = cosTheta * sinPhi * sinPsi - sinTheta * cosPsi;
  rotMatrix[2][2] = cosTheta * cosPhi;

  /*--- Loop over and rotate each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);
    gridVel = geometry->nodes->GetGridVel(iPoint);

    /*--- Calculate non-dim. position from rotation center ---*/
    for (iDim = 0; iDim < nDim; iDim++) r[iDim] = (coord[iDim] - center[iDim]) / lref;
    if (nDim == 2) r[nDim] = 0.0;

    /*--- Compute transformed point coordinates ---*/
    rotCoord[0] = rotMatrix[0][0] * r[0] + rotMatrix[0][1] * r[1] + rotMatrix[0][2] * r[2];

    rotCoord[1] = rotMatrix[1][0] * r[0] + rotMatrix[1][1] * r[1] + rotMatrix[1][2] * r[2];

    rotCoord[2] = rotMatrix[2][0] * r[0] + rotMatrix[2][1] * r[1] + rotMatrix[2][2] * r[2];

    /*--- Cross Product of angular velocity and distance from center.
     Note that we have assumed the grid velocities have been set to
     an initial value in the plunging routine. ---*/

    newGridVel[0] = gridVel[0] + alphaDot[1] * rotCoord[2] - alphaDot[2] * rotCoord[1];
    newGridVel[1] = gridVel[1] + alphaDot[2] * rotCoord[0] - alphaDot[0] * rotCoord[2];
    if (nDim == 3) newGridVel[2] = gridVel[2] + alphaDot[0] * rotCoord[1] - alphaDot[1] * rotCoord[0];

    /*--- Store new node location & grid velocity. Add center location.
     Do not store the grid velocity if this is an adjoint calculation.---*/

    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, rotCoord[iDim] + center[iDim]);
      if (!adjoint) geometry->nodes->SetGridVel(iPoint, iDim, newGridVel[iDim]);
    }
  }

  /*--- For pitching we don't update the motion origin and moment reference origin. ---*/

  /*--- After moving all nodes, update geometry class ---*/

  UpdateDualGrid(geometry, config);
}

void CVolumetricMovement::RigidPlunging(CGeometry* geometry, CConfig* config, unsigned short iZone,
                                        unsigned long iter) {
  /*--- Local variables ---*/
  su2double deltaX[3], newCoord[3] = {0.0, 0.0, 0.0}, center[3], *coord, omega[3], ampl[3], lref;
  su2double *gridVel, newGridVel[3] = {0.0, 0.0, 0.0}, xDot[3];
  su2double deltaT, timeNew, timeOld;
  unsigned short iDim, nDim = geometry->GetnDim();
  unsigned long iPoint;
  bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());

  /*--- Retrieve values from the config file ---*/
  deltaT = config->GetDeltaUnstTimeND();
  lref = config->GetLengthRef();

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim);
    omega[iDim] = config->GetPlungingOmega(iDim) / config->GetOmegaRef();
    ampl[iDim] = config->GetPlungingAmpl(iDim) / lref;
  }

  /*--- Plunging frequency and amplitude from config. ---*/

  if (harmonicBalance) {
    /*--- period of oscillation & time interval using nTimeInstances ---*/
    su2double period = config->GetHarmonicBalancePeriod();
    period /= config->GetTimeRef();
    deltaT = period / (su2double)(config->GetnTimeInstances());
  }

  /*--- Compute delta time based on physical time step ---*/
  if (adjoint) {
    /*--- For the unsteady adjoint, we integrate backwards through
     physical time, so perform mesh motion in reverse. ---*/
    unsigned long nFlowIter = config->GetnTimeIter();
    unsigned long directIter = nFlowIter - iter - 1;
    timeNew = static_cast<su2double>(directIter) * deltaT;
    timeOld = timeNew;
    if (iter != 0) timeOld = (static_cast<su2double>(directIter) + 1.0) * deltaT;
  } else {
    /*--- Forward time for the direct problem ---*/
    timeNew = static_cast<su2double>(iter) * deltaT;
    if (harmonicBalance) {
      /*--- For harmonic balance, begin movement from the zero position ---*/
      timeOld = 0.0;
    } else {
      timeOld = timeNew;
      if (iter != 0) timeOld = (static_cast<su2double>(iter) - 1.0) * deltaT;
    }
  }

  /*--- Compute delta change in the position in the x, y, & z directions. ---*/
  deltaX[0] = -ampl[0] * (sin(omega[0] * timeNew) - sin(omega[0] * timeOld));
  deltaX[1] = -ampl[1] * (sin(omega[1] * timeNew) - sin(omega[1] * timeOld));
  deltaX[2] = -ampl[2] * (sin(omega[2] * timeNew) - sin(omega[2] * timeOld));

  /*--- Compute grid velocity due to plunge in the x, y, & z directions. ---*/
  xDot[0] = -ampl[0] * omega[0] * (cos(omega[0] * timeNew));
  xDot[1] = -ampl[1] * omega[1] * (cos(omega[1] * timeNew));
  xDot[2] = -ampl[2] * omega[2] * (cos(omega[2] * timeNew));

  if (rank == MASTER_NODE && iter == 0) {
    cout << " Plunging frequency: (" << omega[0] << ", " << omega[1];
    cout << ", " << omega[2] << ") rad/s." << endl;
    cout << " Plunging amplitude: (" << ampl[0] << ", ";
    cout << ampl[1] << ", " << ampl[2] << ") m." << endl;
  }

  /*--- Loop over and move each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);
    gridVel = geometry->nodes->GetGridVel(iPoint);

    /*--- Increment the node position using the delta values. ---*/
    for (iDim = 0; iDim < nDim; iDim++) newCoord[iDim] = coord[iDim] + deltaX[iDim];

    /*--- Cross Product of angular velocity and distance from center.
     Note that we have assumed the grid velocities have been set to
     an initial value in the plunging routine. ---*/

    newGridVel[0] = gridVel[0] + xDot[0];
    newGridVel[1] = gridVel[1] + xDot[1];
    if (nDim == 3) newGridVel[2] = gridVel[2] + xDot[2];

    /*--- Store new node location & grid velocity. Do not store the grid
     velocity if this is an adjoint calculation. ---*/

    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, newCoord[iDim]);
      if (!adjoint) geometry->nodes->SetGridVel(iPoint, iDim, newGridVel[iDim]);
    }
  }

  /*--- Set the mesh motion center to the new location after
   incrementing the position with the rigid translation. This
   new location will be used for subsequent pitching/rotation.---*/

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim) + deltaX[iDim];
  }
  config->SetMotionOrigin(center);

  /*--- As the body origin may have moved, print it to the console ---*/

  //  if (rank == MASTER_NODE) {
  //    cout << " Body origin: (" << center[0]+deltaX[0];
  //    cout << ", " << center[1]+deltaX[1] << ", " << center[2]+deltaX[2];
  //    cout << ")." << endl;
  //  }

  /*--- Set the moment computation center to the new location after
   incrementing the position with the plunging. ---*/

  for (unsigned short jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    center[0] = config->GetRefOriginMomentX(jMarker) + deltaX[0];
    center[1] = config->GetRefOriginMomentY(jMarker) + deltaX[1];
    center[2] = config->GetRefOriginMomentZ(jMarker) + deltaX[2];
    config->SetRefOriginMomentX(jMarker, center[0]);
    config->SetRefOriginMomentY(jMarker, center[1]);
    config->SetRefOriginMomentZ(jMarker, center[2]);
  }

  /*--- After moving all nodes, update geometry class ---*/

  UpdateDualGrid(geometry, config);
}

void CVolumetricMovement::RigidTranslation(CGeometry* geometry, CConfig* config, unsigned short iZone,
                                           unsigned long iter) {
  /*--- Local variables ---*/
  su2double deltaX[3], newCoord[3] = {0.0, 0.0, 0.0}, center[3], *coord;
  su2double xDot[3];
  su2double deltaT, timeNew, timeOld;
  unsigned short iDim, nDim = geometry->GetnDim();
  unsigned long iPoint;
  bool harmonicBalance = (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
  bool adjoint = (config->GetContinuousAdjoint() || config->GetDiscreteAdjoint());

  /*--- Retrieve values from the config file ---*/
  deltaT = config->GetDeltaUnstTimeND();

  /*--- Get motion center and translation rates from config ---*/

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim);
    xDot[iDim] = config->GetTranslationRate(iDim);
  }

  if (harmonicBalance) {
    /*--- period of oscillation & time interval using nTimeInstances ---*/
    su2double period = config->GetHarmonicBalancePeriod();
    period /= config->GetTimeRef();
    deltaT = period / (su2double)(config->GetnTimeInstances());
  }

  /*--- Compute delta time based on physical time step ---*/
  if (adjoint) {
    /*--- For the unsteady adjoint, we integrate backwards through
     physical time, so perform mesh motion in reverse. ---*/
    unsigned long nFlowIter = config->GetnTimeIter();
    unsigned long directIter = nFlowIter - iter - 1;
    timeNew = static_cast<su2double>(directIter) * deltaT;
    timeOld = timeNew;
    if (iter != 0) timeOld = (static_cast<su2double>(directIter) + 1.0) * deltaT;
  } else {
    /*--- Forward time for the direct problem ---*/
    timeNew = static_cast<su2double>(iter) * deltaT;
    if (harmonicBalance) {
      /*--- For harmonic balance, begin movement from the zero position ---*/
      timeOld = 0.0;
    } else {
      timeOld = timeNew;
      if (iter != 0) timeOld = (static_cast<su2double>(iter) - 1.0) * deltaT;
    }
  }

  /*--- Compute delta change in the position in the x, y, & z directions. ---*/
  deltaX[0] = xDot[0] * (timeNew - timeOld);
  deltaX[1] = xDot[1] * (timeNew - timeOld);
  deltaX[2] = xDot[2] * (timeNew - timeOld);

  if (rank == MASTER_NODE) {
    cout << " New physical time: " << timeNew << " seconds." << endl;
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

  /*--- Loop over and move each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);

    /*--- Increment the node position using the delta values. ---*/
    for (iDim = 0; iDim < nDim; iDim++) newCoord[iDim] = coord[iDim] + deltaX[iDim];

    /*--- Store new node location & grid velocity. Do not store the grid
     velocity if this is an adjoint calculation. ---*/

    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, newCoord[iDim]);
      if (!adjoint) geometry->nodes->SetGridVel(iPoint, iDim, xDot[iDim]);
    }
  }

  /*--- Set the mesh motion center to the new location after
   incrementing the position with the rigid translation. This
   new location will be used for subsequent pitching/rotation.---*/

  for (iDim = 0; iDim < 3; iDim++) {
    center[iDim] = config->GetMotionOrigin(iDim) + deltaX[iDim];
  }
  config->SetMotionOrigin(center);

  /*--- Set the moment computation center to the new location after
   incrementing the position with the translation. ---*/

  for (unsigned short jMarker = 0; jMarker < config->GetnMarkerMonitoring(); jMarker++) {
    center[0] = config->GetRefOriginMomentX(jMarker) + deltaX[0];
    center[1] = config->GetRefOriginMomentY(jMarker) + deltaX[1];
    center[2] = config->GetRefOriginMomentZ(jMarker) + deltaX[2];
    config->SetRefOriginMomentX(jMarker, center[0]);
    config->SetRefOriginMomentY(jMarker, center[1]);
    config->SetRefOriginMomentZ(jMarker, center[2]);
  }

  /*--- After moving all nodes, update geometry class ---*/

  UpdateDualGrid(geometry, config);
}

void CVolumetricMovement::SetVolumeScaling(CGeometry* geometry, CConfig* config, bool updateGeo) {
  unsigned short iDim;
  unsigned long iPoint;
  su2double newCoord[3] = {0.0, 0.0, 0.0}, *coord;

  /*--- The scaling factor is the only input to this option. Currently,
   the mesh must be scaled the same amount in all three directions. ---*/

  su2double scale = config->GetDVValue(0) * config->GetOptRelaxFactor();

  if (rank == MASTER_NODE) {
    cout << "Scaling the mesh by a constant factor of " << scale << "." << endl;
  }

  /*--- Loop over and move each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);

    /*--- scale the node position by the specified factor. ---*/
    for (iDim = 0; iDim < nDim; iDim++) newCoord[iDim] = scale * coord[iDim];

    /*--- Store the new node location. ---*/
    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, newCoord[iDim]);
    }
  }

  /*--- After moving all nodes, update geometry class ---*/
  if (updateGeo) UpdateDualGrid(geometry, config);
}

void CVolumetricMovement::SetVolumeTranslation(CGeometry* geometry, CConfig* config, bool updateGeo) {
  unsigned short iDim;
  unsigned long iPoint;
  su2double *coord, deltaX[3] = {0.0, 0.0, 0.0}, newCoord[3] = {0.0, 0.0, 0.0};
  su2double scale = config->GetOptRelaxFactor();

  /*--- Get the unit vector and magnitude of displacement. Note that we
   assume this is the first DV entry since it is for mesh translation.
   Create the displacement vector from the magnitude and direction. ---*/

  su2double ampl = config->GetDVValue(0) * scale;
  su2double length = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    deltaX[iDim] = config->GetParamDV(0, iDim);
    length += deltaX[iDim] * deltaX[iDim];
  }
  length = sqrt(length);
  for (iDim = 0; iDim < nDim; iDim++) deltaX[iDim] = ampl * deltaX[iDim] / length;
  if (rank == MASTER_NODE) {
    cout << "Translational displacement: (" << deltaX[0] << ", ";
    cout << deltaX[1] << ", " << deltaX[2] << ")." << endl;
  }

  /*--- Loop over and move each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);

    /*--- Increment the node position using the delta values. ---*/
    for (iDim = 0; iDim < nDim; iDim++) newCoord[iDim] = coord[iDim] + deltaX[iDim];

    /*--- Store new node location. ---*/
    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, newCoord[iDim]);
    }
  }

  /*--- After moving all nodes, update geometry class ---*/
  if (updateGeo) UpdateDualGrid(geometry, config);
}

void CVolumetricMovement::SetVolumeRotation(CGeometry* geometry, CConfig* config, bool updateGeo) {
  unsigned short iDim;
  unsigned long iPoint;
  su2double x, y, z;
  su2double *coord, deltaX[3] = {0.0, 0.0, 0.0}, newCoord[3] = {0.0, 0.0, 0.0};
  su2double scale = config->GetOptRelaxFactor();

  /*--- xyz-coordinates of a point on the line of rotation. */
  su2double a = config->GetParamDV(0, 0);
  su2double b = config->GetParamDV(0, 1);
  su2double c = 0.0;
  if (geometry->GetnDim() == 3) c = config->GetParamDV(0, 2);

  /*--- xyz-coordinate of the line's direction vector. ---*/
  su2double u = config->GetParamDV(0, 3) - config->GetParamDV(0, 0);
  su2double v = config->GetParamDV(0, 4) - config->GetParamDV(0, 1);
  su2double w = 1.0;
  if (geometry->GetnDim() == 3) w = config->GetParamDV(0, 5) - config->GetParamDV(0, 2);

  /*--- The angle of rotation. ---*/
  su2double theta = config->GetDVValue(0) * scale * PI_NUMBER / 180.0;

  /*--- Print to the console. ---*/
  if (rank == MASTER_NODE) {
    cout << "Rotation axis vector: (" << u << ", ";
    cout << v << ", " << w << ")." << endl;
    cout << "Angle of rotation: " << config->GetDVValue(0) * scale;
    cout << " degrees." << endl;
  }

  /*--- Intermediate values used in computations. ---*/
  su2double u2 = u * u;
  su2double v2 = v * v;
  su2double w2 = w * w;
  su2double cosT = cos(theta);
  su2double sinT = sin(theta);
  su2double l2 = u2 + v2 + w2;
  su2double l = sqrt(l2);

  /*--- Loop over and move each node in the volume mesh ---*/
  for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
    /*--- Coordinates of the current point ---*/
    coord = geometry->nodes->GetCoord(iPoint);

    /*--- Displacement for this point due to the rotation. ---*/
    x = coord[0];
    y = coord[1];
    z = 0.0;
    if (geometry->GetnDim() == 3) z = coord[2];

    deltaX[0] = a * (v2 + w2) + u * (-b * v - c * w + u * x + v * y + w * z) +
                (-a * (v2 + w2) + u * (b * v + c * w - v * y - w * z) + (v2 + w2) * x) * cosT +
                l * (-c * v + b * w - w * y + v * z) * sinT;
    deltaX[0] = deltaX[0] / l2 - x;

    deltaX[1] = b * (u2 + w2) + v * (-a * u - c * w + u * x + v * y + w * z) +
                (-b * (u2 + w2) + v * (a * u + c * w - u * x - w * z) + (u2 + w2) * y) * cosT +
                l * (c * u - a * w + w * x - u * z) * sinT;
    deltaX[1] = deltaX[1] / l2 - y;

    deltaX[2] = c * (u2 + v2) + w * (-a * u - b * v + u * x + v * y + w * z) +
                (-c * (u2 + v2) + w * (a * u + b * v - u * x - v * y) + (u2 + v2) * z) * cosT +
                l * (-b * u + a * v - v * x + u * y) * sinT;
    if (geometry->GetnDim() == 3)
      deltaX[2] = deltaX[2] / l2 - z;
    else
      deltaX[2] = 0.0;

    /*--- Increment the node position using the delta values. ---*/
    for (iDim = 0; iDim < nDim; iDim++) newCoord[iDim] = coord[iDim] + deltaX[iDim];

    /*--- Store new node location. ---*/
    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->nodes->SetCoord(iPoint, iDim, newCoord[iDim]);
    }
  }

  /*--- After moving all nodes, update geometry class ---*/
  if (updateGeo) UpdateDualGrid(geometry, config);
}
