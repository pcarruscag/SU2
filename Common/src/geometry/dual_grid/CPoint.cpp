/*!
 * \file CPoint.cpp
 * \brief Main classes for defining the points of the dual grid
 * \author F. Palacios, T. Economon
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

#include <climits>
#include "../../../include/geometry/dual_grid/CPoint.hpp"
#include "../../../include/CConfig.hpp"
#include "../../../include/parallelization/omp_structure.hpp"

CPoint::CPoint(unsigned long npoint, unsigned long ndim) : nDim(ndim) { MinimalAllocation(npoint); }

void CPoint::MinimalAllocation(unsigned long npoint) {
  /*--- Global index a parallel simulation. ---*/
  globalIndex.resize(npoint) = 0;

  /*--- Set the color for mesh partitioning. ---*/
  color.resize(npoint) = 0;

  /*--- Coordinates. ---*/
  coord.resize(npoint, nDim) = su2double(0.0);
}

CPoint::CPoint(unsigned long npoint, unsigned long ndim, unsigned short imesh, const CConfig* config) : nDim(ndim) {
  MinimalAllocation(npoint);

  FullAllocation(imesh, config);
}

void CPoint::FullAllocation(unsigned short imesh, const CConfig* config) {
  const auto npoint = globalIndex.size();

  /*--- Volumes ---*/

  volume.resize(npoint) = su2double(0.0);
  periodicVolume.resize(npoint) = su2double(0.0);

  if (config->GetTimeMarching() != TimeMarching::STEADY) {
    volumeN.resize(npoint) = su2double(0.0);
    volumeNM1.resize(npoint) = su2double(0.0);
    if (config->GetDynamicGrid() && config->GetDiscreteAdjoint()) {
      volumeOld.resize(npoint) = su2double(0.0);
      volumeNOld.resize(npoint) = su2double(0.0);
      volumeNM1Old.resize(npoint) = su2double(0.0);
    }
  }

  if (config->GetDiscreteAdjoint()) {
    adInputIndex.resize(npoint, nDim) = AD::GetPassiveIndex();
    adOutputIndex.resize(npoint, nDim) = AD::GetPassiveIndex();
  }

  /*--- Multigrid structures. ---*/
  if (config->GetnMGLevels() > 0) {
    parentCV.resize(npoint) = numeric_limits<unsigned long>::max();
    agglomerate.resize(npoint) = false;
    agglomerateIndirect.resize(npoint) = false;
    /*--- The finest grid does not have children CV's. ---*/
    if (imesh != MESH_0) {
      nChildrenCV.resize(npoint) = 0;
      childrenCV.resize(npoint);
    }
  }

  /*--- Identify boundaries, physical boundaries (not send-receive condition), detect if
   *    an element belong to the domain or it must be computed with other processor. ---*/
  domain.resize(npoint) = true;
  boundary.resize(npoint) = false;
  solidBoundary.resize(npoint) = false;
  viscousBoundary.resize(npoint) = false;
  physicalBoundary.resize(npoint) = false;
  periodicBoundary.resize(npoint) = false;

  vertex.resize(npoint);

  /*--- Storage of grid velocities for dynamic meshes. ---*/

  if (config->GetDynamicGrid()) {
    gridVel.resize(npoint, nDim) = su2double(0.0);

    /*--- Grid velocity gradients are needed for the continuous adjoint. ---*/
    if (config->GetContinuousAdjoint()) gridVelGrad.resize(npoint, nDim, nDim, 0.0);

    /*--- Structures for storing old node coordinates for computing grid
     *    velocities via finite differencing with dynamically deforming meshes. ---*/
    /*--- In the case of CMeshSolver, these coordinates are stored as solutions to the mesh problem. ---*/
    if (config->GetGridMovement() && (config->GetTimeMarching() != TimeMarching::STEADY)) {
      coordN.resize(npoint, nDim) = su2double(0.0);
      coordP1.resize(npoint, nDim) = su2double(0.0);
      coordN1.resize(npoint, nDim) = su2double(0.0);
      if (coordOld.empty()) coordOld.resize(npoint, nDim) = su2double(0.0);
    }
  }

  /*--- Other geometric properties of the CV's required by numerical methods. ---*/
  nNeighbor.resize(npoint) = 0;
  maxLength.resize(npoint) = su2double(0.0);
  curvature.resize(npoint) = su2double(0.0);

  wallDistance.resize(npoint) = su2double(0.0);
  closestWallRank.resize(npoint) = -1;
  closestWallZone.resize(npoint) = numeric_limits<unsigned short>::max();
  closestWallMarker = closestWallZone;
  closestWallElem.resize(npoint) = numeric_limits<unsigned long>::max();

  roughnessHeight.resize(npoint) = su2double(0.0);
  sharpEdgeDistance.resize(npoint) = su2double(0.0);
}

void CPoint::SetElems(const vector<vector<long> >& elemsMatrix) { elem = CCompressedSparsePatternL(elemsMatrix); }

void CPoint::SetPoints(const vector<vector<unsigned long> >& pointsMatrix) {
  point = CCompressedSparsePatternUL(pointsMatrix);
  edge = CCompressedSparsePatternL(point.OuterPtr(), point.OuterPtr() + point.GetOuterSize() + 1, long(-1));
}

void CPoint::SetVolumeN() {
  assert(volumeN.size() == volume.size());
  ParallelCopy(volume.size(), volume.data(), volumeN.data());
}

void CPoint::SetVolumeNM1() {
  assert(volumeNM1.size() == volumeN.size());
  ParallelCopy(volumeN.size(), volumeN.data(), volumeNM1.data());
}

void CPoint::SetVolumeOld() {
  assert(volumeOld.size() == volume.size());
  ParallelCopy(volume.size(), volume.data(), volumeOld.data());
}

void CPoint::SetVolumeNOld() {
  assert(volumeNOld.size() == volumeN.size());
  ParallelCopy(volumeN.size(), volumeN.data(), volumeNOld.data());
}

void CPoint::SetVolumeNM1Old() {
  assert(volumeNM1Old.size() == volumeNM1.size());
  ParallelCopy(volumeNM1.size(), volumeNM1.data(), volumeNM1Old.data());
}

void CPoint::SetVolumeNFromOldnM1() {
  assert(volumeN.size() == volumeNM1Old.size());
  ParallelCopy(volumeNM1Old.size(), volumeNM1Old.data(), volumeN.data());
}

void CPoint::SetVolumeFromOldn() {
  assert(volume.size() == volumeNOld.size());
  ParallelCopy(volumeNOld.size(), volumeNOld.data(), volume.data());
}

void CPoint::SetCoordN() {
  assert(coordN.size() == coord.size());
  ParallelCopy(coord.size(), coord.data(), coordN.data());
}

void CPoint::SetCoordN1() {
  assert(coordN1.size() == coordN.size());
  ParallelCopy(coordN.size(), coordN.data(), coordN1.data());
}

void CPoint::SetCoordOld() {
  assert(coordOld.size() == coord.size());
  ParallelCopy(coord.size(), coord.data(), coordOld.data());
}
