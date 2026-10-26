/*!
 * \file CEdge.cpp
 * \brief Implementation of the edge class.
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

#include "../../../include/geometry/dual_grid/CEdge.hpp"
#include "../../../include/toolboxes/geometry_toolbox.hpp"
#include "../../../include/parallelization/omp_structure.hpp"

using namespace GeometryToolbox;

CEdge::CEdge(unsigned long valNEdge, unsigned long nDim)
    : nEdge(valNEdge), nEdgeSIMD(NextMultiple(valNEdge, simd::PreferredLen<su2double>())) {
  /*--- Allocate with padding. ---*/
  nodes.resize(nEdgeSIMD, 2) = 0;
  normal.resize(nEdgeSIMD, nDim) = su2double(0.0);
}

void CEdge::SetZeroValues() { normal = su2double(0.0); }

su2double CEdge::GetVolume(const su2double* coordEdgeCG, const su2double* coordFaceElemCG, const su2double* coordElemCG,
                           const su2double* coordPoint) {
  constexpr unsigned long nDim = 3;

  su2double vecA[nDim] = {0.0}, vecB[nDim] = {0.0}, vecC[nDim] = {0.0}, vecD[nDim] = {0.0};

  Distance(nDim, coordEdgeCG, coordPoint, vecA);
  Distance(nDim, coordFaceElemCG, coordPoint, vecB);
  Distance(nDim, coordElemCG, coordPoint, vecC);

  CrossProduct(vecA, vecB, vecD);

  return fabs(DotProduct(nDim, vecC, vecD)) / 6.0;
}

su2double CEdge::GetVolume(const su2double* coordEdgeCG, const su2double* coordElemCG, const su2double* coordPoint) {
  constexpr unsigned long nDim = 2;

  su2double vecA[nDim] = {0.0}, vecB[nDim] = {0.0};

  Distance(nDim, coordElemCG, coordPoint, vecA);
  Distance(nDim, coordEdgeCG, coordPoint, vecB);

  return 0.5 * fabs(vecA[0] * vecB[1] - vecA[1] * vecB[0]);
}

void CEdge::SetNodesCoord(unsigned long iEdge, const su2double* coordEdgeCG, const su2double* coordFaceElemCG,
                          const su2double* coordElemCG) {
  constexpr unsigned long nDim = 3;

  su2double vecA[nDim] = {0.0}, vecB[nDim] = {0.0}, dimNormal[nDim];

  Distance(nDim, coordElemCG, coordEdgeCG, vecA);
  Distance(nDim, coordFaceElemCG, coordEdgeCG, vecB);

  CrossProduct(vecA, vecB, dimNormal);

  for (auto iDim = 0ul; iDim < nDim; ++iDim) normal(iEdge, iDim) += 0.5 * dimNormal[iDim];
}

void CEdge::SetNodesCoord(unsigned long iEdge, const su2double* coordEdgeCG, const su2double* coordElemCG) {
  normal(iEdge, 0) += coordElemCG[1] - coordEdgeCG[1];
  normal(iEdge, 1) -= coordElemCG[0] - coordEdgeCG[0];
}
