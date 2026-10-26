/*!
 * \file CVertex.cpp
 * \brief Main classes for defining the vertices of the dual grid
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

#include "../../../include/geometry/dual_grid/CVertex.hpp"
#include "../../../include/toolboxes/geometry_toolbox.hpp"

using namespace GeometryToolbox;

CVertex::CVertex(unsigned long point, unsigned short valNDim) : CDualGrid(valNDim) { nodes[0] = point; }

void CVertex::SetNodesCoord(const su2double* coordEdgeCG, const su2double* coordFaceElemCG,
                            const su2double* coordElemCG) {
  constexpr unsigned long nDim = 3;
  su2double vecA[nDim] = {0.0}, vecB[nDim] = {0.0}, dimNormal[nDim];

  Distance(nDim, coordElemCG, coordEdgeCG, vecA);
  Distance(nDim, coordFaceElemCG, coordEdgeCG, vecB);

  CrossProduct(vecA, vecB, dimNormal);

  for (auto iDim = 0ul; iDim < nDim; ++iDim) normal[iDim] += 0.5 * dimNormal[iDim];
}

void CVertex::SetNodesCoord(const su2double* coordEdgeCG, const su2double* coordElemCG) {
  normal[0] += coordElemCG[1] - coordEdgeCG[1];
  normal[1] -= coordElemCG[0] - coordEdgeCG[0];
}
