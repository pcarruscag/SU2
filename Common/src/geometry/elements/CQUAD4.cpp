/*!
 * \file CQUAD4.cpp
 * \brief Definition of the 4-node quadrilateral element with 4 Gauss points.
 * \author R. Sanchez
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

#include "../../../include/geometry/elements/CElement.hpp"

CQUAD4::CQUAD4() : CElementWithKnownSizes<NGAUSS, NNODE, NDIM>() {
  /*--- Gauss coordinates and weights ---*/

  su2double oneOnSqrt3 = 0.577350269189626;

  gaussCoord[0][0] = -oneOnSqrt3;
  gaussCoord[0][1] = -oneOnSqrt3;
  gaussWeight(0) = 1.0;
  gaussCoord[1][0] = oneOnSqrt3;
  gaussCoord[1][1] = -oneOnSqrt3;
  gaussWeight(1) = 1.0;
  gaussCoord[2][0] = oneOnSqrt3;
  gaussCoord[2][1] = oneOnSqrt3;
  gaussWeight(2) = 1.0;
  gaussCoord[3][0] = -oneOnSqrt3;
  gaussCoord[3][1] = oneOnSqrt3;
  gaussWeight(3) = 1.0;

  /*--- Store the values of the shape functions and their derivatives ---*/

  unsigned short iNode, iGauss, jGauss;
  su2double xi, eta;

  for (iGauss = 0; iGauss < NGAUSS; iGauss++) {
    xi = gaussCoord[iGauss][0];
    eta = gaussCoord[iGauss][1];

    su2double ni[4] = {0.0};
    ShapeFunctions(xi, eta, ni);

    for (jGauss = 0; jGauss < NGAUSS; jGauss++) gaussPoint[iGauss].SetNi(ni[jGauss], jGauss);

    /*--- dN/d xi, dN/d eta ---*/

    ShapeFunctionJacobian(xi, eta, dNiXj[iGauss]);
  }

  /*--- Store the extrapolation functions (used to compute nodal stresses) ---*/

  su2double extrapCoord[4][2], sqrt3 = 1.732050807568877;

  extrapCoord[0][0] = -sqrt3;
  extrapCoord[0][1] = -sqrt3;
  extrapCoord[1][0] = sqrt3;
  extrapCoord[1][1] = -sqrt3;
  extrapCoord[2][0] = sqrt3;
  extrapCoord[2][1] = sqrt3;
  extrapCoord[3][0] = -sqrt3;
  extrapCoord[3][1] = sqrt3;

  for (iNode = 0; iNode < NNODE; iNode++) {
    xi = extrapCoord[iNode][0];
    eta = extrapCoord[iNode][1];

    nodalExtrap[iNode][0] = 0.25 * (1.0 - xi) * (1.0 - eta);
    nodalExtrap[iNode][1] = 0.25 * (1.0 + xi) * (1.0 - eta);
    nodalExtrap[iNode][2] = 0.25 * (1.0 + xi) * (1.0 + eta);
    nodalExtrap[iNode][3] = 0.25 * (1.0 - xi) * (1.0 + eta);
  }
}

su2double CQUAD4::ComputeArea(const FrameType mode) const {
  unsigned short iDim;
  su2double a[2] = {0.0, 0.0}, b[2] = {0.0, 0.0};
  su2double area = 0.0;

  /*--- Select the appropriate source for the nodal coordinates depending on the frame requested
        for the gradient computation, REFERENCE (undeformed) or CURRENT (deformed)---*/
  const su2activematrix& coord = (mode == REFERENCE) ? refCoord : currentCoord;

  for (iDim = 0; iDim < NDIM; iDim++) {
    a[iDim] = coord[0][iDim] - coord[2][iDim];
    b[iDim] = coord[1][iDim] - coord[2][iDim];
  }

  area = 0.5 * fabs(a[0] * b[1] - a[1] * b[0]);

  for (iDim = 0; iDim < NDIM; iDim++) {
    a[iDim] = coord[0][iDim] - coord[3][iDim];
    b[iDim] = coord[2][iDim] - coord[3][iDim];
  }

  area += 0.5 * fabs(a[0] * b[1] - a[1] * b[0]);

  return area;
}
