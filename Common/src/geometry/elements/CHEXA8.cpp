/*!
 * \file CHEXA8.cpp
 * \brief Definition of 8-node hexa element with 8 Gauss points.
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

CHEXA8::CHEXA8() : CElementWithKnownSizes<NGAUSS, NNODE, NDIM>() {
  /*--- Gauss coordinates and weights ---*/

  su2double oneOnSqrt3 = 0.577350269189626;

  gaussCoord[0][0] = -oneOnSqrt3;
  gaussCoord[0][1] = -oneOnSqrt3;
  gaussCoord[0][2] = -oneOnSqrt3;
  gaussWeight(0) = 1.0;
  gaussCoord[1][0] = oneOnSqrt3;
  gaussCoord[1][1] = -oneOnSqrt3;
  gaussCoord[1][2] = -oneOnSqrt3;
  gaussWeight(1) = 1.0;
  gaussCoord[2][0] = oneOnSqrt3;
  gaussCoord[2][1] = oneOnSqrt3;
  gaussCoord[2][2] = -oneOnSqrt3;
  gaussWeight(2) = 1.0;
  gaussCoord[3][0] = -oneOnSqrt3;
  gaussCoord[3][1] = oneOnSqrt3;
  gaussCoord[3][2] = -oneOnSqrt3;
  gaussWeight(3) = 1.0;
  gaussCoord[4][0] = -oneOnSqrt3;
  gaussCoord[4][1] = -oneOnSqrt3;
  gaussCoord[4][2] = oneOnSqrt3;
  gaussWeight(4) = 1.0;
  gaussCoord[5][0] = oneOnSqrt3;
  gaussCoord[5][1] = -oneOnSqrt3;
  gaussCoord[5][2] = oneOnSqrt3;
  gaussWeight(5) = 1.0;
  gaussCoord[6][0] = oneOnSqrt3;
  gaussCoord[6][1] = oneOnSqrt3;
  gaussCoord[6][2] = oneOnSqrt3;
  gaussWeight(6) = 1.0;
  gaussCoord[7][0] = -oneOnSqrt3;
  gaussCoord[7][1] = oneOnSqrt3;
  gaussCoord[7][2] = oneOnSqrt3;
  gaussWeight(7) = 1.0;

  /*--- Store the values of the shape functions and their derivatives ---*/

  unsigned short iNode, iGauss;
  su2double xi, eta, zeta, valNi;

  for (iGauss = 0; iGauss < NGAUSS; iGauss++) {
    xi = gaussCoord[iGauss][0];
    eta = gaussCoord[iGauss][1];
    zeta = gaussCoord[iGauss][2];

    valNi = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 0);
    valNi = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 1);
    valNi = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 2);
    valNi = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 3);
    valNi = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 + zeta);
    gaussPoint[iGauss].SetNi(valNi, 4);
    valNi = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 + zeta);
    gaussPoint[iGauss].SetNi(valNi, 5);
    valNi = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 + zeta);
    gaussPoint[iGauss].SetNi(valNi, 6);
    valNi = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 + zeta);
    gaussPoint[iGauss].SetNi(valNi, 7);

    /*--- dN/d xi ---*/

    dNiXj[iGauss][0][0] = -0.125 * (1.0 - eta) * (1.0 - zeta);
    dNiXj[iGauss][1][0] = 0.125 * (1.0 - eta) * (1.0 - zeta);
    dNiXj[iGauss][2][0] = 0.125 * (1.0 + eta) * (1.0 - zeta);
    dNiXj[iGauss][3][0] = -0.125 * (1.0 + eta) * (1.0 - zeta);
    dNiXj[iGauss][4][0] = -0.125 * (1.0 - eta) * (1.0 + zeta);
    dNiXj[iGauss][5][0] = 0.125 * (1.0 - eta) * (1.0 + zeta);
    dNiXj[iGauss][6][0] = 0.125 * (1.0 + eta) * (1.0 + zeta);
    dNiXj[iGauss][7][0] = -0.125 * (1.0 + eta) * (1.0 + zeta);

    /*--- dN/d eta ---*/

    dNiXj[iGauss][0][1] = -0.125 * (1.0 - xi) * (1.0 - zeta);
    dNiXj[iGauss][1][1] = -0.125 * (1.0 + xi) * (1.0 - zeta);
    dNiXj[iGauss][2][1] = 0.125 * (1.0 + xi) * (1.0 - zeta);
    dNiXj[iGauss][3][1] = 0.125 * (1.0 - xi) * (1.0 - zeta);
    dNiXj[iGauss][4][1] = -0.125 * (1.0 - xi) * (1.0 + zeta);
    dNiXj[iGauss][5][1] = -0.125 * (1.0 + xi) * (1.0 + zeta);
    dNiXj[iGauss][6][1] = 0.125 * (1.0 + xi) * (1.0 + zeta);
    dNiXj[iGauss][7][1] = 0.125 * (1.0 - xi) * (1.0 + zeta);

    /*--- dN/d zeta ---*/

    dNiXj[iGauss][0][2] = -0.125 * (1.0 - xi) * (1.0 - eta);
    dNiXj[iGauss][1][2] = -0.125 * (1.0 + xi) * (1.0 - eta);
    dNiXj[iGauss][2][2] = -0.125 * (1.0 + xi) * (1.0 + eta);
    dNiXj[iGauss][3][2] = -0.125 * (1.0 - xi) * (1.0 + eta);
    dNiXj[iGauss][4][2] = 0.125 * (1.0 - xi) * (1.0 - eta);
    dNiXj[iGauss][5][2] = 0.125 * (1.0 + xi) * (1.0 - eta);
    dNiXj[iGauss][6][2] = 0.125 * (1.0 + xi) * (1.0 + eta);
    dNiXj[iGauss][7][2] = 0.125 * (1.0 - xi) * (1.0 + eta);
  }

  /*--- Store the extrapolation functions ---*/

  su2double extrapCoord[8][3], sqrt3 = 1.732050807568877;

  extrapCoord[0][0] = -sqrt3;
  extrapCoord[0][1] = -sqrt3;
  extrapCoord[0][2] = -sqrt3;
  extrapCoord[1][0] = sqrt3;
  extrapCoord[1][1] = -sqrt3;
  extrapCoord[1][2] = -sqrt3;
  extrapCoord[2][0] = sqrt3;
  extrapCoord[2][1] = sqrt3;
  extrapCoord[2][2] = -sqrt3;
  extrapCoord[3][0] = -sqrt3;
  extrapCoord[3][1] = sqrt3;
  extrapCoord[3][2] = -sqrt3;
  extrapCoord[4][0] = -sqrt3;
  extrapCoord[4][1] = -sqrt3;
  extrapCoord[4][2] = sqrt3;
  extrapCoord[5][0] = sqrt3;
  extrapCoord[5][1] = -sqrt3;
  extrapCoord[5][2] = sqrt3;
  extrapCoord[6][0] = sqrt3;
  extrapCoord[6][1] = sqrt3;
  extrapCoord[6][2] = sqrt3;
  extrapCoord[7][0] = -sqrt3;
  extrapCoord[7][1] = sqrt3;
  extrapCoord[7][2] = sqrt3;

  for (iNode = 0; iNode < NNODE; iNode++) {
    xi = extrapCoord[iNode][0];
    eta = extrapCoord[iNode][1];
    zeta = extrapCoord[iNode][2];

    nodalExtrap[iNode][0] = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 - zeta);
    nodalExtrap[iNode][1] = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 - zeta);
    nodalExtrap[iNode][2] = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 - zeta);
    nodalExtrap[iNode][3] = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 - zeta);
    nodalExtrap[iNode][4] = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 + zeta);
    nodalExtrap[iNode][5] = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 + zeta);
    nodalExtrap[iNode][6] = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 + zeta);
    nodalExtrap[iNode][7] = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 + zeta);
  }
}

su2double CHEXA8::ComputeVolume(const FrameType mode) const {
  unsigned short iDim;
  su2double r1[3] = {0.0, 0.0, 0.0}, r2[3] = {0.0, 0.0, 0.0}, r3[3] = {0.0, 0.0, 0.0},
            crossProduct[3] = {0.0, 0.0, 0.0};
  su2double volume = 0.0;

  /*--- Select the appropriate source for the nodal coordinates depending on the frame requested
        for the gradient computation, REFERENCE (undeformed) or CURRENT (deformed)---*/
  const su2activematrix& coord = (mode == REFERENCE) ? refCoord : currentCoord;

  for (iDim = 0; iDim < NDIM; iDim++) {
    r1[iDim] = coord[1][iDim] - coord[0][iDim];
    r2[iDim] = coord[2][iDim] - coord[0][iDim];
    r3[iDim] = coord[5][iDim] - coord[0][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume = fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  for (iDim = 0; iDim < NDIM; iDim++) {
    r1[iDim] = coord[2][iDim] - coord[0][iDim];
    r2[iDim] = coord[7][iDim] - coord[0][iDim];
    r3[iDim] = coord[5][iDim] - coord[0][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  for (iDim = 0; iDim < NDIM; iDim++) {
    r1[iDim] = coord[2][iDim] - coord[0][iDim];
    r2[iDim] = coord[3][iDim] - coord[0][iDim];
    r3[iDim] = coord[7][iDim] - coord[0][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  for (iDim = 0; iDim < NDIM; iDim++) {
    r1[iDim] = coord[5][iDim] - coord[0][iDim];
    r2[iDim] = coord[7][iDim] - coord[0][iDim];
    r3[iDim] = coord[4][iDim] - coord[0][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  for (iDim = 0; iDim < NDIM; iDim++) {
    r1[iDim] = coord[7][iDim] - coord[2][iDim];
    r2[iDim] = coord[5][iDim] - coord[2][iDim];
    r3[iDim] = coord[6][iDim] - coord[2][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  return volume;
}
