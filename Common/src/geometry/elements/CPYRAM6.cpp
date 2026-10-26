/*!
 * \file CPYRAM6.cpp
 * \brief Definition of 5-node pyramid element with 6 Gauss points.
 * \author T.Dick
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

CPYRAM6::CPYRAM6() : CElementWithKnownSizes<NGAUSS, NNODE, NDIM>() {
  /*--- Gauss coordinates and weights ---*/

  gaussCoord[0][0] = sqrt(4.0 / 27.0);
  gaussCoord[0][1] = sqrt(4.0 / 27.0);
  gaussCoord[0][2] = 1.0 / 6.0;
  gaussWeight(0) = 9.0 / 20.0;
  gaussCoord[0][0] = sqrt(4.0 / 27.0);
  gaussCoord[0][1] = sqrt(4.0 / 27.0);
  gaussCoord[0][2] = 1.0 / 6.0;
  gaussWeight(1) = 9.0 / 20.0;
  gaussCoord[0][0] = sqrt(4.0 / 27.0);
  gaussCoord[0][1] = sqrt(4.0 / 27.0);
  gaussCoord[0][2] = 1.0 / 6.0;
  gaussWeight(2) = 9.0 / 20.0;
  gaussCoord[0][0] = sqrt(4.0 / 27.0);
  gaussCoord[0][1] = sqrt(4.0 / 27.0);
  gaussCoord[0][2] = 1.0 / 6.0;
  gaussWeight(3) = 9.0 / 20.0;
  gaussCoord[4][0] = 0.0;
  gaussCoord[4][1] = 0.0;
  gaussCoord[4][2] = 0.5;
  gaussWeight(4) = 3.0 / 5.0;
  gaussCoord[5][0] = 0.0;
  gaussCoord[5][1] = 0.0;
  gaussCoord[5][2] = 0.25;
  gaussWeight(5) = -16.0 / 15.0;

  /*--- Store the values of the shape functions and their derivatives ---*/

  unsigned short iNode, iGauss;
  su2double xi, eta, zeta, valNi;

  for (iGauss = 0; iGauss < nGaussPoints; iGauss++) {
    xi = gaussCoord[iGauss][0];
    eta = gaussCoord[iGauss][1];
    zeta = gaussCoord[iGauss][2];

    valNi = 0.25 * (-xi + eta + zeta - 1.0) * (-xi - eta + zeta - 1.0) / (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 0);
    valNi = 0.25 * (-xi - eta + zeta - 1.0) * (xi - eta + zeta - 1.0) / (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 1);
    valNi = 0.25 * (xi + eta + zeta - 1.0) * (xi - eta + zeta - 1.0) / (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 2);
    valNi = 0.25 * (xi + eta + zeta - 1.0) * (-xi + eta + zeta - 1.0) / (1.0 - zeta);
    gaussPoint[iGauss].SetNi(valNi, 3);
    valNi = zeta;
    gaussPoint[iGauss].SetNi(valNi, 4);

    /*--- dN/d xi ---*/

    dNiXj[iGauss][0][0] = 0.5 * (zeta - xi - 1.0) / (zeta - 1.0);
    dNiXj[iGauss][1][0] = 0.5 * xi / (zeta - 1.0);
    dNiXj[iGauss][2][0] = 0.5 * (1.0 - zeta - xi) / (zeta - 1.0);
    dNiXj[iGauss][3][0] = dNiXj[iGauss][1][0];
    dNiXj[iGauss][4][0] = 0.0;

    /*--- dN/d eta ---*/

    dNiXj[iGauss][0][1] = 0.5 * eta / (zeta - 1.0);
    dNiXj[iGauss][1][1] = 0.5 * (zeta - eta - 1.0) / (zeta - 1.0);
    dNiXj[iGauss][2][1] = dNiXj[iGauss][0][1];
    dNiXj[iGauss][3][1] = 0.5 * (1.0 - zeta - eta) / (zeta - 1.0);
    dNiXj[iGauss][4][1] = 0.0;

    /*--- dN/d zeta ---*/

    dNiXj[iGauss][0][2] =
        0.25 * (-1.0 + 2.0 * zeta - zeta * zeta - eta * eta + xi * xi) / ((1.0 - zeta) * (1.0 - zeta));
    dNiXj[iGauss][1][2] =
        0.25 * (-1.0 + 2.0 * zeta - zeta * zeta + eta * eta - xi * xi) / ((1.0 - zeta) * (1.0 - zeta));
    dNiXj[iGauss][2][2] = dNiXj[iGauss][0][2];
    dNiXj[iGauss][3][2] = dNiXj[iGauss][1][2];
    dNiXj[iGauss][4][2] = 1.0;
  }

  /*--- Store the extrapolation functions ---*/

  su2double extrapCoord[5][3];

  extrapCoord[0][0] = 2.0;
  extrapCoord[0][1] = 0.0;
  extrapCoord[0][2] = -0.316397779494322;
  extrapCoord[1][0] = 0.0;
  extrapCoord[1][1] = 2.0;
  extrapCoord[1][2] = -0.316397779494322;
  extrapCoord[2][0] = -2.0;
  extrapCoord[2][1] = 0.0;
  extrapCoord[2][2] = -0.316397779494322;
  extrapCoord[3][0] = 0.0;
  extrapCoord[3][1] = -2.0;
  extrapCoord[3][2] = -0.316397779494322;
  extrapCoord[4][0] = 0.0;
  extrapCoord[4][1] = 0.0;
  extrapCoord[4][2] = 1.749193338482970;

  for (iNode = 0; iNode < nNodes; iNode++) {
    xi = extrapCoord[iNode][0];
    eta = extrapCoord[iNode][1];
    zeta = extrapCoord[iNode][2];

    nodalExtrap[iNode][0] = 0.25 * (-xi + eta + zeta - 1.0) * (-xi - eta + zeta - 1.0) / (1.0 - zeta);
    nodalExtrap[iNode][1] = 0.25 * (-xi - eta + zeta - 1.0) * (xi - eta + zeta - 1.0) / (1.0 - zeta);
    nodalExtrap[iNode][2] = 0.25 * (xi + eta + zeta - 1.0) * (xi - eta + zeta - 1.0) / (1.0 - zeta);
    nodalExtrap[iNode][3] = 0.25 * (xi + eta + zeta - 1.0) * (-xi + eta + zeta - 1.0) / (1.0 - zeta);
    nodalExtrap[iNode][4] = zeta;
  }
}

su2double CPYRAM6::ComputeVolume(const FrameType mode) const {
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
    r3[iDim] = coord[4][iDim] - coord[0][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume = fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  for (iDim = 0; iDim < NDIM; iDim++) {
    r1[iDim] = coord[2][iDim] - coord[0][iDim];
    r2[iDim] = coord[3][iDim] - coord[0][iDim];
    r3[iDim] = coord[4][iDim] - coord[0][iDim];
  }

  crossProduct[0] = (r1[1] * r2[2] - r1[2] * r2[1]) * r3[0];
  crossProduct[1] = (r1[2] * r2[0] - r1[0] * r2[2]) * r3[1];
  crossProduct[2] = (r1[0] * r2[1] - r1[1] * r2[0]) * r3[2];

  volume += fabs(crossProduct[0] + crossProduct[1] + crossProduct[2]) / 6.0;

  return volume;
}
