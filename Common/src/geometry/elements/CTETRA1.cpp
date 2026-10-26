/*!
 * \file CTETRA1.cpp
 * \brief Definition of 4-node tetra element with 1 Gauss point.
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
#include "../../../include/toolboxes/geometry_toolbox.hpp"

CTETRA1::CTETRA1() : CElementWithKnownSizes<NGAUSS, NNODE, NDIM>() {
  /*--- Gauss coordinates and weights ---*/

  gaussCoord[0][0] = 0.25;
  gaussCoord[0][1] = 0.25;
  gaussCoord[0][2] = 0.25;
  gaussWeight(0) = 1.0 / 6.0;

  /*--- Store the values of the shape functions and their derivatives ---*/

  unsigned short iGauss;
  su2double xi, eta, zeta, valNi;

  for (iGauss = 0; iGauss < NGAUSS; iGauss++) {
    xi = gaussCoord[iGauss][0];
    eta = gaussCoord[iGauss][1];
    zeta = gaussCoord[iGauss][2];

    valNi = xi;
    gaussPoint[iGauss].SetNi(valNi, 0);
    valNi = eta;
    gaussPoint[iGauss].SetNi(valNi, 1);
    valNi = 1.0 - xi - eta - zeta;
    gaussPoint[iGauss].SetNi(valNi, 2);
    valNi = zeta;
    gaussPoint[iGauss].SetNi(valNi, 3);

    /*--- dN/d xi, dN/d eta, dN/d zeta ---*/

    dNiXj[iGauss][0][0] = 1.0;
    dNiXj[iGauss][0][1] = 0.0;
    dNiXj[iGauss][0][2] = 0.0;
    dNiXj[iGauss][1][0] = 0.0;
    dNiXj[iGauss][1][1] = 1.0;
    dNiXj[iGauss][1][2] = 0.0;
    dNiXj[iGauss][2][0] = -1.0;
    dNiXj[iGauss][2][1] = -1.0;
    dNiXj[iGauss][2][2] = -1.0;
    dNiXj[iGauss][3][0] = 0.0;
    dNiXj[iGauss][3][1] = 0.0;
    dNiXj[iGauss][3][2] = 1.0;
  }

  /*--- Shape functions evaluated at the nodes for extrapolation of the stresses at the Gaussian Points ---*/
  /*--- The stress is constant at a TETRA1 element ---*/

  nodalExtrap[0][0] = 1.0;
  nodalExtrap[1][0] = 1.0;
  nodalExtrap[2][0] = 1.0;
  nodalExtrap[3][0] = 1.0;
}

su2double CTETRA1::ComputeVolume(const FrameType mode) const {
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
    r3[iDim] = coord[3][iDim] - coord[0][iDim];
  }

  GeometryToolbox::CrossProduct(r1, r2, crossProduct);
  volume = fabs(GeometryToolbox::DotProduct(3, crossProduct, r3)) / 6.0;

  return volume;
}
