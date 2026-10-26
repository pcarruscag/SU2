/*!
 * \file CElement.cpp
 * \brief Definition of the Finite Element structure (elements)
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

CElement::CElement(unsigned short ngauss, unsigned short nnodes, unsigned short ndim) {
  nGaussPoints = ngauss;
  nNodes = nnodes;
  nDim = ndim;

  /*--- Allocate structures. ---*/

  /*--- Always allocate MAXNDIM to have enough space in all cases.
   * e.g. elements embedded on a curved surfaces. ---*/
  currentCoord.resize(nNodes, MAXNDIM) = su2double(0.0);
  refCoord.resize(nNodes, MAXNDIM) = su2double(0.0);

  gaussPoint.reserve(nGaussPoints);
  for (unsigned short iGauss = 0; iGauss < nGaussPoints; ++iGauss) gaussPoint.emplace_back(iGauss, nDim, nNodes);

  gaussWeight.resize(nGaussPoints) = su2double(0.0);
  nodalExtrap.resize(nNodes, nGaussPoints) = su2double(0.0);

  nodalStress.resize(nNodes, 6) = su2double(0.0);

  nodalTemperature.resize(nNodes) = su2double(0.0);

  mab.resize(nNodes, nNodes);
  ksAb.resize(nNodes, nNodes);
  kab.resize(nNodes);
  for (auto& kabI : kab) kabI.resize(nNodes, nDim * nDim);

  ktA.resize(nNodes, nDim);
  fdlA.resize(nNodes, nDim);

  hiHj.resize(nNodes, nNodes);
  dHiDHj.resize(nNodes);
  for (auto& dHiDHjA : dHiDHj) {
    dHiDHjA.resize(nNodes);
    for (auto& dHiDHjAb : dHiDHjA) dHiDHjAb.resize(nDim, nDim);
  }

  ClearElement();
}

void CElement::ClearElement() {
  mab.setConstant(0.0);
  ktA.setConstant(0.0);
  fdlA.setConstant(0.0);
  ksAb.setConstant(0.0);

  hiHj.setConstant(0.0);
  for (auto& dHiDHjA : dHiDHj) {
    for (auto& dHiDHjAb : dHiDHjA) dHiDHjAb.setConstant(0.0);
  }
  for (auto& kabI : kab) kabI.setConstant(0.0);
}
