/*!
 * \file CPrism.cpp
 * \brief Main classes for defining the primal grid elements
 * \author F. Palacios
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

#include "../../../include/geometry/primal_grid/CPrism.hpp"
#include "../../../include/option_structure.hpp"

constexpr unsigned short CPrismConnectivity::N_NODES_FACE[5];
constexpr unsigned short CPrismConnectivity::FACES[5][4];
constexpr unsigned short CPrismConnectivity::N_NEIGHBOR_NODES[6];
constexpr unsigned short CPrismConnectivity::NEIGHBOR_NODES[6][3];

CPrism::CPrism(unsigned long point0, unsigned long point1, unsigned long point2, unsigned long point3,
               unsigned long point4, unsigned long point5)
    : CPrimalGridWithConnectivity<CPrismConnectivity>(false) {
  /*--- Define face structure of the element ---*/
  nodes[0] = point0;
  nodes[1] = point1;
  nodes[2] = point2;
  nodes[3] = point3;
  nodes[4] = point4;
  nodes[5] = point5;
}

void CPrism::ChangeOrientation() {
  std::swap(nodes[0], nodes[1]);
  std::swap(nodes[3], nodes[4]);
}
