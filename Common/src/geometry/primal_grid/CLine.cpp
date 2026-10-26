/*!
 * \file CLine.cpp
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

#include "../../../include/geometry/primal_grid/CLine.hpp"
#include "../../../include/option_structure.hpp"

constexpr unsigned short CLineConnectivity::N_NODES_FACE[1];
constexpr unsigned short CLineConnectivity::FACES[1][2];
constexpr unsigned short CLineConnectivity::N_NEIGHBOR_NODES[2];
constexpr unsigned short CLineConnectivity::NEIGHBOR_NODES[2][1];

CLine::CLine(unsigned long point0, unsigned long point1) : CPrimalGridWithConnectivity<CLineConnectivity>(false) {
  /*--- Define face structure of the element ---*/
  nodes[0] = point0;
  nodes[1] = point1;
}
