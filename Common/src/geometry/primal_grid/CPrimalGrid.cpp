/*!
 * \file CPrimalGrid.cpp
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

#include "../../../include/geometry/primal_grid/CPrimalGrid.hpp"

CPrimalGrid::CPrimalGrid(bool valFem, unsigned short nNodes, unsigned short nNeighborElements)
    : nodes(new unsigned long[nNodes]), neighborElements(new long[nNeighborElements]), fem(valFem) {
  globalIndexDomainElement = 0;
  for (unsigned short i = 0; i < nNeighborElements; i++) neighborElements[i] = -1;
}

void CPrimalGrid::InitializeNeighbors(unsigned short nFaces) {
  /*--- Initialize arrays to -1/false to indicate that no neighbor is present and
        that no periodic transformation is needed to the neighbor. ---*/
  for (size_t i = 0; i < nFaces; i++) {
    neighborElements[i] = -1;
    periodIndexNeighbors[i] = -1;
  }

  for (auto i = 0; i < N_FACES_MAXIMUM; ++i) elementOwnsFace[i] = false;
}
