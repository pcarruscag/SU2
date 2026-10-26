/*!
 * \file CLine.hpp
 * \brief Headers of the main subroutines for storing the primal grid structure.
 *        The subroutines and functions are in the <i>CLine.cpp</i> file.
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

#pragma once

#include "CPrimalGrid.hpp"

/*! \class CLineConnectivity
 * Defines the connectivity of a line element.
 * See CPrimalGridWithConnectivity.
 */
struct CLineConnectivity {
  enum { N_NODES = N_POINTS_LINE };
  enum { N_FACES = N_FACES_LINE };
  enum { MAX_NODES_FACE = N_POINTS_LINE };
  enum { VTK_TYPE = LINE };
  static constexpr unsigned short N_NODES_FACE[1] = {2};
  static constexpr unsigned short FACES[1][2] = {{0, 1}};
  static constexpr unsigned short N_NEIGHBOR_NODES[2] = {1, 1};
  static constexpr unsigned short NEIGHBOR_NODES[2][1] = {{1}, {0}};
};

/*!
 * \class CLine
 * \brief Class for line element definition.
 * \author F. Palacios
 */
class CLine final : public CPrimalGridWithConnectivity<CLineConnectivity> {
 public:
  /*!
   * \brief Constructor using the nodes and index.
   * \param[in] point0 - Index of the 1st triangle point read from the grid file.
   * \param[in] point1 - Index of the 2nd triangle point read from the grid file.
   */
  CLine(unsigned long point0, unsigned long point1);

  /*!
   * \brief Change the orientation of an element.
   */
  inline void ChangeOrientation() override { std::swap(nodes[0], nodes[1]); }
};
