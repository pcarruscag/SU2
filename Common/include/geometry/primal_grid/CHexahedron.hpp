/*!
 * \file CHexahedron.hpp
 * \brief Headers of the main subroutines for storing the primal grid structure.
 *        The subroutines and functions are in the <i>CHexahedron.cpp</i> file.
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

/*! \class CHexahedronConnectivity
 * Defines the connectivity of a hexahedron element.
 * See CPrimalGridWithConnectivity.
 */
struct CHexahedronConnectivity {
  enum { N_NODES = N_POINTS_HEXAHEDRON };
  enum { N_FACES = N_FACES_HEXAHEDRON };
  enum { MAX_NODES_FACE = N_POINTS_QUADRILATERAL };
  enum { VTK_TYPE = HEXAHEDRON };
  static constexpr unsigned short N_NODES_FACE[6] = {4, 4, 4, 4, 4, 4};
  static constexpr unsigned short FACES[6][4] = {{0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6},
                                                 {3, 0, 4, 7}, {0, 3, 2, 1}, {4, 5, 6, 7}};
  static constexpr unsigned short N_NEIGHBOR_NODES[8] = {3, 3, 3, 3, 3, 3, 3, 3};
  static constexpr unsigned short NEIGHBOR_NODES[8][3] = {{1, 3, 4}, {0, 2, 5}, {1, 3, 6}, {0, 2, 7},
                                                          {0, 5, 7}, {4, 6, 1}, {2, 5, 7}, {4, 3, 6}};
};

/*!
 * \class CHexahedron
 * \brief Class for hexahedron element definition.
 * \author F. Palacios
 */
class CHexahedron : public CPrimalGridWithConnectivity<CHexahedronConnectivity> {
 public:
  /*!
   * \brief Constructor using the nodes and index.
   * \param[in] point0 - Index of the 1st point read from the grid file.
   * \param[in] point1 - Index of the 2nd point read from the grid file.
   * \param[in] point2 - Index of the 3th point read from the grid file.
   * \param[in] point3 - Index of the 4th point read from the grid file.
   * \param[in] point4 - Index of the 5td point read from the grid file.
   * \param[in] point5 - Index of the 6th point read from the grid file.
   * \param[in] point6 - Index of the 7th point read from the grid file.
   * \param[in] point7 - Index of the 8th point read from the grid file.
   */
  CHexahedron(unsigned long point0, unsigned long point1, unsigned long point2, unsigned long point3,
              unsigned long point4, unsigned long point5, unsigned long point6, unsigned long point7);

  /*!
   * \brief Change the orientation of an element.
   */
  void ChangeOrientation() override;
};
