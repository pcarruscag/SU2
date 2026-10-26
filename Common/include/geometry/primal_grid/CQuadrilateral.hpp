/*!
 * \file CQuadrilateral.hpp
 * \brief Headers of the main subroutines for storing the primal grid structure.
 *        The subroutines and functions are in the <i>CQuadrilateral.cpp</i> file.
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

/*! \class CQuadrilateralConnectivity
 * Defines the connectivity of a quadrilateral element.
 * See CPrimalGridWithConnectivity.
 */
struct CQuadrilateralConnectivity {
  enum { N_NODES = N_POINTS_QUADRILATERAL };
  enum { N_FACES = N_FACES_QUADRILATERAL };
  enum { MAX_NODES_FACE = N_POINTS_LINE };
  enum { VTK_TYPE = QUADRILATERAL };
  static constexpr unsigned short N_NODES_FACE[4] = {2, 2, 2, 2};
  static constexpr unsigned short FACES[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
  static constexpr unsigned short N_NEIGHBOR_NODES[4] = {2, 2, 2, 2};
  static constexpr unsigned short NEIGHBOR_NODES[4][2] = {{1, 3}, {2, 0}, {3, 1}, {0, 2}};
};

/*!
 * \class CQuadrilateral
 * \brief Class for quadrilateral element definition.
 * \author F. Palacios
 */
class CQuadrilateral final : public CPrimalGridWithConnectivity<CQuadrilateralConnectivity> {
 public:
  /*!
   * \brief Constructor using the nodes and index.
   * \param[in] point0 - Index of the 1st point read from the grid file.
   * \param[in] point1 - Index of the 2nd point read from the grid file.
   * \param[in] point2 - Index of the 3th point read from the grid file.
   * \param[in] point3 - Index of the 4th point read from the grid file.
   */
  CQuadrilateral(unsigned long point0, unsigned long point1, unsigned long point2, unsigned long point3);

  /*!
   * \brief Change the orientation of an element.
   */
  void ChangeOrientation() override;
};
