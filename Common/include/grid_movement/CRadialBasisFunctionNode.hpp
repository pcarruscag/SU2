/*!
 * \file CRadialBasisFunctionNode.hpp
 * \brief Declaration of the RBF node class that stores nodal information for the RBF interpolation.
 * \author F. van Steen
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
#include "../code_config.hpp"

/*!
 * \class CRadialBasisFunctionNode
 * \brief Class for defining a Radial Basis Function Node
 * \author F. van Steen
 */
class CRadialBasisFunctionNode {
 protected:
  unsigned long idx;        /*!< \brief Global index. */
  unsigned short markerIdx; /*!< \brief Marker index. */
  unsigned long vertexIdx;  /*!< \brief Vertex index. */

  su2double error[3]; /*!< \brief Nodal data reduction error. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] idxVal - Local node index.
   * \param[in] markerVal - Local marker index.
   * \param[in] vertexVal - Local vertex index.
   */
  CRadialBasisFunctionNode(unsigned long idxVal, unsigned short markerVal, unsigned long vertexVal)
      : idx(idxVal), markerIdx(markerVal), vertexIdx(vertexVal) {}

  /*!
   * \brief Returns local global index.
   * \return Local node index.
   */
  inline unsigned long GetIndex() const { return idx; }

  /*!
   * \brief Returns local vertex index.
   * \return Local vertex index.
   */
  inline unsigned long GetVertex() const { return vertexIdx; }

  /*!
   * \brief Returns local marker index.
   * \return Local marker index.
   */
  inline unsigned short GetMarker() const { return markerIdx; }

  /*!
   * \brief Set error of the RBF node.
   * \param valError - Nodal error.
   * \param nDim - Number of dimensions.
   */

  inline void SetError(const su2double* valError, unsigned short nDim) {
    for (auto iDim = 0u; iDim < nDim; iDim++) error[iDim] = valError[iDim];
  }

  /*!
   * \brief Get nodal error.
   * \return Nodal error.
   */
  inline const su2double* GetError() const { return error; }
};
