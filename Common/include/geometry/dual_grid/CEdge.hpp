/*!
 * \file CEdge.hpp
 * \brief Declaration of the edge class <i>CEdge.cpp</i> file.
 * \author F. Palacios, T. Economon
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

#include "../../containers/C2DContainer.hpp"

class CPhysicalGeometry;

/*!
 * \class CEdge
 * \brief Class for defining the edges of the dual grid.
 * \author F. Palacios
 */
class CEdge {
  static_assert(su2activematrix::IS_ROW_MAJOR, "Needed to return normal as pointer.");

 private:
  using Index = unsigned long;
  using NodeArray = C2DContainer<Index, Index, StorageType::COLUMN_MAJOR, 64, DYNAMIC_SIZE, 2>;
  NodeArray nodes;        /*!< \brief Vector to store the node indices of the edge. */
  su2activematrix normal; /*!< \brief Normal (area) of the edge. */
  const Index nEdge, nEdgeSIMD;

  friend class CPhysicalGeometry;

 public:
  enum NodePosition : unsigned long { LEFT = 0, RIGHT = 1 };

  /*!
   * \brief Constructor of the class.
   * \param[in] nEdge - Number of edges
   * \param[in] nDim - Number of dimensions of the problem.
   */
  CEdge(unsigned long nEdge, unsigned long nDim);

  /*!
   * \brief No default construction.
   */
  CEdge() = delete;

  /*!
   * \brief Get left/right node index defining the edge.
   * \param[in] iEdge - Edge index.
   * \param[in] iNode - Node index 0 or 1, LEFT or RIGHT.
   * \return Index of the node that composes the edge.
   */
  inline unsigned long GetNode(unsigned long iEdge, unsigned long iNode) const { return nodes(iEdge, iNode); }

  /*!
   * \brief SIMD version of GetNode, iNode returned for contiguous iEdges.
   */
  template <class T, size_t N>
  FORCEINLINE simd::Array<T, N> GetNode(simd::Array<T, N> iEdge, unsigned long iNode) const {
    return simd::Array<T, N>(&nodes(iEdge[0], iNode));
  }

  /*!
   * \brief Sets the tail of "Nodes" to repeat one of the last edges.
   * \note This is needed when using the SIMD version of GetNode and
   *       the number of edges is not a multiple of the simd width.
   */
  void SetPaddingNodes() {
    for (auto iEdge = nEdge; iEdge < nEdgeSIMD; ++iEdge) {
      /*--- Pad nodes by repeating the first edge in the last SIMD group. ---*/
      const auto iEdge0 = nEdgeSIMD - simd::PreferredLen<su2double>();
      nodes(iEdge, LEFT) = nodes(iEdge0, LEFT);
      nodes(iEdge, RIGHT) = nodes(iEdge0, RIGHT);
    }
  }

  /*!
   * \brief Set the node indices of an edge.
   * \param[in] iEdge - Edge index.
   * \param[in] iPoint - Index of left node.
   * \param[in] jPoint - Index of right node.
   */
  inline void SetNodes(unsigned long iEdge, unsigned long iPoint, unsigned long jPoint) {
    nodes(iEdge, LEFT) = iPoint;
    nodes(iEdge, RIGHT) = jPoint;
  }

  /*!
   * \brief Get the number of nodes of an edge (2).
   */
  inline unsigned long GetnNodes() const { return 2; }

  /*!
   * \brief Compute the volume associated with an edge (3D version).
   * \param[in] coordEdgeCG - Coordinates of the centre of gravity of the edge.
   * \param[in] coordFaceElemCG - Coordinates of the centre of gravity of the face of an element.
   * \param[in] coordElemCG - Coordinates of the centre of gravity of the element.
   * \param[in] coordPoint - Coordinates of the point that form the control volume.
   * \return Local volume associated to the edge.
   */
  static su2double GetVolume(const su2double* coordEdgeCG, const su2double* coordFaceElemCG,
                             const su2double* coordElemCG, const su2double* coordPoint);

  /*!
   * \brief Compute the volume associated with an edge (2D version).
   * \param[in] coordEdgeCG - Coordinates of the centre of gravity of the edge.
   * \param[in] coordElemCG - Coordinates of the centre of gravity of the element.
   * \param[in] coordPoint - Coordinates of the point that form the control volume.
   * \return Local volume associated to the edge.
   */
  static su2double GetVolume(const su2double* coordEdgeCG, const su2double* coordElemCG, const su2double* coordPoint);

  /*!
   * \brief Set the face that corresponds to an edge (3D version).
   * \param[in] iEdge - Edge index.
   * \param[in] coordEdgeCG - Coordinates of the centre of gravity of the edge.
   * \param[in] coordFaceElemCG - Coordinates of the centre of gravity of the face of an element.
   * \param[in] coordElemCG - Coordinates of the centre of gravity of the element.
   * \param[in] config - Definition of the particular problem.
   * \return Compute the normal (dimensional) to the face that makes the control volume boundaries.
   */
  void SetNodesCoord(unsigned long iEdge, const su2double* coordEdgeCG, const su2double* coordFaceElemCG,
                     const su2double* coordElemCG);

  /*!
   * \brief Set the face that corresponds to an edge (2D version).
   * \param[in] iEdge - Edge index.
   * \param[in] coordEdgeCG - Coordinates of the centre of gravity of the edge.
   * \param[in] coordElemCG - Coordinates of the centre of gravity of the element.
   * \param[in] config - Definition of the particular problem.
   * \return Compute the normal (dimensional) to the face that makes the contorl volume boundaries.
   */
  void SetNodesCoord(unsigned long iEdge, const su2double* coordEdgeCG, const su2double* coordElemCG);

  /*!
   * \brief Copy the the normal vector of a face.
   * \param[in] iEdge - Edge index.
   * \param[out] valNormal - Object into which the normal (dimensional) will be copied.
   */
  template <class T>
  inline void GetNormal(unsigned long iEdge, T& valNormal) const {
    for (auto iDim = 0ul; iDim < normal.cols(); iDim++) valNormal[iDim] = normal(iEdge, iDim);
  }

  /*!
   * \brief Get the normal to a face of the control volume asociated with an edge.
   * \param[in] iEdge - Edge index.
   * \return Dimensional normal vector, the modulus is the area of the face.
   */
  inline const su2double* GetNormal(unsigned long iEdge) const { return normal[iEdge]; }

  /*!
   * \brief Get the entire matrix of edge normals.
   */
  inline const su2activematrix& GetNormal() const { return normal; }

  /*!
   * \brief Initialize normal vector to 0.
   */
  void SetZeroValues(void);

  /*!
   * \brief Set the normal vector of an edge.
   * \param[in] iEdge - Edge index.
   * \param[in] valNormal - Vector to initialize the normal vector.
   * \return Value of the normal vector.
   */
  template <class T>
  void SetNormal(unsigned long iEdge, const T& valNormal) {
    for (auto iDim = 0ul; iDim < normal.cols(); ++iDim) normal(iEdge, iDim) = valNormal[iDim];
  }

  /*!
   * \brief Add a vector to the normal vector of an edge.
   * \param[in] iEdge - Edge index.
   * \param[in] valNormal - Vector to add to the normal vector.
   */
  template <class T>
  void AddNormal(unsigned long iEdge, const T& valNormal) {
    for (auto iDim = 0ul; iDim < normal.cols(); ++iDim) normal(iEdge, iDim) += valNormal[iDim];
  }

  /*!
   * \brief Subtract a vector to the normal vector of an edge.
   * \param[in] iEdge - Edge index.
   * \param[in] valNormal - Vector to add to the normal vector.
   */
  template <class T>
  void SubNormal(unsigned long iEdge, const T& valNormal) {
    for (auto iDim = 0ul; iDim < normal.cols(); ++iDim) normal(iEdge, iDim) -= valNormal[iDim];
  }
};
