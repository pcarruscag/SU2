/*!
 * \file CSlidingMesh.hpp
 * \brief Sliding mesh interpolation.
 * \author H. Kline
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

#include "CInterpolator.hpp"

/*!
 * \brief Sliding mesh approach.
 * \note The algorithm is based on Rinaldi et al. "Flux-conserving treatment of non-conformal interfaces
 *       for finite-volume discritization of conservation laws" 2015, Comp. Fluids, 120, pp 126-139
 * \ingroup Interfaces
 */
class CSlidingMesh final : public CInterpolator {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - index of the donor zone.
   * \param[in] jZone - index of the target zone.
   */
  CSlidingMesh(CGeometry**** geometryContainer, const CConfig* const* config, unsigned int iZone, unsigned int jZone);

  /*!
   * \brief Set up transfer matrix defining relation between two meshes
   * \param[in] config - Definition of the particular problem.
   */
  void SetTransferCoeff(CGeometry**** geometry, const CConfig* const* config) override;

 private:
  /*!
   * \brief For 3-Dimensional grids, build the dual surface element
   * \param[in] map         - array containing the index of the boundary points connected to the node
   * \param[in] startIndex  - for each vertex specifies the corresponding index in the global
   *                          array containing the indexes of all its neighbouring vertexes
   * \param[in] nNeighbour  - for each vertex specifies the number of its neighbouring vertexes (on the boundary)
   * \param[in] coord       - array containing the coordinates of all the boundary vertexes
   * \param[in] centralNode - label of the vertex around which the dual surface element is built
   * \param[out] element  - double array where element node coordinates will be stored
   * \return Number of points included in the element.
   */
  static int Build3DSurfaceElement(const su2vector<unsigned long>& map, const su2vector<unsigned long>& startIndex,
                                   const su2vector<unsigned long>& nNeighbor, const su2activematrix& coord,
                                   unsigned long centralNode, su2double** element);

  /*!
   * \brief For 2-Dimensional grids, compute intersection length of two segments projected along a given direction
   * \param[in] nDim - Number of dimensions
   * \param[in] a1 - first  point of segment A
   * \param[in] a2 - second point of segment A
   * \param[in] b1 - first  point of segment B
   * \param[in] b2 - second point of segment B
   * \param[in] direction - along which segments are projected
   */
  static su2double ComputeLineIntersectionLength(unsigned short nDim, const su2double* a1, const su2double* a2,
                                                 const su2double* b1, const su2double* b2, const su2double* direction);

  /*!
   * \brief For 3-Dimensional grids, compute intersection area between two triangle projected on a given plane
   * \param[in] a1 - first  point of triangle A
   * \param[in] a2 - second point of triangle A
   * \param[in] a3 - third  point of triangle A
   * \param[in] b1 - first  point of triangle B
   * \param[in] b2 - second point of triangle B
   * \param[in] b3 - third  point of triangle B
   * \param[in] direction - vector normal to projection plane
   */
  static su2double ComputeTriangleIntersection(const su2double* a1, const su2double* a2, const su2double* a3,
                                               const su2double* b1, const su2double* b2, const su2double* b3,
                                               const su2double* direction);

  /*!
   * \brief For 3-Dimensional grids, compute intersection area between two triangle projected on a given plane
   * P1 from triangle P MUST be inside triangle Q, points order doesn't matter
   * \param[in] p1 - first  point of triangle A
   * \param[in] p2 - second point of triangle A
   * \param[in] p3 - third  point of triangle A
   * \param[in] q1 - first  point of triangle B
   * \param[in] q2 - second point of triangle B
   * \param[in] q3 - third  point of triangle B
   */
  static su2double ComputeIntersectionArea(const su2double* p1, const su2double* p2, const su2double* p3,
                                           const su2double* q1, const su2double* q2, const su2double* q3);

  /*!
   * \brief For 2-Dimensional grids, check whether, and compute, two lines are intersecting
   * \param[in] a1 - first  defining first line
   * \param[in] a2 - second defining first line
   * \param[in] b1 - first  defining second line
   * \param[in] b2 - second defining second line
   * \param[out] intersectionPoint - Container for intersection coordinates
   */
  static void ComputeLineIntersectionPoint(const su2double* a1, const su2double* a2, const su2double* b1,
                                           const su2double* b2, su2double* intersectionPoint);

  /*!
   * \brief For N-Dimensional grids, check whether a point is inside a triangle specified by 3 T points
   * \param[in] point - query point
   * \param[in] t1 - first  point of triangle T
   * \param[in] t2 - second point of triangle T
   * \param[in] t3 - third  point of triangle T
   */
  static bool CheckPointInsideTriangle(const su2double* point, const su2double* t1, const su2double* t2,
                                       const su2double* t3);
};
