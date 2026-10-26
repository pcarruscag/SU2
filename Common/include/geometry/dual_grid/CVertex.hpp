/*!
 * \file CVertex.hpp
 * \brief Headers of the main subroutines for doing the complete dual grid structure.
 *        The subroutines and functions are in the <i>CVertex.cpp</i> file.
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

#include "CDualGrid.hpp"

/*!
 * \class CVertex
 * \brief Class for vertex definition (equivalent to edges, but for the boundaries).
 * \author F. Palacios
 */
class CVertex : public CDualGrid {
 protected:
  unsigned long nodes[1];         /*!< \brief Vector to store the global nodes of an element. */
  su2double normal[3] = {0.0};    /*!< \brief Normal coordinates of the element and its center of gravity. */
  su2double auxVar;               /*!< \brief Auxiliar variable defined only on the surface. */
  su2double cartCoord[3] = {0.0}; /*!< \brief Vertex cartesians coordinates. */
  su2double varCoord[3] = {0.0}; /*!< \brief Used for storing the coordinate variation due to a surface modification. */
  long periodicPoint[5] = {-1};  /*!< \brief Store the periodic point of a boundary (iProcessor, iPoint) */
  bool actDiskPerimeter = false; /*!< \brief Identify nodes at the perimeter of the actuator disk */
  short rotationType;            /*!< \brief Type of rotation associated with the vertex (MPI and periodic) */
  unsigned long normalNeighbor;  /*!< \brief Index of the closest, most normal, neighbor. */
  su2double nearestNeighborDist = 0.0; /*!< \brief Distance to nearest internal neighbor that is not a wall. */
  su2double basisFunction[3] = {0.0};  /*!< \brief Basis function values for interpolation across zones. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] point - Node of the vertex.
   * \param[in] valNDim - Number of dimensions of the problem.
   */
  CVertex(unsigned long point, unsigned short valNDim);

  /*!
   * \brief Get the number of nodes of a vertex.
   * \return Number of nodes that set a vertex (1).
   */
  inline unsigned short GetnNodes() const override { return 1; }

  /*!
   * \brief Get the node of the vertex.
   * \return Index of the node that compose the vertex.
   */
  inline unsigned long GetNode() const { return nodes[0]; }

  /*!
   * \brief Set the face that correspond to a vertex.
   * \param[in] coordEdgeCG - Coordinates of the centre of gravity of the edge.
   * \param[in] coordFaceElemCG - Coordinates of the centre of gravity of the face of an element.
   * \param[in] coordElemCG - Coordinates of the centre of gravity of the element.
   * \return Compute the normal (dimensional) to the face that makes the vertex.
   */
  void SetNodesCoord(const su2double* coordEdgeCG, const su2double* coordFaceElemCG,
                     const su2double* coordElemCG) override;

  /*!
   * \overload
   * \param[in] coordEdgeCG - Coordinates of the centre of gravity of the edge.
   * \param[in] coordElemCG - Coordinates of the centre of gravity of the element.
   * \return Compute the normal (dimensional) to the face that makes the vertex.
   */
  void SetNodesCoord(const su2double* coordEdgeCG, const su2double* coordElemCG) override;

  /*!
   * \brief Copy the the normal vector of a face.
   * \param[in] valNormal - Vector where the subroutine is goint to copy the normal (dimensional).
   */
  inline void GetNormal(su2double* valNormal) const override {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) valNormal[iDim] = normal[iDim];
  }

  /*!
   * \brief Get the normal to a face of the control volume asociated with a vertex.
   * \return Dimensional normal vector, the modulus is the area of the face.
   */
  inline su2double* GetNormal() override { return normal; }

  /*!
   * \brief Get the ith component of the normal.
   */
  inline su2double GetNormal(unsigned short iDim) const { return normal[iDim]; }

  /*!
   * \brief Initialize normal vector.
   */
  inline void SetZeroValues() override {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) normal[iDim] = 0.0;
  }

  /*!
   * \brief Set the value of an auxiliary variable for gradient computation.
   * \param[in] auxvar - Value of the auxiliar variable.
   */
  inline void SetAuxVar(su2double auxvar) { auxVar = auxvar; }

  /*!
   * \brief Get the value of an auxiliary variable for gradient computation.
   * \return Value of the auxiliar variable.
   */
  inline su2double GetAuxVar() const { return auxVar; }

  /*!
   * \brief Add the value of an auxiliary variable for gradient computation.
   * \param[in] auxvar - Value of the auxiliar variable.
   */
  inline void AddAuxVar(su2double auxvar) { auxVar += auxvar; }

  /*!
   * \brief Set the normal vector.
   * \param[in] faceNormal - Vector to initialize the normal vector.
   * \return Value of the normal vector.
   */
  inline void SetNormal(const su2double* faceNormal) override {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) normal[iDim] = faceNormal[iDim];
  }

  /*!
   * \brief Add a vector to the normal vector.
   * \param[in] faceNormal - Vector to add to the normal vector.
   */
  inline void AddNormal(const su2double* faceNormal) override {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) normal[iDim] += faceNormal[iDim];
  }

  /*!
   * \brief Set the value of the coordinate variation due to a surface modification.
   * \param[in] varcoord - Variation of the coordinate.
   */
  inline void SetVarCoord(const su2double* varcoord) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) varCoord[iDim] = varcoord[iDim];
  }

  /*!
   * \brief Add the value of the coordinate variation due to a surface modification.
   * \param[in] varcoord - Variation of the coordinate.
   */
  inline void AddVarCoord(const su2double* varcoord) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) varCoord[iDim] += varcoord[iDim];
  }

  /*!
   * \brief Get the value of the coordinate variation due to a surface modification.
   * \return Variation of the coordinate.
   */
  inline su2double* GetVarCoord() { return varCoord; }

  /*!
   * \brief Set the value of the cartesian coordinate for the vertex.
   * \param[in] coord - Value of the cartesian coordinate.
   */
  inline void SetCoord(const su2double* coord) override {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) cartCoord[iDim] = coord[iDim];
  }

  /*!
   * \brief Get the value of the cartesian coordinate for the vertex.
   * \return Value of the cartesian coordinate of the vertex.
   */
  inline su2double* GetCoord() override { return cartCoord; }

  /*!
   * \brief Get the value of the cartesian coordinate for the vertex.
   * \param[in] dim - Variable of the dimension.
   * \return Value of the cartesian coordinate of the vertex.
   */
  inline su2double GetCoord(unsigned short dim) const { return cartCoord[dim]; }

  /*!
   * \brief Set the type of rotation associated to the vertex.
   * \param[in] valRotationType - Value of the rotation that will be applied to the solution at the vertex
   */
  inline void SetRotationType(short valRotationType) { rotationType = valRotationType; }

  /*!
   * \brief Get the type of rotation associated to the vertex.
   * \return Value of the rotation that must be applied to the solution of the vertex
   */
  inline short GetRotationType() const { return rotationType; }

  /*!
   * \overload
   * \param[in] periodicpoint - Value of periodic point of the vertex.
   * \param[in] processor - Processor where the point belong.
   */
  inline void SetDonorPoint(long periodicpoint, long processor) {
    periodicPoint[0] = periodicpoint;
    periodicPoint[1] = processor;
    periodicPoint[2] = 0;
  }

  /*!
   * \overload
   * \param[in] periodicpoint - Value of periodic point of the vertex.
   * \param[in] processor - Processor where the point belong.
   */
  inline void SetDonorPoint(long periodicpoint, long periodicglobalindex, long periodicvertex, long periodicmarker,
                            long processor) {
    periodicPoint[0] = periodicpoint;
    periodicPoint[1] = processor;
    periodicPoint[2] = periodicglobalindex;
    periodicPoint[3] = periodicvertex;
    periodicPoint[4] = periodicmarker;
  }

  /*!
   * \overload
   * \param[in] periodicpoint - Value of periodic point of the vertex.
   * \param[in] processor - Processor where the point belong.
   * \param[in] globalindex - Global index of the donor point.
   */
  inline void SetDonorPoint(long periodicpoint, long processor, long globalindex) {
    periodicPoint[0] = periodicpoint;
    periodicPoint[1] = processor;
    periodicPoint[2] = globalindex;
  }

  /*!
   * \overload
   * \param[in] val_periodicpoint - Value of periodic point of the vertex.
   * \param[in] val_processor - Processor where the point belong.
   */
  inline void SetActDiskPerimeter(bool actdiskPerimeter) { actDiskPerimeter = actdiskPerimeter; }

  /*!
   * \brief Get the value of the periodic point of a vertex.
   * \return Value of the periodic point of a vertex.
   */
  inline long GetDonorPoint() const { return periodicPoint[0]; }

  /*!
   * \brief Get the value of the periodic point of a vertex.
   * \return Value of the periodic point of a vertex.
   */
  inline long GetDonorMarker() const { return periodicPoint[4]; }

  /*!
   * \brief Get the value of the periodic point of a vertex.
   * \return Value of the periodic point of a vertex.
   */
  inline long GetDonorVertex() const { return periodicPoint[3]; }

  /*!
   * \brief Get the value of the periodic point of a vertex.
   * \return Value of the periodic point of a vertex.
   */
  inline long GetDonorGlobalIndex() const { return periodicPoint[2]; }

  /*!
   * \brief Get the value of the periodic point of a vertex.
   * \return Value of the periodic point of a vertex.
   */
  inline long GetGlobalDonorPoint() const { return periodicPoint[2]; }

  /*!
   * \brief Get the value of the periodic point of a vertex.
   * \return Value of the periodic point of a vertex.
   */
  inline long GetDonorProcessor() const { return periodicPoint[1]; }

  /*!
   * \brief Get the value of the periodic point of a vertex, and its somain
   * \return Value of the periodic point of a vertex, and the domain.
   */
  inline long* GetPeriodicPointDomain() { return periodicPoint; }

  /*!
   * \brief Get the value of the periodic point of a vertex, and its somain
   * \return Value of the periodic point of a vertex, and the domain.
   */
  inline bool GetActDiskPerimeter() const { return actDiskPerimeter; }

  /*!
   * \brief Set the finite element basis functions needed for interpolation.
   * \param[in] node - a node index of the owner element.
   * \param[in] basis - basis function value for the node.
   */
  inline void SetBasisFunction(unsigned short node, su2double basis) { basisFunction[node] = basis; }

  /*!
   * \brief Get the finite element basis functions needed for interpolation.
   * \param[in] node - a node index of the owner element.
   * \return Value of the basis function for this node.
   */
  inline su2double GetBasisFunction(unsigned short node) { return basisFunction[node]; }

  /*!
   * \brief Set the index of the closest neighbor to a point on the boundaries.
   * \param[in] valNormalNeighbor - Index of the closest neighbor.
   */
  inline void SetNormalNeighbor(unsigned long valNormalNeighbor) { normalNeighbor = valNormalNeighbor; }

  /*!
   * \brief Get the value of the closest neighbor.
   * \return Index of the closest neighbor.
   */
  inline unsigned long GetNormalNeighbor() const { return normalNeighbor; }

  /*!
   * \brief Set the distance of the nearest internal neighbor that is not a wall.
   */
  inline void SetNearestNeighborDistance(const su2double& val) { nearestNeighborDist = val; }

  /*!
   * \brief Get the distance to the nearest internal neighbor that is not a wall.
   */
  inline const su2double& GetNearestNeighborDistance() const { return nearestNeighborDist; }
};
