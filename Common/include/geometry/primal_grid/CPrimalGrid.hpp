/*!
 * \file CPrimalGrid.hpp
 * \brief Headers of the main subroutines for storing the primal grid structure.
 *        The subroutines and functions are in the <i>primal_grid_structure.cpp</i> file.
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

#include <cstdint>
#include <iostream>
#include <vector>
#include <limits>
#include <cstdlib>
#include <memory>

#include "../../option_structure.hpp"

/*!
 * \class CPrimalGrid
 * \brief Class to define the numerical primal grid.
 * \author F. Palacios, T. Economon, M. Aehle.
 */
class CPrimalGrid {
 protected:
  /* If this is a domain element, stores the global index.
   * If this is a boundary element, stores the index of the adjacent domain element. */
  unsigned long globalIndexDomainElement;

  std::unique_ptr<unsigned long[]> nodes;   /*!< \brief Global node indices of the element. */
  std::unique_ptr<long[]> neighborElements; /*!< \brief Vector to store the elements surronding this element. */

  su2double coordCG[3] = {0.0}; /*!< \brief Coordinates of the center-of-gravity of the element. */
  su2double volume;             /*!< \brief Volume of the element. */
  su2double lenScale;           /*!< \brief Length scale of the element. */

  unsigned short timeLevel; /*!< \brief Time level of the element for time accurate local time stepping. */
  /*!< \brief Vector to store the periodic index of a neighbor, -1 indicates no periodic transformation to the neighbor.
   */
  int8_t periodIndexNeighbors[N_FACES_MAXIMUM];

  /*! \brief Whether or not the Jacobian of the faces can be considered
   * constant in the transformation to the standard element. */
  bool jacobianFaceIsConstant[N_FACES_MAXIMUM];
  bool elementOwnsFace[N_FACES_MAXIMUM]; /*!< \brief Whether or not the element owns each face. */
  const bool fem;                        /*!< \brief Whether this is a FEM element. */

 public:
  CPrimalGrid() = delete;

  /*!
   * \brief Constructor of the class.
   * \param[in] fem - Whether this is a FEM element.
   * \param[in] nNodes - Number of nodes.
   * \param[in] nNeighborElements - Number of neighbor elements.
   */
  CPrimalGrid(bool fem, unsigned short nNodes, unsigned short nNeighborElements);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CPrimalGrid() = default;

  /*!
   * \brief Get the nodes shared by the primal grid element.
   * \param[in] node - Local (to the element) index of the node (lines have 2 nodes, triangles 3 nodes etc).
   * \return Global index of the node.
   */
  inline unsigned long GetNode(unsigned short node) const { return nodes[node]; }

  /*!
   * \brief Set the nodes shared by the primal grid element.
   * \param[in] node - Local (to the element) index of the node (lines have 2 nodes, triangles 3 nodes etc).
   * \param[in] point - Global index of the node.
   */
  inline void SetNode(unsigned short node, unsigned long point) {
    assert(node < GetnNodes());
    nodes[node] = point;
  }

  /*!
   * \brief Get the elements that surround an element.
   * \param[in] face - Local index of the face.
   * \return Global index of the element.
   */
  inline long GetNeighborElements(unsigned short face) const { return neighborElements[face]; }

  /*!
   * \brief Set the elements that surround an element.
   * \param[in] elem - Global index of the element.
   * \param[in] face - Local index of the face.
   */
  inline void SetNeighborElements(unsigned long elem, unsigned short face) { neighborElements[face] = elem; }

  /*!
   * \brief Make available the length scale of the element.
   * \return The length scale of the element.
   */
  inline su2double GetLengthScale() const { return lenScale; }

  /*!
   * \brief Set the length scale of the element.
   * \param[in] valLenScale - Length scale of the element.
   */
  inline void SetLengthScale(su2double valLenScale) { lenScale = valLenScale; }

  /*!
   * \brief Make available the time level of the element.
   * \return The time level of the element.
   */
  inline unsigned short GetTimeLevel() const { return timeLevel; }

  /*!
   * \brief Set the time level of the element.
   * \param[in] valTimeLevel - Time level of the element.
   */
  inline void SetTimeLevel(unsigned short valTimeLevel) { timeLevel = valTimeLevel; }

  /*!
   * \brief Get the boolean to indicate whether or not this element owns the face
   *        between the current and the adjacent element with index val_face.
   * \param[in] face - Local index of the face.
   * \return   Boolean to indicate whether or not the face is owned by this element.
   */
  inline bool GetOwnerFace(unsigned short face) const { return elementOwnsFace[face]; }

  /*!
   * \brief Set the boolean to indicate whether or not this element owns the face
   *        between the current and the adjacent element with index val_face.
   * \param[in] owner - Whether or not this element owns the face.
   * \param[in] face  - Local index of the face.
   */
  inline void SetOwnerFace(bool owner, unsigned short face) { elementOwnsFace[face] = owner; }

  /*!
   * \brief Get the index of the periodic transformation to the neighboring element.
   * \param[in] face - Local index of the face.
   * \return   Index of the periodic transformation to the neighboring element.
   */
  inline short GetPeriodicIndex(unsigned short face) const { return periodIndexNeighbors[face]; }

  /*!
   * \brief Set the index of the periodic transformation to the neighboring element.
   * \param[in] periodic - Index of the periodic marker to which the face belongs.
   * \param[in] face     - Local index of the face.
   */
  inline void SetPeriodicIndex(unsigned short periodic, unsigned short face) {
    assert(periodic < std::numeric_limits<int8_t>::max());
    periodIndexNeighbors[face] = periodic;
  }

  /*!
   * \brief Get whether or not the Jacobian of the given face is considered constant.
   * \param[in] face - Local index of the face.
   * \return  Whether or not the Jacobian of the face is considered constant.
   */
  inline bool GetJacobianConstantFace(unsigned short face) const { return jacobianFaceIsConstant[face]; }

  /*!
   * \brief Set whether or not the Jacobian of the given face is considered constant.
   * \param[in] jacFaceIsConstant - Boolean to indicate whether or not the Jacobian is constant.
   * \param[in] face              - Local index of the face.
   */
  inline void SetJacobianConstantFace(bool jacFaceIsConstant, unsigned short face) {
    jacobianFaceIsConstant[face] = jacFaceIsConstant;
  }

  /*!
   * \brief Set the center of gravity of an element (including edges).
   * \param[in] nDim - Number of dimensions (2 or 3).
   * \param[in] coord - Coordinates of the element.
   */
  template <class T>
  inline su2double* SetCoordCG(unsigned short nDim, const T& coord) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      coordCG[iDim] = 0.0;
      for (unsigned short iNode = 0; iNode < GetnNodes(); iNode++)
        coordCG[iDim] += coord[iNode][iDim] / su2double(GetnNodes());
    }
    return coordCG;
  }

  /*!
   * \brief Get the center of gravity of an element (including edges).
   * \param[in] dim - Coordinate of the center of gravity.
   * \return Coordinates of the center of gravity.
   */
  inline su2double GetCG(unsigned short dim) const { return coordCG[dim]; }
  inline const su2double* GetCG() const { return coordCG; }

  /*!
   * \brief Set the center of gravity of an element (including edges).
   * \param[in] val_coord - Coordinates of the element.
   */
  inline void SetVolume(su2double valVolume) { volume = valVolume; }

  /*!
   * \brief Get the center of gravity of an element (including edges).
   * \param[in] val_dim - Coordinate of the center of gravity.
   * \return Coordinates of the center of gravity.
   */
  inline su2double GetVolume() const { return volume; }

  /*!
   * \brief Reset the array, which stores whether or not the faces have a constant Jacobian, to false.
   */
  inline void ResetJacobianConstantFaces() {
    for (auto i = 0; i < N_FACES_MAXIMUM; ++i) jacobianFaceIsConstant[i] = false;
  }

  /*!
   * \brief Initialize the information about the neighboring elements.
   * \param[in] nFaces - Number of faces for which neighboring information must be initialized.
   */
  void InitializeNeighbors(unsigned short nFaces);

  /*!
   * \brief A virtual member.
   * \param[in] color - New color of the element.
   */
  inline virtual void SetColor(unsigned long color) {}

  /*!
   * \brief A virtual member.
   * \return The color of the element in the partitioning.
   */
  inline virtual unsigned long GetColor() const { return std::numeric_limits<unsigned long>::max(); }

  /*!
   * \brief Get the element global index in a parallel computation.
   * \return Global index of the element in a parallel computation.
   */
  inline unsigned long GetGlobalIndex() const { return globalIndexDomainElement; }

  /*!
   * \brief Set the global index for an element in a parallel computation.
   * \return Global index of an element in a parallel computation.
   */
  inline void SetGlobalIndex(unsigned long globalindex) { globalIndexDomainElement = globalindex; }

  /*!
   * \brief Set the index of the domain element of which this boundary element is a face.
   * \param[in] domainelement - Value to set.
   */
  inline void SetDomainElement(unsigned long domainelement) { globalIndexDomainElement = domainelement; }

  /*!
   * \brief Get the index of the domain element of which this boundary element is a face.
   */
  inline unsigned long GetDomainElement() const { return globalIndexDomainElement; }

  /*!
   * \brief A pure virtual member.
   */
  virtual void ChangeOrientation() = 0;

  /*!
   * \brief A pure virtual member.
   * \return Type of the element using VTK nomenclature.
   */
  inline virtual unsigned short GetRotationType() const { return 0; }

  /*!
   * \brief A pure virtual member.
   * \param[in] rotationType - Kind of rotation/traslation that must be applied.
   */
  inline virtual void SetRotationType(unsigned short rotationType) {}

  /*-- The following pure virtual functions are overridden in
   * CPrimalGridWithConnectivity, except for the FEM classes. --*/

  /*!
   * \brief Get number of nodes of the element.
   * \return Number of nodes.
   */
  virtual unsigned short GetnNodes() const = 0;

  /*!
   * \brief Get number of faces of the element.
   * \return Number of faces.
   */
  virtual unsigned short GetnFaces() const = 0;

  /*!
   * \brief Get number of nodes of a face of the element.
   * \param[in] face - Index of the face among all faces of the element.
   * \return Number of nodes contained in the face.
   */
  inline virtual unsigned short GetnNodesFace(unsigned short face) const { return 0; }

  /*!
   * \brief Get the maximum number of nodes contained in a face of the element.
   * \return Maximum number of nodes contained in a face.
   */
  virtual unsigned short GetMaxNodesFace() const = 0;

  /*!
   * \brief Get nodes contained in a face.
   * \param[in] face - Index of the face among all faces of the element.
   * \param[in] index - Index of the node among all nodes of the face.
   * \return - Index of the node among all nodes of the element.
   */
  virtual unsigned short GetFaces(unsigned short face, unsigned short index) const = 0;

  /*!
   * \brief Get number of neighbor nodes of a node.
   * \param[in] node - Index of node among all nodes of the element.
   * \return Number of neighbor nodes.
   */
  virtual unsigned short GetnNeighborNodes(unsigned short node) const = 0;

  /*!
   * \brief Get neighbor nodes of a node.
   * \param[in] node - Index of node N among all nodes of the element.
   * \param[in] index - Index of the neighbor node among all neighbor nodes of the node N.
   * \return Index of neighbor node among all nodes of the element.
   */
  virtual unsigned short GetNeighborNodes(unsigned short node, unsigned short index) const = 0;

  /*!
   * \brief Get VTK type.
   * \return Type of element using the VTK nomenclature.
   */
  virtual unsigned short GetVTKType() const = 0;

  /*-- Until here --*/

  /*!
   * \brief Virtual function, that must be overwritten by the derived class, if needed.
   * \param[out] nFaces         - Number of faces of this element.
   * \param[out] nPointsPerFace - Number of corner points for each of the faces.
   * \param[out] faceConn       - Global IDs of the corner points of the faces.
   */
  inline virtual void GetCornerPointsAllFaces(unsigned short& nFaces, unsigned short nPointsPerFace[],
                                              unsigned long faceConn[6][4]) const {}

  /*!
   * \brief Virtual function to make available the global ID of this element.
   * \return The global ID of this element.
   */
  inline virtual unsigned long GetGlobalElemID() const { return 0; }

  /*!
   * \brief Virtual function to make available the global offset of the solution DOFs.
   * \return The global offset of the solution DOFs.
   */
  inline virtual unsigned long GetGlobalOffsetDOFsSol() const { return 0; }

  /*!
   * \brief Virtual function to make available the polynomial degree of the grid.
   * \return The polynomial degree of the grid.
   */
  inline virtual unsigned short GetNPolyGrid() const { return 0; }

  /*!
   * \brief Virtual function to make available the polynomial degree of the solution.
   * \return The polynomial degree of the solution.
   */
  inline virtual unsigned short GetNPolySol() const { return 0; }

  /*!
   * \brief Virtual function to make available the number of DOFs of the grid in the element.
   * \return The number of DOFs of the Grid in the element.
   */
  inline virtual unsigned short GetNDOFsGrid() const { return 0; }

  /*!
   * \brief Virtual function to make available the number of DOFs of the solution in the element.
   * \return The number of DOFs of the solution in the element.
   */
  inline virtual unsigned short GetNDOFsSol() const { return 0; }

  /*!
   * \brief Virtual function to get whether or not the Jacobian is considered constant.
   * \return True if the Jacobian is (almost) constant and false otherwise.
   */
  inline virtual bool GetJacobianConsideredConstant() const { return false; }

  /*!
   * \brief Virtual function to set the value of JacobianConsideredConstant.
   * \param[in] jacobianConsideredConstant - The value to be set for JacobianConsideredConstant.
   */
  inline virtual void SetJacobianConsideredConstant(bool jacobianConsideredConstant) {}

  /*!
   * \brief Virtual function to correct the offset of the global DOFs.
   * \param[in] offsetRank - The offset that must be added for this rank.
   */
  inline virtual void AddOffsetGlobalDOFs(const unsigned long offsetRank) {}

  /*!
   * \brief Virtual function to add the given donor ID to the donor elements for the wall function treatment.
   * \param[in] donorElement - Element to be added to donor elements.
   */
  inline virtual void AddDonorWallFunctions(const unsigned long donorElement) {}

  /*!
   * \brief Virtual function to make available the number of donor elements for the wall function treatment.
   * \return The number of donor elements.
   */
  inline virtual unsigned short GetNDonorsWallFunctions() const { return 0; }

  /*!
   * \brief Virtual function to make available the pointer to the vector for the donor elements
            for the wall function treatment.
   * \return The pointer to the data of donorElementsWallFunctions.
   */
  inline virtual unsigned long* GetDonorsWallFunctions() { return nullptr; }
  inline virtual const unsigned long* GetDonorsWallFunctions() const { return nullptr; }

  /*!
   * \brief Virtual function to set the global ID's of the donor elements for the wall function treatment.
   * \param[in] donorElements - Vector, which contain the donor elements.
   */
  inline virtual void SetDonorsWallFunctions(const std::vector<unsigned long>& donorElements) {}

  /*!
   * \brief Virtual function to remove the multiple donors for the wall function treatment.
   */
  inline virtual void RemoveMultipleDonorsWallFunctions() {}
};

/*! \class CPrimalGridWithConnectivity
 * \brief Override the connectivity getters of CPrimalGrid.
 *
 * \details Non-FEM primal grid classes like CLine, CTriangle etc
 * are derived from CPrimalGridWithConnectivity<CLineConnectivity> etc.
 * The Connectivity class must have the following static members of
 * type unsigned short / unsigned short array, typically constexpr:
 * - nNodes: Number of nodes of the element.
 * - nFaces:  Number of faces of the element.
 * - nNodesFace[]: Number of nodes of each face of the element.
 * - maxNodesFace: Maximum number of nodes for a face.
 * - Faces[][]: Matrix to store the local nodes of all the faces.
 * - nNeighbor_Nodes[]: Number of neighbor nodes of each node of the element.
 * - Neighbor_Nodes[][]: Matrix to store the neighbors of all the nodes.
 * - VTK_Type: Type of element using VTK nomenclature.
 *
 * The getter functions for connectivity in CPrimalGrid have final overrides
 * in this class, accessing the static members of Connectivity.
 *
 * \tparam Connectivity - class defining the connectivity structure
 */
template <typename Connectivity>
class CPrimalGridWithConnectivity : public CPrimalGrid {
 public:
  CPrimalGridWithConnectivity(bool valFem) : CPrimalGrid(valFem, Connectivity::N_NODES, Connectivity::N_FACES) {}

  inline unsigned short GetnNodes() const final { return Connectivity::N_NODES; }

  inline unsigned short GetnFaces() const final { return Connectivity::N_FACES; }

  inline unsigned short GetnNodesFace(unsigned short face) const final {
    assert(face < Connectivity::N_FACES);
    return Connectivity::N_NODES_FACE[face];
  }

  inline unsigned short GetMaxNodesFace() const final { return Connectivity::MAX_NODES_FACE; }

  inline unsigned short GetFaces(unsigned short face, unsigned short index) const final {
    assert(face < GetnFaces() && index < GetnNodesFace(face));
    return Connectivity::FACES[face][index];
  }

  inline unsigned short GetnNeighborNodes(unsigned short node) const final {
    assert(node < Connectivity::N_NODES);
    return Connectivity::N_NEIGHBOR_NODES[node];
  }

  inline unsigned short GetNeighborNodes(unsigned short node, unsigned short index) const final {
    assert(node < Connectivity::N_NODES && index < GetnNeighborNodes(node));
    return Connectivity::NEIGHBOR_NODES[node][index];
  }

  inline unsigned short GetVTKType() const final { return Connectivity::VTK_TYPE; }
};
