/*!
 * \file CLinearElasticity.hpp
 * \brief Headers of the CLinearElasticity class.
 * \author F. Palacios, A. Bueno, T. Economon, S. Padron.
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
#include "CVolumetricMovement.hpp"
#include "../linear_algebra/CSysMatrix.hpp"
#include "../linear_algebra/CSysVector.hpp"
#include "../linear_algebra/CSysSolve.hpp"

/*!
 * \class CLinearElasticity
 * \brief Class for moving the volumetric numerical grid using the linear elasticity analogy.
 * \author F. Palacios, A. Bueno, T. Economon, S. Padron.
 */
class CLinearElasticity final : public CVolumetricMovement {
 protected:
  unsigned short nVar; /*!< \brief Number of variables. */

  unsigned long nPoint;       /*!< \brief Number of points. */
  unsigned long nPointDomain; /*!< \brief Number of points in the domain. */

  unsigned long nIterMesh; /*!< \brief Number of iterations in the mesh update. +*/

  CSysMatrix<su2mixedfloat> stiffMatrix; /*!< \brief Stiffness matrix of the elasticity problem. */
  CSysSolve<su2mixedfloat> system;       /*!< \brief Linear solver/smoother. */
  CSysVector<su2double> linSysSol;
  CSysVector<su2double> linSysRes;

 public:
  /*!
   * \brief Constructor of the class.
   */
  CLinearElasticity(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CLinearElasticity() override;

  /*!
   * \brief Grid deformation using the spring analogy method.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] updateGeo - Update geometry.
   * \param[in] derivative - Compute the derivative (disabled by default). Does not actually deform the grid if enabled.
   */
  void SetVolumeDeformation(CGeometry* geometry, CConfig* config, bool updateGeo, bool derivative,
                            bool forwardProjectionDerivative) override;

 private:
  /*!
   * \brief Update the value of the coordinates after the grid movement.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void UpdateGridCoord(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Update the derivatives of the coordinates after the grid movement.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void UpdateGridCoordDerivatives(CGeometry* geometry, CConfig* config, bool forwardProjectionDerivative);

  /*!
   * \brief Compute the minimum distance to the nearest solid surface.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeSolidWallDistance(CGeometry* geometry, CConfig* config, su2double& minDistance,
                                su2double& maxDistance) const;

  /*!
   * \brief Compute the stiffness matrix for grid deformation using spring analogy.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \return Value of the length of the smallest edge of the grid.
   */
  su2double SetFEAMethodContributionsElem(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Build the stiffness matrix for a 3-D hexahedron element. The result will be placed in StiffMatrix_Elem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] stiffMatrixElem - Element stiffness matrix to be filled.
   * \param[in] coordCorners - Index value for Node 1 of the current hexahedron.
   * \param[in] pointCorners - Index values for element corners
   * \param[in] nNodes - Number of nodes defining the element.
   * \param[in] scale
   */
  void SetFEAStiffMatrix2D(CGeometry* geometry, CConfig* config, su2double** stiffMatrixElem,
                           unsigned long pointCorners[8], su2double coordCorners[8][3], unsigned short nNodes,
                           su2double elemVolume, su2double elemDistance);

  /*!
   * \brief Build the stiffness matrix for a 3-D hexahedron element. The result will be placed in StiffMatrix_Elem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] stiffMatrixElem - Element stiffness matrix to be filled.
   * \param[in] coordCorners - Index value for Node 1 of the current hexahedron.
   * \param[in] pointCorners - Index values for element corners
   * \param[in] nNodes - Number of nodes defining the element.
   * \param[in] scale
   */
  void SetFEAStiffMatrix3D(CGeometry* geometry, CConfig* config, su2double** stiffMatrixElem,
                           unsigned long pointCorners[8], su2double coordCorners[8][3], unsigned short nNodes,
                           su2double elemVolume, su2double elemDistance);

  /*!
   * \brief Add the stiffness matrix for a 2-D triangular element to the global stiffness matrix for the entire mesh
   * (node-based). \param[in] geometry - Geometrical definition of the problem. \param[in] stiffMatrixElem - Element
   * stiffness matrix to be filled. \param[in] pointCorners - Index values for element corners \param[in] nNodes -
   * Number of nodes defining the element.
   */
  void AddFEAStiffMatrix(CGeometry* geometry, su2double** stiffMatrixElem, unsigned long pointCorners[8],
                         unsigned short nNodes);

  /*!
   * \brief Shape functions and derivative of the shape functions
   * \param[in] xi - Local coordinates.
   * \param[in] eta - Local coordinates.
   * \param[in] zeta - Local coordinates.
   * \param[in] coordCorners - Coordiantes of the corners.
   * \param[in] dShapeFunction - Shape function information
   */
  su2double ShapeFuncHexa(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                          su2double dShapeFunction[8][4]);

  /*!
   * \brief Shape functions and derivative of the shape functions
   * \param[in] xi - Local coordinates.
   * \param[in] eta - Local coordinates.
   * \param[in] zeta - Local coordinates.
   * \param[in] coordCorners - Coordiantes of the corners.
   * \param[in] dShapeFunction - Shape function information
   */
  su2double ShapeFuncTetra(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                           su2double dShapeFunction[8][4]);

  /*!
   * \brief Shape functions and derivative of the shape functions
   * \param[in] xi - Local coordinates.
   * \param[in] eta - Local coordinates.
   * \param[in] zeta - Local coordinates.
   * \param[in] coordCorners - Coordiantes of the corners.
   * \param[in] dShapeFunction - Shape function information
   */
  su2double ShapeFuncPyram(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                           su2double dShapeFunction[8][4]);

  /*!
   * \brief Shape functions and derivative of the shape functions
   * \param[in] xi - Local coordinates.
   * \param[in] eta - Local coordinates.
   * \param[in] zeta - Local coordinates.
   * \param[in] coordCorners - Coordiantes of the corners.
   * \param[in] dShapeFunction - Shape function information
   */
  su2double ShapeFuncPrism(su2double xi, su2double eta, su2double zeta, su2double coordCorners[8][3],
                           su2double dShapeFunction[8][4]);

  /*!
   * \brief Shape functions and derivative of the shape functions
   * \param[in] xi - Local coordinates.
   * \param[in] eta - Local coordinates.
   * \param[in] coordCorners - Coordiantes of the corners.
   * \param[in] dShapeFunction - Shape function information
   */
  su2double ShapeFuncTriangle(su2double xi, su2double eta, su2double coordCorners[8][3],
                              su2double dShapeFunction[8][4]);

  /*!
   * \brief Shape functions and derivative of the shape functions
   * \param[in] xi - Local coordinates.
   * \param[in] eta - Local coordinates.
   * \param[in] coordCorners - Coordiantes of the corners.
   * \param[in] dShapeFunction - Shape function information
   */
  su2double ShapeFuncQuadrilateral(su2double xi, su2double eta, su2double coordCorners[8][3],
                                   su2double dShapeFunction[8][4]);

  /*!
   * \brief Check the domain points vertex that are going to be moved.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetDomainDisplacements(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Check the boundary vertex that are going to be moved.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetBoundaryDisplacements(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Set the derivatives of the boundary nodes.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetBoundaryDerivatives(CGeometry* geometry, CConfig* config, bool forwardProjectionDerivative);
};
