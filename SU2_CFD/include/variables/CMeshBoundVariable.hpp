/*!
 * \file CMeshBoundVariable.hpp
 * \brief Declaration and inlines of the class
 *        to define the variables of the mesh movement at the moving boundaries.
 * \author Ruben Sanchez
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

#include "CMeshVariable.hpp"
#include "../../../Common/include/containers/CVertexMap.hpp"

class CMeshBoundVariable final : public CMeshVariable {
private:

  MatrixType boundaryDisplacement;  /*!< \brief Store the reference coordinates of the mesh. */
  MatrixType boundaryVelocity;      /*!< \brief Store the boundary velocities of the mesh. */
  CVertexMap<unsigned> vertexMap;    /*!< \brief Object that controls accesses to the variables of this class. */

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] val_coor - Values of the coordinates (initialization value).
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CMeshBoundVariable(unsigned long npoint, unsigned long ndim, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CMeshBoundVariable() override = default;

  /*!
   * \brief Allocate member variables for points marked as vertex (via "Set_isVertex").
   * \param[in] config - Definition of the particular problem.
   */
  void AllocateBoundaryVariables(CConfig *config);

  /*!
   * \brief Get the value of the displacement imposed at the boundary.
   * \return Value of the boundary displacement.
   */
  inline su2double GetBoundDisp(unsigned long iPoint, unsigned long iDim) const override {
    if (!vertexMap.GetVertexIndex(iPoint)) return 0.0;
    return boundaryDisplacement(iPoint,iDim);
  }

  /*!
   * \brief Set the boundary displacements.
   * \param[in] boundDisp - Pointer to the boundary displacements.
   */
  inline void SetBoundDisp(unsigned long iPoint, const su2double *boundDisp) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    for (unsigned long iDim = 0; iDim < nDim; iDim++) boundaryDisplacement(iPoint,iDim) = boundDisp[iDim];
  }

  /*!
   * \brief Set the boundary displacement.
   * \param[in] iDim - Index of the dimension of interest.
   * \param[in] boundDisp - Value of the boundary displacements.
   */
  inline void SetBoundDisp(unsigned long iPoint, unsigned long iDim, su2double boundDisp) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    boundaryDisplacement(iPoint,iDim) = boundDisp;
  }

  /*!
   * \brief Get the value of the displacement imposed at the boundary.
   * \return Value of the boundary velocity.
   */
  inline su2double GetBoundVel(unsigned long iPoint, unsigned long iDim) const override {
    if (!vertexMap.GetVertexIndex(iPoint)) return 0.0;
    return boundaryVelocity(iPoint,iDim);
  }

    /*!
   * \brief Set the boundary displacements.
   * \param[in] boundVel - Pointer to the boundary velocities.
   */
  inline void SetBoundVel(unsigned long iPoint, const su2double *boundVel) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    for (unsigned long iDim = 0; iDim < nDim; iDim++) boundaryVelocity(iPoint,iDim) = boundVel[iDim];
  }

  /*!
   * \brief Set the boundary velocity.
   * \param[in] iDim - Index of the dimension of interest.
   * \param[in] boundVel - Value of the boundary velocities.
   */
  inline void SetBoundVel(unsigned long iPoint, unsigned long iDim, su2double boundVel) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    boundaryVelocity(iPoint,iDim) = boundVel;
  }

  /*!
   * \brief Register the boundary displacements of the mesh.
   */
  void RegisterBoundDisp() override;

  /*!
   * \brief Recover the value of the adjoint of the boundary displacements.
   */
  inline void GetAdjointBoundDisp(unsigned long iPoint, su2double *adjDisp) const override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    for (unsigned long iVar = 0; iVar < nVar; iVar++) {
        adjDisp[iVar] = SU2_TYPE::GetDerivative(boundaryDisplacement(iPoint,iVar));
    }
  }

  /*!
   * \brief Get whether a node is on the boundary.
   */
  inline bool GetIsVertex(unsigned long iPoint) const override {
    return vertexMap.GetIsVertex(iPoint);
  }

  /*!
   * \brief Set whether a node is on the boundary.
   */
  inline void SetIsVertex(unsigned long iPoint, bool isVertex) override {
    vertexMap.SetIsVertex(iPoint,isVertex);
  }

  /*!
   * \brief Get the vertex map used by this class.
   */
  inline const CVertexMap<unsigned>& GetVertexMap() const { return vertexMap; }

};
