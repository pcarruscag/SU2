/*!
 * \file CDiscAdjFEABoundVariable.hpp
 * \brief Main class for defining the variables of the adjoint FEA solver at the boundary.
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

#include "CDiscAdjVariable.hpp"
#include "../../../Common/include/containers/CVertexMap.hpp"

/*!
 * \class CDiscAdjFEABoundVariable
 * \ingroup DiscAdj
 * \brief Main class for defining the variables on the FEA boundaries for adjoint applications.
 * \author R. Sanchez.
 * \version 8.5.0 "Harrier"
 */
class CDiscAdjFEABoundVariable final : public CDiscAdjVariable {
private:

  MatrixType flowTractionSens;        /*!< \brief Adjoint of the flow tractions. */
  MatrixType sourceTermDispAdjoint;   /*!< \brief Source term applied into the displacement
                                                   adjoint coming from external solvers. */
  MatrixType sourceTermVelAdjoint;

  CVertexMap<unsigned> vertexMap;      /*!< \brief Object that controls accesses to the variables of this class. */

public:
  /*!
   * \overload
   * \param[in] sol - Pointer to the adjoint value (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CDiscAdjFEABoundVariable(const su2double *sol, unsigned long npoint, unsigned long ndim,
                           unsigned long nvar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CDiscAdjFEABoundVariable() override = default;

  /*!
   * \brief Allocate member variables for points marked as vertex (via "Set_isVertex").
   * \param[in] config - Definition of the particular problem.
   */
  void AllocateBoundaryVariables(CConfig *config);

  /*!
   * \brief Set the FSI force sensitivity at the node
   * \param[in] iDim - spacial component
   * \param[in] val - value of the Sensitivity
   */
  inline void SetFlowTractionSensitivity(unsigned long iPoint, unsigned long iDim, su2double val) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    flowTractionSens(iPoint,iDim) = val;
  }

  /*!
   * \brief Get the FSI force sensitivity at the node
   * \param[in] iDim - spacial component
   * \return value of the Sensitivity
   */
  inline su2double GetFlowTractionSensitivity(unsigned long iPoint, unsigned long iDim) const override {
    if (!vertexMap.GetVertexIndex(iPoint)) return 0.0;
    return flowTractionSens(iPoint,iDim);
  }

  /*!
   * \brief Set the source term applied into the displacement adjoint coming from external solvers
   * \param[in] iDim - spacial component
   * \param[in] val - value of the source term
   */
  inline void SetSourceTermDispAdjoint(unsigned long iPoint, unsigned long iDim, su2double val) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    sourceTermDispAdjoint(iPoint,iDim) = val;
  }
  inline void SetSourceTermVelAdjoint(unsigned long iPoint, unsigned long iDim, su2double val) override {
    if (!vertexMap.GetVertexIndex(iPoint)) return;
    sourceTermVelAdjoint(iPoint,iDim) = val;
  }

  /*!
   * \brief Get the source term applied into the displacement adjoint coming from external solvers
   * \param[in] iDim - spacial component
   * \return value of the source term
   */
  inline su2double GetSourceTermDispAdjoint(unsigned long iPoint, unsigned long iDim) const override {
    if (!vertexMap.GetVertexIndex(iPoint)) return 0.0;
    return sourceTermDispAdjoint(iPoint,iDim);
  }
  inline su2double GetSourceTermVelAdjoint(unsigned long iPoint, unsigned long iDim) const override {
    if (!vertexMap.GetVertexIndex(iPoint)) return 0.0;
    return sourceTermVelAdjoint(iPoint,iDim);
  }

  /*!
   * \brief Get whether a node is on the boundary
   */
  inline bool GetIsVertex(unsigned long iPoint) const override {
    return vertexMap.GetIsVertex(iPoint);
  }

  /*!
   * \brief Set whether a node is on the boundary
   */
  inline void SetIsVertex(unsigned long iPoint, bool isVertex) override {
    vertexMap.SetIsVertex(iPoint,isVertex);
  }

};
