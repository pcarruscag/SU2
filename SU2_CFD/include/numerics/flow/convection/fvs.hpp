/*!
 * \file fvs.hpp
 * \brief Declarations of classes for Flux-Vector-Spliting schemes,
 *        the implementations are in fvs.cpp.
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

#include "../../CNumerics.hpp"

/*!
 * \class CUpwMSW_Flow
 * \brief Class for solving a flux-vector splitting method by Steger & Warming, modified version.
 * \ingroup ConvDiscr
 * \author S. Copeland
 */
class CUpwMSWFlow final : public CNumerics {
 private:
  static constexpr auto MAXNVAR = MAXNDIM + 2;

  const su2double alpha;
  const bool dynamicGrid;

  su2double bufJacobianI[MAXNVAR * MAXNVAR], bufJacobianJ[MAXNVAR * MAXNVAR];
  su2double* jacobianI[MAXNVAR]; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double* jacobianJ[MAXNVAR]; /*!< \brief The Jacobian w.r.t. point j after computation. */

  su2double fc[MAXNVAR];

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwMSWFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;
};
