/*!
 * \file pressure_based.hpp
 * \brief Declaration of numerics classes for convective schemes for
 *        the pressure based solver, the implementation is in pressure_based.cpp.
 * \author T. Aalbers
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
 * \class CPBConvection_Base
 * \brief Class for computing a linear centered scheme.
 * \ingroup ConvDiscr
 * \author T. Aalbers
 */
class CPBConvectionBase : public CNumerics {
protected:

  bool implicit, dynamicGrid, energy, variableDensity;

  unsigned short iDim, jDim, iVar, jVar;

  su2double *advectedVelocity = nullptr, advectedEnthalpy;
  su2double *flux = nullptr;
  su2double **jacobianI = nullptr;
  su2double **jacobianJ = nullptr;

  su2double meanDensity;
  su2double dRhodhI, dRhodhJ, temperatureI, temperatureJ;

  su2double weightJacobianI, weightJacobianJ;

  /*!
   * \brief Function which defines the advected quantities
   */
  void virtual ComputeAdvectedQuantities(void) = 0;

  /*!
   * \brief Function which defines jacobian weights
   */
  void virtual ComputeJacobianWeights(void) = 0;

  /*!
   * \brief Function which defines the Jacobian
   */
  void ComputeJacobian(su2double density, const su2double *velocity,
                       su2double enthalpy, su2double dRhodh,
                       su2double scale, su2double **projJacTensor);

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CPBConvectionBase(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CPBConvectionBase(void) override;

  /*!
   * \brief Compute the flow residual.
   * \param[out] val_resconv - Pointer to the convective residual.
   * \param[out] val_Jacobian_i - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] val_Jacobian_j - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};

/*!
 * \class CPBConvection_Central
 * \brief Class for computing a centered scheme.
 * \ingroup ConvDiscr
 * \author T. Aalbers
 */
class CPBConvectionCentral : public CPBConvectionBase {

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CPBConvectionCentral(unsigned short valNDim, unsigned short valNVar, CConfig *config)
    : CPBConvectionBase(valNDim, valNVar, config) {}

  /*!
   * \brief Function which defines the advected quantities
   */
  void ComputeAdvectedQuantities(void) final;

  /*!
   * \brief Function which defines jacobian weights
   */
  void ComputeJacobianWeights(void) final;

};


/*!
 * \class CPBConvection_Upwind
 * \brief Class for computing an upwind scheme.
 * \ingroup ConvDiscr
 * \author T. Aalbers
 */
class CPBConvectionUpwind : public CPBConvectionBase {

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CPBConvectionUpwind(unsigned short valNDim, unsigned short valNVar, CConfig *config)
    : CPBConvectionBase(valNDim, valNVar, config) {}

  /*!
   * \brief Function which defines the advected quantities
   */
  void ComputeAdvectedQuantities(void) final;

  /*!
   * \brief Function which defines jacobian weights
   */
  void ComputeJacobianWeights(void) final;

};
