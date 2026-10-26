/*!
 * \file radiation.hpp
 * \brief Declaration and inlines of the classes used to compute
 *        residual terms in radiation problems.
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

#include "CNumerics.hpp"

class CNumericsRadiation : public CNumerics {
protected:
  bool implicit, incompressible;
  const su2double *radVarI;              /*!< \brief Vector of radiation variables at point i. */
  const su2double *radVarJ;              /*!< \brief Vector of radiation variables at point j. */
  CMatrixView<const su2double> radVarGradI;  /*!< \brief Gradient of turbulent variables at point i. */
  CMatrixView<const su2double> radVarGradJ;  /*!< \brief Gradient of turbulent variables at point j. */
  su2double absorptionCoeff;             /*!< \brief Absorption coefficient. */
  su2double scatteringCoeff;             /*!< \brief Scattering coefficient. */

  su2double temperatureRef;  /*!< \brief Reference temperature for redimensionalization of P1 solver. */

public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CNumericsRadiation(unsigned short valNDim, unsigned short valNVar, const CConfig *config);

  /*!
   * \brief Set the value of the radiation variable.
   * \param[in] radvarI - Value of the turbulent variable at point i.
   * \param[in] radvarJ - Value of the turbulent variable at point j.
   */
  inline void SetRadVar(const su2double *radvarI, const su2double *radvarJ) final {
    radVarI = radvarI;
    radVarJ = radvarJ;
  }

  /*!
   * \brief Set the gradient of the radiation variables.
   * \param[in] radvarGradI - Gradient of the turbulent variable at point i.
   * \param[in] radvarGradJ - Gradient of the turbulent variable at point j.
   */
  inline void SetRadVarGradient(CMatrixView<const su2double> radvarGradI,
                                CMatrixView<const su2double> radvarGradJ) final {
    radVarGradI = radvarGradI;
    radVarGradJ = radvarGradJ;
  }

};


class CSourceP1 final : public CNumericsRadiation {
private:
  su2double blackBodyIntensity;
  su2double energyI, temperatureI;

public:
  /*!
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceP1(unsigned short valNDim, unsigned short valNVar, const CConfig *config);

  /*!
   * \brief Source term integration of the P1 model.
   * \param[out] residual - Pointer to the residual vector.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double *residual, su2double **jacobianI, CConfig *config) override;

};

class CAvgGradCorrectedP1 final : public CNumericsRadiation {
 private:
  su2double gammaP1;  /*!< \brief P1 parameter */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradCorrectedP1(unsigned short valNDim, unsigned short valNVar, const CConfig *config);

  /*!
   * \brief Compute the viscous residual of the P1 equation.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double *residual, su2double **jacobianI,
                       su2double **jacobianJ, CConfig *config) override;

};
