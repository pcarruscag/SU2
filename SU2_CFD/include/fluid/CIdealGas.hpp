/*!
 * \file CIdealGas.hpp
 * \brief Defines the ideal gas model.
 * \author S. Vitale, G. Gori, M. Pini, A. Guardone, P. Colonna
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

#include "CFluidModel.hpp"

/*!
 * \class CIdealGas
 * \brief Child class for defining the ideal gas model.
 * \author: S.Vitale, M.Pini.
 */
class CIdealGas : public CFluidModel {
 protected:
  su2double gamma{0.0};           /*!< \brief Ratio of Specific Heats. */
  su2double gammaMinusOne{0.0}; /*!< \brief Ratio of Specific Heats Minus One. */
  su2double gasConstant{0.0};    /*!< \brief Gas Constant. */
  bool computeEntropy{true};      /*!< \brief Whether or not to compute entropy. */

 public:
  /*!
   * \brief Constructor of the class.
   */
  CIdealGas(su2double gamma, su2double r, bool compEntropy = true);

  /*!
   * \brief Set the Dimensionless State using Density and Internal Energy
   * \param[in] rho - first thermodynamic variable.
   * \param[in] e - second thermodynamic variable.
   */
  void SetTDStateRhoe(su2double rho, su2double e) override;

  /*!
   * \brief Set the Dimensionless State using Pressure  and Temperature
   * \param[in] p - first thermodynamic variable.
   * \param[in] t - second thermodynamic variable.
   */
  void SetTDStatePT(su2double p, su2double t) override;

  /*!
   * \brief Set the Dimensionless State using Pressure and Density
   * \param[in] p - first thermodynamic variable.
   * \param[in] rho - second thermodynamic variable.
   */
  void SetTDStatePrho(su2double p, su2double rho) override;

  /*!
   * \brief Set the Dimensionless Internal Energy using Pressure and Density
   * \param[in] p - first thermodynamic variable.
   * \param[in] rho - second thermodynamic variable.
   */
  void SetEnergyPrho(su2double p, su2double rho) override;

  /*!
   * \brief Set the Dimensionless State using Enthalpy and Entropy
   * \param[in] th1 - first thermodynamic variable (h).
   * \param[in] th2 - second thermodynamic variable (s).
   *
   */
  void SetTDStateHs(su2double h, su2double s) override;

  /*!
   * \brief Set the Dimensionless State using Density and Temperature
   * \param[in] th1 - first thermodynamic variable (rho).
   * \param[in] th2 - second thermodynamic variable (T).
   *
   */
  void SetTDStateRhoT(su2double rho, su2double t) override;

  /*!
   * \brief Set the Dimensionless State using Pressure and Entropy
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (s).
   */
  void SetTDStatePs(su2double p, su2double s) override;

  /*!
   * \brief compute some derivatives of enthalpy and entropy needed for subsonic inflow BC
   * \param[in] InputSpec - Input pair for FLP calls ("Pv").
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (v).
   *
   */
  void ComputeDerivativeNRBCPrho(su2double p, su2double rho) override;
};
