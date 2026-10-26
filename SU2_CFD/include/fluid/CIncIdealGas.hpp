/*!
 * \file CIncIdealGas.hpp
 * \brief Defines the incompressible Ideal Gas model.
 * \author T. Economon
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
 * \class CIncIdealGas
 * \brief Child class for defining an incompressible ideal gas model.
 * \author: T. Economon
 */
class CIncIdealGas final : public CFluidModel {
 public:
  /*!
   * \brief Constructor of the class.
   */
  CIncIdealGas(su2double valCp, su2double valGasConstant, su2double operatingPressure, su2double valStdRefTempND) {
    /*--- In the incompressible ideal gas model, the thermodynamic pressure
  is decoupled from the governing equations and held constant. The
  density is therefore only a function of temperature variations. ---*/
    gasConstant = valGasConstant;
    pressure = operatingPressure;
    gamma = 1.0;
    cp = valCp;
    cv = cp;
    stdRefTempND = valStdRefTempND;
  }

  /*!
   * \brief Set the Dimensionless State using Temperature.
   * \param[in] t - Temperature value at the point.
   */
  void SetTDStateT(su2double t, const su2double* scalars = nullptr) override {
    /*--- The EoS only depends upon temperature. ---*/
    temperature = t;
    density = pressure / (temperature * gasConstant);
    enthalpy = cp * (temperature - stdRefTempND);  // Sensible enthalpy relative to REF_TEMP
  }

  /*!
   * \brief Set the Dimensionless State using Enthalpy.
   * \param[in] valEnthalpy - Enthalpy value at the point.
   */
  void SetTDStateH(su2double valEnthalpy, const su2double* scalars = nullptr) override {
    enthalpy = valEnthalpy;
    temperature = enthalpy / cp + stdRefTempND;  // Temperature from sensible enthalpy
    density = pressure / (temperature * gasConstant);
  }

 private:
  su2double gasConstant{0.0};  /*!< \brief Gas Constant. */
  su2double gamma{0.0};        /*!< \brief Heat Capacity Ratio. */
  su2double stdRefTempND{0.0}; /*!< \brief Nondimensional standard reference temperature for enthalpy. */
};
