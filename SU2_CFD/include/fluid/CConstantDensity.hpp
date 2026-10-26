/*!
 * \file CConstantDensity.hpp
 * \brief Defines the incompressible constant density model.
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
 * \class CConstantDensity
 * \brief Child class for defining a constant density gas model (incompressible only).
 * \author: T. Economon
 */
class CConstantDensity final : public CFluidModel {
 public:
  /*!
   * \brief Constructor of the class.
   */
  CConstantDensity(su2double valDensity, su2double valCp, su2double temperatureRef) {
    density = valDensity;
    cp = valCp;
    cv = valCp;
    stdRefTempND = temperatureRef;
  }

  /*!
   * \brief Set the Dimensionless State using Temperature.
   * \param[in] t - Temperature value at the point.
   */
  void SetTDStateT(su2double t, const su2double* scalars = nullptr) override {
    /* Density is constant and thermodynamic pressure is
       not required for incompressible, constant density flows,
       but the energy equation can still be computed as a
       decoupled equation. Hence, we update the value.
       Note Cp = Cv, (gamma = 1).*/
    temperature = t;
    enthalpy = cp * (temperature - stdRefTempND);  // Sensible enthalpy relative to STD_REF_TEMP
  }

  /*!
   * \brief Set the Dimensionless State using Enthalpy.
   * \param[in] valEnthalpy - Enthalpy value at the point.
   * \param[in] scalars - not used here.
   */
  void SetTDStateH(su2double valEnthalpy, const su2double* scalars = nullptr) override {
    enthalpy = valEnthalpy;
    temperature = enthalpy / cp + stdRefTempND;  // Temperature from sensible enthalpy
  }

 private:
  su2double stdRefTempND{0.0}; /*!< \brief Nondimensional standard reference temperature for enthalpy. */
};
