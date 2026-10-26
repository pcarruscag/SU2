/*!
 * \file CIncIdealGasPolynomial.hpp
 * \brief Defines the incompressible Ideal Gas model with polynomial Cp.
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

#include <array>

#include "CFluidModel.hpp"

/*!
 * \class CIncIdealGasPolynomial
 * \brief Child class for defining a custom incompressible ideal gas model.
 * \author: T. Economon
 */
template <int N>
class CIncIdealGasPolynomial final : public CFluidModel {
 public:
  /*!
   * \brief Constructor of the class.
   */
  CIncIdealGasPolynomial(su2double valGasConstant, su2double operatingPressure, su2double temperatureRef) {
    /* In the incompressible ideal gas model, the thermodynamic pressure is decoupled
    from the governing equations and held constant. The density is therefore only a
    function of temperature variations. We also use a molecular weight (g/mol) and the
    universal gas constant to compute the specific gas constant for the fluid. The gas
    is incompressible, so Cp = Cv (gamma = 1). */
    gasConstant = valGasConstant;
    pressure = operatingPressure;
    gamma = 1.0;
    stdRefTempND = temperatureRef;
  }

  /*!
   * \brief Set the temperature polynomial coefficients for variable Cp.
   * \param[in] config - configuration container for the problem.
   */
  void SetCpModel(const CConfig* config, su2double temperatureRef) override {
    for (int i = 0; i < N; ++i) {
      /*--- Note that we use cp = dh/dt here. ---*/
      coeffs[i] = config->GetCpPolyCoeffND(i);
    }
    temperatureMin = config->GetTemperatureLimits(0);
  }

  /*!
   * \brief Set the Dimensionless State using Temperature.
   * \param[in] t - Temperature value at the point.
   */
  void SetTDStateT(su2double t, const su2double* scalars = nullptr) override {
    /* The EoS only depends upon temperature. */
    temperature = t;
    density = pressure / (temperature * gasConstant);

    /* Evaluate the new Cp and enthalpy from the coefficients and temperature. */
    cp = coeffs[0];
    enthalpy = coeffs[0] * (t - stdRefTempND);
    su2double tI = 1.0;
    su2double trefI = 1.0;
    for (int i = 1; i < N; ++i) {
      tI *= t;
      trefI *= stdRefTempND;
      cp += coeffs[i] * tI;
      enthalpy += coeffs[i] * (tI * t - trefI * stdRefTempND) / (i + 1);
    }
    cv = cp / gamma;
  }

  /*!
   * \brief Set the Dimensionless State using enthalpy.
   * \param[in] valEnthalpy - Enthalpy value at the point.
   */
  void SetTDStateH(su2double valEnthalpy, const su2double* scalars = nullptr) override {
    enthalpy = valEnthalpy;
    /*--- convergence criterion for temperature in [K], high accuracy needed for restarts. ---*/
    const su2double toll = 1e-5;
    su2double tempIter = 300.0;
    su2double cpIter = 0.0;
    su2double deltaTempIter = 1e10;
    su2double deltaEnthalpyIter;
    const int counterLimit = 20;

    int counter = 0;

    /*--- Compute temperature given enthalpy using Newton-Raphson. ---*/
    while ((abs(deltaTempIter) > toll) && (counter++ < counterLimit)) {
      /* Evaluate the new Cp and enthalpy from the coefficients and temperature. */
      cpIter = coeffs[0];
      su2double enthalpyIter = coeffs[0] * (tempIter - stdRefTempND);
      su2double tI = 1.0;
      su2double trefI = 1.0;
      for (int i = 1; i < N; ++i) {
        tI *= tempIter;
        trefI *= stdRefTempND;
        cpIter += coeffs[i] * tI;
        enthalpyIter += coeffs[i] * (tI * tempIter - trefI * stdRefTempND) / (i + 1);
      }

      deltaEnthalpyIter = enthalpy - enthalpyIter;

      deltaTempIter = deltaEnthalpyIter / cpIter;

      tempIter += deltaTempIter;
      if (tempIter < temperatureMin) {
        cout << "Warning: Negative temperature has been found during Newton-Raphson." << endl;
        tempIter = temperatureMin;
        break;
      }
    }

    temperature = tempIter;
    cp = cpIter;
    if (counter == counterLimit) {
      cout << "Warning: Newton-Raphson exceeds max. iterations in temperature computation." << endl;
    }
    density = pressure / (temperature * gasConstant);
    cv = cp / gamma;
  }

 private:
  su2double gasConstant{0.0};  /*!< \brief Specific Gas Constant. */
  su2double gamma{0.0};        /*!< \brief Ratio of specific heats. */
  su2double stdRefTempND{0.0}; /*!< \brief Nondimensional standard reference temperature for enthalpy. */
  array<su2double, N> coeffs;  /*!< \brief Polynomial coefficients for heat capacity as a function of temperature. */
  su2double temperatureMin;    /*!< \brief Minimum temperature value allowed in Newton-Raphson iterations. */
};
