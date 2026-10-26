/*!
 * \file trans_correlations.hpp
 * \brief Numerics class for the LM model's correlation functions.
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

/*!
 * \class TransLMCorrelations
 * \brief Class for LM model's correlation functions.
 * \ingroup SourceDiscr
 * \author A. Rausa.
 */
class TransLMCorrelations {
 private:

  LMParsedOptions options;

 public:

  /*!
   * \brief Set LM options.
   * \param[in] valOptions - LM options structure.
   */
  void SetOptions(const LMParsedOptions valOptions){
    options = valOptions;
  }

  /*!
   * \brief Compute Re_theta_c from correlations.
   * \param[in] tu - Turbulence intensity.
   * \param[in] reThetaT - Re_theta_t (TransVar[1]).
   * \param[out] rethetac - Corrected value for Re_theta.
   */
  su2double ReThetaCCorrelations(const su2double tu, const su2double reThetaT) const {

    su2double rethetac = 0.0;

    switch (options.correlation) {
      case TurbTransCorrelation::MALAN: {
        rethetac = min(0.615 * reThetaT + 61.5, reThetaT);
        break;
      }

      case TurbTransCorrelation::SULUKSNA: {
        rethetac = min(0.1 * exp(-0.0022 * reThetaT + 12), 300.0);
        break;
      }

      case TurbTransCorrelation::KRAUSE: {
        rethetac = 0.91 * reThetaT + 5.32;
        break;
      }

      case TurbTransCorrelation::KRAUSE_HYPER: {
        const su2double firstTerm = -0.042 * pow(tu, 3);
        const su2double secondTerm = 0.4233 * pow(tu, 2);
        const su2double thirdTerm = 0.0118 * pow(tu, 1);
        rethetac = reThetaT / (firstTerm + secondTerm + thirdTerm + 1.0744);
        break;
      }

      case TurbTransCorrelation::MEDIDA_BAEDER: {
        const su2double firstTerm = 4.45 * pow(tu, 3);
        const su2double secondTerm = 5.7 * pow(tu, 2);
        const su2double thirdTerm = 1.37 * pow(tu, 1);
        rethetac = (firstTerm - secondTerm + thirdTerm + 0.585) * reThetaT;
        break;
      }

      case TurbTransCorrelation::MEDIDA: {
        rethetac = 0.62 * reThetaT;
        break;
      }

      case TurbTransCorrelation::MENTER_LANGTRY: {
        if (reThetaT <= 1870) {
          const su2double firstTerm = (-396.035 * pow(10, -2));
          const su2double secondTerm = (10120.656 * pow(10, -4)) * reThetaT;
          const su2double thirdTerm = (-868.230 * pow(10, -6)) * pow(reThetaT, 2);
          const su2double forthTerm = (696.506 * pow(10, -9)) * pow(reThetaT, 3);
          const su2double fifthTerm = (-174.105 * pow(10, -12)) * pow(reThetaT, 4);
          rethetac = firstTerm + secondTerm + thirdTerm + forthTerm + fifthTerm;
        } else {
          rethetac = reThetaT - (593.11 + 0.482 * (reThetaT - 1870.0));
        }

        break;
      }
      case TurbTransCorrelation::DEFAULT:
        SU2_MPI::Error("Transition correlation is set to DEFAULT but no default value has ben set in the code.",
                       CURRENT_FUNCTION);
        break;
    }

    return rethetac;
  }

  /*!
   * \brief Compute FLength from correlations.
   * \param[in] tu - Turbulence intensity.
   * \param[in] reThetaT - Re_theta_t (TransVar[1]).
   * \param[out] F_length1 - Value for the F_length1 variable.
   */
  su2double FLengthCorrelations(const su2double tu, const su2double reThetaT) const {
    su2double fLength1 = 0.0;

    switch (options.correlation) {
      case TurbTransCorrelation::MALAN: {
        fLength1 = min(exp(7.168 - 0.01173 * reThetaT) + 0.5, 300.0);
        break;
      }

      case TurbTransCorrelation::SULUKSNA: {
        const su2double firstTerm = -pow(0.025 * reThetaT, 2) + 1.47 * reThetaT - 120.0;
        fLength1 = min(max(firstTerm, 125.0), reThetaT);
        break;
      }

      case TurbTransCorrelation::KRAUSE: {
        fLength1 = 3.39 * reThetaT + 55.03;
        break;
      }

      case TurbTransCorrelation::KRAUSE_HYPER: {
        if (tu <= 1.) {
          fLength1 = log(reThetaT + 1) / tu;
        } else {
          const su2double firstTerm = 0.2337 * pow(tu, 2);
          const su2double secondTerm = -1.3493 * pow(tu, 1);
          fLength1 = log(reThetaT + 1) * (firstTerm + secondTerm + 2.1449);
        }
        break;
      }

      case TurbTransCorrelation::MEDIDA_BAEDER: {
        const su2double firstTerm = 0.171 * pow(tu, 2);
        const su2double secondTerm = 0.0083 * pow(tu, 1);
        fLength1 = (firstTerm - secondTerm + 0.0306);
        break;
      }

      case TurbTransCorrelation::MEDIDA: {
        fLength1 = 40;
        break;
      }

      case TurbTransCorrelation::MENTER_LANGTRY: {
        if (reThetaT < 400) {
          fLength1 = 39.8189 + (-119.270 * pow(10, -4)) * reThetaT +
                      (-132.567 * pow(10, -6)) * reThetaT * reThetaT;
        } else if (reThetaT < 596) {
          fLength1 = 263.404 + (-123.939 * pow(10, -2)) * reThetaT +
                      (194.548 * pow(10, -5)) * pow(reThetaT, 2) +
                      (-101.695 * pow(10, -8)) * pow(reThetaT, 3);
        } else if (reThetaT < 1200) {
          fLength1 = 0.5 - (3.0 * pow(10, -4)) * (reThetaT - 596.0);
        } else {
          fLength1 = 0.3188;
        }
        break;
      }
      case TurbTransCorrelation::DEFAULT:
        SU2_MPI::Error("Transition correlation is set to DEFAULT but no default value has ben set in the code.",
                       CURRENT_FUNCTION);
        break;
    }

    return fLength1;
  }
};
