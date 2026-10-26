/*!
 * \file CSutherland.hpp
 * \brief Defines Sutherland's Law for laminar viscosity.
 * \author S. Vitale, M. Pini, G. Gori, A. Guardone, P. Colonna, T. Economon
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

#include "CViscosityModel.hpp"

/*!
 * \class CSutherland
 * \brief Defines Sutherland's Law for laminar viscosity.
 * \author S.Vitale, M.Pini
 */
class CSutherland final : public CViscosityModel {
 public:
  /*!
   * \brief Constructor of the class.
   */
  CSutherland(su2double valMuRef, su2double valTRef, su2double valS) : muRef(valMuRef), tRef(valTRef), s(valS) {}

  /*!
   * \brief Set Viscosity.
   */
  void SetViscosity(su2double t, su2double rho) override {
    const su2double tRefInv = 1.0 / tRef;
    const su2double tNondim = tRefInv * t;
    mu = muRef * tNondim * sqrt(tNondim) * ((tRef + s) / (t + s));

    /*--- Set Viscosity Derivatives. ---*/
    const su2double tsInv = 1.0 / (t + s);
    dmudrhoT = 0.0;
    dmudtRho = muRef * (tRef + s) * tsInv * sqrt(tNondim) * (1.5 * tRefInv - tNondim * tsInv);
  }

 private:
  const su2double muRef{0.0};    /*!< \brief Internal Energy. */
  const su2double tRef{0.0};     /*!< \brief DpDd_e. */
  const su2double s{0.0};         /*!< \brief DpDe_d. */
};
