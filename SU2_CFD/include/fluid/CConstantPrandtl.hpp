/*!
 * \file CConstantPrandtl.hpp
 * \brief Defines a non-constant laminar Prandtl number thermal conductivity model.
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

#include "CConductivityModel.hpp"

/*!
 * \class CConstantPrandtl
 * \brief Defines a non-constant laminar thermal conductivity using a constant Prandtl's number
 * \author S.Vitale, M.Pini
 */
class CConstantPrandtl final : public CConductivityModel {
 public:
  /*!
   * \brief Constructor of the class.
   */
  CConstantPrandtl(su2double valPrLam) : prLam(valPrLam) {}

  /*!
   * \brief Set thermal conductivity.
   */
  void SetConductivity(su2double t, su2double rho, su2double muLam, su2double muTurb, su2double cp,
                       su2double dmudrhoT, su2double dmudtRho) override {
    kt = muLam * cp / prLam;
    dktdrhoT = dmudrhoT * cp / prLam;
    dktdtRho = dmudtRho * cp / prLam;
  }

 private:
  const su2double prLam{0.0};    /*!< \brief Laminar Prandtl number. */
};
