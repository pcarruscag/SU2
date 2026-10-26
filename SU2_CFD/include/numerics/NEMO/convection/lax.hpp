/*!
 * \file lax.hpp
 * \brief Declaration of numerics classes for Lax centered scheme.
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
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

#include "../CNEMONumerics.hpp"

/*!
 * \class CCentLax_NEMO
 * \brief Class for computing the Lax-Friedrich centered scheme.
 * \ingroup ConvDiscr
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
 */
class CCentLaxNEMO : public CNEMONumerics {
 private:
  su2double* diffU; /*!< \brief Difference of conservative variables. */
  su2double *meanU, *meanV;
  su2double* meandPdU;
  su2double* projFlux;                              /*!< \brief Projected inviscid flux tensor. */
  su2double paramP, paramKappa0;                    /*!< \brief Artificial dissipation parameters. */
  su2double localLambdaI, localLambdaJ, meanLambda; /*!< \brief Local eigenvalues. */
  su2double phiI, phiJ, sc0, stretchingFactor;      /*!< \brief Streching parameters. */
  su2double epsilon0, cte;                          /*!< \brief Artificial dissipation values. */
  bool stretching;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem.
   * \param[in] valNPrimVarGrad - Number of primitive gradient variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CCentLaxNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
               unsigned short valNPrimVarGrad, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CCentLaxNEMO(void) override;

  /*!
   * \brief Compute the flow residual using a Lax method.
   * \param[in] config - Definition of the particular problem.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};
