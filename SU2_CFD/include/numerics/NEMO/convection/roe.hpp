/*!
 * \file roe.hpp
 * \brief Declarations of numerics classes for Roe-type schemes in NEMO.
 * \author S.R. Copeland, W. Maier, C. Garbacz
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
 * \class CUpwRoe_NEMO
 * \brief Class for evaluating the Riemann problem using Roe's scheme for a two-temperature model.
 * \ingroup ConvDiscr
 * \author S. R. Copeland, W. Maier, C. Garbacz
 * \version 8.5.0 "Harrier"
 */
class CUpwRoeNEMO : public CNEMONumerics {
private:
    su2double *diffU;
    su2double *roeU, *roeV;
    su2double *projFluxI, *projFluxJ;
    su2double *lambda, *epsilon;
    su2double **pTensor, **invPTensor;
    su2double projModJacTensorIj;
    su2double *roedPdU;

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwRoeNEMO(unsigned short valNDim, unsigned short valNVar,
             unsigned short valNPrimVar, unsigned short valNPrimVarGrad,
             CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwRoeNEMO(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;

};
