/*!
 * \file upwind_factory.hpp
 * \brief Creation of the upwind numerics of the compressible flow equations.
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

#include "ausm_slau.hpp"
#include "fvs.hpp"
#include "hllc.hpp"
#include "roe.hpp"

/*!
 * \brief Creates the upwind numerics of the compressible flow equations (used by the finite volume and the DG solvers).
 * \param[in] scheme - Upwind scheme.
 * \param[in] nDim - Number of dimensions of the problem.
 * \param[in] nVar - Number of variables of the problem.
 * \param[in] idealGas - Whether the fluid is an ideal gas, otherwise the general (real gas) Roe and HLLC are used.
 * \param[in] lowDissipation - Whether the Roe and SLAU schemes use low dissipation (not on the boundaries).
 * \param[in] config - Definition of the particular problem.
 * \return The numerics, or nullptr if the scheme is not an upwind scheme of the compressible flow equations.
 */
inline CNumerics* CreateUpwindFlowNumerics(UPWIND scheme, unsigned short nDim, unsigned short nVar, bool idealGas,
                                           bool lowDissipation, const CConfig* config) {
  switch (scheme) {
    case UPWIND::ROE:
      if (idealGas) return new CUpwRoeFlow(nDim, nVar, config, lowDissipation);
      return new CUpwGeneralRoeFlow(nDim, nVar, config);
    case UPWIND::AUSM:
      return new CUpwAUSMFlow(nDim, nVar, config);
    case UPWIND::AUSMPLUSUP:
      return new CUpwAUSMPLUSUPFlow(nDim, nVar, config);
    case UPWIND::AUSMPLUSUP2:
      return new CUpwAUSMPLUSUP2Flow(nDim, nVar, config);
    case UPWIND::TURKEL:
      return new CUpwTurkelFlow(nDim, nVar, config);
    case UPWIND::L2ROE:
      return new CUpwL2RoeFlow(nDim, nVar, config);
    case UPWIND::LMROE:
      return new CUpwLMRoeFlow(nDim, nVar, config);
    case UPWIND::SLAU:
      return new CUpwSLAUFlow(nDim, nVar, config, lowDissipation);
    case UPWIND::SLAU2:
      return new CUpwSLAU2Flow(nDim, nVar, config, lowDissipation);
    case UPWIND::HLLC:
      if (idealGas) return new CUpwHLLCFlow(nDim, nVar, config);
      return new CUpwGeneralHLLCFlow(nDim, nVar, config);
    case UPWIND::MSW:
      return new CUpwMSWFlow(nDim, nVar, config);
    default:
      return nullptr;
  }
}
