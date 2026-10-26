/*!
 * \file CAdjTurbVariable.cpp
 * \brief Definition of the solution fields.
 * \author F. Palacios, A. Bueno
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

#include "../../include/variables/CAdjTurbVariable.hpp"

CAdjTurbVariable::CAdjTurbVariable(su2double psinuInf, unsigned long npoint, unsigned long ndim, unsigned long nvar,
                                   CConfig* config)
    : CVariable(npoint, ndim, nvar, config) {
  /*--- Initialization of variables ---*/

  solution = psinuInf;
  solutionOld = psinuInf;

  residualOld.resize(nPoint, nVar);

  /*--- Gradient related fields. ---*/

  gradient.resize(nPoint, nVar, nDim, 0.0);

  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    rmatrix.resize(nPoint, nDim, nDim, 0.0);
  }

  /*--- Always allocate the slope limiter,
   and the auxiliar variables (check the logic - JST with 2nd order Turb model - ) ---*/

  limiter.resize(nPoint, nVar) = su2double(0.0);

  if (config->GetMultizoneProblem()) SetBGSSolutionK();
}
