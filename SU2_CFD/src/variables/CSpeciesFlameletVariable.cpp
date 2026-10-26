/*!
 * \file CSpeciesFlameletVariable.cpp
 * \brief Definition of the variable fields for the flamelet class.
 * \author D. Mayer, T. Economon, N. Beishuizen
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

#include "../../include/variables/CSpeciesFlameletVariable.hpp"

CSpeciesFlameletVariable::CSpeciesFlameletVariable(const su2double* speciesInf, unsigned long npoint,
                                                   unsigned long ndim, unsigned long nvar, const CConfig* config)
    : CSpeciesVariable(speciesInf, npoint, ndim, nvar, config) {
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++)
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solution(iPoint, iVar) = speciesInf[iVar];

  solutionOld = solution;

  /*--- Allocate and initialize solution for the dual time strategy ---*/
  bool dualTime = ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                    (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND));

  if (dualTime) {
    solutionTimeN = solution;
    solutionTimeN1 = solution;
  }

  /*--- Allocate residual structures ---*/

  resTruncError.resize(nPoint, nVar) = su2double(0.0);

  /* Allocate space for the source and scalars for visualization */
  const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
  sourceScalar.resize(nPoint, flameletConfigOptions.nScalars) = su2double(0.0);
  lookupScalar.resize(nPoint, flameletConfigOptions.nLookups) = su2double(0.0);
  tableMisses.resize(nPoint) = 0;
  sourceConsJac.resize(nPoint, flameletConfigOptions.nUserScalars) = su2double(0.0);

  if (flameletConfigOptions.preferentialDiffusion) {
    auxVar.resize(nPoint, FlameletPrefDiffScalars::N_BETA_TERMS) = su2double(0.0);
    gradAuxVar.resize(nPoint, FlameletPrefDiffScalars::N_BETA_TERMS, nDim, 0.0);
  }
}
