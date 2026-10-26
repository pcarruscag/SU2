/*!
 * \file CTransLMVariable.cpp
 * \brief Definition of the solution fields.
 * \author A. Aranake, S. Kang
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

#include "../../include/variables/CTransLMVariable.hpp"

CTransLMVariable::CTransLMVariable(su2double valIntermittency, su2double reThetaT, su2double gammaSep,
                                   su2double gammaEff, unsigned long npoint, unsigned long ndim, unsigned long nvar,
                                   CConfig* config)
    : CTurbVariable(npoint, ndim, nvar, config) {
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    solution(iPoint, 0) = valIntermittency;
    solution(iPoint, 1) = reThetaT;
  }

  solutionOld = solution;

  /*--- Setting CTransLMVariable of intermittency_Eff---*/
  intermittencyEff.resize(nPoint) = gammaEff;
  intermittencySep.resize(nPoint) = gammaSep;
}

void CTransLMVariable::SetIntermittencyEff(unsigned long iPoint, su2double valIntermittencySep) {
  /*--- Effective intermittency ---*/
  intermittencyEff(iPoint) = max(solution(iPoint, 0), valIntermittencySep);
}

void CTransLMVariable::SetIntermittencySep(unsigned long iPoint, su2double valIntermittencySep) {
  intermittencySep(iPoint) = valIntermittencySep;
}
