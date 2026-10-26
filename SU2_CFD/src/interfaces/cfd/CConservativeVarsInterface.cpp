/*!
 * \file CConservativeVarsInterface.cpp
 * \brief Declaration and inlines of the class to transfer conservative variables
 *        from a generic zone into another one.
 * \author Ruben Sanchez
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

#include "../../../include/interfaces/cfd/CConservativeVarsInterface.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../include/solvers/CSolver.hpp"

CConservativeVarsInterface::CConservativeVarsInterface(unsigned short valNVar, unsigned short nConst) :
  CInterface(valNVar, nConst) {
  interfaceType = EnumTransfer::CONSERVATIVE_VARIABLES;
}

void CConservativeVarsInterface::GetDonorVariable(CSolver *donorSolution, CGeometry *donorGeometry,
                                                   const CConfig *donorConfig, unsigned long markerDonor,
                                                   unsigned long vertexDonor, unsigned long pointDonor) {
  /*--- Retrieve solution and set it as the donor variable ---*/
  auto solution = donorSolution->GetNodes()->GetSolution(pointDonor);

  for (auto iVar = 0u; iVar < nVar; iVar++)
    donorVariable[iVar] = solution[iVar];
}

void CConservativeVarsInterface::SetTargetVariable(CSolver *targetSolution, CGeometry *targetGeometry,
                                                    const CConfig *targetConfig, unsigned long markerTarget,
                                                    unsigned long vertexTarget, unsigned long pointTarget) {

  /*--- Set the target solution with the value of the Target Variable ---*/
  targetSolution->GetNodes()->SetSolution(pointTarget,targetVariable);
}
