/*!
 * \file CDisplacementsInterface.cpp
 * \brief Main subroutines for transferring boundary displacements.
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

#include "../../../include/interfaces/fsi/CDisplacementsInterface.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../include/solvers/CSolver.hpp"

CDisplacementsInterface::CDisplacementsInterface(unsigned short valNVar, unsigned short nConst)
    : CInterface(valNVar, nConst) {
  interfaceType = EnumTransfer::BOUNDARY_DISPLACEMENTS;
}

void CDisplacementsInterface::GetDonorVariable(CSolver* structSolution, CGeometry* structGeometry,
                                               const CConfig* structConfig, unsigned long markerStruct,
                                               unsigned long vertexStruct, unsigned long pointStruct) {
  /*--- The displacements come from the predicted solution, but they are no longer incremental ---*/
  auto displacementDonor = structSolution->GetNodes()->GetSolutionPred(pointStruct);

  for (auto iVar = 0u; iVar < nVar; iVar++) donorVariable[iVar] = displacementDonor[iVar];

  if (structConfig->GetTimeDomain()) {
    auto velocityDonor = structSolution->GetNodes()->GetSolutionVelPred(pointStruct);
    for (auto iVar = nVar / 2; iVar < nVar; iVar++)  // Assuming dynamic interface always has nVar = 2*nDim, 2D: 4, 3D:
                                                     // 6
      donorVariable[iVar] = velocityDonor[iVar - nVar / 2];
  }
}

void CDisplacementsInterface::SetTargetVariable(CSolver* meshSolver, CGeometry* flowGeometry, const CConfig* flowConfig,
                                                unsigned long markerFlow, unsigned long vertexFlow,
                                                unsigned long pointMesh) {
  if (!flowConfig->GetTimeDomain()) {
    /*--- Impose the boundary displacements ---*/
    meshSolver->GetNodes()->SetBoundDisp(pointMesh, targetVariable);
  } else {
    /*--- Impose the boundary displacements ---*/
    for (auto iVar = 0u; iVar < nVar / 2; iVar++)
      meshSolver->GetNodes()->SetBoundDisp(pointMesh, iVar, targetVariable[iVar]);

    /*--- Impose the boundary velocities ---*/
    for (auto iVar = nVar / 2; iVar < nVar; iVar++)
      meshSolver->GetNodes()->SetBoundVel(pointMesh, iVar - nVar / 2, targetVariable[iVar]);
  }
}
