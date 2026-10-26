/*!
 * \file CIntegrationFactory.cpp
 * \brief Main subroutines for CIntegrationFactory .
 * \author T. Albring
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

#include "../../include/integration/CIntegrationFactory.hpp"
#include "../../include/integration/CSingleGridIntegration.hpp"
#include "../../include/integration/CMultiGridIntegration.hpp"
#include "../../include/integration/CNewtonIntegration.hpp"
#include "../../include/integration/CStructuralIntegration.hpp"
#include "../../include/integration/CFEM_DG_Integration.hpp"

CIntegration** CIntegrationFactory::CreateIntegrationContainer(MainSolver kindMainSolver,
                                                               const CSolver* const* solverContainer) {
  SU2_ZONE_SCOPED

  auto** integration = new CIntegration*[MAX_SOLS]();

  for (unsigned int iSol = 0; iSol < MAX_SOLS; iSol++) {
    if (solverContainer[iSol] != nullptr) {
      const SolverMetaData& solverInfo = CSolverFactory::GetSolverMeta(solverContainer[iSol]);
      integration[iSol] = CreateIntegration(solverInfo.integrationType);
    }
  }

  return integration;
}

CIntegration* CIntegrationFactory::CreateIntegration(IntegrationType integrationType) {
  SU2_ZONE_SCOPED

  CIntegration* integration = nullptr;

  switch (integrationType) {
    case IntegrationType::DEFAULT:
      integration = new CIntegration();
      break;
    case IntegrationType::SINGLEGRID:
      integration = new CSingleGridIntegration();
      break;
    case IntegrationType::MULTIGRID:
      integration = new CMultiGridIntegration();
      break;
    case IntegrationType::NEWTON:
      integration = new CNewtonIntegration();
      break;
    case IntegrationType::STRUCTURAL:
      integration = new CStructuralIntegration();
      break;
    case IntegrationType::FEM_DG:
      integration = new CFEMDGIntegration();
      break;
    case IntegrationType::NONE:
      integration = nullptr;
      break;
  }

  return integration;
}
