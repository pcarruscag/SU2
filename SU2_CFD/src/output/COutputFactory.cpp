/*!
 * \file COutputFactory.cpp
 * \brief Main subroutines for output solver information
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

#include "../../include/output/COutputFactory.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/output/CMultizoneOutput.hpp"
#include "../../include/output/CElasticityOutput.hpp"
#include "../../include/output/CAdjElasticityOutput.hpp"
#include "../../include/output/CFlowCompOutput.hpp"
#include "../../include/output/CNEMOCompOutput.hpp"
#include "../../include/output/CAdjFlowCompOutput.hpp"
#include "../../include/output/CFlowCompFEMOutput.hpp"
#include "../../include/output/CFlowIncOutput.hpp"
#include "../../include/output/CAdjFlowIncOutput.hpp"
#include "../../include/output/CHeatOutput.hpp"
#include "../../include/output/CAdjHeatOutput.hpp"

COutput* COutputFactory::CreateOutput(MainSolver kindSolver, CConfig* config, int nDim) {
  COutput* output = nullptr;

  switch (kindSolver) {
    case MainSolver::EULER:
    case MainSolver::NAVIER_STOKES:
    case MainSolver::RANS:
      output = new CFlowCompOutput(config, nDim);
      break;
    case MainSolver::INC_EULER:
    case MainSolver::INC_NAVIER_STOKES:
    case MainSolver::INC_RANS:
      output = new CFlowIncOutput(config, nDim);
      break;
    case MainSolver::NEMO_EULER:
    case MainSolver::NEMO_NAVIER_STOKES:
      output = new CNEMOCompOutput(config, nDim);
      break;
    case MainSolver::HEAT_EQUATION:
      output = new CHeatOutput(config, nDim);
      break;
    case MainSolver::FEM_ELASTICITY:
      output = new CElasticityOutput(config, nDim);
      break;
    case MainSolver::DISC_ADJ_EULER:
    case MainSolver::DISC_ADJ_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_RANS:
    case MainSolver::ADJ_EULER:
    case MainSolver::ADJ_NAVIER_STOKES:
    case MainSolver::ADJ_RANS:
      output = new CAdjFlowCompOutput(config, nDim);
      break;
    case MainSolver::DISC_ADJ_INC_EULER:
    case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_INC_RANS:
      output = new CAdjFlowIncOutput(config, nDim);
      break;
    case MainSolver::DISC_ADJ_FEM:
      output = new CAdjElasticityOutput(config, nDim);
      break;
    case MainSolver::DISC_ADJ_HEAT:
      output = new CAdjHeatOutput(config, nDim);
      break;
    case MainSolver::FEM_EULER:
    case MainSolver::FEM_LES:
    case MainSolver::FEM_RANS:
    case MainSolver::FEM_NAVIER_STOKES:
      output = new CFlowCompFEMOutput(config, nDim);
      break;
    default:
      output = new COutput(config, nDim, false);
      break;
  }

  return output;
}

COutput* COutputFactory::CreateMultizoneOutput(CConfig* driverConfig, CConfig** configContainer, int nDim) {
  COutput* output = new CMultizoneOutput(driverConfig, configContainer, nDim);

  return output;
}
