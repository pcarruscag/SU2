/*!
 * \file CSolverFactory.cpp
 * \brief Main subroutines for CSolverFactoryclass.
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

#include "../../include/solvers/CSolver.hpp"
#include "../../include/solvers/CSolverFactory.hpp"
#include "../../include/solvers/CEulerSolver.hpp"
#include "../../include/solvers/CIncEulerSolver.hpp"
#include "../../include/solvers/CNSSolver.hpp"
#include "../../include/solvers/CIncNSSolver.hpp"
#include "../../include/solvers/CPoissonSolver.hpp"
#include "../../include/solvers/CNEMOEulerSolver.hpp"
#include "../../include/solvers/CNEMONSSolver.hpp"
#include "../../include/solvers/CTurbSASolver.hpp"
#include "../../include/solvers/CTurbSSTSolver.hpp"
#include "../../include/solvers/CTransLMSolver.hpp"
#include "../../include/solvers/CAdjEulerSolver.hpp"
#include "../../include/solvers/CAdjNSSolver.hpp"
#include "../../include/solvers/CAdjTurbSolver.hpp"
#include "../../include/solvers/CHeatSolver.hpp"
#include "../../include/solvers/CFEASolver.hpp"
#include "../../include/solvers/CTemplateSolver.hpp"
#include "../../include/solvers/CDiscAdjSolver.hpp"
#include "../../include/solvers/CDiscAdjFEASolver.hpp"
#include "../../include/solvers/CFEM_DG_EulerSolver.hpp"
#include "../../include/solvers/CFEM_DG_NSSolver.hpp"
#include "../../include/solvers/CMeshSolver.hpp"
#include "../../include/solvers/CDiscAdjMeshSolver.hpp"
#include "../../include/solvers/CBaselineSolver.hpp"
#include "../../include/solvers/CBaselineSolver_FEM.hpp"
#include "../../include/solvers/CRadP1Solver.hpp"
#include "../../include/solvers/CSpeciesSolver.hpp"
#include "../../include/solvers/CSpeciesFlameletSolver.hpp"

map<const CSolver*, SolverMetaData> CSolverFactory::allocatedSolvers;

CSolver** CSolverFactory::CreateSolverContainer(MainSolver kindMainSolver, CConfig* config, CGeometry* geometry,
                                                int iMGLevel) {
  CSolver** solver;

  solver = new CSolver*[MAX_SOLS]();

  switch (kindMainSolver) {
    case MainSolver::TEMPLATE_SOLVER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::TEMPLATE, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::INC_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::INC_EULER, solver, geometry, config, iMGLevel);
      solver[RAD_SOL] = CreateSubSolver(SubSolverType::RADIATION, solver, geometry, config, iMGLevel);
      solver[POISSON_SOL] = CreateSubSolver(SubSolverType::POISSON, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::EULER, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::NEMO_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NEMO_EULER, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::INC_NAVIER_STOKES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::INC_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      solver[RAD_SOL] = CreateSubSolver(SubSolverType::RADIATION, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      solver[POISSON_SOL] = CreateSubSolver(SubSolverType::POISSON, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::NAVIER_STOKES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::NEMO_NAVIER_STOKES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NEMO_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::RANS:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[TURB_SOL] = CreateSubSolver(SubSolverType::TURB, solver, geometry, config, iMGLevel);
      solver[TRANS_SOL] = CreateSubSolver(SubSolverType::TRANSITION, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::INC_RANS:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::INC_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      solver[TURB_SOL] = CreateSubSolver(SubSolverType::TURB, solver, geometry, config, iMGLevel);
      solver[TRANS_SOL] = CreateSubSolver(SubSolverType::TRANSITION, solver, geometry, config, iMGLevel);
      solver[RAD_SOL] = CreateSubSolver(SubSolverType::RADIATION, solver, geometry, config, iMGLevel);
      solver[POISSON_SOL] = CreateSubSolver(SubSolverType::POISSON, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::HEAT_EQUATION:
      solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::ADJ_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::EULER, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::CONT_ADJ_EULER, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::ADJ_NAVIER_STOKES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::CONT_ADJ_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::ADJ_RANS:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::CONT_ADJ_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[TURB_SOL] = CreateSubSolver(SubSolverType::TURB, solver, geometry, config, iMGLevel);
      solver[ADJTURB_SOL] = CreateSubSolver(SubSolverType::CONT_ADJ_TURB, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::EULER, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_NAVIER_STOKES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      solver[ADJSPECIES_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_SPECIES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_RANS:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      solver[TURB_SOL] = CreateSubSolver(SubSolverType::TURB, solver, geometry, config, iMGLevel);
      solver[ADJTURB_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_TURB, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      solver[ADJSPECIES_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_SPECIES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_INC_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::INC_EULER, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      solver[RAD_SOL] = CreateSubSolver(SubSolverType::RADIATION, solver, geometry, config, iMGLevel);
      solver[ADJRAD_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_RADIATION, solver, geometry, config, iMGLevel);
      solver[POISSON_SOL] = CreateSubSolver(SubSolverType::POISSON, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::INC_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      solver[ADJHEAT_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_HEAT, solver, geometry, config, iMGLevel);
      solver[RAD_SOL] = CreateSubSolver(SubSolverType::RADIATION, solver, geometry, config, iMGLevel);
      solver[ADJRAD_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_RADIATION, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      solver[ADJSPECIES_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_SPECIES, solver, geometry, config, iMGLevel);
      solver[POISSON_SOL] = CreateSubSolver(SubSolverType::POISSON, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_INC_RANS:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::INC_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      solver[ADJHEAT_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_HEAT, solver, geometry, config, iMGLevel);
      solver[SPECIES_SOL] = CreateSubSolver(SubSolverType::SPECIES, solver, geometry, config, iMGLevel);
      solver[ADJSPECIES_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_SPECIES, solver, geometry, config, iMGLevel);
      solver[TURB_SOL] = CreateSubSolver(SubSolverType::TURB, solver, geometry, config, iMGLevel);
      solver[ADJTURB_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_TURB, solver, geometry, config, iMGLevel);
      solver[RAD_SOL] = CreateSubSolver(SubSolverType::RADIATION, solver, geometry, config, iMGLevel);
      solver[ADJRAD_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_RADIATION, solver, geometry, config, iMGLevel);
      solver[POISSON_SOL] = CreateSubSolver(SubSolverType::POISSON, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_HEAT:
      solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      solver[ADJHEAT_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_HEAT, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::FEM_ELASTICITY:
      solver[FEA_SOL] = CreateSubSolver(SubSolverType::FEA, solver, geometry, config, iMGLevel);
      if (config->GetWeaklyCoupledHeat()) {
        solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
      }
      break;
    case MainSolver::DISC_ADJ_FEM:
      solver[FEA_SOL] = CreateSubSolver(SubSolverType::FEA, solver, geometry, config, iMGLevel);
      solver[ADJFEA_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FEA, solver, geometry, config, iMGLevel);
      if (config->GetWeaklyCoupledHeat()) {
        solver[HEAT_SOL] = CreateSubSolver(SubSolverType::HEAT, solver, geometry, config, iMGLevel);
        solver[ADJHEAT_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_HEAT, solver, geometry, config, iMGLevel);
      }
      break;
    case MainSolver::FEM_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::DG_EULER, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::FEM_NAVIER_STOKES:
    case MainSolver::FEM_LES:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::DG_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::FEM_RANS:
      SU2_MPI::Error("FEM RANS not available", CURRENT_FUNCTION);
      break;
    case MainSolver::DISC_ADJ_FEM_EULER:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::DG_EULER, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_FEM_NS:
      solver[FLOW_SOL] = CreateSubSolver(SubSolverType::DG_NAVIER_STOKES, solver, geometry, config, iMGLevel);
      solver[ADJFLOW_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_FLOW, solver, geometry, config, iMGLevel);
      break;
    case MainSolver::DISC_ADJ_FEM_RANS:
      SU2_MPI::Error("Adjoint FEM RANS not available", CURRENT_FUNCTION);
      break;
    default:
      solver = nullptr;
  }

  solver[MESH_SOL] = CreateSubSolver(SubSolverType::MESH, solver, geometry, config, iMGLevel);
  solver[ADJMESH_SOL] = CreateSubSolver(SubSolverType::DISC_ADJ_MESH, solver, geometry, config, iMGLevel);

  return solver;
}

CSolver* CSolverFactory::CreateSubSolver(SubSolverType kindSolver, CSolver** solver, CGeometry* geometry,
                                         CConfig* config, int iMGLevel) {
  CSolver* genericSolver = nullptr;

  TurbModel kindTurbModel = config->GetKindTurbModel();
  TurbTransModel kindTransModel = config->GetKindTransModel();

  SolverMetaData metaData;

  metaData.solverType = kindSolver;

  switch (kindSolver) {
    case SubSolverType::CONT_ADJ_EULER:
      genericSolver = new CAdjEulerSolver(geometry, config, iMGLevel);
      metaData.integrationType = IntegrationType::MULTIGRID;
      break;
    case SubSolverType::CONT_ADJ_NAVIER_STOKES:
      genericSolver = new CAdjNSSolver(geometry, config, iMGLevel);
      metaData.integrationType = IntegrationType::MULTIGRID;
      break;
    case SubSolverType::CONT_ADJ_TURB:
      genericSolver = CreateTurbSolver(kindTurbModel, solver, geometry, config, iMGLevel, true);
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::DISC_ADJ_TURB:
      genericSolver = CreateTurbSolver(kindTurbModel, solver, geometry, config, iMGLevel, true);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::BASELINE:
      genericSolver = new CBaselineSolver(geometry, config);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::BASELINE_FEM:
      genericSolver = new CBaselineSolverFEM(geometry, config);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::DISC_ADJ_FEA:
      genericSolver = new CDiscAdjFEASolver(geometry, config, solver[FEA_SOL], RUNTIME_FEA_SYS, iMGLevel);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::DISC_ADJ_MESH:
      genericSolver = CreateMeshSolver(solver, geometry, config, iMGLevel, true);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::DISC_ADJ_FLOW:
      genericSolver = new CDiscAdjSolver(geometry, config, solver[FLOW_SOL], RUNTIME_FLOW_SYS, iMGLevel);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::EULER:
    case SubSolverType::INC_EULER:
    case SubSolverType::NEMO_EULER:
    case SubSolverType::NAVIER_STOKES:
    case SubSolverType::INC_NAVIER_STOKES:
    case SubSolverType::NEMO_NAVIER_STOKES:
      genericSolver = CreateFlowSolver(kindSolver, solver, geometry, config, iMGLevel);
      if (!config->GetNewtonKrylov() || config->GetDiscreteAdjoint() || config->GetContinuousAdjoint())
        metaData.integrationType = IntegrationType::MULTIGRID;
      else
        metaData.integrationType = IntegrationType::NEWTON;
      break;
    case SubSolverType::FEA:
      genericSolver = new CFEASolver(geometry, config);
      metaData.integrationType = IntegrationType::STRUCTURAL;
      break;
    case SubSolverType::MESH:
      genericSolver = CreateMeshSolver(solver, geometry, config, iMGLevel, false);
      metaData.integrationType = IntegrationType::NONE;
      break;
    case SubSolverType::DG_EULER:
    case SubSolverType::DG_NAVIER_STOKES:
      genericSolver = CreateDGSolver(kindSolver, geometry, config, iMGLevel);
      metaData.integrationType = IntegrationType::FEM_DG;
      break;
    case SubSolverType::HEAT:
      genericSolver = CreateHeatSolver(solver, geometry, config, iMGLevel, false);
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::DISC_ADJ_HEAT:
      genericSolver = CreateHeatSolver(solver, geometry, config, iMGLevel, true);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::TRANSITION:
      genericSolver = CreateTransSolver(kindTransModel, solver, geometry, config, iMGLevel, false);
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::SPECIES:
      genericSolver = CreateSpeciesSolver(solver, geometry, config, iMGLevel, false);
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::DISC_ADJ_SPECIES:
      genericSolver = CreateSpeciesSolver(solver, geometry, config, iMGLevel, true);
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::TURB:
    case SubSolverType::TURB_SA:
    case SubSolverType::TURB_SST:
      genericSolver = CreateTurbSolver(kindTurbModel, solver, geometry, config, iMGLevel, false);
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::TEMPLATE:
      genericSolver = new CTemplateSolver(geometry, config);
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::RADIATION:
      if (config->AddRadiation()) {
        genericSolver = new CRadP1Solver(geometry, config);
      }
      metaData.integrationType = IntegrationType::SINGLEGRID;
      break;
    case SubSolverType::DISC_ADJ_RADIATION:
      if (config->AddRadiation()) {
        genericSolver = new CDiscAdjSolver(geometry, config, solver[RAD_SOL], RUNTIME_RADIATION_SYS, iMGLevel);
      }
      metaData.integrationType = IntegrationType::DEFAULT;
      break;
    case SubSolverType::POISSON:
      if (config->GetKindIncompSystem() == IncompSystem::PRESSURE_BASED) {
        genericSolver = new CPoissonSolver(geometry, config, iMGLevel);
        metaData.integrationType = IntegrationType::SINGLEGRID;
      }
      break;
    default:
      SU2_MPI::Error("No proper allocation found for requested sub solver", CURRENT_FUNCTION);
      break;
  }

  if (genericSolver != nullptr) allocatedSolvers[genericSolver] = metaData;

  return genericSolver;
}

CSolver* CSolverFactory::CreateTurbSolver(TurbModel kindTurbModel, CSolver** solver, CGeometry* geometry,
                                          CConfig* config, int iMGLevel, int adjoint) {
  CSolver* turbSolver = nullptr;

  if (!adjoint) {
    switch (TurbModelFamily(kindTurbModel)) {
      case TurbFamily::SA:
        turbSolver = new CTurbSASolver(geometry, config, solver[FLOW_SOL], iMGLevel, solver[FLOW_SOL]->GetFluidModel());
        solver[FLOW_SOL]->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
        turbSolver->Postprocessing(geometry, solver, config, iMGLevel);
        break;
      case TurbFamily::KW:
        turbSolver = new CTurbSSTSolver(geometry, config, solver[FLOW_SOL], iMGLevel);
        solver[FLOW_SOL]->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
        turbSolver->Postprocessing(geometry, solver, config, iMGLevel);
        solver[FLOW_SOL]->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
        break;
      case TurbFamily::NONE:
        SU2_MPI::Error("Trying to create TurbSolver container but TURB_MODEL=NONE.", CURRENT_FUNCTION);
        break;
    }
  } else {
    if (config->GetDiscreteAdjoint()) {
      if (!config->GetFrozenViscDisc())
        turbSolver = new CDiscAdjSolver(geometry, config, solver[TURB_SOL], RUNTIME_TURB_SYS, iMGLevel);
    } else {
      if (!config->GetFrozenViscCont()) turbSolver = new CAdjTurbSolver(geometry, config, iMGLevel);
    }
  }

  return turbSolver;
}

CSolver* CSolverFactory::CreateTransSolver(TurbTransModel kindTransModel, CSolver** solver, CGeometry* geometry,
                                           CConfig* config, int iMGLevel, int adjoint) {
  CSolver* transSolver = nullptr;

  if (config->GetKindTransModel() != TurbTransModel::NONE) {
    switch (kindTransModel) {
      case TurbTransModel::LM:
        transSolver = new CTransLMSolver(geometry, config, solver[FLOW_SOL], iMGLevel);
        solver[FLOW_SOL]->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
        transSolver->Postprocessing(geometry, solver, config, iMGLevel);
        solver[FLOW_SOL]->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
        break;
      case TurbTransModel::NONE:
        break;
    }
  }

  return transSolver;
}

CSolver* CSolverFactory::CreateSpeciesSolver(CSolver** solver, CGeometry* geometry, CConfig* config, int iMGLevel,
                                             bool adjoint) {
  CSolver* speciesSolver = nullptr;

  if (config->GetKindSpeciesModel() != SpeciesModel::NONE) {
    if (adjoint) {
      speciesSolver = new CDiscAdjSolver(geometry, config, solver[SPECIES_SOL], RUNTIME_SPECIES_SYS, iMGLevel);
    } else {
      if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT)
        speciesSolver = new CSpeciesSolver(geometry, config, solver[FLOW_SOL], iMGLevel);
      else if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET)
        speciesSolver = new CSpeciesFlameletSolver(geometry, config, solver[FLOW_SOL], iMGLevel);
    }
  }
  return speciesSolver;
}

CSolver* CSolverFactory::CreateHeatSolver(CSolver** solver, CGeometry* geometry, CConfig* config, int iMGLevel,
                                          bool adjoint) {
  CSolver* heatSolver = nullptr;

  /*--- Only allocate a heat solver if it should run standalone
   * or if the weakly coupled heat solver is enabled and no energy equation is included ---*/

  if ((config->GetWeaklyCoupledHeat() && !config->GetEnergyEquation()) || config->GetHeatProblem()) {
    if (adjoint) {
      if (config->GetDiscreteAdjoint()) {
        heatSolver = new CDiscAdjSolver(geometry, config, solver[HEAT_SOL], RUNTIME_HEAT_SYS, iMGLevel);
      } else {
        SU2_MPI::Error("No continuous adjoint heat solver available.", CURRENT_FUNCTION);
      }
    } else {
      heatSolver = new CHeatSolver(geometry, config, solver[FLOW_SOL], iMGLevel);
    }
  }

  return heatSolver;
}

CSolver* CSolverFactory::CreateMeshSolver(CSolver** solver, CGeometry* geometry, CConfig* config, int iMGLevel,
                                          bool adjoint) {
  CSolver* meshSolver = nullptr;

  if (config->GetDeformMesh() && iMGLevel == MESH_0) {
    if (!adjoint) {
      meshSolver = new CMeshSolver(geometry, config);
    }
    if (adjoint && config->GetDiscreteAdjoint()) {
      meshSolver = new CDiscAdjMeshSolver(geometry, config, solver[MESH_SOL]);
    }
  }

  return meshSolver;
}

CSolver* CSolverFactory::CreateDGSolver(SubSolverType kindDGSolver, CGeometry* geometry, CConfig* config,
                                        int iMGLevel) {
  CSolver* dgSolver = nullptr;

  switch (kindDGSolver) {
    case SubSolverType::DG_EULER:
      if (config->GetKindFEMDGShock() == FemShockCapturingDg::PERSSON) {
        dgSolver = new CFEMDGNSSolver(geometry, config, iMGLevel);
      } else {
        dgSolver = new CFEMDGEulerSolver(geometry, config, iMGLevel);
      }
      break;
    case SubSolverType::DG_NAVIER_STOKES:
      dgSolver = new CFEMDGNSSolver(geometry, config, iMGLevel);
      break;
    default:
      SU2_MPI::Error("Requested DG solver not found", CURRENT_FUNCTION);
      break;
  }

  return dgSolver;
}

CSolver* CSolverFactory::CreateFlowSolver(SubSolverType kindFlowSolver, CSolver** solver, CGeometry* geometry,
                                          CConfig* config, int iMGLevel) {
  CSolver* flowSolver = nullptr;

  switch (kindFlowSolver) {
    case SubSolverType::EULER:
      flowSolver = new CEulerSolver(geometry, config, iMGLevel);
      flowSolver->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
      break;
    case SubSolverType::NAVIER_STOKES:
      flowSolver = new CNSSolver(geometry, config, iMGLevel);
      break;
    case SubSolverType::INC_EULER:
      flowSolver = new CIncEulerSolver(geometry, config, iMGLevel);
      flowSolver->Preprocessing(geometry, solver, config, iMGLevel, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
      break;
    case SubSolverType::INC_NAVIER_STOKES:
      flowSolver = new CIncNSSolver(geometry, config, iMGLevel);
      break;
    case SubSolverType::NEMO_EULER:
      flowSolver = new CNEMOEulerSolver(geometry, config, iMGLevel);
      break;
    case SubSolverType::NEMO_NAVIER_STOKES:
      flowSolver = new CNEMONSSolver(geometry, config, iMGLevel);
      break;
    default:
      SU2_MPI::Error("Flow solver not found", CURRENT_FUNCTION);
      break;
  }

  return flowSolver;
}
