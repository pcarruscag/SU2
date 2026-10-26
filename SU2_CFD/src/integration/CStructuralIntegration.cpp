/*!
 * \file CStructuralIntegration.cpp
 * \brief Space and time integration for structural problems.
 * \author F. Palacios, T. Economon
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

#include "../../include/integration/CStructuralIntegration.hpp"


CStructuralIntegration::CStructuralIntegration() : CIntegration() { }

void CStructuralIntegration::StructuralIteration(CGeometry ****geometry, CSolver *****solverContainer,
                                                  CNumerics ******numericsContainer, CConfig **config,
                                                  unsigned short runTimeEqSystem, unsigned short iZone,
                                                  unsigned short iInst) {
  SU2_ZONE_SCOPED

  unsigned short solContainerPosition = config[iZone]->GetContainerPosition(runTimeEqSystem);

  CSolver* solver = solverContainer[iZone][iInst][MESH_0][solContainerPosition];


  solver->Preprocessing(geometry[iZone][iInst][MESH_0],
                        solverContainer[iZone][iInst][MESH_0],
                        config[iZone],
                        numericsContainer[iZone][iInst][MESH_0][solContainerPosition],
                        MESH_0,
                        NO_RK_ITER,
                        runTimeEqSystem,
                        false);

  SpaceIntegrationFEM(geometry[iZone][iInst][MESH_0],
                        solverContainer[iZone][iInst][MESH_0],
                        numericsContainer[iZone][iInst][MESH_0][solContainerPosition],
                        config[iZone],
                        runTimeEqSystem);

  TimeIntegrationFEM(geometry[iZone][iInst][MESH_0],
                       solverContainer[iZone][iInst][MESH_0],
                       numericsContainer[iZone][iInst][MESH_0][solContainerPosition],
                       config[iZone],
                       runTimeEqSystem);

  solver->Postprocessing(geometry[iZone][iInst][MESH_0],
                         config[iZone],
                         numericsContainer[iZone][iInst][MESH_0][solContainerPosition]);
}

void CStructuralIntegration::SpaceIntegrationFEM(CGeometry *geometry, CSolver **solverContainer,
                                                   CNumerics **numerics, CConfig *config,
                                                   unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED
  const bool firstIter = (config->GetInnerIter() == 0);
  const bool linearAnalysis = (config->GetGeometricConditions() == StructDeformation::SMALL);
  const auto iterativeScheme = config->GetKindSpaceIteSchemeFEA();

  unsigned short mainSolver = config->GetContainerPosition(runTimeEqSystem);
  CSolver* solver = solverContainer[mainSolver];

  /*--- Mass Matrix was computed during preprocessing, see notes therein. ---*/

  if (linearAnalysis) {
    /*--- If the analysis is linear, only a the constitutive term of the stiffness matrix has to be computed. ---*/
    solver->ComputeStiffMatrix(geometry, numerics, config);
  }
  else {
    /*--- If the analysis is nonlinear the stress terms also need to be computed. ---*/
    /*--- For full Newton-Raphson the stiffness matrix and the nodal term are updated every time. ---*/
    if (iterativeScheme == StructSpaceIte::NEWTON) {
      solver->ComputeStiffMatrixNodalStressRes(geometry, numerics, config);
    }

    /*--- If the method is modified Newton-Raphson, the stiffness matrix is only computed once at the beginning
     * of the time step, then only the Nodal Stress Term has to be computed on each iteration. ---*/
    if (iterativeScheme == StructSpaceIte::MOD_NEWTON) {
      if (firstIter)
        solver->ComputeStiffMatrixNodalStressRes(geometry, numerics, config);
      else
        solver->ComputeNodalStressRes(geometry, numerics, config);
    }
  }

  /*--- Apply the NATURAL BOUNDARY CONDITIONS (loads). ---*/
  /*--- If there are FSI loads, they have to be previously applied at other level involving both zones. ---*/

  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    switch (config->GetMarkerAllKindBC(iMarker)) {

      case LOAD_DIR_BOUNDARY:
        solver->BCDirLoad(geometry, config, iMarker);
        break;

      case LOAD_SINE_BOUNDARY:
        solver->BCSineLoad(geometry, config, iMarker);
        break;

      case LOAD_BOUNDARY:
        solver->BCNormalLoad(geometry, config, iMarker);
        break;

      case DAMPER_BOUNDARY:
        solver->BCDamper(geometry, config, iMarker);
        break;
    }
  }

}

void CStructuralIntegration::TimeIntegrationFEM(CGeometry *geometry, CSolver **solverContainer, CNumerics **numerics,
                                                  CConfig *config, unsigned short runTimeEqSystem) {
  SU2_ZONE_SCOPED
  unsigned short iMarker;

  unsigned short mainSolver = config->GetContainerPosition(runTimeEqSystem);

  /*--- Set the Jacobian according to the different time integration methods ---*/

  switch (config->GetKindTimeIntSchemeFEA()) {
    case (StructTimeInt::NEWMARK_IMPLICIT):
      solverContainer[mainSolver]->ImplicitNewmarkIteration(geometry, numerics, config);
      break;
    case (StructTimeInt::GENERALIZED_ALPHA):
      solverContainer[mainSolver]->GeneralizedAlphaIteration(geometry, numerics, config);
      break;
  }

  /*--- Apply ESSENTIAL BOUNDARY CONDITIONS ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    switch (config->GetMarkerAllKindBC(iMarker)) {
      case CLAMPED_BOUNDARY:
        solverContainer[mainSolver]->BCClamped(geometry, config, iMarker);
        break;
      case SYMMETRY_PLANE:
        solverContainer[mainSolver]->BCSymPlane(geometry, config, iMarker);
        break;
      case DISP_DIR_BOUNDARY:
        solverContainer[mainSolver]->BCDispDir(geometry, config, iMarker);
        break;
    }
  }

  /*--- Solve linear system ---*/

  solverContainer[mainSolver]->SolveSystem(geometry, config);

  /*--- Update solution ---*/

  switch (config->GetKindTimeIntSchemeFEA()) {
    case (StructTimeInt::NEWMARK_IMPLICIT):
      solverContainer[mainSolver]->ImplicitNewmarkUpdate(geometry, config);
      break;
    case (StructTimeInt::GENERALIZED_ALPHA):
      solverContainer[mainSolver]->GeneralizedAlphaUpdateDisp(geometry, config);
      break;
  }

  /*--- Reinforce ESSENTIAL BOUNDARY CONDITIONS: avoids accumulation of numerical error ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    switch (config->GetMarkerAllKindBC(iMarker)) {
      case CLAMPED_BOUNDARY:
        solverContainer[mainSolver]->BCClampedPost(geometry, config, iMarker);
        break;
    }
  }

}

void CStructuralIntegration::SetDualTimeSolver(const CGeometry *geometry, CSolver *solver, const CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const bool fsi = config->GetFSISimulation();

  /*--- Update the solution according to the integration scheme used ---*/

  switch (config->GetKindTimeIntSchemeFEA()) {
    case (StructTimeInt::NEWMARK_IMPLICIT):
      if (fsi && config->GetRelaxation()) solver->ImplicitNewmarkRelaxation(geometry, config);
      break;
    case (StructTimeInt::GENERALIZED_ALPHA):
      solver->GeneralizedAlphaUpdateSolution(geometry, config);
      solver->GeneralizedAlphaUpdateLoads(geometry, config);
      break;
  }

  /*--- Store the solution at t+1 as solution at t, both for the local points and for the halo points ---*/

  solver->GetNodes()->SetSolutionTimeN();

  /*--- If FSI problem, save the last Aitken relaxation parameter of the previous time step ---*/

  if (fsi) solver->SetWAitkenDynTn1();
}
