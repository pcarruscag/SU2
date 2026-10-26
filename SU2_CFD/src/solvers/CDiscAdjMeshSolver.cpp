/*!
 * \file CDiscAdjMeshSolver.cpp
 * \brief Main subroutines for solving the discrete adjoint mesh problem.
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

#include "../../include/solvers/CDiscAdjMeshSolver.hpp"
#include "../../include/variables/CDiscAdjMeshBoundVariable.hpp"

CDiscAdjMeshSolver::CDiscAdjMeshSolver(CGeometry* geometry, CConfig* config, CSolver* valDirectSolver) : CSolver() {
  SU2_ZONE_SCOPED

  nVar = geometry->GetnDim();
  nDim = geometry->GetnDim();

  /*-- Store some information about direct solver ---*/
  this->directSolver = valDirectSolver;

  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  omp_chunk_size = ComputeStaticChunkSize(nPoint, omp_get_max_threads(), OMP_MAX_SIZE);

  /*--- Define some auxiliary vectors related to the residual ---*/

  residualRMS.resize(nVar, 1.0);
  residualMax.resize(nVar, 1.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- Define some auxiliary vectors related to the residual for problems with a BGS strategy---*/

  if (config->GetMultizoneResidual()) {
    residualBGS.resize(nVar, 1.0);
    residualMaxBGS.resize(nVar, 1.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  }

  /*--- Initialize the node structure ---*/
  nodes = new CDiscAdjMeshBoundVariable(nPoint, nDim, config);
  SetBaseClassPointerToNodes();

  /*--- Set which points are vertices and allocate boundary data. ---*/

  vector<su2double> valSolution(nVar, 1e-16);

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    nodes->SetSolution(iPoint, valSolution.data());

    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      long iVertex = geometry->nodes->GetVertex(iPoint, iMarker);
      if (iVertex >= 0) {
        nodes->SetIsVertex(iPoint, true);
        break;
      }
    }
  }
  static_cast<CDiscAdjMeshBoundVariable*>(nodes)->AllocateBoundaryVariables(config);

  solverName = "ADJ.MESH";
}

CDiscAdjMeshSolver::~CDiscAdjMeshSolver() { delete nodes; }

void CDiscAdjMeshSolver::SetRecording(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Reset the solution to the initial (converged) solution ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    directSolver->GetNodes()->SetBoundDisp(iPoint, nodes->GetBoundDispDirect(iPoint));
  }
  END_SU2_OMP_FOR
}

void CDiscAdjMeshSolver::RegisterSolution(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Register reference mesh coordinates ---*/
  directSolver->GetNodes()->RegisterMeshCoord();
}

void CDiscAdjMeshSolver::RegisterVariables(CGeometry* geometry, CConfig* config, bool reset) {
  SU2_ZONE_SCOPED

  /*--- Register boundary displacements as input.
   * Except for FSI, where they are determined by the FEA solver. ---*/

  if (config->GetFSISimulation()) return;

  SU2_OMP_SAFE_GLOBAL_ACCESS(directSolver->GetNodes()->RegisterBoundDisp();)
}

void CDiscAdjMeshSolver::ExtractAdjointSolution(CGeometry* geometry, CConfig* config, bool crossTerm) {
  SU2_ZONE_SCOPED

  /*--- Extract the sensitivities of the mesh coordinates ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    /*--- Extract the adjoint solution from the original mesh coordinates ---*/

    su2double valSolution[MAXNVAR] = {0.0};
    directSolver->GetNodes()->GetAdjointMeshCoord(iPoint, valSolution);

    /*--- Store the adjoint solution (the container is reused) ---*/

    nodes->SetSolution(iPoint, valSolution);
  }
  END_SU2_OMP_FOR
}

void CDiscAdjMeshSolver::ExtractAdjointVariables(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Extract the sensitivities of the boundary displacements, except for FSI. ---*/

  if (config->GetFSISimulation()) return;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    su2double valSolution[MAXNVAR] = {0.0};
    directSolver->GetNodes()->GetAdjointBoundDisp(iPoint, valSolution);

    nodes->SetBoundDispSens(iPoint, valSolution);
  }
  END_SU2_OMP_FOR
}

void CDiscAdjMeshSolver::SetSensitivity(CGeometry* geometry, CConfig* config, CSolver* solver) {
  SU2_ZONE_SCOPED

  SU2_OMP_PARALLEL {
    const bool timeStepping = (config->GetTimeMarching() != TimeMarching::STEADY);
    const auto eps = config->GetAdjSharpLimiterCoeff() * config->GetRefElemLength();

    /*--- Extract the sensitivities ---*/
    ExtractAdjointSolution(geometry, config, false);

    /*--- Extract the adjoint variables: sensitivities of the boundary displacements ---*/
    ExtractAdjointVariables(geometry, config);

    /*--- Store the sensitivities in the flow adjoint container ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      /*--- If sharp edge, set the sensitivity to 0 on that region ---*/
      su2double limiter = 1.0;
      if (config->GetSensRemoveSharp() && (geometry->nodes->GetSharpEdgeDistance(iPoint) < eps)) {
        limiter = 0.0;
      }

      for (auto iDim = 0u; iDim < nDim; iDim++) {
        /*--- The sensitivity was extracted using ExtractAdjoint_Solution ---*/
        const su2double sensitivity = limiter * nodes->GetSolution(iPoint, iDim);

        /*--- Store the sensitivities ---*/
        if (!timeStepping) {
          solver->GetNodes()->SetSensitivity(iPoint, iDim, sensitivity);
        } else {
          solver->GetNodes()->SetSensitivity(iPoint, iDim,
                                             solver->GetNodes()->GetSensitivity(iPoint, iDim) + sensitivity);
        }
      }
    }
    END_SU2_OMP_FOR

    solver->SetSurfaceSensitivity(geometry, config);
  }
  END_SU2_OMP_PARALLEL
}

void CDiscAdjMeshSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter,
                                     bool updateGeo) {
  SU2_ZONE_SCOPED
}
