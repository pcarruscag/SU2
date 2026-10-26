/*!
 * \file CDiscAdjFEASolver.cpp
 * \brief Main subroutines for solving adjoint FEM elasticity problems.
 * \author R. Sanchez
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

#include "../../include/solvers/CDiscAdjFEASolver.hpp"

CDiscAdjFEASolver::CDiscAdjFEASolver(CGeometry* geometry, CConfig* config, CSolver* valDirectSolver,
                                     unsigned short kindSolver, unsigned short iMesh)
    : CSolver() {
  SU2_ZONE_SCOPED

  adjoint = true;

  unsigned long iPoint;

  const bool dynamic = (config->GetTimeDomain());

  nVar = dynamic ? 3 * valDirectSolver->GetnVar() : valDirectSolver->GetnVar();
  nDim = geometry->GetnDim();

  /*-- Store some information about direct solver ---*/
  this->kindDirectSolver = kindSolver;
  this->directSolver = valDirectSolver;

  nMarker = config->GetnMarkerAll();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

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

  /*--- Initialize the adjoint solution. ---*/

  vector<su2double> init(nVar, 1e-16);
  nodes = new CDiscAdjFEABoundVariable(init.data(), nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Set which points are vertices and allocate boundary data. ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++)
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      long iVertex = geometry->nodes->GetVertex(iPoint, iMarker);
      if (iVertex >= 0) {
        nodes->SetIsVertex(iPoint, true);
        break;
      }
    }
  nodes->AllocateBoundaryVariables(config);

  /*--- Initialize vector structures for multiple material definition ---*/

  nMPROP = config->GetnElasticityMat();

  e.resize(nMPROP);
  nu.resize(nMPROP);
  rho.resize(nMPROP);
  rhoDL.resize(nMPROP);

  /*--- Initialize vector structures for multiple electric regions ---*/

  deEffects = config->GetDEEffects();

  if (deEffects) {
    nEField = config->GetnElectricField();
    eField.resize(nEField);
  }

  /*--- Initialize vector structures for structural-based design variables ---*/

  switch (config->GetDVFEA()) {
    case YOUNG_MODULUS:
    case POISSON_RATIO:
    case DENSITY_VAL:
    case DEAD_WEIGHT:
    case ELECTRIC_FIELD:
      feaDv = true;
      break;
    default:
      feaDv = false;
      break;
  }

  if (feaDv) ReadDV(config);

  solverName = "ADJ.FEA";
}

CDiscAdjFEASolver::~CDiscAdjFEASolver() { delete nodes; }

void CDiscAdjFEASolver::SetRecording(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Under some conditions, linear elasticity problems converge in one iteration.
   * This means that the "clear indices" step of the discrete adjoint solver produces a
   * converged solution regardless of the primal solution given to the adjoint solver.
   * We can take advantage of this for optimization to skip the primal solver. ---*/

  const bool linear = config->GetGeometricConditions() == StructDeformation::SMALL;
  const bool heat = config->GetWeaklyCoupledHeat();
  const bool timeDomain = config->GetTimeDomain();
  const bool keepSolution = linear && !heat && !timeDomain && !std::is_same_v<su2mixedfloat, float>;

  /*--- Restore the solution to the initial (converged) solution or reset AD indices. ---*/

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    if (keepSolution) {
      for (auto iVar = 0u; iVar < nVar; iVar++) AD::ResetInput(directSolver->GetNodes()->GetSolution(iPoint)[iVar]);
    } else {
      for (auto iVar = 0u; iVar < nVar; iVar++)
        directSolver->GetNodes()->SetSolution(iPoint, iVar, nodes->GetSolutionDirect(iPoint)[iVar]);
    }
  }

  /*--- Reset the input for time n ---*/

  if (timeDomain) {
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
      for (auto iVar = 0u; iVar < nVar; iVar++)
        AD::ResetInput(directSolver->GetNodes()->GetSolutionTimeN(iPoint)[iVar]);
  }

  /*--- Set indices to zero ---*/

  RegisterVariables(geometry, config, true);
}

void CDiscAdjFEASolver::RegisterSolution(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool input = true;
  const bool dynamic = config->GetTimeDomain();

  /*--- Register solution at all necessary time instances and other variables on the tape ---*/

  directSolver->GetNodes()->RegisterSolution(input);

  if (dynamic) {
    /*--- Register solution (u), acceleration (u'') and velocity (u') at time step n-1 ---*/

    directSolver->GetNodes()->RegisterSolutionTimeN();
  }
}

void CDiscAdjFEASolver::RegisterVariables(CGeometry* geometry, CConfig* config, bool reset) {
  SU2_ZONE_SCOPED

  /*--- Register element-based values as input ---*/

  unsigned short iVar;

  if (kindDirectSolver == RUNTIME_FEA_SYS) {
    const bool pseudoStatic = config->GetPseudoStatic();

    for (iVar = 0; iVar < nMPROP; iVar++) {
      e[iVar] = config->GetElasticyMod(iVar);
      nu[iVar] = config->GetPoissonRatio(iVar);
      rho[iVar] = pseudoStatic ? 0.0 : config->GetMaterialDensity(iVar);
      rhoDL[iVar] = config->GetMaterialDensity(iVar);
    }

    /*--- Read the values of the electric field ---*/
    if (deEffects) {
      for (iVar = 0; iVar < nEField; iVar++) eField[iVar] = config->GetElectricFieldMod(iVar);
    }

    /*--- Reset index, otherwise messes up other derivatives ---*/
    if (feaDv) {
      for (iVar = 0; iVar < nDV; iVar++) AD::ResetInput(dv[iVar]);
    }

    if (!reset) {
      e.Register();
      nu.Register();
      rho.Register();
      rhoDL.Register();
      if (deEffects) eField.Register();
      if (feaDv) dv.Register();
    }

    /*--- Register or reset the flow tractions ---*/
    if (config->GetnMarkerFluidLoad() > 0) {
      directSolver->GetNodes()->RegisterFlowTraction(reset);
    }
  }

  /*--- Here it is possible to register other variables as input that influence the flow solution
   * and thereby also the objective function. The adjoint values (i.e. the derivatives) can be
   * extracted in the ExtractAdjointVariables routine. ---*/
}

void CDiscAdjFEASolver::RegisterOutput(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool input = false;

  /*--- Register variables as output of the solver iteration ---*/

  directSolver->GetNodes()->RegisterSolution(input);
}

void CDiscAdjFEASolver::ExtractAdjointSolution(CGeometry* geometry, CConfig* config, bool crossTerm) {
  SU2_ZONE_SCOPED

  /*--- Set the old solution, for multi-zone problems this is done after computing the
   *    residuals, otherwise the per-zone-residuals do not make sense, as on entry valSolution
   *    contains contributions from other zones but on extraction it does not. ---*/

  if (!config->GetMultizoneProblem()) nodes->SetOldSolution();

  /*--- Extract and store the adjoint solution ---*/

  AD::BeginUseAdjoints();

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    su2double valSolution[MAXNVAR] = {0.0};
    directSolver->GetNodes()->GetAdjointSolution(iPoint, valSolution);
    nodes->SetSolution(iPoint, valSolution);
  }

  AD::EndUseAdjoints();

  if (crossTerm) return;

  /*--- Extract and store the adjoint solution at time n (including accel. and velocity) ---*/

  if (config->GetTimeDomain()) {
    AD::BeginUseAdjoints();

    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      su2double valSolution[MAXNVAR] = {0.0};
      directSolver->GetNodes()->GetAdjointSolutionTimeN(iPoint, valSolution);
      nodes->SetSolutionTimeN(iPoint, valSolution);
    }

    AD::EndUseAdjoints();
  }

  /*--- Set the residuals ---*/

  SetResToZero();

  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      su2double valResidual = nodes->GetSolution(iPoint, iVar) - nodes->GetSolutionOld(iPoint, iVar);

      residualRMS[iVar] += valResidual * valResidual;
      AddResMax(iVar, fabs(valResidual), geometry->nodes->GetGlobalIndex(iPoint), geometry->nodes->GetCoord(iPoint));
    }
  }

  SetResidualRMS(geometry, config);

  SetIterLinSolver(directSolver->system.GetIterations());
  SetResLinSolver(directSolver->system.GetResidual());
}

void CDiscAdjFEASolver::ExtractAdjointVariables(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  if (kindDirectSolver != RUNTIME_FEA_SYS) return;

  /*--- Sensitivities of material properties and design variables. ---*/

  e.GetDerivative();
  nu.GetDerivative();
  rho.GetDerivative();
  rhoDL.GetDerivative();
  if (deEffects) eField.GetDerivative();
  if (feaDv) dv.GetDerivative();

  /*--- Extract the flow traction sensitivities. ---*/

  if (config->GetnMarkerFluidLoad() > 0) {
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        su2double valSens = directSolver->GetNodes()->ExtractFlowTractionSensitivity(iPoint, iDim);
        nodes->SetFlowTractionSensitivity(iPoint, iDim, valSens);
      }
    }
  }
}

void CDiscAdjFEASolver::SetAdjointOutput(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool dynamic = config->GetTimeDomain();
  const bool deformMesh = (config->GetnMarkerDeformMesh() > 0);
  const bool multizone = config->GetMultizoneProblem();

  su2double valSolution[MAXNVAR] = {0.0};

  unsigned short iVar;

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    for (iVar = 0; iVar < nVar; iVar++) valSolution[iVar] = nodes->GetSolution(iPoint, iVar);

    if (dynamic && !multizone) {
      for (iVar = 0; iVar < nVar; iVar++) valSolution[iVar] += nodes->GetDualTimeDerivative(iPoint, iVar);
    }

    if (deformMesh) {
      for (iVar = 0; iVar < nDim; iVar++) valSolution[iVar] += nodes->GetSourceTermDispAdjoint(iPoint, iVar);

      if (dynamic) {
        for (iVar = 0; iVar < nDim; iVar++) valSolution[nDim + iVar] += nodes->GetSourceTermVelAdjoint(iPoint, iVar);
      }
    }

    directSolver->GetNodes()->SetAdjointSolution(iPoint, valSolution);
  }
}

void CDiscAdjFEASolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* configContainer,
                                      unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                      bool output) {
  SU2_ZONE_SCOPED

  if (configContainer->GetTimeDomain()) {
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
      for (auto iVar = 0u; iVar < nVar; iVar++)
        nodes->SetDualTimeDerivative(iPoint, iVar, nodes->GetSolutionTimeN(iPoint, iVar));
  }
}

void CDiscAdjFEASolver::SetSensitivity(CGeometry* geometry, CConfig* config, CSolver*) {
  SU2_ZONE_SCOPED

  const bool timeDomain = config->GetTimeDomain();

  /*--- Store the final material sensitivities for the time step to increment them on the next time step. ---*/
  if (timeDomain) {
    e.Store();
    nu.Store();
    rho.Store();
    rhoDL.Store();
    if (deEffects) eField.Store();
    if (feaDv) dv.Store();
  }

  /*--- Extract the topology optimization density sensitivities. ---*/

  directSolver->ExtractAdjointVariables(geometry, config);

  /*--- Extract the geometric sensitivities ---*/

  AD::BeginUseAdjoints();

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    auto coord = geometry->nodes->GetCoord(iPoint);

    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      su2double sensitivity = geometry->nodes->GetAdjointSolution(iPoint, iDim);
      AD::ResetInput(coord[iDim]);

      if (!timeDomain) {
        nodes->SetSensitivity(iPoint, iDim, sensitivity);
      } else {
        nodes->SetSensitivity(iPoint, iDim, nodes->GetSensitivity(iPoint, iDim) + sensitivity);
      }
    }
  }

  AD::EndUseAdjoints();
}

void CDiscAdjFEASolver::ReadDV(const CConfig* config) {
  SU2_ZONE_SCOPED

  string filename;
  ifstream propertiesFile;

  /*--- Choose the filename of the design variable ---*/

  switch (config->GetDVFEA()) {
    case YOUNG_MODULUS:
      filename = "dv_young.opt";
      break;
    case POISSON_RATIO:
      filename = "dv_poisson.opt";
      break;
    case DENSITY_VAL:
    case DEAD_WEIGHT:
      filename = "dv_density.opt";
      break;
    case ELECTRIC_FIELD:
      filename = "dv_efield.opt";
      break;
    default:
      filename = "dv.opt";
      break;
  }

  if (rank == MASTER_NODE) cout << "Filename: " << filename << "." << endl;

  propertiesFile.open(filename.data(), ios::in);

  /*--- In case there is no file, all elements get the same property (0) ---*/

  if (propertiesFile.fail()) {
    if (rank == MASTER_NODE) cout << "There is no design variable file." << endl;

    nDV = 1;
    dv.resize(nDV);
    dv[0] = 1.0;
  } else {
    string textLine;
    vector<su2double> values;

    /*--- Skip the first line: it is the header ---*/
    getline(propertiesFile, textLine);

    while (getline(propertiesFile, textLine)) {
      istringstream pointLine(textLine);

      unsigned long index;
      su2double value;
      pointLine >> index >> value;

      values.push_back(value);
    }

    nDV = values.size();
    dv.resize(nDV);
    unsigned short iDV = 0;
    for (const auto& x : values) dv[iDV++] = x;
  }
}

void CDiscAdjFEASolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter,
                                    bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/

  auto filename = config->GetSolutionAdjFileName();
  auto restartFilename = config->GetObjFuncExtension(filename);

  if (config->GetReadBinaryRestart()) {
    restartFilename = config->GetFilename(restartFilename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, filename);
  } else {
    restartFilename = config->GetFilename(restartFilename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, filename);
  }

  BasicLoadRestart(geometry[MESH_0], config, restartFilename, geometry[MESH_0]->GetnDim());
}
