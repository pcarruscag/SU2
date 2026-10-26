/*!
 * \file CAdjTurbVariable.cpp
 * \brief Main subroutines for solving turbulent adjoint problems.
 * \author F. Palacios, A. Bueno, T. Economon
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

#include "../../include/solvers/CAdjTurbSolver.hpp"

CAdjTurbSolver::CAdjTurbSolver() : CSolver() {}

CAdjTurbSolver::CAdjTurbSolver(CGeometry* geometry, CConfig* config, unsigned short iMesh) : CSolver() {
  SU2_ZONE_SCOPED

  adjoint = true;

  nDim = geometry->GetnDim();
  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  /*--- Dimension of the problem  ---*/
  nVar = config->GetnTurbVar();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar + 1;

  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  residualRMS.resize(nVar, 0.0);
  residualMax.resize(nVar, 0.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  residual = new su2double[nVar];
  residualI = new su2double[nVar];
  residualJ = new su2double[nVar];

  solution = new su2double[nVar];
  solutionI = new su2double[nVar];
  solutionJ = new su2double[nVar];

  /*--- Define some auxiliar vector related with the geometry ---*/
  vectorI = new su2double[nDim];
  vectorJ = new su2double[nDim];

  /*--- Define some auxiliar vector related with the flow solution ---*/
  flowSolutionI = new su2double[nDim + 2];
  flowSolutionJ = new su2double[nDim + 2];

  /*--- Point to point Jacobians ---*/
  jacobianIi = new su2double*[nVar];
  jacobianIj = new su2double*[nVar];
  jacobianJi = new su2double*[nVar];
  jacobianJj = new su2double*[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    jacobianIi[iVar] = new su2double[nVar];
    jacobianIj[iVar] = new su2double[nVar];
    jacobianJi[iVar] = new su2double[nVar];
    jacobianJj[iVar] = new su2double[nVar];
  }

  /*--- Initialization of the structure of the whole Jacobian ---*/
  jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);
  jacobian.SetValZero();
  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);

  /*--- Far-Field values and initizalization ---*/
  bool restart = config->GetRestart();

  nodes = new CAdjTurbVariable(0.0, nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  if (restart && (iMesh == MESH_0)) {
    unsigned long index;
    su2double dullVal;
    string filename, adjExt, textLine;
    ifstream restartFile;

    /*--- Restart the solution from file information ---*/
    string meshFilename = config->GetSolutionAdjFileName();
    filename = config->GetObjFuncExtension(meshFilename);

    restartFile.open(filename.data(), ios::in);

    /*--- In case there is no file ---*/
    if (restartFile.fail()) {
      SU2_MPI::Error(string("There is no adjoint restart file ") + filename, CURRENT_FUNCTION);
    }

    /*--- Read all lines in the restart file ---*/
    long iPointLocal;
    unsigned long iPointGlobal = 0;
    unsigned long iPointGlobalLocal = 0;
    unsigned short rbufNotMatching = 0, sbufNotMatching = 0;

    /*--- The first line is the header ---*/

    getline(restartFile, textLine);

    for (iPointGlobal = 0; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++) {
      getline(restartFile, textLine);

      istringstream pointLine(textLine);

      /*--- Retrieve local index. If this node from the restart file lives
       on the current processor, we will load and instantiate the vars. ---*/

      iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

      if (iPointLocal > -1) {
        if (nDim == 2)
          pointLine >> index >> dullVal >> dullVal >> dullVal >> dullVal >> dullVal >> dullVal >> solution[0];
        if (nDim == 3)
          pointLine >> index >> dullVal >> dullVal >> dullVal >> dullVal >> dullVal >> dullVal >> dullVal >> dullVal >>
              solution[0];
        nodes->SetSolution(iPointLocal, 0, solution[0]);
        nodes->SetSolutionOld(iPointLocal, 0, solution[0]);
        iPointGlobalLocal++;
      }
    }

    /*--- Detect a wrong solution file ---*/

    if (iPointGlobalLocal < nPointDomain) {
      sbufNotMatching = 1;
    }

#ifndef HAVE_MPI
    rbufNotMatching = sbufNotMatching;
#else
    SU2_MPI::Allreduce(&sbufNotMatching, &rbufNotMatching, 1, MPI_UNSIGNED_SHORT, MPI_SUM, SU2_MPI::GetComm());
#endif
    if (rbufNotMatching != 0) {
      SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                         string("It could be empty lines at the end of the file."),
                     CURRENT_FUNCTION);
    }

    /*--- Close the restart file ---*/
    restartFile.close();
  }

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);
}

CAdjTurbSolver::~CAdjTurbSolver() {
  SU2_ZONE_SCOPED
  delete nodes;
}

void CAdjTurbSolver::BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                    CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, iVertex;

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      solution[0] = 0.0;

      /*--- Set the solution values and zero the residual ---*/
      nodes->SetSolutionOld(iPoint, solution);
      linSysRes.SetBlockZero(iPoint);

      /*--- Change rows of the Jacobian (includes 1 in the diagonal) ---*/
      jacobian.DeleteValsRowi(iPoint, 0);
    }
  }
}

void CAdjTurbSolver::BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                      CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, iVertex;

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {
      solution[0] = 0.0;

      /*--- Set the solution values and zero the residual ---*/
      nodes->SetSolutionOld(iPoint, solution);
      linSysRes.SetBlockZero(iPoint);

      /*--- Change rows of the Jacobian (includes 1 in the diagonal) ---*/
      jacobian.DeleteValsRowi(iPoint, 0);
    }
  }
}

void CAdjTurbSolver::BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                                CNumerics* viscNumerics, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED
  unsigned long iPoint, iVertex;

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Set Normal ---*/
    convNumerics->SetNormal(geometry->vertex[marker][iVertex]->GetNormal());

    /*--- Set Conservative variables (for convection) ---*/
    su2double* uI = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
    convNumerics->SetConservative(uI, nullptr);

    /*--- Turbulent adjoint variables w/o reconstruction ---*/
    su2double* turbPsiI = nodes->GetSolution(iPoint);
    convNumerics->SetTurbAdjointVar(turbPsiI, nullptr);

    /*--- Add Residuals and Jacobians ---*/
    convNumerics->ComputeResidual(residual, jacobianIi, nullptr, config);
    linSysRes.AddBlock(iPoint, residual);
    jacobian.AddBlock2Diag(iPoint, jacobianIi);
  }
}

void CAdjTurbSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                   bool output) {
  SU2_ZONE_SCOPED

  linSysRes.SetValZero();
  /*--- Initialize the Jacobian matrices ---*/
  jacobian.SetValZero();

  /*--- Gradient of the adjoint turbulent variables ---*/
  if (config->GetKindGradientMethod() == GREEN_GAUSS) SetSolutionGradientGG(geometry, config, -1);
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) SetSolutionGradientLS(geometry, config, -1);

  /*--- Gradient of the turbulent variables ---*/
  if (config->GetKindGradientMethod() == GREEN_GAUSS)
    solverContainer[TURB_SOL]->SetSolutionGradientGG(geometry, config, -1);
  if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES)
    solverContainer[TURB_SOL]->SetSolutionGradientLS(geometry, config, -1);
}

void CAdjTurbSolver::UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                    CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[CONV_TERM];

  unsigned long iEdge, iPoint, jPoint;
  su2double *uI, *uJ, *turbPsiI, *turbPsiJ;

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge ---*/
    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    /*--- Conservative variables w/o reconstruction ---*/
    uI = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
    uJ = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(jPoint);
    numerics->SetConservative(uI, uJ);

    /*--- Set normal vectors and length ---*/
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Turbulent adjoint variables w/o reconstruction ---*/
    turbPsiI = nodes->GetSolution(iPoint);
    turbPsiJ = nodes->GetSolution(jPoint);
    numerics->SetTurbAdjointVar(turbPsiI, turbPsiJ);

    /*--- Gradient of turbulent variables w/o reconstruction ---*/
    const auto turbVarGradI = solverContainer[TURB_SOL]->GetNodes()->GetGradient(iPoint);
    const auto turbVarGradJ = solverContainer[TURB_SOL]->GetNodes()->GetGradient(jPoint);
    numerics->SetScalarVarGradient(turbVarGradI, turbVarGradJ);

    /*--- Set normal vectors and length ---*/
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    numerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

    /*--- Add and Subtract Residual ---*/
    linSysRes.AddBlock(iPoint, residualI);
    linSysRes.AddBlock(jPoint, residualJ);
    jacobian.AddBlock2Diag(iPoint, jacobianIi);
    jacobian.AddBlock(iPoint, jPoint, jacobianIj);
    jacobian.AddBlock(jPoint, iPoint, jacobianJi);
    jacobian.AddBlock2Diag(jPoint, jacobianJj);
  }
}

void CAdjTurbSolver::ViscousResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                     CConfig* config, unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[VISC_TERM];

  unsigned long iEdge, iPoint, jPoint;
  su2double *coordI, *coordJ;

  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
    /*--- Points in edge ---*/
    iPoint = geometry->edges->GetNode(iEdge, 0);
    jPoint = geometry->edges->GetNode(iEdge, 1);

    /*--- Points coordinates, and set normal vectors and length ---*/
    coordI = geometry->nodes->GetCoord(iPoint);
    coordJ = geometry->nodes->GetCoord(jPoint);
    numerics->SetCoord(coordI, coordJ);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Conservative variables w/o reconstruction, turbulent variables w/o reconstruction,
     and turbulent adjoint variables w/o reconstruction ---*/
    numerics->SetConservative(solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint),
                              solverContainer[FLOW_SOL]->GetNodes()->GetSolution(jPoint));
    numerics->SetScalarVar(solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint),
                           solverContainer[TURB_SOL]->GetNodes()->GetSolution(jPoint));
    numerics->SetTurbAdjointVar(nodes->GetSolution(iPoint), nodes->GetSolution(jPoint));

    /*--- Viscosity ---*/
    numerics->SetLaminarViscosity(solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint),
                                  solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(jPoint));

    /*--- Turbulent adjoint variables w/o reconstruction ---*/
    numerics->SetTurbAdjointGradient(nodes->GetGradient(iPoint), nodes->GetGradient(jPoint));

    /*--- Compute residual in a non-conservative way, and update ---*/
    numerics->ComputeResidual(residualI, residualJ, jacobianIi, jacobianIj, jacobianJi, jacobianJj, config);

    /*--- Update adjoint viscous residual ---*/
    linSysRes.AddBlock(iPoint, residualI);
    linSysRes.AddBlock(jPoint, residualJ);

    jacobian.AddBlock2Diag(iPoint, jacobianIi);
    jacobian.AddBlock(iPoint, jPoint, jacobianIj);
    jacobian.AddBlock(jPoint, iPoint, jacobianJi);
    jacobian.AddBlock2Diag(jPoint, jacobianJj);
  }
}

void CAdjTurbSolver::SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                                    CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numericsContainer[SOURCE_FIRST_TERM];
  // CNumerics* second_numerics = numericsContainer[SOURCE_SECOND_TERM];

  unsigned long iPoint;
  su2double *uI, *turbVarI;
  su2double* turbPsiI;  // Gradients

  /*--- Piecewise source term ---*/
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    /*--- Conservative variables w/o reconstruction ---*/
    uI = solverContainer[FLOW_SOL]->GetNodes()->GetSolution(iPoint);
    numerics->SetConservative(uI, nullptr);

    /*--- Gradient of primitive variables w/o reconstruction ---*/
    auto gradPrimVarI = solverContainer[FLOW_SOL]->GetNodes()->GetGradientPrimitive(iPoint);
    numerics->SetPrimVarGradient(gradPrimVarI, nullptr);

    /*--- Laminar viscosity of the fluid ---*/
    numerics->SetLaminarViscosity(solverContainer[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint), 0.0);

    /*--- Turbulent variables w/o reconstruction ---*/
    turbVarI = solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint);
    numerics->SetScalarVar(turbVarI, nullptr);

    /*--- Gradient of Turbulent Variables w/o reconstruction ---*/
    auto turbVarGradI = solverContainer[TURB_SOL]->GetNodes()->GetGradient(iPoint);
    numerics->SetScalarVarGradient(turbVarGradI, nullptr);

    /*--- Turbulent adjoint variables w/o reconstruction ---*/
    turbPsiI = nodes->GetSolution(iPoint);
    numerics->SetTurbAdjointVar(turbPsiI, nullptr);

    /*--- Gradient of Adjoint flow variables w/o reconstruction
     (for non-conservative terms depending on gradients of flow adjoint vars.) ---*/
    auto psiVarGradI = solverContainer[ADJFLOW_SOL]->GetNodes()->GetGradient(iPoint);
    numerics->SetAdjointVarGradient(psiVarGradI, nullptr);

    /*--- Set volume and distances to the surface ---*/
    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));
    numerics->SetDistance(geometry->nodes->GetWallDistance(iPoint), 0.0);

    /*--- Add and Subtract Residual ---*/
    numerics->ComputeResidual(residual, jacobianIi, nullptr, config);
    linSysRes.AddBlock(iPoint, residual);
    jacobian.AddBlock2Diag(iPoint, jacobianIi);
  }

  //  /*--- Conservative Source Term ---*/
  //  su2double **TurbVar_Grad_j;
  //  unsigned long jPoint, iEdge;
  //
  //  for (iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {
  //
  //    /*--- Points in edge ---*/
  //    iPoint = geometry->edges->GetNode(iEdge,0);
  //    jPoint = geometry->edges->GetNode(iEdge,1);
  //
  //    /*--- Gradient of turbulent variables w/o reconstruction ---*/
  //    turbVarGradI = solverContainer[TURB_SOL]->GetNodes()->GetGradient(iPoint);
  //    TurbVar_Grad_j = solverContainer[TURB_SOL]->GetNodes()->GetGradient(jPoint);
  //    second_numerics->SetScalarVarGradient(turbVarGradI, TurbVar_Grad_j);
  //
  //    /*--- Turbulent adjoint variables w/o reconstruction ---*/
  //    turbPsiI = nodes->GetSolution(iPoint);
  //    TurbPsi_j = nodes->GetSolution(jPoint);
  //    second_numerics->SetTurbAdjointVar(turbPsiI, TurbPsi_j);
  //
  //    /*--- Set normal vectors and length ---*/
  //    second_numerics->SetNormal(geometry->edges->GetNormal(iEdge));
  //
  //    /*--- Add and Subtract Residual ---*/
  //    second_numerics->ComputeResidual(Residual, Jacobian_ii, Jacobian_jj, config);
  //    LinSysRes.AddBlock(iPoint, Residual);
  //    LinSysRes.SubtractBlock(jPoint, Residual);
  //    Jacobian.AddBlock2Diag(iPoint, Jacobian_ii);
  //    Jacobian.AddBlock(iPoint, jPoint, Jacobian_jj);
  //    Jacobian.SubtractBlock(jPoint, iPoint, Jacobian_ii);
  //    Jacobian.SubtractBlock2Diag(jPoint, Jacobian_jj);
  //
  //  }
}

void CAdjTurbSolver::ImplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned short iVar;
  unsigned long iPoint;
  su2double delta, vol;

  /*--- Set maximum residual to zero ---*/

  SetResToZero();

  /*--- Build implicit system ---*/

  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Read the volume ---*/

    vol = geometry->nodes->GetVolume(iPoint);

    /*--- Modify matrix diagonal to assure diagonal dominance ---*/

    delta = vol / (config->GetCFLRedCoeffAdjTurb() * solverContainer[FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint));

    jacobian.AddVal2Diag(iPoint, delta);

    /*--- Right hand side of the system (-Residual) and initial guess (x = 0) ---*/

    for (iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) = -linSysRes(iPoint, iVar);
      linSysSol(iPoint, iVar) = 0.0;
      residualRMS[iVar] += linSysRes(iPoint, iVar) * linSysRes(iPoint, iVar);
      AddResMax(iVar, fabs(linSysRes(iPoint, iVar)), geometry->nodes->GetGlobalIndex(iPoint),
                geometry->nodes->GetCoord(iPoint));
    }
  }

  /*--- Initialize residual and solution at the ghost points ---*/

  for (iPoint = nPointDomain; iPoint < nPoint; iPoint++) {
    for (iVar = 0; iVar < nVar; iVar++) {
      linSysRes(iPoint, iVar) = 0.0;
      linSysSol(iPoint, iVar) = 0.0;
    }
  }

  /*--- Solve or smooth the linear system ---*/

  system.Solve(jacobian, linSysRes, linSysSol, geometry, config);

  /*--- Update solution (system written in terms of increments) ---*/

  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (iVar = 0; iVar < nVar; iVar++) nodes->AddSolution(iPoint, iVar, linSysSol[iPoint * nVar + iVar]);
  }

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MpiQuantities::SOLUTION);
  CompleteComms(geometry, config, MpiQuantities::SOLUTION);

  /*--- Compute the root mean square residual ---*/

  SetResidualRMS(geometry, config);
}
