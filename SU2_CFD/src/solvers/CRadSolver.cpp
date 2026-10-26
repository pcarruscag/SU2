/*!
 * \file CRadP1Solver.cpp
 * \brief Main subroutines for solving generic radiation problems (P1, M1, discrete ordinates...)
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

#include "../../include/solvers/CRadSolver.hpp"
#include "../../include/variables/CRadVariable.hpp"

CRadSolver::CRadSolver()
    : CSolver(){SU2_ZONE_SCOPED

      }

      CRadSolver::CRadSolver(CGeometry * geometry, CConfig * config)
    : CSolver() {
  SU2_ZONE_SCOPED

  absorptionCoeff = config->GetAbsorptionCoeff();
  scatteringCoeff = config->GetScatteringCoeff();

  absorptionCoeff = max(absorptionCoeff, 0.01);
}

void CRadSolver::SetVolumetricHeatSource(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned long iPoint;
  unsigned short iDim;

  su2double cp[3] = {0.0, 0.0, 0.0};
  su2double alpha = config->GetHeatSourceRotZ() * PI_NUMBER / 180.0;
  su2double opRot[3] = {0.0, 0.0, 0.0};
  const su2double* op;
  const su2double* oc = config->GetHeatSourceCenter();
  const su2double* axes = config->GetHeatSourceAxes();
  su2double check;
  // Reset the boolean for all points
  nodes->ResetVolHeatSource();
  // Loop over all points and determine whether they are inside
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    check = 0;
    op = geometry->nodes->GetCoord(iPoint);
    // Reference point with respect to center of the ellipse
    for (iDim = 0; iDim < nDim; iDim++) cp[iDim] = op[iDim] - oc[iDim];
    // Rotate point with respect to Z axis
    opRot[0] = oc[0] + cp[0] * cos(alpha) + cp[1] * sin(alpha);
    opRot[1] = oc[1] - cp[0] * sin(alpha) + cp[1] * cos(alpha);
    // Check if rotated point is inside the ellipse
    for (iDim = 0; iDim < nDim; iDim++) check += pow(opRot[iDim] - oc[iDim], 2.0) / pow(axes[iDim], 2.0);
    if (check <= 1) nodes->SetVolHeatSource(iPoint);
  }
}

void CRadSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/

  unsigned short iVar;
  unsigned long index;

  bool rans =
      ((config->GetKindSolver() == MainSolver::INC_RANS) || (config->GetKindSolver() == MainSolver::DISC_ADJ_INC_RANS));

  string unstExt, textLine;
  ifstream restartFile;

  string restartFilename = config->GetSolutionFileName();
  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  if (config->GetReadBinaryRestart()) {
    restartFilename = config->GetFilename(restartFilename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
  } else {
    restartFilename = config->GetFilename(restartFilename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
  }

  int counter = 0;
  long iPointLocal = 0;
  unsigned long iPointGlobal = 0;
  unsigned long iPointGlobalLocal = 0;

  /*--- Skip flow variables ---*/

  unsigned short skipVars = 0;

  if (nDim == 2) skipVars += 6;
  if (nDim == 3) skipVars += 8;

  bool incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);
  bool energy = config->GetEnergyEquation();
  bool weaklyCoupledHeat = config->GetWeaklyCoupledHeat();

  if (incompressible && ((!energy) && (!weaklyCoupledHeat))) skipVars--;

  /*--- Skip turbulent variables ---*/

  if (rans) skipVars += solver[MESH_0][TURB_SOL]->GetnVar();

  /*--- Load data from the restart into correct containers. ---*/

  counter = 0;
  for (iPointGlobal = 0; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      index = counter * restartVars[1] + skipVars;
      for (iVar = 0; iVar < nVar; iVar++) solution[iVar] = restartData[index + iVar];
      nodes->SetSolution(iPointLocal, solution);
      iPointGlobalLocal++;

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- Detect a wrong solution file ---*/

  if (iPointGlobalLocal < nPointDomain) {
    SU2_MPI::Error(string("The solution file ") + restartFilename + string(" doesn't match with the mesh file!\n") +
                       string("It could be empty lines at the end of the file."),
                   CURRENT_FUNCTION);
  }

  /*--- MPI communication ---*/
  solver[MESH_0][RAD_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][RAD_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  /*--- Preprocess the fluid solver to compute the primitive variables ---*/
  solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                          RUNTIME_FLOW_SYS, true);

  /*--- Postprocess the radiation solver to compute the source term that goes into the fluid equations ---*/
  solver[MESH_0][RAD_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};
}
