/*!
 * \file CFEABoundVariable.cpp
 * \brief Definition of the variables for FEM elastic structural problems.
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

#include "../../include/variables/CFEABoundVariable.hpp"

CFEABoundVariable::CFEABoundVariable(const su2double* fea, unsigned long npoint, unsigned long ndim, unsigned long nvar,
                                     CConfig* config)
    : CFEAVariable(fea, npoint, ndim, nvar, config) {
  vertexMap.Reset(nPoint);
}

void CFEABoundVariable::AllocateBoundaryVariables(CConfig* config) {
  if (vertexMap.GetIsValid()) return;  // nothing to do

  /*--- Count number of vertices and build map ---*/

  unsigned long nBoundPt = vertexMap.Build();

  /*--- Allocate ---*/

  fsiAnalysis = config->GetFSISimulation();

  /*--- Surface residual ---*/
  residualExtSurf.resize(nBoundPt, nVar) = su2double(0.0);

  /*--- Flow traction ---*/
  if (fsiAnalysis) flowTraction.resize(nBoundPt, nVar) = su2double(0.0);

  /*--- Generalized alpha integration method requires storing the old residuals ---*/
  if (config->GetKindTimeIntSchemeFEA() == StructTimeInt::GENERALIZED_ALPHA) {
    residualExtSurfN.resize(nBoundPt, nVar) = su2double(0.0);

    if (fsiAnalysis) flowTractionN.resize(nBoundPt, nVar) = su2double(0.0);
  }
}

void CFEABoundVariable::SetFlowTractionN() { flowTractionN = flowTraction; }

void CFEABoundVariable::SetSurfaceLoadResN() { residualExtSurfN = residualExtSurf; }

void CFEABoundVariable::ClearSurfaceLoadRes() { residualExtSurf.setConstant(0.0); }

void CFEABoundVariable::RegisterFlowTraction(bool reset) {
  if (!fsiAnalysis) return;
  for (unsigned long iVertex = 0; iVertex < flowTraction.rows(); iVertex++)
    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      if (reset)
        AD::ResetInput(flowTraction(iVertex, iVar));
      else
        AD::RegisterInput(flowTraction(iVertex, iVar));
}
