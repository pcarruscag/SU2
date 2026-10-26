/*!
 * \file CFEAVariable.cpp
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

#include "../../include/variables/CFEAVariable.hpp"

CFEAVariable::CFEAVariable(const su2double *fea, unsigned long npoint, unsigned long ndim,
                           unsigned long nvar, CConfig *config) :
  CVariable(npoint, ndim, config->GetTimeDomain()? 3*nvar : nvar, config) {

  /*--- In time domain CVariable::nVar is mult. by 3 ^^^ (for vel. and accel.)
   * and the original value then restored (below). ---*/
  nVar = nvar;
  /*--- This simplifies the discrete adjoint of this solver, as it allows an abstract
   * treatment of the "state" (disp. vel. accel.) whose details are only important
   * for the primal solver. In time domain the primal "believes" it has nVar variables,
   * which it uses for linear solvers, and then handles velocity and acceleration
   * explicitly (for time integration). Whereas the discrete adjoint "thinks" the
   * primal solution has 3*nVar variables. This is a little different from simply
   * giving names to parts of the solution, it requires the methods of CVariable that
   * deal with adjoints to deduce "nVar" from the container, rather than relying on
   * the nVar member (which is manipulated above, so that CVariable::SetSolution, etc.
   * still work as expected for the primal solver). ---*/

  const bool dynamicAnalysis   = config->GetTimeDomain();
  const bool bodyForces        = config->GetGravityForce() || config->GetBodyForce() || config->GetCentrifugalForce();
  const bool prestretchFem     = config->GetPrestretch();  // Structure is prestretched
  const bool discreteAdjoint   = config->GetDiscreteAdjoint();
  const bool refgeom            = config->GetRefGeom(); // Reference geometry needs to be stored
  const bool multizone          = config->GetMultizoneProblem();
  const bool fsiAnalysis       = config->GetFSISimulation() || multizone;

  vonMisesStress.resize(nPoint) = su2double(0.0);
  /*--- For completeness we also output sigma_zz in 2D. ---*/
  stress.resize(nPoint, 2 * nDim);

  /*--- Initialization of variables ---*/
  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint)
    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      solution(iPoint,iVar) = fea[iVar];

  if (fsiAnalysis) {
    solutionPred.resize(nPoint,nVar);
    solutionPredOld.resize(nPoint,nVar);

    for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint)
      for (unsigned long iVar = 0; iVar < nVar; iVar++)
        solutionPred(iPoint,iVar) = solutionPredOld(iPoint,iVar) = fea[iVar];
  }

  if (dynamicAnalysis) {
    if (fsiAnalysis) solutionVelPred.resize(nPoint,nVar);

    for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
      for (unsigned long iVar = 0; iVar < nVar; iVar++) {
        SolutionVelTimeN(iPoint,iVar) = SolutionVel(iPoint,iVar) = fea[iVar+nVar];
        SolutionAccelTimeN(iPoint,iVar) = SolutionAccel(iPoint,iVar) = fea[iVar+2*nVar];
        if (fsiAnalysis) solutionVelPred(iPoint,iVar) = fea[iVar+nVar];
      }
    }
  }

  if (discreteAdjoint && fsiAnalysis) solutionOld = solution;

  /*--- Body residual ---*/
  if (bodyForces) residualExtBody.resize(nPoint,nVar) = su2double(0.0);

  if (refgeom) referenceGeometry.resize(nPoint,nVar);

  if (prestretchFem) prestretch.resize(nPoint,nVar);

  if (multizone) SetBGSSolutionK();

  if (config->GetTopologyOptimization()) {
    nAuxVar = 1;
    auxVar.resize(nPoint);
  }
}
