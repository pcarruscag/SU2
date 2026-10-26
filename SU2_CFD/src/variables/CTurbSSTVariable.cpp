/*!
 * \file CTurbSSTVariable.cpp
 * \brief Definition of the solution fields.
 * \author F. Palacios, A. Bueno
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

#include "../../include/variables/CTurbSSTVariable.hpp"

CTurbSSTVariable::CTurbSSTVariable(su2double kine, su2double omega, su2double mut, unsigned long npoint,
                                   unsigned long ndim, unsigned long nvar, const su2double* constants, CConfig* config)
    : CTurbVariable(npoint, ndim, nvar, config) {
  sstParsedOptions = config->GetSSTParsedOptions();

  for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
    solution(iPoint, 0) = kine;
    solution(iPoint, 1) = omega;
  }

  solutionOld = solution;

  sigmaOm2 = constants[3];
  betaStar = constants[6];
  prodLimConst = constants[10];

  f1.resize(nPoint) = su2double(1.0);
  f2.resize(nPoint) = su2double(0.0);
  cDkw.resize(nPoint) = su2double(0.0);

  muT.resize(nPoint) = mut;
}

void CTurbSSTVariable::SetBlendingFunc(unsigned long iPoint, su2double viscosity, su2double dist, su2double density,
                                       TurbTransModel transModel) {
  su2double arg2, arg2A, arg2B, arg1;

  AD::StartPreacc();
  AD::SetPreaccIn(viscosity);
  AD::SetPreaccIn(dist);
  AD::SetPreaccIn(density);
  AD::SetPreaccIn(solution[iPoint], nVar);
  AD::SetPreaccIn(gradient[iPoint], nVar, nDim);

  /*--- Cross diffusion ---*/

  cDkw(iPoint) = 0.0;
  for (unsigned long iDim = 0; iDim < nDim; iDim++)
    cDkw(iPoint) += gradient(iPoint, 0, iDim) * gradient(iPoint, 1, iDim);
  cDkw(iPoint) *= 2.0 * density * sigmaOm2 / solution(iPoint, 1);
  cDkw(iPoint) = max(cDkw(iPoint), pow(10.0, -prodLimConst));

  /*--- F1 ---*/

  arg2A = sqrt(solution(iPoint, 0)) / (betaStar * solution(iPoint, 1) * dist + EPS * EPS);
  arg2B = 500.0 * viscosity / (density * dist * dist * solution(iPoint, 1) + EPS * EPS);
  arg2 = max(arg2A, arg2B);
  arg1 = min(arg2, 4.0 * density * sigmaOm2 * solution(iPoint, 0) / (cDkw(iPoint) * dist * dist + EPS * EPS));
  f1(iPoint) = tanh(pow(arg1, 4.0));

  /*--- F2 ---*/

  arg2 = max(2.0 * arg2A, arg2B);
  f2(iPoint) = tanh(pow(arg2, 2.0));

  /*--- LM model for F1 ---*/
  if (transModel == TurbTransModel::LM) {
    su2double ry = density * dist * sqrt(solution(iPoint, 0)) / viscosity;
    su2double f3 = exp(-pow(ry / 120.0, 8.0));
    f1(iPoint) = max(f1(iPoint), f3);
  }

  AD::SetPreaccOut(f1(iPoint));
  AD::SetPreaccOut(f2(iPoint));
  AD::SetPreaccOut(cDkw(iPoint));
  AD::EndPreacc();
}
