/*!
 * \file radiation.cpp
 * \brief This file contains the implementation of the numerical
 *        methods for radiation.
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

#include "../../include/numerics/radiation.hpp"

CNumericsRadiation::CNumericsRadiation(unsigned short valNDim,
                         unsigned short valNVar,
                         const CConfig *config)
                         : CNumerics(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeRadiation() == EULER_IMPLICIT);
  incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);

  absorptionCoeff = config->GetAbsorptionCoeff();
  scatteringCoeff = config->GetScatteringCoeff();

  absorptionCoeff = max(absorptionCoeff,0.001);

  temperatureRef = config->GetTemperatureRef();

}

CSourceP1::CSourceP1(unsigned short valNDim, unsigned short valNVar, const CConfig *config) :
           CNumericsRadiation(valNDim, valNVar, config) { }

void CSourceP1::ComputeResidual(su2double *residual, su2double **jacobianI, CConfig *config) {

  /*--- Retrieve the energy at the node i ---*/
  energyI = radVarI[0];

  /*--- Retrieve the temperature at the node i ---*/
  temperatureI = vI[nDim+1];

  /*--- Compute the blackbody intensity for gray media ---*/
  blackBodyIntensity = 4.0*STEFAN_BOLTZMANN*pow(temperatureI,4.0);

  /*--- Source term from black-body and energy contributions ---*/
  residual[0] = absorptionCoeff * volume * (blackBodyIntensity - energyI);

  /*--- Contribution to the Jacobian ---*/
  if (implicit) {
    jacobianI[0][0] = - absorptionCoeff * volume;
  }

}

CAvgGradCorrectedP1::CAvgGradCorrectedP1(unsigned short valNDim, unsigned short valNVar,
                                           const CConfig *config) :
                      CNumericsRadiation(valNDim, valNVar, config) {

  gammaP1 = 1.0 / (3.0*(absorptionCoeff + scatteringCoeff));
}

void CAvgGradCorrectedP1::ComputeResidual(su2double *residual, su2double **jacobianI,
                                           su2double **jacobianJ, CConfig *config) {
  constexpr int nVar = 1;

  AD::StartPreacc();
  AD::SetPreaccIn(coordI, nDim); AD::SetPreaccIn(coordJ, nDim);
  AD::SetPreaccIn(normal, nDim);
  AD::SetPreaccIn(radVarI,nVar); AD::SetPreaccIn(radVarJ,nVar);
  AD::SetPreaccIn(radVarGradI,nVar,nDim); AD::SetPreaccIn(radVarGradJ,nVar,nDim);

  su2double normalGrad[nVar], correctedGrad[nVar];

  auto projVectorIj = ComputeProjectedGradient(nDim, nVar, normal, coordI, coordJ, radVarGradI,
                                                 radVarGradJ, true, radVarI, radVarJ,
                                                 normalGrad, correctedGrad);

  residual[0] = gammaP1*correctedGrad[0];

  /*--- For Jacobians -> Use of TSL approx. to compute derivatives of the gradients ---*/

  if (implicit) {
    jacobianI[0][0] = -gammaP1*projVectorIj;
    jacobianJ[0][0] =  gammaP1*projVectorIj;
  }

  AD::SetPreaccOut(residual, nVar);
  AD::EndPreacc();
}
