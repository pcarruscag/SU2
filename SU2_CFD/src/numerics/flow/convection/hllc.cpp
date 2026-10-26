/*!
 * \file hllc.cpp
 * \brief Implementations of HLLC schemes.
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

#include "../../../../include/numerics/flow/convection/hllc.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwHLLCFlow::CUpwHLLCFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) : CNumerics(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();

  gamma = config->GetGamma();

  gammaMinusOne = gamma - 1.0;

  intermediateState = new su2double [nVar];
  dSmDU            = new su2double [nVar];
  dPIDU            = new su2double [nVar];
  drhoStarDU       = new su2double [nVar];
  dpStarDU         = new su2double [nVar];
  dEStarDU         = new su2double [nVar];

  velocityI        = new su2double [nDim];
  velocityJ        = new su2double [nDim];
  roeVelocity       = new su2double [nDim];

  flux = new su2double [nVar];
  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }
}

CUpwHLLCFlow::~CUpwHLLCFlow() {

  delete [] intermediateState;
  delete [] dSmDU;
  delete [] dPIDU;
  delete [] drhoStarDU;
  delete [] dpStarDU;
  delete [] dEStarDU;

  delete [] velocityI;
  delete [] velocityJ;
  delete [] roeVelocity;

  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    delete [] jacobianI[iVar];
    delete [] jacobianJ[iVar];
  }
  delete [] flux;
  delete [] jacobianI;
  delete [] jacobianJ;

}

CNumerics::ResidualType<> CUpwHLLCFlow::ComputeResidual(const CConfig* config) {

  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Face area (norm or the normal vector) ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  /*-- Unit Normal ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim] / area;

  /*-- Fluid velocity at node i,j ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim]  = vI[iDim+1];
    velocityJ[iDim]  = vJ[iDim+1];
  }

  /*--- Primitive variables at point i ---*/

  pressureI = vI[nDim+1];
  densityI  = vI[nDim+2];
  enthalpyI = vI[nDim+3];

  /*--- Primitive variables at point j ---*/

  pressureJ = vJ[nDim+1];
  densityJ  = vJ[nDim+2];
  enthalpyJ = vJ[nDim+3];

  sqVelI = GeometryToolbox::SquaredNorm(nDim, velocityI);
  sqVelJ = GeometryToolbox::SquaredNorm(nDim, velocityJ);

  energyI = enthalpyI - pressureI / densityI;
  energyJ = enthalpyJ - pressureJ / densityJ;

  soundSpeedI = sqrt((enthalpyI - 0.5 * sqVelI) * gammaMinusOne);
  soundSpeedJ = sqrt((enthalpyJ - 0.5 * sqVelJ) * gammaMinusOne);

  /*--- Projected velocities ---*/

  projVelocityI = GeometryToolbox::DotProduct(nDim, velocityI, unitNormal);
  projVelocityJ = GeometryToolbox::DotProduct(nDim, velocityJ, unitNormal);

  /*--- Projected Grid Velocity ---*/

  projInterfaceVel = 0;

  if (dynamicGrid) {

    for (iDim = 0; iDim < nDim; iDim++)
      projInterfaceVel += 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * unitNormal[iDim];

    soundSpeedI -= projInterfaceVel;
    soundSpeedJ += projInterfaceVel;

    projVelocityI -= projInterfaceVel;
    projVelocityJ -= projInterfaceVel;
  }

  /*--- Roe's averaging ---*/

  rrho = ( sqrt(densityI) + sqrt(densityJ) );

  for (iDim = 0; iDim < nDim; iDim++) {
    roeVelocity[iDim] = ( velocityI[iDim] * sqrt(densityI) + velocityJ[iDim] * sqrt(densityJ) ) / rrho;
  }
  sqVelRoe = GeometryToolbox::SquaredNorm(nDim, roeVelocity);
  roeProjVelocity = GeometryToolbox::DotProduct(nDim, roeVelocity, unitNormal) - projInterfaceVel;

  /*--- Mean Roe variables iPoint and jPoint ---*/

  roeDensity = sqrt( densityI * densityJ );
  roeEnthalpy = ( sqrt(densityJ) * enthalpyJ + sqrt(densityI) * enthalpyI) / rrho;

  /*--- Roe-averaged speed of sound ---*/

  roeSoundSpeed  = sqrt( gammaMinusOne * ( roeEnthalpy - 0.5 * sqVelRoe  ) ) - projInterfaceVel;

  /*--- Speed of sound at L and R ---*/

  sL = min( roeProjVelocity - roeSoundSpeed, projVelocityI - soundSpeedI);
  sR = max( roeProjVelocity + roeSoundSpeed, projVelocityJ + soundSpeedJ);

  /*--- speed of contact surface ---*/

  rho = densityJ * (sR - projVelocityJ) - densityI * (sL - projVelocityI);
  sM = ( pressureI - pressureJ - densityI * projVelocityI * ( sL - projVelocityI ) + densityJ * projVelocityJ * ( sR - projVelocityJ ) ) / rho;

  /*--- Pressure at right and left (Pressure_j=Pressure_i) side of contact surface ---*/

  pStar = densityJ * ( projVelocityJ - sR ) * ( projVelocityJ - sM ) + pressureJ;


  if (sM > 0.0) {

    if (sL > 0.0) {

      /*--- Compute Left Flux ---*/

      flux[0] = densityI * projVelocityI;
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = densityI * velocityI[iDim] * projVelocityI + pressureI * unitNormal[iDim];
      flux[nVar-1] = enthalpyI * densityI * projVelocityI;

    }
    else {

      /*--- Compute Flux Left Star from Left Star State ---*/

      rhoSL = ( sL - projVelocityI ) / ( sL - sM );

      intermediateState[0] = rhoSL * densityI;
      for (iDim = 0; iDim < nDim; iDim++)
        intermediateState[iDim+1] = rhoSL * densityI * velocityI[iDim] + (pStar - pressureI) * unitNormal[iDim] / (sL - sM);
      intermediateState[nVar-1] = rhoSL * densityI * energyI - (pressureI * projVelocityI - pStar * sM) / (sL - sM);


      flux[0] = sM * intermediateState[0];
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = sM * intermediateState[iDim+1] + pStar * unitNormal[iDim];
      flux[nVar-1] = sM * ( intermediateState[nVar-1] + pStar ) + pStar * projInterfaceVel;
    }
  }
  else {

    if (sR < 0.0) {

      /*--- Compute Right Flux ---*/

      flux[0] = densityJ * projVelocityJ;
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = densityJ * velocityJ[iDim] * projVelocityJ + pressureJ * unitNormal[iDim];
      flux[nVar-1] = enthalpyJ * densityJ * projVelocityJ;
    }
    else {

      /*--- Compute Flux Right Star from Right Star State ---*/

      rhoSR = ( sR - projVelocityJ ) / ( sR - sM );

      intermediateState[0] = rhoSR * densityJ;
      for (iDim = 0; iDim < nDim; iDim++)
        intermediateState[iDim+1] = rhoSR * densityJ * velocityJ[iDim] + (pStar - pressureJ) * unitNormal[iDim] / (sR - sM);
      intermediateState[nVar-1] = rhoSR * densityJ * energyJ - (pressureJ * projVelocityJ - pStar * sM) / (sR - sM);


      flux[0] = sM * intermediateState[0];
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = sM * intermediateState[iDim+1] + pStar * unitNormal[iDim];
      flux[nVar-1] = sM * (intermediateState[nVar-1] + pStar ) + pStar * projInterfaceVel;
    }
  }

  for (iVar = 0; iVar < nVar; iVar++) flux[iVar] *= area;

  /*--- Return early if the Jacobians do not need to be computed. ---*/

  if (!implicit) return ResidualType<>(flux, jacobianI, jacobianJ);

  if (sM > 0.0) {

    if (sL > 0.0) {

      /*--- Compute Jacobian based on Left State ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++)
          jacobianJ[iVar][jVar] = 0;

      GetInviscidProjJac(velocityI, &energyI, unitNormal, 1.0, jacobianI);

    }
    else {
      /*--- Compute Jacobian based on Left Star State ---*/

      eStar = intermediateState[nVar-1];
      omega = 1/(sL-sM);
      omegaSM = omega * sM;


      /*--------- Left Jacobian ---------*/


      /*--- Computing pressure derivatives d/dU_L (PI) ---*/

      dPIDU[0] = 0.5 * gammaMinusOne * sqVelI;
      for (iDim = 0; iDim < nDim; iDim++)
        dPIDU[iDim+1] = - gammaMinusOne * velocityI[iDim];
      dPIDU[nVar-1] = gammaMinusOne;


      /*--- Computing d/dU_L (Sm) ---*/

      dSmDU[0] = ( - projVelocityI * projVelocityI + sM * sL + dPIDU[0] ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = ( unitNormal[iDim] * ( 2 * projVelocityI - sL - sM ) + dPIDU[iDim+1] ) / rho;
      dSmDU[nVar-1] = dPIDU[nVar-1] / rho;


      /*--- Computing d/dU_L (rhoStar) ---*/

      drhoStarDU[0] = omega * ( sL + intermediateState[0] * dSmDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        drhoStarDU[iDim+1] = omega * ( - unitNormal[iDim] + intermediateState[0] * dSmDU[iDim+1] );
      drhoStarDU[nVar-1] = omega * intermediateState[0] * dSmDU[nVar-1];


      /*--- Computing d/dU_L (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityI * (sR - projVelocityJ) * dSmDU[iVar];


      /*--- Computing d/dU_L (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );

      dEStarDU[0] += omega * projVelocityI * ( enthalpyI - dPIDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        dEStarDU[iDim+1] += omega * ( - unitNormal[iDim] * enthalpyI - projVelocityI * dPIDU[iDim+1] );
      dEStarDU[nVar-1] += omega * ( sL - projVelocityI - projVelocityI * dPIDU[nVar-1] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[0][iVar] = sM * drhoStarDU[iVar] + intermediateState[0] * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (jDim = 0; jDim < nDim; jDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianI[jDim+1][iVar] = ( omegaSM + 1 ) * ( unitNormal[jDim] * dpStarDU[iVar] + intermediateState[jDim+1] * dSmDU[iVar] );

        jacobianI[jDim+1][0] += omegaSM * velocityI[jDim] * projVelocityI;

        jacobianI[jDim+1][jDim+1] += omegaSM * (sL - projVelocityI);

        for (iDim = 0; iDim < nDim; iDim++)
          jacobianI[jDim+1][iDim+1] -= omegaSM * velocityI[jDim] * unitNormal[iDim];

        for (iVar = 0; iVar < nVar; iVar++)
          jacobianI[jDim+1][iVar] -= omegaSM * dPIDU[iVar] * unitNormal[jDim];
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[nVar-1][iVar] = sM * ( dEStarDU[iVar] + dpStarDU[iVar] ) + ( eStar + pStar ) * dSmDU[iVar];


      /*--------- Right Jacobian ---------*/


      /*--- Computing d/dU_R (Sm) ---*/

      dSmDU[0] = ( projVelocityJ * projVelocityJ - sM * sR - 0.5 * gammaMinusOne * sqVelJ ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = - ( unitNormal[iDim] * ( 2 * projVelocityJ - sR - sM) - gammaMinusOne * velocityJ[iDim] ) / rho;
      dSmDU[nVar-1]  = - gammaMinusOne / rho;


      /*--- Computing d/dU_R (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityJ * (sL - projVelocityI) * dSmDU[iVar];


      /*--- Computing d/dU_R (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[0][iVar] = intermediateState[0] * ( omegaSM + 1 ) * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianJ[iDim+1][iVar] = ( omegaSM + 1 ) * ( intermediateState[iDim+1] * dSmDU[iVar] + unitNormal[iDim] * dpStarDU[iVar] );
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[nVar-1][iVar] = sM * (dEStarDU[iVar] + dpStarDU[iVar]) + (eStar + pStar) * dSmDU[iVar];
    }
  }
  else {
    if (sR < 0.0) {

      /*--- Compute Jacobian based on Right State ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++)
          jacobianI[iVar][jVar] = 0;

      GetInviscidProjJac(velocityJ, &energyJ, unitNormal, 1.0, jacobianJ);

    }
    else {
      /*--- Compute Jacobian based on Right Star State ---*/

      eStar = intermediateState[nVar-1];
      omega = 1/(sR-sM);
      omegaSM = omega * sM;


      /*--------- Left Jacobian ---------*/


      /*--- Computing d/dU_L (Sm) ---*/

      dSmDU[0] = ( - projVelocityI * projVelocityI + sM * sL + 0.5 * gammaMinusOne * sqVelI ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = ( unitNormal[iDim] * ( 2 * projVelocityI - sL - sM ) - gammaMinusOne * velocityI[iDim] ) / rho;
      dSmDU[nVar-1] = gammaMinusOne / rho;


      /*--- Computing d/dU_L (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityI * (sR - projVelocityJ) * dSmDU[iVar];


      /*--- Computing d/dU_L (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[0][iVar] = intermediateState[0] * ( omegaSM + 1 ) * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianI[iDim+1][iVar] = (omegaSM + 1) * ( intermediateState[iDim+1] * dSmDU[iVar] + unitNormal[iDim] * dpStarDU[iVar] );
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[nVar-1][iVar] = sM * (dEStarDU[iVar] + dpStarDU[iVar]) + (eStar + pStar) * dSmDU[iVar];



      /*--------- Right Jacobian ---------*/


      /*--- Computing pressure derivatives d/dU_R (PI) ---*/

      dPIDU[0] = 0.5 * gammaMinusOne * sqVelJ;
      for (iDim = 0; iDim < nDim; iDim++)
        dPIDU[iDim+1] = - gammaMinusOne * velocityJ[iDim];
      dPIDU[nVar-1] = gammaMinusOne;



      /*--- Computing d/dU_R (Sm) ---*/

      dSmDU[0] = - ( - projVelocityJ * projVelocityJ + sM * sR + dPIDU[0] ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = - ( unitNormal[iDim] * ( 2 * projVelocityJ - sR - sM) + dPIDU[iDim+1] ) / rho;
      dSmDU[nVar-1]  = - dPIDU[nVar-1] / rho;


      /*--- Computing d/dU_R (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityJ * (sL - projVelocityI) * dSmDU[iVar];


      /*--- Computing d/dU_R (rhoStar) ---*/

      drhoStarDU[0] = omega * ( sR + intermediateState[0] * dSmDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        drhoStarDU[iDim+1] = omega * ( - unitNormal[iDim] + intermediateState[0] * dSmDU[iDim+1] );
      drhoStarDU[nVar-1] = omega * intermediateState[0] * dSmDU[nVar-1];


      /*--- Computing d/dU_R (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );

      dEStarDU[0] += omega * projVelocityJ * ( enthalpyJ - dPIDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        dEStarDU[iDim+1] += omega * ( - unitNormal[iDim] * enthalpyJ - projVelocityJ * dPIDU[iDim+1] );
      dEStarDU[nVar-1] += omega * ( sR - projVelocityJ - projVelocityJ * dPIDU[nVar-1] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[0][iVar] = sM * drhoStarDU[iVar] + intermediateState[0] * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (jDim = 0; jDim < nDim; jDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianJ[jDim+1][iVar] = ( omegaSM + 1 ) * ( unitNormal[jDim] * dpStarDU[iVar] + intermediateState[jDim+1] * dSmDU[iVar] );

        jacobianJ[jDim+1][0] += omegaSM * velocityJ[jDim] * projVelocityJ;

        jacobianJ[jDim+1][jDim+1] += omegaSM * (sR - projVelocityJ);

        for (iDim = 0; iDim < nDim; iDim++)
          jacobianJ[jDim+1][iDim+1] -= omegaSM * velocityJ[jDim] * unitNormal[iDim];

        for (iVar = 0; iVar < nVar; iVar++)
          jacobianJ[jDim+1][iVar] -= omegaSM * dPIDU[iVar] * unitNormal[jDim];
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[nVar-1][iVar] = sM * ( dEStarDU[iVar] + dpStarDU[iVar] ) + ( eStar + pStar ) * dSmDU[iVar];

    }
  }

  /*--- Scale Jacobians by area (from Flux *= Area). ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      jacobianI[iVar][jVar] *= area;
      jacobianJ[iVar][jVar] *= area;
    }
  }
  return ResidualType<>(flux, jacobianI, jacobianJ);
}

CUpwGeneralHLLCFlow::CUpwGeneralHLLCFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) : CNumerics(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamicGrid = config->GetDynamicGrid();

  gamma = config->GetGamma();

  intermediateState = new su2double [nVar];
  dSmDU            = new su2double [nVar];
  dPIDU            = new su2double [nVar];
  drhoStarDU       = new su2double [nVar];
  dpStarDU         = new su2double [nVar];
  dEStarDU         = new su2double [nVar];

  velocityI        = new su2double [nDim];
  velocityJ        = new su2double [nDim];
  roeVelocity       = new su2double [nDim];

  flux = new su2double [nVar];
  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }
}

CUpwGeneralHLLCFlow::~CUpwGeneralHLLCFlow() {

  delete [] intermediateState;
  delete [] dSmDU;
  delete [] dPIDU;
  delete [] drhoStarDU;
  delete [] dpStarDU;
  delete [] dEStarDU;

  delete [] velocityI;
  delete [] velocityJ;
  delete [] roeVelocity;

  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    delete [] jacobianI[iVar];
    delete [] jacobianJ[iVar];
  }
  delete [] flux;
  delete [] jacobianI;
  delete [] jacobianJ;

}

CNumerics::ResidualType<> CUpwGeneralHLLCFlow::ComputeResidual(const CConfig* config) {

  implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Face area (norm or the normal vector) ---*/

  area = GeometryToolbox::Norm(nDim, normal);

  /*-- Unit Normal ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim] / area;

  /*-- Fluid velocity at node i,j ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim]  = vI[iDim+1];
    velocityJ[iDim]  = vJ[iDim+1];
  }

  /*--- Primitive variables at point i ---*/

  pressureI = vI[nDim+1];
  densityI  = vI[nDim+2];
  enthalpyI = vI[nDim+3];

  /*--- Primitive variables at point j ---*/

  pressureJ = vJ[nDim+1];
  densityJ  = vJ[nDim+2];
  enthalpyJ = vJ[nDim+3];


  sqVelI = 0.0;
  sqVelJ = 0.0;

  for (iDim = 0; iDim < nDim; iDim++) {
    sqVelI += velocityI[iDim] * velocityI[iDim];
    sqVelJ += velocityJ[iDim] * velocityJ[iDim];
  }

  energyI         = enthalpyI - pressureI / densityI;
  staticEnthalpyI = enthalpyI - 0.5 * sqVelI;
  staticEnergyI   = energyI - 0.5 * sqVelI;

  kappaI = sI[1] / densityI;
  chiI   = sI[0] - kappaI * staticEnergyI;
  soundSpeedI = sqrt(chiI + staticEnthalpyI * kappaI);


  energyJ         = enthalpyJ - pressureJ / densityJ;
  staticEnthalpyJ = enthalpyJ - 0.5 * sqVelJ;
  staticEnergyJ   = energyJ - 0.5 * sqVelJ;

  kappaJ = sJ[1] / densityJ;
  chiJ   = sJ[0] - kappaJ * staticEnergyJ;
  soundSpeedJ = sqrt(chiJ + staticEnthalpyJ * kappaJ);

  /*--- Projected velocities ---*/

  projVelocityI = 0.0;
  projVelocityJ = 0.0;

  for (iDim = 0; iDim < nDim; iDim++) {
    projVelocityI += velocityI[iDim] * unitNormal[iDim];
    projVelocityJ += velocityJ[iDim] * unitNormal[iDim];
  }


  /*--- Projected Grid Velocity ---*/

  projInterfaceVel = 0;

  if (dynamicGrid) {

    for (iDim = 0; iDim < nDim; iDim++)
      projInterfaceVel += 0.5 * ( gridVelI[iDim] + gridVelJ[iDim] )*unitNormal[iDim];

    soundSpeedI -= projInterfaceVel;
    soundSpeedJ += projInterfaceVel;

    projVelocityI -= projInterfaceVel;
    projVelocityJ -= projInterfaceVel;
  }

  /*--- Roe's averaging ---*/

  rrho = ( sqrt(densityI) + sqrt(densityJ) );

  sqVelRoe        = 0.0;
  roeProjVelocity  = - projInterfaceVel;

  for (iDim = 0; iDim < nDim; iDim++) {
    roeVelocity[iDim] = ( velocityI[iDim] * sqrt(densityI) + velocityJ[iDim] * sqrt(densityJ) ) / rrho;
    sqVelRoe        +=  roeVelocity[iDim] * roeVelocity[iDim];
    roeProjVelocity  +=  roeVelocity[iDim] * unitNormal[iDim];
  }

  /*--- Mean Roe variables iPoint and jPoint ---*/

  roeKappa = 0.5 * ( kappaI + kappaJ );
  roeChi   = 0.5 * ( chiI + chiJ );
  roeDensity = sqrt( densityI * densityJ );
  roeEnthalpy = ( sqrt(densityJ) * enthalpyJ + sqrt(densityI) * enthalpyI) / rrho;

  VinokurMontagne();

  /*--- Roe-averaged speed of sound ---*/

  //RoeSoundSpeed2 = RoeChi + RoeKappa * ( RoeEnthalpy - 0.5 * sq_velRoe );
  roeSoundSpeed  = sqrt( roeChi + roeKappa * ( roeEnthalpy - 0.5 * sqVelRoe ) ) - projInterfaceVel;

  /*--- Speed of sound at L and R ---*/

  sL = min( roeProjVelocity - roeSoundSpeed, projVelocityI - soundSpeedI );
  sR = max( roeProjVelocity + roeSoundSpeed, projVelocityJ + soundSpeedJ );

  /*--- speed of contact surface ---*/

  rho = densityJ * (sR - projVelocityJ) - densityI * (sL - projVelocityI);
  sM = ( pressureI - pressureJ - densityI * projVelocityI * ( sL - projVelocityI ) + densityJ * projVelocityJ * ( sR - projVelocityJ ) ) / rho;

  /*--- Pressure at right and left (Pressure_j=Pressure_i) side of contact surface ---*/

  pStar = densityJ * ( projVelocityJ - sR ) * ( projVelocityJ - sM ) + pressureJ;


  if (sM > 0.0) {

    if (sL > 0.0) {

      /*--- Compute Left Flux ---*/

      flux[0] = densityI * projVelocityI;
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = densityI * velocityI[iDim] * projVelocityI + pressureI * unitNormal[iDim];
      flux[nVar-1] = enthalpyI * densityI * projVelocityI;
    }
    else {

      /*--- Compute Flux Left Star from Left Star State ---*/

      rhoSL = ( sL - projVelocityI ) / ( sL - sM );

      intermediateState[0] = rhoSL * densityI;
      for (iDim = 0; iDim < nDim; iDim++)
        intermediateState[iDim+1] = rhoSL * ( densityI * velocityI[iDim] + ( pStar - pressureI ) / ( sL - projVelocityI ) * unitNormal[iDim] ) ;
      intermediateState[nVar-1] = rhoSL * ( densityI * energyI - ( pressureI * projVelocityI - pStar * sM) / ( sL - projVelocityI ) );


      flux[0] = sM * intermediateState[0];
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = sM * intermediateState[iDim+1] + pStar * unitNormal[iDim];
      flux[nVar-1] = sM * ( intermediateState[nVar-1] + pStar )  + pStar * projInterfaceVel;
    }
  }
  else {

    if (sR < 0.0) {

      /*--- Compute Right Flux ---*/

      flux[0] = densityJ * projVelocityJ;
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = densityJ * velocityJ[iDim] * projVelocityJ + pressureJ * unitNormal[iDim];
      flux[nVar-1] = enthalpyJ * densityJ * projVelocityJ;
    }
    else {

      /*--- Compute Flux Right Star from Right Star State ---*/

      rhoSR = ( sR - projVelocityJ ) / ( sR - sM );

      intermediateState[0] = rhoSR * densityJ;
      for (iDim = 0; iDim < nDim; iDim++)
        intermediateState[iDim+1] = rhoSR * ( densityJ * velocityJ[iDim] + ( pStar - pressureJ ) / ( sR - projVelocityJ ) * unitNormal[iDim] ) ;
      intermediateState[nVar-1] = rhoSR * ( densityJ * energyJ - ( pressureJ * projVelocityJ - pStar * sM ) / ( sR - projVelocityJ ) );


      flux[0] = sM * intermediateState[0];
      for (iDim = 0; iDim < nDim; iDim++)
        flux[iDim+1] = sM * intermediateState[iDim+1] + pStar * unitNormal[iDim];
      flux[nVar-1] = sM * (intermediateState[nVar-1] + pStar )  + pStar * projInterfaceVel;
    }
  }

  for (iVar = 0; iVar < nVar; iVar++) flux[iVar] *= area;

  /*--- Return early if the Jacobians do not need to be computed. ---*/

  if (!implicit) return ResidualType<>(flux, jacobianI, jacobianJ);

  if (sM > 0.0) {

    if (sL > 0.0) {

      /*--- Compute Jacobian based on Left State ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++)
          jacobianJ[iVar][jVar] = 0;


      GetInviscidProjJac(velocityI, &enthalpyI, &chiI, &kappaI, unitNormal, 1.0, jacobianI);

    }
    else {
      /*--- Compute Jacobian based on Left Star State ---*/

      eStar = intermediateState[nVar-1];
      omega = 1/(sL-sM);
      omegaSM = omega * sM;


      /*--------- Left Jacobian ---------*/


      /*--- Computing pressure derivatives d/dU_L (PI) ---*/

      dPIDU[0] = chiI - 0.5 * kappaI * sqVelI;
      for (iDim = 0; iDim < nDim; iDim++)
        dPIDU[iDim+1] = - kappaI * velocityI[iDim];
      dPIDU[nVar-1] = kappaI;


      /*--- Computing d/dU_L (Sm) ---*/

      dSmDU[0] = ( - projVelocityI * projVelocityI + sM * sL + dPIDU[0] ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = ( unitNormal[iDim] * ( 2 * projVelocityI - sL - sM ) + dPIDU[iDim+1] ) / rho;
      dSmDU[nVar-1] = dPIDU[nVar-1] / rho;


      /*--- Computing d/dU_L (rhoStar) ---*/

      drhoStarDU[0] = omega * ( sL + intermediateState[0] * dSmDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        drhoStarDU[iDim+1] = omega * ( - unitNormal[iDim] + intermediateState[0] * dSmDU[iDim+1] );
      drhoStarDU[nVar-1] = omega * intermediateState[0] * dSmDU[nVar-1];


      /*--- Computing d/dU_L (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityI * (sR - projVelocityJ) * dSmDU[iVar];


      /*--- Computing d/dU_L (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );

      dEStarDU[0] += omega * projVelocityI * ( enthalpyI - dPIDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        dEStarDU[iDim+1] += omega * ( - unitNormal[iDim] * enthalpyI - projVelocityI * dPIDU[iDim+1] );
      dEStarDU[nVar-1] += omega * ( sL - projVelocityI - projVelocityI * dPIDU[nVar-1] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[0][iVar] = sM * drhoStarDU[iVar] + intermediateState[0] * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (jDim = 0; jDim < nDim; jDim++) {

        for (iVar = 0; iVar < nVar; iVar++)
          jacobianI[jDim+1][iVar] = ( omegaSM + 1 ) * ( unitNormal[jDim] * dpStarDU[iVar] + intermediateState[jDim+1] * dSmDU[iVar] );

        jacobianI[jDim+1][0] += omegaSM * velocityI[jDim] * projVelocityI;

        jacobianI[jDim+1][jDim+1] += omegaSM * (sL - projVelocityI);

        for (iDim = 0; iDim < nDim; iDim++)
          jacobianI[jDim+1][iDim+1] -= omegaSM * velocityI[jDim] * unitNormal[iDim];

        for (iVar = 0; iVar < nVar; iVar++)
          jacobianI[jDim+1][iVar] -= omegaSM * dPIDU[iVar] * unitNormal[jDim];
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[nVar-1][iVar] = sM * ( dEStarDU[iVar] + dpStarDU[iVar] ) + ( eStar + pStar ) * dSmDU[iVar];


      /*--------- Right Jacobian ---------*/


      /*--- Computing pressure derivatives d/dU_R (PI) ---*/

      dPIDU[0] = chiJ - 0.5 * kappaJ * sqVelJ;
      for (iDim = 0; iDim < nDim; iDim++)
        dPIDU[iDim+1] = - kappaJ * velocityJ[iDim];
      dPIDU[nVar-1] = kappaJ;


      /*--- Computing d/dU_R (Sm) ---*/

      dSmDU[0] = ( projVelocityJ * projVelocityJ - sM * sR - dPIDU[0] ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = - ( unitNormal[iDim] * ( 2 * projVelocityJ - sR - sM) + dPIDU[iDim+1] ) / rho;
      dSmDU[nVar-1]  = - dPIDU[nVar-1] / rho;


      /*--- Computing d/dU_R (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityJ * (sL - projVelocityI) * dSmDU[iVar];


      /*--- Computing d/dU_R (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[0][iVar] = intermediateState[0] * ( omegaSM + 1 ) * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianJ[iDim+1][iVar] = ( omegaSM + 1 ) * ( intermediateState[iDim+1] * dSmDU[iVar] + unitNormal[iDim] * dpStarDU[iVar] );
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[nVar-1][iVar] = sM * (dEStarDU[iVar] + dpStarDU[iVar]) + (eStar + pStar) * dSmDU[iVar];
    }
  }
  else {
    if (sR < 0.0) {

      /*--- Compute Jacobian based on Right State ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        for (jVar = 0; jVar < nVar; jVar++)
          jacobianI[iVar][jVar] = 0;

      GetInviscidProjJac(velocityJ, &enthalpyJ, &chiJ, &kappaJ, unitNormal, 1.0, jacobianJ);

    }
    else {
      /*--- Compute Jacobian based on Right Star State ---*/

      eStar = intermediateState[nVar-1];
      omega = 1/(sR-sM);
      omegaSM = omega * sM;


      /*--------- Left Jacobian ---------*/


      /*--- Computing pressure derivatives d/dU_L (PI) ---*/

      dPIDU[0] = chiI - 0.5 * kappaI * sqVelI;
      for (iDim = 0; iDim < nDim; iDim++)
        dPIDU[iDim+1] = - kappaI * velocityI[iDim];
      dPIDU[nVar-1] = kappaI;


      /*--- Computing d/dU_L (Sm) ---*/

      dSmDU[0] = ( - projVelocityI * projVelocityI + sM * sL + dPIDU[0] ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = ( unitNormal[iDim] * ( 2 * projVelocityI - sL - sM ) + dPIDU[iDim+1] ) / rho;
      dSmDU[nVar-1] = dPIDU[nVar-1] / rho;


      /*--- Computing d/dU_L (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityI * (sR - projVelocityJ) * dSmDU[iVar];


      /*--- Computing d/dU_L (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[0][iVar] = intermediateState[0] * ( omegaSM + 1 ) * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (iDim = 0; iDim < nDim; iDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianI[iDim+1][iVar] = (omegaSM + 1) * ( intermediateState[iDim+1] * dSmDU[iVar] + unitNormal[iDim] * dpStarDU[iVar] );
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianI[nVar-1][iVar] = sM * (dEStarDU[iVar] + dpStarDU[iVar]) + (eStar + pStar) * dSmDU[iVar];



      /*--------- Right Jacobian ---------*/


      /*--- Computing pressure derivatives d/dU_R (PI) ---*/

      dPIDU[0] = chiJ - 0.5 * kappaJ * sqVelJ;
      for (iDim = 0; iDim < nDim; iDim++)
        dPIDU[iDim+1] = - kappaJ * velocityJ[iDim];
      dPIDU[nVar-1] = kappaJ;


      /*--- Computing d/dU_R (Sm) ---*/

      dSmDU[0] = - ( - projVelocityJ * projVelocityJ + sM * sR + dPIDU[0] ) / rho;
      for (iDim = 0; iDim < nDim; iDim++)
        dSmDU[iDim+1] = - ( unitNormal[iDim] * ( 2 * projVelocityJ - sR - sM) + dPIDU[iDim+1] ) / rho;
      dSmDU[nVar-1]  = - dPIDU[nVar-1] / rho;


      /*--- Computing d/dU_R (pStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dpStarDU[iVar] = densityJ * (sL - projVelocityI) * dSmDU[iVar];


      /*--- Computing d/dU_R (rhoStar) ---*/

      drhoStarDU[0] = omega * ( sR + intermediateState[0] * dSmDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        drhoStarDU[iDim+1] = omega * ( - unitNormal[iDim] + intermediateState[0] * dSmDU[iDim+1] );
      drhoStarDU[nVar-1] = omega * intermediateState[0] * dSmDU[nVar-1];


      /*--- Computing d/dU_R (EStar) ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        dEStarDU[iVar] = omega * ( sM * dpStarDU[iVar] + ( eStar + pStar ) * dSmDU[iVar] );

      dEStarDU[0] += omega * projVelocityJ * ( enthalpyJ - dPIDU[0] );
      for (iDim = 0; iDim < nDim; iDim++)
        dEStarDU[iDim+1] += omega * ( - unitNormal[iDim] * enthalpyJ - projVelocityJ * dPIDU[iDim+1] );
      dEStarDU[nVar-1] += omega * ( sR - projVelocityJ - projVelocityJ * dPIDU[nVar-1] );



      /*--- Jacobian First Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[0][iVar] = sM * drhoStarDU[iVar] + intermediateState[0] * dSmDU[iVar];

      /*--- Jacobian Middle Rows ---*/

      for (jDim = 0; jDim < nDim; jDim++) {
        for (iVar = 0; iVar < nVar; iVar++)
          jacobianJ[jDim+1][iVar] = ( omegaSM + 1 ) * ( unitNormal[jDim] * dpStarDU[iVar] + intermediateState[jDim+1] * dSmDU[iVar] );

        jacobianJ[jDim+1][0] += omegaSM * velocityJ[jDim] * projVelocityJ;

        jacobianJ[jDim+1][jDim+1] += omegaSM * (sR - projVelocityJ);

        for (iDim = 0; iDim < nDim; iDim++)
          jacobianJ[jDim+1][iDim+1] -= omegaSM * velocityJ[jDim] * unitNormal[iDim];

        for (iVar = 0; iVar < nVar; iVar++)
          jacobianJ[jDim+1][iVar] -= omegaSM * dPIDU[iVar] * unitNormal[jDim];
      }

      /*--- Jacobian Last Row ---*/

      for (iVar = 0; iVar < nVar; iVar++)
        jacobianJ[nVar-1][iVar] = sM * ( dEStarDU[iVar] + dpStarDU[iVar] ) + ( eStar + pStar ) * dSmDU[iVar];
    }
  }

  /*--- Scale Jacobians by area (from Flux *= Area). ---*/
  for (iVar = 0; iVar < nVar; iVar++) {
    for (jVar = 0; jVar < nVar; jVar++) {
      jacobianI[iVar][jVar] *= area;
      jacobianJ[iVar][jVar] *= area;
    }
  }
  return ResidualType<>(flux, jacobianI, jacobianJ);
}

void CUpwGeneralHLLCFlow::VinokurMontagne() {

  su2double deltaRhoStaticEnergy, deltaRho, deltaP, errP, s, d;

  deltaRho = densityJ - densityI;
  deltaP   = pressureJ - pressureI;

  roeKappaStaticEnthalpy = 0.5 * ( staticEnthalpyI * kappaI + staticEnthalpyJ * kappaJ );

  s = roeChi + roeKappaStaticEnthalpy;

  d = s*s * deltaRho * deltaRho + deltaP * deltaP;

  deltaRhoStaticEnergy = densityJ * staticEnergyJ - densityI * staticEnergyI;

  errP = deltaP - roeChi * deltaRho - roeKappa * deltaRhoStaticEnergy;

  if (abs((d - deltaP*errP)/densityI) > 1e-3 && abs(deltaRho/densityI) > 1e-3 && s/densityI > 1e-3) {

    roeKappa = ( d * roeKappa ) / ( d - deltaP * errP );
    roeChi   = ( d * roeChi+ s*s * deltaRho * errP ) / ( d - deltaP * errP );

  }
}
