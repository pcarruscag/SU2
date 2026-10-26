/*!
 * \file flow_sources.cpp
 * \brief Implementation of numerics classes for integration
 *        of source terms in fluid flow problems.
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

#include "../../../include/numerics/flow/flow_sources.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CSourceBaseFlow::CSourceBaseFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                                   CNumerics(valNDim, valNVar, config) {
  residual = new su2double [nVar]();
  jacobian = new su2double* [nVar];
  for(unsigned short iVar = 0; iVar < nVar; ++iVar)
    jacobian[iVar] = new su2double [nVar]();
}

CSourceBaseFlow::~CSourceBaseFlow() {
  delete [] residual;
  if(jacobian) {
    for(unsigned short iVar = 0; iVar < nVar; ++iVar)
      delete [] jacobian[iVar];
    delete [] jacobian;
  }
}

CSourceAxisymmetricFlow::CSourceAxisymmetricFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                          CSourceBaseFlow(valNDim, valNVar, config) {

  gamma = config->GetGamma();
  gammaMinusOne = gamma - 1.0;

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  viscous = config->GetViscous();
  rans = (config->GetKindTurbModel() != TurbModel::NONE);

}

CNumerics::ResidualType<> CSourceAxisymmetricFlow::ComputeResidual(const CConfig* config) {

  su2double valPressureI, valEnthalpyI, velocityI, sqVel;
  unsigned short iDim, iVar, jVar;

  /*--- Common calculations for both branches ---*/
  su2double rho = uI[0];                     // density
  su2double u = uI[1]/uI[0];                // u-velocity
  su2double r = coordI[1];                   // radial coordinate
  su2double dvDr = primVarGradI[2][1];     // ∂v/∂r (radial velocity gradient)

  sqVel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI = uI[iDim+1] / uI[0];
    sqVel += velocityI * velocityI;
  }
  valPressureI = gammaMinusOne*uI[0]*(uI[nDim+1]/uI[0]-0.5*sqVel);
  valEnthalpyI = (uI[nDim+1] + valPressureI) / uI[0];

  /*--- Smooth blending between gradient formulation and standard formulation ---*/
  su2double transitionWidth = 50.0 * EPS;  // Smooth transition over 50×EPS (much wider)
  su2double alpha = 0.0;  // Blending factor: 0=gradient_form, 1=standard_form

  if (r > transitionWidth) {
    alpha = 1.0;  // Far from axis: use standard v/r formulation
  } else if (r > EPS) {
    // Smooth transition zone: blend between formulations (gentler slope)
    alpha = 0.5 * (1.0 + tanh(2.0 * (r - 0.5*(EPS + transitionWidth))/(transitionWidth - EPS)));
  } else {
    alpha = 0.0;  // Near axis: use gradient formulation
  }

  /*--- Standard formulation (v/r) ---*/
  su2double stdRes[4];
  yinv = 0.0;
  if (r > EPS) {
    yinv = 1.0/r;
    stdRes[0] = yinv*volume*uI[2];                    // ρv/r
    stdRes[1] = yinv*volume*uI[1]*uI[2]/uI[0];     // ρuv/r
    stdRes[2] = yinv*volume*(uI[2]*uI[2]/uI[0]);   // ρv²/r
    stdRes[3] = yinv*volume*valEnthalpyI*uI[2];        // ρHv/r
  } else {
    // Avoid division by zero, set to zero (will be blended out anyway)
    stdRes[0] = stdRes[1] = stdRes[2] = stdRes[3] = 0.0;
  }

  /*--- Gradient formulation (∂v/∂r) ---*/
  su2double gradRes[4];
  gradRes[0] = volume * rho * dvDr;              // ρ(∂v/∂r)
  gradRes[1] = volume * rho * u * dvDr;          // ρu(∂v/∂r)
  gradRes[2] = 0.0;                               // ρv(∂v/∂r) = 0 since v→0 as r→0
  gradRes[3] = volume * rho * valEnthalpyI * dvDr; // ρH(∂v/∂r)

  /*--- Blend the two formulations ---*/
  residual[0] = (1.0 - alpha) * gradRes[0] + alpha * stdRes[0];
  residual[1] = (1.0 - alpha) * gradRes[1] + alpha * stdRes[1];
  residual[2] = (1.0 - alpha) * gradRes[2] + alpha * stdRes[2];
  residual[3] = (1.0 - alpha) * gradRes[3] + alpha * stdRes[3];

  /*--- Jacobian calculation ---*/
  if (implicit) {
    if (alpha > 0.5) {
      // Use standard Jacobian when mostly in standard formulation
      jacobian[0][0] = 0.0;
      jacobian[0][1] = 0.0;
      jacobian[0][2] = 1.0;
      jacobian[0][3] = 0.0;

      jacobian[1][0] = -uI[1]*uI[2]/(uI[0]*uI[0]);
      jacobian[1][1] = uI[2]/uI[0];
      jacobian[1][2] = uI[1]/uI[0];
      jacobian[1][3] = 0.0;

      jacobian[2][0] = -uI[2]*uI[2]/(uI[0]*uI[0]);
      jacobian[2][1] = 0.0;
      jacobian[2][2] = 2*uI[2]/uI[0];
      jacobian[2][3] = 0.0;

      jacobian[3][0] = -gamma*uI[2]*uI[3]/(uI[0]*uI[0]) + (gamma-1)*uI[2]*(uI[1]*uI[1]+uI[2]*uI[2])/(uI[0]*uI[0]*uI[0]);
      jacobian[3][1] = -(gamma-1)*uI[2]*uI[1]/(uI[0]*uI[0]);
      jacobian[3][2] = gamma*uI[3]/uI[0] - 1/2*(gamma-1)*( (uI[1]*uI[1]+uI[2]*uI[2])/(uI[0]*uI[0]) + 2*uI[2]*uI[2]/(uI[0]*uI[0]) );
      jacobian[3][3] = gamma*uI[2]/uI[0];

      for (iVar=0; iVar < nVar; iVar++)
        for (jVar=0; jVar < nVar; jVar++)
          jacobian[iVar][jVar] *= yinv*volume;
    } else {
      // Near axis: set Jacobian to zero (gradient formulation is more complex)
      for (iVar=0; iVar < nVar; iVar++) {
        for (jVar=0; jVar < nVar; jVar++)
          jacobian[iVar][jVar] = 0.0;
      }
    }
  }

  /*--- Add the viscous terms if necessary. ---*/
  if (viscous) ResidualDiffusion();

  return ResidualType<>(residual, jacobian, nullptr);
}

void CSourceAxisymmetricFlow::ResidualDiffusion(){

  if (!rans){ turbKeI = 0.0; }

  su2double valLaminarViscosityI    = vI[nDim+5];
  su2double valEddyViscosityI       = vI[nDim+6];
  su2double valThermalConductivityI = vI[nDim+7];
  su2double heatCapacityCpI     = vI[nDim+8];

  su2double totalViscosityI = valLaminarViscosityI + valEddyViscosityI;
  su2double totalConductivityI = valThermalConductivityI + heatCapacityCpI*valEddyViscosityI/prandtlTurb;

  su2double u = uI[1]/uI[0];
  su2double v = uI[2]/uI[0];

  residual[0] -= 0.0;
  residual[1] -= volume*(yinv*totalViscosityI*(primVarGradI[1][1]+primVarGradI[2][0])
                         -TWO3*auxVarGradI[0][0]);
  residual[2] -= volume*(yinv*totalViscosityI*2*(primVarGradI[2][1]-v*yinv)
                         -TWO3*auxVarGradI[0][1]);
  residual[3] -= volume*(yinv*(totalViscosityI*(u*(primVarGradI[2][0]+primVarGradI[1][1])
                                                 +v*TWO3*(2*primVarGradI[2][1]-primVarGradI[1][0]
                                                 -v*yinv+uI[0]*turbKeI))
                                                 +totalConductivityI*primVarGradI[0][1])
                                                 -TWO3*(auxVarGradI[1][1]+auxVarGradI[2][0]));
}


CNumerics::ResidualType<> CSourceGeneralAxisymmetricFlow::ComputeResidual(const CConfig* config) {
  unsigned short iVar, jVar;

  if (coordI[1] > EPS) {

    yinv = 1.0/coordI[1];

    su2double valDensityI = uI[0];
    su2double velocity1I = uI[1]/uI[0];
    su2double velocity2I = uI[2]/uI[0];
    su2double energyI = uI[3]/uI[0];

    su2double valPressureI = vJ[3];
    su2double valEnthalpyI = energyI + valPressureI/valDensityI;

    /*--- Inviscid component of the source term. ---*/

    residual[0] = yinv*volume*uI[2];
    residual[1] = yinv*volume*uI[1]*velocity2I;
    residual[2] = yinv*volume*uI[2]*velocity2I;
    residual[3] = yinv*volume*uI[2]*valEnthalpyI;

    if (implicit) {

      su2double dPdrhoEI = sI[0];
      su2double dPdeRhoI = sI[1];

      jacobian[0][0] = 0.0;
      jacobian[0][1] = 0.0;
      jacobian[0][2] = 1.0;
      jacobian[0][3] = 0.0;

      jacobian[1][0] = -velocity1I*velocity2I;
      jacobian[1][1] = velocity2I;
      jacobian[1][2] = velocity1I;
      jacobian[1][3] = 0.0;

      jacobian[2][0] = -velocity2I*velocity2I;
      jacobian[2][1] = 0.0;
      jacobian[2][2] = 2*velocity2I;
      jacobian[2][3] = 0.0;

      jacobian[3][0] = velocity2I*(dPdrhoEI + dPdeRhoI/valDensityI*(velocity1I*velocity1I
                                                                        + velocity2I*velocity2I
                                                                        - energyI) - valEnthalpyI);
      jacobian[3][1] = -velocity1I*velocity2I/valDensityI *dPdeRhoI;
      jacobian[3][2] = valEnthalpyI - velocity2I*velocity2I/valDensityI *dPdeRhoI;
      jacobian[3][3] = velocity2I + velocity2I/valDensityI *dPdeRhoI;

      for (iVar=0; iVar < nVar; iVar++)
        for (jVar=0; jVar < nVar; jVar++)
          jacobian[iVar][jVar] *= yinv*volume;

    }

    /*--- Add the viscous terms if necessary. ---*/

    if (viscous) ResidualDiffusion();

  }

  else {
    /*--- At the axis of symmetry, use L'Hôpital's rule: lim(v/r) = dv/dr ---*/
    const su2double dvDr = primVarGradI[2][1];  // ∂v/∂r (radial velocity gradient)
    const su2double u = uI[1]/uI[0];            // axial velocity u
    const su2double rho = uI[0];                 // density

    /* Compute pressure and enthalpy consistently with the general-gas formulation. */
    const su2double valDensityI = rho;
    const su2double energyI  = uI[3]/uI[0];
    const su2double valPressureI = vJ[3];
    const su2double valEnthalpyI = energyI + valPressureI/valDensityI;

    /*--- Apply L'Hôpital's rule to axisymmetric source terms ---*/
    residual[0] = volume * rho * dvDr;               // ρ(∂v/∂r)
    residual[1] = volume * rho * u * dvDr;           // ρu(∂v/∂r)
    residual[2] = 0.0;                                // ρv(∂v/∂r) = 0 since v=0 at axis
    residual[3] = volume * rho * valEnthalpyI * dvDr;  // ρH(∂v/∂r)

    if (implicit) {
      /* For now, set Jacobian to zero at axis (can be improved later to help with convergence). */
      for (iVar = 0; iVar < nVar; iVar++) {
        for (jVar = 0; jVar < nVar; jVar++)
          jacobian[iVar][jVar] = 0.0;
      }
    }

    /*--- Add the viscous terms if necessary. ---*/
    if (viscous) ResidualDiffusion();

  }

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceIncAxisymmetricFlow::CSourceIncAxisymmetricFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                             CSourceBaseFlow(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  energy   = config->GetEnergyEquation();
  viscous  = config->GetViscous();
  multicomponent = config->GetMulticomponentFluid();
}

CNumerics::ResidualType<> CSourceIncAxisymmetricFlow::ComputeResidual(const CConfig* config) {

  su2double yinv, velocityI[3];
  unsigned short iDim, iVar, jVar;

  if (coordI[1] > EPS) {

    yinv = 1.0/coordI[1];

    /*--- Set primitive variables at points iPoint. ---*/

    pressureI    = vI[0];
    densityIncI  = vI[nDim+2];
    betaInc2I    = vI[nDim+4];
    cpI          = vI[nDim+8];
    enthalpyI    = vI[nDim+3];

    for (iDim = 0; iDim < nDim; iDim++)
      velocityI[iDim] = vI[iDim+1];

    /*--- Inviscid component of the source term. ---*/

    residual[0] = yinv*volume*densityIncI*velocityI[1];
    residual[1] = yinv*volume*densityIncI*velocityI[0]*velocityI[1];
    residual[2] = yinv*volume*densityIncI*velocityI[1]*velocityI[1];
    residual[3] = yinv*volume*densityIncI*enthalpyI*velocityI[1];

    if (implicit) {

      jacobian[0][0] = 0.0;
      jacobian[0][1] = 0.0;
      jacobian[0][2] = 1.0;
      jacobian[0][3] = 0.0;

      jacobian[1][0] = 0.0;
      jacobian[1][1] = velocityI[1];
      jacobian[1][2] = velocityI[0];
      jacobian[1][3] = 0.0;

      jacobian[2][0] = 0.0;
      jacobian[2][1] = 0.0;
      jacobian[2][2] = 2.0*velocityI[1];
      jacobian[2][3] = 0.0;

      jacobian[3][0] = 0.0;
      jacobian[3][1] = 0.0;
      jacobian[3][2] = enthalpyI;
      jacobian[3][3] = velocityI[1];

      for (iVar=0; iVar < nVar; iVar++)
        for (jVar=0; jVar < nVar; jVar++)
          jacobian[iVar][jVar] *= yinv*volume*densityIncI;

    }

    /*--- Add the viscous terms if necessary. ---*/

    if (viscous) {

      laminarViscosityI    = vI[nDim+5];
      eddyViscosityI       = vI[nDim+6];
      thermalConductivityI = vI[nDim+7];

      su2double totalViscosity;

      totalViscosity = (laminarViscosityI + eddyViscosityI);

      /*--- The full stress tensor is needed for variable density ---*/
      ComputeStressTensor(nDim, tau, primVarGradI+1, totalViscosity);

      /*--- Viscous terms. ---*/

      residual[0] -= 0.0;
      residual[1] -= volume*(yinv*tau[0][1] - TWO3*auxVarGradI[0][0]);
      residual[2] -= volume*(yinv*2.0*totalViscosity*primVarGradI[2][1] -
                             yinv* yinv*2.0*totalViscosity*velocityI[1] -
                             TWO3*auxVarGradI[0][1]);
      residual[3] -= volume * yinv * thermalConductivityI * primVarGradI[nDim + 1][1];
      if (multicomponent && energy) {
        residual[3] -= volume * yinv * heatFluxDiffusion;
        if (implicit) jacobian[3][3] -= volume * yinv * jacHeatFluxDiffusion / cpI;
      }
    }

  } else {

    for (iVar=0; iVar < nVar; iVar++)
      residual[iVar] = 0.0;

    if (implicit) {
      for (iVar=0; iVar < nVar; iVar++) {
        for (jVar=0; jVar < nVar; jVar++)
          jacobian[iVar][jVar] = 0.0;
      }
    }

  }

  if (!energy) {
    residual[nDim+1] = 0.0;
    if (implicit) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobian[iVar][nDim+1] = 0.0;
        jacobian[nDim+1][iVar] = 0.0;
      }
    }
  }

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceBodyForce::CSourceBodyForce(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                  CSourceBaseFlow(valNDim, valNVar, config) {

  /*--- Store the pointer to the constant body force vector. ---*/

  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    bodyForceVector[iDim] = config->GetBodyForceVector()[iDim];

}

CNumerics::ResidualType<> CSourceBodyForce::ComputeResidual(const CConfig* config) {

  unsigned short iDim;
  su2double forceRef = config->GetForceRef();

  /*--- Zero the continuity contribution ---*/

  residual[0] = 0.0;

  /*--- Momentum contribution ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    residual[iDim+1] = -volume * uI[0] * bodyForceVector[iDim] / forceRef;

  /*--- Energy contribution ---*/

  residual[nDim+1] = 0.0;
  for (iDim = 0; iDim < nDim; iDim++)
    residual[nDim+1] += -volume * uI[iDim+1] * bodyForceVector[iDim] / forceRef;

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceIncBodyForce::CSourceIncBodyForce(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                     CSourceBaseFlow(valNDim, valNVar, config) {

  /*--- Store the pointer to the constant body force vector. ---*/

  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    bodyForceVector[iDim] = config->GetBodyForceVector()[iDim];

}

CNumerics::ResidualType<> CSourceIncBodyForce::ComputeResidual(const CConfig* config) {

  unsigned short iDim;
  su2double densityInc0 = 0.0;
  su2double forceRef    = config->GetForceRef();
  bool variableDensity  = (config->GetVariableDensityModel());

  /*--- Check for variable density. If we have a variable density
   problem, we should subtract out the hydrostatic pressure component. ---*/

  if (variableDensity) densityInc0 = config->GetDensityFreeStreamND();

  /*--- Zero the continuity contribution ---*/

  residual[0] = 0.0;

  /*--- Momentum contribution. Note that this form assumes we have
   subtracted the operating density * gravity, i.e., removed the
   hydrostatic pressure component (important for pressure BCs). ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    residual[iDim+1] = -volume * (densityIncI - densityInc0) * bodyForceVector[iDim] / forceRef;

  /*--- Zero the temperature contribution ---*/

  residual[nDim+1] = 0.0;

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceBoussinesq::CSourceBoussinesq(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                   CSourceBaseFlow(valNDim, valNVar, config) {

  /*--- Store the pointer to the constant body force vector. ---*/

  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    gravityVector[iDim] = 0.0;

  /*--- Gravity is downward in y-dir for 2D and downward z-dir for 3D. ---*/

  gravityVector[nDim-1] = -STANDARD_GRAVITY;

}

CNumerics::ResidualType<> CSourceBoussinesq::ComputeResidual(const CConfig* config) {

  unsigned short iDim;
  su2double forceRef = config->GetForceRef();
  su2double t0        = config->GetTemperatureFreeStreamND();
  su2double beta      = config->GetThermalExpansionCoeffND();

  /*--- Zero the continuity contribution ---*/

  residual[0] = 0.0;

  /*--- Momentum contribution. Note that this form assumes we have
   subtracted the operating density * gravity, i.e., removed the
   hydrostatic pressure component (important for pressure BCs). ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    residual[iDim+1] = volume * densityIncI * ( beta * (uI[nDim+1] - t0)) * gravityVector[iDim] / forceRef;

  /*--- Zero the energy contribution ---*/

  residual[nDim+1] = 0.0;

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceGravity::CSourceGravity(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                CSourceBaseFlow(valNDim, valNVar, config) {
                  forceRef = config->GetForceRef();
                }

CNumerics::ResidualType<> CSourceGravity::ComputeResidual(const CConfig* config) {

  unsigned short iVar;

  for (iVar = 0; iVar < nVar; iVar++)
    residual[iVar] = 0.0;

  /*--- Evaluate the source term  ---*/
  residual[nDim] = volume * uI[0] * STANDARD_GRAVITY / forceRef;

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceRotatingFrameFlow::CSourceRotatingFrameFlow(unsigned short valNDim, unsigned short valNVar,
                                                     const CConfig* config)
    : CSourceBaseFlow(valNDim, valNVar, config) {}

CNumerics::ResidualType<> CSourceRotatingFrameFlow::ComputeResidual(const CConfig* config) {

  unsigned short iDim, iVar, jVar;
  su2double omega[MAXNDIM] = {0}, momentum[MAXNDIM] = {0};

  bool implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /*--- Retrieve the angular velocity vector from config. ---*/

  for (iDim = 0; iDim < 3; iDim++){
    omega[iDim] = config->GetRotationRate(iDim)/config->GetOmegaRef();
  }

  /*--- Get the momentum vector at the current node. ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    momentum[iDim] = uI[iDim+1];

  /*--- Calculate rotating frame source term as ( omega X Rho-U ) ---*/

  if (nDim == 2) {
    residual[0] = 0.0;
    residual[1] = (omega[1]*momentum[2] - omega[2]*momentum[1])*volume;
    residual[2] = (omega[2]*momentum[0] - omega[0]*momentum[2])*volume;
    residual[3] = 0.0;
  } else {
    residual[0] = 0.0;
    residual[1] = (omega[1]*momentum[2] - omega[2]*momentum[1])*volume;
    residual[2] = (omega[2]*momentum[0] - omega[0]*momentum[2])*volume;
    residual[3] = (omega[0]*momentum[1] - omega[1]*momentum[0])*volume;
    residual[4] = 0.0;
  }

  /*--- Calculate the source term Jacobian ---*/

  if (implicit) {
    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++)
        jacobian[iVar][jVar] = 0.0;
    if (nDim == 2) {
      jacobian[1][2] = -omega[2]*volume;
      jacobian[2][1] =  omega[2]*volume;
    } else {
      jacobian[1][2] = -omega[2]*volume;
      jacobian[1][3] =  omega[1]*volume;
      jacobian[2][1] =  omega[2]*volume;
      jacobian[2][3] = -omega[0]*volume;
      jacobian[3][1] = -omega[1]*volume;
      jacobian[3][2] =  omega[0]*volume;
    }
  }

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceIncRotatingFrameFlow::CSourceIncRotatingFrameFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config) :
                              CSourceBaseFlow(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /*--- Retrieve the angular velocity vector from config. ---*/
  for (unsigned short iDim = 0; iDim < 3; iDim++)
    omega[iDim] = config->GetRotationRate(iDim)/config->GetOmegaRef();

}

CNumerics::ResidualType<> CSourceIncRotatingFrameFlow::ComputeResidual(const CConfig* config) {

  unsigned short iDim, iVar, jVar;
  su2double momentum[MAXNDIM] = {0},
            velocityI[MAXNDIM] = {0};

  /*--- Primitive variables plus momentum at the node (point i) ---*/

  densityIncI  = vI[nDim+2];

  for (iDim = 0; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[iDim+1];
    momentum[iDim] = densityIncI*velocityI[iDim];
  }

  /*--- Calculate rotating frame source term residual as ( Omega X Rho-U ) ---*/

  if (nDim == 2) {
    residual[0] = 0.0;
    residual[1] = (omega[1]*momentum[2] - omega[2]*momentum[1])*volume;
    residual[2] = (omega[2]*momentum[0] - omega[0]*momentum[2])*volume;
    residual[3] = 0.0;
  } else {
    residual[0] = 0.0;
    residual[1] = (omega[1]*momentum[2] - omega[2]*momentum[1])*volume;
    residual[2] = (omega[2]*momentum[0] - omega[0]*momentum[2])*volume;
    residual[3] = (omega[0]*momentum[1] - omega[1]*momentum[0])*volume;
    residual[4] = 0.0;
  }

  /*--- Calculate the source term Jacobian ---*/

  if (implicit) {
    for (iVar = 0; iVar < nVar; iVar++)
      for (jVar = 0; jVar < nVar; jVar++)
        jacobian[iVar][jVar] = 0.0;
    if (nDim == 2) {
      jacobian[1][2] = -densityIncI*omega[2]*volume;
      jacobian[2][1] =  densityIncI*omega[2]*volume;
    } else {
      jacobian[1][2] = -densityIncI*omega[2]*volume;
      jacobian[1][3] =  densityIncI*omega[1]*volume;
      jacobian[2][1] =  densityIncI*omega[2]*volume;
      jacobian[2][3] = -densityIncI*omega[0]*volume;
      jacobian[3][1] = -densityIncI*omega[1]*volume;
      jacobian[3][2] =  densityIncI*omega[0]*volume;
    }
  }

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceVorticityConfinement::CSourceVorticityConfinement(unsigned short valNDim, unsigned short valNVar,
                                                         const CConfig* config)
    : CSourceBaseFlow(valNDim, valNVar, config) {}

CNumerics::ResidualType<> CSourceVorticityConfinement::ComputeResidual(const CConfig* config) {
  /*--- density, \rho ---*/
  const su2double rho = vI[nDim + 2];

  /*--- velocity, u = (u, v, w) ---*/
  su2double u[3] = {vI[1], vI[2], 0.0};
  if (nDim == 3) u[2] = vI[3];
  const su2double uAbs = max(GeometryToolbox::Norm(3, u), 1e-12);

  /*--- vorticity, \omega ---*/
  const su2double omega[3] = {vorticityI[0], vorticityI[1], vorticityI[2]};

  /*--- grad of the mag of vorticity, \nabla|\omega| = AuxVar_Grad_i[0] ---*/
  const su2double omegaAbsGradAbs = max(GeometryToolbox::Norm(3, auxVarGradI[0]), 1e-12);

  /*--- unit vector, n along \nabla|\omega| ---*/
  const su2double n[3] = {
      auxVarGradI[0][0] / omegaAbsGradAbs,
      auxVarGradI[0][1] / omegaAbsGradAbs,
      auxVarGradI[0][2] / omegaAbsGradAbs,
  };

  /*--- n \cross \omega ---*/
  su2double nXomega[3] = {0.0, 0.0, 0.0};
  GeometryToolbox::CrossProduct(n, omega, nXomega);
  const su2double nXomegaU = GeometryToolbox::DotProduct(3, nXomega, u);

  /*--- vorticity confinement parameter ---*/
  const su2double vcConfig = config->GetConfinementParam();
  su2double vc = vcConfig * (1 + log10(pow((1 + (volume / avgVolume)), 1.0 / 3.0)));

  /*--- correction to vc near viscous wall ---*/
  const bool viscous = config->GetViscous();
  if (viscous) {
    su2double uInfty[3] = {config->GetVelocityFreeStreamND()[0], config->GetVelocityFreeStreamND()[1], 0.0};
    if (nDim == 3) uInfty[2] = config->GetVelocityFreeStreamND()[2];
    const su2double uInftyAbs = max(GeometryToolbox::Norm(3, uInfty), 1e-12);
    const su2double l = config->GetLengthReynolds();
    const su2double mu = vI[nDim + 5];                   // viscosity
    const su2double muT = vI[nDim + 6];                 // turbulent or eddy viscosity
    const su2double muEff = mu + muT;                   // effective or total viscosity
    const su2double re = rho * uInftyAbs * l / muEff;  // Reynolds number
    const su2double delta = 5 * l / sqrt(re);             // boundary layer thickness

    if (distI <= 4 * delta) {
      vc *= 0.0;
    }
  }

  /*--- source terms: S / rho ---*/
  const su2double vcUabsVolume = vc * uAbs * volume;
  const su2double sURho = -nXomega[0] * vcUabsVolume;
  const su2double sVRho = -nXomega[1] * vcUabsVolume;
  const su2double sWRho = -nXomega[2] * vcUabsVolume;
  const su2double sERho = -nXomegaU * vcUabsVolume;

  residual[0] = 0.0;
  residual[1] = rho * sURho;
  residual[2] = rho * sVRho;
  if (nDim == 2) {
    residual[3] = rho * sERho;
  }
  if (nDim == 3) {
    residual[3] = rho * sWRho;
    residual[4] = rho * sERho;
  }

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  if (implicit) {
    for (unsigned iVar = 0; iVar < nVar; iVar++) {
      for (unsigned jVar = 0; jVar < nVar; jVar++) {
        jacobian[iVar][jVar] = 0.0;
      }
    }

    jacobian[1][0] = sURho;
    jacobian[2][0] = sVRho;
    if (nDim == 2) {
      jacobian[3][1] = sURho;
      jacobian[3][2] = sVRho;
    }
    if (nDim == 3) {
      jacobian[3][0] = sWRho;
      jacobian[4][1] = sURho;
      jacobian[4][2] = sVRho;
      jacobian[4][3] = sWRho;
    }
  }

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceIncStreamwisePeriodic::CSourceIncStreamwisePeriodic(unsigned short valNDim,
                                                             unsigned short valNVar,
                                                             CConfig        *config) :
                               CSourceBaseFlow(valNDim, valNVar, config) {

  turbulent = (config->GetKindTurbModel() != TurbModel::NONE);
  energy    = config->GetEnergyEquation();
  streamwisePeriodicTemperature = config->GetStreamwisePeriodicTemperature();

  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    streamwiseCoordVector[iDim] = config->GetPeriodicTranslation(0)[iDim];

  /*--- Compute square of the distance between the 2 periodic surfaces via inner product with itself:
        dot_prod(t*t) = (|t|_2)^2  ---*/
  norm2Translation = GeometryToolbox::SquaredNorm(nDim, streamwiseCoordVector);

}

CNumerics::ResidualType<> CSourceIncStreamwisePeriodic::ComputeResidual(const CConfig *config) {

  /* Value of prescribed pressure drop which results in an artificial body force vector. */
  const su2double deltaP = sPvals.streamwisePeriodicPressureDrop;

  for (unsigned short iVar = 0; iVar < nVar; iVar++) residual[iVar] = 0.0;

  /*--- Compute the momentum equation source based on the prescribed (or computed if massflow) delta pressure ---*/
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    scalarFactor = deltaP / norm2Translation * streamwiseCoordVector[iDim];
    residual[iDim+1] = -volume * scalarFactor;
  }

  /*--- Compute the periodic temperature contribution to the energy equation, if energy equation is considered ---*/
  if (energy && streamwisePeriodicTemperature) {

    scalarFactor = sPvals.streamwisePeriodicIntegratedHeatFlow * densityIncI / (sPvals.streamwisePeriodicMassFlow * norm2Translation);

    /*--- Compute scalar-product dot_prod(v*t) ---*/
    dotProduct = GeometryToolbox::DotProduct(nDim, streamwiseCoordVector, &vI[1]);

    residual[nDim+1] = volume * scalarFactor * dotProduct;

    /*--- If a RANS turbulence model is used, an additional source term, based on the eddy viscosity gradient is added. ---*/
    if(turbulent) {

      /*--- Compute a scalar factor ---*/
      scalarFactor = sPvals.streamwisePeriodicIntegratedHeatFlow / (sPvals.streamwisePeriodicMassFlow * sqrt(norm2Translation) * prandtlTurb);

      /*--- Compute scalar product between periodic translation vector and eddy viscosity gradient. ---*/
      dotProduct = GeometryToolbox::DotProduct(nDim, streamwiseCoordVector, auxVarGradI[0]);

      residual[nDim+1] -= volume * scalarFactor * dotProduct;
    } // if turbulent
  } // if energy

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceIncStreamwisePeriodicOutlet::CSourceIncStreamwisePeriodicOutlet(unsigned short valNDim,
                                                                         unsigned short valNVar,
                                                                         CConfig        *config) :
                                     CSourceBaseFlow(valNDim, valNVar, config) { }

CNumerics::ResidualType<> CSourceIncStreamwisePeriodicOutlet::ComputeResidual(const CConfig *config) {

  for (unsigned short iVar = 0; iVar < nVar; iVar++) residual[iVar] = 0.0;

  /*--- m_dot_local = rho * dot_prod(n_A*v), with n_A beeing the area-normal ---*/
  const su2double localMassflow = densityIncI * GeometryToolbox::DotProduct(nDim, normal, &vI[1]);

  // Massflow weighted heat sink, which takes out
  // a) the integrated amount over the Heatflux marker
  // b) a user provided quantity, especially the case for CHT cases
  su2double factor;
  if (config->GetStreamwisePeriodicOutletHeat() == 0.0)
    factor = sPvals.streamwisePeriodicIntegratedHeatFlow;
  else
    factor = config->GetStreamwisePeriodicOutletHeat() / config->GetHeatFluxRef();

  residual[nDim+1] -= abs(localMassflow/sPvals.streamwisePeriodicMassFlow) * factor;

  /*--- Force the area avg inlet Temp to match the Inc_Temperature_Init with additional residual contribution ---*/
  const su2double deltaT = sPvals.streamwisePeriodicInletTemperature - config->GetIncTemperatureInit()/config->GetTemperatureRef();
  residual[nDim+1] += 0.5 * abs(localMassflow) * cpI * deltaT;

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceRadiation::CSourceRadiation(unsigned short valNDim, unsigned short valNVar, const CConfig *config) :
                  CSourceBaseFlow(valNDim, valNVar, config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
}

CNumerics::ResidualType<> CSourceRadiation::ComputeResidual(const CConfig *config) {

  unsigned short iDim;

  /*--- Zero the continuity contribution. ---*/

  residual[0] = 0.0;

  /*--- Zero the momentum contribution. ---*/

  for (iDim = 0; iDim < nDim; iDim++)
    residual[iDim+1] = 0.0;

  /*--- Set the energy contribution ---*/

  residual[nDim+1] = -radVarSource[0]*volume;

  /*--- Set the energy contribution to the Jacobian. ---*/

  if (implicit) {

    /*--- Jacobian is set to zero on initialization. ---*/

    jacobian[nDim + 1][nDim + 1] = -radVarSource[1] * volume / cpI;
  }

  return ResidualType<>(residual, jacobian, nullptr);
}
