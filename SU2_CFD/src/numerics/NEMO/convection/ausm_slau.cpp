/*!
 * \file ausm_slau.cpp
 * \brief Implementations of the AUSM-family of schemes in NEMO.
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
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

#include "../../../../include/numerics/NEMO/convection/ausm_slau.hpp"

#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwAUSMSLAUBaseNEMO::CUpwAUSMSLAUBaseNEMO(unsigned short valNDim, unsigned short valNVar,
                                                 unsigned short valNPrimVar, unsigned short valNPrimVarGrad,
                                                 const CConfig* config)
    : CNEMONumerics(valNDim, valNVar, valNPrimVar, valNPrimVarGrad, config) {
  if (config->GetDynamicGrid() && (SU2_MPI::GetRank() == MASTER_NODE))
    cout << "WARNING: Grid velocities are NOT yet considered in AUSM-type schemes." << endl;

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  rhosI = new su2double[nSpecies];
  rhosJ = new su2double[nSpecies];

  fcL = new su2double[nVar];
  fcR = new su2double[nVar];
  dMLP = new su2double[nVar];
  dMRM = new su2double[nVar];
  dPLP = new su2double[nVar];
  dPRM = new su2double[nVar];
  daL = new su2double[nVar];
  daR = new su2double[nVar];

  flux = new su2double[nVar];
  jacobianI = new su2double*[nVar];
  jacobianJ = new su2double*[nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double[nVar];
    jacobianJ[iVar] = new su2double[nVar];
  }
}

CUpwAUSMSLAUBaseNEMO::~CUpwAUSMSLAUBaseNEMO() {
  delete[] rhosI;
  delete[] rhosJ;

  delete[] fcL;
  delete[] fcR;
  delete[] dMLP;
  delete[] dMRM;
  delete[] dPLP;
  delete[] dPRM;
  delete[] daL;
  delete[] daR;

  delete[] flux;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete[] jacobianI[iVar];
    delete[] jacobianJ[iVar];
  }
  delete[] jacobianI;
  delete[] jacobianJ;
}

void CUpwAUSMSLAUBaseNEMO::ComputeInterfaceQuantities(const CConfig* config, su2double* pressure,
                                                         su2double& interfaceMach, su2double* interfaceSoundspeed) {
  /*--- For schemes that fit in the general form of Advection Upstream Splitting Method (AUSM) schemes you can inherit
  from this class and implement only the specifics, which should be the face pressure flux(es), interface Mach number
  and the interface soundspeed(s). For implicit solution methods this class will use the analytic AUSM Jacobians, until
  more variant Jacobians have been added.
  ---*/
}

void CUpwAUSMSLAUBaseNEMO::ComputeJacobian(su2double** valJacobianI, su2double** valJacobianJ) {
  const auto& ms = fluidmodel->GetSpeciesMolarMass();
  const auto& cvtr = fluidmodel->GetSpeciesCvTraRot();
  const su2double ru = 1000.0 * UNIVERSAL_GAS_CONSTANT;
  rhoCvtrI = vI[rhocvtrIndex];
  rhoCvtrJ = vJ[rhocvtrIndex];

  /*--- Initialize the Jacobians ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      jacobianI[iVar][jVar] = 0.0;
      jacobianJ[iVar][jVar] = 0.0;
    }
  }

  /*--- Determine proper flux and soundspeed ---*/
  if (mF >= 0.0)
    fcLR = fcL;
  else
    fcLR = fcR;

  su2double aLr = 0;
  if (mF >= 0.0)
    aLr = aF[0];
  else
    aLr = aF[1];

  /*--- Sound speed derivatives: Species density ---*/

  // Electrons only
  for (auto iSpecies = 0ul; iSpecies < nEl; iSpecies++) {
    daL[iSpecies] = 1.0 / (2.0 * soundSpeedI * densityI) * (1 + dPdUI[nSpecies + nDim]) *
                     (dPdUI[iSpecies] - pressureI / densityI);
    daR[iSpecies] = 1.0 / (2.0 * soundSpeedJ * densityJ) * (1 + dPdUJ[nSpecies + nDim]) *
                     (dPdUJ[iSpecies] - pressureJ / densityJ);
  }

  // Heavy species
  for (auto iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
    daL[iSpecies] =
        1.0 / (2.0 * soundSpeedI) *
        (1 / rhoCvtrI * (ru / ms[iSpecies] - cvtr[iSpecies] * dPdUI[nSpecies + nDim]) * pressureI / densityI +
         1.0 / densityI * (1.0 + dPdUI[nSpecies + nDim]) * (dPdUI[iSpecies] - pressureI / densityI));
    daR[iSpecies] =
        1.0 / (2.0 * soundSpeedJ) *
        (1 / rhoCvtrJ * (ru / ms[iSpecies] - cvtr[iSpecies] * dPdUJ[nSpecies + nDim]) * pressureJ / densityJ +
         1.0 / densityJ * (1.0 + dPdUJ[nSpecies + nDim]) * (dPdUJ[iSpecies] - pressureJ / densityJ));
  }

  /*--- Sound speed derivatives: Momentum ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    daL[nSpecies + iDim] = -1.0 / (2.0 * densityI * soundSpeedI) *
                            ((1.0 + dPdUI[nSpecies + nDim]) * dPdUI[nSpecies + nDim]) * velocityI[iDim];
    daR[nSpecies + iDim] = -1.0 / (2.0 * densityJ * soundSpeedJ) *
                            ((1.0 + dPdUJ[nSpecies + nDim]) * dPdUJ[nSpecies + nDim]) * velocityJ[iDim];
  }

  /*--- Sound speed derivatives: Energy ---*/
  daL[nSpecies + nDim] =
      1.0 / (2.0 * densityI * soundSpeedI) * ((1.0 + dPdUI[nSpecies + nDim]) * dPdUI[nSpecies + nDim]);
  daR[nSpecies + nDim] =
      1.0 / (2.0 * densityJ * soundSpeedJ) * ((1.0 + dPdUJ[nSpecies + nDim]) * dPdUJ[nSpecies + nDim]);

  /*--- Sound speed derivatives: Vib-el energy ---*/
  daL[nSpecies + nDim + 1] =
      1.0 / (2.0 * densityI * soundSpeedI) * ((1.0 + dPdUI[nSpecies + nDim]) * dPdUI[nSpecies + nDim + 1]);
  daR[nSpecies + nDim + 1] =
      1.0 / (2.0 * densityJ * soundSpeedJ) * ((1.0 + dPdUJ[nSpecies + nDim]) * dPdUJ[nSpecies + nDim + 1]);

  /*--- Left state Jacobian ---*/
  if (mF >= 0) {
    /*--- Jacobian contribution: dFc terms ---*/
    for (auto iVar = 0ul; iVar < nSpecies + nDim; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        jacobianI[iVar][jVar] += mF * fcL[iVar] * daL[jVar];
      }
      jacobianI[iVar][iVar] += mF * soundSpeedI;
    }
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      jacobianI[nSpecies + nDim][iSpecies] +=
          mF * (dPdUI[iSpecies] * soundSpeedI + densityI * enthalpyI * daL[iSpecies]);
    }
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      jacobianI[nSpecies + nDim][nSpecies + iDim] +=
          mF *
          (-dPdUI[nSpecies + nDim] * velocityI[iDim] * soundSpeedI + densityI * enthalpyI * daL[nSpecies + iDim]);
    }
    jacobianI[nSpecies + nDim][nSpecies + nDim] +=
        mF * ((1.0 + dPdUI[nSpecies + nDim]) * soundSpeedI + densityI * enthalpyI * daL[nSpecies + nDim]);
    jacobianI[nSpecies + nDim][nSpecies + nDim + 1] +=
        mF * (dPdUI[nSpecies + nDim + 1] * soundSpeedI + densityI * enthalpyI * daL[nSpecies + nDim + 1]);
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      jacobianI[nSpecies + nDim + 1][jVar] += mF * fcL[nSpecies + nDim + 1] * daL[jVar];
    }
    jacobianI[nSpecies + nDim + 1][nSpecies + nDim + 1] += mF * soundSpeedI;
  }

  /*--- Calculate derivatives of the split pressure flux ---*/
  if ((mF >= 0) || ((mF < 0) && (fabs(mF) <= 1.0))) {
    if (fabs(mL) <= 1.0) {
      /*--- Mach number ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        dMLP[iSpecies] =
            0.5 * (mL + 1.0) *
            (-projVelocityI / (densityI * soundSpeedI) - projVelocityI * daL[iSpecies] / (pow(soundSpeedI, 2)));
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dMLP[nSpecies + iDim] = 0.5 * (mL + 1.0) *
                                 (-projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + iDim] +
                                  unitNormal[iDim] / (densityI * soundSpeedI));
      dMLP[nSpecies + nDim] = 0.5 * (mL + 1.0) * (-projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + nDim]);
      dMLP[nSpecies + nDim + 1] =
          0.5 * (mL + 1.0) * (-projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + nDim + 1]);

      /*--- Pressure ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        dPLP[iSpecies] = 0.25 * (mL + 1.0) *
                          (dPdUI[iSpecies] * (mL + 1.0) * (2.0 - mL) +
                           pressureI *
                               (-projVelocityI / (densityI * soundSpeedI) -
                                projVelocityI * daL[iSpecies] / (pow(soundSpeedI, 2))) *
                               (3.0 - 3.0 * mL));
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dPLP[nSpecies + iDim] = 0.25 * (mL + 1.0) *
                                 (-velocityI[iDim] * dPdUI[nSpecies + nDim] * (mL + 1.0) * (2.0 - mL) +
                                  pressureI *
                                      (-projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + iDim] +
                                       unitNormal[iDim] / (densityI * soundSpeedI)) *
                                      (3.0 - 3.0 * mL));
      dPLP[nSpecies + nDim] =
          0.25 * (mL + 1.0) *
          (dPdUI[nSpecies + nDim] * (mL + 1.0) * (2.0 - mL) +
           pressureI * (-projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + nDim]) * (3.0 - 3.0 * mL));
      dPLP[nSpecies + nDim + 1] =
          0.25 * (mL + 1.0) *
          (dPdUI[nSpecies + nDim + 1] * (mL + 1.0) * (2.0 - mL) +
           pressureI * (-projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + nDim + 1]) * (3.0 - 3.0 * mL));
    } else {
      /*--- Mach number ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        dMLP[iSpecies] =
            -projVelocityI / (densityI * soundSpeedI) - projVelocityI * daL[iSpecies] / (pow(soundSpeedI, 2));
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dMLP[nSpecies + iDim] = -projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + iDim] +
                                 unitNormal[iDim] / (densityI * soundSpeedI);
      dMLP[nSpecies + nDim] = -projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + nDim];
      dMLP[nSpecies + nDim + 1] = -projVelocityI / (pow(soundSpeedI, 2)) * daL[nSpecies + nDim + 1];

      /*--- Pressure ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) dPLP[iSpecies] = dPdUI[iSpecies];
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dPLP[nSpecies + iDim] = (-velocityI[iDim] * dPdUI[nSpecies + nDim]);
      dPLP[nSpecies + nDim] = dPdUI[nSpecies + nDim];
      dPLP[nSpecies + nDim + 1] = dPdUI[nSpecies + nDim + 1];
    }

    /*--- dM contribution ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        jacobianI[iVar][jVar] += dMLP[jVar] * fcLR[iVar] * aLr;
      }
    }

    /*--- Jacobian contribution: dP terms ---*/
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        jacobianI[nSpecies + iDim][iVar] += dPLP[iVar] * unitNormal[iDim];
      }
    }
  }

  /*--- Right state Jacobian ---*/
  if (mF < 0) {
    /*--- Jacobian contribution: dFc terms ---*/
    for (auto iVar = 0ul; iVar < nSpecies + nDim; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        jacobianJ[iVar][jVar] += mF * fcR[iVar] * daR[jVar];
      }
      jacobianJ[iVar][iVar] += mF * soundSpeedJ;
    }
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      jacobianJ[nSpecies + nDim][iSpecies] +=
          mF * (dPdUJ[iSpecies] * soundSpeedJ + densityJ * enthalpyJ * daR[iSpecies]);
    }
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      jacobianJ[nSpecies + nDim][nSpecies + iDim] +=
          mF *
          (-dPdUJ[nSpecies + nDim] * velocityJ[iDim] * soundSpeedJ + densityJ * enthalpyJ * daR[nSpecies + iDim]);
    }
    jacobianJ[nSpecies + nDim][nSpecies + nDim] +=
        mF * ((1.0 + dPdUJ[nSpecies + nDim]) * soundSpeedJ + densityJ * enthalpyJ * daR[nSpecies + nDim]);
    jacobianJ[nSpecies + nDim][nSpecies + nDim + 1] +=
        mF * (dPdUJ[nSpecies + nDim + 1] * soundSpeedJ + densityJ * enthalpyJ * daR[nSpecies + nDim + 1]);
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      jacobianJ[nSpecies + nDim + 1][jVar] += mF * fcR[nSpecies + nDim + 1] * daR[jVar];
    }
    jacobianJ[nSpecies + nDim + 1][nSpecies + nDim + 1] += mF * soundSpeedJ;
  }

  /*--- Calculate derivatives of the split pressure flux ---*/
  if ((mF < 0) || ((mF >= 0) && (fabs(mF) <= 1.0))) {
    if (fabs(mR) <= 1.0) {
      /*--- Mach ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        dMRM[iSpecies] =
            -0.5 * (mR - 1.0) *
            (-projVelocityJ / (densityJ * soundSpeedJ) - projVelocityJ * daR[iSpecies] / (pow(soundSpeedJ, 2)));
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dMRM[nSpecies + iDim] = -0.5 * (mR - 1.0) *
                                 (-projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + iDim] +
                                  unitNormal[iDim] / (densityJ * soundSpeedJ));
      dMRM[nSpecies + nDim] = -0.5 * (mR - 1.0) * (-projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + nDim]);
      dMRM[nSpecies + nDim + 1] =
          -0.5 * (mR - 1.0) * (-projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + nDim + 1]);

      /*--- Pressure ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        dPRM[iSpecies] = 0.25 * (mR - 1.0) *
                          (dPdUJ[iSpecies] * (mR - 1.0) * (2.0 + mR) +
                           pressureJ *
                               (-projVelocityJ / (densityJ * soundSpeedJ) -
                                projVelocityJ * daR[iSpecies] / (pow(soundSpeedJ, 2))) *
                               (3.0 + 3.0 * mR));
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dPRM[nSpecies + iDim] = 0.25 * (mR - 1.0) *
                                 ((-velocityJ[iDim] * dPdUJ[nSpecies + nDim]) * (mR - 1.0) * (2.0 + mR) +
                                  pressureJ *
                                      (-projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + iDim] +
                                       unitNormal[iDim] / (densityJ * soundSpeedJ)) *
                                      (3.0 + 3.0 * mR));
      dPRM[nSpecies + nDim] =
          0.25 * (mR - 1.0) *
          (dPdUJ[nSpecies + nDim] * (mR - 1.0) * (2.0 + mR) +
           pressureJ * (-projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + nDim]) * (3.0 + 3.0 * mR));
      dPRM[nSpecies + nDim + 1] =
          0.25 * (mR - 1.0) *
          (dPdUJ[nSpecies + nDim + 1] * (mR - 1.0) * (2.0 + mR) +
           pressureJ * (-projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + nDim + 1]) * (3.0 + 3.0 * mR));

    } else {
      /*--- Mach ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        dMRM[iSpecies] =
            -projVelocityJ / (densityJ * soundSpeedJ) - projVelocityJ * daR[iSpecies] / (pow(soundSpeedJ, 2));
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dMRM[nSpecies + iDim] = -projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + iDim] +
                                 unitNormal[iDim] / (densityJ * soundSpeedJ);
      dMRM[nSpecies + nDim] = -projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + nDim];
      dMRM[nSpecies + nDim + 1] = -projVelocityJ / (pow(soundSpeedJ, 2)) * daR[nSpecies + nDim + 1];

      /*--- Pressure ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) dPRM[iSpecies] = dPdUJ[iSpecies];
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        dPRM[nSpecies + iDim] = -velocityJ[iDim] * dPdUJ[nSpecies + nDim];
      dPRM[nSpecies + nDim] = dPdUJ[nSpecies + nDim];
      dPRM[nSpecies + nDim + 1] = dPdUJ[nSpecies + nDim + 1];
    }

    /*--- Jacobian contribution: dM terms ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        jacobianJ[iVar][jVar] += dMRM[jVar] * fcLR[iVar] * aLr;
      }
    }

    /*--- Jacobian contribution: dP terms ---*/
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        jacobianJ[nSpecies + iDim][iVar] += dPRM[iVar] * unitNormal[iDim];
      }
    }
  }

  /*--- Integrate over dual-face area ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      jacobianI[iVar][jVar] *= area;
      jacobianJ[iVar][jVar] *= area;
    }
  }
}

CNumerics::ResidualType<> CUpwAUSMSLAUBaseNEMO::ComputeResidual(const CConfig* config) {
  /*--- Compute geometric quantities ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  for (auto iDim = 0ul; iDim < nDim; iDim++) unitNormal[iDim] = normal[iDim] / area;

  /*--- Pull stored primitive variables ---*/
  // Primitives: [rho1,...,rhoNs, T, Tve, u, v, w, P, rho, h, a, c]
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    rhosI[iSpecies] = vI[rhosIndex + iSpecies];
    rhosJ[iSpecies] = vJ[rhosIndex + iSpecies];
  }
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    velocityI[iDim] = vI[velIndex + iDim];
    velocityJ[iDim] = vJ[velIndex + iDim];
  }

  pressureI = vI[pIndex];
  enthalpyI = vI[hIndex];
  densityI = vI[rhoIndex];
  soundSpeedI = vI[aIndex];

  pressureJ = vJ[pIndex];
  enthalpyJ = vJ[hIndex];
  densityJ = vJ[rhoIndex];
  soundSpeedJ = vJ[aIndex];

  eVeI = eVeJ = 0;
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    eVeI += (vI[rhosIndex + iSpecies] * eveI[iSpecies]) / densityI;
    eVeJ += (vJ[rhosIndex + iSpecies] * eveJ[iSpecies]) / densityJ;
  }

  /*--- Projected velocities ---*/
  projVelocityI = GeometryToolbox::DotProduct(nDim, velocityI, unitNormal);
  projVelocityJ = GeometryToolbox::DotProduct(nDim, velocityJ, unitNormal);

  /*--- Compute mass and pressure fluxes of specific scheme ---*/
  ComputeInterfaceQuantities(config, pressureFlux, mF, aF);

  const su2double massFluxI = mF * aF[0];
  const su2double massFluxJ = mF * aF[1];

  const su2double dissFluxI = fabs(massFluxI);
  const su2double dissFluxJ = fabs(massFluxJ);

  /*--- Assign left & right convective flux vectors ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    fcL[iSpecies] = rhosI[iSpecies];
    fcR[iSpecies] = rhosJ[iSpecies];
  }
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    fcL[nSpecies + iDim] = densityI * velocityI[iDim];
    fcR[nSpecies + iDim] = densityJ * velocityJ[iDim];
  }
  fcL[nSpecies + nDim] = densityI * enthalpyI;
  fcR[nSpecies + nDim] = densityJ * enthalpyJ;
  fcL[nSpecies + nDim + 1] = densityI * eVeI;
  fcR[nSpecies + nDim + 1] = densityJ * eVeJ;

  /*--- Compute numerical flux ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    flux[iVar] = 0.5 * ((massFluxI + dissFluxI) * fcL[iVar] + (massFluxJ - dissFluxJ) * fcR[iVar]) * area;

  for (auto iDim = 0ul; iDim < nDim; iDim++) flux[nSpecies + iDim] += pressureFlux[iDim] * area;

  /*--- If required, compute Jacobians (approximated using AUSM) ---*/
  if (implicit) ComputeJacobian(jacobianI, jacobianJ);

  return ResidualType<>(flux, jacobianI, jacobianJ);
}

CUpwAUSMNEMO::CUpwAUSMNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                             unsigned short valNPrimVarGrad, const CConfig* config)
    : CUpwAUSMSLAUBaseNEMO(valNDim, valNVar, valNPrimVar, valNPrimVarGrad, config) {}

void CUpwAUSMNEMO::ComputeInterfaceQuantities(const CConfig* config, su2double* pressure, su2double& interfaceMach,
                                               su2double* interfaceSoundspeed) {
  /*--- Calculate L/R Mach numbers ---*/
  interfaceSoundspeed[0] = soundSpeedI;
  interfaceSoundspeed[1] = soundSpeedJ;
  mL = projVelocityI / interfaceSoundspeed[0];
  mR = projVelocityJ / interfaceSoundspeed[1];

  /*--- Calculate split numerical fluxes ---*/
  su2double mLp, mRm, pLp, pRm;

  if (fabs(mL) <= 1.0) {
    mLp = 0.25 * (mL + 1.0) * (mL + 1.0);
    pLp = 0.25 * pressureI * (mL + 1.0) * (mL + 1.0) * (2.0 - mL);
  } else {
    mLp = 0.5 * (mL + fabs(mL));
    pLp = 0.5 * pressureI * (mL + fabs(mL)) / mL;
  }

  if (fabs(mR) <= 1.0) {
    mRm = -0.25 * (mR - 1.0) * (mR - 1.0);
    pRm = 0.25 * pressureJ * (mR - 1.0) * (mR - 1.0) * (2.0 + mR);
  } else {
    mRm = 0.5 * (mR - fabs(mR));
    pRm = 0.5 * pressureJ * (mR - fabs(mR)) / mR;
  }

  // M_Lnferface = M(1/2) = (mLp + mRm)
  interfaceMach = (mLp + mRm);

  // Split pressure P(1/2)
  // Note: only a single pressure flux in AUSM
  for (auto iDim = 0ul; iDim < nDim; iDim++) pressure[iDim] = (pLp + pRm) * unitNormal[iDim];
}

CUpwAUSMPLUSUP2NEMO::CUpwAUSMPLUSUP2NEMO(unsigned short valNDim, unsigned short valNVar,
                                           unsigned short valNPrimVar, unsigned short valNPrimVarGrad,
                                           const CConfig* config)
    : CUpwAUSMSLAUBaseNEMO(valNDim, valNVar, valNPrimVar, valNPrimVarGrad, config) {
  minf = config->GetMach();
  kp = 0.25;
  sigma = 1.0;

  if (minf < EPS)
    SU2_MPI::Error("AUSM+-Up2 requires a reference Mach number (\"MACH_NUMBER\") greater than 0.", CURRENT_FUNCTION);
}

void CUpwAUSMPLUSUP2NEMO::ComputeInterfaceQuantities(const CConfig* config, su2double* pressure,
                                                      su2double& interfaceMach, su2double* interfaceSoundspeed) {
  const su2double sqVeli = GeometryToolbox::SquaredNorm(nDim, velocityI);
  const su2double sqVelj = GeometryToolbox::SquaredNorm(nDim, velocityJ);

  /*--- Compute C*  ---*/
  const su2double cstarL = sqrt(2.0 * (gammaI - 1.0) / (gammaI + 1.0) * enthalpyI);
  const su2double cstarR = sqrt(2.0 * (gammaJ - 1.0) / (gammaJ + 1.0) * enthalpyJ);

  /*--- Compute C^ ---*/
  const su2double chatL = cstarL * cstarL / max(cstarL, projVelocityI);
  const su2double chatR = cstarR * cstarR / max(cstarR, -projVelocityJ);

  /*--- Interface speed of sound ---*/
  const su2double valAF = min(chatL, chatR);
  interfaceSoundspeed[0] = interfaceSoundspeed[1] = valAF;

  const su2double valML = projVelocityI / valAF;
  const su2double valMR = projVelocityJ / valAF;

  const su2double rhoF = 0.5 * (densityI + densityJ);
  const su2double mFsq = 0.5 * (valML * valML + valMR * valMR);

  const su2double param1 = max(mFsq, minf * minf);
  const su2double mrefsq = (min(1.0, param1));
  const su2double fa = 2.0 * sqrt(mrefsq) - mrefsq;

  const su2double alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);
  const su2double beta = 1.0 / 8.0;

  /*--- Pressure diffusion term ---*/
  const su2double mp = -(kp / fa) * max((1.0 - sigma * mFsq), 0.0) * (pressureJ - pressureI) / (rhoF * valAF * valAF);

  su2double mLp, pLp, mRm, pRm;

  if (fabs(valML) <= 1.0) {
    mLp = 0.25 * (valML + 1.0) * (valML + 1.0) + beta * (valML * valML - 1.0) * (valML * valML - 1.0);
    pLp = (0.25 * (valML + 1.0) * (valML + 1.0) * (2.0 - valML) + alpha * valML * (valML * valML - 1.0) * (valML * valML - 1.0));
  } else {
    mLp = 0.5 * (valML + fabs(valML));
    pLp = 0.5 * (valML + fabs(valML)) / valML;
  }

  if (fabs(valMR) <= 1.0) {
    mRm = -0.25 * (valMR - 1.0) * (valMR - 1.0) - beta * (valMR * valMR - 1.0) * (valMR * valMR - 1.0);
    pRm = (0.25 * (valMR - 1.0) * (valMR - 1.0) * (2.0 + valMR) - alpha * valMR * (valMR * valMR - 1.0) * (valMR * valMR - 1.0));
  } else {
    mRm = 0.5 * (valMR - fabs(valMR));
    pRm = 0.5 * (valMR - fabs(valMR)) / valMR;
  }

  /*--- Interface Mach number ---*/
  interfaceMach = (mLp + mRm + mp);

  /*--- Modified pressure flux ---*/
  const su2double pFi = sqrt(0.5 * (sqVeli + sqVelj)) * (pLp + pRm - 1.0) * 0.5 * (densityJ + densityI) * valAF;

  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    pressure[iDim] =
        (0.5 * (pressureJ + pressureI) + 0.5 * (pLp - pRm) * (pressureI - pressureJ) + pFi) * unitNormal[iDim];
  }
}

CUpwAUSMPLUSMNEMO::CUpwAUSMPLUSMNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                                       unsigned short valNPrimVarGrad, const CConfig* config)
    : CUpwAUSMSLAUBaseNEMO(valNDim, valNVar, valNPrimVar, valNPrimVarGrad, config) {
  minf = config->GetMach();
  beta = 1.0 / 8.0;

  if (minf < EPS)
    SU2_MPI::Error("AUSM+M requires a reference Mach number (\"MACH_NUMBER\") greater than 0.", CURRENT_FUNCTION);
}

void CUpwAUSMPLUSMNEMO::ComputeInterfaceQuantities(const CConfig* config, su2double* pressure,
                                                    su2double& interfaceMach, su2double* interfaceSoundspeed) {
  const su2double sqVeli = GeometryToolbox::SquaredNorm(nDim, velocityI);
  const su2double sqVelj = GeometryToolbox::SquaredNorm(nDim, velocityJ);

  /*--- Calculate interface numerical gammas and speed of sound ---*/
  const su2double enthalpyNorm = 0.5 * (enthalpyI + enthalpyJ);
  const su2double gammaIj = 0.5 * (gammaI + gammaJ);
  const su2double aS = sqrt(2.0 * enthalpyNorm * (gammaIj - 1.0) / (gammaIj + 1.0));

  su2double valAF;
  if (0.5 * (projVelocityI + projVelocityJ) >= 0.0)
    valAF = aS * aS / max(fabs(projVelocityI), aS);
  else
    valAF = aS * aS / max(fabs(projVelocityJ), aS);

  /*--- Compute L/R Mach numbers ---*/
  interfaceSoundspeed[0] = interfaceSoundspeed[1] = valAF;
  mL = projVelocityI / interfaceSoundspeed[0];
  mR = projVelocityJ / interfaceSoundspeed[1];

  /*--- Interface mach number w/ pressure diffusion term (mP)---*/
  const su2double densityF = 0.5 * (densityI + densityJ);
  const su2double mfSq = 0.5 * (sqVeli + sqVelj) / (valAF * valAF);

  const su2double param1 = max(mfSq, minf * minf);
  const su2double mrefsq = (min(1.0, param1));
  const su2double fa = 2.0 * sqrt(mrefsq) - mrefsq;

  const su2double alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);
  const su2double f = 0.5 * (1 - cos(PI_NUMBER * min(1.0, max(abs(mL), abs(mR)))));

  /*--- Pressure sensor terms ---*/
  const su2double h = min(sensorI, sensorJ);
  const su2double g = 0.5 * (1 + cos(PI_NUMBER * h));
  const su2double f0 = min(1.0, max(f, minf * minf));

  /*--- Pressure diffusion term ---*/
  const su2double mP = -0.5 * (1.0 - f) * (pressureJ - pressureI) / (densityF * valAF * valAF) * (1.0 - g);

  /*--- Compute base split mach and pressure fluxes ---*/
  su2double mLp, mRm, pLp, pRm;

  if (fabs(mL) <= 1.0) {
    mLp = 0.25 * (mL + 1.0) * (mL + 1.0) + beta * (mL * mL - 1.0) * (mL * mL - 1.0);
    pLp = (0.25 * (mL + 1.0) * (mL + 1.0) * (2.0 - mL) + alpha * mL * (mL * mL - 1.0) * (mL * mL - 1.0));
  } else {
    mLp = 0.5 * (mL + fabs(mL));
    pLp = 0.5 * (mL + fabs(mL)) / mL;
  }

  if (fabs(mR) <= 1.0) {
    mRm = -0.25 * (mR - 1.0) * (mR - 1.0) - beta * (mR * mR - 1.0) * (mR * mR - 1.0);
    pRm = (0.25 * (mR - 1.0) * (mR - 1.0) * (2.0 + mR) - alpha * mR * (mR * mR - 1.0) * (mR * mR - 1.0));
  } else {
    mRm = 0.5 * (mR - fabs(mR));
    pRm = 0.5 * (mR - fabs(mR)) / mR;
  }

  interfaceMach = mLp + mRm + mP;

  /*--- Compute and add pressure sensor term to pressure flux ---*/
  const su2double pFi = f0 * (pLp + pRm - 1.0) * 0.5 * (pressureI + pressureJ);

  /*--- Velocity diffusion term---*/
  su2double pUn[MAXNDIM] = {0.0};

  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    su2double velL = (velocityI[iDim] + projVelocityI * unitNormal[iDim]);
    su2double velR = (velocityJ[iDim] - projVelocityJ * unitNormal[iDim]);

    pUn[iDim] = -g * gammaIj * 0.5 * (pressureI + pressureJ) / valAF * pLp * pRm * (velR - velL);
  }

  /*--- Pressure flux ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    pressure[iDim] =
        (0.5 * (pressureJ + pressureI) + 0.5 * (pLp - pRm) * (pressureI - pressureJ) + pFi) * unitNormal[iDim] +
        pUn[iDim];
  }
}
