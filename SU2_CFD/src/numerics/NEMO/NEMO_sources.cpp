/*!
 * \file NEMO_sources.cpp
 * \brief Implementation of numerics classes for integration
 *        of source terms in fluid flow NEMO problems.
 * \author C. Garbacz, W. Maier, S. Copeland.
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

#include "../../../include/numerics/NEMO/NEMO_sources.hpp"

CSourceNEMO::CSourceNEMO(unsigned short valNDim,
                           unsigned short valNVar,
                           unsigned short valNPrimVar,
                           unsigned short valNPrimVarGrad,
                           CConfig *config) : CNEMONumerics(valNDim, valNVar, valNPrimVar, valNPrimVarGrad,
                                                          config) {

  /*--- Allocate arrays ---*/
  y = new su2double[nSpecies];

  dYdr = new su2double*[nSpecies];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    dYdr[iSpecies] = new su2double[nSpecies];
  }

  residual = new su2double[nVar]();
  jacobian = new su2double* [nVar];
  for(auto iVar = 0ul; iVar < nVar; ++iVar)
    jacobian[iVar] = new su2double [nVar]();
}

CSourceNEMO::~CSourceNEMO() {

  /*--- Deallocate arrays ---*/

  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    delete [] dYdr[iSpecies];
  delete [] dYdr;
  delete [] y;

  delete [] residual;
  if (jacobian) {
    for(auto iVar = 0ul; iVar < nVar; ++iVar)
      delete [] jacobian[iVar];
    delete [] jacobian;
  }
}

CNumerics::ResidualType<> CSourceNEMO::ComputeChemistry(const CConfig *config) {

  /*--- Nonequilibrium chemistry ---*/
  vector<su2double> rhos;
  rhos.resize(nSpecies,0.0);

  /*--- Initialize residual and Jacobian arrays ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    residual[iVar] = 0.0;

  if (implicit)
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      for (auto jVar = 0ul; jVar < nVar; jVar++)
        jacobian[iVar][jVar] = 0.0;

  /*--- Rename for convenience ---*/
  su2double t = vI[tIndex];
  su2double tve = vI[tveIndex];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    rhos[iSpecies]=vI[rhosIndex+iSpecies];

  /*--- Set mixture state ---*/
  fluidmodel->SetTDStateRhosTTv(rhos, t, tve);

  /*---Compute Prodcution/destruction terms ---*/
  const auto& ws = fluidmodel->ComputeNetProductionRates(implicit, vI, eveI, cvveI,
                                                         dTdUI, dTvedUI, jacobian);

  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++){
    residual[iSpecies] = ws[iSpecies] * volume;}

  if (implicit) {
    for (auto iVar = 0ul; iVar<nVar; iVar++) {
      for (auto jVar = 0ul; jVar<nVar; jVar++) {
        jacobian[iVar][jVar] *= volume;
      }
    }
  }

  return ResidualType<>(residual, jacobian, nullptr);

}

CNumerics::ResidualType<> CSourceNEMO::ComputeVibRelaxation(const CConfig *config) {

  /*--- Trans.-rot. & vibrational energy exchange via inelastic collisions ---*/
  // Note: Electronic energy not implemented
  // Note: Landau-Teller formulation
  // Note: Millikan & White relaxation time (requires P in Atm.)
  // Note: Park limiting cross section
  const su2double resMin = -1E6;
  const su2double resMax = 1E6;

  vector<su2double> rhos;
  rhos.resize(nSpecies,0.0);

  /*--- Initialize residual and Jacobian arrays ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    residual[iVar] = 0.0;
  }
  if (implicit) {
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      for (auto jVar = 0ul; jVar < nVar; jVar++)
        jacobian[iVar][jVar] = 0.0;
  }

  /*--- Rename for convenience ---*/
  const su2double t = vI[tIndex];
  const su2double tve = vI[tveIndex];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    rhos[iSpecies]=vI[rhosIndex+iSpecies];

  /*--- Set fluid state ---*/
  fluidmodel->SetTDStateRhosTTv(rhos, t, tve);

  /*--- Compute residual and jacobians ---*/
  const su2double vTterm = fluidmodel -> ComputeEveSourceTerm();
  if (implicit) {
    fluidmodel->GetEveSourceTermJacobian(vI, eveI, cvveI, dTdUI,
                                         dTvedUI, jacobian);
  }

  residual[nSpecies+nDim+1] = vTterm * volume;

  if (implicit) {
    for (auto iVar = 0ul; iVar<nVar; iVar++) {
      for (auto jVar = 0ul; jVar<nVar; jVar++) {
        jacobian[iVar][jVar] *= volume;
      }
    }
  }

  /*--- Relax/limit vt transfer ---*/
  if (config->GetVTTransferResidualLimiting()) {
    if (residual[nSpecies+nDim+1]>resMax) residual[nSpecies+nDim+1]=resMax;
    if (residual[nSpecies+nDim+1]<resMin) residual[nSpecies+nDim+1]=resMin;
  }

  return ResidualType<>(residual, jacobian, nullptr);
}

CNumerics::ResidualType<> CSourceNEMO::ComputeAxisymmetric(const CConfig *config) {

  /*--- Rename for convenience ---*/
  const auto ds = diffusionCoeffI;
  const auto gv = primVarGradI;
  const su2double ktr = thermalConductivityI;
  const su2double kve = thermalConductivityVeI;
  const su2double rho = vI[rhoIndex];
  const su2double ruSI = UNIVERSAL_GAS_CONSTANT;
  const su2double ru = 1000.0*ruSI;
  const su2double rhou = uI[nSpecies];
  const su2double rhov = uI[nSpecies+1];
  const su2double h = vI[hIndex];
  const su2double rhoEve = uI[nVar-1];
  const auto& ms = fluidmodel->GetSpeciesMolarMass();
  const auto& hs = fluidmodel->ComputeSpeciesEnthalpy(vI[tIndex], vI[tveIndex], eveI );

  const bool viscous = config->GetViscous();
  const bool rans = (config->GetKindTurbModel() != TurbModel::NONE);

  /*--- Initialize residual and Jacobian arrays ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) residual[iVar] = 0.0;

  /*--- Calculate inverse of y coordinate ---*/
  su2double yinv = 0.0;
  if (coordI[1]!= 0.0) yinv = 1.0/coordI[1];
  else yinv = 0.0;

  /*--- Rename mass flux for convenience ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    y[iSpecies] = vI[rhosIndex+iSpecies] / rho;

  /*--- Compute residual for inviscid axisym flow---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    residual[iSpecies] = yinv*rhov*y[iSpecies]*volume;
  residual[nSpecies]   = yinv*rhov*rhou/rho*volume;
  residual[nSpecies+1] = yinv*rhov*rhov/rho*volume;
  residual[nSpecies+2] = yinv*rhov*h*volume;
  residual[nSpecies+3] = yinv*rhov*rhoEve/rho*volume;

  /*---Compute Jacobian for inviscid axisym flow ---*/
  if (implicit) {

    /*--- Initialize matrices ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      for (auto jVar = 0ul; jVar < nVar; jVar++)
        jacobian[iVar][jVar] = 0.0;

    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
        dYdr[iSpecies][jSpecies] = 0.0;

    /*--- Calculate additional quantities ---*/
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
        dYdr[iSpecies][jSpecies] += -1/rho*y[iSpecies];
      }
      dYdr[iSpecies][iSpecies] += 1/rho;
    }

    /*--- Populate Jacobian ---*/

    // Species density
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
      for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
        jacobian[iSpecies][jSpecies] = dYdr[iSpecies][jSpecies]*rhov;
      }
      jacobian[iSpecies][nSpecies+1] = y[iSpecies];
    }

    // X-momentum
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      jacobian[nSpecies][iSpecies] = -rhou*rhov/(rho*rho);
    jacobian[nSpecies][nSpecies]   = rhov/rho;
    jacobian[nSpecies][nSpecies+1] = rhou/rho;

    // Y-momentum
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
     jacobian[nSpecies+1][iSpecies] = -rhov*rhov/(rho*rho);
    jacobian[nSpecies+1][nSpecies+1] = 2*rhov/rho;

    // Energy
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      jacobian[nSpecies+nDim][iSpecies]      = -h*rhov/rho + dPdUI[iSpecies]*rhov/rho;
    jacobian[nSpecies+nDim][nSpecies]        = dPdUI[nSpecies]*rhov/rho;
    jacobian[nSpecies+nDim][nSpecies+1]      = h + dPdUI[nSpecies+1]*rhov/rho;
    jacobian[nSpecies+nDim][nSpecies+nDim]   = (1+dPdUI[nSpecies+nDim])*rhov/rho;
    jacobian[nSpecies+nDim][nSpecies+nDim+1] = dPdUI[nSpecies+nDim+1]*rhov/rho;

    // Vib-el energy
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      jacobian[nSpecies+nDim+1][iSpecies] = -rhoEve*rhov/(rho*rho);
    jacobian[nSpecies+nDim+1][nSpecies+1] = rhoEve/rho;
    jacobian[nSpecies+nDim+1][nSpecies+nDim+1] = rhov/rho;

    for (auto iVar = 0ul; iVar < nVar; iVar++)
      for (auto jVar = 0ul; jVar < nVar; jVar++)
        jacobian[iVar][jVar] *= yinv*volume;
  }

  /*--- Compute residual for viscous portion of axisym flow ---*/
  if (viscous) {
    if (!rans){ turbKeI = 0.0; }

    su2double auxVector = 0.0;
    for (auto iSpecies = 0ul; iSpecies < nHeavy; iSpecies++)
      auxVector += rho*ds[iSpecies]*gv[rhosIndex+iSpecies][1];

    su2double mass = 0.0;
    for (auto iSpecies=0ul; iSpecies<nSpecies; iSpecies++)
      mass += vI[iSpecies]/rho*ms[iSpecies];

    const su2double heatCapacityCpI   = vI[rhocvtrIndex]/rho + ru/mass;
    const su2double totalViscosityI    = laminarViscosityI + eddyViscosityI;
    const su2double totalConductivityI = ktr + kve + heatCapacityCpI*eddyViscosityI/prandtlTurb;
    const su2double u                    = vI[velIndex];
    const su2double v                    = vI[velIndex+1];
    const su2double qyT                 = -totalConductivityI*gv[tIndex][1];
    const su2double qyVe                = -kve*gv[tveIndex][1];

    /*--- Enthalpy and vib-el energy transport due to y-direction diffusion---*/
    su2double sumJhsY, sumJeveY;
    sumJhsY = sumJeveY = 0.0;
    for (auto iSpecies = 0ul; iSpecies < nHeavy; iSpecies++) {
      sumJhsY  += -(rho*ds[iSpecies]*gv[rhosIndex+iSpecies][1] - vI[rhosIndex+iSpecies]*auxVector) * hs[iSpecies];
      sumJeveY += -(rho*ds[iSpecies]*gv[rhosIndex+iSpecies][1] - vI[rhosIndex+iSpecies]*auxVector) * eveI[iSpecies];
    }

    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      residual[iSpecies] -= 0.0;
    residual[nSpecies] -= volume*(yinv*totalViscosityI*(gv[nSpecies+2][1]+gv[nSpecies+3][0])
                                                         -TWO3*auxVarGradI[0][0]);
    residual[nSpecies+1] -= volume*(yinv*totalViscosityI*2*(gv[nSpecies+3][1]-v*yinv)
                                                             -TWO3*auxVarGradI[0][1]);
    residual[nSpecies+2] -= volume*(yinv*(-sumJhsY + totalViscosityI*(u*(gv[nSpecies+3][0]+gv[nSpecies+2][1])
                                                                        +v*TWO3*(2*gv[nSpecies+3][1]-gv[nSpecies+2][0]
                                                                        -v*yinv+rho*turbKeI))-qyT)
                                                                        -TWO3*(auxVarGradI[1][1]+auxVarGradI[2][0]));
    residual[nSpecies+3] -= volume*(yinv*(-sumJeveY -qyVe));
  }

  return ResidualType<>(residual, jacobian, nullptr);
}
