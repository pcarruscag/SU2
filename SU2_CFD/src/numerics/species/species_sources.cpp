/*!
 * \file species_sources.cpp
 * \brief Implementation of numerics classes for integration of
 *        species transport source-terms.
 * \author T. Kattmann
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

#include "../../../include/numerics/species/species_sources.hpp"

#include "../../../include/numerics/CNumerics.hpp"

#include "../../../include/variables/CEulerVariable.hpp"
#include "../../../include/variables/CIncEulerVariable.hpp"
#include "../../../include/variables/CNEMOEulerVariable.hpp"

CSourceBaseSpecies::CSourceBaseSpecies(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
    : CNumerics(valNDim, valNVar, config) {
  residual = new su2double[nVar]();
  jacobian = new su2double*[nVar];
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    jacobian[iVar] = new su2double[nVar]();
  }
  boundedScalar = config->GetBoundedSpecies();
}

CSourceBaseSpecies::~CSourceBaseSpecies() {
  delete[] residual;
  if (jacobian) {
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      delete[] jacobian[iVar];
    }
    delete[] jacobian;
  }
}

template <class T>
CSourceAxisymmetricSpecies<T>::CSourceAxisymmetricSpecies(unsigned short valNDim, unsigned short valNVar,
                                                         const CConfig* config)
    : CSourceBaseSpecies(valNDim, valNVar, config),
      idx(valNDim, config->GetnSpecies()),
    implicit(config->GetKindTimeIntSchemeSpecies() == EULER_IMPLICIT),
    viscous(config->GetViscous()),
    turbulence(config->GetKindTurbModel() != TurbModel::NONE),
    incompressible(config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE),
    scT(config->GetSchmidtNumberTurbulent()) {
}

template <class T>
CNumerics::ResidualType<> CSourceAxisymmetricSpecies<T>::ComputeResidual(const CConfig* config) {
  /*--- Preaccumulation ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(scalarVarI, nVar);
  AD::SetPreaccIn(volume);

  if (incompressible) {
    AD::SetPreaccIn(vI, nDim+6);
  }
  else {
    AD::SetPreaccIn(vI, nDim+7);
  }

  /*--- Initialization. ---*/
  for (auto iVar = 0u; iVar < nVar; iVar++) {
    residual[iVar] = 0.0;
    for (auto jVar = 0; jVar < nVar; jVar++) {
      jacobian[iVar][jVar] = 0.0;
    }
  }

  /*--- Contribution due to 2D axisymmetric formulation ---*/
  if (coordI[1] > EPS) {
    AD::SetPreaccIn(coordI[1]);
    AD::SetPreaccIn(diffusionCoeffI, nVar);
    AD::SetPreaccIn(scalarVarGradI, nVar, nDim);

    const su2double yinv = 1.0 / coordI[1];

    const su2double valDensityI = vI[idx.Density()];

    su2double velocityI[3];
    for (auto iDim = 0u; iDim < nDim; iDim++)
      velocityI[iDim] = vI[idx.Velocity() + iDim];

    /*--- Inviscid component of the source term. When div(v)=0, this term does not occur ---*/

    if (!boundedScalar) {
      for (auto iVar = 0u; iVar < nVar; iVar++)
        residual[iVar] -= yinv * volume * valDensityI * scalarVarI[iVar] * velocityI[1];

      if (implicit) {
        for (auto iVar = 0u; iVar < nVar; iVar++) {
          jacobian[iVar][iVar] -= yinv * volume * velocityI[1];
        }
      }
    }

    /*--- Add the viscous terms if necessary. ---*/

    if (config->GetViscous()) {
      su2double massDiffusivityTur = 0.0;
      if (turbulence)
        massDiffusivityTur = vI[idx.EddyViscosity()] / scT;

      for (auto iVar = 0u; iVar < nVar; iVar++) {
        residual[iVar] += yinv * volume * (valDensityI * diffusionCoeffI[iVar] + massDiffusivityTur) * scalarVarGradI[iVar][1];
      }
    }

  }

  AD::SetPreaccOut(residual, nVar);
  AD::EndPreacc();

  return ResidualType<>(residual, jacobian, nullptr);
}

CSourceCombustionSpecies::CSourceCombustionSpecies(unsigned short valNDim, unsigned short valNVar,
                                                     const CConfig* config)
    : CSourceBaseSpecies(valNDim, valNVar, config),
      chemicalJacobian(config->GetKindTimeIntSchemeSpecies() == EULER_IMPLICIT &&
                        config->GetChemicalSourceJacobian()) {
  chemicalSourceTermI = nullptr;
  chemicalSourceJacobianI = nullptr;
}

CNumerics::ResidualType<> CSourceCombustionSpecies::ComputeResidual(const CConfig* config) {
  /*--- Preaccumulation ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(volume);
  AD::SetPreaccIn(chemicalSourceTermI, nVar);

  /*--- Initialization. ---*/
  for (auto iVar = 0u; iVar < nVar; iVar++) {
    residual[iVar] = 0.0;
    for (auto jVar = 0u; jVar < nVar; jVar++) {
      jacobian[iVar][jVar] = 0.0;
    }
  }

  for (auto iVar = 0u; iVar < nVar; iVar++) {
    residual[iVar] += volume * chemicalSourceTermI[iVar];
  }

  if (chemicalJacobian && chemicalSourceJacobianI != nullptr) {
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      jacobian[iVar][iVar] = volume * chemicalSourceJacobianI[iVar];
    }
  }

  AD::SetPreaccOut(residual, nVar);
  AD::EndPreacc();

  return ResidualType<>(residual, jacobian, nullptr);
}

/*--- Explicit instantiations until we don't move this to the hpp. ---*/
template class CSourceAxisymmetricSpecies<CEulerVariable::CIndices<unsigned short> >;
template class CSourceAxisymmetricSpecies<CIncEulerVariable::CIndices<unsigned short> >;
template class CSourceAxisymmetricSpecies<CNEMOEulerVariable::CIndices<unsigned short> >;
