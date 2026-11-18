/*!
 * \file CNumericsSIMDInc.cpp
 * \brief Factory of the incompressible flow kernels.
 * \author P. Gomes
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

/*--- The kernels are included first, so that they cannot use the SIMD types of the interface by accident. ---*/
#include "flow/convection/incompressible.hpp"
#include "flow/diffusion/viscous_fluxes.hpp"
#include "flow/diffusion/inc_viscous_flux.hpp"
#include "CNumericsSIMDKernel.hpp"

namespace {

template <int nDim>
CNumericsSIMD* CreateIncNumericsNDim(const CConfig& config, int iMesh, const CIncFluxData& data) {
  /*--- The pressure-based solver has no kernel yet. ---*/
  if (config.GetKindIncompSystem() == IncompSystem::PRESSURE_BASED) return nullptr;

  if (config.GetKindConvNumSchemeFlow() == SPACE_UPWIND && config.GetKindUpwindFlow() == UPWIND::FDS) {
    if (config.GetViscous()) {
      return new CNumericsSIMDKernel<CIncFDSScheme<CIncompressibleViscousFlux<nDim, Double> > >(config, iMesh, data);
    }
    return new CNumericsSIMDKernel<CIncFDSScheme<CNoViscousFlux<nDim, Double> > >(config, iMesh, data);
  }
  return nullptr;
}

}  // namespace

CNumericsSIMD* CNumericsSIMD::CreateIncNumerics(const CConfig& config, int nDim, int iMesh, const CIncFluxData& data) {
  if (nDim == 2) return CreateIncNumericsNDim<2>(config, iMesh, data);
  if (nDim == 3) return CreateIncNumericsNDim<3>(config, iMesh, data);
  return nullptr;
}
