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

/*!
 * \brief The kernel of a scheme, with the viscous decorator if the problem is viscous.
 */
template <template <class> class Scheme, int nDim>
CNumericsSIMD* CreateIncKernel(const CConfig& config, int iMesh, const CIncFluxData& data) {
  if (config.GetViscous()) {
    return new CNumericsSIMDKernel<Scheme<CIncompressibleViscousFlux<nDim, Double> > >(config, iMesh, data);
  }
  return new CNumericsSIMDKernel<Scheme<CNoViscousFlux<nDim, Double> > >(config, iMesh, data);
}

template <int nDim>
CNumericsSIMD* CreateIncNumericsNDim(const CConfig& config, int iMesh, const CIncFluxData& data) {
  if (config.GetKindIncompSystem() == IncompSystem::PRESSURE_BASED) {
    if (config.GetKindConvNumSchemeFlow() == SPACE_UPWIND && config.GetKindUpwindFlow() == UPWIND::UDS) {
      return CreateIncKernel<CIncPBUpwindScheme, nDim>(config, iMesh, data);
    }
    if (config.GetKindConvNumSchemeFlow() == SPACE_CENTERED && config.GetKindCenteredFlow() == CENTERED::CDS) {
      return CreateIncKernel<CIncPBCentralScheme, nDim>(config, iMesh, data);
    }
    return nullptr;
  }

  if (config.GetKindConvNumSchemeFlow() == SPACE_UPWIND && config.GetKindUpwindFlow() == UPWIND::FDS) {
    return CreateIncKernel<CIncFDSScheme, nDim>(config, iMesh, data);
  }
  if (config.GetKindConvNumSchemeFlow() == SPACE_CENTERED) {
    /*--- The Lax-Friedrichs scheme on the coarse meshes. ---*/
    switch (iMesh == MESH_0 ? config.GetKindCenteredFlow() : CENTERED::LAX) {
      case CENTERED::LAX:
        return CreateIncKernel<CIncLaxScheme, nDim>(config, iMesh, data);
      case CENTERED::JST:
      case CENTERED::LD2:
        return CreateIncKernel<CIncJSTScheme, nDim>(config, iMesh, data);
      default:
        break;
    }
  }
  return nullptr;
}

/*!
 * \brief The boundary kernel of a scheme, with the viscous decorator if the problem is viscous.
 */
template <template <class> class Scheme, int nDim>
CIncFlowBoundaryNumerics* CreateIncBoundaryKernel(const CConfig& config, int iMesh, const CIncFluxData& data) {
  if (config.GetViscous()) {
    return new CFlowBoundaryKernel<Scheme<CIncompressibleViscousFlux<nDim, su2double> > >(config, iMesh, data);
  }
  return new CFlowBoundaryKernel<Scheme<CNoViscousFlux<nDim, su2double> > >(config, iMesh, data);
}

template <int nDim>
CIncFlowBoundaryNumerics* CreateIncBoundaryNumericsNDim(const CConfig& config, int iMesh, const CIncFluxData& data) {
  /*--- Scalar kernels, the vertices of a marker are computed one by one. The pressure-based method uses the upwind
   * scheme with the mass flux given by the boundary conditions. ---*/
  if (config.GetKindIncompSystem() == IncompSystem::PRESSURE_BASED) {
    return CreateIncBoundaryKernel<CIncPBUpwindScheme, nDim>(config, iMesh, data);
  }
  return CreateIncBoundaryKernel<CIncFDSScheme, nDim>(config, iMesh, data);
}

}  // namespace

CNumericsSIMD* CNumericsSIMD::CreateIncNumerics(const CConfig& config, int nDim, int iMesh, const CIncFluxData& data) {
  if (nDim == 2) return CreateIncNumericsNDim<2>(config, iMesh, data);
  if (nDim == 3) return CreateIncNumericsNDim<3>(config, iMesh, data);
  return nullptr;
}

CIncFlowBoundaryNumerics* CIncFlowBoundaryNumerics::CreateNumerics(const CConfig& config, int nDim, int iMesh,
                                                                   const CIncFluxData& data) {
  if (nDim == 2) return CreateIncBoundaryNumericsNDim<2>(config, iMesh, data);
  if (nDim == 3) return CreateIncBoundaryNumericsNDim<3>(config, iMesh, data);
  return nullptr;
}
