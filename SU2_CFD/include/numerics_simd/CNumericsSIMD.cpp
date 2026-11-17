/*!
 * \file CNumericsSIMD.hpp
 * \brief Vectorized (SIMD) numerics classes.
 * \note This should be the only cpp for this family of classes
 * (which are all templates). All compilation takes place here.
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
#include "flow/convection/upwind.hpp"
#include "flow/convection/centered.hpp"
#include "flow/diffusion/viscous_fluxes.hpp"
#include "CNumericsSIMDKernel.hpp"

namespace {

/*!
 * \brief Upwind factory implementation for ideal gas.
 */
template <class ViscousDecorator>
CNumericsSIMD* CreateUpwindIdealNumerics(const CConfig& config, int iMesh, const CVariable* turbVars) {
  CNumericsSIMD* obj = nullptr;
  switch (config.GetKindUpwindFlow()) {
    case UPWIND::ROE:
    case UPWIND::L2ROE:
    case UPWIND::LMROE:
      obj = new CNumericsSIMDKernel<CRoeScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    case UPWIND::HLLC:
      obj = new CNumericsSIMDKernel<CHLLCScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    case UPWIND::MSW:
      obj = new CNumericsSIMDKernel<CMSWScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    default:
      break;
  }
  return obj;
}

/*!
 * \brief Upwind factory implementation for real gas.
 */
template <class ViscousDecorator>
CNumericsSIMD* CreateUpwindGeneralNumerics(const CConfig& config, int iMesh, const CVariable* turbVars) {
  return nullptr;
}

/*!
 * \brief Centered factory implementation.
 */
template <class ViscousDecorator>
CNumericsSIMD* CreateCenteredNumerics(const CConfig& config, int iMesh, const CVariable* turbVars) {
  CNumericsSIMD* obj = nullptr;
  switch ((iMesh == MESH_0) ? config.GetKindCenteredFlow() : CENTERED::LAX) {
    case CENTERED::NONE:
      break;
    case CENTERED::LAX:
      obj = new CNumericsSIMDKernel<CLaxScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    case CENTERED::JST:
      obj = new CNumericsSIMDKernel<CJSTScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    case CENTERED::JST_KE:
      obj = new CNumericsSIMDKernel<CJSTkeScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    case CENTERED::JST_MAT:
      obj = new CNumericsSIMDKernel<CJSTmatScheme<ViscousDecorator> >(config, iMesh, turbVars);
      break;
    case CENTERED::LD2:
    case CENTERED::CDS:
      /*--- CDS and LD2 implemented only in the incompressible solver. ---*/
      break;
  }
  return obj;
}

/*!
 * \brief Generic factory implementation.
 */
template <int nDim>
CNumericsSIMD* CreateNumericsNDim(const CConfig& config, int iMesh, const CVariable* turbVars) {
  CNumericsSIMD* obj = nullptr;
  const bool idealGas = (config.GetKindFluidModel() == STANDARD_AIR) || (config.GetKindFluidModel() == IDEAL_GAS);

  switch (config.GetKindConvNumSchemeFlow()) {
    case SPACE_UPWIND:
      if (config.GetViscous()) {
        if (idealGas)
          obj = CreateUpwindIdealNumerics<CCompressibleViscousFlux<nDim, Double> >(config, iMesh, turbVars);
        else
          obj = CreateUpwindGeneralNumerics<CGeneralCompressibleViscousFlux<nDim, Double> >(config, iMesh, turbVars);
      } else {
        if (idealGas)
          obj = CreateUpwindIdealNumerics<CNoViscousFlux<nDim, Double> >(config, iMesh, turbVars);
        else
          obj = CreateUpwindGeneralNumerics<CNoViscousFlux<nDim, Double> >(config, iMesh, turbVars);
      }
      break;

    case SPACE_CENTERED:
      if (config.GetViscous()) {
        if (idealGas)
          obj = CreateCenteredNumerics<CCompressibleViscousFlux<nDim, Double> >(config, iMesh, turbVars);
        else
          obj = CreateCenteredNumerics<CGeneralCompressibleViscousFlux<nDim, Double> >(config, iMesh, turbVars);
      } else {
        obj = CreateCenteredNumerics<CNoViscousFlux<nDim, Double> >(config, iMesh, turbVars);
      }
      break;
    default:
      break;
  }

  return obj;
}

/*!
 * \brief Boundary factory implementation, scalar kernels (one vertex at a time).
 */
template <class ViscousDecorator>
CFlowBoundaryNumerics* CreateBoundaryNumericsVisc(const CConfig& config, int iMesh, const CVariable* turbVars) {
  /*--- The boundaries of centered schemes use the Roe scheme. ---*/
  const auto scheme = config.GetKindConvNumSchemeFlow() == SPACE_CENTERED ? UPWIND::ROE : config.GetKindUpwindFlow();
  switch (scheme) {
    case UPWIND::ROE:
    case UPWIND::L2ROE:
    case UPWIND::LMROE:
      return new CFlowBoundaryKernel<CRoeScheme<ViscousDecorator> >(config, iMesh, turbVars);
    case UPWIND::HLLC:
      return new CFlowBoundaryKernel<CHLLCScheme<ViscousDecorator> >(config, iMesh, turbVars);
    case UPWIND::MSW:
      return new CFlowBoundaryKernel<CMSWScheme<ViscousDecorator> >(config, iMesh, turbVars);
    default:
      return nullptr;
  }
}

template <int nDim>
CFlowBoundaryNumerics* CreateBoundaryNumericsNDim(const CConfig& config, int iMesh, const CVariable* turbVars) {
  const bool idealGas = (config.GetKindFluidModel() == STANDARD_AIR) || (config.GetKindFluidModel() == IDEAL_GAS);
  const auto convScheme = config.GetKindConvNumSchemeFlow();

  /*--- The upwind schemes of real gases have no kernels, the Roe scheme of centered schemes is that of ideal gas. ---*/
  if (convScheme == SPACE_UPWIND && !idealGas) return nullptr;
  if (convScheme != SPACE_UPWIND && convScheme != SPACE_CENTERED) return nullptr;

  if (!config.GetViscous()) {
    return CreateBoundaryNumericsVisc<CNoViscousFlux<nDim, su2double> >(config, iMesh, turbVars);
  }
  if (idealGas) {
    return CreateBoundaryNumericsVisc<CCompressibleViscousFlux<nDim, su2double> >(config, iMesh, turbVars);
  }
  return CreateBoundaryNumericsVisc<CGeneralCompressibleViscousFlux<nDim, su2double> >(config, iMesh, turbVars);
}

}  // namespace

CFlowBoundaryNumerics* CFlowBoundaryNumerics::CreateNumerics(const CConfig& config, int nDim, int iMesh,
                                                             const CVariable* turbVars) {
  if (nDim == 2) return CreateBoundaryNumericsNDim<2>(config, iMesh, turbVars);
  if (nDim == 3) return CreateBoundaryNumericsNDim<3>(config, iMesh, turbVars);
  return nullptr;
}

/*!
 * \brief This function instantiates both 2D and 3D versions of the implementation in
 * CreateNumericsNDim, which in turn instantiates the class templates of the different
 * numerical methods.
 */
CNumericsSIMD* CNumericsSIMD::CreateNumerics(const CConfig& config, int nDim, int iMesh, const CVariable* turbVars) {
#ifndef CODI_REVERSE_TYPE
  if ((Double::SIZE < 4) && (SU2_MPI::GetRank() == MASTER_NODE)) {
    cout << "WARNING: SU2 was not compiled for an AVX-capable architecture. Performance could be better,\n"
            "         see https://su2code.github.io/docs_v7/Build-SU2-Linux-MacOS/#compiler-optimizations"
         << endl;
  }
#endif
  if (nDim == 2) return CreateNumericsNDim<2>(config, iMesh, turbVars);
  if (nDim == 3) return CreateNumericsNDim<3>(config, iMesh, turbVars);

  return nullptr;
}
