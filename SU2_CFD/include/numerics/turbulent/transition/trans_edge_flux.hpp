/*!
 * \file trans_edge_flux.hpp
 * \brief Langtry-Menter transition model as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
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

#pragma once

#include "../../scalar/scalar_edge_flux.hpp"

/*!
 * \class CScalarFlux_TransLM
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of the Langtry-Menter transition model, conservative with a
 *        diagonal, i/j-symmetric diffusion matrix. The coefficients depend only on the flow's
 *        mu/mu_t, not on the transported gamma/Re_theta, so no coefficientJacobians override
 *        is needed.
 * \note LM writes no finalizeFlux of its own: the inherited CUpwScalarFlux one is exactly
 *       flux(iVar) = a0*rho_i*phi_i(iVar) + a1*rho_j*phi_j(iVar), Conservative weighting by
 *       density, which is the model's whole convective term.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar = 2>
class CScalarFluxTransLM
    : public CUpwScalarBase<Double, CScalarFluxTransLM<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim, nVar> {
 public:
  static constexpr bool CONSERVATIVE = true;
  static constexpr bool DIAGONAL_DIFFUSION = true;

  using Base = CUpwScalarBase<Double, CScalarFluxTransLM, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;
  using Base::Base;

  /*!
   * \brief Diffusion coefficients, an i/j average of (mu+mu_t) for intermittency and of
   *        2*(mu+mu_t) for the momentum-thickness Reynolds number; identical for both edge sides.
   */
  template <class VariableType>
  FORCEINLINE CPair<Vector<Double, nVar>> Coefficients(const FlowIndices& idx, Int iPoint,
                                                       const EdgeSide<VariableType>& sideI, Int jPoint,
                                                       const EdgeSide<VariableType>& sideJ,
                                                       const CPair<Double>&) const {
    const Double muI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.LaminarViscosity());
    const Double muJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.LaminarViscosity());
    const Double muTI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.EddyViscosity());
    const Double muTJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.EddyViscosity());

    const Double diffIGamma = muI + muTI;
    const Double diffJGamma = muJ + muTJ;
    const Double diffIReThetaT = 2.0 * (muI + muTI);
    const Double diffJReThetaT = 2.0 * (muJ + muTJ);

    Vector<Double, nVar> d;
    d(0) = 0.5 * (diffIGamma + diffJGamma);
    d(1) = 0.5 * (diffIReThetaT + diffJReThetaT);
    return {d, d};
  }
};
