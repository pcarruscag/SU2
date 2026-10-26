/*!
 * \file heat_edge_flux.hpp
 * \brief Heat transport as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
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

#include "scalar/scalar_edge_flux.hpp"

/*!
 * \class CScalarFlux_Heat
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of temperature, non-conservative, with a diagonal
 *        (single-equation) diffusion coefficient.
 * \note The temperature has no notion of density weighting, so Conservative is false and the
 *       inherited CUpwScalarFlux::finalizeFlux, flux(0) = a0*phi_i(0) + a1*phi_j(0), is exactly
 *       the model's whole convective term; no override is needed.
 * \note The solver runs in two modes, weakly-coupled energy equation on a fluid zone or standalone
 *       conduction on a solid one (CHeatSolver::flow); the diffusion coefficient is the flow's
 *       thermal conductivity over specific heat, plus a turbulent contribution, in the former, and
 *       the configured constant thermal diffusivity in the latter. EdgeSide::flowNodes is null in
 *       the solid case, so this is the only place that may read it, and only when flow is set.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar = 1>
class CScalarFluxHeat final
    : public CUpwScalarBase<Double, CScalarFluxHeat<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim, nVar> {
 public:
  static constexpr bool CONSERVATIVE = false;
  static constexpr bool DIAGONAL_DIFFUSION = true;

  using Base = CUpwScalarBase<Double, CScalarFluxHeat, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;

  explicit CScalarFluxHeat(const CConfig& config)
      : Base(config),
        flow(config.GetFluidProblem()),
        prandtlTurb(config.GetPrandtlTurb()),
        constDiffusivity(config.GetThermalDiffusivity()) {}

  /*!
   * \brief Thermal diffusivity, an i/j average, identical for both edge sides (TSL Jacobian).
   */
  template <class VariableType>
  FORCEINLINE CPair<Vector<Double, nVar>> Coefficients(const FlowIndices& idx, Int iPoint,
                                                       const EdgeSide<VariableType>& sideI, Int jPoint,
                                                       const EdgeSide<VariableType>& sideJ,
                                                       const CPair<Double>&) const {
    Vector<Double, nVar> d;
    if (flow) {
      const Double kI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.ThermalConductivity());
      const Double cpI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.CpTotal());
      const Double muTI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.EddyViscosity());
      const Double kJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.ThermalConductivity());
      const Double cpJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.CpTotal());
      const Double muTJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.EddyViscosity());
      d(0) = 0.5 * (kI / cpI + muTI / prandtlTurb + kJ / cpJ + muTJ / prandtlTurb);
    } else {
      d(0) = constDiffusivity;
    }
    return {d, d};
  }

 private:
  const bool flow;
  const su2double prandtlTurb;
  const su2double constDiffusivity;
};
