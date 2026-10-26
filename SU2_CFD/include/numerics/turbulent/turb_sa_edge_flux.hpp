/*!
 * \file turb_sa_edge_flux.hpp
 * \brief Spalart-Allmaras model as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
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

#include "../scalar/scalar_edge_flux.hpp"

/*!
 * \class CScalarFlux_SA
 * \ingroup ConvDiscr
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of the Spalart-Allmaras model, non-conservative and with a
 *        diagonal (but asymmetric) diffusion coefficient.
 * \note SA writes its own convective term rather than using the inherited CUpwScalarFlux one,
 *       because with stochastic backscatter active (nVar 4) the three Langevin equations are
 *       advected with a centered flux, unlike the plain upwind SA equation itself.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar>
class CScalarFluxSA
    : public CUpwScalarBase<Double, CScalarFluxSA<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim, nVar> {
 public:
  static constexpr bool CONSERVATIVE = false;
  static constexpr bool DIAGONAL_DIFFUSION = true;
  static constexpr bool DIFFUSION_READS_DENSITY = true; /*!< \brief The kinematic viscosities below. */

  using Base = CUpwScalarBase<Double, CScalarFluxSA, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;

  explicit CScalarFluxSA(const CConfig& config)
      : Base(config),
        negativeSA(config.GetSAParsedOptions().version == SaOptions::NEG),
        accurateJacobians(config.GetUseAccurateTurbJacobians()) {}

 private:
  static constexpr passivedouble SIGMA = 2.0 / 3.0; /*!< \brief Constant of the diffusion term. */
  static constexpr passivedouble CB2 = 0.622;       /*!< \brief Constant of the diffusion term. */
  static constexpr passivedouble CN1 = 16.0;        /*!< \brief Constant of the SA-neg diffusion correction. */

  /*!< \brief Whether nu_tilde may go negative (SA_OPTIONS= NEGATIVE), which needs the fn-corrected
   *          diffusion coefficient below to keep the diffusion term from turning anti-diffusive. */
  const bool negativeSA;
  const bool accurateJacobians;

 public:
  /*!
   * \brief SA convection, plus the centered advection of the backscatter equations when nVar > 1.
   */
  template <class VariableType, size_t Size>
  FORCEINLINE void FinalizeFlux(const FlowIndices&, const ScalarFluxOptions& opt, Int, const EdgeSide<VariableType>&,
                                Int, const EdgeSide<VariableType>&, const Double& a0, const Double& a1,
                                const CPair<Double>&, const CPair<CScalarValues<Double, Size>>& phi,
                                EdgeResidual<Double, nVar>& res) const {
    const Double flux = a0 * phi.i.all(0) + a1 * phi.j.all(0);

    res.fluxI(0) += flux;
    if (!opt.oneSided) res.fluxJ(0) -= flux;

    if (opt.implicit) {
      res.jacIi(0, 0) += a0;
      if (!opt.oneSided) {
        res.jacIj(0, 0) += a1;
        res.jacJi(0, 0) -= a0;
        res.jacJj(0, 0) -= a1;
      }
    }

    /*--- Stochastic backscatter: three Langevin equations, advected with the mean of the two
     * upwinding weights and with no diffusion. ---*/
    const Double avg = 0.5 * (a0 + a1);
    for (size_t iVar = 1; iVar < res.nVar; ++iVar) {
      const Double fluxBs = avg * (phi.i.all(iVar) + phi.j.all(iVar));

      res.fluxI(iVar) += fluxBs;
      if (!opt.oneSided) res.fluxJ(iVar) -= fluxBs;

      if (opt.implicit) {
        res.jacIi(iVar, iVar) += avg;
        if (!opt.oneSided) {
          res.jacIj(iVar, iVar) += avg;
          res.jacJi(iVar, iVar) -= avg;
          res.jacJj(iVar, iVar) -= avg;
        }
      }
    }
  }

  /*!
   * \brief fn, the positivity-preserving correction to the SA-neg diffusion coefficient
   *        (Allmaras, Johnson & Spalart), 1 when nu_tilde is not negative enough to need it.
   */
  FORCEINLINE Double Fn(const Double& zeta) const {
    if (!negativeSA || zeta >= 0.0) return 1.0;
    const Double zeta3 = zeta * zeta * zeta;
    return (CN1 + zeta3) / (CN1 - zeta3);
  }

  /*!
   * \brief Diffusion coefficients of both orientations of the edge.
   * \note The coefficient is not symmetric: it uses the transported variable of the row it is
   *       going to be used for (the quadratic, non-conservative part of the diffusion term).
   *       Coefficients past index 0 are left at zero, the backscatter equations have no diffusion.
   */
  template <class VariableType>
  FORCEINLINE CPair<Vector<Double, nVar>> Coefficients(const FlowIndices& idx, Int iPoint,
                                                       const EdgeSide<VariableType>& sideI, Int jPoint,
                                                       const EdgeSide<VariableType>& sideJ,
                                                       const CPair<Double>& rho) const {
    const Double nuI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.LaminarViscosity()) / rho.i;
    const Double nuJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.LaminarViscosity()) / rho.j;

    const Double nuTildeI = GatherVariables(iPoint, sideI.scalarNodes.GetSolution(), 0);
    const Double nuTildeJ = GatherVariables(jPoint, sideJ.scalarNodes.GetSolution(), 0);

    const Double nuIj = 0.5 * (nuI + nuJ);
    const Double nuTildeIj = 0.5 * (nuTildeI + nuTildeJ);

    /*--- fn is only ever != 1 under SA_OPTIONS= NEGATIVE, and then only where the row's own
     * nu_tilde pulls the coefficient negative; without it (nu + nu_tilde going anti-diffusive)
     * the equation diverges, see Allmaras, Johnson & Spalart's negative SA modification. ---*/
    const Double fnI = Fn(((1.0 + CB2) * nuTildeIj - CB2 * nuTildeI) / nuIj);
    const Double fnJ = Fn(((1.0 + CB2) * nuTildeIj - CB2 * nuTildeJ) / nuIj);

    Vector<Double, nVar> dI, dJ;
    dI(0) = (nuIj + (1.0 + CB2) * nuTildeIj * fnI - CB2 * nuTildeI * fnI) / SIGMA;
    dJ(0) = (nuIj + (1.0 + CB2) * nuTildeIj * fnJ - CB2 * nuTildeJ * fnJ) / SIGMA;
    for (size_t iVar = 1; iVar < nVar; ++iVar) {
      dI(iVar) = 0.0;
      dJ(iVar) = 0.0;
    }
    return {dI, dJ};
  }

  /*!
   * \brief Extra Jacobian terms from the dependence of the diffusion coefficient on nu_tilde.
   * \note Skipped for SA-neg, whose fn-corrected coefficient was found (upstream, pre-migration)
   *       to diverge with exact Jacobians; frozen (TSL-only) Jacobians are used there instead.
   *       Skipped for standard SA too unless USE_ACCURATE_TURB_JACOBIANS is set, matching the
   *       pre-migration default of using frozen Jacobians there as well.
   */
  template <class Coefficients, size_t Size>
  FORCEINLINE void CoefficientJacobians(const ScalarFluxOptions& opt, const Coefficients&,
                                        const Vector<Double, Size>& projGrad, EdgeResidual<Double, nVar>& res) const {
    if (negativeSA || !accurateJacobians) return;

    /*--- d(diffusion coefficient of i)/d(nu_tilde_i), and its counterpart w.r.t. nu_tilde_j;
     * the coefficient of j is the same expression with i and j swapped, so the same two
     * derivatives apply to both orientations. Both are per-edge constants, so the coefficients
     * themselves are not read here. ---*/
    const Double dDCDNuTildeI = ((1.0 + CB2) * 0.5 - CB2) / SIGMA;
    const Double dDCDNuTildeJ = (1.0 + CB2) * 0.5 / SIGMA;

    res.jacIi(0, 0) -= dDCDNuTildeI * projGrad(0);
    if (opt.oneSided) return;

    res.jacIj(0, 0) -= dDCDNuTildeJ * projGrad(0);
    res.jacJi(0, 0) += dDCDNuTildeJ * projGrad(0);
    res.jacJj(0, 0) += dDCDNuTildeI * projGrad(0);
  }
};
