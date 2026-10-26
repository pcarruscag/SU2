/*!
 * \file turb_sst_edge_flux.hpp
 * \brief Menter SST model as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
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
 * \class CScalarFlux_SST
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of the Menter SST model, conservative with a coupled (but
 *        neither symmetric nor diagonal) 2x2 diffusion matrix.
 * \note SST writes no finalizeFlux of its own: the inherited CUpwScalarFlux one is exactly
 *       flux(iVar) = a0*rho_i*phi_i(iVar) + a1*rho_j*phi_j(iVar), Conservative weighting by
 *       density, which is the model's whole convective term.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar = 2>
class CScalarFluxSST
    : public CUpwScalarBase<Double, CScalarFluxSST<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim, nVar> {
 public:
  static constexpr bool CONSERVATIVE = true;
  static constexpr bool DIAGONAL_DIFFUSION = false;

  using Base = CUpwScalarBase<Double, CScalarFluxSST, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;
  using Base::Base;

 private:
  /*--- Fixed regardless of SST_OPTIONS::version: only the production-limiter and source-term
   * constants (alfa/gamma) differ by version, not these. ---*/
  static constexpr passivedouble SIGMA_K1 = 0.85;
  static constexpr passivedouble SIGMA_K2 = 1.0;
  static constexpr passivedouble SIGMA_OM1 = 0.5;
  static constexpr passivedouble SIGMA_OM2 = 0.856;

 public:
  /*!
   * \brief Diffusion coefficients of both orientations of the edge, and the terms of the cross
   *        diffusion that the Jacobian correction below needs, so that neither the gathers nor
   *        the blending are repeated for it.
   * \note The cross term reads the transported omega of whichever point its row is being written
   *       for, so it is not symmetric: i, read by i's row, uses omega at i; j, read by j's row,
   *       uses omega at j. Every other entry is an i/j average, so it is the same in both.
   */
  struct CCoefficients {
    Matrix<Double, nVar, nVar> i, j;
    Double lambdaIj, omegaI, omegaJ;
  };

  template <class VariableType>
  FORCEINLINE CCoefficients Coefficients(const FlowIndices& idx, Int iPoint, const EdgeSide<VariableType>& sideI,
                                         Int jPoint, const EdgeSide<VariableType>& sideJ,
                                         const CPair<Double>& rho) const {
    const Double muI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.LaminarViscosity());
    const Double muJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.LaminarViscosity());
    const Double muTI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.EddyViscosity());
    const Double muTJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.EddyViscosity());

    const Double f1I = GatherVariables(iPoint, sideI.scalarNodes.GetF1blending());
    const Double f1J = GatherVariables(jPoint, sideJ.scalarNodes.GetF1blending());

    CCoefficients d;
    d.omegaI = GatherVariables(iPoint, sideI.scalarNodes.GetSolution(), 1);
    d.omegaJ = GatherVariables(jPoint, sideJ.scalarNodes.GetSolution(), 1);

    const Double sigmaKineI = f1I * SIGMA_K1 + (1.0 - f1I) * SIGMA_K2;
    const Double sigmaKineJ = f1J * SIGMA_K1 + (1.0 - f1J) * SIGMA_K2;
    const Double sigmaOmegaI = f1I * SIGMA_OM1 + (1.0 - f1I) * SIGMA_OM2;
    const Double sigmaOmegaJ = f1J * SIGMA_OM1 + (1.0 - f1J) * SIGMA_OM2;

    const Double diffKine = 0.5 * ((muI + sigmaKineI * muTI) + (muJ + sigmaKineJ * muTJ));
    const Double diffOmega = 0.5 * ((muI + sigmaOmegaI * muTI) + (muJ + sigmaOmegaJ * muTJ));

    const Double lambdaI = 2.0 * (1.0 - f1I) * rho.i * sigmaOmegaI;
    const Double lambdaJ = 2.0 * (1.0 - f1J) * rho.j * sigmaOmegaJ;
    d.lambdaIj = 0.5 * (lambdaI + lambdaJ);
    const Double wIj = 0.5 * (d.omegaI + d.omegaJ);

    /*--- Cross-diffusion coefficient: a divergence-theorem term (diffOmegaT2) plus a cell
     * centre correction (diff_omega_T3) that reads the transported omega of the row's own point. ---*/
    const Double diffOmegaT2 = d.lambdaIj;
    const Double diffOmegaT3I = -d.omegaI * d.lambdaIj / wIj;
    const Double diffOmegaT3J = -d.omegaJ * d.lambdaIj / wIj;

    /*--- d.i(0,1) and d.j(0,1) are left zero: there is no diffusive coupling from omega into
     * the k row. ---*/
    d.i = Double(0.0);
    d.j = Double(0.0);
    d.i(0, 0) = diffKine;
    d.i(1, 1) = diffOmega;
    d.i(1, 0) = diffOmegaT2 + diffOmegaT3I;

    d.j(0, 0) = diffKine;
    d.j(1, 1) = diffOmega;
    d.j(1, 0) = diffOmegaT2 + diffOmegaT3J;

    return d;
  }

  /*!
   * \brief Extra Jacobian terms from the dependence of the cross-diffusion coefficient on omega.
   * \note diff_omega_T3_i and diff_omega_T3_j both depend on omega_i and omega_j through w_ij, so
   *       each of the four blocks needs a correction beyond the one diffusionTerms already applies
   *       through projGrad. The correction only depends on which point's omega is being
   *       differentiated against, not on which row it lands in: differentiating against omega_i
   *       gives +E_j in both jac_ii and jac_ji, differentiating against omega_j gives -E_i in both
   *       jac_ij and jac_jj.
   */
  template <size_t Size>
  FORCEINLINE void CoefficientJacobians(const ScalarFluxOptions& opt, const CCoefficients& d,
                                        const Vector<Double, Size>& projGrad, EdgeResidual<Double, nVar>& res) const {
    const Double denom = pow(d.omegaI + d.omegaJ, 2.0);
    const Double eI = 2.0 * d.lambdaIj * d.omegaI / denom * projGrad(0);
    const Double eJ = 2.0 * d.lambdaIj * d.omegaJ / denom * projGrad(0);

    res.jacIi(1, 1) += eJ;
    if (opt.oneSided) return;

    res.jacIj(1, 1) -= eI;
    res.jacJi(1, 1) += eJ;
    res.jacJj(1, 1) -= eI;
  }
};
