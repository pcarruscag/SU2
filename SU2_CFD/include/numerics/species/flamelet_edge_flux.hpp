/*!
 * \file flamelet_edge_flux.hpp
 * \brief Flamelet transport as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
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

#include "species_edge_flux.hpp"

/*!
 * \class CScalarFlux_Flamelet
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of the flamelet controlling variables and passive species,
 *        which is species transport plus two preferential diffusion terms.
 * \note The preferential diffusion terms read the beta scalars and their gradients from the
 *       auxiliary variables of the solver's own containers, which the per-marker ghost containers
 *       of a boundary do not carry. They are an interior edge term: boundaries instantiate
 *       CScalarFlux_Species, as they did before this model existed.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar = DYNAMIC>
class CScalarFluxFlamelet final
    : public CScalarFluxSpeciesBase<Double, CScalarFluxFlamelet<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim,
                                    nVar> {
 public:
  using Base = CScalarFluxSpeciesBase<Double, CScalarFluxFlamelet, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;

  explicit CScalarFluxFlamelet(const CConfig& config)
      : Base(config),
        preferentialDiffusion(config.GetFlameletParsedOptions().preferentialDiffusion),
        nControlVars(config.GetFlameletParsedOptions().nControlVars) {}

  /*!
   * \brief Preferential diffusion, two terms with the shape of the ordinary diffusion but of
   *        states the model synthesises: div(D grad(beta - phi)) for each controlling variable,
   *        and a thermal term div(beta_T D grad(T)) on the enthalpy equation.
   * \note The thermal term has no implicit part, matching the treatment of the heat flux it
   *       models; the first term has the same thin shear layer Jacobian as the ordinary diffusion,
   *       because it is the same operator applied to a shifted state.
   */
  template <class VariableType>
  FORCEINLINE void ExtraDiffusionTerms(const FlowIndices& idx, const ScalarFluxOptions& opt, Int iPoint,
                                       const EdgeSide<VariableType>& sideI, Int jPoint,
                                       const EdgeSide<VariableType>& sideJ, const CPair<Double>& rho,
                                       const Vector<Double, nDim>& normal, const Vector<Double, nDim>& vectorIj,
                                       EdgeResidual<Double, nVar>& res) const {
    if (!preferentialDiffusion) return;

    const Double dist2Ij = fmax(SquaredNorm(vectorIj), EPS);
    const Double projVectorIj = Dot(vectorIj, normal) / dist2Ij;
    const Double projOnRhoI = projVectorIj / rho.i;
    const Double projOnRhoJ = projVectorIj / rho.j;

    const Double diffTurb = Base::TurbulentDiffusivity(idx, iPoint, sideI, jPoint, sideJ);

    /*--- The gradient of a controlling variable is subtracted from that of its beta scalar, so
     * that what is added here is the difference from the ordinary diffusion already applied. ---*/
    for (auto iScalar = 0u; iScalar < nControlVars; ++iScalar) {
      const auto iBeta = BetaIndex(iScalar);

      const Double phiI = GatherVariables(iPoint, sideI.scalarNodes.GetAuxVar(), iBeta) -
                           GatherVariables(iPoint, sideI.scalarNodes.GetSolution(), iScalar);
      const Double phiJ = GatherVariables(jPoint, sideJ.scalarNodes.GetAuxVar(), iBeta) -
                           GatherVariables(jPoint, sideJ.scalarNodes.GetSolution(), iScalar);

      auto gradI = GatherVariables<nDim>(iPoint, sideI.scalarNodes.GetAuxVarGradient(), iBeta);
      auto gradJ = GatherVariables<nDim>(jPoint, sideJ.scalarNodes.GetAuxVarGradient(), iBeta);
      const auto gradPhiI = GatherVariables<nDim>(iPoint, sideI.scalarNodes.GetGradient(), iScalar);
      const auto gradPhiJ = GatherVariables<nDim>(jPoint, sideJ.scalarNodes.GetGradient(), iScalar);
      for (int iDim = 0; iDim < nDim; ++iDim) {
        gradI(iDim) -= gradPhiI(iDim);
        gradJ(iDim) -= gradPhiJ(iDim);
      }

      const Double dI = GatherVariables(iPoint, sideI.scalarNodes.GetDiffusivity(), iScalar);
      const Double dJ = GatherVariables(jPoint, sideJ.scalarNodes.GetDiffusivity(), iScalar);
      const Double d = 0.5 * (rho.i * dI + rho.j * dJ) + diffTurb;

      const Double projGrad = ProjectedGradient(opt, gradI, gradJ, phiI, phiJ, normal, vectorIj, dist2Ij);

      res.fluxI(iScalar) -= d * projGrad;
      if (!opt.oneSided) res.fluxJ(iScalar) += d * projGrad;

      if (opt.implicit) {
        res.jacIi(iScalar, iScalar) += d * projOnRhoI;
        if (!opt.oneSided) {
          res.jacIj(iScalar, iScalar) -= d * projOnRhoJ;
          res.jacJi(iScalar, iScalar) -= d * projOnRhoI;
          res.jacJj(iScalar, iScalar) += d * projOnRhoJ;
        }
      }
    }

    /*--- Thermal term, on the enthalpy equation alone, driven by the temperature gradient. ---*/
    if (nControlVars <= I_ENTH) return;

    const Double tI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.Temperature());
    const Double tJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.Temperature());

    const auto gradTI = GatherVariables<nDim>(iPoint, sideI.flowNodes->GetGradientPrimitive(), idx.Temperature());
    const auto gradTJ = GatherVariables<nDim>(jPoint, sideJ.flowNodes->GetGradientPrimitive(), idx.Temperature());

    const Double dthI = GatherVariables(iPoint, sideI.scalarNodes.GetAuxVar(), I_BETA_ENTH_THERMAL) *
                         GatherVariables(iPoint, sideI.scalarNodes.GetDiffusivity(), I_ENTH);
    const Double dthJ = GatherVariables(jPoint, sideJ.scalarNodes.GetAuxVar(), I_BETA_ENTH_THERMAL) *
                         GatherVariables(jPoint, sideJ.scalarNodes.GetDiffusivity(), I_ENTH);
    const Double dth = 0.5 * (rho.i * dthI + rho.j * dthJ) + diffTurb;

    const Double projGradT = ProjectedGradient(opt, gradTI, gradTJ, tI, tJ, normal, vectorIj, dist2Ij);

    res.fluxI(I_ENTH) -= dth * projGradT;
    if (!opt.oneSided) res.fluxJ(I_ENTH) += dth * projGradT;
  }

 private:
  const bool preferentialDiffusion;
  const unsigned short nControlVars;

  /*!
   * \brief Auxiliary variable holding the beta scalar of a controlling variable.
   */
  static FORCEINLINE unsigned short BetaIndex(unsigned short iScalar) {
    switch (iScalar) {
      case I_PROGVAR:
        return I_BETA_PROGVAR;
      case I_ENTH:
        return I_BETA_ENTH;
      default:
        return I_BETA_MIXFRAC;
    }
  }

  /*!
   * \brief Average gradient of one synthesised state projected on the normal, corrected for
   *        skewness when asked, which is what the ordinary diffusion does for a transported one.
   */
  FORCEINLINE Double ProjectedGradient(const ScalarFluxOptions& opt, const Vector<Double, nDim>& gradI,
                                       const Vector<Double, nDim>& gradJ, const Double& phiI, const Double& phiJ,
                                       const Vector<Double, nDim>& normal, const Vector<Double, nDim>& vectorIj,
                                       const Double& dist2Ij) const {
    Vector<Double, nDim> avgGrad;
    for (int iDim = 0; iDim < nDim; ++iDim) avgGrad(iDim) = 0.5 * (gradI(iDim) + gradJ(iDim));

    if (opt.correctGradient) {
      const Double corr = (Dot(avgGrad, vectorIj) - phiJ + phiI) / dist2Ij;
      for (int iDim = 0; iDim < nDim; ++iDim) avgGrad(iDim) -= corr * vectorIj(iDim);
    }
    return Dot(avgGrad, normal);
  }
};
