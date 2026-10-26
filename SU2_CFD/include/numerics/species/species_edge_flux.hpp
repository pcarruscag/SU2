/*!
 * \file species_edge_flux.hpp
 * \brief Species transport as a third-layer scalar flux, see numerics/scalar/scalar_edge_flux.hpp.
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
 * \class CScalarFluxSpeciesBase
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of a mass fraction, conservative with a diagonal,
 *        i/j-symmetric diffusion matrix. Unlike SA/SST/LM, the equation count is only known at
 *        runtime (one per transported species), so this is the framework's first Dynamic-nVar
 *        model: nEqn is passed to the base explicitly, and coefficients() loops to it rather than
 *        to a compile-time nVar.
 * \note This carries no finalizeFlux of its own: the inherited CUpwScalarFlux one is exactly
 *       flux(iVar) = a0*rho_i*Y_i(iVar) + a1*rho_j*Y_j(iVar), Conservative weighting by density,
 *       which is the model's whole convective term.
 * \note It takes the most derived class as a parameter so that the flamelet model, which adds a
 *       preferential diffusion term to the same coefficients, is a sibling rather than a copy.
 */
template <class Double, class Derived, class FlowIndices, int nDim, size_t nVar>
class CScalarFluxSpeciesBase : public CUpwScalarBase<Double, Derived, FlowIndices, nDim, nVar> {
 public:
  static constexpr bool CONSERVATIVE = true;
  static constexpr bool DIAGONAL_DIFFUSION = true;

  using Base = CUpwScalarBase<Double, Derived, FlowIndices, nDim, nVar>;
  using Int = typename Base::Int;

  explicit CScalarFluxSpeciesBase(const CConfig& config)
      : Base(config, config.GetnSpecies()),
        turbulence(config.GetKindTurbModel() != TurbModel::NONE),
        correctionVelocity(config.GetKindFluidModel() == FLUID_CANTERA && config.GetCanteraCorrectionVelocity()),
        scT(config.GetSchmidtNumberTurbulent()) {}

  /*!
   * \brief Correction velocity of the diffusion fluxes of the transported species.
   * \note With u_c = sum_l rho*D_l grad(Y_l) / rho over all species and Y_N = 1 - sum Y_k, the species
   *       k gets the convective flux Y_k*rho*u_c, so that the diffusive fluxes sum to zero. The turbulent
   *       part is the same for all species and cancels. The mass fraction of the face is frozen in the Jacobian.
   */
  template <class VariableType>
  FORCEINLINE void DiffusionCorrection(const ScalarFluxOptions& opt, Int iPoint, const EdgeSide<VariableType>& side_i,
                                       Int jPoint, const EdgeSide<VariableType>& side_j, const CPair<Double>& rho,
                                       const Vector<Double, Base::SIZE>& projGrad, const Double& projOnWI,
                                       const Double& projOnWJ, EdgeResidual<Double, nVar>& res) const {
    if (!correctionVelocity) return;

    const size_t nEqn = this->nEqn;
    auto faceDiffusivity = [&](size_t iVar) {
      const Double dI = GatherVariables(iPoint, side_i.scalarNodes.GetDiffusivity(), iVar);
      const Double dJ = GatherVariables(jPoint, side_j.scalarNodes.GetDiffusivity(), iVar);
      return 0.5 * (rho.i * dI + rho.j * dJ);
    };

    /*--- Difference of each species to the remainder, and the face mass flux of the correction. ---*/
    const Double dLast = faceDiffusivity(nEqn);
    Vector<Double, Base::SIZE> c;
    Double massFlux = 0.0;
    for (size_t iVar = 0; iVar < nEqn; ++iVar) {
      c(iVar) = faceDiffusivity(iVar) - dLast;
      massFlux += c(iVar) * projGrad(iVar);
    }

    for (size_t iVar = 0; iVar < nEqn; ++iVar) {
      const Double yI = GatherVariables(iPoint, side_i.scalarNodes.GetSolution(), iVar);
      const Double yJ = GatherVariables(jPoint, side_j.scalarNodes.GetSolution(), iVar);
      const Double yFace = 0.5 * (yI + yJ);

      const Double flux = yFace * massFlux;
      res.fluxI(iVar) += flux;
      if (!opt.oneSided) res.fluxJ(iVar) -= flux;

      if (opt.implicit) {
        for (size_t jVar = 0; jVar < nEqn; ++jVar) {
          const Double coeff = yFace * c(jVar);
          res.jacIi(iVar, jVar) -= coeff * projOnWI;
          if (!opt.oneSided) {
            res.jacIj(iVar, jVar) += coeff * projOnWJ;
            res.jacJi(iVar, jVar) += coeff * projOnWI;
            res.jacJj(iVar, jVar) -= coeff * projOnWJ;
          }
        }
      }
    }
  }

  /*!
   * \brief Diffusion coefficients, an i/j average of (rho * mass diffusivity) per species, plus a
   *        turbulent (mu_t/Sc_t) contribution shared by every species, when a turbulence model is
   *        active; identical for both edge sides.
   */
  template <class VariableType>
  FORCEINLINE CPair<Vector<Double, Base::SIZE>> Coefficients(const FlowIndices& idx, Int iPoint,
                                                             const EdgeSide<VariableType>& sideI, Int jPoint,
                                                             const EdgeSide<VariableType>& sideJ,
                                                             const CPair<Double>& rho) const {
    const Double diffTurb = TurbulentDiffusivity(idx, iPoint, sideI, jPoint, sideJ);

    Vector<Double, Base::SIZE> d;
    for (size_t iVar = 0; iVar < this->nEqn; ++iVar) {
      const Double dLamI = GatherVariables(iPoint, sideI.scalarNodes.GetDiffusivity(), iVar);
      const Double dLamJ = GatherVariables(jPoint, sideJ.scalarNodes.GetDiffusivity(), iVar);
      d(iVar) = 0.5 * (rho.i * dLamI + rho.j * dLamJ) + diffTurb;
    }
    return {d, d};
  }

 protected:
  /*!
   * \brief Turbulent contribution to the diffusivity, shared by every species and, in the
   *        flamelet model, by the preferential diffusion terms.
   */
  template <class VariableType>
  FORCEINLINE Double TurbulentDiffusivity(const FlowIndices& idx, Int iPoint, const EdgeSide<VariableType>& sideI,
                                          Int jPoint, const EdgeSide<VariableType>& sideJ) const {
    if (!turbulence) return Double(0.0);

    const Double muTI = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.EddyViscosity());
    const Double muTJ = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.EddyViscosity());
    return 0.5 * (muTI / scT + muTJ / scT);
  }

 private:
  const bool turbulence;
  const bool correctionVelocity;
  const su2double scT;
};

/*!
 * \class CScalarFlux_Species
 * \ingroup ViscDiscr
 * \brief Convection and diffusion of the species transport model.
 */
template <class Double, class FlowIndices, int nDim, size_t nVar = DYNAMIC>
class CScalarFluxSpecies final
    : public CScalarFluxSpeciesBase<Double, CScalarFluxSpecies<Double, FlowIndices, nDim, nVar>, FlowIndices, nDim,
                                    nVar> {
 public:
  using Base = CScalarFluxSpeciesBase<Double, CScalarFluxSpecies, FlowIndices, nDim, nVar>;
  using Base::Base;
};
