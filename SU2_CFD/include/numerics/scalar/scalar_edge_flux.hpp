/*!
 * \file scalar_edge_flux.hpp
 * \brief Model-agnostic convection and diffusion of a transported scalar, shared by every
 *        scalar solver (turbulence, transition, species, flamelet, heat).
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

#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/containers/container_decorators.hpp"
#include "../util.hpp"
#include "../../variables/CFlowVariable.hpp"

/*!
 * \brief Locates the data of one endpoint of an edge.
 * \note The j side of a boundary flux indexes per-marker ghost containers, which have the
 *       same types as the solver's own, so the kernels read both through one code path.
 */
template <class VariableType>
struct EdgeSide {
  const VariableType& scalarNodes;      /*!< \brief Scalar solver variables. */
  const CFlowVariable* flowNodes;       /*!< \brief Flow variables, null for solid heat transfer. */
  CMatrixView<const su2double> coord;   /*!< \brief Point coordinates. */
  CMatrixView<const su2double> gridVel; /*!< \brief Empty when the grid is static. */
};

/*!
 * \brief Loop invariant flags for a scalar edge flux, built once outside the edge loop so the
 *        compiler can unswitch the branches they guard.
 * \note Built through the named constructors below: the flags are too many and too alike to be
 *       given positionally, where one transposed pair would change the discretization silently.
 */
struct ScalarFluxOptions {
  bool dynamicGrid = false;
  bool boundedScalar = false;
  bool correctGradient = false;
  bool accurateJacobians = false;
  bool implicit = false;  /*!< \brief Whether the Jacobians are assembled, and so computed. */
  bool convective = true; /*!< \brief Whether the convective scheme contributes. */
  bool viscous = false;   /*!< \brief Whether the diffusion term contributes. */
  bool oneSided = false;  /*!< \brief Whether only the row of i is assembled. */
  bool muscl = false;     /*!< \brief Whether the convective scheme reconstructs. */

  /*!
   * \brief Options of the interior edge loop: both terms, both rows, and reconstruction and
   *        gradient correction as the configuration asks for them.
   */
  static ScalarFluxOptions Interior(const CConfig& config, bool bounded, bool accurateJacobians = false) {
    auto opt = Common(config);
    opt.boundedScalar = bounded;
    opt.accurateJacobians = accurateJacobians;
    opt.correctGradient = true;
    opt.viscous = true;
    opt.muscl = config.GetMUSCL();
    return opt;
  }

  /*!
   * \brief Options of a boundary that imposes a convective flux alone, which is most of them:
   *        the diffusive term at an inlet or an outlet causes serious convergence problems.
   */
  static ScalarFluxOptions BoundaryConvective(const CConfig& config, bool bounded) {
    auto opt = Common(config);
    opt.boundedScalar = bounded;
    opt.oneSided = true;
    return opt;
  }

  /*!
   * \brief Options of a boundary that imposes both terms, which is the turbomachinery sites.
   * \note They impose no mass flux, so the bounded scheme contributes nothing here whatever the
   *       configuration says.
   */
  static ScalarFluxOptions BoundaryFull(const CConfig& config) {
    auto opt = Common(config);
    opt.correctGradient = true;
    opt.viscous = true;
    opt.oneSided = true;
    return opt;
  }

  /*!
   * \brief Options of the diffusive pass of a fluid interface, which follows a convective pass
   *        over the donor vertices.
   * \param[in] correctGrad - Whether the projected gradient is corrected for skewness, which the
   *            models do not agree on at this boundary.
   */
  static ScalarFluxOptions BoundaryDiffusive(const CConfig& config, bool correctGrad) {
    auto opt = Common(config);
    opt.correctGradient = correctGrad;
    opt.convective = false;
    opt.viscous = true;
    opt.oneSided = true;
    return opt;
  }

 private:
  static ScalarFluxOptions Common(const CConfig& config) {
    ScalarFluxOptions opt;
    opt.dynamicGrid = config.GetDynamicGrid();
    opt.implicit = config.GetKindTimeIntScheme() == EULER_IMPLICIT;
    return opt;
  }
};

/*!
 * \brief Thin wrapper giving a Vector the all(iVar) accessor the MUSCL reconstruction helpers
 *        expect (see CCompressiblePrimitives in numerics_simd/flow/variables.hpp).
 */
template <class Double, size_t Size>
struct CScalarValues {
  static constexpr size_t N_VAR = Size; /*!< \brief Only used as VarType::nVar when reconstruct's own nVarGrad_ default
                                          applies; every call site here passes an explicit nVarGrad_ instead. */
  Vector<Double, Size> all;
};

/*!
 * \brief Diffusion of a transported scalar, driven by model-supplied coefficients.
 * \note The derived class returns the coefficients of both orientations of the edge, as one
 *       object, so that whatever the two share is computed once. A model whose coefficients
 *       are the same in both orientations returns the same value twice. A model whose matrix
 *       is diagonal declares DiagonalDiffusion and returns a vector instead of a matrix.
 */
template <class Double, class Derived, class FlowIndices, int nDim, size_t nVar>
class CAvgGradScalarBase {
 protected:
  using Int = typename CLaneTraits<Double>::Int;

  /*!
   * \param[in] rho - Density of both endpoints, read once by ComputeFlux.
   */
  template <class VariableType>
  FORCEINLINE void DiffusionTerms(const FlowIndices& idx, const ScalarFluxOptions& opt, Int iPoint,
                                  const EdgeSide<VariableType>& sideI, Int jPoint, const EdgeSide<VariableType>& sideJ,
                                  const CPair<Double>& rho, const Vector<Double, nDim>& normal,
                                  const Vector<Double, nDim>& vectorIj, EdgeResidual<Double, nVar>& res) const {
    if (!opt.viscous) return;

    constexpr size_t size = EdgeResidual<Double, nVar>::SIZE;

    const Double dist2Ij = fmax(SquaredNorm(vectorIj), EPS);
    const Double projVectorIj = Dot(vectorIj, normal) / dist2Ij;

    /*--- Average gradient, corrected for skewness when asked.
     * \note Gathered one variable at a time, bounded by res.nVar rather than size: a static
     *       model with nVar 1 has size 2 (the Matrix<Double,1,*> degeneracy floor), and a
     *       dynamic one has size MaxScalarVar, so a single size-wide read would run past the
     *       actual width of the gradient container in either case. ---*/
    Matrix<Double, size, nDim> avgGrad;
    for (size_t iVar = 0; iVar < res.nVar; ++iVar) {
      const auto gradI = GatherVariables<nDim>(iPoint, sideI.scalarNodes.GetGradient(), iVar);
      const auto gradJ = GatherVariables<nDim>(jPoint, sideJ.scalarNodes.GetGradient(), iVar);
      for (int iDim = 0; iDim < nDim; ++iDim) avgGrad(iVar, iDim) = 0.5 * (gradI(iDim) + gradJ(iDim));
    }

    if (opt.correctGradient) {
      for (size_t iVar = 0; iVar < res.nVar; ++iVar) {
        const Double phiI = GatherVariables(iPoint, sideI.scalarNodes.GetSolution(), iVar);
        const Double phiJ = GatherVariables(jPoint, sideJ.scalarNodes.GetSolution(), iVar);
        const Double corr = (Dot(avgGrad[iVar], vectorIj) - phiJ + phiI) / dist2Ij;
        for (int iDim = 0; iDim < nDim; ++iDim) avgGrad(iVar, iDim) -= corr * vectorIj(iDim);
      }
    }

    Vector<Double, size> projGrad;
    for (size_t iVar = 0; iVar < res.nVar; ++iVar) projGrad(iVar) = Dot(avgGrad[iVar], normal);

    /*--- The Jacobians of a conservative model are w.r.t. the conserved (density-weighted)
     * variable, which divides the geometric projection by the density of the row being written. ---*/
    Double projOnWI = projVectorIj, projOnWJ = projVectorIj;
    if constexpr (Derived::CONSERVATIVE) {
      projOnWI = projVectorIj / rho.i;
      projOnWJ = projVectorIj / rho.j;
    }

    const auto* self = static_cast<const Derived*>(this);
    const auto d = self->Coefficients(idx, iPoint, sideI, jPoint, sideJ, rho);

    for (size_t iVar = 0; iVar < res.nVar; ++iVar) {
      if constexpr (Derived::DIAGONAL_DIFFUSION) {
        res.fluxI(iVar) -= d.i(iVar) * projGrad(iVar);
        if (opt.implicit) {
          res.jacIi(iVar, iVar) += d.i(iVar) * projOnWI;
          if (!opt.oneSided) res.jacIj(iVar, iVar) -= d.i(iVar) * projOnWJ;
        }
        if (!opt.oneSided) {
          res.fluxJ(iVar) += d.j(iVar) * projGrad(iVar);
          if (opt.implicit) {
            res.jacJi(iVar, iVar) -= d.j(iVar) * projOnWI;
            res.jacJj(iVar, iVar) += d.j(iVar) * projOnWJ;
          }
        }
      } else {
        for (size_t jVar = 0; jVar < res.nVar; ++jVar) {
          res.fluxI(iVar) -= d.i(iVar, jVar) * projGrad(jVar);
          if (opt.implicit) {
            res.jacIi(iVar, jVar) += d.i(iVar, jVar) * projOnWI;
            if (!opt.oneSided) res.jacIj(iVar, jVar) -= d.i(iVar, jVar) * projOnWJ;
          }
          if (!opt.oneSided) {
            res.fluxJ(iVar) += d.j(iVar, jVar) * projGrad(jVar);
            if (opt.implicit) {
              res.jacJi(iVar, jVar) -= d.j(iVar, jVar) * projOnWI;
              res.jacJj(iVar, jVar) += d.j(iVar, jVar) * projOnWJ;
            }
          }
        }
      }
    }

    if (opt.implicit && opt.accurateJacobians) {
      /*--- Coefficients that depend on the transported variables contribute here, from whatever
       * the model chose to carry in the object it returned from coefficients. ---*/
      self->CoefficientJacobians(opt, d, projGrad, res);
    }

    self->DiffusionCorrection(opt, iPoint, sideI, jPoint, sideJ, rho, projGrad, projOnWI, projOnWJ, res);

    self->ExtraDiffusionTerms(idx, opt, iPoint, sideI, jPoint, sideJ, rho, normal, vectorIj, res);
  }

  /*!
   * \brief Contribution of the derivatives of the coefficients themselves.
   */
  template <class... Ts>
  FORCEINLINE void CoefficientJacobians(Ts&&...) const {}

  /*!
   * \brief Flux that couples the equations through the projected gradients, with the Jacobians
   *        w.r.t. the conserved variables.
   */
  template <class... Ts>
  FORCEINLINE void DiffusionCorrection(Ts&&...) const {}

  /*!
   * \brief Diffusion of a model that transports more than one gradient, of states it
   *        synthesises from its own containers.
   */
  template <class... Ts>
  FORCEINLINE void ExtraDiffusionTerms(Ts&&...) const {}
};

/*!
 * \brief Convective flux shared by every model whose transport equation has the shape
 *        flux(iVar) = a0 * w_i * phi_i(iVar) + a1 * w_j * phi_j(iVar), which is every
 *        model except SA and stochastic backscatter (see CScalarFlux_SA).
 * \note The weight w is 1 for a non-conservative model, the density for a conservative one.
 */
template <class Double, class Derived, class FlowIndices, int nDim, size_t nVar>
class CUpwScalarFlux : public CAvgGradScalarBase<Double, Derived, FlowIndices, nDim, nVar> {
 protected:
  using Int = typename CLaneTraits<Double>::Int;

  explicit CUpwScalarFlux(const CConfig&) {}

  /*!
   * \brief Upwind convection of the transported variable, weighted by the density for a
   *        conservative model.
   * \param[in] phi - Transported variable of both endpoints, reconstructed if opt.muscl is set;
   *            read from here rather than side_i/side_j.scalarNodes directly so a model needs
   *            no reconstruction logic of its own.
   * \param[in] rho - Density of both endpoints, reconstructed alongside the velocity when the
   *            convective scheme reconstructs, so it weights the flux as the velocity does.
   * \note The flux is written in terms of the transported variable but the Jacobians are w.r.t.
   *       the conserved one, which for a conservative model is the density-weighted variable;
   *       the density therefore multiplies the flux and not the Jacobian.
   */
  template <class VariableType, size_t Size>
  FORCEINLINE void FinalizeFlux(const FlowIndices&, const ScalarFluxOptions& opt, Int, const EdgeSide<VariableType>&,
                                Int, const EdgeSide<VariableType>&, const Double& a0, const Double& a1,
                                const CPair<Double>& rho, const CPair<CScalarValues<Double, Size>>& phi,
                                EdgeResidual<Double, nVar>& res) const {
    Double w0 = a0, w1 = a1;
    if constexpr (Derived::CONSERVATIVE) {
      w0 *= rho.i;
      w1 *= rho.j;
    }

    for (size_t iVar = 0; iVar < res.nVar; ++iVar) {
      const Double flux = w0 * phi.i.all(iVar) + w1 * phi.j.all(iVar);

      res.fluxI(iVar) += flux;
      if (!opt.oneSided) res.fluxJ(iVar) -= flux;

      if (opt.implicit) {
        res.jacIi(iVar, iVar) += a0;
        if (!opt.oneSided) {
          res.jacIj(iVar, iVar) += a1;
          res.jacJi(iVar, iVar) -= a0;
          res.jacJj(iVar, iVar) -= a1;
        }
      }
    }
  }
};

/*!
 * \brief Upwind convection and diffusion of a transported scalar, accumulated into one
 *        residual, each term contributing or not according to the options.
 */
template <class Double_, class Derived, class FlowIndices, int nDim_, size_t nVar_>
class CUpwScalarBase : public CUpwScalarFlux<Double_, Derived, FlowIndices, nDim_, nVar_> {
 public:
  using Double = Double_;
  using Int = typename CLaneTraits<Double_>::Int;
  static constexpr int N_DIM = nDim_;
  static constexpr size_t N_VAR = nVar_;

  /*!
   * \brief Backing size, for the model to size the containers its coefficients() returns;
   *        nVar itself is Dynamic for a runtime model and never usable as a container size.
   */
  static constexpr size_t SIZE = EdgeResidual<Double_, nVar_>::SIZE;

  /*!
   * \brief Whether the model's diffusion coefficients read the density, beyond the reading that
   *        Conservative already implies. A model that declares neither never gathers it.
   */
  static constexpr bool DIFFUSION_READS_DENSITY = false;

 protected:
  using Base = CUpwScalarFlux<Double_, Derived, FlowIndices, nDim_, nVar_>;

  const FlowIndices idx;
  const size_t nEqn; /*!< \brief Equations of the model, which a dynamic one gives to its base. */

  /*!
   * \brief MUSCL reconstruction parameters, read from CConfig once per construction (i.e. once
   *        per nonlinear iteration, see CScalarSolver::EdgeFluxResidual) instead of per edge;
   *        this is also where the scalar limiter's freezing (GetLimiterIter) is resolved, by
   *        collapsing its type to NONE once frozen. The flow limiter is not frozen this way: once
   *        the flow solver stops recomputing it, it keeps applying the last values it has.
   */
  const su2double kappa, umusclRamp, kappaFlow;
  const LIMITER limiterType, limiterTypeFlow;
  const bool musclFlow;

 public:
  /*!
   * \brief Constructor, inherited by the model with `using Base::Base`.
   * \note Public, not protected: a using-declaration that inherits a constructor keeps the
   *       base's own access, so the solver that builds the concrete model needs this public
   *       to build it at all.
   */
  explicit CUpwScalarBase(const CConfig& config, size_t valNEqn = nVar_)
      : Base(config),
        idx(N_DIM, config.GetnSpecies()),
        nEqn(valNEqn),
        kappa(config.GetMUSCLKappa()),
        umusclRamp(config.GetMUSCLRampValue()),
        kappaFlow(config.GetMUSCLKappaFlow()),
        limiterType(config.GetInnerIter() <= config.GetLimiterIter() ? config.GetKindSlopeLimit() : LIMITER::NONE),
        limiterTypeFlow(config.GetKindSlopeLimitFlow() != LIMITER::VAN_ALBADA_EDGE ? config.GetKindSlopeLimitFlow()
                                                                                   : LIMITER::NONE),
        musclFlow(config.GetMUSCLFlow() && config.GetKindConvNumSchemeFlow() == SPACE_UPWIND) {
    if (nEqn > SIZE) {
      SU2_MPI::Error(
          "The number of equations exceeds MAX_TRANSPORTED_SPECIES, the size of the static arrays. Increase it\n"
          "in Common/include/option_structure.hpp and recompile.",
          CURRENT_FUNCTION);
    }
  }

  template <class VariableType>
  FORCEINLINE EdgeResidual<Double, N_VAR> ComputeFlux(const ScalarFluxOptions& opt, Int iPoint,
                                                      const EdgeSide<VariableType>& sideI, Int jPoint,
                                                      const EdgeSide<VariableType>& sideJ,
                                                      const Vector<Double, N_DIM>& normal,
                                                      const Double& massFlux) const {
    /*--- Inputs are registered as they are read, by each of the two terms. ---*/
    AD::StartPreacc();
    AD::SetPreaccIn(normal, N_DIM);

    EdgeResidual<Double, N_VAR> res(nEqn);

    /*--- Read once by the reconstruction and by the diffusion. ---*/
    Vector<Double, N_DIM> vectorIj;
    if (opt.muscl || opt.viscous) {
      vectorIj = DistanceVector<N_DIM>(iPoint, sideI.coord, jPoint, sideJ.coord);
    }

    /*--- Density of both endpoints, gathered once: the conservative weighting of the convective
     * term, the bounded scheme's division of the mass flux, and some models' diffusion
     * coefficients all want it, and in reverse mode every gather is a preaccumulation input. ---*/
    CPair<Double> rho{Double(1.0), Double(1.0)};
    if (Derived::CONSERVATIVE || Derived::DIFFUSION_READS_DENSITY || opt.boundedScalar) {
      rho.i = GatherVariables(iPoint, sideI.flowNodes->GetPrimitive(), idx.Density());
      rho.j = GatherVariables(jPoint, sideJ.flowNodes->GetPrimitive(), idx.Density());
    }

    if (opt.convective) {
      /*--- Upwinding weights of the face normal mass or volume flux, and the density that weights
       * a conservative flux, which follows the velocity in being reconstructed or not. ---*/
      Double a0, a1;
      CPair<Double> rhoConv = rho;

      if (opt.boundedScalar) {
        AD::SetPreaccIn(massFlux);
        a0 = fmax(0.0, massFlux) / rho.i;
        a1 = fmin(0.0, massFlux) / rho.j;
      } else {
        CPair<CScalarValues<Double, N_DIM>> u;
        u.i.all = GatherVariables<N_DIM>(iPoint, sideI.flowNodes->GetPrimitive(), idx.Velocity());
        u.j.all = GatherVariables<N_DIM>(jPoint, sideJ.flowNodes->GetPrimitive(), idx.Velocity());

        if (opt.muscl && musclFlow) {
          Reconstruct<N_DIM>(iPoint, jPoint, vectorIj, sideI.flowNodes->GetGradientReconstruction(),
                             sideI.flowNodes->GetLimiterPrimitive(), limiterTypeFlow, idx.Velocity(), u, kappaFlow,
                             umusclRamp);

          if constexpr (Derived::CONSERVATIVE) {
            /*--- Density is not adjacent to the velocity in the primitive row, so it is a second
             * reconstruction of one variable rather than a wider slice of the first. Some upwind
             * schemes (see EulerNPrimVarGrad) size the flow's gradient/limiter columns smaller
             * than the full primitive count and leave density out of it entirely, so fall back to
             * the cell-centered density instead. ---*/
            if (idx.Density() < sideI.flowNodes->GetnPrimVarGrad()) {
              CPair<CScalarValues<Double, 1>> r;
              r.i.all(0) = rho.i;
              r.j.all(0) = rho.j;
              Reconstruct<1>(iPoint, jPoint, vectorIj, sideI.flowNodes->GetGradientReconstruction(),
                             sideI.flowNodes->GetLimiterPrimitive(), limiterTypeFlow, idx.Density(), r, kappaFlow,
                             umusclRamp);
              rhoConv.i = r.i.all(0);
              rhoConv.j = r.j.all(0);
            }
          }
        }

        /*--- Face normal velocity of the mean of the two points, relative to the grid. ---*/
        Vector<Double, N_DIM> velIj;
        for (int iDim = 0; iDim < N_DIM; ++iDim) velIj(iDim) = 0.5 * (u.i.all(iDim) + u.j.all(iDim));

        if (opt.dynamicGrid) {
          const auto ugI = GatherVariables<N_DIM>(iPoint, sideI.gridVel);
          /*--- A boundary's ghost point has no grid velocity of its own: it is spatially
           * coincident with i, so it moves with it. ---*/
          const auto ugJ = opt.oneSided ? ugI : GatherVariables<N_DIM>(jPoint, sideJ.gridVel);
          for (int iDim = 0; iDim < N_DIM; ++iDim) velIj(iDim) -= 0.5 * (ugI(iDim) + ugJ(iDim));
        }

        const Double qIj = Dot(velIj, normal);
        a0 = fmax(0.0, qIj);
        a1 = fmin(0.0, qIj);
      }

      /*--- Transported variable of both endpoints, reconstructed if opt.muscl is set.
       * Gathered one variable at a time (like the diffusion gradients above) so a static model
       * with nVar 1 never reads past the single column its solution container actually has. ---*/
      CPair<CScalarValues<Double, SIZE>> phi;
      for (size_t iVar = 0; iVar < res.nVar; ++iVar) {
        phi.i.all(iVar) = GatherVariables(iPoint, sideI.scalarNodes.GetSolution(), iVar);
        phi.j.all(iVar) = GatherVariables(jPoint, sideJ.scalarNodes.GetSolution(), iVar);
      }

      if (opt.muscl) {
        if constexpr (N_VAR != DYNAMIC) {
          Reconstruct<N_VAR>(iPoint, jPoint, vectorIj, sideI.scalarNodes.GetGradientReconstruction(),
                             sideI.scalarNodes.GetLimiter(), limiterType, 0, phi, kappa, umusclRamp);
        } else {
          /*--- A dynamic model's equation count is only known at runtime, so the reconstructed
           * width is passed as an argument instead of a template parameter. ---*/
          Reconstruct(iPoint, jPoint, vectorIj, sideI.scalarNodes.GetGradientReconstruction(),
                      sideI.scalarNodes.GetLimiter(), limiterType, 0, phi, kappa, umusclRamp, res.nVar);
        }
      }

      static_cast<const Derived*>(this)->FinalizeFlux(idx, opt, iPoint, sideI, jPoint, sideJ, a0, a1, rhoConv, phi,
                                                      res);
    }

    Base::DiffusionTerms(idx, opt, iPoint, sideI, jPoint, sideJ, rho, normal, vectorIj, res);

    SetPreaccOut(res.fluxI, res.nVar);
    if (!opt.oneSided) SetPreaccOut(res.fluxJ, res.nVar);
    AD::EndPreacc();

    return res;
  }

  /*!
   * \brief Compute the flux of an edge and write it to the linear system.
   */
  template <class VariableType>
  FORCEINLINE void ComputeFlux(const ScalarFluxOptions& opt, Int iEdge, Int iPoint, const EdgeSide<VariableType>& sideI,
                               Int jPoint, const EdgeSide<VariableType>& sideJ, const Vector<Double, N_DIM>& normal,
                               const Double& massFlux, UpdateType updateType, Double updateMask,
                               CSysVector<su2double>& vector, CSysVector<su2double>& vectorDiff,
                               SparseMatrixType& matrix) const {
    const auto res = ComputeFlux(opt, iPoint, sideI, jPoint, sideJ, normal, massFlux);

    UpdateLinearSystem(iEdge, iPoint, jPoint, opt.implicit, updateType, updateMask, res, vector, vectorDiff, matrix);
  }
};
