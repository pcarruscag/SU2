/*!
 * \file incompressible.hpp
 * \brief Upwind schemes of incompressible flow (artificial compressibility).
 * \author F. Palacios, T. Economon, P. Gomes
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

#include "../../../numerics/util.hpp"
#include "../../../numerics/flow/incompressible_flow.hpp"
#include "../variables.hpp"
#include "common.hpp"
#include "../../../variables/CIncEulerVariable.hpp"
#include "../../../../../Common/include/geometry/CGeometry.hpp"

/*!
 * \class CIncUpwindBase
 * \ingroup ConvDiscr
 * \brief Base class for the upwind schemes of incompressible flow (artificial compressibility), derived
 * classes implement the convective flux in a const "FinalizeFlux" method, the viscous decorator is the
 * base class (see CUpwindBase).
 * \note As in the CNumerics of the schemes, the reconstruction (which for multicomponent fluids evaluates
 * the fluid model) is not preaccumulated, the reconstructed primitives are inputs of the preaccumulation.
 */
template <class Derived, class Base>
class CIncUpwindBase : public Base {
 public:
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  using FlowVariable = CIncEulerVariable;

 protected:
  using Base::N_DIM;
  static constexpr size_t N_VAR = N_DIM + 2;
  /*--- Pressure, velocity, temperature, density and enthalpy. ---*/
  static constexpr size_t N_PRIM_VAR_GRAD = N_DIM + 4;
  /*--- Up to the heat capacity. ---*/
  static constexpr size_t N_PRIM_VAR = Max(Base::N_PRIM_VAR, N_DIM + 9);
  using PrimVarType = CIncompressiblePrimitives<N_DIM, N_PRIM_VAR, Double>;

  const bool dynamicGrid;
  const bool muscl;
  const bool energy;
  const bool multicomponent;
  const su2double umusclKappa;
  const LIMITER typeLimiter;
  const CVariable* speciesVars;
  CFluidModel* const* fluidModels;

  /*!
   * \brief Constructor, store some constants and forward args to base.
   */
  template <class... Ts>
  CIncUpwindBase(const CConfig& config, unsigned iMesh, const CIncFluxData& data, Ts&... args)
      : Base(config, iMesh, data, args...),
        dynamicGrid(config.GetDynamicGrid()),
        muscl(iMesh == MESH_0 && config.GetMUSCLFlow()),
        energy(config.GetEnergyEquation()),
        multicomponent(config.GetMulticomponentFluid()),
        umusclKappa(config.GetMUSCLKappaFlow()),
        typeLimiter(config.GetKindSlopeLimitFlow()),
        speciesVars(data.speciesVars),
        fluidModels(data.fluidModels) {
    assert(!(multicomponent && muscl) || (speciesVars && fluidModels));
  }

  /*!
   * \brief MUSCL reconstruction of the primitives, the temperature and density of multicomponent fluids are
   * recomputed from the enthalpy. A non-physical reconstruction (negative temperature or density, or a failed
   * evaluation of the fluid model) reverts to the values of the points and updates the non-physical counter.
   */
  template <class Sides>
  FORCEINLINE void MusclReconstruction(const CFlowFluxOptions& opt, const Int& iEdge, const Int& iPoint,
                                       const Int& jPoint, const Sides& sides, const Vector<Double, N_DIM>& vectorIj,
                                       const CPair<PrimVarType>& v1st, CPair<PrimVarType>& v) const {
    const auto& nodes = sides.NodesI();
    assert(static_cast<const void*>(&nodes) == static_cast<const void*>(&sides.NodesJ()));

    Reconstruct<N_PRIM_VAR_GRAD>(iPoint, jPoint, vectorIj, nodes.GetGradientReconstruction(),
                                 nodes.GetLimiterPrimitive(), typeLimiter, 0, v, umusclKappa, opt.umusclRamp);

    if (!energy && !multicomponent) return;

    /*--- Handle SIMD dimensions 1 by 1. ---*/
    for (size_t k = 0; k < CLaneTraits<Double>::SIZE; ++k) {
      bool failed = false;
      if (multicomponent) {
        auto* fluidModel = fluidModels[omp_get_thread_num()];
        su2double primI[N_PRIM_VAR], primJ[N_PRIM_VAR];
        for (size_t iVar = 0; iVar < N_PRIM_VAR; ++iVar) {
          primI[iVar] = Lane(v.i.all(iVar), k);
          primJ[iVar] = Lane(v.j.all(iVar), k);
        }
        const auto& species = speciesVars->GetSolution();
        const bool failedI =
            IncompressibleFlow::ConsistentExtrapolation(fluidModel, N_DIM, species[Lane(iPoint, k)], primI);
        const bool failedJ =
            IncompressibleFlow::ConsistentExtrapolation(fluidModel, N_DIM, species[Lane(jPoint, k)], primJ);
        failed = failedI || failedJ;
        Lane(v.i.Temperature(), k) = primI[N_DIM + 1];
        Lane(v.j.Temperature(), k) = primJ[N_DIM + 1];
        Lane(v.i.Density(), k) = primI[N_DIM + 2];
        Lane(v.j.Density(), k) = primJ[N_DIM + 2];
      }
      /*--- The pressure is the dynamic pressure, it can be negative. ---*/
      if (!energy && !failed) continue;
      bool nonPhysical = failed;
      if (energy) {
        nonPhysical = nonPhysical || (Lane(v.i.Temperature(), k) < 0.0) || (Lane(v.j.Temperature(), k) < 0.0) ||
                      (Lane(v.i.Density(), k) < 0.0) || (Lane(v.j.Density(), k) < 0.0);
      }
      if (nodes.UpdateNonPhysicalEdgeCounter(Lane(iEdge, k), nonPhysical)) {
        for (size_t iVar = 0; iVar < N_PRIM_VAR; ++iVar) {
          Lane(v.i.all(iVar), k) = Lane(v1st.i.all(iVar), k);
          Lane(v.j.all(iVar), k) = Lane(v1st.j.all(iVar), k);
        }
      }
    }
  }

 public:
  /*!
   * \brief Options of the interior edges, from the configuration.
   */
  FORCEINLINE CFlowFluxOptions InteriorOptions(const CConfig& config) const {
    CFlowFluxOptions opt;
    opt.implicit = (config.GetKindTimeIntScheme() == EULER_IMPLICIT);
    opt.muscl = muscl;
    opt.umusclRamp = config.GetMUSCLRampValue() * config.GetNewtonKrylovRelaxation();
    return opt;
  }

  /*!
   * \brief Implementation of the base upwind flux (see CUpwindBase::ComputeFlux).
   */
  template <class Sides, class Assembly>
  FORCEINLINE void ComputeFlux(const CFlowFluxOptions& opt, const Int iFace, const Sides& sides,
                               const Assembly& assemble) const {
    const auto iPoint = sides.PointI(iFace);
    const auto jPoint = sides.PointJ(iFace);

    /*--- Primitives of the points, and reconstructed primitives (before the preaccumulation). ---*/

    const auto vectorIj = DistanceVector<N_DIM>(iPoint, sides.CoordI(), jPoint, sides.CoordJ());

    CPair<PrimVarType> v1st;
    v1st.i.all = GatherVariables<N_PRIM_VAR>(iPoint, sides.NodesI().GetPrimitive());
    v1st.j.all = GatherVariables<N_PRIM_VAR>(jPoint, sides.NodesJ().GetPrimitive());

    auto v = v1st;
    if (opt.muscl) MusclReconstruction(opt, iFace, iPoint, jPoint, sides, vectorIj, v1st, v);

    /*--- Start preaccumulation, the other inputs are registered automatically in "GatherVariables". ---*/

    AD::StartPreacc();
    for (size_t iVar = 0; iVar < N_PRIM_VAR; ++iVar) {
      for (size_t k = 0; k < CLaneTraits<Double>::SIZE; ++k) {
        AD::SetPreaccIn(Lane(v.i.all(iVar), k));
        AD::SetPreaccIn(Lane(v.j.all(iVar), k));
        AD::SetPreaccIn(Lane(v1st.i.all(iVar), k));
        AD::SetPreaccIn(Lane(v1st.j.all(iVar), k));
      }
    }
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      for (size_t k = 0; k < CLaneTraits<Double>::SIZE; ++k) AD::SetPreaccIn(Lane(vectorIj(iDim), k));
    }

    /*--- Geometric properties. ---*/

    const auto normal = GatherVariables<N_DIM>(iFace, sides.Normals());
    const auto area = Norm(normal);
    Vector<Double, N_DIM> unitNormal;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      unitNormal(iDim) = normal(iDim) / area;
    }

    /*--- Finalize in derived class (static polymorphism). ---*/

    const auto derived = static_cast<const Derived*>(this);
    Vector<Double, N_VAR> flux;
    Matrix<Double, N_VAR, N_VAR> jacI, jacJ;
    if (opt.convective) {
      derived->FinalizeFlux(flux, jacI, jacJ, opt, area, unitNormal, normal, v, iPoint, jPoint, sides);
    } else {
      ZeroFluxAndJacobians(opt.implicit, flux, jacI, jacJ);
    }

    /*--- Add the contributions from the base class (static decorator), with the primitives of the points. ---*/

    Base::ViscousTerms(iFace, iPoint, jPoint, sides, v1st, vectorIj, normal, area, unitNormal, opt, flux, jacI, jacJ);

    /*--- Stop preaccumulation. ---*/

    StopPreacc(flux);

    /*--- Update the vector and system matrix. ---*/

    assemble(iPoint, jPoint, flux, jacI, jacJ);
  }
};

/*!
 * \brief Convective projected (onto normal) flux (incompressible flow).
 */
template <class PrimVarType, size_t nDim, class Double>
FORCEINLINE Vector<Double, nDim + 2> IncInviscidProjFlux(const PrimVarType& v, const Vector<Double, nDim>& normal) {
  Vector<Double, nDim> momentum;
  for (size_t iDim = 0; iDim < nDim; ++iDim) momentum(iDim) = v.Density() * v.Velocity(iDim);
  const Double mdot = Dot(momentum, normal);

  Vector<Double, nDim + 2> flux;
  flux(0) = mdot;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    flux(iDim + 1) = 0.0;
    for (size_t jDim = 0; jDim < nDim; ++jDim) {
      Double momFlux = momentum(iDim) * v.Velocity(jDim);
      if (iDim == jDim) momFlux += v.Pressure();
      flux(iDim + 1) += momFlux * normal(jDim);
    }
  }
  flux(nDim + 1) = mdot * v.Enthalpy();
  return flux;
}

/*!
 * \brief Jacobian of the convective flux w.r.t. pressure, velocity and enthalpy (incompressible flow).
 */
template <class PrimVarType, size_t nDim, class Double>
FORCEINLINE Matrix<Double, nDim + 2, nDim + 2> IncInviscidProjJac(const PrimVarType& v, const Double& dRhodh,
                                                                  const Vector<Double, nDim>& normal,
                                                                  const su2double scale) {
  const Double& density = v.Density();
  const Double& beta2 = v.Beta2();
  const Double& enthalpy = v.Enthalpy();
  const Double projVel = Dot<nDim>(v.Velocity(), normal);

  Matrix<Double, nDim + 2, nDim + 2> jac;
  jac(0, 0) = scale * (projVel / beta2);
  for (size_t jDim = 0; jDim < nDim; ++jDim) jac(0, jDim + 1) = scale * (normal(jDim) * density);
  jac(0, nDim + 1) = scale * (dRhodh * projVel);

  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    const Double& vel = v.Velocity(iDim);
    jac(iDim + 1, 0) = scale * (normal(iDim) + vel * projVel / beta2);
    for (size_t jDim = 0; jDim < nDim; ++jDim) {
      jac(iDim + 1, jDim + 1) = scale * (normal(jDim) * density * vel);
    }
    jac(iDim + 1, iDim + 1) = scale * (density * (normal(iDim) * vel + projVel));
    jac(iDim + 1, nDim + 1) = scale * (dRhodh * vel * projVel);
  }

  jac(nDim + 1, 0) = scale * (enthalpy * projVel / beta2);
  for (size_t jDim = 0; jDim < nDim; ++jDim) jac(nDim + 1, jDim + 1) = scale * (enthalpy * normal(jDim) * density);
  jac(nDim + 1, nDim + 1) = scale * ((enthalpy * dRhodh + density) * projVel);
  return jac;
}

/*!
 * \class CIncFDSScheme
 * \ingroup ConvDiscr
 * \brief Flux difference splitting of the preconditioned (artificial compressibility) incompressible equations.
 */
template <class Decorator>
class CIncFDSScheme : public CIncUpwindBase<CIncFDSScheme<Decorator>, Decorator> {
 public:
  using Base = CIncUpwindBase<CIncFDSScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 private:
  using Base::dynamicGrid;
  using Base::energy;
  using Base::N_DIM;
  using Base::N_VAR;

  const bool variableDensity;

 public:
  /*!
   * \brief Constructor, store some constants and forward to base.
   */
  template <class... Ts>
  CIncFDSScheme(const CConfig& config, Ts&... args)
      : Base(config, args...), variableDensity(config.GetVariableDensityModel()) {}

  /*!
   * \brief Updates flux and Jacobians with the dissipation P |A_precon| dV of the preconditioned system.
   */
  template <class PrimVarType, class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const Int& iPoint, const Int& jPoint,
                                const Sides& sides) const {
    const bool implicit = opt.implicit;

    /*--- Mean variables, projected velocity, and its adjustment due to mesh motion. ---*/

    Vector<Double, N_DIM> meanVel;
    Double projVel = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      meanVel(iDim) = 0.5 * (v.i.Velocity(iDim) + v.j.Velocity(iDim));
      projVel += meanVel(iDim) * normal(iDim);
    }
    Double projGridVel = 0.0;
    if (dynamicGrid) {
      const auto gridVelI = GatherVariables<N_DIM>(iPoint, sides.GridVelI());
      const auto gridVelJ = GatherVariables<N_DIM>(jPoint, sides.GridVelJ());
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) projGridVel += 0.5 * (gridVelI(iDim) + gridVelJ(iDim)) * normal(iDim);
      projVel -= projGridVel;
    }
    const Double meanDensity = 0.5 * (v.i.Density() + v.j.Density());
    const Double meanBeta2 = 0.5 * (v.i.Beta2() + v.j.Beta2());
    const Double meanEnthalpy = 0.5 * (v.i.Enthalpy() + v.j.Enthalpy());
    const Double meanCp = 0.5 * (v.i.Cp() + v.j.Cp());
    const Double meanTemperature = 0.5 * (v.i.Temperature() + v.j.Temperature());

    /*--- Artificial sound speed based on the eigenvalues of the preconditioned system. ---*/

    const Double meanSoundSpeed = sqrt(meanBeta2 * area * area);

    /*--- Derivative of the density w.r.t. enthalpy (ideal gas law) for the preconditioning matrix. ---*/

    Double meandRhodh = 0.0, dRhodhI = 0.0, dRhodhJ = 0.0;
    if (variableDensity) {
      meandRhodh = -meanDensity / (meanTemperature * meanCp);
      dRhodhI = -v.i.Density() / (v.i.Temperature() * v.i.Cp());
      dRhodhJ = -v.j.Density() / (v.j.Temperature() * v.j.Cp());
    }

    /*--- Absolute eigenvalues of the preconditioned system. ---*/

    Vector<Double, N_VAR> lambda;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) lambda(iDim) = abs(projVel);
    lambda(N_DIM) = abs(projVel - meanSoundSpeed);
    lambda(N_DIM + 1) = abs(projVel + meanSoundSpeed);

    /*--- Preconditioning matrix of the mean variables. ---*/

    Matrix<Double, N_VAR, N_VAR> precon;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar)
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) precon(iVar, jVar) = 0.0;
    precon(0, 0) = 1.0 / meanBeta2;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      precon(iDim + 1, 0) = meanVel(iDim) / meanBeta2;
      precon(iDim + 1, iDim + 1) = meanDensity;
      precon(iDim + 1, N_DIM + 1) = meanVel(iDim) * meandRhodh;
    }
    precon(N_DIM + 1, 0) = meanEnthalpy / meanBeta2;
    precon(0, N_DIM + 1) = meandRhodh;
    precon(N_DIM + 1, N_DIM + 1) = meandRhodh * meanEnthalpy + meanDensity;

    /*--- |A_precon| = P x |Lambda| x inv(P), where P diagonalizes inv(Precon) x dF/dV, built with the unit
     * normal whose components are bounded away from zero.
     * NOTE: As in the legacy implementation, the tangential eigenvalue of the diagonal terms is doubled. ---*/

    Vector<Double, N_DIM> n;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      const Double small = abs(unitNormal(iDim)) < EPS;
      n(iDim) = small * EPS + (1 - small) * unitNormal(iDim);
    }
    const Double beta = sqrt(meanBeta2);
    const Double& lambdaM = lambda(N_DIM);
    const Double& lambdaP = lambda(N_DIM + 1);

    Matrix<Double, N_VAR, N_VAR> invPreconA;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar)
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) invPreconA(iVar, jVar) = 0.0;
    invPreconA(0, 0) = lambdaM / 2.0 + lambdaP / 2.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      invPreconA(iDim + 1, 0) = n(iDim) * (-lambdaM + lambdaP) / (2.0 * beta * meanDensity);
      invPreconA(0, iDim + 1) = beta * n(iDim) * meanDensity * (-lambdaM + lambdaP) / 2.0;
      for (size_t jDim = 0; jDim < N_DIM; ++jDim) {
        if (iDim == jDim) {
          invPreconA(iDim + 1, jDim + 1) = (lambdaM + lambdaP) * n(iDim) * n(iDim) / 2.0;
          for (size_t kDim = 0; kDim < N_DIM; ++kDim) {
            if (kDim != iDim) invPreconA(iDim + 1, jDim + 1) += 2.0 * lambda(0) * n(kDim) * n(kDim);
          }
        } else {
          invPreconA(iDim + 1, jDim + 1) = n(iDim) * n(jDim) * (-2.0 * lambda(0) + lambdaM + lambdaP) / 2.0;
        }
      }
    }
    invPreconA(N_DIM + 1, N_DIM + 1) = lambda(N_DIM - 1);

    /*--- Difference of pressure, velocity and enthalpy. ---*/

    Vector<Double, N_VAR> diffV;
    diffV(0) = v.j.Pressure() - v.i.Pressure();
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) diffV(iDim + 1) = v.j.Velocity(iDim) - v.i.Velocity(iDim);
    diffV(N_DIM + 1) = v.j.Enthalpy() - v.i.Enthalpy();

    /*--- Inviscid fluxes and Jacobians. ---*/

    const auto fluxI = IncInviscidProjFlux(v.i, normal);
    const auto fluxJ = IncInviscidProjFlux(v.j, normal);
    if (implicit) {
      jacI = IncInviscidProjJac(v.i, dRhodhI, normal, 0.5);
      jacJ = IncInviscidProjJac(v.j, dRhodhJ, normal, 0.5);
    }

    /*--- Dissipation Precon x |A_precon| x dV. ---*/

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      flux(iVar) = 0.5 * (fluxI(iVar) + fluxJ(iVar));
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        Double projModJacTensor = 0.0;
        for (size_t kVar = 0; kVar < N_VAR; ++kVar) projModJacTensor += precon(iVar, kVar) * invPreconA(kVar, jVar);
        flux(iVar) -= 0.5 * projModJacTensor * diffV(jVar);
        if (implicit) {
          jacI(iVar, jVar) += 0.5 * projModJacTensor;
          jacJ(iVar, jVar) -= 0.5 * projModJacTensor;
        }
      }
    }

    /*--- Corrections due to grid motion.
     * NOTE: As in the legacy implementation, the Jacobian correction is applied N_VAR times. ---*/

    if (dynamicGrid) {
      Vector<Double, N_VAR> uI, uJ;
      uI(0) = v.i.Density();
      uJ(0) = v.j.Density();
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        uI(iDim + 1) = v.i.Density() * v.i.Velocity(iDim);
        uJ(iDim + 1) = v.j.Density() * v.j.Velocity(iDim);
      }
      uI(N_DIM + 1) = v.i.Density() * v.i.Enthalpy();
      uJ(N_DIM + 1) = v.j.Density() * v.j.Enthalpy();

      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        flux(iVar) -= projGridVel * 0.5 * (uI(iVar) + uJ(iVar));
        if (implicit) {
          for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
            jacI(iDim + 1, iDim + 1) -= 0.5 * projGridVel * v.i.Density();
            jacJ(iDim + 1, iDim + 1) -= 0.5 * projGridVel * v.j.Density();
          }
          jacI(N_DIM + 1, N_DIM + 1) -= 0.5 * projGridVel * v.i.Density();
          jacJ(N_DIM + 1, N_DIM + 1) -= 0.5 * projGridVel * v.j.Density();
        }
      }
    }

    /*--- Without the energy equation its flux and Jacobians are zero. ---*/

    if (!energy) {
      flux(N_DIM + 1) = 0.0;
      if (implicit) {
        for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
          jacI(iVar, N_DIM + 1) = jacJ(iVar, N_DIM + 1) = 0.0;
          jacI(N_DIM + 1, iVar) = jacJ(N_DIM + 1, iVar) = 0.0;
        }
      }
    }
  }
};
