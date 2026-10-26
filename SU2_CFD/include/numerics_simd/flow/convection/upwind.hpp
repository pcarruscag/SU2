/*!
 * \file upwind.hpp
 * \brief Roe-family of convective schemes.
 * \author P. Gomes, A. Bueno, F. Palacios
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

#include "../../CNumericsSIMD.hpp"
#include "../../util.hpp"
#include "../variables.hpp"
#include "common.hpp"
#include "../../../variables/CEulerVariable.hpp"
#include "../../../../../Common/include/geometry/CGeometry.hpp"

/*!
 * \class CUpwindBase
 * \ingroup ConvDiscr
 * \brief Base class for upwind schemes, derived classes implement
 * details of the convective flux in a const "FinalizeFlux" method.
 * A base class implementing "viscousTerms" is accepted as template parameter.
 * Similarly to derived, that method should update the flux and Jacobians, but
 * whereas "FinalizeFlux" is passed data prepared by CUpwindBase, "viscousTerms"
 * takes the same input arguments as "ComputeFlux", i.e. it can fetch more
 * data from CVariable. Derived is meant to implement small details,
 * Base is meant to do heavy lifting.
 */
template<class Derived, class Base>
class CUpwindBase : public Base {
protected:
  using Base::N_DIM;
  static constexpr size_t N_VAR = CCompressibleConservatives<N_DIM>::N_VAR;
  static constexpr size_t N_PRIM_VAR_GRAD = N_DIM+4;
  static constexpr size_t N_PRIM_VAR = Max(Base::N_PRIM_VAR, N_PRIM_VAR_GRAD);

  const su2double gamma;
  const su2double gasConst;
  const bool finestGrid;
  const bool dynamicGrid;
  const bool muscl;
  const su2double umusclKappa;
  const LIMITER typeLimiter;

  /*!
   * \brief Constructor, store some constants and forward args to base.
   */
  template<class... Ts>
  CUpwindBase(const CConfig& config, unsigned iMesh, Ts&... args) : Base(config, iMesh, args...),
    gamma(config.GetGamma()),
    gasConst(config.GetGasConstantND()),
    finestGrid(iMesh == MESH_0),
    dynamicGrid(config.GetDynamicGrid()),
    muscl(finestGrid && config.GetMUSCLFlow()),
    umusclKappa(config.GetMUSCLKappaFlow()),
    typeLimiter(config.GetKindSlopeLimitFlow()) {
  }

public:
  /*!
   * \brief Implementation of the base Roe flux.
   */
  void ComputeFlux(const Int iEdge,
                   const CConfig& config,
                   const CGeometry& geometry,
                   const CVariable& solution2,
                   const UpdateType updateType,
                   const Double updateMask,
                   CSysVector<su2double>& vector,
                   SparseMatrixType& matrix,
                   su2activevector* edgeMassFluxes) const final {

    /*--- Start preaccumulation, inputs are registered
     *    automatically in "gatherVariables". ---*/
    AD::StartPreacc();

    const bool implicit = (config.GetKindTimeIntScheme() == EULER_IMPLICIT);
    const su2double umusclRamp = config.GetMUSCLRampValue() * config.GetNewtonKrylovRelaxation();
    const auto& solution = static_cast<const CEulerVariable&>(solution2);

    const auto iPoint = geometry.edges->GetNode(iEdge,0);
    const auto jPoint = geometry.edges->GetNode(iEdge,1);

    /*--- Geometric properties. ---*/

    const auto vectorIj = DistanceVector<N_DIM>(iPoint, jPoint, geometry.nodes->GetCoord());

    const auto normal = GatherVariables<N_DIM>(iEdge, geometry.edges->GetNormal());
    const auto area = Norm(normal);
    VectorDbl<N_DIM> unitNormal;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      unitNormal(iDim) = normal(iDim) / area;
    }

    /*--- Reconstructed primitives. ---*/

    CPair<CCompressiblePrimitives<N_DIM,N_PRIM_VAR> > v1st;
    v1st.i.all = GatherVariables<N_PRIM_VAR>(iPoint, solution.GetPrimitive());
    v1st.j.all = GatherVariables<N_PRIM_VAR>(jPoint, solution.GetPrimitive());

    /*--- Recompute density and enthalpy instead of reconstructing. ---*/
    Double nonPhysical;
    auto v = ReconstructPrimitives<CCompressiblePrimitives<N_DIM,N_PRIM_VAR_GRAD> >(
        iEdge, iPoint, jPoint, gamma, gasConst, muscl, umusclKappa, umusclRamp,
        typeLimiter, v1st, vectorIj, solution, nonPhysical);

    /*--- Compute conservative variables. ---*/

    CPair<CCompressibleConservatives<N_DIM> > u;
    u.i = CompressibleConservatives(v.i);
    u.j = CompressibleConservatives(v.j);

    /*--- Finalize in derived class (static polymorphism). ---*/

    const auto derived = static_cast<const Derived*>(this);
    VectorDbl<N_VAR> flux;
    MatrixDbl<N_VAR> jacI, jacJ;
    derived->FinalizeFlux(flux, jacI, jacJ, implicit, area, unitNormal, normal,
                          v, u, iPoint, jPoint, nonPhysical, solution, geometry);

    /*--- Add the contributions from the base class (static decorator). ---*/

    Base::ViscousTerms(iEdge, iPoint, jPoint, v1st, solution2, vectorIj, geometry,
                       config, area, unitNormal, implicit, flux, jacI, jacJ);

    /*--- Stop preaccumulation. ---*/

    StopPreacc(flux);

    /*--- Update the vector and system matrix. ---*/

    UpdateLinearSystem(iEdge, iPoint, jPoint, implicit, updateType,
                       updateMask, flux, jacI, jacJ, vector, matrix);

    /*--- Store the mass flux (density-equation flux) for bounded-scalar transport. ---*/

    UpdateEdgeMassFlux(iEdge, flux(0), edgeMassFluxes);
  }
};

/*!
 * \class CRoeScheme
 * \ingroup ConvDiscr
 * \brief Classical Roe scheme.
 */
template<class Decorator>
class CRoeScheme : public CUpwindBase<CRoeScheme<Decorator>, Decorator> {
private:
  using Base = CUpwindBase<CRoeScheme<Decorator>, Decorator>;
  using Base::N_DIM;
  using Base::N_VAR;
  using Base::N_PRIM_VAR_GRAD;
  using Base::N_PRIM_VAR;

  const su2double kappa;
  const su2double entropyFix;
  const EnumRoelowdiss typeDissip;
  using Base::gamma;
  using Base::gasConst;
  using Base::dynamicGrid;

public:
  /*!
   * \brief Constructor, store some constants and forward to base.
   */
  template<class... Ts>
  CRoeScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa(config.GetRoeKappa()),
    entropyFix(config.GetEntropyFixCoeff()),
    typeDissip(static_cast<EnumRoelowdiss>(config.GetKindRoeLowDiss())) {
  }

  /*!
   * \brief Updates flux and Jacobians with standard Roe dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class ConsVarType, class... Ts>
  FORCEINLINE void FinalizeFlux(VectorDbl<N_VAR>& flux,
                                MatrixDbl<N_VAR>& jacI,
                                MatrixDbl<N_VAR>& jacJ,
                                const bool implicit,
                                const Double& area,
                                const VectorDbl<N_DIM>& unitNormal,
                                const VectorDbl<N_DIM>& normal,
                                const CPair<PrimVarType>& v,
                                const CPair<ConsVarType>& u,
                                const Int& iPoint,
                                const Int& jPoint,
                                const Double& nonPhysical,
                                const CEulerVariable& solution,
                                const CGeometry& geometry,
                                Ts&...) const {
    /*--- Roe averaged variables. ---*/

    auto roeAvg = RoeAveragedVariables(gamma, v, unitNormal);

    /*--- Grid motion. ---*/

    Double projGridVel = 0.0, projVel = roeAvg.projVel;
    if (dynamicGrid) {
      const auto& gridVel = geometry.nodes->GetGridVel();
      projGridVel = 0.5*(Dot(GatherVariables<N_DIM>(iPoint,gridVel), unitNormal)+
                         Dot(GatherVariables<N_DIM>(jPoint,gridVel), unitNormal));
      projVel -= projGridVel;
    }

    /*--- Convective eigenvalues. ---*/

    VectorDbl<N_VAR> Lambda;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      Lambda(iDim) = projVel;
    }
    Lambda(N_DIM) = projVel + roeAvg.speedSound;
    Lambda(N_DIM+1) = projVel - roeAvg.speedSound;

    /*--- Apply Mavriplis' entropy correction to eigenvalues. ---*/

    Double lambdaMin = fmax(entropyFix, nonPhysical) * (abs(projVel) + roeAvg.speedSound);
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      Lambda(iVar) = fmax(abs(Lambda(iVar)), lambdaMin);
    }

    /*--- Inviscid fluxes and Jacobians. ---*/

    auto fluxI = InviscidProjFlux(v.i, u.i, normal);
    auto fluxJ = InviscidProjFlux(v.j, u.j, normal);

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      flux(iVar) = 0.5 * (fluxI(iVar) + fluxJ(iVar));
    }
    if (implicit) {
      jacI = InviscidProjJac(gamma, v.i.Velocity(), u.i.Energy(), normal, kappa);
      jacJ = InviscidProjJac(gamma, v.j.Velocity(), u.j.Energy(), normal, kappa);
    }

    /*--- Correct for grid motion. ---*/

    if (dynamicGrid) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        Double dFdU = projGridVel * area * 0.5;
        flux(iVar) -= dFdU * (u.i.all(iVar) + u.j.all(iVar));

        if (implicit) {
          jacI(iVar,iVar) -= dFdU;
          jacJ(iVar,iVar) -= dFdU;
        }
      }
    }

    /*--- P tensor. ---*/

    auto pMat = PMatrix(gamma, roeAvg.density, roeAvg.velocity,
                        roeAvg.projVel, roeAvg.speedSound, unitNormal);

    /*--- Inverse P tensor. ---*/

    auto pMatInv = PMatrixInv(gamma, roeAvg.density, roeAvg.velocity,
                              roeAvg.projVel, roeAvg.speedSound, unitNormal);

    /*--- Diference between conservative variables at jPoint and iPoint. ---*/

    VectorDbl<N_VAR> deltaU;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      deltaU(iVar) = u.j.all(iVar) - u.i.all(iVar);
    }

    /*--- Dissipation terms. ---*/

    Double dissipation = RoeDissipation(iPoint, jPoint, typeDissip, solution);

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        /*--- Compute |projModJacTensor| = P x |Lambda| x P^-1. ---*/

        Double projModJacTensor = 0.0;
        for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
          projModJacTensor += pMat(iVar,kVar) * Lambda(kVar) * pMatInv(kVar,jVar);
        }

        Double dDdU = projModJacTensor * (1-kappa) * area * dissipation;

        /*--- Update flux and Jacobians. ---*/

        flux(iVar) -= dDdU * deltaU(jVar);

        if (implicit) {
          jacI(iVar,jVar) += dDdU;
          jacJ(iVar,jVar) -= dDdU;
        }
      }
    }
  }
};

/*!
 * \class CMSWScheme
 * \ingroup ConvDiscr
 * \brief MSW scheme with switch to SW based on a pressure sensor.
 */
template<class Decorator>
class CMSWScheme : public CUpwindBase<CMSWScheme<Decorator>, Decorator> {
protected:
  using Base = CUpwindBase<CMSWScheme<Decorator>, Decorator>;
  using Base::N_DIM;
  using Base::N_VAR;
  using Base::N_PRIM_VAR_GRAD;
  using Base::N_PRIM_VAR;

  const su2double alpha;
  using Base::gamma;
  using Base::gasConst;
  using Base::dynamicGrid;

public:
  /*!
   * \brief Constructor, store some constants and forward args to base.
   */
  template<class... Ts>
  CMSWScheme(const CConfig& config, unsigned iMesh, Ts&... args) : Base(config, iMesh, args...),
    alpha(config.GetMSWAlpha()) {
  }

  /*!
   * \brief Implementation of the flux.
   */
  template<class PrimVarType, class ConsVarType, class... Ts>
  FORCEINLINE void FinalizeFlux(VectorDbl<N_VAR>& flux,
                                MatrixDbl<N_VAR>& jacI,
                                MatrixDbl<N_VAR>& jacJ,
                                const bool implicit,
                                const Double& area,
                                const VectorDbl<N_DIM>& unitNormal,
                                const VectorDbl<N_DIM>& normal,
                                const CPair<PrimVarType>& v,
                                const CPair<ConsVarType>& capU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const Double& nonPhysical,
                                const CEulerVariable& solution,
                                const CGeometry& geometry,
                                Ts&...) const {

    /*--- Weighted states for flux-vector spliting (see the non-SIMD version in fvs.cpp for notes). ---*/

    const auto si = GatherVariables(iPoint, solution.GetSensor());
    const auto sj = GatherVariables(jPoint, solution.GetSensor());

    const Double dp = fmax(si, sj) - alpha * 0.06;
    const Double w = 0.25 * (1 - sign(dp) * (1 - exp(-100 * abs(dp)))) * (1 - nonPhysical);
    const Double onemw = 1 - w;

    CPair<CCompressiblePrimitives<N_DIM, N_PRIM_VAR_GRAD>> vweighted;
    for (size_t iVar = 0; iVar < N_PRIM_VAR_GRAD; ++iVar) {
      vweighted.i.all(iVar) = onemw * v.i.all(iVar) + w * v.j.all(iVar);
      vweighted.j.all(iVar) = onemw * v.j.all(iVar) + w * v.i.all(iVar);
    }
    const Double soundSpeedI = sqrt(gamma * gasConst * vweighted.i.Temperature());
    const Double soundSpeedJ = sqrt(gamma * gasConst * vweighted.j.Temperature());

    Double projGridVelI = 0.0, projGridVelJ = 0.0;
    if (dynamicGrid) {
      const auto& gridVel = geometry.nodes->GetGridVel();
      const Double vnI = Dot(GatherVariables<N_DIM>(iPoint, gridVel), unitNormal);
      const Double vnJ = Dot(GatherVariables<N_DIM>(jPoint, gridVel), unitNormal);
      projGridVelI = onemw * vnI + w * vnJ;
      projGridVelJ = onemw * vnJ + w * vnI;
    }
    Double projVelI = Dot(vweighted.i.Velocity(), unitNormal) - projGridVelI;
    Double projVelJ = Dot(vweighted.j.Velocity(), unitNormal) - projGridVelJ;

    /*--- Lambda+ ---*/

    VectorDbl<N_VAR> Lambda;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      Lambda(iDim) = fmax(projVelI, 0);
    }
    Lambda(N_DIM) = fmax(projVelI + soundSpeedI, 0);
    Lambda(N_DIM+1) = fmax(projVelI - soundSpeedI, 0);

    auto pMat = PMatrix(gamma, vweighted.i.Density(), vweighted.i.Velocity(),
                        projVelI, soundSpeedI, unitNormal);
    auto pMatInv = PMatrixInv(gamma, vweighted.i.Density(), vweighted.i.Velocity(),
                              projVelI, soundSpeedI, unitNormal);

    auto updateFlux = [&](const auto& u, auto& jac) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
          /*--- Compute |projModJacTensor| = P x |Lambda| x P^-1. ---*/

          Double projModJacTensor = 0.0;
          for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
            projModJacTensor += pMat(iVar,kVar) * Lambda(kVar) * pMatInv(kVar,jVar);
          }
          Double dFdU = projModJacTensor * area;

          flux(iVar) += dFdU * u(jVar);
          jac(iVar, jVar) = dFdU;
        }
      }
    };
    updateFlux(capU.i.all, jacI);

    /*--- Lambda- ---*/

    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      Lambda(iDim) = fmin(projVelJ, 0);
    }
    Lambda(N_DIM) = fmin(projVelJ + soundSpeedJ, 0);
    Lambda(N_DIM+1) = fmin(projVelJ - soundSpeedJ, 0);

    pMat = PMatrix(gamma, vweighted.j.Density(), vweighted.j.Velocity(),
                   projVelJ, soundSpeedJ, unitNormal);
    pMatInv = PMatrixInv(gamma, vweighted.j.Density(), vweighted.j.Velocity(),
                         projVelJ, soundSpeedJ, unitNormal);
    updateFlux(capU.j.all, jacJ);
  }
};
