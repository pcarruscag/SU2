/*!
 * \file centered.hpp
 * \brief Centered convective schemes.
 * \author P. Gomes, F. Palacios, T. Economon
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
 * \class CCenteredBase
 * \ingroup ConvDiscr
 * \brief Base class for Centered schemes, derived classes implement
 * the dissipation term in a const "FinalizeFlux" method.
 * \note See CRoeBase for the role of Base.
 */
template<class Derived, class Base>
class CCenteredBase : public Base {
protected:
  using Base::N_DIM;
  static constexpr size_t N_VAR = CCompressibleConservatives<N_DIM>::N_VAR;
  static constexpr size_t N_PRIM_VAR = Max(Base::N_PRIM_VAR, N_DIM+5);

  const su2double gamma;
  const su2double fixFactor;
  const bool dynamicGrid;
  const su2double stretchParam = 0.3;

  /*!
   * \brief Constructor, store some constants and forward args to base.
   */
  template<class... Ts>
  CCenteredBase(const CConfig& config, Ts&... args) : Base(config, args...),
    gamma(config.GetGamma()),
    fixFactor(config.GetCentJacFixFactor()),
    dynamicGrid(config.GetDynamicGrid()) {
  }

  /*!
   * \brief Special treatment needed to fetch integer data.
   */
  template<class T, size_t N>
  FORCEINLINE static Double NumNeighbor(const simd::Array<T,N>& idx, const CGeometry& geometry) {
    Double n;
    for (size_t k=0; k<N; ++k) n[k] = geometry.nodes->GetnNeighbor(idx[k]);
    return n;
  }
  FORCEINLINE static Double NumNeighbor(unsigned long idx, const CGeometry& geometry) {
    return geometry.nodes->GetnNeighbor(idx);
  }

public:
  /*!
   * \brief Implementation of the base centered flux.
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
    const auto& solution = static_cast<const CEulerVariable&>(solution2);

    const auto iPoint = geometry.edges->GetNode(iEdge,0);
    const auto jPoint = geometry.edges->GetNode(iEdge,1);

    /*--- Geometric properties. ---*/

    const auto normal = GatherVariables<N_DIM>(iEdge, geometry.edges->GetNormal());
    const auto area = Norm(normal);
    VectorDbl<N_DIM> unitNormal;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      unitNormal(iDim) = normal(iDim) / area;
    }

    /*--- Primitive variables. ---*/

    CPair<CCompressiblePrimitives<N_DIM,N_PRIM_VAR> > v;
    v.i.all = GatherVariables<N_PRIM_VAR>(iPoint, solution.GetPrimitive());
    v.j.all = GatherVariables<N_PRIM_VAR>(jPoint, solution.GetPrimitive());

    CCompressiblePrimitives<N_DIM,N_PRIM_VAR> avgV;
    for (size_t iVar = 0; iVar < N_PRIM_VAR; ++iVar) {
      avgV.all(iVar) = 0.5 * (v.i.all(iVar) + v.j.all(iVar));
    }

    /*--- Compute conservative variables. ---*/

    CPair<CCompressibleConservatives<N_DIM> > u;
    u.i = CompressibleConservatives(v.i);
    u.j = CompressibleConservatives(v.j);

    auto avgU = CompressibleConservatives(avgV);

    VectorDbl<N_VAR> diffU;
    for (size_t iVar = 0; iVar < N_VAR-1; ++iVar) {
      diffU(iVar) = u.i.all(iVar) - u.j.all(iVar);
    }
    diffU(N_VAR-1) = v.i.Density()*v.i.Enthalpy() - v.j.Density()*v.j.Enthalpy();

    /*--- Inviscid fluxes and Jacobians. ---*/

    auto flux = InviscidProjFlux(avgV, avgU, normal);

    MatrixDbl<N_VAR> jacI, jacJ;
    if (implicit) {
      jacI = InviscidProjJac(gamma, v.i.Velocity(), u.i.Energy(), normal, 0.5);
      jacJ = InviscidProjJac(gamma, v.j.Velocity(), u.j.Energy(), normal, 0.5);
    }

    /*--- Grid motion. ---*/

    Double projGridVel = 0.0;
    if (dynamicGrid) {
      const auto& gridVel = geometry.nodes->GetGridVel();
      projGridVel = 0.5*(Dot(GatherVariables<N_DIM>(iPoint,gridVel), normal)+
                         Dot(GatherVariables<N_DIM>(jPoint,gridVel), normal));

      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        flux(iVar) -= projGridVel * avgU.all(iVar);
        if (implicit) {
          jacI(iVar,iVar) -= 0.5 * projGridVel;
          jacJ(iVar,iVar) -= 0.5 * projGridVel;
        }
      }
    }

    const Double projVel = Dot(avgV.Velocity(), normal) - projGridVel;

    /*--- Finalize in derived class (static polymorphism). ---*/

    const auto derived = static_cast<const Derived*>(this);

    derived->FinalizeFlux(flux, jacI, jacJ, implicit, area, projVel, avgV, v,
                          diffU, iPoint, jPoint, geometry, solution, unitNormal);

    /*--- Add the contributions from the base class (static decorator). ---*/

    Base::ViscousTerms(iEdge, iPoint, jPoint, avgV, v, solution2, geometry,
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
 * \class CJSTScheme
 * \ingroup ConvDiscr
 * \brief Classical JST scheme with scalar dissipation.
 */
template<class Decorator>
class CJSTScheme : public CCenteredBase<CJSTScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CJSTScheme<Decorator>,Decorator>;
  using Base::N_DIM;
  using Base::N_VAR;
  using Base::gamma;
  using Base::fixFactor;
  using Base::stretchParam;
  const su2double kappa2;
  const su2double kappa4;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CJSTScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa2ndFlow()),
    kappa4(config.GetKappa4thFlow()) {
  }

  /*!
   * \brief Updates flux and Jacobians with JST dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void FinalizeFlux(VectorDbl<N_VAR>& flux,
                                MatrixDbl<N_VAR>& jacI,
                                MatrixDbl<N_VAR>& jacJ,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& v,
                                const VectorDbl<N_VAR>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Double lambda = abs(projVel) + avgV.SpeedSound()*area;
    lambda = CorrectedSpectralRadius(iPoint, jPoint, lambda, stretchParam, solution);

    /*--- Compute dissipation coefficients. ---*/

    const auto ni = Base::NumNeighbor(iPoint, geometry);
    const auto nj = Base::NumNeighbor(jPoint, geometry);
    const Double sc2 = 3 * (ni+nj) / (ni*nj);
    const Double sc4 = 0.25*pow(sc2, 2);

    const auto si = GatherVariables(iPoint, solution.GetSensor());
    const auto sj = GatherVariables(jPoint, solution.GetSensor());
    const Double eps2 = kappa2 * 0.5*(si+sj) * sc2;
    const Double eps4 = fmax(0.0, kappa4-eps2) * sc4;

    /*--- Update flux and Jacobians with dissipation terms. ---*/

    const auto laplI = GatherVariables<N_VAR>(iPoint, solution.GetUndividedLaplacian());
    const auto laplJ = GatherVariables<N_VAR>(jPoint, solution.GetUndividedLaplacian());

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      flux(iVar) += (eps2*diffU(iVar) - eps4*(laplI(iVar)-laplJ(iVar))) * lambda;
    }

    if (implicit) {
      const Double dissipI = fixFactor * (eps2 + eps4*(ni+1)) * lambda;
      const Double dissipJ = -fixFactor * (eps2 + eps4*(nj+1)) * lambda;
      ScalarDissipationJacobian(v.i, gamma, dissipI, jacI);
      ScalarDissipationJacobian(v.j, gamma, dissipJ, jacJ);
    }
  }
};

/*!
 * \class CJSTmatScheme
 * \ingroup ConvDiscr
 * \brief JST scheme with matrix dissipation.
 */
template<class Decorator>
class CJSTmatScheme : public CCenteredBase<CJSTmatScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CJSTmatScheme<Decorator>,Decorator>;
  using Base::N_DIM;
  using Base::N_VAR;
  using Base::gamma;
  using Base::fixFactor;
  const su2double kappa2;
  const su2double kappa4;
  const su2double entropyFix;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CJSTmatScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa2ndFlow()),
    kappa4(config.GetKappa4thFlow()),
    entropyFix(config.GetEntropyFixCoeff()) {
  }

  /*!
   * \brief Updates flux and Jacobians.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void FinalizeFlux(VectorDbl<N_VAR>& flux,
                                MatrixDbl<N_VAR>& jacI,
                                MatrixDbl<N_VAR>& jacJ,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& v,
                                const VectorDbl<N_VAR>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                const VectorDbl<N_DIM>& unitNormal,
                                Ts&...) const {

    /*--- Compute scalar dissipation. ---*/

    const auto ni = Base::NumNeighbor(iPoint, geometry);
    const auto nj = Base::NumNeighbor(jPoint, geometry);
    const Double sc2 = 3 * (ni+nj) / (ni*nj);
    const Double sc4 = 0.25*pow(sc2, 2);

    const auto si = GatherVariables(iPoint, solution.GetSensor());
    const auto sj = GatherVariables(jPoint, solution.GetSensor());
    const Double eps2 = kappa2 * 0.5*(si+sj) * sc2;
    const Double eps4 = fmax(0.0, kappa4-eps2) * sc4;

    const auto laplI = GatherVariables<N_VAR>(iPoint, solution.GetUndividedLaplacian());
    const auto laplJ = GatherVariables<N_VAR>(jPoint, solution.GetUndividedLaplacian());

    VectorDbl<N_VAR> scalarDissip;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      scalarDissip(iVar) = eps2*diffU(iVar) - eps4*(laplI(iVar)-laplJ(iVar));
    }

    MatrixDbl<N_VAR> scalarJac;
    if (implicit) {
      scalarJac = Double(0.0);
      Double factor = fixFactor * (eps2 + 0.5*eps4*(ni+nj+2));
      ScalarDissipationJacobian(avgV, gamma, factor, scalarJac);
    }

    /*--- Compute matrix dissipation terms. ---*/

    const auto unitProjVel = Dot(avgV.Velocity(), unitNormal);

    auto pMat = PMatrix(gamma, avgV.Density(), avgV.Velocity(),
                        unitProjVel, avgV.SpeedSound(), unitNormal);

    auto pMatInv = PMatrixInv(gamma, avgV.Density(), avgV.Velocity(),
                              unitProjVel, avgV.SpeedSound(), unitNormal);

    /*--- Compute limited absolute eigenvalues (times area). ---*/

    VectorDbl<N_VAR> Lambda;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      Lambda(iDim) = projVel;
    }
    Lambda(N_DIM) = projVel + avgV.SpeedSound()*area;
    Lambda(N_DIM+1) = projVel - avgV.SpeedSound()*area;

    const Double maxLambda = fmax(Lambda(N_DIM), -Lambda(N_DIM+1));

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      Lambda(iVar) = fmax(abs(Lambda(iVar)), entropyFix*maxLambda);
    }

    /*--- Update flux and Jacobians with scaled dissipation terms. ---*/

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        /*--- Matrix scaling, P x |S * Lambda| x P^-1. ---*/

        Double scale = 0.0;
        for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
          scale += pMat(iVar,kVar) * Lambda(kVar) * pMatInv(kVar,jVar);
        }

        /*--- Update flux and Jacobians. ---*/

        flux(iVar) += scale * scalarDissip(jVar);

        if (implicit) {
          for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
            jacI(iVar,kVar) += scale * scalarJac(jVar,kVar);
            jacJ(iVar,kVar) -= scale * scalarJac(jVar,kVar);
          }
        }
      }
    }
  }
};

/*!
 * \class CJSTkeScheme
 * \ingroup ConvDiscr
 * \brief JST scheme without 4th order dissipation.
 */
template<class Decorator>
class CJSTkeScheme : public CCenteredBase<CJSTkeScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CJSTkeScheme<Decorator>,Decorator>;
  using Base::N_DIM;
  using Base::N_VAR;
  using Base::gamma;
  using Base::fixFactor;
  using Base::stretchParam;
  const su2double kappa2;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CJSTkeScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa2(config.GetKappa2ndFlow()) {
  }

  /*!
   * \brief Updates flux and Jacobians with 2nd order dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void FinalizeFlux(VectorDbl<N_VAR>& flux,
                                MatrixDbl<N_VAR>& jacI,
                                MatrixDbl<N_VAR>& jacJ,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& v,
                                const VectorDbl<N_VAR>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Double lambda = abs(projVel) + avgV.SpeedSound()*area;
    lambda = CorrectedSpectralRadius(iPoint, jPoint, lambda, stretchParam, solution);

    /*--- Compute dissipation coefficient. ---*/

    const auto ni = Base::NumNeighbor(iPoint, geometry);
    const auto nj = Base::NumNeighbor(jPoint, geometry);
    const Double sc2 = 3 * (ni+nj) / (ni*nj);

    const auto si = GatherVariables(iPoint, solution.GetSensor());
    const auto sj = GatherVariables(jPoint, solution.GetSensor());
    const Double dissip = kappa2 * 0.5*(si+sj) * sc2 * lambda;

    /*--- Update flux and Jacobians with dissipation term. ---*/

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      flux(iVar) += dissip * diffU(iVar);
    }

    if (implicit) {
      ScalarDissipationJacobian(v.i, gamma, fixFactor*dissip, jacI);
      ScalarDissipationJacobian(v.j, gamma, -fixFactor*dissip, jacJ);
    }
  }
};

/*!
 * \class CLaxScheme
 * \ingroup ConvDiscr
 * \brief Lax–Friedrichs 1st order scheme.
 */
template<class Decorator>
class CLaxScheme : public CCenteredBase<CLaxScheme<Decorator>,Decorator> {
private:
  using Base = CCenteredBase<CLaxScheme<Decorator>,Decorator>;
  using Base::N_DIM;
  using Base::N_VAR;
  using Base::gamma;
  using Base::fixFactor;
  using Base::stretchParam;
  const su2double kappa0;

public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template<class... Ts>
  CLaxScheme(const CConfig& config, Ts&... args) : Base(config, args...),
    kappa0(config.GetKappa1stFlow()) {
  }

  /*!
   * \brief Updates flux and Jacobians with 1st order scalar dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template<class PrimVarType, class... Ts>
  FORCEINLINE void FinalizeFlux(VectorDbl<N_VAR>& flux,
                                MatrixDbl<N_VAR>& jacI,
                                MatrixDbl<N_VAR>& jacJ,
                                const bool implicit,
                                const Double& area,
                                const Double& projVel,
                                const PrimVarType& avgV,
                                const CPair<PrimVarType>& v,
                                const VectorDbl<N_VAR>& diffU,
                                const Int& iPoint,
                                const Int& jPoint,
                                const CGeometry& geometry,
                                const CEulerVariable& solution,
                                Ts&...) const {

    Double lambda = abs(projVel) + avgV.SpeedSound()*area;
    lambda = CorrectedSpectralRadius(iPoint, jPoint, lambda, stretchParam, solution);

    /*--- Compute dissipation coefficient. ---*/

    const auto ni = Base::NumNeighbor(iPoint, geometry);
    const auto nj = Base::NumNeighbor(jPoint, geometry);
    const Double dissip = kappa0 * N_DIM * (ni+nj) / (ni*nj) * lambda;

    /*--- Update flux and Jacobians with dissipation term. ---*/

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      flux(iVar) += dissip * diffU(iVar);
    }

    if (implicit) {
      ScalarDissipationJacobian(v.i, gamma, fixFactor*dissip, jacI);
      ScalarDissipationJacobian(v.j, gamma, -fixFactor*dissip, jacJ);
    }
  }
};
