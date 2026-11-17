/*!
 * \file viscous_fluxes.hpp
 * \brief Decorator classes for computation of viscous fluxes.
 * \author P. Gomes, C. Pederson, A. Bueno, F. Palacios, T. Economon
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
#include "../variables.hpp"
#include "../sides.hpp"
#include "common.hpp"

/*!
 * \class CNoViscousFlux
 * \ingroup ViscDiscr
 * \brief Numerics classes that accept a compile-time decorator should use this
 * class template as a "do-nothing" decorator when they are not being decorated.
 * Compile-time decoration works by specifying the base class as a template parameter.
 * Then the class being decorated should call a method of its base class to add some
 * contribution to the flux/source and Jacobians just before writting the results to
 * CSysVector and CSysMatrix. The mechanism can be used to chain any number of classes
 * at compile-time, but its main purpose is to combine convective and viscous fluxes
 * in the most (nearly) efficient way.
 * The decorator also defines the type of the values (Double) and indices (Int) of the
 * kernel, a SIMD array to process several edges at once, or a scalar to process one.
 */
template <size_t NDIM, class Double_>
class CNoViscousFlux {
 public:
  using Double = Double_;
  using Int = typename CLaneTraits<Double>::Int;
  using Scalar = CNoViscousFlux<NDIM, su2double>; /*!< \brief For schemes that compute one edge at a time. */

 protected:
  static constexpr size_t N_DIM = NDIM;
  static constexpr size_t N_PRIM_VAR = 0;

  template <class... Ts>
  CNoViscousFlux(Ts&...) {}

  /*!
   * \brief Empty method, real decorators should take as arguments whatever
   * the decorated class can pass them to avoid expensive data accesses.
   */
  template <class... Ts>
  void ViscousTerms(Ts&&...) const {}
};

/*!
 * \class CCompressibleViscousFluxBase
 * \ingroup ViscDiscr
 * \brief Decorator class to add viscous fluxes (compressible flow).
 */
template <size_t NDIM, class Derived, class Double_>
class CCompressibleViscousFluxBase {
 public:
  using Double = Double_;
  using Int = typename CLaneTraits<Double>::Int;

 protected:
  static constexpr size_t N_DIM = NDIM;
  static constexpr size_t N_PRIM_VAR_GRAD = N_DIM + 1;

  const su2double gamma;
  const su2double gasConst;
  const su2double prandtlTurb;
  const bool correct;
  const bool useSAQCR;
  const bool wallFun;
  const bool uq;
  const bool uqPermute;
  const size_t uqEigvalComp;
  const su2double uqDeltaB;
  const su2double uqUrlx;

  const CVariable* turbVars;

  /*!
   * \brief Constructor, initialize constants and booleans.
   */
  template <class... Ts>
  CCompressibleViscousFluxBase(const CConfig& config, int iMesh, const CVariable* valTurbVars, Ts&...)
      : gamma(config.GetGamma()),
        gasConst(config.GetGasConstantND()),
        prandtlTurb(config.GetPrandtlTurb()),
        correct(iMesh == MESH_0),
        useSAQCR(config.GetSAParsedOptions().qcr2000),
        wallFun(config.GetWallFunctions()),
        uq(config.GetSSTParsedOptions().uq),
        uqPermute(config.GetUQPermute()),
        uqEigvalComp(config.GetEigValComp()),
        uqDeltaB(config.GetUQDeltaB()),
        uqUrlx(config.GetUQURLX()),
        turbVars(valTurbVars) {}

  /*!
   * \brief Add viscous contributions to flux and jacobians.
   */
  template <class Sides, class PrimVarType, size_t nVar>
  FORCEINLINE void ViscousTerms(const Int& iEdge, const Int& iPoint, const Int& jPoint, const Sides& sides,
                                const PrimVarType& avgV, const CPair<PrimVarType>& v,
                                const Vector<Double, N_DIM>& vectorIj, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const CFlowFluxOptions& opt,
                                Vector<Double, nVar>& flux, Matrix<Double, nVar, nVar>& jacI,
                                Matrix<Double, nVar, nVar>& jacJ) const {
    static_assert(PrimVarType::N_VAR <= Derived::N_PRIM_VAR);

    if (!opt.viscous) return;

    /*--- Pointer on which to call the "compile-time virtual" methods. ---*/

    const auto derived = static_cast<const Derived*>(this);

    const auto& solI = NSNodes(sides.NodesI());
    const auto& solJ = NSNodes(sides.NodesJ());

    /*--- Compute distance and handle zero without "ifs" by making it large. ---*/

    auto dist2Ij = SquaredNorm(vectorIj);
    Double mask = dist2Ij < EPS * EPS;
    dist2Ij += mask / (EPS * EPS);

    /*--- Compute the corrected mean gradient. ---*/

    auto avgGrad = AverageGradient<N_PRIM_VAR_GRAD, N_DIM>(iPoint, solI.GetGradientPrimitive(), jPoint,
                                                           solJ.GetGradientPrimitive());
    if (correct && opt.correctGradient) CorrectGradient(v, vectorIj, dist2Ij, avgGrad);

    /*--- Stress and heat flux tensors. ---*/

    const Double eddyVisc = uq ? Double(0.0) : avgV.EddyVisc();
    auto tau = StressTensor(avgV.LaminarVisc() + eddyVisc, avgGrad);
    if (useSAQCR) AddQCR(avgGrad, tau, eddyVisc / (avgV.LaminarVisc() + eddyVisc));
    if (uq) {
      Double turbKe = 0.5 * (GatherVariables(iPoint, turbVars->GetSolution()) +
                             GatherVariables(jPoint, sides.ContainerJ(turbVars->GetSolution())));
      AddPerturbedRSM(avgV, avgGrad, turbKe, tau, uqEigvalComp, uqPermute, uqDeltaB, uqUrlx);
    }

    if (wallFun) AddTauWall(iPoint, solI.GetTauWall(), jPoint, solJ.GetTauWall(), unitNormal, tau);

    Double cond = derived->thermalConductivity(avgV);
    Vector<Double, N_DIM> heatFlux;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      heatFlux(iDim) = cond * avgGrad(0, iDim);
    }

    /*--- Projected flux. ---*/

    auto viscFlux = ViscousFlux<nVar>(avgV, tau, heatFlux, unitNormal);
    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      viscFlux(iVar) *= area;
      flux(iVar) -= viscFlux(iVar);
    }

    if (!opt.implicit) return;

    /*--- Flux Jacobians. ---*/

    Double distIj = sqrt(dist2Ij);
    auto dtau = StressTensorJacobian<nVar>(avgV, unitNormal, distIj);

    /*--- Energy flux Jacobian. ---*/
    auto dEdU = derived->energyJacobian(avgV, dtau, cond, area, distIj, iPoint, jPoint, sides);

    /*--- Update momentum and energy terms ("symmetric" part). ---*/
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      for (size_t iVar = 0; iVar < nVar; ++iVar) {
        jacI(iDim + 1, iVar) -= area * dtau(iDim, iVar);
        jacJ(iDim + 1, iVar) += area * dtau(iDim, iVar);
      }
    }
    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      jacI(N_DIM + 1, iVar) += dEdU(iVar);
      jacJ(N_DIM + 1, iVar) -= dEdU(iVar);
    }
    /*--- "Non-symmetric" energy terms. ---*/
    Double proj = Dot<N_DIM>(&viscFlux(1), avgV.Velocity());
    Double halfOnRho = 0.5 / avgV.Density();
    jacI(N_DIM + 1, 0) += halfOnRho * proj;
    jacJ(N_DIM + 1, 0) += halfOnRho * proj;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      jacI(N_DIM + 1, iDim + 1) -= halfOnRho * viscFlux(iDim + 1);
      jacJ(N_DIM + 1, iDim + 1) -= halfOnRho * viscFlux(iDim + 1);
    }
  }

  /*!
   * \overload Average primitives if not provided yet.
   */
  template <class Sides, class PrimVarType, class... Ts>
  FORCEINLINE void ViscousTerms(const Int& iEdge, const Int& iPoint, const Int& jPoint, const Sides& sides,
                                const CPair<PrimVarType>& v, Ts&... args) const {
    PrimVarType avgV;
    for (size_t iVar = 0; iVar < PrimVarType::N_VAR; ++iVar) {
      avgV.all(iVar) = 0.5 * (v.i.all(iVar) + v.j.all(iVar));
    }

    /*--- Continue calculation. ---*/
    ViscousTerms(iEdge, iPoint, jPoint, sides, avgV, v, args...);
  }

  /*!
   * \overload Compute the i-j vector if not provided yet (nullptr in its place), the
   * inviscid decorator does not use it, so the caller does not compute it in general.
   */
  template <class Sides, class PrimVarType, class... Ts>
  FORCEINLINE void ViscousTerms(const Int& iEdge, const Int& iPoint, const Int& jPoint, const Sides& sides,
                                const PrimVarType& avgV, const CPair<PrimVarType>& v, std::nullptr_t,
                                Ts&... args) const {
    const auto vectorIj = DistanceVector<N_DIM>(iPoint, sides.CoordI(), jPoint, sides.CoordJ());

    /*--- Continue calculation. ---*/
    ViscousTerms(iEdge, iPoint, jPoint, sides, avgV, v, vectorIj, args...);
  }
};

/*!
 * \class CCompressibleViscousFlux
 * \ingroup ViscDiscr
 * \brief Decorator class to add viscous fluxes (compressible flow, ideal gas).
 */
template <size_t NDIM, class Double_>
class CCompressibleViscousFlux
    : public CCompressibleViscousFluxBase<NDIM, CCompressibleViscousFlux<NDIM, Double_>, Double_> {
 public:
  static constexpr size_t N_PRIM_VAR = NDIM + 9;
  using Base = CCompressibleViscousFluxBase<NDIM, CCompressibleViscousFlux<NDIM, Double_>, Double_>;
  using Double = typename Base::Double;
  using Scalar = CCompressibleViscousFlux<NDIM, su2double>;
  using Base::gamma;
  using Base::gasConst;
  using Base::prandtlTurb;

  /*!
   * \brief Constructor, initialize constants and booleans.
   */
  template <class... Ts>
  CCompressibleViscousFlux(Ts&... args) : Base(args...) {}

  /*!
   * \brief Compute the thermal conductivity.
   */
  template <class PrimitiveType>
  FORCEINLINE Double thermalConductivity(const PrimitiveType& v) const {
    return v.ThermalCond() + v.Cp() * v.EddyVisc() / prandtlTurb;
  }

  /*!
   * \brief Compute Jacobian of the energy flux, except the part due to the work of viscous forces.
   */
  template <size_t nVar, size_t nDim, class PrimitiveType, class... Ts>
  FORCEINLINE Vector<Double, nVar> energyJacobian(const PrimitiveType& v, const Matrix<Double, nDim, nVar>& dtau,
                                                  const Double& thermalCond, const Double& area, const Double& distIj,
                                                  Ts&... args) const {
    Double vel2 = 0.5 * SquaredNorm<nDim>(v.Velocity());
    Double phi = (gamma - 1) / v.Density();
    Double rdTdrho = phi * vel2 - v.Pressure() / pow(v.Density(), 2);
    Double condOnRd = thermalCond / (gasConst * distIj);
    Double contraction = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      contraction += dtau(iDim, 0) * v.Velocity(iDim);
    }
    Vector<Double, nVar> dEdU;
    dEdU(0) = area * (condOnRd * rdTdrho - contraction);
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      dEdU(iDim + 1) = area * (dtau(iDim, 0) - condOnRd * phi * v.Velocity(iDim));
    }
    dEdU(nDim + 1) = area * condOnRd * phi;

    return dEdU;
  }
};

/*!
 * \class CGeneralCompressibleViscousFlux
 * \ingroup ViscDiscr
 * \brief Decorator class to add viscous fluxes (compressible flow, real gas).
 */
template <size_t NDIM, class Double_>
class CGeneralCompressibleViscousFlux
    : public CCompressibleViscousFluxBase<NDIM, CGeneralCompressibleViscousFlux<NDIM, Double_>, Double_> {
 public:
  static constexpr size_t N_PRIM_VAR = NDIM + 9;
  static constexpr size_t N_SEC_VAR = 4;
  using Base = CCompressibleViscousFluxBase<NDIM, CGeneralCompressibleViscousFlux<NDIM, Double_>, Double_>;
  using Double = typename Base::Double;
  using Scalar = CGeneralCompressibleViscousFlux<NDIM, su2double>;
  using Int = typename Base::Int;
  using Base::prandtlTurb;

  /*!
   * \brief Constructor, initialize constants and booleans.
   */
  template <class... Ts>
  CGeneralCompressibleViscousFlux(Ts&... args) : Base(args...) {}

  /*!
   * \brief Compute the thermal conductivity.
   */
  template <class PrimitiveType>
  FORCEINLINE Double thermalConductivity(const PrimitiveType& v) const {
    return v.ThermalCond() + v.Cp() * v.EddyVisc() / prandtlTurb;
  }

  /*!
   * \brief Compute Jacobian of the energy flux, except the part due to the work of viscous forces.
   */
  template <size_t nVar, size_t nDim, class PrimitiveType, class Sides>
  FORCEINLINE Vector<Double, nVar> energyJacobian(const PrimitiveType& v, const Matrix<Double, nDim, nVar>& dtau,
                                                  const Double& thermalCond, const Double& area, const Double& distIj,
                                                  const Int& iPoint, const Int& jPoint, const Sides& sides) const {
    Double vel2 = SquaredNorm<nDim>(v.Velocity());
    Double contraction = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      contraction += dtau(iDim, 0) * v.Velocity(iDim);
    }

    auto secVarI = GatherVariables<N_SEC_VAR>(iPoint, sides.NodesI().GetSecondary());
    auto secVarJ = GatherVariables<N_SEC_VAR>(jPoint, sides.NodesJ().GetSecondary());

    Double dTdrhoE = 0.5 * (secVarI(2) + secVarJ(2));
    Double dTdeRho = 0.5 * (secVarI(3) + secVarJ(3)) / v.Density();

    Double condOnDist = thermalCond / distIj;
    Double dTdrho = dTdrhoE + dTdeRho * (vel2 - v.Enthalpy() + v.Pressure() / v.Density());

    Vector<Double, nVar> dEdU;
    dEdU(0) = area * (condOnDist * dTdrho - contraction);
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      dEdU(iDim + 1) = area * (dtau(iDim, 0) - condOnDist * dTdeRho * v.Velocity(iDim));
    }
    dEdU(nDim + 1) = area * condOnDist * dTdeRho;

    return dEdU;
  }
};
