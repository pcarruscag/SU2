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

#include "../../../numerics/util.hpp"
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
template <class Derived, class Base>
class CUpwindBase : public Base {
 public:
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 protected:
  using Base::N_DIM;
  static constexpr size_t N_VAR = CCompressibleConservatives<N_DIM, Double>::N_VAR;
  static constexpr size_t N_PRIM_VAR_GRAD = N_DIM + 4;
  static constexpr size_t N_PRIM_VAR = Max(Base::N_PRIM_VAR, N_PRIM_VAR_GRAD);

  const su2double gamma;
  const su2double gasConst;
  const bool finestGrid;
  const bool dynamicGrid;
  const bool muscl;
  const bool lowMachCorr;
  const su2double umusclKappa;
  const LIMITER typeLimiter;

  /*!
   * \brief Constructor, store some constants and forward args to base.
   */
  template <class... Ts>
  CUpwindBase(const CConfig& config, unsigned iMesh, Ts&... args)
      : Base(config, iMesh, args...),
        gamma(config.GetGamma()),
        gasConst(config.GetGasConstantND()),
        finestGrid(iMesh == MESH_0),
        dynamicGrid(config.GetDynamicGrid()),
        muscl(finestGrid && config.GetMUSCLFlow()),
        lowMachCorr(config.LowMachCorrection()),
        umusclKappa(config.GetMUSCLKappaFlow()),
        typeLimiter(config.GetKindSlopeLimitFlow()) {}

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
   * \brief Implementation of the base upwind flux (see CNumericsSIMD::ComputeFlux).
   * \param[in] opt - Options of the flux.
   * \param[in] iFace - Edge, or boundary vertex, used to index the normals and the non-physical edge counter.
   * \param[in] sides - The points of the face, their data, and the normals (see sides.hpp).
   * \param[in] assemble - Called as assemble(iPoint, jPoint, flux, jacI, jacJ) to update the linear system.
   */
  template <class Sides, class Assembly>
  FORCEINLINE void ComputeFlux(const CFlowFluxOptions& opt, const Int iFace, const Sides& sides,
                               const Assembly& assemble) const {
    /*--- Start preaccumulation, inputs are registered
     *    automatically in "gatherVariables". ---*/
    AD::StartPreacc();

    const auto iPoint = sides.PointI(iFace);
    const auto jPoint = sides.PointJ(iFace);

    /*--- Geometric properties. ---*/

    const auto vectorIj = DistanceVector<N_DIM>(iPoint, sides.CoordI(), jPoint, sides.CoordJ());

    const auto normal = GatherVariables<N_DIM>(iFace, sides.Normals());
    const auto area = Norm(normal);
    Vector<Double, N_DIM> unitNormal;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      unitNormal(iDim) = normal(iDim) / area;
    }

    /*--- Reconstructed primitives. ---*/

    CPair<CCompressiblePrimitives<N_DIM, N_PRIM_VAR, Double>> v1st;
    v1st.i.all = GatherVariables<N_PRIM_VAR>(iPoint, sides.NodesI().GetPrimitive());
    v1st.j.all = GatherVariables<N_PRIM_VAR>(jPoint, sides.NodesJ().GetPrimitive());

    /*--- Recompute density and enthalpy instead of reconstructing. ---*/
    Double nonPhysical;
    auto v = ReconstructPrimitives<CCompressiblePrimitives<N_DIM, N_PRIM_VAR_GRAD, Double>>(
        iFace, iPoint, jPoint, sides, gamma, gasConst, opt.muscl, lowMachCorr, umusclKappa, opt.umusclRamp, typeLimiter,
        v1st, vectorIj, nonPhysical);

    /*--- Compute conservative variables. ---*/

    CPair<CCompressibleConservatives<N_DIM, Double>> u;
    u.i = CompressibleConservatives(v.i);
    u.j = CompressibleConservatives(v.j);

    /*--- Finalize in derived class (static polymorphism). ---*/

    const auto derived = static_cast<const Derived*>(this);
    Vector<Double, N_VAR> flux;
    Matrix<Double, N_VAR, N_VAR> jacI, jacJ;
    if (opt.convective) {
      derived->FinalizeFlux(flux, jacI, jacJ, opt, area, unitNormal, normal, v, u, iPoint, jPoint, sides, nonPhysical);
    } else {
      ZeroFluxAndJacobians(opt.implicit, flux, jacI, jacJ);
    }

    /*--- Add the contributions from the base class (static decorator). ---*/

    Base::ViscousTerms(iFace, iPoint, jPoint, sides, v1st, vectorIj, area, unitNormal, opt, flux, jacI, jacJ);

    /*--- Stop preaccumulation. ---*/

    StopPreacc(flux);

    /*--- Update the vector and system matrix. ---*/

    assemble(iPoint, jPoint, flux, jacI, jacJ);
  }
};

/*!
 * \class CRoeScheme
 * \ingroup ConvDiscr
 * \brief Classical Roe scheme, and its low-Mach variants L2Roe (Oswald et al., IJNMF 2015) and LMRoe
 * (Rieper, JCP 2011), which use the dissipation of the classical scheme in the Jacobians.
 */
template <class Decorator>
class CRoeScheme : public CUpwindBase<CRoeScheme<Decorator>, Decorator> {
 public:
  using Base = CUpwindBase<CRoeScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 private:
  using Base::N_DIM;
  using Base::N_PRIM_VAR;
  using Base::N_PRIM_VAR_GRAD;
  using Base::N_VAR;

  const su2double kappa;
  const su2double entropyFix;
  const EnumRoelowdiss typeDissip;
  const UPWIND variant;
  using Base::dynamicGrid;
  using Base::gamma;
  using Base::gasConst;

 public:
  /*!
   * \brief Constructor, store some constants and forward to base.
   */
  template <class... Ts>
  CRoeScheme(const CConfig& config, Ts&... args)
      : Base(config, args...),
        kappa(config.GetRoeKappa()),
        entropyFix(config.GetEntropyFixCoeff()),
        typeDissip(RoeVariant(config) == UPWIND::ROE ? static_cast<EnumRoelowdiss>(config.GetKindRoeLowDiss())
                                                     : NO_ROELOWDISS),
        variant(RoeVariant(config)) {}

  /*!
   * \brief The variant of the configuration, the boundaries of centered schemes use the classical scheme.
   */
  static UPWIND RoeVariant(const CConfig& config) {
    return config.GetKindConvNumSchemeFlow() == SPACE_UPWIND ? config.GetKindUpwindFlow() : UPWIND::ROE;
  }

  /*!
   * \brief Updates flux and Jacobians with standard Roe dissipation.
   * \note "Ts" is here just in case other schemes in the family need extra args.
   */
  template <class PrimVarType, class ConsVarType, class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const CPair<ConsVarType>& u, const Int& iPoint,
                                const Int& jPoint, const Sides& sides, const Double& nonPhysical) const {
    const bool implicit = opt.implicit;
    /*--- Roe averaged variables. ---*/

    auto roeAvg = RoeAveragedVariables(gamma, v, unitNormal);

    /*--- Grid motion. ---*/

    Double projGridVel = 0.0, projVel = roeAvg.projVel;
    if (dynamicGrid) {
      projGridVel = 0.5 * (Dot(GatherVariables<N_DIM>(iPoint, sides.GridVelI()), unitNormal) +
                           Dot(GatherVariables<N_DIM>(jPoint, sides.GridVelJ()), unitNormal));
      projVel -= projGridVel;
    }

    /*--- Convective eigenvalues. ---*/

    Vector<Double, N_VAR> Lambda;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      Lambda(iDim) = projVel;
    }
    Lambda(N_DIM) = projVel + roeAvg.speedSound;
    Lambda(N_DIM + 1) = projVel - roeAvg.speedSound;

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
          jacI(iVar, iVar) -= dFdU;
          jacJ(iVar, iVar) -= dFdU;
        }
      }
    }

    /*--- P tensor. ---*/

    auto pMat = PMatrix(gamma, roeAvg.density, roeAvg.velocity, roeAvg.projVel, roeAvg.speedSound, unitNormal);

    /*--- Inverse P tensor. ---*/

    auto pMatInv = PMatrixInv(gamma, roeAvg.density, roeAvg.velocity, roeAvg.projVel, roeAvg.speedSound, unitNormal);

    /*--- Diference between conservative variables at jPoint and iPoint. ---*/

    Vector<Double, N_VAR> deltaU;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      deltaU(iVar) = u.j.all(iVar) - u.i.all(iVar);
    }

    /*--- Dissipation terms. ---*/

    if (variant != UPWIND::ROE) {
      /*--- The low-Mach variants compute the dissipation from the scaled wave amplitudes,
       * their Jacobians are those of the classical scheme. ---*/
      const auto deltaWave = LowMachWaveAmplitudes(v, roeAvg, unitNormal);

      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
          flux(iVar) -= (1 - kappa) * area * pMat(iVar, kVar) * Lambda(kVar) * deltaWave(kVar);
        }
      }
      if (!implicit) return;

      /*--- Zeroing the jump keeps the loop below identical for the classical scheme, so that its
       * floating point results are not affected by the low-Mach variants. ---*/
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) deltaU(iVar) = 0.0;
    }

    Double dissipation = RoeDissipation(iPoint, jPoint, sides, opt.lowDissipation ? typeDissip : NO_ROELOWDISS);

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        /*--- Compute |projModJacTensor| = P x |Lambda| x P^-1. ---*/

        Double projModJacTensor = 0.0;
        for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
          projModJacTensor += pMat(iVar, kVar) * Lambda(kVar) * pMatInv(kVar, jVar);
        }

        Double dDdU = projModJacTensor * (1 - kappa) * area * dissipation;

        /*--- Update flux and Jacobians. ---*/

        flux(iVar) -= dDdU * deltaU(jVar);

        if (implicit) {
          jacI(iVar, jVar) += dDdU;
          jacJ(iVar, jVar) -= dDdU;
        }
      }
    }
  }

 private:
  /*!
   * \brief Wave amplitudes of the L2Roe and LMRoe schemes, the jump in normal velocity (and for L2Roe also the jump
   * in tangential velocity) is scaled by the local Mach number (clamped to [0.05, 1]).
   */
  template <class PrimVarType, class RoeVarType>
  FORCEINLINE Vector<Double, N_VAR> LowMachWaveAmplitudes(const CPair<PrimVarType>& v, const RoeVarType& roeAvg,
                                                          const Vector<Double, N_DIM>& unitNormal) const {
    const Double machI = sqrt(SquaredNorm<N_DIM>(v.i.Velocity()) / abs(v.i.Pressure() * gamma / v.i.Density()));
    const Double machJ = sqrt(SquaredNorm<N_DIM>(v.j.Velocity()) / abs(v.j.Pressure() * gamma / v.j.Density()));
    const Double zeta = fmax(0.05, fmin(fmax(machI, machJ), 1.0));
    const Double zetaTangent = (variant == UPWIND::L2ROE) ? zeta : Double(1.0);

    Vector<Double, N_DIM> deltaVel;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      deltaVel(iDim) = v.j.Velocity(iDim) - v.i.Velocity(iDim);
    }
    const Double projDeltaVel = zeta * Dot(deltaVel, unitNormal);
    const Double deltaP = v.j.Pressure() - v.i.Pressure();
    const Double deltaRho = v.j.Density() - v.i.Density();
    const Double pressureWave = deltaP / (roeAvg.density * roeAvg.speedSound);

    /*--- Entropy and shear waves, in 3D the first 3 columns of P combine them (weighted by the normal). ---*/
    Vector<Double, N_VAR> deltaWave;
    const Double entropyWave = deltaRho - deltaP / pow(roeAvg.speedSound, 2);
    if constexpr (N_DIM == 2) {
      deltaWave(0) = entropyWave;
      deltaWave(1) = (unitNormal(1) * deltaVel(0) - unitNormal(0) * deltaVel(1)) * zetaTangent;
    } else {
      deltaWave(0) =
          unitNormal(0) * entropyWave + (unitNormal(2) * deltaVel(1) - unitNormal(1) * deltaVel(2)) * zetaTangent;
      deltaWave(1) =
          unitNormal(1) * entropyWave + (unitNormal(0) * deltaVel(2) - unitNormal(2) * deltaVel(0)) * zetaTangent;
      deltaWave(2) =
          unitNormal(2) * entropyWave + (unitNormal(1) * deltaVel(0) - unitNormal(0) * deltaVel(1)) * zetaTangent;
    }
    deltaWave(N_DIM) = projDeltaVel + pressureWave;
    deltaWave(N_DIM + 1) = -projDeltaVel + pressureWave;
    return deltaWave;
  }
};

/*!
 * \class CMSWScheme
 * \ingroup ConvDiscr
 * \brief MSW scheme with switch to SW based on a pressure sensor.
 */
template <class Decorator>
class CMSWScheme : public CUpwindBase<CMSWScheme<Decorator>, Decorator> {
 public:
  using Base = CUpwindBase<CMSWScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 protected:
  using Base::N_DIM;
  using Base::N_PRIM_VAR;
  using Base::N_PRIM_VAR_GRAD;
  using Base::N_VAR;

  const su2double alpha;
  using Base::dynamicGrid;
  using Base::gamma;
  using Base::gasConst;

 public:
  /*!
   * \brief Constructor, store some constants and forward args to base.
   */
  template <class... Ts>
  CMSWScheme(const CConfig& config, unsigned iMesh, Ts&... args)
      : Base(config, iMesh, args...), alpha(config.GetMSWAlpha()) {}

  /*!
   * \brief Implementation of the flux.
   */
  template <class PrimVarType, class ConsVarType, class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const CPair<ConsVarType>& capU, const Int& iPoint,
                                const Int& jPoint, const Sides& sides, const Double& nonPhysical) const {
    /*--- Weighted states for flux-vector spliting. For completeness, the original formulation for the switch to
     * unmodified Steger-Warming is: dp = fabs(pJ - pI) / fmin(pJ, pI), w = 0.5 * (1 / (pow(alpha * dp, 2) + 1)),
     * where alpha is a tuning constant to make the scheme switch sooner (large alpha). We use a version of the switch
     * based on the maximum "dp" over neighbors (the pressure sensor), from "Development of an Unstructured
     * Navier-Stokes Solver For Hypersonic Nonequilibrium Aerothermodynamics". The 0.06 constant is to match our
     * default alpha (5) to the threshold of 0.3 in the paper. ---*/

    const auto si = GatherVariables(iPoint, sides.NodesI().GetSensor());
    const auto sj = GatherVariables(jPoint, sides.NodesJ().GetSensor());

    const Double dp = fmax(si, sj) - alpha * 0.06;
    const Double w = 0.25 * (1 - sign(dp) * (1 - exp(-100 * abs(dp)))) * (1 - nonPhysical);
    const Double onemw = 1 - w;

    CPair<CCompressiblePrimitives<N_DIM, N_PRIM_VAR_GRAD, Double>> vweighted;
    for (size_t iVar = 0; iVar < N_PRIM_VAR_GRAD; ++iVar) {
      vweighted.i.all(iVar) = onemw * v.i.all(iVar) + w * v.j.all(iVar);
      vweighted.j.all(iVar) = onemw * v.j.all(iVar) + w * v.i.all(iVar);
    }
    const Double soundSpeedI = sqrt(gamma * gasConst * vweighted.i.Temperature());
    const Double soundSpeedJ = sqrt(gamma * gasConst * vweighted.j.Temperature());

    Double projGridVelI = 0.0, projGridVelJ = 0.0;
    if (dynamicGrid) {
      const Double vnI = Dot(GatherVariables<N_DIM>(iPoint, sides.GridVelI()), unitNormal);
      const Double vnJ = Dot(GatherVariables<N_DIM>(jPoint, sides.GridVelJ()), unitNormal);
      projGridVelI = onemw * vnI + w * vnJ;
      projGridVelJ = onemw * vnJ + w * vnI;
    }
    Double projVelI = Dot(vweighted.i.Velocity(), unitNormal) - projGridVelI;
    Double projVelJ = Dot(vweighted.j.Velocity(), unitNormal) - projGridVelJ;

    /*--- Lambda+ ---*/

    Vector<Double, N_VAR> Lambda;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      Lambda(iDim) = fmax(projVelI, 0);
    }
    Lambda(N_DIM) = fmax(projVelI + soundSpeedI, 0);
    Lambda(N_DIM + 1) = fmax(projVelI - soundSpeedI, 0);

    auto pMat = PMatrix(gamma, vweighted.i.Density(), vweighted.i.Velocity(), projVelI, soundSpeedI, unitNormal);
    auto pMatInv = PMatrixInv(gamma, vweighted.i.Density(), vweighted.i.Velocity(), projVelI, soundSpeedI, unitNormal);

    auto updateFlux = [&](const auto& u, auto& jac) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
          /*--- Compute |projModJacTensor| = P x |Lambda| x P^-1. ---*/

          Double projModJacTensor = 0.0;
          for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
            projModJacTensor += pMat(iVar, kVar) * Lambda(kVar) * pMatInv(kVar, jVar);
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
    Lambda(N_DIM + 1) = fmin(projVelJ - soundSpeedJ, 0);

    pMat = PMatrix(gamma, vweighted.j.Density(), vweighted.j.Velocity(), projVelJ, soundSpeedJ, unitNormal);
    pMatInv = PMatrixInv(gamma, vweighted.j.Density(), vweighted.j.Velocity(), projVelJ, soundSpeedJ, unitNormal);
    updateFlux(capU.j.all, jacJ);
  }
};

/*!
 * \class CHLLCScheme
 * \ingroup ConvDiscr
 * \brief HLLC scheme for ideal gas (see the non-SIMD version in hllc.cpp).
 * \note The four cases of the non-SIMD version (left or right, supersonic or star state) are evaluated
 * without branches. The left star state with i/j, sL/sR swapped is the right star state, therefore only
 * the star state of the "upwind" side (i if the contact surface moves towards j) is computed.
 */
template <class Decorator>
class CHLLCScheme : public CUpwindBase<CHLLCScheme<Decorator>, Decorator> {
 public:
  using Base = CUpwindBase<CHLLCScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 private:
  using Base::N_DIM;
  using Base::N_PRIM_VAR;
  using Base::N_PRIM_VAR_GRAD;
  using Base::N_VAR;

  using Base::dynamicGrid;
  using Base::gamma;
  using Base::gasConst;

  /*! \brief Selects a if mask is 1 and b if mask is 0. */
  static FORCEINLINE Double Select(const Double& mask, const Double& a, const Double& b) {
    return mask * a + (1 - mask) * b;
  }

 public:
  /*!
   * \brief Constructor, forward everything to base.
   */
  template <class... Ts>
  CHLLCScheme(Ts&... args) : Base(args...) {}

  /*!
   * \brief Implementation of the flux.
   */
  template <class PrimVarType, class ConsVarType, class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const CPair<ConsVarType>& u, const Int& iPoint,
                                const Int& jPoint, const Sides& sides, const Double& nonPhysical) const {
    const bool implicit = opt.implicit;
    const su2double gm1 = gamma - 1;

    /*--- Grid motion. ---*/

    Double projInterfaceVel = 0.0;
    if (dynamicGrid) {
      projInterfaceVel = 0.5 * (Dot(GatherVariables<N_DIM>(iPoint, sides.GridVelI()), unitNormal) +
                                Dot(GatherVariables<N_DIM>(jPoint, sides.GridVelJ()), unitNormal));
    }

    /*--- States, the sound speeds and projected velocities are relative to the interface. ---*/

    const Double sqVelI = SquaredNorm<N_DIM>(v.i.Velocity());
    const Double sqVelJ = SquaredNorm<N_DIM>(v.j.Velocity());
    const Double soundSpeedI = sqrt((v.i.Enthalpy() - 0.5 * sqVelI) * gm1) - projInterfaceVel;
    const Double soundSpeedJ = sqrt((v.j.Enthalpy() - 0.5 * sqVelJ) * gm1) + projInterfaceVel;
    const Double projVelI = Dot(v.i.Velocity(), unitNormal) - projInterfaceVel;
    const Double projVelJ = Dot(v.j.Velocity(), unitNormal) - projInterfaceVel;

    /*--- Roe averages. ---*/

    const Double sqrtRhoI = sqrt(v.i.Density());
    const Double sqrtRhoJ = sqrt(v.j.Density());
    const Double rrho = sqrtRhoI + sqrtRhoJ;
    Vector<Double, N_DIM> roeVelocity;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      roeVelocity(iDim) = (v.i.Velocity(iDim) * sqrtRhoI + v.j.Velocity(iDim) * sqrtRhoJ) / rrho;
    }
    const Double roeProjVel = Dot(roeVelocity, unitNormal) - projInterfaceVel;
    const Double roeEnthalpy = (sqrtRhoJ * v.j.Enthalpy() + sqrtRhoI * v.i.Enthalpy()) / rrho;
    const Double roeSoundSpeed = sqrt(gm1 * (roeEnthalpy - 0.5 * SquaredNorm(roeVelocity))) - projInterfaceVel;

    /*--- Wave speeds, speed of the contact surface, and pressure of the star states. ---*/

    const Double sL = fmin(roeProjVel - roeSoundSpeed, projVelI - soundSpeedI);
    const Double sR = fmax(roeProjVel + roeSoundSpeed, projVelJ + soundSpeedJ);

    const Double rho = v.j.Density() * (sR - projVelJ) - v.i.Density() * (sL - projVelI);
    const Double sM = (v.i.Pressure() - v.j.Pressure() - v.i.Density() * projVelI * (sL - projVelI) +
                       v.j.Density() * projVelJ * (sR - projVelJ)) /
                      rho;
    const Double pStar = v.j.Density() * (projVelJ - sR) * (projVelJ - sM) + v.j.Pressure();

    /*--- Upwind ("own", o) and downwind ("other", t) sides, i if sM > 0. ---*/

    const Double isI = sM > 0.0;
    const Double rhoO = Select(isI, v.i.Density(), v.j.Density());
    const Double rhoT = Select(isI, v.j.Density(), v.i.Density());
    const Double pO = Select(isI, v.i.Pressure(), v.j.Pressure());
    const Double hO = Select(isI, v.i.Enthalpy(), v.j.Enthalpy());
    const Double eO = Select(isI, u.i.Energy(), u.j.Energy());
    const Double qO = Select(isI, projVelI, projVelJ);
    const Double qT = Select(isI, projVelJ, projVelI);
    const Double sO = Select(isI, sL, sR);
    const Double sT = Select(isI, sR, sL);
    const Double sqVelO = Select(isI, sqVelI, sqVelJ);
    const Double sqVelT = Select(isI, sqVelJ, sqVelI);
    Vector<Double, N_DIM> velO, velT;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      velO(iDim) = Select(isI, v.i.Velocity(iDim), v.j.Velocity(iDim));
      velT(iDim) = Select(isI, v.j.Velocity(iDim), v.i.Velocity(iDim));
    }
    /*--- The denominator of sM changes sign when i and j are swapped. ---*/
    const Double rhoD = Select(isI, rho, -rho);

    /*--- The flux is that of the upwind state if the upwind wave is supersonic. ---*/

    const Double supersonic = Select(isI, sL > 0.0, sR < 0.0);

    /*--- Star state of the upwind side (the denominator is changed where it is not used to keep it finite). ---*/

    const Double omega = 1 / Select(supersonic, 1.0, sO - sM);
    const Double rhoS = (sO - qO) * omega;

    Vector<Double, N_VAR> uStar;
    uStar(0) = rhoS * rhoO;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      uStar(iDim + 1) = rhoS * rhoO * velO(iDim) + (pStar - pO) * unitNormal(iDim) * omega;
    }
    uStar(N_VAR - 1) = rhoS * rhoO * eO - (pO * qO - pStar * sM) * omega;

    /*--- Flux. ---*/

    const Double supFlux0 = rhoO * qO;
    flux(0) = area * Select(supersonic, supFlux0, sM * uStar(0));
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      const Double supFlux = supFlux0 * velO(iDim) + pO * unitNormal(iDim);
      const Double starFlux = sM * uStar(iDim + 1) + pStar * unitNormal(iDim);
      flux(iDim + 1) = area * Select(supersonic, supFlux, starFlux);
    }
    const Double starFluxE = sM * (uStar(N_VAR - 1) + pStar) + pStar * projInterfaceVel;
    flux(N_VAR - 1) = area * Select(supersonic, hO * supFlux0, starFluxE);

    if (!implicit) return;

    /*--- Jacobians w.r.t. the upwind (O) and downwind (T) states. ---*/

    Matrix<Double, N_VAR, N_VAR> jacO, jacT;

    const Double eStar = uStar(N_VAR - 1);
    const Double omegaSM = omega * sM;

    /*--- Pressure derivatives d/dU_O (PI). ---*/

    Vector<Double, N_VAR> dPIDU;
    dPIDU(0) = 0.5 * gm1 * sqVelO;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) dPIDU(iDim + 1) = -gm1 * velO(iDim);
    dPIDU(N_VAR - 1) = gm1;

    /*--- d/dU_O (Sm). ---*/

    Vector<Double, N_VAR> dSmDU;
    dSmDU(0) = (-qO * qO + sM * sO + dPIDU(0)) / rhoD;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      dSmDU(iDim + 1) = (unitNormal(iDim) * (2 * qO - sO - sM) + dPIDU(iDim + 1)) / rhoD;
    }
    dSmDU(N_VAR - 1) = dPIDU(N_VAR - 1) / rhoD;

    /*--- d/dU_O (rhoStar). ---*/

    Vector<Double, N_VAR> drhoStarDU;
    drhoStarDU(0) = omega * (sO + uStar(0) * dSmDU(0));
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      drhoStarDU(iDim + 1) = omega * (-unitNormal(iDim) + uStar(0) * dSmDU(iDim + 1));
    }
    drhoStarDU(N_VAR - 1) = omega * uStar(0) * dSmDU(N_VAR - 1);

    /*--- d/dU_O (pStar) and d/dU_O (EStar). ---*/

    Vector<Double, N_VAR> dpStarDU, dEStarDU;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      dpStarDU(iVar) = rhoO * (sT - qT) * dSmDU(iVar);
      dEStarDU(iVar) = omega * (sM * dpStarDU(iVar) + (eStar + pStar) * dSmDU(iVar));
    }
    dEStarDU(0) += omega * qO * (hO - dPIDU(0));
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      dEStarDU(iDim + 1) += omega * (-unitNormal(iDim) * hO - qO * dPIDU(iDim + 1));
    }
    dEStarDU(N_VAR - 1) += omega * (sO - qO - qO * dPIDU(N_VAR - 1));

    /*--- Upwind Jacobian. ---*/

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      jacO(0, iVar) = sM * drhoStarDU(iVar) + uStar(0) * dSmDU(iVar);
    }
    for (size_t jDim = 0; jDim < N_DIM; ++jDim) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        jacO(jDim + 1, iVar) = (omegaSM + 1) * (unitNormal(jDim) * dpStarDU(iVar) + uStar(jDim + 1) * dSmDU(iVar));
      }
      jacO(jDim + 1, 0) += omegaSM * velO(jDim) * qO;
      jacO(jDim + 1, jDim + 1) += omegaSM * (sO - qO);
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        jacO(jDim + 1, iDim + 1) -= omegaSM * velO(jDim) * unitNormal(iDim);
      }
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        jacO(jDim + 1, iVar) -= omegaSM * dPIDU(iVar) * unitNormal(jDim);
      }
    }
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      jacO(N_VAR - 1, iVar) = sM * (dEStarDU(iVar) + dpStarDU(iVar)) + (eStar + pStar) * dSmDU(iVar);
    }

    /*--- d/dU_T (Sm), d/dU_T (pStar), d/dU_T (EStar). ---*/

    dSmDU(0) = (qT * qT - sM * sT - 0.5 * gm1 * sqVelT) / rhoD;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      dSmDU(iDim + 1) = -(unitNormal(iDim) * (2 * qT - sT - sM) - gm1 * velT(iDim)) / rhoD;
    }
    dSmDU(N_VAR - 1) = -gm1 / rhoD;

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      dpStarDU(iVar) = rhoT * (sO - qO) * dSmDU(iVar);
      dEStarDU(iVar) = omega * (sM * dpStarDU(iVar) + (eStar + pStar) * dSmDU(iVar));
    }

    /*--- Downwind Jacobian. ---*/

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      jacT(0, iVar) = uStar(0) * (omegaSM + 1) * dSmDU(iVar);
    }
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        jacT(iDim + 1, iVar) = (omegaSM + 1) * (uStar(iDim + 1) * dSmDU(iVar) + unitNormal(iDim) * dpStarDU(iVar));
      }
    }
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      jacT(N_VAR - 1, iVar) = sM * (dEStarDU(iVar) + dpStarDU(iVar)) + (eStar + pStar) * dSmDU(iVar);
    }

    /*--- Supersonic Jacobians, then map O/T back to i/j and scale by the area. ---*/

    const auto jacSup = InviscidProjJac(gamma, velO.data(), eO, unitNormal, 1.0);

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        const Double o = area * Select(supersonic, jacSup(iVar, jVar), jacO(iVar, jVar));
        const Double t = area * (1 - supersonic) * jacT(iVar, jVar);
        jacI(iVar, jVar) = Select(isI, o, t);
        jacJ(iVar, jVar) = Select(isI, t, o);
      }
    }
  }
};
