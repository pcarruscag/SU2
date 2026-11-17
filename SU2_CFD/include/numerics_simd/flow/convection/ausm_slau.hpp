/*!
 * \file ausm_slau.hpp
 * \brief AUSM-family and SLAU-family flux kernels (scalar, i.e. one edge at a time).
 * \author W. Maier, A. Sachedeva, F. Palacios, P. Gomes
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

#include "upwind.hpp"

/*!
 * \brief Approximate (Roe) Jacobians of the AUSM-type fluxes, those of the average of the projected fluxes plus a
 * Roe dissipation term (without entropy fix).
 */
template <size_t nDim, size_t nVar, class PrimVarType, class ConsVarType, class Double>
FORCEINLINE void AUSMApproximateJacobians(const su2double& gamma, const CPair<PrimVarType>& v,
                                          const CPair<ConsVarType>& u, const Double& area,
                                          const Vector<Double, nDim>& unitNormal, const Vector<Double, nDim>& normal,
                                          Matrix<Double, nVar, nVar>& jacI, Matrix<Double, nVar, nVar>& jacJ) {
  /*--- Roe-averaged variables, the speed of sound uses the absolute value as in the non-physical states the
   * reconstruction is not reverted for the Jacobians. ---*/
  const Double r = sqrt(abs(v.j.Density() / v.i.Density()));
  const Double roeDensity = r * v.i.Density();
  Vector<Double, nDim> roeVelocity;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    roeVelocity(iDim) = (r * v.j.Velocity(iDim) + v.i.Velocity(iDim)) / (r + 1);
  }
  const Double roeEnthalpy = (r * v.j.Enthalpy() + v.i.Enthalpy()) / (r + 1);
  const Double roeSoundSpeed = sqrt(abs((gamma - 1) * (roeEnthalpy - 0.5 * SquaredNorm(roeVelocity))));
  const Double projVel = Dot(roeVelocity, unitNormal);

  const auto pMat = PMatrix(gamma, roeDensity, roeVelocity.data(), projVel, roeSoundSpeed, unitNormal);
  const auto pMatInv = PMatrixInv(gamma, roeDensity, roeVelocity.data(), projVel, roeSoundSpeed, unitNormal);

  Vector<Double, nVar> lambda;
  for (size_t iDim = 0; iDim < nDim; ++iDim) lambda(iDim) = abs(projVel);
  lambda(nVar - 2) = abs(projVel + roeSoundSpeed);
  lambda(nVar - 1) = abs(projVel - roeSoundSpeed);

  jacI = InviscidProjJac(gamma, v.i.Velocity(), u.i.Energy(), normal, 0.5);
  jacJ = InviscidProjJac(gamma, v.j.Velocity(), u.j.Energy(), normal, 0.5);

  for (size_t iVar = 0; iVar < nVar; ++iVar) {
    for (size_t jVar = 0; jVar < nVar; ++jVar) {
      Double projModJacTensor = 0.0;
      for (size_t kVar = 0; kVar < nVar; ++kVar) {
        projModJacTensor += pMat(iVar, kVar) * lambda(kVar) * pMatInv(kVar, jVar);
      }
      jacI(iVar, jVar) += 0.5 * projModJacTensor * area;
      jacJ(iVar, jVar) -= 0.5 * projModJacTensor * area;
    }
  }
}

/*!
 * \brief The states of the mass and pressure fluxes of the AUSM+up and SLAU families, i.e. (velocity, pressure,
 * density, enthalpy), and the derivatives of the fluxes w.r.t. them.
 */
template <size_t nDim, class Double>
struct CAUSMState {
  static constexpr size_t N = nDim + 3;
  Vector<Double, nDim> velocity;
  Double pressure, density, enthalpy;

  FORCEINLINE Double& operator[](size_t i) {
    return i < nDim ? velocity(i) : (i == nDim ? pressure : (i == nDim + 1 ? density : enthalpy));
  }
  FORCEINLINE Double Energy() const { return enthalpy - pressure / density; }
};

template <size_t nDim, class Double>
struct CAUSMFluxes {
  Double mdot = 0.0, pressure = 0.0;
  /*--- Derivatives w.r.t. the states of i and j (in the order of CAUSMState). ---*/
  Vector<Double, nDim + 3> dmdotI, dmdotJ, dpresI, dpresJ;
};

/*!
 * \class CAUSMPlusSLAUBase
 * \ingroup ConvDiscr
 * \brief Base class for schemes that fit the general form of AUSM+up and SLAU, the derived classes implement the
 * face mass flux (per unit area) and the face pressure (MassAndPressureFluxes, as functions of the states of i/j).
 * F_{1/2} = ||A|| ( 0.5 * mdot * (psi_i+psi_j) - 0.5 * |mdot| * (psi_i-psi_j) + N * pf ).
 * For implicit solution methods the flux Jacobians are approximated (using those of the Roe scheme), or computed
 * accurately (USE_ACCURATE_FLUX_JACOBIANS), by differentiating mdot and pf w.r.t. the states either numerically
 * (1st order finite differences) or analytically if the derived class sets them (HAS_ANALYTICAL_DERIVATIVES).
 * \note Grid velocities are not considered.
 */
template <class Derived, class Decorator>
class CAUSMPlusSLAUBase : public CUpwindBase<Derived, Decorator> {
 public:
  using Base = CUpwindBase<Derived, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  static_assert(!CLaneTraits<Double>::IS_ARRAY, "AUSM-type schemes are only implemented for one edge at a time.");

 protected:
  using Base::gamma;
  using Base::N_DIM;
  using Base::N_VAR;
  using State = CAUSMState<N_DIM, Double>;
  using Fluxes = CAUSMFluxes<N_DIM, Double>;

  const bool accurateJacobian;
  static constexpr passivedouble FIN_DIFF_STEP = 1e-4;

  template <class... Ts>
  CAUSMPlusSLAUBase(const CConfig& config, Ts&... args)
      : Base(config, args...), accurateJacobian(config.GetUseAccurateJacobians()) {
    if (config.GetDynamicGrid() && (SU2_MPI::GetRank() == MASTER_NODE))
      cout << "WARNING: Grid velocities are NOT yet considered in AUSM-type schemes." << endl;
  }

  template <class PrimVarType>
  FORCEINLINE static State GetState(const PrimVarType& v) {
    State s;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) s.velocity(iDim) = v.Velocity(iDim);
    s.pressure = v.Pressure();
    s.density = v.Density();
    s.enthalpy = v.Enthalpy();
    return s;
  }

 public:
  /*!
   * \brief Implementation of the flux.
   */
  template <class PrimVarType, class ConsVarType, class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const CPair<ConsVarType>& u, const Int& iPoint,
                                const Int& jPoint, const Sides& sides, const Double& nonPhysical) const {
    const auto derived = static_cast<const Derived*>(this);
    const bool implicit = opt.implicit;

    State sI = GetState(v.i), sJ = GetState(v.j);
    const Double dissipation = derived->Dissipation(opt, iPoint, jPoint, sides);
    const bool analytical = implicit && accurateJacobian && Derived::HAS_ANALYTICAL_DERIVATIVES;

    Fluxes f = derived->MassAndPressureFluxes(sI, sJ, unitNormal, dissipation, analytical);
    const Double dissFlux = abs(f.mdot);

    /*--- psi = (1, velocity, enthalpy). ---*/
    flux(0) = f.mdot;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      flux(iDim + 1) = 0.5 * f.mdot * (sI.velocity(iDim) + sJ.velocity(iDim)) +
                       0.5 * dissFlux * (sI.velocity(iDim) - sJ.velocity(iDim)) + unitNormal(iDim) * f.pressure;
    }
    flux(N_VAR - 1) = 0.5 * f.mdot * (sI.enthalpy + sJ.enthalpy) + 0.5 * dissFlux * (sI.enthalpy - sJ.enthalpy);
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) flux(iVar) *= area;

    if (!implicit) return;

    if (!accurateJacobian) {
      AUSMApproximateJacobians(gamma, v, u, area, unitNormal, normal, jacI, jacJ);
      return;
    }

    /*--- Accurate Jacobians, if not computed analytically, numerically differentiate the fluxes w.r.t. states. ---*/
    if (!Derived::HAS_ANALYTICAL_DERIVATIVES) {
      for (size_t iVar = 0; iVar < State::N; ++iVar) {
        auto perturb = [&](State& s, Vector<Double, State::N>& dmdot, Vector<Double, State::N>& dpres) {
          const Double eps = FIN_DIFF_STEP * fmax(1.0, abs(s[iVar]));
          s[iVar] += eps;
          const auto fp = derived->MassAndPressureFluxes(sI, sJ, unitNormal, dissipation, false);
          s[iVar] -= eps;
          dmdot(iVar) = (fp.mdot - f.mdot) / eps;
          dpres(iVar) = (fp.pressure - f.pressure) / eps;
        };
        perturb(sI, f.dmdotI, f.dpresI);
        perturb(sJ, f.dmdotJ, f.dpresJ);
      }
    }
    AccurateJacobians(sI, sJ, f, area, normal, jacI, jacJ);
  }

  /*!
   * \brief Low dissipation coefficient, 1 unless the derived class implements it.
   */
  template <class Sides>
  FORCEINLINE Double Dissipation(const CFlowFluxOptions&, const Int&, const Int&, const Sides&) const {
    return 1.0;
  }

 private:
  /*!
   * \brief Assemble the Jacobians from the derivatives of the mass and pressure fluxes w.r.t. the states
   * (by the chain rule assuming ideal gas), and assuming phi = |mdot|.
   */
  FORCEINLINE void AccurateJacobians(const State& sI, const State& sJ, const Fluxes& f, const Double& area,
                                     const Vector<Double, N_DIM>& normal, Matrix<Double, N_VAR, N_VAR>& jacI,
                                     Matrix<Double, N_VAR, N_VAR>& jacJ) const {
    const su2double gammaMinusOne = gamma - 1;

    /*--- Derivatives of the fluxes w.r.t. the conservatives. ---*/
    Vector<Double, N_VAR> dmdotDUi, dmdotDUj, dpresDUi, dpresDUj;
    const Double sqVelI = SquaredNorm(sI.velocity), sqVelJ = SquaredNorm(sJ.velocity);
    const Double oneOnRhoI = 1 / sI.density, oneOnRhoJ = 1 / sJ.density;
    const Double dHiDrhoi = 0.5 * (gamma - 2.0) * sqVelI - gamma * sI.pressure / (gammaMinusOne * sI.density);
    const Double dHjDrhoj = 0.5 * (gamma - 2.0) * sqVelJ - gamma * sJ.pressure / (gammaMinusOne * sJ.density);

    for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
      /*--- Partial derivatives of the states w.r.t. conservative "jVar". ---*/
      Vector<Double, State::N> dViDUi, dVjDUj;
      for (size_t k = 0; k < State::N; ++k) dViDUi(k) = dVjDUj(k) = 0.0;

      if (jVar == 0) {
        for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
          dViDUi(iDim) = -sI.velocity(iDim) * oneOnRhoI;
          dVjDUj(iDim) = -sJ.velocity(iDim) * oneOnRhoJ;
        }
        dViDUi(N_DIM) = 0.5 * gammaMinusOne * sqVelI;
        dVjDUj(N_DIM) = 0.5 * gammaMinusOne * sqVelJ;
        dViDUi(N_DIM + 1) = dVjDUj(N_DIM + 1) = 1.0;
        dViDUi(N_DIM + 2) = dHiDrhoi * oneOnRhoI;
        dVjDUj(N_DIM + 2) = dHjDrhoj * oneOnRhoJ;
      } else if (jVar == N_VAR - 1) {
        dViDUi(N_DIM) = dVjDUj(N_DIM) = gammaMinusOne;
        dViDUi(N_DIM + 2) = gamma * oneOnRhoI;
        dVjDUj(N_DIM + 2) = gamma * oneOnRhoJ;
      } else {
        dViDUi(jVar - 1) = oneOnRhoI;
        dVjDUj(jVar - 1) = oneOnRhoJ;
        dViDUi(N_DIM) = -gammaMinusOne * sI.velocity(jVar - 1);
        dVjDUj(N_DIM) = -gammaMinusOne * sJ.velocity(jVar - 1);
        dViDUi(N_DIM + 2) = dViDUi(N_DIM) * oneOnRhoI;
        dVjDUj(N_DIM + 2) = dVjDUj(N_DIM) * oneOnRhoJ;
      }
      dmdotDUi(jVar) = Dot(f.dmdotI, dViDUi);
      dpresDUi(jVar) = Dot(f.dpresI, dViDUi);
      dmdotDUj(jVar) = Dot(f.dmdotJ, dVjDUj);
      dpresDUj(jVar) = Dot(f.dpresJ, dVjDUj);
    }

    /*--- Upwind state, psi = (1, velocity, enthalpy). ---*/
    const bool upI = f.mdot > 0.0;
    const State& sUp = upI ? sI : sJ;
    const Double mdotHat = area * f.mdot * (upI ? oneOnRhoI : oneOnRhoJ);
    Vector<Double, N_VAR> psiHat;
    psiHat(0) = area;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) psiHat(iDim + 1) = area * sUp.velocity(iDim);
    psiHat(N_VAR - 1) = area * sUp.enthalpy;

    /*--- Contribution from the mass flux derivatives. ---*/
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        jacI(iVar, jVar) = psiHat(iVar) * dmdotDUi(jVar);
        jacJ(iVar, jVar) = psiHat(iVar) * dmdotDUj(jVar);
      }
    }
    /*--- Contribution from the pressure derivatives. ---*/
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        jacI(iDim + 1, jVar) += normal(iDim) * dpresDUi(jVar);
        jacJ(iDim + 1, jVar) += normal(iDim) * dpresDUj(jVar);
      }
    }
    /*--- Contributions from the derivatives of psi w.r.t. the conservatives. ---*/
    auto& jacUp = upI ? jacI : jacJ;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      jacUp(iDim + 1, 0) -= mdotHat * sUp.velocity(iDim);
      jacUp(iDim + 1, iDim + 1) += mdotHat;
      jacUp(N_VAR - 1, iDim + 1) -= mdotHat * gammaMinusOne * sUp.velocity(iDim);
    }
    jacUp(N_VAR - 1, 0) += mdotHat * (upI ? dHiDrhoi : dHjDrhoj);
    jacUp(N_VAR - 1, N_VAR - 1) += mdotHat * gamma;
  }
};

/*!
 * \brief Interface speed of sound and Mach number functions shared by AUSM+up and AUSM+up2.
 */
template <class Double>
struct CAUSMPlusUpCommon {
  Double astarL, astarR, ahatL, ahatR, aF, mL, mR, mFsq, mrefsq, fa, alpha, beta, mLP, betaLP, mRM, betaRM, rhoF, mp;

  template <class State>
  FORCEINLINE CAUSMPlusUpCommon(const su2double& gamma, const su2double& minf, const su2double& kp,
                                const su2double& sigma, const State& sI, const State& sJ, const Double& projVelI,
                                const Double& projVelJ) {
    astarL = sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * sI.enthalpy);
    astarR = sqrt(2.0 * (gamma - 1.0) / (gamma + 1.0) * sJ.enthalpy);
    ahatL = astarL * astarL / fmax(astarL, projVelI);
    ahatR = astarR * astarR / fmax(astarR, -projVelJ);
    aF = fmin(ahatL, ahatR);

    mL = projVelI / aF;
    mR = projVelJ / aF;
    mFsq = 0.5 * (mL * mL + mR * mR);
    mrefsq = fmin(1.0, fmax(mFsq, minf * minf));
    fa = 2.0 * sqrt(mrefsq) - mrefsq;
    alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);
    beta = 1.0 / 8.0;

    if (abs(mL) <= 1.0) {
      const Double p1 = 0.25 * (mL + 1.0) * (mL + 1.0);
      const Double p2 = (mL * mL - 1.0) * (mL * mL - 1.0);
      mLP = p1 + beta * p2;
      betaLP = p1 * (2.0 - mL) + alpha * mL * p2;
    } else {
      mLP = 0.5 * (mL + abs(mL));
      betaLP = mLP / mL;
    }
    if (abs(mR) <= 1.0) {
      const Double p1 = 0.25 * (mR - 1.0) * (mR - 1.0);
      const Double p2 = (mR * mR - 1.0) * (mR * mR - 1.0);
      mRM = -p1 - beta * p2;
      betaRM = p1 * (2.0 + mR) - alpha * mR * p2;
    } else {
      mRM = 0.5 * (mR - abs(mR));
      betaRM = mRM / mR;
    }

    /*--- Pressure diffusion term of the mass flux. ---*/
    rhoF = 0.5 * (sI.density + sJ.density);
    mp = -(kp / fa) * fmax(1.0 - sigma * mFsq, 0.0) * (sJ.pressure - sI.pressure) / (rhoF * aF * aF);
  }
};

/*!
 * \class CAUSMPlusUpScheme
 * \ingroup ConvDiscr
 * \brief AUSM+up scheme (Liou, JCP 2006), with analytical derivatives of the mass and pressure fluxes.
 */
template <class Decorator>
class CAUSMPlusUpScheme : public CAUSMPlusSLAUBase<CAUSMPlusUpScheme<Decorator>, Decorator> {
 public:
  using Base = CAUSMPlusSLAUBase<CAUSMPlusUpScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  using typename Base::Fluxes;
  using typename Base::State;
  static constexpr bool HAS_ANALYTICAL_DERIVATIVES = true;

 private:
  using Base::gamma;
  using Base::N_DIM;
  const su2double minf, kp = 0.25, ku = 0.75, sigma = 1.0;

 public:
  template <class... Ts>
  CAUSMPlusUpScheme(const CConfig& config, Ts&... args) : Base(config, args...), minf(config.GetMach()) {
    if (minf < EPS)
      SU2_MPI::Error("AUSM+Up requires a reference Mach number (\"MACH_NUMBER\") greater than 0.", CURRENT_FUNCTION);
  }

  FORCEINLINE Fluxes MassAndPressureFluxes(const State& sI, const State& sJ, const Vector<Double, N_DIM>& unitNormal,
                                           const Double&, bool derivatives) const {
    const Double projVelI = Dot(sI.velocity, unitNormal);
    const Double projVelJ = Dot(sJ.velocity, unitNormal);
    const CAUSMPlusUpCommon<Double> c(gamma, minf, kp, sigma, sI, sJ, projVelI, projVelJ);

    /*--- Velocity diffusion term of the pressure flux. ---*/
    const Double pu = -ku * c.fa * c.betaLP * c.betaRM * 2.0 * c.rhoF * c.aF * (projVelJ - projVelI);

    Fluxes f;
    const Double mF = c.mLP + c.mRM + c.mp;
    f.mdot = c.aF * (fmax(mF, 0.0) * sI.density + fmin(mF, 0.0) * sJ.density);
    f.pressure = c.betaLP * sI.pressure + c.betaRM * sJ.pressure + pu;

    if (derivatives) Derivatives(sI, sJ, unitNormal, projVelI, projVelJ, c, mF, pu, f);
    return f;
  }

 private:
  /*!
   * \brief Analytical differentiation of the face mass flux and pressure (in reverse mode, "?B" denotes d(out)/d?).
   */
  FORCEINLINE void Derivatives(const State& sI, const State& sJ, const Vector<Double, N_DIM>& unitNormal,
                               const Double& projVelI, const Double& projVelJ, const CAUSMPlusUpCommon<Double>& c,
                               const Double& mF, const Double& pu, Fluxes& f) const {
    const auto& [astarL, astarR, ahatL, ahatR, aF, mL, mR, mFsq, mrefsq, fa, alpha, beta, mLP, betaLP, mRM, betaRM,
                 rhoF, mp] = c;
    /*--- Limited mean Mach number (used in division). ---*/
    const Double mf = fmax(numeric_limits<passivedouble>::epsilon(), sqrt(mFsq));

    for (int outVar = 0; outVar < 2; ++outVar) {
      Double aFB = 0.0, mFB = 0.0, mfB = 0.0, rhoFB = 0.0, faB = 0.0, alphaB = 0.0, rhoIB = 0.0, rhoJB = 0.0, pIB = 0.0,
             pJB = 0.0, vnIB = 0.0, vnJB = 0.0, mRB = 0.0, mLB = 0.0, betaLPB = 0.0, betaRMB = 0.0, tmp = 0.0;

      if (outVar == 0) {
        /*--- mdot = ... ---*/
        if (mF > 0.0) {
          aFB += mF * sI.density;
          mFB += aF * sI.density;
          rhoIB += mF * aF;
        } else {
          aFB += mF * sJ.density;
          mFB += aF * sJ.density;
          rhoJB += mF * aF;
        }
        /*--- mp = ... ---*/
        if (sigma * mFsq < 1.0) {
          rhoFB -= mp / rhoF * mFB;
          faB -= mp / fa * mFB;
          aFB -= 2.0 * mp / aF * mFB;
          mfB += 2.0 * sigma * mf * (kp / fa) * (sJ.pressure - sI.pressure) / (rhoF * aF * aF) * mFB;
          tmp = -(kp / fa) * (1.0 - sigma * mFsq) / (rhoF * aF * aF);
          pIB -= tmp * mFB;
          pJB += tmp * mFB;
        }
        /*--- rhoF = ... ---*/
        rhoIB += 0.5 * rhoFB;
        rhoJB += 0.5 * rhoFB;
        /*--- mRM = ... ---*/
        if (abs(mR) < 1.0)
          mRB += (1.0 - mR) * (0.5 + 4.0 * beta * mR * (mR + 1.0)) * mFB;
        else if (mR <= -1.0)
          mRB += mFB;
        /*--- mLP = ... ---*/
        if (abs(mL) < 1.0)
          mLB += (1.0 + mL) * (0.5 + 4.0 * beta * mL * (mL - 1.0)) * mFB;
        else if (mL >= 1.0)
          mLB += mFB;
      } else {
        /*--- pressure = ... ---*/
        pIB += betaLP;
        betaLPB += sI.pressure;
        pJB += betaRM;
        betaRMB += sJ.pressure;
        /*--- pu = ... ---*/
        rhoFB += pu / rhoF;
        faB += pu / fa;
        aFB += pu / aF;
        tmp = -ku * fa * 2.0 * rhoF * aF * (projVelJ - projVelI);
        betaLPB += tmp * betaRM;
        betaRMB += tmp * betaLP;
        tmp = -ku * fa * betaLP * betaRM * 2.0 * rhoF * aF;
        vnIB -= tmp;
        vnJB += tmp;
        /*--- rhoF = ... ---*/
        rhoIB += 0.5 * rhoFB;
        rhoJB += 0.5 * rhoFB;
        /*--- betaRM = ... ---*/
        if (abs(mR) < 1.0) {
          tmp = mR * mR - 1.0;
          mRB += tmp * (0.75 - alpha * (5.0 * tmp + 4.0)) * betaRMB;
          alphaB -= mR * tmp * tmp * betaRMB;
        }
        /*--- betaLP = ... ---*/
        if (abs(mL) < 1.0) {
          tmp = mL * mL - 1.0;
          mLB -= tmp * (0.75 - alpha * (5.0 * tmp + 4.0)) * betaLPB;
          alphaB += mL * tmp * tmp * betaLPB;
        }
        /*--- alpha = ... ---*/
        faB += 1.875 * fa * alphaB;
      }

      /*--- Steps shared by both. ---*/
      /*--- fa = ... ---*/
      const Double mrefB = 2.0 * (1.0 - sqrt(mrefsq)) * faB;
      /*--- mrefsq = ... ---*/
      if (mf < 1.0 && mf > minf) mfB += mrefB;
      /*--- mFsq = ... ---*/
      mLB += 0.5 * mL / mf * mfB;
      mRB += 0.5 * mR / mf * mfB;
      /*--- mL/R = ... ---*/
      vnIB += mLB / aF;
      vnJB += mRB / aF;
      aFB -= (mL * mLB + mR * mRB) / aF;

      /*--- aF, ahat, astar = f(H_i, H_j). ---*/
      Double astarB = aFB, hIB, hJB;
      if (ahatL < ahatR) {
        if (astarL <= projVelI) {
          tmp = astarL / projVelI;
          astarB *= 2.0 * tmp;
          vnIB -= tmp * tmp * aFB;
        }
        hIB = sqrt(0.5 * (gamma - 1.0) / ((gamma + 1.0) * sI.enthalpy)) * astarB;
        hJB = 0.0;
      } else {
        if (astarR <= -projVelJ) {
          tmp = -astarR / projVelJ;
          astarB *= 2.0 * tmp;
          vnJB += tmp * tmp * aFB;
        }
        hJB = sqrt(0.5 * (gamma - 1.0) / ((gamma + 1.0) * sJ.enthalpy)) * astarB;
        hIB = 0.0;
      }

      /*--- Store the derivatives, projected velocity = ... ---*/
      auto& targetI = (outVar == 0) ? f.dmdotI : f.dpresI;
      auto& targetJ = (outVar == 0) ? f.dmdotJ : f.dpresJ;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        targetI(iDim) = unitNormal(iDim) * vnIB;
        targetJ(iDim) = unitNormal(iDim) * vnJB;
      }
      targetI(N_DIM) = pIB;
      targetJ(N_DIM) = pJB;
      targetI(N_DIM + 1) = rhoIB;
      targetJ(N_DIM + 1) = rhoJB;
      targetI(N_DIM + 2) = hIB;
      targetJ(N_DIM + 2) = hJB;
    }
  }
};

/*!
 * \class CAUSMPlusUp2Scheme
 * \ingroup ConvDiscr
 * \brief AUSM+up2 scheme (Kitamura and Shima, JCP 2013).
 */
template <class Decorator>
class CAUSMPlusUp2Scheme : public CAUSMPlusSLAUBase<CAUSMPlusUp2Scheme<Decorator>, Decorator> {
 public:
  using Base = CAUSMPlusSLAUBase<CAUSMPlusUp2Scheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  using typename Base::Fluxes;
  using typename Base::State;
  static constexpr bool HAS_ANALYTICAL_DERIVATIVES = false;

 private:
  using Base::gamma;
  using Base::N_DIM;
  const su2double minf, kp = 0.25, sigma = 1.0;

 public:
  template <class... Ts>
  CAUSMPlusUp2Scheme(const CConfig& config, Ts&... args) : Base(config, args...), minf(config.GetMach()) {
    if (minf < EPS)
      SU2_MPI::Error("AUSM+Up2 requires a reference Mach number (\"MACH_NUMBER\") greater than 0.", CURRENT_FUNCTION);
  }

  FORCEINLINE Fluxes MassAndPressureFluxes(const State& sI, const State& sJ, const Vector<Double, N_DIM>& unitNormal,
                                           const Double&, bool) const {
    const Double projVelI = Dot(sI.velocity, unitNormal);
    const Double projVelJ = Dot(sJ.velocity, unitNormal);
    const Double sqVel = 0.5 * (SquaredNorm(sI.velocity) + SquaredNorm(sJ.velocity));
    const CAUSMPlusUpCommon<Double> c(gamma, minf, kp, sigma, sI, sJ, projVelI, projVelJ);

    Fluxes f;
    const Double mF = c.mLP + c.mRM + c.mp;
    f.mdot = c.aF * (fmax(mF, 0.0) * sI.density + fmin(mF, 0.0) * sJ.density);

    /*--- Modified pressure flux (betaLP and betaRM are the pressure functions). ---*/
    f.pressure = 0.5 * (sJ.pressure + sI.pressure) + 0.5 * (c.betaLP - c.betaRM) * (sI.pressure - sJ.pressure) +
                 sqrt(sqVel) * (c.betaLP + c.betaRM - 1.0) * c.rhoF * c.aF;
    return f;
  }
};

/*!
 * \class CSLAUScheme
 * \ingroup ConvDiscr
 * \brief SLAU (Shima and Kitamura, AIAA J. 2011) and SLAU2 (Kitamura and Shima, JCP 2013) schemes, optionally
 * with the low dissipation of the Roe scheme (ROE_LOW_DISSIPATION).
 */
template <class Decorator>
class CSLAUScheme : public CAUSMPlusSLAUBase<CSLAUScheme<Decorator>, Decorator> {
 public:
  using Base = CAUSMPlusSLAUBase<CSLAUScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  using typename Base::Fluxes;
  using typename Base::State;
  static constexpr bool HAS_ANALYTICAL_DERIVATIVES = false;

 private:
  using Base::gamma;
  using Base::N_DIM;
  const bool slau2;
  const EnumRoelowdiss typeDissip;

 public:
  template <class... Ts>
  CSLAUScheme(const CConfig& config, Ts&... args)
      : Base(config, args...),
        slau2(config.GetKindUpwindFlow() == UPWIND::SLAU2),
        typeDissip(static_cast<EnumRoelowdiss>(config.GetKindRoeLowDiss())) {}

  template <class Sides>
  FORCEINLINE Double Dissipation(const CFlowFluxOptions& opt, const Int& iPoint, const Int& jPoint,
                                 const Sides& sides) const {
    return RoeDissipation(iPoint, jPoint, sides, opt.lowDissipation ? typeDissip : NO_ROELOWDISS);
  }

  FORCEINLINE Fluxes MassAndPressureFluxes(const State& sI, const State& sJ, const Vector<Double, N_DIM>& unitNormal,
                                           const Double& dissipation, bool) const {
    const su2double gammaMinusOne = gamma - 1;
    const Double projVelI = Dot(sI.velocity, unitNormal);
    const Double projVelJ = Dot(sJ.velocity, unitNormal);
    const Double sqVelI = SquaredNorm(sI.velocity), sqVelJ = SquaredNorm(sJ.velocity);

    const Double soundSpeedI = sqrt(abs(gamma * gammaMinusOne * (sI.Energy() - 0.5 * sqVelI)));
    const Double soundSpeedJ = sqrt(abs(gamma * gammaMinusOne * (sJ.Energy() - 0.5 * sqVelJ)));

    /*--- Interface speed of sound and left/right Mach numbers. ---*/
    const Double aF = 0.5 * (soundSpeedI + soundSpeedJ);
    const Double mL = projVelI / aF;
    const Double mR = projVelJ / aF;

    /*--- Smooth function of the local Mach number. ---*/
    const Double machTilde = fmin(1.0, (1.0 / aF) * sqrt(0.5 * (sqVelI + sqVelJ)));
    const Double chi = pow(1.0 - machTilde, 2);
    const Double fRho = -fmax(fmin(mL, 0.0), -1.0) * fmin(fmax(mR, 0.0), 1.0);

    /*--- Mean normal velocity with density weighting. ---*/
    const Double vnMag = (sI.density * abs(projVelI) + sJ.density * abs(projVelJ)) / (sI.density + sJ.density);
    const Double vnMagL = (1.0 - fRho) * vnMag + fRho * abs(projVelI);
    const Double vnMagR = (1.0 - fRho) * vnMag + fRho * abs(projVelJ);

    Fluxes f;
    f.mdot = 0.5 * (sI.density * (projVelI + vnMagL) + sJ.density * (projVelJ - vnMagR) -
                    (chi / aF) * (sJ.pressure - sI.pressure));

    /*--- Pressure function. ---*/
    Double betaL, betaR;
    if (abs(mL) < 1.0)
      betaL = 0.25 * (2.0 - mL) * pow(mL + 1.0, 2);
    else
      betaL = (mL >= 0) ? 1.0 : 0.0;
    if (abs(mR) < 1.0)
      betaR = 0.25 * (2.0 + mR) * pow(mR - 1.0, 2);
    else
      betaR = (mR >= 0) ? 0.0 : 1.0;

    f.pressure = 0.5 * (sI.pressure + sJ.pressure) + 0.5 * (betaL - betaR) * (sI.pressure - sJ.pressure);
    if (!slau2) {
      f.pressure += dissipation * (1.0 - chi) * (betaL + betaR - 1.0) * 0.5 * (sI.pressure + sJ.pressure);
    } else {
      f.pressure +=
          dissipation * sqrt(0.5 * (sqVelI + sqVelJ)) * (betaL + betaR - 1.0) * aF * 0.5 * (sI.density + sJ.density);
    }
    return f;
  }
};

/*!
 * \class CAUSMScheme
 * \ingroup ConvDiscr
 * \brief AUSM scheme (Liou and Steffen, JCP 1993), with approximate (Roe) Jacobians.
 * \note Grid velocities are not considered.
 */
template <class Decorator>
class CAUSMScheme : public CUpwindBase<CAUSMScheme<Decorator>, Decorator> {
 public:
  using Base = CUpwindBase<CAUSMScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  static_assert(!CLaneTraits<Double>::IS_ARRAY, "AUSM-type schemes are only implemented for one edge at a time.");

 private:
  using Base::gamma;
  using Base::N_DIM;
  using Base::N_VAR;

 public:
  template <class... Ts>
  CAUSMScheme(const CConfig& config, Ts&... args) : Base(config, args...) {
    if (config.GetDynamicGrid() && (SU2_MPI::GetRank() == MASTER_NODE))
      cout << "WARNING: Grid velocities are NOT yet considered in AUSM-type schemes." << endl;
  }

  template <class PrimVarType, class ConsVarType, class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const CPair<ConsVarType>& u, const Int&, const Int&,
                                const Sides&, const Double&) const {
    const su2double gammaMinusOne = gamma - 1;
    const Double soundSpeedI =
        sqrt(abs(gamma * gammaMinusOne * (u.i.Energy() - 0.5 * SquaredNorm<N_DIM>(v.i.Velocity()))));
    const Double soundSpeedJ =
        sqrt(abs(gamma * gammaMinusOne * (u.j.Energy() - 0.5 * SquaredNorm<N_DIM>(v.j.Velocity()))));

    const Double mL = Dot(v.i.Velocity(), unitNormal) / soundSpeedI;
    const Double mR = Dot(v.j.Velocity(), unitNormal) / soundSpeedJ;

    const Double mLP = (abs(mL) <= 1.0) ? Double(0.25 * (mL + 1.0) * (mL + 1.0)) : Double(0.5 * (mL + abs(mL)));
    const Double mRM = (abs(mR) <= 1.0) ? Double(-0.25 * (mR - 1.0) * (mR - 1.0)) : Double(0.5 * (mR - abs(mR)));
    const Double mF = mLP + mRM;

    const Double pLP = (abs(mL) <= 1.0) ? Double(0.25 * v.i.Pressure() * (mL + 1.0) * (mL + 1.0) * (2.0 - mL))
                                        : Double(0.5 * v.i.Pressure() * (mL + abs(mL)) / mL);
    const Double pRM = (abs(mR) <= 1.0) ? Double(0.25 * v.j.Pressure() * (mR - 1.0) * (mR - 1.0) * (2.0 + mR))
                                        : Double(0.5 * v.j.Pressure() * (mR - abs(mR)) / mR);
    const Double pF = pLP + pRM;
    const Double phi = abs(mF);

    const Double rhoCI = v.i.Density() * soundSpeedI, rhoCJ = v.j.Density() * soundSpeedJ;
    flux(0) = 0.5 * (mF * (rhoCI + rhoCJ) - phi * (rhoCJ - rhoCI));
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      const Double fI = rhoCI * v.i.Velocity(iDim), fJ = rhoCJ * v.j.Velocity(iDim);
      flux(iDim + 1) = 0.5 * (mF * (fI + fJ) - phi * (fJ - fI)) + unitNormal(iDim) * pF;
    }
    const Double fI = rhoCI * v.i.Enthalpy(), fJ = rhoCJ * v.j.Enthalpy();
    flux(N_VAR - 1) = 0.5 * (mF * (fI + fJ) - phi * (fJ - fI));
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) flux(iVar) *= area;

    if (opt.implicit) AUSMApproximateJacobians(gamma, v, u, area, unitNormal, normal, jacI, jacJ);
  }
};
