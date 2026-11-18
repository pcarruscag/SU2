/*!
 * \file real_gas.hpp
 * \brief Roe and HLLC flux kernels for real gases (scalar, i.e. one edge at a time).
 * \author S. Vitale, G. Gori, M. Pini, A. Guardone, P. Colonna, P. Gomes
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
#include "../../../fluid/CFluidModel.hpp"
#include "../../../limiters/CLimiterDetails.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../numerics/flow/compressible_flow.hpp"

/*!
 * \brief Recompute temperature, enthalpy, speed of sound, and the secondary variables (dP/drhoE, dP/derho) of
 * reconstructed primitives (pressure, density, and velocity) in a thermodynamically consistent way.
 */
inline void RealGasConsistentPrimitives(CFluidModel* fluidModel, unsigned short nDim, su2double* primitive,
                                        su2double* secondary) {
  const CEulerVariable::CIndices<unsigned short> idx(nDim, 0);
  const su2double density = primitive[idx.Density()];
  const su2double pressure = primitive[idx.Pressure()];
  const su2double velocity2 = GeometryToolbox::SquaredNorm(nDim, &primitive[idx.Velocity()]);

  fluidModel->SetTDStatePrho(pressure, density);

  primitive[idx.Temperature()] = fluidModel->GetTemperature();
  primitive[idx.Enthalpy()] = fluidModel->GetStaticEnergy() + pressure / density + 0.5 * velocity2;
  primitive[idx.SoundSpeed()] = fluidModel->GetSoundSpeed();
  secondary[0] = fluidModel->GetdPdrhoE();
  secondary[1] = fluidModel->GetdPdeRho();
}

/*!
 * \brief Low Mach number correction (Rieper, JCP 2011) of the reconstructed velocities at the points of an edge,
 * the enthalpies are recomputed with the fluid model.
 */
inline void RealGasLowMachCorrection(CFluidModel* fluidModel, unsigned short nDim, su2double* primitiveI,
                                     su2double* primitiveJ) {
  su2double velocity2I = 0.0, velocity2J = 0.0;
  for (auto iDim = 0u; iDim < nDim; iDim++) {
    velocity2I += pow(primitiveI[iDim + 1], 2);
    velocity2J += pow(primitiveJ[iDim + 1], 2);
  }
  const su2double machI = sqrt(velocity2I) / primitiveI[nDim + 4];
  const su2double machJ = sqrt(velocity2J) / primitiveJ[nDim + 4];
  const su2double z = min(max(machI, machJ), 1.0);

  velocity2I = 0.0;
  velocity2J = 0.0;
  for (auto iDim = 0u; iDim < nDim; iDim++) {
    const su2double velICorr =
        (primitiveI[iDim + 1] + primitiveJ[iDim + 1]) / 2.0 + z * (primitiveI[iDim + 1] - primitiveJ[iDim + 1]) / 2.0;
    const su2double velJCorr =
        (primitiveI[iDim + 1] + primitiveJ[iDim + 1]) / 2.0 + z * (primitiveJ[iDim + 1] - primitiveI[iDim + 1]) / 2.0;
    velocity2I += pow(velICorr, 2);
    velocity2J += pow(velJCorr, 2);
    primitiveI[iDim + 1] = velICorr;
    primitiveJ[iDim + 1] = velJCorr;
  }

  fluidModel->SetEnergyPrho(primitiveI[nDim + 1], primitiveI[nDim + 2]);
  primitiveI[nDim + 3] = fluidModel->GetStaticEnergy() + primitiveI[nDim + 1] / primitiveI[nDim + 2] + 0.5 * velocity2I;

  fluidModel->SetEnergyPrho(primitiveJ[nDim + 1], primitiveJ[nDim + 2]);
  primitiveJ[nDim + 3] = fluidModel->GetStaticEnergy() + primitiveJ[nDim + 1] / primitiveJ[nDim + 2] + 0.5 * velocity2J;
}

/*!
 * \class CRealGasUpwindBase
 * \ingroup ConvDiscr
 * \brief Base class of the upwind schemes for real gases, the counterpart of CUpwindBase. The reconstructed
 * primitives (temperature, velocity, pressure, density, enthalpy) are made thermodynamically consistent with the
 * fluid model of the thread (see CEulerSolver::GetFluidModel), and the schemes also use the secondary variables
 * (dP/drhoE, dP/derho) of the two sides.
 * \note There is no AD preaccumulation, since the fluid model is evaluated during the flux computation.
 */
template <class Derived, class Base>
class CRealGasUpwindBase : public Base {
 public:
  using Double = typename Base::Double;
  using Int = typename Base::Int;
  static_assert(!CLaneTraits<Double>::IS_ARRAY, "Real gas schemes are only implemented for one edge at a time.");

 protected:
  using Base::N_DIM;
  static constexpr size_t N_VAR = N_DIM + 2;
  static constexpr size_t N_PRIM_VAR_RECON = N_DIM + 4;
  static constexpr size_t N_PRIM_VAR = Max(Base::N_PRIM_VAR, N_DIM + 5);
  static constexpr size_t N_SEC_VAR = 2;
  using PrimVarType = CCompressiblePrimitives<N_DIM, N_PRIM_VAR, Double>;
  using SecVarType = Vector<Double, N_SEC_VAR>;

  const su2double gamma;
  const bool dynamicGrid;
  const bool muscl;
  const bool lowMachCorr;
  const bool vanAlbada;
  const bool limiter;
  const su2double umusclKappa;
  CFluidModel* const* const fluidModels; /*!< \brief One per thread. */

  template <class... Ts>
  CRealGasUpwindBase(const CConfig& config, unsigned iMesh, const CVariable* turbVars, CFluidModel* const* models,
                     Ts&... args)
      : Base(config, iMesh, turbVars, args...),
        gamma(config.GetGamma()),
        dynamicGrid(config.GetDynamicGrid()),
        muscl(iMesh == MESH_0 && config.GetMUSCLFlow()),
        lowMachCorr(config.LowMachCorrection()),
        vanAlbada(config.GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE),
        limiter(config.GetKindSlopeLimitFlow() != LIMITER::NONE),
        umusclKappa(config.GetMUSCLKappaFlow()),
        fluidModels(models) {
    assert(fluidModels != nullptr);
  }

  /*!
   * \brief MUSCL reconstruction (of interior edges), as for the CNumerics of the schemes. If the reconstruction is
   * not physical, the values of the points are used (and the non-physical edge counter is updated).
   */
  template <class Sides>
  FORCEINLINE void Reconstruct(const CFlowFluxOptions& opt, const Int& iEdge, const Int& iPoint, const Int& jPoint,
                               const Sides& sides, const Vector<Double, N_DIM>& vectorIj,
                               const CPair<PrimVarType>& v1st, const CPair<SecVarType>& s1st, CPair<PrimVarType>& v,
                               CPair<SecVarType>& s) const {
    const auto& nodes = sides.NodesI();
    const auto& gradient = nodes.GetGradientReconstruction();
    const auto& limiters = nodes.GetLimiterPrimitive();
    const passivedouble outlierI =
        static_cast<passivedouble>(nodes.outlierMitigation(iPoint)) / Sides::VariableI::MAX_OUTLIER_MITIGATION;
    const passivedouble outlierJ =
        static_cast<passivedouble>(sides.NodesJ().outlierMitigation(jPoint)) / Sides::VariableI::MAX_OUTLIER_MITIGATION;

    for (size_t iVar = 0; iVar < N_PRIM_VAR_RECON; ++iVar) {
      const Double vIj = v1st.j.all(iVar) - v1st.i.all(iVar);
      Double projI = 0.0, projJ = 0.0;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        projI += gradient(iPoint, iVar, iDim) * vectorIj(iDim);
        projJ += gradient(jPoint, iVar, iDim) * vectorIj(iDim);
      }
      projI = opt.umusclRamp * LimiterHelpers<>::UmusclProjection(projI, vIj, umusclKappa);
      projJ = opt.umusclRamp * LimiterHelpers<>::UmusclProjection(projJ, vIj, umusclKappa);

      Double limI = 1.0, limJ = 1.0;
      if (vanAlbada) {
        limI = LimiterHelpers<>::VanAlbadaFunction(projI, vIj, EPS);
        limJ = LimiterHelpers<>::VanAlbadaFunction(projJ, vIj, EPS);
      } else if (limiter) {
        limI = limiters(iPoint, iVar);
        limJ = limiters(jPoint, iVar);
      }
      limI *= (1 - outlierI);
      limJ *= (1 - outlierJ);

      v.i.all(iVar) = v1st.i.all(iVar) + 0.5 * limI * projI;
      v.j.all(iVar) = v1st.j.all(iVar) - 0.5 * limJ * projJ;
    }

    /*--- Recompute the reconstructed quantities in a thermodynamically consistent way. ---*/
    auto* fluidModel = fluidModels[omp_get_thread_num()];
    RealGasConsistentPrimitives(fluidModel, N_DIM, v.i.all.data(), s.i.data());
    RealGasConsistentPrimitives(fluidModel, N_DIM, v.j.all.data(), s.j.data());
    if (lowMachCorr) RealGasLowMachCorrection(fluidModel, N_DIM, v.i.all.data(), v.j.all.data());

    /*--- Check for non-physical solutions after reconstruction (negative pressure, density, or Roe-averaged speed
     * of sound), if found use the point values. ---*/
    const bool negPresOrRho =
        (v.i.Pressure() < 0.0) || (v.i.Density() < 0.0) || (v.j.Pressure() < 0.0) || (v.j.Density() < 0.0);
    const Double r = sqrt(abs(v.j.Density() / v.i.Density()));
    Double sqVel = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      sqVel += pow((r * v.j.Velocity(iDim) + v.i.Velocity(iDim)) / (r + 1), 2);
    }
    const Double roeEnthalpy = (r * v.j.Enthalpy() + v.i.Enthalpy()) / (r + 1);
    const bool negSoundSpeed = ((gamma - 1) * (roeEnthalpy - 0.5 * sqVel) < 0.0);

    if (nodes.UpdateNonPhysicalEdgeCounter(iEdge, negSoundSpeed || negPresOrRho)) {
      v = v1st;
      s = s1st;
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
   * \brief Implementation of the flux (see CUpwindBase::ComputeFlux).
   */
  template <class Sides, class Assembly>
  FORCEINLINE void ComputeFlux(const CFlowFluxOptions& opt, const Int iFace, const Sides& sides,
                               const Assembly& assemble) const {
    const auto iPoint = sides.PointI(iFace);
    const auto jPoint = sides.PointJ(iFace);

    const auto vectorIj = DistanceVector<N_DIM>(iPoint, sides.CoordI(), jPoint, sides.CoordJ());
    const auto normal = GatherVariables<N_DIM>(iFace, sides.Normals());
    const auto area = Norm(normal);
    Vector<Double, N_DIM> unitNormal;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) unitNormal(iDim) = normal(iDim) / area;

    CPair<PrimVarType> v1st;
    v1st.i.all = GatherVariables<N_PRIM_VAR>(iPoint, sides.NodesI().GetPrimitive());
    v1st.j.all = GatherVariables<N_PRIM_VAR>(jPoint, sides.NodesJ().GetPrimitive());
    CPair<SecVarType> s1st;
    s1st.i = GatherVariables<N_SEC_VAR>(iPoint, sides.NodesI().GetSecondary());
    s1st.j = GatherVariables<N_SEC_VAR>(jPoint, sides.NodesJ().GetSecondary());

    auto v = v1st;
    auto s = s1st;
    if (opt.muscl) {
      assert(static_cast<const void*>(&sides.NodesI()) == static_cast<const void*>(&sides.NodesJ()));
      Reconstruct(opt, iFace, iPoint, jPoint, sides, vectorIj, v1st, s1st, v, s);
    }

    Vector<Double, N_VAR> flux;
    Matrix<Double, N_VAR, N_VAR> jacI, jacJ;
    if (opt.convective) {
      static_cast<const Derived*>(this)->FinalizeFlux(flux, jacI, jacJ, opt, area, unitNormal, normal, v, s, iPoint,
                                                      jPoint, sides);
    } else {
      ZeroFluxAndJacobians(opt.implicit, flux, jacI, jacJ);
    }

    Base::ViscousTerms(iFace, iPoint, jPoint, sides, v1st, vectorIj, area, unitNormal, opt, flux, jacI, jacJ);

    assemble(iPoint, jPoint, flux, jacI, jacJ);
  }

 protected:
  /*!
   * \brief The thermodynamic state of one side used by the schemes.
   */
  struct CState {
    const Double* velocity;
    Double sqVel, pressure, density, enthalpy, energy, staticEnthalpy, staticEnergy, kappa, chi;
    Double cons[N_VAR];
  };

  FORCEINLINE static CState GetState(const PrimVarType& v, const SecVarType& s) {
    CState st;
    st.velocity = v.Velocity();
    st.sqVel = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) st.sqVel += st.velocity[iDim] * st.velocity[iDim];
    st.pressure = v.Pressure();
    st.density = v.Density();
    st.enthalpy = v.Enthalpy();
    st.energy = st.enthalpy - st.pressure / st.density;
    st.staticEnthalpy = st.enthalpy - 0.5 * st.sqVel;
    st.staticEnergy = st.staticEnthalpy - st.pressure / st.density;
    st.kappa = s(1) / st.density;
    st.chi = s(0) - st.kappa * st.staticEnergy;
    st.cons[0] = st.density;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) st.cons[iDim + 1] = st.density * st.velocity[iDim];
    st.cons[N_VAR - 1] = st.density * st.energy;
    return st;
  }

  /*!
   * \brief Rows of a static matrix, to call the functions of CompressibleFlow.
   */
  struct CRows {
    Double data[N_VAR][N_VAR];
    Double* rows[N_VAR];
    FORCEINLINE CRows() {
      for (size_t i = 0; i < N_VAR; ++i) rows[i] = data[i];
    }
    FORCEINLINE operator Double**() { return rows; }
  };

  template <class Sides>
  FORCEINLINE Double ProjGridVel(const Int& iPoint, const Int& jPoint, const Sides& sides,
                                 const Vector<Double, N_DIM>& direction) const {
    if (!dynamicGrid) return 0.0;
    const auto gridVelI = GatherVariables<N_DIM>(iPoint, sides.GridVelI());
    const auto gridVelJ = GatherVariables<N_DIM>(jPoint, sides.GridVelJ());
    Double proj = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) proj += 0.5 * (gridVelI(iDim) + gridVelJ(iDim)) * direction(iDim);
    return proj;
  }
};

/*!
 * \class CRealGasRoeScheme
 * \ingroup ConvDiscr
 * \brief Roe scheme for real gases (see Vinokur and Montagne, JCP 1990).
 */
template <class Decorator>
class CRealGasRoeScheme : public CRealGasUpwindBase<CRealGasRoeScheme<Decorator>, Decorator> {
 public:
  using Base = CRealGasUpwindBase<CRealGasRoeScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 private:
  using Base::N_DIM;
  using Base::N_VAR;
  using typename Base::CRows;
  using typename Base::CState;
  using typename Base::PrimVarType;
  using typename Base::SecVarType;
  const su2double kappa;
  const su2double entropyFix;
  /*!
   * \brief Whether the dissipation is P|Lambda|P^-1 dU (implicit methods) or the wave amplitudes (explicit). For real
   * gases the two are not the same flux, so the form is fixed by the time integration of the flow, and not by
   * CFlowFluxOptions::implicit, which multigrid turns off to compute the forcing terms (without Jacobians).
   */
  const bool implicitForm;

 public:
  template <class... Ts>
  CRealGasRoeScheme(const CConfig& config, Ts&... args)
      : Base(config, args...),
        kappa(config.GetRoeKappa()),
        entropyFix(config.GetEntropyFixCoeff()),
        implicitForm(config.GetKindTimeIntSchemeFlow() == EULER_IMPLICIT) {}

  template <class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>& normal,
                                const CPair<PrimVarType>& v, const CPair<SecVarType>& s, const Int& iPoint,
                                const Int& jPoint, const Sides& sides) const {
    const auto stI = Base::GetState(v.i, s.i);
    const auto stJ = Base::GetState(v.j, s.j);

    /*--- Roe-averaged variables. ---*/
    const Double r = sqrt(abs(stJ.density / stI.density));
    const Double roeDensity = r * stI.density;
    Double roeVelocity[N_DIM], sqVel = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      roeVelocity[iDim] = (r * stJ.velocity[iDim] + stI.velocity[iDim]) / (r + 1);
      sqVel += roeVelocity[iDim] * roeVelocity[iDim];
    }
    Double roeEnthalpy = (r * stJ.enthalpy + stI.enthalpy) / (r + 1);
    Double roeKappa = 0.5 * (stI.kappa + stJ.kappa);
    roeKappa = (stI.kappa + stJ.kappa + 4 * roeKappa) / 6;
    Double roeChi = 0.5 * (stI.chi + stJ.chi);
    roeChi = (stI.chi + stJ.chi + 4 * roeChi) / 6;
    const Double roeSoundSpeed2 = roeChi + roeKappa * (roeEnthalpy - 0.5 * sqVel);

    if (roeSoundSpeed2 <= 0.0) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        flux(iVar) = 0.0;
        for (size_t jVar = 0; jVar < N_VAR; ++jVar) jacI(iVar, jVar) = jacJ(iVar, jVar) = 0.0;
      }
      return;
    }
    Double roeSoundSpeed = sqrt(roeSoundSpeed2);

    Double projFluxI[N_VAR], projFluxJ[N_VAR];
    CompressibleFlow::GetInviscidProjFlux(N_DIM, &stI.density, stI.velocity, &stI.pressure, &stI.enthalpy,
                                          normal.data(), projFluxI);
    CompressibleFlow::GetInviscidProjFlux(N_DIM, &stJ.density, stJ.velocity, &stJ.pressure, &stJ.enthalpy,
                                          normal.data(), projFluxJ);

    CRows pTensor;
    CompressibleFlow::GetPMatrix(N_DIM, &roeDensity, roeVelocity, &roeSoundSpeed, &roeEnthalpy, &roeChi, &roeKappa,
                                 unitNormal.data(), pTensor);

    Double projVelocity = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) projVelocity += roeVelocity[iDim] * unitNormal(iDim);
    projVelocity -= Base::ProjGridVel(iPoint, jPoint, sides, unitNormal);

    /*--- Flow eigenvalues with Mavriplis' entropy correction. ---*/
    Double lambda[N_VAR];
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) lambda[iDim] = projVelocity;
    lambda[N_VAR - 2] = projVelocity + roeSoundSpeed;
    lambda[N_VAR - 1] = projVelocity - roeSoundSpeed;
    const Double maxLambda = abs(projVelocity) + roeSoundSpeed;
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) lambda[iVar] = fmax(abs(lambda[iVar]), entropyFix * maxLambda);

    const Double projGridVelArea = Base::ProjGridVel(iPoint, jPoint, sides, normal);

    if (!implicitForm) {
      /*--- Wave amplitudes (characteristics). ---*/
      Double deltaVel[N_DIM], projDeltaVel = 0.0;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        deltaVel[iDim] = stJ.velocity[iDim] - stI.velocity[iDim];
        projDeltaVel += deltaVel[iDim] * normal(iDim);
      }
      const Double deltaP = stJ.pressure - stI.pressure;
      const Double deltaRho = stJ.density - stI.density;
      projDeltaVel = projDeltaVel / area;

      Double deltaWave[N_VAR];
      const Double entropyWave = deltaRho - deltaP / (roeSoundSpeed * roeSoundSpeed);
      if (N_DIM == 2) {
        deltaWave[0] = entropyWave;
        deltaWave[1] = unitNormal(1) * deltaVel[0] - unitNormal(0) * deltaVel[1];
      } else {
        /*--- In 3D the first 3 columns of the P matrix combine the entropy and shear waves, weighted by the
         * normal, so the amplitudes are n * entropyWave + deltaVel x n. ---*/
        for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
          const size_t j = (iDim + 1) % N_DIM, k = (iDim + 2) % N_DIM;
          deltaWave[iDim] = unitNormal(iDim) * entropyWave + deltaVel[j] * unitNormal(k) - deltaVel[k] * unitNormal(j);
        }
      }
      deltaWave[N_VAR - 2] = projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);
      deltaWave[N_VAR - 1] = -projDeltaVel + deltaP / (roeDensity * roeSoundSpeed);

      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        flux(iVar) = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
        for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
          flux(iVar) -= 0.5 * lambda[jVar] * deltaWave[jVar] * pTensor.rows[iVar][jVar] * area;
        }
      }
      if (Base::dynamicGrid) {
        for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
          flux(iVar) -= projGridVelArea * 0.5 * (stI.cons[iVar] + stJ.cons[iVar]);
        }
      }
      return;
    }

    CRows invPTensor, projJacI, projJacJ;
    CompressibleFlow::GetPMatrixInv(N_DIM, invPTensor, &roeDensity, roeVelocity, &roeSoundSpeed, &roeChi, &roeKappa,
                                    unitNormal.data());

    /*--- Jacobians of the inviscid flux, scaled by 0.5 because flux ~ 0.5*(fc_i+fc_j)*Normal. ---*/
    CompressibleFlow::GetInviscidProjJac(N_DIM, stI.velocity, &stI.enthalpy, &stI.chi, &stI.kappa, normal.data(), 0.5,
                                         projJacI);
    CompressibleFlow::GetInviscidProjJac(N_DIM, stJ.velocity, &stJ.enthalpy, &stJ.chi, &stJ.kappa, normal.data(), 0.5,
                                         projJacJ);

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      flux(iVar) = 0.5 * (projFluxI[iVar] + projFluxJ[iVar]);
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        jacI(iVar, jVar) = projJacI.rows[iVar][jVar];
        jacJ(iVar, jVar) = projJacJ.rows[iVar][jVar];

        /*--- Compute |Proj_ModJac_Tensor| = P x |Lambda| x inverse P. ---*/
        Double projModJacTensor = 0.0;
        for (size_t kVar = 0; kVar < N_VAR; ++kVar) {
          projModJacTensor += pTensor.rows[iVar][kVar] * lambda[kVar] * invPTensor.rows[kVar][jVar];
        }
        const Double diffU = stJ.cons[jVar] - stI.cons[jVar];
        flux(iVar) -= (1.0 - kappa) * projModJacTensor * diffU * area;
        jacI(iVar, jVar) += (1.0 - kappa) * projModJacTensor * area;
        jacJ(iVar, jVar) -= (1.0 - kappa) * projModJacTensor * area;
      }
    }
    if (Base::dynamicGrid) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        flux(iVar) -= projGridVelArea * 0.5 * (stI.cons[iVar] + stJ.cons[iVar]);
        jacI(iVar, iVar) -= 0.5 * projGridVelArea;
        jacJ(iVar, iVar) -= 0.5 * projGridVelArea;
      }
    }
  }
};

/*!
 * \class CRealGasHLLCScheme
 * \ingroup ConvDiscr
 * \brief HLLC scheme for real gases, with the Roe average of Vinokur and Montagne.
 */
template <class Decorator>
class CRealGasHLLCScheme : public CRealGasUpwindBase<CRealGasHLLCScheme<Decorator>, Decorator> {
 public:
  using Base = CRealGasUpwindBase<CRealGasHLLCScheme<Decorator>, Decorator>;
  using Double = typename Base::Double;
  using Int = typename Base::Int;

 private:
  using Base::N_DIM;
  using Base::N_VAR;
  using typename Base::CRows;
  using typename Base::CState;
  using typename Base::PrimVarType;
  using typename Base::SecVarType;

 public:
  template <class... Ts>
  CRealGasHLLCScheme(Ts&... args) : Base(args...) {}

  template <class Sides>
  FORCEINLINE void FinalizeFlux(Vector<Double, N_VAR>& flux, Matrix<Double, N_VAR, N_VAR>& jacI,
                                Matrix<Double, N_VAR, N_VAR>& jacJ, const CFlowFluxOptions& opt, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const Vector<Double, N_DIM>&,
                                const CPair<PrimVarType>& v, const CPair<SecVarType>& s, const Int& iPoint,
                                const Int& jPoint, const Sides& sides) const {
    const auto stI = Base::GetState(v.i, s.i);
    const auto stJ = Base::GetState(v.j, s.j);
    const Double* velocityI = stI.velocity;
    const Double* velocityJ = stJ.velocity;
    const Double &densityI = stI.density, &densityJ = stJ.density;
    const Double &pressureI = stI.pressure, &pressureJ = stJ.pressure;
    const Double &enthalpyI = stI.enthalpy, &enthalpyJ = stJ.enthalpy;
    const Double &kappaI = stI.kappa, &kappaJ = stJ.kappa;
    const Double &sqVelI = stI.sqVel, &sqVelJ = stJ.sqVel;

    /*--- The static energies of HLLC are computed from the energies. ---*/
    const Double staticEnergyI = stI.energy - 0.5 * sqVelI;
    const Double staticEnergyJ = stJ.energy - 0.5 * sqVelJ;
    const Double chiIs = s.i(0) - kappaI * staticEnergyI;
    const Double chiJs = s.j(0) - kappaJ * staticEnergyJ;

    Double soundSpeedI = sqrt(chiIs + stI.staticEnthalpy * kappaI);
    Double soundSpeedJ = sqrt(chiJs + stJ.staticEnthalpy * kappaJ);

    Double projVelocityI = 0.0, projVelocityJ = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      projVelocityI += velocityI[iDim] * unitNormal(iDim);
      projVelocityJ += velocityJ[iDim] * unitNormal(iDim);
    }

    /*--- Projected grid velocity. ---*/
    const Double projInterfaceVel = Base::ProjGridVel(iPoint, jPoint, sides, unitNormal);
    if (Base::dynamicGrid) {
      soundSpeedI -= projInterfaceVel;
      soundSpeedJ += projInterfaceVel;
      projVelocityI -= projInterfaceVel;
      projVelocityJ -= projInterfaceVel;
    }

    /*--- Roe's averaging. ---*/
    const Double rrho = (sqrt(densityI) + sqrt(densityJ));
    Double sqVelRoe = 0.0, roeProjVelocity = -projInterfaceVel;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      const Double roeVelocity = (velocityI[iDim] * sqrt(densityI) + velocityJ[iDim] * sqrt(densityJ)) / rrho;
      sqVelRoe += roeVelocity * roeVelocity;
      roeProjVelocity += roeVelocity * unitNormal(iDim);
    }
    Double roeKappa = 0.5 * (kappaI + kappaJ);
    Double roeChi = 0.5 * (chiIs + chiJs);
    const Double roeEnthalpy = (sqrt(densityJ) * enthalpyJ + sqrt(densityI) * enthalpyI) / rrho;

    /*--- Vinokur-Montagne correction of the averages. ---*/
    {
      const Double staticEnthalpyI = enthalpyI - 0.5 * sqVelI;
      const Double staticEnthalpyJ = enthalpyJ - 0.5 * sqVelJ;
      const Double deltaRho = densityJ - densityI;
      const Double deltaP = pressureJ - pressureI;
      const Double roeKappaStaticEnthalpy = 0.5 * (staticEnthalpyI * kappaI + staticEnthalpyJ * kappaJ);
      const Double sv = roeChi + roeKappaStaticEnthalpy;
      const Double d = sv * sv * deltaRho * deltaRho + deltaP * deltaP;
      const Double deltaRhoStaticEnergy = densityJ * staticEnergyJ - densityI * staticEnergyI;
      const Double errP = deltaP - roeChi * deltaRho - roeKappa * deltaRhoStaticEnergy;
      if (abs((d - deltaP * errP) / densityI) > 1e-3 && abs(deltaRho / densityI) > 1e-3 && sv / densityI > 1e-3) {
        roeKappa = (d * roeKappa) / (d - deltaP * errP);
        roeChi = (d * roeChi + sv * sv * deltaRho * errP) / (d - deltaP * errP);
      }
    }
    const Double roeSoundSpeed = sqrt(roeChi + roeKappa * (roeEnthalpy - 0.5 * sqVelRoe)) - projInterfaceVel;

    /*--- Wave speeds, speed of the contact surface, and pressure of the star states. ---*/
    const Double sL = fmin(roeProjVelocity - roeSoundSpeed, projVelocityI - soundSpeedI);
    const Double sR = fmax(roeProjVelocity + roeSoundSpeed, projVelocityJ + soundSpeedJ);
    const Double rho = densityJ * (sR - projVelocityJ) - densityI * (sL - projVelocityI);
    const Double sM = (pressureI - pressureJ - densityI * projVelocityI * (sL - projVelocityI) +
                       densityJ * projVelocityJ * (sR - projVelocityJ)) /
                      rho;
    const Double pStar = densityJ * (projVelocityJ - sR) * (projVelocityJ - sM) + pressureJ;

    Double intermediateState[N_VAR];
    const bool leftSide = sM > 0.0;
    const bool supersonic = leftSide ? (sL > 0.0) : (sR < 0.0);

    if (supersonic) {
      const auto& st = leftSide ? stI : stJ;
      const Double& projVel = leftSide ? projVelocityI : projVelocityJ;
      flux(0) = st.density * projVel;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        flux(iDim + 1) = st.density * st.velocity[iDim] * projVel + st.pressure * unitNormal(iDim);
      }
      flux(N_VAR - 1) = st.enthalpy * st.density * projVel;
    } else {
      /*--- Flux of the star state of the upwind side. ---*/
      const auto& st = leftSide ? stI : stJ;
      const Double& projVel = leftSide ? projVelocityI : projVelocityJ;
      const Double sO = leftSide ? sL : sR;
      const Double rhoS = (sO - projVel) / (sO - sM);
      intermediateState[0] = rhoS * st.density;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        intermediateState[iDim + 1] =
            rhoS * (st.density * st.velocity[iDim] + (pStar - st.pressure) / (sO - projVel) * unitNormal(iDim));
      }
      intermediateState[N_VAR - 1] =
          rhoS * (st.density * st.energy - (st.pressure * projVel - pStar * sM) / (sO - projVel));
      flux(0) = sM * intermediateState[0];
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        flux(iDim + 1) = sM * intermediateState[iDim + 1] + pStar * unitNormal(iDim);
      }
      flux(N_VAR - 1) = sM * (intermediateState[N_VAR - 1] + pStar) + pStar * projInterfaceVel;
    }
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) flux(iVar) *= area;

    if (!opt.implicit) return;

    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) jacI(iVar, jVar) = jacJ(iVar, jVar) = 0.0;
    }

    if (supersonic) {
      /*--- Jacobian of the upwind state. ---*/
      CRows projJac;
      if (leftSide) {
        CompressibleFlow::GetInviscidProjJac(N_DIM, velocityI, &enthalpyI, &chiIs, &kappaI, unitNormal.data(), 1.0,
                                             projJac);
      } else {
        CompressibleFlow::GetInviscidProjJac(N_DIM, velocityJ, &enthalpyJ, &chiJs, &kappaJ, unitNormal.data(), 1.0,
                                             projJac);
      }
      auto& jac = leftSide ? jacI : jacJ;
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        for (size_t jVar = 0; jVar < N_VAR; ++jVar) jac(iVar, jVar) = projJac.rows[iVar][jVar] * area;
      }
      return;
    }

    const Double eStar = intermediateState[N_VAR - 1];
    const Double omega = 1 / ((leftSide ? sL : sR) - sM);
    const Double omegaSM = omega * sM;
    Double dPIDU[N_VAR], dSmDU[N_VAR], drhoStarDU[N_VAR], dpStarDU[N_VAR], dEStarDU[N_VAR];

    /*--- Pressure derivatives d/dU (PI) of a side, dp/drho = chi + kappa * v^2 / 2 (as in GetInviscidProjJac). ---*/
    auto pressureDerivatives = [&](const CState& st, const Double& chi) {
      dPIDU[0] = chi + 0.5 * st.kappa * st.sqVel;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) dPIDU[iDim + 1] = -st.kappa * st.velocity[iDim];
      dPIDU[N_VAR - 1] = st.kappa;
    };

    /*--- Jacobian of the star state w.r.t. the upwind side (o) and the other side (t). ---*/
    auto upwindJacobian = [&](const CState& st, const Double& projVel, const Double& sO,
                              Matrix<Double, N_VAR, N_VAR>& jac) {
      drhoStarDU[0] = omega * (sO + intermediateState[0] * dSmDU[0]);
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        drhoStarDU[iDim + 1] = omega * (-unitNormal(iDim) + intermediateState[0] * dSmDU[iDim + 1]);
      }
      drhoStarDU[N_VAR - 1] = omega * intermediateState[0] * dSmDU[N_VAR - 1];

      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        dEStarDU[iVar] = omega * (sM * dpStarDU[iVar] + (eStar + pStar) * dSmDU[iVar]);
      }
      dEStarDU[0] += omega * projVel * (st.enthalpy - dPIDU[0]);
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        dEStarDU[iDim + 1] += omega * (-unitNormal(iDim) * st.enthalpy - projVel * dPIDU[iDim + 1]);
      }
      dEStarDU[N_VAR - 1] += omega * (sO - projVel - projVel * dPIDU[N_VAR - 1]);

      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        jac(0, iVar) = sM * drhoStarDU[iVar] + intermediateState[0] * dSmDU[iVar];
      }
      for (size_t jDim = 0; jDim < N_DIM; ++jDim) {
        for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
          jac(jDim + 1, iVar) =
              (omegaSM + 1) * (unitNormal(jDim) * dpStarDU[iVar] + intermediateState[jDim + 1] * dSmDU[iVar]);
        }
        jac(jDim + 1, 0) += omegaSM * st.velocity[jDim] * projVel;
        jac(jDim + 1, jDim + 1) += omegaSM * (sO - projVel);
        for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
          jac(jDim + 1, iDim + 1) -= omegaSM * st.velocity[jDim] * unitNormal(iDim);
        }
        for (size_t iVar = 0; iVar < N_VAR; ++iVar) jac(jDim + 1, iVar) -= omegaSM * dPIDU[iVar] * unitNormal(jDim);
      }
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        jac(N_VAR - 1, iVar) = sM * (dEStarDU[iVar] + dpStarDU[iVar]) + (eStar + pStar) * dSmDU[iVar];
      }
    };
    auto downwindJacobian = [&](Matrix<Double, N_VAR, N_VAR>& jac) {
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        dEStarDU[iVar] = omega * (sM * dpStarDU[iVar] + (eStar + pStar) * dSmDU[iVar]);
      }
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) jac(0, iVar) = intermediateState[0] * (omegaSM + 1) * dSmDU[iVar];
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
          jac(iDim + 1, iVar) =
              (omegaSM + 1) * (intermediateState[iDim + 1] * dSmDU[iVar] + unitNormal(iDim) * dpStarDU[iVar]);
        }
      }
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
        jac(N_VAR - 1, iVar) = sM * (dEStarDU[iVar] + dpStarDU[iVar]) + (eStar + pStar) * dSmDU[iVar];
      }
    };

    /*--- d/dU_L (Sm) and d/dU_R (Sm), the left one has the same form in both cases. ---*/
    auto leftSm = [&]() {
      pressureDerivatives(stI, chiIs);
      dSmDU[0] = (-projVelocityI * projVelocityI + sM * sL + dPIDU[0]) / rho;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        dSmDU[iDim + 1] = (unitNormal(iDim) * (2 * projVelocityI - sL - sM) + dPIDU[iDim + 1]) / rho;
      }
      dSmDU[N_VAR - 1] = dPIDU[N_VAR - 1] / rho;
    };
    auto rightSm = [&]() {
      pressureDerivatives(stJ, chiJs);
      dSmDU[0] = -(-projVelocityJ * projVelocityJ + sM * sR + dPIDU[0]) / rho;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        dSmDU[iDim + 1] = -(unitNormal(iDim) * (2 * projVelocityJ - sR - sM) + dPIDU[iDim + 1]) / rho;
      }
      dSmDU[N_VAR - 1] = -dPIDU[N_VAR - 1] / rho;
    };

    if (leftSide) {
      /*--- Left star state, upwind Jacobian (left) then downwind (right). ---*/
      leftSm();
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) dpStarDU[iVar] = densityI * (sR - projVelocityJ) * dSmDU[iVar];
      upwindJacobian(stI, projVelocityI, sL, jacI);
      rightSm();
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) dpStarDU[iVar] = densityJ * (sL - projVelocityI) * dSmDU[iVar];
      downwindJacobian(jacJ);
    } else {
      /*--- Right star state, downwind Jacobian (left) then upwind (right). ---*/
      leftSm();
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) dpStarDU[iVar] = densityI * (sR - projVelocityJ) * dSmDU[iVar];
      downwindJacobian(jacI);
      rightSm();
      for (size_t iVar = 0; iVar < N_VAR; ++iVar) dpStarDU[iVar] = densityJ * (sL - projVelocityI) * dSmDU[iVar];
      upwindJacobian(stJ, projVelocityJ, sR, jacJ);
    }

    /*--- Scale Jacobians by area (from flux *= area). ---*/
    for (size_t iVar = 0; iVar < N_VAR; ++iVar) {
      for (size_t jVar = 0; jVar < N_VAR; ++jVar) {
        jacI(iVar, jVar) *= area;
        jacJ(iVar, jVar) *= area;
      }
    }
  }
};
