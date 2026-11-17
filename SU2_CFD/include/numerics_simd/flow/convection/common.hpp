/*!
 * \file common.hpp
 * \brief Common convection-related methods.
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

#include "../../../numerics/util.hpp"
#include "../variables.hpp"
#include "../sides.hpp"

/*!
 * \brief Retrieve primitive variables for points i/j, reconstructing them if needed.
 * \note Density and enthalpy are recomputed from ideal gas EOS.
 * \param[in] iEdge - Edge, indexes the non-physical edge counter (of side i).
 * \param[in] iPoint, jPoint, sides - The nodes of the edge and their data.
 * \param[in] gamma - Heat capacity ratio.
 * \param[in] gasConst - Specific gas constant.
 * \param[in] muscl - If true, reconstruct, else simply fetch.
 * \param[in] lowMachCorr - If true, apply the low-Mach correction of the velocities to the reconstruction.
 * \param[in] kappa - Blending coefficient for MUSCL reconstruction.
 * \param[in] umusclRamp - MUSCL 1st-2nd order ramp times Newton-Krylov relaxation.
 * \param[in] limiterType - Type of flux limiter.
 * \param[in] v1st - Pair of compressible flow primitives for nodes i,j.
 * \param[in] vectorIj - Distance vector from i to j.
 * \param[out] nonPhysical - Signals that the edge is treated as non-physical.
 * \return Pair of primitive variables.
 */
template <class ReconVarType, class PrimVarType, size_t nDim, class Sides, class Double, class Int>
FORCEINLINE CPair<ReconVarType> ReconstructPrimitives(const Int& iEdge, const Int& iPoint, const Int& jPoint,
                                                      const Sides& sides, const su2double& gamma,
                                                      const su2double& gasConst, const bool muscl,
                                                      const bool lowMachCorr, const su2double& kappa,
                                                      const su2double& umusclRamp, const LIMITER limiterType,
                                                      const CPair<PrimVarType>& v1st,
                                                      const Vector<Double, nDim>& vectorIj, Double& nonPhysical) {
  static_assert(ReconVarType::N_VAR <= PrimVarType::N_VAR);

  /*--- Reconstruction reads the gradients of both points from one container (it is not used on boundaries). ---*/
  const auto& solution = sides.NodesI();
  const auto& gradients = solution.GetGradientReconstruction();
  const auto& limiters = solution.GetLimiterPrimitive();

  CPair<ReconVarType> v;

  for (size_t iVar = 0; iVar < ReconVarType::N_VAR; ++iVar) {
    v.i.all(iVar) = v1st.i.all(iVar);
    v.j.all(iVar) = v1st.j.all(iVar);
  }

  if (muscl) {
    assert(static_cast<const void*>(&sides.NodesI()) == static_cast<const void*>(&sides.NodesJ()));
    /*--- Reconstruct density and enthalpy without using their gradients. ---*/
    constexpr auto nVarGrad = ReconVarType::N_VAR - 2;
    Reconstruct<nVarGrad>(iPoint, jPoint, vectorIj, gradients, limiters, limiterType, 0, v, kappa, umusclRamp);
    /*--- Recompute density using the reconstructed pressure and temperature. ---*/
    v.i.Density() = v.i.Pressure() / (gasConst * v.i.Temperature());
    v.j.Density() = v.j.Pressure() / (gasConst * v.j.Temperature());

    /*--- Reconstruct enthalpy using dH/dT = Cp and dH/dv = v. Recomputing enthalpy would cause
     * stability issues because we use rho E = rho H - P, which loses its relation to temperature
     * if both rho and H are recomputed. This only seems to be an issue for wall-function meshes.
     * NOTE: This "one-sided" reconstruction does not lose much of the U-MUSCL benefit, because
     * the static enthalpy is linear, and for the KE term we do the equivalent of using the
     * average dH/dv, which is exact for quadratic functions. ---*/
    const su2double cp = gasConst * gamma / (gamma - 1);
    v.i.Enthalpy() += cp * (v.i.Temperature() - v1st.i.Temperature());
    v.j.Enthalpy() += cp * (v.j.Temperature() - v1st.j.Temperature());
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      v.i.Enthalpy() += 0.5 * (pow(v.i.Velocity(iDim), 2) - pow(v1st.i.Velocity(iDim), 2));
      v.j.Enthalpy() += 0.5 * (pow(v.j.Velocity(iDim), 2) - pow(v1st.j.Velocity(iDim), 2));
    }

    /*--- Low-Mach number correction (Rieper, JCP 2011) of the reconstructed velocities, the change in kinetic
     * energy is added to the enthalpy (see above). The speed of sound is that of the reconstructed temperature
     * (abs avoids NaN in non-physical reconstructions, which are reverted below). ---*/
    if (lowMachCorr) {
      const Double machI = sqrt(SquaredNorm<nDim>(v.i.Velocity()) / abs(gamma * gasConst * v.i.Temperature()));
      const Double machJ = sqrt(SquaredNorm<nDim>(v.j.Velocity()) / abs(gamma * gasConst * v.j.Temperature()));
      const Double z = fmin(fmax(machI, machJ), 1.0);
      for (size_t iDim = 0; iDim < nDim; ++iDim) {
        const Double velAvg = 0.5 * (v.i.Velocity(iDim) + v.j.Velocity(iDim));
        const Double velDiff = 0.5 * z * (v.i.Velocity(iDim) - v.j.Velocity(iDim));
        const Double velI = velAvg + velDiff;
        const Double velJ = velAvg - velDiff;
        v.i.Enthalpy() += 0.5 * (pow(velI, 2) - pow(v.i.Velocity(iDim), 2));
        v.j.Enthalpy() += 0.5 * (pow(velJ, 2) - pow(v.j.Velocity(iDim), 2));
        v.i.Velocity(iDim) = velI;
        v.j.Velocity(iDim) = velJ;
      }
    }

    /*--- Detect a non-physical reconstruction based on negative pressure or density. ---*/
    const Double negPOrRho = fmax(fmin(v.i.Pressure(), v.j.Pressure()) < 0.0, fmin(v.i.Density(), v.j.Density()) < 0.0);
    /*--- Test the sign of the Roe-averaged speed of sound. ---*/
    const Double r = sqrt(abs(v.j.Density() / v.i.Density()));
    /*--- Delay dividing by r+1 until comparing enthalpy and velocity magnitude. ---*/
    const Double enthalpy = r * v.j.Enthalpy() + v.i.Enthalpy();
    Double vSquared = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      vSquared += pow(r * v.j.Velocity(iDim) + v.i.Velocity(iDim), 2);
    }
    /*--- Multiply enthalpy by r+1 since v^2 was not divided by (r+1)^2.
     * Note: a = sqrt((gamma-1) * (H - 0.5 * v^2)) ---*/
    const Double negSoundSpeed = enthalpy * (r + 1) < 0.5 * vSquared;

    /*--- Revert to first order if the state is non-physical. ---*/
    nonPhysical = fmax(negPOrRho, negSoundSpeed);
    /*--- Handle SIMD dimensions 1 by 1. ---*/
    for (size_t k = 0; k < CLaneTraits<Double>::SIZE; ++k) {
      auto& nonPhysicalK = Lane(nonPhysical, k);
      nonPhysicalK = solution.UpdateNonPhysicalEdgeCounter(Lane(iEdge, k), nonPhysicalK);
      nonPhysicalK = fmax(nonPhysicalK, fmax(sides.NodesI().outlierMitigation(Lane(iPoint, k)),
                                             sides.NodesJ().outlierMitigation(Lane(jPoint, k))) /
                                            Sides::VariableI::MAX_OUTLIER_MITIGATION);
    }
    for (size_t iVar = 0; iVar < ReconVarType::N_VAR; ++iVar) {
      v.i.all(iVar) = nonPhysical * v1st.i.all(iVar) + (1 - nonPhysical) * v.i.all(iVar);
      v.j.all(iVar) = nonPhysical * v1st.j.all(iVar) + (1 - nonPhysical) * v.j.all(iVar);
    }
  } else {
    nonPhysical = 0;
  }
  return v;
}

/*!
 * \brief Compute and return the P tensor (compressible flow, ideal gas).
 */
template <size_t nDim, class RandomAccessIterator, class Double>
FORCEINLINE Matrix<Double, nDim + 2, nDim + 2> PMatrix(const CNonDeduced<Double>& gamma, const Double& density,
                                                       const RandomAccessIterator& velocity, const Double& projVel,
                                                       const Double& speedSound, const Vector<Double, nDim>& normal) {
  Matrix<Double, nDim + 2, nDim + 2> pMat;
  const Double vel2 = 0.5 * SquaredNorm<nDim>(velocity);

  if (nDim == 2) {
    pMat(0, 0) = 1.0;
    pMat(0, 1) = 0.0;

    pMat(1, 0) = velocity[0];
    pMat(1, 1) = density * normal(1);

    pMat(2, 0) = velocity[1];
    pMat(2, 1) = -density * normal(0);

    pMat(3, 0) = vel2;
    pMat(3, 1) = density * (velocity[0] * normal(1) - velocity[1] * normal(0));
  } else {
    pMat(0, 0) = normal(0);
    pMat(0, 1) = normal(1);
    pMat(0, 2) = normal(2);

    pMat(1, 0) = velocity[0] * normal(0);
    pMat(1, 1) = velocity[0] * normal(1) - density * normal(2);
    pMat(1, 2) = velocity[0] * normal(2) + density * normal(1);

    pMat(2, 0) = velocity[1] * normal(0) + density * normal(2);
    pMat(2, 1) = velocity[1] * normal(1);
    pMat(2, 2) = velocity[1] * normal(2) - density * normal(0);

    pMat(3, 0) = velocity[2] * normal(0) - density * normal(1);
    pMat(3, 1) = velocity[2] * normal(1) + density * normal(0);
    pMat(3, 2) = velocity[2] * normal(2);

    pMat(4, 0) = vel2 * normal(0) + density * (velocity[1] * normal(2) - velocity[2] * normal(1));
    pMat(4, 1) = vel2 * normal(1) - density * (velocity[0] * normal(2) - velocity[2] * normal(0));
    pMat(4, 2) = vel2 * normal(2) + density * (velocity[0] * normal(1) - velocity[1] * normal(0));
  }

  /*--- Last two columns. ---*/

  const Double rhoOn2 = 0.5 * density;
  const Double rhoOnTwoC = rhoOn2 / speedSound;
  pMat(0, nDim) = rhoOnTwoC;
  pMat(0, nDim + 1) = rhoOnTwoC;

  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    pMat(iDim + 1, nDim) = rhoOnTwoC * velocity[iDim] + rhoOn2 * normal(iDim);
    pMat(iDim + 1, nDim + 1) = rhoOnTwoC * velocity[iDim] - rhoOn2 * normal(iDim);
  }

  pMat(nDim + 1, nDim) = rhoOnTwoC * vel2 + rhoOn2 * (projVel + speedSound / (gamma - 1));
  pMat(nDim + 1, nDim + 1) = rhoOnTwoC * vel2 - rhoOn2 * (projVel - speedSound / (gamma - 1));

  return pMat;
}

/*!
 * \brief Compute and return the inverse P tensor (compressible flow, ideal gas).
 */
template <size_t nDim, class RandomAccessIterator, class Double>
FORCEINLINE Matrix<Double, nDim + 2, nDim + 2> PMatrixInv(const CNonDeduced<Double>& gamma, const Double& density,
                                                          const RandomAccessIterator& velocity, const Double& projVel,
                                                          const Double& speedSound,
                                                          const Vector<Double, nDim>& normal) {
  Matrix<Double, nDim + 2, nDim + 2> pMatInv;

  const Double c2 = pow(speedSound, 2);
  const Double vel2 = 0.5 * SquaredNorm<nDim>(velocity);
  const Double oneOnRho = 1 / density;

  if (nDim == 2) {
    Double tmp = (gamma - 1) / c2;
    pMatInv(0, 0) = 1.0 - tmp * vel2;
    pMatInv(0, 1) = tmp * velocity[0];
    pMatInv(0, 2) = tmp * velocity[1];
    pMatInv(0, 3) = -tmp;

    pMatInv(1, 0) = (normal(0) * velocity[1] - normal(1) * velocity[0]) * oneOnRho;
    pMatInv(1, 1) = normal(1) * oneOnRho;
    pMatInv(1, 2) = -normal(0) * oneOnRho;
    pMatInv(1, 3) = 0.0;
  } else {
    Double tmp = (gamma - 1) / c2 * normal(0);
    pMatInv(0, 0) = normal(0) - tmp * vel2 - (normal(2) * velocity[1] - normal(1) * velocity[2]) * oneOnRho;
    pMatInv(0, 1) = tmp * velocity[0];
    pMatInv(0, 2) = tmp * velocity[1] + normal(2) * oneOnRho;
    pMatInv(0, 3) = tmp * velocity[2] - normal(1) * oneOnRho;
    pMatInv(0, 4) = -tmp;

    tmp = (gamma - 1) / c2 * normal(1);
    pMatInv(1, 0) = normal(1) - tmp * vel2 + (normal(2) * velocity[0] - normal(0) * velocity[2]) * oneOnRho;
    pMatInv(1, 1) = tmp * velocity[0] - normal(2) * oneOnRho;
    pMatInv(1, 2) = tmp * velocity[1];
    pMatInv(1, 3) = tmp * velocity[2] + normal(0) * oneOnRho;
    pMatInv(1, 4) = -tmp;

    tmp = (gamma - 1) / c2 * normal(2);
    pMatInv(2, 0) = normal(2) - tmp * vel2 - (normal(1) * velocity[0] - normal(0) * velocity[1]) * oneOnRho;
    pMatInv(2, 1) = tmp * velocity[0] + normal(1) * oneOnRho;
    pMatInv(2, 2) = tmp * velocity[1] - normal(0) * oneOnRho;
    pMatInv(2, 3) = tmp * velocity[2];
    pMatInv(2, 4) = -tmp;
  }

  /*--- Last two rows. ---*/

  const Double gammaMinus1OnRhoTimesC = (gamma - 1) / (density * speedSound);

  for (size_t iVar = nDim; iVar < nDim + 2; ++iVar) {
    Double sign = (iVar == nDim) ? 1 : -1;
    pMatInv(iVar, 0) = -sign * projVel * oneOnRho + gammaMinus1OnRhoTimesC * vel2;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      pMatInv(iVar, iDim + 1) = sign * normal(iDim) * oneOnRho - gammaMinus1OnRhoTimesC * velocity[iDim];
    }
    pMatInv(iVar, nDim + 1) = gammaMinus1OnRhoTimesC;
  }

  return pMatInv;
}

/*!
 * \brief Convective projected (onto normal) flux (compressible flow).
 */
template <class PrimVarType, class ConsVarType, size_t nDim, class Double>
FORCEINLINE Vector<Double, nDim + 2> InviscidProjFlux(const PrimVarType& v, const ConsVarType& u,
                                                      const Vector<Double, nDim>& normal) {
  static_assert(ConsVarType::N_VAR == nDim + 2);
  Double mdot = Dot(u.Momentum(), normal);
  Vector<Double, nDim + 2> flux;
  flux(0) = mdot;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    flux(iDim + 1) = mdot * v.Velocity(iDim) + normal(iDim) * v.Pressure();
  }
  flux(nDim + 1) = mdot * v.Enthalpy();
  return flux;
}

/*!
 * \brief Jacobian of the convective flux (compressible flow, ideal gas).
 */
template <size_t nDim, class RandomAccessIterator, class Double>
FORCEINLINE Matrix<Double, nDim + 2, nDim + 2> InviscidProjJac(const CNonDeduced<Double>& gamma,
                                                               RandomAccessIterator velocity, const Double& energy,
                                                               const Vector<Double, nDim>& normal,
                                                               const CNonDeduced<Double>& scale) {
  Matrix<Double, nDim + 2, nDim + 2> jac;

  Double projVel = Dot(velocity, normal);
  Double gammaM1 = gamma - 1;
  Double phi = 0.5 * gammaM1 * SquaredNorm<nDim>(velocity);
  Double a1 = gamma * energy - phi;

  jac(0, 0) = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    jac(0, iDim + 1) = scale * normal(iDim);
  }
  jac(0, nDim + 1) = 0.0;

  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    jac(iDim + 1, 0) = scale * (normal(iDim) * phi - velocity[iDim] * projVel);
    for (size_t jDim = 0; jDim < nDim; ++jDim) {
      jac(iDim + 1, jDim + 1) = scale * (normal(jDim) * velocity[iDim] - gammaM1 * normal(iDim) * velocity[jDim]);
    }
    jac(iDim + 1, iDim + 1) += scale * projVel;
    jac(iDim + 1, nDim + 1) = scale * gammaM1 * normal(iDim);
  }

  jac(nDim + 1, 0) = scale * projVel * (phi - a1);
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    jac(nDim + 1, iDim + 1) = scale * (normal(iDim) * a1 - gammaM1 * velocity[iDim] * projVel);
  }
  jac(nDim + 1, nDim + 1) = scale * gamma * projVel;

  return jac;
}

/*!
 * \brief (Low) Dissipation coefficient for Roe schemes.
 */
template <class Int, class Sides, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Double RoeDissipation(const Int& iPoint, const Int& jPoint, const Sides& sides, const EnumRoelowdiss type) {
  if (type == NO_ROELOWDISS) {
    return 1.0;
  }

  const auto& solI = NSNodes(sides.NodesI());
  const auto& solJ = NSNodes(sides.NodesJ());

  const Double si = GatherVariables(iPoint, solI.GetSensor());
  const Double sj = GatherVariables(jPoint, solJ.GetSensor());
  const Double avgSensor = 0.5 * (si + sj);

  const Double di = GatherVariables(iPoint, solI.GetRoe_Dissipation());
  const Double dj = GatherVariables(jPoint, solJ.GetRoe_Dissipation());
  const Double avgDissip = 0.5 * (di + dj);

  /*--- A minimum level of upwinding is used to enhance stability. ---*/
  constexpr passivedouble minDissip = 0.05;

  switch (type) {
    case FD:
    case FD_DUCROS: {
      Double d = fmax(minDissip, 1.0 - avgDissip);

      if (type == FD_DUCROS) {
        /*--- See Jonhsen et al. JCP 229 (2010) pag. 1234 ---*/
        d = fmax(d, 0.05 + 0.95 * (avgSensor > 0.65));
      }
      return d;
    }
    case NTS:
      return fmax(minDissip, avgDissip);

    case NTS_DUCROS:
      /*--- See Xiao et al. INT J HEAT FLUID FL 51 (2015) pag. 141
       * https://doi.org/10.1016/j.ijheatfluidflow.2014.10.007 ---*/
      return fmax(minDissip, avgSensor + avgDissip - avgSensor * avgDissip);

    default:
      assert(false);
      return 1.0;
  }
}

/*!
 * \brief Correct spectral radius (avgLambda) for stretching.
 */
template <class Sides, class T, class Int, class Double>
FORCEINLINE Double CorrectedSpectralRadius(const Int& iPoint, const Int& jPoint, const Sides& sides,
                                           const Double& avgLambda, const T& stretchParam) {
  const auto lambdaI = GatherVariables(iPoint, sides.NodesI().GetLambda());
  const Double phiI = pow(0.25 * lambdaI / avgLambda, stretchParam);

  const auto lambdaJ = GatherVariables(jPoint, sides.NodesJ().GetLambda());
  const Double phiJ = pow(0.25 * lambdaJ / avgLambda, stretchParam);

  return 4 * phiI * phiJ / (phiI + phiJ) * avgLambda;
}

/*!
 * \brief Zero flux and Jacobians, e.g. for a flux without its convective part.
 */
template <class Double, size_t nVar>
FORCEINLINE void ZeroFluxAndJacobians(bool implicit, Vector<Double, nVar>& flux, Matrix<Double, nVar, nVar>& jacI,
                                      Matrix<Double, nVar, nVar>& jacJ) {
  for (size_t iVar = 0; iVar < nVar; ++iVar) {
    flux(iVar) = 0.0;
    if (!implicit) continue;
    for (size_t jVar = 0; jVar < nVar; ++jVar) jacI(iVar, jVar) = jacJ(iVar, jVar) = 0.0;
  }
}

/*!
 * \brief Update of a flux Jacobian due to a scalar dissipation term.
 */
template <class VariableType, size_t nVar, class Double>
FORCEINLINE void ScalarDissipationJacobian(const VariableType& v, const CNonDeduced<Double>& gamma,
                                           CNonDeduced<Double> dissipConst, Matrix<Double, nVar, nVar>& jac) {
  /*--- Diagonal entries. ---*/
  for (size_t iVar = 0; iVar < nVar - 1; ++iVar) {
    jac(iVar, iVar) += dissipConst;
  }
  jac(nVar - 1, nVar - 1) += dissipConst * gamma;

  /*--- N-1 columns of last row. ---*/
  dissipConst *= gamma - 1.0;
  for (size_t iDim = 0; iDim < VariableType::N_DIM; ++iDim) {
    jac(nVar - 1, iDim + 1) -= dissipConst * v.Velocity(iDim);
    jac(nVar - 1, 0) += dissipConst * pow(v.Velocity(iDim), 2);
  }
}
