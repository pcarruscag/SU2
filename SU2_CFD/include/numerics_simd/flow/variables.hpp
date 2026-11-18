/*!
 * \file variables.hpp
 * \brief Collection of types to store physical variables.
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

#include "../../numerics/util.hpp"

/*!
 * \brief Type to store compressible primitive variables and access them by name.
 * \note Double is the type of one value, either a SIMD array or a scalar.
 */
template <size_t nDim_, size_t nVar_, class Double_>
struct CCompressiblePrimitives {
  using Double = Double_;
  static constexpr size_t N_DIM = nDim_;
  static constexpr size_t N_VAR = nVar_;
  Vector<Double, N_VAR> all;
  FORCEINLINE Double& Temperature() { return all(0); }
  FORCEINLINE Double& Pressure() { return all(N_DIM + 1); }
  FORCEINLINE Double& Density() { return all(N_DIM + 2); }
  FORCEINLINE Double& Enthalpy() { return all(N_DIM + 3); }
  FORCEINLINE Double& Velocity(size_t iDim) { return all(iDim + 1); }
  FORCEINLINE const Double& Temperature() const { return all(0); }
  FORCEINLINE const Double& Pressure() const { return all(N_DIM + 1); }
  FORCEINLINE const Double& Density() const { return all(N_DIM + 2); }
  FORCEINLINE const Double& Enthalpy() const { return all(N_DIM + 3); }
  FORCEINLINE const Double& Velocity(size_t iDim) const { return all(iDim + 1); }
  FORCEINLINE const Double* Velocity() const { return &Velocity(0); }

  /*--- Un-reconstructed variables. ---*/
  FORCEINLINE Double& SpeedSound() { return all(N_DIM + 4); }
  FORCEINLINE Double& LaminarVisc() { return all(N_DIM + 5); }
  FORCEINLINE Double& EddyVisc() { return all(N_DIM + 6); }
  FORCEINLINE Double& ThermalCond() { return all(N_DIM + 7); }
  FORCEINLINE Double& Cp() { return all(N_DIM + 8); }
  FORCEINLINE const Double& SpeedSound() const { return all(N_DIM + 4); }
  FORCEINLINE const Double& LaminarVisc() const { return all(N_DIM + 5); }
  FORCEINLINE const Double& EddyVisc() const { return all(N_DIM + 6); }
  FORCEINLINE const Double& ThermalCond() const { return all(N_DIM + 7); }
  FORCEINLINE const Double& Cp() const { return all(N_DIM + 8); }
};

/*!
 * \brief Primitive variables of incompressible flow (layout of CIncEulerVariable), the first
 * N_DIM + 2 are those of the solution (pressure, velocity, and the energy variable, enthalpy).
 */
template <size_t nDim_, size_t nVar_, class Double_>
struct CIncompressiblePrimitives {
  using Double = Double_;
  static constexpr size_t N_DIM = nDim_;
  static constexpr size_t N_VAR = nVar_;
  Vector<Double, N_VAR> all;
  FORCEINLINE Double& Pressure() { return all(0); }
  FORCEINLINE Double& Velocity(size_t iDim) { return all(iDim + 1); }
  FORCEINLINE Double& Temperature() { return all(N_DIM + 1); }
  FORCEINLINE Double& Density() { return all(N_DIM + 2); }
  FORCEINLINE Double& Enthalpy() { return all(N_DIM + 3); }
  FORCEINLINE const Double& Pressure() const { return all(0); }
  FORCEINLINE const Double& Velocity(size_t iDim) const { return all(iDim + 1); }
  FORCEINLINE const Double* Velocity() const { return &Velocity(0); }
  FORCEINLINE const Double& Temperature() const { return all(N_DIM + 1); }
  FORCEINLINE const Double& Density() const { return all(N_DIM + 2); }
  FORCEINLINE const Double& Enthalpy() const { return all(N_DIM + 3); }

  /*--- Un-reconstructed variables. ---*/
  FORCEINLINE Double& Beta2() { return all(N_DIM + 4); }
  FORCEINLINE Double& LaminarVisc() { return all(N_DIM + 5); }
  FORCEINLINE Double& EddyVisc() { return all(N_DIM + 6); }
  FORCEINLINE Double& ThermalCond() { return all(N_DIM + 7); }
  FORCEINLINE Double& Cp() { return all(N_DIM + 8); }
  FORCEINLINE const Double& Beta2() const { return all(N_DIM + 4); }
  FORCEINLINE const Double& LaminarVisc() const { return all(N_DIM + 5); }
  FORCEINLINE const Double& EddyVisc() const { return all(N_DIM + 6); }
  FORCEINLINE const Double& ThermalCond() const { return all(N_DIM + 7); }
  FORCEINLINE const Double& Cp() const { return all(N_DIM + 8); }
};

/*!
 * \brief Type to store compressible conservative (i.e. solution) variables.
 */
template <size_t nDim_, class Double_>
struct CCompressibleConservatives {
  using Double = Double_;
  static constexpr size_t N_DIM = nDim_;
  static constexpr size_t N_VAR = N_DIM + 2;
  Vector<Double, N_VAR> all;

  FORCEINLINE Double& Density() { return all(0); }
  FORCEINLINE Double& RhoEnergy() { return all(N_DIM + 1); }
  FORCEINLINE Double& Momentum(size_t iDim) { return all(iDim + 1); }
  FORCEINLINE const Double& Density() const { return all(0); }
  FORCEINLINE const Double& RhoEnergy() const { return all(N_DIM + 1); }
  FORCEINLINE const Double& Momentum(size_t iDim) const { return all(iDim + 1); }

  FORCEINLINE Double Energy() const { return RhoEnergy() / Density(); }
  FORCEINLINE const Double* Momentum() const { return &Momentum(0); }
};

/*!
 * \brief Primitive to conservative conversion.
 */
template <size_t nDim, size_t N, class Double>
FORCEINLINE CCompressibleConservatives<nDim, Double> CompressibleConservatives(
    const CCompressiblePrimitives<nDim, N, Double>& v) {
  CCompressibleConservatives<nDim, Double> u;
  u.Density() = v.Density();
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    u.Momentum(iDim) = v.Density() * v.Velocity(iDim);
  }
  u.RhoEnergy() = v.Density() * v.Enthalpy() - v.Pressure();
  return u;
}

/*!
 * \brief Roe-averaged variables.
 */
template <size_t nDim, class Double>
struct CRoeVariables {
  Double density;
  Vector<Double, nDim> velocity;
  Double enthalpy;
  Double speedSound;
  Double projVel;
};

/*!
 * \brief Compute Roe-averaged variables from pair of primitive variables.
 */
template <size_t nDim, class PrimVarType, class Double = typename PrimVarType::Double>
FORCEINLINE CRoeVariables<nDim, Double> RoeAveragedVariables(const CNonDeduced<Double>& gamma,
                                                             const CPair<PrimVarType>& v,
                                                             const Vector<Double, nDim>& normal) {
  CRoeVariables<nDim, Double> roeAvg;
  Double r = sqrt(v.j.Density() / v.i.Density());
  Double d = 1 / (r + 1);
  roeAvg.density = r * v.i.Density();
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    roeAvg.velocity(iDim) = (r * v.j.Velocity(iDim) + v.i.Velocity(iDim)) * d;
  }
  roeAvg.enthalpy = (r * v.j.Enthalpy() + v.i.Enthalpy()) * d;
  roeAvg.speedSound = sqrt((gamma - 1) * (roeAvg.enthalpy - 0.5 * SquaredNorm(roeAvg.velocity)));
  roeAvg.projVel = Dot(roeAvg.velocity, normal);
  return roeAvg;
}
