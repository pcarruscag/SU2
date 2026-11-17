/*!
 * \file common.hpp
 * \brief Helper functions for viscous methods.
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
#include "../../../numerics/CNumerics.hpp"

/*!
 * \brief Average gradients at i/j points.
 */
template <size_t nVar, size_t nDim, class GradientI, class GradientJ, class Int,
          class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Matrix<Double, nVar, nDim> AverageGradient(const Int& iPoint, const GradientI& gradientI, const Int& jPoint,
                                                       const GradientJ& gradientJ) {
  auto avgGrad = GatherVariables<nVar, nDim>(iPoint, gradientI);
  auto gradJ = GatherVariables<nVar, nDim>(jPoint, gradientJ);
  for (size_t iVar = 0; iVar < nVar; ++iVar) {
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      avgGrad(iVar, iDim) *= 0.5;
      avgGrad(iVar, iDim) += 0.5 * gradJ(iVar, iDim);
    }
  }
  return avgGrad;
}

/*!
 * \brief Correct average gradient with the directional derivative to avoid decoupling.
 */
template <size_t nVar, size_t nDim, class PrimitiveType, class Double>
FORCEINLINE void CorrectGradient(const PrimitiveType& v, const Vector<Double, nDim>& vectorIj, const Double& dist2Ij,
                                 Matrix<Double, nVar, nDim>& avgGrad) {
  for (size_t iVar = 0; iVar < nVar; ++iVar) {
    Double corr = (Dot(avgGrad[iVar], vectorIj) - v.j.all(iVar) + v.i.all(iVar)) / dist2Ij;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      avgGrad(iVar, iDim) -= corr * vectorIj(iDim);
    }
  }
}

/*!
 * \brief Compute the stress tensor.
 * \note Second viscosity term ignored.
 */
template <size_t nVar, size_t nDim, class Double>
FORCEINLINE Matrix<Double, nDim, nDim> StressTensor(const CNonDeduced<Double>& viscosity,
                                                    const Matrix<Double, nVar, nDim>& grad) {
  /*--- Hydrostatic term. ---*/
  Double velDiv = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    velDiv += grad(iDim + 1, iDim);
  }
  Double pTerm = 2.0 / 3.0 * viscosity * velDiv;

  Matrix<Double, nDim, nDim> tau;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    /*--- Deviatoric term. ---*/
    for (size_t jDim = 0; jDim < nDim; ++jDim) {
      tau(iDim, jDim) = viscosity * (grad(jDim + 1, iDim) + grad(iDim + 1, jDim));
    }
    tau(iDim, iDim) -= pTerm;
  }
  return tau;
}

/*!
 * \brief Add perturbed stress tensor.
 * \note Not inlined because it is not easy to vectorize properly, due to tred2 and tql2.
 */
template <class PrimitiveType, class MatrixType, size_t nDim, class Double, class... Ts>
NEVERINLINE void AddPerturbedRSM(const PrimitiveType& v, const MatrixType& grad, const Double& turbKe,
                                 Matrix<Double, nDim, nDim>& tau, Ts... uqArgs) {
  /*--- Handle SIMD dimensions 1 by 1. ---*/
  for (size_t k = 0; k < CLaneTraits<Double>::SIZE; ++k) {
    su2double velgrad[nDim][nDim];
    for (size_t iVar = 0; iVar < nDim; ++iVar)
      for (size_t iDim = 0; iDim < nDim; ++iDim) velgrad[iVar][iDim] = Lane(grad(iVar + 1, iDim), k);

    su2double rsm[3][3];
    CNumerics::ComputePerturbedRSM(nDim, uqArgs..., velgrad, Lane(v.Density(), k), Lane(v.EddyVisc(), k),
                                   Lane(turbKe, k), rsm);

    for (size_t iDim = 0; iDim < nDim; ++iDim)
      for (size_t jDim = 0; jDim < nDim; ++jDim) Lane(tau(iDim, jDim), k) -= Lane(v.Density(), k) * rsm[iDim][jDim];
  }
}

/*!
 * \brief SA-QCR2000 modification of the stress tensor.
 */
template <class MatrixType, size_t nDim, class Double>
FORCEINLINE void AddQCR(const MatrixType& grad, Matrix<Double, nDim, nDim>& tau, CNonDeduced<Double> turbFraction) {
  constexpr passivedouble cCr1 = 0.3;

  /*--- Denominator, antisymmetric normalized rotation tensor. ---*/
  Double denom = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim)
    for (size_t jDim = 0; jDim < nDim; ++jDim) denom += grad(iDim + 1, jDim) * grad(iDim + 1, jDim);

  const Double factor = 1 / sqrt(fmax(denom, 1e-10));

  /*--- Compute the QCR term, and update the stress tensor. ---*/
  Matrix<Double, nDim, nDim> qcr;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    for (size_t jDim = 0; jDim < nDim; ++jDim) {
      qcr(iDim, jDim) = 0.0;
      for (size_t kDim = 0; kDim < nDim; ++kDim) {
        Double oIk = (grad(iDim + 1, kDim) - grad(kDim + 1, iDim)) * factor;
        Double oJk = (grad(jDim + 1, kDim) - grad(kDim + 1, jDim)) * factor;
        qcr(iDim, jDim) += oIk * tau(jDim, kDim) + oJk * tau(iDim, kDim);
      }
    }
  }
  for (size_t iDim = 0; iDim < nDim; ++iDim)
    for (size_t jDim = 0; jDim < nDim; ++jDim) tau(iDim, jDim) -= turbFraction * cCr1 * qcr(iDim, jDim);
}

/*!
 * \brief Scale the stress tensor according to the target (from a
 *        wall function) magnitude in the tangential direction.
 */
template <class ContainerI, class ContainerJ, size_t nDim, class Int, class Double>
FORCEINLINE void AddTauWall(const Int& iPoint, const ContainerI& tauWallContainerI, const Int& jPoint,
                            const ContainerJ& tauWallContainerJ, const Vector<Double, nDim>& unitNormal,
                            Matrix<Double, nDim, nDim>& tau) {
  Double tauWallI = fmax(GatherVariables(iPoint, tauWallContainerI), 0.0);
  Double tauWallJ = fmax(GatherVariables(jPoint, tauWallContainerJ), 0.0);

  Double isWallI = tauWallI > 0.0;
  Double isWallJ = tauWallJ > 0.0;
  /*--- Arithmetic xor. ---*/
  Double isNormalEdge = isWallI + isWallJ - 2 * isWallI * isWallJ;

  /*--- Tau wall is 0 for edges that are not normal to walls. ---*/
  Double tauWallIj = (tauWallI + tauWallJ) * isNormalEdge;

  /*--- Scale is 1 for those edges, i.e. tau is not changed. ---*/
  Double scale = tauWallIj / fmax(Norm(TangentProjection(tau, unitNormal)), EPS) + (1.0 - isNormalEdge);

  for (size_t iDim = 0; iDim < nDim; ++iDim)
    for (size_t jDim = 0; jDim < nDim; ++jDim) tau(iDim, jDim) *= scale;
}

/*!
 * \brief Jacobian of the stress tensor (compressible flow).
 */
template <size_t nVar, size_t nDim, class PrimitiveType, class Double>
FORCEINLINE Matrix<Double, nDim, nVar> StressTensorJacobian(const PrimitiveType& v, const Vector<Double, nDim>& normal,
                                                            const Double& distIj) {
  Double viscosity = v.LaminarVisc() + v.EddyVisc();
  Double xi = viscosity / (v.Density() * distIj);
  Matrix<Double, nDim, nVar> jac;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    /*--- Momentum. ---*/
    for (size_t jDim = 0; jDim < nDim; ++jDim) {
      jac(iDim, jDim + 1) = (-1 / 3.0) * xi * normal(iDim) * normal(jDim);
    }
    jac(iDim, iDim + 1) -= xi;
    /*--- Density. ---*/
    jac(iDim, 0) = -Dot<nDim>(&jac(iDim, 1), v.Velocity());
    /*--- Energy. ---*/
    jac(iDim, nDim + 1) = 0.0;
  }
  return jac;
}

/*!
 * \brief Viscous flux for compressible flows.
 */
template <size_t nVar, size_t nDim, class PrimitiveType, class Double>
FORCEINLINE Vector<Double, nVar> ViscousFlux(const PrimitiveType& v, const Matrix<Double, nDim, nDim>& tau,
                                             const Vector<Double, nDim>& heatFlux, const Vector<Double, nDim>& normal) {
  Vector<Double, nVar> flux;
  flux(0) = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    /*--- Using the symmetry of the tensor. ---*/
    flux(iDim + 1) = Dot(tau[iDim], normal);
  }
  flux(nDim + 1) = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    auto viscWork = Dot<nDim>(tau[iDim], v.Velocity());
    flux(nDim + 1) += normal(iDim) * (heatFlux(iDim) + viscWork);
  }
  return flux;
}
