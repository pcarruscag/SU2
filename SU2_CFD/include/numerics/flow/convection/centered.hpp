/*!
 * \file centered.hpp
 * \brief Declaration of numerics classes for centered schemes,
 *        the implementation is in centered.cpp.
 * \author F. Palacios, T. Economon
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

#include "../../CNumerics.hpp"

/*!
 * \class CCentLaxInc_Flow
 * \brief Class for computing the Lax-Friedrich centered scheme (modified with incompressible preconditioning).
 * \ingroup ConvDiscr
 * \author F. Palacios, T. Economon
 */
class CCentLaxIncFlow final : public CNumerics {
 private:
  unsigned short iDim, iVar, jVar;                 /*!< \brief Iteration on dimension and variables. */
  su2double *diffV,                                /*!< \brief Difference of primitive variables. */
      *velocityI, *velocityJ,                      /*!< \brief Velocity at node 0 and 1. */
      *meanVelocity, projVelocityI, projVelocityJ, /*!< \brief Mean and projected velocities. */
      *projFlux,                                   /*!< \brief Projected inviscid flux tensor. */
      sqVelI, sqVelJ,                              /*!< \brief Modulus of the velocity and the normal vector. */
      temperatureI, temperatureJ,                  /*!< \brief Temperature at node 0 and 1. */
      meanDensity, meanPressure, meanBetaInc2, meanEnthalpy, meanCp,
      meanTemperature,     /*!< \brief Mean values of primitive variables. */
      meandRhodh,          /*!< \brief Derivative of density w.r.t. enthalpy (variable density flows). */
      paramP, paramKappa0, /*!< \brief Artificial dissipation parameters. */
      localLambdaI, localLambdaJ, meanLambda, /*!< \brief Local eingenvalues. */
      phiI, phiJ, sc0, stretchingFactor,      /*!< \brief Streching parameters. */
      epsilon0;                               /*!< \brief Artificial dissipation values. */
  su2double** precon;
  bool implicit,       /*!< \brief Implicit calculation. */
      dynamicGrid,     /*!< \brief Modification for grid movement. */
      variableDensity, /*!< \brief Variable density incompressible flows. */
      energy;          /*!< \brief computation with the energy equation. */

  su2double fixFactor; /*!< \brief Fix factor for Jacobians. */

  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CCentLaxIncFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CCentLaxIncFlow(void) override;

  /*!
   * \brief Compute the flow residual using a Lax method.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;
};

/*!
 * \class CCentJSTInc_Flow
 * \brief Class for centered scheme - modified JST with incompressible preconditioning.
 * \ingroup ConvDiscr
 * \author F. Palacios, T. Economon
 */
class CCentJSTIncFlow final : public CNumerics {
 private:
  unsigned short iDim, iVar, jVar; /*!< \brief Iteration on dimension and variables. */
  su2double *diffV, *diffLapl,     /*!< \brief Diference of primitive variables and undivided laplacians. */
      *velocityI, *velocityJ,      /*!< \brief Velocity at node 0 and 1. */
      *meanVelocity, projVelocityI, projVelocityJ, /*!< \brief Mean and projected velocities. */
      sqVelI, sqVelJ,                              /*!< \brief Modulus of the velocity and the normal vector. */
      temperatureI, temperatureJ,                  /*!< \brief Temperature at node 0 and 1. */
      meanDensity, meanPressure, meanBetaInc2, meanEnthalpy, meanCp,
      meanTemperature,                  /*!< \brief Mean values of primitive variables. */
      meandRhodh,                       /*!< \brief Derivative of density w.r.t. enthalpy (variable density flows). */
      paramP, paramKappa2, paramKappa4, /*!< \brief Artificial dissipation parameters. */
      localLambdaI, localLambdaJ, meanLambda, /*!< \brief Local eingenvalues. */
      phiI, phiJ, sc2, sc4, stretchingFactor, /*!< \brief Streching parameters. */
      *projFlux,                              /*!< \brief Projected inviscid flux tensor. */
      epsilon2, epsilon4;                     /*!< \brief Artificial dissipation values. */
  su2double** precon;
  bool implicit,       /*!< \brief Implicit calculation. */
      dynamicGrid,     /*!< \brief Modification for grid movement. */
      variableDensity, /*!< \brief Variable density incompressible flows. */
      energy;          /*!< \brief computation with the energy equation. */

  su2double fixFactor; /*!< \brief Fix factor for Jacobians. */

  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CCentJSTIncFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CCentJSTIncFlow(void) override;

  /*!
   * \brief Compute the flow residual using a JST method.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;
};
