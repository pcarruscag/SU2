/*!
 * \file hllc.hpp
 * \brief Declaration of HLLC numerics classes, implemented in hllc.cpp.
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
 * \class CUpwHLLC_Flow
 * \brief Class for solving an approximate Riemann HLLC.
 * \ingroup ConvDiscr
 * \author G. Gori, Politecnico di Milano
 * \version 8.5.0 "Harrier"
 */
class CUpwHLLCFlow final : public CNumerics {
 private:
  bool implicit, dynamicGrid;
  unsigned short iDim, jDim, iVar, jVar;

  su2double* intermediateState;
  su2double *velocityI, *velocityJ, *roeVelocity;

  su2double sqVelI, densityI, energyI, soundSpeedI, pressureI, enthalpyI, projVelocityI;
  su2double sqVelJ, densityJ, energyJ, soundSpeedJ, pressureJ, enthalpyJ, projVelocityJ;

  su2double sqVelRoe, roeDensity, roeEnthalpy, roeSoundSpeed, roeProjVelocity, projInterfaceVel;

  su2double sL, sR, sM, pStar, eStar, rhoSL, rhoSR, rrho;

  su2double omega, rho, omegaSM;
  su2double *dSmDU, *dPIDU, *drhoStarDU, *dpStarDU, *dEStarDU;

  su2double* flux;       /*!< \brief The flux accross the face. */
  su2double** jacobianI; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ; /*!< \brief The Jacobian w.r.t. point j after computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwHLLCFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwHLLCFlow(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;
};

/*!
 * \class CUpwGeneralHLLC_Flow
 * \brief Class for solving an approximate Riemann HLLC.
 * \ingroup ConvDiscr
 * \author G. Gori, Politecnico di Milano
 * \version 8.5.0 "Harrier"
 */
class CUpwGeneralHLLCFlow final : public CNumerics {
 private:
  bool implicit, dynamicGrid;
  unsigned short iDim, jDim, iVar, jVar;

  su2double* intermediateState;
  su2double *velocityI, *velocityJ, *roeVelocity;

  su2double sqVelI, densityI, energyI, soundSpeedI, pressureI, enthalpyI, projVelocityI, staticEnthalpyI, staticEnergyI;
  su2double sqVelJ, densityJ, energyJ, soundSpeedJ, pressureJ, enthalpyJ, projVelocityJ, staticEnthalpyJ, staticEnergyJ;

  su2double sqVelRoe, roeDensity, roeEnthalpy, roeSoundSpeed, roeProjVelocity, projInterfaceVel;
  su2double kappaI, kappaJ, chiI, chiJ, roeKappa, roeChi, roeKappaStaticEnthalpy;

  su2double sL, sR, sM, pStar, eStar, rhoSL, rhoSR, rrho;

  su2double omega, rho, omegaSM;
  su2double *dSmDU, *dPIDU, *drhoStarDU, *dpStarDU, *dEStarDU;

  su2double* flux;       /*!< \brief The flux accross the face. */
  su2double** jacobianI; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ; /*!< \brief The Jacobian w.r.t. point j after computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwGeneralHLLCFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwGeneralHLLCFlow(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;

  /*!
   * \brief Compute the Average quantities for a general fluid flux between two nodes i and j.
   * Using the approach of Vinokur and Montagne'
   */
  void VinokurMontagne();
};
