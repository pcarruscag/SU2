/*!
 * \file roe.hpp
 * \brief Declarations of numerics classes for Roe-type schemes,
 *        implemented in roe.cpp.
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
 * \class CUpwRoeBase_Flow
 * \brief Intermediate base class for Roe schemes on ideal gas.
 * \ingroup ConvDiscr
 * \author A. Bueno, F. Palacios, P. Gomes
 */
class CUpwRoeBaseFlow : public CNumerics {
 protected:
  bool implicit, dynamicGrid, roeLowDissipation;
  su2double velocityI[MAXNDIM] = {0.0}, velocityJ[MAXNDIM] = {0.0}, roeVelocity[MAXNDIM] = {0.0};
  su2double *diffU = nullptr, *lambda = nullptr;
  su2double *projFluxI = nullptr, *conservativesI = nullptr;
  su2double *projFluxJ = nullptr, *conservativesJ = nullptr;
  su2double **pTensor = nullptr, **invPTensor = nullptr;
  su2double roeDensity, roeEnthalpy, roeSoundSpeed, projVelocity, roeSoundSpeed2, kappa;

  su2double* flux = nullptr;       /*!< \brief The flux accross the face. */
  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

  /*!
   * \brief Derived classes must specialize this method to add the specifics of the scheme they implement (e.g. low-Mach
   * precond.). \param[out] residual - Convective flux. \param[out] valJacobianI - Flux Jacobian wrt node i
   * conservatives (implicit computation). \param[out] valJacobianJ - Flux Jacobian wrt node j conservatives (implicit
   * computation). \param[in] config - Definition of the particular problem.
   */
  virtual void FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                                const CConfig* config) = 0;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] lowDissipation - Use a low dissipation formulation.
   */
  CUpwRoeBaseFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwRoeBaseFlow(void) override;

  /*!
   * \brief Compute the flux from node i to node j, part common to most Roe schemes.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};

/*!
 * \class CUpwRoe_Flow
 * \brief Class for solving an approximate Riemann solver of Roe for the flow equations.
 * \ingroup ConvDiscr
 * \author A. Bueno, F. Palacios, P. Gomes
 */
class CUpwRoeFlow final : public CUpwRoeBaseFlow {
 private:
  /*!
   * \brief Add standard Roe dissipation to the flux.
   * \param[out] residual - Convective flux.
   * \param[out] valJacobianI - Flux Jacobian wrt node i conservatives (implicit computation).
   * \param[out] valJacobianJ - Flux Jacobian wrt node j conservatives (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                        const CConfig* config) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] lowDissipation - Use a low dissipation formulation.
   */
  CUpwRoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation);
};

/*!
 * \class CUpwL2Roe_Flow
 * \brief Class for solving an approximate Riemann solver of L2Roe for the flow equations.
 * \ingroup ConvDiscr
 * \author E. Molina, A. Bueno, F. Palacios, P. Gomes
 * \version 8.5.0 "Harrier"
 */
class CUpwL2RoeFlow final : public CUpwRoeBaseFlow {
 private:
  /*!
   * \brief Add L^2 Roe dissipation to the flux (low-Mach scheme).
   * \param[out] residual - Convective flux.
   * \param[out] valJacobianI - Flux Jacobian wrt node i conservatives (implicit computation).
   * \param[out] valJacobianJ - Flux Jacobian wrt node j conservatives (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                        const CConfig* config) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwL2RoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);
};

/*!
 * \class CUpwLMRoe_Flow
 * \brief Class for solving an approximate Riemann solver of LMRoe for the flow equations.
 * \ingroup ConvDiscr
 * \author E. Molina, A. Bueno, F. Palacios, P. Gomes
 * \version 8.5.0 "Harrier"
 */
class CUpwLMRoeFlow final : public CUpwRoeBaseFlow {
 private:
  /*!
   * \brief Add LMRoe dissipation to the flux (low-Mach scheme).
   * \param[out] residual - Convective flux.
   * \param[out] valJacobianI - Flux Jacobian wrt node i conservatives (implicit computation).
   * \param[out] valJacobianJ - Flux Jacobian wrt node j conservatives (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void FinalizeResidual(su2double* residual, su2double** valJacobianI, su2double** valJacobianJ,
                        const CConfig* config) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwLMRoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);
};

/*!
 * \class CUpwTurkel_Flow
 * \brief Class for solving an approximate Riemann solver of Roe with Turkel Preconditioning for the flow equations.
 * \ingroup ConvDiscr
 * \author A. K. Lonkar
 */
class CUpwTurkelFlow final : public CNumerics {
 private:
  bool implicit, dynamicGrid;
  su2double* diffU;
  su2double *velocityI, *velocityJ, *roeVelocity;
  su2double *projFluxI, *projFluxJ;
  su2double *lambda, *epsilon;
  su2double **absPeJac, **invRinvPe, **rTensor, **matrix, **artVisc;
  su2double sqVel, densityI, energyI, soundSpeedI, pressureI, enthalpyI, densityJ, energyJ, soundSpeedJ, pressureJ,
      enthalpyJ, r, roePressure, roeDensity, roeEnthalpy, roeSoundSpeed, projVelocity, projVelocityI, projVelocityJ;
  unsigned short iDim, iVar, jVar, kVar;
  su2double beta, betaMin, betaMax;
  su2double rHat, sHat, tHat, rhoB2a2, sqrOneMBetasqrLam1;
  su2double beta2, oneMBetasqr, onePBetasqr, sqrTwoBetaCArea;
  su2double localMach;

  su2double* flux = nullptr;       /*!< \brief The flux accross the face. */
  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwTurkelFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwTurkelFlow(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;
};

/*!
 * \class CUpwGeneralRoe_Flow
 * \brief Class for solving an approximate Riemann solver of Roe for the flow equations for a general fluid model.
 * \ingroup ConvDiscr
 * \author S.Vitale, G.Gori, M.Pini
 */
class CUpwGeneralRoeFlow final : public CNumerics {
 private:
  bool implicit, dynamicGrid;

  su2double* diffU;
  su2double *velocityI, *velocityJ, *roeVelocity;
  su2double *projFluxI, *projFluxJ;
  su2double *deltaWave, *deltaVel;
  su2double *lambda, *epsilon, maxLambda, entropyFixCoeff;
  su2double **pTensor, **invPTensor;
  su2double sqVel, projModJacTensorIj, densityI, energyI, soundSpeedI, pressureI, enthalpyI,

      densityJ, energyJ, soundSpeedJ, pressureJ, enthalpyJ, r, roeDensity, roeEnthalpy, roeSoundSpeed, roeSoundSpeed2,
      projVelocity, projVelocityI, projVelocityJ, projDeltaVel, deltaP, deltaRho, kappa;
  unsigned short iDim, iVar, jVar, kVar;

  su2double staticEnthalpyI, staticEnergyI, staticEnthalpyJ, staticEnergyJ, kappaI, kappaJ, chiI, chiJ, velocity2I,
      velocity2J;
  su2double roeKappa, roeChi;

  su2double* flux = nullptr;       /*!< \brief The flux accross the face. */
  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwGeneralRoeFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwGeneralRoeFlow(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;

  /*!
   * \brief Compute the Average for a general fluid flux between two nodes i and j.
   * Using the approach of Vinokur and Montagne'
   */
  void ComputeRoeAverage();
};
