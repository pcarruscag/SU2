/*!
 * \file ausm_slau.hpp
 * \brief Declaration of numerics classes for the AUSM family of schemes,
 *        including SLAU. The implementation is in ausm.cpp.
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
 * \class CUpwAUSMPLUS_SLAU_Base_Flow
 * \brief Base class for AUSM+up(2) and SLAU(2) convective schemes.
 * \ingroup ConvDiscr
 * \author Amit Sachdeva, P. Gomes
 */
class CUpwAUSMPLUSSLAUBaseFlow : public CNumerics {
 protected:
  bool implicit;
  bool useAccurateJacobian;
  bool hasAnalyticalDerivatives;
  su2double finDiffStep;

  su2double massFlux, dissFlux, pressure;
  su2double velocityI[MAXNDIM] = {0.0}, velocityJ[MAXNDIM] = {0.0};
  su2double *psiConvI = nullptr, *psiConvJ = nullptr;
  su2double dmdotDVi[6], dmdotDVj[6], dpresDVi[6], dpresDVj[6];

  /*--- Roe variables (for approximate Jacobian) ---*/
  su2double *lambda = nullptr, *epsilon = nullptr, roeVelocity[MAXNDIM] = {0.0};
  su2double **pTensor = nullptr, **invPTensor = nullptr;

  su2double* flux = nullptr;       /*!< \brief The flux accross the face. */
  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

  /*!
   * \brief Compute the mass flux and pressure based on Primitives_i/j, derived classes must implement this method.
   * \note See the body of the (empty) default implementation for instructions on how to implement the method.
   * \param[in] config - Definition of the particular problem.
   * \param[out] mdot - The mass flux.
   * \param[out] pressure - The pressure at the control volume face.
   */
  virtual void ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& pressure) = 0;

 private:
  /*!
   * \brief Compute the flux Jacobians of the Roe scheme to use as an approximation.
   * \param[out] valJacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] valJacobianJ - Jacobian of the numerical method at node j (implicit computation).
   */
  void ApproximateJacobian(su2double** valJacobianI, su2double** valJacobianJ);

  /*!
   * \brief Compute the flux Jacobians using a mix of finite differences and manual differentiation.
   * \param[out] valJacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] valJacobianJ - Jacobian of the numerical method at node j (implicit computation).
   */
  void AccurateJacobian(const CConfig* config, su2double** valJacobianI, su2double** valJacobianJ);

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMPLUSSLAUBaseFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwAUSMPLUSSLAUBaseFlow(void) override;

  /*!
   * \brief Compute the AUSM+ and SLAU family of schemes.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};

/*!
 * \class CUpwAUSMPLUSUP_Flow
 * \brief Class for solving an approximate Riemann AUSM+ -up.
 * \ingroup ConvDiscr
 * \author Amit Sachdeva, P. Gomes
 */
class CUpwAUSMPLUSUPFlow final : public CUpwAUSMPLUSSLAUBaseFlow {
 private:
  su2double kp, ku, sigma;

  /*!
   * \brief Mass flux and pressure for the AUSM+up scheme.
   * \param[in] config - Definition of the particular problem.
   * \param[out] mdot - The mass flux.
   * \param[out] pressure - The pressure at the control volume face.
   */
  void ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& pressure) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMPLUSUPFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);
};

/*!
 * \class CUpwAUSMPLUSUP2_Flow
 * \brief Class for solving an approximate Riemann AUSM+ -up.
 * \ingroup ConvDiscr
 * \author Amit Sachdeva, P. Gomes
 */
class CUpwAUSMPLUSUP2Flow final : public CUpwAUSMPLUSSLAUBaseFlow {
 private:
  su2double kp, sigma;

  /*!
   * \brief Mass flux and pressure for the AUSM+up2 scheme.
   * \param[in] config - Definition of the particular problem.
   * \param[out] mdot - The mass flux.
   * \param[out] pressure - The pressure at the control volume face.
   */
  void ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& pressure) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMPLUSUP2Flow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);
};

/*!
 * \class CUpwSLAU_Flow
 * \brief Class for solving the Low-Dissipation AUSM.
 * \ingroup ConvDiscr
 * \author E. Molina, P. Gomes
 */
class CUpwSLAUFlow : public CUpwAUSMPLUSSLAUBaseFlow {
 protected:
  bool slauLowDiss;
  bool slau2;

  /*!
   * \brief Mass flux and pressure for the SLAU and SLAU2 schemes.
   * \param[in] config - Definition of the particular problem.
   * \param[out] mdot - The mass flux.
   * \param[out] pressure - The pressure at the control volume face.
   */
  void ComputeMassAndPressureFluxes(const CConfig* config, su2double& mdot, su2double& pressure) final;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwSLAUFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation);
};

/*!
 * \class CUpwSLAU2_Flow
 * \brief Class for solving the Simple Low-Dissipation AUSM 2.
 * \ingroup ConvDiscr
 * \author E. Molina, P. Gomes
 */
class CUpwSLAU2Flow final : public CUpwSLAUFlow {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwSLAU2Flow(unsigned short valNDim, unsigned short valNVar, const CConfig* config, bool lowDissipation);
};

/*!
 * \class CUpwAUSM_Flow
 * \brief Class for solving an approximate Riemann AUSM.
 * \ingroup ConvDiscr
 * \author F. Palacios
 */
class CUpwAUSMFlow final : public CNumerics {
 private:
  bool implicit;
  su2double* diffU;
  su2double velocityI[MAXNDIM], velocityJ[MAXNDIM], roeVelocity[MAXNDIM];
  su2double *projFluxI, *projFluxJ;
  su2double* deltaWave;
  su2double *lambda, *epsilon;
  su2double **pTensor, **invPTensor;
  su2double sqVel, projModJacTensorIj, densityI, energyI, soundSpeedI, pressureI, enthalpyI, densityJ, energyJ,
      soundSpeedJ, pressureJ, enthalpyJ, r, roeDensity, roeEnthalpy, roeSoundSpeed, projVelocity, projVelocityI,
      projVelocityJ;
  unsigned short iDim, iVar, jVar, kVar;
  su2double mL, mR, mLP, mRM, mF, pLP, pRM, pF, phi;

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
  CUpwAUSMFlow(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwAUSMFlow(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;
};
