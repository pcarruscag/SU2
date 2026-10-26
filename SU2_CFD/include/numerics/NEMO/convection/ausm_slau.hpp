/*!
 * \file ausm_slau.hpp
 * \brief Declaration of numerics classes for the AUSM and SLAU family of schemes in NEMO.
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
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

#include "../CNEMONumerics.hpp"

/*!
 * \class CUpwAUSM_SLAU_Base_NEMO
 * \brief Class for solving an approximate Riemann AUSM.
 * \ingroup ConvDiscr
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
 */
class CUpwAUSMSLAUBaseNEMO : public CNEMONumerics {
 protected:
  su2double aF[2] = {0.0}, pressureFlux[MAXNDIM] = {0.0};
  su2double mL, mR, mF;

  su2double* fcL = nullptr;
  su2double* fcR = nullptr;
  su2double* fcLR = nullptr;
  su2double* dMLP = nullptr;
  su2double* dMRM = nullptr;
  su2double* dPLP = nullptr;
  su2double* dPRM = nullptr;
  su2double* daL = nullptr;
  su2double* daR = nullptr;

  su2double* flux = nullptr;        /*!< \brief The flux accross the face. */
  su2double** jacobianI = nullptr; /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr; /*!< \brief The Jacobian w.r.t. point j after computation. */

  /*!
   * \brief Compute the interface Mach number, soundspeeds and pressure based on Primitives_i/j..
   * \param[in] config - Definition of the particular problem.
   * \param[out] pressure - The pressure at the control volume face.
   * \param[out] interfaceMach - The interface Mach number M_(1/2).
   * \param[out] interfaceSoundspeed - The interface soundspeed (vector for i and j faces if necessary).
   */
  virtual void ComputeInterfaceQuantities(const CConfig* config, su2double* pressure, su2double& interfaceMach,
                                          su2double* interfaceSoundspeed) = 0;

 private:
  /*!
   * \brief Compute the flux Jacobians of the AUSM scheme to use as an approximation.
   * \param[out] valJacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] valJacobianJ - Jacobian of the numerical method at node j (implicit computation).
   */
  void ComputeJacobian(su2double** valJacobianI, su2double** valJacobianJ);

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem.
   * \param[in] valNPrimVarGrad - Number of primitive gradient variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMSLAUBaseNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                          unsigned short valNPrimVarGrad, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwAUSMSLAUBaseNEMO(void) override;

  /*!
   * \brief Compute the AUSM and SLAU family of schemes.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};

/*!
 * \class CUpwAUSM_NEMO
 * \brief Class for solving an approximate Riemann AUSM.
 * \ingroup ConvDiscr
 * \author F. Palacios, S.R. Copeland, W. Maier, C. Garbacz
 */
class CUpwAUSMNEMO final : public CUpwAUSMSLAUBaseNEMO {
 private:
  /*!
   * \brief Compute the interface Mach number, soundspeeds and pressure for AUSM scheme.
   * \param[in] config - Definition of the particular problem.
   * \param[out] pressure - The pressure at the control volume face.
   * \param[out] interfaceMach - The interface Mach number M_(1/2).
   * \param[out] interfaceSoundspeed - The interface soundspeed (vector for i and j faces if necessary).
   */
  void ComputeInterfaceQuantities(const CConfig* config, su2double* pressure, su2double& interfaceMach,
                                          su2double* interfaceSoundspeed) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem
   * \param[in] valNPrimVarGrad - Number of grad primitive variables of the problem
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                unsigned short valNPrimVarGrad, const CConfig* config);
};

/*!
 * \class CUpwAUSMPLUSM_NEMO
 * \brief Class for solving an approximate Riemann AUSM+ M, Two-Temperature Model.
 * https://doi.org/10.1016/j.apm.2019.09.005 \ingroup ConvDiscr \author F. Morgado
 */
class CUpwAUSMPLUSMNEMO final : public CUpwAUSMSLAUBaseNEMO {
 private:
  su2double beta;

  /*!
   * \brief Compute the interface Mach number, soundspeeds and pressure for AUSM+M scheme.
   * \param[in] config - Definition of the particular problem.
   * \param[out] pressure - The pressure at the control volume face.
   * \param[out] interfaceMach - The interface Mach number M_(1/2).
   * \param[out] interfaceSoundspeed - The interface soundspeed (vector for i and j faces if necessary).
   */
  void ComputeInterfaceQuantities(const CConfig* config, su2double* pressure, su2double& interfaceMach,
                                          su2double* interfaceSoundspeed) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem.
   * \param[in] valNPrimVarGrad - Number of primitive gradient variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMPLUSMNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                     unsigned short valNPrimVarGrad, const CConfig* config);
};

/*!
 * \class CUpwAUSMPLUSUP2_NEMO
 * \brief Class for solving an approximate Riemann AUSM+-up2, Two-Temperature Model.
 * https://doi.org/10.1016/j.jcp.2013.02.046 \ingroup ConvDiscr \author W. Maier, A. Sachedeva, C. Garbacz
 */
class CUpwAUSMPLUSUP2NEMO final : public CUpwAUSMSLAUBaseNEMO {
 private:
  su2double kp, ku, sigma;

  /*!
   * \brief Compute the interface Mach number, soundspeeds and pressure for AUSM+-Up2 scheme.
   * \param[in] config - Definition of the particular problem.
   * \param[out] pressure - The pressure at the control volume face.
   * \param[out] interfaceMach - The interface Mach number M_(1/2).
   * \param[out] interfaceSoundspeed - The interface soundspeed (vector for i and j faces if necessary).
   */
  void ComputeInterfaceQuantities(const CConfig* config, su2double* pressure, su2double& interfaceMach,
                                          su2double* interfaceSoundspeed) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem
   * \param[in] valNPrimVarGrad - Number of grad primitive variables of the problem
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMPLUSUP2NEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                       unsigned short valNPrimVarGrad, const CConfig* config);
};

/*!
 * \class CUpwAUSMPWplus_NEMO
 * \brief Class for solving an approximate Riemann AUSM.
 * \ingroup ConvDiscr
 * \author F. Palacios, W.Maier, C. Garbacz
 */
class CUpwAUSMPWplusNEMO : public CUpwAUSMSLAUBaseNEMO {
 private:
  su2double alpha;

  /*!
   * \brief Compute the interface Mach number, soundspeeds and pressure for AUSMpw+ scheme.
   * \param[in] config - Definition of the particular problem.
   * \param[out] pressure - The pressure at the control volume face.
   * \param[out] interfaceMach - The interface Mach number M_(1/2).
   * \param[out] interfaceSoundspeed - The interface soundspeed (vector for i and j faces if necessary).
   */
  void ComputeInterfaceQuantities(const CConfig* config, su2double* pressure, su2double& interfaceMach,
                                          su2double* interfaceSoundspeed) override;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem
   * \param[in] valNPrimVarGrad - Number of grad primitive variables of the problem
   * \param[in] config - Definition of the particular problem.
   */
  CUpwAUSMPWplusNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                      unsigned short valNPrimVarGrad, const CConfig* config);
};
