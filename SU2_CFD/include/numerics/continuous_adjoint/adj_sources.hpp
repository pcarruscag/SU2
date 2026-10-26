/*!
 * \file adj_sources.hpp
 * \brief Declarations of numerics classes for continuous adjoint
 *        source term integration. Implemented in adj_sources.cpp.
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

#include "../CNumerics.hpp"

/*!
 * \class CSourceAxisymmetric_AdjFlow
 * \brief Class for source term for solving axisymmetric problems.
 * \ingroup SourceDiscr
 * \author F. Palacios
 */
class CSourceAxisymmetricAdjFlow : public CNumerics {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceAxisymmetricAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CSourceAxisymmetricAdjFlow(void) override;

  /*!
   * \brief Residual of the rotational frame source term.
   * \param[out] residual - Pointer to the total residual.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, CConfig* config) override;
};

class CSourceConservativeAdjFlow : public CNumerics {
 private:
  su2double *velocity, *residualI, *residualJ, *meanResidual;
  su2double** meanPrimVarGrad;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceConservativeAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CSourceConservativeAdjFlow(void) override;

  /*!
   * \brief Source term integration using a conservative scheme.
   * \param[out] residual - Pointer to the total residual.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, CConfig* config) override;
};

/*!
 * \class CSourceRotatingFrame_AdjFlow
 * \brief Source term class for rotating frame adjoint.
 * \ingroup SourceDiscr
 * \author T. Economon.
 */
class CSourceRotatingFrameAdjFlow : public CNumerics {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceRotatingFrameAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CSourceRotatingFrameAdjFlow(void) override;

  /*!
   * \brief Residual of the adjoint rotating frame source term.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, CConfig* config) override;
};

/*!
 * \class CSourceViscous_AdjFlow
 * \brief Class for source term integration in adjoint problem.
 * \ingroup SourceDiscr
 * \author F. Palacios
 */
class CSourceViscousAdjFlow : public CNumerics {
 private:
  su2double *velocity, *gradDensity, *gradInvDensity, *dPoDensity2, *alpha, *beta, *sigma5Vec;
  su2double **gradVelORho, **sigma, **sigmaPhi, **sigma5Tensor, **sigmaAdj;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceViscousAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CSourceViscousAdjFlow(void) override;

  /*!
   * \brief Source term integration of the flow adjoint equation.
   * \param[out] residual - Pointer to the total residual.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, CConfig* config) override;
};

/*!
 * \class CSourceConservative_AdjTurb
 * \brief Class for source term integration in adjoint turbulent problem using a conservative scheme.
 * \ingroup SourceDiscr
 * \author A. Bueno.
 */
class CSourceConservativeAdjTurb : public CNumerics {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceConservativeAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CSourceConservativeAdjTurb(void) override;

  /*!
   * \brief Source term integration using a conservative scheme.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ, CConfig* config) override;
};

/*!
 * \class CSourcePieceWise_AdjTurb
 * \brief Class for source term integration of the adjoint turbulent equation.
 * \ingroup SourceDiscr
 * \author A. Bueno.
 */
class CSourcePieceWiseAdjTurb : public CNumerics {
 private:
  su2double **tau, *velocity;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourcePieceWiseAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CSourcePieceWiseAdjTurb(void) override;

  /*!
   * \brief Source term integration of the adjoint turbulence equation.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ, CConfig* config) override;
};
