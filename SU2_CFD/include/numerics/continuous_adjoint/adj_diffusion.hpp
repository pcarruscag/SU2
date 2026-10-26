/*!
 * \file adj_diffusion.hpp
 * \brief Declarations of numerics classes for continuous adjoint
 *        diffusion discretization. Implemented in adj_diffusion.cpp.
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
 * \class CAvgGrad_AdjFlow
 * \brief Class for computing the adjoint viscous terms.
 * \ingroup ViscDiscr
 * \author F. Palacios
 */
class CAvgGradAdjFlow : public CNumerics {
private:
  su2double *velocityI;  /*!< \brief Auxiliary vector for storing the velocity of point i. */
  su2double *velocityJ;  /*!< \brief Auxiliary vector for storing the velocity of point j. */
  su2double *meanVelocity;
  su2double *meanGradPsiE;  /*!< \brief Counter for dimensions of the problem. */
  su2double **meanGradPhi;  /*!< \brief Counter for dimensions of the problem. */
  su2double *edgeVector;    /*!< \brief Vector going from node i to node j. */
  bool implicit;             /*!< \brief Implicit calculus. */

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradAdjFlow(void) override;

  /*!
   * \brief Residual computation.
   * \param[out] residualI - Pointer to the total residual at point i.
   * \param[out] residualJ - Pointer to the total residual at point j.
   */
  void ComputeResidual(su2double *residualI, su2double *residualJ,
                       su2double **jacobianIi, su2double **jacobianIj,
                       su2double **jacobianJi, su2double **jacobianJj, CConfig *config) override;
};

/*!
 * \class CAvgGradCorrected_AdjFlow
 * \brief Class for computing the adjoint viscous terms, including correction.
 * \ingroup ViscDiscr
 * \author A. Bueno.
 */
class CAvgGradCorrectedAdjFlow : public CNumerics {
private:
  su2double *velocityI;  /*!< \brief Auxiliary vector for storing the velocity of point i. */
  su2double *velocityJ;  /*!< \brief Auxiliary vector for storing the velocity of point j. */
  su2double *meanVelocity;
  su2double **meanGradPsiVar;           /*!< \brief Counter for dimensions of the problem. */
  su2double *edgeVector;                /*!< \brief Vector going from node i to node j. */
  su2double *projMeanGradPsiVarEdge;  /*!< \brief Projection of Mean_GradPsiVar onto Edge_Vector. */
  su2double *meanGradPsiE;              /*!< \brief Counter for dimensions of the problem. */
  su2double **meanGradPhi;              /*!< \brief Counter for dimensions of the problem. */
  bool implicit;                         /*!< \brief Boolean controlling Jacobian calculations. */

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradCorrectedAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradCorrectedAdjFlow(void) override;

  /*!
   * \brief Compute the adjoint flow viscous residual in a non-conservative way using an average of gradients and derivative correction.
   * \param[out] residualI - Pointer to the viscous residual at point i.
   * \param[out] residualJ - Pointer to the viscous residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double *residualI, su2double *residualJ,
                       su2double **jacobianIi, su2double **jacobianIj,
                       su2double **jacobianJi, su2double **jacobianJj, CConfig *config) override;
};

/*!
 * \class CAvgGrad_AdjTurb
 * \brief Class for adjoint turbulent using average of gradients with a correction.
 * \ingroup ViscDiscr
 * \author F. Palacios
 */
class CAvgGradAdjTurb : public CNumerics {
private:
  su2double **meanGradTurbPsi;
  su2double *projMeanGradTurbPsiKappa, *projMeanGradTurbPsiEdge, *projMeanGradTurbPsiCorrected;
  su2double *edgeVector;

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradAdjTurb(void) override;

  /*!
   * \brief Compute the adjoint turbulent residual using average of gradients and a derivative correction.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */

  void ComputeResidual(su2double *residual, su2double **jacobianI, su2double **jacobianJ, CConfig *config) override;

  /*!
   * \overload
   * \param[out] residualI - Pointer to the total residual at point i.
   * \param[out] residualJ - Pointer to the total viscosity residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double *residualI, su2double *residualJ,
                       su2double **jacobianIi, su2double **jacobianIj,
                       su2double **jacobianJi, su2double **jacobianJj, CConfig *config) override;
};

/*!
 * \class CAvgGradCorrected_AdjTurb
 * \brief Class for adjoint turbulent using average of gradients with a correction.
 * \ingroup ViscDiscr
 * \author A. Bueno.
 */
class CAvgGradCorrectedAdjTurb : public CNumerics {
private:
  su2double **meanGradTurbPsi;
  su2double *projMeanGradTurbPsiKappa, *projMeanGradTurbPsiEdge, *projMeanGradTurbPsiCorrected;
  su2double *edgeVector;

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradCorrectedAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradCorrectedAdjTurb(void) override;

  /*!
   * \brief Compute the adjoint turbulent residual using average of gradients and a derivative correction.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */

  void ComputeResidual(su2double *residual, su2double **jacobianI, su2double **jacobianJ, CConfig *config) override;

  /*!
   * \overload
   * \param[out] residualI - Pointer to the total residual at point i.
   * \param[out] residualJ - Pointer to the total viscosity residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double *residualI, su2double *residualJ,
                       su2double **jacobianIi, su2double **jacobianIj,
                       su2double **jacobianJi, su2double **jacobianJj, CConfig *config) override;
};
