/*!
 * \file adj_convection.hpp
 * \brief Declarations of numerics classes for continuous adjoint
 *        convective discretization. Implemented in adj_convection.cpp.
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
 * \class CCentLax_AdjFlow
 * \brief Class for computing the Lax-Friedrich adjoint centered scheme.
 * \ingroup ConvDiscr
 * \author F. Palacios
 */
class CCentLaxAdjFlow : public CNumerics {
private:
  su2double *diffPsi;
  su2double *velocityI, *velocityJ;
  su2double *meanPhi;
  unsigned short iDim, jDim, iVar, jVar;
  su2double residual, projVelocityI, projVelocityJ, projPhi, projPhiVel, sqVel, phis1, phis2,
  meanPsiRho, meanPsiE, paramP, paramKappa0, localLambdaI, localLambdaJ, meanLambda,
  phiI, phiJ, sc2, stretchingFactor, epsilon0;
  bool implicit, gridMovement;

public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CCentLaxAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CCentLaxAdjFlow(void) override;

  /*!
   * \brief Compute the adjoint flow residual using a Lax method.
   * \param[out] resconvI - Pointer to the convective residual at point i.
   * \param[out] resviscI - Pointer to the artificial viscosity residual at point i.
   * \param[out] resconvJ - Pointer to the convective residual at point j.
   * \param[out] resviscJ - Pointer to the artificial viscosity residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual (su2double *resconvI, su2double *resviscI,
                        su2double *resconvJ, su2double *resviscJ,
                        su2double **jacobianIi, su2double **jacobianIj,
                        su2double **jacobianJi, su2double **jacobianJj,
                        CConfig *config) override;
};

/*!
 * \class CCentJST_AdjFlow
 * \brief Class for and adjoint centered scheme - JST.
 * \ingroup ConvDiscr
 * \author F. Palacios
 */
class CCentJSTAdjFlow : public CNumerics {
private:
  su2double *diffPsi, *diffLapl;
  su2double *velocityI, *velocityJ;
  su2double *meanPhi;
  unsigned short iDim, jDim, iVar, jVar;
  su2double residual, projVelocityI, projVelocityJ, projPhi, projPhiVel, sqVel, phis1, phis2;
  su2double meanPsiRho, meanPsiE, paramP, paramKappa4, paramKappa2, localLambdaI, localLambdaJ, meanLambda;
  su2double phiI, phiJ, sc4, stretchingFactor, epsilon4, epsilon2;
  bool implicit, gridMovement;

public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CCentJSTAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CCentJSTAdjFlow(void) override;

  /*!
   * \brief Compute the adjoint flow residual using a JST method.
   * \param[out] resconvI - Pointer to the convective residual at point i.
   * \param[out] resviscI - Pointer to the artificial viscosity residual at point i.
   * \param[out] resconvJ - Pointer to the convective residual at point j.
   * \param[out] resviscJ - Pointer to the artificial viscosity residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual (su2double *resconvI, su2double *resviscI,
                        su2double *resconvJ, su2double *resviscJ,
                        su2double **jacobianIi, su2double **jacobianIj,
                        su2double **jacobianJi, su2double **jacobianJj,
                        CConfig *config) override;
};

/*!
 * \class CUpwRoe_AdjFlow
 * \brief Class for solving an approximate Riemann solver of Roe
 *        for the adjoint flow equations.
 * \ingroup ConvDiscr
 * \author F. Palacios
 */
class CUpwRoeAdjFlow : public CNumerics {
private:
  su2double *residualRoe;
  su2double area, sx, sy, sz, rarea, nx, ny, nz, rhoL, uL, vL, wL, hL, rhoR,
  uR, vR, wR, hR, psi1, psi2, psi3, psi4, psi5;
  su2double h, u, v, w, c, psi1L, psi2L, psi3L, psi4L, psi5L,
  psi1R, psi2R, psi3R, psi4R, psi5R, qL, qR, projVelL, projVelR, vn,
  rrhoL, weight, rweight1, cc;
  su2double l1psi, l2psi, absQ, absQp, absQm, q2, alpha, betaU, betaV, betaW, q, l1l2p, l1l2m, eta;
  su2double roeDensity, roeSoundSpeed, *roeVelocity, *lambda, *velocityI, *velocityJ, **projFluxI, **projFluxJ,
  projModJacTensorIj, **projModJacTensor, energyI, energyJ, **pTensor, **invPTensor;
  unsigned short iDim, iVar, jVar, kVar;
  bool implicit, gridMovement;

public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwRoeAdjFlow(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwRoeAdjFlow(void) override;

  /*!
   * \brief Compute the adjoint Roe's flux between two nodes i and j.
   * \param[out] residualI - Pointer to the total residual at point i.
   * \param[out] residualJ - Pointer to the total residual at point j.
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
 * \class CUpwLin_AdjTurb
 * \brief Class for performing a linear upwind solver for the adjoint turbulence equations.
 * \ingroup ConvDiscr
 * \author A. Bueno.
 */
class CUpwLinAdjTurb : public CNumerics {
private:
  su2double *velocityI;

public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwLinAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwLinAdjTurb(void) override;

  /*!
   * \brief Compute the adjoint upwind flux between two nodes i and j.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual (su2double *residual, su2double **jacobianI, su2double **jacobianJ, CConfig *config) override;
};

/*!
 * \class CUpwSca_AdjTurb
 * \brief Class for doing a scalar upwind solver for the adjoint turbulence equations.
 * \ingroup ConvDiscr
 * \author A. Bueno.
 */
class CUpwScaAdjTurb : public CNumerics {
private:
  su2double *velocityI, *velocityJ;

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CUpwScaAdjTurb(unsigned short valNDim, unsigned short valNVar, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CUpwScaAdjTurb(void) override;

  /*!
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
