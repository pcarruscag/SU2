/*!
 * \file CInviscidVortexSolution.hpp
 * \brief Header file for the class CInviscidVortexSolution.
 *        The implementations are in the <i>CInviscidVortexSolution.cpp</i> file.
 * \author T. Economon, E. van der Weide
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

#include <cmath>
#include "CVerificationSolution.hpp"

/*!
 * \class CInviscidVortexSolution
 * \brief Class to define the required data for the Inviscid Vortex.
 * \author E. van der Weide, T. Economon
 */
class CInviscidVortexSolution final : public CVerificationSolution {
 protected:
  /*--- Specific conditions for the inviscid vortex. ---*/
  su2double machVortex;  /*!< \brief Mach number of the undisturbed flow. */
  su2double x0Vortex;    /*!< \brief Initial x-coordinate of the vortex center. */
  su2double y0Vortex;    /*!< \brief Initial y-coordinate of the vortex center. */
  su2double rVortex;     /*!< \brief Radius of the vortex. */
  su2double epsVortex;   /*!< \brief Strength of the vortex. */
  su2double thetaVortex; /*!< \brief Advection angle (in degrees) of the vortex. */

  /*--- Variables involving gamma. */
  su2double gamma;    /*!< \brief Gamma */
  su2double gm1;      /*!< \brief Gamma minus 1 */
  su2double ovGm1;    /*!< \brief 1 over Gamma minus 1 */
  su2double gamOvGm1; /*!< \brief Gamma over Gamma minus 1 */

 public:
  /*!
   * \brief Constructor of the class.
   */
  CInviscidVortexSolution(void);

  /*!
   * \overload
   * \param[in] valNDim  - Number of dimensions of the problem.
   * \param[in] valNvar  - Number of variables of the problem.
   * \param[in] iMesh - Multigrid level of the solver.
   * \param[in] config    - Configuration of the particular problem.
   */
  CInviscidVortexSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CInviscidVortexSolution(void) override;

  /*!
   * \brief Get the exact solution at the current position and time.
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] t        - Current physical time.
   * \param[in] solution - Array where the exact solution is stored.
   */
  void GetSolution(const su2double* coords, const su2double t, su2double* solution) const override;

  /*!
   * \brief Get the boundary conditions state for an exact solution.
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] t        - Current physical time.
   * \param[in] solution - Array where the exact solution is stored.
   */
  void GetBCState(const su2double* coords, const su2double t, su2double* solution) const override;
};
