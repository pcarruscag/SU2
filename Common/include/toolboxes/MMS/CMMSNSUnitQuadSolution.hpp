/*!
 * \file CMMSNSUnitQuadSolution.hpp
 * \brief Header file for the class CMMSNSUnitQuadSolution.
 *        The implementations are in the <i>CMMSNSUnitQuadSolution.cpp</i> file.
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
 * \class CMMSNSUnitQuadSolution
 * \brief Class to define the required data for the manufactured solution of the
          laminar Navier-Stokes equations on a unit quad.
 * \author E. van der Weide, T. Economon
 */
class CMMSNSUnitQuadSolution final : public CVerificationSolution {
 protected:
  /*--- Variables that define the solution and MMS source term. ---*/
  su2double gamma;        /*!< \brief Specific heat ratio. */
  su2double rGas;         /*!< \brief Gas constant. */
  su2double viscosity;    /*!< \brief Viscosity, must be constant. */
  su2double conductivity; /*!< \brief Thermal conductivity, must be constant. */

  /*--- Constants, which describe this manufactured solution. This is a viscous
        solution on the unit quad, where the primitive variables vary as a
        combination of sine and cosine functions. The unit quad is probably not
        necessary, and an arbitrary domain should work as well. ---*/

  su2double l;      /*!< \brief Length scale. */
  su2double aPx;    /*!< \brief Parameter for the pressure solution. */
  su2double aPxy;   /*!< \brief Parameter for the pressure solution. */
  su2double aPy;    /*!< \brief Parameter for the pressure solution. */
  su2double aRhox;  /*!< \brief Parameter for the density solution. */
  su2double aRhoxy; /*!< \brief Parameter for the density solution. */
  su2double aRhoy;  /*!< \brief Parameter for the density solution. */
  su2double aUx;    /*!< \brief Parameter for the x-velocity solution. */
  su2double aUxy;   /*!< \brief Parameter for the x-velocity solution. */
  su2double aUy;    /*!< \brief Parameter for the x-velocity solution. */
  su2double aVx;    /*!< \brief Parameter for the y-velocity solution. */
  su2double aVxy;   /*!< \brief Parameter for the y-velocity solution. */
  su2double aVy;    /*!< \brief Parameter for the y-velocity solution. */
  su2double p0;     /*!< \brief Parameter for the pressure solution. */
  su2double pX;     /*!< \brief Parameter for the pressure solution. */
  su2double pXy;    /*!< \brief Parameter for the pressure solution. */
  su2double pY;     /*!< \brief Parameter for the pressure solution. */
  su2double rho0;   /*!< \brief Parameter for the density solution. */
  su2double rhoX;   /*!< \brief Parameter for the density solution. */
  su2double rhoXy;  /*!< \brief Parameter for the density solution. */
  su2double rhoY;   /*!< \brief Parameter for the density solution. */
  su2double u0;     /*!< \brief Parameter for the x-velocity solution. */
  su2double uX;     /*!< \brief Parameter for the x-velocity solution. */
  su2double uXy;    /*!< \brief Parameter for the x-velocity solution. */
  su2double uY;     /*!< \brief Parameter for the x-velocity solution. */
  su2double v0;     /*!< \brief Parameter for the y-velocity solution. */
  su2double vX;     /*!< \brief Parameter for the y-velocity solution. */
  su2double vXy;    /*!< \brief Parameter for the y-velocity solution. */
  su2double vY;     /*!< \brief Parameter for the y-velocity solution. */

 public:
  /*!
   * \brief Constructor of the class.
   */
  CMMSNSUnitQuadSolution(void);

  /*!
   * \overload
   * \param[in] valNDim  - Number of dimensions of the problem.
   * \param[in] valNvar  - Number of variables of the problem.
   * \param[in] iMesh - Multigrid level of the solver.
   * \param[in] config    - Configuration of the particular problem.
   */
  CMMSNSUnitQuadSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CMMSNSUnitQuadSolution(void) override;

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

  /*!
   * \brief Get the source term for the manufactured solution (MMS).
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] t        - Current physical time.
   * \param[in] val_solution - Array where the exact solution is stored.
   */
  void GetMMSSourceTerm(const su2double* coords, const su2double t, su2double* source) const override;

  /*!
   * \brief Whether or not this verification solution is a manufactured solution.
   * \return  - True, because this is a manufactured solution.
   */
  bool IsManufacturedSolution(void) const override;
};
