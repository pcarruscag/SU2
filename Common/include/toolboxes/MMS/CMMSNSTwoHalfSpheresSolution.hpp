/*!
 * \file CMMSNSTwoHalfSpheresSolution.hpp
 * \brief Header file for the class CMMSNSTwoHalfSpheresSolution.
 *        The implementations are in the <i>CMMSNSTwoHalfSpheresSolution.cpp</i> file.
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
 * \class CMMSNSTwoHalfSpheresSolution
 * \brief Class to define the required data for the manufactured solution of the
          laminar Navier-Stokes equations on the domain between two half spheres.
 * \author E. van der Weide, T. Economon
 */
class CMMSNSTwoHalfSpheresSolution final : public CVerificationSolution {
 protected:
  /*--- Variables that define the solution and MMS source term. ---*/
  su2double gamma;        /*!< \brief Specific heat ratio. */
  su2double rGas;         /*!< \brief Gas constant. */
  su2double viscosity;    /*!< \brief Constant viscosity. */
  su2double conductivity; /*!< \brief Constant thermal conductivity. */
  su2double tWall;        /*!< \brief Prescribed wall temperature at the outer wall. */

  su2double pressureRef; /*!< \brief Reference pressure for non-dimensionalization. */
  su2double densityRef;  /*!< \brief Reference density for non-dimensionalization.  */
  su2double velocityRef; /*!< \brief Reference velocity for non-dimensionalization. */

  /*--- Constants, which describe this manufactured solution. The primitive variables
        rho, T, u, v and w are described by analytical functions in such a way that the
        inner wall is an adiabatic no-slip wall and the outer wall is an isothermal
        no-slip wall. ---*/
  su2double rho0; /*!< \brief Constant density. */
  su2double u0;   /*!< \brief Maximum x-velocity in the domain. */
  su2double v0;   /*!< \brief Maximum y-velocity in the domain. */
  su2double w0;   /*!< \brief Maximum z-velocity in the domain. */

  su2double aT1; /*!< \brief Parameter for the temperature solution. */
  su2double aT2; /*!< \brief Parameter for the temperature solution. */

 public:
  /*!
   * \brief Constructor of the class.
   */
  CMMSNSTwoHalfSpheresSolution(void);

  /*!
   * \overload
   * \param[in] valNDim  - Number of dimensions of the problem.
   * \param[in] valNvar  - Number of variables of the problem.
   * \param[in] iMesh - Multigrid level of the solver.
   * \param[in] config    - Configuration of the particular problem.
   */
  CMMSNSTwoHalfSpheresSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CMMSNSTwoHalfSpheresSolution(void) override;

  /*!
   * \brief Get the exact solution at the current position and time.
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] valT        - Current physical time.
   * \param[in] solution - Array where the exact solution is stored.
   */
  void GetSolution(const su2double* coords, const su2double valT, su2double* solution) const override;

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
