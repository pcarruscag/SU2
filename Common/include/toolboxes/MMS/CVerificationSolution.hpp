/*!
 * \file CVerificationSolution.hpp
 * \brief Header file for the base class CVerificationSolution.
 *        The implementations are in the <i>CVerificationSolution.cpp</i> file.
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
#include "../../CConfig.hpp"

/*!
 * \class CVerificationSolution
 * \brief Class for holding verification PDE solutions, e.g., phi = phi(x,y,z,t),
 *        used for initial conditions, analytic solutions, manufactured solutions.
 * \author T. Economon, E. van der Weide
 */
class CVerificationSolution {
 protected:
  int rank; /*!< \brief MPI Rank. */
  int size; /*!< \brief MPI Size. */

  unsigned short nDim; /*!< \brief Number of dimension of the problem. */
  unsigned short nVar; /*!< \brief Number of variables of the problem  */

  MainSolver kindSolver; /*!< \brief The kind of solver we are running. */

 private:
  su2double* errorRMS; /*!< \brief Vector with the global RMS error for each variable in a verification case. */
  su2double* errorMax; /*!< \brief Vector with the global max error for each variable in a verification case. */
  unsigned long* errorPointMax;   /*!< \brief Global index for the node with the max error in a verification case. */
  su2double** errorPointMaxCoord; /*!< \brief Coordinates for the node with the max error in a verification case. */

 public:
  /*!
   * \brief Constructor of the class.
   */
  CVerificationSolution(void);

  /*!
   * \overload
   * \param[in] valNDim  - Number of dimensions of the problem.
   * \param[in] valNvar  - Number of variables of the problem.
   * \param[in] iMesh - Multigrid level of the solver.
   * \param[in] config    - Definition of the particular problem.
   */
  CVerificationSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CVerificationSolution(void);

  /*!
   * \brief Get the exact solution at the current position and time.
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] t        - Current physical time.
   * \param[in] solution - Array where the exact solution is stored.
   */
  virtual void GetSolution(const su2double* coords, const su2double t, su2double* solution) const;

  /*!
   * \brief Get the exact solution at the current position and t = 0.
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] solution - Array where the exact solution is stored.
   */
  void GetInitialCondition(const su2double* coords, su2double* solution) const;

  /*!
   * \brief Get the boundary conditions state for an exact solution.
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] t        - Current physical time.
   * \param[in] solution - Array where the exact solution is stored.
   */
  virtual void GetBCState(const su2double* coords, const su2double t, su2double* solution) const;

  /*!
   * \brief Get the source term for the manufactured solution (MMS).
   * \param[in] coords   - Cartesian coordinates of the current position.
   * \param[in] t        - Current physical time.
   * \param[in] val_solution - Array where the exact solution is stored.
   */
  virtual void GetMMSSourceTerm(const su2double* coords, const su2double t, su2double* source) const;

  /*!
   * \brief Whether or not this verification solution is a manufactured solution.
   * \return  - False as default value. Overwrite this function for a
                manufactured solution.
   */
  virtual bool IsManufacturedSolution(void) const;

  /*!
   * \brief Whether or not the exact solution is known for this verification solution.
   * \return  - True as default value. Overwrite this function if the exact
                solution is not known.
   */
  virtual bool ExactSolutionKnown(void) const;

  /*!
   * \brief Get the local error defined as the local solution minus the verification solution.
   * \param[in]  coords   - Cartesian coordinates of the current position.
   * \param[in]  valSolution - Array where the exact solution is stored.
   * \param[out] error    - Array where the local error is stored.
   */
  void GetLocalError(const su2double* coords, const su2double t, const su2double* valSolution, su2double* error) const;

  /*!
   * \brief Set the global RMS error for verification cases.
   * \param[in] var   - Index of the variable.
   * \param[in] error - Value of the RMS error to store in the position <i>val_var</i>.
   */
  void SetErrorRMS(unsigned short var, su2double error) { errorRMS[var] = error; }

  /*!
   * \brief Increments the global RMS error for verification cases.
   * \param[in] var   - Index of the variable.
   * \param[in] error - Value of the RMS error to store in the position <i>val_var</i>.
   */
  void AddErrorRMS(unsigned short var, su2double error) { errorRMS[var] += error; }

  /*!
   * \brief Get the global RMS error for verification cases.
   * \param[in] var - Index of the variable.
   * \return Value of global RMS error for the variable in the position <i>val_var</i>.
   */
  su2double GetErrorRMS(unsigned short var) const { return errorRMS[var]; }

  /*!
   * \brief Set the global maximum error for verification cases.
   * \param[in] var   - Index of the variable.
   * \param[in] error - Value of the maximum error to store in the position <i>val_var</i>.
   */
  void SetErrorMax(unsigned short var, su2double error, unsigned long point) {
    errorMax[var] = error;
    errorPointMax[var] = point;
  }

  /*!
   * \brief Increment the global maximum error for verification cases.
   * \param[in] var   - Index of the variable.
   * \param[in] error - Value of the maximum error to store in the position <i>val_var</i>.
   * \param[in] point - Value of the point index for the max error.
   * \param[in] coord - Location (x, y, z) of the max error point.
   */
  void AddErrorMax(unsigned short var, su2double error, unsigned long point, const su2double* coord) {
    if (error > errorMax[var]) {
      errorMax[var] = error;
      errorPointMax[var] = point;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) errorPointMaxCoord[var][iDim] = coord[iDim];
    }
  }

  /*!
   * \brief Get the global maximum error for verification cases.
   * \param[in] var - Index of the variable.
   * \return Value of global maximum error for the variable in the position <i>val_var</i>.
   */
  su2double GetErrorMax(unsigned short var) const { return errorMax[var]; }

  /*!
   * \brief Get the global index of the node with the max error for verification cases.
   * \param[in] var - Index of the variable.
   * \return Global index of the point with the max error for the variable in the position <i>val_var</i>.
   */
  unsigned long GetErrorPointMax(unsigned short var) const { return errorPointMax[var]; }

  /*!
   * \brief Get the coordinates of the node with the max error for verification cases.
   * \param[in] var - Index of the variable.
   * \return Coordinates of the point with the max error for the variable in the position <i>val_var</i>.
   */
  const su2double* GetErrorPointMaxCoord(unsigned short var) const { return errorPointMaxCoord[var]; }

  /*!
   * \brief Calculate the global error metrics for verification cases.
   * \param[in] nDOFsGlobal - Global number of degrees of freedom for the current problem.
   * \param[in] config      - Definition of the particular problem.
   */
  void SetVerificationError(unsigned long nDOFsGlobal, CConfig* config);
};
