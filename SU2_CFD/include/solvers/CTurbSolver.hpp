/*!
 * \file CTurbSolver.hpp
 * \brief Headers of the CTurbSolver class
 * \author A. Bueno.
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

#include "CScalarSolver.hpp"
#include "../variables/CTurbVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

/*!
 * \class CTurbSolver
 * \brief Main class for defining the turbulence model solver.
 * \ingroup Turbulence_Model
 * \author A. Bueno.
 */
class CTurbSolver : public CScalarSolver<CTurbVariable> {
 protected:
  vector<su2activematrix> inletTurbVars; /*!< \brief Turbulence variables at inlet profiles */

  /*!
   * \brief Checks the convective scheme of the turbulence (or transition) equations, the interior and the boundaries
   *        use the edge kernel of the solver.
   * \param[in] config - Definition of the particular problem.
   * \param[in] equations - Name of the equations, for the error message.
   */
  static void CheckConvectiveScheme(const CConfig* config, const string& equations);

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] flowSolver - Flow solver the boundary ghost states mirror.
   */
  CTurbSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, bool conservative);

  /*!
   * \brief Impose via the residual the Euler wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCTurboRiemann(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) final;

  /*!
   * \brief Impose via the residual the Euler wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCGiles(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) final;

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) override;

  /*!
   * \brief Impose fixed values to turbulence quantities.
   * \details Turbulence quantities are set to far-field values in an upstream half-plane
   * in order to keep them from decaying.
   */
  void ImposeFixedValues(const CGeometry* geometry, const CConfig* config) final;

  /*!
   * \brief Register additional In- or Outputs for RANS.
   * \param[in] input - Boolean whether In- or Output should be registered.
   * \param[in] config - The particular config.
   * \returns The number of extra variables.
   */
  unsigned long RegisterSolutionExtra(bool input, const CConfig* config) final;

  /*!
   * \brief Compute a suitable under-relaxation parameter to limit the change in the solution variables over
   * a nonlinear iteration for stability.
   * \param[in] allowableRatio - Maximum percentage update in variable per iteration.
   */
  void ComputeUnderRelaxationFactorHelper(CSolver** solverContainer, su2double allowableRatio);
};
