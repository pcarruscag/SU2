/*!
 * \file CIntegration.hpp
 * \brief Declaration of the main routines to orchestrate space and time integration.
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

#include <cmath>
#include <iostream>
#include <cstdlib>

#include "../solvers/CSolver.hpp"
#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../../Common/include/CConfig.hpp"

using namespace std;

/*!
 * \class CIntegration
 * \ingroup Drivers
 * \brief Main class for doing the space integration, time integration, and monitoring
 *        of a system of Partial Differential Equations (PDE).
 * \author F. Palacios
 */
class CIntegration {
protected:
  int rank,      /*!< \brief MPI Rank. */
  size;          /*!< \brief MPI Size. */

  /*!
   * \brief Do the space integration of the numerical system.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] solver - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void SpaceIntegration(CGeometry *geometry, CSolver **solverContainer, CNumerics **numerics,
                         CConfig *config, unsigned short iMesh, unsigned short iRKStep,
                         unsigned short runTimeEqSystem);

  /*!
   * \brief Do the time integration (explicit or implicit) of the numerical system.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void TimeIntegration(CGeometry *geometry, CSolver **solverContainer, CConfig *config,
                        unsigned short iRKStep, unsigned short runTimeEqSystem);

public:
  /*!
   * \brief Constructor of the class.
   */
  CIntegration();

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CIntegration(void) = default;

  /*!
   * \brief Save the geometry at different time steps.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Mesh solver.
   * \param[in] config - Definition of the particular problem.
   */
  void SetDualTimeGeometry(CGeometry *geometry, CSolver *meshSolver, const CConfig *config, unsigned short iMesh);

  /*!
   * \brief Save the solution at different time steps, and reset certain fields for the next timestep.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Some solver.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void SetDualTimeSolver(const CGeometry *geometry, CSolver *solver, const CConfig *config, unsigned short iMesh);

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  virtual void MultiGridIteration(CGeometry ****geometry, CSolver *****solverContainer,
                                   CNumerics ******numericsContainer, CConfig **config,
                                   unsigned short runTimeEqSystem, unsigned short iZone, unsigned short iInst) { };

  /*!
   * \brief Report the convergence fields on the active mesh level to a Full-MG startup.
   * \param[in] convFields - Name and log10 value of each monitored residual field.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void MonitorFullMGStartup(const vector<pair<string, passivedouble> >& convFields,
                                     const CConfig *config) { };

  /*!
   * \brief Whether the Full-MG startup is still ramping the CFL of the finest grid.
   */
  virtual bool GetFullMGCFLRamp() const { return false; }

  /*!
   * \brief InnerIter at which the currently active Full-MG level became active.
   */
  virtual unsigned long GetLevelStartIter() const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  virtual void SingleGridIteration(CGeometry ****geometry, CSolver *****solverContainer,
                                    CNumerics ******numericsContainer, CConfig **config,
                                    unsigned short runTimeEqSystem, unsigned short iZone, unsigned short iInst) { };

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  virtual void StructuralIteration(CGeometry ****geometry, CSolver *****solverContainer,
                                    CNumerics ******numericsContainer, CConfig **config,
                                    unsigned short runTimeEqSystem, unsigned short iZone, unsigned short iInst) { };

};
