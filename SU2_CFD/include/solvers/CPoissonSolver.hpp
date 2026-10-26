/*!
 * \file CPoissonSolver.hpp
 * \brief Headers of the CPoissonSolver class
 * \author T. Aalbers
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
#include "../variables/CPoissonVariable.hpp"

/*!
 * \class CPoissonSolver
 * \brief Main class for defining the finite-volume poisson equation solver.
 * \author T. Aalbers
 * \version 8.5.0 "Harrier"
 */
class CPoissonSolver final : public CScalarSolver<CPoissonVariable> {
protected:
  static constexpr size_t MAXNDIM = 3; /*!< \brief Max number of space dimensions, used in some static arrays. */
  static constexpr size_t MAXNVAR = 1; /*!< \brief Max number of variables, for static arrays. */

public:

  /*
   * \overload
   * \param[in] geometry - Geometrical definition of the problem
   * \param[in] config - Definition of the particular problem
   */
  CPoissonSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Restart residual and compute gradients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] output - boolean to determine whether to print output.
   */
  void Preprocessing(CGeometry *geometry,
                    CSolver **solverContainer,
                    CConfig *config,
                    unsigned short iMesh,
                    unsigned short iRKStep,
                    unsigned short runTimeEqSystem,
                    bool output) override;

  /*!
   * \brief Correct the pressure and velocities for the flow solution
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void Postprocessing(CGeometry *geometry,
                                     CSolver **solverContainer,
                                     CConfig *config,
                                     unsigned short iMesh) final;

  /*!
   * \brief Compute the diffusion of the pressure correction, through the CScalarFlux_Poisson
   *        edge kernel; the equation has no convective term, see Upwind_Residual.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void ViscousResidual(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics **numericsContainer,
                        CConfig *config,
                        unsigned short iMesh,
                        unsigned short iRKStep) override;

 /*!
   * \brief Source term computation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SourceResidual(CGeometry *geometry, CSolver **solverContainer,  CNumerics **numericsContainer,
                       CConfig *config, unsigned short iMesh) override;

  /*!
   * \brief No upwind residual for poisson equation.
   */
  void UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                       CConfig* config, unsigned short iMesh) override {}                   

  /*!
   * \brief Update the solution using an implicit solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitEulerIteration(CGeometry *geometry, CSolver **solverContainer, CConfig *config) override;

  /*!
   * \brief No time step as it is a stationary problem
   */
  void SetTimeStep(CGeometry *geometry,
                    CSolver **solverContainer,
                    CConfig *config,
                    unsigned short iMesh,
                    unsigned long iteration) override {}

  /*!
   * \brief Add the change of density in time to the mass balance (variable density only).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void SetResidualDualTime(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iRKStep,
                            unsigned short iMesh, unsigned short runTimeEqSystem) override;

  /*!
   * \brief The pressure correction is reset to zero every iteration (see Preprocessing), so it
   *        carries no state that a restart file needs to provide.
   */
  void LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter,
                   bool updateGeo) override {}

  /*!
   * \brief Compute the coefficients for the pressure correction equation based
   *        on the residuals from the solution of the momentum equation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] periodic - Flag for periodic boundary conditions.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SetMomCoeff(CGeometry *geometry, CSolver **solverContainer, CConfig *config, bool periodic, unsigned short iMesh) final;


  /*!
   * \brief Compute the HbyA based on the momentum correction to be used in second PISO 
   *        correction equation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void ComputeHbyA(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh) final;

  /*!
   * \brief Impose a constant heat-flux condition at the wall.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCHeatFluxWall(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics *convNumerics,
                        CNumerics *viscNumerics,
                        CConfig *config,
                        unsigned short marker) final;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCFarField(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics, CNumerics *viscNumerics, CConfig *config,
                            unsigned short marker) final;

  /*!
   * \brief Impose the inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCInlet(CGeometry *geometry,
                CSolver **solverContainer,
                CNumerics *convNumerics,
                CNumerics *viscNumerics,
                CConfig *config,
                unsigned short marker) override;
  /*!
   * \brief Impose the outlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCOutlet(CGeometry *geometry,
                 CSolver **solverContainer,
                 CNumerics *convNumerics,
                 CNumerics *viscNumerics,
                 CConfig *config,
                 unsigned short marker) override;

};
