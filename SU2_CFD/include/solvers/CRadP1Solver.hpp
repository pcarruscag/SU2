/*!
 * \file CRadP1Solver.hpp
 * \brief Declaration and inlines of the class to compute a P1 radiation problem.
 * \author Ruben Sanchez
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

#include "CRadSolver.hpp"

class CRadP1Solver final : public CRadSolver {
 private:
 protected:
  su2double temperatureInf; /*!< \brief Temperature at the infinity. */

  /*!
   * \brief Impose the Marshak boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCMarshak(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker);

 public:
  /*!
   * \brief Constructor of the class.
   */
  CRadP1Solver(void);

  /*!
   * \overload
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] FluidModel
   */
  CRadP1Solver(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CRadP1Solver(void) override;

  /*!
   * \brief Creates the numerics objects of the solver, one per term and per thread.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void InstantiateNumerics(const CGeometry* geometry, CConfig* config, unsigned short iMesh) final;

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
  void Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                     unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) override;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void Postprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh) override;

  /*!
   * \brief Update the solution using an implicit solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) override;

  /*!
   * \brief Compute the viscous residuals for the turbulent equation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void ViscousResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer, CConfig* config,
                       unsigned short iMesh, unsigned short iRKStep) override;

  /*!
   * \brief Source term computation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer, CConfig* config,
                      unsigned short iMesh) override;

  /*!
   * \brief Impose the Marshak BC on Heatflux wall boundaries.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                      CConfig* config, unsigned short marker) override {
    BCMarshak(geometry, solverContainer, config, marker);
  }

  /*!
   * \brief Impose an isothermal wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCIsothermalWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                        CNumerics* viscNumerics, CConfig* config, unsigned short marker) override;

  /*!
   * \brief Impose the Far Field boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                  CConfig* config, unsigned short marker) override;

  /*!
   * \brief Impose the Marshak BC on inlet boundaries.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                      CConfig* config, unsigned short marker) override {
    BCMarshak(geometry, solverContainer, config, marker);
  }

  /*!
   * \brief Impose the Marshak BC on outlet boundaries.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                       CConfig* config, unsigned short marker) override {
    BCMarshak(geometry, solverContainer, config, marker);
  }

  /*!
   * \brief Impose via the Marshak BC on Euler walls.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCEulerWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                          CNumerics* viscNumerics, CConfig* config, unsigned short marker) override {
    BCMarshak(geometry, solverContainer, config, marker);
  }

  /*!
   * \brief Impose the Marshak BC on sliding interfaces.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline void BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                               CNumerics* viscNumerics, CConfig* config) override {
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) == FLUID_INTERFACE) {
        BCMarshak(geometry, solverContainer, config, iMarker);
      }
    }
  }

  /*!
   * \brief Impose the Marshak BC on conjugate heat interfaces.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCConjugateHeatInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics,
                                       CConfig* config, unsigned short marker) override {
    BCMarshak(geometry, solverContainer, config, marker);
  }

  /*!
   * \brief Compute the time step for solving the Radiation P1 equation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Index of the current iteration.
   */
  void SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                   unsigned long iteration) override;

  /*!
   * \brief Set the freestream temperature.
   * \param[in] Value of freestream temperature.
   */
  inline void SetTemperatureInf(const su2double tInf) override { temperatureInf = tInf; }

  /*!
   * \brief Get the temperature value at infinity.
   * \return Value of the temperature at infinity.
   */
  inline su2double GetTemperatureInf(void) const { return temperatureInf; }
};
