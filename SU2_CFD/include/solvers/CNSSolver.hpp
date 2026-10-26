/*!
 * \file CNSSolver.hpp
 * \brief Headers of the CNSSolver class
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

#include "CEulerSolver.hpp"

/*!
 * \class CNSSolver
 * \brief Main class for defining the Navier-Stokes flow solver.
 * \ingroup Navier_Stokes_Equations
 * \author F. Palacios
 */
class CNSSolver final : public CEulerSolver {
private:

  vector<su2double> surfaceBuffetMetric;  /*!< \brief Integrated separation sensor for each monitoring surface. */
  vector<su2double> buffetMetric;          /*!< \brief Integrated separation sensor for each boundary. */
  vector<vector<su2double> > buffetSensor; /*!< \brief Separation sensor for each boundary and vertex. */
  su2double totalBuffetMetric = 0.0;      /*!< \brief Integrated separation sensor for all the boundaries. */

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config - Definition of the particular problem.
   */
  void SetRoeDissipation(CGeometry *geometry, CConfig *config) override;

  /*!
   * \brief Compute the velocity^2, SoundSpeed, Pressure, Enthalpy, Viscosity.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \return - The number of non-physical points.
   */
  unsigned long SetPrimitiveVariables(CSolver **solverContainer,
                                       const CConfig *config) override;

  /*!
   * \brief Common code for wall boundaries, add the residual and Jacobian
   * contributions due to grid motion associated with a particular boundary point.
   */
  void AddDynamicGridResidualContribution(unsigned long iPoint,
                                          unsigned long pointNormal,
                                          const CGeometry* geometry,
                                          const su2double* unitNormal,
                                          su2double area,
                                          const su2double* gridVel,
                                          su2double** jacobianI,
                                          su2double& resConv,
                                          su2double& resVisc) const;

  /*!
   * \brief Get the wall temperature at a given vertex of a given marker for CHT problems.
   */
  su2double GetCHTWallTemperature(const CConfig* config,
                                  unsigned short marker,
                                  unsigned long iVertex,
                                  su2double thermalConductivity,
                                  su2double distIj,
                                  su2double there,
                                  su2double temperatureRef) const;

  /*!
   * \brief Generic implementation of the isothermal wall also covering CHT cases,
   * for which the wall temperature is given by GetCHTWallTemperature.
   */
  void BCIsothermalWallGeneric(CGeometry *geometry,
                                  CSolver **solverContainer,
                                  CNumerics *convNumerics,
                                  CNumerics *viscNumerics,
                                  CConfig *config,
                                  unsigned short marker,
                                  bool chtMode = false);

  /*!
   * \brief Generic implementation of the heatflux and heat-transfer/convection walls.
   */
  void BCHeatFluxWallGeneric(const CGeometry *geometry,
                                const CConfig *config,
                                unsigned short marker,
                                unsigned short kindBoundary);

  /*!
   * \brief Compute the viscous contribution for a particular edge.
   * \param[in] iEdge - Edge for which the flux and Jacobians are to be computed.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \return The viscous Jacobians, to be applied by the caller together with the convective part.
   */
  CNumerics::ResidualType<> Viscous_Residual(unsigned long iEdge, CGeometry *geometry, CSolver **solverContainer,
                                             CNumerics *numerics, CConfig *config) override;

  /*!
   * \brief Computes the wall shear stress (Tau_Wall) on the surface using a wall function.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void SetTauWallWF(CGeometry *geometry, CSolver** solverContainer, const CConfig* config);

public:
  /*!
   * \brief Constructor of the class.
   */
  CNSSolver() = default;

  /*!
   * \overload
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CNSSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Destructor of the class.
   */
  ~CNSSolver() override = default;

  /*!
   * \brief Provide the buffet metric.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the buffet metric on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceBuffetMetric(unsigned short marker) const override { return surfaceBuffetMetric[marker]; }

  /*!
   * \brief Get the buffet metric.
   * \return Value of the buffet metric.
   */
  inline su2double GetTotalBuffetMetric() const override { return totalBuffetMetric; }

  /*!
   * \brief Restart residual and compute gradients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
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
   * \brief Compute weighted-sum "combo" objective output
   * \param[in] config - Definition of the particular problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  void EvaluateObjFunc(const CConfig *config, CSolver **solver) override;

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
                        unsigned short marker) override;

  /*!
   * \brief Impose a heat flux by prescribing a heat transfer coefficient and a temperature at infinity.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCHeatTransferWall(const CGeometry *geometry,
                            const CConfig *config,
                            const unsigned short marker) override;

  /*!
   * \brief Impose the Navier-Stokes boundary condition (strong).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCIsothermalWall(CGeometry *geometry,
                          CSolver **solverContainer,
                          CNumerics *convNumerics,
                          CNumerics *viscNumerics,
                          CConfig *config,
                          unsigned short marker) override;

  /*!
   * \brief Impose the Navier-Stokes boundary condition (strong) with values from a CHT coupling.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCConjugateHeatInterface(CGeometry *geometry,
                                  CSolver **solverContainer,
                                  CNumerics *numerics,
                                  CConfig *config,
                                  unsigned short marker) override;

  /*!
   * \brief Compute the buffet sensor.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void BuffetMonitoring(const CGeometry *geometry, const CConfig *config) override;

  /*!
   * \brief Get the value of the buffet sensor
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the buffet sensor.
   */
  inline su2double GetBuffetSensor(unsigned short marker, unsigned long vertex) const override {
    return buffetSensor[marker][vertex];
  }
};
