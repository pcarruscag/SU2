/*!
 * \file CAdjEulerSolver.hpp
 * \brief Headers of the CAdjEulerSolver class
 * \author F. Palacios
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

#include "CSolver.hpp"
#include "../variables/CAdjEulerVariable.hpp"

/*!
 * \class CAdjEulerSolver
 * \brief Main class for defining the Euler's adjoint flow solver.
 * \ingroup Euler_Equations
 * \author F. Palacios
 */
class CAdjEulerSolver : public CSolver {
protected:
  su2double
  psiRhoInf,     /*!< \brief PsiRho variable at the infinity. */
  psiEInf,       /*!< \brief PsiE variable at the infinity. */
  *phiInf;       /*!< \brief Phi vector at the infinity. */
  su2double
  *sensMach,     /*!< \brief Mach sensitivity coefficient for each boundary. */
  *sensAoA,      /*!< \brief Angle of attack sensitivity coefficient for each boundary. */
  *sensGeo,      /*!< \brief Shape sensitivity coefficient for each boundary. */
  *sensPress,         /*!< \brief Pressure sensitivity coefficient for each boundary. */
  *sensTemp,          /*!< \brief Temperature sensitivity coefficient for each boundary. */
  *sensBPress,        /*!< \brief Back pressure sensitivity coefficient for each boundary. */
  **cSensitivity;      /*!< \brief Shape sensitivity coefficient for each boundary and vertex. */
  vector<vector<vector<su2double>>> donorAdjVar;      /*!< \brief Value of the donor variables at each boundary. */
  su2double totalSensMach;     /*!< \brief Total mach sensitivity coefficient for all the boundaries. */
  su2double totalSensAoA;      /*!< \brief Total angle of attack sensitivity coefficient for all the boundaries. */
  su2double totalSensGeo;      /*!< \brief Total shape sensitivity coefficient for all the boundaries. */
  su2double totalSensPress;    /*!< \brief Total farfield sensitivity to pressure. */
  su2double totalSensTemp;     /*!< \brief Total farfield sensitivity to temperature. */
  su2double totalSensBPress;   /*!< \brief Total sensitivity to back pressure. */
  bool spaceCentered;           /*!< \brief True if space centered scheeme used. */
  su2double **jacobianAxisymmetric; /*!< \brief Storage for axisymmetric Jacobian. */
  su2double gamma;                   /*!< \brief Fluid's Gamma constant (ratio of specific heats). */
  su2double gammaMinusOne;         /*!< \brief Fluids's Gamma - 1.0  . */
  su2double *flowPrimVarI,          /*!< \brief Store the flow solution at point i. */
  *flowPrimVarJ;                    /*!< \brief Store the flow solution at point j. */
  vector<vector<unsigned long>> donorGlobalIndex;  /*!< \brief Value of the donor global index. */

  su2double pnorm,
  areaMonitored; /*!< \brief Store the total area of the monitored outflow surface (used for normalization in continuous adjoint outflow conditions) */

  su2double aCoeff, aCoeffInc, aCoeffOld;
  bool updateACoeff;

  CAdjEulerVariable* nodes = nullptr;  /*!< \brief The highest level in the variable hierarchy this solver can safely use. */

  /*!
   * \brief Return nodes to allow CSolver::base_nodes to be set.
   */
  inline CVariable* GetBaseClassPointerToNodes() override { return nodes; }

  /*!
   * \brief Compute the Least Squares gradient of an auxiliar variable on the profile surface.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetAuxVarSurfaceGradient(CGeometry *geometry, const CConfig *config);

public:

  /*!
   * \brief Constructor of the class.
   */
  CAdjEulerSolver(void);

  /*!
   * \overload
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  CAdjEulerSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Destructor of the class.
   */
  ~CAdjEulerSolver(void) override;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Index of the current iteration.
   */
  void SetTimeStep(CGeometry *geometry,
                    CSolver **solverContainer,
                    CConfig *config,
                    unsigned short iMesh,
                    unsigned long iteration) override;

  /*!
   * \brief Parallelization of Undivided Laplacian.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetMPIActDisk(CSolver **solverContainer, CGeometry *geometry, CConfig *config);

  /*!
   * \brief Created the force projection vector for adjoint boundary conditions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void SetForceProjVector(CGeometry *geometry,
                           CSolver **solverContainer,
                           CConfig *config) final;

  /*!
   * \brief Compute adjoint density at the infinity.
   * \return Value of the adjoint density at the infinity.
   */
  inline su2double GetPsiRhoInf(void) const final { return psiRhoInf; }

  /*!
   * \brief Compute the adjoint energy at the infinity.
   * \return Value of the adjoint energy at the infinity.
   */
  inline su2double GetPsiEInf(void) const final { return psiEInf; }

  /*!
   * \brief Compute Phi (adjoint velocity) at the infinity.
   * \param[in] dim - Index of the adjoint velocity vector.
   * \return Value of the adjoint velocity vector at the infinity.
   */
  inline su2double GetPhiInf(unsigned short dim) const final { return phiInf[dim]; }

  /*!
   * \brief Compute the spatial integration using a centered scheme for the adjoint equations.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void CenteredResidual(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics **numericsContainer,
                        CConfig *config,
                        unsigned short iMesh,
                        unsigned short iRKStep) final;

  /*!
   * \brief Compute the spatial integration using a upwind scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void UpwindResidual(CGeometry *geometry,
                      CSolver **solverContainer,
                      CNumerics **numericsContainer,
                      CConfig *config,
                      unsigned short iMesh) final;

  /*!
   * \brief Source term integration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SourceResidual(CGeometry *geometry,
                       CSolver **solverContainer,
                       CNumerics **numericsContainer,
                       CConfig *config,
                       unsigned short iMesh) override;

  /*!
   * \brief Source term integration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SourceTemplate(CGeometry *geometry,
                       CSolver **solverContainer,
                       CNumerics *numerics,
                       CConfig *config,
                       unsigned short iMesh) final;

  /*!
   * \brief Value of the characteristic variables at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline const su2double* GetDonorAdjVar(unsigned short marker, unsigned long vertex) const {
    return donorAdjVar[marker][vertex].data();
  }

  /*!
   * \brief Value of the characteristic variables at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline void SetDonorAdjVar(unsigned short marker,
                             unsigned long vertex,
                             unsigned short var,
                             su2double value) {
    donorAdjVar[marker][vertex][var] = value;
  }

  /*!
   * \brief Value of the characteristic variables at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline su2double GetDonorAdjVar(unsigned short marker,
                                  unsigned long vertex,
                                  unsigned short var) const {
    return donorAdjVar[marker][vertex][var];
  }

  /*!
   * \brief Value of the characteristic global index at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline unsigned long GetDonorGlobalIndex(unsigned short marker, unsigned long vertex) const final { return donorGlobalIndex[marker][vertex]; }

  /*!
   * \brief Value of the characteristic global index at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline void SetDonorGlobalIndex(unsigned short marker,
                                  unsigned long vertex,
                                  unsigned long index) final {
    donorGlobalIndex[marker][vertex] = index;
  }

  /*!
   * \brief Compute the sensor for higher order dissipation control in rotating problems.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCenteredDissipationSensor(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Update the AoA and freestream velocity at the farfield.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - current mesh level for the multigrid.
   * \param[in] output - boolean to determine whether to print output.
   */
  void SetFarfieldAoA(CGeometry *geometry,
                       CSolver **solverContainer,
                       CConfig *config,
                       unsigned short iMesh,
                       bool output);

  /*!
   * \brief Impose via the residual the adjoint Euler wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCEulerWall(CGeometry      *geometry,
                     CSolver        **solverContainer,
                     CNumerics      *convNumerics,
                     CNumerics      *viscNumerics,
                     CConfig        *config,
                     unsigned short marker) override;

  /*!
   * \brief Impose an actuator disk inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCActDiskInlet(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics *convNumerics,
                        CNumerics *viscNumerics,
                        CConfig *config,
                        unsigned short marker) final;

  /*!
   * \brief Impose an actuator disk outlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCActDiskOutlet(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics *convNumerics,
                        CNumerics *viscNumerics,
                        CConfig *config,
                        unsigned short marker) final;

  /*!
   * \brief Impose an actuator disk inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   * \param[in] inletSurface - Boolean for whether val_marker is an inlet
   */
  void BCActDisk(CGeometry *geometry,
                  CSolver **solverContainer,
                  CNumerics *convNumerics,
                  CNumerics *viscNumerics,
                  CConfig *config,
                  unsigned short marker,
                  bool inletSurface) final;

  /*!
   * \brief Impose via the residual the adjoint symmetry boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCSymPlane(CGeometry      *geometry,
                    CSolver        **solverContainer,
                    CNumerics      *convNumerics,
                    CNumerics      *viscNumerics,
                    CConfig        *config,
                    unsigned short marker) final;

  /*!
   * \brief Impose the boundary condition to the far field using characteristics.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCFarField(CGeometry *geometry,
                    CSolver **solverContainer,
                    CNumerics *convNumerics,
                    CNumerics *viscNumerics,
                    CConfig *config,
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
                unsigned short marker) final;


  /*!
   * \brief Impose the supersonic inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] solver - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCSupersonicInlet(CGeometry *geometry,
                           CSolver **solverContainer,
                           CNumerics *convNumerics,
                           CNumerics *viscNumerics,
                           CConfig *config,
                           unsigned short marker) final;

  /*!
   * \brief Impose the supersonic outlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] solver - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCSupersonicOutlet(CGeometry *geometry,
                            CSolver **solverContainer,
                            CNumerics *convNumerics,
                            CNumerics *viscNumerics,
                            CConfig *config,
                            unsigned short marker) final;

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
                 unsigned short marker) final;


  /*!
   * \brief Impose the engine inflow adjoint boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCEngineInflow(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics *convNumerics,
                        CNumerics *viscNumerics,
                        CConfig *config,
                        unsigned short marker) final;

  /*!
   * \brief Impose the engine exhaust boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCEngineExhaust(CGeometry *geometry,
                         CSolver **solverContainer,
                         CNumerics *convNumerics,
                         CNumerics *viscNumerics,
                         CConfig *config,
                         unsigned short marker) final;

  /*!
   * \brief Update the solution using a Runge-Kutta strategy.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void ExplicitRKIteration(CGeometry *geometry,
                            CSolver **solverContainer,
                            CConfig *config,
                            unsigned short iRKStep) final;

  /*!
   * \brief Update the solution using a explicit Euler scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ExplicitEulerIteration(CGeometry *geometry,
                               CSolver **solverContainer,
                               CConfig *config) final;

  /*!
   * \brief Update the solution using an implicit solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitEulerIteration(CGeometry *geometry,
                               CSolver **solverContainer,
                               CConfig *config) final;

  /*!
   * \brief Initialize the residual vectors.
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
   * \brief Compute the inviscid sensitivity of the functional.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void InviscidSensitivity(CGeometry *geometry,
                            CSolver **solverContainer,
                            CNumerics *numerics,
                            CConfig *config) final;

  /*!
   * \brief Smooth the inviscid sensitivity of the functional.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void SmoothSensitivity(CGeometry *geometry,
                          CSolver **solverContainer,
                          CNumerics *numerics,
                          CConfig *config) final;

  /*!
   * \brief Get the shape sensitivity coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the sensitivity coefficient.
   */
  inline su2double GetCSensitivity(unsigned short marker,
                                   unsigned long vertex) const final{
    return cSensitivity[marker][vertex];
  }

  /*!
   * \brief Set the shape sensitivity coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \param[in] sensitivity - Value of the sensitivity coefficient.
   */
  inline void SetCSensitivity(unsigned short marker,
                              unsigned long vertex,
                              su2double sensitivity) final {
    cSensitivity[marker][vertex] = sensitivity;
  }

  /*!
   * \brief Provide the total shape sensitivity coefficient.
   * \return Value of the geometrical sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline su2double GetTotalSensGeo() const final { return totalSensGeo; }

  /*!
   * \brief Set the total Mach number sensitivity coefficient.
   * \return Value of the Mach sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline su2double GetTotalSensMach() const final { return totalSensMach; }

  /*!
   * \brief Set the total angle of attack sensitivity coefficient.
   * \return Value of the angle of attack sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline su2double GetTotalSensAoA() const final { return totalSensAoA; }

  /*!
   * \brief Set the total farfield pressure sensitivity coefficient.
   * \return Value of the farfield pressure sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline su2double GetTotalSensPress() const final { return totalSensPress; }

  /*!
   * \brief Set the total farfield temperature sensitivity coefficient.
   * \return Value of the farfield temperature sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline su2double GetTotalSensTemp() const final { return totalSensTemp; }

  /*!
   * \author H. Kline
   * \brief Get the total Back pressure number sensitivity coefficient.
   * \return Value of the Back sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline su2double GetTotalSensBPress() const final { return totalSensBPress; }

  /*!
   * \brief Set the total residual adding the term that comes from the Dual Time Strategy.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void SetResidualDualTime(CGeometry *geometry,
                            CSolver **solverContainer,
                            CConfig *config,
                            unsigned short iRKStep,
                            unsigned short iMesh,
                            unsigned short runTimeEqSystem) final;

  /*!
   * \brief Set the initial condition for the Euler Equations.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] ExtIter - External iteration.
   */
  void SetInitialCondition(CGeometry **geometry,
                           CSolver ***solverContainer,
                           CConfig *config,
                           unsigned long timeIter) final;

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry **geometry,
                   CSolver ***solver,
                   CConfig *config,
                   int iter,
                   bool updateGeo) final;

};
