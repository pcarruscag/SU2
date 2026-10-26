/*!
 * \file CEulerSolver.hpp
 * \brief Headers of the CEulerSolver class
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

#include "CFVMFlowSolverBase.hpp"
#include "../variables/CEulerVariable.hpp"
#include "../output/CTurboOutput.hpp"

/*!
 * \class CEulerSolver
 * \ingroup Euler_Equations
 * \brief Class for compressible inviscid flow problems, serves as base for Navier-Stokes/RANS.
 * \author F. Palacios
 */
class CEulerSolver : public CFVMFlowSolverBase<CEulerVariable, EnumRegime::COMPRESSIBLE> {
protected:
  using BaseClass = CFVMFlowSolverBase<CEulerVariable, EnumRegime::COMPRESSIBLE>;

  su2double
  prandtlTurb = 0.0;   /*!< \brief Turbulent Prandtl number. */

  su2double allBoundCEquivAreaInv=0.0; /*!< \brief equivalent area coefficient (inviscid contribution) for all the boundaries. */
  vector<su2double> cEquivAreaMnt;      /*!< \brief Equivalent area (inviscid contribution) for each boundary. */
  vector<su2double> cEquivAreaInv;      /*!< \brief Equivalent area (inviscid contribution) for each boundary. */

  vector<su2double> inflowMassFlow;     /*!< \brief Mass flow rate for each boundary. */
  vector<su2double> exhaustMassFlow;    /*!< \brief Mass flow rate for each boundary. */
  vector<su2double> inflowPressure;     /*!< \brief Fan face pressure for each boundary. */
  vector<su2double> inflowMach;         /*!< \brief Fan face mach number for each boundary. */
  vector<su2double> inflowArea;         /*!< \brief Boundary total area. */
  vector<su2double> exhaustArea;        /*!< \brief Boundary total area. */
  vector<su2double> exhaustPressure;    /*!< \brief Fan face pressure for each boundary. */
  vector<su2double> exhaustTemperature; /*!< \brief Fan face mach number for each boundary. */
  su2double
  inflowMassFlowTotal = 0.0,   /*!< \brief Mass flow rate for each boundary. */
  exhaustMassFlowTotal = 0.0,  /*!< \brief Mass flow rate for each boundary. */
  inflowPressureTotal = 0.0,   /*!< \brief Fan face pressure for each boundary. */
  inflowMachTotal = 0.0,       /*!< \brief Fan face mach number for each boundary. */
  inverseDesign = 0.0;           /*!< \brief Inverse design functional for each boundary. */
  vector<vector<unsigned long> > donorGlobalIndex;  /*!< \brief Value of the donor global index. */
  vector<su2activematrix> donorPrimVar;       /*!< \brief Value of the donor variables at each boundary. */
  vector<vector<su2double> > actDiskDeltaP;  /*!< \brief Value of the Delta P. */
  vector<vector<su2double> > actDiskDeltaPR; /*!< \brief Value of the DeltaP_r. */
  vector<vector<su2double> > actDiskThrustR; /*!< \brief Value of the Thrust_r. */
  vector<vector<su2double> > actDiskTorqueR; /*!< \brief Value of the Torque_r. */
  vector<vector<su2double> > actDiskDeltaT;  /*!< \brief Value of the Delta T. */

  su2activevector
  actDiskR;         /*!< \brief Value of the actuator disk Radius. */
  su2activematrix
  actDiskC,         /*!< \brief Value of the actuator disk Center. */
  actDiskAxis;      /*!< \brief Value of the actuator disk Axis. */
  vector<vector<su2double> > actDiskFa; /*!< \brief Value of the actuator disk Axial Force per Unit Area. */
  vector<vector<su2double> > actDiskFx; /*!< \brief Value of the actuator disk X component of the radial and tangential forces per Unit Area resultant. */
  vector<vector<su2double> > actDiskFy; /*!< \brief Value of the actuator disk Y component of the radial and tangential forces per Unit Area resultant. */
  vector<vector<su2double> > actDiskFz; /*!< \brief Value of the actuator disk Z component of the radial and tangential forces per Unit Area resultant. */
  vector<vector<su2double> > actDiskFaBEM; /*!< \brief Value of the actuator disk Axial Force per Unit Area. */
  vector<vector<su2double> > actDiskFxBEM; /*!< \brief Value of the actuator disk X component of the radial and tangential forces per Unit Area resultant. */
  vector<vector<su2double> > actDiskFyBEM; /*!< \brief Value of the actuator disk Y component of the radial and tangential forces per Unit Area resultant. */
  vector<vector<su2double> > actDiskFzBEM; /*!< \brief Value of the actuator disk Z component of the radial and tangential forces per Unit Area resultant. */

  su2double
  totalCLPrev = 0.0,        /*!< \brief Total lift coefficient for all the boundaries (fixed lift mode). */
  totalSolidCD = 0.0,        /*!< \brief Total drag coefficient for all the boundaries. */
  totalCDPrev = 0.0,        /*!< \brief Total drag coefficient for all the boundaries (fixed lift mode). */
  totalNetThrust = 0.0,      /*!< \brief Total drag coefficient for all the boundaries. */
  totalPower = 0.0,          /*!< \brief Total drag coefficient for all the boundaries. */
  totalReverseFlow = 0.0,    /*!< \brief Total drag coefficient for all the boundaries. */
  totalIDC = 0.0,            /*!< \brief Total IDC coefficient for all the boundaries. */
  totalIDCMach = 0.0,       /*!< \brief Total IDC coefficient for all the boundaries. */
  totalIDR = 0.0,            /*!< \brief Total IDC coefficient for all the boundaries. */
  totalDC60 = 0.0,           /*!< \brief Total IDC coefficient for all the boundaries. */
  totalMFR = 0.0,            /*!< \brief Total Mass Flow Ratio for all the boundaries. */
  totalPropEff = 0.0,       /*!< \brief Total Mass Flow Ratio for all the boundaries. */
  totalByPassPropEff = 0.0, /*!< \brief Total Mass Flow Ratio for all the boundaries. */
  totalAdiabEff = 0.0,      /*!< \brief Total Mass Flow Ratio for all the boundaries. */
  totalPolyEff = 0.0,       /*!< \brief Total Mass Flow Ratio for all the boundaries. */
  totalCMxPrev = 0.0,       /*!< \brief Total drag coefficient for all the boundaries (fixed lift mode). */
  totalCMyPrev = 0.0,       /*!< \brief Total drag coefficient for all the boundaries (fixed lift mode). */
  totalCMzPrev = 0.0,       /*!< \brief Total drag coefficient for all the boundaries (fixed lift mode). */
  totalAeroCD = 0.0,         /*!< \brief Total aero drag coefficient for all the boundaries. */
  totalCEquivArea = 0.0;     /*!< \brief Total Equivalent Area coefficient for all the boundaries. */

  su2double aoAPrev,  /*!< \brief Old value of the angle of attack (monitored). */
  aoAInc;
  bool startAoAFD = false,  /*!< \brief Boolean for start of finite differencing for FixedCL mode */
  endAoAFD = false,         /*!< \brief Boolean for end of finite differencing for FixedCL mode */
  updateAoA = false;         /*!< \brief Boolean to signal Angle of Attack Update */
  unsigned long iterUpdateAoA = 0; /*!< \brief Iteration at which AoA was updated last */
  su2double dCLDAlpha;              /*!< \brief Value of dCL_dAlpha used to control CL in fixed CL mode */
  unsigned long bcThrustCounter;

  vector<CFluidModel*> fluidModel;   /*!< \brief fluid model used in the solver. */

  /*!< \brief Variables for outlier detection. */
  su2double meanTemperature, stdDevTemperature;

  /*--- Turbomachinery Solver Variables ---*/

  vector<su2activematrix> averageFlux;
  vector<su2activematrix> spanTotalFlux;
  vector<su2activematrix> averageVelocity;
  vector<su2activematrix> averageTurboVelocity;
  vector<su2activematrix> oldAverageTurboVelocity;
  su2activematrix averagePressure;
  su2activematrix oldAveragePressure;
  su2activematrix radialEquilibriumPressure;
  su2activematrix averageDensity;
  su2activematrix oldAverageDensity;
  su2activematrix averageNu;
  su2activematrix averageKine;
  su2activematrix averageOmega;
  su2activevector averageMassFlowRate;
  su2activematrix averageRelTangVelocity;

  su2activematrix densityIn;
  su2activematrix pressureIn;
  vector<su2activematrix> turboVelocityIn;
  su2activematrix densityOut;
  su2activematrix pressureOut;
  vector<su2activematrix> turboVelocityOut;
  su2activematrix kineIn;
  su2activematrix omegaIn;
  su2activematrix nuIn;
  su2activematrix kineOut;
  su2activematrix omegaOut;
  su2activematrix nuOut;
  su2activematrix relTangVelocityIn;
  su2activematrix relTangVelocityOut;

  su2double extAverageDensity;
  su2double extAveragePressure;
  su2activevector extAverageTurboVelocity;

  vector<su2matrix<complex<su2double> > > ckInflow, ckOutflow1, ckOutflow2;

  static constexpr unsigned short N_MIXING_STATE_VARS = 8; /*!< \brief Number of averaged variables transferred across mixing plane interfaces. */
  vector<su2activematrix> mixingState; /*<! \brief Donor-side averaged state recieved at each mixing plane interface */

  /*--- End of Turbomachinery Solver Variables ---*/

  inline su2double GetTangGridVelIn(unsigned short blade, unsigned long span) {
    return turboVelocityIn[blade][span][1] - relTangVelocityIn[blade][span];
  }

  inline su2double GetTangGridVelOut(unsigned short blade, unsigned long span) {
    return turboVelocityOut[blade][span][1] - relTangVelocityOut[blade][span];
  }

  /*!
  * \brief Get a component of the donor-side averaged state at a mixing plane interface
  * \param[in] marker - marker index
  * \param[in] span - span index
  * \param[in] state  - requested state component
  */
  inline su2double GetMixingState(unsigned short marker,
                                   unsigned long span,
                                   unsigned short state
                                  //  unsigned long donor_index
                                  ) const final {
    return mixingState[marker][span][state];
  }

  /*!
   * \brief Set a component of the donor-side averaged state at a mixing plane interface nodes.
   * \param[in] marker   - marker index
   * \param[in] span   - span index
   * \param[in] state    - state component to set
   * \param[in] component    - value to set
   */
  inline void SetMixingState(unsigned short marker,
                              unsigned long span,
                              unsigned short state,
                              // unsigned long donor_index,
                              su2double component) final {
    mixingState[marker][span][state] = component;
  }

  /*!
   * \brief Preprocessing actions common to the Euler and NS solvers.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] output - boolean to determine whether to print output.
   */
  void CommonPreprocessing(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh,
                           unsigned short iRKStep, unsigned short runTimeEqSystem, bool output);

  /*!
   * \brief Update the AoA and freestream velocity at the farfield.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - current mesh level for the multigrid.
   * \param[in] output - boolean to determine whether to print output.
   */
  void SetFarfieldAoA(CGeometry *geometry, CSolver **solverContainer,
                       CConfig *config, unsigned short iMesh, bool output);

  /*!
   * \brief Compute Ducros Sensor for Roe Dissipation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void SetUpwindDucrosSensor(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Compute the Fan face Mach number.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solution - Container vector with all the solutions.
   */
  void GetPowerProperties(CGeometry *geometry, CConfig *config,
                           unsigned short iMesh, bool output);

  /*!
   * \brief Parallelization of Undivided Laplacian.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetMPIActDisk(CSolver **solverContainer, CGeometry *geometry, CConfig *config);

  /*!
   * \brief Update the AoA and freestream velocity at the farfield.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - current mesh level for the multigrid.
   * \param[in] output - boolean to determine whether to print output.
   */
  void SetActDiskBCThrust(CGeometry *geometry, CSolver **solverContainer,
                           CConfig *config, unsigned short iMesh, bool output);

  /*!
   * \brief Read the actuator disk input file for the VARIABLE_LOAD type.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - current mesh level for the multigrid.
   * \param[in] output - boolean to determine whether to print output.
   */
  void ReadActDiskInputFile(CGeometry *geometry, CSolver **solverContainer,
                           CConfig *config, unsigned short iMesh, bool output);

  /*!
   * \author: Chandukrishna Y., T. N. Venkatesh and Josy P. Pullockara
   * \brief Read and update the variable load actuator disk from input file for the BLADE_ELEMENT type.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - current mesh level for the multigrid.
   * \param[in] output - boolean to determine whether to print output.
   */
  void SetActDiskBEMVLAD(CGeometry *geometry, CSolver **solverContainer,
                           CConfig *config, unsigned short iMesh, bool output);

  /*!
   * \brief Compute the max eigenvalue.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetMaxEigenvalue(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the undivided laplacian for the solution.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetUndivided_Laplacian(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the dissipation sensor for centered schemes.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCenteredDissipationSensor(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetRoeDissipation(CGeometry *geometry, CConfig *config) { }

  /*!
   * \brief Compute the velocity^2, SoundSpeed, Pressure, Enthalpy, Viscosity.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \return - The number of non-physical points.
   */
  virtual unsigned long SetPrimitiveVariables(CSolver **solverContainer,
                                               const CConfig *config);

  /*!
   * \brief Set gradients of coefficients for fixed CL mode
   * \param[in] config - Definition of the particular problem.
   */
  void SetCoefficientGradients(CConfig *config) const;

  /*!
   * \brief Instantiate a SIMD numerics object.
   * \param[in] solvers - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void InstantiateEdgeNumerics(const CSolver* const* solvers, const CConfig* config) final;

  /*!
   * \brief Set the solver nondimensionalization.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SetNondimensionalization(CConfig *config, unsigned short iMesh);

  /*!
   * \brief Set reference values for pressure, forces, etc.
   */
  void SetReferenceValues(const CConfig& config) final;

public:
  CEulerSolver() = delete;

  /*!
   * \brief Main constructor of this class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Grid level.
   * \param[in] navierStokes - True when the constructor is called by the derived class CNSSolver.
   */
  CEulerSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh, const bool navierStokes = false);

  /*!
   * \brief Destructor of the class.
   */
  ~CEulerSolver(void) override;

  /*!
   * \brief Compute the pressure at the infinity.
   * \return Value of the pressure at the infinity.
   */
  inline CFluidModel* GetFluidModel(void) const final { return fluidModel[omp_get_thread_num()]; }

  /*!
   * \brief Compute the time step for solving the Euler equations.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Value of the current iteration.
   */
  void SetTimeStep(CGeometry *geometry,
                    CSolver **solverContainer,
                    CConfig *config,
                    unsigned short iMesh,
                    unsigned long iteration) final;

  /*!
   * \brief Compute the spatial integration using a centered scheme.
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
   * \brief Recompute the extrapolated quantities, after MUSCL reconstruction,
   *        in a more thermodynamically consistent way.
   * \note This method is static to improve the chances of it being used in a
   *       thread-safe manner.
   * \param[in,out] fluidModel - The fluid model.
   * \param[in] nDim - Number of physical dimensions.
   * \param[in,out] primitive - Primitive variables.
   * \param[out] secondary - Secondary variables.
   */
  static void ComputeConsistentExtrapolation(CFluidModel *fluidModel,
                                             unsigned short nDim,
                                             su2double *primitive,
                                             su2double *secondary);

  /*!
   * \brief Apply low Mach number correction to the primitives at two points,
   *        usually connected by an edge.
   * \note This method is static to improve the chances of it being used in a
   *       thread-safe manner.
   * \param[in,out] fluidModel - The fluid model.
   * \param[in] nDim - Number of physical dimensions.
   * \param[in,out] primitiveI - Primitive variables at point i.
   * \param[in,out] primitiveJ - Primitive variables at point j.
   */
  static void LowMachPrimitiveCorrection(CFluidModel *fluidModel,
                                         unsigned short nDim,
                                         su2double *primitiveI,
                                         su2double *primitiveJ);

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
   * \brief Compute primitive variables and their gradients.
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
   * \brief Compute the preconditioner for convergence acceleration by Roe-Turkel method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iPoint - Index of the grid point.
   * \param[in] delta - Volume over delta t.
   * \param[in,out] preconditioner - The preconditioner matrix, must be allocated outside.
   */
  void SetPreconditioner(const CConfig *config, unsigned long iPoint,
                         su2double delta, su2activematrix& preconditioner) const;

  /*!
   * \author H. Kline
   * \brief Compute weighted-sum "combo" objective output
   * \param[in] config - Definition of the particular problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  void EvaluateObjFunc(const CConfig *config, CSolver **solver) override;

  /*!
   * \brief Impose the far-field boundary condition using characteristics.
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
   * \brief Impose the engine inflow boundary condition.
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
   * \brief Impose the engine exhaust boundary condition.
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
   * \brief Impose an actuator disk with variable load boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   * \param[in] inletSurface - Boolean for whether val_marker is an inlet
   */
  void BCActDiskVariableLoad(CGeometry *geometry,
                               CSolver **solverContainer,
                               CNumerics *convNumerics,
                               CNumerics *viscNumerics,
                               CConfig *config,
                               unsigned short marker,
                               bool inletSurface);

  /*!
   * \author: G.Gori, S.Vitale, M.Pini, A.Guardone, P.Colonna
   *
   * \brief Impose the boundary condition using characteristic recostruction.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCRiemann(CGeometry *geometry,
                  CSolver **solverContainer,
                  CNumerics *convNumerics,
                  CNumerics *viscNumerics,
                  CConfig *config,
                  unsigned short marker) final;

  /*!
   * \brief Impose the boundary condition using characteristic recostruction.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCTurboRiemann(CGeometry *geometry,
                       CSolver **solverContainer,
                       CNumerics *convNumerics,
                       CNumerics *viscNumerics,
                       CConfig *config,
                       unsigned short marker) final;

  /*!
   * \brief It computes Fourier transformation for the needed quantities along the pitch for each span in turbomachinery analysis.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] markerFlag - Surface marker flag where the function is applied.
   */
  void PreprocessBCGiles(CGeometry *geometry,
                          CConfig *config,
                          CNumerics *convNumerics,
                          unsigned short markerFlag) final;

  /*!
   * \author: G.Gori, S.Vitale, M.Pini, A.Guardone, P.Colonna
   *
   * \brief Impose the boundary condition using characteristic recostruction.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCGiles(CGeometry *geometry,
                CSolver **solverContainer,
                CNumerics *convNumerics,
                CNumerics *viscNumerics,
                CConfig *config,
                unsigned short marker) final;

  /*!
   * \brief Impose a subsonic inlet boundary condition.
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
   * \brief Impose a supersonic inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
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
   * \brief Impose a supersonic outlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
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
   * \brief Impose the nacelle inflow boundary condition.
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
   * \brief Impose the ancelle exhaust boundary condition.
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
   * \brief Update the solution using a Runge-Kutta scheme.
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
   * \brief Update the solution using the classical fourth-order Runge-Kutta scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void ClassicalRK4Iteration(CGeometry *geometry,
                              CSolver **solverContainer,
                              CConfig *config,
                              unsigned short iRKStep) final;

  /*!
   * \brief Check for convergence of the Fixed CL mode to the target CL
   * \param[in] config - Definition of the particular problem.
   * \param[in] convergence - boolean for whether the solution is converged
   * \return boolean for whether the Fixed CL mode is converged to target CL
   */
  bool FixedCLConvergence(CConfig *config, bool convergence) final;

  /*!
   * \brief Checking whether fixed CL mode in finite-differencing mode
   * \return boolean for whether the Fixed CL mode is currently in finite-differencing mode
   */
  inline bool GetStartAoAFD(void) const final { return startAoAFD; }

  /*!
   * \brief Checking whether fixed CL mode in finite-differencing mode
   * \return boolean for whether the Fixed CL mode is currently in finite-differencing mode
   */
  inline bool GetEndAoAFD(void) const final { return endAoAFD; }

    /*!
   * \brief Get the iteration of the last AoA update (Fixed CL Mode)
   * \return value for the last iteration that the AoA was updated
   */
  inline unsigned long GetIterUpdateAoA(void) const final { return iterUpdateAoA; }

  /*!
   * \brief Get the AoA before the most recent update
   * \return value of the AoA before most recent update
   */
  inline su2double GetPreviousAoA(void) const final { return aoAPrev; }

  /*!
   * \brief Get the CL Driver's control command
   * \return value of CL Driver control command (AoA_inc)
   */
  inline su2double GetAoAInc(void) const final { return aoAInc; }

  /*!
   * \brief Update the solution using the explicit Euler scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ExplicitEulerIteration(CGeometry *geometry,
                               CSolver **solverContainer,
                               CConfig *config) final;

  /*!
   * \brief Prepare an implicit iteration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void PrepareImplicitIteration(CGeometry *geometry, CSolver**, CConfig *config) final;

  /*!
   * \brief Compute a suitable under-relaxation parameter to limit the change in the solution variables over
   * a nonlinear iteration for stability.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeUnderRelaxationFactor(const CConfig *config) final;

  /*!
   * \brief Identify points where the static temperature is an outlier to treat them
   *        as non-physical, e.g. force the reconstruction to be 1st order.
   */
  void IdentifySolutionOutliers(const CConfig *config, unsigned long iter) final;

  /*!
   * \brief Provide the mass flow rate.
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the mass flow rate on the surface <i>val_marker</i>.
   */
  inline su2double GetInflowMassFlow(unsigned short marker) const final { return inflowMassFlow[marker]; }

  /*!
   * \brief Provide the mass flow rate.
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the mass flow rate on the surface <i>val_marker</i>.
   */
  inline su2double GetExhaustMassFlow(unsigned short marker) const final { return exhaustMassFlow[marker]; }

  /*!
   * \brief Provide the mass flow rate.
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the fan face pressure on the surface <i>val_marker</i>.
   */
  inline su2double GetInflowPressure(unsigned short marker) const final { return inflowPressure[marker]; }

  /*!
   * \brief Provide the mass flow rate.
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the fan face mach on the surface <i>val_marker</i>.
   */
  inline su2double GetInflowMach(unsigned short marker) const final { return inflowMach[marker]; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional aero CD.
   * \return Value of the Aero CD coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalAeroCD() const final { return totalAeroCD; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional Near-Field pressure coefficient.
   * \return Value of the NearField pressure coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCNearFieldOF() const final { return totalCNearFieldOF; }

  /*!
   * \brief Set the value of the Aero drag.
   * \param[in] val_cequivarea - Value of the aero drag.
   */
  inline void SetTotalAeroCD(su2double aerocd) final { totalAeroCD = aerocd; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalNetThrust() const final { return totalNetThrust; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalPower() const final { return totalPower; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalSolidCD() const final { return totalSolidCD; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalReverseFlow() const final { return totalReverseFlow; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalMFR() const final { return totalMFR; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalPropEff() const final { return totalPropEff; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalByPassPropEff() const final { return totalByPassPropEff; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalAdiabEff() const final { return totalAdiabEff; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalPolyEff() const final { return totalPolyEff; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalIDC() const final { return totalIDC; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalIDCMach() const final { return totalIDCMach; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalIDR() const final { return totalIDR; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalDC60() const final { return totalDC60; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalNetThrust(su2double valTotalNetThrust) final { totalNetThrust = valTotalNetThrust; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalPower(su2double valTotalPower) final { totalPower = valTotalPower; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalSolidCD(su2double valTotalSolidCD) final { totalSolidCD = valTotalSolidCD; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalReverseFlow(su2double valTotalReverseFlow) final { totalReverseFlow = valTotalReverseFlow; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalMFR(su2double valTotalMFR) final { totalMFR = valTotalMFR; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalPropEff(su2double valTotalPropEff) final { totalPropEff = valTotalPropEff; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalByPassPropEff(su2double valTotalByPassPropEff) final { totalByPassPropEff = valTotalByPassPropEff; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalAdiabEff(su2double valTotalAdiabEff) final { totalAdiabEff = valTotalAdiabEff; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalPolyEff(su2double valTotalPolyEff) final { totalPolyEff = valTotalPolyEff; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalIDC(su2double valTotalIDC) final { totalIDC = valTotalIDC; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalIDCMach(su2double valTotalIDCMach) final { totalIDCMach = valTotalIDCMach; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalIDR(su2double valTotalIDR) final { totalIDR = valTotalIDR; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline void SetTotalDC60(su2double valTotalDC60) final { totalDC60 = valTotalDC60; }

  /*!
   * \brief Value of the characteristic global index at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline unsigned long GetDonorGlobalIndex(unsigned short marker,
                                           unsigned long vertex) const final {
    return donorGlobalIndex[marker][vertex];
  }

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
   * \brief Set the solution using the Freestream values.
   * \param[in] config - Definition of the particular problem.
   */
  void SetFreeStreamSolution(const CConfig *config) final;

  /*!
   * \brief Initilize turbo containers.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void InitTurboContainers(CGeometry *geometry, CConfig **config, unsigned short iZone) final;

  /*!
   * \brief Get Primal variables for turbo performance computation
   *        iteration can be executed by multiple threads.
   * \return returns Density, pressure and TurboVelocity (IN/OUTLET)
   */
  inline vector<su2double> GetTurboPrimitive(unsigned short iBlade, unsigned short iSpan, bool inlet) override {
    vector<su2double> turboPrimitive;
    turboPrimitive.reserve(5);
    if (inlet) {
      turboPrimitive.push_back(densityIn[iBlade][iSpan]);
      turboPrimitive.push_back(pressureIn[iBlade][iSpan]);
      turboPrimitive.push_back(turboVelocityIn[iBlade][iSpan][0]);
      turboPrimitive.push_back(turboVelocityIn[iBlade][iSpan][1]);
      if (nDim==3)
        turboPrimitive.push_back(turboVelocityIn[iBlade][iSpan][2]);
    }
    else {
      turboPrimitive.push_back(densityOut[iBlade][iSpan]);
      turboPrimitive.push_back(pressureOut[iBlade][iSpan]);
      turboPrimitive.push_back(turboVelocityOut[iBlade][iSpan][0]);
      turboPrimitive.push_back(turboVelocityOut[iBlade][iSpan][1]);
      if (nDim==3)
        turboPrimitive.push_back(turboVelocityOut[iBlade][iSpan][2]);
    }
    return turboPrimitive;
  }
  /*!
   * \brief Set the solution using the Freestream values.
   * \param[in] config - Definition of the particular problem.
   */
  void SetFreeStreamTurboSolution(CConfig *config) final;
  /*!
   * \brief It computes average quantities along the span for turbomachinery analysis.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] markerFlag - Surface marker flag where the function is applied.
   */
  void PreprocessAverage(CSolver **solver,
                         CGeometry *geometry,
                         CConfig *config,
                         unsigned short markerFlag) final;

  /*!
   * \brief It computes average quantities along the span for turbomachinery analysis.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] markerFlag - Surface marker flag where the function is applied.
   */
  void TurboAverageProcess(CSolver **solver,
                           CGeometry *geometry,
                           CConfig *config,
                           unsigned short markerFlag) final;

  void ComputeTurboBladePerformance(CGeometry* geometry, CConfig* config, unsigned short iBlade) final;

  /*!
   * \brief it performs a mixed out average of the nodes of a boundary.
   * \param[in] initPressure -  initial pressure value
   * \param[in] averagedFlux - flux averaged values.
   * \param[in] normal - normal vector.
   * \param[in] pressureMix - value of the mixed-out avaraged pressure.
   * \param[in] density_miz - value of the mixed-out avaraged density.
   */
  void MixedOutAverage (CConfig *config,
                         su2double initPressure,
                         const su2double *averagedFlux,
                         const su2double *normal,
                         su2double& pressureMix,
                         su2double& densityMix);

  /*!
   * \brief It gathers into the master node average quantities at inflow and outflow needed for turbomachinery analysis.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void GatherInOutAverageValues(CConfig *config, CGeometry *geometry) final;

  /*!
   * \brief it take a velocity in the cartesian reference of framework and transform into the turbomachinery frame of reference.
   * \param[in] cartesianVelocity - cartesian components of velocity vector.
   * \param[in] turboNormal - normal vector in the turbomachinery frame of reference.
   * \param[in] turboVelocity - velocity vector in the turbomachinery frame of reference.
   */
  inline void ComputeTurboVelocity(const su2double *cartesianVelocity,
                                   const su2double *turboNormal,
                                   su2double *turboVelocity,
                                   unsigned short markerFlag,
                                   TurbomachineryType kindTurb){

    if ((kindTurb == TurbomachineryType::AXIAL && nDim == 3) ||
        (kindTurb == TurbomachineryType::CENTRIPETAL_AXIAL && markerFlag == OUTFLOW) ||
        (kindTurb == TurbomachineryType::AXIAL_CENTRIFUGAL && markerFlag == INFLOW)) {
      turboVelocity[2] = turboNormal[0]*cartesianVelocity[0] + cartesianVelocity[1]*turboNormal[1];
      turboVelocity[1] = turboNormal[0]*cartesianVelocity[1] - turboNormal[1]*cartesianVelocity[0];
      turboVelocity[0] = cartesianVelocity[2];
    } else {
      turboVelocity[0] = turboNormal[0]*cartesianVelocity[0] + cartesianVelocity[1]*turboNormal[1];
      turboVelocity[1] = turboNormal[0]*cartesianVelocity[1] - turboNormal[1]*cartesianVelocity[0];

      if (markerFlag == INFLOW) {
        turboVelocity[0] *= -1.0;
        turboVelocity[1] *= -1.0;
      }
      if (nDim == 3) turboVelocity[2] = cartesianVelocity[2];
    }
  }

  inline std::shared_ptr<CTurboOutput> GetTurboBladePerformance() const final { return turbomachineryPerformance; }

  /*!
   * \brief it take a velocity in the cartesian reference of framework and transform into the turbomachinery frame of reference.
   * \param[in] cartesianVelocity - cartesian components of velocity vector.
   * \param[in] turboNormal - normal vector in the turbomachinery frame of reference.
   * \param[in] turboVelocity - velocity vector in the turbomachinery frame of reference.
   */
  inline void ComputeBackVelocity(const su2double *turboVelocity,
                                  const su2double *turboNormal,
                                  su2double *cartesianVelocity,
                                  unsigned short markerFlag,
                                  TurbomachineryType kindTurb){

    if ((kindTurb == TurbomachineryType::AXIAL && nDim == 3) ||
        (kindTurb == TurbomachineryType::CENTRIPETAL_AXIAL && markerFlag == OUTFLOW) ||
        (kindTurb == TurbomachineryType::AXIAL_CENTRIFUGAL && markerFlag == INFLOW)) {
      cartesianVelocity[0] = turboVelocity[2]*turboNormal[0] - turboVelocity[1]*turboNormal[1];
      cartesianVelocity[1] = turboVelocity[2]*turboNormal[1] + turboVelocity[1]*turboNormal[0];
      cartesianVelocity[2] = turboVelocity[0];
    } else {
      cartesianVelocity[0] = turboVelocity[0]*turboNormal[0] - turboVelocity[1]*turboNormal[1];
      cartesianVelocity[1] = turboVelocity[0]*turboNormal[1] + turboVelocity[1]*turboNormal[0];

      if (markerFlag == INFLOW) {
        cartesianVelocity[0] *= -1.0;
        cartesianVelocity[1] *= -1.0;
      }
      if (nDim == 3) cartesianVelocity[2] = turboVelocity[2];
    }
  }

  /*!
   * \brief Provide the average density at the boundary of interest.
   * \param[in] marker - bound marker.
   * \return Value of the Average Density on the surface <i>val_marker</i>.
   */
  inline su2double GetAverageDensity(unsigned short marker, unsigned short span) const final {
    return averageDensity[marker][span];
  }

  /*!
   * \brief Provide the average pressure at the boundary of interest.
   * \param[in] marker - bound marker.
   * \return Value of the Average Pressure on the surface <i>val_marker</i>.
   */
  inline su2double GetAveragePressure(unsigned short marker, unsigned short span) const final {
    return averagePressure[marker][span];
  }

  /*!
   * \brief Provide the average turbo velocity average at the boundary of interest.
   * \param[in] marker - bound marker.
   * \return Value of the Average Total Pressure on the surface <i>val_marker</i>.
   */
  inline const su2double* GetAverageTurboVelocity(unsigned short marker, unsigned short span) const final {
    return averageTurboVelocity[marker][span];
  }

  /*!
   * \brief Provide the average density at the boundary of interest.
   * \param[in] marker - bound marker.
   * \return Value of the Average turbulent Nu on the surface <i>val_marker</i>.
   */
  inline su2double GetAverageNu(unsigned short marker, unsigned short span) const final {
    return averageNu[marker][span];
  }

  /*!
   * \brief Provide the average density at the boundary of interest.
   * \param[in] marker - bound marker.
   * \return Value of the Average turbulent Kine on the surface <i>val_marker</i>.
   */
  inline su2double GetAverageKine(unsigned short marker, unsigned short span) const final {
    return averageKine[marker][span];
  }

  /*!
   * \brief Provide the average density at the boundary of interest.
   * \param[in] marker - bound marker.
   * \return Value of the Average turbulent Omega on the surface <i>val_marker</i>.
   */
  inline su2double GetAverageOmega(unsigned short marker, unsigned short span) const final {
    return averageOmega[marker][span];
  }

  /*!
   * \brief Provide the inlet density to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetDensityIn(unsigned short inMarkerTP, unsigned short span) const final {
    return densityIn[inMarkerTP][span];
  }

  /*!
   * \brief Provide the inlet pressure to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of inlet pressure.
   */
  inline su2double GetPressureIn(unsigned short inMarkerTP, unsigned short span) const final {
    return pressureIn[inMarkerTP][span];
  }

  /*!
   * \brief Provide the inlet normal velocity to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet normal velocity.
   */
  inline const su2double* GetTurboVelocityIn(unsigned short inMarkerTP, unsigned short span) const final {
    return turboVelocityIn[inMarkerTP][span];
  }

  /*!
   * \brief Provide the outlet density to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the outlet density.
   */
  inline su2double GetDensityOut(unsigned short inMarkerTP, unsigned short span) const final {
    return densityOut[inMarkerTP][span];
  }

  /*!
   * \brief Provide the outlet pressure to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the outlet pressure.
   */
  inline su2double GetPressureOut(unsigned short inMarkerTP, unsigned short span) const final {
    return pressureOut[inMarkerTP][span];
  }

  /*!
   * \brief Provide the outlet normal velocity to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the outlet normal velocity.
   */
  inline const su2double* GetTurboVelocityOut(unsigned short inMarkerTP, unsigned short span) const final {
    return turboVelocityOut[inMarkerTP][span];
  }

  /*!
   * \brief Provide the inlet turbulent kei to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetKineIn(unsigned short inMarkerTP, unsigned short span) const final {
    return kineIn[inMarkerTP][span];
  }

  /*!
   * \brief Provide the inlet turbulent omega to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetOmegaIn(unsigned short inMarkerTP, unsigned short span) const final {
    return omegaIn[inMarkerTP][span];
  }

  /*!
   * \brief Provide the inlet turbulent nu to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetNuIn(unsigned short inMarkerTP, unsigned short span) const final {
    return nuIn[inMarkerTP][span];
  }

  /*!
   * \brief Provide the outlet turbulent kei to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetKineOut(unsigned short inMarkerTP, unsigned short span) const final {
    return kineOut[inMarkerTP][span];
  }

  /*!
   * \brief Provide the outlet turbulent omega to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetOmegaOut(unsigned short inMarkerTP, unsigned short span) const final {
    return omegaOut[inMarkerTP][span];
  }

  /*!
   * \brief Provide the outlet turbulent nu to check convergence of conservative mixing-plane.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline su2double GetNuOut(unsigned short inMarkerTP, unsigned short span) const final {
    return nuOut[inMarkerTP][span];
  }

  /*!
   * \brief Set inlet density.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetDensityIn(su2double value,
                           unsigned short inMarkerTP,
                           unsigned short span) final {
    densityIn[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set inlet pressure.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetPressureIn(su2double value,
                            unsigned short inMarkerTP,
                            unsigned short span) final {
    pressureIn[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set inlet normal velocity.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetTurboVelocityIn(const su2double *value,
                                 unsigned short inMarkerTP,
                                 unsigned short span) final {
    for(unsigned short iDim = 0; iDim < nDim; iDim++)
      turboVelocityIn[inMarkerTP][span][iDim] = value[iDim];
  }

  /*!
   * \brief Set outlet density.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetDensityOut(su2double value,
                            unsigned short inMarkerTP,
                            unsigned short span) final {
    densityOut[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set outlet pressure.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetPressureOut(su2double value,
                             unsigned short inMarkerTP,
                             unsigned short span) final {
    pressureOut[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set outlet normal velocity.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetTurboVelocityOut(const su2double *value,
                                  unsigned short inMarkerTP,
                                  unsigned short span) final {
    for(unsigned short iDim = 0; iDim < nDim; iDim++)
      turboVelocityOut[inMarkerTP][span][iDim] = value[iDim];
  }

  /*!
   * \brief Set inlet turbulent kei.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetKineIn(su2double value,
                        unsigned short inMarkerTP,
                        unsigned short span) final {
    kineIn[inMarkerTP][span] = value;
  }
  /*!
   * \brief Set inlet turbulent omega.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetOmegaIn(su2double value,
                        unsigned short inMarkerTP,
                        unsigned short span) final {
    omegaIn[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set inlet turbulent Nu.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetNuIn(su2double value,
                      unsigned short inMarkerTP,
                      unsigned short span) final {
    nuIn[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set outlet turbulent kei.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetKineOut(su2double value,
                         unsigned short inMarkerTP,
                         unsigned short span) final {
    kineOut[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set Outlet turbulent omega.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetOmegaOut(su2double value,
                          unsigned short inMarkerTP,
                          unsigned short span) final {
    omegaOut[inMarkerTP][span] = value;
  }

  /*!
   * \brief Set outlet turbulent Nu.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline void SetNuOut(su2double value,
                       unsigned short inMarkerTP,
                       unsigned short span) final {
    nuOut[inMarkerTP][span] = value;
  }

  /*!
   * \brief Print verification error to screen.
   * \param[in] config - Definition of the particular problem.
   */
  void PrintVerificationError(const CConfig* config) const final;

  /*!
   * \brief The Euler and NS solvers support MPI+OpenMP.
   */
  inline bool GetHasHybridParallel() const final { return true; }

};
