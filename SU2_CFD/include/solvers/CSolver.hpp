/*!
 * \file CSolver.hpp
 * \brief Headers of the CSolver class which is inherited by all of the other solvers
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

#include "../../../Common/include/parallelization/mpi_structure.hpp"

#include <cmath>
#include <cstddef>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <set>
#include <unordered_map>
#include <stdlib.h>
#include <stdio.h>

#include "../fluid/CFluidModel.hpp"
#include "../task_definition.hpp"
#include "../numerics/CNumerics.hpp"
#include "../sgs_model.hpp"
#include "../../../Common/include/fem/fem_geometry_structure.hpp"
#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/linear_algebra/CSysMatrix.hpp"
#include "../../../Common/include/linear_algebra/CSysVector.hpp"
#include "../../../Common/include/linear_algebra/CSysSolve.hpp"
#include "../../../Common/include/grid_movement/CSurfaceMovement.hpp"
#include "../../../Common/include/grid_movement/CVolumetricMovement.hpp"
#include "../../../Common/include/linear_algebra/blas_structure.hpp"
#include "../../../Common/include/graph_coloring_structure.hpp"
#include "../../../Common/include/toolboxes/MMS/CVerificationSolution.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../limiters/CLimiterDetails.hpp"
#include "../variables/CVariable.hpp"

#include "../output/CTurboOutput.hpp"

#ifdef HAVE_LIBROM
#include "librom.h"
#endif

using namespace std;

class CSolver {
protected:
  enum : size_t {OMP_MIN_SIZE = 32}; /*!< \brief Chunk size for small loops. */

  int rank,       /*!< \brief MPI Rank. */
  size;           /*!< \brief MPI Size. */
  bool adjoint;   /*!< \brief Boolean to determine whether solver is initialized as a direct or an adjoint solver. */
  unsigned short mgLevel;        /*!< \brief Multigrid level of this solver object. */
  unsigned short iterLinSolver;  /*!< \brief Linear solver iterations. */
  su2double resLinSolver;        /*!< \brief Final linear solver residual. */
  unsigned short nonLinResCounter;   /*!< \brief Number of elements of the nonlinear residual indicator series. */
  vector<su2double> nonLinResSeries; /*!< \brief Vector holding the nonlinear residual indicator series. */
  su2double oldFunc,  /*!< \brief Old value of the nonlinear residual indicator. */
  newFunc;            /*!< \brief Current value of the nonlinear residual indicator. */
  unsigned short nVar,           /*!< \brief Number of variables of the problem. */
  nPrimVar,                      /*!< \brief Number of primitive variables of the problem. */
  nPrimVarGrad,                  /*!< \brief Number of primitive variables of the problem in the gradient computation. */
  nSecondaryVar,                 /*!< \brief Number of primitive variables of the problem. */
  nVarGrad,                      /*!< \brief Number of variables for deallocating the LS Cvector. */
  nDim;                          /*!< \brief Number of dimensions of the problem. */
  unsigned long nPoint;          /*!< \brief Number of points of the computational grid. */
  unsigned long nPointDomain;    /*!< \brief Number of points of the computational grid. */
  su2double maxDeltaTime, /*!< \brief Maximum value of the delta time for all the control volumes. */
  minDeltaTime;           /*!< \brief Minimum value of the delta time for all the control volumes. */
  su2double maxCFLLocal;  /*!< \brief Maximum value of the CFL across all the control volumes. */
  su2double minCFLLocal;  /*!< \brief Minimum value of the CFL across all the control volumes. */
  su2double avgCFLLocal;  /*!< \brief Average value of the CFL across all the control volumes. */
  vector<su2double> residualRMS;      /*!< \brief Vector with the mean residual for each variable. */
  vector<su2double> residualMax;      /*!< \brief Vector with the maximal residual for each variable. */
  vector<su2double> residualBGS;      /*!< \brief Vector with the mean residual for each variable for BGS subiterations. */
  vector<su2double> residualMaxBGS;  /*!< \brief Vector with the maximal residual for each variable for BGS subiterations. */
  vector<unsigned long> pointMax;     /*!< \brief Vector with the maximal residual for each variable. */
  vector<unsigned long> pointMaxBGS; /*!< \brief Vector with the maximal residual for each variable. */
  su2activematrix pointMaxCoord;     /*!< \brief Vector with pointers to the coords of the maximal residual for each variable. */
  su2activematrix pointMaxCoordBGS; /*!< \brief Vector with pointers to the coords of the maximal residual for each variable. */

  su2double totalCustomObjFunc = 0.0; /*!< \brief Total custom objective function. */
  su2double totalComboObj = 0.0;       /*!< \brief Total 'combo' objective for all monitored boundaries */

  /*--- Variables that need to go. ---*/

  su2double *residual,      /*!< \brief Auxiliary nVar vector. */
  *residualI,              /*!< \brief Auxiliary nVar vector for storing the residual at point i. */
  *residualJ;              /*!< \brief Auxiliary nVar vector for storing the residual at point j. */
  su2double *solution,    /*!< \brief Auxiliary nVar vector. */
  *solutionI,            /*!< \brief Auxiliary nVar vector for storing the solution at point i. */
  *solutionJ;            /*!< \brief Auxiliary nVar vector for storing the solution at point j. */
  su2double *auxVector,  /*!< \brief Auxiliary nDim vector. */
  *vectorI,          /*!< \brief Auxiliary nDim vector to do the reconstruction of the variables at point i. */
  *vectorJ;          /*!< \brief Auxiliary nDim vector to do the reconstruction of the variables at point j. */
  su2double *resConv,  /*!< \brief Auxiliary nVar vector for storing the convective residual. */
  *resVisc,            /*!< \brief Auxiliary nVar vector for storing the viscous residual. */
  *resSour,            /*!< \brief Auxiliary nVar vector for storing the viscous residual. */
  *resConvI,          /*!< \brief Auxiliary vector for storing the convective residual at point i. */
  *resViscI,          /*!< \brief Auxiliary vector for storing the viscous residual at point i. */
  *resConvJ,          /*!< \brief Auxiliary vector for storing the convective residual at point j. */
  *resViscJ;          /*!< \brief Auxiliary vector for storing the viscous residual at point j. */
  su2double **jacobianI,   /*!< \brief Auxiliary matrices for storing point to point Jacobians at point i. */
  **jacobianJ;             /*!< \brief Auxiliary matrices for storing point to point Jacobians at point j. */
  su2double **jacobianIi,  /*!< \brief Auxiliary matrices for storing point to point Jacobians. */
  **jacobianIj,            /*!< \brief Auxiliary matrices for storing point to point Jacobians. */
  **jacobianJi,            /*!< \brief Auxiliary matrices for storing point to point Jacobians. */
  **jacobianJj;            /*!< \brief Auxiliary matrices for storing point to point Jacobians. */

  /*--- End variables that need to go. ---*/

  su2activevector iPointUndLapl;  /*!< \brief Auxiliary variable for the undivided Laplacians. */
  su2activevector jPointUndLapl;  /*!< \brief Auxiliary variable for the undivided Laplacians. */

  vector<int> restartVars;            /*!< \brief Auxiliary structure for holding the number of variables and points in a restart. */
  int restartExtIter;                 /*!< \brief Auxiliary structure for holding the external iteration offset from a restart. */
  vector<passivedouble> restartData;  /*!< \brief Auxiliary structure for holding the data values from a restart. */
  unsigned short nOutputVariables;     /*!< \brief Number of variables to write. */

  unsigned long nMarker;            /*!< \brief Total number of markers using the grid information. */
  vector<unsigned long> nVertex;    /*!< \brief Store nVertex at each marker for deallocation */

  bool rotatePeriodic;    /*!< \brief Flag that controls whether the periodic solution needs to be rotated for the solver. */
  bool implicitPeriodic;  /*!< \brief Flag that controls whether the implicit system should be treated by the periodic BC comms. */
  su2activematrix periodicProj;  /*!< \brief Min/max reconstruction increments at periodic receive points (for limiters). */
  std::unordered_map<unsigned long, size_t> periodicProjIndex;  /*!< \brief Local point to compact projection row. */

  bool dynamicGrid;       /*!< \brief Flag that determines whether the grid is dynamic (moving or deforming + grid velocities). */

  vector<su2activematrix> vertexTraction;          /*- Temporary, this will be moved to a new postprocessing structure once in place -*/
  vector<su2activematrix> vertexTractionAdjoint;   /*- Also temporary -*/

  std::shared_ptr<CTurboOutput> turbomachineryPerformance;  /*!< \brief turbo performance calculator. */

  string solverName;      /*!< \brief Store the name of the solver for output purposes. */

  /*!
   * \brief Pure virtual function, all derived solvers MUST implement a method returning their "nodes".
   * \note Don't forget to call SetBaseClassPointerToNodes() in the constructor of the derived CSolver.
   * \return Nodes of the solver, upcast to their base class (CVariable).
   */
  virtual CVariable* GetBaseClassPointerToNodes() = 0;

  /*!
   * \brief Call this method to set "base_nodes" after the "nodes" variable of the derived solver is instantiated.
   * \note One could set base_nodes directly if it were not private but that could lead to confusion
   */
  inline void SetBaseClassPointerToNodes() { baseNodes = GetBaseClassPointerToNodes(); }

  /*!
   * \brief Compute the undivided laplacian for the solution variables.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetUndividedLaplacian(CGeometry *geometry, const CConfig *config);

private:

  /*!
   * \brief Interpolate Restart_Data after reading it.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void InterpolateRestartData(const CGeometry *geometry, const CConfig *config);

  /*--- Private to prevent use by derived solvers, each solver MUST have its own "nodes" member of the
   most derived type possible, e.g. CEulerSolver has nodes of CEulerVariable* and not CVariable*.
   This variable is to avoid two virtual functions calls per call i.e. CSolver::GetNodes() returns
   directly instead of calling GetBaseClassPointerToNodes() or doing something equivalent. ---*/
  CVariable* baseNodes;  /*!< \brief Pointer to CVariable to allow polymorphic access to solver nodes. */

public:

  CSysVector<su2double> linSysSol;    /*!< \brief vector to store iterative solution of implicit linear system. */
  CSysVector<su2double> linSysRes;    /*!< \brief vector to store iterative residual of implicit linear system. */
  CSysMatrix<su2mixedfloat> jacobian; /*!< \brief Complete sparse Jacobian structure for implicit computations. */
  CSysSolve<su2mixedfloat> system;    /*!< \brief Linear solver/smoother. */

  CSysVector<su2double> outputVariables;    /*!< \brief vector to store the extra variables to be written. */
  string* outputHeadingNames;               /*!< \brief vector of strings to store the headings for the exra variables */

  CVerificationSolution *verificationSolution; /*!< \brief Verification solution class used within the solver. */

  vector<string> fields;

#ifdef HAVE_LIBROM
  std::unique_ptr<CAROM::BasisGenerator> u_basis_generator;
#endif

  /*!
   * \brief Constructor of the class.
   */
  CSolver(LinearSolverMode linearSolverMode = LinearSolverMode::STANDARD);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CSolver(void);

  /*!
   * \brief Whether the artificial ignition spark is active at the current iteration.
   * \param[in] config - Definition of the particular problem.
   */
  static bool SparkActive(const CConfig* config) {
    return config->GetFlameletParsedOptions().SparkActive(config->GetIgnitionIter());
  }

  /*!
   * \brief Whether a point lies inside the artificial ignition spark region.
   * \param[in] config - Definition of the particular problem.
   * \param[in] coord - Coordinates of the point.
   */
  bool InSpark(const CConfig* config, const su2double* coord) const {
    return config->GetFlameletParsedOptions().InSpark(nDim, coord);
  }

  /*!
   * \brief Allow outside access to the nodes of the solver, containing conservatives, primitives, etc.
   * \return Nodes of the solver.
   */
  inline CVariable* GetNodes() {
    assert(base_nodes!=nullptr && "CSolver::base_nodes was not set properly, see brief for CSolver::SetBaseClassPointerToNodes()");
    return baseNodes;
  }
  inline const CVariable* GetNodes() const {
    assert(base_nodes!=nullptr && "CSolver::base_nodes was not set properly, see brief for CSolver::SetBaseClassPointerToNodes()");
    return baseNodes;
  }

  bool HasPeriodicRotation(const CConfig& config) const;

  /*!
   * \brief Helper function to define the type and number of variables per point for each communication type.
   * \param[in] config - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   * \param[out] countPerPoint - Number of communicated variables per point.
   * \param[out] mpiType - Enumerated type for the datatype of the quantity to be communicated.
   */
  void GetCommCountAndType(const CConfig* config,
                           MpiQuantities commType,
                           unsigned short &countPerPoint,
                           CommType &mpiType) const;

  /*!
   * \brief Routine to load a solver quantity into the data structures for MPI point-to-point communication and to launch non-blocking sends and recvs.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   */
  void InitiateComms(CGeometry *geometry,
                     const CConfig *config,
                     MpiQuantities commType);

  /*!
   * \brief Routine to complete the set of non-blocking communications launched by InitiateComms() and unpacking of the data in the solver class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be unpacked.
   */
  void CompleteComms(CGeometry *geometry,
                     const CConfig *config,
                     MpiQuantities commType);

  /*!
   * \brief Helper function to define the type and number of variables per point for each communication type.
   * \param[in] config - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   * \param[out] countPerPoint - Number of communicated variables per point.
   * \param[out] mpiType - Enumerated type for the datatype of the quantity to be communicated.
   * \param[out] icount - Number of rows of matrices associated with the communication.
   * \param[out] jcount - Number of columns of the same matrices.
   */
  void GetPeriodicCommCountAndType(const CConfig* config,
                                   unsigned short commType,
                                   unsigned short &countPerPoint,
                                   CommType &mpiType,
                                   unsigned short &icount,
                                   unsigned short &jcount) const;

  /*!
   * \brief Routine to load a solver quantity into the data structures for MPI periodic communication and to launch non-blocking sends and recvs.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] periodicIndex - Index for the periodic marker to be treated (first in a pair).
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   */
  void InitiatePeriodicComms(CGeometry *geometry,
                             const CConfig *config,
                             unsigned short periodicIndex,
                             unsigned short commType);

  /*!
   * \brief Routine to complete the set of non-blocking periodic communications launched by InitiatePeriodicComms() and unpacking of the data in the solver class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] periodicIndex - Index for the periodic marker to be treated (first in a pair).
   * \param[in] commType - Enumerated type for the quantity to be unpacked.
   */
  void CompletePeriodicComms(CGeometry *geometry,
                             const CConfig *config,
                             unsigned short periodicIndex,
                             unsigned short commType);

  /*!
   * \brief Set number of linear solver iterations.
   * \param[in] iterlinsolver - Number of linear iterations.
   */
  inline void SetIterLinSolver(unsigned short iterlinsolver) { iterLinSolver = iterlinsolver; }

  /*!
   * \brief Set the final linear solver residual.
   * \param[in] reslinsolver - Value of final linear solver residual.
   */
  inline void SetResLinSolver(su2double reslinsolver) { resLinSolver = reslinsolver; }

  /*!
   * \brief Set the value of the max residual and RMS residual.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] force - Reduce on a coarse level too, where it is skipped by default.
   */
  void SetResidualRMS(const CGeometry *geometry, const CConfig *config, bool force = false);

  /*!
   * \brief Communicate the value of the max residual and RMS residual.
   * \param[in] val_iterlinsolver - Number of linear iterations.
   */
  void SetResidualBGS(const CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Set the value of the max residual and RMS residual.
   * \param[in] val_iterlinsolver - Number of linear iterations.
   */
  void ComputeResidualMultizone(const CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Move the mesh in time
   */
  inline virtual void SetDualTimeMesh(void){ }

  /*!
   * \brief Get information whether the initialization is an adjoint solver or not.
   * \return <code>TRUE</code> means that it is an adjoint solver.
   */
  inline bool GetAdjoint(void) const { return adjoint; }

  /*!
   * \brief Compute the pressure at the infinity.
   * \return Value of the pressure at the infinity.
   */
  inline virtual CFluidModel* GetFluidModel(void) const { return nullptr;}

  /*!
   * \brief Get number of linear solver iterations.
   * \return Number of linear solver iterations.
   */
  inline unsigned short GetIterLinSolver(void) const { return iterLinSolver; }

  /*!
   * \brief Get the final linear solver residual.
   * \return Value of final linear solver residual.
   */
  inline su2double GetResLinSolver(void) const { return resLinSolver; }

  /*!
   * \brief Get the value of the maximum delta time.
   * \return Value of the maximum delta time.
   */
  inline su2double GetMaxDeltaTime(void) const { return maxDeltaTime; }

  /*!
   * \brief Get the value of the minimum delta time.
   * \return Value of the minimum delta time.
   */
  inline su2double GetMinDeltaTime(void) const { return minDeltaTime; }

  /*!
   * \brief Get the value of the maximum local CFL number.
   * \return Value of the maximum local CFL number.
   */
  inline su2double GetMaxCFLLocal(void) const { return maxCFLLocal; }

  /*!
   * \brief Get the value of the minimum local CFL number.
   * \return Value of the minimum local CFL number.
   */
  inline su2double GetMinCFLLocal(void) const { return minCFLLocal; }

  /*!
   * \brief Get the value of the average local CFL number.
   * \return Value of the average local CFL number.
   */
  inline su2double GetAvgCFLLocal(void) const { return avgCFLLocal; }

  /*!
   * \brief Set min/max/avg local CFL summary statistics.
   * \param[in] cfl - Uniform CFL value to report.
   */
  inline void SetCFLLocalStats(su2double cfl) {
    minCFLLocal = cfl;
    maxCFLLocal = cfl;
    avgCFLLocal = cfl;
  }

  /*!
   * \brief Get the number of variables of the problem.
   */
  inline unsigned short GetnVar(void) const { return nVar; }

  /*!
   * \brief Get the number of variables of the problem.
   */
  inline unsigned short GetnPrimVar(void) const { return nPrimVar; }

  /*!
   * \brief Get the number of variables of the problem.
   */
  inline unsigned short GetnPrimVarGrad(void) const { return nPrimVarGrad; }

  /*!
   * \brief Get the number of variables of the problem.
   */
  inline unsigned short GetnSecondaryVar(void) const { return nSecondaryVar; }

  /*!
   * \brief Get the number of variables of the problem.
   */
  inline unsigned short GetnOutputVariables(void) const { return nOutputVariables; }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  inline virtual void SetResidualDualTime(CGeometry *geometry,
                                           CSolver **solverContainer,
                                           CConfig *config,
                                           unsigned short iRKStep,
                                           unsigned short iMesh,
                                           unsigned short runTimeEqSystem) { }

  /*!
   * \brief Get the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \return Value of the biggest residual for the variable in the position <i>val_var</i>.
   */
  inline su2double GetResRMS(unsigned short var) const { return residualRMS[var]; }

  /*!
   * \brief Get the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \return Value of the biggest residual for the variable in the position <i>val_var</i>.
   */
  inline su2double GetResMax(unsigned short var) const { return residualMax[var]; }

  /*!
   * \brief Get the residual for BGS subiterations.
   * \param[in] var - Index of the variable.
   * \return Value of the biggest residual for the variable in the position <i>val_var</i>.
   */
  inline su2double GetResBGS(unsigned short var) const { return residualBGS[var]; }

  /*!
   * \brief Get the maximal residual for BGS subiterations.
   * \param[in] var - Index of the variable.
   * \return Value of the biggest residual for the variable in the position <i>val_var</i>.
   */
  inline su2double GetResMaxBGS(unsigned short var) const { return residualMaxBGS[var]; }

  /*!
   * \brief Get the residual for FEM structural analysis.
   * \param[in] var - Index of the variable.
   * \return Value of the residual for the variable in the position <i>val_var</i>.
   */
  inline virtual su2double GetResFEM(unsigned short var) const { return 0.0; }

  /*!
   * \brief Get the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \return Value of the biggest residual for the variable in the position <i>val_var</i>.
   */
  inline unsigned long GetPointMax(unsigned short var) const { return pointMax[var]; }

  /*!
   * \brief Get the location of the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \return Pointer to the location (x, y, z) of the biggest residual for the variable <i>val_var</i>.
   */
  inline const su2double* GetPointMaxCoord(unsigned short var) const { return pointMaxCoord[var]; }

  /*!
   * \brief Get the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \return Value of the biggest residual for the variable in the position <i>val_var</i>.
   */
  inline unsigned long GetPointMaxBGS(unsigned short var) const { return pointMaxBGS[var]; }

  /*!
   * \brief Get the location of the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \return Pointer to the location (x, y, z) of the biggest residual for the variable <i>val_var</i>.
   */
  inline const su2double* GetPointMaxCoordBGS(unsigned short var) const { return pointMaxCoordBGS[var]; }

  /*!
   * \brief Set Value of the residual due to the Geometric Conservation Law (GCL) for steady rotating frame problems.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetRotatingFrameGCL(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the Green-Gauss gradient of the auxiliary variable.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void SetAuxVarGradientGG(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the Least Squares gradient of the auxiliary variable.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetAuxVarGradientLS(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Add External to Solution vector.
   */
  void AddExternalToSolution();

  /*!
   * \brief Add the current Solution vector to External.
   */
  void AddSolutionToExternal();

  /*!
   * \brief Update a given cross-term with relaxation and the running total (External).
   * \param[in] config - Definition of the particular problem.
   * \param[in,out] crossTerm - The cross-term being updated.
   */
  void UpdateCrossTerm(CConfig *config, su2passivematrix &crossTerm);

  /*!
   * \brief Compute the Green-Gauss gradient of the solution.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] idxVel - Index to velocity, -1 if no velocity is present in the solver.
   * \param[in] reconstruction - indicator that the gradient being computed is for upwind reconstruction.
   */
  void SetSolutionGradientGG(CGeometry *geometry, const CConfig *config, short idxVel, bool reconstruction = false);

  /*!
   * \brief Compute the Least Squares gradient of the solution.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] idxVel - Index to velocity, -1 if no velocity is present in the solver.
   * \param[in] reconstruction - indicator that the gradient being computed is for upwind reconstruction.
   */
  void SetSolutionGradientLS(CGeometry *geometry, const CConfig *config, short idxVel, bool reconstruction = false);

  /*!
   * \brief Compute the Least Squares gradient of the grid velocity.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetGridVelGradient(CGeometry *geometry, const CConfig *config) const;

  /*!
   * \brief Compute slope limiter.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetSolutionLimiter(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetPrimitiveLimiter(CGeometry *geometry, const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \return flame thickness value.
   */
  virtual su2double GetFlameThickness() const {return 1.0;}

  /*!
   * \brief Compute the projection of a variable for MUSCL reconstruction.
   * \note The result should be halved when added to i (or subtracted from j).
   * \param[in] grad - Gradient vector.
   * \param[in] vectorIj - Distance vector.
   * \param[in] deltaIj - Centered difference.
   * \param[in] kappa - Blending coefficient for U-MUSCL reconstruction.
   * \param[in] rampVal - Value of the 1st-2nd order MUSCL ramp.
   * \return - Projected variable.
   */
  FORCEINLINE su2double MUSCLReconstruction(const su2double* grad, const su2double* vectorIj, su2double deltaIj,
                                             su2double kappa, su2double rampVal) const {
    su2double projectGrad = GeometryToolbox::DotProduct(nDim, grad, vectorIj);
    return rampVal * LimiterHelpers<>::UmusclProjection(projectGrad, deltaIj, kappa);
  }

  /*!
   * \brief Set the old solution variables to the current solution value for Runge-Kutta iteration.
   *        It is a virtual function, because for the DG-FEM solver a different version is needed.
   */
  inline virtual void SetOldSolution() { baseNodes->SetOldSolution(); }

  /*!
   * \brief Set the new solution variables to the current solution value for classical RK.
   */
  inline virtual void SetNewSolution() { }

  /*!
   * \brief Load the geometries at the previous time states n and nM1.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void RestartOldGeometry(CGeometry *geometry, CConfig *config) const;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Index of the current iteration.
   */
  inline virtual void SetTimeStep(CGeometry *geometry,
                                   CSolver **solverContainer,
                                   CConfig *config,
                                   unsigned short iMesh,
                                   unsigned long iteration) { }

  /*!
   * \brief A virtual member.
   * \param[in]     config          - Definition of the particular problem.
   * \param[in]     timeSync        - The synchronization time.
   * \param[in,out] timeEvolved     - On input the time evolved before the time step,
                                      on output the time evolved after the time step.
   * \param[out]    syncTimeReached - Whether or not the synchronization time is reached.
   */
  inline virtual void CheckTimeSynchronization(CConfig         *config,
                                               const su2double timeSync,
                                               su2double       &timeEvolved,
                                               bool            &syncTimeReached) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void ProcessTaskListDG(CGeometry *geometry,
                                         CSolver **solverContainer,
                                         CNumerics **numerics,
                                         CConfig *config,
                                         unsigned short iMesh) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void ADERSpaceTimeIntegration(CGeometry *geometry,
                                                CSolver **solverContainer,
                                                CNumerics **numerics,
                                                CConfig *config,
                                                unsigned short iMesh,
                                                unsigned short runTimeEqSystem) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void ComputeSpatialJacobian(CGeometry *geometry,  CSolver **solverContainer,
                                             CNumerics **numerics, CConfig *config,
                                             unsigned short iMesh, unsigned short runTimeEqSystem) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void Postprocessing(CGeometry *geometry,
                                     CSolver **solverContainer,
                                     CConfig *config,
                                     unsigned short iMesh) { }

  /*!
   * \brief A virtual member, overloaded.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] numerics - Implementation of numerical method.
   * \param[in] ofCompMode - Mode to compute just the objective function.
   */
  inline virtual void Postprocessing(CGeometry *geometry,
                                     CConfig *config,
                                     CNumerics **numerics,
                                     bool ofCompMode = false) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  inline virtual void CenteredResidual(CGeometry *geometry,
                                        CSolver **solverContainer,
                                        CNumerics **numericsContainer,
                                        CConfig *config,
                                        unsigned short iMesh,
                                        unsigned short iRKStep) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void UpwindResidual(CGeometry *geometry,
                                      CSolver **solverContainer,
                                      CNumerics **numericsContainer,
                                      CConfig *config,
                                      unsigned short iMesh) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] output - boolean to determine whether to print output.
   */
  inline virtual void Preprocessing(CGeometry *geometry,
                                    CSolver **solverContainer,
                                    CConfig *config,
                                    unsigned short iMesh,
                                    unsigned short iRKStep,
                                    unsigned short runTimeEqSystem,
                                    bool output) { }

  /*!
   * \brief A virtual member overloaded.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Container vector of the numerics of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] output - boolean to determine whether to print output.
   */
  inline virtual void Preprocessing(CGeometry *geometry,
                                    CSolver **solverContainer,
                                    CConfig *config,
                                    CNumerics **numerics,
                                    unsigned short iMesh,
                                    unsigned long iteration,
                                    unsigned short runTimeEqSystem,
                                    bool output) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeEdgeMassFluxesRhieChow(CGeometry *geometry, CSolver **solverContainer, CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ApplyPressureVelocityCorrection(CGeometry *geometry, CSolver **solverContainer, CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetHeatfluxAreas(CGeometry *geometry, CConfig *config) { }

  /*!
   * \author H. Kline
   * \brief Compute weighted-sum "combo" objective output
   * \param[in] config - Definition of the particular problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  inline virtual void EvaluateObjFunc(const CConfig *config, CSolver **solver) {};

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCEulerWall(CGeometry      *geometry,
                                    CSolver        **solverContainer,
                                    CNumerics      *convNumerics,
                                    CNumerics      *viscNumerics,
                                    CConfig        *config,
                                    unsigned short marker) { }

  /*!
   * \brief Enforce Euler wall BC on a restricted or prolongated multigrid solution by
   *        projecting the momentum to the tangent plane of the wall.
   * \param[in] geometry - Coarse grid geometry.
   * \param[in] config - Definition of the particular problem.
   * \param[in] use_solution_old - If true, project Solution_Old (corrections); if false, project Solution.
   */
  inline virtual void MultigridProjectEulerWall(CGeometry* /*geometry*/, const CConfig* /*config*/,
                                                bool /*use_solution_old*/) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCClamped(CGeometry *geometry,
                                 const CConfig *config,
                                 unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCClampedPost(CGeometry *geometry,
                                      const CConfig *config,
                                      unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCSymPlane(CGeometry *geometry,
                                   const CConfig *config,
                                   unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCDispDir(CGeometry *geometry,
                                 const CConfig *config,
                                 unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCNormalDisplacement(CGeometry *geometry,
                                             CNumerics *numerics,
                                             const CConfig *config,
                                             unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCNormalLoad(CGeometry *geometry,
                                     const CConfig *config,
                                     unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCDirLoad(CGeometry *geometry,
                                  const CConfig *config,
                                  unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */

  inline virtual void BCSineLoad(CGeometry *geometry,
                                   const CConfig *config,
                                   unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCDamper(CGeometry *geometry,
                                const CConfig *config,
                                unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void BCPeriodic(CGeometry *geometry,
                                  CSolver **solverContainer,
                                  CNumerics *numerics,
                                  CConfig *config) { }

  /*!
   * \brief Impose the interface state across sliding meshes.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void BCFluidInterface(CGeometry *geometry,
                                         CSolver **solverContainer,
                                         CNumerics *convNumerics,
                                         CNumerics *viscNumerics,
                                         CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCActDiskInlet(CGeometry *geometry,
                                       CSolver **solverContainer,
                                       CNumerics *convNumerics,
                                       CNumerics *viscNumerics,
                                       CConfig *config,
                                       unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCActDiskOutlet(CGeometry *geometry,
                                        CSolver **solverContainer,
                                        CNumerics *convNumerics,
                                        CNumerics *viscNumerics,
                                        CConfig *config,
                                        unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   * \param[in] inletSurface - Boolean for whether val_marker is an inlet
   */
  inline virtual void BCActDisk(CGeometry *geometry,
                                 CSolver **solverContainer,
                                 CNumerics *convNumerics,
                                 CNumerics *viscNumerics,
                                 CConfig *config,
                                 unsigned short marker,
                                 bool inletSurface) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCIsothermalWall(CGeometry *geometry,
                                         CSolver **solverContainer,
                                         CNumerics *convNumerics,
                                         CNumerics *viscNumerics,
                                         CConfig *config,
                                         unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCHeatFluxWall(CGeometry *geometry,
                                       CSolver **solverContainer,
                                       CNumerics *convNumerics,
                                       CNumerics *viscNumerics,
                                       CConfig *config,
                                       unsigned short marker) { }

  /*!
   * \brief Impose a heat flux by prescribing a heat transfer coefficient and a temperature at infinity.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCHeatTransferWall(const CGeometry *geometry,
                                           const CConfig *config,
                                           const unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCFarField(CGeometry *geometry,
                                   CSolver **solverContainer,
                                   CNumerics *convNumerics,
                                   CNumerics *viscNumerics,
                                   CConfig *config,
                                   unsigned short marker) { }

  /*!
   * \brief Impose via the residual the Euler boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCSymPlane(CGeometry      *geometry,
                                   CSolver        **solverContainer,
                                   CNumerics      *convNumerics,
                                   CNumerics      *viscNumerics,
                                   CConfig        *config,
                                   unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCRiemann(CGeometry *geometry,
                                 CSolver **solverContainer,
                                 CNumerics *convNumerics,
                                 CNumerics *viscNumerics,
                                 CConfig *config,
                                 unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCTurboRiemann(CGeometry *geometry,
                                      CSolver **solverContainer,
                                      CNumerics *convNumerics,
                                      CNumerics *viscNumerics,
                                      CConfig *config,
                                      unsigned short marker) { }

  /*!
   * \brief It computes Fourier transformation for the needed quantities along the pitch for each span in turbomachinery analysis.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] markerFlag - Surface marker flag where the function is applied.
   */
  inline virtual void PreprocessBCGiles(CGeometry *geometry,
                                         CConfig *config,
                                         CNumerics *convNumerics,
                                         unsigned short markerFlag) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCGiles(CGeometry *geometry,
                               CSolver **solverContainer,
                               CNumerics *convNumerics,
                               CNumerics *viscNumerics,
                               CConfig *config,
                               unsigned short marker) { }

  inline virtual std::shared_ptr<CTurboOutput> GetTurboBladePerformance() const { return std::shared_ptr<CTurboOutput>(nullptr); }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCInlet(CGeometry *geometry,
                               CSolver **solverContainer,
                               CNumerics *convNumerics,
                               CNumerics *viscNumerics,
                               CConfig *config,
                               unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCInletTurbo(CGeometry *geometry,
                                     CSolver **solverContainer,
                                     CNumerics *convNumerics,
                                     CNumerics *viscNumerics,
                                     CConfig *config,
                                     unsigned short marker) { }
  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCInletMixingPlane(CGeometry *geometry,
                                           CSolver **solverContainer,
                                           CNumerics *convNumerics,
                                           CNumerics *viscNumerics,
                                           CConfig *config,
                                           unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCSupersonicInlet(CGeometry *geometry,
                                          CSolver **solverContainer,
                                          CNumerics *convNumerics,
                                          CNumerics *viscNumerics,
                                          CConfig *config,
                                          unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCSupersonicOutlet(CGeometry *geometry,
                                           CSolver **solverContainer,
                                           CNumerics *convNumerics,
                                           CNumerics *viscNumerics,
                                           CConfig *config,
                                           unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry         - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics    - Description of the convective numerical method.
   * \param[in] viscNumerics    - Description of the viscous numerical method.
   * \param[in] config           - Definition of the particular problem.
   * \param[in] marker       - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCCustom(CGeometry *geometry,
                                CSolver **solverContainer,
                                CNumerics *convNumerics,
                                CNumerics *viscNumerics,
                                CConfig *config,
                                unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCOutlet(CGeometry *geometry,
                                CSolver **solverContainer,
                                CNumerics *convNumerics,
                                CNumerics *viscNumerics,
                                CConfig *config,
                                unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCEngineInflow(CGeometry *geometry,
                                       CSolver **solverContainer,
                                       CNumerics *convNumerics,
                                       CNumerics *viscNumerics,
                                       CConfig *config,
                                       unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCEngineExhaust(CGeometry *geometry,
                                        CSolver **solverContainer,
                                        CNumerics *convNumerics,
                                        CNumerics *viscNumerics,
                                        CConfig *config,
                                        unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCConjugateHeatInterface(CGeometry *geometry,
                                                 CSolver **solverContainer,
                                                 CNumerics *numerics,
                                                 CConfig *config,
                                                 unsigned short marker) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline virtual void BCSmoluchowskiMaxwell(CGeometry *geometry,
                                              CSolver **solverContainer,
                                              CNumerics *convNumerics,
                                              CNumerics *viscNumerics,
                                              CConfig *config,
                                              unsigned short marker) { }
  /*!
   * \brief Virtual function to apply something like a strong BC to the whole domain.
   * \details Overridden in CTurbSolver to impose fixed values to turbulence quantities
   * in a specified upstream half-plane.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void ImposeFixedValues(const CGeometry *geometry, const CConfig *config) { }

  /*!
  * \brief Get a component of the donor-side averaged state at a mixing plane interface
  * \param[in] marker - marker index
  * \param[in] span - span index
  * \param[in] state  - requested state component
  */
  inline virtual su2double GetMixingState(unsigned short marker,
                                   unsigned long span,
                                   unsigned short state) const { return 0; }

  /*!
   * \brief Set a component of the donor-side averaged state at a mixing plane interface nodes.
   * \param[in] marker   - marker index
   * \param[in] span   - span index
   * \param[in] state    - state component to set
   * \param[in] component    - value to set
   */
  inline virtual void SetMixingState(unsigned short marker,
                              unsigned long span,
                              unsigned short state,
                              // unsigned long donor_span, // Do I care about where it comes from?
                              su2double component) { }

 /*!
   * \brief Get the outer state for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   * \param[in] state  - requested state component
   * \param[in] donorIndex- index of the donor node to get
   */
  inline virtual su2double GetSlidingState(unsigned short marker,
                                           unsigned long vertex,
                                           unsigned short state,
                                           unsigned long donorIndex) const { return 0; }

  /*!
   * \brief Allocates the final pointer of SlidingState depending on how many donor vertex donate to it. That number is stored in SlidingStateNodes[val_marker][val_vertex].
   * \param[in] marker   - marker index
   * \param[in] vertex   - vertex index
   */
  inline virtual void SetSlidingStateStructure(unsigned short marker, unsigned long vertex){}

  /*!
   * \brief Set the outer state for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   * \param[in] state  - requested state component
   * \param[in] donorIndex- index of the donor node to set
   * \param[in] component  - set value
   */
  inline virtual void SetSlidingState(unsigned short marker,
                                      unsigned long vertex,
                                      unsigned short state,
                                      unsigned long donorIndex,
                                      su2double component){ }

  /*!
   * \brief Get the number of outer states for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   */
  inline virtual int GetnSlidingStates(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief Set the number of outer states for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   * \param[in] value      - number of outer states
   */
  inline virtual void SetnSlidingStates(unsigned short marker, unsigned long vertex, int value) { }

  /*!
   * \brief Set the conjugate heat variables.
   * \param[in] marker        - marker index
   * \param[in] vertex        - vertex index
   * \param[in] posVar           - variable position (in vector of all conjugate heat variables)
   * \param[in] relaxation factor - relaxation factor for the change of the variables
   * \param[in] var           - value of the variable
   */
  inline virtual void SetConjugateHeatVariable(unsigned short marker,
                                               unsigned long vertex,
                                               unsigned short posVar,
                                               su2double relaxationFactor,
                                               su2double var) { }

  /*!
   * \brief Set the conjugate heat variables.
   * \param[in] marker        - marker index
   * \param[in] vertex        - vertex index
   * \param[in] posVar           - variable position (in vector of all conjugate heat variables)
   */
  inline virtual su2double GetConjugateHeatVariable(unsigned short marker,
                                                    unsigned long vertex,
                                                    unsigned short posVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  inline virtual void ExplicitRKIteration(CGeometry *geometry,
                                           CSolver **solverContainer,
                                           CConfig *config,
                                           unsigned short iRKStep) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  inline virtual void ClassicalRK4Iteration(CGeometry *geometry,
                                             CSolver **solverContainer,
                                             CConfig *config,
                                             unsigned short iRKStep) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ExplicitEulerIteration(CGeometry *geometry,
                                              CSolver **solverContainer,
                                              CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void PrepareImplicitIteration(CGeometry *geometry,
                                               CSolver **solverContainer,
                                               CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void CompleteImplicitIteration(CGeometry *geometry,
                                                CSolver **solverContainer,
                                                CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ImplicitEulerIteration(CGeometry *geometry,
                                              CSolver **solverContainer,
                                              CConfig *config) { }

  /*!
   * \brief Adapt the CFL number based on the local under-relaxation parameters
   *        computed for each nonlinear iteration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   */
  void AdaptCFLNumber(CGeometry **geometry, CSolver ***solverContainer, CConfig *config);

  /*!
   * \brief Identify points where the solution is an outlier (physics-specific concept)
   *        so that solvers can try to restore them to a stable condition.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current iteration (time, outer, or inner, as appropriate).
   */
  inline virtual void IdentifySolutionOutliers(const CConfig *config, unsigned long iter) { }

  /*!
   * \brief Reset the local CFL adaption variables
   */
  void ResetCFLAdapt();

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Numerical methods.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ImplicitNewmarkIteration(const CGeometry *geometry,
                                                CNumerics **numerics,
                                                const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ImplicitNewmarkUpdate(const CGeometry *geometry,
                                             const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ImplicitNewmarkRelaxation(const CGeometry *geometry,
                                                 const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Numerical methods.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void GeneralizedAlphaIteration(const CGeometry *geometry,
                                                 CNumerics **numerics,
                                                 const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void GeneralizedAlphaUpdateDisp(const CGeometry *geometry,
                                                  const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void GeneralizedAlphaUpdateSolution(const CGeometry *geometry,
                                                      const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void GeneralizedAlphaUpdateLoads(const CGeometry *geometry,
                                                   const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void PressureForces(const CGeometry* geometry, const CConfig* config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void MomentumForces(const CGeometry* geometry, const CConfig* config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void FrictionForces(const CGeometry* geometry, const CConfig* config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void HeatFluxes(CGeometry *geometry,
                                  CSolver **solverContainer,
                                  CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] reconstruction - indicator that the gradient being computed is for upwind reconstruction.
   */
  inline virtual void SetPrimitiveGradientGG(CGeometry *geometry,
                                               const CConfig *config,
                                               bool reconstruction = false) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] reconstruction - indicator that the gradient being computed is for upwind reconstruction.
   */
  inline virtual void SetPrimitiveGradientLS(CGeometry *geometry,
                                               const CConfig *config,
                                               bool reconstruction = false) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  inline virtual void ViscousResidual(CGeometry *geometry,
                                       CSolver **solverContainer,
                                       CNumerics **numericsContainer,
                                       CConfig *config,
                                       unsigned short iMesh,
                                       unsigned short iRKStep) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void SourceResidual(CGeometry *geometry,
                                      CSolver **solverContainer,
                                      CNumerics **numericsContainer,
                                      CConfig *config,
                                      unsigned short iMesh) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void SourceTemplate(CGeometry *geometry,
                                      CSolver **solverContainer,
                                      CNumerics *numerics,
                                      CConfig *config,
                                      unsigned short iMesh) { }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \param[in] sensitivity - Value of the sensitivity coefficient.
   */
  inline virtual void SetCSensitivity(unsigned short marker,
                                      unsigned long vertex,
                                      su2double sensitivity) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetForceProjVector(CGeometry *geometry,
                                          CSolver **solverContainer,
                                          CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] totalCD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalCD(su2double totalCD) { }

  /*!
   * \brief A virtual member.
   * \param[in] totalCL - Value of the total lift coefficient.
   */
  inline virtual void SetTotalCL(su2double totalCL) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalNetThrust(su2double totalNetThrust) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalPower(su2double totalPower) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalSolidCD(su2double totalSolidCD) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalReverseFlow(su2double totalReverseFlow) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalMFR(su2double totalMFR) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalPropEff(su2double totalPropEff) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalByPassPropEff(su2double totalByPassPropEff) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalAdiabEff(su2double totalAdiabEff) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalPolyEff(su2double totalPolyEff) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalIDC(su2double totalIDC) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalIDCMach(su2double totalIDCMach) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalIDR(su2double totalIDR) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_Total_CD - Value of the total drag coefficient.
   */
  inline virtual void SetTotalDC60(su2double totalDC60) { }

  /*!
   * \brief A virtual member.
   * \param[in] totalCT - Value of the total thrust coefficient.
   */
  inline virtual void SetTotalCT(su2double totalCT) { }

  /*!
   * \brief A virtual member.
   * \param[in] totalCQ - Value of the total torque coefficient.
   */
  inline virtual void SetTotalCQ(su2double totalCQ) { }

  /*!
   * \brief A virtual member.
   * \param[in] totalHeat - Value of the total heat load.
   */
  inline virtual void SetTotalHeatFlux(su2double totalHeat) { }

  /*!
   * \brief A virtual member.
   * \param[in] totalMaxHeat - Value of the total heat load.
   */
  inline virtual void SetTotalMaxHeatFlux(su2double totalMaxHeat) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void InviscidSensitivity(CGeometry *geometry,
                                           CSolver **solverContainer,
                                           CNumerics *numerics,
                                           CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SmoothSensitivity(CGeometry *geometry,
                                         CSolver **solverContainer,
                                         CNumerics *numerics,
                                         CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ViscousSensitivity(CGeometry *geometry,
                                          CSolver **solverContainer,
                                          CNumerics *numerics,
                                          CConfig *config) { }

  /*!
   * \author H. Kline
   * \brief Provide the total "combo" objective (weighted sum of other values).
   * \return Value of the "combo" objective values.
   */
  inline su2double GetTotalComboObj() const { return totalComboObj; }

  /*!
   * \brief Sets the value of the custom objective function.
   * \param[in] value - Value of the total custom objective function.
   */
  inline void SetTotalCustomObjFunc(su2double value) { totalCustomObjFunc = value; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCLInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCLVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCL(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCD(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCSF(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCEff(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFx(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFy(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFz(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMx(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMy(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMz(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCLInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCDInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCSFInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCEffInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFxInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFyInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFzInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMxInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMyInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMzInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCLVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCDVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCSFVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCEffVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFxVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFyVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFzVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMxVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMyVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMzVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the buffet metric on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceBuffetMetric(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCLMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCDMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCSFMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCEffMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFxMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFyMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCFzMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMxMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMyMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceCMzMnt(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCSFVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCDInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the mass flow rate on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetInflowMassFlow(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] convergence - boolean for whether the solution is converged
   * \return boolean for whether the Fixed C_L mode is converged to target C_L
   */
  inline virtual bool FixedCLConvergence(CConfig *config, bool convergence) { return false; }

  /*!
   * \brief A virtual member.
   * \return boolean for whether the Fixed C_L mode is currently in finite-differencing mode
   */
  inline virtual bool GetStartAoAFD(void) const { return false; }

  /*!
   * \brief A virtual member.
   * \return boolean for whether the Fixed C_L mode is currently in finite-differencing mode
   */
  inline virtual bool GetEndAoAFD(void) const { return false; }

  /*!
   * \brief A virtual member.
   * \return value for the last iteration that the AoA was updated
   */
  inline virtual unsigned long GetIterUpdateAoA(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return value of the AoA before most recent update
   */
  inline virtual su2double GetPreviousAoA(void) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return value of CL Driver control command (AoA_inc)
   */
  inline virtual su2double GetAoAInc(void) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the mass flow rate on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetExhaustMassFlow(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the fan face pressure on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetInflowPressure(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the fan face mach on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetInflowMach(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the sideforce coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCSFInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the efficiency coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCEffInv(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the heat flux is computed.
   * \return Value of the integrated heat flux (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceHFVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the heat flux is computed.
   * \return Value of the maximum heat flux (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetSurfaceMaxHFVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetCDVisc(unsigned short marker) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the sideforce coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCSF() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the efficiency coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCEff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the thrust coefficient (force in the -x direction, inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCT() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the torque coefficient (moment in the -x direction, inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCQ() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the heat load (integrated heat flux).
   */
  inline virtual su2double GetTotalHeatFlux() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the heat load (integrated heat flux).
   */
  inline virtual su2double GetTotalMaxHeatFlux() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the average temperature.
   */
  inline virtual su2double GetTotalAvgTemperature() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the rotor Figure of Merit (FM) (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCMerit() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Equivalent Area coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCEquivArea() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Aero drag (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalAeroCD() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the difference of the presure and the target pressure.
   */
  inline virtual su2double GetTotalCpDiff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the difference of the heat and the target heat.
   */
  inline virtual su2double GetTotalHeatFluxDiff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the FEA coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCFEA() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Near-Field Pressure coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCNearFieldOF() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the objective function for a reference geometry.
   */
  inline virtual su2double GetTotalOFRefGeom() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the objective function for a reference node.
   */
  inline virtual su2double GetTotalOFRefNode() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the objective function for the volume fraction.
   */
  inline virtual su2double GetTotalOFVolFrac() const { return 0; }

  /*!
   * \brief Retrieve the value of the discreteness objective function.
   */
  inline virtual su2double GetTotalOFDiscreteness() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the compliance objective function.
   */
  inline virtual su2double GetTotalOFCompliance() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the stress penalty objective function.
   */
  inline virtual su2double GetTotalOFStressPenalty() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Bool that defines whether the solution has an element-based file or not
   */
  inline virtual bool IsElementBased(void) const { return false; }

  /*!
   * \brief A virtual member.
   * \param[in] cequivarea - Value of the Equivalent Area coefficient.
   */
  inline virtual void SetTotalCEquivArea(su2double cequivarea) { }

  /*!
   * \brief A virtual member.
   * \param[in] aerocd - Value of the aero drag.
   */
  inline virtual void SetTotalAeroCD(su2double aerocd) { }

  /*!
   * \brief A virtual member.
   * \param[in] pressure - Value of the difference between pressure and the target pressure.
   */
  inline virtual void SetTotalCpDiff(su2double pressure) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_pressure - Value of the difference between heat and the target heat.
   */
  inline virtual void SetTotalHeatFluxDiff(su2double heat) { }

  /*!
   * \brief A virtual member.
   * \param[in] cfea - Value of the FEA coefficient.
   */
  inline virtual void SetTotalCFEA(su2double cfea) { }

  /*!
   * \brief A virtual member.
   * \param[in] ofrefgeom - Value of the objective function for a reference geometry.
   */
  inline virtual void SetTotalOFRefGeom(su2double ofrefgeom) { }

  /*!
   * \brief A virtual member.
   * \param[in] val_ofrefgeom - Value of the objective function for a reference node.
   */
  inline virtual void SetTotalOFRefNode(su2double ofrefnode) { }

  /*!
   * \brief A virtual member.
   * \param[in] cnearfieldpress - Value of the Near-Field pressure coefficient.
   */
  inline virtual void SetTotalCNearFieldOF(su2double cnearfieldpress) { }

  /*!
   * \brief Get the reference force used to compute CL, CD, etc.
   */
  inline virtual su2double GetAeroCoeffsReferenceForce() const { return 0; }

  /*!
   * \brief Get the reference dynamic pressure, for Cp, Cf, etc.
   */
  inline virtual su2double GetReferenceDynamicPressure() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the lift coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCL() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCD() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalNetThrust() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalPower() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSolidCD() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalReverseFlow() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalMFR() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalPropEff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalByPassPropEff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalAdiabEff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalPolyEff() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalIDC() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalIDCMach() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalIDR() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalDC60() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the moment x coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCMx() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCMy() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCMz() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the moment x coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCoPx() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCoPy() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCoPz() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the force x coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCFx() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the force y coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCFy() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the force y coefficient (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalCFz() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCLInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCDInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCSFInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCEffInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMxInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMyInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMzInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPxInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPyInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPzInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFxInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFyInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFzInv() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCLVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCDVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCSFVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCEffVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMxVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMyVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMzVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPxVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPyVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPzVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFxVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFyVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFzVisc() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCLMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCDMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCSFMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCEffMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMxMnt() const { return 0; }
  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMyMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCMzMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPxMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPyMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCoPzMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFxMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFyMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline virtual su2double GetAllBoundCFzMnt() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the buffet metric.
   */
  inline virtual su2double GetTotalBuffetMetric() const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual su2double GetCPressure(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual su2double GetCPressureTarget(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual void SetCPressureTarget(unsigned short marker,
                                         unsigned long vertex,
                                         su2double pressure) { }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */

  inline virtual void SetCharacPrimVar(unsigned short marker,
                                       unsigned long vertex,
                                       unsigned short var,
                                       su2double value) { }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual unsigned long GetDonorGlobalIndex(unsigned short marker,
                                                   unsigned long vertex) const {
    return 0;
  }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual void SetDonorGlobalIndex(unsigned short marker,
                                          unsigned long vertex,
                                          unsigned long index) { }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual su2double *GetCharacPrimVar(unsigned short marker,
                                             unsigned long vertex) { return nullptr; }

  /*!
   * \brief A virtual member
   * \param[in] marker - Surface marker where the total temperature is evaluated.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total temperature is evaluated.
   * \return Value of the total temperature
   */
  inline virtual su2double GetInletTtotal(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member
   * \param[in] marker - Surface marker where the total pressure is evaluated.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total pressure is evaluated.
   * \return Value of the total pressure
   */
  inline virtual su2double GetInletPtotal(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member
   * \param[in] marker - Surface marker where the flow direction is evaluated
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the flow direction is evaluated
   * \param[in] dim - The component of the flow direction unit vector to be evaluated
   * \return Component of a unit vector representing the flow direction.
   */
  inline virtual su2double GetInletFlowDir(unsigned short marker,
                                           unsigned long vertex,
                                           unsigned short dim) const { return 0; }


  /*!
   * \brief Set the value of the customized normal scalar values/flux at a specified vertex on a specified marker.
   * \param[in] marker - Marker value
   * \param[in] vertex - Boundary vertex value
   */
  inline virtual void SetCustomBoundaryScalar(unsigned short marker, unsigned long vertex,
    vector<passivedouble> customBoundaryScalar) {  }


  /*!
   * \brief A virtual member
   * \param[in] marker - Surface marker where the total temperature is set.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total temperature is set.
   * \param[in] ttotal - Value of the total temperature
   */
  inline virtual void SetInletTtotal(unsigned short marker,
                                     unsigned long vertex,
                                     su2double ttotal) { }

  /*!
   * \brief A virtual member
   * \param[in] marker - Surface marker where the total pressure is set.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total pressure is set.
   * \param[in] ptotal - Value of the total pressure
   */
  inline virtual void SetInletPtotal(unsigned short marker,
                                      unsigned long vertex,
                                      su2double ptotal) { }

  /*!
   * \brief A virtual member
   * \param[in] marker - Surface marker where the flow direction is set.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the flow direction is set.
   * \param[in] dim - The component of the flow direction unit vector to be set
   * \param[in] flowdir - Component of a unit vector representing the flow direction.
   */
  inline virtual void SetInletFlowDir(unsigned short marker,
                                      unsigned long vertex,
                                      unsigned short dim,
                                      su2double flowdir) { }

  /*!
   * \brief Updates the components of the farfield velocity vector.
   */
  inline virtual void UpdateFarfieldVelocity(const CConfig* config) {}

  /*!
   * \brief A virtual member
   * \param[in] iMarker - Marker identifier.
   * \param[in] iVertex - Vertex identifier.
   * \param[in] iDim - Index of the turbulence variable (i.e. k is 0 in SST)
   * \param[in] turbVar - Value of the turbulence variable to be used.
   */
  inline virtual void SetInletTurbVar(unsigned short marker,
                                       unsigned long vertex,
                                       unsigned short dim,
                                       su2double turbVar) { }

  /*!
   * \brief A virtual member
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   */
  inline virtual void SetUniformInlet(const CConfig* config, unsigned short iMarker) {}

  /*!
   * \brief A virtual member
   * \param[in] inlet - vector containing the inlet values for the current vertex.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   */
  inline virtual void SetInletAtVertex(const su2double *inlet,
                                       unsigned short iMarker,
                                       unsigned long iVertex) { }

  /*!
   * \brief Get the set of values imposed at an inlet.
   * \param[in] iMarker - Index of the surface marker.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in,out] inlet - vector returning the inlet values for the current vertex.
   * \return Value of the face area at the vertex.
   */
  inline virtual su2double GetInletAtVertex(unsigned short iMarker, unsigned long iVertex,
                                            const CGeometry* geometry, su2double* inlet) const { return 0; }

  /*!
   * \brief Update the multi-grid structure for the customized boundary conditions.
   * \param geometryContainer - Geometrical definition.
   * \param solverContainer - Solver definition.
   * \param config - Definition of the particular problem.
   */
  inline virtual void UpdateCustomBoundaryConditions(CGeometry **geometryContainer,
                                                     CSolver ***solverContainer,
                                                     CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the skin friction coefficient.
   */
  inline virtual su2double GetCSkinFriction(unsigned short marker,
                                            unsigned long vertex,
                                            unsigned short dim) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the wall shear stress is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the wall shear stress is evaluated.
   * \return Value of the wall shear stress.
   */
  inline virtual su2double GetWallShearStress(unsigned short marker,
                                              unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the heat transfer coefficient.
   */
  inline virtual su2double GetHeatFlux(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the heat transfer coefficient.
   */
  inline virtual su2double GetHeatFluxTarget(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline virtual void SetHeatFluxTarget(unsigned short marker,
                                        unsigned long vertex,
                                        su2double heat) { }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the buffet sensor.
   */
  inline virtual su2double GetBuffetSensor(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the y plus.
   */
  inline virtual su2double GetYPlus(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the u tau.
   */
  inline virtual su2double GetUTau(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the eddy viscosity.
   */
  inline virtual su2double GetEddyViscWall(unsigned short marker, unsigned long vertex) const { return 0; }

  /*!
   * \brief A virtual member
   * \return The mass fluxes (from flow solvers) across the edges.
   */
  inline virtual const su2activevector* GetEdgeMassFluxes() const { return nullptr; }

  /*!
   * \brief A virtual member.
   * \return Value of the StrainMag_Max
   */
  inline virtual su2double GetStrainMagMax(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Omega_Max
   */
  inline virtual su2double GetOmegaMax(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the adjoint density at the infinity.
   */
  inline virtual su2double GetPsiRhoInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the adjoint energy at the infinity.
   */
  inline virtual su2double GetPsiEInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] dim - Index of the adjoint velocity vector.
   * \return Value of the adjoint velocity vector at the infinity.
   */
  inline virtual su2double GetPhiInf(unsigned short dim) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the geometrical sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSensGeo() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Mach sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSensMach() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the angle of attack sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSensAoA() const { return 0; }

  /*!
   * \brief Set the total farfield pressure sensitivity coefficient.
   * \return Value of the farfield pressure sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSensPress() const { return 0; }

  /*!
   * \brief Set the total farfield temperature sensitivity coefficient.
   * \return Value of the farfield temperature sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSensTemp() const { return 0; }

  /*!
   * \author H. Kline
   * \brief Get the total back pressure sensitivity coefficient.
   * \return Value of the back pressure sensitivity coefficient
   *         (inviscid + viscous contribution).
   */
  inline virtual su2double GetTotalSensBPress() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the density sensitivity.
   */
  inline virtual su2double GetTotalSensDensity() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the velocity magnitude sensitivity.
   */
  inline virtual su2double GetTotalSensModVel() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the density at the infinity.
   */
  inline virtual su2double GetDensityInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the velocity at the infinity.
   */
  inline virtual su2double GetModVelocityInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the density x energy at the infinity.
   */
  inline virtual su2double GetDensityEnergyInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the pressure at the infinity.
   */
  inline virtual su2double GetPressureInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] dim - Index of the velocity vector.
   * \return Value of the velocity at the infinity.
   */
  inline virtual su2double GetVelocityInf(unsigned short dim) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the velocity at the infinity.
   */
  inline virtual su2double *GetVelocityInf(void) { return nullptr; }

  /*!
   * \brief A virtual member.
   * \return Value of the viscosity at the infinity.
   */
  inline virtual su2double GetViscosityInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of nu tilde at the far-field.
   */
  inline virtual su2double GetNuTildeInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the turbulent kinetic energy.
   */
  inline virtual su2double GetTkeInf(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the turbulent frequency.
   */
  inline virtual su2double GetOmegaInf(void) const { return 0; }

  /*!
   * \brief Get value of the Intermittency.
   * \return Value of the Intermittency.
   */
  inline virtual su2double GetIntermittencyInf() const { return 0; }

  /*!
   * \brief Get value of the momentum thickness Reynolds number.
   * \return Value of the momentum thickness Reynolds number.
   */
  inline virtual su2double GetReThetaTInf() const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Value of the sensitivity coefficient for the Young Modulus E
   */
  inline virtual su2double GetTotalSensE(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the sensitivity for the Poisson's ratio Nu
   */
  inline virtual su2double GetTotalSensNu(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the structural density sensitivity
   */
  inline virtual su2double GetTotalSensRho(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the structural weight sensitivity
   */
  inline virtual su2double GetTotalSensRhoDL(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the sensitivity coefficient for the Electric Field in the region iEField
   */
  inline virtual su2double GetTotalSensEField(unsigned short iEField) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the sensitivity coefficient for the FEA DV in the region iDVFEA
   */
  inline virtual su2double GetTotalSensDVFEA(unsigned short iDVFEA) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Young modulus from the adjoint solver
   */
  inline virtual su2double GetValYoung(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the Poisson's ratio from the adjoint solver
   */
  inline virtual su2double GetValPoisson(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the density for inertial effects, from the adjoint solver
   */
  inline virtual su2double GetValRho(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the density for dead loads, from the adjoint solver
   */
  inline virtual su2double GetValRhoDL(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Number of electric field variables from the adjoint solver
   */
  inline virtual unsigned short GetnEField(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Number of design variables from the adjoint solver
   */
  inline virtual unsigned short GetnDVFEA(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \return Pointer to the values of the Electric Field
   */
  inline virtual su2double GetValEField(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Pointer to the values of the design variables
   */
  inline virtual su2double GetValDVFEA(unsigned short iVal) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the sensitivity coefficient.
   */
  inline virtual su2double GetCSensitivity(unsigned short marker,
                                           unsigned long vertex) const {
    return 0;
  }

  /*!
   * \brief A virtual member.
   * \return A pointer to an array containing a set of constants
   */
  inline virtual const su2double* GetConstants() const { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] iBGS - Number of BGS iteration.
   * \param[in] forcecoeffHistory - Value of the force coefficient.
   */
  inline virtual void SetForceCoeff(su2double forcecoeffHistory) { }

  /*!
   * \brief A virtual member.
   * \param[in] relaxcoeffHistory - Value of the force coefficient.
   */
  inline virtual void SetRelaxCoeff(su2double relaxcoeffHistory) { }

  /*!
   * \brief A virtual member.
   * \param[in] iBGS - Number of BGS iteration.
   * \param[in] fsiResidual - Value of the residual.
   */
  inline virtual void SetFSIResidual(su2double fsiResidual) { }

  /*!
   * \brief A virtual member.
   * \param[out] val_forcecoeff_history - Value of the force coefficient.
   */
  inline virtual su2double GetForceCoeff(void) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[out] val_relaxcoeff_history - Value of the relax coefficient.
   */
  inline virtual su2double GetRelaxCoeff(void) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[out] val_FSI_residual - Value of the residual.
   */
  inline virtual su2double GetFSIResidual(void) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] ExtIter - External iteration.
   */
  inline virtual void SetInitialCondition(CGeometry **geometry,
                                          CSolver ***solverContainer,
                                          CConfig *config,
                                          unsigned long timeIter) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the problem.
   */
  inline virtual void PredictStructDisplacement(CGeometry *geometry,
                                                 const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the problem.
   * \param[in] iOuterIter - Current outer iteration.
   */
  inline virtual void ComputeAitkenCoefficient(CGeometry *geometry,
                                                const CConfig *config,
                                                unsigned long iOuterIter) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetAitkenRelaxation(CGeometry *geometry,
                                           const CConfig *config) { }

  /*!
   * \brief Loads the solution from the restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] filename - Name of the restart file.
   * \param[in] skipVars - Number of variables preceeding the solution.
   */
  void BasicLoadRestart(CGeometry *geometry,
                        const CConfig *config,
                        const string& filename,
                        unsigned long skipVars);

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   */
  inline virtual void LoadRestart(CGeometry **geometry,
                                  CSolver ***solver,
                                  CConfig *config,
                                  int iter,
                                  bool updateGeo) { }

  /*!
   * \brief Read a native SU2 restart file in ASCII format.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] filename - String name of the restart file.
   */
  void ReadSU2RestartASCII(CGeometry *geometry,
                              const CConfig *config,
                              string filename);

  /*!
   * \brief Read a native SU2 restart file in binary format.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] filename - String name of the restart file.
   */
  void ReadSU2RestartBinary(CGeometry *geometry,
                               const CConfig *config,
                               string filename);

  /*!
   * \brief Read the metadata from a native SU2 restart file (ASCII or binary).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] adjoint - Boolean to identify the restart file of an adjoint run.
   * \param[in] filename - String name of the restart file.
   */
  void ReadSU2RestartMetadata(CGeometry *geometry,
                                 CConfig *config,
                                 bool adjointRun,
                                 const string& filename) const;

  /*!
   * \brief Load a inlet profile data from file into a particular solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] kindSolver - Solver container position.
   * \param[in] kindMarker - Kind of marker to apply the profiles.
   */
  void LoadInletProfile(CGeometry **geometry,
                        CSolver ***solver,
                        CConfig *config,
                        int iter,
                        unsigned short kindSolver,
                        unsigned short kindMarker) const;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   */
  inline virtual void LoadRestartFSI(CGeometry *geometry,
                                      CConfig *config,
                                      int iter) { }

  /*!
   * \brief A virtual member.
   * \param[in] iElem - element parameter.
   * \param[out] iElem_iDe - ID of the Dielectric Elastomer region.
   */
  inline virtual unsigned short GetIElemIDe(unsigned long iElem) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] iDV - number of design variable.
   * \param[in] eField - value of the design variable.
   */
  inline virtual void SetDVVal(su2double eField, unsigned short iDV) { }

  /*!
   * \brief A virtual member.
   * \param[in] iDV - number of design variable.
   * \param[out] DV_Val - value of the design variable.
   */
  inline virtual su2double GetDVVal(unsigned short iDV) const { return 0.0; }

  /*!
   * \brief Gauss method for solving a linear system.
   * \param[in] a - Matrix Ax = b.
   * \param[in] rhs - Right hand side.
   * \param[in] nVar - Number of variables.
   */
  void GaussElimination(su2double** a,
                         su2double* rhs,
                         unsigned short nVar);

  /*!
   * \brief Prepares and solves the aeroelastic equations.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] timeIter - Physical iteration number.
   */
  void Aeroelastic(CSurfaceMovement *surfaceMovement,
                   CGeometry *geometry,
                   CConfig *config,
                   unsigned long timeIter);

  /*!
   * \brief Sets up the generalized eigenvectors and eigenvalues needed to solve the aeroelastic equations.
   * \param[in] phi - Matrix of the generalized eigenvectors.
   * \param[in] w - The eigenvalues of the generalized eigensystem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetUpTypicalSectionWingModel(vector<vector<su2double> >& phi,
                                    vector<su2double>& w,
                                    CConfig *config);

  /*!
   * \brief Solve the typical section wing model.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] cl - Coefficient of lift at particular iteration.
   * \param[in] cm - Moment coefficient about z-axis at particular iteration.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface that is being monitored.
   * \param[in] displacements - solution of typical section wing model.
   */
  void SolveTypicalSectionWingModel(CGeometry *geometry,
                                    su2double cl, su2double cm,
                                    CConfig *config,
                                    unsigned short marker,
                                    vector<su2double>& displacements);

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config_container - The particular config.
   */
  inline virtual void RegisterSolution(CGeometry *geometryContainer, CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config_container - The particular config.
   */
  inline virtual void RegisterOutput(CGeometry *geometryContainer, CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - The geometrical definition of the problem.
   * \param[in] config - The particular config.
   */
  inline virtual void SetAdjointOutput(CGeometry *geometry, CConfig *config){}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - The geometrical definition of the problem.
   * \param[in] solver_container - The solver container holding all solutions.
   * \param[in] config - The particular config.
   * \param[in] crossTerm - Boolean to determine if this is a cross term extraction.
   */
  inline virtual void ExtractAdjointSolution(CGeometry *geometry, CConfig *config, bool crossTerm){}

  /*!
   * \brief Register In- or Output.
   * \param[in] input - Boolean whether In- or Output should be registered.
   * \param[in] config - The particular config.
   * \returns The number of extra variables.
   */
  virtual unsigned long RegisterSolutionExtra(bool input, const CConfig* config) { return 0; }

  /*!
   * \brief Seed the adjoint of the extra solution at the output.
   * \param[in] adjSol - Vector containing the adjoint solution to seed.
   * \param[in] config - The particular config.
   */
  virtual void SetAdjointSolutionExtra(const su2activevector& adjSol, const CConfig* config) {}

  /*!
   * \brief Extract the adjoint of the extra solution at the input.
   * \param[out] adjSol - Vector to store the adjoint into.
   * \param[in] config - The particular config.
   */
  virtual void ExtractAdjointSolutionExtra(su2activevector& adjSol, const CConfig* config) {}

  /*!
   * \brief  A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetSurfaceSensitivity(CGeometry *geometry, CConfig *config) { }

  /*!
   * \brief A virtual member. Extract and set the geometrical sensitivity.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] targetSolver - The target solver for the sensitivities, optional, for when the mesh solver is used.
   */
  inline virtual void SetSensitivity(CGeometry *geometry, CConfig *config, CSolver *targetSolver = nullptr){ }

  /*!
   * \brief A virtual member.
   * \param[in] Set value of interest: 0 - Initial value, 1 - Current value.
   */
  inline virtual void SetFSIConvValue(unsigned short index, su2double criteria) { };

  /*!
   * \brief A virtual member.
   * \param[in]  Value of interest: 0 - Initial value, 1 - Current value.
   * \return Values to compare
   */
  inline virtual su2double GetFSIConvValue(unsigned short index)const  { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] currentTime - Current time step.
   * \param[in] rampTime - Time for application of the ramp.*
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual su2double ComputeLoadCoefficient(su2double currentTime,
                                                   su2double rampTime,
                                                   const CConfig *config) { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeStiffMatrix(CGeometry *geometry,
                                          CNumerics **numerics,
                                          const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeStiffMatrixNodalStressRes(CGeometry *geometry,
                                                         CNumerics **numerics,
                                                         const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeMassMatrix(const CGeometry *geometry,
                                         CNumerics **numerics,
                                         const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeMassRes(const CGeometry *geometry,
                                      CNumerics **numerics,
                                      const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeNodalStressRes(CGeometry *geometry,
                                             CNumerics **numerics,
                                             const CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeBodyForces(CGeometry *geometry,
                                           CNumerics **numerics,
                                           const CConfig *config) { }

  /*!
   * \brief A virtual member. Set the volumetric heat source
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetVolumetricHeatSource(CGeometry *geometry,
                                              CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SolveSystem(CGeometry *geometry, CConfig *config) { }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetWAitkenDynTn1() {  }

  /*!
   * \brief A virtual member.
   * \param[in] Index of the increment.
   * \param[in] Value of the load increment for nonlinear structural analysis.
   */
  inline virtual void SetLoadIncrement(unsigned long iInc, su2double loadInc) {  }

  /*!
   * \brief A virtual member.
   * \param[in] Value of the load increment for nonlinear structural analysis
   */
  inline virtual su2double GetLoadIncrement() const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] Value of freestream pressure.
   */
  inline virtual void SetPressureInf(su2double pInf){}

  /*!
   * \brief A virtual member.
   * \param[in] Value of freestream temperature.
   */
  inline virtual void SetTemperatureInf(su2double tInf){}

  /*!
   * \brief A virtual member.
   * \param[in] Value of freestream density.
   */
  inline virtual void SetDensityInf(su2double rhoInf){}

  /*!
   * \brief A virtual member.
   * \param[in] dim - Index of the velocity vector.
   * \param[in] velocity - Value of the velocity.
   */
  inline virtual void SetVelocityInf(unsigned short dim, su2double velocity) { }

  /*!
   * \brief A virtual member.
   * \param[in] kind_recording - Kind of AD recording.
   */
  inline virtual void SetRecording(CGeometry *geometry, CConfig *config){}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] reset - If true reset variables to their initial values.
   */
  inline virtual void RegisterVariables(CGeometry *geometry,
                                        CConfig *config,
                                        bool reset = false) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ExtractAdjointVariables(CGeometry *geometry, CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetFreeStreamSolution(const CConfig *config) { }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double* GetVecSolDOFs(void) { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual unsigned long GetnDOFsGlobal(void) const { return 0; }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void InitTurboContainers(CGeometry *geometry, CConfig **config, unsigned short iZone) { }

   /*!
   * \brief Get Primal variables for turbo performance computation
   *        iteration can be executed by multiple threads.
   * \return returns Density, pressure and TurboVelocity (IN/OUTLET)
   */
  virtual vector<su2double> GetTurboPrimitive(unsigned short iBlade, unsigned short iSpan, bool inlet) { return {}; }

  /*!
   * \brief virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the average is evaluated.
   */
  inline virtual void PreprocessAverage(CSolver **solver,
                                        CGeometry *geometry,
                                        CConfig *config,
                                        unsigned short markerFlag) { }

  /*!
   * \brief virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the average is evaluated.
   */
  inline virtual void TurboAverageProcess(CSolver **solver,
                                          CGeometry *geometry,
                                          CConfig *config,
                                          unsigned short markerFlag) { }

  /*!
   * \brief virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  inline virtual void GatherInOutAverageValues(CConfig *config, CGeometry *geometry) { }

  inline virtual void ComputeTurboBladePerformance(CGeometry* geometry, CConfig* config, unsigned short iBlade) { };

  /*!
   * \brief A virtual member.
   * \param[in] marker - bound marker.
   * \return Value of the Average Density on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetAverageDensity(unsigned short marker, unsigned short span) const { return 0.0; }

  /*!
   * \brief virtual member
   * \param[in] marker - boundary marker
   * \return Value of the mass flow rate on the surface <i>val_marker</i>
  */
  inline virtual su2double GetAverageMassFlowRate(unsigned short marker) const {return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - bound marker.
   * \return Value of the Average Pressure on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetAveragePressure(unsigned short marker, unsigned short span) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - bound marker.
   * \return Value of the Average Total Pressure on the surface <i>val_marker</i>.
   */
  inline virtual const su2double* GetAverageTurboVelocity(unsigned short marker, unsigned short span) const { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - bound marker.
   * \return Value of the Average Nu on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetAverageNu(unsigned short marker, unsigned short span) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - bound marker.
   * \return Value of the Average Kine on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetAverageKine(unsigned short marker, unsigned short span) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] marker - bound marker.
   * \return Value of the Average Omega on the surface <i>val_marker</i>.
   */
  inline virtual su2double GetAverageOmega(unsigned short marker, unsigned short span) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetDensityIn(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of inlet pressure.
   */
  inline virtual su2double GetPressureIn(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet normal velocity.
   */
  inline virtual const su2double* GetTurboVelocityIn(unsigned short inMarkerTP, unsigned short span) const {return nullptr;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the outlet density.
   */
  inline virtual su2double GetDensityOut(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the outlet pressure.
   */
  inline virtual su2double GetPressureOut(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the outlet normal velocity.
   */
  inline virtual const su2double* GetTurboVelocityOut(unsigned short inMarkerTP, unsigned short span) const {return nullptr;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetKineIn(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetOmegaIn(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetNuIn(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetKineOut(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetOmegaOut(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] inMarkerTP - bound marker.
   * \return Value of the inlet density.
   */
  inline virtual su2double GetNuOut(unsigned short inMarkerTP, unsigned short span) const {return 0;}

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetDensityIn(su2double value,
                                   unsigned short inMarkerTP,
                                   unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetPressureIn(su2double value,
                                    unsigned short inMarkerTP,
                                    unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetTurboVelocityIn(const su2double *value,
                                         unsigned short inMarkerTP,
                                         unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetDensityOut(su2double value,
                                    unsigned short inMarkerTP,
                                    unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetPressureOut(su2double value,
                                     unsigned short inMarkerTP,
                                     unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetTurboVelocityOut(const su2double *value,
                                          unsigned short inMarkerTP,
                                          unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetKineIn(su2double value,
                                unsigned short inMarkerTP,
                                unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetOmegaIn(su2double value,
                                 unsigned short inMarkerTP,
                                 unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetNuIn(su2double value,
                              unsigned short inMarkerTP,
                              unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetKineOut(su2double value,
                                 unsigned short inMarkerTP,
                                 unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetOmegaOut(su2double value,
                                  unsigned short inMarkerTP,
                                  unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] value      - turboperformance value to set.
   * \param[in] inMarkerTP - turboperformance marker.
   */
  inline virtual void SetNuOut(su2double value,
                               unsigned short inMarkerTP,
                               unsigned short span) { }

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetFreeStreamTurboSolution(CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config - Definition of the particular problem.
   * \param[in] referenceCoord - Determine if the mesh is deformed from the reference or from the current coordinates.
   */
  inline virtual void DeformMesh(CGeometry **geometry,
                                 CNumerics **numerics,
                                 CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config - Definition of the particular problem.
   * \param[in] referenceCoord - Determine if the mesh is deformed from the reference or from the current coordinates.
   */
  inline virtual void DeformMesh(CGeometry *geometry,
                                 CNumerics **numerics,
                                 CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] referenceCoord - Determine if the mesh is deformed from the reference or from the current coordinates.
   */
  inline virtual void SetMeshStiffness(CNumerics **numerics,
                                        CConfig *config) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] solver - the discrete adjoint flow solver corresponding to the problem.
   * \param[in] numerics - the numerics for this problem.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void ApplyGradientSmoothingVolume(CGeometry* geometry, CNumerics* numerics, const CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] solver - the discrete adjoint flow solver corresponding to the problem.
   * \param[in] numerics - the numerics for this problem.
   * \param[in] config - Definition of the particular problem.
   *
   */
  virtual void ApplyGradientSmoothingSurface(CGeometry* geometry, CNumerics* numerics, const CConfig* config) {}

  /*!
   * \brief All steps required for smoothing the whole system on DV level in an iterative way
   */
  virtual void ApplyGradientSmoothingDV(CGeometry *geometry,
                                        CNumerics *numerics,
                                        CSurfaceMovement *surfaceMovement,
                                        CVolumetricMovement *gridMovement,
                                        CConfig *config,
                                        su2double** gradient) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void RecordTapeAndCalculateOriginalGradient(CGeometry *geometry,
                                                     CSurfaceMovement *surfaceMovement,
                                                     CVolumetricMovement *gridMovement,
                                                     CConfig *config,
                                                     su2double** gradient) { }

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  virtual void ReadSensFromGeometry(const CGeometry* geometry) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void WriteSensToGeometry(CGeometry* geometry) const {}

  /*!
   * \brief Routine that sets the flag controlling implicit treatment for periodic BCs.
   * \param[in] valImplicitPeriodic - Flag controlling implicit treatment for periodic BCs.
   */
  inline void SetImplicitPeriodic(bool valImplicitPeriodic) { implicitPeriodic = valImplicitPeriodic; }

  /*!
   * \brief Routine that sets the flag controlling solution rotation for periodic BCs.
   * \param[in] val_implicit_periodic - Flag controlling solution rotation for periodic BCs.
   */
  inline void SetRotatePeriodic(bool valRotatePeriodic) { rotatePeriodic = valRotatePeriodic; }

  /*!
   * \brief Storage for the limiters with rotational periodicity: the min and max, over the edges of the periodic
   *        matches of each point, of the reconstruction increments (communicated with PERIODIC_LIM_PRIM_1).
   * \param[in] geometry - Periodic receive points of this mesh level.
   * \param[in] config - Definition of the particular problem.
   * \return The matrix (unique periodic receive points x 2*nPrimVarGrad, min then max), nullptr without rotation.
   */
  su2activematrix* GetPeriodicProjections(const CGeometry& geometry, const CConfig& config);

  /*! \brief Reconstruction increment bounds for a periodic receive point, nullptr for other points. */
  inline su2double* GetPeriodicProjection(unsigned long iPoint) {
    const auto& indices = periodicProjIndex;
    const auto it = indices.find(iPoint);
    return it == indices.end() ? nullptr : periodicProj[it->second];
  }

  /*!
   * \brief Retrieve the solver name for output purposes.
   * \returns Name of the solver.
   */
  inline const string& GetSolverName() const  { return solverName; }

  /*!
   * \brief Get the solution fields.
   * \return A vector containing the solution fields.
   */
  inline vector<string> GetSolutionFields() const{return fields;}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config   - Definition of the particular problem.
   */
  inline virtual void ComputeVerificationError(CGeometry *geometry, CConfig *config) { }

  /*!
   * \brief Compute the tractions at the vertices.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config   - Definition of the particular problem.
   */
  void ComputeVertexTractions(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Set the adjoints of the vertex tractions.
   * \param[in] iMarker  - Index of the marker
   * \param[in] iVertex  - Index of the relevant vertex
   * \param[in] iDim     - Dimension
   */
  inline su2double GetVertexTractions(unsigned short iMarker, unsigned long iVertex, unsigned short iDim) const {
    return vertexTraction[iMarker][iVertex][iDim];
  }

  /*!
   * \brief Register the vertex tractions as output.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config   - Definition of the particular problem.
   */
  void RegisterVertexTractions(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Store the adjoints of the vertex tractions.
   * \param[in] iMarker  - Index of the marker
   * \param[in] iVertex  - Index of the relevant vertex
   * \param[in] iDim     - Dimension
   * \param[in] valAdjoint - Value received for the adjoint (from another solver)
   */
  inline void StoreVertexTractionsAdjoint(unsigned short iMarker,
                                          unsigned long iVertex,
                                          unsigned short iDim,
                                          su2double valAdjoint){
    vertexTractionAdjoint[iMarker][iVertex][iDim] = valAdjoint;
  }

  /*!
   * \brief Set the adjoints of the vertex tractions to the AD structure.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config   - Definition of the particular problem.
   */
  void SetVertexTractionsAdjoint(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Get minimun volume in the mesh
   * \return
   */
  virtual su2double GetMinimumVolume() const { return 0.0; }

  /*!
   * \brief Get maximum volume in the mesh
   * \return
   */
  virtual su2double GetMaximumVolume() const { return 0.0; }

  /*!
   * \brief Whether the methods of the solver called by multi/single-grid
   *        iteration can be executed by multiple threads.
   * \return Should return true if "yes", false if "no".
   */
  inline virtual bool GetHasHybridParallel() const { return false; }

  /*!
   * \brief Get values for streamwise periodic flow: delta P, m_dot, inlet T, integrated heat, etc.
   * \return Struct holding streamwise periodic values.
   */
  virtual StreamwisePeriodicValues GetStreamwisePeriodicValues() const { return StreamwisePeriodicValues(); }

  /*!
   * \brief A virtual member
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] periodic - Flag for periodic boundary conditions.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void SetMomCoeff(CGeometry *geometry, CSolver **solverContainer, CConfig *config, bool periodic, unsigned short iMesh) { }

  /*!
   * \brief A virtual member
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  inline virtual void ComputeHbyA(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh) { }
  
  /*!
   * \brief Save snapshot or POD data using libROM
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] converged - Whether or not solution has converged.
   */
  void SavelibROM(CGeometry *geometry, CConfig *config, bool converged);

  /*!
   * \brief Interpolate variables to a coarser grid level.
   * \note Halo values are not communicated in this function.
   * \param[in] geoFine - Fine grid.
   * \param[in] varsFine - Matrix of variables on the fine grid.
   * \param[in] geoCoarse - Coarse grid.
   * \param[in] varsCoarse - Matrix of variables interpolated to the coarse grid.
   */
  inline static void MultigridRestriction(const CGeometry& geoFine, const su2activematrix& varsFine,
                                          const CGeometry& geoCoarse, su2activematrix& varsCoarse) {
    SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse.GetnPointDomain(), omp_get_num_threads()))
    for (auto iPointCoarse = 0ul; iPointCoarse < geoCoarse.GetnPointDomain(); ++iPointCoarse) {

      for (auto iVar = 0ul; iVar < varsCoarse.cols(); iVar++) {
        varsCoarse(iPointCoarse, iVar) = 0.0;
      }
      const su2double scale = 1 / geoCoarse.nodes->GetVolume(iPointCoarse);

      for (auto iChildren = 0ul; iChildren < geoCoarse.nodes->GetnChildrenCV(iPointCoarse); ++iChildren) {
        const auto iPointFine = geoCoarse.nodes->GetChildrenCV(iPointCoarse, iChildren);
        const su2double w = geoFine.nodes->GetVolume(iPointFine) * scale;
        for (auto iVar = 0ul; iVar < varsCoarse.cols(); ++iVar) {
          varsCoarse(iPointCoarse, iVar) += w * varsFine(iPointFine, iVar);
        }
      }
    }
    END_SU2_OMP_FOR
  }

inline void CustomSourceResidual(CGeometry *geometry, CSolver **solverContainer,
                                 CNumerics **numericsContainer, CConfig *config, unsigned short iMesh) {

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(roundUpDiv(nPointDomain,2*omp_get_max_threads()))
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    /*--- Get control volume size. ---*/
    su2double volume = geometry->nodes->GetVolume(iPoint);
    /*--- Compute the residual for this control volume and subtract. ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      linSysRes(iPoint,iVar) -= baseNodes->GetUserDefinedSource()(iPoint, iVar) * volume;
    }
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();
}

protected:
  /*!
   * \brief Allocate the memory for the verification solution, if necessary.
   * \param[in] nDim   - Number of dimensions of the problem.
   * \param[in] nVar   - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetVerificationSolution(unsigned short nDim,
                               unsigned short nVar,
                               CConfig        *config);

  /*!
   * \brief "Add" residual at (iPoint,iVar) to residual variables local to the thread.
   *  \param[in] iPoint - Point index.
   *  \param[in] iVar - Variable index.
   *  \param[in] res - Residual at (iPoint,iVar), e.g. LinSysRes(iPoint,iVar)
   *  \param[in,out] resRMS - increases by pow(Residual, 2)
   *  \param[in,out] resMax - increases to max(resMax, Residual)
   *  \param[in,out] idxMax - changes when resMax increases
   */
  static inline void ResidualReductionsPerThread(unsigned long iPoint, unsigned short iVar, su2double res, su2double* resRMS, su2double* resMax,
                                                  unsigned long* idxMax) {
    res = fabs(res);
    resRMS[iVar] += res * res;
    if (res > resMax[iVar]) {
      resMax[iVar] = res;
      idxMax[iVar] = iPoint;
    }
  }

  /*!
   * \brief "Add" local residual variables of all threads to compute global residual variables.
   */
  inline void ResidualReductionsFromAllThreads(const CGeometry* geometry, const CConfig* config, const su2double* resRMS, const su2double* resMax,
                                                const unsigned long* idxMax){
    SetResToZero();

    SU2_OMP_CRITICAL
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      residualRMS[iVar] += resRMS[iVar];
      AddResMax(iVar, resMax[iVar], geometry->nodes->GetGlobalIndex(idxMax[iVar]), geometry->nodes->GetCoord(idxMax[iVar]));
    }
    END_SU2_OMP_CRITICAL
    SU2_OMP_BARRIER

    /*--- Compute the root mean square residual ---*/
    SetResidualRMS(geometry, config);
  }

  /*!
   * \brief Set the RMS and MAX residual to zero.
   */
  inline void SetResToZero() {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      for (auto& r : residualRMS) r = 0;
      for (auto& r : residualMax) r = 0;
      for (auto& p : pointMax) p = 0;
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*!
   * \brief Adds the maximal residual, this is useful for the convergence history.
   * \param[in] var - Index of the variable.
   * \param[in] valResidual - Value of the residual to store in the position <i>val_var</i>.
   * \param[in] point - Value of the point index for the max residual.
   * \param[in] coord - Location (x, y, z) of the max residual point.
   */
  inline void AddResMax(unsigned short var,
                         su2double valResidual,
                         unsigned long point,
                         const su2double* coord) {
    if (valResidual > residualMax[var]) {
      residualMax[var] = valResidual;
      pointMax[var] = point;
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        pointMaxCoord[var][iDim] = coord[iDim];
    }
  }

  /*!
   * \brief Adds the maximal residual for BGS subiterations.
   * \param[in] var - Index of the variable.
   * \param[in] valResidual - Value of the residual to store in the position <i>val_var</i>.
   * \param[in] point - Value of the point index for the max residual.
   * \param[in] coord - Location (x, y, z) of the max residual point.
   */
  inline void AddResMaxBGS(unsigned short var,
                             su2double valResidual,
                             unsigned long point,
                             const su2double* coord) {
    if (valResidual > residualMaxBGS[var]) {
    residualMaxBGS[var] = valResidual;
    pointMaxBGS[var] = point;
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      pointMaxCoordBGS[var][iDim] = coord[iDim];
    }
  }

};
