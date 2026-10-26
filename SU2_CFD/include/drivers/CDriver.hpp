/*!
 * \file CDriver.hpp
 * \brief Headers of the main subroutines for driving single or multi-zone problems.
 *        The subroutines and functions are in the <i>driver_structure.cpp</i> file.
 * \author T. Economon, H. Kline, R. Sanchez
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

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../../Common/include/parallelization/mpi_structure.hpp"
#include "../integration/CIntegration.hpp"
#include "../interfaces/CInterface.hpp"
#include "../solvers/CSolver.hpp"
#include "CDriverBase.hpp"

using namespace std;

class CInterpolator;
class CIteration;
class COutput;

/*!
 * \class CDriver
 * \ingroup Drivers
 * \brief Parent class for driving an iteration of a single or multi-zone problem.
 * \author T. Economon
 */

class CDriver : public CDriverBase {
 protected:
  su2double
      usedTimeOutput; /*!< \brief Elapsed time between Start and Stop point of the timer for tracking output phase.*/

  su2double bandwidthSum =
      0.0;                    /*!< \brief Aggregate value of the bandwidth for writing restarts (to be average later).*/
  unsigned long iterCount,    /*!< \brief Iteration count stored for performance benchmarking.*/
      outputCount;            /*!< \brief Output count stored for performance benchmarking.*/
  unsigned long doFsPerPoint; /*!< \brief Number of unknowns at each vertex, i.e., number of equations solved. */
  su2double mpoints; /*!< \brief Total number of grid points in millions in the calculation (including ghost points).*/
  su2double
      mpointsDomain; /*!< \brief Total number of grid points in millions in the calculation (excluding ghost points).*/
  su2double mdoFs;   /*!< \brief Total number of DOFs in millions in the calculation (including ghost points).*/
  su2double mdoFsDomain; /*!< \brief Total number of DOFs in millions in the calculation (excluding ghost points).*/

  bool stopCalc,   /*!< \brief Stop computation flag.*/
      mixingplane, /*!< \brief mixing-plane simulation flag.*/
      fsi,         /*!< \brief FSI simulation flag.*/
      femSolver;  /*!< \brief FEM fluid solver simulation flag. */

  CFreeFormDefBox*** ffdBox;            /*!< \brief FFD FFDBoxes of the problem. */

  CIteration*** iterationContainer;      /*!< \brief Container vector with all the iteration methods. */
  CIntegration**** integrationContainer; /*!< \brief Container vector with all the integration methods. */
  vector<vector<unique_ptr<CInterpolator>>>
      interpolatorContainer; /*!< \brief Definition of the interpolation method between non-matching discretizations of
                                 the interface. */
  CInterface*** interfaceContainer; /*!< \brief Definition of the interface of information and physics. */
  unsigned short** interfaceTypes;  /*!< \brief Type of coupling between the distinct (physical) zones. */
  bool dryRun;                      /*!< \brief Flag if SU2_CFD was started as dry-run via "SU2_CFD -d <config>.cfg" */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] confFile - Configuration file name.
   * \param[in] valNZone - Total number of zones.
   * \param[in] mpiCommunicator - MPI communicator for SU2.
   * \param[in] dummyGeo - Dummy geometric definition of the problem.
   */
  CDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator, bool dummyGeo);

  /*!
   * \brief Destructor of the class.
   */
  ~CDriver(void) override;

  /*!
   * \brief A virtual member.
   */
  void Run() override{};

 protected:
  /*!
   * \brief Initialize containers.
   */
  void InitializeContainers();

  /*!
   * \brief Read in the config and mesh files.
   * \param[in] config - Definition of the particular problem.
   * \param[in] driverConfig - Definition of the driver configuration.
   */
  void PreprocessInput(CConfig**& config, CConfig*& driverConfig);

  /*!
   * \brief Construction of the edge-based data structure and the multi-grid structure.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] dummy - Definition of the dummy driver.
   */
  void InitializeGeometry(CConfig* config, CGeometry**& geometry, bool dummy);

  /*!
   * \brief Do the geometrical preprocessing for the DG FEM solver.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void InitializeGeometryDGFEM(CConfig* config, CGeometry**& geometry);

  /*!
   * \brief InitializeGeometryFVM
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void InitializeGeometryFVM(CConfig* config, CGeometry**& geometry);

  /*!
   * \brief Definition of the physics iteration class or within a single zone.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iteration - Pointer to the iteration container to be instantiated.
   */
  void PreprocessIteration(CConfig* config, CIteration*& iteration) const;

  /*!
   * \brief Definition and allocation of all solution classes.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  void InitializeSolver(CConfig* config, CGeometry** geometry, CSolver***& solver);

  /*!
   * \brief Preprocess the inlets via file input for all solvers.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void PreprocessInlet(CSolver*** solver, CGeometry** geometry, CConfig* config) const;

  /*!
   * \brief Restart of the solvers from the restart files.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] updateGeo - Boolean to indicate if geometry should be updated.
   */
  void RestartSolver(CSolver*** solver, CGeometry** geometry, CConfig* config, bool updateGeo);

  /*!
   * \brief Definition and allocation of all solution classes.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] valIInst - Current solver instance.
   */
  void FinalizeSolver(CSolver**** solver, CGeometry** geometry, CConfig* config, unsigned short valIInst);

  /*!
   * \brief Definition and allocation of all integration classes.
   * \param[in] config - Definition of the particular problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] integration - Container vector with all the integration methods.
   */
  void InitializeIntegration(CConfig* config, CSolver** solver, CIntegration**& integration) const;

  /*!
   * \brief Definition and allocation of all integration classes.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] valIInst - Current solver instance.
   */
  void FinalizeIntegration(CIntegration*** integration, CGeometry** geometry, CConfig* config,
                                  unsigned short valIInst);

  /*!
   * \brief Definition and allocation of all interface classes.
   * \param[in] config - Definition of the particular problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] interfaceTypes - Type of coupling between the distinct (physical) zones.
   * \param[in] interface - Class defining the physical transfer of information.
   * \param[in] interpolation -  Object defining the interpolation.
   */
  void InitializeInterface(CConfig** config, CSolver***** solver, CGeometry**** geometry,
                              unsigned short** interfaceTypes, CInterface*** interface,
                              vector<vector<unique_ptr<CInterpolator>>>& interpolation);

  /*!
   * \brief Definition and allocation of all solver classes.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   */
  void InitializeNumerics(CConfig* config, CGeometry** geometry, CSolver*** solver, CNumerics****& numerics) const;

  /*!
   * \brief Helper to instantiate turbulence numerics specialized for different flow solvers.
   */
  template <class FlowIndices>
  void InstantiateTurbulentNumerics(unsigned short nVarTurb, int offset, const CConfig* config,
                                    const CSolver* turbSolver, CNumerics****& numerics) const;

  /*!
   * \brief Helper to instantiate transition numerics specialized for different flow solvers.
   */
  template <class FlowIndices>
  void InstantiateTransitionNumerics(unsigned short nVarTrans, int offset, const CConfig* config,
                                     const CSolver* transSolver, CNumerics****& numerics) const;
  /*!
   * \brief Helper to instantiate species transport numerics specialized for different flow solvers.
   */
  template <class FlowIndices>
  void InstantiateSpeciesNumerics(unsigned short nVarSpecies, int offset, const CConfig* config,
                                  const CSolver* speciesSolver, CNumerics****& numerics) const;

  /*!
   * \brief Definition and allocation of all solver classes.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] valIInst - Current solver instance.
   */
  void FinalizeNumerics(CNumerics***** numerics, CSolver*** solver, CGeometry** geometry, CConfig* config,
                               unsigned short valIInst);

  /*!
   * \brief GridMovement_Preprocessing
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] iteration - Container vector with all the iteration methods.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   */
  void PreprocessDynamicMesh(CConfig* config, CGeometry** geometry, CSolver*** solver, CIteration* iteration,
                                 CVolumetricMovement*& gridMovement, CSurfaceMovement*& surfaceMovement) const;

  /*!
   * \brief Initialize Python interface functionalities. When using multigrid,
   * it is important to call this after modifying custom boundary values.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  void PreprocessPythonInterface(CConfig** config, CGeometry**** geometry, CSolver***** solver);

  /*!
   * \brief Preprocess the output container.
   * \param[in] config - Definition of the particular problem.
   * \param[in] driverConfig - Definition of the driver configuration.
   * \param[in] outputContainer - Container vector with all the outputs.
   * \param[in] driverOutput - Definition of the driver output.
   */
  void PreprocessOutput(CConfig** config, CConfig* driverConfig, COutput**& outputContainer,
                            COutput*& driverOutput);

  /*!
   * \brief Initiate value for static mesh movement such as the gridVel for the ROTATING frame.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void PreprocessStaticMesh(const CConfig* config, CGeometry** geometry);

  /*!
   * \brief Initiate value for static mesh movement such as the gridVel for the ROTATING frame.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] interface - Class defining the physical transfer of information.
   * \param[in] iteration - Class defining the iteration strcuture.
   * \param[in] dummy - Definition of dummy driver
   */
  void PreprocessTurbomachinery(CConfig** config, CGeometry**** geometry, CSolver***** solver,
                                    CInterface*** interface, CIteration*** iteration, bool dummy);

  void PreprocessTurboVertex(CConfig** config, CGeometry**** geometry, CSolver***** solver,
                                    CInterface*** interface, CIteration*** iteration, bool dummy);

  /*!
   * \brief A virtual member.
   * \param[in] donorZone - zone in which the displacements will be predicted.
   * \param[in] targetZone - zone which receives the predicted displacements.
   */
  virtual void PredictDisplacements(unsigned short donorZone, unsigned short targetZone) {}

  /*!
   * \brief A virtual member.
   * \param[in] donorZone - zone in which the tractions will be predicted.
   * \param[in] targetZone - zone which receives the predicted traction.
   */
  virtual void PredictTractions(unsigned short donorZone, unsigned short targetZone) {}

  /*!
   * \brief A virtual member.
   * \param[in] donorZone - zone in which the displacements will be transferred.
   * \param[in] targetZone - zone which receives the tractions transferred.
   */
  virtual void TransferDisplacements(unsigned short donorZone, unsigned short targetZone) {}

  /*!
   * \brief A virtual member.
   * \param[in] donorZone - zone from which the tractions will be transferred.
   * \param[in] targetZone - zone which receives the tractions transferred.
   */
  virtual void TransferTractions(unsigned short donorZone, unsigned short targetZone) {}

  /*!
   * \brief A virtual member.
   * \param[in] donorZone - origin of the information.
   * \param[in] targetZone - destination of the information.
   * \param[in] iOuterIter - Fluid-Structure Interaction subiteration.
   */
  virtual void RelaxationDisplacements(unsigned short donorZone, unsigned short targetZone, unsigned long iOuterIter) {}

  /*!
   * \brief A virtual member.
   * \param[in] donorZone - origin of the information.
   * \param[in] targetZone - destination of the information.
   * \param[in] iOuterIter - Fluid-Structure Interaction subiteration.
   */
  virtual void RelaxationTractions(unsigned short donorZone, unsigned short targetZone, unsigned long iOuterIter) {}

  /*!
   * \brief Print out the direct residuals.
   * \param[in] kindRecording - Type of recording (full list in ENUM_RECORDING, option_structure.hpp)
   */
  void PrintDirectResidual(RECORDING kindRecording);

 public:
  /*!
   * \brief Set the solution of all solvers (adjoint or primal) in a zone.
   * \param[in] iZone - Index of the zone.
   * \param[in] adjoint - True to consider adjoint solvers instead of primal.
   * \param[in] solution - Solution object with interface (iPoint,iVar).
   * \tparam Old - If true set "old solutions" instead.
   */
  template <class Container, bool Old = false>
  void SetAllSolutions(unsigned short iZone, bool adjoint, const Container& solution) {
    const auto nPoint = geometryContainer[iZone][INST_0][MESH_0]->GetnPoint();
    for (auto iSol = 0u, offset = 0u; iSol < MAX_SOLS; ++iSol) {
      auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
      if (!solver || solver->GetAdjoint() != adjoint) continue;
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
        for (auto iVar = 0ul; iVar < solver->GetnVar(); ++iVar)
          if (!Old) {
            solver->GetNodes()->SetSolution(iPoint, iVar, solution(iPoint, offset + iVar));
          } else {
            solver->GetNodes()->SetSolutionOld(iPoint, iVar, solution(iPoint, offset + iVar));
          }
      offset += solver->GetnVar();
    }
  }

  /*!
   * \brief Set the "old solution" of all solvers (adjoint or primal) in a zone.
   */
  template <class Container>
  void SetAllSolutionsOld(unsigned short iZone, bool adjoint, const Container& solution) {
    SetAllSolutions<Container, true>(iZone, adjoint, solution);
  }

  /*!
   * \brief Get the solution of all solvers (adjoint or primal) in a zone.
   * \param[in] iZone - Index of the zone.
   * \param[in] adjoint - True to consider adjoint solvers instead of primal.
   * \param[out] solution - Solution object with interface (iPoint,iVar).
   */
  template <class Container>
  void GetAllSolutions(unsigned short iZone, bool adjoint, Container& solution) const {
    const auto nPoint = geometryContainer[iZone][INST_0][MESH_0]->GetnPoint();
    for (auto iSol = 0u, offset = 0u; iSol < MAX_SOLS; ++iSol) {
      auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
      if (!solver || solver->GetAdjoint() != adjoint) continue;
      const auto& sol = solver->GetNodes()->GetSolution();
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
        for (auto iVar = 0ul; iVar < solver->GetnVar(); ++iVar)
          solution(iPoint, offset + iVar) = SU2_TYPE::GetValue(sol(iPoint, iVar));
      offset += solver->GetnVar();
    }
  }

  /*!
   * \brief Sum the number of primal or adjoint variables for all solvers in a given zone.
   * \param[in] iZone - Index of the zone.
   * \param[in] adjoint - True to consider adjoint solvers instead of primal.
   * \return Total number of solution variables.
   */
  unsigned short GetTotalNumberOfVariables(unsigned short iZone, bool adjoint) const {
    unsigned short nVar = 0;
    for (auto iSol = 0u; iSol < MAX_SOLS; iSol++) {
      auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
      if (solver && (solver->GetAdjoint() == adjoint)) nVar += solver->GetnVar();
    }
    return nVar;
  }

  /*!
   * \brief Launch the computation for all zones and all physics.
   */
  virtual void StartSolver() {}

  /*!
   * \brief Deallocation routine
   */
  void Finalize() override;

  /*!
   * \brief Perform some pre-processing before an iteration of the physics.
   */
  virtual void Preprocess(unsigned long valTimeIter) {}

  /*!
   * \brief Monitor the computation.
   */
  virtual bool Monitor(unsigned long valTimeIter) { return false; }

  /*!
   * \brief Output the solution in solution file.
   */
  virtual void Output(unsigned long valTimeIter) {}

  /*!
   * \brief Perform a dynamic mesh deformation, including grid velocity computation and update of the multi-grid
   * structure.
   */
  virtual void DynamicMeshUpdate(unsigned long valTimeIter) {}

  /*!
   * \brief Update the dual-time solution.
   */
  virtual void Update() {}

  /*!
   * \brief Perform a mesh deformation as initial condition.
   */
  virtual void SetInitialMesh() {}

/// \addtogroup PySU2
/// \{

  /*!
   * \brief Process the boundary conditions and update the multi-grid structure.
   */
  void BoundaryConditionsUpdate();

  /*!
   * \brief Get the number of time iterations.
   * \return Number of time iterations.
   */
  unsigned long GetNumberTimeIter() const;

  /*!
   * \brief Get the current time iteration.
   * \return Current time iteration.
   */
  unsigned long GetTimeIter() const;

  /*!
   * \brief Get the unsteady time step.
   * \return Unsteady time step.
   */
  passivedouble GetUnsteadyTimeStep() const;

  /*!
   * \brief Get the name of the output file for the surface.
   * \return File name for the surface output.
   */
  string GetSurfaceFileName() const;

  /*!
   * \brief Set the position of the heat source.
   * \param[in] alpha - Angle of rotation respect to Z axis.
   * \param[in] posX - Position X.
   * \param[in] posY - Position Y.
   * \param[in] posZ - Position Z.
   */
  void SetHeatSourcePosition(passivedouble alpha, passivedouble posX, passivedouble posY, passivedouble posZ);

  /*!
   * \brief Set the direction of the inlet.
   * \param[in] iMarker - Marker index.
   * \param[in] alpha - Angle around z axis.
   */
  void SetInletAngle(unsigned short iMarker, passivedouble alpha);

  /*!
   * \brief Set the angle of attack of the farfield.
   * \param[in] alpha - Angle (degree).
   */
  void SetFarFieldAoA(passivedouble alpha);

  /*!
   * \brief Set the angle of sideslip of the farfield.
   * \param[in] beta - Angle (degree).
   */
  void SetFarFieldAoS(passivedouble beta);

  /*!
   * \brief Set the dynamic mesh translation rates.
   * \param[in] xDot - Value of translational velocity in x-direction.
   * \param[in] yDot - Value of translational velocity in y-direction.
   * \param[in] zDot - Value of translational velocity in z-direction.
   */
  void SetTranslationRate(passivedouble xDot, passivedouble yDot, passivedouble zDot);

  /*!
   * \brief Set the dynamic mesh rotation rates.
   * \param[in] rotX - Value of Angular velocity about x-axes.
   * \param[in] rotY - Value of Angular velocity about y-axes.
   * \param[in] rotZ - Value of Angular velocity about z-axes.
   */
  void SetRotationRate(passivedouble rotX, passivedouble rotY, passivedouble rotZ);

  /*!
   * \brief Set the moving wall marker rotation rates.
   * \param[in] iMaker - Index of moving wall marker.
   * \param[in] rotX - Value of Angular velocity about x-axes.
   * \param[in] rotY - Value of Angular velocity about y-axes.
   * \param[in] rotZ - Value of Angular velocity about z-axes.
   */
  void SetMarkerRotationRate(unsigned short iMarker, passivedouble rotX, passivedouble rotY, passivedouble rotZ);

  /*!
   * \brief Set the moving wall marker translation rates.
   * \param[in] iMaker - Index of moving wall marker.
   * \param[in] velX - Value of velocity along x-axis.
   * \param[in] velY - Value of velocity along y-axis.
   * \param[in] velZ - Value of velocity along z-axis.
   */
  void SetMarkerTranslationRate(unsigned short iMarker, passivedouble velX, passivedouble velY, passivedouble velZ);

  /*!
   * \brief Get the Freestream Density for nondimensionalization
   * \return Freestream Density
   */
  passivedouble GetDensityFreeStreamND() const;

  /*!
   * \brief Get the reference Body force for nondimensionalization
   * \return reference Body Force
   */
  passivedouble GetForceRef() const;


/// \}
};

/*!
 * \class CFluidDriver
 * \ingroup Drivers
 * \brief Class for driving an iteration of the physics within multiple zones.
 * \author T. Economon, G. Gori
 */
class CFluidDriver : public CDriver {
 protected:
  unsigned long maxIter;

  /*!
   * \brief Constructor of the class.
   * \param[in] confFile - Configuration file name.
   * \param[in] valNZone - Total number of zones.
   * \param[in] mpiCommunicator - MPI communicator for SU2.
   */
  CFluidDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator);

  /*!
   * \brief Transfer data among different zones (multiple zone).
   */
  void TransferData(unsigned short donorZone, unsigned short targetZone);

 public:
  /*!
   * \brief Destructor of the class.
   */
  ~CFluidDriver(void) override;

  /*!
   * \brief Launch the computation for all zones and all physics.
   */
  void StartSolver() override;

  /*!
   * \brief Run a single iteration of the physics within multiple zones.
   */
  void Run() override;

  /*!
   * \brief Update the dual-time solution within multiple zones.
   */
  void Update() override;

  /*!
   * \brief Output the solution in solution file.
   */
  void Output(unsigned long innerIter) override;

  /*!
   * \brief Monitor the computation.
   */
  bool Monitor(unsigned long extIter) override;

  /*!
   * \brief Perform some pre-processing before an iteration of the physics.
   */
  void Preprocess(unsigned long iter) override;

  /*!
   * \brief Perform a dynamic mesh deformation, included grid velocity computation and the update of the multi-grid
   * structure (multiple zone).
   */
  void DynamicMeshUpdate(unsigned long timeIter) override;
};

/*!
 * \class CHBDriver
 * \ingroup Drivers
 * \brief Class for driving an iteration of Harmonic Balance (HB) method problem using multiple time zones.
 * \author T. Economon
 */
class CHBDriver : public CFluidDriver {
 private:
  unsigned short nInstHB;
  su2double** d; /*!< \brief Harmonic Balance operator. */

  /*!
   * \brief Computation and storage of the Harmonic Balance method source terms.
   * \author T. Economon, K. Naik
   * \param[in] iZone - Current zone number.
   */
  void SetHarmonicBalance(unsigned short iZone);

  /*!
   * \brief Precondition Harmonic Balance source term for stability
   * \author J. Howison
   */
  void StabilizeHarmonicBalance();

  /*!
   * \brief Computation of the Harmonic Balance operator matrix for harmonic balance.
   * \author A. Rubino, S. Nimmagadda
   */
  void ComputeHBOperator();

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] confFile - Configuration file name.
   * \param[in] valNZone - Total number of zones.
   * \param[in] mpiCommunicator - MPI communicator for SU2.
   */
  CHBDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator);

  /*!
   * \brief Destructor of the class.
   */
  ~CHBDriver(void) override;

  /*!
   * \brief Run a single iteration of a Harmonic Balance problem.
   */
  void Run() override;

  /*!
   * \brief Update the solution for the Harmonic Balance.
   */
  void Update() override;
};
