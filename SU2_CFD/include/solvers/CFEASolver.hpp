/*!
 * \file CFEASolver.hpp
 * \brief Finite element solver for elasticity problems.
 * \author R. Sanchez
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

#include "CFEASolverBase.hpp"

/*!
 * \class CFEASolver
 * \ingroup Elasticity_Equations
 * \brief Main class for defining a FEM solver for elastic structural problems.
 * \author R. Sanchez.
 */
class CFEASolver : public CFEASolverBase {
protected:

  unsigned long omp_chunk_size;     /*!< \brief Chunk size used in light point loops. */

  su2double totalCFEA;             /*!< \brief Total FEA coefficient for all the boundaries. */

  unsigned short *iElemIDe = nullptr; /*!< \brief For DE cases, ID of the region considered for each iElem. */

  su2double aDt[9];                /*!< \brief Time integration constants. */

  su2double convCheck[3];          /*!< \brief Current values for convergence check: UTOL, RTOL, ETOL. */
  su2double fsiConv[2];            /*!< \brief Values to check the convergence of the FSI problem. */

  unsigned long idxIncrement = 0;   /*!< \brief Index of the current load increment */
  su2double loadIncrement = 1.0;    /*!< \brief Coefficient that determines the amount of load which is applied. */

  su2double wAitkenDyn;            /*!< \brief Aitken's dynamic coefficient. */
  su2double wAitkenDynTn1;        /*!< \brief Aitken's dynamic coefficient in the previous iteration. */

  su2double penaltyValue;           /*!< \brief Penalty value to maintain total stiffness constant. */

  su2double totalOFRefGeom;        /*!< \brief Total Objective Function: Reference Geometry. */
  su2double totalOFRefNode;        /*!< \brief Total Objective Function: Reference Node. */
  su2double totalOFVolFrac;        /*!< \brief Total Objective Function: Volume fraction (topology optimization). */
  su2double totalOFDiscreteness;   /*!< \brief Total Objective Function: Discreteness (topology optimization). */
  su2double totalOFCompliance;     /*!< \brief Total Objective Function: Compliance (topology optimization). */
  su2double totalOFStressPenalty;  /*!< \brief Total Objective Function: Stress penalty. */

  su2double globalOFRefGeom;       /*!< \brief Global Objective Function (added over time steps): Reference Geometry. */
  su2double globalOFRefNode;       /*!< \brief Global Objective Function (added over time steps): Reference Node. */

  su2double totalForwardGradient;  /*!< \brief Vector of the total forward gradient. */

  su2double forceCoeff;             /*!< \brief Load transfer coefficient . */
  su2double relaxCoeff;             /*!< \brief Relaxation coefficient . */
  su2double fsiResidual;           /*!< \brief FSI residual. */

  CSysVector<su2double> timeResAux;  /*!< \brief Auxiliary vector for adding mass and damping contributions to the residual. */
  CSysVector<su2double> timeRes;      /*!< \brief Vector for adding mass and damping contributions to the residual */
  CSysVector<su2double> linSysReact;  /*!< \brief Vector to store the residual before applying the BCs */

#ifndef CODI_FORWARD_TYPE
  CSysMatrix<su2mixedfloat> massMatrix;   /*!< \brief Sparse structure for storing the mass matrix. */
#else
  CSysMatrix<su2double> massMatrix;
#endif

  CProperty** elementProperties = nullptr; /*!< \brief Vector which stores the properties of each element */

#ifdef HAVE_OMP
  vector<GridColor<> > elemColoring;   /*!< \brief Element colors. */
  bool lockStrategy = false;           /*!< \brief Whether to use an OpenMP lock to guard updates of the Jacobian. */
  vector<omp_lock_t> updateLocks;      /*!< \brief Locks that may be used to protect accesses to CSysMatrix/Vector in element loops. */
#else
  array<DummyGridColor<>,1> elemColoring;      /*--- Behaves like a normal integer type. ---*/
  static constexpr bool lockStrategy = false;  // NOLINT(readability-identifier-naming): never needed for MPI-only
  DummyVectorOfLocks updateLocks;
#endif

  bool elementBased;          /*!< \brief Bool to determine if an element-based file is used. */
  bool topolFilterApplied;   /*!< \brief True if density filtering has been performed. */
  bool initialCalc = true;    /*!< \brief Becomes false after first call to Preprocessing. */
  bool bodyForces = false;    /*!< \brief Whether any body force is active. */

  /*!
   * \brief Pointer to the heat solver nodes to access temperature for coupled simulations.
   */
  const CVariable* heatNodes = nullptr;

  /*!
   * \brief The highest level in the variable hierarchy this solver can safely use,
   * CVariable is the common denominator between the FEA and Mesh deformation variables.
   */
  CVariable* nodes = nullptr;

  /*!
   * \brief Return nodes to allow CSolver::base_nodes to be set.
   */
  inline CVariable* GetBaseClassPointerToNodes() override { return nodes; }

  /*!
   * \brief Get the element container index and number of nodes of a given VTK type.
   * \param[in] vtkType - Type of element.
   * \param[out] elKind - Element container index.
   * \param[out] nNodes - Number of nodes.
   */
  static void GetElemKindAndNumNodes(unsigned short vtkType, int& elKind, unsigned short& nNodes) {
    switch (vtkType) {
      case TRIANGLE:      nNodes = 3; elKind = EL_TRIA;  break;
      case QUADRILATERAL: nNodes = 4; elKind = EL_QUAD;  break;
      case TETRAHEDRON:   nNodes = 4; elKind = EL_TETRA; break;
      case PYRAMID:       nNodes = 5; elKind = EL_PYRAM; break;
      case PRISM:         nNodes = 6; elKind = EL_PRISM; break;
      case HEXAHEDRON:    nNodes = 8; elKind = EL_HEXA;  break;
      default: assert(false); nNodes = 0; elKind = -(1<<30); break;
    }
  }

  /*!
   * \brief Actions required to initialize the supporting variables for hybrid parallel execution.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void HybridParallelInitialization(CGeometry* geometry);

  /*!
   * \brief Set container of element properties.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetElementProperties(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Set a reference geometry for .
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetReferenceGeometry(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Set a reference geometry for prestretched conditions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetPrestretch(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Mitigation for an issue with Dirichlet boundary conditions and MPI,
   * some ranks do not get enough of the markers to cover their halo points.
   * This breaks the symmetry of the global matrix as columns are not fully eliminated.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] markers - List of essential BC markers.
   */
  void SetVertexEliminationSchedule(CGeometry *geometry, const vector<unsigned short>& markers);

  /*!
   * \brief Compute constants for time integration.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeIntegrationConstants(const CConfig *config);

  /*!
   * \brief Write the forward mode gradient to file.
   * \param[in] config - Definition of the particular problem.
   * \param[in] newFile - If true, start file from scratch, else append values.
   * \param[in] fun - Value of the objective function.
   * \param[in] funAvg - Time-averaged value of the objective function.
   * \param[in] der - Value of the derivative.
   * \param[in] derAvg - Time-averaged value of the derivative.
   */
  void OutputForwardModeGradient(const CConfig *config,
                                 bool newFile,
                                 su2double fun,
                                 su2double funAvg,
                                 su2double der,
                                 su2double derAvg) const;

  /*!
   * \brief Compute the objective function for a reference geometry
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeOFRefGeom(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the objective function for a reference node
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeOFRefNode(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the objective function for a volume fraction
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeOFVolFrac(CGeometry *geometry, const CConfig *config);

  /*!
   * \brief Compute the compliance objective function
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeOFCompliance(CGeometry *geometry, const CConfig *config);

public:
  /*!
   * \brief Constructor of the class.
   */
  CFEASolver(LinearSolverMode meshDeformMode = LinearSolverMode::STANDARD);

  /*!
   * \overload
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEASolver(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CFEASolver(void) override;

  /*!
   * \brief Set residuals to zero.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void Preprocessing(CGeometry *geometry,
                     CSolver **solverContainer,
                     CConfig *config,
                     CNumerics **numerics,
                     unsigned short iMesh,
                     unsigned long iteration,
                     unsigned short runTimeEqSystem,
                     bool output) override;

  /*!
   * \brief Set the initial condition for the FEM structural problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] ExtIter - External iteration.
   */
  void SetInitialCondition(CGeometry **geometry,
                           CSolver ***solverContainer,
                           CConfig *config,
                           unsigned long timeIter) override;

  /*!
   * \brief Get the value of the reference coordinate to set on the element structure.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] indexNode - Index of the node.
   * \param[in] iDim - Dimension required.
   */
  inline virtual su2double GetValCoord(const CGeometry *geometry,
                                        unsigned long indexNode,
                                        unsigned short iDim) const {
    return geometry->nodes->GetCoord(indexNode, iDim);
  }

  /*!
   * \brief Compute the stiffness matrix of the problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeStiffMatrix(CGeometry *geometry,
                           CNumerics **numerics,
                           const CConfig *config) final;

  /*!
   * \brief Compute the stiffness matrix of the problem and the nodal stress terms at the same time.
   * \note This is more efficient for full Newton Raphson.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeStiffMatrixNodalStressRes(CGeometry *geometry,
                                          CNumerics **numerics,
                                          const CConfig *config) final;

  /*!
   * \brief Compute the mass matrix of the problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeMassMatrix(const CGeometry *geometry,
                          CNumerics **numerics,
                          const CConfig *config) final;

  /*!
   * \brief Compute the mass residual of the problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeMassRes(const CGeometry *geometry,
                       CNumerics **numerics,
                       const CConfig *config) final;

  /*!
   * \brief Compute the nodal stress terms and add them to the residual.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeNodalStressRes(CGeometry *geometry,
                              CNumerics **numerics,
                              const CConfig *config) final;

  /*!
   * \brief Compute the stress at the nodes for output purposes.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeNodalStress(CGeometry *geometry,
                           CNumerics **numerics,
                           const CConfig *config);

  /*!
   * \brief Compute the inertial loads.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeBodyForces(CGeometry *geometry,
                            CNumerics **numerics,
                            const CConfig *config) final;

  /*!
   * \brief Clamped boundary conditions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCClamped(CGeometry *geometry,
                  const CConfig *config,
                  unsigned short marker) final;

  /*!
   * \brief Enforce the solution to be 0 in the clamped nodes - Avoids accumulation of numerical error.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCClampedPost(CGeometry *geometry,
                       const CConfig *config,
                       unsigned short marker) final;

  /*!
   * \brief Symmetry boundary conditions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCSymPlane(CGeometry *geometry,
                    const CConfig *config,
                    unsigned short marker) final;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCDispDir(CGeometry *geometry,
                  const CConfig *config,
                  unsigned short marker) final;

  /*!
   * \brief Impose a load boundary condition normal to the boundary.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCNormalLoad(CGeometry *geometry,
                      const CConfig *config,
                      unsigned short marker) final;

  /*!
   * \brief Impose a load boundary condition in cartesian coordinates.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCDirLoad(CGeometry *geometry,
                   const CConfig *config,
                   unsigned short marker) final;

  /*!
   * \brief Impose a sine-wave load boundary condition in cartesian coordinates.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCSineLoad(CGeometry *geometry,
                           const CConfig *config,
                           unsigned short marker) final { }

  /*!
   * \brief Impose a damping load.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCDamper(CGeometry *geometry,
                 const CConfig *config,
                 unsigned short marker) final;

  /*!
   * \brief Iterate using an implicit Newmark solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Numerical methods.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitNewmarkIteration(const CGeometry *geometry,
                                 CNumerics **numerics,
                                 const CConfig *config) final;

  /*!
   * \brief Update the solution using an implicit Newmark solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitNewmarkUpdate(const CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitNewmarkRelaxation(const CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Iterate using an implicit Generalized Alpha solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Numerical methods.
   * \param[in] config - Definition of the particular problem.
   */
  void GeneralizedAlphaIteration(const CGeometry *geometry,
                                  CNumerics **numerics,
                                  const CConfig *config) final;

  /*!
   * \brief Update the solution using an implicit Generalized Alpha solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void GeneralizedAlphaUpdateDisp(const CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Update the solution using an implicit Generalized Alpha solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void GeneralizedAlphaUpdateSolution(const CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Update the solution using an implicit Generalized Alpha solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void GeneralizedAlphaUpdateLoads(const CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Postprocessing.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] numerics - Implementation of numerical method.
   * \param[in] ofCompMode - Mode to compute just the objective function.
   */
  void Postprocessing(CGeometry *geometry, CConfig *config, CNumerics **numerics, bool ofCompMode) final;

  /*!
   * \brief Routine to solve the Jacobian-Residual linearized system.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void SolveSystem(CGeometry *geometry, CConfig *config) final;

  /*!
   * \brief Get the residual for FEM structural analysis.
   * \param[in] var - Index of the variable.
   * \return Value of the residual for the variable in the position <i>val_var</i>.
   */
  inline su2double GetResFEM(unsigned short var) const final { return convCheck[var]; }

  /*!
   * \brief Provide the maximum Von Mises Stress for structural analysis.
   */
  inline su2double GetTotalCFEA(void) const final { return totalCFEA; }

  /*!
   * \brief Retrieve the value of the objective function for a reference geometry
   */
  inline su2double GetTotalOFRefGeom(void) const final { return totalOFRefGeom; }

  /*!
   * \brief Retrieve the value of the objective function for a reference node
   */
  inline su2double GetTotalOFRefNode(void) const final { return totalOFRefNode; }

  /*!
   * \brief Retrieve the value of the volume fraction objective function
   */
  inline su2double GetTotalOFVolFrac(void) const final { return totalOFVolFrac; }

  /*!
   * \brief Retrieve the value of the discreteness objective function
   */
  inline su2double GetTotalOFDiscreteness(void) const final { return totalOFDiscreteness; }

  /*!
   * \brief Retrieve the value of the structural compliance objective function
   */
  inline su2double GetTotalOFCompliance(void) const final { return totalOFCompliance; }

  /*!
   * \brief Retrieve the value of the stress penalty objective function
   */
  inline su2double GetTotalOFStressPenalty(void) const final { return totalOFStressPenalty; }

  /*!
   * \brief Compute the objective function.
   * \param[in] config - Definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  void EvaluateObjFunc(const CConfig *config, CSolver** solver) final {
    totalComboObj = 0.0;
    switch (config->GetKindObjFunc()) {
      case REFERENCE_GEOMETRY:
        totalComboObj = GetTotalOFRefGeom();
        break;
      case REFERENCE_NODE:
        totalComboObj = GetTotalOFRefNode();
        break;
      case TOPOL_COMPLIANCE:
        totalComboObj = GetTotalOFCompliance();
        break;
      case VOLUME_FRACTION:
        totalComboObj = GetTotalOFVolFrac();
        break;
      case TOPOL_DISCRETENESS:
        totalComboObj = GetTotalOFDiscreteness();
        break;
      case STRESS_PENALTY:
        totalComboObj = GetTotalOFStressPenalty();
        break;
      case CUSTOM_OBJFUNC:
        totalComboObj = totalCustomObjFunc;
        break;
    }
    if (config->GetWeaklyCoupledHeat()) {
      solver[HEAT_SOL]->EvaluateObjFunc(config, solver);
      totalComboObj += solver[HEAT_SOL]->GetTotalComboObj();
    }
  }

  /*!
   * \brief Determines whether there is an element-based file or not.
   * \return Bool that defines whether the solution has an element-based file or not
   */
  inline bool IsElementBased(void) const final { return elementBased; }

  /*!
   * \brief Set the value of the FEA coefficient.
   * \param[in] cfea - Value of the FEA coefficient.
   */
  inline void SetTotalCFEA(su2double cfea) final { totalCFEA = cfea; }

  /*!
   * \brief Set the value of the objective function for a reference geometry.
   * \param[in] ofrefgeom - Value of the objective function for a reference geometry.
   */
  inline void SetTotalOFRefGeom(su2double ofrefgeom) final { totalOFRefGeom = ofrefgeom; }

  /*!
   * \brief Set the value of the objective function for a reference node.
   * \param[in] ofrefnode - Value of the objective function for a reference node.
   */
  inline void SetTotalOFRefNode(su2double ofrefnode) final { totalOFRefNode = ofrefnode; }

  /*!
   * \brief Set the value of the force coefficient history for the history file.
   * \param[in] iBGS - Number of BGS iteration.
   * \param[in] forcecoeff - Value of the force coefficient.
   */
  inline void SetForceCoeff(su2double forcecoeff) final { forceCoeff = forcecoeff; }

  /*!
   * \brief Set the value of the FSI residual for the history file.
   * \param[in] iBGS - Number of BGS iteration.
   * \param[in] valFSIResidual - Value of the residual.
   */
  inline void SetFSIResidual(su2double valFSIResidual) final { fsiResidual = valFSIResidual; }

  /*!
   * \brief Set the value of the FSI relaxation factor.
   * \param[in] iBGS - Number of BGS iteration.
   * \param[in] relaxcoeff - Value of the relaxation factor.
   */
  inline void SetRelaxCoeff(su2double relaxcoeff) final { relaxCoeff = relaxcoeff; }

  /*!
   * \brief Get the value of the force coefficient history for the history file.
   * \param[out] val_forcecoeff_history - Value of the force coefficient.
   */
  inline su2double GetForceCoeff(void) const final { return forceCoeff; }

  /*!
   * \brief Get the value of the relaxation coefficient history for the history file.
   * \param[out] val_relaxcoeff_history - Value of the relaxation coefficient.
   */
  inline su2double GetRelaxCoeff(void) const final { return relaxCoeff; }

  /*!
   * \brief Get the value of the FSI residual for the history file.
   * \param[out] val_FSI_residual - Value of the residual.
   */
  inline su2double GetFSIResidual(void) const final { return fsiResidual; }

  /*!
   * \brief Predictor for structural displacements based on previous iterations
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Configuration of the problem.
   */
  void PredictStructDisplacement(CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Computation of Aitken's coefficient.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iOuterIter - Current outer iteration.
   */
  void ComputeAitkenCoefficient(CGeometry *geometry,
                                 const CConfig *config,
                                 unsigned long iOuterIter) final;

  /*!
   * \brief Aitken's relaxation of the solution.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetAitkenRelaxation(CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Compute the penalty due to the stiffness increase
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void StiffnessPenalty(CGeometry *geometry,
                         CNumerics **numericsContainer,
                         CConfig *config);

  /*!
   * \brief Get the value of the FSI convergence.
   * \param[in] Set value of interest: 0 - Initial value, 1 - Current value.
   */
  inline void SetFSIConvValue(unsigned short index, su2double criteria) final { fsiConv[index] = criteria; }

  /*!
   * \brief Get the value of the FSI convergence.
   * \param[in]  Value of interest: 0 - Initial value, 1 - Current value.
   * \return Values to compare
   */
  inline su2double GetFSIConvValue(unsigned short index) const final { return fsiConv[index]; }

  /*!
   * \brief Store the value of the last Aitken relaxation factor in the current time step.
   */
  inline void SetWAitkenDynTn1() final { wAitkenDynTn1 = wAitkenDyn; }

  /*!
   * \brief Set the value of the load increment for nonlinear structural analysis
   * \param[in] Value of the coefficient
   */
  inline void SetLoadIncrement(unsigned long iInc, su2double loadInc) final {
    idxIncrement = iInc;
    loadIncrement = loadInc;
  }

  /*!
   * \brief Get the value of the load increment for nonlinear structural analysis
   * \param[in] Value of the coefficient
   */
  inline su2double GetLoadIncrement(void) const final { return loadIncrement; }

  /*!
   * \brief Retrieve the iDe index for DE computations
   * \param[in] iElem - element parameter.
   * \param[out] iElem_iDe - ID of the Dielectric Elastomer region.
   */
  inline unsigned short GetIElemIDe(unsigned long iElem) const final { return iElemIDe[iElem]; }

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
                   bool updateGeo) override;

  /*!
   * \brief Get multiplier for loads.
   * \param[in] currentTime - Current time step.
   * \param[in] config - Definition of the particular problem.
   */
  su2double ComputeLoadCoefficient(su2double currentTime,
                                    su2double rampTime,
                                    const CConfig *config) final;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] reset - Not used by this class ATM.
   */
  void RegisterVariables(CGeometry *geometry,
                         CConfig *config,
                         bool reset) override;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void ExtractAdjointVariables(CGeometry *geometry, CConfig *config) override;

  /*!
   * \brief Filter the density field for topology optimization applications
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void FilterElementDensities(CGeometry *geometry, const CConfig *config);

};
