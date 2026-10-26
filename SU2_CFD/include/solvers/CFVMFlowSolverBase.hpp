/*!
 * \file CFVMFlowSolverBase.hpp
 * \brief Base class template for all FVM flow solvers.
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

#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "CSolver.hpp"

class CNumericsSIMD;

template <class VariableType, EnumRegime FlowRegime>
class CFVMFlowSolverBase : public CSolver {
 private:
  static void RecursiveAssign() {}

  template<class U, class V, class... Ts>
  static void RecursiveAssign(U& d, const V& s, Ts&&... otherPairs) {
    d = s;
    RecursiveAssign(otherPairs...);
  }

 protected:
  /*!< \brief Object with indices of primitive variables. */
  const typename VariableType::template CIndices<unsigned short> primIdx;

  static constexpr size_t MAXNDIM = 3; /*!< \brief Max number of space dimensions, used in some static arrays. */
  static constexpr size_t MAXNVAR = VariableType::MAXNVAR; /*!< \brief Max number of variables, for static arrays. */

  static constexpr size_t OMP_MAX_SIZE = 512; /*!< \brief Max chunk size for light point loops. */
  static constexpr size_t OMP_MIN_SIZE = 32;  /*!< \brief Min chunk size for edge loops (max is color group size). */

  unsigned long omp_chunk_size; /*!< \brief Chunk size used in light point loops. */

  su2activevector edgeMassFluxes;  /*!< \brief Mass fluxes across each edge, for discretization of transported scalars. */

  /*!
   * \brief Utility to set the value of a member variables safely, and so that the new values are seen by all threads.
   * \param[in] lhsRhsPairs - Pairs of destination and source e.g. a,0,b,-1.
   */
  template<class... Ts>
  static void OmpMasterAssignBarrier(Ts&&... lhsRhsPairs) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(RecursiveAssign(lhsRhsPairs...);)
  }

  su2double machInf = 0.0;          /*!< \brief Mach number at the infinity. */
  su2double densityInf = 0.0;       /*!< \brief Density at the infinity. */
  su2double energyInf = 0.0;        /*!< \brief Energy at the infinity. */
  su2double temperatureInf = 0.0;   /*!< \brief Temperature at the infinity. */
  su2double enthalpyInf = 0.0;      /*!< \brief Enthalpy at the infinity. */
  su2double pressureInf = 0.0;      /*!< \brief Pressure at the infinity. */
  su2double* velocityInf = nullptr; /*!< \brief Flow Velocity vector at the infinity. */

  su2double viscosityInf; /*!< \brief Viscosity at the infinity. */
  su2double tkeInf;       /*!< \brief Turbulent kinetic energy at the infinity. */

  su2double strainMagMax; /*!< \brief Maximum Strain Rate magnitude. */
  su2double omegaMax;     /*!< \brief Maximum Omega. */

  su2double globalDeltaTime = 0.0, /*!< \brief Time-step for TIME_STEPPING time marching strategy. */
  globalDeltaUnstTimeND = 0.0;     /*!< \brief Unsteady time step for the dual time strategy. */

  unsigned long errorCounter = 0;    /*!< \brief Counter for number of un-physical states. */

  /*!
   * \brief Auxilary types to store common aero coefficients (avoids repeating oneself so much).
   */
  struct AeroCoeffsArray {
    su2double* cd = nullptr;     /*!< \brief Drag coefficient. */
    su2double* cl = nullptr;     /*!< \brief Lift coefficient. */
    su2double* csf = nullptr;    /*!< \brief Sideforce coefficient. */
    su2double* cEff = nullptr;   /*!< \brief Efficiency (Cl/Cd). */
    su2double* cFx = nullptr;    /*!< \brief x Force coefficient. */
    su2double* cFy = nullptr;    /*!< \brief y Force coefficient. */
    su2double* cFz = nullptr;    /*!< \brief z Force coefficient. */
    su2double* cMx = nullptr;    /*!< \brief x Moment coefficient. */
    su2double* cMy = nullptr;    /*!< \brief y Moment coefficient. */
    su2double* cMz = nullptr;    /*!< \brief z Moment coefficient. */
    su2double* coPx = nullptr;   /*!< \brief x Moment coefficient. */
    su2double* coPy = nullptr;   /*!< \brief y Moment coefficient. */
    su2double* coPz = nullptr;   /*!< \brief z Moment coefficient. */
    su2double* ct = nullptr;     /*!< \brief Thrust coefficient. */
    su2double* cq = nullptr;     /*!< \brief Torque coefficient. */
    su2double* cMerit = nullptr; /*!< \brief Rotor Figure of Merit. */
    int size = 0;               /*!< \brief Array size. */

    void Allocate(int valSize); /*!< \brief Allocates arrays. */

    /*!< \brief Sets all values to zero at a particular index. */
    void setZero(int i) {
      cd[i] = cl[i] = csf[i] = cEff[i] = 0.0;
      cFx[i] = cFy[i] = cFz[i] = cMx[i] = 0.0;
      cMy[i] = cMz[i] = coPx[i] = coPy[i] = 0.0;
      coPz[i] = ct[i] = cq[i] = cMerit[i] = 0.0;
    }

    /*!< \brief Sets all values to zero for all indices. */
    void setZero() {
      SU2_OMP_FOR_STAT(OMP_MIN_SIZE / 2)
      for (int i = 0; i < size; ++i) setZero(i);
      END_SU2_OMP_FOR
    }

    AeroCoeffsArray(int valSize = 0) : size(valSize) {
      if (valSize) Allocate(valSize);
    }

    ~AeroCoeffsArray();
  };

  /*!
   * \brief Scalar version of the coefficients type.
   */
  struct AeroCoeffs {
    su2double cd, cl, csf, cEff, cFx, cFy, cFz, cMx, cMy, cMz, coPx, coPy, coPz, ct, cq, cMerit;

    void setZero() {
      cd = cl = csf = cEff = cFx = cFy = cFz = cMx = cMy = cMz = coPx = coPy = coPz = ct = cq = cMerit = 0.0;
    }

    AeroCoeffs() { setZero(); }
  };

  AeroCoeffsArray invCoeff;        /*!< \brief Inviscid pressure contributions for each boundary. */
  AeroCoeffsArray surfaceInvCoeff; /*!< \brief Inviscid pressure contributions for each monitoring boundary. */
  AeroCoeffs allBoundInvCoeff;     /*!< \brief Total pressure contribution for all the boundaries. */

  AeroCoeffsArray mntCoeff;        /*!< \brief Inviscid momentum contributions for each boundary. */
  AeroCoeffsArray surfaceMntCoeff; /*!< \brief Inviscid momentum contributions for each monitoring boundary. */
  AeroCoeffs allBoundMntCoeff;     /*!< \brief Total momentum contribution for all the boundaries. */

  AeroCoeffsArray viscCoeff;        /*!< \brief Viscous contributions for each boundary. */
  AeroCoeffsArray surfaceViscCoeff; /*!< \brief Viscous contributions for each monitoring boundary. */
  AeroCoeffs allBoundViscCoeff;     /*!< \brief Total pressure contribution for all the boundaries. */

  AeroCoeffsArray surfaceCoeff; /*!< \brief Totals for each monitoring surface. */
  AeroCoeffs totalCoeff;        /*!< \brief Totals for all boundaries. */

  su2double aeroCoeffForceRef = 1.0;    /*!< \brief Reference force for aerodynamic coefficients. */
  su2double dynamicPressureRef = 1.0;   /*!< \brief Reference dynamic pressure. */

  su2double totalCpDiff = 0.0;         /*!< \brief Total Equivalent Area coefficient for all the boundaries. */
  su2double totalHeatFluxDiff = 0.0;   /*!< \brief Total Equivalent Area coefficient for all the boundaries. */
  su2double totalCEquivArea = 0.0;     /*!< \brief Total Equivalent Area coefficient for all the boundaries. */
  su2double totalMassFlowRate = 0.0;   /*!< \brief Total Mass Flow Rate on monitored boundaries. */
  su2double totalCNearFieldOF = 0.0;   /*!< \brief Total Near-Field Pressure coefficient for all the boundaries. */
  su2double totalHeat = 0.0;           /*!< \brief Total heat load for all the boundaries. */
  su2double totalMaxHeat = 0.0;        /*!< \brief Maximum heat flux on all boundaries. */
  su2double allBoundCNearFieldOFInv = 0.0; /*!< \brief Near-Field press coeff (inviscid) for all the boundaries. */
  vector<su2double> cNearFieldOFInv;    /*!< \brief Near field pressure (inviscid) for each boundary. */
  vector<su2double> surfaceHFVisc;     /*!< \brief Total (integrated) heat flux for each monitored surface. */
  vector<su2double> surfaceMaxHFVisc;  /*!< \brief Maximum heat flux for each monitored surface. */
  vector<su2double> hfVisc;             /*!< \brief Heat load (viscous contribution) for each boundary. */
  vector<su2double> maxHFVisc;          /*!< \brief Maximum heat flux (viscous contribution) for each boundary. */
  su2double allBoundHFVisc = 0.0;      /*!< \brief Heat load (viscous contribution) for all the boundaries. */
  su2double allBoundMaxHFVisc = 0.0;   /*!< \brief Maximum heat flux (viscous contribution) for all boundaries. */

  vector<vector<su2double> > inletPtotal;      /*!< \brief Value of the Total P. */
  vector<vector<su2double> > inletTtotal;      /*!< \brief Value of the Total T. */
  vector<su2activematrix> inletFlowDir;        /*!< \brief Value of the Flow Direction. */
  vector<vector<su2double> > heatFlux;          /*!< \brief Heat transfer coefficient for each boundary and vertex. */
  vector<vector<su2double> > heatFluxTarget;    /*!< \brief Heat transfer coefficient for each boundary and vertex. */
  vector<su2activematrix> characPrimVar;        /*!< \brief Value of the characteristic variables at each boundary. */
  vector<su2activematrix> cSkinFriction;        /*!< \brief Skin friction coefficient for each boundary and vertex. */
  vector<vector<su2double> > wallShearStress;   /*!< \brief Wall Shear Stress for each boundary and vertex. */
  vector<su2activematrix> heatConjugateVar;     /*!< \brief CHT variables for each boundary and vertex. */
  vector<vector<su2double> > cPressure;         /*!< \brief Pressure coefficient for each boundary and vertex. */
  vector<vector<su2double> > cPressureTarget;   /*!< \brief Target Pressure coefficient for each boundary and vertex. */
  vector<vector<su2double> > yPlus;             /*!< \brief Yplus for each boundary and vertex. */
  vector<vector<su2double> > uTau;                 /*!< \brief UTau for each boundary and vertex. */
  vector<vector<su2double> > eddyViscWall;         /*!< \brief Eddy viscosuty at the wall for each boundary and vertex. */

  bool spaceCentered;       /*!< \brief True if space centered scheme used. */
  bool eulerImplicit;       /*!< \brief True if euler implicit scheme used. */
  bool leastSquares;        /*!< \brief True if computing gradients by least squares. */
  su2double gamma;           /*!< \brief Fluid's Gamma constant (ratio of specific heats). */
  su2double gammaMinusOne; /*!< \brief Fluids's Gamma - 1.0  . */

  /*--- Sliding meshes variables ---*/

  vector<su2matrix<su2double*> > slidingState; // vector of matrix of pointers... inner dim alloc'd elsewhere (welcome, to the twilight zone)
  vector<vector<int> > slidingStateNodes;

  /*--- Shallow copy of grid coloring for OpenMP parallelization. ---*/

#ifdef HAVE_OMP
  vector<GridColor<> > edgeColoring; /*!< \brief Edge colors. */
  bool reducerStrategy = false;      /*!< \brief If the reducer strategy is in use. */
#else
  array<DummyGridColor<>, 1> edgeColoring;
  /*--- Never use the reducer strategy if compiling for MPI-only. ---*/
  static constexpr bool reducerStrategy = false;  // NOLINT(readability-identifier-naming): same name as the OpenMP member
#endif

  /*--- Edge fluxes, for OpenMP parallelization of difficult-to-color grids.
   * We first store the fluxes and then compute the sum for each cell.
   * This strategy is thread-safe but lower performance than writting to both
   * end points of each edge, so we only use it when necessary, i.e. when the
   * coloring does not allow "enough" parallelism. ---*/

  CSysVector<su2double> edgeFluxes; /*!< \brief Flux across each edge. */

  CNumericsSIMD* edgeNumerics = nullptr; /*!< \brief Object for edge flux computation. */

  /*!
   * \brief The highest level in the variable hierarchy the DERIVED solver can safely use.
   */
  VariableType* nodes = nullptr;

  /*!
   * \brief Return nodes to allow CSolver::base_nodes to be set.
   */
  inline CVariable* GetBaseClassPointerToNodes() final { return nodes; }

  /*!
   * \brief Protected constructor, this class is not directly instantiable.
   */
  CFVMFlowSolverBase(const CGeometry& geometry, const CConfig& config)
    : CSolver(), primIdx(geometry.GetnDim(), config.GetnSpecies()) {}

  /*!
   * \brief Set reference values for pressure, forces, etc., e.g. "AeroCoeffForceRef".
   * \note Implement this method in the derived class and call it in its constructor.
   * Duplicating this type of information has caused bugs (I know because I fixed them).
   */
  virtual void SetReferenceValues(const CConfig& config) = 0;

  /*!
   * \brief Allocate member variables.
   */
  void Allocate(const CConfig& config);

  /*!
   * \brief Allocate small member variables that ideally should not be used.
   */
  void AllocateTerribleLegacyTemporaryVariables();

  /*!
   * \brief Communicate the initial solver state.
   */
  void CommunicateInitialState(CGeometry* geometry, const CConfig* config);

  /*!
   * \brief Initialize thread parallel variables.
   */
  void HybridParallelInitialization(const CConfig& config, CGeometry& geometry);

  /*!
   * \brief Move solution to previous time levels (for restarts).
   */
  void PushSolutionBackInTime(unsigned long timeIter, bool restart, bool rans, CSolver*** solverContainer,
                              CGeometry** geometry, CConfig* config);

  /*!
   * \brief Evaluate common part of objective function to all solvers.
   */
  su2double EvaluateCommonObjFunc(const CConfig& config) const;

  /*!
   * \brief Method to compute convective and viscous residual contribution using vectorized numerics.
   */
  void EdgeFluxResidual(const CGeometry *geometry, const CSolver* const* solvers, CConfig *config);

  /*!
   * \brief Sum the edge fluxes for each cell to populate the residual vector, only used on coarse grids.
   */
  void SumEdgeFluxes(const CGeometry* geometry);

  /*!
   * \brief Sums edge fluxes (if required) and computes the global error counter.
   * \param[in] pausePreacc - Whether preaccumulation was paused durin.
   * \param[in] localCounter - Thread-local error counter.
   * \param[in,out] config - Used to set the global error counter.
   */
  inline void FinalizeResidualComputation(const CGeometry *geometry, bool pausePreacc,
                                          unsigned long localCounter, CConfig* config) {
    SU2_ZONE_SCOPED

    /*--- Restore preaccumulation and adjoint evaluation state. ---*/
    AD::ResumePreaccumulation(pausePreacc);
    if (!reducerStrategy) AD::EndNoSharedReading();

    if (reducerStrategy) {
      SumEdgeFluxes(geometry);
      if (config->GetKindTimeIntScheme() == EULER_IMPLICIT) {
        jacobian.SetDiagonalAsColumnSum();
      }
    }

    /*--- Warning message about non-physical reconstructions. ---*/
    if ((mgLevel == MESH_0) && (config->GetCommLevel() == COMM_FULL)) {
      /*--- Add counter results for all threads. ---*/
      AtomicAdd(localCounter, errorCounter);

      /*--- Add counter results for all ranks. ---*/
      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
        localCounter = errorCounter;
        SU2_MPI::Reduce(&localCounter, &errorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
        config->SetNonphysicalReconstr(errorCounter);
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    }
  }

  /*!
   * \brief Computes and sets the required auxilliary vars (and gradients) for axisymmetric flow.
   */
  void ComputeAxisymmetricAuxGradients(CGeometry *geometry, const CConfig* config);

  /*!
   * \brief Instantiate a SIMD numerics object.
   */
  inline virtual void InstantiateEdgeNumerics(const CSolver* const* solvers, const CConfig* config) {}

  /*!
   * \brief Compute the viscous contribution for a particular edge.
   * \note The convective residual methods include a call to this for each edge, this allows convective and
   *       viscous loops to be "fused". Only the residual is applied here, the Jacobians are returned so that
   *       the caller can update the system matrix in a single operation together with the convective part
   *       (a requirement of quantized matrix storage).
   * \param[in] iEdge - Edge for which the flux and Jacobians are to be computed.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \return The viscous Jacobians (null for inviscid solvers).
   */
  inline virtual CNumerics::ResidualType<> Viscous_Residual(unsigned long iEdge, CGeometry *geometry,
                                                            CSolver **solverContainer, CNumerics *numerics,
                                                            CConfig *config) {
    return CNumerics::ResidualType<>(nullptr, nullptr, nullptr);
  }
  CNumerics::ResidualType<> ViscousResidualImpl(unsigned long iEdge, CGeometry *geometry,
                                                  CSolver **solverContainer, CNumerics *numerics, CConfig *config);
  using CSolver::ViscousResidual; /*--- Silence warning ---*/

  /*!
   * \brief Update the Jacobian for one edge with the fused convective and viscous contributions.
   * \note Both contributions must be applied at once because in quantized mode the
   *       off-diagonal blocks of the matrix can only be overwritten, not accumulated.
   * \param[in] iEdge - Edge index for the off-diagonal blocks.
   * \param[in] iPoint, jPoint - Points connected by the edge (diagonal blocks).
   * \param[in] conv - Convective residual/Jacobians (added to i, subtracted from j).
   * \param[in] visc - Viscous residual/Jacobians (subtracted from i, added to j), may hold null Jacobians.
   */
  inline void UpdateJacobian(unsigned long iEdge, unsigned long iPoint, unsigned long jPoint,
                             const CNumerics::ResidualType<>& conv, const CNumerics::ResidualType<>& visc) {
    /*--- Lazy element-wise difference, presented with the [i][j] access the matrix expects. ---*/
    struct CJacobianDifference {
      const su2double* const* conv;
      const su2double* const* visc;
      struct Row {
        const su2double *c, *v;
        su2double operator[](unsigned long j) const { return c[j] - v[j]; }
      };
      Row operator[](unsigned long i) const { return {conv[i], visc[i]}; }
    };
    if (visc.jacobianI != nullptr) {
      const CJacobianDifference jacI{conv.jacobianI, visc.jacobianI};
      const CJacobianDifference jacJ{conv.jacobianJ, visc.jacobianJ};
      if (reducerStrategy) jacobian.SetBlocks(iEdge, jacI, jacJ);
      else jacobian.UpdateBlocks<true>(iEdge, iPoint, jPoint, jacI, jacJ);
    } else {
      if (reducerStrategy) jacobian.SetBlocks(iEdge, conv.jacobianI, conv.jacobianJ);
      else jacobian.UpdateBlocks<true>(iEdge, iPoint, jPoint, conv.jacobianI, conv.jacobianJ);
    }
  }

  /*!
   * \brief Compute a suitable under-relaxation parameter to limit the change in the solution variables over a nonlinear
   * iteration for stability.
   */
  virtual void ComputeUnderRelaxationFactor(const CConfig* config) {
    SU2_MPI::Error("Not implemented for this solver.", CURRENT_FUNCTION);
  }

  /*!
   * \brief General implementation to load a flow solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   * \param[in] restartSolution - Optional buffer to load restart vars into,
   *            this allows default values to be given when nVar > nVar_Restart.
   * \param[in] nVarRestart - Number of restart variables, if 0 defaults to nVar.
   */
  void LoadRestartImpl(CGeometry **geometry, CSolver ***solver, CConfig *config, int iter, bool updateGeo,
                        su2double* restartSolution = nullptr, unsigned short nVarRestart = 0);

  /*!
   * \brief Generic implementation to compute the time step based on CFL and conv/visc eigenvalues.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Value of the current iteration.
   * \tparam SoundSpeedFunc - Function object to compute speed of sound.
   * \tparam LambdaViscFunc - Function object to compute the viscous lambda.
   * \note Both functors need to implement (nodes,iPoint,jPoint) for edges, and (nodes,iPoint) for vertices.
   */
  template<class SoundSpeedFunc, class LambdaViscFunc>
  FORCEINLINE void SetTimeStepImpl(const SoundSpeedFunc& soundSpeed,
                                     const LambdaViscFunc& lambdaVisc,
                                     CGeometry *geometry,
                                     CSolver **solverContainer,
                                     CConfig *config,
                                     unsigned short iMesh,
                                     unsigned long iteration) {

    const bool viscous       = config->GetViscous();
    const bool implicit      = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
    const bool timeStepping = (config->GetTimeMarching() == TimeMarching::TIME_STEPPING);
    const bool dualTime     = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                               (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
    const su2double kV = 0.25;

    /*--- Init thread-shared variables to compute min/max values.
     *    Critical sections are used for this instead of reduction
     *    clauses for compatibility with OpenMP 2.0 (Windows...). ---*/

    OmpMasterAssignBarrier(minDeltaTime,1e30, maxDeltaTime,0.0, globalDeltaUnstTimeND,1e30);

    /*--- Loop domain points. ---*/

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint) {

      /*--- Set maximum eigenvalues to zero. ---*/

      nodes->SetMaxLambdaInv(iPoint,0.0);

      if (viscous)
        nodes->SetMaxLambdaVisc(iPoint,0.0);

      /*--- Loop over the neighbors of point i. ---*/

      for (unsigned short iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); ++iNeigh)
      {
        auto jPoint = geometry->nodes->GetPoint(iPoint,iNeigh);

        auto iEdge = geometry->nodes->GetEdge(iPoint,iNeigh);
        auto normal = geometry->edges->GetNormal(iEdge);
        auto area2 = GeometryToolbox::SquaredNorm(nDim, normal);

        /*--- Mean Values ---*/

        su2double meanProjVel = 0.5 * (nodes->GetProjVel(iPoint,normal) + nodes->GetProjVel(jPoint,normal));
        su2double meanSoundSpeed = soundSpeed(*nodes, iPoint, jPoint) * sqrt(area2);

        /*--- Adjustment for grid movement ---*/

        if (dynamicGrid) {
          const su2double *gridVelI = geometry->nodes->GetGridVel(iPoint);
          const su2double *gridVelJ = geometry->nodes->GetGridVel(jPoint);

          for (unsigned short iDim = 0; iDim < nDim; iDim++)
            meanProjVel -= 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
        }

        /*--- Inviscid contribution ---*/

        su2double lambda = fabs(meanProjVel) + meanSoundSpeed;
        nodes->AddMaxLambdaInv(iPoint,lambda);

        /*--- Viscous contribution ---*/

        if (!viscous) continue;

        lambda = lambdaVisc(*nodes, iPoint, jPoint) * area2;
        nodes->AddMaxLambdaVisc(iPoint, lambda);
      }

    }
    END_SU2_OMP_FOR

    /*--- Loop boundary edges ---*/

    for (unsigned short iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != SYMMETRY_PLANE) &&
          (config->GetMarkerAllKindBC(iMarker) != EULER_WALL) &&
          (config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)) {

        SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
        for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(iMarker); iVertex++) {

          /*--- Point identification, Normal vector and area ---*/

          auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (!geometry->nodes->GetDomain(iPoint)) continue;

          auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          auto area2 = GeometryToolbox::SquaredNorm(nDim, normal);

          /*--- Mean Values ---*/

          su2double projVel = nodes->GetProjVel(iPoint,normal);
          su2double capSoundSpeed = soundSpeed(*nodes, iPoint) * sqrt(area2);

          /*--- Adjustment for grid movement ---*/

          if (dynamicGrid) {
            projVel -= GeometryToolbox::DotProduct(nDim, normal, geometry->nodes->GetGridVel(iPoint));
          }

          /*--- Inviscid contribution ---*/

          su2double lambda = fabs(projVel) + capSoundSpeed;
          nodes->AddMaxLambdaInv(iPoint, lambda);

          /*--- Viscous contribution ---*/

          if (!viscous) continue;

          lambda = lambdaVisc(*nodes,iPoint) * area2;
          nodes->AddMaxLambdaVisc(iPoint, lambda);
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Each element uses their own speed, steady state simulation. ---*/
    {
      /*--- Thread-local variables for min/max reduction. ---*/
      su2double minDt = 1e30, maxDt = 0.0;

      SU2_OMP_FOR_(schedule(static,omp_chunk_size) SU2_NOWAIT)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

        su2double vol = geometry->nodes->GetVolume(iPoint);

        if (vol != 0.0) {
          su2double localDeltaTime = nodes->GetLocalCFL(iPoint)*vol / nodes->GetMaxLambdaInv(iPoint);

          if(viscous) {
            su2double dtVisc = nodes->GetLocalCFL(iPoint)*kV*vol*vol / nodes->GetMaxLambdaVisc(iPoint);
            localDeltaTime = min(localDeltaTime, dtVisc);
          }

          minDt = min(minDt, localDeltaTime);
          maxDt = max(maxDt, localDeltaTime);

          nodes->SetDeltaTime(iPoint, min(localDeltaTime, config->GetMaxDeltaTime()));
        }
        else {
          nodes->SetDeltaTime(iPoint,0.0);
        }
      }
      END_SU2_OMP_FOR

      /*--- Min/max over threads. ---*/
      AtomicMin(minDt, minDeltaTime);
      AtomicMax(maxDt, maxDeltaTime);
    }

    /*--- Compute the min/max dt (in parallel, now over mpi ranks). ---*/

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      if (config->GetCommLevel() == COMM_FULL) {
        su2double rbufTime;
        SU2_MPI::Allreduce(&minDeltaTime, &rbufTime, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
        minDeltaTime = rbufTime;

        SU2_MPI::Allreduce(&maxDeltaTime, &rbufTime, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        maxDeltaTime = rbufTime;
      }
      globalDeltaTime = minDeltaTime;
    } END_SU2_OMP_SAFE_GLOBAL_ACCESS

    /*--- For exact time solution use the minimum delta time of the whole mesh. ---*/
    if (timeStepping) {

      /*--- If the unsteady CFL is set to zero, it uses the defined unsteady time step,
       *    otherwise it computes the time step based on the unsteady CFL. ---*/

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
      {
        if (config->GetUnstCFL() == 0.0) {
          globalDeltaTime = config->GetDeltaUnstTime();
        }
        else {
          globalDeltaTime = minDeltaTime;
        }
        maxDeltaTime = globalDeltaTime;

        config->SetDeltaUnstTimeND(globalDeltaTime);
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS

      /*--- Sets the regular CFL equal to the unsteady CFL. ---*/

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        nodes->SetLocalCFL(iPoint, config->GetUnstCFL());
        nodes->SetDeltaTime(iPoint, globalDeltaTime);
      }
      END_SU2_OMP_FOR

    }

    /*--- Recompute the unsteady time step for the dual time strategy if the unsteady CFL is different from 0.
     * This is only done once because in dual time the time step cannot be variable. ---*/

    if (dualTime && (iteration == config->GetRestartIter()) && (config->GetUnstCFL() != 0.0) && (iMesh == MESH_0)) {

      /*--- Thread-local variable for reduction. ---*/
      su2double glbDtND = 1e30;

      SU2_OMP_FOR_(schedule(static,omp_chunk_size) SU2_NOWAIT)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        glbDtND = min(glbDtND, config->GetUnstCFL()*globalDeltaTime / nodes->GetLocalCFL(iPoint));
      }
      END_SU2_OMP_FOR
      AtomicMin(glbDtND, globalDeltaUnstTimeND);

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
      {
        SU2_MPI::Allreduce(&globalDeltaUnstTimeND, &glbDtND, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
        globalDeltaUnstTimeND = glbDtND;

        config->SetDeltaUnstTimeND(globalDeltaUnstTimeND);
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    }

    /*--- The pseudo local time (explicit integration) cannot be greater than the physical time ---*/

    if (dualTime && !implicit) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        su2double dt = min((2.0/3.0)*config->GetDeltaUnstTimeND(), nodes->GetDeltaTime(iPoint));
        nodes->SetDeltaTime(iPoint, dt);
      }
      END_SU2_OMP_FOR
    }
  }

  /*!
   * \brief Compute the max eigenvalue, gemeric implementation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \tparam SoundSpeedFunc - Function object to compute speed of sound.
   * \note Functor needs to implement (nodes,iPoint,jPoint) for edges, and (nodes,iPoint) for vertices.
   */
  template<class SoundSpeedFunc>
  FORCEINLINE void SetMaxEigenvalueImpl(const SoundSpeedFunc& soundSpeed, CGeometry *geometry, const CConfig *config) {

    /*--- Loop domain points. ---*/

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {

      /*--- Set eigenvalues to zero. ---*/
      nodes->SetLambda(iPoint,0.0);

      /*--- Loop over the neighbors of point i. ---*/
      for (unsigned short iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); ++iNeigh)
      {
        auto jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);

        auto iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
        auto normal = geometry->edges->GetNormal(iEdge);
        su2double area = GeometryToolbox::Norm(nDim, normal);

        /*--- Mean Values ---*/

        su2double meanProjVel = 0.5 * (nodes->GetProjVel(iPoint,normal) + nodes->GetProjVel(jPoint,normal));
        su2double meanSoundSpeed = soundSpeed(*nodes, iPoint, jPoint) * area;

        /*--- Adjustment for grid movement ---*/

        if (dynamicGrid) {
          const su2double *gridVelI = geometry->nodes->GetGridVel(iPoint);
          const su2double *gridVelJ = geometry->nodes->GetGridVel(jPoint);

          for (unsigned short iDim = 0; iDim < nDim; iDim++)
            meanProjVel -= 0.5 * (gridVelI[iDim] + gridVelJ[iDim]) * normal[iDim];
        }

        /*--- Inviscid contribution ---*/

        nodes->AddLambda(iPoint, fabs(meanProjVel) + meanSoundSpeed);
      }
    }
    END_SU2_OMP_FOR

    /*--- Loop boundary edges ---*/

    for (unsigned short iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != SYMMETRY_PLANE) &&
          (config->GetMarkerAllKindBC(iMarker) != EULER_WALL) &&
          (config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) &&
          (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)) {

        SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
        for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {

          /*--- Point identification, Normal vector and area ---*/

          auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (!geometry->nodes->GetDomain(iPoint)) continue;

          auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          su2double area = GeometryToolbox::Norm(nDim, normal);

          /*--- Mean Values ---*/

          su2double meanProjVel = nodes->GetProjVel(iPoint,normal);
          su2double meanSoundSpeed = soundSpeed(*nodes, iPoint) * area;

          /*--- Adjustment for grid movement ---*/

          if (dynamicGrid) {
            meanProjVel -= GeometryToolbox::DotProduct(nDim, normal, geometry->nodes->GetGridVel(iPoint));
          }

          /*--- Inviscid contribution ---*/

          nodes->AddLambda(iPoint, fabs(meanProjVel) + meanSoundSpeed);
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Correct the eigenvalue values across any periodic boundaries. ---*/

    for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic()/2; iPeriodic++) {
      InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_MAX_EIG);
      CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_MAX_EIG);
    }

    /*--- MPI parallelization ---*/

    InitiateComms(geometry, config, MpiQuantities::MAX_EIGENVALUE);
    CompleteComms(geometry, config, MpiQuantities::MAX_EIGENVALUE);
  }

  /*!
   * \brief Compute the dissipation sensor for centered schemes.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \tparam SensVarFunc - Function object implementing (nodes, iPoint) to return the sensor variable, e.g. pressure.
   */
  template<class SensVarFunc>
  FORCEINLINE void SetCenteredDissipationSensorImpl(const SensVarFunc& sensVar,
                                                       CGeometry *geometry, const CConfig *config) {
    const bool msw = config->GetKindUpwindFlow() == UPWIND::MSW;

    /*--- We can access memory more efficiently if there are no periodic boundaries. ---*/

    const bool isPeriodic = (config->GetnMarkerPeriodic() > 0);

    /*--- Loop domain points. ---*/

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {

      const bool boundaryI = geometry->nodes->GetPhysicalBoundary(iPoint);
      const su2double sensVarI = sensVar(*nodes, iPoint);

      /*--- Initialize. ---*/
      iPointUndLapl[iPoint] = 0;
      jPointUndLapl[iPoint] = msw ? 1 : 0;

      /*--- Loop over the neighbors of point i. ---*/
      for (auto jPoint : geometry->nodes->GetPoints(iPoint))
      {
        bool boundaryJ = geometry->nodes->GetPhysicalBoundary(jPoint);

        /*--- If iPoint is boundary it only takes contributions from other boundary points. ---*/
        if (boundaryI && !boundaryJ) continue;

        su2double sensVarJ = sensVar(*nodes, jPoint);

        if (msw) {
          /*--- More conservative formulation (triggered by large gradient instead of large laplacian).
           * From "Development of an Unstructured Navier-Stokes Solver For Hypersonic Nonequilibrium
           * Aerothermodynamics". ---*/
          iPointUndLapl[iPoint] = fmax(iPointUndLapl[iPoint], fabs(sensVarJ - sensVarI) / fmin(sensVarJ, sensVarI));
        } else {
          /*--- Jameson dissipation sensor, add variable difference and variable sum. ---*/
          iPointUndLapl[iPoint] += sensVarJ - sensVarI;
          jPointUndLapl[iPoint] += sensVarJ + sensVarI;
        }
      }

      if (!isPeriodic) {
        /*--- Every neighbor is accounted for, sensor can be computed. ---*/
        nodes->SetSensor(iPoint, fabs(iPointUndLapl[iPoint]) / jPointUndLapl[iPoint]);
      }
    }
    END_SU2_OMP_FOR

    if (isPeriodic) {
      /*--- Correct the sensor values across any periodic boundaries. ---*/

      for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic()/2; iPeriodic++) {
        InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_SENSOR);
        CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_SENSOR);
      }

      /*--- Set final pressure switch for each point ---*/

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++)
        nodes->SetSensor(iPoint, fabs(iPointUndLapl[iPoint]) / jPointUndLapl[iPoint]);
      END_SU2_OMP_FOR
    }

    /*--- MPI parallelization ---*/

    InitiateComms(geometry, config, MpiQuantities::SENSOR);
    CompleteComms(geometry, config, MpiQuantities::SENSOR);

  }

  /*!
   * \brief Generic implementation of explicit iterations with a preconditioner.
   * \note The preconditioner is a functor implementing the methods:
   *       - compute(config, iPoint): Should prepare the preconditioner for iPoint.
   *       - apply(iVar, residual[], resTruncError[]): Apply it to compute the iVar update.
   *       See Explicit_Iteration for the general form of the preconditioner.
   */
  template<EnumTimeInt IntegrationType, class ResidualPrecond>
  void ExplicitIterationImpl(ResidualPrecond& preconditioner, CGeometry *geometry,
                               CSolver **solverContainer, CConfig *config, unsigned short iRKStep) {

    static_assert(IntegrationType == CLASSICAL_RK4_EXPLICIT ||
                  IntegrationType == RUNGE_KUTTA_EXPLICIT ||
                  IntegrationType == EULER_EXPLICIT);

    const bool adjoint = config->GetContinuousAdjoint();

    const su2double rkAlphaCoeff = config->GetAlphaRKStep(iRKStep);

    /*--- Hard-coded classical RK4 coefficients. Will be added to config. ---*/
    const su2double rkFuncCoeff[] = {1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0};
    const su2double rkTimeCoeff[] = {0.5, 0.5, 1.0, 1.0};

    /*--- Local residual variables for current thread ---*/
    su2double resMax[MAXNVAR] = {0.0}, resRMS[MAXNVAR] = {0.0};
    unsigned long idxMax[MAXNVAR] = {0};

    /*--- Update the solution and residuals ---*/

    if (!adjoint) {
      SU2_OMP_FOR_(schedule(static,omp_chunk_size) SU2_NOWAIT)
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {

        su2double vol = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);
        su2double delta = nodes->GetDeltaTime(iPoint) / vol;

        const su2double* resTruncError = nodes->GetResTruncError(iPoint);
        const su2double* valResidual = linSysRes.GetBlock(iPoint);

        preconditioner.Compute(config, iPoint);

        for (unsigned short iVar = 0; iVar < nVar; iVar++) {

          su2double res = preconditioner.Apply(iVar, valResidual, resTruncError);

          /*--- "Static" switch which should be optimized at compile time. ---*/
          switch(IntegrationType) {

            case EULER_EXPLICIT:
              nodes->AddSolution(iPoint,iVar, -res*delta);
              break;

            case RUNGE_KUTTA_EXPLICIT:
              nodes->AddSolution(iPoint, iVar, -res*delta*rkAlphaCoeff);
              break;

            case CLASSICAL_RK4_EXPLICIT:
            {
              su2double tmpTime = -1.0*rkTimeCoeff[iRKStep]*delta;
              su2double tmpFunc = -1.0*rkFuncCoeff[iRKStep]*delta;

              if (iRKStep < 3) {
                /* Base Solution Update */
                nodes->AddSolution(iPoint,iVar, tmpTime*res);

                /* New Solution Update */
                nodes->AddSolutionNew(iPoint,iVar, tmpFunc*res);
              } else {
                nodes->SetSolution(iPoint, iVar, nodes->GetSolutionNew(iPoint, iVar) + tmpFunc*res);
              }
            }
            break;
          }

          /*--- Update residual information for current thread. ---*/
          ResidualReductionsPerThread(iPoint, iVar, res, resRMS, resMax, idxMax);
        }
      }
      END_SU2_OMP_FOR
      /*--- Reduce residual information over all threads in this rank. ---*/
      ResidualReductionsFromAllThreads(geometry, config, resRMS, resMax, idxMax);

    }

    /*--- MPI solution ---*/

    InitiateComms(geometry, config, MpiQuantities::SOLUTION);
    CompleteComms(geometry, config, MpiQuantities::SOLUTION);

    if (!adjoint) {
      /*--- For verification cases, compute the global error metrics. ---*/
      ComputeVerificationError(geometry, config);
    }

  }

  /*!
   * \brief Generic implementation of explicit iterations without preconditioner.
   */
  template<EnumTimeInt IntegrationType>
  FORCEINLINE void ExplicitIteration(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iRKStep) {
    struct Identity {
      FORCEINLINE void Compute(const CConfig*, unsigned long) {}
      FORCEINLINE su2double Apply(unsigned short iVar, const su2double* res, const su2double* resTrunc) {
        return res[iVar] + resTrunc[iVar];
      }
    } precond;

    ExplicitIterationImpl<IntegrationType>(precond, geometry, solverContainer, config, iRKStep);
  }

  /*!
   * \brief Generic implementation to prepare an implicit iteration with an optional preconditioner applied to the diagonal.
   * \tparam DiagonalPrecond - A function object implementing:
   *         - active: A boolean variable to determine if the preconditioner should be used.
   *         - (config, iPoint, delta): Compute and return a matrix type compatible with the Jacobian matrix,
   *           where "delta" is V/dt.
   */
  template<class DiagonalPrecond>
  void PrepareImplicitIterationImpl(DiagonalPrecond& preconditioner, CGeometry *geometry, CConfig *config) {

    const bool implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

    /*--- Local residual variables for current thread ---*/
    su2double resMax[MAXNVAR] = {0.0}, resRMS[MAXNVAR] = {0.0};
    unsigned long idxMax[MAXNVAR] = {0};

    /*--- Add pseudotime term to Jacobian. ---*/

    if (implicit) {
      SU2_OMP_FOR_(schedule(static,omp_chunk_size) SU2_NOWAIT)
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {

        /*--- Modify matrix diagonal to improve diagonal dominance. ---*/

        if (nodes->GetDeltaTime(iPoint) != 0.0) {

          su2double vol = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);

          su2double delta = vol / nodes->GetDeltaTime(iPoint);

          if (preconditioner.active)
            jacobian.AddBlock2Diag(iPoint, preconditioner(config, iPoint, delta));
          else
            jacobian.AddVal2Diag(iPoint, delta);
        }
        else {
          jacobian.SetVal2Diag(iPoint, 1.0);
        }
      }
      END_SU2_OMP_FOR
    }

    /*--- Right hand side of the system (-Residual) and initial guess (x = 0) ---*/

    SU2_OMP_FOR_(schedule(static,omp_chunk_size) SU2_NOWAIT)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {

      /*--- Multigrid contribution to residual. ---*/

      su2double* localResTruncError = nodes->GetResTruncError(iPoint);

      if (nodes->GetDeltaTime(iPoint) == 0.0) {
        for (unsigned short iVar = 0; iVar < nVar; iVar++) {
          linSysRes(iPoint,iVar) = 0.0;
          localResTruncError[iVar] = 0.0;
        }
      }

      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) = -(linSysRes(iPoint, iVar) + localResTruncError[iVar]);
        linSysSol(iPoint, iVar) = 0.0;

        /*--- "Add" residual at (iPoint,iVar) to local residual variables. ---*/
        ResidualReductionsPerThread(iPoint, iVar, linSysRes(iPoint, iVar), resRMS, resMax, idxMax);
      }
    }
    END_SU2_OMP_FOR

    /*--- "Add" residuals from all threads to global residual variables. ---*/
    ResidualReductionsFromAllThreads(geometry, config, resRMS, resMax, idxMax);

  }

  /*!
   * \brief Evaluate the vorticity and strain rate magnitude.
   */
  void ComputeVorticityAndStrainMag(const CConfig& config, const CGeometry *geometry, unsigned short iMesh);

  /*!
   * \brief Destructor.
   */
  ~CFVMFlowSolverBase() override;

 public:

  /*!
   * \brief Set the new solution variables to the current solution value for classical RK.
   */
  inline void SetNewSolution() final { nodes->SetSolutionNew(); }

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry **geometry, CSolver ***solver, CConfig *config, int iter, bool updateGeo) override;

  /*!
   * \brief Set the initial condition for the Euler Equations.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] extIter - External iteration.
   */
  void SetInitialCondition(CGeometry **geometry, CSolver ***solverContainer, CConfig *config, unsigned long extIter) override;

  /*!
   * \brief Compute the gradient of the primitive variables using Green-Gauss method,
   *        and stores the result in the <i>Gradient_Primitive</i> variable.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] reconstruction - indicator that the gradient being computed is for upwind reconstruction.
   */
  void SetPrimitiveGradientGG(CGeometry* geometry, const CConfig* config, bool reconstruction = false) override;

  /*!
   * \brief Compute the gradient of the primitive variables using a Least-Squares method,
   *        and stores the result in the <i>Gradient_Primitive</i> variable.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] reconstruction - indicator that the gradient being computed is for upwind reconstruction.
   */
  void SetPrimitiveGradientLS(CGeometry* geometry, const CConfig* config, bool reconstruction = false) final;

  /*!
   * \brief Compute the limiter of the primitive variables.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetPrimitiveLimiter(CGeometry* geometry, const CConfig* config) final;

  /*!
   * \brief Implementation of implicit Euler iteration.
   */
  void ImplicitEulerIteration(CGeometry *geometry, CSolver **solverContainer, CConfig *config) final;

  /*!
   * \brief Complete an implicit iteration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void CompleteImplicitIteration(CGeometry *geometry, CSolver**, CConfig *config) final;

  /*!
   * \brief Set the total residual adding the term that comes from the Dual Time Strategy.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void SetResidualDualTime(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iRKStep,
                            unsigned short iMesh, unsigned short runTimeEqSystem) override;

  /*!
   * \brief Set a uniform inlet profile
   *
   * The values at the inlet are set to match the values specified for
   * inlets in the configuration file.
   *
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   */
  void SetUniformInlet(const CConfig* config, unsigned short iMarker) final;

  /*!
   * \brief Store of a set of provided inlet profile values at a vertex.
   * \param[in] valInlet - vector containing the inlet values for the current vertex.
   * \param[in] iMarker - Index of the surface marker.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   */
  void SetInletAtVertex(const su2double* valInlet, unsigned short iMarker, unsigned long iVertex) final;

  /*!
   * \brief Get the set of values imposed at an inlet.
   * \param[in] iMarker - Index of the surface marker.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in,out] valInlet - vector returning the inlet values for the current vertex.
   * \return Value of the face area at the vertex.
   */
  su2double GetInletAtVertex(unsigned short iMarker, unsigned long iVertex,
                             const CGeometry* geometry, su2double* valInlet) const final;

  /*!
   * \author T. Kattmann
   * \brief Impose via the residual the Euler wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCEulerWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                            CNumerics* viscNumerics, CConfig* config, unsigned short marker) final {
    /*--- Call the equivalent symmetry plane boundary condition. ---*/
    BCSymPlane(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
  }

  void MultigridProjectEulerWall(CGeometry* geometry, const CConfig* config, bool useSolutionOld) override;

  /*!
   * \author T. Kattmann
   * \brief Impose the symmetry boundary condition using the residual.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] valMarker - Surface marker where the boundary condition is applied.
   */
  void BCSymPlane(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                    CConfig* config, unsigned short valMarker) override;

  /*!
   * \brief Impose a periodic boundary condition by summing contributions from the complete control volume.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void BCPeriodic(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics, CConfig* config) final;

  /*!
   * \brief Impose the interface state across sliding meshes.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                          CNumerics* viscNumerics, CConfig* config) final;

  /*!
   * \brief Impose a custom or verification boundary condition.
   * \param[in] geometry         - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics    - Description of the convective numerical method.
   * \param[in] viscNumerics    - Description of the viscous numerical method.
   * \param[in] config           - Definition of the particular problem.
   * \param[in] valMarker       - Surface marker where the boundary condition is applied.
   */
  void BCCustom(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                 CConfig* config, unsigned short valMarker) final;

  /*!
   * \brief Compute the density at the infinity.
   * \return Value of the density at the infinity.
   */
  inline su2double GetDensityInf(void) const final { return densityInf; }

  /*!
   * \brief Compute 2-norm of the velocity at the infinity.
   * \return Value of the 2-norm of the velocity at the infinity.
   */
  inline su2double GetModVelocityInf(void) const final { return GeometryToolbox::Norm(nDim, velocityInf); }

  /*!
   * \brief Compute the pressure at the infinity.
   * \return Value of the pressure at the infinity.
   */
  inline su2double GetPressureInf(void) const final { return pressureInf; }

  /*!
   * \brief Get the temperature value at infinity.
   * \return Value of the temperature at infinity.
   */
  inline su2double GetTemperatureInf(void) const { return temperatureInf; }

  /*!
   * \brief Get the velocity at the infinity.
   * \param[in] dim - Index of the velocity vector.
   * \return Value of the velocity at the infinity.
   */
  inline su2double GetVelocityInf(unsigned short dim) const final { return velocityInf[dim]; }

  /*!
   * \brief Get the velocity at the infinity.
   * \return Value of the velocity at the infinity.
   */
  inline su2double* GetVelocityInf(void) final { return velocityInf; }

  /*!
   * \brief Set the velocity at infinity.
   * \param[in] dim - Index of the velocity vector.
   * \param[in] velocity - Value of the velocity.
   */
  inline void SetVelocityInf(unsigned short dim, su2double velocity) final {
    velocityInf[dim] = velocity;
  }

  /*!
   * \brief Compute the density multiply by energy at the infinity.
   * \return Value of the density multiply by  energy at the infinity.
   */
  inline su2double GetDensityEnergyInf(void) const final { return densityInf * energyInf; }

  /*!
   * \brief Set the freestream pressure.
   * \param[in] Value of freestream pressure.
   */
  inline void SetPressureInf(su2double pInf) final { pressureInf = pInf; }

  /*!
   * \brief Set the freestream temperature.
   * \param[in] Value of freestream temperature.
   */
  inline void SetTemperatureInf(su2double tInf) final { temperatureInf = tInf; }

  /*!
   * \brief Set the freestream temperature.
   * \param[in] Value of freestream temperature.
   */
  inline void SetDensityInf(su2double rhoInf) final { densityInf = rhoInf; }

  /*!
   * \brief Compute the viscosity at the infinity.
   * \return Value of the viscosity at the infinity.
   */
  inline su2double GetViscosityInf(void) const final { return viscosityInf; }

  /*!
   * \brief Get the turbulent kinetic energy at the infinity.
   * \return Value of the turbulent kinetic energy at the infinity.
   */
  inline su2double GetTkeInf(void) const final { return tkeInf; }

  /*!
   * \brief Get the max Omega.
   * \return Value of the max Omega.
   */
  inline su2double GetOmegaMax(void) const final { return omegaMax; }

  /*!
   * \brief Get the max Strain rate magnitude.
   * \return Value of the max Strain rate magnitude.
   */
  inline su2double GetStrainMagMax(void) const final { return strainMagMax; }

  /*!
   * \brief Provide the non dimensional lift coefficient (inviscid contribution).
   * \param marker Surface where the coefficient is going to be computed.
   * \return Value of the lift coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCLInv(unsigned short marker) const final { return invCoeff.cl[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient (inviscid contribution).
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the drag coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCDInv(unsigned short marker) const final { return invCoeff.cd[marker]; }

  /*!
   * \brief Provide the non dimensional lift coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCL(unsigned short marker) const final { return surfaceCoeff.cl[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCD(unsigned short marker) const final { return surfaceCoeff.cd[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCSF(unsigned short marker) const final { return surfaceCoeff.csf[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCEff(unsigned short marker) const final { return surfaceCoeff.cEff[marker]; }

  /*!
   * \brief Provide the non dimensional x force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFx(unsigned short marker) const final { return surfaceCoeff.cFx[marker]; }

  /*!
   * \brief Provide the non dimensional y force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFy(unsigned short marker) const final { return surfaceCoeff.cFy[marker]; }

  /*!
   * \brief Provide the non dimensional z force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFz(unsigned short marker) const final { return surfaceCoeff.cFz[marker]; }

  /*!
   * \brief Provide the non dimensional x moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMx(unsigned short marker) const final { return surfaceCoeff.cMx[marker]; }

  /*!
   * \brief Provide the non dimensional y moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMy(unsigned short marker) const final { return surfaceCoeff.cMy[marker]; }

  /*!
   * \brief Provide the non dimensional z moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMz(unsigned short marker) const final { return surfaceCoeff.cMz[marker]; }

  /*!
   * \brief Provide the non dimensional lift coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCLInv(unsigned short marker) const final { return surfaceInvCoeff.cl[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCDInv(unsigned short marker) const final { return surfaceInvCoeff.cd[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCSFInv(unsigned short marker) const final { return surfaceInvCoeff.csf[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCEffInv(unsigned short marker) const final {
    return surfaceInvCoeff.cEff[marker];
  }

  /*!
   * \brief Provide the non dimensional x force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFxInv(unsigned short marker) const final { return surfaceInvCoeff.cFx[marker]; }

  /*!
   * \brief Provide the non dimensional y force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFyInv(unsigned short marker) const final { return surfaceInvCoeff.cFy[marker]; }

  /*!
   * \brief Provide the non dimensional z force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFzInv(unsigned short marker) const final { return surfaceInvCoeff.cFz[marker]; }

  /*!
   * \brief Provide the non dimensional x moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMxInv(unsigned short marker) const final { return surfaceInvCoeff.cMx[marker]; }

  /*!
   * \brief Provide the non dimensional y moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMyInv(unsigned short marker) const final { return surfaceInvCoeff.cMy[marker]; }

  /*!
   * \brief Provide the non dimensional z moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMzInv(unsigned short marker) const final { return surfaceInvCoeff.cMz[marker]; }

  /*!
   * \brief Provide the non dimensional lift coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCLMnt(unsigned short marker) const final { return surfaceMntCoeff.cl[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCDMnt(unsigned short marker) const final { return surfaceMntCoeff.cd[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCSFMnt(unsigned short marker) const final { return surfaceMntCoeff.csf[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCEffMnt(unsigned short marker) const final {
    return surfaceMntCoeff.cEff[marker];
  }

  /*!
   * \brief Provide the non dimensional x force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFxMnt(unsigned short marker) const final { return surfaceMntCoeff.cFx[marker]; }

  /*!
   * \brief Provide the non dimensional y force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFyMnt(unsigned short marker) const final { return surfaceMntCoeff.cFy[marker]; }

  /*!
   * \brief Provide the non dimensional z force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFzMnt(unsigned short marker) const final { return surfaceMntCoeff.cFz[marker]; }

  /*!
   * \brief Provide the non dimensional x moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMxMnt(unsigned short marker) const final { return surfaceMntCoeff.cMx[marker]; }

  /*!
   * \brief Provide the non dimensional y moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMyMnt(unsigned short marker) const final { return surfaceMntCoeff.cMy[marker]; }

  /*!
   * \brief Provide the non dimensional z moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMzMnt(unsigned short marker) const final { return surfaceMntCoeff.cMz[marker]; }

  /*!
   * \brief Provide the non dimensional sideforce coefficient (inviscid contribution).
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the sideforce coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCSFInv(unsigned short marker) const final { return invCoeff.csf[marker]; }

  /*!
   * \brief Provide the non dimensional efficiency coefficient (inviscid contribution).
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the efficiency coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCEffInv(unsigned short marker) const final { return invCoeff.cEff[marker]; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional sideforce coefficient.
   * \return Value of the sideforce coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCSF() const final { return totalCoeff.csf; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCEff() const final { return totalCoeff.cEff; }

  /*!
   * \brief Get the reference force used to compute CL, CD, etc.
   */
  inline su2double GetAeroCoeffsReferenceForce() const final { return aeroCoeffForceRef; }

  /*!
   * \brief Get the reference dynamic pressure, for Cp, Cf, etc.
   */
  inline su2double GetReferenceDynamicPressure() const final { return dynamicPressureRef; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional lift coefficient.
   * \return Value of the lift coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCL() const final { return totalCoeff.cl; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCD() const final { return totalCoeff.cd; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional x moment coefficient.
   * \return Value of the moment x coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMx() const final { return totalCoeff.cMx; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional y moment coefficient.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMy() const final { return totalCoeff.cMy; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional z moment coefficient.
   * \return Value of the moment z coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMz() const final { return totalCoeff.cMz; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional x moment coefficient.
   * \return Value of the moment x coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCoPx() const final { return totalCoeff.coPx; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional y moment coefficient.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCoPy() const final { return totalCoeff.coPy; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional z moment coefficient.
   * \return Value of the moment z coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCoPz() const final { return totalCoeff.coPz; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional x force coefficient.
   * \return Value of the force x coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCFx() const final { return totalCoeff.cFx; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional y force coefficient.
   * \return Value of the force y coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCFy() const final { return totalCoeff.cFy; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional z force coefficient.
   * \return Value of the force z coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCFz() const final { return totalCoeff.cFz; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional thrust coefficient.
   * \return Value of the rotor efficiency coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCT() const final { return totalCoeff.ct; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional thrust coefficient.
   * \param[in] totalCT - Value of the total thrust coefficient.
   */
  inline void SetTotalCT(su2double totalCT) final { totalCoeff.ct = totalCT; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional torque coefficient.
   * \return Value of the rotor efficiency coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCQ() const final { return totalCoeff.cq; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional torque coefficient.
   * \param[in] totalCQ - Value of the total torque coefficient.
   */
  inline void SetTotalCQ(su2double totalCQ) final { totalCoeff.cq = totalCQ; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional rotor Figure of Merit.
   * \return Value of the rotor efficiency coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMerit() const final { return totalCoeff.cMerit; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] totalCD - Value of the total drag coefficient.
   */
  inline void SetTotalCD(su2double totalCD) final { totalCoeff.cd = totalCD; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional lift coefficient.
   * \param[in] totalCL - Value of the total lift coefficient.
   */
  inline void SetTotalCL(su2double totalCL) final { totalCoeff.cl = totalCL; }

  /*!
   * \brief Get the inviscid contribution to the lift coefficient.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCLInv() const final { return allBoundInvCoeff.cl; }

  /*!
   * \brief Get the inviscid contribution to the drag coefficient.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCDInv() const final { return allBoundInvCoeff.cd; }

  /*!
   * \brief Get the inviscid contribution to the sideforce coefficient.
   * \return Value of the sideforce coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCSFInv() const final { return allBoundInvCoeff.csf; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCEffInv() const final { return allBoundInvCoeff.cEff; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMxInv() const final { return allBoundInvCoeff.cMx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMyInv() const final { return allBoundInvCoeff.cMy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMzInv() const final { return allBoundInvCoeff.cMz; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPxInv() const final { return allBoundInvCoeff.coPx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPyInv() const final { return allBoundInvCoeff.coPy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPzInv() const final { return allBoundInvCoeff.coPz; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFxInv() const final { return allBoundInvCoeff.cFx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFyInv() const final { return allBoundInvCoeff.cFy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFzInv() const final { return allBoundInvCoeff.cFz; }

  /*!
   * \brief Get the inviscid contribution to the lift coefficient.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCLMnt() const final { return allBoundMntCoeff.cl; }

  /*!
   * \brief Get the inviscid contribution to the drag coefficient.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCDMnt() const final { return allBoundMntCoeff.cd; }

  /*!
   * \brief Get the inviscid contribution to the sideforce coefficient.
   * \return Value of the sideforce coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCSFMnt() const final { return allBoundMntCoeff.csf; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCEffMnt() const final { return allBoundMntCoeff.cEff; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMxMnt() const final { return allBoundMntCoeff.cMx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMyMnt() const final { return allBoundMntCoeff.cMy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMzMnt() const final { return allBoundMntCoeff.cMz; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPxMnt() const final { return allBoundMntCoeff.coPx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPyMnt() const final { return allBoundMntCoeff.coPy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPzMnt() const final { return allBoundMntCoeff.coPz; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFxMnt() const final { return allBoundMntCoeff.cFx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFyMnt() const final { return allBoundMntCoeff.cFy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFzMnt() const final { return allBoundMntCoeff.cFz; }

  /*!
   * \brief Provide the non dimensional lift coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCLVisc(unsigned short marker) const final { return surfaceViscCoeff.cl[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCDVisc(unsigned short marker) const final { return surfaceViscCoeff.cd[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCSFVisc(unsigned short marker) const final {
    return surfaceViscCoeff.csf[marker];
  }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCEffVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cEff[marker];
  }

  /*!
   * \brief Provide the non dimensional x force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFxVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cFx[marker];
  }

  /*!
   * \brief Provide the non dimensional y force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFyVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cFy[marker];
  }

  /*!
   * \brief Provide the non dimensional z force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFzVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cFz[marker];
  }

  /*!
   * \brief Provide the non dimensional x moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMxVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cMx[marker];
  }

  /*!
   * \brief Provide the non dimensional y moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMyVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cMy[marker];
  }

  /*!
   * \brief Provide the non dimensional z moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMzVisc(unsigned short marker) const final {
    return surfaceViscCoeff.cMz[marker];
  }

  /*!
   * \brief Get the inviscid contribution to the lift coefficient.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCLVisc() const final { return allBoundViscCoeff.cl; }

  /*!
   * \brief Get the inviscid contribution to the drag coefficient.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCDVisc() const final { return allBoundViscCoeff.cd; }

  /*!
   * \brief Get the inviscid contribution to the sideforce coefficient.
   * \return Value of the sideforce coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCSFVisc() const final { return allBoundViscCoeff.csf; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCEffVisc() const final { return allBoundViscCoeff.cEff; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMxVisc() const final { return allBoundViscCoeff.cMx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMyVisc() const final { return allBoundViscCoeff.cMy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMzVisc() const final { return allBoundViscCoeff.cMz; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPxVisc() const final { return allBoundViscCoeff.coPx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPyVisc() const final { return allBoundViscCoeff.coPy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCoPzVisc() const final { return allBoundViscCoeff.coPz; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFxVisc() const final { return allBoundViscCoeff.cFx; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFyVisc() const final { return allBoundViscCoeff.cFy; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFzVisc() const final { return allBoundViscCoeff.cFz; }

  /*!
   * \brief Get the non dimensional lift coefficient (viscous contribution).
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCLVisc(unsigned short marker) const final { return viscCoeff.cl[marker]; }

  /*!
   * \brief Get the non dimensional sideforce coefficient (viscous contribution).
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the sideforce coefficient (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCSFVisc(unsigned short marker) const final { return viscCoeff.csf[marker]; }

  /*!
   * \brief Get the non dimensional drag coefficient (viscous contribution).
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCDVisc(unsigned short marker) const final { return viscCoeff.cd[marker]; }

  /*!
   * \brief Get the total heat flux.
   * \param[in] marker - Surface marker where the heat flux is computed.
   * \return Value of the integrated heat flux (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceHFVisc(unsigned short marker) const final { return surfaceHFVisc[marker]; }

  /*!
   * \brief Get the maximum (per surface) heat flux.
   * \param[in] marker - Surface marker where the heat flux is computed.
   * \return Value of the maximum heat flux (viscous contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceMaxHFVisc(unsigned short marker) const final {
    return surfaceMaxHFVisc[marker];
  }

  /*!
   * \brief Set the value of the Equivalent Area coefficient.
   * \param[in] val_cequivarea - Value of the Equivalent Area coefficient.
   */
  inline void SetTotalCpDiff(su2double pressure) final { totalCpDiff = pressure; }

  /*!
   * \brief Set the value of the Equivalent Area coefficient.
   * \param[in] val_cequivarea - Value of the Equivalent Area coefficient.
   */
  inline void SetTotalHeatFluxDiff(su2double heat) final { totalHeatFluxDiff = heat; }

  /*!
   * \brief Set the value of the Equivalent Area coefficient.
   * \param[in] equiv - Value of the Equivalent Area coefficient.
   */
  inline void SetTotalCEquivArea(su2double equiv) final { totalCEquivArea = equiv; }

  /*!
   * \brief Set the value of the Near-Field pressure oefficient.
   * \param[in] cnearfieldpress - Value of the Near-Field pressure coefficient.
   */
  inline void SetTotalCNearFieldOF(su2double cnearfieldpress) final { totalCNearFieldOF = cnearfieldpress; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional Equivalent Area coefficient.
   * \return Value of the Equivalent Area coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCpDiff() const final { return totalCpDiff; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional Equivalent Area coefficient.
   * \return Value of the Equivalent Area coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalHeatFluxDiff() const final { return totalHeatFluxDiff; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional Equivalent Area coefficient.
   * \return Value of the Equivalent Area coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCEquivArea() const final { return totalCEquivArea; }

  /*!
   * \brief Provide the total heat load.
   * \return Value of the heat load (viscous contribution).
   */
  inline su2double GetTotalHeatFlux() const final { return totalHeat; }

  /*!
   * \brief Provide the total heat load.
   * \return Value of the heat load (viscous contribution).
   */
  inline su2double GetTotalMaxHeatFlux() const final { return totalMaxHeat; }

  /*!
   * \brief Store the total heat load.
   * \param[in] valTotalHeat - Value of the heat load.
   */
  inline void SetTotalHeatFlux(su2double valTotalHeat) final { totalHeat = valTotalHeat; }

  /*!
   * \brief Store the total heat load.
   * \param[in] val_Total_Heat - Value of the heat load.
   */
  inline void SetTotalMaxHeatFlux(su2double valTotalMaxHeat) final { totalMaxHeat = valTotalMaxHeat; }

  /*!
   * \brief Provide the Pressure coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline su2double GetCPressure(unsigned short marker, unsigned long vertex) const final {
    return cPressure[marker][vertex];
  }

  /*!
   * \brief Provide the Target Pressure coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline su2double GetCPressureTarget(unsigned short marker, unsigned long vertex) const final {
    return cPressureTarget[marker][vertex];
  }

  /*!
   * \brief Set the value of the target Pressure coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline void SetCPressureTarget(unsigned short marker, unsigned long vertex, su2double pressure) final {
    cPressureTarget[marker][vertex] = pressure;
  }

  /*!
   * \brief Value of the characteristic variables at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline su2double* GetCharacPrimVar(unsigned short marker, unsigned long vertex) final {
    return characPrimVar[marker][vertex];
  }

  /*!
   * \brief Value of the characteristic variables at the boundaries.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline void SetCharacPrimVar(unsigned short marker, unsigned long vertex, unsigned short var,
                               su2double value) final {
    characPrimVar[marker][vertex][var] = value;
  }

  /*!
   * \brief Value of the total temperature at an inlet boundary.
   * \param[in] marker - Surface marker where the total temperature is evaluated.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total temperature is evaluated.
   * \return Value of the total temperature
   */
  inline su2double GetInletTtotal(unsigned short marker, unsigned long vertex) const final {
    return inletTtotal[marker][vertex];
  }

  /*!
   * \brief Value of the total pressure at an inlet boundary.
   * \param[in] marker - Surface marker where the total pressure is evaluated.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total pressure is evaluated.
   * \return Value of the total pressure
   */
  inline su2double GetInletPtotal(unsigned short marker, unsigned long vertex) const final {
    return inletPtotal[marker][vertex];
  }

  /*!
   * \brief A component of the unit vector representing the flow direction at an inlet boundary.
   * \param[in] marker - Surface marker where the flow direction is evaluated
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the flow direction is evaluated
   * \param[in] dim - The component of the flow direction unit vector to be evaluated
   * \return Component of a unit vector representing the flow direction.
   */
  inline su2double GetInletFlowDir(unsigned short marker, unsigned long vertex,
                                    unsigned short dim) const final {
    return inletFlowDir[marker][vertex][dim];
  }

  /*!
   * \brief Set the value of the total temperature at an inlet boundary.
   * \param[in] marker - Surface marker where the total temperature is set.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total temperature is set.
   * \param[in] ttotal - Value of the total temperature
   */
  inline void SetInletTtotal(unsigned short marker, unsigned long vertex, su2double ttotal) final {
    /*--- Since this call can be accessed indirectly using python, do some error
     * checking to prevent segmentation faults ---*/
    if (marker >= nMarker)
      SU2_MPI::Error("Out-of-bounds marker index used on inlet.", CURRENT_FUNCTION);
    else if (vertex >= nVertex[marker])
      SU2_MPI::Error("Out-of-bounds vertex index used on inlet.", CURRENT_FUNCTION);
    else
      inletTtotal[marker][vertex] = ttotal;
  }

  /*!
   * \brief Set the value of the total pressure at an inlet boundary.
   * \param[in] marker - Surface marker where the total pressure is set.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the total pressure is set.
   * \param[in] ptotal - Value of the total pressure
   */
  inline void SetInletPtotal(unsigned short marker, unsigned long vertex, su2double ptotal) final {
    /*--- Since this call can be accessed indirectly using python, do some error
     * checking to prevent segmentation faults ---*/
    if (marker >= nMarker)
      SU2_MPI::Error("Out-of-bounds marker index used on inlet.", CURRENT_FUNCTION);
    else if (vertex >= nVertex[marker])
      SU2_MPI::Error("Out-of-bounds vertex index used on inlet.", CURRENT_FUNCTION);
    else
      inletPtotal[marker][vertex] = ptotal;
  }

  /*!
   * \brief Set a component of the unit vector representing the flow direction at an inlet boundary.
   * \param[in] marker - Surface marker where the flow direction is set.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the flow direction is set.
   * \param[in] dim - The component of the flow direction unit vector to be set
   * \param[in] flowdir - Component of a unit vector representing the flow direction.
   */
  inline void SetInletFlowDir(unsigned short marker, unsigned long vertex, unsigned short dim,
                              su2double flowdir) final {
    /*--- Since this call can be accessed indirectly using python, do some error
     * checking to prevent segmentation faults ---*/
    if (marker >= nMarker)
      SU2_MPI::Error("Out-of-bounds marker index used on inlet.", CURRENT_FUNCTION);
    else if (vertex >= nVertex[marker])
      SU2_MPI::Error("Out-of-bounds vertex index used on inlet.", CURRENT_FUNCTION);
    else
      inletFlowDir[marker][vertex][dim] = flowdir;
  }

  /*!
   * \brief Update the multi-grid structure for the customized boundary conditions.
   * \param geometryContainer - Geometrical definition.
   * \param solverContainer - Solver definition.
   * \param config - Definition of the particular problem.
   */
  void UpdateCustomBoundaryConditions(CGeometry **geometryContainer, CSolver ***solverContainer,
                                      CConfig *config) final;

  /*!
   * \brief Updates the components of the farfield velocity vector.
   */
  inline void UpdateFarfieldVelocity(const CConfig* config) final {
    /*--- Retrieve the aoA and aoS (degrees) ---*/
    const su2double aoA = config->GetAoA() * PI_NUMBER / 180.0;
    const su2double aoS = config->GetAoS() * PI_NUMBER / 180.0;
    /*--- Update the freestream velocity vector at the farfield
     * Compute the new freestream velocity with the updated aoA,
     * "Velocity_Inf" is shared with config. ---*/

    const su2double velInftyMag = GeometryToolbox::Norm(nDim, velocityInf);

    if (nDim == 2) {
      velocityInf[0] = cos(aoA) * velInftyMag;
      velocityInf[1] = sin(aoA) * velInftyMag;
    } else {
      velocityInf[0] = cos(aoA) * cos(aoS) * velInftyMag;
      velocityInf[1] = sin(aoS) * velInftyMag;
      velocityInf[2] = sin(aoA) * cos(aoS) * velInftyMag;
    }
  }

  /*!
   * \brief Compute the global error measures (L2, Linf) for verification cases.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config   - Definition of the particular problem.
   */
  void ComputeVerificationError(CGeometry* geometry, CConfig* config) final;

  /*!
   * \brief Print verification error to screen, derived solvers must define this.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void PrintVerificationError(const CConfig* config) const = 0;

  /*!
   * \brief Compute the pressure forces and all the adimensional coefficients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void PressureForces(const CGeometry* geometry, const CConfig* config) final;

  /*!
   * \brief Compute the pressure forces and all the adimensional coefficients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void MomentumForces(const CGeometry* geometry, const CConfig* config) final;

  /*!
   * \brief Compute the viscous forces and all the addimensional coefficients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void FrictionForces(const CGeometry* geometry, const CConfig* config) final;

  /*!
   * \brief Compute the buffet sensor.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void BuffetMonitoring(const CGeometry *geometry, const CConfig *config) { }

  /*!
   * \brief Allocates the final pointer of SlidingState depending on how many donor vertex donate to it.
   * That number is stored in SlidingStateNodes[val_marker][val_vertex].
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   */
  inline void SetSlidingStateStructure(unsigned short marker, unsigned long vertex) final {
    for (int iVar = 0; iVar < nPrimVar + 1; iVar++) {
      if (slidingState[marker][vertex][iVar] != nullptr) delete[] slidingState[marker][vertex][iVar];
    }

    for (int iVar = 0; iVar < nPrimVar + 1; iVar++)
      slidingState[marker][vertex][iVar] = new su2double[GetnSlidingStates(marker, vertex)];
  }

  /*!
   * \brief Set the outer state for fluid interface nodes.
   * \param[in] marker   - marker index
   * \param[in] vertex   - vertex index
   * \param[in] state    - requested state component
   * \param[in] donorIndex  - index of the donor node to set
   * \param[in] component    - set value
   */
  inline void SetSlidingState(unsigned short marker, unsigned long vertex, unsigned short state,
                              unsigned long donorIndex, su2double component) final {
    slidingState[marker][vertex][state][donorIndex] = component;
  }

  /*!
   * \brief Set the number of outer state for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   * \param[in] value - number of outer states
   */
  inline void SetnSlidingStates(unsigned short marker, unsigned long vertex, int value) final {
    slidingStateNodes[marker][vertex] = value;
  }

  /*!
   * \brief Get the number of outer state for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   */
  inline int GetnSlidingStates(unsigned short marker, unsigned long vertex) const final {
    return slidingStateNodes[marker][vertex];
  }

  /*!
   * \brief Get the outer state for fluid interface nodes.
   * \param[in] marker - marker index
   * \param[in] vertex - vertex index
   * \param[in] state  - requested state component
   * \param[in] donorIndex- index of the donor node to get
   */
  inline su2double GetSlidingState(unsigned short marker, unsigned long vertex, unsigned short state,
                                   unsigned long donorIndex) const final {
    return slidingState[marker][vertex][state][donorIndex];
  }

  /*!
   * \brief Set the conjugate heat variables.
   * \param[in] marker        - marker index
   * \param[in] vertex        - vertex index
   * \param[in] posVar           - variable position (in vector of all conjugate heat variables)
   * \param[in] relaxation factor - relaxation factor for the change of the variables
   * \param[in] var           - value of the variable
   */
  inline void SetConjugateHeatVariable(unsigned short marker, unsigned long vertex, unsigned short posVar,
                                       su2double relaxationFactor, su2double var) final {
    heatConjugateVar[marker][vertex][posVar] =
        relaxationFactor * var + (1.0 - relaxationFactor) * heatConjugateVar[marker][vertex][posVar];
  }

  /*!
   * \brief Set the conjugate heat variables.
   * \param[in] marker        - marker index
   * \param[in] vertex        - vertex index
   * \param[in] posVar           - variable position (in vector of all conjugate heat variables)
   */
  inline su2double GetConjugateHeatVariable(unsigned short marker, unsigned long vertex,
                                            unsigned short posVar) const final {
    return heatConjugateVar[marker][vertex][posVar];
  }

  /*!
   * \brief Get the skin friction coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the skin friction coefficient.
   */
  inline su2double GetCSkinFriction(unsigned short marker, unsigned long vertex,
                                    unsigned short dim) const final {
    return cSkinFriction[marker](vertex,dim);
  }

  /*!
   * \brief Get the wall shear stress.
   * \param[in] marker - Surface marker where the wall shear stress is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the wall shear stress is evaluated.
   * \return Value of the wall shear stress.
   */
  inline su2double GetWallShearStress(unsigned short marker, unsigned long vertex) const final {
    return wallShearStress[marker][vertex];
  }

  /*!
   * \brief Get the heat flux.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the heat transfer coefficient.
   */
  inline su2double GetHeatFlux(unsigned short marker, unsigned long vertex) const final {
    return heatFlux[marker][vertex];
  }

  /*!
   * \brief Get the skin friction coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the heat transfer coefficient.
   */
  inline su2double GetHeatFluxTarget(unsigned short marker, unsigned long vertex) const final {
    return heatFluxTarget[marker][vertex];
  }

  /*!
   * \brief Set the value of the target Pressure coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the pressure coefficient.
   */
  inline void SetHeatFluxTarget(unsigned short marker, unsigned long vertex, su2double heat) final {
    heatFluxTarget[marker][vertex] = heat;
  }

  /*!
   * \brief Get the y plus.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the y plus.
   */
  inline su2double GetYPlus(unsigned short marker, unsigned long vertex) const final {
    return yPlus[marker][vertex];
  }

  /*!
   * \brief Get the u_tau .
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the u_tau.
   */
  inline su2double GetUTau(unsigned short marker, unsigned long vertex) const final {
    return uTau[marker][vertex];
  }

  /*!
   * \brief Get the eddy viscosity at the wall (wall functions).
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the eddy viscosity.
   */
  inline su2double GetEddyViscWall(unsigned short marker, unsigned long vertex) const final {
    return eddyViscWall[marker][vertex];
  }

  /*!
   * \brief Get the mass fluxes across the edges (computed and stored during the discretization of convective fluxes).
   */
  inline const su2activevector* GetEdgeMassFluxes() const final { return &edgeMassFluxes; }

};
