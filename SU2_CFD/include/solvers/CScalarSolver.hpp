/*!
 * \file CScalarSolver.hpp
 * \brief Headers of the CScalarSolver class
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

#include <vector>

#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../numerics/CNumericsContainer.hpp"
#include "../numerics/scalar/scalar_edge_flux.hpp"
#include "../variables/CScalarVariable.hpp"
#include "../variables/CEulerVariable.hpp"
#include "../variables/CFlowVariable.hpp"
#include "../variables/CGhostFlowVariable.hpp"
#include "../variables/CIncEulerVariable.hpp"
#include "../variables/CPrimitiveIndices.hpp"
#include "CSolver.hpp"

/*!
 * \brief Carries a type through a value, so a runtime branch can hand a compile-time type to a
 *        generic lambda (its parameter deduces as CTypeTag<T>, and the lambda recovers T as
 *        decltype(tag)::type). Standing in for a C++20 template lambda, which this project's
 *        C++17 baseline does not have.
 */
template <class T>
struct CTypeTag {
  using type = T;
};

/*!
 * \brief Main class for defining a scalar solver.
 * \tparam VariableType - Class of variable used by the solver inheriting from this template.
 * \ingroup Scalar_Transport
 */
template <class VariableType>
class CScalarSolver : public CSolver {
 protected:
  enum : size_t { MAXNDIM = 3 }; /*!< \brief Max number of space dimensions, used in some static arrays. */
  static constexpr size_t MAXNVAR = VariableType::MAXNVAR; /*!< \brief Max number of variables, for static arrays. */

  enum : size_t { OMP_MAX_SIZE = 512 }; /*!< \brief Max chunk size for light point loops. */
  enum : size_t { OMP_MIN_SIZE = 32 };  /*!< \brief Min chunk size for edge loops (max is color group size). */

  unsigned long omp_chunk_size; /*!< \brief Chunk size used in light point loops. */

  su2double lowerlimit[MAXNVAR]; /*!< \brief contains lower limits for scalar variables. */
  su2double upperlimit[MAXNVAR]; /*!< \brief contains upper limits for scalar variables. */

  su2double solutionInf[MAXNVAR]; /*!< \brief Far-field solution. */

  const bool conservative;  /*!< \brief Transported Variable is conservative. Solution has to be multiplied with rho. */
  const bool boundedScalar; /*!< \brief Whether the derived solver uses the bounded-scalar convective scheme. */

  const CPrimitiveIndices<unsigned short> primIdx; /*!< \brief Indices of the primitive flow variables. */

  vector<su2matrix<su2double*>>
      slidingState;  // vector of matrix of pointers... inner dim alloc'd elsewhere (welcome, to the twilight zone)
  vector<vector<int>> slidingStateNodes;

  /*--- Shallow copy of grid coloring for OpenMP parallelization. ---*/

#ifdef HAVE_OMP
  vector<GridColor<>> edgeColoring; /*!< \brief Edge colors. */
  bool reducerStrategy = false;     /*!< \brief If the reducer strategy is in use. */
#else
  array<DummyGridColor<>, 1> edgeColoring;
  /*--- Never use the reducer strategy if compiling for MPI-only. ---*/
  static constexpr bool reducerStrategy =
      false;  // NOLINT(readability-identifier-naming): same name as the OpenMP member
#endif

  /*--- Edge fluxes for reducer strategy (see the notes in CEulerSolver.hpp). ---*/
  CSysVector<su2double> edgeFluxes; /*!< \brief Flux across each edge. */
  CSysVector<su2double>
      edgeFluxesDiff; /*!< \brief Flux difference between ij and ji for non-conservative discretisation. */

  /*--- Ghost states of the marker currently being processed by a boundary, indexed by vertex
   * and sized to the largest marker; same container types as the interior ones, so the flux
   * kernels read a boundary through the same accessors as an interior edge. Boundary loops run
   * one marker at a time, parallel over its vertices, so the buffers are written and consumed
   * before the next marker reaches them (see BoundaryFluxResidual). ---*/
  unique_ptr<VariableType> ghostNodes; /*!< \brief Allocated by the derived solver, whose VariableType constructor it
                                          alone knows how to call. */
  unique_ptr<CGhostFlowVariable> ghostFlowNodes; /*!< \brief Sized from the flow solver, see the constructor. */
  su2activematrix ghostNormal;                   /*!< \brief Outward normals, sign flipped from the vertex normals. */
  su2activematrix ghostCoord;                    /*!< \brief Reflected coordinates, read by the diffusion sites. */
  su2vector<uint8_t> ghostSkip; /*!< \brief Whether a vertex contributes no flux, set by the fill pass. */

  /*!
   * \brief The highest level in the variable hierarchy this solver can safely use.
   */
  VariableType* nodes = nullptr;

  /*!
   * \brief Return nodes to allow CSolver::base_nodes to be set.
   */
  inline CVariable* GetBaseClassPointerToNodes() final { return nodes; }

  CNumericsContainer<CNumerics> numericsContainer; /*!< \brief Numerics objects of the solver. */

  /*!
   * \brief Generic implementation of the fluid interface boundary condition for scalar solvers.
   * \tparam SolverSpecificNumericsFunc - lambda that implements solver specific contributions to viscous numerics.
   * \note The functor has to implement (iPoint)
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  template <class SolverSpecificNumericsFunc>
  void BCFluidInterfaceImpl(const SolverSpecificNumericsFunc& solverSpecificNumerics, CGeometry* geometry,
                            CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                            CConfig* config) {
    if (solverContainer[FLOW_SOL] == nullptr) return;

    const auto nPrimVar = solverContainer[FLOW_SOL]->GetnPrimVar();
    su2activevector primVarJ(nPrimVar);
    su2double valSolutionJ[MAXNVAR] = {0.0};

    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) != FLUID_INTERFACE) continue;

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (!geometry->nodes->GetDomain(iPoint)) continue;

        const auto pointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();
        const auto nDonorVertex = GetnSlidingStates(iMarker, iVertex);

        su2double normal[MAXNDIM] = {0.0};
        for (auto iDim = 0u; iDim < nDim; iDim++) normal[iDim] = -geometry->vertex[iMarker][iVertex]->GetNormal()[iDim];

        su2double* primVarI = solverContainer[FLOW_SOL]->GetNodes()->GetPrimitive(iPoint);

        auto* valJacobianI = jacobian.GetBlock(iPoint, iPoint);

        /*--- Loop over the nDonorVertexes and compute the averaged flux ---*/

        for (auto jVertex = 0; jVertex < nDonorVertex; jVertex++) {
          for (auto iVar = 0u; iVar < nPrimVar; iVar++)
            primVarJ[iVar] = solverContainer[FLOW_SOL]->GetSlidingState(iMarker, iVertex, iVar, jVertex);

          /*--- Get the weight computed in the interpolator class for the j-th donor vertex ---*/

          const su2double weight = solverContainer[FLOW_SOL]->GetSlidingState(iMarker, iVertex, nPrimVar, jVertex);

          /*--- Set primitive variables ---*/

          convNumerics->SetPrimitive(primVarI, primVarJ.data());

          /*--- Set the scalar variable states ---*/

          for (auto iVar = 0u; iVar < nVar; ++iVar)
            valSolutionJ[iVar] = GetSlidingState(iMarker, iVertex, iVar, jVertex);

          convNumerics->SetScalarVar(nodes->GetSolution(iPoint), valSolutionJ);

          /*--- Set the normal vector ---*/

          convNumerics->SetNormal(normal);

          if (dynamicGrid)
            convNumerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

          if (convNumerics->GetBoundedScalar()) {
            const su2double* velocity = &primVarJ[primIdx.Velocity()];
            const su2double density = solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
            convNumerics->SetMassFlux(BoundedScalarBCFlux(iPoint, true, density, velocity, normal));
          }

          auto valResidual = convNumerics->ComputeResidual(config);

          /*--- Accumulate the residuals to compute the average ---*/

          for (auto iVar = 0u; iVar < nVar; iVar++) {
            linSysRes(iPoint, iVar) += weight * valResidual[iVar];
            for (auto jVar = 0u; jVar < nVar; jVar++)
              valJacobianI[iVar * nVar + jVar] += SU2_TYPE::GetValue(weight * valResidual.jacobianI[iVar][jVar]);
          }
        }

        /*--- Set the normal vector and the coordinates ---*/

        viscNumerics->SetNormal(normal);
        su2double coordReflected[MAXNDIM];
        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(pointNormal),
                                           geometry->nodes->GetCoord(iPoint), coordReflected);
        viscNumerics->SetCoord(geometry->nodes->GetCoord(iPoint), coordReflected);

        /*--- Primitive variables ---*/

        viscNumerics->SetPrimitive(primVarI, primVarJ.data());

        /*--- Scalar variables and their gradients ---*/

        viscNumerics->SetScalarVar(nodes->GetSolution(iPoint), valSolutionJ);
        viscNumerics->SetScalarVarGradient(nodes->GetGradient(iPoint), nodes->GetGradient(iPoint));

        /*--- Allow derived solvers to set more variables in numerics. ---*/

        solverSpecificNumerics(iPoint);

        /*--- Compute and update residual ---*/

        auto valResidual = viscNumerics->ComputeResidual(config);

        linSysRes.SubtractBlock(iPoint, valResidual);

        /*--- Jacobian contribution for implicit integration ---*/

        jacobian.SubtractBlock2Diag(iPoint, valResidual.jacobianI);
      }
      END_SU2_OMP_FOR
    }
  }

  /*!
   * \brief Applies a convective flux correction to negate the effects of flow divergence at a BC node.
   * \note This function should be used for nodes that are part of a boundary marker, it computes a mass flux
   * from density and velocity at the node, and the outward-pointing normal (-1 * normal of vertex).
   * \return The mass flux.
   */
  inline su2double BoundedScalarBCFlux(unsigned long iPoint, bool implicit, const su2double& density,
                                       const su2double* velocity, const su2double* normal) {
    const su2double edgeMassFlux = density * GeometryToolbox::DotProduct(nDim, velocity, normal);
    linSysRes.AddBlock(iPoint, nodes->GetSolution(iPoint), -edgeMassFlux);
    if (implicit) jacobian.AddVal2Diag(iPoint, -edgeMassFlux);
    return edgeMassFlux;
  }

  /*!
   * \brief Move solution to previous time levels (for restarts).
   */
  void PushSolutionBackInTime(unsigned long timeIter, bool restart, CSolver*** solverContainer, CGeometry** geometry,
                              CConfig* config);

  /*!
   * \brief Gradient and Limiter computation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] output - boolean to determine whether the residual+jacobian should be zeroed.
   */
  void CommonPreprocessing(CGeometry* geometry, const CConfig* config, const bool output);

  /*!
   * \brief Sum the edge fluxes for each cell to populate the residual vector, only used on coarse grids.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void SumEdgeFluxes(const CGeometry* geometry);

  /*!
   * \brief Generic interior edge loop for a scalar model expressed through the CUpwScalarBase
   *        CRTP chain (numerics/scalar/scalar_edge_flux.hpp), driving both the convective and
   *        the diffusive term of every edge with a single kernel, under either update strategy.
   * \tparam Scheme - A model instantiated from CUpwScalarBase, e.g. CScalarFlux_SA<...>.
   * \param[in] opt - Loop invariant flags built by the caller from the current CConfig state.
   */
  template <class Scheme>
  void EdgeFluxResidual(const CGeometry* geometry, CSolver** solverContainer, const CConfig* config,
                        const ScalarFluxOptions& opt);

  /*!
   * \brief Write the four flow primitives the flux kernels read into one row of ghostFlowNodes.
   * \param[in] iVertex - Vertex of the marker currently being processed.
   * \param[in] v - Row of flow primitives to copy from (e.g. GetCharacPrimVar's or a sliding state's).
   */
  inline void SetGhostPrimitives(unsigned long iVertex, const su2double* v) {
    auto* ghostV = ghostFlowNodes->GetPrimitive(iVertex);
    ghostV[primIdx.Density()] = v[primIdx.Density()];
    for (auto iDim = 0u; iDim < nDim; ++iDim) ghostV[primIdx.Velocity() + iDim] = v[primIdx.Velocity() + iDim];
    ghostV[primIdx.LaminarViscosity()] = v[primIdx.LaminarViscosity()];
    ghostV[primIdx.EddyViscosity()] = v[primIdx.EddyViscosity()];
    /*--- NEMO's primitive layout has no single thermal conductivity or specific heat, so its
     * CIndices returns a sentinel for these two; only heat reads them, and NEMO rejects any
     * scalar transport at configuration. ---*/
    if (primIdx.ThermalConductivity() != std::numeric_limits<unsigned short>::max()) {
      ghostV[primIdx.ThermalConductivity()] = v[primIdx.ThermalConductivity()];
      ghostV[primIdx.CpTotal()] = v[primIdx.CpTotal()];
    }
  }

  /*!
   * \brief Generic boundary flux pass, run after a boundary's fill pass has written the ghost
   *        row, the outward normal and (for the diffusion sites) the ghost gradient of every
   *        vertex of the marker. The ghost point has no row, so only the contribution to the
   *        interior point is assembled.
   * \tparam Scheme - Same model the interior loop uses, instantiated with muscl false.
   */
  template <class Scheme>
  void BoundaryFluxResidual(const CGeometry* geometry, CSolver** solverContainer, const CConfig* config,
                            const ScalarFluxOptions& opt, unsigned short marker);

  /*!
   * \brief Generic fluid interface (sliding mesh) flux pass, shared by every model. The convective
   *        term is a per-donor weighted average, computed in the same pass that fills the ghost row
   *        of each donor; the diffusive term is computed once per vertex, after the donor loop,
   *        from the ghost state the last donor left behind. This does not fit the
   *        fill-pass-then-BoundaryFluxResidual shape the other boundaries use, so it drives the
   *        kernel directly.
   * \tparam Scheme - Same model the interior loop uses, instantiated with muscl false.
   * \param[in] fillGhostExtras - Functor (iVertex, iPoint) writing the auxiliary ghost fields the
   *            model's diffusion coefficients read, e.g. SST's blending function or the species
   *            mass diffusivities. Called once per vertex, before the diffusive flux.
   */
  template <class Scheme, class GhostFunc>
  void FluidInterfaceFluxResidual(const CGeometry* geometry, CSolver** solverContainer, const CConfig* config,
                                  const ScalarFluxOptions& optConv, const ScalarFluxOptions& optVisc,
                                  const GhostFunc& fillGhostExtras);

  /*!
   * \brief Write the outward normal of one vertex into the ghost row and mark the vertex as
   *        contributing a flux.
   * \note Vertex normals point into the domain, the flux convention needs them outward.
   */
  inline void SetGhostGeometry(const CGeometry* geometry, unsigned short marker, unsigned long iVertex) {
    for (auto iDim = 0u; iDim < nDim; ++iDim)
      ghostNormal(iVertex, iDim) = -geometry->vertex[marker][iVertex]->GetNormal(iDim);
    ghostSkip[iVertex] = false;
  }

  /*!
   * \brief Write what the diffusion term of a boundary reads beyond the ghost solution: the
   *        coordinate of the interior point reflected about the boundary, and the interior
   *        gradient mirrored into the ghost row.
   * \param[in] iPoint - Interior point of the vertex.
   * \param[in] jPoint - Point the interior one is reflected about, the vertex's normal neighbor.
   */
  inline void SetGhostDiffusionState(const CGeometry* geometry, unsigned long iVertex, unsigned long iPoint,
                                     unsigned long jPoint) {
    su2double coordReflected[MAXNDIM];
    GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(jPoint), geometry->nodes->GetCoord(iPoint),
                                       coordReflected);
    for (auto iDim = 0u; iDim < nDim; ++iDim) ghostCoord(iVertex, iDim) = coordReflected[iDim];

    auto ghostGrad = ghostNodes->GetGradient(iVertex);
    const auto interiorGrad = nodes->GetGradient(iPoint);
    for (auto iVar = 0u; iVar < nVar; ++iVar)
      for (auto iDim = 0u; iDim < nDim; ++iDim) ghostGrad(iVar, iDim) = interiorGrad(iVar, iDim);
  }

  /*!
   * \brief Resolve the compile-time parameters of a scalar flux kernel, the flow indices, the
   *        dimension and the equation count, from the runtime state, and call f with a CTypeTag of
   *        the resulting scheme type: f is a generic lambda,
   *        `[&](auto tag){ using Scheme = typename decltype(tag)::type; ... }`.
   * \tparam Model - Model class template, e.g. CScalarFlux_SST, taking the four parameters of
   *         CUpwScalarBase: value type, flow indices, dimension and equation count.
   * \tparam nVarList - Equation counts to instantiate. Dynamic matches any count, a static one is
   *         taken when it equals the solver's nVar; the counts are tried in the order given.
   * \note NEMO is not one of the index branches: transported scalars are rejected for it at
   *       configuration.
   */
  template <template <class, class, int, size_t> class Model, size_t... nVarList, class F>
  void DispatchScheme(const CConfig* config, F&& f) {
    if (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) {
      DispatchDim<Model, CIncEulerVariable::CIndices<unsigned short>, nVarList...>(std::forward<F>(f));
    } else {
      DispatchDim<Model, CEulerVariable::CIndices<unsigned short>, nVarList...>(std::forward<F>(f));
    }
  }

 private:
  template <template <class, class, int, size_t> class Model, class Indices, size_t... nVarList, class F>
  void DispatchDim(F&& f) {
    if (nDim == 2) {
      DispatchEqnCount<Model, Indices, 2, nVarList...>(std::forward<F>(f));
    } else {
      DispatchEqnCount<Model, Indices, 3, nVarList...>(std::forward<F>(f));
    }
  }

  /*--- Recursion over the candidate equation counts, ending on the empty list. ---*/
  template <template <class, class, int, size_t> class Model, class Indices, int nDim_, class F>
  void DispatchEqnCount(F&&) {
    SU2_MPI::Error("The equation count of this model has no instantiation.", CURRENT_FUNCTION);
  }

  template <template <class, class, int, size_t> class Model, class Indices, int nDim_, size_t nVar_, size_t... others,
            class F>
  void DispatchEqnCount(F&& f) {
    if (nVar_ == DYNAMIC || nVar_ == nVar) {
      f(CTypeTag<Model<su2double, Indices, nDim_, nVar_>>{});
    } else {
      DispatchEqnCount<Model, Indices, nDim_, others...>(std::forward<F>(f));
    }
  }

  /*!
   * \brief Compute a suitable under-relaxation parameter to limit the change in the solution variables over
   * a nonlinear iteration for stability. Default value 1.0 set in ctor of CScalarVariable.
   * \param[in] config - Definition of the particular problem.
   */
  virtual void ComputeUnderRelaxationFactor(CSolver** solverContainer, const CConfig* config) {}

 public:
  /*!
   * \brief Numerics object of the solver for a term and a thread.
   * \param[in] term - Position of the term (CONV_TERM, VISC_TERM, ...).
   * \param[in] thread - Thread.
   * \return The object, or nullptr if the solver has none for the term.
   */
  inline CNumerics* GetNumerics(unsigned short term, int thread) const final {
    return numericsContainer.Get(term, thread);
  }

  /*!
   * \brief Destructor of the class.
   */
  ~CScalarSolver() override;

  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] flowSolver - Flow solver the boundary ghost states mirror, null for a solver that
   *            has no flow to read (the heat equation on a solid zone).
   */
  CScalarSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, bool conservative, bool boundedScalar,
                LinearSolverMode linearSolverMode = LinearSolverMode::STANDARD);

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
   * \brief Impose the Symmetry Plane boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  inline void BCSymPlane(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                         CNumerics* viscNumerics, CConfig* config, unsigned short marker) override {
    /*--- Convective and viscous fluxes across symmetry plane are equal to zero. ---*/
  }

  /*!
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
    /*--- Convective fluxes across euler wall are equal to zero. ---*/
  }

  /*!
   * \brief Impose the boundary condition using characteristic recostruction.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] valMarker - Surface marker where the boundary condition is applied.
   */
  void BCRiemann(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                 CConfig* config, unsigned short valMarker) final;

  /*!
   * \brief Impose the supersonic inlet boundary condition (same as inlet, see BC_Inlet).
   */
  void BCSupersonicInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                         CNumerics* viscNumerics, CConfig* config, unsigned short marker) final {
    BCInlet(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
  }

  /*!
   * \brief Impose the supersonic outlet boundary condition (same as outlet, see BC_Outlet).
   */
  void BCSupersonicOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                          CNumerics* viscNumerics, CConfig* config, unsigned short marker) final {
    BCOutlet(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
  }

  /*!
   * \brief Impose a periodic boundary condition by summing contributions from the complete control volume.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void BCPeriodic(CGeometry* geometry, CSolver** solverContainer, CNumerics* numerics, CConfig* config) final;

  /*!
   * \brief Impose the fluid interface boundary condition using transfer data.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                        CNumerics* viscNumerics, CConfig* config) override {
    /*--- By default instantiate the generic implementation w/o extra variables, derived solvers can override. ---*/
    BCFluidInterfaceImpl([](unsigned long) {}, geometry, solverContainer, convNumerics, viscNumerics, config);
  }

  /*!
   * \brief Set the solution using the Freestream values.
   * \param[in] config - Definition of the particular problem.
   */
  inline void SetFreeStreamSolution(const CConfig* config) final {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
      nodes->SetSolution(iPoint, solutionInf);
    }
    END_SU2_OMP_FOR
  }

  /*!
   * \brief This base implementation simply copies the time step of the flow solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Index of the current iteration.
   */
  void SetTimeStep(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                   unsigned long iteration) override;

  /*!
   * \brief Prepare an implicit iteration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void PrepareImplicitIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) final;

  /*!
   * \brief Complete an implicit iteration.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void CompleteImplicitIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) final;

  /*!
   * \brief Update the solution using the explicit Euler scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ExplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) final;

  /*!
   * \brief Update the solution using an implicit solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitEulerIteration(CGeometry* geometry, CSolver** solverContainer, CConfig* config) override;

  /*!
   * \brief Set the total residual adding the term that comes from the Dual Time-Stepping Strategy.
   * \param[in] geometry - Geometric definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void SetResidualDualTime(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iRKStep,
                           unsigned short iMesh, unsigned short runTimeEqSystem) override;

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) override = 0;

  /*!
   * \brief Scalar solvers support OpenMP+MPI.
   */
  inline bool GetHasHybridParallel() const override { return true; }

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
   * \brief Allocates the final pointer of SlidingState depending on how many donor vertex donate to it. That number is
   * stored in SlidingStateNodes[val_marker][val_vertex]. \param[in] marker   - marker index \param[in] vertex   -
   * vertex index
   */
  inline void SetSlidingStateStructure(unsigned short marker, unsigned long vertex) final {
    int iVar;

    for (iVar = 0; iVar < nVar + 1; iVar++) {
      if (slidingState[marker][vertex][iVar] != nullptr) delete[] slidingState[marker][vertex][iVar];
    }

    for (iVar = 0; iVar < nVar + 1; iVar++)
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
};
