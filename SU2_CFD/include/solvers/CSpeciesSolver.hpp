/*!
 * \file CSpeciesSolver.hpp
 * \brief Headers of the CSpeciesSolver class
 * \author T. Kattmann.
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
#include "../variables/CSpeciesVariable.hpp"
#include "CScalarSolver.hpp"

/*!
 * \brief Main class for defining the species transport solver.
 * \author T. Kattmann.
 * \ingroup Scalar_Transport
 */
class CSpeciesSolver : public CScalarSolver<CSpeciesVariable> {
 protected:
  unsigned short inletPosition;             /*!< \brief Column index for scalar variables in inlet files. */
  vector<su2activematrix> inletSpeciesVars; /*!< \brief Species variables at inlet profiles. */
  vector<su2activematrix> wallSpeciesVars;  /*!< \brief Species variables at  profiles. */
  vector<su2matrix<su2double>> customBoundaryScalar;

  /*!
   * \brief Resolve the compile-time parameters of CScalarFlux_Species and run one of this solver's
   *        boundaries through the shared boundary flux pass.
   * \param[in] opt - Flags of the boundary, from one of ScalarFluxOptions' named constructors.
   */
  void BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config, const ScalarFluxOptions& opt,
                    unsigned short valMarker);

 public:
  /*!
   * \brief Constructor of the class.
   */
  CSpeciesSolver();

  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  CSpeciesSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, unsigned short iMesh);

  /*!
   * \brief Creates the numerics objects of the solver, one per term and per thread.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void InstantiateNumerics(const CGeometry* geometry, CConfig* config, unsigned short iMesh) override;

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iter - Current external iteration number.
   * \param[in] updateGeo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) final;

  void Initialize(CGeometry* geometry, CConfig* config, unsigned short iMesh, unsigned short nVar);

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
   * \brief Compute the spatial integration using the CScalarFlux_Species edge kernel, which
   *        computes and writes both the convective and the diffusive term of every edge.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Unused, kept only for the boundary conditions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer, CConfig* config,
                      unsigned short iMesh) override;

  /*!
   * \brief Impose the inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCInlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
               CConfig* config, unsigned short marker) override;

  /*!
   * \brief Store of a set of provided inlet profile values at a vertex.
   * \param[in] inlet - vector containing the inlet values for the current vertex.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   */
  void SetInletAtVertex(const su2double* inlet, unsigned short iMarker, unsigned long iVertex) override;

  /*!
   * \brief Get the set of values imposed at an inlet.
   * \param[in] iMarker - Index of the surface marker.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in,out] inlet - vector returning the inlet values for the current vertex.
   * \return Value of the face area at the vertex.
   */
  su2double GetInletAtVertex(unsigned short iMarker, unsigned long iVertex, const CGeometry* geometry,
                             su2double* inlet) const override;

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
   * \brief Impose the outlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCOutlet(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                CConfig* config, unsigned short marker) final;

  /*!
   * \brief Impose the far-field boundary condition, via the CScalarFlux_Species edge kernel.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] viscNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCFarField(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                  CConfig* config, unsigned short marker) final;

  /*!
   * \brief Impose the isothermal wall Dirichlet boundary condition (value).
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
   * \brief Impose the heat flux Neumann wall boundary condition (flux).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCHeatFluxWall(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics, CNumerics* viscNumerics,
                      CConfig* config, unsigned short marker) override;

  /*!
   * \brief Generic wall boundary condition implementation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCWallGeneric(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker);

  /*--- Note that BC_Sym_Plane, BC_HeatFlux_Wall, BC_Isothermal_Wall are all treated as zero-flux BC for the
   * mass-factions, which can be fulfilled by no additional residual contribution on these nodes.
   * If a specified mass-fractions flux (like BC_HeatFlux_Wall) or a constant mass-fraction on the boundary
   * (like BC_Isothermal_Wall) are implemented the respective CHeatSolver implementations can act as a  starting
   * point ---*/

  /*!
   * \brief Source term computation for axisymmetric flow.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Container for description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SourceResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer, CConfig* config,
                      unsigned short iMesh) override;

  /*!
   * \brief Set the initial condition for the Species transport problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] timeIter - Time iteration.
   */
  void SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                           unsigned long timeIter) override;

  /*!
   * \brief Impose the fluid interface (sliding mesh) boundary condition, via the
   *        CScalarFlux_Species edge kernel. The convective term is a per-donor weighted average,
   *        computed in the same pass that fills the ghost row of each donor; the diffusive term is
   *        computed once per vertex, after the donor loop, from the interior point's own
   *        diffusivity mirrored into the ghost row, so both sides of the edge diffuse with it.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] viscNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   */
  void BCFluidInterface(CGeometry* geometry, CSolver** solverContainer, CNumerics* convNumerics,
                        CNumerics* viscNumerics, CConfig* config) final;

  /*!
   * \brief Set custom boundary scalar values from Python.
   * \param[in] marker - Boundary marker index
   * \param[in] vertex - Boundary vertex index
   * \param[in] valCustomBoundaryScalar - Vector of scalar values
   */
  inline void SetCustomBoundaryScalar(unsigned short marker, unsigned long vertex,
                                      vector<passivedouble> valCustomBoundaryScalar) final {
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      customBoundaryScalar[marker](vertex, iVar) = valCustomBoundaryScalar[iVar];
    }
  }
};
