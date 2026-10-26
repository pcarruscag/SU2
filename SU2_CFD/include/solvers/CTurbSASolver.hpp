/*!
 * \file CTurbSASolver.hpp
 * \brief Headers of the CTurbSASolver class
 * \author A. Bueno.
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

#include "CTurbSolver.hpp"

/*!
 * \class CTurbSASolver
 * \brief Main class for defining the turbulence model solver.
 * \ingroup Turbulence_Model
 * \author A. Bueno.
 */

class CTurbSASolver final : public CTurbSolver {
private:

  su2double nuTildeEngine[4] = {0.0};
  su2double nuTildeActDisk[4] = {0.0};

  /*!
   * \brief A virtual member.
   * \param[in] solver - Solver container
   * \param[in] geometry - Geometrical definition.
   * \param[in] config - Definition of the particular problem.
   */
  void SetDESLengthScale(CSolver** solver,
                          CGeometry *geometry,
                          CConfig *config);

  /*!
   * \brief Mark the points that are located inside the box where the Stochastic Backscatter Model is active.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition.
   */
  void SetBackscatterInBox(CConfig *config, CGeometry* geometry);

  /*!
   * \brief Update the source terms of the stochastic equations (Stochastic Backscatter Model).
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition.
   */
  void SetLangevinSourceTerms(CConfig *config, CGeometry* geometry);

  /*!
   * \brief Apply Laplacian smoothing to the source terms in Langevin equations (Stochastic Backscatter Model).
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition.
   */
  void SmoothLangevinSourceTerms(CConfig* config, CGeometry* geometry);

  /*!
   * \brief Compute nu tilde from the wall functions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void SetTurbVarsWF(CGeometry *geometry,
                     CSolver **solverContainer,
                     const CConfig *config,
                     unsigned short marker);

  /*!
   * \brief Compute a suitable under-relaxation parameter to limit the change in the solution variables over
   * a nonlinear iteration for stability.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeUnderRelaxationFactor(CSolver** solverContainer, const CConfig *config) final;

  /*!
   * \brief Resolve the compile-time parameters of CScalarFlux_SA and run one of this solver's
   *        boundaries through the shared boundary flux pass.
   * \param[in] opt - Flags of the boundary, from one of ScalarFluxOptions' named constructors.
   */
  void BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config, const ScalarFluxOptions& opt,
                    unsigned short valMarker);

public:
  /*!
   * \brief Constructor.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] fluidModel
   */
  CTurbSASolver(CGeometry *geometry, CConfig *config, const CSolver* flowSolver, unsigned short iMesh,
                CFluidModel* fluidModel);

  /*!
   * \brief Destructor of the class.
   */
  ~CTurbSASolver() override = default;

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
  void Preprocessing(CGeometry *geometry,
                     CSolver **solverContainer,
                     CConfig *config,
                     unsigned short iMesh,
                     unsigned short iRKStep,
                     unsigned short runTimeEqSystem,
                     bool output) override;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void Postprocessing(CGeometry *geometry,
                      CSolver **solverContainer,
                      CConfig *config,
                      unsigned short iMesh) override;

  /*!
   * \brief Compute the spatial integration using the CScalarFlux_SA edge kernel, which computes
   *        and writes both the convective and the diffusive term of every edge.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Unused, kept only for the boundary conditions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void UpwindResidual(CGeometry* geometry, CSolver** solverContainer, CNumerics** numericsContainer,
                       CConfig* config, unsigned short iMesh) override;

  /*!
   * \brief Impose the Far Field boundary condition, via the CScalarFlux_SA edge kernel.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] viscNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCFarField(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics,
                    CNumerics *viscNumerics, CConfig *config, unsigned short marker) override;

  /*!
   * \brief Source term computation.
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
   * \brief Source term computation.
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
                       unsigned short iMesh) override;

  /*!
   * \brief Impose the Navier-Stokes wall boundary condition.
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
   * \brief Impose the Navier-Stokes wall boundary condition.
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
                unsigned short marker) override;

  /*!
   * \brief Impose the inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCInletTurbo(CGeometry *geometry,
                      CSolver **solverContainer,
                      CNumerics *convNumerics,
                      CNumerics *viscNumerics,
                      CConfig *config,
                      unsigned short marker) override;

  /*!
   * \brief Impose the inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Description of the numerical method.
   * \param[in] viscNumerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCInletMixingPlane(CGeometry *geometry,
                            CSolver **solverContainer,
                            CNumerics *convNumerics,
                            CNumerics *viscNumerics,
                            CConfig *config,
                            unsigned short marker) override;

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
                 unsigned short marker) override;

  /*!
   * \brief Impose the engine inflow boundary condition.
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
                        unsigned short marker) override;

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
                        unsigned short marker) override;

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
                        unsigned short marker) override;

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
                  bool inletSurface) override;

  /*!
   * \brief Impose the fluid interface (sliding mesh) boundary condition, via the CScalarFlux_SA
   *        edge kernel. The convective term is a per-donor weighted average, computed in the same
   *        pass that fills the ghost row of each donor; the diffusive term is computed once per
   *        vertex, after the donor loop, from the ghost state the last donor left behind.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] viscNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   */
  void BCFluidInterface(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics,
                          CNumerics *viscNumerics, CConfig *config) override;

  /*!
   * \brief Store of a set of provided inlet profile values at a vertex.
   * \param[in] inlet - vector containing the inlet values for the current vertex.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   */
  void SetInletAtVertex(const su2double *inlet,
                        unsigned short iMarker,
                        unsigned long iVertex) override;

  /*!
   * \brief Get the set of values imposed at an inlet.
   * \param[in] iMarker - Index of the surface marker.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in,out] inlet - vector returning the inlet values for the current vertex.
   * \return Value of the face area at the vertex.
   */
  su2double GetInletAtVertex(unsigned short iMarker, unsigned long iVertex,
                             const CGeometry* geometry, su2double* inlet) const override;

  /*!
   * \brief Set a uniform inlet profile
   *
   * The values at the inlet are set to match the values specified for
   * inlets in the configuration file.
   *
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   */
  void SetUniformInlet(const CConfig* config, unsigned short iMarker) override;

  /*!
   * \brief Get the value of nu tilde at the far-field.
   * \return Value of nu tilde at the far-field.
   */
  inline su2double GetNuTildeInf(void) const override { return solutionInf[0]; }

};
