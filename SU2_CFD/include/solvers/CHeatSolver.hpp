/*!
 * \file CHeatSolver.hpp
 * \brief Headers of the CHeatSolver class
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

#include "CScalarSolver.hpp"
#include "../variables/CHeatVariable.hpp"

/*!
 * \class CHeatSolver
 * \brief Main class for defining the finite-volume heat solver.
 * \author O. Burghardt
 * \version 8.5.0 "Harrier"
 */
class CHeatSolver final : public CScalarSolver<CHeatVariable> {
protected:
  static constexpr size_t MAXNDIM = 3; /*!< \brief Max number of space dimensions, used in some static arrays. */
  static constexpr size_t MAXNVAR = 1; /*!< \brief Max number of variables, for static arrays. */

  const bool flow; /*!< \brief Use solver as a scalar transport equation of Temperature for the inc solver. */

  su2double globalDeltaTime = 0.0, globalDeltaUnstTimeND = 0.0;

  vector<vector<su2double>> heatFlux;
  vector<su2double> heatFluxPerMarker;
  su2double totalHeatFlux;
  su2double allBoundHeatFlux;
  vector<su2double> averageTPerMarker;
  su2double totalAverageT;
  su2double allBoundAverageT;
  vector<su2double> surfaceAreas;
  su2double totalHeatFluxAreas;
  su2double totalHeatFluxAreasMonitor;
  vector<su2activematrix> conjugateVar;

  /*!
   * \brief Applies an isothermal condition to a vertex of a marker.
   */
  void IsothermalBoundaryCondition(CGeometry *geometry, CSolver *flowSolver, const CConfig *config,
                                   unsigned short iMarker, unsigned long iVertex, const su2double& temperature) {

    const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
    if (!geometry->nodes->GetDomain(iPoint)) return;

    const bool implicit = config->GetKindTimeIntScheme() == EULER_IMPLICIT;
    const su2double constDiffusivity = config->GetThermalDiffusivity();

    const auto pointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

    const auto* normal = geometry->vertex[iMarker][iVertex]->GetNormal();
    const su2double area = GeometryToolbox::Norm(nDim, normal);

    const auto* coordI = geometry->nodes->GetCoord(iPoint);
    const auto* coordJ = geometry->nodes->GetCoord(pointNormal);
    const su2double distIj = GeometryToolbox::Distance(nDim, coordI, coordJ);

    const su2double dTdn = -(nodes->GetTemperature(pointNormal) - temperature) / distIj;

    su2double thermalDiffusivity = constDiffusivity;
    if (flow) {
      thermalDiffusivity =
          flowSolver->GetNodes()->GetThermalConductivity(iPoint) / flowSolver->GetNodes()->GetSpecificHeatCp(iPoint);
    }
    linSysRes(iPoint, 0) -= thermalDiffusivity * dTdn * area;

    if (implicit) {
      su2double valJacobianI[1][1] = {{-thermalDiffusivity / distIj * area}};
      jacobian.SubtractBlock2Diag(iPoint, valJacobianI);
    }
  }

public:

  /*!
   * \brief Constructor of the class.
   */
  CHeatSolver(CGeometry *geometry, CConfig *config, const CSolver* flowSolver, unsigned short iMesh);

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
                      unsigned short iMesh) override;

  /*!
   * \brief Resolve the compile-time parameters of CScalarFlux_Heat and run one of this solver's
   *        boundaries through the shared boundary flux pass.
   * \param[in] opt - Flags of the boundary, from one of ScalarFluxOptions' named constructors.
   */
  void BoundaryFlux(CGeometry* geometry, CSolver** solverContainer, CConfig* config, const ScalarFluxOptions& opt,
                    unsigned short valMarker);

  /*!
   * \brief Diffusion for solid conduction, called unconditionally unlike Upwind_Residual. A no-op
   *        for a fluid zone, where diffusion was already computed together with convection.
   */
  void ViscousResidual(CGeometry *geometry,
                        CSolver **solverContainer,
                        CNumerics **numericsContainer,
                        CConfig *config,
                        unsigned short iMesh,
                        unsigned short iRKStep) override;

 /*!
   * \brief Source term computation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void SourceResidual(CGeometry *geometry, CSolver **solverContainer,  CNumerics **numericsContainer,
                       CConfig *config, unsigned short iMesh) override ;


  void SetHeatfluxAreas(CGeometry *geometry, CConfig *config) override;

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
   * \brief Impose the far-field boundary condition.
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
                    unsigned short marker) override;

  /*!
   * \brief Impose the fluid interface (sliding mesh) boundary condition, via the
   *        CScalarFlux_Heat edge kernel.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] convNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] viscNumerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   */
  void BCFluidInterface(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics,
                          CNumerics *viscNumerics, CConfig *config) override;

  /*!
   * \brief Impose the (received) conjugate heat variables.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Surface marker where the boundary condition is applied.
   */
  void BCConjugateHeatInterface(CGeometry *geometry,
                                  CSolver **solverContainer,
                                  CNumerics *numerics,
                                  CConfig *config,
                                  unsigned short marker) override;

  /*!
   * \brief Set the conjugate heat variables.
   * \param[in] marker        - marker index
   * \param[in] vertex        - vertex index
   * \param[in] posVar           - variable position (in vector of all conjugate heat variables)
   */
  inline su2double GetConjugateHeatVariable(unsigned short marker,
                                            unsigned long vertex,
                                            unsigned short posVar) const override {
    return conjugateVar[marker][vertex][posVar];
  }

  /*!
   * \brief Set the conjugate heat variables.
   * \param[in] marker        - marker index
   * \param[in] vertex        - vertex index
   * \param[in] posVar           - variable position (in vector of all conjugate heat variables)
   * \param[in] relaxation factor - relaxation factor for the change of the variables
   * \param[in] var           - value of the variable
   */
  inline void SetConjugateHeatVariable(unsigned short marker,
                                       unsigned long vertex,
                                       unsigned short posVar,
                                       su2double relaxationFactor,
                                       su2double var) override {
    conjugateVar[marker][vertex][posVar] = relaxationFactor*var + (1.0-relaxationFactor)*conjugateVar[marker][vertex][posVar];
  }


  /*!
   * \brief Evaluate heat-flux related objectives.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void HeatFluxes(CGeometry *geometry,
                   CSolver **solverContainer,
                   CConfig *config) override;

  /*!
   * \brief Get value of the heat load (integrated heat flux).
   * \return Value of the heat load (integrated heat flux).
   */
  inline su2double GetTotalHeatFlux() const override { return totalHeatFlux; }

  /*!
   * \brief Get value of the integral-averaged temperature.
   * \return Value of the integral-averaged temperature.
   */
  inline su2double GetTotalAvgTemperature() const override { return totalAverageT; }

  /*!
   * \brief Compute objective output
   * \param[in] config - Definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   */
  void EvaluateObjFunc(const CConfig *config, CSolver**) override {
    const auto weight = config->GetWeightObjFunc(0);

    switch (config->GetKindObjFunc()) {
      case TOTAL_HEATFLUX:
        totalComboObj = weight * totalHeatFlux;
        break;
      case AVG_TEMPERATURE:
        totalComboObj = weight * totalAverageT;
        break;
      case CUSTOM_OBJFUNC:
        totalComboObj = weight * totalCustomObjFunc;
        break;
      default:
        totalComboObj = 0.0;
    }
  }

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
   * \brief Set the total residual adding the term that comes from the Dual Time-Stepping Strategy.
   * \param[in] geometry - Geometric definition of the problem.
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
                            unsigned short runTimeEqSystem) override;

  /*!
   * \brief Get the heat flux.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \param[in] vertex - Vertex of the marker <i>val_marker</i> where the coefficient is evaluated.
   * \return Value of the heat flux.
   */
  inline su2double GetHeatFlux(unsigned short marker, unsigned long vertex) const override {
    return heatFlux[marker][vertex];
  }
};
