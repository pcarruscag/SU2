/*!
 * \file CIteration.hpp
 * \brief Headers of the iteration classes used by SU2_CFD.
 *        Each CIteration class represents an available physics package.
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

#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../../Common/include/grid_movement/CSurfaceMovement.hpp"
#include "../../../Common/include/grid_movement/CVolumetricMovement.hpp"
#include "../../../Common/include/grid_movement/CFreeFormDefBox.hpp"
#include "../../../Common/include/parallelization/mpi_structure.hpp"
#include "../integration/CIntegration.hpp"
#include "../output/CTurboOutput.hpp"

using namespace std;

class COutput;

/*!
 * \class CIteration
 * \ingroup Drivers
 * \brief Parent class for defining a single iteration of a physics problem.
 * \author T. Economon
 */
class CIteration {
 protected:
  const int rank,             /*!< \brief MPI Rank. */
      size;                   /*!< \brief MPI Size. */
  const unsigned short nZone; /*!< \brief Total number of zones in the problem. */
  const unsigned short nInst; /*!< \brief Total number of instances in the problem. */

  const bool multizone, /*!< \brief Flag for multizone problems. */
      singlezone;       /*!< \brief Flag for singlezone problems. */

  su2double startTime{0.0}, /*!< \brief Tracking wall time. */
      stopTime{0.0}, usedTime{0.0};

  std::shared_ptr<CTurbomachineryStagePerformance>
      turbomachineryStagePerformance; /*!< \brief turbo stage performance calculator. */
 public:
  /*!
   * \brief Constructor of the class.
   */
  explicit CIteration(const CConfig* config)
      : rank(SU2_MPI::GetRank()),
        size(SU2_MPI::GetSize()),
        nZone(config->GetnZone()),
        nInst(config->GetnTimeInstances()),
        multizone(config->GetMultizoneProblem()),
        singlezone(!multizone) {}

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CIteration(void) = default;

  /*!
   * \brief Updates the positions and grid velocities for dynamic meshes between physical time steps.
   * \author T. Economon
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] intIter - Current psuedo time iteration number.
   * \param[in] timeIter - Current physical time iteration number.
   */
  virtual void SetGridMovement(CGeometry** geometry, CSurfaceMovement* surfaceMovement,
                               CVolumetricMovement* gridMovement, CSolver*** solver, CConfig* config,
                               unsigned long intIter, unsigned long timeIter);
  /*!
   * \brief Run the mesh deformation algorithms.
   * \author R. Sanchez
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] configContainer - Definition of the particular problem.
   * \param[in] kindRecording - Current kind of recording.
   */
  void SetMeshDeformation(CGeometry** geometry, CSolver** solverContainer, CNumerics*** numericsContainer,
                          CConfig* configContainer, RECORDING kindRecording);

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Preprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                          CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                          CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                          unsigned short iInst) {}

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Iterate(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                       CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                       CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                       unsigned short iInst) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   * \param[in] crossTerm - Boolean for CrossTerm.
   */
  virtual void IterateDiscAdj(CGeometry**** geometry, CSolver***** solver, CConfig** config, unsigned short iZone,
                              unsigned short iInst, bool crossTerm) {}

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Solve(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                     CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                     CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                     unsigned short iInst) {}

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Update(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                      CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                      CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                      unsigned short iInst) {}

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Predictor(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                         CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                         CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                         unsigned short iInst) {}

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Relaxation(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                          CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                          CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                          unsigned short iInst) {}

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual bool Monitor(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                       CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                       CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                       unsigned short iInst) {
    return false;
  }
  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] innerIter - Current psuedo time iteration number.
   * \param[in] stopCalc - Boolean storing whether to stop the simulation
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  void Output(COutput* output, CGeometry**** geometry, CSolver***** solver, CConfig** config, unsigned long innerIter,
              bool stopCalc, unsigned short iZone, unsigned short iInst);

  /*!
   * \brief A virtual member.
   * \param[in] output - Pointer to the COutput class.
   * \param[in] integration - Container vector with all the integration methods.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement classes of the problem.
   * \param[in] gridMovement - Volume grid movement classes of the problem.
   * \param[in] ffdBox - FFD FFDBoxes of the problem.
   * \param[in] iZone - Index of the zone.
   * \param[in] iInst - Index of the instantiation.
   */
  virtual void Postprocess(COutput* output, CIntegration**** integration, CGeometry**** geometry, CSolver***** solver,
                           CNumerics****** numerics, CConfig** config, CSurfaceMovement** surfaceMovement,
                           CVolumetricMovement*** gridMovement, CFreeFormDefBox*** ffdBox, unsigned short iZone,
                           unsigned short iInst) {}

  virtual void InitializeAdjoint(CSolver***** solver, CGeometry**** geometry, CConfig** config, unsigned short iZone,
                                 unsigned short iInst) {}

  virtual void RegisterInput(CSolver***** solver, CGeometry**** geometry, CConfig** config, unsigned short iZone,
                             unsigned short iInst, RECORDING kindRecording) {}

  virtual void SetDependencies(CSolver***** solver, CGeometry**** geometry, CNumerics****** numerics, CConfig** config,
                               unsigned short iZone, unsigned short iInst, RECORDING kindRecording) {}

  virtual void RegisterOutput(CSolver***** solver, CGeometry**** geometry, CConfig** config, unsigned short iZone,
                              unsigned short iInst) {}

  /*!
   * \brief Computes turboperformance.
   */
  void ComputeTurboPerformance(CSolver***** solver, CGeometry**** geometryContainer, CConfig** configContainer);

  /*!
   * \brief Initialises turboperformance classes.
   */
  void InitTurboPerformance(CGeometry* geometry, CConfig** config, CFluidModel* fluid, unsigned short iZone);

  inline su2vector<std::shared_ptr<CTurboOutput>> GetBladesPerformanceVector(CSolver***** solver,
                                                                             unsigned short nBladeRow) {
    su2vector<std::shared_ptr<CTurboOutput>> bladePerformances(nBladeRow);
    for (auto iBladeRow = 0u; iBladeRow < nBladeRow; iBladeRow++) {
      bladePerformances[iBladeRow] = solver[iBladeRow][INST_0][MESH_0][FLOW_SOL]->GetTurboBladePerformance();
    }
    return bladePerformances;
  }
};
