/*!
 * \file CDiscAdjDeformationDriver.hpp
 * \brief Headers of the main subroutines for driving the projection of sensitivities.
 * \author T. Economon, H. Kline, R. Sanchez, A. Gastaldi, H. Patel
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

#include "../../../Common/include/fem/fem_geometry_structure.hpp"
#include "../../../Common/include/parallelization/mpi_structure.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../SU2_CFD/include/drivers/CDriverBase.hpp"

class CDiscAdjDeformationDriver : public CDriverBase {
 protected:
  su2double** gradient;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] confFile - Configuration file name.
   * \param[in] mpiCommunicator - MPI communicator for SU2.
   */
  CDiscAdjDeformationDriver(char* confFile, SU2_Comm mpiCommunicator);

  /*!
   * \brief Preprocess the driver data (includes solution allocation and initialization).
   */
  void Preprocess();

  /*!
   * \brief Launch the driver computation.
   */
  void Run() override;

  /*!
   * \brief Deallocation routine.
   */
  void Finalize() override;

 protected:
  /*!
   * \brief Read in the config and mesh files.
   */
  void InputPreprocessing();

  /*!
   * \brief Construction of the edge-based data structure.
   */
  void GeometricalPreprocessing();

  /*!
   * \brief Preprocess the output container.
   */
  void OutputPreprocessing();

  /*!
   * \brief Projection of the surface sensitivity using finite differences (FD).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement class of the problem.
   * \param[in] Gradient_file - Output file to store the gradient data.
   */
  void SetProjectionFD(CGeometry* geometry, CConfig* config, CSurfaceMovement* surfaceMovement, su2double** gradient);

  /*!
   * \brief Projection of the surface sensitivity using algorithmic differentiation (AD).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] surfaceMovement - Surface movement class of the problem.
   * \param[in] Gradient_file - Output file to store the gradient data.
   */
  void SetProjectionAD(CGeometry* geometry, CConfig* config, CSurfaceMovement* surfaceMovement, su2double** gradient);

  /*!
   * \brief Prints the gradient information to a file.
   * \param[in] gradient - The gradient data.
   * \param[in] config - Definition of the particular problem.
   * \param[in] gradientFile - Output file to store the gradient data.
   */
  void OutputGradient(su2double** gradient, CConfig* config, ofstream& gradientFile);

  /*!
   * \brief Write the sensitivity (including mesh sensitivity) computed with the discrete adjoint method
   *  on the surface and in the volume to a file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] valNZone - Number of Zones.
   */
  void SetSensitivityFiles(CGeometry**** geometry, CConfig** config, unsigned short valNZone);

  /*!
   * \brief Treatment of derivatives with the Sobolev smoothing solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] gridMovement - Volumetric movement class of the problem.
   */
  void DerivativeTreatmentMeshSensitivity(CGeometry* geometry, CConfig* config, CVolumetricMovement* gridMovement);

  /*!
   * \brief Treatment of derivatives with the Sobolev smoothing solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] gridMovement - Volumetric movement class of the problem.
   * \param[in] surfaceMovement - Surface movement class of the problem.
   * \param[in] gradient - Output array to store the gradient data.
   */
  void DerivativeTreatmentGradient(CGeometry* geometry, CConfig* config, CVolumetricMovement* gridMovement,
                                   CSurfaceMovement* surfaceMovement, su2double** gradient);
};
