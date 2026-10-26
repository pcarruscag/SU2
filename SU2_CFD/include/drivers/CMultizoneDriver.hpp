/*!
 * \file CMultizoneDriver.hpp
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

#include "CDriver.hpp"

/*!
 * \class CMultizoneDriver
 * \ingroup Drivers
 * \brief Class for driving zone-specific iterations.
 * \author R. Sanchez, O. Burghardt
 * \version 8.5.0 "Harrier"
 */
class CMultizoneDriver : public CDriver {
protected:

  bool fsi;
  bool cht;

  unsigned long timeIter;

  unsigned short *nVarZone;
  su2double **initRes,      /*!< \brief Stores the initial residual. */
            **residual,      /*!< \brief Stores the current residual. */
            **residualRel;  /*!< \brief Stores the residual relative to the initial. */

  su2double flowCriteria,
            flowCriteriaRel,
            structureCriteria,
            structureCriteriaRel;

  bool *prefixedMotion;     /*!< \brief Determines if a fixed motion is imposed in the config file. */

  /*!
   * \brief Perform a dynamic mesh deformation, including grid velocity computation and update of the multigrid structure.
   */
  void DynamicMeshUpdate(unsigned short valIZone, unsigned long timeIter);

  /*!
   * \brief Use a corrector step to prevent convergence issues.
   */
  void Corrector(unsigned short valIZone);

  /*!
   * \brief Run a Block Gauss-Seidel iteration in all physical zones.
   */
  void RunGaussSeidel();

  /*!
   * \brief Run a Block-Jacobi iteration in all physical zones.
   */
  void RunJacobi();

  /*!
   * \brief Routine to provide all the desired physical transfers between the different zones during one iteration.
   * \return Boolean that determines whether the mesh needs to be updated for this particular transfer
   */
  bool TransferData(unsigned short donorZone, unsigned short targetZone);

  /*!
   * \brief Check the convergence at the outer level.
   */
  bool OuterConvergence(unsigned long outerIter);

  /*!
   * \brief  Returns whether all specified windowed-time-averaged ouputs have been converged
   * \return Boolean indicating whether the problem is converged.
   */
  virtual bool GetTimeConvergence() const;

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] confFile - Configuration file name.
   * \param[in] valNZone - Total number of zones.
   * \param[in] mpiCommunicator - MPI communicator for SU2.
   */
  CMultizoneDriver(char* confFile,
             unsigned short valNZone,
             SU2_Comm mpiCommunicator);

  /*!
   * \brief Destructor of the class.
   */
  ~CMultizoneDriver() override;

  /*!
   * \brief [Overload] Launch the computation for multizone problems.
   */
  void StartSolver() override;

  /*!
   * \brief Preprocess the multizone iteration.
   */
  void Preprocess(unsigned long timeIter) override;

  /*!
   * \brief Solves one time iteration.
   */
  void Run() override {
    switch (driverConfig->GetKindMZSolver()){
      case EnumMultizone::MZ_BLOCK_GAUSS_SEIDEL: RunGaussSeidel(); break;  // Block Gauss-Seidel iteration
      case EnumMultizone::MZ_BLOCK_JACOBI: RunJacobi(); break;             // Block-Jacobi iteration
    }
  }

  /*!
   * \brief Placeholder for post processing operations to make the interface
   * of this driver identical to CSinglezoneDriver.
   */
  void Postprocess() {}

  /*!
   * \brief Update the dual-time solution within multiple zones.
   */
  void Update() override;

  /*!
   * \brief Output the solution in solution file.
   */
  void Output(unsigned long timeIter) override;

  /*!
   * \brief Perform a dynamic mesh deformation, included grid velocity computation and the update of the multigrid structure (multiple zone).
   */
  void DynamicMeshUpdate(unsigned long timeIter) override;

  /*!
   * \brief Check if simulation converged and return appropriate boolean.
   * \param[in] timeIter - Current time iteration.
   * \return Boolean that indicates to stop the iteration loop.
   */
  bool Monitor(unsigned long timeIter) override;
};
