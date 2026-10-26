/*!
 * \class CDiscAdjMultizoneDriver.hpp
 * \brief Class for driving adjoint multi-zone problems.
 * \author O. Burghardt, P. Gomes, T. Albring, R. Sanchez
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
#include "CMultizoneDriver.hpp"
#include "../../../Common/include/toolboxes/CQuasiNewtonInvLeastSquares.hpp"
#include "../../../Common/include/linear_algebra/CSysSolve.hpp"

/*!
 * \brief Block Gauss-Seidel driver for multizone / multiphysics discrete adjoint problems.
 * \ingroup DiscAdj
 */

class CDiscAdjMultizoneDriver : public CMultizoneDriver {

protected:
  #ifdef CODI_FORWARD_TYPE
    using Scalar = su2double;
  #else
    using Scalar = passivedouble;
  #endif

  /*!
   * \brief Kinds of recordings.
   */
  enum class KindTape {
    FULL_SOLVER_TAPE,         /*!< \brief Entire derivative information for a coupled adjoint
                                          solution update. */
    OBJECTIVE_FUNCTION_TAPE,  /*!< \brief Record only the dependence of the objective function
                                          w.r.t. solver variables (from all zones). */
  };

  /*!
   * \brief Position markers within a tape.
   */
  enum TapePositions {
    START = 0,                    /*!< \brief Beginning of the tape. */
    REGISTERED = 1,               /*!< \brief Solver variables are registered on the tape. */
    DEPENDENCIES = 2,             /*!< \brief Derived values (e.g. gradients) are set. */
    OBJECTIVE_FUNCTION = 3,       /*!< \brief Objective function is set. */
    TRANSFER = 4,                 /*!< \brief Solution data is transferred between coupled solvers of
                                              different physical zones (giving cross contributions). */
    ITERATION_READY = 5           /*!< \brief Until here, all derivative information is gathered so
                                              that it can be connected to a solver update evaluation. */
  };

  RECORDING recordingState = RECORDING::CLEAR_INDICES;      /*!< \brief The kind of recording that the tape currently holds. */

  bool evalTransfer = false;     /*!< \brief Evaluate the transfer section of the tape. */
  su2double objFunc;              /*!< \brief Value of the objective function. */
  AD::Identifier objFuncIndex;   /*!< \brief Index of the value of the objective function. */

  CIteration*** directIteration;       /*!< \brief Array of pointers to the direct iterations. */
  COutput** directOutput;              /*!< \brief Array of pointers to the direct outputs. */
  vector<unsigned short> directNInst;  /*!< \brief Total number of instances in the direct problem. */
  vector<unsigned long> nInnerIter;     /*!< \brief Number of inner iterations for each zone. */
  unsigned long wrtSolFreq = std::numeric_limits<unsigned long>::max(); /*!< \brief File output frequency. */

  su2vector<bool> hasDeformation;  /*!< \brief True if iZone has mesh deformation (used for
                                                lazy evaluation of TRANSFER tape section). */

  /*!< \brief Individual cross-terms of the coupled problem, 5D array [iZone][jZone][iSol](iPoint,iVar).
              The column sum, i.e. along all iZones for each jZone, gives the External (total cross-term)
              for jZone, we need to store all terms to have BGS-type updates with relaxation. */
  vector<vector<vector<su2passivematrix> > > crossTerms;

  /*!< \brief Fixed-Point corrector that can be applied to inner iterations. */
  vector<CQuasiNewtonInvLeastSquares<passivedouble> > fixPtCorrector;

  /*!< \brief Members to use GMRES to drive inner iterations (alternative to quasi-Newton). */
  static constexpr unsigned long KRYLOV_MIN_ITERS = 3;
  const Scalar krylovTol = 0.01;
  vector<CSysSolve<Scalar> > linSolver;
  vector<CSysVector<Scalar> > adjRHS, adjSol;

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] confFile - Configuration file name.
   * \param[in] valNZone - Total number of zones.
   * \param[in] mpiCommunicator - MPI communicator for SU2.
   */
  CDiscAdjMultizoneDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator);

  /*!
   * \brief Destructor of the class.
   */
  ~CDiscAdjMultizoneDriver(void) override;

  /*!
   * \brief [Overload] Launch the computation for discrete adjoint multizone problems.
   */
  void StartSolver() override;

  /*!
   * \brief Preprocess the multizone iteration
   */
  void Preprocess(unsigned long timeIter) override;

  /*!
   * \brief [Overload] Run an discrete adjoint update of all solvers within multiple zones.
   */
  void Run() override;

  /*!
   * \brief Run one inner iteration for a given zone.
   * \return The result of "monitor".
   */
  bool Iterate(unsigned short iZone, unsigned long iInnerIter, bool krylovMode = false);

protected:

  /*!
   * \brief Run inner iterations using a Krylov method (GMRES atm).
   */
  void KrylovInnerIters(unsigned short iZone);

  /*!
   * \brief Evaluate the gradient of the objective function and add to "External".
   * \return "True" if the gradient is numerically 0.
   */
  bool EvaluateObjectiveFunctionGradient();

  /*!
   * \brief Evaluate sensitivites for the current adjoint solution and output files.
   * \param[in] iter - Current outer or time iteration.
   * \param[in] forceWriting - Force file output.
   */
  void EvaluateSensitivities(unsigned long iter, bool forceWriting);

  /*!
   * \brief Setup the matrix of cross-terms. Allocate necessary memory and initialize to zero.
   */
  void InitializeCrossTerms();

  /*!
   * \brief Record one iteration of the primal problem within each zone.
   * \param[in] kindRecording - Kind of variables with respect to which we are recording.
   * \param[in] tapeType - indicator which part of a solution update will be recorded.
   * \param[in] recordZone - zone where solution update will be recorded.
   */
  void SetRecording(RECORDING kindRecording, KindTape tapeType, unsigned short recordZone);

  /*!
   * \brief Transfer data between zones and update grids when required.
   */
  void HandleDataTransfer();

  /*!
   * \brief Run one direct iteration in a zone.
   * \param[in] iZone - Zone in which we run an iteration.
   * \param[in] kindRecording - Kind of variables with respect to which we are recording.
   */
  void DirectIteration(unsigned short iZone, RECORDING kindRecording);

  /*!
   * \brief Set the objective function.
   * \param[in] kindRecording - Kind of variables with respect to which we are recording.
   */
  void SetObjFunction(RECORDING kindRecording);

  /*!
   * \brief Initialize the adjoint value of the objective function.
   */
  void SetAdjObjFunction();

  /*!
   * \brief Summary of all routines to evaluate the adjoints in iZone.
   * \param[in] iZone - Zone in which adjoints are evaluated depending on their (preceding) seeding.
   * \param[in] evalTransfer - Evaluate adjoints of transfer and mesh deformation routines.
   */
  void ComputeAdjoints(unsigned short iZone, bool evalTransfer = true);

  /*!
   * \brief Puts BGSSolution_k back into Solution.
   * \param[in] iZone - Zone index.
   */
  void SetSolutionToBGSSolutionK(unsigned short iZone);

  /*!
   * \brief Puts Solution into BGSSolution_k.
   * \param[in] iZone - Zone index.
   */
  void SetBGSSolutionKToSolution(unsigned short iZone);

  /*!
   * \brief Add Solution vector to External.
   * \param[in] iZone - Zone index.
   */
  void AddSolutionToExternal(unsigned short iZone);

  /*!
   * \brief Puts dual time derivative vector to External.
   */
  void SetExternalToDualTimeDer();

  /*!
   * \brief Add External_Old vector to Solution.
   * \param[in] iZone - Zone index.
   */
  void AddExternalToSolution(unsigned short iZone);

  /*!
   * \brief Puts Solution into SolutionOld.
   * \param[in] iZone - Zone index.
   */
  void SetSolutionOldToSolution(unsigned short iZone);

  /*!
   * \brief Extract contribution of iZone to jZone with BGS relaxation.
   * \param[in] iZone - Source zone (the one that was initialized).
   * \param[in] jZone - Target zone (the one that transfers to iZone in the primal problem).
   */
  void UpdateCrossTerm(unsigned short iZone, unsigned short jZone);

  /*!
   * \brief Compute BGS residuals.
   * \param[in] iZone - Zone where solver residuals are computed.
   */
  void SetResidualBGS(unsigned short iZone);

  /*!
   * \brief gets Convergence on physical time scale, (deactivated in adjoint case)
   * \return false
   */
  inline bool GetTimeConvergence() const override { return false; }

  /*!
   * \brief Get the external of all adjoint solvers in a zone.
   * \param[in] iZone - Index of the zone.
   * \param[out] rhs - Object with interface (iPoint,iVar), set to -external.
   */
  template<class Container>
  void GetAdjointRHS(unsigned short iZone, Container& rhs) const {
    const auto nPoint = geometryContainer[iZone][INST_0][MESH_0]->GetnPoint();
    for (auto iSol = 0u, offset = 0u; iSol < MAX_SOLS; ++iSol) {
      auto solver = solverContainer[iZone][INST_0][MESH_0][iSol];
      if (!(solver && solver->GetAdjoint())) continue;
      const auto& ext = solver->GetNodes()->GetExternal();
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
        for (auto iVar = 0ul; iVar < solver->GetnVar(); ++iVar)
          rhs(iPoint,offset+iVar) = -SU2_TYPE::GetValue(ext(iPoint,iVar));
      offset += solver->GetnVar();
    }
  }

  /*!
   * \brief Launch the tape test run of the discrete adjoint multizone solver.
   */
  void TapeTest ();

  /*!
   * \brief Get the total error count after a tape test run of the discrete adjoint multizone solver.
   * \param[in] debugControl - DebugControl from which this rank's contribution to the total error count is read.
   * \return The total error count across all ranks.
   */
  int TapeTestGatherErrors(AD::DebugControl& debugControl) const;
};
