/*!
 * \file CFEM_DG_EulerSolver.hpp
 * \brief Headers of the CFEM_DG_EulerSolver class
 * \author E. van der Weide, T. Economon, J. Alonso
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

#include "CSolver.hpp"

/*!
 * \class CFEM_DG_EulerSolver
 * \brief Main class for defining the Euler Discontinuous Galerkin finite element flow solver.
 * \ingroup Euler_Equations
 * \author E. van der Weide, T. Economon, J. Alonso
 * \version 8.5.0 "Harrier"
 */
class CFEMDGEulerSolver : public CSolver {
protected:

  su2double gamma;           /*!< \brief Fluid's Gamma constant (ratio of specific heats). */
  su2double gammaMinusOne; /*!< \brief Fluids's Gamma - 1.0  . */

  CFluidModel  *fluidModel; /*!< \brief fluid model used in the solver */

  su2double
  machInf,         /*!< \brief Mach number at infinity. */
  densityInf,      /*!< \brief Density at infinity. */
  energyInf,     /*!< \brief Energy at infinity. */
  temperatureInf,  /*!< \brief Energy at infinity. */
  pressureInf,     /*!< \brief Pressure at infinity. */
  *velocityInf;    /*!< \brief Flow velocity vector at infinity. */

  vector<su2double> consVarFreeStream; /*!< \brief Vector, which contains the free stream
                                        conservative variables. */
  su2double
  *clInv,        /*!< \brief Lift coefficient (inviscid contribution) for each boundary. */
  *cdInv,        /*!< \brief Drag coefficient (inviscid contribution) for each boundary. */
  *csfInv,       /*!< \brief Sideforce coefficient (inviscid contribution) for each boundary. */
  *cFxInv,       /*!< \brief x Force coefficient (inviscid contribution) for each boundary. */
  *cFyInv,       /*!< \brief y Force coefficient (inviscid contribution) for each boundary. */
  *cFzInv,       /*!< \brief z Force coefficient (inviscid contribution) for each boundary. */
  *cMxInv,       /*!< \brief x Moment coefficient (inviscid contribution) for each boundary. */
  *cMyInv,       /*!< \brief y Moment coefficient (inviscid contribution) for each boundary. */
  *cMzInv,       /*!< \brief z Moment coefficient (inviscid contribution) for each boundary. */
  *cEffInv;      /*!< \brief Efficiency (Cl/Cd) (inviscid contribution) for each boundary. */

  su2double
  *surfaceCLInv,    /*!< \brief Lift coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCDInv,    /*!< \brief Drag coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCSFInv,   /*!< \brief Side-force coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCFxInv,   /*!< \brief x Force coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCFyInv,   /*!< \brief y Force coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCFzInv,   /*!< \brief z Force coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCMxInv,   /*!< \brief x Moment coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCMyInv,   /*!< \brief y Moment coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCMzInv,   /*!< \brief z Moment coefficient (inviscid contribution) for each monitoring surface. */
  *surfaceCEffInv;  /*!< \brief Efficiency (Cl/Cd) (inviscid contribution) for each monitoring surface. */

  su2double
  allBoundCLInv,    /*!< \brief Total lift coefficient (inviscid contribution) for all the boundaries. */
  allBoundCDInv,    /*!< \brief Total drag coefficient (inviscid contribution) for all the boundaries. */
  allBoundCSFInv,   /*!< \brief Total sideforce coefficient (inviscid contribution) for all the boundaries. */
  allBoundCFxInv,   /*!< \brief Total x force coefficient (inviscid contribution) for all the boundaries. */
  allBoundCFyInv,   /*!< \brief Total y force coefficient (inviscid contribution) for all the boundaries. */
  allBoundCFzInv,   /*!< \brief Total z force coefficient (inviscid contribution) for all the boundaries. */
  allBoundCMxInv,   /*!< \brief Total x moment coefficient (inviscid contribution) for all the boundaries. */
  allBoundCMyInv,   /*!< \brief Total y moment coefficient (inviscid contribution) for all the boundaries. */
  allBoundCMzInv,   /*!< \brief Total z moment coefficient (inviscid contribution) for all the boundaries. */
  allBoundCEffInv;  /*!< \brief Total efficiency (Cl/Cd) (inviscid contribution) for all the boundaries. */

  su2double
  aeroCoeffForceRef,   /*!< \brief Reference force for coefficients */
  totalCL,      /*!< \brief Total lift coefficient for all the boundaries. */
  totalCD,        /*!< \brief Total drag coefficient for all the boundaries. */
  totalCSF,       /*!< \brief Total sideforce coefficient for all the boundaries. */
  totalCFx,     /*!< \brief Total x force coefficient for all the boundaries. */
  totalCFy,     /*!< \brief Total y force coefficient for all the boundaries. */
  totalCFz,     /*!< \brief Total z force coefficient for all the boundaries. */
  totalCMx,     /*!< \brief Total x moment coefficient for all the boundaries. */
  totalCMy,     /*!< \brief Total y moment coefficient for all the boundaries. */
  totalCMz,     /*!< \brief Total z moment coefficient for all the boundaries. */
  totalCEff;      /*!< \brief Total efficiency coefficient for all the boundaries. */

  su2double
  *surfaceCL,         /*!< \brief Lift coefficient for each monitoring surface. */
  *surfaceCD,         /*!< \brief Drag coefficient for each monitoring surface. */
  *surfaceCSF,        /*!< \brief Side-force coefficient for each monitoring surface. */
  *surfaceCFx,        /*!< \brief x Force coefficient for each monitoring surface. */
  *surfaceCFy,        /*!< \brief y Force coefficient for each monitoring surface. */
  *surfaceCFz,        /*!< \brief z Force coefficient for each monitoring surface. */
  *surfaceCMx,        /*!< \brief x Moment coefficient for each monitoring surface. */
  *surfaceCMy,        /*!< \brief y Moment coefficient for each monitoring surface. */
  *surfaceCMz,        /*!< \brief z Moment coefficient for each monitoring surface. */
  *surfaceCEff;       /*!< \brief Efficiency (Cl/Cd) for each monitoring surface. */

  unsigned long nDOFsLocTot;    /*!< \brief Total number of local DOFs, including halos. */
  unsigned long nDOFsLocOwned;  /*!< \brief Number of owned local DOFs. */
  unsigned long nDOFsGlobal;    /*!< \brief Number of global DOFs. */

  unsigned long nVolElemTot;    /*!< \brief Total number of local volume elements, including halos. */
  unsigned long nVolElemOwned;  /*!< \brief Number of owned local volume elements. */
  CVolumeElementFEM *volElem;   /*!< \brief Array of the local volume elements, including halos. */

  const unsigned long *nVolElemOwnedPerTimeLevel;    /*!< \brief Number of owned local volume elements
                                                                 per time level. Cumulative storage. */
  const unsigned long *nVolElemInternalPerTimeLevel; /*!< \brief Number of internal local volume elements per
                                                                 time level. Internal means that the solution
                                                                 data does not need to be communicated. */
  const unsigned long *nVolElemHaloPerTimeLevel;     /*!< \brief Number of halo volume elements
                                                                 per time level. Cumulative storage. */

  vector<vector<unsigned long> > ownedElemAdjLowTimeLevel; /*!< \brief List of owned elements per time level that are
                                                                       adjacent to elements of the lower time level. */
  vector<vector<unsigned long> > haloElemAdjLowTimeLevel;  /*!< \brief List of halo elements per time level that are
                                                                       adjacent to elements of the lower time level. */

  unsigned long nMeshPoints;    /*!< \brief Number of mesh points in the local part of the grid. */
  CPointFEM *meshPoints;        /*!< \brief Array of the points of the FEM mesh. */

  const unsigned long *nMatchingInternalFacesWithHaloElem;  /*!< \brief Number of local matching internal faces per time level
                                                                        between an owned and a halo element. Cumulative storage. */
  const unsigned long *nMatchingInternalFacesLocalElem;     /*!< \brief Number of local matching internal faces per time level
                                                                        between local elements. Cumulative storage. */

  CInternalFaceElementFEM *matchingInternalFaces;    /*!< \brief Array of the local matching internal faces. */
  CBoundaryFEM *boundaries;                          /*!< \brief Array of the boundaries of the FEM mesh. */

  unsigned short nStandardBoundaryFacesSol; /*!< \brief Number of standard boundary faces used for solution of the DG solver. */
  unsigned short nStandardElementsSol;      /*!< \brief Number of standard volume elements used for solution of the DG solver. */
  unsigned short nStandardMatchingFacesSol; /*!< \brief Number of standard matching internal faces used for solution of the DG solver. */

  const CFEMStandardBoundaryFace *standardBoundaryFacesSol; /*!< \brief Array that contains the standard boundary
                                                                        faces used for the solution of the DG solver. */
  const CFEMStandardElement *standardElementsSol; /*!< \brief Array that contains the standard volume elements
                                                              used for the solution of the DG solver. */
  const CFEMStandardInternalFace *standardMatchingFacesSol;  /*!< \brief Array that contains the standard matching
                                                                         internal faces used for the solution of
                                                                         the DG solver. */

  const su2double *timeCoefADERDG;                        /*!< \brief The time coefficients in the iteration matrix of
                                                                       the ADER-DG predictor step. */
  const su2double *timeInterpolDOFToIntegrationADERDG;    /*!< \brief The interpolation matrix between the time DOFs and
                                                                       the time integration points for ADER-DG. */
  const su2double *timeInterpolAdjDOFToIntegrationADERDG; /*!< \brief The interpolation matrix between the time DOFs of adjacent
                                                                       elements of a higher time level and the time integration
                                                                       points for ADER-DG. */

  unsigned int sizeWorkArray;     /*!< \brief The size of the work array needed. */

  vector<su2double> tolSolADER;   /*!< \brief Vector, which stores the tolerances for the conserved
                                              variables in the ADER predictor step. */

  vector<su2double> vecSolDOFs;    /*!< \brief Vector, which stores the solution variables in the owned DOFs. */
  vector<su2double> vecSolDOFsNew; /*!< \brief Vector, which stores the new solution variables in the owned DOFs (needed for classical RK4 scheme). */
  vector<su2double> vecDeltaTime;  /*!< \brief Vector, which stores the time steps of the owned volume elements. */

  vector<su2double> vecSolDOFsPredictorADER; /*!< \brief Vector, which stores the ADER predictor solution in the owned
                                                         DOFs. These are both space and time DOFs. */

  vector<vector<su2double> > vecWorkSolDOFs; /*!< \brief Working double vector to store the conserved variables for
                                                         the DOFs for the different time levels. */

  vector<su2double> vecResDOFs;         /*!< \brief Vector, which stores the residuals in the owned DOFs. */
  vector<su2double> vecResFaces;        /*!< \brief Vector, which stores the residuals of the DOFs that
                                                    come from the faces, both boundary and internal. */
  vector<su2double> vecTotResDOFsADER;  /*!< \brief Vector, which stores the accumulated residuals of the
                                                    owned DOFs for the ADER corrector step. */


  vector<unsigned long> nEntriesResFaces; /*!< \brief Number of entries for the DOFs in the
                                                      residual of the faces. Cumulative storage. */
  vector<unsigned long> entriesResFaces;  /*!< \brief The corresponding entries in the residual of the faces. */

  vector<unsigned long> nEntriesResAdjFaces; /*!< \brief Number of entries for the DOFs in the residual of the faces,
                                                         where the face is adjacent to an element of lower time
                                                         level. Cumulative storage. */
  vector<unsigned long> entriesResAdjFaces;  /*!< \brief The corresponding entries in the residual of the faces. */

  vector<vector<unsigned long> > startLocResFacesMarkers; /*!< \brief The starting location in the residual of the
                                                                      faces for the time levels of the boundary
                                                                      markers. */

  vector<unsigned long> startLocResInternalFacesLocalElem; /*!< \brief The starting location in the residual of the
                                                                       faces for the time levels of internal faces
                                                                       between locally owned elements. */
  vector<unsigned long> startLocResInternalFacesWithHaloElem; /*!< \brief The starting location in the residual of the
                                                                          faces for the time levels of internal faces
                                                                          between an owned and a halo element. */

  bool symmetrizingTermsPresent;    /*!< \brief Whether or not symmetrizing terms are present in the
                                                discretization. */

  vector<unsigned long> nDOFsPerRank;                    /*!< \brief Number of DOFs per rank in
                                                                     cumulative storage format. */
  vector<vector<unsigned long> > nonZeroEntriesJacobian; /*!< \brief The ID's of the DOFs for the
                                                                     non-zero entries of the Jacobian
                                                                     for the locally owned DOFs. */

  int nGlobalColors;              /*!< \brief Number of global colors for the Jacobian computation. */

  vector<vector<unsigned long> > localDOFsPerColor;   /*!< \brief Double vector, which contains for every
                                                                  color the local DOFs. */
  vector<vector<int> > colorToIndEntriesJacobian;     /*!< \brief Double vector, which contains for every
                                                                  local DOF the mapping from the color to the
                                                                  entry in the Jacobian. A -1 indicates that
                                                                  the color does not contribute to the Jacobian
                                                                  of the DOF. */

  CBlasStructure *blasFunctions; /*!< \brief  Pointer to the object to carry out the BLAS functionalities. */

private:

#ifdef HAVE_MPI
  vector<vector<SU2_MPI::Request> > commRequests;  /*!< \brief Communication requests in the communication of the solution for all
                                                               time levels. These are both sending and receiving requests. */

  vector<vector<vector<unsigned long> > > elementsRecvMPIComm;  /*!< \brief Triple vector, which contains the halo elements
                                                                            for MPI communication for all time levels. */
  vector<vector<vector<unsigned long> > > elementsSendMPIComm;  /*!< \brief Triple vector, which contains the donor elements
                                                                            for MPI communication for all time levels. */

  vector<vector<int> > ranksRecvMPI; /*!< \brief Double vector, which contains the ranks from which the halo elements
                                                 are received for all time levels. */
  vector<vector<int> > ranksSendMPI; /*!< \brief Double vector, which contains the ranks to which the donor elements
                                                 are sent for all time levels. */

  vector<vector<vector<su2double> > > commRecvBuf;  /*!< \brief Receive buffers used to receive the solution data
                                                                in the communication pattern for all time levels. */
  vector<vector<vector<su2double> > > commSendBuf;  /*!< \brief Send buffers used to send the solution data
                                                                in the communication pattern for all time levels. */
#endif

  vector<vector<unsigned long> > elementsRecvSelfComm;  /*!< \brief Double vector, which contains the halo elements
                                                                    for self communication for all time levels. */
  vector<vector<unsigned long> > elementsSendSelfComm;  /*!< \brief Double vector, which contains the donor elements
                                                                    for self communication for all time levels. */

  vector<su2double> rotationMatricesPeriodicity;    /*!< \brief Vector, which contains the rotation matrices
                                                                for the rotational periodic transformations. */
  vector<vector<vector<unsigned long> > > halosRotationalPeriodicity; /*!< \brief Triple vector, which contains the indices
                                                                                  of halo elements for which a periodic
                                                                                  transformation must be applied for all
                                                                                  time levels. */

  vector<CTaskDefinition> tasksList; /*!< \brief List of tasks to be carried out in the computationally
                                                 intensive part of the solver. */

  CVariable* GetBaseClassPointerToNodes() final {return nullptr;}

public:

  /*!
   * \brief Constructor of the class.
   */
  CFEMDGEulerSolver(void);

  /*!
   * \overload
   * \param[in] config - Definition of the particular problem.
   * \param[in] valNDim - Dimension of the problem (2D or 3D).
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  CFEMDGEulerSolver(CConfig *config, unsigned short valNDim, unsigned short iMesh);

  /*!
   * \overload
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  CFEMDGEulerSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Destructor of the class.
   */
  ~CFEMDGEulerSolver(void) override;

  /*!
   * \brief Set the fluid solver nondimensionalization.
   * \param[in] config      - Definition of the particular problem.
   * \param[in] iMesh       - Index of the mesh in multigrid computations.
   * \param[in] writeOutput - Whether or not output must be written.
   */
  void SetNondimensionalization(CConfig        *config,
                                unsigned short iMesh,
                                const bool     writeOutput);

  /*!
   * \brief Get a pointer to the vector of the solution degrees of freedom.
   * \return Pointer to the vector of the solution degrees of freedom.
   */
  inline su2double* GetVecSolDOFs(void) final { return vecSolDOFs.data(); }

  /*!
   * \brief Get the global number of solution degrees of freedom for the calculation.
   * \return Global number of solution degrees of freedom
   */
  inline unsigned long GetnDOFsGlobal(void) const final { return nDOFsGlobal; }

  /*!
   * \brief Compute the pressure at the infinity.
   * \return Value of the pressure at the infinity.
   */
  inline CFluidModel* GetFluidModel(void) const final { return fluidModel;}

  /*!
   * \brief Compute the density at the infinity.
   * \return Value of the density at the infinity.
   */
  inline su2double GetDensityInf(void) const final { return densityInf; }

  /*!
   * \brief Compute 2-norm of the velocity at the infinity.
   * \return Value of the 2-norm of the velocity at the infinity.
   */
  inline su2double GetModVelocityInf(void) const final {
    su2double vel2 = 0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      vel2 += velocityInf[iDim]*velocityInf[iDim];
    return sqrt(vel2);
  }


  /*!
   * \brief Compute the density multiply by energy at the infinity.
   * \return Value of the density multiply by  energy at the infinity.
   */
  inline su2double GetDensityEnergyInf(void) const final { return densityInf*energyInf; }

  /*!
   * \brief Compute the pressure at the infinity.
   * \return Value of the pressure at the infinity.
   */
  inline su2double GetPressureInf(void) const final { return pressureInf; }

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
  inline su2double *GetVelocityInf(void) final { return velocityInf; }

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
   * \brief Set the initial condition for the Euler Equations.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] ExtIter - External iteration.
   */
  void SetInitialCondition(CGeometry **geometry,
                           CSolver ***solverContainer,
                           CConfig *config,
                           unsigned long timeIter) final;

  /*!
   * \brief Set the working solution of the first time level to the current
   *        solution. Used for Runge-Kutta type schemes.
   */
  void SetOldSolution() final;

  /*!
   * \brief Set the new solution to the current solution for classical RK.
   */
  void SetNewSolution() final;

  /*!
   * \brief Function to compute the time step for solving the Euler equations.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iteration - Value of the current iteration.
   */
  void SetTimeStep(CGeometry      *geometry,
                    CSolver        **solverContainer,
                    CConfig        *config,
                    unsigned short iMesh,
                    unsigned long  iteration) override;

  /*!
   * \brief Function, which checks whether or not the time synchronization point is reached
            when explicit time stepping is used.
   * \param[in]     config          - Definition of the particular problem.
   * \param[in]     timeSync        - The synchronization time.
   * \param[in,out] timeEvolved     - On input the time evolved before the time step,
                                      on output the time evolved after the time step.
   * \param[out]    syncTimeReached - Whether or not the synchronization time is reached.
   */
  void CheckTimeSynchronization(CConfig         *config,
                                const su2double timeSync,
                                su2double       &timeEvolved,
                                bool            &syncTimeReached) final;

  /*!
   * \brief Function, which processes the list of tasks to be executed by
            the DG solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void ProcessTaskListDG(CGeometry      *geometry,
                          CSolver        **solverContainer,
                          CNumerics      **numerics,
                          CConfig        *config,
                          unsigned short iMesh) final;

  /*!
   * \brief Function, to carry out the space time integration for ADER
            with time accurate local time stepping.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void ADERSpaceTimeIntegration(CGeometry      *geometry,
                                 CSolver        **solverContainer,
                                 CNumerics      **numerics,
                                 CConfig        *config,
                                 unsigned short iMesh,
                                 unsigned short runTimeEqSystem) final;

  /*!
   * \brief Function, which controls the computation of the spatial Jacobian.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void ComputeSpatialJacobian(CGeometry      *geometry,
                              CSolver        **solverContainer,
                              CNumerics      **numerics,
                              CConfig        *config,
                              unsigned short iMesh,
                              unsigned short runTimeEqSystem) final;

  /*!
   * \brief Function, which determines the values of the tolerances in
            the predictor step of ADER-DG.
   */
  void TolerancesADERPredictorStep(void);

  /*!
   * \brief Function, carries out the predictor step of the ADER-DG
            time integration.
   * \param[in]  config    - Definition of the particular problem.
   * \param[in]  elemBeg   - Begin index of the element range to be computed.
   * \param[in]  elemEnd   - End index (not included) of the element range to be computed.
   * \param[out] workArray - Work array.
   */
  void ADERDGPredictorStep(CConfig             *config,
                             const unsigned long elemBeg,
                             const unsigned long elemEnd,
                             su2double           *workArray);

  /*!
   * \brief Function, which interpolates the predictor solution of ADER-DG
            to the time value that corresponds to iTime.
   * \param[in]  config            - Definition of the particular problem.
   * \param[in]  iTime             - Time index of the time integration point for the
                                     integration over the time slab in the corrector
                                     step of ADER-DG.
   * \param[in]  elemBeg           - Begin index of the element range to be computed. This
                                     range is for elements of the same time level.
   * \param[in]  elemEnd           - End index (not included) of the element range to be computed.
   * \param[in]  nAdjElem          - Number of elements of the next time level, which are
                                     adjacent to elements of the current time level.
   * \param[in]  adjElem           - The ID's of the adjacent elements.
   * \param[in]  secondPartTimeInt - Whether or not this is the second part of the
                                     time interval for the adjacent elements.
   * \param[out] solTimeLevel      - Array in which the interpolated solution for the
                                     time level considered must be stored.
   */
  void ADERDGTimeInterpolatePredictorSol(CConfig             *config,
                                           const unsigned short iTime,
                                           const unsigned long  elemBeg,
                                           const unsigned long  elemEnd,
                                           const unsigned long  nAdjElem,
                                           const unsigned long  *adjElem,
                                           const bool           secondPartTimeInt,
                                           su2double            *solTimeLevel);

  /*!
   * \brief Compute the artificial viscosity for shock capturing in DG. It is a virtual
            function, because this function is overruled for Navier-Stokes.
   * \param[in]  config    - Definition of the particular problem.
   * \param[in]  elemBeg   - Begin index of the element range to be computed.
   * \param[in]  elemEnd   - End index (not included) of the element range to be computed.
   * \param[out] workArray - Work array.
   */
  virtual void ShockCapturingDG(CConfig             *config,
                                  const unsigned long elemBeg,
                                  const unsigned long elemEnd,
                                  su2double           *workArray);

  /*!
   * \brief Compute the volume contributions to the spatial residual. It is a virtual
            function, because this function is overruled for Navier-Stokes.
   * \param[in]  config    - Definition of the particular problem.
   * \param[in]  elemBeg   - Begin index of the element range to be computed.
   * \param[in]  elemEnd   - End index (not included) of the element range to be computed.
   * \param[out] workArray - Work array.
   */
  virtual void VolumeResidual(CConfig             *config,
                               const unsigned long elemBeg,
                               const unsigned long elemEnd,
                               su2double           *workArray);

  /*!
   * \brief Function, which computes the spatial residual for the DG discretization.
   * \param[in]  timeLevel           - Time level of the time accurate local time stepping,
                                       if relevant.
   * \param[in]  config              - Definition of the particular problem.
   * \param[in]  numerics            - Description of the numerical method.
   * \param[in]  haloInfoNeededForBC - If true,  treat boundaries for which halo data is needed.
                                       If false, treat boundaries for which only owned data is needed.
   * \param[out] workArray           - Work array.
   */
  void BoundaryConditions(const unsigned short timeLevel,
                           CConfig              *config,
                           CNumerics            **numerics,
                           const bool           haloInfoNeededForBC,
                           su2double            *workArray);

  /*!
   * \brief Compute the spatial residual for the given range of faces. It is a virtual
            function, because this function is overruled for Navier-Stokes.
   * \param[in]     config      - Definition of the particular problem.
   * \param[in]     indFaceBeg  - Starting index in the matching faces.
   * \param[in]     indFaceEnd  - End index in the matching faces.
   * \param[in,out] indResFaces - Index where to store the residuals in
                                  the vector of face residuals.
   * \param[in]     numerics    - Description of the numerical method.
   * \param[out]    workArray   - Work array.
   */
  virtual void ResidualFaces(CConfig             *config,
                             const unsigned long indFaceBeg,
                             const unsigned long indFaceEnd,
                             unsigned long       &indResFaces,
                             CNumerics           *numerics,
                             su2double           *workArray);

  /*!
   * \brief Function, which accumulates the space time residual of the ADER-DG
            time integration scheme for the owned elements.
   * \param[in] config    - Definition of the particular problem.
   * \param[in] timeLevel - time level for which the residuals must be
                            accumulated.
   * \param[in] intPoint  - Index of the time integration point.
   */
  void AccumulateSpaceTimeResidualADEROwnedElem(CConfig             *config,
                                                const unsigned short timeLevel,
                                                const unsigned short intPoint);

  /*!
   * \brief Function, which accumulates the space time residual of the ADER-DG
            time integration scheme for the halo elements.
   * \param[in] config    - Definition of the particular problem.
   * \param[in] timeLevel - time level for which the residuals must be
                            accumulated.
   * \param[in] intPoint  - Index of the time integration point.
   */
  void AccumulateSpaceTimeResidualADERHaloElem(CConfig             *config,
                                               const unsigned short timeLevel,
                                               const unsigned short intPoint);

  /*!
   * \brief Compute primitive variables and their gradients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iStep - Current step in the time accurate local time
                        stepping algorithm, if appropriate.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void Preprocessing(CGeometry     *geometry,
                    CSolver        **solverContainer,
                    CConfig        *config,
                    unsigned short iMesh,
                    unsigned short iRKStep,
                    unsigned short runTimeEqSystem,
                    bool           output) final;

  /*!
   * \brief
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void Postprocessing(CGeometry      *geometry,
                      CSolver        **solverContainer,
                      CConfig        *config,
                      unsigned short iMesh) final;

  /*!
   * \brief Impose via the residual the Euler wall boundary condition. It is a
            virtual function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Euler_Wall(CConfig                  *config,
                             const unsigned long      surfElemBeg,
                             const unsigned long      surfElemEnd,
                             const CSurfaceElementFEM *surfElem,
                             su2double                *resFaces,
                             CNumerics                *convNumerics,
                             su2double                *workArray);
  using CSolver::BCEulerWall;

  /*!
   * \brief Impose the far-field boundary condition. It is a virtual
            function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Far_Field(CConfig                  *config,
                            const unsigned long      surfElemBeg,
                            const unsigned long      surfElemEnd,
                            const CSurfaceElementFEM *surfElem,
                            su2double                *resFaces,
                            CNumerics                *convNumerics,
                            su2double                *workArray);
  using CSolver::BCFarField;

  /*!
   * \brief Impose the symmetry boundary condition. It is a virtual
            function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Sym_Plane(CConfig                  *config,
                            const unsigned long      surfElemBeg,
                            const unsigned long      surfElemEnd,
                            const CSurfaceElementFEM *surfElem,
                            su2double                *resFaces,
                            CNumerics                *convNumerics,
                            su2double                *workArray);
  using CSolver::BCSymPlane;

  /*!
   * \brief Impose the supersonic outlet boundary condition. It is a virtual
            function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Supersonic_Outlet(CConfig                  *config,
                                    const unsigned long      surfElemBeg,
                                    const unsigned long      surfElemEnd,
                                    const CSurfaceElementFEM *surfElem,
                                    su2double                *resFaces,
                                    CNumerics                *convNumerics,
                                    su2double                *workArray);
  using CSolver::BCSupersonicOutlet;

  /*!
   * \brief Impose the subsonic inlet boundary condition. It is a virtual
            function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[in]  marker    - Surface marker where the boundary condition is applied.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Inlet(CConfig                  *config,
                        const unsigned long      surfElemBeg,
                        const unsigned long      surfElemEnd,
                        const CSurfaceElementFEM *surfElem,
                        su2double                *resFaces,
                        CNumerics                *convNumerics,
                        unsigned short           marker,
                        su2double                *workArray);
  using CSolver::BCInlet;

  /*!
   * \brief Impose the outlet boundary condition.It is a virtual
            function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[in]  marker    - Surface marker where the boundary condition is applied.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Outlet(CConfig                  *config,
                         const unsigned long      surfElemBeg,
                         const unsigned long      surfElemEnd,
                         const CSurfaceElementFEM *surfElem,
                         su2double                *resFaces,
                         CNumerics                *convNumerics,
                         unsigned short           marker,
                         su2double                *workArray);
  using CSolver::BCOutlet;

  /*!
   * \brief Impose a constant heat-flux condition at the wall. It is a virtual
            function, such that it can be overwritten for Navier-Stokes.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[in]  marker    - Surface marker where the boundary condition is applied.
   * \param[out] workArray     - Work array.
   */
  inline virtual void BC_HeatFlux_Wall(CConfig *config,
                                      const unsigned long      surfElemBeg,
                                      const unsigned long      surfElemEnd,
                                      const CSurfaceElementFEM *surfElem,
                                      su2double                *resFaces,
                                      CNumerics                *convNumerics,
                                      unsigned short           marker,
                                      su2double                *workArray) {}
  using CSolver::BCHeatFluxWall;

  /*!
   * \brief Impose an isothermal condition at the wall. It is a virtual
            function, such that it can be overwritten for Navier-Stokes.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[in]  marker    - Surface marker where the boundary condition is applied.
   * \param[out] workArray     - Work array.
   */
  inline virtual void BC_Isothermal_Wall(CConfig *config,
                                        const unsigned long      surfElemBeg,
                                        const unsigned long      surfElemEnd,
                                        const CSurfaceElementFEM *surfElem,
                                        su2double                *resFaces,
                                        CNumerics                *convNumerics,
                                        unsigned short           marker,
                                        su2double                *workArray) {}
  using CSolver::BCIsothermalWall;

  /*!
   * \brief Impose the boundary condition using characteristic reconstruction. It is
   *        a virtual function, such that it can be overwritten for Navier-Stokes.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[in]  marker    - Surface marker where the boundary condition is applied.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Riemann(CConfig                  *config,
                          const unsigned long      surfElemBeg,
                          const unsigned long      surfElemEnd,
                          const CSurfaceElementFEM *surfElem,
                          su2double                *resFaces,
                          CNumerics                *convNumerics,
                          unsigned short           marker,
                          su2double                *workArray);
  using CSolver::BCRiemann;

  /*!
   * \brief Impose the user customized boundary condition. It is a virtual
            function, because for Navier-Stokes it is overwritten.
   * \param[in]  config        - Definition of the particular problem.
   * \param[in]  surfElemBeg   - Start index in the list of surface elements.
   * \param[in]  surfElemEnd   - End index (not included) in the list of surface elements.
   * \param[in]  surfElem      - Array of surface elements for which the boundary
                                 conditions must be imposed.
   * \param[out] resFaces      - Array where the residual contribution from the
                                 surface elements must be stored.
   * \param[in]  convNumerics - Description of the numerical method.
   * \param[out] workArray     - Work array.
   */
  virtual void BC_Custom(CConfig                  *config,
                         const unsigned long      surfElemBeg,
                         const unsigned long      surfElemEnd,
                         const CSurfaceElementFEM *surfElem,
                         su2double                *resFaces,
                         CNumerics                *convNumerics,
                         su2double                *workArray);
  using CSolver::BCCustom;

  /*!
   * \brief Update the solution using a Runge-Kutta scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void ExplicitRKIteration(CGeometry *geometry,
                            CSolver **solverContainer,
                            CConfig *config,
                            unsigned short iRKStep) final;

  /*!
   * \brief Update the solution using the classical fourth-order Runge-Kutta scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void ClassicalRK4Iteration(CGeometry *geometry,
                              CSolver **solverContainer,
                              CConfig *config,
                              unsigned short iRKStep) final;

  /*!
   * \brief Update the solution using the classical fourth-order Runge-Kutta scheme.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void SetResidualRMSFEM(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Compute the global error measures (L2, Linf) for verification cases.
   * \param[in] geometry - Geometrical definition.
   * \param[in] config   - Definition of the particular problem.
   */
  void ComputeVerificationError(CGeometry *geometry, CConfig *config) final;

  /*!
   * \brief Update the solution for the ADER-DG scheme for the given range
            of elements.
   * \param[in] elemBeg - Begin index of the element range to be computed.
   * \param[in] elemEnd - End index (not included) of the element range to be computed.
   */
  void ADERDGIteration(const unsigned long elemBeg,
                         const unsigned long elemEnd);

  /*!
   * \brief Compute the pressure forces and all the adimensional coefficients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void PressureForces(const CGeometry* geometry, const CConfig* config) final;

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
                   bool updateGeo) final;

  /*!
   * \brief Provide the non dimensional lift coefficient (inviscid contribution).
   * \param marker Surface where the coefficient is going to be computed.
   * \return Value of the lift coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCLInv(unsigned short marker) const final { return clInv[marker]; }

  /*!
   * \brief Provide the non dimensional lift coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCL(unsigned short marker) const final { return surfaceCL[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCD(unsigned short marker) const final { return surfaceCD[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCSF(unsigned short marker) const final { return surfaceCSF[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCEff(unsigned short marker) const final { return surfaceCEff[marker]; }

  /*!
   * \brief Provide the non dimensional x force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFx(unsigned short marker) const final { return surfaceCFx[marker]; }

  /*!
   * \brief Provide the non dimensional y force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFy(unsigned short marker) const final { return surfaceCFy[marker]; }

  /*!
   * \brief Provide the non dimensional z force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFz(unsigned short marker) const final { return surfaceCFz[marker]; }

  /*!
   * \brief Provide the non dimensional x moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMx(unsigned short marker) const final { return surfaceCMx[marker]; }

  /*!
   * \brief Provide the non dimensional y moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMy(unsigned short marker) const final { return surfaceCMy[marker]; }

  /*!
   * \brief Provide the non dimensional z moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMz(unsigned short marker) const final { return surfaceCMz[marker]; }

  /*!
   * \brief Provide the non dimensional lift coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the lift coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCLInv(unsigned short marker) const final { return surfaceCLInv[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the drag coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCDInv(unsigned short marker) const final { return surfaceCDInv[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCSFInv(unsigned short marker) const final { return surfaceCSFInv[marker]; }

  /*!
   * \brief Provide the non dimensional side-force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the side-force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCEffInv(unsigned short marker) const final { return surfaceCEffInv[marker]; }

  /*!
   * \brief Provide the non dimensional x force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFxInv(unsigned short marker) const final { return surfaceCFxInv[marker]; }

  /*!
   * \brief Provide the non dimensional y force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFyInv(unsigned short marker) const final { return surfaceCFyInv[marker]; }

  /*!
   * \brief Provide the non dimensional z force coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z force coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCFzInv(unsigned short marker) const final { return surfaceCFzInv[marker]; }

  /*!
   * \brief Provide the non dimensional x moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the x moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMxInv(unsigned short marker) const final { return surfaceCMxInv[marker]; }

  /*!
   * \brief Provide the non dimensional y moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the y moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMyInv(unsigned short marker) const final { return surfaceCMyInv[marker]; }

  /*!
   * \brief Provide the non dimensional z moment coefficient.
   * \param[in] marker - Surface marker where the coefficient is computed.
   * \return Value of the z moment coefficient on the surface <i>val_marker</i>.
   */
  inline su2double GetSurfaceCMzInv(unsigned short marker) const final { return surfaceCMzInv[marker]; }

  /*!
   * \brief Provide the non dimensional drag coefficient (inviscid contribution).
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the drag coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCDInv(unsigned short marker) const final { return cdInv[marker]; }

  /*!
   * \brief Provide the non dimensional sideforce coefficient (inviscid contribution).
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the sideforce coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCSFInv(unsigned short marker) const final { return csfInv[marker]; }

  /*!
   * \brief Provide the non dimensional efficiency coefficient (inviscid contribution).
   * \param marker Surface where the coeficient is going to be computed.
   * \return Value of the efficiency coefficient (inviscid contribution) on the surface <i>val_marker</i>.
   */
  inline su2double GetCEffInv(unsigned short marker) const final { return cEffInv[marker]; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional sideforce coefficient.
   * \return Value of the sideforce coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCSF() const final { return totalCSF; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCEff() const final { return totalCEff; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional lift coefficient.
   * \param[in] valTotalCL - Value of the total lift coefficient.
   */
  inline void SetTotalCL(su2double valTotalCL) final { totalCL = valTotalCL; }

  /*!
   * \brief Get the reference force used to compute CL, CD, etc.
   */
  inline su2double GetAeroCoeffsReferenceForce() const final { return aeroCoeffForceRef; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional lift coefficient.
   * \return Value of the lift coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCL() const final { return totalCL; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional drag coefficient.
   * \return Value of the drag coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCD() const final { return totalCD; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional x moment coefficient.
   * \return Value of the moment x coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMx() const final { return totalCMx; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional y moment coefficient.
   * \return Value of the moment y coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMy() const final { return totalCMy; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional z moment coefficient.
   * \return Value of the moment z coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCMz() const final { return totalCMz; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional x force coefficient.
   * \return Value of the force x coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCFx() const final { return totalCFx; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional y force coefficient.
   * \return Value of the force y coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCFy() const final { return totalCFy; }

  /*!
   * \brief Provide the total (inviscid + viscous) non dimensional z force coefficient.
   * \return Value of the force z coefficient (inviscid + viscous contribution).
   */
  inline su2double GetTotalCFz() const final { return totalCFz; }

  /*!
   * \brief Store the total (inviscid + viscous) non dimensional drag coefficient.
   * \param[in] valTotalCD - Value of the total drag coefficient.
   */
  inline void SetTotalCD(su2double valTotalCD) final { totalCD = valTotalCD; }

  /*!
   * \brief Get the inviscid contribution to the lift coefficient.
   * \return Value of the lift coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCLInv() const final { return allBoundCLInv; }

  /*!
   * \brief Get the inviscid contribution to the drag coefficient.
   * \return Value of the drag coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCDInv() const final { return allBoundCDInv; }

  /*!
   * \brief Get the inviscid contribution to the sideforce coefficient.
   * \return Value of the sideforce coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCSFInv() const final { return allBoundCSFInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCEffInv() const final { return allBoundCEffInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMxInv() const final { return allBoundCMxInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMyInv() const final { return allBoundCMyInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCMzInv() const final { return allBoundCMzInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFxInv() const final { return allBoundCFxInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFyInv() const final { return allBoundCFyInv; }

  /*!
   * \brief Get the inviscid contribution to the efficiency coefficient.
   * \return Value of the efficiency coefficient (inviscid contribution).
   */
  inline su2double GetAllBoundCFzInv() const final { return allBoundCFzInv; }

protected:

  /*!
   * \brief Routine that initiates the non-blocking communication between ranks
            for the givem time level.
   * \param[in] config    - Definition of the particular problem.
   * \param[in] timeLevel - The time level for which the communication must be
                            initiated.
   */
  void InitiateMPICommunication(CConfig *config,
                                  const unsigned short timeLevel);

  /*!
   * \brief Routine that initiates the reverse non-blocking communication
            between ranks.
   * \param[in] config    - Definition of the particular problem.
   * \param[in] timeLevel - The time level for which the reverse communication
                            must be initiated.
   */
  void InitiateMPIReverseCommunication(CConfig *config,
                                         const unsigned short timeLevel);

  /*!
   * \brief Routine that completes the non-blocking communication between ranks.
   * \param[in] config              - Definition of the particular problem.
   * \param[in] timeLevel           - The time level for which the communication
                                      may be completed.
   * \param[in] commMustBeCompleted - Whether or not the communication must be completed.
   * \return  Whether or not the communication has been completed.
   */
  bool CompleteMPICommunication(CConfig *config,
                                  const unsigned short timeLevel,
                                  const bool commMustBeCompleted);

  /*!
   * \brief Routine that completes the reverse non-blocking communication
            between ranks.
   * \param[in] config              - Definition of the particular problem.
   * \param[in] timeLevel           - The time level for which the communication
                                      may be completed.
   * \param[in] commMustBeCompleted - Whether or not the communication must be completed.
   * \return  Whether or not the communication has been completed.
   */
  bool CompleteMPIReverseCommunication(CConfig *config,
                                         const unsigned short timeLevel,
                                         const bool commMustBeCompleted);

  /*!
   * \brief Function, which computes the inviscid fluxes in face points.
   * \param[in]  config       - Definition of the particular problem.
   * \param[in]  nFaceSimul   - Number of faces that are treated simultaneously
                                to improve performance.
   * \param[in]  nPad         - Value of the padding parameter to obtain optimal
                                performance in the gemm computations.
   * \param[in]  nPoints      - Number of points per face for which the fluxes
                                must be computed.
   * \param[in]  normalsFace  - The normals in the points for the faces.
   * \param[in]  gridVelsFace - The grid velocities in the points for the faces.
   * \param[in]  solL         - Solution in the left state of the points.
   * \param[in]  solR         - Solution in the right state of the points.
   * \param[out] fluxes       - Inviscid fluxes in the points.
   * \param[in]  numerics     - Object, which contains the Riemann solver.
   */
  void ComputeInviscidFluxesFace(CConfig              *config,
                                 const unsigned short nFaceSimul,
                                 const unsigned short nPad,
                                 const unsigned long  nPoints,
                                 const su2double      *normalsFace[],
                                 const su2double      *gridVelsFace[],
                                 const su2double      *solL,
                                 const su2double      *solR,
                                 su2double            *fluxes,
                                 CNumerics            *numerics);

  /*!
   * \brief Function, which computes the inviscid fluxes in the face integration
            points of a chunk of matching internal faces.
   * \param[in]  config   - Definition of the particular problem.
   * \param[in]  lBeg     - Start index in matchingInternalFaces for which
                            the inviscid fluxes should be computed.
   * \param[in]  lEnd     - End index (not included) in matchingInternalFaces
                            for which the inviscid fluxes should be computed.
   * \param[in]  nPad     - Value of the padding parameter to obtain optimal
                            performance in the gemm computations.
   * \param[out] solIntL  - Solution in the left state of the integration points.
   * \param[out] solIntR  - Solution in the right state of the integration points.
   * \param[out] fluxes   - Inviscid fluxes in the integration points.
   * \param[in]  numerics - Object, which contains the Riemann solver.
   */
  void InviscidFluxesInternalMatchingFace(CConfig              *config,
                                          const unsigned long  lBeg,
                                          const unsigned long  lEnd,
                                          const unsigned short nPad,
                                          su2double            *solIntL,
                                          su2double            *solIntR,
                                          su2double            *fluxes,
                                          CNumerics            *numerics);
  /*!
   * \brief Function, which computes the left state of a boundary face.
   * \param[in]  config     - Definition of the particular problem.
   * \param[in]  nFaceSimul - Number of faces that are treated simultaneously
                              to improve performance.
   * \param[in]  nPad       - Value of the padding parameter to obtain optimal
                              performance in the gemm computations.
   * \param[in]  surfElem   - Surface boundary elements for which the left state must be computed.
   * \param[out] solFace    - Temporary storage for the solution in the DOFs.
   * \param[out] solIntL    - Left states in the integration points of the face.
   */
  void LeftStatesIntegrationPointsBoundaryFace(CConfig                  *config,
                                               const unsigned short     nFaceSimul,
                                               const unsigned short     nPad,
                                               const CSurfaceElementFEM *surfElem,
                                               su2double                *solFace,
                                               su2double                *solIntL);

  /*!
   * \brief Function, which computes the boundary states in the integration points
            of the boundary face by applying the inviscid wall boundary conditions.
   * \param[in]  config     - Definition of the particular problem.
   * \param[in]  nFaceSimul - Number of faces that are treated simultaneously
                              to improve performance.
   * \param[in]  nPad       - Value of the padding parameter to obtain optimal
                              performance in the gemm computations.
   * \param[in]  surfElem   - Surface boundary elements for which the left state must
                              be computed.
   * \param[in]  solIntL    - Left states in the integration points of the face.
   * \param[out] solIntR    - Right states in the integration points of the face.
   */
  void BoundaryStatesEulerWall(CConfig                  *config,
                                 const unsigned short     nFaceSimul,
                                 const unsigned short     nPad,
                                 const CSurfaceElementFEM *surfElem,
                                 const su2double          *solIntL,
                                 su2double                *solIntR);

  /*!
   * \brief Function, which computes the boundary states in the integration points
            of the boundary face by applying the inlet boundary conditions.
   * \param[in]  config     - Definition of the particular problem.
   * \param[in]  nFaceSimul - Number of fused faces, i.e. the number of faces
                              that are treated simultaneously to improve performance.
   * \param[in]  nPad       - Value of the padding parameter to obtain optimal
                              performance in the gemm computations.
   * \param[in]  surfElem   - Surface boundary element for which the left state must be computed.
   * \param[in]  marker - Surface marker where the boundary condition is applied.
   * \param[in]  solIntL    - Left states in the integration points of the face.
   * \param[out] solIntR    - Right states in the integration points of the face.
   */
  void BoundaryStatesInlet(CConfig                  *config,
                            const unsigned short     nFaceSimul,
                            const unsigned short     nPad,
                            const CSurfaceElementFEM *surfElem,
                            unsigned short           marker,
                            const su2double          *solIntL,
                            su2double                *solIntR);

  /*!
   * \brief Function, which computes the boundary states in the integration points
            of the boundary face by applying the outlet boundary conditions.
   * \param[in]  config     - Definition of the particular problem.
   * \param[in]  nFaceSimul - Number of fused faces, i.e. the number of faces
                              that are treated simultaneously to improve performance.
   * \param[in]  nPad       - Value of the padding parameter to obtain optimal
                              performance in the gemm computations.
   * \param[in]  surfElem   - Surface boundary element for which the left state must be computed.
   * \param[in]  marker - Surface marker where the boundary condition is applied.
   * \param[in]  solIntL    - Left states in the integration points of the face.
   * \param[out] solIntR    - Right states in the integration points of the face.
   */
  void BoundaryStatesOutlet(CConfig                  *config,
                             const unsigned short     nFaceSimul,
                             const unsigned short     nPad,
                             const CSurfaceElementFEM *surfElem,
                             unsigned short           marker,
                             const su2double          *solIntL,
                             su2double                *solIntR);

  /*!
   * \brief Function, which computes the boundary states in the integration points
            of the boundary face by applying the Riemann boundary conditions.
   * \param[in]  config     - Definition of the particular problem.
   * \param[in]  nFaceSimul - Number of fused faces, i.e. the number of faces
                              that are treated simultaneously to improve performance.
   * \param[in]  nPad       - Value of the padding parameter to obtain optimal
                              performance in the gemm computations.
   * \param[in]  surfElem   - Surface boundary element for which the left state must be computed.
   * \param[in]  marker - Surface marker where the boundary condition is applied.
   * \param[in]  solIntL    - Left states in the integration points of the face.
   * \param[out] solIntR    - Right states in the integration points of the face.
   */
  void BoundaryStatesRiemann(CConfig                  *config,
                              const unsigned short     nFaceSimul,
                              const unsigned short     nPad,
                              const CSurfaceElementFEM *surfElem,
                              unsigned short           marker,
                              const su2double          *solIntL,
                              su2double                *solIntR);
private:

  /*!
   * \brief Virtual function, which computes the spatial residual of the ADER-DG
            predictor step for the given volume element and solution using an
            aliased discretization in 2D.
   * \param[in]  config  - Definition of the particular problem.
   * \param[in]  elem    - Volume element for which the spatial residual of the
                           predictor step must be computed.
   * \param[in]  sol     - Solution for which the residual must be computed.
   * \param[in]  nSimul  - Number of entities (typically time integration points)
                           that are treated simultaneously.
   * \param[in]  nPad    - Padded N value in the matrix multiplications to
                           obtain better performance. The solution sol is stored
                           with this padded value to avoid a memcpy.
   * \param[out] res     - Residual of the spatial DOFs to be computed by this
                           function.
   * \param[out] work    - Work array.
   */
  virtual void ADERDGAliasedPredictorResidual2D(CConfig              *config,
                                                   CVolumeElementFEM    *elem,
                                                   const su2double      *sol,
                                                   const unsigned short nSimul,
                                                   const unsigned short nPad,
                                                   su2double            *res,
                                                   su2double            *work);

  /*!
   * \brief Virtual function, which computes the spatial residual of the ADER-DG
            predictor step for the given volume element and solution using an
            aliased discretization in 3D.
   * \param[in]  config  - Definition of the particular problem.
   * \param[in]  elem    - Volume element for which the spatial residual of the
                           predictor step must be computed.
   * \param[in]  sol     - Solution for which the residual must be computed.
   * \param[in]  nSimul  - Number of entities (typically time integration points)
                           that are treated simultaneously.
   * \param[in]  nPad    - Padded N value in the matrix multiplications to
                           obtain better performance. The solution sol is stored
                           with this padded value to avoid a memcpy.
   * \param[out] res     - Residual of the spatial DOFs to be computed by this
                           function.
   * \param[out] work    - Work array.
   */
  virtual void ADERDGAliasedPredictorResidual3D(CConfig              *config,
                                                   CVolumeElementFEM    *elem,
                                                   const su2double      *sol,
                                                   const unsigned short nSimul,
                                                   const unsigned short nPad,
                                                   su2double            *res,
                                                   su2double            *work);

  /*!
   * \brief Virtual function, which computes the spatial residual of the ADER-DG
            predictor step for the given volume element and solution using a
            non-aliased discretization in 2D.
   * \param[in]  config  - Definition of the particular problem.
   * \param[in]  elem    - Volume element for which the spatial residual of the
                           predictor step must be computed.
   * \param[in]  sol     - Solution for which the residual must be computed.
   * \param[in]  nSimul  - Number of entities (typically time integration points)
                           that are treated simultaneously.
   * \param[in]  nPad    - Padded N value in the matrix multiplications to
                           obtain better performance. The solution sol is stored
                           with this padded value to avoid a memcpy.
   * \param[out] res     - Residual of the spatial DOFs to be computed by this
                           function.
   * \param[out] work    - Work array.
   */
  virtual void ADERDGNonAliasedPredictorResidual2D(CConfig              *config,
                                                      CVolumeElementFEM    *elem,
                                                      const su2double      *sol,
                                                      const unsigned short nSimul,
                                                      const unsigned short nPad,
                                                      su2double            *res,
                                                      su2double            *work);

  /*!
   * \brief Virtual function, which computes the spatial residual of the ADER-DG
            predictor step for the given volume element and solution using a
            non-aliased discretization in 3D.
   * \param[in]  config  - Definition of the particular problem.
   * \param[in]  elem    - Volume element for which the spatial residual of the
                           predictor step must be computed.
   * \param[in]  sol     - Solution for which the residual must be computed.
   * \param[in]  nSimul  - Number of entities (typically time integration points)
                           that are treated simultaneously.
   * \param[in]  nPad    - Padded N value in the matrix multiplications to
                           obtain better performance. The solution sol is stored
                           with this padded value to avoid a memcpy.
   * \param[out] res     - Residual of the spatial DOFs to be computed by this
                           function.
   * \param[out] work    - Work array.
   */
  virtual void ADERDGNonAliasedPredictorResidual3D(CConfig              *config,
                                                      CVolumeElementFEM    *elem,
                                                      const su2double      *sol,
                                                      const unsigned short nSimul,
                                                      const unsigned short nPad,
                                                      su2double            *res,
                                                      su2double            *work);

  /*!
   * \brief Function, which computes the graph of the spatial discretization
            for the locally owned DOFs.
   * \param[in] DGGeometry - Geometrical definition of the DG problem.
   * \param[in] config     - Definition of the particular problem.
   */
  void DetermineGraphDOFs(const CMeshFEM *femGeometry,
                          CConfig        *config);

  /*!
   * \brief Function, which determines the meta data needed for the computation
            of the Jacobian of the spatial residual.
   * \param[in] DGGeometry     - Geometrical definition of the DG problem.
   * \param[in] colorLocalDOFs - Color of the locally stored DOFs.
   */
  void MetaDataJacobianComputation(const CMeshFEM    *femGeometry,
                                   const vector<int> &colorLocalDOFs);

  /*!
   * \brief Function, which sets up the list of tasks to be carried out in the
            computationally expensive part of the solver.
   * \param[in] config - Definition of the particular problem.
   */
  void SetUpTaskList(CConfig *config);

  /*!
   * \brief Function, which sets up the persistent communication of the flow
            variables in the DOFs.
   * \param[in] DGGeometry - Geometrical definition of the DG problem.
   * \param[in] config     - Definition of the particular problem.
   */
  void PrepareMPICommunication(const CMeshFEM *femGeometry,
                                 CConfig *config);

  /*!
   * \brief Function, which creates the final residual by summing up
            the contributions for the DOFs of the elements considered.
   * \param[in] timeLevel     - Time level of the elements for which the
                                final residual must be created.
   * \param[in] ownedElements - Whether owned or halo elements must be treated.
   */
  void CreateFinalResidual(const unsigned short timeLevel,
                           const bool ownedElements);

  /*!
   * \brief Function, which multiplies the residual by the inverse
            of the (lumped) mass matrix.
   * \param[in]  config    - Definition of the particular problem.
   * \param[in]  useADER   - Whether or not the ADER residual must be multiplied.
   * \param[in]  elemBeg   - Begin index of the element range to be computed.
   * \param[in]  elemEnd   - End index (not included) of the element range to be computed.
   * \param[out] workArray - Work array.
   */
  void MultiplyResidualByInverseMassMatrix(CConfig             *config,
                                           const bool          useADER,
                                           const unsigned long elemBeg,
                                           const unsigned long elemEnd,
                                           su2double           *workArray);

  /*!
   * \brief Function, which computes the residual contribution from a boundary
            face in an inviscid computation when the boundary conditions have
            already been applied.
   * \param[in]     config        - Definition of the particular problem.
   * \param[in]     nFaceSimul    - Number of faces that are treated simultaneously
                                    to improve performance.
   * \param[in]     nPad          - Value of the padding parameter to obtain optimal
                                    performance in the gemm computations.
   * \param[in]     convNumerics - Description of the numerical method.
   * \param[in]     surfElem      - Surface boundary element for which the
                                    contribution to the residual must be computed.
   * \param[in]     solInt0       - Solution in the integration points of side 0.
                                    It is not const, because the array is used for
                                    temporary storage for the residual.
   * \param[in]     solInt1       - Solution in the integration points of side 1.
   * \param[out]    fluxes        - Temporary storage for the fluxes in the
                                    integration points.
   * \param[out]    resFaces      - Array to store the residuals of the face.
   * \param[in,out] indResFaces   - Index in resFaces, where the current residual
                                    should be stored. It is updated in the function
                                    for the next boundary element.
   */
  void ResidualInviscidBoundaryFace(CConfig                  *config,
                                    const unsigned short     nFaceSimul,
                                    const unsigned short     nPad,
                                    CNumerics                *convNumerics,
                                    const CSurfaceElementFEM *surfElem,
                                    su2double                *solInt0,
                                    su2double                *solInt1,
                                    su2double                *fluxes,
                                    su2double                *resFaces,
                                    unsigned long            &indResFaces);

protected:
  /*!
   * \brief Template function, which determines some meta data for the chunk of
            elements/faces that must be treated simulaneously.
   * \param[in]  elem       - Const pointer the volume or face elements for which
                              the meta data must be computed.
   * \param[in]  l          - Start index for the current chunk of elements/faces.
   * \param[in]  elemEnd    - End index (index not included) of the elements to be
                              treated in the residual computation from which this
                              function is called.
   * \param[in]  nElemSimul - Desired number of elements/faces that must be treated
                              simultaneously for optimal performance.
   * \param[in]  nPadMin    - Minimum number of the padding value in the gemm calls.
   * \param[out] lEnd       - Actual end index (not included) for this chunk of
                              elements.
   * \param[out] ind        - Index in the standard elements to which this chunk of
                              elements can be mapped.
   * \param[out] llEnd      - Actual number of elements/faces that are treated
                              simultaneously, llEnd = lEnd - l.
   * \param[out] nPad       - Actual padded N value in the gemm computations for
                              this chunk of elements.
   */
  template <class TElemType>
  void MetaDataChunkOfElem(const TElemType      *elem,
                           const unsigned long  l,
                           const unsigned long  elemEnd,
                           const unsigned short nElemSimul,
                           const unsigned short nPadMin,
                           unsigned long        &lEnd,
                           unsigned short       &ind,
                           unsigned short       &llEnd,
                           unsigned short       &nPad) {

    /* Determine the end index for this chunk of elements that must be
       treated simulaneously. The elements of this chunk must have the
       same standard element in order to make this work. */
    const unsigned long lEndMax = min(l+nElemSimul, elemEnd);

    ind = elem[l].indStandardElement;
    for(lEnd=l+1; lEnd<lEndMax; ++lEnd) {
      if(elem[lEnd].indStandardElement != ind) break;
    }

    /* Store the number of elements that are treated simultaneously in this chunk
       in llEnd and determine the padded N value in the gemm computations. */
    llEnd = lEnd - l;
    nPad  = llEnd*nVar;
    if( nPad%nPadMin ) nPad += nPadMin - (nPad%nPadMin);
  }
};
