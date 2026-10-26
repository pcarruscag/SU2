/*!
 * \file CVariable.hpp
 * \brief Declaration and inlines of the parent class for defining problem
          variables, function definitions in file <i>CVariable.cpp</i>.
          All variables are children of at least this class.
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

#include "../../../Common/include/parallelization/mpi_structure.hpp"

#include <cmath>
#include <iostream>
#include <cstdlib>

#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/containers/container_decorators.hpp"

class CFluidModel;
class CNEMOGas;

/*!
 * \class CVariable
 * \ingroup Variable
 * \brief Main class for defining the variables.
 * \author F. Palacios
 */
class CVariable {
 protected:
  using VectorType = C2DContainer<unsigned long, su2double, StorageType::COLUMN_MAJOR, 64, DYNAMIC_SIZE, 1>;
  using MatrixType = C2DContainer<unsigned long, su2double, StorageType::RowMajor, 64, DYNAMIC_SIZE, DYNAMIC_SIZE>;

  MatrixType solution;    /*!< \brief Solution of the problem. */
  MatrixType solutionOld; /*!< \brief Old solution of the problem R-K. */

  MatrixType userDefinedSource; /*!< \brief User Defined Source of the problem. */

  MatrixType external; /*!< \brief External (outer) contribution in discrete adjoint multizone problems. */

  su2vector<bool> nonPhysical;                  /*!< \brief Non-physical points in the solution (force first order). */
  su2vector<unsigned short> nonPhysicalCounter; /*!< \brief Number of consecutive iterations that a point has been
                                                   treated first-order. After a specified number of successful
                                                   reconstructions, the point can be returned to second-order. */

  VectorType underRelaxation; /*!< \brief Value of the under-relaxation parameter local to the control volume. */
  VectorType localCFL;        /*!< \brief Value of the CFL number local to the control volume. */

  MatrixType solutionTimeN;  /*!< \brief Solution of the problem at time n for dual-time stepping technique. */
  MatrixType solutionTimeN1; /*!< \brief Solution of the problem at time n-1 for dual-time stepping technique. */
  VectorType deltaTime;      /*!< \brief Time step. */

  CVectorOfMatrix gradient; /*!< \brief Gradient of the solution of the problem. */
  C3DDoubleMatrix rmatrix;  /*!< \brief Geometry-based matrix for weighted least squares gradient calculations. */

  MatrixType limiter;     /*!< \brief Limiter of the solution of the problem. */
  MatrixType solutionMax; /*!< \brief Max solution for limiter computation. */
  MatrixType solutionMin; /*!< \brief Min solution for limiter computation. */

  MatrixType auxVar;          /*!< \brief Auxiliary variable for gradient computation. */
  CVectorOfMatrix gradAuxVar; /*!< \brief Gradient of the auxiliary variables of the problem. */

  VectorType maxLambdaInv;  /*!< \brief Maximun inviscid eingenvalue. */
  VectorType maxLambdaVisc; /*!< \brief Maximun viscous eingenvalue. */
  VectorType lambda;        /*!< \brief Value of the eingenvalue. */

  VectorType sensor;             /*!< \brief Pressure sensor for high order central scheme and Roe dissipation. */
  MatrixType undividedLaplacian; /*!< \brief Undivided laplacian of the solution. */

  MatrixType resTruncError; /*!< \brief Truncation error for multigrid cycle. */
  MatrixType residualOld;   /*!< \brief Auxiliary structure for residual smoothing. */
  MatrixType residualSum;   /*!< \brief Auxiliary structure for residual smoothing. */

  MatrixType solutionBGSK; /*!< \brief Old solution container for BGS iterations. */

  su2matrix<AD::Identifier>
      adInputIndex; /*!< \brief Indices of Solution variables in the adjoint vector before solver iteration. */
  su2matrix<AD::Identifier>
      adOutputIndex; /*!< \brief Indices of Solution variables in the adjoint vector after solver iteration. */

  VectorType
      solutionExtra;        /*!< \brief Stores adjoint solution for extra solution variables.
                                        Currently only streamwise periodic pressure-drop for massflow prescribed flows. */
  VectorType externalExtra; /*!< \brief External storage for the adjoint value (i.e. for the OF mainly */

  VectorType solutionExtraBGSK; /*!< \brief Intermediate storage, enables cross term extraction as that is also pushed
                                   to Solution. */

  unsigned long nPoint = 0;        /*!< \brief Number of points in the domain. */
  unsigned long nDim = 0;          /*!< \brief Number of dimension of the problem. */
  unsigned long nVar = 0;          /*!< \brief Number of variables of the problem. */
  unsigned long nPrimVar = 0;      /*!< \brief Number of primitive variables. */
  unsigned long nPrimVarGrad = 0;  /*!< \brief Number of primitives for which a gradient is computed. */
  unsigned long nSecondaryVar = 0; /*!< \brief Number of secondary variables. */
  unsigned long nAuxVar = 0;       /*!< \brief Number of auxiliary variables. */

  /*!< \brief Handed out by the base implementations of the container accessors of fields only
   * some models have, e.g. GetF1blending; a solver that has no such field never reads it. */
  inline static const VectorType EMPTY_VECTOR{};

  /*--- Only allow default construction by derived classes. ---*/
  CVariable() = default;

  inline static void AssertOverride() {
    assert(false && "A base method of CVariable was used, but it should have been overridden by the derived class.");
  }

  void RegisterContainer(bool input, su2activematrix& variable, su2matrix<AD::Identifier>* adIndex = nullptr) {
    const auto nPoint = variable.rows();
    SU2_OMP_FOR_STAT(roundUpDiv(nPoint, omp_get_num_threads()))
    for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
      for (unsigned long iVar = 0; iVar < variable.cols(); ++iVar) {
        if (input)
          AD::RegisterInput(variable(iPoint, iVar));
        else
          AD::RegisterOutput(variable(iPoint, iVar));

        if (adIndex) AD::SetIndex((*adIndex)(iPoint, iVar), variable(iPoint, iVar));
      }
    }
    END_SU2_OMP_FOR
  }

  void RegisterContainer(bool input, su2activematrix& variable, su2matrix<AD::Identifier>& adIndex) {
    RegisterContainer(input, variable, &adIndex);
  }

  void RegisterContainer(bool input, su2activevector& variable, su2vector<AD::Identifier>* adIndex = nullptr) {
    const auto nPoint = variable.rows();
    SU2_OMP_FOR_STAT(roundUpDiv(nPoint, omp_get_num_threads()))
    for (unsigned long iPoint = 0; iPoint < nPoint; ++iPoint) {
      if (input)
        AD::RegisterInput(variable(iPoint));
      else
        AD::RegisterOutput(variable(iPoint));

      if (adIndex) AD::SetIndex((*adIndex)(iPoint), variable(iPoint));
    }
    END_SU2_OMP_FOR
  }

 public:
  /*--- Disable copy and assignment. ---*/
  CVariable(const CVariable&) = delete;
  CVariable(CVariable&&) = delete;
  CVariable& operator=(const CVariable&) = delete;
  CVariable& operator=(CVariable&&) = delete;

  /*!
   * \overload
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CVariable(unsigned long npoint, unsigned long nvar, const CConfig* config);

  /*!
   * \overload
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] adjoint - True if derived class is an adjoint variable.
   */
  CVariable(unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig* config, bool adjoint = false);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CVariable() = default;

  /*!
   * \brief Get the number of auxiliary variables.
   */
  inline unsigned long GetnAuxVar() const { return nAuxVar; }

  /*!
   * \brief Set the value of the solution, all variables.
   * \param[in] iPoint - Point index.
   * \param[in] valSolution - Solution of the problem.
   */
  inline void SetSolution(unsigned long iPoint, const su2double* valSolution) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solution(iPoint, iVar) = valSolution[iVar];
  }

  /*!
   * \brief Set the value of the solution, one variable.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] valSolution - Value of the solution for the index <i>iVar</i>.
   */
  inline void SetSolution(unsigned long iPoint, unsigned long iVar, su2double valSolution) {
    solution(iPoint, iVar) = valSolution;
  }

  /*!
   * \brief Add the value of the solution vector to the previous solution (incremental approach).
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] valSolution - Value of the solution for the index <i>iVar</i>.
   */
  inline void AddDeltaSolution(unsigned long iPoint, unsigned long iVar, su2double valSolution) {
    solution(iPoint, iVar) += valSolution;
  }

  /*!
   * \brief Set the value of the non-physical point.
   * \param[in] iPoint - Point index.
   * \param[in] value - identification of the non-physical point.
   */
  inline void SetNonPhysical(unsigned long iPoint, bool value) {
    if (value) {
      nonPhysical(iPoint) = value;
      nonPhysicalCounter(iPoint) = 0;
    } else {
      nonPhysicalCounter(iPoint)++;
      if (nonPhysicalCounter(iPoint) > 20) {
        nonPhysical(iPoint) = false;
      }
    }
  }

  /*!
   * \brief Get the value of the non-physical boolean at a point.
   * \param[in] iPoint - Point index.
   * \return Value of the Non-physical point.
   */
  inline bool GetNonPhysical(unsigned long iPoint) { return nonPhysical(iPoint); }

  /*!
   * \brief Get the solution.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline su2double GetSolution(unsigned long iPoint, unsigned long iVar) const { return solution(iPoint, iVar); }

  /*!
   * \brief Get the old solution of the problem (Runge-Kutta method)
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline su2double GetSolutionOld(unsigned long iPoint, unsigned long iVar) const { return solutionOld(iPoint, iVar); }

  /*!
   * \brief Set the value of the old solution.
   * \param[in] iPoint - Point index.
   * \param[in] valSolutionOld - Pointer to the residual vector.
   */
  inline void SetSolutionOld(unsigned long iPoint, const su2double* valSolutionOld) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solutionOld(iPoint, iVar) = valSolutionOld[iVar];
  }

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] iPoint - Point index.
   * \param[in] valSolutionOld - Value of the old solution for the index <i>iVar</i>.
   */
  inline void SetSolutionOld(unsigned long iPoint, unsigned long iVar, su2double valSolutionOld) {
    solutionOld(iPoint, iVar) = valSolutionOld;
  }

  /*!
   * \brief Set old variables to the value of the current variables.
   */
  void SetOldSolution();

  /*!
   * \brief Set variables to the value of the old variables.
   */
  void SetSolutionFromOld();

  /*!
   * \brief Set the variable solution at time n.
   */
  void SetSolutionTimeN();

  /*!
   * \brief Set the variable solution at time n-1.
   */
  void SetSolutionTimeN1();

  /*!
   * \brief Set the variable solution at time n.
   * \param[in] iPoint - Point index.
   */
  inline void SetSolutionTimeN(unsigned long iPoint, const su2double* sol) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solutionTimeN(iPoint, iVar) = sol[iVar];
  }

  /*!
   * \brief Set the variable solution at time n-1.
   * \param[in] iPoint - Point index.
   */
  inline void SetSolutionTimeN1(unsigned long iPoint, const su2double* sol) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solutionTimeN1(iPoint, iVar) = sol[iVar];
  }

  /*!
   * \brief Set the variable solution at time n.
   * \param[in] iPoint - Point index.
   */
  inline void SetSolutionTimeN(unsigned long iPoint, unsigned long iVar, su2double sol) {
    solutionTimeN(iPoint, iVar) = sol;
  }

  /*!
   * \brief Set the variable solution at time n-1.
   * \param[in] iPoint - Point index.
   */
  inline void SetSolutionTimeN1(unsigned long iPoint, unsigned long iVar, su2double sol) {
    solutionTimeN1(iPoint, iVar) = sol;
  }

  /*!
   * \brief Virtual Member. Specify a vector to set the velocity components of the solution.
   *        Multiplied by density for compressible cases.
   * \param[in] iPoint - Point index.
   * \param[in] valVector - Pointer to the vector.
   */
  inline virtual void SetVelSolutionVector(unsigned long iPoint, const su2double* valVector) {}

  /*!
   * \brief Add a value to the solution.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Number of the variable.
   * \param[in] valSolution - Value that we want to add to the solution.
   */
  inline void AddSolution(unsigned long iPoint, unsigned long iVar, su2double valSolution) {
    solution(iPoint, iVar) = solutionOld(iPoint, iVar) + valSolution;
  }

  /*!
   * \brief Add a value to the solution.
   * \param[in] iPoint - Point index.
   * \param[in] valSolution - Value that we want to add to the solution.
   */
  inline void AddSolution(unsigned long iPoint, const su2double* valSolution) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solution(iPoint, iVar) += valSolution[iVar];
  }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline virtual su2double GetSolutionNew(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual su2double GetRoeDissipation(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual void SetRoeDissipation(unsigned long iPoint, su2double dissipation) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual void SetRoeDissipationFD(unsigned long iPoint, su2double wallDist) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] delta - A scalar measure of the grid size
   * \param[in] constDES - The DES constant (C_DES)
   */
  inline virtual void SetRoeDissipationNTS(unsigned long iPoint, su2double delta, su2double constDES) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual su2double GetDESLengthScale(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual void SetDESLengthScale(unsigned long iPoint, su2double desLengthscale) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual su2double GetLESMode(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] lesMode - Value of the LES sensor.
   */
  inline virtual void SetLESMode(unsigned long iPoint, su2double lesMode) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Dimension index.
   */
  inline virtual su2double GetLangevinSourceTerms(unsigned long iPoint, unsigned short iDim) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Dimension index.
   * \param[in] stochSource - Source term in Langevin equations.
   */
  inline virtual void SetLangevinSourceTerms(unsigned long iPoint, unsigned short iDim, su2double stochSource) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] integral - Value of the integral.
   */
  inline virtual void SetBesselIntegral(unsigned long iPoint, su2double integral) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetBesselIntegral(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  virtual void SetSolutionNew() {}

  /*!
   * \brief Set external contributions to zero.
   */
  void SetExternalZero();

  /*!
   * \brief Set Dual-time derivative contributions to the external.
   */
  inline virtual void SetExternalToDualTimeDer() { SetExternalZero(); }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Number of the variable.
   * \param[in] valSolution - Value that we want to add to the solution.
   */
  inline virtual void AddSolutionNew(unsigned long iPoint, unsigned long iVar, su2double valSolution) {}

  /*!
   * \brief Add a value to the External vector.
   * \param[in] iPoint - Point index.
   * \param[in] sol - vector that has to be added component-wise
   */
  inline void AddExternal(unsigned long iPoint, const su2double* sol) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) external(iPoint, iVar) += sol[iVar];
  }

  /*!
   * \brief Store the adjoint solution of the extra adjoint into the external container.
   */
  void SetExternalExtraToSolutionExtra() {
    assert(solutionExtra.size() == externalExtra.size());
    for (auto iEntry = 0ul; iEntry < solutionExtra.size(); iEntry++) externalExtra[iEntry] = solutionExtra[iEntry];
  }

  /*!
   * \brief Add the external contribution to the solution for the extra adjoint solutions.
   */
  void AddExternalExtraToSolutionExtra() {
    assert(solutionExtra.size() == externalExtra.size());
    for (auto iEntry = 0ul; iEntry < solutionExtra.size(); iEntry++) solutionExtra[iEntry] += externalExtra[iEntry];
  }

  /*!
   * \brief Return the extra adjoint solution.
   * \return Reference to extra adjoint solution.
   */
  inline VectorType& GetSolutionExtra() { return solutionExtra; }
  inline const VectorType& GetSolutionExtra() const { return solutionExtra; }

  /*!
   * \brief Update the variables using a conservative format.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] valSolution - Value of the solution change.
   * \param[in] lowerlimit - Lower value for Solution clipping.
   * \param[in] upperlimit - Upper value for Solution clipping.
   * \param[in] sol2Conservative - Factor multiplied to Solution to get transported variable.
   * \param[in] sol2ConservativeOld - Factor multiplied to Solution to get transported variable, of the previous
   * Iteration.
   */
  inline void AddClippedSolution(unsigned long iPoint, unsigned long iVar, su2double valSolution, su2double lowerlimit,
                                 su2double upperlimit, su2double sol2Conservative = 1.0,
                                 su2double sol2ConservativeOld = 1.0) {
    su2double valNew = (solutionOld(iPoint, iVar) * sol2ConservativeOld + valSolution) / sol2Conservative;
    solution(iPoint, iVar) = min(max(valNew, lowerlimit), upperlimit);
  }

  /*!
   * \brief Get the entire solution of the problem.
   * \return Reference to the solution matrix.
   */
  inline const MatrixType& GetSolution() const { return solution; }
  inline MatrixType& GetSolution() { return solution; }

  /*!
   * \brief Get the solution of the problem.
   * \param[in] iPoint - Point index.
   * \return Pointer to the solution vector.
   */
  inline su2double* GetSolution(unsigned long iPoint) { return solution[iPoint]; }

  /*!
   * \brief Get the entire User Define Source of the problem.
   * \return Reference to the solution matrix.
   */
  inline const MatrixType& GetUserDefinedSource() const { return userDefinedSource; }
  inline MatrixType& GetUserDefinedSource() { return userDefinedSource; }

  /*!
   * \brief Get the old solution of the problem (Runge-Kutta method)
   * \param[in] iPoint - Point index.
   * \return Pointer to the old solution vector.
   */
  inline su2double* GetSolutionOld(unsigned long iPoint) { return solutionOld[iPoint]; }

  /*!
   * \brief Get the external contributions of the problem.
   * \param[in] iPoint - Point index.
   * \return Pointer to the External row for iPoint.
   */
  inline const su2double* GetExternal(unsigned long iPoint) const { return external[iPoint]; }
  inline const MatrixType& GetExternal() const { return external; }

  /*!
   * \brief Get the solution at time n.
   * \param[in] iPoint - Point index.
   * \return Pointer to the solution (at time n) vector.
   */
  inline su2double* GetSolutionTimeN(unsigned long iPoint) { return solutionTimeN[iPoint]; }
  inline MatrixType& GetSolutionTimeN() { return solutionTimeN; }

  /*!
   * \brief Get the solution at time n-1.
   * \param[in] iPoint - Point index.
   * \return Pointer to the solution (at time n-1) vector.
   */
  inline su2double* GetSolutionTimeN1(unsigned long iPoint) { return solutionTimeN1[iPoint]; }
  inline MatrixType& GetSolutionTimeN1() { return solutionTimeN1; }

  /*!
   * \brief Set the value of the old residual.
   * \param[in] iPoint - Point index.
   * \param[in] valResidualOld - Pointer to the residual vector.
   */
  inline void SetResidualOld(unsigned long iPoint, const su2double* valResidualOld) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) residualOld(iPoint, iVar) = valResidualOld[iVar];
  }

  /*!
   * \brief Add a value to the summed residual vector.
   * \param[in] iPoint - Point index.
   * \param[in] residual - Pointer to the residual vector.
   */
  inline void AddResidualSum(unsigned long iPoint, const su2double* residual) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) residualSum(iPoint, iVar) += residual[iVar];
  }

  /*!
   * \brief Set summed residual vector to zero value.
   */
  inline void SetResidualSumZero(unsigned long iPoint) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) residualSum(iPoint, iVar) = 0.0;
  }

  /*!
   * \brief Get the value of the summed residual.
   * \param[in] iPoint - Point index.
   * \return Pointer to the summed residual.
   */
  inline su2double* GetResidualSum(unsigned long iPoint) { return residualSum[iPoint]; }

  /*!
   * \brief Get the value of the old residual.
   * \param[in] iPoint - Point index.
   * \return Pointer to the old residual.
   */
  inline su2double* GetResidualOld(unsigned long iPoint) { return residualOld[iPoint]; }

  /*!
   * \brief Get the value of the summed residual.
   * \param[in] iPoint - Point index.
   * \param[in] residual - Pointer to the summed residual.
   */
  inline void GetResidualSum(unsigned long iPoint, su2double* residual) const {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) residual[iVar] = residualSum(iPoint, iVar);
  }

  /*!
   * \brief Set the value of the under-relaxation parameter for the current control volume (CV).
   * \param[in] iPoint - Point index.
   * \param[in] valUnderRelaxation - the input value of the under-relaxation parameter for this CV.
   */
  inline void SetUnderRelaxation(unsigned long iPoint, su2double valUnderRelaxation) {
    underRelaxation(iPoint) = valUnderRelaxation;
  }

  /*!
   * \brief Get the value of the under-relaxation parameter for the current control volume (CV).
   * \param[in] iPoint - Point index.
   * \return Value of the under-relaxation parameter for this CV.
   */
  inline su2double GetUnderRelaxation(unsigned long iPoint) const { return underRelaxation(iPoint); }

  /*!
   * \brief Set the value of the local CFL number for the current control volume (CV).
   * \param[in] iPoint - Point index.
   * \param[in] cfl - the input value of the local CFL number for this CV.
   */
  inline void SetLocalCFL(unsigned long iPoint, su2double cfl) { localCFL(iPoint) = cfl; }

  /*!
   * \brief Get the value of the local CFL number for the current control volume (CV).
   * \param[in] iPoint - Point index.
   * \return Value of the local CFL number for this CV.
   */
  inline su2double GetLocalCFL(unsigned long iPoint) const { return localCFL(iPoint); }

  /*!
   * \brief Get the entire Aux matrix of the problem.
   * \return Reference to the aux var  matrix.
   */
  inline const MatrixType& GetAuxVar(void) const { return auxVar; }

  /*!
   * \brief Get the Aux var value at Point i, variable j.
   */
  inline su2double GetAuxVar(unsigned long iPoint, unsigned long iVar = 0) const { return auxVar(iPoint, iVar); }

  /*!
   * \brief Set auxiliary variables.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Varriable indexs
   * \param[in] auxvar - Value of the auxiliar variable.
   */
  inline void SetAuxVar(unsigned long iPoint, unsigned long iVar, const su2double auxvar) {
    auxVar(iPoint, iVar) = auxvar;
  }

  /*!
   * \brief Set value of auxillary gradients.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] iDim - Index of the dimension.
   * \param[in] value - Value of the gradient.
   */
  inline void SetAuxVarGradient(unsigned long iPoint, unsigned long iVar, unsigned long iDim, su2double value) {
    gradAuxVar(iPoint, iVar, iDim) = value;
  }

  /*!
   * \brief Get the gradient of the auxilary variables.
   * \return Reference to gradient.
   */
  inline CVectorOfMatrix& GetAuxVarGradient(void) { return gradAuxVar; }
  inline const CVectorOfMatrix& GetAuxVarGradient(void) const { return gradAuxVar; }

  /*!
   * \brief Get the value of the auxilliary gradient.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the solution gradient.
   */
  inline su2double GetAuxVarGradient(unsigned long iPoint, unsigned long iVar, unsigned long iDim) const {
    return gradAuxVar(iPoint, iVar, iDim);
  }

  /*!
   * \brief Get the value of the auxilliary gradient.
   * \param[in] iPoint - Point index.
   * \return Value of the solution gradient.
   */
  inline CMatrixView<su2double> GetAuxVarGradient(unsigned long iPoint) { return gradAuxVar[iPoint]; }

  /*!
   * \brief Add a value to the truncation error.
   * \param[in] iPoint - Point index.
   * \param[in] truncationError - Value that we want to add to the truncation error.
   */
  inline void AddResTruncError(unsigned long iPoint, const su2double* truncationError) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) resTruncError(iPoint, iVar) += truncationError[iVar];
  }

  /*!
   * \brief Subtract a value to the truncation error.
   * \param[in] iPoint - Point index.
   * \param[in] truncationError - Value that we want to subtract to the truncation error.
   */
  inline void SubtractResTruncError(unsigned long iPoint, const su2double* truncationError) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) resTruncError(iPoint, iVar) -= truncationError[iVar];
  }

  /*!
   * \brief Set the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline void SetResTruncErrorZero(unsigned long iPoint) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) resTruncError(iPoint, iVar) = 0.0;
  }

  /*!
   * \brief Set the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline void SetValResTruncErrorZero(unsigned long iPoint, unsigned long iVar) { resTruncError(iPoint, iVar) = 0.0; }

  /*!
   * \brief Set the momentum part of the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline virtual void SetVelResTruncErrorZero(unsigned long iPoint) {}

  /*!
   * \brief Set the velocity of the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline void SetEnergyResTruncErrorZero(unsigned long iPoint) { resTruncError(iPoint, nDim + 1) = 0.0; }

  /*!
   * \brief Get the truncation error.
   * \param[in] iPoint - Point index.
   * \return Pointer to the truncation error.
   */
  inline su2double* GetResTruncError(unsigned long iPoint) { return resTruncError[iPoint]; }

  /*!
   * \brief Get the truncation error.
   * \param[in] iPoint - Point index.
   * \param[in] truncError - Pointer to the truncation error.
   */
  inline void GetResTruncError(unsigned long iPoint, su2double* truncError) const {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) truncError[iVar] = resTruncError(iPoint, iVar);
  }

  /*!
   * \brief Set the truncation error.
   * \param[in] iPoint - Point index.
   * \param[in] truncError - Pointer to the truncation error.
   */
  inline void SetResTruncError(unsigned long iPoint, su2double* truncError) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) resTruncError(iPoint, iVar) = truncError[iVar];
  }

  /*!
   * \brief Set the gradient of the solution.
   * \param[in] iPoint - Point index.
   * \param[in] valGradient - Gradient of the solution.
   */
  inline void SetGradient(unsigned long iPoint, su2double** valGradient) {
    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      for (unsigned long iDim = 0; iDim < nDim; iDim++) gradient(iPoint, iVar, iDim) = valGradient[iVar][iDim];
  }

  /*!
   * \brief Get the gradient of the entire solution.
   * \return Reference to gradient.
   */
  inline CVectorOfMatrix& GetGradient(void) { return gradient; }
  inline const CVectorOfMatrix& GetGradient(void) const { return gradient; }

  /*!
   * \brief Get the value of the solution gradient.
   * \param[in] iPoint - Point index.
   * \return Value of the gradient solution.
   */
  inline CMatrixView<su2double> GetGradient(unsigned long iPoint) { return gradient[iPoint]; }

  /*!
   * \brief Get the value of the solution gradient.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the solution gradient.
   */
  inline su2double GetGradient(unsigned long iPoint, unsigned long iVar, unsigned long iDim) const {
    return gradient(iPoint, iVar, iDim);
  }

  /*!
   * \brief Add <i>value</i> to the Rmatrix for least squares gradient calculations.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Index of the dimension.
   * \param[in] jDim - Index of the dimension.
   * \param[in] value - Value of the Rmatrix entry.
   */
  inline void AddRmatrix(unsigned long iPoint, unsigned long iDim, unsigned long jDim, su2double value) {
    rmatrix(iPoint, iDim, jDim) += value;
  }

  /*!
   * \brief Get the value of the Rmatrix entry for least squares gradient calculations.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Index of the dimension.
   * \param[in] jDim - Index of the dimension.
   * \return Value of the Rmatrix entry.
   */
  inline su2double GetRmatrix(unsigned long iPoint, unsigned long iDim, unsigned long jDim) const {
    return rmatrix(iPoint, iDim, jDim);
  }

  /*!
   * \brief Get the value Rmatrix for the entire domain.
   * \return Reference to the Rmatrix.
   */
  inline C3DDoubleMatrix& GetRmatrix(void) { return rmatrix; }

  /*!
   * \brief Get the slope limiter.
   * \return Reference to the limiters vector.
   */
  inline MatrixType& GetLimiter(void) { return limiter; }
  inline const MatrixType& GetLimiter(void) const { return limiter; }

  /*!
   * \brief Get the value of the slope limiter.
   * \param[in] iPoint - Point index.
   * \return Pointer to the limiters vector.
   */
  inline su2double* GetLimiter(unsigned long iPoint) { return limiter[iPoint]; }

  /*!
   * \brief Get the value of the slope limiter.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Value of the limiter vector for the variable <i>iVar</i>.
   */
  inline su2double GetLimiter(unsigned long iPoint, unsigned long iVar) const { return limiter(iPoint, iVar); }

  /*!
   * \brief Get the min solution.
   * \return Value of the min solution for the domain.
   */
  inline MatrixType& GetSolutionMax() { return solutionMax; }
  inline const MatrixType& GetSolutionMax() const { return solutionMax; }

  /*!
   * \brief Get the min solution.
   * \return Value of the min solution for the domain.
   */
  inline MatrixType& GetSolutionMin() { return solutionMin; }
  inline const MatrixType& GetSolutionMin() const { return solutionMin; }

  /*!
   * \brief Set the value of the time step.
   * \param[in] iPoint - Point index.
   * \param[in] valDeltaTime - Value of the time step.
   */
  inline void SetDeltaTime(unsigned long iPoint, su2double valDeltaTime) { deltaTime(iPoint) = valDeltaTime; }

  /*!
   * \brief Get the value of the time step.
   * \param[in] iPoint - Point index.
   * \return Value of the time step.
   */
  inline su2double GetDeltaTime(unsigned long iPoint) const { return deltaTime(iPoint); }

  /*!
   * \brief Set the value of the maximum eigenvalue for the inviscid terms of the PDE.
   * \param[in] iPoint - Point index.
   * \param[in] maxLambda - Value of the maximum eigenvalue for the inviscid terms of the PDE.
   */
  inline void SetMaxLambdaInv(unsigned long iPoint, su2double maxLambda) { maxLambdaInv(iPoint) = maxLambda; }

  /*!
   * \brief Set the value of the maximum eigenvalue for the viscous terms of the PDE.
   * \param[in] iPoint - Point index.
   * \param[in] maxLambda - Value of the maximum eigenvalue for the viscous terms of the PDE.
   */
  inline void SetMaxLambdaVisc(unsigned long iPoint, su2double maxLambda) { maxLambdaVisc(iPoint) = maxLambda; }

  /*!
   * \brief Add a value to the maximum eigenvalue for the inviscid terms of the PDE.
   * \param[in] iPoint - Point index.
   * \param[in] maxLambda - Value of the maximum eigenvalue for the inviscid terms of the PDE.
   */
  inline void AddMaxLambdaInv(unsigned long iPoint, su2double maxLambda) { maxLambdaInv(iPoint) += maxLambda; }

  /*!
   * \brief Add a value to the maximum eigenvalue for the viscous terms of the PDE.
   * \param[in] iPoint - Point index.
   * \param[in] maxLambda - Value of the maximum eigenvalue for the viscous terms of the PDE.
   */
  inline void AddMaxLambdaVisc(unsigned long iPoint, su2double maxLambda) { maxLambdaVisc(iPoint) += maxLambda; }

  /*!
   * \brief Get the value of the maximum eigenvalue for the inviscid terms of the PDE.
   * \param[in] iPoint - Point index.
   * \return the value of the maximum eigenvalue for the inviscid terms of the PDE.
   */
  inline su2double GetMaxLambdaInv(unsigned long iPoint) const { return maxLambdaInv(iPoint); }

  /*!
   * \brief Get the value of the maximum eigenvalue for the viscous terms of the PDE.
   * \param[in] iPoint - Point index.
   * \return the value of the maximum eigenvalue for the viscous terms of the PDE.
   */
  inline su2double GetMaxLambdaVisc(unsigned long iPoint) const { return maxLambdaVisc(iPoint); }

  /*!
   * \brief Set the value of the spectral radius.
   * \param[in] iPoint - Point index.
   * \param[in] valLambda - Value of the spectral radius.
   */
  inline void SetLambda(unsigned long iPoint, su2double valLambda) { lambda(iPoint) = valLambda; }

  /*!
   * \brief Add the value of the spectral radius.
   * \param[in] iPoint - Point index.
   * \param[in] valLambda - Value of the spectral radius.
   */
  inline void AddLambda(unsigned long iPoint, su2double valLambda) { lambda(iPoint) += valLambda; }

  /*!
   * \brief Get the value of the spectral radius.
   * \param[in] iPoint - Point index.
   * \return Value of the spectral radius.
   */
  inline su2double GetLambda(unsigned long iPoint) const { return lambda(iPoint); }
  inline const VectorType& GetLambda() const { return lambda; }

  /*!
   * \brief Set pressure sensor.
   * \param[in] iPoint - Point index.
   * \param[in] valSensor - Value of the pressure sensor.
   */
  inline void SetSensor(unsigned long iPoint, su2double valSensor) { sensor(iPoint) = valSensor; }

  /*!
   * \brief Get the pressure sensor.
   * \param[in] iPoint - Point index.
   * \return Value of the pressure sensor.
   */
  inline su2double GetSensor(unsigned long iPoint) const { return sensor(iPoint); }
  inline const VectorType& GetSensor() const { return sensor; }

  /*!
   * \brief Increment the value of the undivided laplacian of the solution.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Variable of the undivided laplacian.
   * \param[in] undLapl - Value of the undivided solution.
   */
  inline void AddUndLapl(unsigned long iPoint, unsigned long iVar, su2double undLapl) {
    undividedLaplacian(iPoint, iVar) += undLapl;
  }

  /*!
   * \brief Set a value to the undivided laplacian.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Variable of the undivided laplacian.
   * \param[in] undLapl - Value of the undivided laplacian.
   */
  inline void SetUndLapl(unsigned long iPoint, unsigned long iVar, su2double undLapl) {
    undividedLaplacian(iPoint, iVar) = undLapl;
  }

  /*!
   * \brief Get the undivided laplacian of the solution.
   * \param[in] iPoint - Point index.
   * \return Pointer to the undivided laplacian vector.
   */
  inline su2double* GetUndividedLaplacian(unsigned long iPoint) { return undividedLaplacian[iPoint]; }

  /*!
   * \brief Get the undivided laplacian of the solution.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Variable of the undivided laplacian.
   * \return Value of the undivided laplacian vector.
   */
  inline su2double GetUndividedLaplacian(unsigned long iPoint, unsigned long iVar) const {
    return undividedLaplacian(iPoint, iVar);
  }
  inline const MatrixType& GetUndividedLaplacian() const { return undividedLaplacian; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the flow density.
   */
  inline virtual su2double GetDensity(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the flow density.
   */
  inline virtual su2double GetDensity(unsigned long iPoint, unsigned long iSpecies) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] species - Index of species s.
   * \return Value of the mass fraction of species s.
   */
  inline virtual su2double GetMassFraction(unsigned long iPoint, unsigned long species) const { return 0.0; }

  /*!
   * \brief Get the species enthalpy.
   * \return Value of the species enthalpy.
   */
  inline virtual su2double* GetEnthalpys(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the flow energy.
   */
  inline virtual su2double GetEnergy(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Pointer to the force projection vector.
   */
  inline virtual su2double* GetForceProjVector(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Pointer to the objective function source.
   */
  inline virtual su2double* GetObjFuncSource(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the eddy viscosity.
   */
  inline virtual su2double GetEddyViscosity(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the flow enthalpy.
   */
  inline virtual su2double GetEnthalpy(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the flow pressure.
   */
  inline virtual su2double GetPressure(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] valVector - Direction of projection.
   * \return Value of the projected velocity.
   */
  inline virtual su2double GetProjVel(unsigned long iPoint, const su2double* valVector) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the sound speed.
   */
  inline virtual su2double GetSoundSpeed(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the beta for the incompressible flow.
   */
  inline virtual su2double GetBetaInc2(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the temperature.
   */
  inline virtual su2double GetTemperature(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the vibrational-electronic temperature.
   */
  inline virtual su2double GetTemperatureVe(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member -- Get the mixture specific heat at constant volume (trans.-rot.).
   * \param[in] iPoint - Point index.
   * \return \f$\rho C^{t-r}_{v} \f$
   */
  inline virtual su2double GetRhoCvTr(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member -- Get the mixture specific heat at constant volume (vib.-el.).
   * \param[in] iPoint - Point index.
   * \return \f$\rho C^{v-e}_{v} \f$
   */
  inline virtual su2double GetRhoCvVe(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the velocity for the dimension <i>iDim</i>.
   */
  inline virtual su2double GetVelocity(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the velocity gradient.
   */
  inline virtual CMatrixView<const su2double> GetVelocityGradient(unsigned long iPoint) const {
    return CMatrixView<const su2double>();
  }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Norm 2 of the velocity vector.
   */
  inline virtual su2double GetVelocity2(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return The laminar viscosity of the flow.
   */
  inline virtual su2double GetLaminarViscosity(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the species diffusion coefficient.
   */
  inline virtual su2double* GetDiffusionCoeff(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the thermal conductivity (translational/rotational)
   */
  inline virtual su2double GetThermalConductivity(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the mass diffusivity.
   */
  inline virtual su2double GetDiffusivity(unsigned long iPoint, unsigned short ivar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the chemical source term.
   */
  inline virtual su2double GetChemicalSourceTerm(unsigned long iPoint, unsigned short ivar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the heat release due to combustion.
   */
  inline virtual su2double GetHeatRelease(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the specific heat at constant P
   */
  inline virtual su2double GetSpecificHeatCp(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the specific heat at constant V
   */
  inline virtual su2double GetSpecificHeatCv(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the thermal conductivity (vibrational)
   */
  inline virtual su2double GetThermalConductivityVe(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Sets separation intermittency
   */
  inline virtual void SetGammaSep(unsigned long iPoint, su2double gammaSep) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Sets Effective intermittency
   */
  inline virtual void SetGammaEff(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the vorticity.
   */
  inline virtual su2double* GetVorticity(unsigned long iPoint) { return nullptr; }
  inline virtual const su2double* GetVorticity(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of strain rate magnitude.
   */
  inline virtual su2double GetStrainMag(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] forceProjVector - Pointer to the force projection vector.
   */
  inline virtual void SetForceProjVector(unsigned long iPoint, const su2double* forceProjVector) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] setObjFuncSource - Pointer to the objective function source.
   */
  inline virtual void SetObjFuncSource(unsigned long iPoint, const su2double* setObjFuncSource) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \return Value of the gamma_BC of B-C transition model.
   */
  inline virtual su2double GetGammaBC(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual void SetGammaBC(unsigned long iPoint, su2double gamma) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] eddyVisc - Value of the eddy viscosity.
   */
  inline virtual void SetEddyViscosity(unsigned long iPoint, su2double eddyVisc) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual void SetEnthalpy(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, CConfig* config) { return true; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, CFluidModel* fluidModel) { return true; }

  /*!
   * \brief A virtual member.
   * \param[in] iPoint - Point index.
   * \param[in] fluidmodel - fluid model.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, CNEMOGas* fluidmodel) { return false; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetSecondaryVar(unsigned long iPoint, CFluidModel* fluidModel) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, su2double sharpEdgeDistance, bool check, CConfig* config) {
    return true;
  }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, su2double eddyVisc, su2double turbKe, CConfig* config) {
    return true;
  }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, su2double eddyVisc, su2double turbKe, CFluidModel* fluidModel) {
    return true;
  }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, su2double densityInf, CConfig* config) { return true; }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetPrimVar(unsigned long iPoint, su2double densityInf, su2double viscosityInf, su2double eddyVisc,
                                 su2double turbKe, CConfig* config) {
    return true;
  }

  /*!
   * \brief Get the primitive variables for all points.
   * \return Reference to primitives.
   */
  inline virtual const MatrixType& GetPrimitive() const {
    AssertOverride();
    return solution;
  }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetPrimitive(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetPrimitive(unsigned long iPoint, unsigned long iVar, su2double prim) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetPrimitive(unsigned long iPoint, const su2double* prim) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double* GetPrimitive(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetSecondary(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetSecondary(unsigned long iPoint, unsigned long iVar, su2double secondary) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetSecondary(unsigned long iPoint, const su2double* secondary) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdPdrhoE(unsigned long iPoint, su2double dPdrhoE) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdPdeRho(unsigned long iPoint, su2double dPdeRho) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdTdrhoE(unsigned long iPoint, su2double dTdrhoE) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdTdeRho(unsigned long iPoint, su2double dTdeRho) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdmudrhoT(unsigned long iPoint, su2double dmudrhoT) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdmudTRho(unsigned long iPoint, su2double dmudTRho) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdktdrhoT(unsigned long iPoint, su2double dktdrhoT) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetdktdTRho(unsigned long iPoint, su2double dktdTRho) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double* GetSecondary(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetDensity(unsigned long iPoint, su2double density) { return false; }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetDensity(unsigned long iPoint) { return false; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetPressure(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetVelocity(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetBetaInc2(unsigned long iPoint, su2double betainc2) {}

  /*!
   * \brief A virtual member.
   * \param[in] phi - Value of the adjoint velocity.
   */
  inline virtual void SetPhiOld(unsigned long iPoint, const su2double* phi) {}

  /*!
   * \brief A virtual member.
   * \param[in] gamma - Ratio of Specific heats
   */
  inline virtual bool SetPressure(unsigned long iPoint, su2double gamma) { return false; }

  /*!
   * \brief A virtual member.
   * \param[in] config
   */
  inline virtual bool SetPressure(unsigned long iPoint, CConfig* config) { return false; }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetPressure(unsigned long iPoint, su2double gamma, su2double turbKe) { return false; }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double* GetdPdU(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double* GetdTdU(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double* GetdTvedU(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual bool SetSoundSpeed(unsigned long iPoint, su2double soundspeed2) { return false; }

  /*!
   * \brief A virtual member.
   * \param[in] gasConstant - Value of the Gas Constant
   */
  inline virtual bool SetTemperature(unsigned long iPoint, su2double gasConstant) { return false; }

  /*!
   * \brief Sets the vibrational electronic temperature of the flow.
   * \return Value of the temperature of the flow.
   */
  inline virtual bool SetTemperatureVe(unsigned long iPoint, su2double tve) { return false; }

  /*!
   * \brief A virtual member.
   * \param[in] config - Configuration parameters.
   */
  inline virtual bool SetTemperature(unsigned long iPoint, CConfig* config) { return false; }

  /*!
   * \brief A virtual member.
   * \param[in] config - Configuration parameters.
   */
  inline virtual void SetPrimitive(unsigned long iPoint, CConfig* config) {}

  /*!
   * \brief Set the thermal coefficient.
   * \param[in] config - Configuration parameters.
   */
  inline virtual void SetThermalCoeff(unsigned long iPoint, CConfig* config) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetStressFEM(unsigned long iPoint, unsigned long iVar, su2double stress) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void AddStressFEM(unsigned long iPoint, unsigned long iVar, su2double stress) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual const su2double* GetStressFEM(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetVonMisesStress(unsigned long iPoint, su2double stress) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetVonMisesStress(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void AddSurfaceLoadRes(unsigned long iPoint, const su2double* surfForce) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetSurfaceLoadRes(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void ClearSurfaceLoadRes() {}

  /*!
   * \brief A virtual member.
   */
  virtual void SetSurfaceLoadResN() {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetSurfaceLoadResN(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void AddBodyForcesRes(unsigned long iPoint, const su2double* bodyForce) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetBodyForcesRes(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void ClearBodyForcesRes(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetFlowTraction(unsigned long iPoint, const su2double* flowTraction) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void AddFlowTraction(unsigned long iPoint, const su2double* flowTraction) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetFlowTraction(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  virtual void SetFlowTractionN() {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetFlowTractionN(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetIsVertex(unsigned long iPoint, bool isVertex) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual bool GetIsVertex(unsigned long iPoint) const { return false; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetVelocity2(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   * \param[in] velocity - Pointer to the velocity.
   */
  inline virtual void SetVelocityOld(unsigned long iPoint, const su2double* velocity) {}

  /*!
   * \brief A virtual member.
   * \param[in] laminarViscosity
   */
  inline virtual void SetLaminarViscosity(unsigned long iPoint, su2double laminarViscosity) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetLaminarViscosity(unsigned long iPoint, CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] thermalConductivity
   */
  inline virtual void SetThermalConductivity(unsigned long iPoint, su2double thermalConductivity) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetThermalConductivity(unsigned long iPoint, CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] cp - Constant pressure specific heat.
   */
  inline virtual void SetSpecificHeatCp(unsigned long iPoint, su2double cp) {}

  /*!
   * \brief A virtual member.
   * \param[in] cv - Constant volume specific heat.
   */
  inline virtual void SetSpecificHeatCv(unsigned long iPoint, su2double cv) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetVelSolutionDVector(unsigned long iPoint) {}

  /*!
   * \brief A virtual member.
   * \param[in] iVar - Index of the variable.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the primitive variables gradient.
   */
  inline virtual su2double GetGradientPrimitive(unsigned long iPoint, unsigned long iVar, unsigned long iDim) const {
    return 0.0;
  }

  /*!
   * \brief Get the primitive variable gradients for all points.
   * \return Reference to primitive variable gradient.
   */
  inline virtual CVectorOfMatrix& GetGradientPrimitive() {
    AssertOverride();
    return gradient;
  }
  inline virtual const CVectorOfMatrix& GetGradientPrimitive() const {
    AssertOverride();
    return gradient;
  }

  /*!
   * \brief Get the primitive variables limiter.
   * \return Primitive variables limiter for the entire domain.
   */
  inline virtual MatrixType& GetLimiterPrimitive() {
    AssertOverride();
    return limiter;
  }
  inline virtual const MatrixType& GetLimiterPrimitive() const {
    AssertOverride();
    return limiter;
  }

  /*!
   * \brief A virtual member.
   * \param[in] iVar - Index of the variable.
   * \return Value of the primitive variables gradient.
   */
  inline virtual su2double GetLimiterPrimitive(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \return Value of the primitive variables gradient.
   */
  inline virtual CMatrixView<su2double> GetGradientPrimitive(unsigned long iPoint, unsigned long iVar = 0) {
    return nullptr;
  }

  /*!
   * \brief A virtual member.
   * \return Value of the primitive variables gradient.
   */
  inline virtual su2double* GetLimiterPrimitive(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief Get the value of the primitive gradient for MUSCL reconstruction.
   * \return Value of the primitive gradient for MUSCL reconstruction.
   */
  inline virtual CMatrixView<su2double> GetGradientReconstruction(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief Get the reconstruction gradient for primitive variable at all points.
   * \return Reference to variable reconstruction gradient.
   */
  inline virtual CVectorOfMatrix& GetGradientReconstruction() {
    AssertOverride();
    return gradient;
  }
  inline virtual const CVectorOfMatrix& GetGradientReconstruction() const {
    AssertOverride();
    return gradient;
  }

  /*!
   * \brief Set the blending function for the blending of k-w and k-eps.
   * \param[in] viscosity - Value of the vicosity.
   * \param[in] density - Value of the density.
   * \param[in] dist - Value of the distance to the wall.
   */
  inline virtual void SetBlendingFunc(unsigned long iPoint, su2double viscosity, su2double dist, su2double density,
                                      TurbTransModel transModel) {}

  /*!
   * \brief Get the first blending function of the SST model.
   */
  inline virtual su2double GetF1blending(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Get the second blending function of the SST model.
   */
  inline virtual su2double GetF2blending(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Get the value of the cross diffusion of tke and omega.
   */
  inline virtual su2double GetCrossDiff(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Get the value of the eddy viscosity.
   * \return the value of the eddy viscosity.
   */
  inline virtual su2double GetmuT(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Get the value of the intermittency.
   * \return the value of the intermittency.
   */
  inline virtual su2double GetIntermittency(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Set the intermittency.
   * \param[in] val_dist - Value of the  intermittency.
   */
  inline virtual void SetIntermittency(unsigned long iPoint, su2double intermittency) {}

  /*!
   * \brief Get the value of the separation intermittency.
   * \return the value of the separation intermittency.
   */
  inline virtual su2double GetIntermittencySep(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Set the separation intermittency (gamma_sep).
   * \param[in] val_dist - Value of the separation intermittency (gamma_sep).
   */
  inline virtual void SetIntermittencySep(unsigned long iPoint, su2double intermittencySep) {}

  /*!
   * \brief Get the value of the effective intermittency.
   * \return the value of the effective intermittency.
   */
  inline virtual su2double GetIntermittencyEff(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Set the effective intermittency (gamma_eff).
   * \param[in] Value of the effective intermittency (gamma_eff).
   */
  inline virtual void SetIntermittencyEff(unsigned long iPoint, su2double intermittencyEff) {}

  /*!
   * \brief Set the value of the eddy viscosity.
   * \param[in] muT
   */
  inline virtual void SetmuT(unsigned long iPoint, su2double muT) {}

  /*!
   * \brief Set the value of the turbulence index.
   * \param[in] turbIndex - turbulence index
   */
  inline virtual void SetTurbIndex(unsigned long iPoint, su2double turbIndex) {}

  /*!
   * \brief Get the value of the turbulence index.
   * \return val_turb_index - turbulence index
   */
  inline virtual su2double GetTurbIndex(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param[in] iVar - Index of the variable.
   * \param[in] source - Value of the harmonic balance source.
   */
  inline virtual void SetHarmonicBalanceSource(unsigned long iPoint, unsigned long iVar, su2double source) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetHarmonicBalanceSource(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief Set the Eddy Viscosity Sensitivity of the problem.
   * \param[in] eddyViscSens - Eddy Viscosity Sensitivity.
   * \param[in] numTotalVar - Number of variables.
   */
  inline virtual void SetEddyViscSens(unsigned long iPoint, const su2double* eddyViscSens, unsigned long numTotalVar) {}

  /*!
   * \brief Get the Eddy Viscosity Sensitivity of the problem.
   * \return Pointer to the Eddy Viscosity Sensitivity.
   */
  inline virtual su2double* GetEddyViscSens(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member. Set the direct solution for the adjoint solver.
   * \param[in] solutionDirect - Value of the direct solution.
   */
  inline virtual void SetSolutionDirect(unsigned long iPoint, const su2double* solutionDirect) {}

  /*!
   * \brief A virtual member. Get the direct solution for the adjoint solver.
   * \return Pointer to the direct solution vector.
   */
  inline virtual su2double* GetSolutionDirect(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member. Set the restart geometry (coordinate of the converged solution)
   * \param[in] coordinateDirect - Value of the restart coordinate.
   */
  inline virtual void SetGeometryDirect(unsigned long iPoint, const su2double* coordinateDirect) {}

  /*!
   * \brief A virtual member. Get the restart geometry (coordinate of the converged solution).
   * \return Pointer to the restart coordinate vector.
   */
  inline virtual su2double* GetGeometryDirect(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief A virtual member. Get the restart geometry (coordinate of the converged solution).
   * \return Coordinate of the direct solver restart for .
   */
  inline virtual su2double GetGeometryDirect(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief A virtual member. Get the geometry solution.
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline virtual su2double GetSolutionGeometry(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member. Set the value of the mesh solution (adjoint).
   * \param[in] solution - Solution of the problem (acceleration).
   */
  inline virtual void SetSolutionGeometry(unsigned long iPoint, const su2double* solutionGeometry) {}

  /*!
   * \brief A virtual member. Set the value of the mesh solution (adjoint).
   * \param[in] solution - Solution of the problem (acceleration).
   */
  inline virtual void SetSolutionGeometry(unsigned long iPoint, unsigned long iVar, su2double solutionGeometry) {}

  /*!
   * \brief A virtual member. Set the value of the old geometry solution (adjoint).
   */
  inline virtual void SetOldSolutionGeometry() {}

  /*!
   * \brief A virtual member. Get the value of the old geometry solution (adjoint).
   * \param[out] solution - old adjoint solution for coordinate iDim
   */
  inline virtual su2double GetOldSolutionGeometry(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief Get BGS solution to compute the BGS residual (difference between BGS and BGS_k).
   * \note This is virtual because for some classes the result of a BGS iteration is not "Solution".
   *       If this method is overriden, the BGSSolution_k ones proabably have to be too.
   */
  inline virtual su2double GetBGSSolution(unsigned long iPoint, unsigned long iVar) const {
    return solution(iPoint, iVar);
  }

  /*!
   * \brief Set the value of the solution in the previous BGS subiteration.
   */
  virtual void SetBGSSolutionK();

  /*!
   * \brief Restore the previous BGS subiteration to solution.
   */
  virtual void RestoreBGSSolutionK();

  /*!
   * \brief Set the value of the solution in the previous BGS subiteration.
   */
  inline virtual void SetBGSSolutionK(unsigned long iPoint, unsigned long iVar, su2double var) {
    solutionBGSK(iPoint, iVar) = var;
  }

  /*!
   * \brief Get the value of the solution in the previous BGS subiteration.
   * \param[out] val_solution - solution in the previous BGS subiteration.
   */
  inline virtual su2double GetBGSSolutionK(unsigned long iPoint, unsigned long iVar) const {
    return solutionBGSK(iPoint, iVar);
  }

  /*!
   * \brief Set the value of the velocity (Structural Analysis).
   * \param[in] valSolution - Solution of the problem (velocity).
   */
  inline virtual void SetSolutionVel(unsigned long iPoint, const su2double* valSolution) {}

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionVel - Value of the solution for the index <i>iVar</i>.
   */
  inline virtual void SetSolutionVel(unsigned long iPoint, unsigned long iVar, su2double solutionVel) {}

  /*!
   * \brief Set the value of the velocity (Structural Analysis) at time n.
   * \param[in] solutionVelTimeN - Value of the old solution.
   */
  inline virtual void SetSolutionVelTimeN(unsigned long iPoint, const su2double* solutionVelTimeN) {}

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionVelTimeN - Value of the old solution for the index <i>iVar</i>.
   */
  inline virtual void SetSolutionVelTimeN(unsigned long iPoint, unsigned long iVar, su2double solutionVelTimeN) {}

  /*!
   * \brief Get the solution at time n.
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline su2double GetSolutionTimeN(unsigned long iPoint, unsigned long iVar) const {
    return solutionTimeN(iPoint, iVar);
  }

  /*!
   * \brief Get the solution at time n-1.
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline su2double GetSolutionTimeN1(unsigned long iPoint, unsigned long iVar) const {
    return solutionTimeN1(iPoint, iVar);
  }

  /*!
   * \brief Get the velocity (Structural Analysis).
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline virtual su2double GetSolutionVel(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief Get the velocity (Structural Analysis).
   * \return Pointer to the velocity vector at a point.
   */
  inline virtual su2double* GetSolutionVel(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief Get the velocity of the nodes (Structural Analysis) at time n.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline virtual su2double GetSolutionVelTimeN(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief Get the velocity of the nodes (Structural Analysis) at time n.
   * \return Pointer to the velocity vector at a point.
   */
  inline virtual su2double* GetSolutionVelTimeN(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief Set the value of the acceleration (Structural Analysis).
   * \param[in] solutionAccel - Solution of the problem (acceleration).
   */
  inline virtual void SetSolutionAccel(unsigned long iPoint, const su2double* solutionAccel) {}

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionAccel - Value of the solution for the index <i>iVar</i>.
   */
  inline virtual void SetSolutionAccel(unsigned long iPoint, unsigned long iVar, su2double solutionAccel) {}

  /*!
   * \brief Set the value of the acceleration (Structural Analysis) at time n.
   * \param[in] solutionAccelTimeN - Pointer to the residual vector.
   */
  inline virtual void SetSolutionAccelTimeN(unsigned long iPoint, const su2double* solutionAccelTimeN) {}

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionAccelTimeN - Value of the old solution for the index <i>iVar</i>.
   */
  inline virtual void SetSolutionAccelTimeN(unsigned long iPoint, unsigned long iVar, su2double solutionAccelTimeN) {}

  /*!
   * \brief Get the acceleration (Structural Analysis).
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline virtual su2double GetSolutionAccel(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief Get the solution of the problem.
   * \return Pointer to the solution vector.
   */
  inline virtual su2double* GetSolutionAccel(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief Get the acceleration of the nodes (Structural Analysis) at time n.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline virtual su2double GetSolutionAccelTimeN(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline virtual su2double* GetSolutionAccelTimeN(unsigned long iPoint) { return nullptr; }

  /*!
   * \brief  A virtual member. Set the value of the velocity solution predictor.
   */
  inline virtual void SetSolutionVelPred(unsigned long iPoint, const su2double* solutionPred) {}

  /*!
   * \brief  A virtual member. Set the value of the old solution.
   * \param[in] solutionPred - Pointer to the residual vector.
   */
  inline virtual void SetSolutionPred(unsigned long iPoint, const su2double* solutionPred) {}

  /*!
   * \brief  A virtual member. Get the velocity solution predictor.
   * \return Pointer to the velocity solution vector.
   */
  inline virtual const su2double* GetSolutionVelPred(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief  A virtual member. Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline virtual const su2double* GetSolutionPred(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief  A virtual member. Set the value of the old solution.
   * \param[in] solutionPredOld - Pointer to the residual vector.
   */
  inline virtual void SetSolutionPredOld(unsigned long iPoint, const su2double* solutionPredOld) {}

  /*!
   * \brief  A virtual member. Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline virtual const su2double* GetSolutionPredOld(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetReferenceGeometry(unsigned long iPoint, unsigned long iVar, su2double refGeometry) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual const su2double* GetReferenceGeometry(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetPrestretch(unsigned long iPoint, unsigned long iVar, su2double prestretch) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual const su2double* GetPrestretch(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetPrestretch(unsigned long iPoint, unsigned long iVar) const { return 0.0; }

  /*!
   * \brief A virtual member. Get the value of the undeformed coordinates.
   * \param[in] iDim - Index of Mesh_Coord[nDim]
   * \return Value of the original coordinate iDim.
   */
  inline virtual su2double GetMeshCoord(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief A virtual member. Get the undeformed coordinates.
   * \return Pointer to the reference coordinates.
   */
  inline virtual const su2double* GetMeshCoord(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member. Get the undeformed coordinates for the entire domain.
   */
  inline virtual const MatrixType* GetMeshCoord() const { return nullptr; }

  /*!
   * \brief A virtual member. Set the value of the undeformed coordinates.
   * \param[in] iDim - Index of Mesh_Coord[nDim]
   * \param[in] coord - Value of Mesh_Coord[nDim]
   */
  inline virtual void SetMeshCoord(unsigned long iPoint, unsigned long iDim, su2double coord) {}

  /*!
   * \brief A virtual member. Get the value of the wall distance in reference coordinates.
   * \param[in] iDim - Index of Mesh_Coord[nDim]
   * \return Value of the wall distance in reference coordinates.
   */
  inline virtual su2double GetWallDistance(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member. Set the value of the wall distance in reference coordinates.
   * \param[in] dist - Value of wall distance.
   */
  inline virtual void SetWallDistance(unsigned long iPoint, su2double dist) {}

  /*!
   * \brief A virtual member. Register the reference coordinates of the mesh.
   */
  inline virtual void RegisterMeshCoord() {}

  /*!
   * \brief A virtual member. Recover the value of the adjoint of the mesh coordinates.
   */
  inline virtual void GetAdjointMeshCoord(unsigned long iPoint, su2double* adjMesh) {}

  /*!
   * \brief A virtual member. Get the value of the displacement imposed at the boundary.
   * \return Value of the boundary displacement.
   */
  inline virtual su2double GetBoundDisp(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief A virtual member. Get the value of the velocity imposed at the boundary.
   * \return Value of the boundary velocity.
   */
  inline virtual su2double GetBoundVel(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief A virtual member. Set the boundary displacement.
   * \param[in] boundDisp - Pointer to the boundary displacements.
   */
  inline virtual void SetBoundDisp(unsigned long iPoint, const su2double* boundDisp) {}

  /*!
   * \brief A virtual member. Set the boundary velocity.
   * \param[in] boundVel - Pointer to the boundary velocity.
   */
  inline virtual void SetBoundVel(unsigned long iPoint, const su2double* boundVel) {}

  /*!
   * \brief A virtual member. Set the boundary displacement.
   * \param[in] iDim - Index of the dimension of interest.
   * \param[in] boundDisp - Value of the boundary displacements.
   */
  inline virtual void SetBoundDisp(unsigned long iPoint, unsigned long iDim, const su2double boundDisp) {}

  /*!
   * \brief A virtual member. Set the boundary velocity.
   * \param[in] iDim - Index of the dimension of interest.
   * \param[in] boundVel - Value of the boundary velocity.
   */
  inline virtual void SetBoundVel(unsigned long iPoint, unsigned long iDim, const su2double boundVel) {}

  /*!
   * \brief A virtual member. Get the value of the displacement imposed at the boundary.
   * \return Value of the boundary displacement.
   */
  inline virtual const su2double* GetBoundDispDirect(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief A virtual member. Set the solution for the boundary displacements.
   * \param[in] boundDisp - Pointer to the boundary displacements.
   */
  inline virtual void SetBoundDispDirect(unsigned long iPoint, const su2double* boundDisp) {}

  /*!
   * \brief Set the value of the sensitivity with respect to the undeformed coordinates.
   * \param[in] sens - Pointer to the sensitivities of the boundary displacements.
   */
  inline virtual void SetBoundDispSens(unsigned long iPoint, const su2double* sens) {}

  /*!
   * \brief A virtual member. Get the value of the sensitivity with respect to the undeformed coordinates.
   * \param[in] iDim - Index of Mesh_Coord_Sens[nDim]
   * \return Value of the original Mesh_Coord_Sens iDim.
   */
  inline virtual su2double GetBoundDispSens(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief A virtual member. Register the boundary displacements of the mesh.
   */
  inline virtual void RegisterBoundDisp() {}

  /*!
   * \brief A virtual member. Recover the value of the adjoint of the boundary displacements.
   */
  inline virtual void GetAdjointBoundDisp(unsigned long iPoint, su2double* adjDisp) const {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void RegisterFlowTraction(bool reset) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double ExtractFlowTractionSensitivity(unsigned long iPoint, unsigned long iDim) const {
    return 0.0;
  }

  /*!
   * \brief Register the variables in the solution array as input/output variable.
   * \param[in] input - input or output variables.
   */
  void RegisterSolution(bool input);

  /*!
   * \brief Register the variables in the solution_time_n array as input/output variable.
   */
  void RegisterSolutionTimeN();

  /*!
   * \brief Register the variables in the solution_time_n1 array as input/output variable.
   */
  void RegisterSolutionTimeN1();

  /*!
   * \brief Register the variables in the user defined source array as input/output variable.
   */
  void RegisterUserDefinedSource();

  /*!
   * \brief Set the adjoint values of the solution.
   * \param[in] adjSol - The adjoint values of the solution.
   */
  inline void SetAdjointSolution(unsigned long iPoint, const su2double* adjSol) {
    for (unsigned long iVar = 0; iVar < adOutputIndex.cols(); iVar++)
      AD::SetDerivative(adOutputIndex(iPoint, iVar), SU2_TYPE::GetValue(adjSol[iVar]));
  }

  /*!
   * \brief Get the adjoint values of the solution.
   * \param[in] adjSol - The adjoint values of the solution.
   */
  inline void GetAdjointSolution(unsigned long iPoint, su2double* adjSol) const {
    for (unsigned long iVar = 0; iVar < adInputIndex.cols(); iVar++)
      adjSol[iVar] = AD::GetDerivative(adInputIndex(iPoint, iVar));
  }

  inline void GetAdjointSolutionTimeN(unsigned long iPoint, su2double* adjSol) const {
    AD::Identifier index = AD::GetPassiveIndex();
    for (unsigned long iVar = 0; iVar < solutionTimeN.cols(); iVar++) {
      AD::SetIndex(index, solutionTimeN(iPoint, iVar));
      adjSol[iVar] = AD::GetDerivative(index);
    }
  }

  inline void GetAdjointSolutionTimeN1(unsigned long iPoint, su2double* adjSol) const {
    AD::Identifier index = AD::GetPassiveIndex();
    for (unsigned long iVar = 0; iVar < solutionTimeN1.cols(); iVar++) {
      AD::SetIndex(index, solutionTimeN1(iPoint, iVar));
      adjSol[iVar] = AD::GetDerivative(index);
    }
  }

  /*!
   * \brief Set the sensitivity at the node
   * \param[in] iDim - spacial component
   * \param[in] val - value of the Sensitivity
   */
  inline virtual void SetSensitivity(unsigned long iPoint, unsigned long iDim, su2double val) {}

  /*!
   * \brief Get the Sensitivity at the node
   * \param[in] iDim - spacial component
   * \return value of the Sensitivity
   */
  inline virtual su2double GetSensitivity(unsigned long iPoint, unsigned long iDim) const { return 0.0; }
  inline virtual const MatrixType& GetSensitivity() const {
    AssertOverride();
    return solution;
  }

  inline virtual void SetTauWall(unsigned long iPoint, su2double tauWall) {}

  inline virtual su2double GetTauWall(unsigned long iPoint) const { return 0.0; }

  inline virtual void SetVortexTilting(unsigned long iPoint, CMatrixView<const su2double> primGradFlow,
                                       const su2double* vorticity, su2double laminarViscosity) {}

  inline virtual su2double GetVortexTilting(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member: Set the recovered pressure for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \param[in] pressure - pressure value.
   */
  inline virtual void SetStreamwisePeriodicRecoveredPressure(unsigned long iPoint, su2double pressure) {}

  /*!
   * \brief A virtual member: Get the recovered pressure for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \return Recovered/Physical pressure for streamwise periodic flow.
   */
  inline virtual su2double GetStreamwisePeriodicRecoveredPressure(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief A virtual member: Set the recovered temperature for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \param[in] temperature - temperature value.
   */
  inline virtual void SetStreamwisePeriodicRecoveredTemperature(unsigned long iPoint, su2double temperature) {}

  /*!
   * \brief A virtual member: Get the recovered temperature for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \return Recovered/Physical temperature for streamwise periodic flow.
   */
  inline virtual su2double GetStreamwisePeriodicRecoveredTemperature(unsigned long iPoint) const { return 0.0; }

  /*!
   * \brief Virtual member: Set the Radiative source term at the node
   * \return value of the radiative source term
   */
  inline virtual const su2double* GetRadiativeSourceTerm(unsigned long iPoint) const { return nullptr; }

  /*!
   * \brief  Virtual member: Set the Radiative source term at the node
   * \param[in] radSourceTerm - value of the radiative source term
   */
  inline virtual void SetRadiativeSourceTerm(unsigned long iPoint, unsigned long iVar, su2double radSourceTerm) {}

  /*!
   * \brief Get whether a volumetric heat source is to be introduced in point iPoint
   * \return Bool, determines if this point introduces volumetric heat
   */
  inline virtual bool GetVolHeatSource(unsigned long iPoint) const { return false; }

  /*!
   * \brief Set the FSI force sensitivity at the node
   * \param[in] iDim - spacial component
   * \param[in] val - value of the Sensitivity
   */
  virtual void SetFlowTractionSensitivity(unsigned long iPoint, unsigned long iDim, su2double val) {}

  /*!
   * \brief Get the FSI force sensitivity at the node
   * \param[in] iDim - spacial component
   * \return value of the Sensitivity
   */
  virtual su2double GetFlowTractionSensitivity(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief Set the source term applied into the displacement adjoint coming from external solvers
   * \param[in] iDim - spacial component
   * \param[in] val - value of the source term
   */
  virtual void SetSourceTermDispAdjoint(unsigned long iPoint, unsigned long iDim, su2double val) {}
  virtual void SetSourceTermVelAdjoint(unsigned long iPoint, unsigned long iDim, su2double val) {}

  /*!
   * \brief Get the source term applied into the displacement adjoint coming from external solvers
   * \param[in] iDim - spacial component
   * \return value of the source term
   */
  virtual su2double GetSourceTermDispAdjoint(unsigned long iPoint, unsigned long iDim) const { return 0.0; }
  virtual su2double GetSourceTermVelAdjoint(unsigned long iPoint, unsigned long iDim) const { return 0.0; }

  /*!
   * \brief Set fluid entropy
   * \param[in] iPoint - Node index
   * \param[in] entropy - fluid entropy value.
   */
  inline virtual void SetEntropy(unsigned long iPoint, su2double entropy){};

  /*!
   * \brief Get fluid entropy
   * \param[in] iPoint - Node index
   * \return Entropy - Fluid entropy value
   */
  inline virtual su2double GetEntropy(unsigned long iPoint) const { return 0; }

  /*!
   * \brief Set dataset extrapolation instance
   * \param[in] iPoint - Node index
   * \param[in] extrapolation - Extrapolation instance (0 = within dataset, 1 = outside dataset)
   */
  inline virtual void SetDataExtrapolation(unsigned long iPoint, unsigned short extrapolation){};

  /*!
   * \brief Get dataset extrapolation instance
   * \param[in] iPoint - Node index
   * \return extrapolation - Extrapolation instance (0 = within dataset, 1 = outside dataset)
   */
  inline virtual unsigned short GetDataExtrapolation(unsigned long iPoint) const { return 0; }

  /*!
   * \brief Set the number of iterations required by a Newton solver used by the fluid model.
   * \param[in] iPoint - Node index
   * \param[in] nIter - Number of iterations evaluated by the Newton solver
   */
  inline virtual void SetNewtonSolverIterations(unsigned long iPoint, unsigned long nIter) {}

  /*!
   * \brief Get the number of iterations required by a Newton solver used by the fluid model.
   * \param[in] iPoint - Node index
   * \return Number of iterations evaluated by the Newton solver
   */
  inline virtual unsigned long GetNewtonSolverIterations(unsigned long iPoint) const { return 0; }

  /*!
   * \brief LUT premixed flamelet: virtual functions for the speciesflameletvariable LUT
   */
  inline virtual void SetLookupScalar(unsigned long iPoint, su2double lookupScalar, unsigned short ivar) {}

  inline virtual void SetScalarSource(unsigned long iPoint, unsigned short ivar, su2double source) {}

  inline virtual void SetTableMisses(unsigned long iPoint, unsigned short misses) {}

  inline virtual unsigned short GetTableMisses(unsigned long iPoint) const { return 0; }

  inline virtual const su2double* GetScalarSources(unsigned long iPoint) const { return nullptr; }
  inline virtual const su2double* GetScalarLookups(unsigned long iPoint) const { return nullptr; }

  inline virtual su2double GetMomCoeff(unsigned long iPoint) { return 0.0; }

  inline virtual void SetMomCoeff(unsigned long iPoint, su2double momCoeff) {}

  /*!
   * \brief Get whether a strong boundary condition was applied to the point, which for the
   *        pressure-based solver means its momentum row was deleted and carries no A_p.
   */
  inline virtual bool GetStrongBC(unsigned long iPoint) const { return false; }

  inline virtual su2double GetMomentumCorrection(unsigned long iPoint, unsigned short iDim) { return 0.0; }

  inline virtual void SetMomentumCorrection(unsigned long iPoint, unsigned short iDim, su2double mom) {}

  inline virtual su2double GetHbyACorrection(unsigned long iPoint, unsigned short iDim) { return 0.0; }

  inline virtual void SetHbyACorrection(unsigned long iPoint, unsigned short iDim, su2double hbyAcorrection) {}
};
