/*!
 * \file CFEAVariable.hpp
 * \brief Class for defining the variables of the FEM structural problem.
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

#include "CVariable.hpp"

/*!
 * \class CFEAVariable
 * \brief Class for defining the variables of the FEM structural problem.
 * \ingroup Structural Finite Element Analysis Variables
 * \author F. Palacios, R. Sanchez.
 * \version 8.5.0 "Harrier"
 */
class CFEAVariable : public CVariable {
 protected:
  MatrixType stress; /*!< \brief Stress tensor. */

  MatrixType residualExtBody; /*!< \brief Term of the residual due to body forces */

  VectorType vonMisesStress; /*!< \brief Von Mises stress. */

  MatrixType solutionPred;    /*!< \brief Predictor of the solution for FSI purposes */
  MatrixType solutionPredOld; /*!< \brief Predictor of the solution at time n for FSI purposes */
  MatrixType solutionVelPred; /*!< \brief Predictor of the velocity solution for FSI purposes */

  MatrixType referenceGeometry; /*!< \brief Reference solution for optimization problems */

  MatrixType prestretch; /*!< \brief Prestretch geometry */

  /*!
   * \brief Wrappers to solution to access velocity and acceleration by name.
   */
  FORCEINLINE su2double& SolutionVel(unsigned long iPoint, unsigned long iVar) { return solution(iPoint, iVar + nVar); }
  FORCEINLINE const su2double& SolutionVel(unsigned long iPoint, unsigned long iVar) const {
    return solution(iPoint, iVar + nVar);
  }
  FORCEINLINE su2double& SolutionAccel(unsigned long iPoint, unsigned long iVar) {
    return solution(iPoint, iVar + 2 * nVar);
  }
  FORCEINLINE const su2double& SolutionAccel(unsigned long iPoint, unsigned long iVar) const {
    return solution(iPoint, iVar + 2 * nVar);
  }
  FORCEINLINE su2double& SolutionVelTimeN(unsigned long iPoint, unsigned long iVar) {
    return solutionTimeN(iPoint, iVar + nVar);
  }
  FORCEINLINE const su2double& SolutionVelTimeN(unsigned long iPoint, unsigned long iVar) const {
    return solutionTimeN(iPoint, iVar + nVar);
  }
  FORCEINLINE su2double& SolutionAccelTimeN(unsigned long iPoint, unsigned long iVar) {
    return solutionTimeN(iPoint, iVar + 2 * nVar);
  }
  FORCEINLINE const su2double& SolutionAccelTimeN(unsigned long iPoint, unsigned long iVar) const {
    return solutionTimeN(iPoint, iVar + 2 * nVar);
  }

  /*!
   * \brief Constructor of the class.
   * \note This class is not supposed to be instantiated, it is only a building block for CFEABoundVariable
   * \param[in] fea - Values of the fea solution (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEAVariable(const su2double* fea, unsigned long npoint, unsigned long ndim, unsigned long nvar, CConfig* config);

 public:
  /*!
   * \brief Destructor of the class.
   */
  ~CFEAVariable() override = default;

  /*!
   * \brief Get the value of the stress.
   * \return Value of the stress.
   */
  inline const su2double* GetStressFEM(unsigned long iPoint) const final { return stress[iPoint]; }

  /*!
   * \brief Set the value of the stress at the node
   * \param[in] iVar - index of the stress term
   * \param[in] valStress - value of the stress
   */
  inline void SetStressFEM(unsigned long iPoint, unsigned long iVar, su2double valStress) final {
    stress(iPoint, iVar) = valStress;
  }

  /*!
   * \brief Add a certain value to the value of the stress at the node
   * \param[in] iVar - index of the stress term
   * \param[in] valStress - value of the stress
   */
  inline void AddStressFEM(unsigned long iPoint, unsigned long iVar, su2double valStress) final {
    stress(iPoint, iVar) += valStress;
  }

  /*!
   * \brief Add body forces to the residual term.
   */
  inline void AddBodyForcesRes(unsigned long iPoint, const su2double* bodyForce) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) residualExtBody(iPoint, iVar) += bodyForce[iVar];
  }

  /*!
   * \brief Clear the surface load residual
   */
  inline void ClearBodyForcesRes(unsigned long iPoint) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) residualExtBody(iPoint, iVar) = 0.0;
  }

  /*!
   * \brief Get the body forces.
   */
  inline su2double GetBodyForcesRes(unsigned long iPoint, unsigned long iVar) const final {
    return residualExtBody(iPoint, iVar);
  }

  /*!
   * \brief Set the value of the velocity (Structural Analysis).
   * \param[in] solutionVel - Solution of the problem (velocity).
   */
  inline void SetSolutionVel(unsigned long iPoint, const su2double* solutionVel) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) SolutionVel(iPoint, iVar) = solutionVel[iVar];
  }

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionVel - Value of the solution for the index <i>iVar</i>.
   */
  inline void SetSolutionVel(unsigned long iPoint, unsigned long iVar, su2double solutionVel) final {
    SolutionVel(iPoint, iVar) = solutionVel;
  }

  /*!
   * \brief Set the value of the velocity (Structural Analysis) at time n.
   * \param[in] solutionVelTimeN - Pointer to the residual vector.
   */
  inline void SetSolutionVelTimeN(unsigned long iPoint, const su2double* solutionVelTimeN) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) SolutionVelTimeN(iPoint, iVar) = solutionVelTimeN[iVar];
  }

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionVelTimeN - Value of the old solution for the index <i>iVar</i>.
   */
  inline void SetSolutionVelTimeN(unsigned long iPoint, unsigned long iVar, su2double solutionVelTimeN) final {
    SolutionVelTimeN(iPoint, iVar) = solutionVelTimeN;
  }

  /*!
   * \brief Get the velocity (Structural Analysis).
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline su2double GetSolutionVel(unsigned long iPoint, unsigned long iVar) const final {
    return SolutionVel(iPoint, iVar);
  }

  /*!
   * \brief Get the solution of the problem.
   * \return Pointer to the solution vector.
   */
  inline su2double* GetSolutionVel(unsigned long iPoint) final { return &SolutionVel(iPoint, 0); }

  /*!
   * \brief Get the velocity of the nodes (Structural Analysis) at time n.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline su2double GetSolutionVelTimeN(unsigned long iPoint, unsigned long iVar) const final {
    return SolutionVelTimeN(iPoint, iVar);
  }

  /*!
   * \brief Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline su2double* GetSolutionVelTimeN(unsigned long iPoint) final { return &SolutionVelTimeN(iPoint, 0); }

  /*!
   * \brief Set the value of the acceleration (Structural Analysis).
   * \param[in] solutionAccel - Solution of the problem (acceleration).
   */
  inline void SetSolutionAccel(unsigned long iPoint, const su2double* solutionAccel) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) SolutionAccel(iPoint, iVar) = solutionAccel[iVar];
  }

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionAccel - Value of the solution for the index <i>iVar</i>.
   */
  inline void SetSolutionAccel(unsigned long iPoint, unsigned long iVar, su2double solutionAccel) final {
    SolutionAccel(iPoint, iVar) = solutionAccel;
  }

  /*!
   * \brief Set the value of the acceleration (Structural Analysis) at time n.
   * \param[in] val_solution_old - Pointer to the residual vector.
   */
  inline void SetSolutionAccelTimeN(unsigned long iPoint, const su2double* solutionAccelTimeN) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) SolutionAccelTimeN(iPoint, iVar) = solutionAccelTimeN[iVar];
  }

  /*!
   * \overload
   * \param[in] iVar - Index of the variable.
   * \param[in] solutionAccelTimeN - Value of the old solution for the index <i>iVar</i>.
   */
  inline void SetSolutionAccelTimeN(unsigned long iPoint, unsigned long iVar, su2double solutionAccelTimeN) final {
    SolutionAccelTimeN(iPoint, iVar) = solutionAccelTimeN;
  }

  /*!
   * \brief Get the acceleration (Structural Analysis).
   * \param[in] iVar - Index of the variable.
   * \return Value of the solution for the index <i>iVar</i>.
   */
  inline su2double GetSolutionAccel(unsigned long iPoint, unsigned long iVar) const final {
    return SolutionAccel(iPoint, iVar);
  }

  /*!
   * \brief Get the solution of the problem.
   * \return Pointer to the solution vector.
   */
  inline su2double* GetSolutionAccel(unsigned long iPoint) final { return &SolutionAccel(iPoint, 0); }

  /*!
   * \brief Get the acceleration of the nodes (Structural Analysis) at time n.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline su2double GetSolutionAccelTimeN(unsigned long iPoint, unsigned long iVar) const final {
    return SolutionAccelTimeN(iPoint, iVar);
  }

  /*!
   * \brief Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline su2double* GetSolutionAccelTimeN(unsigned long iPoint) final { return &SolutionAccelTimeN(iPoint, 0); }

  /*!
   * \brief Set the value of the solution velocity predictor.
   */
  inline void SetSolutionVelPred(unsigned long iPoint, const su2double* valSolutionPred) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solutionVelPred(iPoint, iVar) = valSolutionPred[iVar];
  }

  /*!
   * \brief Set the value of the old solution.
   * \param[in] valSolutionPred - Pointer to the residual vector.
   */
  inline void SetSolutionPred(unsigned long iPoint, const su2double* valSolutionPred) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solutionPred(iPoint, iVar) = valSolutionPred[iVar];
  }

  /*!
   * \brief Get the velocity solution.
   * \return Pointer to velocity solution vector.
   */
  inline const su2double* GetSolutionVelPred(unsigned long iPoint) const final { return solutionVelPred[iPoint]; }

  /*!
   * \brief Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline const su2double* GetSolutionPred(unsigned long iPoint) const final { return solutionPred[iPoint]; }

  /*!
   * \brief Set the value of the old solution.
   * \param[in] valSolutionPredOld - Pointer to the residual vector.
   */
  inline void SetSolutionPredOld(unsigned long iPoint, const su2double* valSolutionPredOld) final {
    for (unsigned long iVar = 0; iVar < nVar; iVar++) solutionPredOld(iPoint, iVar) = valSolutionPredOld[iVar];
  }

  /*!
   * \brief Get the solution at time n.
   * \return Pointer to the solution (at time n) vector.
   */
  inline const su2double* GetSolutionPredOld(unsigned long iPoint) const final { return solutionPredOld[iPoint]; }

  /*!
   * \brief A virtual member.
   */
  inline void SetPrestretch(unsigned long iPoint, unsigned long iVar, su2double valPrestretch) final {
    prestretch(iPoint, iVar) = valPrestretch;
  }

  /*!
   * \brief A virtual member.
   */
  inline const su2double* GetPrestretch(unsigned long iPoint) const final { return prestretch[iPoint]; }

  /*!
   * \brief A virtual member.
   */
  inline su2double GetPrestretch(unsigned long iPoint, unsigned long iVar) const final {
    return prestretch(iPoint, iVar);
  }

  /*!
   * \brief Set the value of the Von Mises stress.
   * \param[in] valStress - Value of the Von Mises stress.
   */
  inline void SetVonMisesStress(unsigned long iPoint, su2double valStress) final { vonMisesStress(iPoint) = valStress; }

  /*!
   * \brief Get the value of the Von Mises stress.
   * \return Value of the Von Mises stress.
   */
  inline su2double GetVonMisesStress(unsigned long iPoint) const final { return vonMisesStress(iPoint); }

  /*!
   * \brief Set the reference geometry.
   * \return Pointer to the solution (at time n) vector.
   */
  inline void SetReferenceGeometry(unsigned long iPoint, unsigned long iVar, su2double refGeometry) final {
    referenceGeometry(iPoint, iVar) = refGeometry;
  }

  /*!
   * \brief Get the pointer to the reference geometry
   */
  inline const su2double* GetReferenceGeometry(unsigned long iPoint) const final { return referenceGeometry[iPoint]; }
};
