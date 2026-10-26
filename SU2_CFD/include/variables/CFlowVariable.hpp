/*!
 * \file CFlowVariable.hpp
 * \brief Class for defining the common variables of flow solvers.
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

#include <algorithm>
#include <cstdint>

#include "CVariable.hpp"

/*!
 * \class CFlowVariable
 * \brief Class for defining the common variables of flow solvers.
 */
class CFlowVariable : public CVariable {
 protected:
  /*--- Primitive variable definition. ---*/
  MatrixType primitive;                     /*!< \brief Primitive variables. */
  CVectorOfMatrix gradientPrimitive;       /*!< \brief Gradient of the primitive variables. */
  CVectorOfMatrix& gradientReconstruction; /*!< \brief Reference to the gradient of the primitive variables for MUSCL
                                               reconstruction for the convective term */
  CVectorOfMatrix
      gradientAux; /*!< \brief Auxiliary structure to store a second gradient for reconstruction, if required. */
  MatrixType limiterPrimitive; /*!< \brief Limiter of the primitive variables. */
  VectorType velocity2;         /*!< \brief Squared norm of velocity. */

  MatrixType solutionNew; /*!< \brief New solution container for Classical RK4. */
  MatrixType hbSource;    /*!< \brief harmonic balance source term. */

  /*--- NS Variables declared here to make it easier to re-use code between compressible and incompressible solvers.
   * ---*/
  MatrixType vorticity; /*!< \brief Vorticity of the flow field. */
  VectorType strainMag; /*!< \brief Magnitude of rate of strain tensor. */

  /*!
   * \brief Constructor of the class.
   * \note This class is not meant to be instantiated directly, it is only a building block.
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions.
   * \param[in] nvar - Number of variables.
   * \param[in] nprimvar - Number of primitive variables.
   * \param[in] nprimvargrad - Number of primitive variables for which to compute gradients.
   * \param[in] config - Definition of the particular problem.
   */
  CFlowVariable(unsigned long npoint, unsigned long ndim, unsigned long nvar, unsigned long nprimvar,
                unsigned long nprimvargrad, const CConfig* config);

 public:
  mutable su2vector<int8_t> nonPhysicalEdgeCounter;  /*!< \brief Non-physical reconstruction counter for each edge. */
  /*!
   * \brief Updates the non-physical counter of an edge.
   * \param[in] iEdge - Edge index.
   * \param[in] isNonPhys - Should be 1 (true) if a non-physical reconstruction was occurred.
   * \return Whether the reconstruction should be limited to first order, based on the counter.
   */
  template <class T>
  inline T UpdateNonPhysicalEdgeCounter(unsigned long iEdge, const T& isNonPhys) const {
    if (isNonPhys != 0) {
      /*--- Force 1st order for this edge for at least 20 iterations. ---*/
      nonPhysicalEdgeCounter[iEdge] = 21;
    }
    nonPhysicalEdgeCounter[iEdge] = std::max<int8_t>(0, nonPhysicalEdgeCounter[iEdge] - 1);
    return static_cast<T>(nonPhysicalEdgeCounter[iEdge] > 0);
  }

  /*!
   * \brief Get a primitive variable.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Value of the primitive variable for the index <i>iVar</i>.
   */
  inline su2double GetPrimitive(unsigned long iPoint, unsigned long iVar) const final {
    return primitive(iPoint, iVar);
  }

  /*!
   * \brief Get all the primitive variables of the problem.
   * \param[in] iPoint - Point index.
   * \return Pointer to the primitive variable vector.
   */
  inline su2double* GetPrimitive(unsigned long iPoint) final { return primitive[iPoint]; }

  /*!
   * \brief Get the primitive variables for all points.
   * \return Reference to primitives.
   */
  inline const MatrixType& GetPrimitive() const final { return primitive; }

  /*!
   * \brief Set the value of the primitive variables.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] prim - Value of the variable.
   * \return Set the value of the primitive variable for the index <i>iVar</i>.
   */
  inline void SetPrimitive(unsigned long iPoint, unsigned long iVar, su2double prim) final {
    primitive(iPoint, iVar) = prim;
  }

  /*!
   * \brief Set the value of the primitive variables.
   * \param[in] iPoint - Point index.
   * \param[in] prim - Values of primitive variables.
   * \return Set the value of the primitive variable for the index <i>iVar</i>.
   */
  inline void SetPrimitive(unsigned long iPoint, const su2double* prim) final {
    for (unsigned long iVar = 0; iVar < nPrimVar; iVar++) primitive(iPoint, iVar) = prim[iVar];
  }

  /*!
   * \brief Get the squared norm of the velocity.
   * \param[in] iPoint - Point index.
   * \return Squared norm of the velocity vector.
   */
  inline su2double GetVelocity2(unsigned long iPoint) const final { return velocity2(iPoint); }

  /*!
   * \brief Get the value of the primitive variables gradient.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the primitive variables gradient.
   */
  inline su2double GetGradientPrimitive(unsigned long iPoint, unsigned long iVar, unsigned long iDim) const final {
    return gradientPrimitive(iPoint, iVar, iDim);
  }

  /*!
   * \brief Get the value of the primitive variables gradient.
   * \param[in] iPoint - Point index.
   * \param[in] iVarStart - Offset from which to start reading.
   * \return Value of the primitive variables gradient.
   */
  inline CMatrixView<su2double> GetGradientPrimitive(unsigned long iPoint, unsigned long iVarStart = 0) final {
    return gradientPrimitive(iPoint, iVarStart);
  }

  /*!
   * \brief Get the primitive variable gradients for all points.
   * \return Reference to primitive variable gradient.
   */
  inline CVectorOfMatrix& GetGradientPrimitive() final { return gradientPrimitive; }
  inline const CVectorOfMatrix& GetGradientPrimitive() const final { return gradientPrimitive; }

  /*!
   * \brief Get the array of the reconstruction variables gradient at a node.
   * \param[in] iPoint - Point index.
   * \return Array of the reconstruction variables gradient at a node.
   */
  inline CMatrixView<su2double> GetGradientReconstruction(unsigned long iPoint) final {
    return gradientReconstruction[iPoint];
  }

  /*!
   * \brief Get the reconstruction gradient for primitive variable at all points.
   * \return Reference to variable reconstruction gradient.
   */
  inline CVectorOfMatrix& GetGradientReconstruction() final { return gradientReconstruction; }
  inline const CVectorOfMatrix& GetGradientReconstruction() const final { return gradientReconstruction; }

  /*!
   * \brief Get the value of the primitive variables gradient.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Value of the primitive variables gradient.
   */
  inline su2double GetLimiterPrimitive(unsigned long iPoint, unsigned long iVar) const final {
    return limiterPrimitive(iPoint, iVar);
  }

  /*!
   * \brief Get the value of the primitive variables gradient.
   * \param[in] iPoint - Point index.
   * \return Value of the primitive variables gradient.
   */
  inline su2double* GetLimiterPrimitive(unsigned long iPoint) final { return limiterPrimitive[iPoint]; }

  /*!
   * \brief Get the primitive variables limiter.
   * \return Primitive variables limiter for the entire domain.
   */
  inline MatrixType& GetLimiterPrimitive() final { return limiterPrimitive; }
  inline const MatrixType& GetLimiterPrimitive() const final { return limiterPrimitive; }

  /*!
   * \brief Number of primitive variables that have a gradient/limiter column, from the start of
   *        the primitive row. Some convective schemes (see EulerNPrimVarGrad) size this smaller
   *        than the full primitive count.
   */
  inline unsigned long GetnPrimVarGrad() const { return nPrimVarGrad; }

  /*!
   * \brief Get the new solution of the problem (Classical RK4).
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Pointer to the old solution vector.
   */
  inline su2double GetSolutionNew(unsigned long iPoint, unsigned long iVar) const final {
    return solutionNew(iPoint, iVar);
  }

  /*!
   * \brief Add a value to the new solution container for Classical RK4.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] valSolution - Value that we want to add to the new solution.
   */
  inline void AddSolutionNew(unsigned long iPoint, unsigned long iVar, su2double valSolution) final {
    solutionNew(iPoint, iVar) += valSolution;
  }

  /*!
   * \brief Set the new solution container for Classical RK4.
   */
  void SetSolutionNew() final;

  /*!
   * \brief Get the harmonic balance source term.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Value of the harmonic balance source term for the index <i>iVar</i>.
   */
  inline su2double GetHarmonicBalanceSource(unsigned long iPoint, unsigned long iVar) const final {
    return hbSource(iPoint, iVar);
  }

  /*!
   * \brief Set the harmonic balance source term.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] val_solution - Value of the harmonic balance source term. for the index <i>iVar</i>.
   */
  inline void SetHarmonicBalanceSource(unsigned long iPoint, unsigned long iVar, su2double source) final {
    hbSource(iPoint, iVar) = source;
  }

  /*!
   * \brief Get the values of the vorticity (3 values also in 2D).
   * \param[in] iPoint - Point index.
   * \return Vorticity array.
   */
  inline su2double* GetVorticity(unsigned long iPoint) final { return vorticity[iPoint]; }
  inline const su2double* GetVorticity(unsigned long iPoint) const final { return vorticity[iPoint]; }

  /*!
   * \brief Get the magnitude of rate of strain.
   * \param[in] iPoint - Point index.
   * \return Value of magnitude.
   */
  inline su2double GetStrainMag(unsigned long iPoint) const final { return strainMag(iPoint); }

  /*!
   * \brief Get the entire vector of the rate of strain magnitude.
   * \return Vector of magnitudes.
   */
  inline su2activevector& GetStrainMag() { return strainMag; }

  /*!
   * \brief Get the density at time level n for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \return Density at time level n.
   */
  virtual su2double GetDensityTimeN(unsigned long iPoint) const = 0;

  /*!
   * \brief Get the density at time level n-1 for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \return Density at time level n-1.
   */
  virtual su2double GetDensityTimeN1(unsigned long iPoint) const = 0;
};
