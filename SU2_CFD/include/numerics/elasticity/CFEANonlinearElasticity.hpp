/*!
 * \file CFEANonlinearElasticity.hpp
 * \brief Declaration and inlines of the nonlinear elasticity FE numerics class.
 * \author Ruben Sanchez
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

#include "CFEAElasticity.hpp"

/*!
 * \class CFEANonlinearElasticity
 * \brief Abstract class for computing the stiffness matrix of a nonlinear elasticity problem.
 *        This class does not implement a particular model, that will be done by its children.
 * \note  In addition to Compute_Constitutive_Matrix, derived classes MUST further implement
 *        Compute_Plane_Stress_Term and Compute_Stress_Tensor.
 * \ingroup Elasticity_Equations
 * \author R.Sanchez
 * \version 8.5.0 "Harrier"
 */
class CFEANonlinearElasticity : public CFEAElasticity {

protected:

  su2double fMat[MAXNDIM][MAXNDIM];   /*!< \brief Deformation gradient. */
  su2double bMat[MAXNDIM][MAXNDIM];   /*!< \brief Left Cauchy-Green Tensor. */
  su2double stressTensor[MAXNDIM][MAXNDIM];

  su2double jF;                 /*!< \brief Jacobian of the transformation (determinant of F) */

  su2double f33;                 /*!< \brief Plane stress term for non-linear 2D plane stress analysis */

  bool nearlyIncompressible;    /*!< \brief Boolean to consider nearly_incompressible effects */

  su2double bMatIso[MAXNDIM][MAXNDIM]; /*!< \brief Isocoric component of the left Cauchy-Green tensor. */

  su2double cijkl[3][3][3][3];   /*!< \brief Constitutive tensor i,j,k,l (defined only for incompressibility - near inc.). */

  bool maxwellStress;           /*!< \brief Consider the effects of the dielectric loads */

  std::unique_ptr<su2double[]> eFieldRefUnit;    /*!< \brief Electric Field, unitary, in the reference configuration. */
  std::unique_ptr<su2double[]> eFieldRefMod;     /*!< \brief Electric Field, modulus, in the reference configuration. */
  std::unique_ptr<su2double[]> eFieldCurrUnit;   /*!< \brief Auxiliary vector for the unitary Electric Field in the current configuration. */
  unsigned short nElectricField,
  nDimElectricField;

  std::unique_ptr<su2double[]> keDEI;  /*!< \brief Electric Constant for Dielectric Elastomers. */

  su2double keDE;               /*!< \brief Electric Constant for Dielectric Elastomers. */
  su2double eFieldModRef;       /*!< \brief Modulus of the electric field in the reference configuration. */

public:
  /*!
   * \brief Default constructor deleted to avoid instantiation of derived classes without sizes.
   */
  CFEANonlinearElasticity() = delete;

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEANonlinearElasticity(unsigned short valNDim, unsigned short valNVar, const CConfig *config);

  /*!
   * \brief Set element electric field.
   * \param[in] iDV - Index of the variable.
   * \param[in] eField - Value of the field.
   */
  inline void SetElectricField(unsigned short iDV, su2double eField) final {
    eFieldRefMod[iDV] = eField;
  }

  /*!
   * \brief Build the tangent stiffness matrix of an element.
   * \param[in,out] elementContainer - Element whose tangent matrix is being built.
   * \param[in] config - Definition of the problem.
   */
  void ComputeTangentMatrix(CElement *elementContainer, const CConfig *config) final;

  /*!
   * \brief Compute the nodal stress terms for an element.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  void ComputeNodalStressTerm(CElement *elementContainer, const CConfig *config) final;

  /*!
   * \brief Compute averaged nodal stresses (for post processing).
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  su2double ComputeAveragedNodalStress(CElement *elementContainer, const CConfig *config) final;

protected:
  /*!
   * \brief Compute the plane stress term.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  virtual void ComputePlaneStressTerm(CElement *elementContainer, const CConfig *config, unsigned short iGauss) = 0;

  /*!
   * \brief Compute the stress tensor.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  virtual void ComputeStressTensorFEA(CElement *elementContainer, const CConfig *config, unsigned short iGauss) = 0;

  /*!
   * \brief Update an element with Maxwell's stress.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  void AddMaxwellStress(CElement *elementContainer, const CConfig *config);

  /*!
   * \brief Set element electric properties.
   * \param[in] elementContainer - Element defining the properties.
   * \param[in] config - Definition of the problem.
   */
  void SetElectricProperties(const CElement *elementContainer, const CConfig *config);

  /*!
   * \brief Computes b_Mat.
   */
  void ComputeLeftCauchyGreenTensor() {
    for (unsigned short iVar = 0; iVar < MAXNDIM; iVar++) {
      for (unsigned short jVar = 0; jVar < MAXNDIM; jVar++) {
        bMat[iVar][jVar] = 0;
        for (unsigned short kVar = 0; kVar < MAXNDIM; kVar++) {
          bMat[iVar][jVar] += fMat[iVar][kVar]*fMat[jVar][kVar];
        }
      }
    }
  }

  /*!
   * \brief Computes the determinant of the deformation gradient.
   */
  void ComputeJF() {
    jF = fMat[0][0]*fMat[1][1]*fMat[2][2]+
          fMat[0][1]*fMat[1][2]*fMat[2][0]+
          fMat[0][2]*fMat[1][0]*fMat[2][1]-
          fMat[0][2]*fMat[1][1]*fMat[2][0]-
          fMat[1][2]*fMat[2][1]*fMat[0][0]-
          fMat[2][2]*fMat[0][1]*fMat[1][0];
  }

  /*!
   * \brief Computes the deformation gradient transpose inverse.
   */
  template <typename Mat>
  void ComputeFmTMat(const Mat& valFMat, const su2double& jf, Mat& fmTMat) const {
    fmTMat[0][0] = (valFMat[1][1]*valFMat[2][2] - valFMat[1][2]*valFMat[2][1]) / jf;
    fmTMat[0][1] = (valFMat[1][2]*valFMat[2][0] - valFMat[2][2]*valFMat[1][0]) / jf;
    fmTMat[0][2] = (valFMat[1][0]*valFMat[2][1] - valFMat[1][1]*valFMat[2][0]) / jf;

    fmTMat[1][0] = (valFMat[0][2]*valFMat[2][1] - valFMat[0][1]*valFMat[2][2]) / jf;
    fmTMat[1][1] = (valFMat[0][0]*valFMat[2][2] - valFMat[2][0]*valFMat[0][2]) / jf;
    fmTMat[1][2] = (valFMat[0][1]*valFMat[2][1] - valFMat[0][0]*valFMat[2][0]) / jf;

    fmTMat[2][0] = (valFMat[0][1]*valFMat[1][2] - valFMat[0][2]*valFMat[1][1]) / jf;
    fmTMat[2][1] = (valFMat[0][2]*valFMat[1][0] - valFMat[0][0]*valFMat[1][2]) / jf;
    fmTMat[2][2] = (valFMat[0][0]*valFMat[1][1] - valFMat[0][1]*valFMat[1][0]) / jf;
  }

  /*!
   * \brief TODO: Describe what this does.
   */
  void ComputeIsochoricFB(void);

  /*!
   * \brief Assign elements of constitutive tensor to matrix D.
   */
  void AssignCijklDMat(void);

};
