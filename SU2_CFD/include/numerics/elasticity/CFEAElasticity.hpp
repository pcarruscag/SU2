/*!
 * \file CFEAElasticity.hpp
 * \brief Declaration and inlines of the base class for elasticity problems.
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

#include <memory>
#include "../CNumerics.hpp"
#include "../../../../Common/include/geometry/elements/CElement.hpp"

/*!
 * \class CFEAElasticity
 * \ingroup Elasticity_Equations
 * \brief Abstract class for computing the tangent matrix and the residual for structural problems.
 * \note  At the next level of abstraction (linear or not) a class must define the constitutive term.
 *        The methods we override in this class with an empty implementation are here just to better
 *        document the public interface of this class hierarchy.
 * \author R.Sanchez
 * \version 8.5.0 "Harrier"
 */
class CFEAElasticity : public CNumerics {
 protected:
  enum : unsigned short {
    DIM_STRAIN_2D = 3, /*!< \brief Exx, Eyy, Gxy. */
    DIM_STRAIN_3D = 6
  }; /*!< \brief Exx, Eyy, Ezz, Gxy, Gxz, Gyz. */

  enum : unsigned short {
    NNODES_2D = 4, /*!< \brief Maximum number of nodes for 2D problems. */
    NNODES_3D = 8
  }; /*!< \brief Maximum number of nodes for 3D problems. */

  su2double e = 1.0;      /*!< \brief Aux. variable, Young's modulus of elasticity. */
  su2double nu = 0.0;     /*!< \brief Aux. variable, Poisson's ratio. */
  su2double rhoS = 0.0;   /*!< \brief Aux. variable, Structural density. */
  su2double rhoSDL = 0.0; /*!< \brief Aux. variable, Structural density (for dead loads). */
  su2double alpha = 0.0;  /*!< \brief Aux. variable, thermal expansion coefficient. */

  su2double mu = 0.0;                /*!< \brief Aux. variable, Lame's coeficient. */
  su2double lambda = 0.0;            /*!< \brief Aux. variable, Lame's coeficient. */
  su2double kappa = 0.0;             /*!< \brief Aux. variable, Compressibility constant. */
  su2double thermalStressTerm = 0.0; /*!< \brief Aux. variable, Relationship between stress and delta T. */

  std::unique_ptr<su2double[]> eI;      /*!< \brief Young's modulus of elasticity. */
  std::unique_ptr<su2double[]> nuI;     /*!< \brief Poisson's ratio. */
  std::unique_ptr<su2double[]> rhoSI;   /*!< \brief Structural density. */
  std::unique_ptr<su2double[]> rhoSDLI; /*!< \brief Structural density (for dead loads). */
  std::unique_ptr<su2double[]> alphaI;  /*!< \brief Thermal expansion coefficient. */

  su2double referenceTemperature = 0.0; /*!< \brief Reference temperature for thermal expansion. */

  su2double dMat[DIM_STRAIN_3D][DIM_STRAIN_3D]; /*!< \brief Constitutive matrix - Auxiliary. */

  std::unique_ptr<su2double[]> dvVal; /*!< \brief For optimization cases, value of the design variables. */
  unsigned short nDV = 0;             /*!< \brief For optimization cases, number of design variables. */

  bool planeStress = false; /*!< \brief Checks if we are solving a plane stress case. */
  bool linear = false;      /*!< \brief Checks if we are solving a linear elasticity case. */

 public:
  /*!
   * \brief Default constructor
   */
  CFEAElasticity() = default;

  /*!
   * \brief Constructor of the class (overload).
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEAElasticity(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Set elasticity modulus and Poisson ratio.
   * \param[in] iVal - Index of the property.
   * \param[in] valE - Value of the elasticity (Young) modulus.
   * \param[in] valNu - Value of the Poisson ratio.
   */
  inline void SetMaterialProperties(unsigned short iVal, su2double valE, su2double valNu) {
    eI[iVal] = valE;
    nuI[iVal] = valNu;
  }

  /*!
   * \brief Set densities, real and for gravity loading purposes.
   * \param[in] iVal - Index of the property.
   * \param[in] rho - Material density.
   * \param[in] rhoDL - Density for gravity (dead) loads.
   */
  inline void SetMaterialDensity(unsigned short iVal, su2double rho, su2double rhoDL) {
    rhoSI[iVal] = rho;
    rhoSDLI[iVal] = rhoDL;
  }

  /*!
   * \brief Set element electric field.
   * \param[in] iDV - Index of the variable.
   * \param[in] eField - Value of the field.
   */
  inline virtual void SetElectricField(unsigned short iDV, su2double eField) {}

  /*!
   * \brief Set the element-based local Young's modulus in mesh problems
   * \param[in] iElem - Element index.
   * \param[in] valE - Value of elasticity modulus.
   */
  inline virtual void SetMeshElasticProperties(unsigned long iElem, su2double valE) {}

  /*!
   * \brief Set the value of a design variable.
   * \param[in] iDV - Index of the variable.
   * \param[in] dv - Value of the variable.
   */
  inline void SetDVVal(unsigned short iDV, su2double dv) { dvVal[iDV] = dv; }

  /*!
   * \brief Get the value of a design variable.
   * \param[in] iDV - Index of the variable.
   * \return Value of the variable.
   */
  inline su2double GetDVVal(unsigned short iDV) const { return dvVal[iDV]; }

  /*!
   * \brief Build the mass matrix of an element.
   * \param[in,out] elementContainer - Element whose mass matrix is being built.
   * \param[in] config - Definition of the problem.
   */
  void ComputeMassMatrix(CElement* elementContainer, const CConfig* config);

  /*!
   * \brief Compute the nodal inertial loads for an element.
   * \param[in,out] elementContainer - The element for which the inertial loads are computed.
   * \param[in] config - Definition of the problem.
   */
  void ComputeBodyForces(CElement* elementContainer, const CConfig* config);

  /*!
   * \brief Build the tangent stiffness matrix of an element.
   * \param[in,out] elementContainer - Element whose tangent matrix is being built.
   * \param[in] config - Definition of the problem.
   */
  inline virtual void ComputeTangentMatrix(CElement* elementContainer, const CConfig* config) {}

  /*!
   * \brief Compute the nodal stress term of an element (nonlinear problems).
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  inline virtual void ComputeNodalStressTerm(CElement* elementContainer, const CConfig* config) {}

  /*!
   * \brief Compute averaged nodal stresses (for post processing).
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  inline virtual su2double ComputeAveragedNodalStress(CElement* elementContainer, const CConfig* config) { return 0; }

  /*!
   * \brief Compute VonMises stress from components Sxx Syy Sxy Szz Sxz Syz.
   * \note Szz is required in 2D whereas Sxz and Syz are assumed to be 0.
   */
  template <class T>
  static su2double VonMisesStress(unsigned short nDim, const T& stress) {
    /*--- In 2D, we only have 4 components: sxx, syy, sxy, szz. ---*/
    const auto& sxx = stress[0];
    const auto& syy = stress[1];
    const auto& sxy = stress[2];
    const auto& szz = stress[3];
    su2double sxz = 0, syz = 0;
    if (nDim == 3) {
      sxz = stress[4];
      syz = stress[5];
    }
    return sqrt(0.5 *
                (pow(sxx - syy, 2) + pow(syy - szz, 2) + pow(szz - sxx, 2) + 6 * (sxy * sxy + sxz * sxz + syz * syz)));
  }

 protected:
  /*!
   * \brief Compute the constitutive matrix, must be implemented by derived classes.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  virtual void ComputeConstitutiveMatrix(CElement* elementContainer, const CConfig* config) = 0;

  /*!
   * \brief Set element material properties.
   * \param[in] elementContainer - Element defining the properties.
   * \param[in] config - Definition of the problem.
   */
  virtual void SetElementProperties(const CElement* elementContainer, const CConfig* config);

  /*!
   * \brief Read design variables from file.
   * \param[in] config - Definition of the problem.
   */
  void ReadDV(const CConfig* config);

  /*!
   * \brief Update the Lame parameters (required in AD to account for all dependencies).
   */
  inline void ComputeLameParameters(void) {
    mu = e / (2.0 * (1.0 + nu));
    lambda = nu * e / ((1.0 + nu) * (1.0 - 2.0 * nu));
    kappa = lambda + (2 / 3) * mu;
    /*--- https://solidmechanics.org/Text/Chapter3_2/Chapter3_2.php
     * The stress tensor for nonlinear problems is still 3x3 and plane stress is imposed
     * by determining the deformation that makes sigma_33 = 0, hence this denominator is
     * only changed for linear elasticity. ---*/
    const auto nuMult = (linear && planeStress) ? 1 : 2;
    thermalStressTerm = -alpha * e / (1 - nuMult * nu);
  }

  /*!
   * \brief Kronecker delta.
   * \param[in] iVar - Index i.
   * \param[in] jVar - Index j.
   * \return 1 if i=j, 0 otherwise.
   */
  inline static passivedouble Deltaij(unsigned short iVar, unsigned short jVar) {
    return static_cast<passivedouble>(iVar == jVar);
  }

  template <typename Mat1, typename Mat2>
  void FillBMat(unsigned short iNode, const Mat1& gradNiMat, Mat2& bMat) const {
    if (nDim == 2) {
      bMat[0][0] = gradNiMat[iNode][0];
      bMat[1][1] = gradNiMat[iNode][1];
      bMat[2][0] = gradNiMat[iNode][1];
      bMat[2][1] = gradNiMat[iNode][0];
    } else {
      bMat[0][0] = gradNiMat[iNode][0];
      bMat[1][1] = gradNiMat[iNode][1];
      bMat[2][2] = gradNiMat[iNode][2];
      bMat[3][0] = gradNiMat[iNode][1];
      bMat[3][1] = gradNiMat[iNode][0];
      bMat[4][0] = gradNiMat[iNode][2];
      bMat[4][2] = gradNiMat[iNode][0];
      bMat[5][1] = gradNiMat[iNode][2];
      bMat[5][2] = gradNiMat[iNode][1];
    }
  }
};
