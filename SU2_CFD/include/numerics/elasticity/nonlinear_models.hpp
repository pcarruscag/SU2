/*!
 * \file nonlinear_models.hpp
 * \brief Declarations of nonlinear constitutive models.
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

#include "CFEANonlinearElasticity.hpp"

/*!
 * \class CFEM_NeoHookean_Comp
 * \brief Class for computing the constitutive and stress tensors for a neo-Hookean material model, compressible.
 * \ingroup Elasticity_Equations
 * \author R.Sanchez
 * \version 8.5.0 "Harrier"
 */
class CFEMNeoHookeanComp final : public CFEANonlinearElasticity {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEMNeoHookeanComp(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

 private:
  /*!
   * \brief Compute the plane stress term.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputePlaneStressTerm(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;

  /*!
   * \brief Compute the constitutive matrix.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  void ComputeConstitutiveMatrix(CElement* elementContainer, const CConfig* config) override;

  /*!
   * \brief Compute the stress tensor.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputeStressTensorFEA(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;
};

/*!
 * \class CFEM_NeoHookean_Comp
 * \brief Constitutive and stress tensors for a Knowles stored-energy function, nearly incompressible.
 * \ingroup Elasticity_Equations
 * \author R.Sanchez
 * \version 8.5.0 "Harrier"
 */
class CFEMKnowlesNearInc final : public CFEANonlinearElasticity {
  su2double trbbar, term1, term2, ek, pr; /*!< \brief Variables of the model calculation. */
  su2double bk, nk;                       /*!< \brief Parameters b and n of the model. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEMKnowlesNearInc(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

 private:
  /*!
   * \brief Compute the plane stress term.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputePlaneStressTerm(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;

  /*!
   * \brief Compute the constitutive matrix.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  void ComputeConstitutiveMatrix(CElement* elementContainer, const CConfig* config) override;

  /*!
   * \brief Compute the stress tensor.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputeStressTensorFEA(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;
};

/*!
 * \class CFEM_DielectricElastomer
 * \brief Class for computing the constitutive and stress tensors for a dielectric elastomer.
 * \ingroup Elasticity_Equations
 * \author R.Sanchez
 * \version 8.5.0 "Harrier"
 */
class CFEMDielectricElastomer final : public CFEANonlinearElasticity {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEMDielectricElastomer(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

 private:
  /*!
   * \brief Compute the plane stress term.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  inline void ComputePlaneStressTerm(CElement* elementContainer, const CConfig* config,
                                     unsigned short iGauss) override{};

  /*!
   * \brief Compute the constitutive matrix.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  void ComputeConstitutiveMatrix(CElement* elementContainer, const CConfig* config) override;

  /*!
   * \brief Compute the stress tensor.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputeStressTensorFEA(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;
};

/*!
 * \class CFEM_IdealDE
 * \brief Class for computing the constitutive and stress tensors for a nearly-incompressible ideal DE.
 * \ingroup Elasticity_Equations
 * \author R.Sanchez
 * \version 8.5.0 "Harrier"
 */
class CFEMIdealDE final : public CFEANonlinearElasticity {
  su2double trbbar, eg, eg23, ek, pr; /*!< \brief Variables of the model calculation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CFEMIdealDE(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

 private:
  /*!
   * \brief Compute the plane stress term.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputePlaneStressTerm(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;

  /*!
   * \brief Compute the constitutive matrix.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   */
  void ComputeConstitutiveMatrix(CElement* elementContainer, const CConfig* config) override;

  /*!
   * \brief Compute the stress tensor.
   * \param[in,out] elementContainer - The finite element.
   * \param[in] config - Definition of the problem.
   * \param[in] iGauss - Index of Gaussian integration point.
   */
  void ComputeStressTensorFEA(CElement* elementContainer, const CConfig* config, unsigned short iGauss) override;
};
