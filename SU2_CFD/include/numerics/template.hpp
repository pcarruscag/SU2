/*!
 * \file template.hpp
 * \brief Declarations of template (empty) numerics classes, these give
 *        an idea of the methods that need to be defined to implement
 *        new schemes in SU2, in practice you should look for a similar
 *        scheme and try to re-use functionality (not by copy-paste).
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

#include "CNumerics.hpp"

/*!
 * \class CConvectiveTemplate
 * \brief Class for setting up new method for spatial discretization of convective terms in flow equations.
 * \ingroup ConvDiscr
 * \author A. Lonkar
 */
class CConvectiveTemplate : public CNumerics {
 private:
  /* define private variables here */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CConvectiveTemplate(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CConvectiveTemplate(void) override;

  /*!
   * \brief Compute the Roe's flux between two nodes i and j.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ, CConfig* config) override;
};

/*!
 * \class CViscous_Template
 * \brief Class for computing viscous term using average of gradients.
 * \ingroup ViscDiscr
 * \author F. Palacios
 */
class CViscousTemplate : public CNumerics {
 private:
  /* define private variables here */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CViscousTemplate(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CViscousTemplate(void) override;

  /*!
   * \brief Compute the viscous flow residual using an average of gradients.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, su2double** jacobianJ, CConfig* config) override;
};

/*!
 * \class CSource_Template
 * \brief Dummy class.
 * \ingroup SourceDiscr
 * \author A. Lonkar.
 */
class CSourceTemplate : public CNumerics {
 private:
  /* define private variables here */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config -  Name of the input config file
   *
   */
  CSourceTemplate(unsigned short valNDim, unsigned short valNVar, CConfig* config);

  /*!
   * \brief Residual for source term integration.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeResidual(su2double* residual, su2double** jacobianI, CConfig* config) override;

  /*!
   * \brief Destructor of the class.
   */
  ~CSourceTemplate(void) override;
};
