/*!
 * \file CScalarVariable.hpp
 * \brief Base class for defining the shared variables of scalar solvers.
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
 * \class CScalarVariable
 * \brief Base class for defining the shared variables of scalar solvers.
 */
class CScalarVariable : public CVariable {
 protected:
  MatrixType hbSource; /*!< \brief Harmonic Balance source term. */

  CVectorOfMatrix& gradientReconstruction; /*!< \brief Reference to the gradient of the primitive variables for MUSCL
                                               reconstruction for the convective term */
  CVectorOfMatrix
      gradientAux; /*!< \brief Auxiliary structure to store a second gradient for reconstruction, if required. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CScalarVariable(unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig* config);

  /*!
   * \brief Get the array of the reconstruction variables gradient at a node.
   * \param[in] iPoint - Index of the current node.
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
   * \brief Set the harmonic balance source term.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \param[in] source - Value of the harmonic balance source term. for the index <i>iVar</i>.
   */
  inline void SetHarmonicBalanceSource(unsigned long iPoint, unsigned long iVar, su2double source) final {
    hbSource(iPoint, iVar) = source;
  }

  /*!
   * \brief Get the harmonic balance source term.
   * \param[in] iPoint - Point index.
   * \param[in] iVar - Index of the variable.
   * \return Value of the harmonic balance source term for the index <i>val_var</i>.
   */
  inline su2double GetHarmonicBalanceSource(unsigned long iPoint, unsigned long iVar) const final {
    return hbSource(iPoint, iVar);
  }

  /*!
   * \brief Get the value of the mass diffusivity
   * \param[in] iPoint - Point index.
   * \param[in] ivar - eqn. index to the mass diffusivity.
   * \return Value of the mass diffusivity
   */
  inline su2double GetDiffusivity(unsigned long iPoint, unsigned short ivar) const override { return 0.0; }
};
