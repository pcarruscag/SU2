/*!
 * \file CSpeciesFlameletVariable.hpp
 * \brief Base class for defining the variables of the flamelet transport model.
 * \author D. Mayer, T. Economon, N. Beishuizen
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

#include "CSpeciesVariable.hpp"

/*!
 * \class CSpeciesFlameletVariable
 * \brief Base class for defining the variables of the flamelet model.
 */
class CSpeciesFlameletVariable final : public CSpeciesVariable {
 protected:
  MatrixType sourceScalar; /*!< \brief Vector of the source terms from the lookup table for each scalar equation */
  MatrixType lookupScalar; /*!< \brief Vector of the source terms from the lookup table for each scalar equation */
  su2vector<unsigned short> tableMisses; /*!< \brief Vector of lookup table misses. */
  MatrixType sourceConsJac; /*!< \brief Consumption-rate Jacobian dS_aux_i/dY_aux_i = source_cons_i, one column per user
                               scalar. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] speciesInf - species variable values (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSpeciesFlameletVariable(const su2double* speciesInf, unsigned long npoint, unsigned long ndim, unsigned long nvar,
                           const CConfig* config);

  /*!
   * \brief Set the value of the transported scalar source term.
   * \param[in] iPoint - the location where the value has to be set.
   * \param[in] valLookupScalar - the value of the scalar to set.
   * \param[in] ivar - Eqn. index to the transport equation.
   */
  inline void SetLookupScalar(unsigned long iPoint, su2double valLookupScalar, unsigned short ivar) override {
    lookupScalar(iPoint, ivar) = valLookupScalar;
  }

  /*!

   * \brief Set a source term for the specie transport equation.
   * \param[in] iPoint - Node index.
   * \param[in] ivar - Species index.
   * \param[in] source - Source term value.
  */
  inline void SetScalarSource(unsigned long iPoint, unsigned short ivar, su2double source) override {
    sourceScalar(iPoint, ivar) = source;
  }

  /*!
   * \brief Get the value of the transported scalars source term.
   * \return Pointer to the transported scalars source term.
   */
  inline const su2double* GetScalarSources(unsigned long iPoint) const override { return sourceScalar[iPoint]; }

  /*!
   * \brief Get the value of the looked up table based on the transported scalar.
   * \return Pointer to the transported scalars source term.
   */
  inline const su2double* GetScalarLookups(unsigned long iPoint) const override { return lookupScalar[iPoint]; }

  inline void SetTableMisses(unsigned long iPoint, unsigned short misses) override { tableMisses[iPoint] = misses; }

  inline unsigned short GetTableMisses(unsigned long iPoint) const override { return tableMisses[iPoint]; }

  /*!
   * \brief Store the consumption-rate Jacobian dS_aux_i/dY_aux_i = source_cons_i for user scalar i_aux.
   */
  inline void SetAuxSourceCons(unsigned long iPoint, unsigned long iAux, su2double val) {
    sourceConsJac(iPoint, iAux) = val;
  }

  /*!
   * \brief Get the consumption-rate Jacobian entry for user scalar i_aux at iPoint.
   */
  inline su2double GetAuxSourceCons(unsigned long iPoint, unsigned long iAux) const {
    return sourceConsJac(iPoint, iAux);
  }
};
