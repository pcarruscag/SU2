/*!
 * \file CTurbSAVariable.hpp
 * \brief Declaration of the variables of the SA turbulence model.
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

#include "CTurbVariable.hpp"

/*!
 * \class CTurbSAVariable
 * \brief Main class for defining the variables of the turbulence model.
 * \ingroup Turbulence_Model
 * \author A. Bueno.
 */

class CTurbSAVariable final : public CTurbVariable {
 private:
  VectorType desLengthScale;
  VectorType lesMode;
  su2vector<int8_t> sbsInBox;
  MatrixType stochSource;
  MatrixType stochSourceOld;
  VectorType vortexTilting;
  VectorType besselIntegral;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] nuTilde - Turbulent variable value (initialization value).
   * \param[in] valMuT  - The eddy viscosity
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] constants -
   * \param[in] config - Definition of the particular problem.
   */
  CTurbSAVariable(su2double nuTilde, su2double valMuT, unsigned long npoint, unsigned long ndim, unsigned long nvar,
                  CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CTurbSAVariable() override = default;

  /*!
   * \brief Get the DES length scale
   * \param[in] iPoint - Point index.
   * \return Value of the DES length Scale.
   */
  inline su2double GetDESLengthScale(unsigned long iPoint) const override { return desLengthScale(iPoint); }

  /*!
   * \brief Set the DES Length Scale.
   * \param[in] iPoint - Point index.
   */
  inline void SetDESLengthScale(unsigned long iPoint, su2double desLengthscale) override {
    desLengthScale(iPoint) = desLengthscale;
  }

  /*!
   * \brief Get the source terms for the stochastic equations.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Dimension index.
   * \return Value of the source term for the stochastic equations.
   */
  inline su2double GetLangevinSourceTerms(unsigned long iPoint, unsigned short iDim) const override {
    return stochSource(iPoint, iDim);
  }

  /*!
   * \brief Set the source terms for the stochastic equations.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Dimension index.
   * \param[in] valStochSource - Value of the source term for the stochastic equations.
   */
  inline void SetLangevinSourceTerms(unsigned long iPoint, unsigned short iDim, su2double valStochSource) override {
    stochSource(iPoint, iDim) = valStochSource;
  }

  /*!
   * \brief Get the old value of the source terms for the stochastic equations.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Dimension index.
   * \return Old value of the source terms for the stochastic equations.
   */
  inline su2double GetLangevinSourceTermsOld(unsigned long iPoint, unsigned short iDim) const override {
    return stochSourceOld(iPoint, iDim);
  }

  /*!
   * \brief Set the old value of source terms for the stochastic equations.
   * \param[in] iPoint - Point index.
   * \param[in] iDim - Dimension index.
   * \param[in] valStochSourceOld - Old value of the source term for the stochastic equations.
   */
  inline void SetLangevinSourceTermsOld(unsigned long iPoint, unsigned short iDim,
                                        su2double valStochSourceOld) override {
    stochSourceOld(iPoint, iDim) = valStochSourceOld;
  }

  /*!
   * \brief Get if the Stochastic Backscatter Model must be applied only in a confined box.
   * \param[in] iPoint - Point index.
   * \return 1.0 if the Stochastic Backscatter Model must be applied only in a confined box.
   */
  inline int8_t GetSbsInBox(unsigned long iPoint) const override { return sbsInBox(iPoint); }

  /*!
   * \brief Set if the Stochastic Backscatter Model must be applied only in a confined box.
   * \param[in] iPoint - Point index.
   * \param[in] valSbsInBox - 1.0 if the Stochastic Backscatter Model must be applied only in a confined box.
   */
  inline void SetSbsInBox(unsigned long iPoint, int8_t valSbsInBox) override { sbsInBox(iPoint) = valSbsInBox; }

  /*!
   * \brief Set the LES sensor.
   */
  inline void SetLESMode(unsigned long iPoint, su2double valLesMode) override { lesMode(iPoint) = valLesMode; }

  /*!
   * \brief Get the LES sensor.
   * \return Value of the LES sensor.
   */
  inline su2double GetLESMode(unsigned long iPoint) const override { return lesMode(iPoint); }

  /*!
   * \brief Containers of the DES length scale, LES mode and Langevin source terms (for the flux kernels).
   */
  inline const VectorType& GetDESLengthScale() const { return desLengthScale; }
  inline const VectorType& GetLESMode() const { return lesMode; }
  inline const MatrixType& GetLangevinSourceTerms() const { return stochSource; }

  /*!
   * \brief Set the vortex tilting measure for computation of the EDDES length scale
   * \param[in] iPoint - Point index.
   */
  void SetVortexTilting(unsigned long iPoint, CMatrixView<const su2double>, const su2double* vorticity,
                        su2double laminarViscosity) override;

  /*!
   * \brief Get the vortex tilting measure for computation of the EDDES length scale
   * \param[in] iPoint - Point index.
   * \return Value of the DES length Scale
   */
  inline su2double GetVortexTilting(unsigned long iPoint) const override { return vortexTilting(iPoint); }

  /*!
   * \brief Set the integral of the product of three Bessel functions appearing in Laplacian smoothing.
   * \param[in] iPoint - Point index.
   * \param[in] integral - Value of the integral.
   */
  inline void SetBesselIntegral(unsigned long iPoint, su2double integral) override {
    besselIntegral(iPoint) = integral;
  }

  /*!
   * \brief Get the the integral of the product of three Bessel functions appearing in Laplacian smoothing.
   * \return Value of the integral.
   */
  inline su2double GetBesselIntegral(unsigned long iPoint) const override { return besselIntegral(iPoint); }
};
