/*!
 * \file CIncNSVariable.hpp
 * \brief Class for defining the variables of the incompressible
          Navier-Stokes solver.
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

#include "CIncEulerVariable.hpp"

/*!
 * \class CIncNSVariable
 * \brief Class for defining the variables of the incompressible Navier-Stokes solver.
 * \ingroup Navier_Stokes_Equations
 * \author F. Palacios, T. Economon, T. Albring
 */
class CIncNSVariable final : public CIncEulerVariable {
 private:
  VectorType tauWall;         /*!< \brief Magnitude of the wall shear stress from a wall function. */
  VectorType desLengthScale;  /*!< \brief DES Length Scale. */
  VectorType lesMode;         /*!< \brief Sensor for local simulation mode (0=RANS, 1=LES).*/
  const bool energy;          /*!< \brief Flag for Energy equation in incompressible flows. */
  MatrixType massDiffusivity; /*!< \brief (nPoint, nSpecies+1) laminar mass diffusivities, evaluated by the fluid model
                                 (Cantera). */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] pressure - value of the pressure.
   * \param[in] velocity - Value of the flow velocity (initialization value).
   * \param[in] temperature - Value of the temperature (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CIncNSVariable(su2double pressure, const su2double* velocity, su2double temperature, unsigned long npoint,
                 unsigned long ndim, unsigned long nvar, const CConfig* config);

  /*!
   * \brief Store the laminar mass diffusivity of a species, which the species solver reads.
   * \param[in] iPoint - Point index.
   * \param[in] diffusivity - Mass diffusivity.
   * \param[in] ivar - Species index, the remainder species included.
   */
  inline void SetMassDiffusivity(unsigned long iPoint, su2double diffusivity, unsigned short ivar) {
    massDiffusivity(iPoint, ivar) = diffusivity;
  }

  /*!
   * \brief Get the laminar mass diffusivity of a species stored by the flow solver.
   */
  inline su2double GetDiffusivity(unsigned long iPoint, unsigned short ivar) const override {
    return massDiffusivity(iPoint, ivar);
  }

  /*!
   * \brief Set the laminar viscosity.
   */
  inline void SetLaminarViscosity(unsigned long iPoint, su2double laminarViscosity) override {
    primitive(iPoint, indices.LaminarViscosity()) = laminarViscosity;
  }

  /*!
   * \overload
   * \param[in] eddyVisc - Value of the eddy viscosity.
   */
  inline void SetEddyViscosity(unsigned long iPoint, su2double eddyVisc) override {
    primitive(iPoint, indices.EddyViscosity()) = eddyVisc;
  }

  /*!
   * \brief Get the laminar viscosity of the flow.
   * \return Value of the laminar viscosity of the flow.
   */
  inline su2double GetLaminarViscosity(unsigned long iPoint) const override {
    return primitive(iPoint, indices.LaminarViscosity());
  }

  /*!
   * \brief Get the eddy viscosity of the flow.
   * \return The eddy viscosity of the flow.
   */
  inline su2double GetEddyViscosity(unsigned long iPoint) const override {
    return primitive(iPoint, indices.EddyViscosity());
  }

  /*!
   * \brief Set the thermal conductivity.
   */
  inline void SetThermalConductivity(unsigned long iPoint, su2double thermalConductivity) override {
    primitive(iPoint, indices.ThermalConductivity()) = thermalConductivity;
  }

  /*!
   * \brief Get the thermal conductivity of the flow.
   * \return Value of the laminar viscosity of the flow.
   */
  inline su2double GetThermalConductivity(unsigned long iPoint) const override {
    return primitive(iPoint, indices.ThermalConductivity());
  }

  /*!
   * \brief Set all the primitive variables for incompressible flows
   */
  bool SetPrimVar(unsigned long iPoint, su2double eddyVisc, su2double turbKe, CFluidModel* fluidModel,
                  const su2double* scalar = nullptr);
  using CVariable::SetPrimVar;

  /*!
   * \brief Set the value of the wall shear stress computed by a wall function.
   */
  inline void SetTauWall(unsigned long iPoint, su2double valTauWall) override { tauWall(iPoint) = valTauWall; }

  /*!
   * \brief Get the value of the wall shear stress computed by a wall function.
   * \return Value of the wall shear stress computed by a wall function.
   */
  inline su2double GetTauWall(unsigned long iPoint) const override { return tauWall(iPoint); }
  inline const VectorType& GetTauWall() const { return tauWall; }

  /*!
   * \brief Set the DES Length Scale.
   */
  inline void SetDESLengthScale(unsigned long iPoint, su2double desLengthscale) override {
    desLengthScale(iPoint) = desLengthscale;
  }

  /*!
   * \brief Get the DES length scale
   * \return Value of the DES length Scale.
   */
  inline su2double GetDESLengthScale(unsigned long iPoint) const override { return desLengthScale(iPoint); }

  /*!
   * \brief Set the LES sensor.
   */
  inline void SetLESMode(unsigned long iPoint, su2double valLesMode) override { lesMode(iPoint) = valLesMode; }

  /*!
   * \brief Get the LES sensor.
   * \return Value of the LES sensor.
   */
  inline su2double GetLESMode(unsigned long iPoint) const override { return lesMode(iPoint); }
};
