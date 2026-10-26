/*!
 * \file CNSVariable.hpp
 * \brief Class for defining the variables of the compressible Navier-Stokes solver.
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

#include "CEulerVariable.hpp"

/*!
 * \class CNSVariable
 * \brief Class for defining the variables of the compressible Navier-Stokes solver.
 * \ingroup Navier_Stokes_Equations
 * \author F. Palacios, T. Economon
 */
class CNSVariable final : public CEulerVariable {
 private:
  su2double invTimeScale; /*!< \brief Inverse of the reference time scale. */

  VectorType tauWall;        /*!< \brief Magnitude of the wall shear stress from a wall function. */
  VectorType desLengthScale; /*!< \brief DES Length Scale. */
  VectorType lesMode;        /*!< \brief Sensor for local simulation mode (0=RANS, 1=LES).*/
  VectorType roeDissipation; /*!< \brief Roe low dissipation coefficient. */
  VectorType vortexTilting;  /*!< \brief Value of the vortex tilting variable for DES length scale computation. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] density - Value of the flow density (initialization value).
   * \param[in] velocity - Value of the flow velocity (initialization value).
   * \param[in] energy - Value of the flow energy (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CNSVariable(su2double density, const su2double* velocity, su2double energy, unsigned long npoint, unsigned long ndim,
              unsigned long nvar, const CConfig* config);

  /*!
   * \brief Set the laminar viscosity.
   */
  inline void SetLaminarViscosity(unsigned long iPoint, su2double laminarViscosity) override {
    primitive(iPoint, indices.LaminarViscosity()) = laminarViscosity;
  }

  /*!
   * \brief Set the laminar viscosity.
   */
  inline void SetThermalConductivity(unsigned long iPoint, su2double thermalConductivity) override {
    primitive(iPoint, indices.ThermalConductivity()) = thermalConductivity;
  }

  /*!
   * \brief Set the specific heat Cp.
   */
  inline void SetSpecificHeatCp(unsigned long iPoint, su2double cp) override {
    primitive(iPoint, indices.CpTotal()) = cp;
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
   * \brief Get the thermal conductivity of the flow.
   * \return Value of the laminar viscosity of the flow.
   */
  inline su2double GetThermalConductivity(unsigned long iPoint) const override {
    return primitive(iPoint, indices.ThermalConductivity());
  }

  /*!
   * \brief Get the eddy viscosity of the flow.
   * \return The eddy viscosity of the flow.
   */
  inline su2double GetEddyViscosity(unsigned long iPoint) const override {
    return primitive(iPoint, indices.EddyViscosity());
  }

  /*!
   * \brief Get the specific heat at constant P of the flow.
   * \return Value of the specific heat at constant P  of the flow.
   */
  inline su2double GetSpecificHeatCp(unsigned long iPoint) const override {
    return primitive(iPoint, indices.CpTotal());
  }

  /*!
   * \brief Set the derivative of temperature with respect to density (at constant internal energy).
   */
  inline void SetdTdrhoE(unsigned long iPoint, su2double dTdrhoE) override { secondary(iPoint, 2) = dTdrhoE; }

  /*!
   * \brief Set the derivative of temperature with respect to internal energy (at constant density).
   */
  inline void SetdTdeRho(unsigned long iPoint, su2double dTdeRho) override { secondary(iPoint, 3) = dTdeRho; }

  /*!
   * \brief Set the derivative of laminar viscosity with respect to density (at constant temperature).
   */
  inline void SetdmudrhoT(unsigned long iPoint, su2double dmudrhoT) override { secondary(iPoint, 4) = dmudrhoT; }

  /*!
   * \brief Set the derivative of laminar viscosity with respect to temperature (at constant density).
   */
  inline void SetdmudTRho(unsigned long iPoint, su2double dmudTRho) override { secondary(iPoint, 5) = dmudTRho; }

  /*!
   * \brief Set the derivative of thermal conductivity with respect to density (at constant temperature).
   */
  inline void SetdktdrhoT(unsigned long iPoint, su2double dktdrhoT) override { secondary(iPoint, 6) = dktdrhoT; }

  /*!
   * \brief Set the derivative of thermal conductivity with respect to temperature (at constant density).
   */
  inline void SetdktdTRho(unsigned long iPoint, su2double dktdTRho) override { secondary(iPoint, 7) = dktdTRho; }

  /*!
   * \brief Set all the primitive variables for compressible flows
   */
  bool SetPrimVar(unsigned long iPoint, su2double eddyVisc, su2double turbKe, CFluidModel* fluidModel) override;
  using CVariable::SetPrimVar;

  /*!
   * \brief Set all the secondary variables (partial derivatives) for compressible flows
   */
  void SetSecondaryVar(unsigned long iPoint, CFluidModel* fluidModel) override;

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
   * \brief Get the DES length scale
   * \return Value of the DES length Scale.
   */
  inline su2double GetDESLengthScale(unsigned long iPoint) const override { return desLengthScale(iPoint); }

  /*!
   * \brief Set the DES Length Scale.
   */
  inline void SetDESLengthScale(unsigned long iPoint, su2double desLengthscale) override {
    desLengthScale(iPoint) = desLengthscale;
  }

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
   * \brief Set the new solution for Roe Dissipation.
   * \param[in] delta - A scalar measure of the grid size
   * \param[in] constDES - The DES constant (C_DES)
   */
  void SetRoeDissipationNTS(unsigned long iPoint, su2double delta, su2double constDES) override;

  /*!
   * \brief Set the new solution for Roe Dissipation.
   */
  void SetRoeDissipationFD(unsigned long iPoint, su2double valWallDist) override;

  /*!
   * \brief Get the Roe Dissipation Coefficient.
   * \return Value of the Roe Dissipation.
   */
  inline su2double GetRoeDissipation(unsigned long iPoint) const override { return roeDissipation(iPoint); }
  inline const VectorType& GetRoe_Dissipation() const { return roeDissipation; }

  /*!
   * \brief Set the Roe Dissipation Coefficient.
   * \param[in] dissipation - Value of the Roe dissipation factor.
   */
  inline void SetRoeDissipation(unsigned long iPoint, su2double dissipation) override {
    roeDissipation(iPoint) = dissipation;
  }
};
