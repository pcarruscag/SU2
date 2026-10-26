/*!
 * \file CNEMONSVariable.hpp
 * \brief Class for defining the variables of the compressible NEMO Navier-Stokes solver.
 * \author C. Garbacz, W. Maier, S.R. Copeland.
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

#include "CNEMOEulerVariable.hpp"

/*!
 * \class CNEMONSVariable
 * \brief Main class for defining the variables of the NEMO Navier-Stokes' solver.
 * \ingroup Navier_Stokes_Equations
 * \author C. Garbacz, W. Maier, S.R. Copeland.
 */
class CNEMONSVariable final : public CNEMOEulerVariable {
private:
  VectorType prandtlLam;       /*!< \brief Laminar Prandtl number. */
  VectorType temperatureRef;   /*!< \brief Reference temperature of the fluid. */
  VectorType viscosityRef;     /*!< \brief Reference viscosity of the fluid. */
  VectorType viscosityInf;     /*!< \brief Viscosity of the fluid at the infinity. */
  MatrixType diffusionCoeff;    /*!< \brief Diffusion coefficient of the mixture. */
  CVectorOfMatrix dij;          /*!< \brief Binary diffusion coefficients. */
  VectorType laminarViscosity;  /*!< \brief Viscosity of the fluid. */
  VectorType thermalCond;       /*!< \brief T-R thermal conductivity of the gas mixture. */
  VectorType thermalCondVe;    /*!< \brief V-E thermal conductivity of the gas mixture. */
  MatrixType enthalpys;         /*!< \brief Species enthalpies of the mixture. */

  su2double invTimeScale;      /*!< \brief Inverse of the reference time scale. */

  VectorType tauWall;          /*!< \brief Magnitude of the wall shear stress from a wall function. */
  VectorType desLengthScale;   /*!< \brief DES Length Scale. */
  VectorType lesMode;          /*!< \brief Sensor for local simulation mode (0=RANS, 1=LES). */
  VectorType roeDissipation;   /*!< \brief Roe low dissipation coefficient. */
  VectorType vortexTilting;    /*!< \brief Value of the vortex tilting variable for DES length scale computation. */

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valDensity - Value of the flow density (initialization value).
   * \param[in] massfrac - Value of the flow mass fraction (initialization value).
   * \param[in] valMach - Value of the flow velocity (initialization value).
   * \param[in] temperature - Value of the flow temperature (initialization value).
   * \param[in] temperatureVe - Value of the flow temperature_ve (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of conserved variables.
   * \param[in] valNPrimVar - Number of primitive variables.
   * \param[in] val_nPrimVargrad - Number of primitive gradient variables.
   * \param[in] config - Definition of the particular problem.
   */
  CNEMONSVariable(su2double valDensity, const su2double *massfrac, const su2double *valMach,
                  su2double temperature, su2double temperatureVe, unsigned long npoint,
                  unsigned long valNDim, unsigned long valNVar, unsigned long valNPrimVar,
                  unsigned long valNPrimVarGrad, const CConfig *config, CNEMOGas *fluidmodel);

  /*!
   * \brief Get the primitive variables for all points.
   * \return Reference to primitives.
   */
  inline const MatrixType& GetPrimitive_Aux(void) const { return primitiveAux; }

  /*!
   * \brief Set all the primitive variables for compressible flows.
   */
  bool SetPrimVar(unsigned long iPoint, CFluidModel *fluidModel) final;

  /*!
   * \overload
   * \param[in] eddyVisc - Value of the eddy viscosity.
   */
  inline void SetEddyViscosity(unsigned long iPoint, su2double eddyVisc) override { primitive(iPoint,eddyViscIndex) = eddyVisc; }

  /*!
   * \brief Get the species diffusion coefficient.
   * \return Value of the species diffusion coefficient.
   */
  inline su2double* GetDiffusionCoeff(unsigned long iPoint) override { return diffusionCoeff[iPoint]; }

  /*!
   * \brief Get the species enthalpy.
   * \return Value of the species enthalpy.
   */
  inline su2double* GetEnthalpys(unsigned long iPoint) override { return enthalpys[iPoint]; }

  /*!
   * \brief Get the laminar viscosity of the flow.
   * \return Value of the laminar viscosity of the flow.
   */
  inline su2double GetLaminarViscosity(unsigned long iPoint) const override { return laminarViscosity(iPoint); }

  /*!
   * \brief Get the eddy viscosity of the flow.
   * \return The eddy viscosity of the flow.
   */
  inline su2double GetEddyViscosity(unsigned long iPoint) const override { return primitive(iPoint,eddyViscIndex); }

  /*!
   * \brief Get the thermal conductivity of the flow.
   * \return Value of the laminar viscosity of the flow.
   */
  inline su2double GetThermalConductivity(unsigned long iPoint) const override {return thermalCond(iPoint); }

  /*!
   * \brief Get the vib-el. thermal conductivity of the flow.
   * \return Value of the laminar viscosity of the flow.
   */
  inline su2double GetThermalConductivityVe(unsigned long iPoint) const override { return thermalCondVe(iPoint); }
};
