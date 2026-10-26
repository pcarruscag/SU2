/*!
 * \file CFluidModel.hpp
 * \brief Defines the main fluid model class for thermophysical properties.
 * \author S. Vitale, G. Gori, M. Pini, A. Guardone, P. Colonna, T. Economon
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

#include <cmath>
#include <memory>

#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/basic_types/datatype_structure.hpp"
#include "CConductivityModel.hpp"
#include "CViscosityModel.hpp"
#include "CDiffusivityModel.hpp"

using namespace std;

class CLookUpTable;
/*!
 * \class CFluidModel
 * \brief Main class for defining the Thermo-Physical Model
 * \author: S.Vitale, G.Gori, M.Pini, T. Economon
 */
class CFluidModel {
 protected:
  su2double staticEnergy{0.0};     /*!< \brief Internal Energy. */
  su2double enthalpy{0.0};         /*!<*\brief Enthalpy. */
  su2double entropy{0.0};          /*!< \brief Entropy. */
  su2double density{0.0};          /*!< \brief Density. */
  su2double pressure{0.0};         /*!< \brief Pressure. */
  su2double soundSpeed2{0.0};      /*!< \brief SpeedSound. */
  su2double temperature{0.0};      /*!< \brief Temperature. */
  su2double dPdrhoE{0.0};         /*!< \brief DpDd_e. */
  su2double dPdeRho{0.0};         /*!< \brief DpDe_d. */
  su2double dTdrhoE{0.0};         /*!< \brief DTDd_e. */
  su2double dTdeRho{0.0};         /*!< \brief DTDe_d. */
  su2double dhdrhoP{0.0};         /*!< \brief DhDrho_p. */
  su2double dhdPRho{0.0};         /*!< \brief DhDp_rho. */
  su2double dsdrhoP{0.0};         /*!< \brief DsDrho_p. */
  su2double dsdPRho{0.0};         /*!< \brief DsDp_rho. */
  su2double cp{0.0};               /*!< \brief Specific Heat Capacity at constant pressure. */
  su2double cv{0.0};               /*!< \brief Specific Heat Capacity at constant volume. */
  su2double mu{0.0};               /*!< \brief Laminar viscosity. */
  su2double muTurb{0.0};          /*!< \brief Eddy viscosity provided by a turbulence model. */
  su2double dmudrhoT{0.0};        /*!< \brief Partial derivative of viscosity w.r.t. density. */
  su2double dmudTRho{0.0};        /*!< \brief Partial derivative of viscosity w.r.t. temperature. */
  su2double kt{0.0};               /*!< \brief Thermal conductivity. */
  su2double dktdrhoT{0.0};        /*!< \brief Partial derivative of conductivity w.r.t. density. */
  su2double dktdTRho{0.0};        /*!< \brief Partial derivative of conductivity w.r.t. temperature. */
  su2double massDiffusivity{0.0}; /*!< \brief Mass Diffusivity */

  unique_ptr<CViscosityModel> laminarViscosityModel;       /*!< \brief Laminar Viscosity Model */
  unique_ptr<CConductivityModel> thermalConductivityModel; /*!< \brief Thermal Conductivity Model */
  unique_ptr<CDiffusivityModel> massDiffusivityModel;      /*!< \brief Mass Diffusivity Model */

  /*!
   * \brief Instantiate the right type of viscosity model based on config.
   */
  static unique_ptr<CViscosityModel> MakeLaminarViscosityModel(const CConfig* config, unsigned short iSpecies);

  /*!
   * \brief Instantiate the right type of conductivity model based on config.
   */
  static unique_ptr<CConductivityModel> MakeThermalConductivityModel(const CConfig* config, unsigned short iSpecies);

  /*!
   * \brief Instantiate the right type of mass diffusivity model based on config.
   */
  static unique_ptr<CDiffusivityModel> MakeMassDiffusivityModel(const CConfig* config, unsigned short iSpecies);

 public:
  virtual ~CFluidModel() {}

  /*!
   * \brief Get fluid pressure.
   */
  su2double GetPressure() const { return pressure; }

  /*!
   * \brief Get fluid temperature.
   */
  su2double GetTemperature() const { return temperature; }

  /*!
   * \brief Get fluid entropy.
   */
  su2double GetEntropy() const { return entropy; }

  /*!
   * \brief Get fluid internal energy.
   */
  su2double GetStaticEnergy() const { return staticEnergy; }

  /*!
   * \brief Get fluid enthalpy.
   */
  su2double GetEnthalpy() const { return enthalpy; }

  /*!
   * \brief Get fluid density.
   */
  su2double GetDensity() const { return density; }

  /*!
   * \brief Get fluid speed of sound.
   */
  su2double GetSoundSpeed() const { return sqrt(soundSpeed2); }

  /*!
   * \brief Get fluid speed of sound squared.
   */
  su2double GetSoundSpeed2() const { return soundSpeed2; }

  /*!
   * \brief Get fluid specific heat at constant pressure.
   */
  su2double GetCp() const { return cp; }

  /*!
   * \brief Get fluid specific heat at constant volume.
   */
  su2double GetCv() const { return cv; }

  /*!
   * \brief Flamelet LUT - Get the number of transported scalars.
   */
  virtual inline unsigned short GetNScalars() const { return 0; }

  /*!
   * \brief Evaluate data-set for flamelet or data-driven fluid simulations.
   * \param[in] inputScalar - data manifold query data.
   * \param[in] lookupType - look-up operation to be performed.
   * \param[in] outputRefs - output variables where interpolated results are stored.
   * \param[out] Extrapolation - query data is within manifold bounds (0) or out of bounds (1).
   */
  virtual unsigned long EvaluateDataSet(const vector<su2double>& inputScalar, unsigned short lookupType,
                                        vector<su2double>& outputRefs) {
    return 0;
  }

  /*!
   * \brief Get fluid dynamic viscosity.
   */
  inline virtual su2double GetLaminarViscosity() {
    laminarViscosityModel->SetViscosity(temperature, density);
    mu = laminarViscosityModel->GetViscosity();
    dmudrhoT = laminarViscosityModel->GetdmudrhoT();
    dmudTRho = laminarViscosityModel->GetdmudTRho();
    return mu;
  }

  /*!
   * \brief Get fluid thermal conductivity.
   */
  inline virtual su2double GetThermalConductivity() {
    thermalConductivityModel->SetConductivity(temperature, density, mu, muTurb, cp, dmudrhoT, dmudTRho);
    kt = thermalConductivityModel->GetConductivity();
    dktdrhoT = thermalConductivityModel->GetdktdrhoT();
    dktdTRho = thermalConductivityModel->GetdktdTRho();
    return kt;
  }

  /*!
   * \brief Get fluid mass diffusivity.
   */
  inline virtual su2double GetMassDiffusivity(int iVar) {
    massDiffusivityModel->SetDiffusivity(density, mu, cp, kt);
    massDiffusivity = massDiffusivityModel->GetDiffusivity();
    return massDiffusivity;
  }

  /*!
   * \brief Compute chemical source term for species.
   */
  virtual void ComputeChemicalSourceTerm() {};

  /*!
   * \brief Get Chemical source term species.
   * \param[in] iVar - index of species.
   */
  inline virtual su2double GetChemicalSourceTerm(int iVar) { return 0.0; }

  /*!
   * \brief Get the derivative of the chemical source term of a species with respect to its own mass fraction.
   * \param[in] iVar - index of species.
   */
  inline virtual su2double GetChemicalSourceJacobian(int iVar) { return 0.0; }

  /*!
   * \brief Get Heat release due to combustion.
   */
  inline virtual su2double GetHeatRelease() { return 0.0; }

  /*!
   * \brief Whether the last temperature-from-enthalpy iteration failed, so the state is non-physical.
   */
  inline virtual bool GetTemperatureIterationFailed() const { return false; }

  /*!
   * \brief Get the enthalpy diffusivity terms for all species being solved.
   *
   * This function computes and retrieves the enthalpy diffusion terms required in the energy equation
   * for multicomponent flows.
   *
   * \param[in,out] enthalpyDiffusions - Array containing the enthalpy diffusion terms for all
   * species to be solved. The size of \p enthalpy_diffusions must be at least (n_species_mixture - 1),
   * corresponding to the number of species transport equations in the system.
   */
  virtual void GetEnthalpyDiffusivity(su2double* enthalpyDiffusions = nullptr) const {}

  /*!
   * \brief Get the gradient of enthalpy diffusivity terms for all species being solved.
   *
   * This function computes and retrieves the gradient of the enthalpy diffusion terms with respect to temperature.
   * These terms are required for implicit computations when solving the energy equation for multicomponent flows.
   *
   * \param[in,out] gradEnthalpyDiffusions - Array containing the gradient of enthalpy diffusion terms for all
   * species to be solved. The size of \p grad_enthalpy_diffusions must be at least (n_species_mixture - 1),
   * corresponding to the number of species transport equations in the system.
   */
  virtual void GetGradEnthalpyDiffusivity(su2double* gradEnthalpyDiffusions = nullptr) const {}

  /*!
   * \brief Get fluid pressure partial derivative.
   */
  su2double GetdPdrhoE() const { return dPdrhoE; }

  /*!
   * \brief Get fluid pressure partial derivative.
   */
  su2double GetdPdeRho() const { return dPdeRho; }

  /*!
   * \brief Get fluid temperature partial derivative.
   */
  su2double GetdTdrhoE() const { return dTdrhoE; }

  /*!
   * \brief Get fluid temperature partial derivative.
   */
  su2double GetdTdeRho() const { return dTdeRho; }

  /*!
   * \brief Get fluid enthalpy partial derivative.
   */
  su2double GetdhdrhoP() const { return dhdrhoP; }

  /*!
   * \brief Get fluid enthalpy partial derivative.
   */
  su2double GetdhdPRho() const { return dhdPRho; }

  /*!
   * \brief Get fluid entropy partial derivative.
   */
  su2double GetdsdrhoP() const { return dsdrhoP; }

  /*!
   * \brief Get fluid entropy partial derivative.
   */
  su2double GetdsdPRho() const { return dsdPRho; }

  /*!
   * \brief Get fluid dynamic viscosity partial derivative.
   */
  su2double GetdmudrhoT() { return laminarViscosityModel->GetdmudrhoT(); }

  /*!
   * \brief Get fluid dynamic viscosity partial derivative.
   */
  su2double GetdmudTRho() { return laminarViscosityModel->GetdmudTRho(); }

  /*!
   * \brief Get fluid thermal conductivity partial derivative.
   */
  su2double GetdktdrhoT() const { return dktdrhoT; }

  /*!
   * \brief Get fluid thermal conductivity partial derivative.
   */
  su2double GetdktdTRho() const { return dktdTRho; }

  /*!
   * \brief Set specific heat Cp model.
   */
  virtual void SetCpModel(const CConfig* config, su2double temperatureRef) {}

  /*!
   * \brief Set viscosity model.
   */
  virtual void SetLaminarViscosityModel(const CConfig* config);

  /*!
   * \brief Set thermal conductivity model.
   */
  virtual void SetThermalConductivityModel(const CConfig* config);

  /*!
   * \brief Set mass diffusivity model.
   */
  virtual void SetMassDiffusivityModel(const CConfig* config);

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("e, rho").
   * \param[in] rho - first thermodynamic variable.
   * \param[in] e - second thermodynamic variable.
   */
  virtual void SetTDStateRhoe(su2double rho, su2double e) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("PT").
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (T).
   */
  virtual void SetTDStatePT(su2double p, su2double t) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("Pv").
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (v).
   */
  virtual void SetTDStatePrho(su2double p, su2double rho) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("Pv").
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (v).
   *
   */
  virtual void SetEnergyPrho(su2double p, su2double rho) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("hs").
   * \param[in] th1 - first thermodynamic variable (h).
   * \param[in] th2 - second thermodynamic variable (s).
   *
   */
  virtual void SetTDStateHs(su2double h, su2double s) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("rhoT").
   * \param[in] th1 - first thermodynamic variable (rho).
   * \param[in] th2 - second thermodynamic variable (T).
   *
   */
  virtual void SetTDStateRhoT(su2double rho, su2double t) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("Pv").
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (s).
   */
  virtual void SetTDStatePs(su2double p, su2double s) {}

  /*!
   * \brief virtual member that would be different for each gas model implemented
   * \param[in] InputSpec - Input pair for FLP calls ("Pv").
   * \param[in] th1 - first thermodynamic variable (P).
   * \param[in] th2 - second thermodynamic variable (v).
   */
  virtual void ComputeDerivativeNRBCPrho(su2double p, su2double rho) {}

  /*!
   * \brief Virtual member.
   * \param[in] T - Temperature value at the point.
   */
  virtual void SetTDStateT(su2double valTemperature, const su2double* scalars = nullptr) {}

  /*!
   * \brief Virtual member.
   * \param[in] valEnthalpy - Enthalpy value at the point.
   * \param[in] scalars - Scalar mass fractions.
   */
  virtual void SetTDStateH(su2double valEnthalpy, const su2double* scalars = nullptr) {}

  /*!
   * \brief Virtual member. Initial temperature for the next iterative SetTDState_h call.
   * \param[in] valTemperature - Temperature guess, e.g. the previous value at the point.
   */
  virtual void SetTemperatureGuess(su2double valTemperature) {}

  /*!
   * \brief Set fluid eddy viscosity provided by a turbulence model needed for computing effective thermal conductivity.
   */
  void SetEddyViscosity(su2double valMuTurb) { muTurb = valMuTurb; }

  /*!
   * \brief Set the thermodynamic pressure of the incompressible fluid models.
   */
  void SetPressure(su2double valPressure) { pressure = valPressure; }

  /*!
   * \brief Get fluid model extrapolation instance
   * \return Query point lies outside fluid model data range.
   */
  virtual unsigned long GetExtrapolation() const { return 0; }

  /*!
   * \brief Get the state of the Preferential diffusion model for flamelet simulations.
   * \return True if preferential diffusion model is active, false otherwise.
   */
  virtual bool GetPreferentialDiffusion() const { return false; }

  /*!
   * \brief Get number of Newton solver iterations.
   * \return Newton solver iteration count at termination.
   */
  virtual unsigned long GetnIterNewton() { return 0; }
};
