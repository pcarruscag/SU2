/*!
 * \file CFluidFlamelet.hpp
 * \brief  Defines the flamelet fluid model
 * \author D. Mayer, T. Economon, N. Beishuizen, E. Bunschoten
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

#include "../../Common/include/containers/CLookUpTable.hpp"
#if defined(HAVE_MLPCPP)
#define MLP_CUSTOM_TYPE su2double
#include "../../../subprojects/MLPCpp/include/CLookUp_ANN.hpp"
#define USE_MLPCPP
#endif
#include "CFluidModel.hpp"

class CFluidFlamelet final : public CFluidModel {
 private:
  DataDrivenFluidParsedOptions datadrivenFluidOptions;
  FluidFlameletParsedOptions flameletOptions;

  EnumDatadrivenMethod kindDataDrivenMethod =
      EnumDatadrivenMethod::LUT; /*!< \brief Interpolation method for data set evaluation. */

  enum LookupTd { TEMPERATURE, HEATCAPACITY, VISCOSITY, CONDUCTIVITY, DIFFUSIONCOEFFICIENT, MOLARWEIGHT, SIZE };

  su2double betaProgvar, betaEnthThermal, betaEnth, betaMixfrac;
  int rank;

  bool includeMixtureFraction = false, /*!< \brief include mixture fraction in controlling variables. */
       preferentialDiffusion = false;     /*!< \brief use preferential diffusion physics. */

  unsigned short nScalars, nLookups, nUserScalars, /*!< \brief number of passive reactant species. */
      nControlVars;                                  /*!< \brief number of controlling variables. */

  unsigned long extrapolation;

  IncDensitymodel densityModel;
  vector<string> controllingVariableNames, passiveSpecieNames;
  vector<string> tableScalarNames; /*!< \brief vector to store names of scalar variables.   */

  su2double massDiffusivity, /*!< \brief local mass diffusivity of the mixture */
      molarWeight;           /*!< \brief local molar weight of the mixture */

  CLookUpTable* lookUpTable;

  vector<unsigned long> lutIdxTD,
                        lutIdxSources,
                        lutIdxLookUp,
                        lutIdxPD;

  /*--- Class variables for the multi-layer perceptron method ---*/
#ifdef USE_MLPCPP
  size_t nBetas;
  MLPToolbox::CLookUp_ANN* lookupMlp; /*!< \brief Multi-layer perceptron collection. */
  MLPToolbox::CIOMap* iomapTD;        /*!< \brief Input-output map for thermochemical properties. */
  MLPToolbox::CIOMap* iomapPD;        /*!< \brief Input-output map for the preferential diffusion scalars. */
  MLPToolbox::CIOMap* iomapSources;   /*!< \brief Input-output map for species source terms. */
  MLPToolbox::CIOMap* iomapLookUp;    /*!< \brief Input-output map for passive look-up terms. */
  MLPToolbox::CIOMap* iomapCurrent;
#endif

  vector<su2double> scalarsVector;

  vector<string> varnamesTD, /*!< \brief Lookup names for thermodynamic state variables. */
      varnamesSources,       /*!< \brief Lookup names for source terms. */
      varnamesLookUp,        /*!< \brief Lookup names for passive look-up terms. */
      varnamesPD;            /*!< \brief Lookup names for preferential diffusion scalars. */

  vector<su2double> valVarsTD, /*!< \brief References to thermodynamic state variables. */
      valVarsSources,          /*!< \brief References to source terms. */
      valVarsLookUp,           /*!< \brief References passive look-up terms. */
      valVarsPD;               /*!< \brief References to preferential diffusion scalars. */

  void PreprocessLookUp(CConfig* config);

  /*! \brief
   * Returns true if the string is null or zero (ignores case).
   */
  inline bool NoSource(const std::string& nameVar) const {
    if (nameVar.compare("NULL") == 0 || nameVar.compare("Null") == 0 || nameVar.compare("null") == 0 ||
        nameVar.compare("ZERO") == 0 || nameVar.compare("Zero") == 0 || nameVar.compare("zero") == 0) {
      return true;
    } else {
      return false;
    }
  }
 public:
  CFluidFlamelet(CConfig* config, su2double valuePressureOperating);

  ~CFluidFlamelet() override;

  /*!
   * \brief Set the thermodynamic state.
   * \param[in] valTemperature - temperature
   * \param[in] scalars - pointer to species mass fractions
   */
  void SetTDStateT(su2double valTemperature, const su2double* scalars = nullptr) override;

  /*!
   * \brief Set the thermodynamic state.
   * \param[in] valEnthalpy - enthalpy
   * \param[in] scalars - pointer to species mass fractions
   */
  void SetTDStateH(su2double valEnthalpy, const su2double* scalars = nullptr) override;

  /*!
   * \brief Evaluate data-set for flamelet simulations.
   * \param[in] inputScalar - controlling variables used to interpolate manifold.
   * \param[in] lookupType - look-up operation to be performed (FLAMELET_LOOKUP_OPS)
   * \param[in] outputRefs - output variables where interpolated results are stored.
   * \param[out] Extrapolation - query data is within manifold bounds (0) or out of bounds (1).
   */
  unsigned long EvaluateDataSet(const vector<su2double>& inputScalar, unsigned short lookupType,
                                       vector<su2double>& outputRefs) override;

  /*!
   * \brief Check for out-of-bounds condition for data set interpolation.
   * \return - within bounds (0) or out of bounds (1).
   */
  unsigned long GetExtrapolation() const override { return extrapolation; }

  /*!
   * \brief Get the mass diffusivity of the species.
   * \param[in] iVar - index to the species
   * \param[out] mass_diffusivity - value of the mass diffusivity
   */
  inline su2double GetMassDiffusivity(int iVar) override { return massDiffusivity; }

  /*!
   * \brief Get the thermal conductivity of the species.
   * \param[in] iVar - index to the species
   * \param[out] Kt - value of the thermal conductivity
   */
  inline su2double GetThermalConductivity() override { return kt; }

  /*!
   * \brief Get the laminar viscosity of the species.
   * \param[in] iVar - index to the species
   * \param[out] Mu - value of the laminar viscosity
   */
  inline su2double GetLaminarViscosity() override { return mu; }

  /*!
   * \brief Preferential diffusion as relevant phenomenon in flamelet simulations.
   * \return Inclusion of preferential diffusion model.
   */
  inline bool GetPreferentialDiffusion() const override { return preferentialDiffusion; }
};
