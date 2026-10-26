/*!
 * \file CfluidFlamelet.cpp
 * \brief Main subroutines of CFluidFlamelet class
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

#include <memory>
#include <string>
#include "../../include/fluid/CFluidFlamelet.hpp"
#include "../../../Common/include/containers/CLookUpTable.hpp"
#if defined(HAVE_MLPCPP)
#include "../../../subprojects/MLPCpp/include/CLookUp_ANN.hpp"
#define USE_MLPCPP
#endif

CFluidFlamelet::CFluidFlamelet(CConfig* config, su2double valuePressureOperating) : CFluidModel() {
  rank = SU2_MPI::GetRank();
  datadrivenFluidOptions = config->GetDataDrivenParsedOptions();
  flameletOptions = config->GetFlameletParsedOptions();

  kindDataDrivenMethod = datadrivenFluidOptions.interpAlgorithmType;

  /* -- number of auxiliary species transport equations, e.g. 1=CO, 2=NOx  --- */
  nUserScalars = flameletOptions.nUserScalars;
  nControlVars = flameletOptions.nControlVars;
  includeMixtureFraction = (nControlVars == 3);
  nScalars = flameletOptions.nScalars;

  if (rank == MASTER_NODE) {
    cout << "Number of scalars:           " << nScalars << endl;
    cout << "Number of user scalars:      " << nUserScalars << endl;
    cout << "Number of control variables: " << nControlVars << endl;
  }
  scalarsVector.resize(nScalars);

  tableScalarNames.resize(nScalars);
  for (auto iCV = 0u; iCV < nControlVars; iCV++)
    tableScalarNames[iCV] = flameletOptions.controllingVariableNames[iCV];

  /*--- auxiliary species transport equations---*/
  for (auto iAux = 0u; iAux < nUserScalars; iAux++) {
    tableScalarNames[nControlVars + iAux] = flameletOptions.userScalarNames[iAux];
  }

  controllingVariableNames.resize(nControlVars);
  for (auto iCV = 0u; iCV < nControlVars; iCV++)
    controllingVariableNames[iCV] = flameletOptions.controllingVariableNames[iCV];

  passiveSpecieNames.resize(nUserScalars);
  for (auto iAux = 0u; iAux < nUserScalars; iAux++)
    passiveSpecieNames[iAux] = flameletOptions.userScalarNames[iAux];

  switch (kindDataDrivenMethod) {
    case EnumDatadrivenMethod::LUT:
      if (rank == MASTER_NODE) {
        cout << "*****************************************" << endl;
        cout << "***   initializing the lookup table   ***" << endl;
        cout << "*****************************************" << endl;
      }
      lookUpTable = new CLookUpTable(datadrivenFluidOptions.datadrivenFilenames[0], tableScalarNames[I_PROGVAR],
                                       tableScalarNames[I_ENTH]);
      break;

    default:
      if (rank == MASTER_NODE) {
        cout << "***********************************************" << endl;
        cout << "*** initializing the multi-layer perceptron ***" << endl;
        cout << "***********************************************" << endl;
      }
#ifdef USE_MLPCPP
      lookupMlp = new MLPToolbox::CLookUp_ANN(datadrivenFluidOptions.nFilenames,
                                               datadrivenFluidOptions.datadrivenFilenames);
      if ((rank == MASTER_NODE)) lookupMlp->DisplayNetworkInfo();
#else
      SU2_MPI::Error("SU2 was not compiled with MLPCpp enabled (-Denable-mlpcpp=true).", CURRENT_FUNCTION);
#endif
      break;
  }

  pressure = valuePressureOperating;

  PreprocessLookUp(config);

  if (rank == MASTER_NODE) {
    cout << "Preferential diffusion: " << (preferentialDiffusion ? "Enabled" : "Disabled") << endl;
  }
}

CFluidFlamelet::~CFluidFlamelet() {
  if (kindDataDrivenMethod == EnumDatadrivenMethod::LUT) delete lookUpTable;
#ifdef USE_MLPCPP
  if (kindDataDrivenMethod == EnumDatadrivenMethod::MLP) {
    delete iomapTD;
    delete iomapSources;
    delete iomapLookUp;
    delete lookupMlp;
    if (preferentialDiffusion) delete iomapPD;
  }
#endif
}

void CFluidFlamelet::SetTDStateH(su2double valEnthalpy, const su2double* scalars) {
  /*--- For the fluid flamelet model, the enthalpy (and the temperature) are passive scalars.
  scalars contains the enthalpy as the second variable: scalars= (Progress_variable, enthalpy,...).
  Consequently, the energy equation is not solved when the fluid flamelet model is used; instead the energy equation for
  enthalpy is solved in the species flamelet solver, and the enthalpy solution is overwritten in the CIncEulerSolver.
  Likewise, The temperature is retrieved from the look up table. Then, the thermodynamics state is fully determined with
  the scalars. This is the reason why enthalpy (or temperature) can be passed in either SetTDSTtate_T or
  SetTDState_h without affecting the solution.---*/
  SetTDStateT(valEnthalpy, scalars);
}

void CFluidFlamelet::SetTDStateT(su2double valTemperature, const su2double* scalars) {
  for (auto iVar = 0u; iVar < nScalars; iVar++) scalarsVector[iVar] = scalars[iVar];

  /*--- Add all quantities and their names to the look up vectors. ---*/
  EvaluateDataSet(scalarsVector, FlameletLookupOps::THERMO, valVarsTD);

  enthalpy = scalarsVector[1];
  temperature = valVarsTD[LookupTd::TEMPERATURE];
  cp = valVarsTD[LookupTd::HEATCAPACITY];
  mu = valVarsTD[LookupTd::VISCOSITY];
  kt = valVarsTD[LookupTd::CONDUCTIVITY];
  massDiffusivity = valVarsTD[LookupTd::DIFFUSIONCOEFFICIENT];
  switch (densityModel) {
    case IncDensitymodel::FLAMELET:
      density = valVarsTD[LookupTd::MOLARWEIGHT];
      molarWeight = pressure / (density * UNIVERSAL_GAS_CONSTANT * temperature);
      break;
    case IncDensitymodel::VARIABLE:
      molarWeight = valVarsTD[LookupTd::MOLARWEIGHT];
      density = (molarWeight / 1000) * pressure / (UNIVERSAL_GAS_CONSTANT * temperature);
      break;
    default:
      break;
  }
  /*--- Compute Cv from Cp and molar weight of the mixture (ideal gas). ---*/
  cv = cp - UNIVERSAL_GAS_CONSTANT / molarWeight;
}

void CFluidFlamelet::PreprocessLookUp(CConfig* config) {
  densityModel = config->GetKindDensityModel();
  /*--- Thermodynamic state variables and names. ---*/
  varnamesTD.resize(LookupTd::SIZE);
  valVarsTD.resize(LookupTd::SIZE);

  /*--- The string in varnames_TD as it appears in the LUT file. ---*/
  varnamesTD[LookupTd::TEMPERATURE] = "Temperature";
  varnamesTD[LookupTd::HEATCAPACITY] = "Cp";
  varnamesTD[LookupTd::VISCOSITY] = "ViscosityDyn";
  varnamesTD[LookupTd::CONDUCTIVITY] = "Conductivity";
  varnamesTD[LookupTd::DIFFUSIONCOEFFICIENT] = "DiffusionCoefficient";

  /*--- In case of FLAMELET density model, the density is directly interpolated from the manifold.---*/
  switch (densityModel) {
    case IncDensitymodel::FLAMELET:
      varnamesTD[LookupTd::MOLARWEIGHT] = "Density";
      break;
    case IncDensitymodel::VARIABLE:
      varnamesTD[LookupTd::MOLARWEIGHT] = "MolarWeightMix";
      break;
    default:
      break;
  }
  /*--- Scalar source term variables and names. ---*/
  size_t nSources = nControlVars + 2 * nUserScalars;
  varnamesSources.resize(nSources);
  valVarsSources.resize(nSources);
  for (auto iCV = 0u; iCV < nControlVars; iCV++) varnamesSources[iCV] = flameletOptions.cvSourceNames[iCV];
  /*--- No source term for enthalpy ---*/

  /*--- For the auxiliary equations, we use a positive (production) and a negative (consumption) term:
        S_tot = S_PROD + S_CONS * Y ---*/

  for (size_t iAux = 0; iAux < nUserScalars; iAux++) {
    /*--- Order of the source terms: S_prod_1, S_cons_1, S_prod_2, S_cons_2, ...---*/
    varnamesSources[nControlVars + 2 * iAux] = flameletOptions.userSourceNames[2 * iAux];
    varnamesSources[nControlVars + 2 * iAux + 1] = flameletOptions.userSourceNames[2 * iAux + 1];
  }

  /*--- Passive look-up terms ---*/
  size_t valNLookups = flameletOptions.nLookups;
  if (valNLookups == 0) {
    varnamesLookUp.resize(1);
    valVarsLookUp.resize(1);
    varnamesLookUp[0] = "NULL";
  } else {
    varnamesLookUp.resize(valNLookups);
    valVarsLookUp.resize(valNLookups);
    for (auto iLookup = 0u; iLookup < valNLookups; iLookup++)
      varnamesLookUp[iLookup] = flameletOptions.lookupNames[iLookup];
  }

  /*--- Preferential diffusion scalars ---*/
  varnamesPD.resize(FlameletPrefDiffScalars::N_BETA_TERMS);
  valVarsPD.resize(FlameletPrefDiffScalars::N_BETA_TERMS);

  varnamesPD[FlameletPrefDiffScalars::I_BETA_PROGVAR] = "Beta_ProgVar";
  varnamesPD[FlameletPrefDiffScalars::I_BETA_ENTH_THERMAL] = "Beta_Enth_Thermal";
  varnamesPD[FlameletPrefDiffScalars::I_BETA_ENTH] = "Beta_Enth";
  varnamesPD[FlameletPrefDiffScalars::I_BETA_MIXFRAC] = "Beta_MixFrac";

  valVarsPD[FlameletPrefDiffScalars::I_BETA_PROGVAR] = betaProgvar;
  valVarsPD[FlameletPrefDiffScalars::I_BETA_ENTH_THERMAL] = betaEnthThermal;
  valVarsPD[FlameletPrefDiffScalars::I_BETA_ENTH] = betaEnth;
  valVarsPD[FlameletPrefDiffScalars::I_BETA_MIXFRAC] = betaMixfrac;

  preferentialDiffusion = flameletOptions.preferentialDiffusion;

  if (!preferentialDiffusion && flameletOptions.preferentialDiffusion)
    SU2_MPI::Error("Preferential diffusion scalars not included in flamelet manifold.", CURRENT_FUNCTION);

  if (kindDataDrivenMethod == EnumDatadrivenMethod::MLP) {
#ifdef USE_MLPCPP
    iomapTD = new MLPToolbox::CIOMap(controllingVariableNames, varnamesTD);
    iomapSources = new MLPToolbox::CIOMap(controllingVariableNames, varnamesSources);
    iomapLookUp = new MLPToolbox::CIOMap(controllingVariableNames, varnamesLookUp);
    lookupMlp->PairVariableswithMLPs(*iomapTD);
    lookupMlp->PairVariableswithMLPs(*iomapSources);
    if (valNLookups > 1)
      lookupMlp->PairVariableswithMLPs(*iomapLookUp);
    if (preferentialDiffusion) {
      iomapPD = new MLPToolbox::CIOMap(controllingVariableNames, varnamesPD);
      lookupMlp->PairVariableswithMLPs(*iomapPD);
    }
#endif
  } else {
    for (auto iVar = 0u; iVar < varnamesTD.size(); iVar++) {
      lutIdxTD.push_back(lookUpTable->GetIndexOfVar(varnamesTD[iVar]));
    }
    for (auto iVar = 0u; iVar < varnamesSources.size(); iVar++) {
      unsigned long lutIdx;
      if (NoSource(varnamesSources[iVar])) {
        lutIdx = lookUpTable->GetNullIndex();
      } else {
        lutIdx = lookUpTable->GetIndexOfVar(varnamesSources[iVar]);
      }
      lutIdxSources.push_back(lutIdx);
    }
    for (auto iVar = 0u; iVar < varnamesLookUp.size(); iVar++) {
      unsigned long lutIdx;
      if (NoSource(varnamesLookUp[iVar]))
        lutIdx = lookUpTable->GetNullIndex();
      else
        lutIdx = lookUpTable->GetIndexOfVar(varnamesLookUp[iVar]);
      lutIdxLookUp.push_back(lutIdx);
    }
    if (preferentialDiffusion) {
      for (auto iVar = 0u; iVar < varnamesPD.size(); iVar++) {
        lutIdxPD.push_back(lookUpTable->GetIndexOfVar(varnamesPD[iVar]));
      }
    }
  }
}

unsigned long CFluidFlamelet::EvaluateDataSet(const vector<su2double>& inputScalar, unsigned short lookupType,
                                              vector<su2double>& outputRefs) {
  AD::StartPreacc();
  for (auto iVar = 0u; iVar < inputScalar.size(); iVar++) AD::SetPreaccIn(inputScalar[iVar]);

  su2double valEnth = inputScalar[I_ENTH];
  su2double valProg = inputScalar[I_PROGVAR];
  su2double valMixfrac = includeMixtureFraction ? inputScalar[I_MIXFRAC] : 0.0;
  vector<su2double> valVars;
  vector<su2double*> refsVars;
  vector<unsigned long> lutIdx;
  switch (lookupType) {
    case FlameletLookupOps::THERMO:
      lutIdx = lutIdxTD;
#ifdef USE_MLPCPP
      iomapCurrent = iomapTD;
#endif
      break;
    case FlameletLookupOps::PREFDIF:
      lutIdx = lutIdxPD;
#ifdef USE_MLPCPP
      iomapCurrent = iomapPD;
#endif
      break;
    case FlameletLookupOps::SOURCES:
      lutIdx = lutIdxSources;
#ifdef USE_MLPCPP
      iomapCurrent = iomapSources;
#endif
      break;
    case FlameletLookupOps::LOOKUP:
      lutIdx = lutIdxLookUp;
#ifdef USE_MLPCPP
      iomapCurrent = iomapLookUp;
#endif
      break;
    default:
      break;
  }

  /*--- Add all quantities and their names to the look up vectors. ---*/
  bool inside{true};
  switch (kindDataDrivenMethod) {
    case EnumDatadrivenMethod::LUT:
      if (outputRefs.size() != lutIdx.size())
        SU2_MPI::Error(string("Output vector size incompatible with manifold lookup operation."), CURRENT_FUNCTION);
      if (includeMixtureFraction) {
        inside = lookUpTable->LookUpXYZ(lutIdx, outputRefs, valProg, valEnth, valMixfrac);
      } else {
        inside = lookUpTable->LookUpXY(lutIdx, outputRefs, valProg, valEnth);
      }
      break;
    case EnumDatadrivenMethod::MLP:
      refsVars.resize(outputRefs.size());
      for (auto iVar = 0u; iVar < outputRefs.size(); iVar++) refsVars[iVar] = &outputRefs[iVar];
#ifdef USE_MLPCPP
      inside=lookupMlp->Predict(*iomapCurrent, inputScalar, refsVars);
#endif
      break;
    default:
      break;
  }
  if (inside) extrapolation = 0;
      else extrapolation = 1;
  for (auto iVar = 0u; iVar < outputRefs.size(); iVar++) AD::SetPreaccOut(outputRefs[iVar]);
  AD::EndPreacc();
  return extrapolation;
}
