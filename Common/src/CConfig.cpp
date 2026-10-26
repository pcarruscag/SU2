/*!
 * \file CConfig.cpp
 * \brief Main file for managing the config file
 * \author F. Palacios, T. Economon, B. Tracey, H. Kline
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

#define ENABLE_MAPS
#include <utility>
#include <limits>

#include "../include/CConfig.hpp"
#undef ENABLE_MAPS

#include "../include/fem/fem_gauss_jacobi_quadrature.hpp"
#include "../include/toolboxes/classes_multiple_integers.hpp"

#include "../include/basic_types/ad_structure.hpp"
#include "../include/toolboxes/printing_toolbox.hpp"
#include "../include/toolboxes/SwapBytes.hpp"

using namespace PrintingToolbox;

#ifdef PROFILE
#ifdef HAVE_MKL
#include "mkl.h"
#endif
#endif

map<CLong3T, int> gemmProfileMNK;  /*!< \brief Map, which maps the GEMM size to the index where
                                                 the data for this GEMM is stored in several vectors. */
vector<long> gemmProfileNCalls;    /*!< \brief Vector, which stores the number of calls to this
                                                 GEMM size. */
vector<double> gemmProfileTotTime; /*!< \brief Total time spent for this GEMM size. */
vector<double> gemmProfileMinTime; /*!< \brief Minimum time spent for this GEMM size. */
vector<double> gemmProfileMaxTime; /*!< \brief Maximum time spent for this GEMM size. */

CConfig::CConfig(char caseFilename[MAX_STRING_SIZE], Su2Component software, bool verbHigh) {
  /*--- Set the case name to the base config file name without extension ---*/

  caseName = PrintingToolbox::Split(string(caseFilename), '.')[0];

  baseConfig = true;

  /*--- Store MPI rank and size ---*/

  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();

  iZone = 0;
  nZone = 1;

  Init();

  /*--- Parsing the config file  ---*/

  SetConfigParsing(caseFilename);

  /*--- Set the default values for all of the options that weren't set ---*/

  SetDefault();

  /*--- Set number of zone ---*/

  SetnZone();

  /*--- Configuration file postprocessing ---*/

  SetPostprocessing(software, iZone, 0);

  /*--- Configuration file boundaries/markers setting ---*/

  SetMarkers(software);

  /*--- Configuration file output ---*/

  if ((rank == MASTER_NODE) && verbHigh) SetOutput(software, iZone);
}

CConfig::CConfig(istream& caseBuffer, Su2Component software, bool verbHigh) {
  baseConfig = true;

  iZone = 0;
  nZone = 1;

  Init();

  /*--- Parsing the config file  ---*/

  SetConfigParsing(caseBuffer);

  /*--- Set the default values for all of the options that weren't set ---*/

  SetDefault();

  /*--- Set number of zone ---*/

  SetnZone();

  /*--- Configuration file postprocessing ---*/

  SetPostprocessing(software, iZone, 0);

  /*--- Configuration file boundaries/markers setting ---*/

  SetMarkers(software);

  /*--- Configuration file output ---*/

  if ((rank == MASTER_NODE) && verbHigh) SetOutput(software, iZone);
}

CConfig::CConfig(CConfig* config, char caseFilename[MAX_STRING_SIZE], Su2Component software, unsigned short valIZone,
                 unsigned short valNZone, bool verbHigh) {
  caseName = config->GetCaseName();

  unsigned short valNDim;

  baseConfig = false;

  iZone = valIZone;
  nZone = valNZone;

  Init();

  /*--- Parsing the config file  ---*/

  SetConfigParsing(caseFilename);

  /*--- Set default options from base config ---*/

  SetDefaultFromConfig(config);

  /*--- Set the default values for all of the options that weren't set ---*/

  SetDefault();

  /*--- Get the dimension --- */

  valNDim = GetnDim(GetMeshFileName(), meshFileFormat);

  /*--- Configuration file postprocessing ---*/

  SetPostprocessing(software, valIZone, valNDim);

  /*--- Configuration file boundaries/markers setting ---*/

  SetMarkers(software);

  /*--- Configuration file output ---*/

  if ((rank == MASTER_NODE) && verbHigh) SetOutput(software, valIZone);

  multizoneProblem = config->GetMultizoneProblem();
}

CConfig::CConfig(char caseFilename[MAX_STRING_SIZE], Su2Component software) {
  /*--- Set the case name to the base config file name without extension ---*/

  caseName = PrintingToolbox::Split(string(caseFilename), '.')[0];

  baseConfig = true;

  nZone = 1;
  iZone = 0;

  Init();

  /*--- Parsing the config file  ---*/

  SetConfigParsing(caseFilename);

  /*--- Set the default values for all of the options that weren't set ---*/

  SetDefault();

  /*--- Set number of zones --- */

  SetnZone();

  /*--- Configuration file postprocessing ---*/

  SetPostprocessing(software, 0, 1);

  /*--- Configuration file boundaries/markers setting ---*/

  SetMarkers(software);

  /*--- Print the header --- */

  SetHeader(software);
}

CConfig::CConfig(char caseFilename[MAX_STRING_SIZE], CConfig* config) {
  /*--- Set the case name to the base config file name without extension ---*/

  caseName = PrintingToolbox::Split(string(caseFilename), '.')[0];

  baseConfig = true;

  bool runtimeFile = false;

  Init();

  /*--- Parsing the config file  ---*/

  runtimeFile = SetRunTimeParsing(caseFilename);

  /*--- Set the default values for all of the options that weren't set ---*/

  SetDefault();

  /*--- Update original config file ---*/

  if (runtimeFile) {
    if (OptionIsSet("TIME_ITER")) config->SetnTimeIter(nTimeIter);
  }
}

SU2_MPI::Comm CConfig::GetMPICommunicator() const { return su2Communicator; }

void CConfig::Init() {
  /*--- Store MPI rank and size ---*/

  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();

  /*--- Initialize pointers to Null---*/

  SetPointersNull();

  /*--- Reading config options  ---*/

  SetConfigOptions();
}

void CConfig::SetMPICommunicator(SU2_MPI::Comm communicator) { su2Communicator = communicator; }

void CConfig::AddDoubleOption(const string& name, su2double& optionField, su2double defaultValue) {
  // Check if the key is already in the map. If this fails, it is coder error
  // and not user error, so throw.
  assert(optionMap.find(name) == optionMap.end());

  // Add this option to the list of all the options
  allOptions.insert(pair<string, bool>(name, true));

  // Create the parser for a su2double option with a reference to the optionField and the desired
  // default value. This will take the string in the config file, convert it to a su2double, and
  // place that su2double in the memory location specified by the reference.
  COptionBase* val = new COptionDouble(name, optionField, defaultValue);

  // Create an association between the option name ("CFL") and the parser generated above.
  // During configuration, the parsing script will get the option name, and use this map
  // to find how to parse that option.
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddStringOption(const string& name, string& optionField, string defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionString(name, optionField, std::move(defaultValue));
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddIntegerOption(const string& name, int& optionField, int defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionInt(name, optionField, defaultValue);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddUnsignedLongOption(const string& name, unsigned long& optionField, unsigned long defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionULong(name, optionField, defaultValue);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddUnsignedShortOption(const string& name, unsigned short& optionField, unsigned short defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionUShort(name, optionField, defaultValue);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddLongOption(const string& name, long& optionField, long defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionLong(name, optionField, defaultValue);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddBoolOption(const string& name, bool& optionField, bool defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionBool(name, optionField, defaultValue);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

// enum types work differently than all of the others because there are a small number of valid
// string entries for the type. One must also provide a list of all the valid strings of that type.
template <class Tenum, class TField>
void CConfig::AddEnumOption(const string name, TField& optionField, const map<string, Tenum>& enumMap,
                            Tenum defaultValue) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionEnum<Tenum, TField>(name, enumMap, optionField, defaultValue);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

// input_size is the number of options read in from the config file
template <class Tenum, class TField>
void CConfig::AddEnumListOption(const string name, unsigned short& inputSize, TField*& optionField,
                                const map<string, Tenum>& enumMap) {
  inputSize = 0;
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionEnumList<Tenum, TField>(name, enumMap, optionField, inputSize);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddDoubleArrayOption(const string& name, const int size, const bool allowFewer, su2double* optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionArray<su2double>(name, size, allowFewer, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddUShortArrayOption(const string& name, const int size, const bool allowFewer,
                                   unsigned short* optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionArray<unsigned short>(name, size, allowFewer, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddDoubleListOption(const string& name, unsigned short& size, su2double*& optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionDoubleList(name, size, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddShortListOption(const string& name, unsigned short& size, short*& optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionShortList(name, size, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddUShortListOption(const string& name, unsigned short& size, unsigned short*& optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionUShortList(name, size, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddULongListOption(const string& name, unsigned short& size, unsigned long*& optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionULongList(name, size, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddULongArrayOption(const string& name, const int size, const bool allowFewer,
                                  unsigned long* optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionArray<unsigned long>(name, size, allowFewer, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddStringListOption(const string& name, unsigned short& numMarker, string*& optionField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionStringList(name, numMarker, optionField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddConvectOption(const string& name, unsigned short& spaceField, CENTERED& centeredField,
                               UPWIND& upwindField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionConvect(name, spaceField, centeredField, upwindField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddConvectFEMOption(const string& name, unsigned short& spaceField, unsigned short& femField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionFEMConvect(name, spaceField, femField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddMathProblemOption(const string& name, bool& valContinuousAdjoint, const bool& continuousAdjointDefault,
                                   bool& valDiscreteAdjoint, const bool& discreteAdjointDefault, bool& valRestartFlow,
                                   const bool& restartFlowDefault) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionMathProblem(name, valContinuousAdjoint, continuousAdjointDefault, valDiscreteAdjoint,
                                            discreteAdjointDefault, valRestartFlow, restartFlowDefault);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddDVParamOption(const string& name, unsigned short& nDVField, su2double**& valParamDV,
                               string*& valFfdTag, unsigned short*& valDesignVariable) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionDVParam(name, nDVField, valParamDV, valFfdTag, valDesignVariable);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddDVValueOption(const string& name, unsigned short*& nDVValueField, su2double**& valueDV,
                               unsigned short& nDVField, su2double**& valParamDV, unsigned short*& valDesignVariable) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionDVValue(name, nDVValueField, valueDV, nDVField, valParamDV, valDesignVariable);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddFFDDefOption(const string& name, unsigned short& nFFDField, su2double**& coordFFD,
                              string*& valFfdTag) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionFFDDef(name, nFFDField, coordFFD, valFfdTag);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddFFDDegreeOption(const string& name, unsigned short& nFFDField, unsigned short**& degreeFFD) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionFFDDegree(name, nFFDField, degreeFFD);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddStringDoubleListOption(const string& name, unsigned short& listSize, string*& stringField,
                                        su2double*& doubleField) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionStringValuesList<su2double>(name, listSize, stringField, doubleField);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddInletOption(const string& name, unsigned short& valNMarkerInlet, string*& valMarkerInlet,
                             su2double*& ttotal, su2double*& ptotal, su2double**& flowDir) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionInlet(name, valNMarkerInlet, valMarkerInlet, ttotal, ptotal, flowDir);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddInletSpeciesOption(const string& name, unsigned short& valNMarkerInletSpecies,
                                    string*& valMarkerInletSpecies, su2double**& valInletSpeciesVal,
                                    unsigned short& valNSpeciesPerInlet) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionStringValuesList<su2double*>(name, valNMarkerInletSpecies, valMarkerInletSpecies,
                                                             valInletSpeciesVal, valNSpeciesPerInlet);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddInletTurbOption(const string& name, unsigned short& valNMarkerInletTurb, string*& valMarkerInletTurb,
                                 su2double**& turbPropertiesVal, unsigned short& valNTurbProperties) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionStringValuesList<su2double*>(name, valNMarkerInletTurb, valMarkerInletTurb,
                                                             turbPropertiesVal, valNTurbProperties);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

template <class Tenum>
void CConfig::AddRiemannOption(const string name, unsigned short& valNMarkerRiemann, string*& valMarkerRiemann,
                               unsigned short*& optionField, const map<string, Tenum>& enumMap, su2double*& var1,
                               su2double*& var2, su2double**& flowDir) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val =
      new COptionRiemann<Tenum>(name, valNMarkerRiemann, valMarkerRiemann, optionField, enumMap, var1, var2, flowDir);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

template <class Tenum>
void CConfig::AddWallSpeciesOption(const string name, unsigned short& valNMarkerWallSpecies,
                                   string*& valMarkerWallSpecies, WallSpeciesType**& optionField,
                                   const map<string, Tenum>& enumMap, su2double**& value,
                                   unsigned short& valNSpeciesPerWall) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionWallSpecies<Tenum>(name, valNMarkerWallSpecies, valMarkerWallSpecies, optionField,
                                                   enumMap, value, valNSpeciesPerWall);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

template <class Tenum>
void CConfig::AddGilesOption(const string name, unsigned short& valNMarkerGiles, string*& valMarkerGiles,
                             unsigned short*& optionField, const map<string, Tenum>& enumMap, su2double*& var1,
                             su2double*& var2, su2double**& flowDir, su2double*& relaxfactor1,
                             su2double*& relaxfactor2) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionGiles<Tenum>(name, valNMarkerGiles, valMarkerGiles, optionField, enumMap, var1, var2,
                                             flowDir, relaxfactor1, relaxfactor2);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddExhaustOption(const string& name, unsigned short& nMarkerExhaust, string*& markerExhaust,
                               su2double*& ttotal, su2double*& ptotal) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionExhaust(name, nMarkerExhaust, markerExhaust, ttotal, ptotal);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddPeriodicOption(const string& name, unsigned short& valNMarkerPerBound, string*& valMarkerPerBound,
                                string*& valMarkerPerDonor, su2double**& rotCenter, su2double**& rotAngles,
                                su2double**& translation) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionPeriodic(name, valNMarkerPerBound, valMarkerPerBound, valMarkerPerDonor, rotCenter,
                                         rotAngles, translation);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddTurboPerfOption(const string& name, unsigned short& nMarkerTurboPerf, string*& valMarkerTurboBoundIn,
                                 string*& valMarkerTurboBoundOut, string*& valMarkerTurbomachinery) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionTurboPerformance(name, nMarkerTurboPerf, valMarkerTurboBoundIn, valMarkerTurboBoundOut,
                                                 valMarkerTurbomachinery);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddActDiskOption(const string& name, unsigned short& valNMarkerActDiskInlet,
                               unsigned short& valNMarkerActDiskOutlet, string*& valMarkerActDiskInlet,
                               string*& valMarkerActDiskOutlet, su2double**& valActDiskPressJump,
                               su2double**& valActDiskTempJump, su2double**& valActDiskOmega) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val =
      new COptionActDisk(name, valNMarkerActDiskInlet, valNMarkerActDiskOutlet, valMarkerActDiskInlet,
                         valMarkerActDiskOutlet, valActDiskPressJump, valActDiskTempJump, valActDiskOmega);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddActDiskBemOption(const string& name, unsigned short& nMarkerActDiskBemInlet,
                                  unsigned short& nMarkerActDiskBemOutlet, string*& markerActDiskBemInlet,
                                  string*& markerActDiskBemOutlet, su2double**& actDiskBemX, su2double**& actDiskBemY,
                                  su2double**& actDiskBemZ) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionActDisk(name, nMarkerActDiskBemInlet, nMarkerActDiskBemOutlet, markerActDiskBemInlet,
                                        markerActDiskBemOutlet, actDiskBemX, actDiskBemY, actDiskBemZ);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddWallFunctionOption(const string& name, unsigned short& listSize, string*& stringField,
                                    WallFunctions*& kindWF, unsigned short**& intInfoWF, su2double**& doubleInfoWF) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionWallFunction(name, listSize, stringField, kindWF, intInfoWF, doubleInfoWF);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

void CConfig::AddPythonOption(const string& name) {
  assert(optionMap.find(name) == optionMap.end());
  allOptions.insert(pair<string, bool>(name, true));
  COptionBase* val = new COptionPython(name);
  optionMap.insert(pair<string, COptionBase*>(name, val));
}

unsigned short CConfig::CheckOpenSU2BinFile(const string& meshFilename, bool readnDim) {
  /*--- Check if the mesh file can be opened for binary reading. ---*/
  FILE* meshFile = fopen(meshFilename.c_str(), "rb");
  if (!meshFile) SU2_MPI::Error("There is no geometry file called " + meshFilename, CURRENT_FUNCTION);

  /*--- Read the size of the connectivity type and determine whether
        or not byte swapping must be applied. The size of the connectivity
        type must be either 4 or 8. ---*/
  int sizeConnType;
  auto ret = fread(&sizeConnType, sizeof(int), 1, meshFile);
  if (ret != 1) SU2_MPI::Error("Error while reading the file " + meshFilename, CURRENT_FUNCTION);

  bool swapBytes = false;
  if ((sizeConnType != 4) && (sizeConnType != 8)) {
    SwapBytes((char*)&sizeConnType, sizeof(int), 1);
    swapBytes = true;
  }

  if ((sizeConnType != 4) && (sizeConnType != 8))
    SU2_MPI::Error("The file " + meshFilename + " is not a valid SU2 binary file", CURRENT_FUNCTION);

  /*--- Skip the number of zones and the zone ID,
        if the number of dimensions must be read. ---*/
  if (readnDim) {
    if (fseek(meshFile, 2 * sizeof(int), SEEK_CUR))
      SU2_MPI::Error("Failed to jump forward in the file" + meshFilename, CURRENT_FUNCTION);
  }

  /*--- Read the information to be returned. ---*/
  int info;
  ret = fread(&info, sizeof(int), 1, meshFile);
  if (ret != 1) SU2_MPI::Error("Error while reading the file " + meshFilename, CURRENT_FUNCTION);
  if (swapBytes) SwapBytes((char*)&info, sizeof(int), 1);

  fclose(meshFile);

  return (unsigned short)info;
}

unsigned short CConfig::GetnZone(const string& meshFilename, unsigned short format) {
  int nZone = 1; /* Default value if nothing is specified. */

  switch (format) {
    case EnumGrid::SU2: {
      /*--- Local variables for reading the SU2 file. ---*/
      string textLine;
      ifstream meshFile;

      /*--- Check if the mesh file can be opened for reading. ---*/
      meshFile.open(meshFilename.c_str(), ios::in);
      if (meshFile.fail()) SU2_MPI::Error("There is no geometry file called " + meshFilename, CURRENT_FUNCTION);

      /*--- Read the SU2 mesh file until the zone data is reached or
            when it can be decided that it is not present. ---*/
      while (getline(meshFile, textLine)) {
        /*--- Search for the "NZONE" keyword to see if there are multiple Zones ---*/
        if (textLine.find("NZONE=", 0) != string::npos) {
          textLine.erase(0, 6);
          nZone = atoi(textLine.c_str());
          break;
        }

        /*--- If one of the keywords IZONE, NELEM or NPOIN, NMARK is encountered,
              it can be assumed that the NZONE keyword is not present and the loop
              can be terminated. ---*/
        if (textLine.find("IZONE=", 0) != string::npos) break;
        if (textLine.find("NELEM=", 0) != string::npos) break;
        if (textLine.find("NPOIN=", 0) != string::npos) break;
        if (textLine.find("NMARK=", 0) != string::npos) break;
      }

      meshFile.close();
      break;
    }

    case EnumGrid::SU2_BIN: {
      /*--- Open and check the grid file and read the number of zones
            at the correct location. */
      nZone = CheckOpenSU2BinFile(meshFilename, false);
      break;
    }

    case EnumGrid::CGNS_GRID: {
#ifdef HAVE_CGNS

      /*--- Local variables which are needed when calling the CGNS mid-level API. ---*/

      int fn, nbases = 0, nzones = 0, fileType;
      int cellDim = 0, physDim = 0;
      char basename[CGNS_STRING_SIZE];

      /*--- Check whether the supplied file is truly a CGNS file. ---*/

      if (cg_is_cgns(meshFilename.c_str(), &fileType) != CG_OK) {
        SU2_MPI::Error(meshFilename + string(" was not found or is not a properly formatted CGNS file.\n") +
                           string("Note that SU2 expects unstructured CGNS files in ADF data format."),
                       CURRENT_FUNCTION);
      }

      /*--- Open the CGNS file for reading. The value of fn returned
       is the specific index number for this file and will be
       repeatedly used in the function calls. ---*/

      if (cg_open(meshFilename.c_str(), CG_MODE_READ, &fn)) cg_error_exit();

      /*--- Get the number of databases. This is the highest node
       in the CGNS heirarchy. ---*/

      if (cg_nbases(fn, &nbases)) cg_error_exit();

      /*--- Check if there is more than one database. Throw an
       error if there is because this reader can currently
       only handle one database. ---*/

      if (nbases > 1) {
        SU2_MPI::Error("CGNS reader currently incapable of handling more than 1 database.", CURRENT_FUNCTION);
      }

      /*--- Read the databases. Note that the indexing starts at 1. ---*/

      for (int i = 1; i <= nbases; i++) {
        if (cg_base_read(fn, i, basename, &cellDim, &physDim)) cg_error_exit();

        /*--- Get the number of zones for this base. ---*/

        if (cg_nzones(fn, i, &nzones)) cg_error_exit();
      }

      /*--- Close the CGNS file. ---*/

      if (cg_close(fn)) cg_error_exit();

      /*--- Set the number of zones as read from the CGNS file ---*/

      nZone = nzones;

#else
      SU2_MPI::Error(string(" SU2 built without CGNS support. \n") + string(" To use CGNS, build SU2 accordingly."),
                     CURRENT_FUNCTION);
#endif

      break;
    }
    case EnumGrid::RECTANGLE: {
      nZone = 1;
      break;
    }
    case EnumGrid::BOX: {
      nZone = 1;
      break;
    }
  }

  return (unsigned short)nZone;
}

unsigned short CConfig::GetnDim(const string& meshFilename, unsigned short format) {
  int nDim = -1;

  switch (format) {
    case EnumGrid::SU2: {
      /*--- Local variables for reading the SU2 file. ---*/
      string textLine;
      ifstream meshFile;

      /*--- Open grid file ---*/
      meshFile.open(meshFilename.c_str(), ios::in);
      if (meshFile.fail()) {
        SU2_MPI::Error("The SU2 mesh file named " + meshFilename + " was not found.", CURRENT_FUNCTION);
      }

      /*--- Read the SU2 mesh file until the dimension data is reached
            or when it can be decided that it is not present. ---*/
      while (getline(meshFile, textLine)) {
        /*--- Search for the "NDIME" keyword to determine the number
              of dimensions.  ---*/
        if (textLine.find("NDIME=", 0) != string::npos) {
          textLine.erase(0, 6);
          nDim = atoi(textLine.c_str());
          break;
        }

        /*--- If one of the keywords NELEM or NPOIN, NMARK is encountered,
              it can be assumed that the NZONE keyword is not present and
              the loop can be terminated. ---*/
        if (textLine.find("NELEM=", 0) != string::npos) break;
        if (textLine.find("NPOIN=", 0) != string::npos) break;
        if (textLine.find("NMARK=", 0) != string::npos) break;
      }

      meshFile.close();

      /*--- Throw an error if the dimension was not found. ---*/
      if (nDim == -1) {
        SU2_MPI::Error(
            meshFilename + " is not an SU2 mesh file or has the wrong format \n ('NDIME=' not found). Please check.",
            CURRENT_FUNCTION);
      }

      break;
    }

    case EnumGrid::SU2_BIN: {
      /*--- Open and check the grid file and read the number of dimensions
            at the correct location. */
      nDim = CheckOpenSU2BinFile(meshFilename, true);
      break;
    }

    case EnumGrid::CGNS_GRID: {
#ifdef HAVE_CGNS

      /*--- Local variables which are needed when calling the CGNS mid-level API. ---*/
      int fn, nbases, fileType;
      int cellDim, physDim;
      char basename[CGNS_STRING_SIZE];

      /*--- Check whether the supplied file is truly a CGNS file. ---*/
      if (cg_is_cgns(meshFilename.c_str(), &fileType) != CG_OK) {
        SU2_MPI::Error(meshFilename + string(" was not found or is not a properly formatted CGNS file.\n") +
                           string("Note that SU2 expects unstructured CGNS files in ADF data format."),
                       CURRENT_FUNCTION);
      }

      /*--- Open the CGNS file for reading. The value of fn returned
            is the specific index number for this file and will be
            repeatedly used in the function calls. ---*/
      if (cg_open(meshFilename.c_str(), CG_MODE_READ, &fn) != CG_OK) cg_error_exit();

      /*--- Get the number of databases. This is the highest node
            in the CGNS heirarchy. ---*/
      if (cg_nbases(fn, &nbases) != CG_OK) cg_error_exit();

      /*--- Check if there is more than one database. Throw an
            error if there is because this reader can currently
            only handle one database. ---*/
      if (nbases > 1)
        SU2_MPI::Error("CGNS reader currently incapable of handling more than 1 database.", CURRENT_FUNCTION);

      /*--- Read the database. Note that the indexing starts at 1.
            Afterwards close the file again. ---*/
      if (cg_base_read(fn, 1, basename, &cellDim, &physDim) != CG_OK) cg_error_exit();
      if (cg_close(fn) != CG_OK) cg_error_exit();

      /*--- Set the problem dimension as read from the CGNS file ---*/
      nDim = cellDim;

#else
      SU2_MPI::Error(string(" SU2 built without CGNS support. \n") + string(" To use CGNS, build SU2 accordingly."),
                     CURRENT_FUNCTION);
#endif

      break;
    }
    case EnumGrid::RECTANGLE: {
      nDim = 2;
      break;
    }
    case EnumGrid::BOX: {
      nDim = 3;
      break;
    }
  }

  /*--- After reading the mesh, assert that the dimension is equal to 2 or 3. ---*/
  assert((nDim == 2) || (nDim == 3));

  return (unsigned short)nDim;
}

void CConfig::SetPointersNull() {
  markerCfgFileGeoEval = nullptr;
  markerAllGeoEval = nullptr;
  markerCfgFileMonitoring = nullptr;
  markerAllMonitoring = nullptr;
  markerCfgFileDesigning = nullptr;
  markerAllDesigning = nullptr;
  markerCfgFilePlotting = nullptr;
  markerAllPlotting = nullptr;
  markerCfgFileAnalyze = nullptr;
  markerAllAnalyze = nullptr;
  markerCfgFileDV = nullptr;
  markerAllDV = nullptr;
  markerCfgFileMoving = nullptr;
  markerAllMoving = nullptr;
  markerCfgFilePerBound = nullptr;
  markerAllPerBound = nullptr;
  markerPerBound = nullptr;
  markerCfgFileTurbomachinery = nullptr;
  markerAllTurbomachinery = nullptr;
  markerCfgFileTurbomachineryFlag = nullptr;
  markerAllTurbomachineryFlag = nullptr;
  markerCfgFileMixingPlaneInterface = nullptr;
  markerAllMixingPlaneInterface = nullptr;
  markerCfgFileZoneInterface = nullptr;
  markerCfgFileDeformMesh = nullptr;
  markerAllDeformMesh = nullptr;
  markerCfgFileDeformMeshSymPlane = nullptr;
  markerAllDeformMeshSymPlane = nullptr;
  markerCfgFileDeformMeshInternal = nullptr;
  markerAllDeformMeshInternal = nullptr;
  markerCfgFileFluidLoad = nullptr;
  markerAllFluidLoad = nullptr;
  markerCfgFileSobolevBC = nullptr;
  markerAllSobolevBC = nullptr;

  markerCfgFileTurbomachinery = nullptr;
  markerAllTurbomachinery = nullptr;
  markerCfgFileTurbomachineryFlag = nullptr;
  markerAllTurbomachineryFlag = nullptr;
  markerCfgFileMixingPlaneInterface = nullptr;
  markerAllMixingPlaneInterface = nullptr;

  markerCfgFilePyCustom = nullptr;
  markerAllPyCustom = nullptr;

  markerDV = nullptr;
  markerMoving = nullptr;
  markerMonitoring = nullptr;
  markerDesigning = nullptr;
  markerGeoEval = nullptr;
  markerPlotting = nullptr;
  markerAnalyze = nullptr;
  markerPyCustom = nullptr;
  markerWallFunctions = nullptr;
  markerCfgFileKindBC = nullptr;
  markerAllKindBC = nullptr;
  markerSobolevBC = nullptr;
  markerStrongBC = nullptr;
  markerCreateCopy = nullptr;

  kindWallFunctions = nullptr;
  intInfoWallFunctions = nullptr;
  doubleInfoWallFunctions = nullptr;

  configFilenames = nullptr;

  /*--- Marker Pointers ---*/

  markerEuler = nullptr;
  markerFarField = nullptr;
  markerCustom = nullptr;
  markerSymWall = nullptr;
  markerPerBound = nullptr;
  markerPerDonor = nullptr;
  markerNearFieldBound = nullptr;
  markerInletTurb = nullptr;
  markerDeformMesh = nullptr;
  markerDeformMeshSymPlane = nullptr;
  markerDeformMeshInternal = nullptr;
  markerFluidLoad = nullptr;
  markerInlet = nullptr;
  markerOutlet = nullptr;
  markerInletSpecies = nullptr;
  markerSupersonicInlet = nullptr;
  markerSupersonicOutlet = nullptr;
  markerSmoluchowskiMaxwell = nullptr;
  markerIsothermal = nullptr;
  markerHeatFlux = nullptr;
  markerEngineInflow = nullptr;
  markerLoad = nullptr;
  markerDispDir = nullptr;
  markerRoughWall = nullptr;
  markerEngineExhaust = nullptr;
  markerDisplacement = nullptr;
  markerLoad = nullptr;
  markerLoadDir = nullptr;
  markerClamped = nullptr;
  markerInternal = nullptr;
  markerAllTagBound = nullptr;
  markerCfgFileTagBound = nullptr;
  markerAllKindBC = nullptr;
  markerCfgFileKindBC = nullptr;
  markerAllSendRecv = nullptr;
  markerAllPerBound = nullptr;
  markerZoneInterface = nullptr;
  markerAllZoneInterface = nullptr;
  markerRiemann = nullptr;
  markerFluidInterfaceBound = nullptr;
  markerCHTInterface = nullptr;
  markerDamper = nullptr;
  markerEmissivity = nullptr;
  markerHeatTransfer = nullptr;

  /*--- Boundary Condition settings ---*/

  isothermalTemperature = nullptr;
  heatTransferCoeff = nullptr;
  heatTransferWallTemp = nullptr;
  heatFlux = nullptr;
  displValue = nullptr;
  loadValue = nullptr;
  damperConstant = nullptr;
  wallEmissivity = nullptr;
  roughnessHeight = nullptr;

  /*--- Inlet Outlet Boundary Condition settings ---*/

  inletTtotal = nullptr;
  inletPtotal = nullptr;
  inletFlowDir = nullptr;
  inletTemperature = nullptr;
  inletPressure = nullptr;
  inletVelocity = nullptr;
  outletPressure = nullptr;
  inletSpeciesVal = nullptr;
  inletTurbVal = nullptr;

  /*--- Engine Boundary Condition settings ---*/

  inflowPressure = nullptr;
  inflowMassFlow = nullptr;
  inflowReverseMassFlow = nullptr;
  inflowTotalPressure = nullptr;
  inflowTemperature = nullptr;
  inflowTotalTemperature = nullptr;
  inflowRamDrag = nullptr;
  inflowForce = nullptr;
  inflowPower = nullptr;
  inflowMach = nullptr;

  exhaustPressure = nullptr;
  exhaustTemperature = nullptr;
  exhaustMassFlow = nullptr;
  exhaustTotalPressure = nullptr;
  exhaustTotalTemperature = nullptr;
  exhaustGrossThrust = nullptr;
  exhaustForce = nullptr;
  exhaustPower = nullptr;
  exhaustTemperatureTarget = nullptr;
  exhaustPressureTarget = nullptr;

  engineMach = nullptr;
  engineForce = nullptr;
  enginePower = nullptr;
  engineNetThrust = nullptr;
  engineGrossThrust = nullptr;
  engineArea = nullptr;
  engineInflowTarget = nullptr;

  exhaustTemperatureTarget = nullptr;
  exhaustTemperature = nullptr;
  exhaustPressure = nullptr;
  exhaustPressureTarget = nullptr;
  inletTtotal = nullptr;
  inletPtotal = nullptr;
  inletFlowDir = nullptr;
  inletTemperature = nullptr;
  inletPressure = nullptr;
  inletVelocity = nullptr;
  inflowMach = nullptr;
  inflowPressure = nullptr;
  outletPressure = nullptr;
  isothermalTemperature = nullptr;

  elasticityMod = nullptr;
  poissonRatio = nullptr;
  materialDensity = nullptr;
  materialThermalExpansion = nullptr;

  loadDir = nullptr;
  loadDirValue = nullptr;
  loadDirMultiplier = nullptr;
  dispDir = nullptr;
  dispDirValue = nullptr;
  dispDirMultiplier = nullptr;
  electricFieldMod = nullptr;
  electricFieldDir = nullptr;
  refNodeDisplacement = nullptr;

  electricConstant = nullptr;

  /*--- Actuator Disk Boundary Condition settings ---*/

  actDiskInletPressure = nullptr;
  actDiskInletTotalPressure = nullptr;
  actDiskInletTemperature = nullptr;
  actDiskInletTotalTemperature = nullptr;
  actDiskInletMassFlow = nullptr;
  actDiskInletRamDrag = nullptr;
  actDiskInletForce = nullptr;
  actDiskInletPower = nullptr;

  actDiskOutletPressure = nullptr;
  actDiskOutletTotalPressure = nullptr;
  actDiskOutletGrossThrust = nullptr;
  actDiskOutletForce = nullptr;
  actDiskOutletPower = nullptr;
  actDiskOutletTemperature = nullptr;
  actDiskOutletTotalTemperature = nullptr;
  actDiskOutletMassFlow = nullptr;

  actDiskOutletThrustBEM = nullptr;
  actDiskOutletTorqueBEM = nullptr;

  actDiskDeltaPress = nullptr;
  actDiskDeltaTemp = nullptr;
  actDiskTotalPressRatio = nullptr;
  actDiskTotalTempRatio = nullptr;
  actDiskStaticPressRatio = nullptr;
  actDiskStaticTempRatio = nullptr;
  actDiskNetThrust = nullptr;
  actDiskGrossThrust = nullptr;
  actDiskPower = nullptr;
  actDiskMassFlow = nullptr;
  actDiskArea = nullptr;
  actDiskReverseMassFlow = nullptr;
  surfaceMassFlow = nullptr;
  surfaceMach = nullptr;
  surfaceTemperature = nullptr;
  surfacePressure = nullptr;
  surfaceDensity = nullptr;
  surfaceEnthalpy = nullptr;
  surfaceNormalVelocity = nullptr;
  surfaceTotalTemperature = nullptr;
  surfaceTotalPressure = nullptr;
  surfacePressureDrop = nullptr;
  surfaceDC60 = nullptr;
  surfaceIDC = nullptr;
  surfaceSpeciesVariance = nullptr;
  surfaceSpecies0 = nullptr;

  outletMassFlow = nullptr;
  outletDensity = nullptr;
  outletArea = nullptr;

  surfaceUniformity = nullptr;
  surfaceSecondaryStrength = nullptr;
  surfaceSecondOverUniform = nullptr;
  surfaceMomentumDistortion = nullptr;

  surfaceIDCMach = nullptr;
  surfaceIDR = nullptr;
  actDiskMach = nullptr;
  actDiskForce = nullptr;
  actDiskBCThrust = nullptr;
  actDiskBCThrustOld = nullptr;

  /*--- Miscellaneous/unsorted ---*/

  aeroelasticPlunge = nullptr;
  aeroelasticPitch = nullptr;

  cflAdaptParam = nullptr;
  cfl = nullptr;
  planeTag = nullptr;
  paramDV = nullptr;
  dvValue = nullptr;
  designVariable = nullptr;

  timeDOFsADERDG = nullptr;
  timeIntegrationADERDG = nullptr;
  weightsIntegrationADERDG = nullptr;
  rkAlphaStep = nullptr;
  intCoeffs = nullptr;

  kindIncInlet = nullptr;
  kindIncOutlet = nullptr;

  kindObjFunc = nullptr;

  weightObjFunc = nullptr;

  /*--- Species solver pointers. ---*/

  speciesInit = nullptr;
  speciesClippingMin = nullptr;
  speciesClippingMax = nullptr;

  /*--- Moving mesh pointers ---*/

  nKindSurfaceMovement = 0;
  kindSurfaceMovement = nullptr;
  locationStations = nullptr;
  markerMotionOrigin = nullptr;
  markerTranslationRate = nullptr;
  markerRotationRate = nullptr;
  markerPitchingOmega = nullptr;
  markerPitchingAmpl = nullptr;
  markerPitchingPhase = nullptr;
  markerPlungingOmega = nullptr;
  markerPlungingAmpl = nullptr;
  refOriginMomentX = nullptr;
  refOriginMomentY = nullptr;
  refOriginMomentZ = nullptr;
  moveMotionOrigin = nullptr;

  /*--- Periodic BC pointers. ---*/

  periodicTranslation = nullptr;
  periodicRotAngles = nullptr;
  periodicRotCenter = nullptr;

  /* Harmonic Balance Frequency pointer */

  omegaHB = nullptr;

  /*--- Initialize some default arrays to NULL. ---*/

  riemannFlowDir = nullptr;
  gilesFlowDir = nullptr;
  coordFFDBox = nullptr;
  degreeFFDBox = nullptr;
  ffdTag = nullptr;
  nDVValue = nullptr;
  tagFFDBox = nullptr;

  kindDataRiemann = nullptr;
  riemannVar1 = nullptr;
  riemannVar2 = nullptr;
  kindDataGiles = nullptr;
  gilesVar1 = nullptr;
  gilesVar2 = nullptr;
  relaxFactorAverage = nullptr;
  relaxFactorFourier = nullptr;
  nSpanIZones = nullptr;
  kindTurboMachinery = nullptr;

  markerMixingPlaneInterface = nullptr;
  markerTurboBoundIn = nullptr;
  markerTurboBoundOut = nullptr;
  markerTurbomachinery = nullptr;
  markerGiles = nullptr;
  markerShroud = nullptr;

  nBlades = nullptr;
  freeStreamTurboNormal = nullptr;

  topOptimKernels = nullptr;
  topOptimKernelParams = nullptr;
  topOptimFilterRadius = nullptr;

  screenOutput = nullptr;
  historyOutput = nullptr;
  volumeOutput = nullptr;
  volumeOutputFiles = nullptr;
  volumeOutputFrequencies = nullptr;
  convField = nullptr;

  /*--- Variable initialization ---*/

  timeIter = 0;
  innerIter = 0;
  nIntCoeffs = 0;
  outerIter = 0;

  aoAOffset = 0;
  aoSOffset = 0;

  nMarkerPerBound = 0;

  aeroelasticSimulation = false;

  nSpanMaxAllZones = 1;

  restartBandwidthAgg = 0.0;

  meshBoxSize = nullptr;

  timeRef = 1.0;

  deltaUnstTime = 0.0;
  deltaUnstTimeND = 0.0;
  totalUnstTime = 0.0;
  totalUnstTimeND = 0.0;

  kindTimeNumScheme = EULER_IMPLICIT;
}

void CConfig::SetConfigOptions() {
  // This config file is parsed by a number of programs to make it easy to write SU2
  // wrapper scripts (in python, go, etc.) so please do
  // the best you can to follow the established format. It's very hard to parse c++ code
  // and none of us that write the parsers want to write a full c++ interpreter. Please
  // play nice with the existing format so that you don't break the existing scripts.

  /* BEGIN_CONFIG_OPTIONS */

  /*!\par CONFIG_CATEGORY: Problem Definition \ingroup Config */
  /*--- Options related to problem definition and partitioning ---*/

  /*!\brief SOLVER \n DESCRIPTION: Type of solver \n Options: see \link Solver_Map \endlink \n DEFAULT: NONE \ingroup
   * Config*/
  AddEnumOption("SOLVER", kindSolver, SOLVER_MAP, MainSolver::NONE);
  /*!\brief MULTIZONE \n DESCRIPTION: Enable multizone mode \ingroup Config*/
  AddBoolOption("MULTIZONE", multizoneProblem, NO);
  /*!\brief PHYSICAL_PROBLEM \n DESCRIPTION: Physical governing equations \n Options: see \link Solver_Map \endlink \n
   * DEFAULT: NONE \ingroup Config*/
  AddEnumOption("MULTIZONE_SOLVER", kindMZSolver, MULTIZONE_MAP, EnumMultizone::MZ_BLOCK_GAUSS_SEIDEL);
#if defined(CODI_REVERSE_TYPE)
  const bool discAdjDefault = true;
#if defined(CODI_TAG_TAPE)
  DiscreteAdjointDebug = true;
#else
  discreteAdjointDebug = false;
#endif
#else
  const bool discAdjDefault = false;
  discreteAdjointDebug = false;
#endif
  /*!\brief MATH_PROBLEM  \n DESCRIPTION: Mathematical problem \n  Options: DIRECT, ADJOINT \ingroup Config*/
  AddMathProblemOption("MATH_PROBLEM", continuousAdjoint, false, discreteAdjoint, discAdjDefault, restartFlow,
                       discAdjDefault);
  /*!\brief KIND_TURB_MODEL \n DESCRIPTION: Specify turbulence model \n Options: see \link Turb_Model_Map \endlink \n
   * DEFAULT: NONE \ingroup Config*/
  AddEnumOption("KIND_TURB_MODEL", kindTurbModel, TURB_MODEL_MAP, TurbModel::NONE);
  /*!\brief SST_OPTIONS \n DESCRIPTION: Specify SST turbulence model options/corrections. \n Options: see \link
   * SST_Options_Map \endlink \n DEFAULT: NONE \ingroup Config*/
  AddEnumListOption("SST_OPTIONS", nSSTOptions, sstOptions, SST_OPTIONS_MAP);
  /*!\brief SST_OPTIONS \n DESCRIPTION: Specify SA turbulence model options/corrections. \n Options: see \link
   * SA_Options_Map \endlink \n DEFAULT: NONE \ingroup Config*/
  AddEnumListOption("SA_OPTIONS", nSAOptions, saOptions, SA_OPTIONS_MAP);

  /*!\brief KIND_INCOMP_SYSTEM \n DESCRIPTION: Incomp type \n OPTIONS: see \link Incomp_Map \endlink DEFAULT: NONE
   * \ingroup Config*/
  AddEnumOption("KIND_INCOMP_SYSTEM", kindIncompSystem, INCOMP_MAP, IncompSystem::DENSITY_BASED);
  /*!\brief KIND_PB_ITER \n  DESCRIPTION: Kind_PBIter \n OPTIONS: see \link PBIter_Map \endlink \ingroup Config*/
  AddEnumOption("KIND_PB_ITER", kindPBIter, PB_ITER_MAP, PBITER::SIMPLE);

  /*!\brief ROUGHSST_OPTIONS \n DESCRIPTION: Specify type of boundary condition for rough walls for SST turbulence
   * model. \n Options: see \link ROUGHSST_Options_Map \endlink \n DEFAULT: wilcox1998 \ingroup Config*/
  AddEnumOption("KIND_ROUGHSST_MODEL", kindRoughSSTModel, ROUGH_SST_MODEL_MAP, RoughsstModel::WILCOX1998);
  /*!\brief KIND_TRANS_MODEL \n DESCRIPTION: Specify transition model OPTIONS: see \link Trans_Model_Map \endlink \n
   * DEFAULT: NONE \ingroup Config*/
  AddEnumOption("KIND_TRANS_MODEL", kindTransModel, TRANS_MODEL_MAP, TurbTransModel::NONE);
  /*!\brief SST_OPTIONS \n DESCRIPTION: Specify LM transition model options/correlations. \n Options: see \link
   * LM_Options_Map \endlink \n DEFAULT: NONE \ingroup Config*/
  AddEnumListOption("LM_OPTIONS", nLMOptions, lmOptions, LM_OPTIONS_MAP);
  /*!\brief HROUGHNESS \n DESCRIPTION: Value of RMS roughness for transition model \n DEFAULT: 1E-6 \ingroup Config*/
  AddDoubleOption("HROUGHNESS", hRoughness, 1e-6);

  /*!\brief KIND_SCALAR_MODEL \n DESCRIPTION: Specify scalar transport model \n Options: see \link Scalar_Model_Map
   * \endlink \n DEFAULT: NONE \ingroup Config*/
  AddEnumOption("KIND_SCALAR_MODEL", kindSpeciesModel, SPECIES_MODEL_MAP, SpeciesModel::NONE);

  /*!\brief KIND_SGS_MODEL \n DESCRIPTION: Specify subgrid scale model OPTIONS: see \link SGS_Model_Map \endlink \n
   * DEFAULT: NONE \ingroup Config*/
  AddEnumOption("KIND_SGS_MODEL", kindSGSModel, SGS_MODEL_MAP, TurbSgsModel::NONE);

  /*!\brief KIND_FEM_DG_SHOCK \n DESCRIPTION: Specify shock capturing method for DG OPTIONS: see \link
   * ShockCapturingDG_Map \endlink \n DEFAULT: NONE \ingroup Config*/
  AddEnumOption("KIND_FEM_DG_SHOCK", kindFEMShockCapturingDG, SHOCK_CAPTURING_DG_MAP, FemShockCapturingDg::NONE);

  /*!\brief KIND_VERIFICATION_SOLUTION \n DESCRIPTION: Specify the verification solution OPTIONS: see \link
   * Verification_Solution_Map \endlink \n DEFAULT: NO_VERIFICATION_SOLUTION \ingroup Config*/
  AddEnumOption("KIND_VERIFICATION_SOLUTION", kindVerificationSolution, VERIFICATION_SOLUTION_MAP,
                VerificationSolution::NONE);

  /*!\brief KIND_MATRIX_COLORING \n DESCRIPTION: Specify the method for matrix coloring for Jacobian computations
   * OPTIONS: see \link MatrixColoring_Map \endlink \n DEFAULT GREEDY_COLORING \ingroup Config*/
  AddEnumOption("KIND_MATRIX_COLORING", kindMatrixColoring, MATRIX_COLORING_MAP, GREEDY_COLORING);

  /*!\brief WEAKLY_COUPLED_HEAT_EQUATION \n DESCRIPTION: Enable heat equation for incompressible flows. \ingroup
   * Config*/
  AddBoolOption("WEAKLY_COUPLED_HEAT_EQUATION", weaklyCoupledHeat, NO);

  /*\brief AXISYMMETRIC \n DESCRIPTION: Axisymmetric simulation \n DEFAULT: false \ingroup Config */
  AddBoolOption("AXISYMMETRIC", axisymmetric, false);
  /*\brief ENABLE_CUDA \n DESCRIPTION: GPU Acceleration \n DEFAULT: false \ingroup Config */
  AddBoolOption("ENABLE_CUDA", enableCuda, false);
  /* DESCRIPTION: Add the gravity force */
  AddBoolOption("GRAVITY_FORCE", gravityForce, false);
  /* DESCRIPTION: Add the Vorticity Confinement term*/
  AddBoolOption("VORTICITY_CONFINEMENT", vorticityConfinement, false);
  /* DESCRIPTION: Apply a body force as a source term (NO, YES) */
  AddBoolOption("BODY_FORCE", hasBodyForce, false);
  bodyForce[0] = 0.0;
  bodyForce[1] = 0.0;
  bodyForce[2] = 0.0;
  /* DESCRIPTION: Vector of body force values (BodyForce_X, BodyForce_Y, BodyForce_Z) */
  AddDoubleArrayOption("BODY_FORCE_VECTOR", 3, false, bodyForce);

  /* DESCRIPTION: Apply a body force as a source term for periodic boundary conditions \n Options: NONE, PRESSURE_DROP,
   * MASSFLOW \n DEFAULT: NONE \ingroup Config */
  AddEnumOption("KIND_STREAMWISE_PERIODIC", kindStreamwisePeriodic, STREAMWISE_PERIODIC_MAP,
                EnumStreamwisePeriodic::NONE);
  /* DESCRIPTION: Use real periodicity for temperature \n Options: NO, YES \n DEFAULT: NO \ingroup Config */
  AddBoolOption("STREAMWISE_PERIODIC_TEMPERATURE", streamwisePeriodicTemperature, false);
  /* DESCRIPTION: Heatflux boundary at streamwise periodic 'outlet', choose heat [W] such that net domain heatflux is
   * zero. Only active if STREAMWISE_PERIODIC_TEMPERATURE is active. \n DEFAULT: 0.0 \ingroup Config */
  AddDoubleOption("STREAMWISE_PERIODIC_OUTLET_HEAT", streamwisePeriodicOutletHeat, 0.0);
  /* DESCRIPTION: Delta pressure [Pa] on which basis body force will be computed, serves as initial value if MASSFLOW is
   * chosen. \n DEFAULT: 1.0 \ingroup Config */
  AddDoubleOption("STREAMWISE_PERIODIC_PRESSURE_DROP", streamwisePeriodicPressureDrop, 1.0);
  /* DESCRIPTION: Target Massflow [kg/s], Delta P will be adapted until m_dot is met. \n DEFAULT: 0.0 \ingroup Config */
  AddDoubleOption("STREAMWISE_PERIODIC_MASSFLOW", streamwisePeriodicTargetMassFlow, 0.0);

  /*!\brief RESTART_SOL \n DESCRIPTION: Restart solution from native solution file \n Options: NO, YES \ingroup Config
   */
  AddBoolOption("RESTART_SOL", restart, false);
  /*!\brief WRT_RESTART_COMPACT \n DESCRIPTION: Minimize the size of restart files \n Options: NO, YES \ingroup Config
   */
  AddBoolOption("WRT_RESTART_COMPACT", wrtRestartCompact, true);
  /*!\brief VOLUME_OUTPUT_PRECISION \n DESCRIPTION: Floating-point type of the fields of the volume and surface files
   (CGNS and Paraview XML), the coordinates are always written in double precision by the CGNS writer.
   \n Options: SINGLE, DOUBLE \ingroup Config */
  AddEnumOption("VOLUME_OUTPUT_PRECISION", volumeOutputPrecision, VOLUME_OUTPUT_PRECISION_MAP,
                VolumeOutputPrecision::SINGLE);
  /*!\brief BINARY_RESTART \n DESCRIPTION: Read binary SU2 native restart files. \n Options: YES, NO \ingroup Config */
  AddBoolOption("READ_BINARY_RESTART", readBinaryRestart, true);
  /*!\brief WRT_RESTART_OVERWRITE \n DESCRIPTION: overwrite restart files or append iteration number. \n Options: YES,
   * NO \ingroup Config */
  AddBoolOption("WRT_RESTART_OVERWRITE", wrtRestartOverwrite, true);
  /*!\brief WRT_SURFACE_OVERWRITE \n DESCRIPTION: overwrite visualisation files or append iteration number. \n Options:
   * YES, NO \ingroup Config */
  AddBoolOption("WRT_SURFACE_OVERWRITE", wrtSurfaceOverwrite, true);
  /*!\brief WRT_VOLUME_OVERWRITE \n DESCRIPTION: overwrite visualisation files or append iteration number. \n Options:
   * YES, NO \ingroup Config */
  AddBoolOption("WRT_VOLUME_OVERWRITE", wrtVolumeOverwrite, true);
  /*!\brief SYSTEM_MEASUREMENTS \n DESCRIPTION: System of measurements \n OPTIONS: see \link Measurements_Map \endlink
   * \n DEFAULT: SI \ingroup Config*/
  AddEnumOption("SYSTEM_MEASUREMENTS", systemMeasurements, MEASUREMENTS_MAP, SI);
  /*!\brief MULTIZONE_ADAPT_FILENAME \n DESCRIPTION: Append zone number to restart and solution filenames. \ingroup
   * Config*/
  AddBoolOption("MULTIZONE_ADAPT_FILENAME", multizoneAdaptFileName, YES);

  /*!\par CONFIG_CATEGORY: FluidModel \ingroup Config*/
  /*!\brief FLUID_MODEL \n DESCRIPTION: Fluid model \n OPTIONS: See \link FluidModel_Map \endlink \n DEFAULT:
   * STANDARD_AIR \ingroup Config*/
  AddEnumOption("FLUID_MODEL", kindFluidModel, FLUID_MODEL_MAP, STANDARD_AIR);
  /*!\brief FLUID_NAME \n DESCRIPTION: Fluid name \n OPTIONS: see coolprop homepage \n DEFAULT: nitrogen \ingroup
   * Config*/
  AddStringOption("FLUID_NAME", fluidName, string("nitrogen"));

  /*!\par CONFIG_CATEGORY: Cantera fluid model \ingroup Config*/
  /*!\brief CANTERA_MECHANISM_FILE \n DESCRIPTION: Chemical reaction mechanism file (YAML) \n OPTIONS: see Cantera
   * homepage \n DEFAULT: none, required \ingroup Config*/
  AddStringOption("CANTERA_MECHANISM_FILE", canteraParsedOptions.mechanismFile, string(""));
  /*!\brief CANTERA_PHASE_NAME \n DESCRIPTION: Name of the phase in the chemical mechanism file \n OPTIONS: see Cantera
   * homepage \n DEFAULT: none, required \ingroup Config*/
  AddStringOption("CANTERA_PHASE_NAME", canteraParsedOptions.phaseName, string(""));
  /*!\brief CANTERA_TRANSPORT_MODEL \n DESCRIPTION: Transport model \n OPTIONS: see Cantera homepage \n DEFAULT:
   * mixture-averaged \ingroup Config*/
  AddStringOption("CANTERA_TRANSPORT_MODEL", canteraParsedOptions.transportModel, string("mixture-averaged"));
  /*!\brief CANTERA_SPECIES_NAMES \n DESCRIPTION: Names of the transported species, the last one is the remainder \n
   * DEFAULT: all species of the mechanism \ingroup Config*/
  AddStringListOption("CANTERA_SPECIES_NAMES", canteraParsedOptions.nSpeciesNames, canteraParsedOptions.speciesNames);
  /*!\brief CANTERA_COMBUSTION \n DESCRIPTION: Add the chemical source terms of the detailed chemistry to the species
   * equations \n DEFAULT: false \ingroup Config*/
  AddBoolOption("CANTERA_COMBUSTION", canteraParsedOptions.combustion, false);
  /*!\brief CANTERA_SPARK_TEMPERATURE \n DESCRIPTION: Temperature [K] inside the spark region while the spark is active
   * \n DEFAULT: 1000 K \ingroup Config*/
  AddDoubleOption("CANTERA_SPARK_TEMPERATURE", canteraParsedOptions.sparkTemperature, 1000.0);
  /*!\brief CANTERA_SOURCE_JACOBIAN \n DESCRIPTION: Add the diagonal chemical sink Jacobian to the implicit species
   * equations \n DEFAULT: true \ingroup Config*/
  AddBoolOption("CANTERA_SOURCE_JACOBIAN", canteraParsedOptions.sourceJacobian, true);
  /*!\brief CANTERA_DC_MIN_TEMP \n DESCRIPTION: Temperature [K] below which the chemical source terms are set to zero \n
   * DEFAULT: 500 K \ingroup Config*/
  AddDoubleOption("CANTERA_DC_MIN_TEMP", canteraParsedOptions.minTemperature, 500.0);
  /*!\brief CANTERA_CORRECTION_VELOCITY \n DESCRIPTION: Correct the species diffusion fluxes so that they sum to zero \n
   * DEFAULT: true \ingroup Config*/
  AddBoolOption("CANTERA_CORRECTION_VELOCITY", canteraParsedOptions.correctionVelocity, true);

  /*!\par CONFIG_CATEGORY: Data-driven fluid model parameters \ingroup Config*/
  /*!\brief INTERPOLATION_METHOD \n DESCRIPTION: Interpolation method used to determine the thermodynamic state of the
   * fluid. \n OPTIONS: See \link DataDrivenMethod_Map \endlink DEFAULT: MLP \ingroup Config*/
  AddEnumOption("INTERPOLATION_METHOD", datadrivenParsedOptions.interpAlgorithmType, DATA_DRIVEN_METHOD_MAP,
                EnumDatadrivenMethod::LUT);
  /*!\brief FILENAME_INTERPOLATOR \n DESCRIPTION: Input file for the interpolation method. \n \ingroup Config*/
  AddStringListOption("FILENAMES_INTERPOLATOR", datadrivenParsedOptions.nFilenames,
                      datadrivenParsedOptions.datadrivenFilenames);
  /*!\brief DATADRIVEN_NEWTON_RELAXATION \n DESCRIPTION: Relaxation factor for Newton solvers in data-driven fluid
   * model. \n \ingroup Config*/
  AddDoubleOption("DATADRIVEN_NEWTON_RELAXATION", datadrivenParsedOptions.newtonRelaxation, 1.0);
  /*!\biref USE_PINN \n DESCRIPTION: Use physics-informed approach for the entropy-based fluid model. \n \ingroup
   * Config*/
  AddBoolOption("USE_PINN", datadrivenParsedOptions.usePINN, false);

  /*!\brief CONFINEMENT_PARAM \n DESCRIPTION: Input Confinement Parameter for Vorticity Confinement*/
  AddDoubleOption("CONFINEMENT_PARAM", confinementParam, 0.0);

  /*!\par CONFIG_CATEGORY: Freestream Conditions \ingroup Config*/
  /*--- Options related to freestream specification ---*/

  /*!\brief GAS_CONSTANT \n DESCRIPTION: Specific gas constant (287.058 J/kg*K (air), only for compressible flows)
   * \ingroup Config*/
  AddDoubleOption("GAS_CONSTANT", gasConstant, 287.058);
  /*!\brief GAMMA_VALUE  \n DESCRIPTION: Ratio of specific heats (1.4 (air), only for compressible flows) \ingroup
   * Config*/
  AddDoubleOption("GAMMA_VALUE", gamma, 1.4);
  /*!\brief THERMODYNAMIC_PRESSURE  \n DESCRIPTION: Thermodynamics(operating) Pressure (101325 Pa), only for
   * incompressible flows) \ingroup Config*/
  AddDoubleOption("THERMODYNAMIC_PRESSURE", pressureThermodynamic, 101325.0);
  /*!\brief CP_VALUE  \n DESCRIPTION: Specific heat at constant pressure, Cp (1004.703 J/kg*K (air), constant density
   * incompressible fluids only) \ingroup Config*/
  AddDoubleListOption("SPECIFIC_HEAT_CP", nSpecificHeatCp, specificHeatCp);
  /*!\brief THERMAL_EXPANSION_COEFF  \n DESCRIPTION: Thermal expansion coefficient (0.00347 K^-1 (air), used for
   * Boussinesq approximation for liquids/non-ideal gases) \ingroup Config*/
  AddDoubleOption("THERMAL_EXPANSION_COEFF", thermalExpansionCoeff, 0.00347);
  /*!\brief MOLECULAR_WEIGHT \n DESCRIPTION: Molecular weight for an incompressible ideal gas (28.96 g/mol (air)
   * default) \ingroup Config*/
  AddDoubleListOption("MOLECULAR_WEIGHT", nMolecularWeight, molecularWeight);

  ///* DESCRIPTION: Specify if Mutation++ library is used */
  /*--- Reading gas model as string or integer depending on TC library used. ---*/
  /* DESCRIPTION: Specify chemical model for multi-species simulations - read by Mutation++ library*/
  AddStringOption("GAS_MODEL", gasModel, string("N2"));
  /* DESCRIPTION: Specify transport coefficient model for multi-species simulations */
  AddEnumOption("TRANSPORT_COEFF_MODEL", kindTransCoeffModel, TRANS_COEFF_MODEL_MAP, TRANSCOEFFMODEL::WILKE);
  /* DESCRIPTION: Specify mass fraction of each species */
  AddDoubleListOption("GAS_COMPOSITION", nSpecies, gasComposition);
  /* DESCRIPTION: Specify mass fraction of each species for NEMO inlet*/
  AddDoubleListOption("INLET_GAS_COMPOSITION", nSpeciesInlet, inletMassFrac);
  /*!\brief INLET_TEMPERATURE_VE \n DESCRIPTION: NEMO inlet temperature_ve (K), if left 0 K, set to Ttr value \ingroup
   * Config*/
  AddDoubleOption("INLET_TEMPERATURE_VE", inletTemperatureVe, 0.0);
  /* DESCRIPTION: Specify if mixture is frozen */
  AddBoolOption("FROZEN_MIXTURE", frozen, false);
  /* DESCRIPTION: Specify if there is ionization */
  AddBoolOption("IONIZATION", ionization, false);
  /* DESCRIPTION: Specify if there is VT transfer residual limiting */
  AddBoolOption("VT_RESIDUAL_LIMITING", vtTransferResLimit, false);
  /* DESCRIPTION: List of catalytic walls */
  AddStringListOption("CATALYTIC_WALL", nWallCatalytic, wallCatalytic);
  /* DESCRIPTION: Specfify super-catalytic wall */
  AddBoolOption("SUPERCATALYTIC_WALL", supercatalyticWall, false);
  /* DESCRIPTION: Wall mass fractions for supercatalytic case */
  AddDoubleListOption("SUPERCATALYTIC_WALL_COMPOSITION", nSpeciesCatWall, supercatalyticWallComposition);
  /* DESCRIPTION: Specfify catalytic efficiency of wall if using gamma model */
  AddDoubleOption("CATALYTIC_EFFICIENCY", catalyticEfficiency, 1.0);
  /*!\brief MARKER_MONITORING\n DESCRIPTION: Marker(s) of the surface where evaluate the non-dimensional coefficients
   * \ingroup Config*/

  /*--- Options related to VAN der WAALS MODEL and PENG ROBINSON ---*/

  /* DESCRIPTION: Critical Temperature, default value for AIR */
  AddDoubleOption("CRITICAL_TEMPERATURE", temperatureCritical, 131.00);
  /* DESCRIPTION: Critical Pressure, default value for MDM */
  AddDoubleOption("CRITICAL_PRESSURE", pressureCritical, 3588550.0);
  /* DESCRIPTION: Critical Density, default value for MDM */
  AddDoubleOption("CRITICAL_DENSITY", densityCritical, 263.0);

  /*--- Options related to VAN der WAALS MODEL and PENG ROBINSON ---*/
  /* DESCRIPTION: Critical Density, default value for MDM */
  AddDoubleOption("ACENTRIC_FACTOR", acentricFactor, 0.035);

  /*--- Options related to Viscosity Model ---*/
  /*!\brief VISCOSITY_MODEL \n DESCRIPTION: model of the viscosity \n OPTIONS: See \link ViscosityModel_Map \endlink \n
   * DEFAULT: SUTHERLAND \ingroup Config*/
  AddEnumOption("VISCOSITY_MODEL", kindViscosityModel, VISCOSITY_MODEL_MAP, VISCOSITYMODEL::SUTHERLAND);

  /*--- Options related to Constant Viscosity Model ---*/

  /* DESCRIPTION: default value for AIR */
  AddDoubleListOption("MU_CONSTANT", nMuConstant, muConstant);

  /*--- Options related to Sutherland Viscosity Model ---*/

  /* DESCRIPTION: Sutherland Viscosity Ref default value for AIR SI */
  AddDoubleListOption("MU_REF", nMuRef, muRef);
  /* DESCRIPTION: Sutherland Temperature Ref, default value for AIR SI */
  AddDoubleListOption("MU_T_REF", nMuTemperatureRef, muTemperatureRef);
  /* DESCRIPTION: Sutherland constant, default value for AIR SI */
  AddDoubleListOption("SUTHERLAND_CONSTANT", nMuS, muS);

  /*--- Options related to Viscosity Model ---*/
  /*!\brief MIXINGVISCOSITY_MODEL \n DESCRIPTION: Mixing model of the viscosity \n OPTIONS: See \link ViscosityModel_Map
   * \endlink \n DEFAULT: DAVIDSON \ingroup Config*/
  AddEnumOption("MIXING_VISCOSITY_MODEL", kindMixingViscosityModel, MIXING_VISCOSITY_MODEL_MAP,
                MIXINGVISCOSITYMODEL::DAVIDSON);

  /*--- Options related to Thermal Conductivity Model ---*/

  AddEnumOption("CONDUCTIVITY_MODEL", kindConductivityModel, CONDUCTIVITY_MODEL_MAP,
                CONDUCTIVITYMODEL::CONSTANT_PRANDTL);

  /* DESCRIPTION: Definition of the turbulent thermal conductivity model (CONSTANT_PRANDTL_TURB (default), NONE). */
  AddEnumOption("TURBULENT_CONDUCTIVITY_MODEL", kindConductivityModelTurb, TURB_CONDUCTIVITY_MODEL_MAP,
                ConductivitymodelTurb::CONSTANT_PRANDTL);

  /*--- Options related to Constant Thermal Conductivity Model ---*/

  /* DESCRIPTION: default value for AIR */
  AddDoubleListOption("THERMAL_CONDUCTIVITY_CONSTANT", nThermalConductivityConstant, thermalConductivityConstant);

  /*--- Options related to temperature polynomial coefficients for fluid models. ---*/

  /* DESCRIPTION: Definition of the temperature polynomial coefficients for specific heat Cp. */
  AddDoubleArrayOption("CP_POLYCOEFFS", N_POLY_COEFFS, false, cpPolycoeffs.data());
  /* DESCRIPTION: Definition of the temperature polynomial coefficients for specific heat Cp. */
  AddDoubleArrayOption("MU_POLYCOEFFS", N_POLY_COEFFS, false, muPolycoeffs.data());
  /* DESCRIPTION: Definition of the temperature polynomial coefficients for specific heat Cp. */
  AddDoubleArrayOption("KT_POLYCOEFFS", N_POLY_COEFFS, false, ktPolycoeffs.data());

  /*!\brief REYNOLDS_NUMBER \n DESCRIPTION: Reynolds number (non-dimensional, based on the free-stream values). Needed
   * for viscous solvers. For incompressible solvers the Reynolds length will always be 1.0 \n DEFAULT: 0.0 \ingroup
   * Config */
  AddDoubleOption("REYNOLDS_NUMBER", reynolds, 0.0);
  /*!\brief REYNOLDS_LENGTH \n DESCRIPTION: Reynolds length (1 m by default). Used for compressible solver:
   * incompressible solver will use 1.0. \ingroup Config */
  AddDoubleOption("REYNOLDS_LENGTH", lengthReynolds, 1.0);
  /*!\brief PRANDTL_LAM \n DESCRIPTION: Laminar Prandtl number (0.72 (air), only for compressible flows) \n DEFAULT:
   * 0.72 \ingroup Config*/
  AddDoubleListOption("PRANDTL_LAM", nPrandtlLam, prandtlLam);
  /*!\brief PRANDTL_TURB \n DESCRIPTION: Turbulent Prandtl number (0.9 (air), only for compressible flows) \n DEFAULT
   * 0.90 \ingroup Config*/
  AddDoubleListOption("PRANDTL_TURB", nPrandtlTurb, prandtlTurb);

  /*--- Options related to wall models. ---*/

  /*!\brief WALLMODEL_KAPPA \n DESCRIPTION: von Karman constant used for the wall model \n DEFAULT 0.41 \ingroup
   * Config*/
  AddDoubleOption("WALLMODEL_KAPPA", wallModelKappa, 0.41);
  /*!\brief WALLMODEL_MAXITER \n DESCRIPTION: Max iterations used for the wall model \n DEFAULT 200 \ingroup Config*/
  AddUnsignedShortOption("WALLMODEL_MAXITER", wallModelMaxIter, 200);
  /*!\brief WALLMODEL_RELFAC \n DESCRIPTION: Relaxation factor used for the wall model \n DEFAULT 0.5 \ingroup Config*/
  AddDoubleOption("WALLMODEL_RELFAC", wallModelRelFac, 0.5);
  /*!\brief WALLMODEL_MINYPLUS \n DESCRIPTION: lower limit for Y+ used for the wall model \n DEFAULT 5.0 \ingroup
   * Config*/
  AddDoubleOption("WALLMODEL_MINYPLUS", wallModelMinYplus, 5.0);
  /*!\brief WALLMODEL_B \n DESCRIPTION: constant B used for the wall model \n DEFAULT 5.5 \ingroup Config*/
  AddDoubleOption("WALLMODEL_B", wallModelB, 5.5);

  /*!\brief BULK_MODULUS \n DESCRIPTION: Value of the Bulk Modulus  \n DEFAULT 1.42E5 \ingroup Config*/
  AddDoubleOption("BULK_MODULUS", bulkModulus, 1.42E5);
  /* DESCRIPTION: Epsilon^2 multipier in Beta calculation for incompressible preconditioner.  */
  AddDoubleOption("BETA_FACTOR", betaFactor, 4.1);
  /*!\brief MACH_NUMBER  \n DESCRIPTION:  Mach number (non-dimensional, based on the free-stream values). 0.0 by default
   * \ingroup Config*/
  AddDoubleOption("MACH_NUMBER", mach, 0.0);
  /*!\brief INIT_OPTION \n DESCRIPTION: Init option to choose between Reynolds or thermodynamics quantities for
   * initializing the solution \n OPTIONS: see \link InitOption_Map \endlink \n DEFAULT REYNOLDS \ingroup Config*/
  AddEnumOption("INIT_OPTION", kindInitOption, INIT_OPTION_MAP, REYNOLDS);
  /*!\brief INIT_OPTION_INC \n DESCRIPTION: Init option for the incompressible solver to choose between the initial
   * density and the operating pressure for initializing the solution \n OPTIONS: see \link InitOptionInc_Map \endlink
   * \n DEFAULT: fluid model dependent \ingroup Config*/
  AddEnumOption("INIT_OPTION_INC", kindInitOptionInc, INIT_OPTION_INC_MAP, InitOptionInc::DENSITY_INIT);
  /* DESCRIPTION: Free-stream option to choose between density and temperature for initializing the solution */
  AddEnumOption("FREESTREAM_OPTION", kindFreeStreamOption, FREE_STREAM_OPTION_MAP, FreestreamOption::TEMPERATURE_FS);
  /*!\brief FREESTREAM_PRESSURE\n DESCRIPTION: Free-stream pressure (101325.0 N/m^2 by default) \ingroup Config*/
  AddDoubleOption("FREESTREAM_PRESSURE", pressureFreeStream, 101325.0);
  /*!\brief FREESTREAM_DENSITY\n DESCRIPTION: Free-stream density (1.2886 Kg/m^3 (air), 998.2 Kg/m^3 (water)) \n DEFAULT
   * -1.0 (calculated from others) \ingroup Config*/
  AddDoubleOption("FREESTREAM_DENSITY", densityFreeStream, -1.0);
  /*!\brief FREESTREAM_TEMPERATURE\n DESCRIPTION: Free-stream temperature (288.15 K by default) \ingroup Config*/
  AddDoubleOption("FREESTREAM_TEMPERATURE", temperatureFreeStream, 288.15);
  /*!\brief FREESTREAM_TEMPERATURE_VE\n DESCRIPTION: Free-stream vibrational-electronic temperature (288.15 K by
   * default) \ingroup Config*/
  AddDoubleOption("FREESTREAM_TEMPERATURE_VE", temperatureVeFreeStream, 288.15);

  /*--- Options related to incompressible flow solver ---*/

  /* DESCRIPTION: Option to choose the density model used in the incompressible flow solver. */
  AddEnumOption("INC_DENSITY_MODEL", kindDensityModel, DENSITY_MODEL_MAP, IncDensitymodel::CONSTANT);
  /*!\brief ENERGY_EQUATION \n DESCRIPTION: Solve the energy equation in the incompressible flow solver. \ingroup
   * Config*/
  AddBoolOption("INC_ENERGY_EQUATION", energyEquation, false);
  /*!\brief TEMPERATURE_LIMITS \n DESCRIPTION: Temperature limits for incompressible flows (0.0, 5000 K by default)
   * \ingroup Config*/
  temperatureLimits[0] = 0.0;
  temperatureLimits[1] = 5000.0;
  AddDoubleArrayOption("TEMPERATURE_LIMITS", 2, false, temperatureLimits);
  /*!\brief INC_DENSITY_REF \n DESCRIPTION: Reference density for incompressible flows  \ingroup Config*/
  AddDoubleOption("INC_DENSITY_REF", incDensityRef, 1.0);
  /*!\brief INC_VELOCITY_REF \n DESCRIPTION: Reference velocity for incompressible flows (1.0 by default) \ingroup
   * Config*/
  AddDoubleOption("INC_VELOCITY_REF", incVelocityRef, 1.0);
  /*!\brief INC_TEMPERATURE_REF \n DESCRIPTION: Reference temperature for incompressible flows with the energy equation
   * (1.0 by default) \ingroup Config*/
  AddDoubleOption("INC_TEMPERATURE_REF", incTemperatureRef, 1.0);
  /*!\brief INC_DENSITY_INIT \n DESCRIPTION: Initial density for incompressible flows (1.2886 kg/m^3 by default)
   * \ingroup Config*/
  AddDoubleOption("INC_DENSITY_INIT", incDensityInit, 1.2886);
  /*!\brief INC_VELOCITY_INIT \n DESCRIPTION: Initial velocity for incompressible flows (1.0,0,0 m/s by default)
   * \ingroup Config*/
  velInit[0] = 1.0;
  velInit[1] = 0.0;
  velInit[2] = 0.0;
  AddDoubleArrayOption("INC_VELOCITY_INIT", 3, false, velInit);
  /*!\brief INC_TEMPERATURE_INIT \n DESCRIPTION: Initial temperature for incompressible flows with the energy equation
   * (288.15 K by default) \ingroup Config*/
  AddDoubleOption("INC_TEMPERATURE_INIT", incTemperatureInit, 288.15);
  /*!\brief INC_NONDIM \n DESCRIPTION: Non-dimensionalization scheme for incompressible flows. \ingroup Config*/
  AddEnumOption("INC_NONDIM", refIncNonDim, NON_DIM_MAP, INITIAL_VALUES);

  /*!\brief INC_INLET_DAMPING \n DESCRIPTION: Damping factor applied to the iterative updates to the velocity at a
   * pressure inlet in incompressible flow (0.1 by default). \ingroup Config*/
  AddDoubleOption("INC_INLET_DAMPING", incInletDamping, 0.1);
  /*!\brief INC_OUTLET_DAMPING \n DESCRIPTION: Damping factor applied to the iterative updates to the pressure at a mass
   * flow outlet in incompressible flow (0.1 by default). \ingroup Config*/
  AddDoubleOption("INC_OUTLET_DAMPING", incOutletDamping, 0.1);

  /*--- Options related to the species solver. ---*/

  /*!\brief SPECIES_INIT \n DESCRIPTION: Initial values for scalar transport \ingroup Config*/
  AddDoubleListOption("SPECIES_INIT", nSpeciesInit, speciesInit);
  /*!\brief SPECIES_CLIPPING \n DESCRIPTION: Activate clipping for scalar transport equations \n DEFAULT: false \ingroup
   * Config*/
  AddBoolOption("SPECIES_CLIPPING", speciesClipping, false);
  /*!\brief SPECIES_CLIPPING_MAX \n DESCRIPTION: Maximum values for scalar clipping \ingroup Config*/
  AddDoubleListOption("SPECIES_CLIPPING_MAX", nSpeciesClippingMax, speciesClippingMax);
  /*!\brief SPECIES_CLIPPING_MIN \n DESCRIPTION: Minimum values for scalar clipping \ingroup Config*/
  AddDoubleListOption("SPECIES_CLIPPING_MIN", nSpeciesClippingMin, speciesClippingMin);

  /*!\brief FLAME_INIT_METHOD \n DESCRIPTION: Ignition method for flamelet solver \n DEFAULT: no ignition; cold flow
   * only. */
  AddEnumOption("FLAME_INIT_METHOD", flameletParsedOptions.ignitionMethod, FLAMELET_INIT_MAP, FlameletInitType::NONE);
  /*!\brief FLAME_ENTHALPY_BC \n DESCRIPTION: enthalpy BC for thermal walls. FLOW_MARKERS (default): enthalpy derived
   from MARKER_ISOTHERMAL temperature or MARKER_HEATFLUX via GetEnthFromTemp. SPECIES_MARKERS: enthalpy and all other
   scalars taken directly from MARKER_WALL_SPECIES or the Python wrapper (SetMarkerCustomScalar). \n DEFAULT:
   FLOW_MARKERS \ingroup Config */
  AddEnumOption("FLAME_ENTHALPY_BC", flameletParsedOptions.enthalpyBc, FLAMELET_ENTHALPY_BC_MAP,
                FlameletEnthalpyBc::FLOW_MARKERS);
  /*!\brief FLAME_INIT \n DESCRIPTION: flame front initialization using the flamelet model \ingroup Config*/
  AddDoubleArrayOption("FLAME_INIT", flameletParsedOptions.flameInit.size(), false,
                       flameletParsedOptions.flameInit.data());

  /*!\brief SPARK_INIT \n DESCRIPTION: spark initialization using the flamelet model \ingroup Config*/
  AddDoubleArrayOption("SPARK_INIT", flameletParsedOptions.sparkInit.size(), false,
                       flameletParsedOptions.sparkInit.data());

  /*!\brief SPARK_REACTION_RATES \n DESCRIPTION: Net source term values applied to species within spark area during
   * spark ignition. \ingroup Config*/
  AddDoubleListOption("SPARK_REACTION_RATES", flameletParsedOptions.nspark, flameletParsedOptions.sparkReactionRates);

  /*!\brief THICKENED_FLAME_CORRECTION \n DESCRIPTION: Coarse grid correction for source terms and diffusive fluxes in
   * reacting flows. \ingroup Config*/
  AddBoolOption("THICKENED_FLAME_CORRECTION", flameletParsedOptions.thickenedflameCorrection, true);

  /*!\brief FLAME_INIT_IGNITION \n DESCRIPTION: Ignition temperature for the flame initialization \ingroup Config*/
  AddDoubleOption("FLAME_INIT_IGNITION", flameletParsedOptions.flameTIgnition, 5000.0);

  /*--- Options related to mass diffusivity and thereby the species solver. ---*/

  /*!\brief DIFFUSIVITY_MODEL\n DESCRIPTION: mass diffusivity model \n DEFAULT constant disffusivity \ingroup Config*/
  AddEnumOption("DIFFUSIVITY_MODEL", kindDiffusivityModel, DIFFUSIVITY_MODEL_MAP,
                DIFFUSIVITYMODEL::CONSTANT_DIFFUSIVITY);
  /*!\brief DIFFUSIVITY_CONSTANT\n DESCRIPTION: mass diffusivity if DIFFUSIVITYMODEL::CONSTANT_DIFFUSIVITY is chosen \n
   * DEFAULT 0.001 (Air) \ingroup Config*/
  AddDoubleOption("DIFFUSIVITY_CONSTANT", diffusivityConstant, 0.001);
  /*!\brief SCHMIDT_LAM \n DESCRIPTION: Laminar Schmidt number of mass diffusion \n DEFAULT 1.0 (~for Gases) \ingroup
   * Config*/
  AddDoubleOption("SCHMIDT_NUMBER_LAMINAR", schmidtNumberLaminar, 1.0);
  /*!\brief SCHMIDT_TURB \n DESCRIPTION: Turbulent Schmidt number of mass diffusion \n DEFAULT 0.70 (more or less
   * experimental value) \ingroup Config*/
  AddDoubleOption("SCHMIDT_NUMBER_TURBULENT", schmidtNumberTurbulent, 0.7);
  /*!\brief DESCRIPTION: Constant Lewis number for mass diffusion */
  AddDoubleListOption("CONSTANT_LEWIS_NUMBER", nConstantLewisNumber, constantLewisNumber);

  velInf[0] = 1.0;
  velInf[1] = 0.0;
  velInf[2] = 0.0;
  /*!\brief FREESTREAM_VELOCITY\n DESCRIPTION: Free-stream velocity (m/s) */
  AddDoubleArrayOption("FREESTREAM_VELOCITY", 3, false, velInf);
  /* DESCRIPTION: Free-stream viscosity (1.853E-5 Ns/m^2 (air), 0.798E-3 Ns/m^2 (water)) */
  AddDoubleOption("FREESTREAM_VISCOSITY", viscosityFreeStream, -1.0);
  /* DESCRIPTION:  */
  AddDoubleOption("FREESTREAM_INTERMITTENCY", intermittencyFreeStream, 1.0);
  /* DESCRIPTION:  */
  AddDoubleOption("FREESTREAM_TURBULENCEINTENSITY", turbIntensityAndViscRatioFreeStream[0], 0.05);
  /* DESCRIPTION:  */
  AddDoubleOption("FREESTREAM_NU_FACTOR", nuFactorFreeStream, 3.0);
  /* DESCRIPTION:  */
  AddDoubleOption("LOWER_LIMIT_K_FACTOR", kFactorLowerLimit, 1.0e-15);
  /* DESCRIPTION:  */
  AddDoubleOption("LOWER_LIMIT_OMEGA_FACTOR", omegaFactorLowerLimit, 1e-05);
  /* DESCRIPTION:  */
  AddDoubleOption("ENGINE_NU_FACTOR", nuFactorEngine, 3.0);
  /* DESCRIPTION:  */
  AddDoubleOption("ACTDISK_SECONDARY_FLOW", secondaryFlowActDisk, 0.0);
  /* DESCRIPTION:  */
  AddDoubleOption("INITIAL_BCTHRUST", initialBCThrust, 4000.0);
  /* DESCRIPTION:  */
  AddDoubleOption("FREESTREAM_TURB2LAMVISCRATIO", turbIntensityAndViscRatioFreeStream[1], 10.0);
  /* DESCRIPTION: Side-slip angle (degrees, only for compressible flows) */
  AddDoubleOption("SIDESLIP_ANGLE", aoS, 0.0);
  /*!\brief AOA  \n DESCRIPTION: Angle of attack (degrees, only for compressible flows) \ingroup Config*/
  AddDoubleOption("AOA", aoA, 0.0);
  /* DESCRIPTION: Activate fixed CL mode (specify a CL instead of AoA). */
  AddBoolOption("FIXED_CL_MODE", fixedCLMode, false);
  /* DESCRIPTION: Evaluate the dOF_dCL or dOF_dCMy during run time. */
  AddBoolOption("EVAL_DOF_DCX", evalDOFDCX, false);
  /* DESCRIPTION: DIscard the angle of attack in the solution and the increment in the geometry files. */
  AddBoolOption("DISCARD_INFILES", discardInFiles, false);
  /* DESCRIPTION: Specify a fixed coefficient of lift instead of AoA (only for compressible flows) */
  AddDoubleOption("TARGET_CL", targetCL, 0.0);
  /* DESCRIPTION: Damping factor for fixed CL mode. */
  AddDoubleOption("DCL_DALPHA", dCLDAlpha, 0.2);
  /* DESCRIPTION: Maximum number of iterations between AoA updates for fixed CL problem. */
  AddUnsignedLongOption("UPDATE_AOA_ITER_LIMIT", updateAoAIterLimit, 200);
  /* DESCRIPTION: Number of times Alpha is updated in a fix CL problem. */
  AddUnsignedLongOption("UPDATE_IH", updateIH, 5);
  /* DESCRIPTION: Number of iterations to evaluate dCL_dAlpha . */
  AddUnsignedLongOption("ITER_DCL_DALPHA", iterDCLDAlpha, 500);
  /* DESCRIPTION:  Value of dNetThrust/dBCThrust */
  AddDoubleOption("DNETTHRUST_DBCTHRUST", dNetThrustDBCThrust, 1.0);
  /* DESCRIPTION: Number of times Alpha is updated in a fix CL problem. */
  AddUnsignedLongOption("UPDATE_BCTHRUST", updateBCThrust, 5);

  /*!\par CONFIG_CATEGORY: Reference Conditions \ingroup Config*/
  /*--- Options related to reference values for nondimensionalization ---*/

  lengthRef = 1.0;  //<---- NOTE: this should be given an option or set as a const

  /*!\brief REF_ORIGIN_MOMENT_X\n DESCRIPTION: X Reference origin for moment computation \ingroup Config*/
  AddDoubleListOption("REF_ORIGIN_MOMENT_X", nRefOriginMomentX, refOriginMomentX);
  /*!\brief REF_ORIGIN_MOMENT_Y\n DESCRIPTION: Y Reference origin for moment computation \ingroup Config*/
  AddDoubleListOption("REF_ORIGIN_MOMENT_Y", nRefOriginMomentY, refOriginMomentY);
  /*!\brief REF_ORIGIN_MOMENT_Z\n DESCRIPTION: Z Reference origin for moment computation \ingroup Config*/
  AddDoubleListOption("REF_ORIGIN_MOMENT_Z", nRefOriginMomentZ, refOriginMomentZ);
  /*!\brief REF_AREA\n DESCRIPTION: Reference area for force coefficients (0 implies automatic calculation) \ingroup
   * Config*/
  AddDoubleOption("REF_AREA", refArea, 1.0);
  /*!\brief SEMI_SPAN\n DESCRIPTION: Wing semi-span (0 implies automatic calculation) \ingroup Config*/
  AddDoubleOption("SEMI_SPAN", semiSpan, 0.0);
  /*!\brief REF_LENGTH\n DESCRIPTION: Reference length for pitching, rolling, and yawing non-dimensional moment \ingroup
   * Config*/
  AddDoubleOption("REF_LENGTH", refLength, 1.0);
  /*!\brief REF_SHARP_EDGES\n DESCRIPTION: Reference coefficient for detecting sharp edges \ingroup Config*/
  AddDoubleOption("REF_SHARP_EDGES", refSharpEdges, 3.0);
  /*!\brief REF_VELOCITY\n DESCRIPTION: Reference velocity (incompressible only)  \ingroup Config*/
  AddDoubleOption("REF_VELOCITY", velocityRef, -1.0);
  /* !\brief REF_VISCOSITY  \n DESCRIPTION: Reference viscosity (incompressible only)  \ingroup Config*/
  AddDoubleOption("REF_VISCOSITY", viscosityRef, 1.0);
  /* DESCRIPTION: Type of mesh motion */
  AddEnumOption("REF_DIMENSIONALIZATION", refNonDim, NON_DIM_MAP, DIMENSIONAL);

  /*!\par CONFIG_CATEGORY: Boundary Markers \ingroup Config*/
  /*--- Options related to various boundary markers ---*/

  /*!\brief MARKER_PLOTTING\n DESCRIPTION: Marker(s) of the surface in the surface flow solution file  \ingroup Config*/
  AddStringListOption("MARKER_PLOTTING", nMarkerPlotting, markerPlotting);
  /*!\brief MARKER_MONITORING\n DESCRIPTION: Marker(s) of the surface where evaluate the non-dimensional coefficients
   * \ingroup Config*/
  AddStringListOption("MARKER_MONITORING", nMarkerMonitoring, markerMonitoring);

  /*!\brief MARKER_CREATE_COPY\n DESCRIPTION: Marker(s) for which to create copies when reading the mesh \ingroup
   * Config*/
  AddStringListOption("MARKER_CREATE_COPY", nMarkerCreateCopy, markerCreateCopy);

  /*!\brief MARKER_CONTROL_VOLUME\n DESCRIPTION: Marker(s) of the surface in the surface flow solution file  \ingroup
   * Config*/
  AddStringListOption("MARKER_ANALYZE", nMarkerAnalyze, markerAnalyze);
  /*!\brief MARKER_DESIGNING\n DESCRIPTION: Marker(s) of the surface where objective function (design problem) will be
   * evaluated \ingroup Config*/
  AddStringListOption("MARKER_DESIGNING", nMarkerDesigning, markerDesigning);
  /*!\brief GEO_MARKER\n DESCRIPTION: Marker(s) of the surface where evaluate the geometrical functions \ingroup
   * Config*/
  AddStringListOption("GEO_MARKER", nMarkerGeoEval, markerGeoEval);
  /*!\brief MARKER_EULER\n DESCRIPTION: Euler wall boundary marker(s) \ingroup Config*/
  AddStringListOption("MARKER_EULER", nMarkerEuler, markerEuler);
  /*!\brief MARKER_FAR\n DESCRIPTION: Far-field boundary marker(s) \ingroup Config*/
  AddStringListOption("MARKER_FAR", nMarkerFarField, markerFarField);
  /*!\brief MARKER_SYM\n DESCRIPTION: Symmetry boundary condition \ingroup Config*/
  AddStringListOption("MARKER_SYM", nMarkerSymWall, markerSymWall);
  /*!\brief MARKER_NEARFIELD\n DESCRIPTION: Near-Field boundary condition \ingroup Config*/
  AddStringListOption("MARKER_NEARFIELD", nMarkerNearFieldBound, markerNearFieldBound);
  /*!\brief MARKER_FLUID_INTERFACE\n DESCRIPTION: Fluid interface boundary marker(s) \ingroup Config*/
  AddStringListOption("MARKER_FLUID_INTERFACE", nMarkerFluidInterfaceBound, markerFluidInterfaceBound);
  /*!\brief MARKER_DEFORM_MESH\n DESCRIPTION: Deformable marker(s) at the interface \ingroup Config*/
  AddStringListOption("MARKER_DEFORM_MESH", nMarkerDeformMesh, markerDeformMesh);
  /*!\brief MARKER_DEFORM_MESH_SYM_PLANE\n DESCRIPTION: Symmetry plane for mesh deformation only \ingroup Config*/
  AddStringListOption("MARKER_DEFORM_MESH_SYM_PLANE", nMarkerDeformMeshSymPlane, markerDeformMeshSymPlane);
  /*!\brief MARKER_DEFORM_MESH_INTERNAL\n DESCRIPTION: Internal marker for mesh deformation only \ingroup Config*/
  AddStringListOption("MARKER_DEFORM_MESH_INTERNAL", nMarkerDeformMeshInternal, markerDeformMeshInternal);
  /*!\brief MARKER_FLUID_LOAD\n DESCRIPTION: Marker(s) in which the flow load is computed/applied \ingroup Config*/
  AddStringListOption("MARKER_FLUID_LOAD", nMarkerFluidLoad, markerFluidLoad);
  /*!\brief MARKER_FSI_INTERFACE \n DESCRIPTION: ZONE interface boundary marker(s) \ingroup Config*/
  AddStringListOption("MARKER_ZONE_INTERFACE", nMarkerZoneInterface, markerZoneInterface);
  /*!\brief MARKER_CHT_INTERFACE \n DESCRIPTION: CHT interface boundary marker(s) \ingroup Config*/
  AddStringListOption("MARKER_CHT_INTERFACE", nMarkerCHTInterface, markerCHTInterface);
  /*!\brief CHT_INTERFACE_CONTACT_RESISTANCE: Thermal contact resistance values for each CHT inerface. \ingroup Config*/
  AddDoubleListOption("CHT_INTERFACE_CONTACT_RESISTANCE", nMarkerContactResistance, chtContactResistance);
  /* DESCRIPTION: Internal boundary marker(s) */
  AddStringListOption("MARKER_INTERNAL", nMarkerInternal, markerInternal);
  /* DESCRIPTION: Custom boundary marker(s) */
  AddStringListOption("MARKER_CUSTOM", nMarkerCustom, markerCustom);
  /* DESCRIPTION: Periodic boundary marker(s)
   Format: ( periodic marker, donor marker, rotation_center_x, rotation_center_y,
   rotation_center_z, rotation_angle_x-axis, rotation_angle_y-axis,
   rotation_angle_z-axis, translation_x, translation_y, translation_z, ... ) */
  AddPeriodicOption("MARKER_PERIODIC", nMarkerPerBound, markerPerBound, markerPerDonor, periodicRotCenter,
                    periodicRotAngles, periodicTranslation);

  /*!\brief MARKER_PYTHON_CUSTOM\n DESCRIPTION: Python customizable marker(s) \ingroup Config*/
  AddStringListOption("MARKER_PYTHON_CUSTOM", nMarkerPyCustom, markerPyCustom);

  /*!\brief PYTHON_CUSTOM_SOURCE\n DESCRIPTION: Python custom source \ingroup Config*/
  AddBoolOption("PYTHON_CUSTOM_SOURCE", pyCustomSource, false);

  /*!\brief MARKER_WALL_FUNCTIONS\n DESCRIPTION: Viscous wall markers for which wall functions must be applied.
   Format: (Wall function marker, wall function type, ...) \ingroup Config*/
  AddWallFunctionOption("MARKER_WALL_FUNCTIONS", nMarkerWallFunctions, markerWallFunctions, kindWallFunctions,
                        intInfoWallFunctions, doubleInfoWallFunctions);

  /*!\brief MARKER_STRONG_BC\n DESCRIPTION: Markers where a strong BC must be applied.*/
  AddStringListOption("MARKER_SPECIES_STRONG_BC", nMarkerStrongBC, markerStrongBC);

  /*!\brief ACTDISK_TYPE  \n DESCRIPTION: Actuator Disk boundary type \n OPTIONS: see \link ActDisk_Map \endlink \n
   * Default: VARIABLES_JUMP \ingroup Config*/
  AddEnumOption("ACTDISK_TYPE", kindActDisk, ACT_DISK_MAP, VARIABLES_JUMP);

  /*!\brief MARKER_ACTDISK\n DESCRIPTION: \ingroup Config*/
  AddActDiskOption("MARKER_ACTDISK", nMarkerActDiskInlet, nMarkerActDiskOutlet, markerActDiskInlet, markerActDiskOutlet,
                   actDiskPressJump, actDiskTempJump, actDiskOmega);

  /*!\brief MARKER_ACTDISK_BEM_CG\n DESCRIPTION: Actuator disk CG for blade element momentum (BEM) method. \ingroup
   * Config*/
  AddActDiskBemOption("MARKER_ACTDISK_BEM_CG", nMarkerActDiskBemInletCG, nMarkerActDiskBemOutletCG,
                      markerActDiskBemInletCG, markerActDiskBemOutletCG, actDiskBemCG[0], actDiskBemCG[1],
                      actDiskBemCG[2]);

  /*!\brief MARKER_ACTDISK_BEM_AXIS\n DESCRIPTION: Actuator disk axis for blade element momentum (BEM) method. \ingroup
   * Config*/
  AddActDiskBemOption("MARKER_ACTDISK_BEM_AXIS", nMarkerActDiskBemInletAxis, nMarkerActDiskBemOutletAxis,
                      markerActDiskBemInletAxis, markerActDiskBemOutletAxis, actDiskBemAxis[0], actDiskBemAxis[1],
                      actDiskBemAxis[2]);

  /*!\brief ACTDISK_FILENAME \n DESCRIPTION: Input file for a specified actuator disk (w/ extension) \n DEFAULT:
   * actdiskinput.dat \ingroup Config*/
  AddStringOption("ACTDISK_FILENAME", actDiskFileName, string("actdiskinput.dat"));

  /*!\brief INLET_TYPE  \n DESCRIPTION: Inlet boundary type \n OPTIONS: see \link Inlet_Map \endlink \n DEFAULT:
   * TOTAL_CONDITIONS \ingroup Config*/
  AddEnumOption("INLET_TYPE", kindInlet, INLET_MAP, InletType::TOTAL_CONDITIONS);
  /*!\brief INLET_USE_NORMAL \n DESCRIPTION: Use the local boundary normal for the flow direction with pressure inlets.
   * \ingroup Config*/
  AddBoolOption("INLET_USE_NORMAL", inletUseNormal, false);
  /*!\brief INC_INLET_TYPE \n DESCRIPTION: List of inlet types for incompressible flows. List length must match number
   * of inlet markers. Options: VELOCITY_INLET, PRESSURE_INLET, INPUT_FILE. \ingroup Config*/
  AddEnumListOption("INC_INLET_TYPE", nIncInlet, kindIncInlet, INLET_MAP);
  AddBoolOption("SPECIFIED_INLET_PROFILE", inletFromFile, false);
  /*!\brief INLET_FILENAME \n DESCRIPTION: Input file for a specified inlet profile (w/ extension) \n DEFAULT: inlet.dat
   * \ingroup Config*/
  AddStringOption("INLET_FILENAME", inletFilename, string("inlet.dat"));
  /*!\brief INLET_MATCHING_TOLERANCE
   * \n DESCRIPTION: If a file is provided to specify the inlet profile,
   * this tolerance will be used to match the coordinates in the input file to
   * the points on the grid. \n DEFAULT: 1E-6 \ingroup Config*/
  AddDoubleOption("INLET_MATCHING_TOLERANCE", inletMatchingTol, 1e-6);
  /*!\brief MARKER_INLET  \n DESCRIPTION: Inlet boundary marker(s) with the following formats,
   Total Conditions: (inlet marker, total temp, total pressure, flow_direction_x,
   flow_direction_y, flow_direction_z, ... ) where flow_direction is
   a unit vector.
   Mass Flow: (inlet marker, density, velocity magnitude, flow_direction_x,
   flow_direction_y, flow_direction_z, ... ) where flow_direction is
   a unit vector. \ingroup Config*/
  AddInletOption("MARKER_INLET", nMarkerInlet, markerInlet, inletTtotal, inletPtotal, inletFlowDir);
  /*!\brief MARKER_INLET_SPECIES \n DESCRIPTION: Inlet Species boundary marker(s) with the following format
   Inlet Species: (inlet_marker, Species1, Species2, ..., SpeciesN-1, inlet_marker2, Species1, Species2, ...) */
  AddInletSpeciesOption("MARKER_INLET_SPECIES", nMarkerInletSpecies, markerInletSpecies, inletSpeciesVal,
                        nSpeciesPerInlet);
  /*!\brief MARKER_INLET_TURBULENT \n DESCRIPTION: Inlet Turbulence boundary marker(s) with the following format
   Inlet Turbulent: (inlet_marker, TurbulentIntensity1, ViscosityRatio1, inlet_marker2, TurbulentIntensity2,
   ViscosityRatio2, ...) */
  AddInletTurbOption("MARKER_INLET_TURBULENT", nMarkerInletTurb, markerInletTurb, inletTurbVal, nTurbProperties);
  /*!\brief MARKER_RIEMANN \n DESCRIPTION: Riemann boundary marker(s) with the following formats, a unit vector.
   * \n OPTIONS: See \link Riemann_Map \endlink. The variables indicated by the option and the flow direction unit
   * vector must be specified. \ingroup Config*/
  AddRiemannOption("MARKER_RIEMANN", nMarkerRiemann, markerRiemann, kindDataRiemann, RIEMANN_MAP, riemannVar1,
                   riemannVar2, riemannFlowDir);
  /*!\brief MARKER_WALL_SPECIES \n DESCRIPTION: Wall species boundary marker(s) with the following format:
   * (marker_name, BC_TYPE, value, BC_TYPE, value, ...) where BC_TYPE is either FLUX (Neumann) or VALUE (Dirichlet).
   * Each marker must specify the same number of species (N species per marker).
   * \n OPTIONS: See \link Wall_Map \endlink. \ingroup Config*/
  AddWallSpeciesOption("MARKER_WALL_SPECIES", nMarkerWallSpecies, markerWallSpecies, kindWallSpecies, WALL_MAP,
                       wallSpeciesVal, nSpeciesPerWall);
  /*!\brief MARKER_GILES \n DESCRIPTION: Giles boundary marker(s) with the following formats, a unit vector. */
  /* \n OPTIONS: See \link Giles_Map \endlink. The variables indicated by the option and the flow direction unit vector
   * must be specified. \ingroup Config*/
  AddGilesOption("MARKER_GILES", nMarkerGiles, markerGiles, kindDataGiles, GILES_MAP, gilesVar1, gilesVar2,
                 gilesFlowDir, relaxFactorAverage, relaxFactorFourier);
  /*!\brief SPATIAL_FOURIER \n DESCRIPTION: Option to compute the spatial fourier trasformation for the Giles BC. */
  AddBoolOption("SPATIAL_FOURIER", spatialFourier, false);
  /*!\brief GILES_EXTRA_RELAXFACTOR \n DESCRIPTION: the 1st coeff the value of the under relaxation factor to apply to
   * the shroud and hub, the 2nd coefficient is the the percentage of span-wise height influenced by this extra under
   * relaxation factor.*/
  extrarelfac[0] = 0.1;
  extrarelfac[1] = 0.1;
  AddDoubleArrayOption("GILES_EXTRA_RELAXFACTOR", 2, false, extrarelfac);
  /*!\brief AVERAGE_PROCESS_TYPE \n DESCRIPTION: types of mixing process for averaging quantities at the boundaries.
    \n OPTIONS: see \link MixingProcess_Map \endlink \n DEFAULT: AREA_AVERAGE \ingroup Config*/
  AddEnumOption("MIXINGPLANE_INTERFACE_KIND", kindMixingPlaneInterface, MIXING_PLANE_INTERFACE_MAP, NEAREST_SPAN);
  /*!\brief AVERAGE_PROCESS_KIND \n DESCRIPTION: types of mixing process for averaging quantities at the boundaries.
    \n OPTIONS: see \link MixingProcess_Map \endlink \n DEFAULT: AREA_AVERAGE \ingroup Config*/
  AddEnumOption("AVERAGE_PROCESS_KIND", kindAverageProcess, AVERAGE_PROCESS_MAP, AREA);
  /*!\brief PERFORMANCE_AVERAGE_PROCESS_KIND \n DESCRIPTION: types of mixing process for averaging quantities at the
     boundaries for performance computation. \n OPTIONS: see \link MixingProcess_Map \endlink \n DEFAULT: AREA_AVERAGE
     \ingroup Config*/
  AddEnumOption("PERFORMANCE_AVERAGE_PROCESS_KIND", kindPerformanceAverageProcess, AVERAGE_PROCESS_MAP, AREA);
  mixedoutCoeff[0] = 1.0;
  mixedoutCoeff[1] = 1.0E-05;
  mixedoutCoeff[2] = 15.0;
  /*!\brief MIXEDOUT_COEFF \n DESCRIPTION: the 1st coeff is an under relaxation factor for the Newton method,
   * the 2nd coefficient is the tolerance for the Newton method, 3rd coefficient is the maximum number of
   * iteration for the Newton Method.*/
  AddDoubleArrayOption("MIXEDOUT_COEFF", 3, false, mixedoutCoeff);
  /*!\brief RAMP_MOTION_FRAME\n DESCRIPTION: option to ramp up or down the frame of motion velocity value*/
  AddBoolOption("RAMP_MOTION_FRAME", rampMotionFrame, false);
  rampMotionFrameCoeff[0] = 100.0;
  rampMotionFrameCoeff[1] = 1.0;
  rampMotionFrameCoeff[2] = 1000.0;
  /*!\brief RAMP_MOTION_FRAME_COEFF \n DESCRIPTION: the 1st coeff is the staring outlet value,
   * the 2nd coeff is the number of iterations for the update, 3rd is the number of total iteration till reaching the
   * final outlet pressure value */
  AddDoubleArrayOption("RAMP_MOTION_FRAME_COEFF", 3, false, rampMotionFrameCoeff);
  /* DESCRIPTION: AVERAGE_MACH_LIMIT is a limit value for average procedure based on the mass flux. */
  AddDoubleOption("AVERAGE_MACH_LIMIT", averageMachLimit, 0.03);
  /*!\brief RAMP_OUTLET\n DESCRIPTION: option to ramp up or down the Giles outlet value*/
  AddBoolOption("RAMP_OUTLET", rampOutlet, false);
  rampOutletCoeff[0] = 100000.0;
  rampOutletCoeff[1] = 1.0;
  rampOutletCoeff[2] = 1000.0;
  /*!\brief RAMP_OUTLET_COEFF \n DESCRIPTION: the 1st coeff is the staring outlet value,
   * the 2nd coeff is the number of iterations for the update, 3rd is the number of total iteration till reaching the
   * final outlet pressure value */
  AddDoubleArrayOption("RAMP_OUTLET_COEFF", 3, false, rampOutletCoeff);
  /*!\brief MARKER_MIXINGPLANE \n DESCRIPTION: Identify the boundaries in which the mixing plane is applied. \ingroup
   * Config*/
  AddStringListOption("MARKER_MIXINGPLANE_INTERFACE", nMarkerMixingPlaneInterface, markerMixingPlaneInterface);
  /*!\brief TURBULENT_MIXINGPLANE \n DESCRIPTION: Activate mixing plane also for turbulent quantities \ingroup Config*/
  AddBoolOption("TURBULENT_MIXINGPLANE", turbMixingPlane, false);
  /*!\brief RELATIVE_FRAME_SLIDINGPLANE \n DESCRIPTION: Activate sliding plane for relative frame \ingroup Config*/
  AddBoolOption("RELATIVE_FRAME_SLIDINGPLANE", relFrameSlidingPlane, false);
  /*!\brief MARKER_TURBOMACHINERY \n DESCRIPTION: Identify the boundaries for which the turbomachinery settings are
   * applied. \ingroup Config*/
  AddTurboPerfOption("MARKER_TURBOMACHINERY", nMarkerTurbomachinery, markerTurboBoundIn, markerTurboBoundOut,
                     markerTurbomachinery);
  /*!\brief NUM_SPANWISE_SECTIONS \n DESCRIPTION: Integer number of spanwise sections to compute 3D turbo BC and
   * Performance for turbomachinery */
  AddUnsignedShortOption("NUM_SPANWISE_SECTIONS", nSpanWiseSectionsUser, 1);
  /*!\brief SPANWISE_KIND \n DESCRIPTION: type of algorithm to identify the span-wise sections at the turbo boundaries.
   \n OPTIONS: see \link SpanWise_Map \endlink \n Default: AUTOMATIC */
  AddEnumOption("SPANWISE_KIND", kindSpanWise, SPAN_WISE_MAP, AUTOMATIC);
  /*!\brief TURBOMACHINERY_KIND \n DESCRIPTION: types of turbomachinery architecture.
      \n OPTIONS: see \link TurboMachinery_Map \endlink \n Default: AXIAL */
  AddEnumListOption("TURBOMACHINERY_KIND", nTurboMachineryKind, kindTurboMachinery, TURBO_MACHINERY_MAP);
  /*!\brief TURBOMACHINERY_KIND \n DESCRIPTION: types of turbomachynery Performance Calculations.
    \n OPTIONS: see \link TurboPerfKind_Map \endlink \n Default: TURBINE */
  AddEnumListOption("TURBO_PERF_KIND", nTurboMachineryKind, kindTurboPerf, TURBO_PERF_KIND_MAP);
  /*!\brief MARKER_SHROUD \n DESCRIPTION: markers in which velocity is forced to 0.0.
   * \n Format: (shroud1, shroud2, ...)*/
  AddStringListOption("MARKER_SHROUD", nMarkerShroud, markerShroud);
  /*!\brief MARKER_SUPERSONIC_INLET  \n DESCRIPTION: Supersonic inlet boundary marker(s)
   * \n   Format: (inlet marker, temperature, static pressure, velocity_x,   velocity_y, velocity_z, ... ), i.e.
   * primitive variables specified. \ingroup Config*/
  AddInletOption("MARKER_SUPERSONIC_INLET", nMarkerSupersonicInlet, markerSupersonicInlet, inletTemperature,
                 inletPressure, inletVelocity);
  /*!\brief MARKER_SUPERSONIC_OUTLET \n DESCRIPTION: Supersonic outlet boundary marker(s) \ingroup Config*/
  AddStringListOption("MARKER_SUPERSONIC_OUTLET", nMarkerSupersonicOutlet, markerSupersonicOutlet);
  /*!\brief MARKER_OUTLET  \n DESCRIPTION: Outlet boundary marker(s)\n
   Format: ( outlet marker, back pressure (static), ... ) \ingroup Config*/
  AddStringDoubleListOption("MARKER_OUTLET", nMarkerOutlet, markerOutlet, outletPressure);
  /*!\brief INC_INLET_TYPE \n DESCRIPTION: List of outlet types for incompressible flows. List length must match number
   * of inlet markers. Options: PRESSURE_OUTLET, MASS_FLOW_OUTLET. \ingroup Config*/
  AddEnumListOption("INC_OUTLET_TYPE", nIncOutlet, kindIncOutlet, INC_OUTLET_MAP);
  /*!\brief MARKER_ISOTHERMAL DESCRIPTION: Isothermal wall boundary marker(s)\n
   * Format: ( isothermal marker, wall temperature (static), ... ) \ingroup Config  */
  AddStringDoubleListOption("MARKER_ISOTHERMAL", nMarkerIsothermal, markerIsothermal, isothermalTemperature);
  /*!\brief MARKER_HEATFLUX  \n DESCRIPTION: Specified heat flux wall boundary marker(s)
   Format: ( Heat flux marker, wall heat flux (static), ... ) \ingroup Config*/
  AddStringDoubleListOption("MARKER_HEATFLUX", nMarkerHeatFlux, markerHeatFlux, heatFlux);
  /*!\brief INTEGRATED_HEATFLUX \n DESCRIPTION: Prescribe Heatflux in [W] instead of [W/m^2] \ingroup Config \default
   * false */
  AddBoolOption("INTEGRATED_HEATFLUX", integratedHeatFlux, false);
  /*!\brief MARKER_HEATTRANSFER DESCRIPTION: Heat flux with specified heat transfer coefficient boundary marker(s)\n
   * Format: ( Heat transfer marker, heat transfer coefficient, wall temperature (static), ... ) \ingroup Config  */
  AddExhaustOption("MARKER_HEATTRANSFER", nMarkerHeatTransfer, markerHeatTransfer, heatTransferCoeff,
                   heatTransferWallTemp);
  /*!\brief Smoluchowski/Maxwell wall boundary marker(s)  \n DESCRIPTION: Slip velocity and temperature jump wall
   boundary marker(s) Format: ( Heat flux marker,  wall temperature (static), momentum accomodation coefficient, thermal
   accomodation coefficient ... ) \ingroup Config*/
  AddStringDoubleListOption("MARKER_SMOLUCHOWSKI_MAXWELL", nMarkerSmoluchowskiMaxwell, markerSmoluchowskiMaxwell,
                            isothermalTemperature);  // Missing TMAC and TAC
  /*!\brief WALL_ROUGHNESS  \n DESCRIPTION: Specified roughness heights at wall boundary marker(s)
   Format: ( Wall marker, roughness_height (static), ... ) \ingroup Config*/
  AddStringDoubleListOption("WALL_ROUGHNESS", nRoughWall, markerRoughWall, roughnessHeight);
  /*!\brief MARKER_ENGINE_INFLOW  \n DESCRIPTION: Engine inflow boundary marker(s)
   Format: ( nacelle inflow marker, fan face Mach, ... ) \ingroup Config*/
  AddStringDoubleListOption("MARKER_ENGINE_INFLOW", nMarkerEngineInflow, markerEngineInflow, engineInflowTarget);
  /* DESCRIPTION: Highlite area */
  AddDoubleOption("HIGHLITE_AREA", highliteArea, 1.0);
  /* DESCRIPTION: Fan poly efficiency */
  AddDoubleOption("FAN_POLY_EFF", fanPolyEff, 1.0);
  /*!\brief SUBSONIC_ENGINE\n DESCRIPTION: Engine subsonic intake region \ingroup Config*/
  AddBoolOption("SUBSONIC_ENGINE", subsonicEngine, false);
  /* DESCRIPTION: Actuator disk double surface */
  AddBoolOption("ACTDISK_DOUBLE_SURFACE", actDiskDoubleSurface, false);

  /* DESCRIPTION: Propeller blade angle for actuator disk BEM.*/
  AddDoubleOption("BEM_PROP_BLADE_ANGLE", bemBladeAngle, 23.9);
  /* DESCRIPTION: Propeller file name for actuator disk BEM.*/
  AddStringOption("BEM_PROP_FILENAME", bemPropFilename, string("prop_geom_alfclcd_data.txt"));
  /* DESCRIPTION: Frequency for updating actuator disk with BEM.*/
  AddUnsignedShortOption("BEM_FREQ", actDiskBemFrequency, 40);

  /* DESCRIPTION: Only half engine is in the computational grid */
  AddBoolOption("ENGINE_HALF_MODEL", engineHalfModel, false);
  /* DESCRIPTION: Actuator disk SU2_DEF */
  AddBoolOption("ACTDISK_SU2_DEF", actDiskSU2DEF, false);
  /* DESCRIPTION: Definition of the distortion rack (radial number of proves / circumferential density (degree) */
  distortion[0] = 5.0;
  distortion[1] = 15.0;
  AddDoubleArrayOption("DISTORTION_RACK", 2, false, distortion);
  /* DESCRIPTION: Values of the box to impose a subsonic nacellle (mach, Pressure, Temperature) */
  engVal[0] = 0.0;
  engVal[1] = 0.0;
  engVal[2] = 0.0;
  engVal[3] = 0.0;
  engVal[4] = 0.0;
  AddDoubleArrayOption("SUBSONIC_ENGINE_VALUES", 5, false, engVal);
  /* DESCRIPTION: Coordinates of the box to impose a subsonic nacellle cylinder (Xmin, Ymin, Zmin, Xmax, Ymax, Zmax,
   * Radius) */
  engCyl[0] = 0.0;
  engCyl[1] = 0.0;
  engCyl[2] = 0.0;
  engCyl[3] = 1E15;
  engCyl[4] = 1E15;
  engCyl[5] = 1E15;
  engCyl[6] = 1E15;
  AddDoubleArrayOption("SUBSONIC_ENGINE_CYL", 7, false, engCyl);
  /* DESCRIPTION: Engine exhaust boundary marker(s)
   Format: (nacelle exhaust marker, total nozzle temp, total nozzle pressure, ... )*/
  AddExhaustOption("MARKER_ENGINE_EXHAUST", nMarkerEngineExhaust, markerEngineExhaust, exhaustTemperatureTarget,
                   exhaustPressureTarget);
  /* DESCRIPTION: Clamped boundary marker(s) */
  AddStringListOption("MARKER_CLAMPED", nMarkerClamped, markerClamped);
  /* DESCRIPTION: Displacement boundary marker(s) */
  AddStringDoubleListOption("MARKER_NORMAL_DISPL", nMarkerDisplacement, markerDisplacement, displValue);
  /* DESCRIPTION: Load boundary marker(s) - uniform pressure in Pa */
  AddStringDoubleListOption("MARKER_PRESSURE", nMarkerLoad, markerLoad, loadValue);
  /* DESCRIPTION: Load boundary marker(s) */
  AddStringDoubleListOption("MARKER_DAMPER", nMarkerDamper, markerDamper, damperConstant);
  /* DESCRIPTION: Load boundary marker(s)
   Format: (inlet marker, load, multiplier, dir_x, dir_y, dir_z, ... ), i.e. primitive variables specified. */
  AddInletOption("MARKER_LOAD", nMarkerLoadDir, markerLoadDir, loadDirValue, loadDirMultiplier, loadDir);
  /* DESCRIPTION: Load boundary marker(s)
   Format: (inlet marker, load, multiplier, dir_x, dir_y, dir_z, ... ), i.e. primitive variables specified. */
  AddInletOption("MARKER_DISPLACEMENT", nMarkerDispDir, markerDispDir, dispDirValue, dispDirMultiplier, dispDir);
  /*!\brief SINE_LOAD\n DESCRIPTION: option to apply the load as a sine*/
  AddBoolOption("SINE_LOAD", sineLoad, false);
  sineloadCoeff[0] = 0.0;
  sineloadCoeff[1] = 0.0;
  sineloadCoeff[2] = 0.0;
  /*!\brief SINE_LOAD_COEFF \n DESCRIPTION: the 1st coeff is the amplitude, the 2nd is the frequency, 3rd is the phase
   * in radians */
  AddDoubleArrayOption("SINE_LOAD_COEFF", 3, false, sineloadCoeff);
  /*!\brief RAMP_AND_RELEASE\n DESCRIPTION: release the load after applying the ramp*/
  AddBoolOption("RAMP_AND_RELEASE_LOAD", rampAndRelease, false);

  /* DESCRIPTION: Evaluation frequency for Engine and Actuator disk markers. */
  AddUnsignedLongOption("BC_EVAL_FREQ", bcEvalFreq, 40);
  /* DESCRIPTION: Damping factor for engine inlet condition */
  AddDoubleOption("DAMP_ENGINE_INFLOW", dampEngineInflow, 0.95);
  /* DESCRIPTION: Damping factor for engine exhaust condition */
  AddDoubleOption("DAMP_ENGINE_EXHAUST", dampEngineExhaust, 0.95);
  /*!\brief ENGINE_INFLOW_TYPE  \n DESCRIPTION: Inlet boundary type \n OPTIONS: see \link Engine_Inflow_Map \endlink \n
   * Default: FAN_FACE_MACH \ingroup Config*/
  AddEnumOption("ENGINE_INFLOW_TYPE", kindEngineInflow, ENGINE_INFLOW_MAP, FAN_FACE_MACH);
  /* DESCRIPTION: Evaluate a problem with engines */
  AddBoolOption("ENGINE", engine, false);
  /* DESCRIPTION: Use exhaust mass flow as inlet mass flow. */
  AddBoolOption("ENGINE_EXHAUST_TO_INLET", out2inMdotEngine, false);

  /* DESCRIPTION:  Sharpness coefficient for the buffet sensor */
  AddDoubleOption("BUFFET_K", buffetK, 10.0);
  /* DESCRIPTION:  Offset parameter for the buffet sensor */
  AddDoubleOption("BUFFET_LAMBDA", buffetLambda, 0.0);

  /* DESCRIPTION: Use a Newton-Krylov method. */
  AddBoolOption("NEWTON_KRYLOV", newtonKrylov, false);
  /* DESCRIPTION: Integer parameters {startup iters, precond iters, initial tolerance relaxation}. */
  AddUShortArrayOption("NEWTON_KRYLOV_IPARAM", nkIntParam.size(), true, nkIntParam.data());
  /* DESCRIPTION: Double parameters {startup residual drop, precond tolerance, full tolerance residual drop, findiff
   * step, NK relaxation}. */
  AddDoubleArrayOption("NEWTON_KRYLOV_DPARAM", nkDblParam.size(), true, nkDblParam.data());

  /* DESCRIPTION: Number of samples for quasi-Newton methods. */
  AddUnsignedShortOption("QUASI_NEWTON_NUM_SAMPLES", nQuasiNewtonSamples, 0);
  /* DESCRIPTION: Whether to use vectorized numerical schemes, less robust against transients. */
  AddBoolOption("USE_VECTORIZATION", useVectorization, false);

  /*!\par CONFIG_CATEGORY: Time-marching \ingroup Config*/
  /*--- Options related to time-marching ---*/

  /* DESCRIPTION: Unsteady simulation  */
  AddEnumOption("TIME_MARCHING", timeMarching, TIME_MARCHING_MAP, TimeMarching::STEADY);
  /* DESCRIPTION:  Courant-Friedrichs-Lewy condition of the finest grid */
  AddDoubleOption("CFL_NUMBER", cflFineGrid, 1.25);
  /* DESCRIPTION:  Max time step in local time stepping simulations */
  AddDoubleOption("MAX_DELTA_TIME", maxDeltaTime, 1000000);
  /* !\brief OUTLIER_MITIGATION_PARAM
   * DESCRIPTION: Parameters of the outlier mitigation strategy: start iteration, update frequency, print frequency,
   * and number of standard deviations (N * sigma) to identify outliers statistically. \ingroup Config*/
  outlierMitigationParam[0] = 999999;
  outlierMitigationParam[1] = 5;
  outlierMitigationParam[2] = 2;
  outlierMitigationParam[3] = 5;
  AddULongArrayOption("OUTLIER_MITIGATION_PARAM", 4, true, outlierMitigationParam);
  /* DESCRIPTION: Activate The adaptive CFL number. */
  AddBoolOption("CFL_ADAPT", cflAdapt, false);
  /* !\brief CFL_ADAPT_PARAM
   * DESCRIPTION: Parameters of the adaptive CFL number (factor down, factor up, CFL limit (min and max)[, acceptable
   * linear residual][, starting iteration]). Parameters in square brackets are optional, parameter "starting iteration"
   * only valid with parameter "acceptable linear residual". Factor down generally <1.0, factor up generally > 1.0 to
   * cause the CFL to increase when the under-relaxation parameter is 1.0 and to decrease when the under-relaxation
   * parameter is less than 0.1. Factor is multiplicative. \ingroup Config*/
  defaultCflAdapt[0] = 0.1;
  defaultCflAdapt[1] = 1.2;
  defaultCflAdapt[2] = 10.0;
  defaultCflAdapt[3] = 100.0;
  defaultCflAdapt[4] = 0.001;
  defaultCflAdapt[5] = 0.0;
  AddDoubleListOption("CFL_ADAPT_PARAM", nCFLAdaptParam, cflAdaptParam);
  /* DESCRIPTION: Reduction factor of the CFL coefficient in the adjoint problem */
  AddDoubleOption("CFL_REDUCTION_ADJFLOW", cflRedCoeffAdjFlow, 0.8);
  /* DESCRIPTION: Reduction factor of the CFL coefficient in the level set problem */
  AddDoubleOption("CFL_REDUCTION_TURB", cflRedCoeffTurb, 1.0);
  /* DESCRIPTION: Reduction factor of the CFL coefficient in the turbulent adjoint problem */
  AddDoubleOption("CFL_REDUCTION_ADJTURB", cflRedCoeffAdjTurb, 1.0);
  /*!\brief CFL_REDUCTION_SPECIES \n DESCRIPTION: Reduction factor of the CFL coefficient in the species problem \n
   * DEFAULT: 1.0 */
  AddDoubleOption("CFL_REDUCTION_SPECIES", cflRedCoeffSpecies, 1.0);
  /* DESCRIPTION: External iteration offset due to restart */
  AddUnsignedLongOption("EXT_ITER_OFFSET", extIterOffSet, 0);
  // these options share nRKStep as their size, which is not a good idea in general
  /* DESCRIPTION: Runge-Kutta alpha coefficients */
  AddDoubleListOption("RK_ALPHA_COEFF", nRKStep, rkAlphaStep);
  /* DESCRIPTION: Number of time levels for time accurate local time stepping. */
  AddUnsignedShortOption("LEVELS_TIME_ACCURATE_LTS", nLevelsTimeAccurateLTS, 1);
  /* DESCRIPTION: Number of time DOFs used in the predictor step of ADER-DG. */
  AddUnsignedShortOption("TIME_DOFS_ADER_DG", nTimeDOFsADERDG, 2);
  /* DESCRIPTION: Unsteady Courant-Friedrichs-Lewy number of the finest grid */
  AddDoubleOption("UNST_CFL_NUMBER", unstCFL, 0.0);
  /* DESCRIPTION: Integer number of periodic time instances for Harmonic Balance */
  AddUnsignedShortOption("TIME_INSTANCES", nTimeInstances, 1);
  /* DESCRIPTION: Time period for Harmonic Balance wihtout moving meshes */
  AddDoubleOption("HB_PERIOD", harmonicBalancePeriod, -1.0);
  /* DESCRIPTION:  Turn on/off harmonic balance preconditioning */
  AddBoolOption("HB_PRECONDITION", hbPrecondition, false);
  /* DESCRIPTION: Starting direct solver iteration for the unsteady adjoint */
  AddLongOption("UNST_ADJOINT_ITER", unstAdjointIter, 0);
  /* DESCRIPTION: Number of iterations to average the objective */
  AddLongOption("ITER_AVERAGE_OBJ", iterAvgObjective, 0);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_FLOW", kindTimeIntSchemeFlow, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_FEM_FLOW", kindTimeIntSchemeFEMFlow, TIME_INT_MAP, RUNGE_KUTTA_EXPLICIT);
  /* DESCRIPTION: ADER-DG predictor step */
  AddEnumOption("ADER_PREDICTOR", kindADERPredictor, ADER_PREDICTOR_MAP, ADER_ALIASED_PREDICTOR);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_ADJFLOW", kindTimeIntSchemeAdjFlow, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_TURB", kindTimeIntSchemeTurb, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_ADJTURB", kindTimeIntSchemeAdjTurb, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization for species equations */
  AddEnumOption("TIME_DISCRE_SPECIES", kindTimeIntSchemeSpecies, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_FEA", kindTimeIntSchemeFEA, TIME_INT_MAP_FEA, StructTimeInt::NEWMARK_IMPLICIT);
  /* DESCRIPTION: Time discretization for radiation problems*/
  AddEnumOption("TIME_DISCRE_RADIATION", kindTimeIntSchemeRadiation, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIME_DISCRE_HEAT", kindTimeIntSchemeHeat, TIME_INT_MAP, EULER_IMPLICIT);
  /* DESCRIPTION: Time discretization */
  AddEnumOption("TIMESTEP_HEAT", kindTimeStepHeat, HEAT_TIME_STEP_MAP, MINIMUM);

  /*!\par CONFIG_CATEGORY: Linear solver definition \ingroup Config*/
  /*--- Options related to the linear solvers ---*/

  /*!\brief LINEAR_SOLVER
   *  \n DESCRIPTION: Linear solver for the implicit, mesh deformation, or discrete adjoint systems \n OPTIONS: see
   * \link Linear_Solver_Map \endlink \n DEFAULT: FGMRES \ingroup Config*/
  AddEnumOption("LINEAR_SOLVER", kindLinearSolver, LINEAR_SOLVER_MAP, FGMRES);
  /*!\brief LINEAR_SOLVER_PREC
   *  \n DESCRIPTION: Preconditioner for the Krylov linear solvers \n OPTIONS: see \link Linear_Solver_Prec_Map \endlink
   * \n DEFAULT: LU_SGS \ingroup Config*/
  AddEnumOption("LINEAR_SOLVER_PREC", kindLinearSolverPrec, LINEAR_SOLVER_PREC_MAP, ILU);
  /* DESCRIPTION: Minimum error threshold for the linear solver for the implicit formulation */
  AddDoubleOption("LINEAR_SOLVER_ERROR", linearSolverError, 1E-6);
  /* DESCRIPTION: Maximum number of iterations of the linear solver for the implicit formulation */
  AddUnsignedLongOption("LINEAR_SOLVER_ITER", linearSolverIter, 10);
  /*!\brief LINEAR_SOLVER
   *  \n DESCRIPTION: Linear solver for the poisson system \n OPTIONS: see \link Linear_Solver_Map \endlink \n DEFAULT:
   * FGMRES \ingroup Config*/
  AddEnumOption("POISSON_LINEAR_SOLVER", kindPoissonLinearSolver, LINEAR_SOLVER_MAP, FGMRES);
  /*!\brief LINEAR_SOLVER_PREC
   *  \n DESCRIPTION: Preconditioner for the Krylov linear solvers \n OPTIONS: see \link Linear_Solver_Prec_Map \endlink
   * \n DEFAULT: LU_SGS \ingroup Config*/
  AddEnumOption("POISSON_LINEAR_SOLVER_PREC", kindPoissonLinearSolverPrec, LINEAR_SOLVER_PREC_MAP, ILU);
  /* DESCRIPTION: Minimum error threshold for the poisson linear solver */
  AddDoubleOption("POISSON_LINEAR_SOLVER_ERROR", poissonLinearSolverError, 1E-6);
  /* DESCRIPTION: Maximum number of iterations of the poisson linear solver */
  AddUnsignedLongOption("POISSON_LINEAR_SOLVER_ITER", poissonLinearSolverIter, 10);
  /* DESCRIPTION: Fill in level for the ILU preconditioner */
  AddUnsignedShortOption("LINEAR_SOLVER_ILU_FILL_IN", iluOptions.fillIn, 0);
  /* DESCRIPTION: Use level scheduling for OMP parallelization of the ILU preconditioner */
  AddBoolOption("LINEAR_SOLVER_ILU_LEVEL_SCHEDULING", iluOptions.levelScheduling, false);
  /* DESCRIPTION: Number of colored Gauss-Seidel sweeps used to build the GPU ILU factorization */
  AddUnsignedShortOption("LINEAR_SOLVER_ILU_GPU_SWEEPS", iluOptions.gpuSweeps, 2);
  /* DESCRIPTION: Maximum number of iterations of the linear solver for the implicit formulation */
  AddUnsignedLongOption("LINEAR_SOLVER_RESTART_FREQUENCY", linearSolverRestartFrequency, 10);
  /* DESCRIPTION: Number of vectors used for deflated restarts */
  AddUnsignedLongOption("LINEAR_SOLVER_RESTART_DEFLATION", linearSolverRestartDeflation, 4);
  /* DESCRIPTION: Relaxation factor for iterative linear smoothers (SMOOTHER_ILU/JACOBI/LU-SGS/LINELET) */
  AddDoubleOption("LINEAR_SOLVER_SMOOTHER_RELAXATION", linearSolverSmootherRelaxation, 1.0);
  /* DESCRIPTION: Custom number of threads used for additive domain decomposition for ILU and LU_SGS (0 is "auto"). */
  AddUnsignedLongOption("LINEAR_SOLVER_PREC_THREADS", linearSolverPrecThreads, 0);
  /* DESCRIPTION: Use an inner linear solver. */
  AddEnumOption("LINEAR_SOLVER_INNER", kindLinearSolverInner, INNER_LINEAR_SOLVER_MAP, LinearSolverInner::NONE);
  /* DESCRIPTION: Relaxation of the pressure corrections for the SIMPLE algorithm */
  AddDoubleOption("RELAXATION_FACTOR_PRESSURE", simpleOptions.relaxationFactorPressure, 1.0);
  /* DESCRIPTION: Removal factor for the transient term in the momentum coefficients for the poisson solver. */
  AddDoubleOption("TRANSIENT_TERM_REMOVAL_FACTOR", simpleOptions.transientTermRemovalFactor, 0.0);
  /*!\DESCRIPTION: Automatically compute relaxation factors for flow corrections in the SIMPLE algorithm */
  AddBoolOption("USE_AUTOMATIC_RELAXATION_FACTORS", simpleOptions.automaticRelaxationFactors, false);
  /* DESCRIPTION: Number of corrections in the PISO algorithm (pressure based). */
  AddUnsignedShortOption("PISO_CORRECTIONS", simpleOptions.nCorrectionsPISO, 1);
  /* DESCRIPTION: Relaxation factor for updates of adjoint variables. */
  AddDoubleOption("RELAXATION_FACTOR_ADJOINT", relaxationFactorAdjoint, 1.0);
  /* DESCRIPTION: Relaxation of the CHT coupling */
  AddDoubleOption("RELAXATION_FACTOR_CHT", relaxationFactorCHT, 1.0);
  /* DESCRIPTION: MSW alpha coefficient */
  AddDoubleOption("MSW_ALPHA", mswAlpha, 5.0);
  /* DESCRIPTION: Roe coefficient */
  AddDoubleOption("ROE_KAPPA", roeKappa, 0.5);
  /* DESCRIPTION: Roe-Turkel preconditioning for low Mach number flows */
  AddBoolOption("LOW_MACH_PREC", lowMachPrecon, false);
  /* DESCRIPTION: Post-reconstruction correction for low Mach number flows */
  AddBoolOption("LOW_MACH_CORR", lowMachCorr, false);
  /* DESCRIPTION: Minimum value for beta for the Roe-Turkel preconditioner */
  AddDoubleOption("MIN_ROE_TURKEL_PREC", minBetaRoeTurkel, 0.01);
  /* DESCRIPTION: Maximum value for beta for the Roe-Turkel preconditioner */
  AddDoubleOption("MAX_ROE_TURKEL_PREC", maxBetaRoeTurkel, 0.2);
  /* DESCRIPTION: Entropy fix factor */
  AddDoubleOption("ENTROPY_FIX_COEFF", entropyFixCoeff, 0.001);
  /* DESCRIPTION: Linear solver for the discete adjoint systems */
  AddEnumOption("DISCADJ_LIN_SOLVER", kindDiscAdjLinearSolver, LINEAR_SOLVER_MAP, FGMRES);
  /* DESCRIPTION: Preconditioner for the discrete adjoint Krylov linear solvers */
  AddEnumOption("DISCADJ_LIN_PREC", kindDiscAdjLinearPrec, LINEAR_SOLVER_PREC_MAP, ILU);

  /* DESCRIPTION: Maximum update ratio value for flow density and energy variables */
  AddDoubleOption("MAX_UPDATE_FLOW", maxUpdateFlow, 0.2);
  /* DESCRIPTION: Maximum update ratio value for SA turbulence variable nu_tilde */
  AddDoubleOption("MAX_UPDATE_SA", maxUpdateSA, 0.99);
  /* DESCRIPTION: Maximum update ratio value for SST turbulence variables TKE and Omega */
  AddDoubleOption("MAX_UPDATE_SST", maxUpdateSST, 1.0);

  /*!\par CONFIG_CATEGORY: Convergence\ingroup Config*/
  /*--- Options related to convergence ---*/

  /*!\brief CONV_FIELD\n DESCRIPTION: Output field to monitor \n Default: depends on solver \ingroup Config*/
  AddStringListOption("CONV_FIELD", nConvField, convField);
  /*!\brief CONV_RESIDUAL_MINVAL\n DESCRIPTION: Min value of the residual (log10 of the residual)\n DEFAULT: -14.0
   * \ingroup Config*/
  AddDoubleOption("CONV_RESIDUAL_MINVAL", minLogResidual, -14.0);
  /*!\brief CONV_STARTITER\n DESCRIPTION: Iteration number to begin convergence monitoring\n DEFAULT: 5 \ingroup
   * Config*/
  AddUnsignedLongOption("CONV_STARTITER", startConvIter, 5);
  /*!\brief CONV_CAUCHY_ELEMS\n DESCRIPTION: Number of elements to apply the criteria. \n DEFAULT 100 \ingroup Config*/
  AddUnsignedShortOption("CONV_CAUCHY_ELEMS", cauchyElems, 100);
  /*!\brief CONV_CAUCHY_EPS\n DESCRIPTION: Epsilon to control the series convergence \n DEFAULT: 1e-10 \ingroup Config*/
  AddDoubleOption("CONV_CAUCHY_EPS", cauchyEps, 1E-10);

  /*!\brief CONV_WINDOW_STARTITER\n DESCRIPTION: Iteration number after START_ITER_WND  to begin convergence
   * monitoring\n DEFAULT: 15 \ingroup Config*/
  AddUnsignedLongOption("CONV_WINDOW_STARTITER", wndStartConvIter, 15);
  /*!\brief CONV_WINDOW_CAUCHY_EPS\n DESCRIPTION: Epsilon to control the series convergence \n DEFAULT: 1e-3 \ingroup
   * Config*/
  AddDoubleOption("CONV_WINDOW_CAUCHY_EPS", wndCauchyEps, 1E-3);
  /*!\brief CONV_WINDOW_CAUCHY_ELEMS\n DESCRIPTION: Number of elements to apply the criteria. \n DEFAULT 100 \ingroup
   * Config*/
  AddUnsignedShortOption("CONV_WINDOW_CAUCHY_ELEMS", wndCauchyElems, 100);
  /*!\brief WINDOW_CAUCHY_CRIT \n DESCRIPTION: Determines, if the cauchy convergence criterion should be used for
   * windowed time averaged objective functions*/
  AddBoolOption("WINDOW_CAUCHY_CRIT", wndCauchyCrit, false);
  /*!\brief CONV_WINDOW_FIELD
   * \n DESCRIPTION: Output fields  for the Cauchy criterium for the TIME iteration. The criterium is applied to the
   * windowed time average of the chosen funcion. */
  AddStringListOption("CONV_WINDOW_FIELD", nWndConvField, wndConvField);

  /*!\par CONFIG_CATEGORY: Multi-grid \ingroup Config*/
  /*!\brief MGLEVEL\n DESCRIPTION: Multi-grid Levels. DEFAULT: 0 \ingroup Config*/
  AddUnsignedShortOption("MGLEVEL", nMGLevels, 0);
  /*!\brief MGCYCLE\n DESCRIPTION: Multi-grid cycle. OPTIONS: See \link MG_Cycle_Map \endlink. Defualt V_CYCLE \ingroup
   * Config*/
  AddEnumOption("MGCYCLE", kindMGCycle, MG_CYCLE_MAP, MgCycle::V);
  /*!\brief MG_PRE_SMOOTH\n DESCRIPTION: Multi-grid pre-smoothing level \ingroup Config*/
  AddUShortListOption("MG_PRE_SMOOTH", nMGPreSmoothP, mgPreSmoothP);
  /*!\brief MG_POST_SMOOTH\n DESCRIPTION: Multi-grid post-smoothing level \ingroup Config*/
  AddUShortListOption("MG_POST_SMOOTH", nMGPostSmoothP, mgPostSmoothP);
  /*!\brief MG_CORRECTION_SMOOTH\n DESCRIPTION: Jacobi implicit smoothing of the correction \ingroup Config*/
  AddUShortListOption("MG_CORRECTION_SMOOTH", nMGCorrecSmoothP, mgCorrecSmoothP);
  /*!\brief MG_DAMP_RESTRICTION\n DESCRIPTION: Damping factor for the residual restriction. DEFAULT: 0.75 \ingroup
   * Config*/
  AddDoubleOption("MG_DAMP_RESTRICTION", dampResRestric, 0.5);
  /*!\brief MG_DAMP_PROLONGATION\n DESCRIPTION: Damping factor for the correction prolongation. DEFAULT 0.75 \ingroup
   * Config*/
  AddDoubleOption("MG_DAMP_PROLONGATION", dampCorrecProlong, 0.5);
  /*!\brief MG_SMOOTH_EARLY_EXIT\n DESCRIPTION: Enable early exit for MG smoothing when RMS drops below threshold.
   * DEFAULT: NO \ingroup Config*/
  AddBoolOption("MG_SMOOTH_EARLY_EXIT", mgOptions.mgSmoothEarlyExit, true);
  /*!\brief MG_SMOOTH_RES_THRESHOLD\n DESCRIPTION: Early exit smoothing when current_rms drops below threshold *
   * initial_rms. DEFAULT: 0.9 \ingroup Config*/
  AddDoubleOption("MG_SMOOTH_RES_THRESHOLD", mgOptions.mgSmoothResThreshold, 0.9);
  /*!\brief MG_SMOOTH_OUTPUT\n DESCRIPTION: Print compact per-cycle smoothing iteration summary. DEFAULT: NO \ingroup
   * Config*/
  AddBoolOption("MG_SMOOTH_OUTPUT", mgOptions.mgSmoothOutput, false);
  /*!\brief MG_SMOOTH_STAGNATION_TOL\n DESCRIPTION: Stop smoothing if current_rms >= previous_rms * this value.
   * Values < 1.0 enable early exit on stagnation, 1.0 only exits on defect growth. DEFAULT: 0.99 \ingroup Config*/
  AddDoubleOption("MG_SMOOTH_STAGNATION_TOL", mgOptions.mgSmoothStagnationTol, 0.99);
  /*!\brief MG_SMOOTH_COEFF\n DESCRIPTION: Smoothing coefficient for the correction prolongation Jacobi smoother.
   * DEFAULT: 1.25 \ingroup Config*/
  AddDoubleOption("MG_SMOOTH_COEFF", mgOptions.mgSmoothCoeff, 1.25);
  /*!\brief MG_MIN_MESHSIZE\n DESCRIPTION: Minimum number of CVs on the coarsest multigrid level, counted over the
   * whole level rather than per rank, so the hierarchy does not change with the number of ranks. DEFAULT: 500 \ingroup
   * Config*/
  AddUnsignedLongOption("MG_MIN_MESHSIZE", mgOptions.mgMinMeshSize, 500);
  /*!\brief MG_IMPLICIT_LINES\n DESCRIPTION: Pave the coarse grid with advancing fronts raised from boundaries
   * that carry a stretched layer normal to themselves. DEFAULT: NO \ingroup Config*/
  AddBoolOption("MG_IMPLICIT_LINES", mgOptions.mgImplicitLines, false);
  /*!\brief MG_STARTUP_ITER\n DESCRIPTION: Max number of iterations spent on each mesh during the Full
   * Multigrid (FMG) startup phase. DEFAULT: 100 \ingroup Config*/
  AddUnsignedLongOption("MG_STARTUP_ITER", mgOptions.mgStartupIter, 100);
  /*!\brief MG_STARTUP_CONVERGENCE\n DESCRIPTION: During the startup phase of Full-MG, leave the current level once
   * CONV_FIELD has dropped by this many orders of magnitude relative to its value when the level became active.
   * DEFAULT: -2 \ingroup Config*/
  AddDoubleOption("MG_STARTUP_CONVERGENCE", mgOptions.mgStartupConvergence, -2.0);
  /*!\brief MG_STARTUP_STAGNATION\n DESCRIPTION: Full-MG promotion on stagnation. If the active level's residual ratio
   * between successive iterations exceeds this value for MG_STARTUP_STAGNATION_ITER consecutive iterations, promote to
   * the next finer level without waiting out MG_STARTUP_ITER. 0 disables it. DEFAULT: 0.99 \ingroup Config*/
  AddDoubleOption("MG_STARTUP_STAGNATION", mgOptions.mgStartupStagnation, 0.99);
  /*!\brief MG_STARTUP_STAGNATION_ITER\n DESCRIPTION: Consecutive stalled iterations required before Full-MG promotes
   * on stagnation. 0 disables it, as MG_STARTUP_STAGNATION= 0 does. DEFAULT: 5 \ingroup Config*/
  AddUnsignedLongOption("MG_STARTUP_STAGNATION_ITER", mgOptions.mgStartupStagnationIter, 5);
  /*!\brief MG_CFL_SCALING\n DESCRIPTION: Per-level CFL scaling factors for coarse MG levels. Entry i is the ratio
   * CFL(i+1)/CFL(i). If fewer values than nMGLevels are given, the last value is repeated. DEFAULT: 0.25 (i.e., 1/4 per
   * level) \ingroup Config*/
  AddDoubleListOption("MG_CFL_SCALING", nMGCflScalingP, mgCflScalingP);

  /*!\par CONFIG_CATEGORY: Spatial Discretization \ingroup Config*/
  /*--- Options related to the spatial discretization ---*/

  /*!\brief NUM_METHOD_GRAD
   *  \n DESCRIPTION: Numerical method for spatial gradients \n OPTIONS: See \link Gradient_Map \endlink. \n DEFAULT:
   * WEIGHTED_LEAST_SQUARES. \ingroup Config*/
  AddEnumOption("NUM_METHOD_GRAD", kindGradientMethod, GRADIENT_MAP, WEIGHTED_LEAST_SQUARES);
  /*!\brief NUM_METHOD_GRAD
   *  \n DESCRIPTION: Numerical method for spatial gradients used only for upwind reconstruction \n OPTIONS: See \link
   * Gradient_Map \endlink. \n DEFAULT: NO_GRADIENT. \ingroup Config*/
  AddEnumOption("NUM_METHOD_GRAD_RECON", kindGradientMethodRecon, GRADIENT_MAP, NO_GRADIENT);
  /*!\brief VENKAT_LIMITER_COEFF
   *  \n DESCRIPTION: Coefficient for the limiter. DEFAULT value 0.05. Larger values decrease the extent of limiting,
   * values approaching zero cause lower-order approximation to the solution. \ingroup Config */
  AddDoubleOption("VENKAT_LIMITER_COEFF", venkatLimiterCoeff, 0.05);
  /*!\brief ADJ_SHARP_LIMITER_COEFF
   *  \n DESCRIPTION: Coefficient for detecting the limit of the sharp edges. DEFAULT value 3.0.  Use with sharp edges
   * limiter. \ingroup Config*/
  AddDoubleOption("ADJ_SHARP_LIMITER_COEFF", adjSharpLimiterCoeff, 3.0);
  /*!\brief LIMITER_ITER
   *  \n DESCRIPTION: Freeze the value of the limiter after a number of iterations. DEFAULT value 999999. \ingroup
   * Config*/
  AddUnsignedLongOption("LIMITER_ITER", limiterIter, 999999);

  /*!\brief CONV_NUM_METHOD_FLOW
   *  \n DESCRIPTION: Convective numerical method \n OPTIONS: See \link Upwind_Map \endlink , \link Centered_Map
   * \endlink. \ingroup Config*/
  AddConvectOption("CONV_NUM_METHOD_FLOW", kindConvNumSchemeFlow, kindCenteredFlow, kindUpwindFlow);

  /*!\brief NUM_METHOD_FEM_FLOW
   *  \n DESCRIPTION: Numerical method \n OPTIONS: See \link FEM_Map \endlink , \link Centered_Map \endlink. \ingroup
   * Config*/
  AddConvectFEMOption("NUM_METHOD_FEM_FLOW", kindConvNumSchemeFEMFlow, kindFEMFlow);

  /*!\brief MUSCL_FLOW \n DESCRIPTION: Check if the MUSCL scheme should be used \ingroup Config*/
  AddBoolOption("MUSCL_FLOW", musclFlow, true);
  /*!\brief MUSCL_KAPPA_FLOW \n DESCRIPTION: Blending coefficient for the U-MUSCL scheme \ingroup Config*/
  AddDoubleOption("MUSCL_KAPPA_FLOW", musclKappaFlow, 0.0);
  /*!\brief RAMP_MUSCL \n DESCRIPTION: Enable ramping of the MUSCL scheme from 1st to 2nd order using specified method*/
  AddBoolOption("RAMP_MUSCL", rampMUSCL, false);
  /*! brief RAMP_MUSCL_COEFF \n DESCRIPTION: the 1st coeff is the ramp start iteration,
   * the 2nd coeff is the iteration update frequenct, 3rd coeff is the total number of iterations */
  rampMUSCLParam.rampMUSCLCoeff[0] = 0.0;
  rampMUSCLParam.rampMUSCLCoeff[1] = 1.0;
  rampMUSCLParam.rampMUSCLCoeff[2] = 500.0;
  AddULongArrayOption("RAMP_MUSCL_COEFF", 3, false, rampMUSCLParam.rampMUSCLCoeff);
  /*!\brief RAMP_MUSCL_POWER \n DESRCIPTION: Exponent of the MUSCL ramp formulation */
  AddDoubleOption("RAMP_MUSCL_POWER", rampMUSCLParam.rampMUSCLPower, 1.0);
  /*!\brief KIND_MUSCL_RAMP \n DESCRIPTION: The kind of MUSCL Ramp to be applied */
  AddEnumOption("KIND_MUSCL_RAMP", rampMUSCLParam.kindMUSCLRamp, MUSCL_RAMP_MAP, MusclRampType::ITERATION);
  /*!\brief SLOPE_LIMITER_FLOW
   * DESCRIPTION: Slope limiter for the direct solution. \n OPTIONS: See \link Limiter_Map \endlink \n DEFAULT
   * VENKATAKRISHNAN \ingroup Config*/
  AddEnumOption("SLOPE_LIMITER_FLOW", kindSlopeLimitFlow, LIMITER_MAP, LIMITER::VENKATAKRISHNAN);
  jstCoeff[0] = 0.5;
  jstCoeff[1] = 0.02;
  /*!\brief JST_SENSOR_COEFF \n DESCRIPTION: 2nd and 4th order artificial dissipation coefficients for the JST method
   * \ingroup Config*/
  AddDoubleArrayOption("JST_SENSOR_COEFF", 2, false, jstCoeff);
  /*!\brief LAX_SENSOR_COEFF \n DESCRIPTION: 1st order artificial dissipation coefficients for the Lax-Friedrichs
   * method. \ingroup Config*/
  AddDoubleOption("LAX_SENSOR_COEFF", kappa1stFlow, 0.15);
  /*!\brief USE_ACCURATE_FLUX_JACOBIANS \n DESCRIPTION: Use numerically computed Jacobians for AUSM+up(2) and SLAU(2)
   * \ingroup Config*/
  AddBoolOption("USE_ACCURATE_FLUX_JACOBIANS", useAccurateJacobians, false);
  /*!\brief CENTRAL_JACOBIAN_FIX_FACTOR \n DESCRIPTION: Improve the numerical properties (diagonal dominance) of the
   * global Jacobian matrix, 3 to 4 is "optimum" (central schemes) \ingroup Config*/
  AddDoubleOption("CENTRAL_JACOBIAN_FIX_FACTOR", centJacFixFactor, 4.0);
  /*!\brief CENTRAL_JACOBIAN_FIX_FACTOR \n DESCRIPTION: Control numerical properties of the global Jacobian matrix using
   * a multiplication factor for incompressible central schemes \ingroup Config*/
  AddDoubleOption("CENTRAL_INC_JACOBIAN_FIX_FACTOR", centIncJacFixFactor, 1.0);

  /*!\brief CONV_NUM_METHOD_ADJFLOW
   *  \n DESCRIPTION: Convective numerical method for the adjoint solver.
   *  \n OPTIONS:  See \link Upwind_Map \endlink , \link Centered_Map \endlink. Note: not all methods are guaranteed to
   * be implemented for the adjoint solver. \ingroup Config */
  AddConvectOption("CONV_NUM_METHOD_ADJFLOW", kindConvNumSchemeAdjFlow, kindCenteredAdjFlow, kindUpwindAdjFlow);
  /*!\brief MUSCL_ADJFLOW \n DESCRIPTION: Check if the MUSCL scheme should be used \ingroup Config*/
  AddBoolOption("MUSCL_ADJFLOW", musclAdjFlow, true);
  /*!\brief MUSCL_KAPPA_ADJFLOW \n DESCRIPTION: Blending coefficient for the U-MUSCL scheme \ingroup Config*/
  AddDoubleOption("MUSCL_KAPPA_ADJFLOW", musclKappaAdjFlow, 0.0);
  /*!\brief SLOPE_LIMITER_ADJFLOW
   * DESCRIPTION: Slope limiter for the adjoint solution. \n OPTIONS: See \link Limiter_Map \endlink \n DEFAULT
   * VENKATAKRISHNAN \ingroup Config*/
  AddEnumOption("SLOPE_LIMITER_ADJFLOW", kindSlopeLimitAdjFlow, LIMITER_MAP, LIMITER::VENKATAKRISHNAN);
  jstAdjCoeff[0] = 0.5;
  jstAdjCoeff[1] = 0.02;
  /*!\brief ADJ_JST_SENSOR_COEFF \n DESCRIPTION: 2nd and 4th order artificial dissipation coefficients for the adjoint
   * JST method. \ingroup Config*/
  AddDoubleArrayOption("ADJ_JST_SENSOR_COEFF", 2, false, jstAdjCoeff);
  /*!\brief LAX_SENSOR_COEFF \n DESCRIPTION: 1st order artificial dissipation coefficients for the adjoint
   * Lax-Friedrichs method. \ingroup Config*/
  AddDoubleOption("ADJ_LAX_SENSOR_COEFF", kappa1stAdjFlow, 0.15);

  /*!\brief MUSCL_TURB \n DESCRIPTION: Check if the MUSCL scheme should be used \ingroup Config*/
  AddBoolOption("MUSCL_TURB", musclTurb, false);
  /*!\brief MUSCL_KAPPA_TURB \n DESCRIPTION: Blending coefficient for the U-MUSCL scheme \ingroup Config*/
  AddDoubleOption("MUSCL_KAPPA_TURB", musclKappaTurb, 0.0);
  /*!\brief SLOPE_LIMITER_TURB
   *  \n DESCRIPTION: Slope limiter  \n OPTIONS: See \link Limiter_Map \endlink \n DEFAULT VENKATAKRISHNAN \ingroup
   * Config*/
  AddEnumOption("SLOPE_LIMITER_TURB", kindSlopeLimitTurb, LIMITER_MAP, LIMITER::VENKATAKRISHNAN);
  /*!\brief CONV_NUM_METHOD_TURB
   *  \n DESCRIPTION: Convective numerical method \ingroup Config*/
  AddConvectOption("CONV_NUM_METHOD_TURB", kindConvNumSchemeTurb, kindCenteredTurb, kindUpwindTurb);
  /*!\brief USE_ACCURATE_TURB_JACOBIANS \n DESCRIPTION: Use numerically computed Jacobians for Standard SA model
   * \ingroup Config*/
  AddBoolOption("USE_ACCURATE_TURB_JACOBIANS", useAccurateTurbJacobians, false);

  /*!\brief MUSCL_ADJTURB \n DESCRIPTION: Check if the MUSCL scheme should be used \ingroup Config*/
  AddBoolOption("MUSCL_ADJTURB", musclAdjTurb, false);
  /*!\brief SLOPE_LIMITER_ADJTURB
   *  \n DESCRIPTION: Slope limiter \n OPTIONS: See \link Limiter_Map \endlink \n DEFAULT VENKATAKRISHNAN \ingroup
   * Config */
  AddEnumOption("SLOPE_LIMITER_ADJTURB", kindSlopeLimitAdjTurb, LIMITER_MAP, LIMITER::VENKATAKRISHNAN);
  /*!\brief CONV_NUM_METHOD_ADJTURB\n DESCRIPTION: Convective numerical method for the adjoint/turbulent problem
   * \ingroup Config*/
  AddConvectOption("CONV_NUM_METHOD_ADJTURB", kindConvNumSchemeAdjTurb, kindCenteredAdjTurb, kindUpwindAdjTurb);

  /*!\brief MUSCL_SPECIES \n DESCRIPTION: Check if the MUSCL scheme should be used \n DEFAULT false \ingroup Config*/
  AddBoolOption("MUSCL_SPECIES", musclSpecies, false);
  /*!\brief MUSCL_KAPPA_SPECIES \n DESCRIPTION: Blending coefficient for the U-MUSCL scheme \ingroup Config*/
  AddDoubleOption("MUSCL_KAPPA_SPECIES", musclKappaSpecies, 0.0);
  /*!\brief SLOPE_LIMITER_SPECIES \n DESCRIPTION: Slope limiter \n OPTIONS: See \link Limiter_Map \endlink \n DEFAULT
   * NONE \ingroup Config*/
  AddEnumOption("SLOPE_LIMITER_SPECIES", kindSlopeLimitSpecies, LIMITER_MAP, LIMITER::NONE);
  /*!\brief CONV_NUM_METHOD_SPECIES \n DESCRIPTION: Convective numerical method for species transport \ingroup Config*/
  AddConvectOption("CONV_NUM_METHOD_SPECIES", kindConvNumSchemeSpecies, kindCenteredSpecies, kindUpwindSpecies);

  /*!\brief MUSCL_HEAT \n DESCRIPTION: Check if the MUSCL scheme should be used \ingroup Config*/
  AddBoolOption("MUSCL_HEAT", musclHeat, false);
  /*!\brief MUSCL_KAPPA_HEAT \n DESCRIPTION: Blending coefficient for the U-MUSCL scheme \ingroup Config*/
  AddDoubleOption("MUSCL_KAPPA_HEAT", musclKappaHeat, 0.0);
  /*!\brief SLOPE_LIMITER_HEAT \n DESCRIPTION: Slope limiter \n OPTIONS: See \link Limiter_Map \endlink \n DEFAULT NONE
   * \ingroup Config*/
  AddEnumOption("SLOPE_LIMITER_HEAT", kindSlopeLimitHeat, LIMITER_MAP, LIMITER::NONE);
  /*!\brief CONV_NUM_METHOD_HEAT \n DESCRIPTION: Convective numerical method */
  AddConvectOption("CONV_NUM_METHOD_HEAT", kindConvNumSchemeHeat, kindCenteredHeat, kindUpwindHeat);

  /*!\par CONFIG_CATEGORY: Adjoint and Gradient \ingroup Config*/
  /*--- Options related to the adjoint and gradient ---*/

  /*!\brief LIMIT_ADJFLOW \n DESCRIPTION: Limit value for the adjoint variable.\n DEFAULT: 1E6. \ingroup Config*/
  AddDoubleOption("LIMIT_ADJFLOW", adjointLimit, 1E6);
  /*!\brief MG_ADJFLOW\n DESCRIPTION: Multigrid with the adjoint problem. \n Defualt: YES \ingroup Config*/
  AddBoolOption("MG_ADJFLOW", mgAdjointFlow, true);

  /*!\brief OBJECTIVE_WEIGHT  \n DESCRIPTION: Adjoint problem boundary condition weights. Applies scaling factor to
   * objective(s) \ingroup Config*/
  AddDoubleListOption("OBJECTIVE_WEIGHT", nObjW, weightObjFunc);
  /*!\brief OBJECTIVE_FUNCTION \n DESCRIPTION: Adjoint problem boundary condition \n OPTIONS: see \link Objective_Map
   * \endlink \n DEFAULT: DRAG_COEFFICIENT \ingroup Config*/
  AddEnumListOption("OBJECTIVE_FUNCTION", nObj, kindObjFunc, OBJECTIVE_MAP);

  /*!\brief CUSTOM_OBJFUNC \n DESCRIPTION: User-provided definition of a custom objective function. \ingroup Config*/
  AddStringOption("CUSTOM_OBJFUNC", customObjFunc, "");
  /*!\brief CUSTOM_OUTPUTS \n DESCRIPTION: User-provided definitions for custom output. \ingroup Config*/
  AddStringOption("CUSTOM_OUTPUTS", customOutputs, "");

  /* DESCRIPTION: parameter for the definition of a complex objective function */
  AddDoubleOption("DCD_DCL_VALUE", dCDDCL, 0.0);
  /* DESCRIPTION: parameter for the definition of a complex objective function */
  AddDoubleOption("DCMX_DCL_VALUE", dCMxDCL, 0.0);
  /* DESCRIPTION: parameter for the definition of a complex objective function */
  AddDoubleOption("DCMY_DCL_VALUE", dCMyDCL, 0.0);
  /* DESCRIPTION: parameter for the definition of a complex objective function */
  AddDoubleOption("DCMZ_DCL_VALUE", dCMzDCL, 0.0);

  geoLoc[0] = 0.0;
  geoLoc[1] = 1.0;
  /* DESCRIPTION: Definition of the airfoil section */
  AddDoubleArrayOption("GEO_BOUNDS", 2, false, geoLoc);
  /* DESCRIPTION: Identify the body to slice */
  AddEnumOption("GEO_DESCRIPTION", geoDescription, GEO_DESCRIPTION_MAP, WING);
  /* DESCRIPTION: Z location of the waterline */
  AddDoubleOption("GEO_WATERLINE_LOCATION", geoWaterlineLocation, 0.0);
  /* DESCRIPTION: Number of section cuts to make when calculating internal volume */
  AddUnsignedShortOption("GEO_NUMBER_STATIONS", nWingStations, 25);
  /* DESCRIPTION: Definition of the airfoil sections */
  AddDoubleListOption("GEO_LOCATION_STATIONS", nLocationStations, locationStations);
  nacelleLocation[0] = 0.0;
  nacelleLocation[1] = 0.0;
  nacelleLocation[2] = 0.0;
  nacelleLocation[3] = 0.0;
  nacelleLocation[4] = 0.0;
  /* DESCRIPTION: Definition of the nacelle location (higlite coordinates, tilt angle, toe angle) */
  AddDoubleArrayOption("GEO_NACELLE_LOCATION", 5, false, nacelleLocation);
  /* DESCRIPTION: Output sectional forces for specified markers. */
  AddBoolOption("GEO_PLOT_STATIONS", plotSectionForces, false);
  /* DESCRIPTION: Mode of the GDC code (analysis, or gradient) */
  AddEnumOption("GEO_MODE", geometryMode, GEOMETRY_MODE_MAP, FUNCTION);

  /* DESCRIPTION: Drag weight in sonic boom Objective Function (from 0.0 to 1.0) */
  AddDoubleOption("DRAG_IN_SONICBOOM", weightCd, 0.0);
  /* DESCRIPTION: Sensitivity smoothing */
  AddEnumOption("SENS_SMOOTHING", kindSensSmooth, SENS_SMOOTHING_MAP, NO_SMOOTH);
  /* DESCRIPTION: Continuous Adjoint frozen viscosity */
  AddBoolOption("FROZEN_VISC_CONT", frozenViscCont, true);
  /* DESCRIPTION: Discrete Adjoint frozen viscosity */
  AddBoolOption("FROZEN_VISC_DISC", frozenViscDisc, false);
  /* DESCRIPTION: Discrete Adjoint frozen limiter */
  AddBoolOption("FROZEN_LIMITER_DISC", frozenLimiterDisc, false);
  /* DESCRIPTION: Use an inconsistent (primal/dual) discrete adjoint formulation */
  AddBoolOption("INCONSISTENT_DISC", inconsistentDisc, false);
  /* DESCRIPTION:  */
  AddDoubleOption("FIX_AZIMUTHAL_LINE", fixAzimuthalLine, 90.0);
  /*!\brief SENS_REMOVE_SHARP
   * \n DESCRIPTION: Remove sharp edges from the sensitivity evaluation  \n Format: SENS_REMOVE_SHARP = YES \n DEFAULT:
   * NO \ingroup Config*/
  AddBoolOption("SENS_REMOVE_SHARP", sensRemoveSharp, false);

  /* DESCRIPTION: Automatically reorient elements that seem flipped */
  AddBoolOption("REORIENT_ELEMENTS", reorientElements, true);

  /*!\par CONFIG_CATEGORY: Sobolev Gradient Solver Parameters \ingroup Config */
  /*--- Options related to the Sobolev smoothing solver ---*/

  /* DESCRIPTION: Switch to activate gradient smoothing */
  AddBoolOption("SMOOTH_GRADIENT", smoothGradient, false);
  /* DESCRIPTION: Epsilon of the identity term in the Laplace Beltrami Operator */
  AddDoubleOption("SMOOTHING_EPSILON1", smoothingEps1, 1.0);
  /* DESCRIPTION: Epsilon of the Laplace term in the Laplace Beltrami Operator */
  AddDoubleOption("SMOOTHING_EPSILON2", smoothingEps2, 1.0);
  /* DESCRIPTION: Switch to calculate for each dimension separately */
  AddBoolOption("SEPARATE_DIMENSIONS", smoothSepDim, false);
  /* DESCRIPTION: Switch to activate working on the design surfaces only */
  AddBoolOption("SMOOTH_ON_SURFACE", smoothOnSurface, false);
  /* DESCRIPTION: Switch to activate zero Dirichlet boundary for surface mode */
  AddBoolOption("DIRICHLET_SURFACE_BOUNDARY", smoothDirichletSurfaceBound, false);
  /* DESCRIPTION: Switch to activate the debbuging modus */
  AddEnumOption("SOBOLEV_MODE", smoothNumMode, SOBOLEV_MODUS_MAP, EnumSobolevModus::NONE);
  /*!\brief HESS_OBJFUNC_FILENAME
   *  \n DESCRIPTION: Output filename for the Sobolev Hessian approximation.  \ingroup Config*/
  AddStringOption("HESS_OBJFUNC_FILENAME", objFuncHessFileName, string("of_hess.dat"));

  /*  DESCRIPTION: Linear solver for the gradient smoothing\n OPTIONS: see \link Linear_Solver_Map \endlink \n DEFAULT:
   * FGMRES \ingroup Config*/
  AddEnumOption("GRAD_LINEAR_SOLVER", kindGradLinearSolver, LINEAR_SOLVER_MAP, FGMRES);
  /*  \n DESCRIPTION: Preconditioner for the Krylov linear solvers \n OPTIONS: see \link Linear_Solver_Prec_Map \endlink
   * \n DEFAULT: ILU \ingroup Config*/
  AddEnumOption("GRAD_LINEAR_SOLVER_PREC", kindGradLinearSolverPrec, LINEAR_SOLVER_PREC_MAP, ILU);
  /* DESCRIPTION: Minimum error threshold for the linear solver for the implicit formulation */
  AddDoubleOption("GRAD_LINEAR_SOLVER_ERROR", gradLinearSolverError, 1E-14);
  /* DESCRIPTION: Maximum number of iterations of the linear solver for the implicit formulation */
  AddUnsignedLongOption("GRAD_LINEAR_SOLVER_ITER", gradLinearSolverIter, 1000);

  /*!\par CONFIG_CATEGORY: Input/output files and formats \ingroup Config */
  /*--- Options related to input/output files and formats ---*/

  /*!\brief OUTPUT_FORMAT \n DESCRIPTION: I/O format for output plots. \n OPTIONS: see \link TabOutput_Map \endlink \n
   * DEFAULT: TECPLOT \ingroup Config */
  AddEnumOption("TABULAR_FORMAT", tabFileFormat, TAB_OUTPUT_MAP, TabOutput::TAB_CSV);
  /*!\brief OUTPUT_PRECISION \n DESCRIPTION: Number of digits of the text outputs (SU2_DOT, HISTORY and screen).
   Useful for exact gradient validation. It does not change the volume and surface files, see VOLUME_OUTPUT_PRECISION.
   \n DEFAULT: 10 \ingroup Config */
  AddUnsignedShortOption("OUTPUT_PRECISION", outputPrecision, 10);
  /*!\brief ACTDISK_JUMP \n DESCRIPTION: The jump is given by the difference in values or a ratio */
  AddEnumOption("ACTDISK_JUMP", actDiskJump, JUMP_MAP, DIFFERENCE);
  /*!\brief MESH_FORMAT \n DESCRIPTION: Mesh input file format \n OPTIONS: see \link Input_Map \endlink \n DEFAULT: SU2
   * \ingroup Config*/
  AddEnumOption("MESH_FORMAT", meshFileFormat, INPUT_MAP, EnumGrid::SU2);
  /* DESCRIPTION:  Mesh input file */
  AddStringOption("MESH_FILENAME", meshFileName, string("mesh"));
  /*!\brief MESH_OUT_FORMAT \n DESCRIPTION: Mesh output file format \n OPTIONS: see \link OutputMesh_Map \endlink \n
   * DEFAULT: SU2 \ingroup Config*/
  AddEnumOption("MESH_OUT_FORMAT", meshOutFileFormat, OUTPUT_MESH_MAP, EnumGrid::SU2);
  /*!\brief MESH_OUT_FILENAME \n DESCRIPTION: Mesh output file name. Used when converting, scaling, or deforming a mesh.
   * \n DEFAULT: mesh_out \ingroup Config*/
  AddStringOption("MESH_OUT_FILENAME", meshOutFileName, string("mesh_out"));

  /* DESCRIPTION: List of the number of grid points in the RECTANGLE or BOX grid in the x,y,z directions. (default:
   * (33,33,33) ). */
  AddShortListOption("MESH_BOX_SIZE", nMeshBoxSize, meshBoxSize);

  /* DESCRIPTION: List of the length of the RECTANGLE or BOX grid in the x,y,z directions. (default: (1.0,1.0,1.0) ). */
  meshBoxLength[0] = 1.0;
  meshBoxLength[1] = 1.0;
  meshBoxLength[2] = 1.0;
  AddDoubleArrayOption("MESH_BOX_LENGTH", 3, false, meshBoxLength);

  /* DESCRIPTION: List of the offset from 0.0 of the RECTANGLE or BOX grid in the x,y,z directions. (default:
   * (0.0,0.0,0.0) ). */
  meshBoxOffset[0] = 0.0;
  meshBoxOffset[1] = 0.0;
  meshBoxOffset[2] = 0.0;
  AddDoubleArrayOption("MESH_BOX_OFFSET", 3, false, meshBoxOffset);

  /* DESCRIPTION: Polynomial degree of the FEM solution for the RECTANGLE or BOX grid. (default: 1). */
  AddUnsignedShortOption("MESH_BOX_POLY_SOL_FEM", meshBoxPSolFEM, 1);

  /* DESCRIPTION: Determine if the mesh file supports multizone. \n DEFAULT: true (temporarily) */
  AddBoolOption("MULTIZONE_MESH", multizoneMesh, true);
  /* DESCRIPTION: Determine if we need to allocate memory to store the multizone residual. \n DEFAULT: false
   * (temporarily) */
  AddBoolOption("MULTIZONE_RESIDUAL", multizoneResidual, false);

  /* !\brief CONTROLLING_VARIABLE_NAMES \n DESCRIPTION: Names of the variables used as inputs for the data regression
   * method in flamelet or data-driven fluid models. */
  AddStringListOption("CONTROLLING_VARIABLE_NAMES", flameletParsedOptions.nControlVars,
                      flameletParsedOptions.controllingVariableNames);

  /* !\brief CONTROLLING_VARIABLE_SOURCE_NAMES \n DESCRIPTION: Names of the variables in the flamelet manifold
   * corresponding to the source terms of the controlling variables. */
  AddStringListOption("CONTROLLING_VARIABLE_SOURCE_NAMES", flameletParsedOptions.nControlVars,
                      flameletParsedOptions.cvSourceNames);

  /* DESCRIPTION: Names of the passive lookup variables for flamelet LUT */
  AddStringListOption("LOOKUP_NAMES", flameletParsedOptions.nLookups, flameletParsedOptions.lookupNames);

  /* DESCRIPTION: Names of the user transport equations solved in the flamelet problem. */
  AddStringListOption("USER_SCALAR_NAMES", flameletParsedOptions.nUserScalars, flameletParsedOptions.userScalarNames);

  /* DESCRIPTION: Names of the user scalar source terms. */
  AddStringListOption("USER_SOURCE_NAMES", flameletParsedOptions.nUserSources, flameletParsedOptions.userSourceNames);

  /* DESCRIPTION: Enable preferential diffusion for FGM simulations. \n DEFAULT: false */
  AddBoolOption("PREFERENTIAL_DIFFUSION", flameletParsedOptions.preferentialDiffusion, false);

  /*!\brief CONV_FILENAME \n DESCRIPTION: Output file convergence history (w/o extension) \n DEFAULT: history \ingroup
   * Config*/
  AddStringOption("CONV_FILENAME", convFileName, string("history"));
  /*!\brief BREAKDOWN_FILENAME \n DESCRIPTION: Output file forces breakdown \ingroup Config*/
  AddStringOption("BREAKDOWN_FILENAME", breakdownFileName, string("forces_breakdown.dat"));
  /*!\brief SOLUTION_FLOW_FILENAME \n DESCRIPTION: Restart flow input file (the file output under the filename set by
   * RESTART_FLOW_FILENAME) \n DEFAULT: solution_flow.dat \ingroup Config */
  AddStringOption("SOLUTION_FILENAME", solutionFileName, string("solution"));
  /*!\brief SOLUTION_ADJ_FILENAME\n DESCRIPTION: Restart adjoint input file. Objective function abbreviation is
   * expected. \ingroup Config*/
  AddStringOption("SOLUTION_ADJ_FILENAME", solutionAdjFileName, string("solution_adj"));
  /*!\brief RESTART_FLOW_FILENAME \n DESCRIPTION: Output file restart flow \ingroup Config*/
  AddStringOption("RESTART_FILENAME", restartFileName, string("restart"));
  /*!\brief RESTART_ADJ_FILENAME  \n DESCRIPTION: Output file restart adjoint. Objective function abbreviation will be
   * appended. \ingroup Config*/
  AddStringOption("RESTART_ADJ_FILENAME", restartAdjFileName, string("restart_adj"));
  /*!\brief VOLUME_FLOW_FILENAME  \n DESCRIPTION: Output file flow (w/o extension) variables \ingroup Config */
  AddStringOption("VOLUME_FILENAME", volumeFileName, string("vol_solution"));
  /*!\brief VOLUME_ADJ_FILENAME
   *  \n DESCRIPTION: Output file adjoint (w/o extension) variables  \ingroup Config*/
  AddStringOption("VOLUME_ADJ_FILENAME", adjFileName, string("adj_vol_solution"));
  /*!\brief GRAD_OBJFUNC_FILENAME
   *  \n DESCRIPTION: Output objective function gradient  \ingroup Config*/
  AddStringOption("GRAD_OBJFUNC_FILENAME", objFuncGradFileName, string("of_grad"));
  /*!\brief VALUE_OBJFUNC_FILENAME
   *  \n DESCRIPTION: Output objective function  \ingroup Config*/
  AddStringOption("VALUE_OBJFUNC_FILENAME", objFuncValueFileName, string("of_func"));
  /*!\brief SURFACE_FLOW_FILENAME
   *  \n DESCRIPTION: Output file surface flow coefficient (w/o extension)  \ingroup Config*/
  AddStringOption("SURFACE_FILENAME", surfCoeffFileName, string("surface"));
  /*!\brief SURFACE_ADJ_FILENAME
   *  \n DESCRIPTION: Output file surface adjoint coefficient (w/o extension)  \ingroup Config*/
  AddStringOption("SURFACE_ADJ_FILENAME", surfAdjCoeffFileName, string("surface_adjoint"));
  /*!\brief SURFACE_SENS_FILENAME_FILENAME
   *  \n DESCRIPTION: Output file surface sensitivity (discrete adjoint) (w/o extension)  \ingroup Config*/
  AddStringOption("SURFACE_SENS_FILENAME", surfSensFileName, string("surface_sens"));
  /*!\brief VOLUME_SENS_FILENAME
   *  \n DESCRIPTION: Output file volume sensitivity (discrete adjoint))  \ingroup Config*/
  AddStringOption("VOLUME_SENS_FILENAME", volSensFileName, string("volume_sens"));
  /* DESCRIPTION: Output the performance summary to the console at the end of SU2_CFD  \ingroup Config*/
  AddBoolOption("WRT_PERFORMANCE", wrtPerformance, false);
  /* DESCRIPTION: Output the tape statistics (discrete adjoint)  \ingroup Config*/
  AddBoolOption("WRT_AD_STATISTICS", wrtADStatistics, false);
  /*!\brief MARKER_ANALYZE_AVERAGE
   *  \n DESCRIPTION: Output averaged flow values on specified analyze marker.
   *  Options: AREA, MASSFLUX
   *  \n Use with MARKER_ANALYZE. \ingroup Config*/
  AddEnumOption("MARKER_ANALYZE_AVERAGE", kindAverage, AVERAGE_MAP, AVERAGE_MASSFLUX);
  /*!\brief COMM_LEVEL
   *  \n DESCRIPTION: Level of MPI communications during runtime  \ingroup Config*/
  AddEnumOption("COMM_LEVEL", commLevel, COMM_MAP, COMM_FULL);

  /*!\par CONFIG_CATEGORY: Dynamic mesh definition \ingroup Config*/
  /*--- Options related to dynamic meshes ---*/

  /* DESCRIPTION: Type of mesh motion */
  AddEnumOption("GRID_MOVEMENT", kindGridMovement, GRID_MOVEMENT_MAP, NO_MOVEMENT);
  /* DESCRIPTION: Type of surface motion */
  AddEnumListOption("SURFACE_MOVEMENT", nKindSurfaceMovement, kindSurfaceMovement, SURFACE_MOVEMENT_MAP);
  /* DESCRIPTION: Marker(s) of moving surfaces (MOVING_WALL or DEFORMING grid motion). */
  AddStringListOption("MARKER_MOVING", nMarkerMoving, markerMoving);
  /* DESCRIPTION: Marker(s) of gradient problem boundaries. */
  AddStringListOption("MARKER_SOBOLEVBC", nMarkerSobolevBC, markerSobolevBC);
  /* DESCRIPTION: Mach number (non-dimensional, based on the mesh velocity and freestream vals.) */
  AddDoubleOption("MACH_MOTION", machMotion, 0.0);
  /* DESCRIPTION: Coordinates of the rigid motion origin */
  AddDoubleArrayOption("MOTION_ORIGIN", 3, false, motionOrigin);
  /* DESCRIPTION: Translational velocity vector (m/s) in the x, y, & z directions (RIGID_MOTION only) */
  AddDoubleArrayOption("TRANSLATION_RATE", 3, false, translationRate);
  /* DESCRIPTION: Angular velocity vector (rad/s) about x, y, & z axes (RIGID_MOTION only) */
  AddDoubleArrayOption("ROTATION_RATE", 3, false, rotationRate);
  /* DESCRIPTION: Pitching angular freq. (rad/s) about x, y, & z axes (RIGID_MOTION only) */
  AddDoubleArrayOption("PITCHING_OMEGA", 3, false, pitchingOmega);
  /* DESCRIPTION: Pitching amplitude (degrees) about x, y, & z axes (RIGID_MOTION only) */
  AddDoubleArrayOption("PITCHING_AMPL", 3, false, pitchingAmpl);
  /* DESCRIPTION: Pitching phase offset (degrees) about x, y, & z axes (RIGID_MOTION only) */
  AddDoubleArrayOption("PITCHING_PHASE", 3, false, pitchingPhase);
  /* DESCRIPTION: Plunging angular freq. (rad/s) in x, y, & z directions (RIGID_MOTION only) */
  AddDoubleArrayOption("PLUNGING_OMEGA", 3, false, plungingOmega);
  /* DESCRIPTION: Plunging amplitude (m) in x, y, & z directions (RIGID_MOTION only) */
  AddDoubleArrayOption("PLUNGING_AMPL", 3, false, plungingAmpl);
  /* DESCRIPTION: Coordinates of the rigid motion origin */
  AddDoubleListOption("SURFACE_MOTION_ORIGIN", nMarkerMotionOrigin, markerMotionOrigin);
  /* DESCRIPTION: Translational velocity vector (m/s) in the x, y, & z directions (DEFORMING only) */
  AddDoubleListOption("SURFACE_TRANSLATION_RATE", nMarkerTranslation, markerTranslationRate);
  /* DESCRIPTION: Angular velocity vector (rad/s) about x, y, & z axes (DEFORMING only) */
  AddDoubleListOption("SURFACE_ROTATION_RATE", nMarkerRotationRate, markerRotationRate);
  /* DESCRIPTION: Pitching angular freq. (rad/s) about x, y, & z axes (DEFORMING only) */
  AddDoubleListOption("SURFACE_PITCHING_OMEGA", nMarkerPitchingOmega, markerPitchingOmega);
  /* DESCRIPTION: Pitching amplitude (degrees) about x, y, & z axes (DEFORMING only) */
  AddDoubleListOption("SURFACE_PITCHING_AMPL", nMarkerPitchingAmpl, markerPitchingAmpl);
  /* DESCRIPTION: Pitching phase offset (degrees) about x, y, & z axes (DEFORMING only) */
  AddDoubleListOption("SURFACE_PITCHING_PHASE", nMarkerPitchingPhase, markerPitchingPhase);
  /* DESCRIPTION: Plunging angular freq. (rad/s) in x, y, & z directions (DEFORMING only) */
  AddDoubleListOption("SURFACE_PLUNGING_OMEGA", nMarkerPlungingOmega, markerPlungingOmega);
  /* DESCRIPTION: Plunging amplitude (m) in x, y, & z directions (DEFORMING only) */
  AddDoubleListOption("SURFACE_PLUNGING_AMPL", nMarkerPlungingAmpl, markerPlungingAmpl);
  /* DESCRIPTION: Value to move motion origins (1 or 0) */
  AddUShortListOption("MOVE_MOTION_ORIGIN", nMoveMotionOrigin, moveMotionOrigin);

  /*!\par CONFIG_CATEGORY: Aeroelastic Simulation (Typical Section Model) \ingroup Config*/
  /*--- Options related to aeroelastic simulations using the Typical Section Model) ---*/
  /* DESCRIPTION: The flutter speed index (modifies the freestream condition) */
  AddDoubleOption("FLUTTER_SPEED_INDEX", flutterSpeedIndex, 0.6);
  /* DESCRIPTION: Natural frequency of the spring in the plunging direction (rad/s). */
  AddDoubleOption("PLUNGE_NATURAL_FREQUENCY", plungeNaturalFrequency, 100);
  /* DESCRIPTION: Natural frequency of the spring in the pitching direction (rad/s). */
  AddDoubleOption("PITCH_NATURAL_FREQUENCY", pitchNaturalFrequency, 100);
  /* DESCRIPTION: The airfoil mass ratio. */
  AddDoubleOption("AIRFOIL_MASS_RATIO", airfoilMassRatio, 60);
  /* DESCRIPTION: Distance in semichords by which the center of gravity lies behind the elastic axis. */
  AddDoubleOption("CG_LOCATION", cgLocation, 1.8);
  /* DESCRIPTION: The radius of gyration squared (expressed in semichords) of the typical section about the elastic
   * axis. */
  AddDoubleOption("RADIUS_GYRATION_SQUARED", radiusGyrationSquared, 3.48);
  /* DESCRIPTION: Solve the aeroelastic equations every given number of internal iterations. */
  AddUnsignedShortOption("AEROELASTIC_ITER", aeroelasticIter, 3);

  /*!\par CONFIG_CATEGORY: Optimization Problem*/

  /* DESCRIPTION: Scale the line search in the optimizer */
  AddDoubleOption("OPT_RELAX_FACTOR", optRelaxFactor, 1.0);

  /* DESCRIPTION: Bound the line search in the optimizer */
  AddDoubleOption("OPT_LINE_SEARCH_BOUND", optLineSearchBound, 1E6);

  /*!\par CONFIG_CATEGORY: Wind Gust \ingroup Config*/
  /*--- Options related to wind gust simulations ---*/

  /* DESCRIPTION: Apply a wind gust */
  AddBoolOption("WIND_GUST", windGust, false);
  /* DESCRIPTION: Type of gust */
  AddEnumOption("GUST_TYPE", gustType, GUST_TYPE_MAP, NO_GUST);
  /* DESCRIPTION: Gust wavelenght (meters) */
  AddDoubleOption("GUST_WAVELENGTH", gustWaveLength, 0.0);
  /* DESCRIPTION: Number of gust periods */
  AddDoubleOption("GUST_PERIODS", gustPeriods, 1.0);
  /* DESCRIPTION: Gust amplitude (m/s) */
  AddDoubleOption("GUST_AMPL", gustAmpl, 0.0);
  /* DESCRIPTION: Time at which to begin the gust (sec) */
  AddDoubleOption("GUST_BEGIN_TIME", gustBeginTime, 0.0);
  /* DESCRIPTION: Location at which the gust begins (meters) */
  AddDoubleOption("GUST_BEGIN_LOC", gustBeginLoc, 0.0);
  /* DESCRIPTION: Direction of the gust X or Y dir */
  AddEnumOption("GUST_DIR", gustDir, GUST_DIR_MAP, Y_DIR);

  /* Fixed values for turbulence quantities to keep them at inflow conditions. */
  /* DESCRIPTION: Fix turbulence quantities to far-field values inside an upstream half-space. */
  AddBoolOption("TURB_FIXED_VALUES", turbFixedValues, false);
  /* DESCRIPTION: Shift of the fixed values half-space, in length units in the direction of far-field velocity. */
  AddDoubleOption("TURB_FIXED_VALUES_DOMAIN", turbFixedValuesMaxScalarProd, numeric_limits<su2double>::lowest());

  /* Harmonic Balance config */
  /* DESCRIPTION: Omega_HB = 2*PI*frequency - frequencies for Harmonic Balance method */
  AddDoubleListOption("OMEGA_HB", nOmegaHB, omegaHB);

  /*!\par CONFIG_CATEGORY: Equivalent Area \ingroup Config*/
  /*--- Options related to the equivalent area ---*/

  /* DESCRIPTION: Evaluate equivalent area on the Near-Field  */
  AddBoolOption("EQUIV_AREA", equivArea, false);
  eaLim[0] = 0.0;
  eaLim[1] = 1.0;
  eaLim[2] = 1.0;
  /* DESCRIPTION: Integration limits of the equivalent area ( xmin, xmax, Dist_NearField ) */
  AddDoubleArrayOption("EA_INT_LIMIT", 3, false, eaLim);
  /* DESCRIPTION: Equivalent area scaling factor */
  AddDoubleOption("EA_SCALE_FACTOR", eaScaleFactor, 1.0);

  // these options share nDV as their size in the option references; not a good idea
  /*!\par CONFIG_CATEGORY: Grid deformation \ingroup Config*/
  /*--- Options related to the grid deformation ---*/

  /* DESCRIPTION: Kind of deformation */
  AddEnumListOption("DV_KIND", nDV, designVariable, PARAM_MAP);
  /* DESCRIPTION: Marker of the surface to which we are going apply the shape deformation */
  AddStringListOption("DV_MARKER", nMarkerDV, markerDV);
  /* DESCRIPTION: Parameters of the shape deformation
   - FFD_CONTROL_POINT_2D ( FFDBox ID, i_Ind, j_Ind, x_Disp, y_Disp )
   - FFD_RADIUS_2D ( FFDBox ID )
   - FFD_CAMBER_2D ( FFDBox ID, i_Ind )
   - FFD_THICKNESS_2D ( FFDBox ID, i_Ind )
   - HICKS_HENNE ( Lower Surface (0)/Upper Surface (1)/Only one Surface (2), x_Loc )
   - HICKS_HENNE_CAMBER ( x_Loc )
   - SURFACE_BUMP ( x_start, x_end, x_Loc )
   - CST ( Lower Surface (0)/Upper Surface (1), Kulfan parameter number, Total number of Kulfan parameters for surface )
   - NACA_4DIGITS ( 1st digit, 2nd digit, 3rd and 4th digit )
   - PARABOLIC ( Center, Thickness )
   - TRANSLATION ( x_Disp, y_Disp, z_Disp )
   - ROTATION ( x_Orig, y_Orig, z_Orig, x_End, y_End, z_End )
   - OBSTACLE ( Center, Bump size )
   - SPHERICAL ( ControlPoint_Index, Theta_Disp, R_Disp )
   - FFD_CONTROL_POINT ( FFDBox ID, i_Ind, j_Ind, k_Ind, x_Disp, y_Disp, z_Disp )
   - FFD_TWIST ( FFDBox ID, x_Orig, y_Orig, z_Orig, x_End, y_End, z_End )
   - FFD_ROTATION ( FFDBox ID, x_Orig, y_Orig, z_Orig, x_End, y_End, z_End )
   - FFD_CONTROL_SURFACE ( FFDBox ID, x_Orig, y_Orig, z_Orig, x_End, y_End, z_End )
   - FFD_CAMBER ( FFDBox ID, i_Ind, j_Ind )
   - FFD_THICKNESS ( FFDBox ID, i_Ind, j_Ind ) */
  AddDVParamOption("DV_PARAM", nDV, paramDV, ffdTag, designVariable);
  /* DESCRIPTION: New value of the shape deformation */
  AddDVValueOption("DV_VALUE", nDVValue, dvValue, nDV, paramDV, designVariable);
  /* DESCRIPTION: Provide a file of surface positions from an external parameterization. */
  AddStringOption("DV_FILENAME", dvFilename, string("surface_positions.dat"));
  /* DESCRIPTION: File of sensitivities as an unordered ASCII file with rows of x, y, z, dJ/dx, dJ/dy, dJ/dz for each
   * volume grid point. */
  AddStringOption("DV_UNORDERED_SENS_FILENAME", dvUnorderedSensFilename, string("unordered_sensitivity.dat"));
  /* DESCRIPTION: File of sensitivities as an ASCII file with rows of x, y, z, dJ/dx, dJ/dy, dJ/dz for each surface grid
   * point. */
  AddStringOption("DV_SENS_FILENAME", dvSensFilename, string("surface_sensitivity.dat"));
  /*!\brief OUTPUT_FORMAT \n DESCRIPTION: I/O format for output plots. \n OPTIONS: see \link Output_Map \endlink \n
   * DEFAULT: TECPLOT \ingroup Config */
  AddEnumOption("DV_SENSITIVITY_FORMAT", sensitivityFileFormat, SENSITIVITY_MAP, SU2_NATIVE);
  /* DESCRIPTION: Hold the grid fixed in a region */
  AddBoolOption("HOLD_GRID_FIXED", holdGridFixed, false);
  gridFix[0] = -1E15;
  gridFix[1] = -1E15;
  gridFix[2] = -1E15;
  gridFix[3] = 1E15;
  gridFix[4] = 1E15;
  gridFix[5] = 1E15;
  /* DESCRIPTION: Coordinates of the box where the grid will be deformed (Xmin, Ymin, Zmin, Xmax, Ymax, Zmax) */
  AddDoubleArrayOption("HOLD_GRID_FIXED_COORD", 6, false, gridFix);

  /*!\par CONFIG_CATEGORY: Deformable mesh \ingroup Config*/
  /*--- option related to deformable meshes ---*/
  /* DESCRIPTION: Decide whether the mesh will undergo deformations */
  AddBoolOption("DEFORM_MESH", deformMesh, false);
  /* DESCRIPTION: Print the residuals during mesh deformation to the console */
  AddBoolOption("DEFORM_CONSOLE_OUTPUT", deformOutput, false);
  /* DESCRIPTION: Number of nonlinear deformation iterations (surface deformation increments) */
  AddUnsignedLongOption("DEFORM_NONLINEAR_ITER", gridDefNonlinearIter, 1);
  /* DESCRIPTION: Deform coefficient (-1.0 to 0.5) */
  AddDoubleOption("DEFORM_COEFF", deformCoeff, 1E6);
  /* DESCRIPTION: Deform limit in m or inches */
  AddDoubleOption("DEFORM_LIMIT", deformLimit, 1E6);
  /* DESCRIPTION: Type of element stiffness imposed for FEA mesh deformation (INVERSE_VOLUME, WALL_DISTANCE,
   * CONSTANT_STIFFNESS) */
  AddEnumOption("DEFORM_STIFFNESS_TYPE", deformStiffnessType, DEFORM_STIFFNESS_MAP, SOLID_WALL_DISTANCE);
  /* DESCRIPTION: Young's modulus for constant stiffness FEA method of grid deformation */
  AddDoubleOption("DEFORM_ELASTICITY_MODULUS", deformElasticityMod, 2E11);
  /* DESCRIPTION: Poisson's ratio for constant stiffness FEA method of grid deformation */
  AddDoubleOption("DEFORM_POISSONS_RATIO", deformPoissonRatio, 0.3);
  /* DESCRIPTION: Size of the layer of highest stiffness for wall distance-based mesh stiffness */
  AddDoubleOption("DEFORM_STIFF_LAYER_SIZE", deformStiffLayerSize, 0.0);
  /*  DESCRIPTION: Linear solver for the mesh deformation\n OPTIONS: see \link Linear_Solver_Map \endlink \n DEFAULT:
   * FGMRES \ingroup Config*/
  AddEnumOption("DEFORM_LINEAR_SOLVER", kindDeformLinearSolver, LINEAR_SOLVER_MAP, FGMRES);
  /*  \n DESCRIPTION: Preconditioner for the Krylov linear solvers \n OPTIONS: see \link Linear_Solver_Prec_Map \endlink
   * \n DEFAULT: LU_SGS \ingroup Config*/
  AddEnumOption("DEFORM_LINEAR_SOLVER_PREC", kindDeformLinearSolverPrec, LINEAR_SOLVER_PREC_MAP, ILU);
  /* DESCRIPTION: Minimum error threshold for the linear solver for the implicit formulation */
  AddDoubleOption("DEFORM_LINEAR_SOLVER_ERROR", deformLinearSolverError, 1E-14);
  /* DESCRIPTION: Maximum number of iterations of the linear solver for the implicit formulation */
  AddUnsignedLongOption("DEFORM_LINEAR_SOLVER_ITER", deformLinearSolverIter, 1000);
  /* DESCRIPTION: Type of mesh deformation */
  AddEnumOption("DEFORM_KIND", deformKind, DEFORM_KIND_MAP, DeformKind::ELASTIC);
  /* DESCRIPTION: Use of data reduction methods for RBF interpolated mesh deformation. */
  AddBoolOption("RBF_DATA_REDUCTION", rbfParam.dataReduction, true);
  /* DESCRIPTION: Tolerance for the data reduction methods used in RBF mesh deformation. */
  AddDoubleOption("RBF_GREEDY_TOLERANCE", rbfParam.greedyTolerance, 1E-2);

  /*!\par CONFIG_CATEGORY: FEM flow solver definition \ingroup Config*/
  /*--- Options related to the finite element flow solver---*/

  /* DESCRIPTION: Riemann solver used for DG (ROE, LAX-FRIEDRICH, AUSM, HLLC, VAN_LEER) */
  AddEnumOption("RIEMANN_SOLVER_FEM", riemannSolverFEM, UPWIND_MAP, UPWIND::ROE);
  /* DESCRIPTION: Constant factor applied for quadrature with straight elements (2.0 by default) */
  AddDoubleOption("QUADRATURE_FACTOR_STRAIGHT_FEM", quadratureFactorStraight, 2.0);
  /* DESCRIPTION: Constant factor applied for quadrature with curved elements (3.0 by default) */
  AddDoubleOption("QUADRATURE_FACTOR_CURVED_FEM", quadratureFactorCurved, 3.0);
  /* DESCRIPTION: Factor applied during quadrature in time for ADER-DG. (2.0 by default) */
  AddDoubleOption("QUADRATURE_FACTOR_TIME_ADER_DG", quadratureFactorTimeADERDG, 2.0);
  /* DESCRIPTION: Factor for the symmetrizing terms in the DG FEM discretization (1.0 by default) */
  AddDoubleOption("THETA_INTERIOR_PENALTY_DG_FEM", thetaInteriorPenaltyDGFEM, 1.0);
  /* DESCRIPTION: Compute the entropy in the fluid model (YES, NO) */
  AddBoolOption("COMPUTE_ENTROPY_FLUID_MODEL", computeEntropy, true);
  /* DESCRIPTION: Use the lumped mass matrix for steady DGFEM computations */
  AddBoolOption("USE_LUMPED_MASSMATRIX_DGFEM", useLumpedMassMatrixDGFEM, false);
  /* DESCRIPTION: Only compute the exact Jacobian of the spatial discretization (NO, YES) */
  AddBoolOption("JACOBIAN_SPATIAL_DISCRETIZATION_ONLY", jacobianSpatialDiscretizationOnly, false);

  /* DESCRIPTION: Number of aligned bytes for the matrix multiplications. Multiple of 64. (128 by default) */
  AddUnsignedShortOption("ALIGNED_BYTES_MATMUL", byteAlignmentMatMul, 128);

  /*!\par CONFIG_CATEGORY: FEA solver \ingroup Config*/
  /*--- Options related to the FEA solver ---*/

  /*!\brief FEA_FILENAME \n DESCRIPTION: Filename to input for element-based properties \n Default:
   * default_element_properties \ingroup Config */
  AddStringOption("FEA_FILENAME", feaFileName, string("default_element_properties"));
  /* DESCRIPTION: Determine if advanced features are used from the element-based FEA analysis (NO, YES = experimental)
   */
  AddBoolOption("FEA_ADVANCED_MODE", feaAdvancedMode, false);

  /* DESCRIPTION: Modulus of elasticity */
  AddDoubleListOption("ELASTICITY_MODULUS", nElasticityMod, elasticityMod);
  /* DESCRIPTION: Poisson ratio */
  AddDoubleListOption("POISSON_RATIO", nPoissonRatio, poissonRatio);
  /* DESCRIPTION: Material density */
  AddDoubleListOption("MATERIAL_DENSITY", nMaterialDensity, materialDensity);
  /* DESCRIPTION: Material thermal expansion coefficient */
  AddDoubleListOption("MATERIAL_THERMAL_EXPANSION_COEFF", nMaterialThermalExpansion, materialThermalExpansion);
  /* DESCRIPTION: Temperature at which there is no stress from thermal expansion */
  AddDoubleOption("MATERIAL_REFERENCE_TEMPERATURE", materialReferenceTemperature, 288.15);
  /* DESCRIPTION: Knowles B constant */
  AddDoubleOption("KNOWLES_B", knowlesB, 1.0);
  /* DESCRIPTION: Knowles N constant */
  AddDoubleOption("KNOWLES_N", knowlesN, 1.0);

  /*  DESCRIPTION: Include DE effects
   *  Options: NO, YES \ingroup Config */
  AddBoolOption("DE_EFFECTS", deEffects, false);
  /*!\brief ELECTRIC_FIELD_CONST \n DESCRIPTION: Value of the Dielectric Elastomer constant */
  AddDoubleListOption("ELECTRIC_FIELD_CONST", nElectricConstant, electricConstant);
  /* DESCRIPTION: Modulus of the Electric Fields */
  AddDoubleListOption("ELECTRIC_FIELD_MOD", nElectricField, electricFieldMod);
  /* DESCRIPTION: Direction of the Electic Fields */
  AddDoubleListOption("ELECTRIC_FIELD_DIR", nDimElectricField, electricFieldDir);

  /*!\brief DESIGN_VARIABLE_FEA
   *  \n DESCRIPTION: Design variable for FEA problems \n OPTIONS: See \link DVFEA_Map \endlink \n DEFAULT
   * VENKATAKRISHNAN \ingroup Config */
  AddEnumOption("DESIGN_VARIABLE_FEA", kindDVFEA, DVFEA_MAP, NODV_FEA);
  /*  DESCRIPTION: Consider a reference solution for the structure (optimization applications)
   *  Options: NO, YES \ingroup Config */
  AddBoolOption("REFERENCE_GEOMETRY", refGeom, false);
  /*!\brief REFERENCE_GEOMETRY_PENALTY\n DESCRIPTION: Penalty weight value for the objective function \ingroup Config*/
  AddDoubleOption("REFERENCE_GEOMETRY_PENALTY", refGeomPenalty, 1E6);
  /*!\brief REFERENCE_GEOMETRY_FILENAME \n DESCRIPTION: Reference geometry filename \n Default: reference_geometry
   * \ingroup Config */
  AddStringOption("REFERENCE_GEOMETRY_FILENAME", refGeomFEMFileName, string("reference_geometry"));
  /*!\brief REFERENCE_GEOMETRY_FORMAT \n DESCRIPTION: Format of the reference geometry file \n OPTIONS: see \link
   * Input_Ref_Map \endlink \n DEFAULT: SU2 \ingroup Config*/
  AddEnumOption("REFERENCE_GEOMETRY_FORMAT", refGeomFileFormat, INPUT_REF_MAP, SU2_REF);
  /*!\brief REFERENCE_GEOMETRY_SURFACE\n DESCRIPTION: If true consider only the surfaces where loads are applied.
   * \ingroup Config*/
  AddBoolOption("REFERENCE_GEOMETRY_SURFACE", refGeomSurf, false);

  /*!\brief REFERENCE_NODE\n  DESCRIPTION: Reference node for the structure (optimization applications) */
  AddUnsignedLongOption("REFERENCE_NODE", refNodeID, 0);
  /*!\brief REFERENCE_NODE_DISPLACEMENT\n DESCRIPTION: Target displacement of the reference node \ingroup Config*/
  AddDoubleListOption("REFERENCE_NODE_DISPLACEMENT", nDimRefNode, refNodeDisplacement);
  /*!\brief REFERENCE_NODE_PENALTY\n DESCRIPTION: Penalty weight value for the objective function \ingroup Config*/
  AddDoubleOption("REFERENCE_NODE_PENALTY", refNodePenalty, 1E3);

  /*!\brief TOTAL_DV_PENALTY\n DESCRIPTION: Penalty weight value to maintain the total sum of DV constant \ingroup
   * Config*/
  AddDoubleOption("TOTAL_DV_PENALTY", dvPenalty, 0);

  /*!\brief STRESS_PENALTY_PARAM\n DESCRIPTION: Maximum allowed stress and KS exponent for structural optimization
   * \ingroup Config*/
  AddDoubleArrayOption("STRESS_PENALTY_PARAM", 2, false, stressPenaltyParam.data());

  /*!\brief REGIME_TYPE \n  DESCRIPTION: Geometric condition \n OPTIONS: see \link Struct_Map \endlink \ingroup Config*/
  AddEnumOption("GEOMETRIC_CONDITIONS", kindStructSolver, STRUCT_MAP, StructDeformation::SMALL);
  /*!\brief REGIME_TYPE \n  DESCRIPTION: Material model \n OPTIONS: see \link Material_Map \endlink \ingroup Config*/
  AddEnumOption("MATERIAL_MODEL", kindMaterial, MATERIAL_MAP, StructModel::LINEAR_ELASTIC);
  /*!\brief REGIME_TYPE \n  DESCRIPTION: Compressibility of the material \n OPTIONS: see \link MatComp_Map \endlink
   * \ingroup Config*/
  AddEnumOption("MATERIAL_COMPRESSIBILITY", kindMaterialCompress, MAT_COMP_MAP, StructCompress::COMPRESSIBLE);

  /*  DESCRIPTION: Consider a prestretch in the structural domain
   *  Options: NO, YES \ingroup Config */
  AddBoolOption("PRESTRETCH", prestretch, false);
  /*!\brief PRESTRETCH_FILENAME \n DESCRIPTION: Filename to input for prestretching membranes \n Default:
   * prestretch_file.dat \ingroup Config */
  AddStringOption("PRESTRETCH_FILENAME", prestretchFEMFileName, string("prestretch_file"));

  /* DESCRIPTION: Iterative method for non-linear structural analysis */
  AddEnumOption("NONLINEAR_FEM_SOLUTION_METHOD", kindSpaceIteSchemeFEA, SPACE_ITE_MAP_FEA, StructSpaceIte::NEWTON);
  /* DESCRIPTION: Formulation for bidimensional elasticity solver */
  AddEnumOption("FORMULATION_ELASTICITY_2D", kind2DElasForm, ELAS_FORM_2D, Struct2dform::PLANE_STRAIN);
  /*  DESCRIPTION: Apply centrifugal forces
   *  Options: NO, YES \ingroup Config */
  AddBoolOption("CENTRIFUGAL_FORCE", centrifugalForce, false);
  /*  DESCRIPTION: Temporary: pseudo static analysis (no density in dynamic analysis)
   *  Options: NO, YES \ingroup Config */
  AddBoolOption("PSEUDO_STATIC", pseudoStatic, false);
  /* DESCRIPTION: Parameter alpha for Newmark scheme (s) */
  AddDoubleOption("NEWMARK_BETA", newmarkBeta, 0.25);
  /* DESCRIPTION: Parameter gamma for Newmark scheme (s) */
  AddDoubleOption("NEWMARK_GAMMA", newmarkGamma, 0.5);
  /* DESCRIPTION: Apply the load as a ramp */
  AddBoolOption("RAMP_LOADING", rampLoad, false);
  /* DESCRIPTION: Time while the load is to be increased linearly */
  AddDoubleOption("RAMP_TIME", rampTime, 1.0);
  /* DESCRIPTION: Transfer method used for multiphysics problems */
  AddEnumOption("DYNAMIC_LOAD_TRANSFER", dynamicLoadTransfer, DYN_TRANSFER_METHOD_MAP, POL_ORDER_1);

  /* DESCRIPTION: Newmark - Generalized alpha - coefficients */
  AddDoubleListOption("TIME_INT_STRUCT_COEFFS", nIntCoeffs, intCoeffs);

  /*  DESCRIPTION: Apply dead loads. Options: NO, YES \ingroup Config */
  AddBoolOption("INCREMENTAL_LOAD", incrementalLoad, false);
  /* DESCRIPTION: Maximum number of increments of the  */
  AddUnsignedLongOption("NUMBER_INCREMENTS", incLoadNincrements, 10);

  incCrit[0] = 0.0;
  incCrit[1] = 0.0;
  incCrit[2] = 0.0;
  /* DESCRIPTION: Definition of the  UTOL RTOL ETOL*/
  AddDoubleArrayOption("INCREMENTAL_CRITERIA", 3, false, incCrit);

  /* DESCRIPTION: Use of predictor */
  AddBoolOption("PREDICTOR", predictor, false);
  /* DESCRIPTION: Order of the predictor */
  AddUnsignedShortOption("PREDICTOR_ORDER", predOrder, 0);

  /* DESCRIPTION: Topology optimization options */
  AddBoolOption("TOPOLOGY_OPTIMIZATION", topologyOptimization, false);
  AddStringOption("TOPOL_OPTIM_OUTFILE", topOptimOutputFile, string("element_derivatives.dat"));
  AddDoubleOption("TOPOL_OPTIM_SIMP_EXPONENT", simpExponent, 1.0);
  AddDoubleOption("TOPOL_OPTIM_SIMP_MINSTIFF", simpMinimumStiffness, 0.001);
  AddEnumListOption("TOPOL_OPTIM_FILTER_KERNEL", topOptimNKernel, topOptimKernels, FILTER_KERNEL_MAP);
  AddDoubleListOption("TOPOL_OPTIM_FILTER_RADIUS", topOptimNRadius, topOptimFilterRadius);
  AddDoubleListOption("TOPOL_OPTIM_KERNEL_PARAM", topOptimNKernelParams, topOptimKernelParams);
  AddUnsignedShortOption("TOPOL_OPTIM_SEARCH_LIMIT", topOptimSearchLim, 0);
  AddEnumOption("TOPOL_OPTIM_PROJECTION_TYPE", topOptimProjType, PROJECTION_FUNCTION_MAP, EnumProjectionFunction::NONE);
  AddDoubleOption("TOPOL_OPTIM_PROJECTION_PARAM", topOptimProjParam, 0.0);

  /* CONFIG_CATEGORY: FSI solver */
  /*--- Options related to the FSI solver ---*/

  /* DESCRIPTION: ID of the region we want to compute the sensitivities using direct differentiation */
  AddUnsignedShortOption("FEA_ID_DIRECTDIFF", nIDDV, 0);

  /* DESCRIPTION: Restart from a steady state (sets grid velocities to 0 when loading the restart). */
  AddBoolOption("RESTART_STEADY_STATE", steadyRestart, false);

  /*!\par CONFIG_CATEGORY: Multizone definition \ingroup Config*/
  /*--- Options related to multizone problems ---*/

  /* DESCRIPTION List of config files for each zone in a multizone setup with SOLVER=MULTIPHYSICS
   * Order here has to match the order in the meshfile if just one is used. */
  AddStringListOption("CONFIG_LIST", nConfigFiles, configFilenames);

  /* DESCRIPTION: Determines if the multizone problem is solved for time-domain. */
  AddBoolOption("TIME_DOMAIN", timeDomain, false);
  /* DESCRIPTION: Number of outer iterations in the multizone problem. */
  AddUnsignedLongOption("OUTER_ITER", nOuterIter, 1);
  /* DESCRIPTION: Number of inner iterations in each multizone block. */
  AddUnsignedLongOption("INNER_ITER", nInnerIter, 1);
  /* DESCRIPTION: Number of time steps solved in the multizone problem. */
  AddUnsignedLongOption("TIME_ITER", nTimeIter, 1);
  /* DESCRIPTION: Number of iterations in each single-zone block. */
  AddUnsignedLongOption("ITER", nIter, 1000);
  /* DESCRIPTION: Restart iteration in the multizone problem. */
  AddUnsignedLongOption("RESTART_ITER", restartIter, 1);
  /* DESCRIPTION: Minimum error threshold for the linear solver for the implicit formulation */
  AddDoubleOption("TIME_STEP", timeStep, 0.0);
  /* DESCRIPTION: Total Physical Time for time-domain problems (s) */
  AddDoubleOption("MAX_TIME", maxTime, 1.0);
  /* DESCRIPTION: Determines if the special output is written out */
  AddBoolOption("SPECIAL_OUTPUT", specialOutput, false);

  /* DESCRIPTION: Determines if the convergence history of each individual zone is written to screen */
  AddBoolOption("WRT_ZONE_CONV", wrtZoneConv, false);
  /* DESCRIPTION: Determines if the convergence history of each individual zone is written to file */
  AddBoolOption("WRT_ZONE_HIST", wrtZoneHist, false);

  /* DESCRIPTION: Determines if the forces breakdown is written out */
  AddBoolOption("WRT_FORCES_BREAKDOWN", wrtForcesBreakdown, false);

  /*!\par KIND_INTERPOLATION \n
   * DESCRIPTION: Type of interpolation to use for multi-zone problems. \n OPTIONS: see \link Interpolator_Map \endlink
   * Sets Kind_Interpolation \ingroup Config
   */
  AddEnumOption("KIND_INTERPOLATION", kindInterpolation, INTERPOLATOR_MAP, InterfaceInterpolator::NEAREST_NEIGHBOR);

  /*  DESCRIPTION: Use conservative approach for interpolating between meshes. */
  AddBoolOption("CONSERVATIVE_INTERPOLATION", conservativeInterpolation, true);

  AddUnsignedShortOption("NUM_NEAREST_NEIGHBORS", numNearestNeighbors, 1);

  /*!\par KIND_INTERPOLATION \n
   * DESCRIPTION: Type of radial basis function to use for radial basis function interpolation. \n OPTIONS: see \link
   * RadialBasis_Map \endlink Sets Kind_RadialBasis \ingroup Config
   */
  AddEnumOption("KIND_RADIAL_BASIS_FUNCTION", kindRadialBasisFunction, RADIAL_BASIS_FUNCTION_MAP,
                RadialBasis::WENDLAND_C2);

  /*  DESCRIPTION: Use polynomial term in radial basis function interpolation.
   *  Options: NO, YES \ingroup Config */
  AddBoolOption("RADIAL_BASIS_FUNCTION_POLYNOMIAL_TERM", radialBasisFunctionPolynomialOption, true);

  /* DESCRIPTION: Radius for radial basis function. */
  AddDoubleOption("RADIAL_BASIS_FUNCTION_PARAMETER", radialBasisFunctionParameter, 1.0);

  /* DESCRIPTION: Tolerance to prune small coefficients from the RBF interpolation matrix. */
  AddDoubleOption("RADIAL_BASIS_FUNCTION_PRUNE_TOLERANCE", radialBasisFunctionPruneTol, 1e-6);

  /*!\par INLETINTERPOLATION \n
   * DESCRIPTION: Type of spanwise interpolation to use for the inlet face. \n OPTIONS: see \link
   * Inlet_SpanwiseInterpolation_Map \endlink Sets Kind_InletInterpolation \ingroup Config
   */
  AddEnumOption("INLET_INTERPOLATION_FUNCTION", kindInletInterpolationFunction, INLET_SPANWISE_INTERPOLATION_MAP,
                InletSpanwiseInterp::NONE);

  /*!\par INLETINTERPOLATION \n
   * DESCRIPTION: Type of spanwise interpolation to use for the inlet face. \n OPTIONS: see \link
   * Inlet_SpanwiseInterpolation_Map \endlink Sets Kind_InletInterpolation \ingroup Config
   */
  AddEnumOption("INLET_INTERPOLATION_DATA_TYPE", kindInletInterpolationType, INLET_SPANWISE_INTERPOLATION_TYPE_MAP,
                InletInterpType::VR_VTHETA);

  AddBoolOption("PRINT_INLET_INTERPOLATED_DATA", printInletInterpolatedData, false);

  /* DESCRIPTION: Number of FSI iterations during which a ramp is applied */
  AddUnsignedShortOption("RAMP_FSI_ITER", nIterFSIRamp, 2);
  /* DESCRIPTION: Aitken's static relaxation factor */
  AddDoubleOption("STAT_RELAX_PARAMETER", aitkenStatRelax, 0.4);
  /* DESCRIPTION: Aitken's dynamic maximum relaxation factor for the first iteration */
  AddDoubleOption("AITKEN_DYN_MAX_INITIAL", aitkenDynMaxInit, 0.5);
  /* DESCRIPTION: Aitken's dynamic minimum relaxation factor for the first iteration */
  AddDoubleOption("AITKEN_DYN_MIN_INITIAL", aitkenDynMinInit, 0.5);
  /* DESCRIPTION: Kind of relaxation */
  AddEnumOption("BGS_RELAXATION", kindBGSRelaxMethod, AITKEN_FORM_MAP, BgsRelaxation::NONE);
  /* DESCRIPTION: Relaxation required */
  AddBoolOption("RELAXATION", relaxation, false);

  /*!\par CONFIG_CATEGORY: Radiation solver \ingroup Config*/
  /*--- Options related to the radiation solver ---*/

  /* DESCRIPTION: Type of radiation model */
  AddEnumOption("RADIATION_MODEL", kindRadiation, RADIATION_MAP, RadiationModel::NONE);

  /* DESCRIPTION: Kind of initialization of the P1 model  */
  AddEnumOption("P1_INITIALIZATION", kindP1Init, P1_INIT_MAP, P1Init::TEMPERATURE);

  /* DESCRIPTION: Absorption coefficient */
  AddDoubleOption("ABSORPTION_COEFF", absorptionCoeff, 1.0);
  /* DESCRIPTION: Scattering coefficient */
  AddDoubleOption("SCATTERING_COEFF", scatteringCoeff, 0.0);

  /* DESCRIPTION: Apply a volumetric heat source as a source term (NO, YES) in the form of an ellipsoid*/
  AddBoolOption("HEAT_SOURCE", heatSource, false);
  /* DESCRIPTION: Value of the volumetric heat source */
  AddDoubleOption("HEAT_SOURCE_VAL", valHeatSource, 0.0);
  /* DESCRIPTION: Rotation of the volumetric heat source respect to Z axis */
  AddDoubleOption("HEAT_SOURCE_ROTATION_Z", heatSourceRotZ, 0.0);
  /* DESCRIPTION: Position of heat source center (Heat_Source_Center_X, Heat_Source_Center_Y, Heat_Source_Center_Z) */
  hsCenter[0] = 0.0;
  hsCenter[1] = 0.0;
  hsCenter[2] = 0.0;
  AddDoubleArrayOption("HEAT_SOURCE_CENTER", 3, false, hsCenter);
  /* DESCRIPTION: Vector of heat source radii (Heat_Source_Axes_A, Heat_Source_Axes_B, Heat_Source_Axes_C) */
  hsAxes[0] = 1.0;
  hsAxes[1] = 1.0;
  hsAxes[2] = 1.0;
  AddDoubleArrayOption("HEAT_SOURCE_AXES", 3, false, hsAxes);

  /*!\brief MARKER_EMISSIVITY DESCRIPTION: Wall emissivity of the marker for radiation purposes \n
   * Format: ( marker, emissivity of the marker, ... ) \ingroup Config  */
  AddStringDoubleListOption("MARKER_EMISSIVITY", nMarkerEmissivity, markerEmissivity, wallEmissivity);

  /* DESCRIPTION:  Courant-Friedrichs-Lewy condition of the finest grid in radiation solvers */
  AddDoubleOption("CFL_NUMBER_RAD", cflRad, 1.0);

  /*!\par CONFIG_CATEGORY: Heat solver \ingroup Config*/
  /*--- options related to the heat solver ---*/

  /* DESCRIPTION: CHT interface coupling methods */
  /*  Options: NO, YES \ingroup Config */
  AddEnumOption("CHT_COUPLING_METHOD", kindCHTCoupling, CHT_COUPLING_MAP,
                ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX);

  /*!\par CONFIG_CATEGORY: Visualize Control Volumes \ingroup Config*/
  /*--- options related to visualizing control volumes ---*/

  /* DESCRIPTION: Node number for the CV to be visualized (tecplot) */
  AddLongOption("VISUALIZE_CV", visualizeCV, -1);

  /*!\par CONFIG_CATEGORY: Inverse design problem \ingroup Config*/
  /*--- options related to inverse design problem ---*/

  /* DESCRIPTION: Evaluate inverse design on the surface  */
  AddBoolOption("INV_DESIGN_CP", invDesignCp, false);

  /* DESCRIPTION: Evaluate inverse design on the surface  */
  AddBoolOption("INV_DESIGN_HEATFLUX", invDesignHeatFlux, false);

  /*!\par CONFIG_CATEGORY: Unsupported options \ingroup Config*/
  /*--- Options that are experimental and not intended for general use ---*/

  /* DESCRIPTION: Write extra output (EXPERIMENTAL, NOT FOR GENERAL USE) */
  AddBoolOption("EXTRA_OUTPUT", extraOutput, false);

  /* DESCRIPTION: Write extra heat output for a given heat solver zone */
  AddLongOption("EXTRA_HEAT_ZONE_OUTPUT", extraHeatOutputZone, -1);

  /*--- options related to the FFD problem ---*/
  /*!\par CONFIG_CATEGORY:FFD point inversion \ingroup Config*/

  /* DESCRIPTION: Fix I plane */
  AddShortListOption("FFD_FIX_I", nFFDFixIDir, ffdFixIDir);

  /* DESCRIPTION: Fix J plane */
  AddShortListOption("FFD_FIX_J", nFFDFixJDir, ffdFixJDir);

  /* DESCRIPTION: Fix K plane */
  AddShortListOption("FFD_FIX_K", nFFDFixKDir, ffdFixKDir);

  /* DESCRIPTION: FFD symmetry plane (j=0) */
  AddBoolOption("FFD_SYMMETRY_PLANE", ffdSymmetryPlane, false);

  /* DESCRIPTION: Define different coordinates systems for the FFD */
  AddEnumOption("FFD_COORD_SYSTEM", ffdCoordSystem, COORD_SYSTEM_MAP, CARTESIAN);

  /* DESCRIPTION: Axis information for the spherical and cylindrical coord system */
  ffdAxis[0] = 0.0;
  ffdAxis[1] = 0.0;
  ffdAxis[2] = 0.0;
  AddDoubleArrayOption("FFD_AXIS", 3, false, ffdAxis);

  /* DESCRIPTION: Number of total iterations in the FFD point inversion */
  AddUnsignedShortOption("FFD_ITERATIONS", nFFDIter, 500);

  /* DESCRIPTION: Free surface damping coefficient */
  AddDoubleOption("FFD_TOLERANCE", ffdTol, 1E-10);

  /* DESCRIPTION: Procedure to prevent self-intersections within the FFD box based on Jacobian determinant */
  AddBoolOption("FFD_INTPREV", ffdIntPrev, NO);

  /* DESCRIPTION: Number of total iterations in the convexity check procedure */
  AddUnsignedShortOption("FFD_INTPREV_ITER", ffdIntPrevMaxIter, 10);

  /* DESCRIPTION: Recursion depth in the FFD self-intersection prevention */
  AddUnsignedShortOption("FFD_INTPREV_DEPTH", ffdIntPrevMaxDepth, 3);

  /* DESCRIPTION: Convexity check on all mesh elements */
  AddBoolOption("CONVEXITY_CHECK", convexityCheck, NO);

  /* DESCRIPTION: Number of total iterations in the convexity check procedure */
  AddUnsignedShortOption("CONVEXITY_CHECK_ITER", convexityCheckMaxIter, 10);

  /* DESCRIPTION: Recursion depth in the FFD self-intersection prevention */
  AddUnsignedShortOption("CONVEXITY_CHECK_DEPTH", convexityCheckMaxDepth, 3);

  /* DESCRIPTION: Definition of the FFD boxes */
  AddFFDDefOption("FFD_DEFINITION", nFFDBox, coordFFDBox, tagFFDBox);

  /* DESCRIPTION: Definition of the FFD boxes */
  AddFFDDegreeOption("FFD_DEGREE", nFFDBox, degreeFFDBox);

  /* DESCRIPTION: Surface continuity at the intersection with the FFD */
  AddEnumOption("FFD_CONTINUITY", ffdContinuity, CONTINUITY_MAP, DERIVATIVE_2ND);

  /* DESCRIPTION: Kind of blending for the FFD definition */
  AddEnumOption("FFD_BLENDING", ffdBlending, BLENDING_MAP, BEZIER);

  /* DESCRIPTION: Order of the BSplines for BSpline Blending function */
  ffdCoeff[0] = 2;
  ffdCoeff[1] = 2;
  ffdCoeff[2] = 2;
  AddDoubleArrayOption("FFD_BSPLINE_ORDER", 3, false, ffdCoeff);

  /*--- Options for the automatic differentiation methods ---*/
  /*!\par CONFIG_CATEGORY: Automatic Differentation options\ingroup Config*/

  /* DESCRIPTION: Direct differentiation mode (forward) */
  AddEnumOption("DIRECT_DIFF", directDiff, DIRECT_DIFF_VAR_MAP, NO_DERIVATIVE);

  /* DESCRIPTION: Automatic differentiation mode (reverse) */
  AddBoolOption("AUTO_DIFF", adMode, NO);

  /* DESCRIPTION: Preaccumulation in the AD mode. */
  AddBoolOption("PREACC", adPreaccumulation, YES);

  /* DESCRIPTION: Specify the tape which is checked in a tape debug run. */
  AddEnumOption("CHECK_TAPE_TYPE", adCheckTapeType, CHECK_TAPE_TYPE_MAP, CheckTapeType::FULL_SOLVER);

  /* DESCRIPTION: Specify the tape which is checked in a tape debug run. */
  AddEnumOption("CHECK_TAPE_VARIABLES", adCheckTapeVariables, CHECK_TAPE_VARIABLES_MAP,
                CheckTapeVariables::SOLVER_VARIABLES);

  /*--- options that are used in the python optimization scripts. These have no effect on the c++ toolsuite ---*/
  /*!\par CONFIG_CATEGORY:Python Options\ingroup Config*/

  /* DESCRIPTION: Gradient method */
  AddPythonOption("GRADIENT_METHOD");

  /* DESCRIPTION: Geometrical Parameter */
  AddPythonOption("GEO_PARAM");

  /* DESCRIPTION: Setup for design variables */
  AddPythonOption("DEFINITION_DV");

  /* DESCRIPTION: Maximum number of iterations */
  AddPythonOption("OPT_ITERATIONS");

  /* DESCRIPTION: Requested accuracy */
  AddPythonOption("OPT_ACCURACY");

  /*!\brief OPT_COMBINE_OBJECTIVE
   *  \n DESCRIPTION: Flag specifying whether to internally combine a multi-objective function or treat separately */
  AddPythonOption("OPT_COMBINE_OBJECTIVE");

  /* DESCRIPTION: Current value of the design variables */
  AddPythonOption("DV_VALUE_NEW");

  /* DESCRIPTION: Previous value of the design variables */
  AddPythonOption("DV_VALUE_OLD");

  /* DESCRIPTION: Number of partitions of the mesh */
  AddPythonOption("NUMBER_PART");

  /* DESCRIPTION: Optimization objective function with optional scaling factor*/
  AddPythonOption("OPT_OBJECTIVE");

  /* DESCRIPTION: Optimization constraint functions with optional scaling factor */
  AddPythonOption("OPT_CONSTRAINT");

  /* DESCRIPTION: Finite different step for gradient estimation */
  AddPythonOption("FIN_DIFF_STEP");

  /* DESCRIPTION: Verbosity of the python scripts to Stdout */
  AddPythonOption("CONSOLE");

  /* DESCRIPTION: Flag specifying if the mesh was decomposed */
  AddPythonOption("DECOMPOSED");

  /* DESCRIPTION: Optimization gradient factor */
  AddPythonOption("OPT_GRADIENT_FACTOR");

  /* DESCRIPTION: Upper bound for the optimizer */
  AddPythonOption("OPT_BOUND_UPPER");

  /* DESCRIPTION: Lower bound for the optimizer */
  AddPythonOption("OPT_BOUND_LOWER");

  /* DESCRIPTION: Number of zones of the problem */
  AddPythonOption("NZONES");

  /* DESCRIPTION: ParMETIS load balancing tolerance */
  AddDoubleOption("PARMETIS_TOLERANCE", parMETISTolerance, 0.02);

  /* DESCRIPTION: ParMETIS load balancing weight for points */
  AddLongOption("PARMETIS_POINT_WEIGHT", parMETISPointWgt, 0);

  /* DESCRIPTION: ParMETIS load balancing weight for edges (equiv. to neighbors) */
  AddLongOption("PARMETIS_EDGE_WEIGHT", parMETISEdgeWgt, 1);

  /*--- options that are used in the Hybrid RANS/LES Simulations  ---*/
  /*!\par CONFIG_CATEGORY:Hybrid_RANSLES Options\ingroup Config*/

  /* DESCRIPTION: Starting Iteration for windowing approach */
  AddUnsignedLongOption("WINDOW_START_ITER", startWindowIteration, 0);

  /* DESCRIPTION: Window (weight) function for the cost-functional in the reverse sweep */
  AddEnumOption("WINDOW_FUNCTION", kindWindowFct, WINDOW_MAP, WindowFunction::SQUARE);

  /* DESCRIPTION: DES Constant */
  AddDoubleOption("DES_CONST", constDES, 0.65);

  /* DESCRIPTION: SBS lengthscale coefficient */
  AddDoubleOption("SBS_LENGTHSCALE_COEFF", sbsParam.sbsCdelta, 0.02);

  /* DESCRIPTION: Maximum number of smoothing iterations for SBS model. */
  AddUnsignedShortOption("SBS_MAX_ITER_SMOOTH", sbsParam.sbsMaxIterSmooth, 100);

  /* DESCRIPTION: SBS timescale coefficient */
  AddDoubleOption("SBS_TIMESCALE_COEFF", sbsParam.sbsCtau, 0.05);

  /* DESCRIPTION: SBS intensity coefficient */
  AddDoubleOption("SBS_INTENSITY_COEFF", sbsParam.sbsCmag, 1.0);

  /* DESCRIPTION: Specify Hybrid RANS/LES model */
  AddEnumOption("HYBRID_RANSLES", kindHybridRANSLES, HYBRID_RANSLES_MAP, NO_HYBRIDRANSLES);

  /* DESCRIPTION: Specify if the Stochastic Backscatter Model must be activated */
  AddBoolOption("STOCHASTIC_BACKSCATTER", sbsParam.stochasticBackscatter, false);

  /* DESCRIPTION: Specify if the LES mode must be enforced */
  AddBoolOption("ENFORCE_LES", enforceLES, false);

  /* DESCRIPTION: Specify if the stochastic source term must be included in the turbulence model equation */
  AddBoolOption("SBS_SOURCE_NU_EQUATION", sbsParam.stochSourceNu, true);

  /* DESCRIPTION: Enable diagnostics of the stochastic source term in Langevin equation. */
  AddBoolOption("SBS_SOURCE_DIAGNOSTICS", sbsParam.stochSourceDiagnostics, false);

  /* DESCRIPTION: Relaxation factor for the stochastic source term (Stochastic Backscatter Model) */
  AddDoubleOption("SBS_RELAXATION_FACTOR", sbsParam.stochSourceRelax, 0.0);

  /* DESCRIPTION: Apply Stochastic Backscatter Model only in a bounded box */
  AddBoolOption("SBS_IN_BOX", sbsParam.stochBackscatterInBox, false);

  /* DESCRIPTION: Specify extents of box where Stochastic Backscatter Model is active */
  AddDoubleArrayOption("SBS_BOX_BOUNDS", 6, false, sbsParam.stochBackscatterBoxBounds);

  /* DESCRIPTION: Shielding function lower threshold for application of Stochastic Backscatter Model */
  AddDoubleOption("SBS_FD_LOWER_THRESHOLD", sbsParam.stochFdThreshold, 0.9);

  /* DESCRIPTION: Filter width for LES (if negative, it is computed based on the local cell size) */
  AddDoubleOption("LES_FILTER_WIDTH", lesFilterWidth, -1.0);

  /* DESCRIPTION: Roe with low dissipation for unsteady flows */
  AddEnumOption("ROE_LOW_DISSIPATION", kindRoeLowDiss, ROE_LOW_DISS_MAP, NO_ROELOWDISS);

  /* DESCRIPTION: Compute Average for unsteady simulations */
  AddBoolOption("COMPUTE_AVERAGE", computeAverage, false);

  /* DESCRIPTION: Multipoint design Mach number*/
  AddPythonOption("MULTIPOINT_MACH_NUMBER");

  /* DESCRIPTION: Multipoint design Weight */
  AddPythonOption("MULTIPOINT_WEIGHT");

  /* DESCRIPTION: Multipoint design Angle of Attack */
  AddPythonOption("MULTIPOINT_AOA");

  /* DESCRIPTION: Multipoint design Sideslip angle */
  AddPythonOption("MULTIPOINT_SIDESLIP_ANGLE");

  /* DESCRIPTION: Multipoint design target CL*/
  AddPythonOption("MULTIPOINT_TARGET_CL");

  /* DESCRIPTION: Multipoint design Reynolds number */
  AddPythonOption("MULTIPOINT_REYNOLDS_NUMBER");

  /* DESCRIPTION: Multipoint design freestream temperature */
  AddPythonOption("MULTIPOINT_FREESTREAM_TEMPERATURE");

  /* DESCRIPTION: Multipoint design freestream pressure */
  AddPythonOption("MULTIPOINT_FREESTREAM_PRESSURE");

  /* DESCRIPTION: Multipoint design for outlet quantities (varying back pressure or mass flow operating points). */
  AddPythonOption("MULTIPOINT_OUTLET_VALUE");

  /* DESCRIPTION: Multipoint mesh filenames, if using different meshes for each point */
  AddPythonOption("MULTIPOINT_MESH_FILENAME");

  /*--- options that are used for the output ---*/
  /*!\par CONFIG_CATEGORY:Output Options\ingroup Config*/

  /* DESCRIPTION: Type of screen output */
  AddStringListOption("SCREEN_OUTPUT", nScreenOutput, screenOutput);
  /* DESCRIPTION: Type of output printed to the history file */
  AddStringListOption("HISTORY_OUTPUT", nHistoryOutput, historyOutput);
  /* DESCRIPTION: Type of output printed to the volume solution file */
  AddStringListOption("VOLUME_OUTPUT", nVolumeOutput, volumeOutput);

  /* DESCRIPTION: History writing frequency (INNER_ITER) */
  AddUnsignedLongOption("HISTORY_WRT_FREQ_INNER", historyWrtFreq[2], 1);
  /* DESCRIPTION: History writing frequency (OUTER_ITER) */
  AddUnsignedLongOption("HISTORY_WRT_FREQ_OUTER", historyWrtFreq[1], 1);
  /* DESCRIPTION: History writing frequency (TIME_ITER) */
  AddUnsignedLongOption("HISTORY_WRT_FREQ_TIME", historyWrtFreq[0], 1);

  /* DESCRIPTION: Screen writing frequency (INNER_ITER) */
  AddUnsignedLongOption("SCREEN_WRT_FREQ_INNER", screenWrtFreq[2], 1);
  /* DESCRIPTION: Screen writing frequency (OUTER_ITER) */
  AddUnsignedLongOption("SCREEN_WRT_FREQ_OUTER", screenWrtFreq[1], 1);
  /* DESCRIPTION: Screen writing frequency (TIME_ITER) */
  AddUnsignedLongOption("SCREEN_WRT_FREQ_TIME", screenWrtFreq[0], 1);
  /* DESCRIPTION: list of writing frequencies for each file type (length same as nVolumeOutputFiles) */
  AddULongListOption("OUTPUT_WRT_FREQ", nVolumeOutputFrequencies, volumeOutputFrequencies);

  /* DESCRIPTION: Volume solution files */
  AddEnumListOption("OUTPUT_FILES", nVolumeOutputFiles, volumeOutputFiles, OUTPUT_MAP);

  /* DESCRIPTION: Parameter to perturb eigenvalues */
  AddDoubleOption("UQ_DELTA_B", uqDeltaB, 1.0);

  /* DESCRIPTION: Parameter to determine kind of perturbation */
  AddUnsignedShortOption("UQ_COMPONENT", eigValComp, 1);

  /* DESCRIPTION: Parameter to perturb eigenvalues */
  AddDoubleOption("UQ_URLX", uqUrlx, 0.1);

  /* DESCRIPTION: Permuting eigenvectors for UQ analysis */
  AddBoolOption("UQ_PERMUTE", uqPermute, false);

  /* DESCRIPTION: Number of calls to 'Build' that trigger re-factorization (0 means only once). */
  AddUnsignedLongOption("PASTIX_FACTORIZATION_FREQUENCY", pastixFactFreq, 1);

  /* DESCRIPTION: 0 - Quiet, 1 - During factorization and cleanup, 2 - Even more detail. */
  AddUnsignedShortOption("PASTIX_VERBOSITY_LEVEL", pastixVerbLvl, 0);

  /* DESCRIPTION: Level of fill for PaStiX incomplete LU factorization. */
  AddUnsignedShortOption("PASTIX_FILL_LEVEL", pastixFillLvl, 1);

  /* DESCRIPTION: Size of the edge groups colored for thread parallel edge loops (0 forces the reducer strategy). */
  AddUnsignedLongOption("EDGE_COLORING_GROUP_SIZE", edgeColorGroupSize, 512);

  /* DESCRIPTION: Allow fallback to smaller edge color group sizes for the discrete adjoint and allow more colors. */
  AddBoolOption("EDGE_COLORING_RELAX_DISC_ADJ", edgeColoringRelaxDiscAdj, true);

  /* DESCRIPTION: Number of concurrent BFS fronts used to build the RCM reordering (1 is standard single-seed RCM). */
  AddUnsignedShortOption("RCM_NUM_SEEDS", rcmNumSeeds, 1);

  /*--- options that are used for libROM ---*/
  /*!\par CONFIG_CATEGORY:libROM options \ingroup Config*/

  /*!\brief SAVE_LIBROM \n DESCRIPTION: Flag for saving data with libROM. */
  AddBoolOption("SAVE_LIBROM", libROM, false);

  /*!\brief LIBROM_BASE_FILENAME \n DESCRIPTION: Output base file name for libROM   \ingroup Config*/
  AddStringOption("LIBROM_BASE_FILENAME", libROMbaseFileName, string("su2"));

  /*!\brief BASIS_GENERATION \n DESCRIPTION: Flag for saving data with libROM. */
  AddEnumOption("BASIS_GENERATION", podBasisGen, POD_MAP, PodKind::STATIC);

  /*!\brief MAX_BASIS_DIM \n DESCRIPTION: Maximum number of basis vectors.*/
  AddUnsignedShortOption("MAX_BASIS_DIM", maxBasisDim, 100);

  /*!\brief ROM_SAVE_FREQ \n DESCRIPTION: How often to save snapshots for unsteady problems.*/
  AddUnsignedShortOption("ROM_SAVE_FREQ", romSaveFreq, 1);

  /* END_CONFIG_OPTIONS */
}

void CConfig::SetConfigParsing(char caseFilename[MAX_STRING_SIZE]) {
  ifstream caseFile;

  /*--- Read the configuration file ---*/

  caseFile.open(caseFilename, ios::in);

  if (caseFile.fail()) {
    SU2_MPI::Error("The configuration file (.cfg) is missing!!", CURRENT_FUNCTION);
  }

  SetConfigParsing(caseFile);

  caseFile.close();
}

void CConfig::SetConfigParsing(istream& configBuffer) {
  string textLine, optionName;
  vector<string> optionValue;

  string errorString;

  const int maxErrCount = 30;  // Maximum number of errors to print before stopping
  int errCount = 0;            // How many errors have we found in the config file
  int lineCount = 1;

  map<string, bool> includedOptions;

  /*--- Parse the configuration file and set the options ---*/

  while (getline(configBuffer, textLine)) {
    if (errCount >= maxErrCount) {
      errorString.append("Too many errors, stopping parse.");
      break;
    }

    PrintingToolbox::Trim(textLine);

    /*--- Check if there is a line continuation character at the
     * end of the current line or somewhere in between (the rest is ignored then).
     * If yes, read until there is a line without one or an empty line.
     * If there is a statement after a cont. char
     * throw an error. ---*/

    if (!textLine.empty() && (textLine.front() != '%')) {
      while (textLine.back() == '\\' || (PrintingToolbox::Split(textLine, '\\').size() > 1)) {
        string tmp;
        getline(configBuffer, tmp);
        lineCount++;
        if (tmp.find_first_of('=') != string::npos) {
          errorString.append("Line " + to_string(lineCount) + ": Statement found after continuation character.\n");
        }
        PrintingToolbox::Trim(tmp);
        if (tmp.front() != '%') {
          textLine = PrintingToolbox::Split(textLine, '\\')[0];
          textLine += " " + tmp;
        }
      }
    }

    if (TokenizeString(textLine, optionName, optionValue)) {
      /*--- See if it's a python option ---*/

      if (optionMap.find(optionName) == optionMap.end()) {
        string newString;
        newString.append("Line " + to_string(lineCount) + " " + optionName);
        newString.append(": invalid option name");
        newString.append(". Check current SU2 options in config_template.cfg.");
        newString.append("\n");
        if (!optionName.compare("SINGLEZONE_DRIVER"))
          newString.append("Option SINGLEZONE_DRIVER is deprecated, it does not have a replacement.\n\n");
        else if (!optionName.compare("DYN_TIMESTEP"))
          newString.append("DYN_TIMESTEP is deprecated. Use TIME_STEP instead.\n\n");
        else if (!optionName.compare("DYN_TIME"))
          newString.append("DYN_TIME is deprecated. Use MAX_TIME instead.\n\n");
        else if (!optionName.compare("DYNAMIC_ANALYSIS"))
          newString.append("DYNAMIC_ANALYSIS is deprecated. Use TIME_DOMAIN instead.\n\n");
        else if (!optionName.compare("SPECIES_USE_STRONG_BC"))
          newString.append(
              "SPECIES_USE_STRONG_BC is deprecated. Use MARKER_SPECIES_STRONG_BC= (marker1, ...) instead.\n\n");
        else if (!optionName.compare("DEAD_LOAD"))
          newString.append("DEAD_LOAD is deprecated. Use GRAVITY_FORCE or BODY_FORCE instead.\n\n");
        else if (!optionName.compare("RAMP_OUTLET_PRESSURE"))
          newString.append("RAMP_OUTLET_PRESSURE is deprectaed. Use RAMP_OUTLET instead");
        else if (!optionName.compare("RAMP_OUTLET_PRESSURE_COEFF"))
          newString.append("RAMP_OUTLET_PRESSURE_COEFF is deprectaed. Use RAMP_OUTLET_COEFF instead");
        else if (!optionName.compare("RAMP_ROTATION_FRAME"))
          newString.append("RAMP_ROTATION_FRAME is deprectaed. Use RAMP_MOTION_FRAME instead");
        else if (!optionName.compare("RAMP_ROTATION_FRAME_COEFF"))
          newString.append("RAMP_ROTATION_FRAME_COEFF is deprectaed. Use RAMP_MOTION_FRAME_COEFF instead");
        else if (!optionName.compare("INC_INLET_USENORMAL"))
          newString.append(
              "INC_INLET_USENORMAL is deprecated. Use INLET_USE_NORMAL instead (compatible with all solvers).\n\n");
        else if (!optionName.compare("DATADRIVEN_INITIAL_ENERGY") || !optionName.compare("DATADRIVEN_INITIAL_DENSITY"))
          newString.append(
              "DATADRIVEN_INITIAL_ENERGY and DATADRIVEN_INITIAL_DENSITY are deprecated, there are no "
              "replacements.\n\n");
        else {
          /*--- Find the most likely candidate for the unrecognized option, based on the length
           of start and end character sequences shared by candidates and the option. ---*/
          auto countMatchChars = [&optionName](const string& candidate) {
            const size_t sz1 = optionName.size(), sz2 = candidate.size();
            size_t nMatch = 0;
            for (size_t i = 0; i < min(sz1, sz2); ++i) {
              if (optionName[i] == candidate[i])
                nMatch++;
              else
                break;
            }
            for (size_t i = 0; i < min(sz1, sz2); ++i) {
              if (optionName[sz1 - 1 - i] == candidate[sz2 - 1 - i])
                nMatch++;
              else
                break;
            }
            return nMatch;
          };
          string match;
          size_t maxScore = 0;
          for (auto& candidate : optionMap) {
            auto score = countMatchChars(candidate.first);
            if (score > maxScore) {
              maxScore = score;
              match = candidate.first;
            }
          }
          newString.append("Did you mean ");
          newString.append(match);
          newString.append("?\n");
        }
        errorString.append(newString);
        errCount++;
        lineCount++;
        continue;
      }

      /*--- Option exists, check if the option has already been in the config file ---*/

      if (includedOptions.find(optionName) != includedOptions.end()) {
        string newString;
        newString.append("Line " + to_string(lineCount) + " " + optionName);
        newString.append(": option appears twice");
        newString.append("\n");
        errorString.append(newString);
        errCount++;
        lineCount++;
        continue;
      }

      /*--- New found option. Add it to the map, and delete from all options ---*/

      includedOptions.insert(pair<string, bool>(optionName, true));
      allOptions.erase(optionName);

      /*--- Set the value and check error ---*/

      string out = optionMap[optionName]->SetValue(optionValue);
      if (out.compare("") != 0) {
        /*--- valid option, but deprecated value ---*/
        if (!optionName.compare("KIND_TURB_MODEL")) {
          if (optionValue[0] == "SST_SUST")
            errorString.append(
                "Option KIND_TURB_MODEL=SST_SUST is deprecated. Use KIND_TURB_MODEL=SST, SST_OPTIONS=SUSTAINING "
                "instead.\n");
          else if (optionValue[0] == "SA_NEG")
            errorString.append(
                "Option KIND_TURB_MODEL=SA_NEG is deprecated. Use KIND_TURB_MODEL=SA, SA_OPTIONS=NEGATIVE instead.\n");
          else if (optionValue[0] == "SA_E")
            errorString.append(
                "Option KIND_TURB_MODEL=SA_E is deprecated. Use KIND_TURB_MODEL=SA, SA_OPTIONS=EDWARDS instead.\n");
          else if (optionValue[0] == "SA_COMP")
            errorString.append(
                "Option KIND_TURB_MODEL=SA_COMP is deprecated. Use KIND_TURB_MODEL=SA, SA_OPTIONS=COMPRESSIBILITY "
                "instead.\n");
          else if (optionValue[0] == "SA_E_COMP")
            errorString.append(
                "Option KIND_TURB_MODEL=SA_E_COMP is deprecated. Use KIND_TURB_MODEL=SA, "
                "SA_OPTIONS=EDWARDS,COMPRESSIBILITY instead.\n");
        } else if (!optionName.compare("KIND_TRANS_MODEL")) {
          if (optionValue[0] == "BC")
            errorString.append(
                "Option KIND_TRANS_MODEL=BC is deprecated. Use KIND_TURB_MODEL=SA, SA_OPTIONS=BCM instead.\n");
        }
        errorString.append(out);
        errorString.append("\n");
        errCount++;
      }
    }
    lineCount++;
  }

  /*--- See if there were any errors parsing the config file ---*/

  if (!errorString.empty()) {
    SU2_MPI::Error(errorString, CURRENT_FUNCTION);
  }
}

void CConfig::SetDefaultFromConfig(CConfig* config) {
  map<string, bool> noInheritance = {{"SCREEN_OUTPUT", true}, {"HISTORY_OUTPUT", true}};

  map<string, bool>::iterator iter = allOptions.begin(), currIter;

  while (iter != allOptions.end()) {
    currIter = iter++;
    if (!config->optionMap[currIter->first]->GetValue().empty() && !noInheritance[currIter->first]) {
      optionMap[currIter->first]->SetValue(config->optionMap[currIter->first]->GetValue());
      allOptions.erase(currIter);
    }
  }
}

void CConfig::SetDefault() {
  /*--- Set the default values for all of the options that weren't set ---*/

  for (auto iter = allOptions.begin(); iter != allOptions.end(); ++iter) {
    if (optionMap[iter->first]->GetValue().empty()) optionMap[iter->first]->SetDefault();
  }
}

bool CConfig::SetRunTimeParsing(char caseFilename[MAX_STRING_SIZE]) {
  string textLine, optionName;
  ifstream caseFile;
  vector<string> optionValue;

  /*--- Read the configuration file ---*/

  caseFile.open(caseFilename, ios::in);

  if (caseFile.fail()) {
    return false;
  }

  string errorString;

  int errCount = 0;            // How many errors have we found in the config file
  const int maxErrCount = 30;  // Maximum number of errors to print before stopping

  map<string, bool> includedOptions;

  /*--- Parse the configuration file and set the options ---*/

  while (getline(caseFile, textLine)) {
    if (errCount >= maxErrCount) {
      errorString.append("Too many errors, stopping parse.");
      break;
    }

    if (TokenizeString(textLine, optionName, optionValue)) {
      if (optionMap.find(optionName) == optionMap.end()) {
        /*--- See if it's a python option ---*/

        string newString;
        newString.append(optionName);
        newString.append(": invalid option name");
        newString.append("\n");
        errorString.append(newString);
        errCount++;
        continue;
      }

      /*--- Option exists, check if the option has already been in the config file ---*/

      if (includedOptions.find(optionName) != includedOptions.end()) {
        string newString;
        newString.append(optionName);
        newString.append(": option appears twice");
        newString.append("\n");
        errorString.append(newString);
        errCount++;
        continue;
      }

      /*--- New found option. Add it to the map, and delete from all options ---*/

      includedOptions.insert(pair<string, bool>(optionName, true));
      allOptions.erase(optionName);

      /*--- Set the value and check error ---*/

      string out = optionMap[optionName]->SetValue(optionValue);
      if (out.compare("") != 0) {
        errorString.append(out);
        errorString.append("\n");
        errCount++;
      }
    }
  }

  /*--- Set the default values for all of the options that weren't set ---*/

  for (auto iter = allOptions.begin(); iter != allOptions.end(); ++iter) {
    optionMap[iter->first]->SetDefault();
  }

  /*--- See if there were any errors parsing the runtime file ---*/

  if (!errorString.empty()) {
    SU2_MPI::Error(errorString, CURRENT_FUNCTION);
  }

  caseFile.close();

  return true;
}

void CConfig::SetHeader(Su2Component software) const {
  if ((iZone == 0) && (rank == MASTER_NODE)) {
    cout << "\n";
    cout << "-------------------------------------------------------------------------\n";
    cout << "|    ___ _   _ ___                                                      |\n";
    cout << "|   / __| | | |_  )   Release 8.5.0 \"Harrier\"                           |\n";
    cout << "|   \\__ \\ |_| |/ /                                                      |\n";
    switch (software) {
      case Su2Component::SU2_CFD:
        cout << "|   |___/\\___//___|   Suite (Computational Fluid Dynamics Code)         |\n";
        break;
      case Su2Component::SU2_DEF:
        cout << "|   |___/\\___//___|   Suite (Mesh Deformation Code)                     |\n";
        break;
      case Su2Component::SU2_DOT:
        cout << "|   |___/\\___//___|   Suite (Gradient Projection Code)                  |\n";
        break;
      case Su2Component::SU2_GEO:
        cout << "|   |___/\\___//___|   Suite (Geometry Definition Code)                  |\n";
        break;
      case Su2Component::SU2_SOL:
        cout << "|   |___/\\___//___|   Suite (Solution Exporting Code)                   |\n";
        break;
    }
    cout << "|                                                                       |\n";
    cout << "-------------------------------------------------------------------------\n";
    cout << "| SU2 Project Website: https://su2code.github.io                        |\n";
    cout << "|                                                                       |\n";
    cout << "| The SU2 Project is maintained by the SU2 Foundation                   |\n";
    cout << "| (http://su2foundation.org)                                            |\n";
    cout << "-------------------------------------------------------------------------\n";
    cout << "| Copyright 2012-2026, SU2 Contributors                                 |\n";
    cout << "|                                                                       |\n";
    cout << "| SU2 is free software; you can redistribute it and/or                  |\n";
    cout << "| modify it under the terms of the GNU Lesser General Public            |\n";
    cout << "| License as published by the Free Software Foundation; either          |\n";
    cout << "| version 2.1 of the License, or (at your option) any later version.    |\n";
    cout << "|                                                                       |\n";
    cout << "| SU2 is distributed in the hope that it will be useful,                |\n";
    cout << "| but WITHOUT ANY WARRANTY; without even the implied warranty of        |\n";
    cout << "| MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU      |\n";
    cout << "| Lesser General Public License for more details.                       |\n";
    cout << "|                                                                       |\n";
    cout << "| You should have received a copy of the GNU Lesser General Public      |\n";
    cout << "| License along with SU2. If not, see <http://www.gnu.org/licenses/>.   |\n";
    cout << "-------------------------------------------------------------------------" << endl;
  }
}

void CConfig::SetnZone() {
  /*--- Just as a clarification --- */

  if (multizoneProblem == NO && kindSolver != MainSolver::MULTIPHYSICS) {
    nZone = 1;
  }

  if (kindSolver == MainSolver::MULTIPHYSICS) {
    multizoneProblem = YES;
    if (nConfigFiles == 0) {
      SU2_MPI::Error("CONFIG_LIST must be provided if PHYSICAL_PROBLEM=MULTIPHYSICS", CURRENT_FUNCTION);
    }
  }

  if (multizoneProblem == YES) {
    /*--- Some basic multizone checks ---*/

    if (nMarkerZoneInterface % 2 != 0) {
      SU2_MPI::Error("Number of markers in MARKER_ZONE_INTERFACE must be a multiple of 2", CURRENT_FUNCTION);
    }

    if (multizoneMesh) {
      /*--- Get the number of zones from the mesh file --- */

      nZone = GetnZone(GetMeshFileName(), meshFileFormat);

      /*--- If config list is set, make sure number matches number of zones in mesh file --- */

      if (nConfigFiles != 0 && (nZone != nConfigFiles)) {
        SU2_MPI::Error("Number of CONFIG_LIST must match number of zones in mesh file.", CURRENT_FUNCTION);
      }
    } else {
      /*--- Number of zones is determined from the number of config files provided --- */

      if (nConfigFiles == 0) {
        SU2_MPI::Error(
            "If MULTIZONE_MESH is set to YES, you must provide a list of config files using CONFIG_LIST option",
            CURRENT_FUNCTION);
      }
      nZone = nConfigFiles;
    }

    /*--- Check if subconfig files exist --- */

    if (nConfigFiles != 0) {
      for (unsigned short iConfig = 0; iConfig < nConfigFiles; iConfig++) {
        ifstream f(configFilenames[iConfig].c_str());
        if (!f.good()) {
          SU2_MPI::Error("Config file " + configFilenames[iConfig] + " defined in CONFIG_FILES does not exist",
                         CURRENT_FUNCTION);
        }
      }
    }
  }
}

void CConfig::SetPostprocessing(Su2Component software, unsigned short izone, unsigned short nDim) {
  unsigned short iCFL, iMarker;
  bool idealGas = ((kindFluidModel == STANDARD_AIR) || (kindFluidModel == IDEAL_GAS) ||
                   (kindFluidModel == INC_IDEAL_GAS) || (kindFluidModel == FLUID_MIXTURE) ||
                   (kindFluidModel == FLUID_FLAMELET) || (kindFluidModel == INC_IDEAL_GAS_POLY) ||
                   (kindFluidModel == CONSTANT_DENSITY) || (kindFluidModel == FLUID_CANTERA));
  bool noneqGas = ((kindFluidModel == MUTATIONPP) || (kindFluidModel == SU2_NONEQ));
  bool standardAir = ((kindFluidModel == STANDARD_AIR));
  bool nemo = GetNEMOProblem();

  if (nZone > 1) {
    multizoneProblem = YES;
  }

  /*--- The solver vectors stay on the device but the halo exchange is host-side, so more than
   * one rank would use stale halos. Use OpenMP for the host parts instead. ---*/
  if (enableCuda && size > 1) {
    SU2_MPI::Error(
        "ENABLE_CUDA= YES is not supported with more than one MPI rank,\n"
        "       the halo exchange only happens on the host.\n"
        "       Use a single rank with OpenMP threads, e.g. 'SU2_CFD -t <threads> config.cfg'.",
        CURRENT_FUNCTION);
  }

  /*--- nvcc cannot compile the CoDiPack types, so the kernels are only built into the primal
   * solver (see SU2_ENABLE_CUDA_KERNELS). Catch it here, not minutes into the run. ---*/
  if (enableCuda) {
#ifndef SU2_ENABLE_CUDA_KERNELS
#ifdef HAVE_CUDA
    SU2_MPI::Error(
        "ENABLE_CUDA= YES is not available in the AD and direct differentiation solvers,\n"
        "       the CUDA kernels are only built into SU2_CFD.",
        CURRENT_FUNCTION);
#else
    SU2_MPI::Error(
        "ENABLE_CUDA= YES but SU2 was not compiled with CUDA support,\n"
        "       reconfigure the build with -Denable-cuda=true.",
        CURRENT_FUNCTION);
#endif
#endif
  }

  /*--- Set the default output files ---*/
  if (!OptionIsSet("OUTPUT_FILES")) {
    nVolumeOutputFiles = 3;
    volumeOutputFiles = new OutputType[nVolumeOutputFiles];
    volumeOutputFiles[0] = OutputType::RESTART_BINARY;
    volumeOutputFiles[1] = OutputType::PARAVIEW_XML;
    volumeOutputFiles[2] = OutputType::SURFACE_PARAVIEW_XML;
  }

  /*--- Set the default output frequencies ---*/
  if (!OptionIsSet("OUTPUT_WRT_FREQ")) {
    nVolumeOutputFrequencies = nVolumeOutputFiles;
    volumeOutputFrequencies = new unsigned long[nVolumeOutputFrequencies];

    /*---  Using default frequency of 250 for all files when steady, and 1 for unsteady. ---*/
    for (auto iVolumeFreq = 0; iVolumeFreq < nVolumeOutputFrequencies; iVolumeFreq++) {
      if (multizoneProblem && discreteAdjoint) {
        volumeOutputFrequencies[iVolumeFreq] = timeDomain ? 1 : nOuterIter;
      } else {
        volumeOutputFrequencies[iVolumeFreq] = timeDomain ? 1 : 250;
      }
    }
  } else if (nVolumeOutputFrequencies < nVolumeOutputFiles) {
    /*--- If there are fewer frequencies than files, repeat the last frequency.
     *    This is useful to define 1 frequency for the restart file and 1 frequency for all the visualization files.
     * ---*/
    auto* newFrequencies = new unsigned long[nVolumeOutputFiles];
    for (unsigned short i = 0; i < nVolumeOutputFrequencies; ++i) {
      newFrequencies[i] = volumeOutputFrequencies[i];
    }
    for (auto i = nVolumeOutputFrequencies; i < nVolumeOutputFiles; ++i) {
      newFrequencies[i] = newFrequencies[i - 1];
    }
    delete[] volumeOutputFrequencies;
    volumeOutputFrequencies = newFrequencies;
    nVolumeOutputFrequencies = nVolumeOutputFiles;
  }

  /*--- Check if SU2 was build with TecIO support, as that is required for Tecplot Binary output. ---*/
#ifndef HAVE_TECIO
  for (unsigned short iVolumeFile = 0; iVolumeFile < nVolumeOutputFiles; iVolumeFile++) {
    if (VolumeOutputFiles[iVolumeFile] == OUTPUT_TYPE::TECPLOT_BINARY ||
        VolumeOutputFiles[iVolumeFile] == OUTPUT_TYPE::SURFACE_TECPLOT_BINARY) {
      SU2_MPI::Error(
          string("Tecplot binary file requested in option OUTPUT_FILES but SU2 was built without TecIO support.\n"),
          CURRENT_FUNCTION);
    }
  }
#endif

  /*--- Check if SU2 was build with CGNS support, as that is required for CGNS output. ---*/
#ifndef HAVE_CGNS
  for (unsigned short iVolumeFile = 0; iVolumeFile < nVolumeOutputFiles; iVolumeFile++) {
    if (VolumeOutputFiles[iVolumeFile] == OUTPUT_TYPE::CGNS ||
        VolumeOutputFiles[iVolumeFile] == OUTPUT_TYPE::SURFACE_CGNS) {
      SU2_MPI::Error(string("CGNS file requested in option OUTPUT_FILES but SU2 was built without CGNS support.\n"),
                     CURRENT_FUNCTION);
    }
  }
#endif

  /*--- Check if CoolProp is used with non-dimensionalization. ---*/
  if (kindFluidModel == COOLPROP && refNonDim != DIMENSIONAL) {
    SU2_MPI::Error("CoolProp can not be used with non-dimensionalization.", CURRENT_FUNCTION);
  }

  /*--- STL_BINARY output not implemented yet, but already a value in option_structure.hpp---*/
  for (unsigned short iVolumeFile = 0; iVolumeFile < nVolumeOutputFiles; iVolumeFile++) {
    if (volumeOutputFiles[iVolumeFile] == OutputType::STL_BINARY) {
      SU2_MPI::Error(string("OUTPUT_FILES: 'STL_BINARY' output not implemented. Use 'STL' for ASCII output.\n"),
                     CURRENT_FUNCTION);
    }
    if (nDim == 2 && (volumeOutputFiles[iVolumeFile] == OutputType::STL_ASCII ||
                      volumeOutputFiles[iVolumeFile] == OutputType::STL_BINARY)) {
      SU2_MPI::Error(string("OUTPUT_FILES: 'STL(_BINARY)' output only reasonable for 3D cases.\n"), CURRENT_FUNCTION);
    }
  }

  /*--- Check if MESH_QUALITY is requested in VOLUME_OUTPUT and set the config boolean accordingly. ---*/
  wrtMeshQuality = false;
  for (unsigned short iField = 0; iField < nVolumeOutput; iField++) {
    if (volumeOutput[iField].find("MESH_QUALITY") != string::npos) {
      wrtMeshQuality = true;
    }
  }

  /*--- Check if MULTIGRID is requested in VOLUME_OUTPUT and set the config boolean accordingly. ---*/
  wrtMultiGrid = false;
  for (unsigned short iField = 0; iField < nVolumeOutput; iField++) {
    if (volumeOutput[iField].find("MULTIGRID") != string::npos) {
      wrtMultiGrid = true;
    }
  }

  if (kindSolver == MainSolver::NAVIER_STOKES && kindTurbModel != TurbModel::NONE) {
    SU2_MPI::Error("KIND_TURB_MODEL must be NONE if SOLVER= NAVIER_STOKES", CURRENT_FUNCTION);
  }
  if (kindSolver == MainSolver::INC_NAVIER_STOKES && kindTurbModel != TurbModel::NONE) {
    SU2_MPI::Error("KIND_TURB_MODEL must be NONE if SOLVER= INC_NAVIER_STOKES", CURRENT_FUNCTION);
  }
  if (kindSolver == MainSolver::RANS && kindTurbModel == TurbModel::NONE) {
    SU2_MPI::Error("A turbulence model must be specified with KIND_TURB_MODEL if SOLVER= RANS", CURRENT_FUNCTION);
  }
  if (kindSolver == MainSolver::INC_RANS && kindTurbModel == TurbModel::NONE) {
    SU2_MPI::Error("A turbulence model must be specified with KIND_TURB_MODEL if SOLVER= INC_RANS", CURRENT_FUNCTION);
  }
  if (kindTurbModel == TurbModel::NONE && kindTransModel != TurbTransModel::NONE) {
    SU2_MPI::Error("KIND_TURB_MODEL cannot be NONE to use a transition model", CURRENT_FUNCTION);
  }
  switch (kindSolver) {
    case MainSolver::EULER:
    case MainSolver::INC_EULER:
    case MainSolver::FEM_EULER:
    case MainSolver::NEMO_EULER:
      if (nMarkerHeatFlux + nMarkerIsothermal + nMarkerHeatTransfer + nMarkerSmoluchowskiMaxwell + nMarkerCHTInterface >
          0) {
        SU2_MPI::Error("Euler solvers are only compatible with slip walls (MARKER_EULER)", CURRENT_FUNCTION);
      }
      break;
    default:
      break;
  }

  /*--- Postprocess SST_OPTIONS into structure. ---*/
  if (kindTurbModel == TurbModel::SST) {
    sstParsedOptions = ParseSSTOptions(sstOptions, nSSTOptions, rank);
  } else if (kindTurbModel == TurbModel::SA) {
    saParsedOptions = ParseSAOptions(saOptions, nSAOptions, rank);
  }

  if (kindSolver == MainSolver::INC_RANS && sstParsedOptions.compSarkar) {
    SU2_MPI::Error("COMPRESSIBILITY-SARKAR only supported for SOLVER= RANS", CURRENT_FUNCTION);
  }

  if (kindSolver == MainSolver::INC_RANS && sstParsedOptions.compWilcox) {
    SU2_MPI::Error("COMPRESSIBILITY-WILCOX only supported for SOLVER= RANS", CURRENT_FUNCTION);
  }

  /*--- Postprocess LM_OPTIONS into structure. ---*/
  if (kindTransModel == TurbTransModel::LM) {
    lmParsedOptions = ParseLMOptions(lmOptions, nLMOptions, rank, kindTurbModel);

    /*--- Check if problem is 2D and LM2015 has been selected ---*/
    if (lmParsedOptions.lm2015 && nDim == 2) {
      SU2_MPI::Error("LM2015 is available only for 3D problems", CURRENT_FUNCTION);
    }
  }

  /*--- Set the boolean Wall_Functions equal to true if there is a
   definition for the wall founctions ---*/

  wallFunctions = false;
  if (nMarkerWallFunctions > 0) {
    for (iMarker = 0; iMarker < nMarkerWallFunctions; iMarker++) {
      if (kindWallFunctions[iMarker] != WallFunctions::NONE) wallFunctions = true;

      if ((kindWallFunctions[iMarker] == WallFunctions::ADAPTIVE_FUNCTION) ||
          (kindWallFunctions[iMarker] == WallFunctions::SCALABLE_FUNCTION) ||
          (kindWallFunctions[iMarker] == WallFunctions::NONEQUILIBRIUM_MODEL))
        SU2_MPI::Error(string("For RANS problems, use NONE, STANDARD_WALL_FUNCTION or EQUILIBRIUM_WALL_MODEL.\n"),
                       CURRENT_FUNCTION);

      if (kindWallFunctions[iMarker] == WallFunctions::STANDARD_FUNCTION) {
        if ((kindSolver != MainSolver::RANS) && (kindSolver != MainSolver::INC_RANS))
          SU2_MPI::Error(string("Wall model STANDARD_FUNCTION only available for RANS or INC_RANS.\n"),
                         CURRENT_FUNCTION);
        if (nRoughWall != 0)
          SU2_MPI::Error(
              string("Wall model STANDARD_FUNCTION and WALL_ROUGHNESS migh not be compatible. Checking required!\n"),
              CURRENT_FUNCTION);
      }
    }
  }

  /*--- Initialize the AoA and Sideslip variables for the incompressible
   solver. This is typically unused (often internal flows). Also fixed CL
   mode for incompressible flows is not implemented ---*/

  if (kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
      kindSolver == MainSolver::INC_RANS) {
    /*--- Compute x-velocity with a safegaurd for 0.0. ---*/

    su2double vx = 1e-10;
    if (velInit[0] != 0.0) {
      vx = velInit[0];
    }

    /*--- Compute the angle-of-attack and sideslip. ---*/

    su2double alpha = 0.0, beta = 0.0;
    if (nDim == 2) {
      alpha = atan(velInit[1] / vx) * 180.0 / PI_NUMBER;
    } else {
      alpha = atan(velInit[2] / vx) * 180.0 / PI_NUMBER;
      beta = atan(velInit[1] / vx) * 180.0 / PI_NUMBER;
    }

    /*--- Set alpha and beta in the config class. ---*/

    SetAoA(alpha);
    SetAoS(beta);

    if (fixedCLMode) {
      SU2_MPI::Error(string("Fixed CL mode not implemented for the incompressible solver. \n"), CURRENT_FUNCTION);
    }

    /*--- Inc CHT simulation, but energy equation of fluid is inactive. ---*/
    if (multizoneProblem && (nMarkerCHTInterface > 0) && !energyEquation)
      SU2_MPI::Error(string("You probably want to set INC_ENERGY_EQUATION= YES for the fluid solver. \n"),
                     CURRENT_FUNCTION);
  }

  /*--- Check correctness and consistency of contact resistance options. ---*/
  if (nMarkerContactResistance > 0) {
    /*--- Set constant contact resistance across CHT interfaces if a single value is provided. ---*/
    if (nMarkerContactResistance == 1) {
      auto valCHTInterface = chtContactResistance[0];
      delete[] chtContactResistance;
      chtContactResistance = new su2double[nMarkerCHTInterface];
      for (auto iCHTMarker = 0u; iCHTMarker < nMarkerCHTInterface; iCHTMarker++)
        chtContactResistance[iCHTMarker] = valCHTInterface;
    } else if ((nMarkerCHTInterface / 2) != nMarkerContactResistance) {
      SU2_MPI::Error("Number of CHT interfaces does not match number of contact resistances.", CURRENT_FUNCTION);
    }
    for (auto iCHTMarker = 0u; iCHTMarker < nMarkerContactResistance; iCHTMarker++) {
      if (chtContactResistance[iCHTMarker] < 0)
        SU2_MPI::Error("Contact resistance value should be positive.", CURRENT_FUNCTION);
    }
  }

  /*--- By default, in 2D we should use TWOD_AIRFOIL (independenly from the input file) ---*/

  if (nDim == 2) geoDescription = TWOD_AIRFOIL;

  /*--- Store the SU2 module that we are executing. ---*/

  kindSU2 = software;

  /*--- Set limiter for no MUSCL reconstructions ---*/

  auto setScalarDefaults = [](bool valMuscl, unsigned short& kindConvScheme, UPWIND& valKindUpwind,
                              LIMITER& kindLimiter) {
    if (kindConvScheme == NO_CONVECTIVE) {
      kindConvScheme = SPACE_UPWIND;
      valKindUpwind = UPWIND::SCALAR_UPWIND;
    } else if (kindConvScheme == SPACE_CENTERED) {
      SU2_MPI::Error("Centered schemes are not available for scalar transport", CURRENT_FUNCTION);
    }
    if (!valMuscl) kindLimiter = LIMITER::NONE;
  };
  setScalarDefaults(musclTurb, kindConvNumSchemeTurb, kindUpwindTurb, kindSlopeLimitTurb);
  setScalarDefaults(musclHeat, kindConvNumSchemeHeat, kindUpwindHeat, kindSlopeLimitHeat);
  setScalarDefaults(musclSpecies, kindConvNumSchemeSpecies, kindUpwindSpecies, kindSlopeLimitSpecies);

  if (musclFlow && (kindConvNumSchemeFlow == SPACE_CENTERED)) {
    if (OptionIsSet("MUSCL_FLOW")) {
      SU2_MPI::Error("Centered schemes do not use MUSCL reconstruction (use MUSCL_FLOW= NO).", CURRENT_FUNCTION);
    } else {
      musclFlow = false;
    }
  }
  if (musclAdjFlow && (kindConvNumSchemeAdjFlow == SPACE_CENTERED)) {
    if (OptionIsSet("MUSCL_ADJFLOW")) {
      SU2_MPI::Error("Centered schemes do not use MUSCL reconstruction (use MUSCL_ADJFLOW= NO).", CURRENT_FUNCTION);
    } else {
      musclAdjFlow = false;
    }
  }

  if (!musclFlow || (kindConvNumSchemeFlow == SPACE_CENTERED)) kindSlopeLimitFlow = LIMITER::NONE;
  if (!musclAdjFlow || (kindConvNumSchemeAdjFlow == SPACE_CENTERED)) kindSlopeLimitAdjFlow = LIMITER::NONE;
  if (!musclAdjTurb || (kindConvNumSchemeAdjTurb == SPACE_CENTERED)) kindSlopeLimitAdjTurb = LIMITER::NONE;

  /*--- Set the default for thrust in ActDisk ---*/

  if ((kindActDisk == NET_THRUST) || (kindActDisk == BC_THRUST) || (kindActDisk == DRAG_MINUS_THRUST) ||
      (kindActDisk == MASSFLOW) || (kindActDisk == POWER))
    actDiskJump = RATIO;

  if (markerActDiskBemInletCG && markerActDiskBemInletAxis) {
    if (nMarkerActDiskBemInletCG != nMarkerActDiskBemInletAxis) {
      SU2_MPI::Error("Marker lists supplied to MARKER_ACTDISK_BEM_CG and MARKER_ACTDISK_BEM_AXIS must be identical.",
                     CURRENT_FUNCTION);
    }
    for (iMarker = 0; iMarker < nMarkerActDiskBemInletCG; iMarker++) {
      if (markerActDiskBemInletCG[iMarker] != markerActDiskBemInletAxis[iMarker]) {
        SU2_MPI::Error("Marker lists supplied to MARKER_ACTDISK_BEM_CG and MARKER_ACTDISK_BEM_AXIS must be identical.",
                       CURRENT_FUNCTION);
      }
    }
  }

  if (markerActDiskBemOutletCG && markerActDiskBemOutletAxis) {
    if (nMarkerActDiskBemOutletCG != nMarkerActDiskBemOutletAxis) {
      SU2_MPI::Error("Marker lists supplied to MARKER_ACTDISK_BEM_CG and MARKER_ACTDISK_BEM_AXIS must be identical.",
                     CURRENT_FUNCTION);
    }
    for (iMarker = 0; iMarker < nMarkerActDiskBemOutletCG; iMarker++) {
      if (markerActDiskBemOutletCG[iMarker] != markerActDiskBemOutletAxis[iMarker]) {
        SU2_MPI::Error("Marker lists supplied to MARKER_ACTDISK_BEM_CG and MARKER_ACTDISK_BEM_AXIS must be identical.",
                       CURRENT_FUNCTION);
      }
    }
  }

  /*--- Error-catching and automatic array adjustments for objective, marker, and weights arrays --- */

  /*--- If Kind_Obj has not been specified, these arrays need to take a default --*/

  if (weightObjFunc == nullptr && kindObjFunc == nullptr) {
    kindObjFunc = new unsigned short[1];
    kindObjFunc[0] = DRAG_COEFFICIENT;
    weightObjFunc = new su2double[1];
    weightObjFunc[0] = 1.0;
    nObj = 1;
    nObjW = 1;
  }

  /*--- Maker sure that arrays are the same length ---*/

  if (nObj > 0) {
    if (nMarkerMonitoring != nObj && markerMonitoring != nullptr) {
      if (nMarkerMonitoring == 1) {
        /*-- If only one marker was listed with multiple objectives, set that marker as the marker for each objective
         * ---*/
        nMarkerMonitoring = nObj;
        string marker = markerMonitoring[0];
        delete[] markerMonitoring;
        markerMonitoring = new string[nMarkerMonitoring];
        for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) markerMonitoring[iMarker] = marker;
      } else if (nObj == 1) {
        /*--- If one objective and more than one marker: repeat objective over each marker, evenly weighted ---*/
        unsigned int obj = kindObjFunc[0];
        su2double wt = 1.0;
        delete[] kindObjFunc;
        if (weightObjFunc != nullptr) {
          wt = weightObjFunc[0];
          delete[] weightObjFunc;
        }
        kindObjFunc = new short unsigned int[nMarkerMonitoring];
        weightObjFunc = new su2double[nMarkerMonitoring];
        for (unsigned short iObj = 0; iObj < nMarkerMonitoring; iObj++) {
          kindObjFunc[iObj] = obj;
          weightObjFunc[iObj] = wt;
        }
        nObjW = nObj;
      } else if (nObj > 1) {
        SU2_MPI::Error(
            "When using more than one OBJECTIVE_FUNCTION, MARKER_MONITORING must be the same length or length 1.\n"
            "For multiple surfaces per objective, either use one objective or list the objective multiple times.\n"
            "For multiple objectives per marker either use one marker or list the marker multiple times.\n"
            "Similar rules apply for multi-objective optimization using OPT_OBJECTIVE rather than OBJECTIVE_FUNCTION.",
            CURRENT_FUNCTION);
      }
    }
  }

  /*-- Correct for case where Weight_ObjFunc has not been provided or has length < kind_objfunc---*/

  if (nObjW < nObj) {
    if (weightObjFunc != nullptr && nObjW > 1) {
      SU2_MPI::Error(
          "The option OBJECTIVE_WEIGHT must either have the same length as OBJECTIVE_FUNCTION,\n"
          "be lenght 1, or be deleted from the config file (equal weights will be applied).",
          CURRENT_FUNCTION);
    }
    weightObjFunc = new su2double[nObj];
    for (unsigned short iObj = 0; iObj < nObj; iObj++) weightObjFunc[iObj] = 1.0;
  }

  /*--- One final check for multi-objective with the set of objectives
   that are not counted per-surface. We will disable multi-objective here. ---*/

  if (nObj > 1) {
    unsigned short obj0 = kindObjFunc[0];
    for (unsigned short iObj = 1; iObj < nObj; iObj++) {
      switch (kindObjFunc[iObj]) {
        case INVERSE_DESIGN_PRESSURE:
        case INVERSE_DESIGN_HEATFLUX:
        case THRUST_COEFFICIENT:
        case TORQUE_COEFFICIENT:
        case FIGURE_OF_MERIT:
        case SURFACE_TOTAL_PRESSURE:
        case SURFACE_STATIC_PRESSURE:
        case SURFACE_STATIC_TEMPERATURE:
        case SURFACE_MASSFLOW:
        case SURFACE_UNIFORMITY:
        case SURFACE_SECONDARY:
        case SURFACE_MOM_DISTORTION:
        case SURFACE_SECOND_OVER_UNIFORM:
        case SURFACE_PRESSURE_DROP:
        case SURFACE_SPECIES_0:
        case SURFACE_SPECIES_VARIANCE:
        case CUSTOM_OBJFUNC:
          if (kindObjFunc[iObj] != obj0) {
            SU2_MPI::Error(
                "The following objectives can only be used for the first surface in a multi-objective \n"
                "problem or as a single objective applied to multiple monitoring markers:\n"
                "INVERSE_DESIGN_PRESSURE, INVERSE_DESIGN_HEATFLUX, THRUST_COEFFICIENT, TORQUE_COEFFICIENT\n"
                "FIGURE_OF_MERIT, SURFACE_TOTAL_PRESSURE, SURFACE_STATIC_PRESSURE, SURFACE_MASSFLOW\n"
                "SURFACE_UNIFORMITY, SURFACE_SECONDARY, SURFACE_MOM_DISTORTION, SURFACE_SECOND_OVER_UNIFORM\n"
                "SURFACE_PRESSURE_DROP, SURFACE_STATIC_TEMPERATURE, SURFACE_SPECIES_0\n"
                "SURFACE_SPECIES_VARIANCE, CUSTOM_OBJFUNC.\n",
                CURRENT_FUNCTION);
          }
          break;
        default:
          break;
      }
    }
  }

  if (nObj > 0) {
    if (kindObjFunc[0] == CUSTOM_OBJFUNC && customObjFunc.empty() && !multizoneProblem) {
      SU2_MPI::Error(
          "The expression for the custom objective function was not set.\n"
          "For example, CUSTOM_OBJFUNC= LIFT/DRAG",
          CURRENT_FUNCTION);
    }
  }

  /*--- Check for unsteady problem ---*/

  if ((timeMarching == TimeMarching::TIME_STEPPING || timeMarching == TimeMarching::DT_STEPPING_1ST ||
       timeMarching == TimeMarching::DT_STEPPING_2ND) &&
      !timeDomain) {
    SU2_MPI::Error(
        "TIME_DOMAIN must be set to YES if TIME_MARCHING is "
        "TIME_STEPPING, DUAL_TIME_STEPPING-1ST_ORDER or DUAL_TIME_STEPPING-2ND_ORDER",
        CURRENT_FUNCTION);
  }

  if (timeDomain) {
    deltaUnstTime = timeStep;

    if (timeMarching == TimeMarching::TIME_STEPPING) {
      innerIter = 1;
    }

    /*--- Set History write freq for inner and outer iteration to zero by default, so only time iterations write. ---*/
    if (!OptionIsSet("HISTORY_WRT_FREQ_INNER")) {
      historyWrtFreq[2] = 0;
    }
    if (!OptionIsSet("HISTORY_WRT_FREQ_OUTER")) {
      historyWrtFreq[1] = 0;
    }

    if (restart == NO) {
      restartIter = 0;
    } else {
      if (nTimeIter <= restartIter) SU2_MPI::Error("TIME_ITER must be larger than RESTART_ITER.", CURRENT_FUNCTION);
    }

    /*--- WINDOW_START_ITER must be larger than or equal to: RESTART_ITER. Otherwise, the running average is wrong.
     * ---*/
    if (OptionIsSet("WINDOW_START_ITER")) {
      if (startWindowIteration < restartIter) {
        SU2_MPI::Error("WINDOW_START_ITER must be larger than or equal to: RESTART_ITER!", CURRENT_FUNCTION);
      }
    } else {
      /*--- Enforced default behavior: start of the window is the first new iteration. ---*/
      if (rank == MASTER_NODE)
        cout << "WARNING: Setting WINDOW_START_ITER = RESTART_ITER for meaningful running average.\n";
      startWindowIteration = restartIter;
    }

    if (timeStep <= 0.0 && unstCFL == 0.0) {
      SU2_MPI::Error("Invalid value for TIME_STEP.", CURRENT_FUNCTION);
    }
  } else {
    nTimeIter = 1;
    timeStep = 0;

    /*--- Entry 0 corresponds to unsteady simulation so for steady simulation are just set to 1. ---*/
    screenWrtFreq[0] = 1;
    historyWrtFreq[0] = 1;

    if (timeMarching != TimeMarching::HARMONIC_BALANCE) {
      timeMarching = TimeMarching::STEADY;
    }
  }

  if (timeDomain && !GetWrtRestartOverwrite()) {
    SU2_MPI::Error(
        "Appending iterations to the filename (WRT_RESTART_OVERWRITE=NO) is incompatible with transient problems.",
        CURRENT_FUNCTION);
  }
  if (timeDomain && !GetWrtSurfaceOverwrite()) {
    SU2_MPI::Error(
        "Appending iterations to the filename (WRT_SURFACE_OVERWRITE=NO) is incompatible with transient problems.",
        CURRENT_FUNCTION);
  }
  if (timeDomain && !GetWrtVolumeOverwrite()) {
    SU2_MPI::Error(
        "Appending iterations to the filename (WRT_VOLUME_OVERWRITE=NO) is incompatible with transient problems.",
        CURRENT_FUNCTION);
  }

  /*--- Ensure that Discard_InFiles is false, owerwise the gradient could be wrong ---*/

  if ((continuousAdjoint || discreteAdjoint) && fixedCLMode && !evalDOFDCX) discardInFiles = false;

  /*--- Deactivate the multigrid in the adjoint problem ---*/

  if ((continuousAdjoint && !mgAdjointFlow) || (timeMarching == TimeMarching::TIME_STEPPING)) {
    nMGLevels = 0;
  }

  if (kindSolver == MainSolver::EULER || kindSolver == MainSolver::NAVIER_STOKES || kindSolver == MainSolver::RANS ||
      kindSolver == MainSolver::NEMO_EULER || kindSolver == MainSolver::NEMO_NAVIER_STOKES ||
      kindSolver == MainSolver::FEM_EULER || kindSolver == MainSolver::FEM_NAVIER_STOKES ||
      kindSolver == MainSolver::FEM_RANS || kindSolver == MainSolver::FEM_LES) {
    kindRegime = EnumRegime::COMPRESSIBLE;
  } else if (kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
             kindSolver == MainSolver::INC_RANS) {
    kindRegime = EnumRegime::INCOMPRESSIBLE;
  } else {
    kindRegime = EnumRegime::NO_FLOW;
  }

  if ((rank == MASTER_NODE) && continuousAdjoint && (refNonDim == DIMENSIONAL) && (kindSU2 == Su2Component::SU2_CFD)) {
    cout << "WARNING: The adjoint solver should use a non-dimensional flow solution." << endl;
  }

  /*--- Initialize non-physical points/reconstructions to zero ---*/

  nonphysPoints = 0;
  nonphysReconstr = 0;

  /*--- Set the number of external iterations to 1 for the steady state problem ---*/

  if (kindSolver == MainSolver::FEM_ELASTICITY) {
    nMGLevels = 0;
    if (!OptionIsSet("LINEAR_SOLVER_ILU_LEVEL_SCHEDULING")) {
      /*--- Different default behavior for this solver type. ---*/
      iluOptions.levelScheduling = true;
    }
  }

  if (iluOptions.gpuSweeps == 0) {
    SU2_MPI::Error("LINEAR_SOLVER_ILU_GPU_SWEEPS must be at least 1; 0 sweeps never factorizes the preconditioner.",
                   CURRENT_FUNCTION);
  }

  radiation = (kindRadiation != RadiationModel::NONE);

  /*--- Check for unsupported features. ---*/

  if ((kindSolver != MainSolver::EULER && kindSolver != MainSolver::NAVIER_STOKES && kindSolver != MainSolver::RANS) &&
      (timeMarching == TimeMarching::HARMONIC_BALANCE)) {
    SU2_MPI::Error("Harmonic Balance not yet implemented for the incompressible solver.", CURRENT_FUNCTION);
  }

  /*--- The pressure-based solver's Poisson equation only runs on the finest grid, its Rhie-Chow
   * mass flux has no pseudo-transient term, it has no adjoint, and its marker switches have no
   * PERIODIC_BOUNDARY case. Fail here instead of silently ignoring the option or erroring deep
   * inside the first iteration. Gated on the incompressible regime (not just the option's raw
   * value) since KIND_INCOMP_SYSTEM is read regardless of solver family, and a compressible or
   * SU2_DEF config that happens to carry a leftover PRESSURE_BASED line (e.g. copied from
   * config_template.cfg before it defaulted to DENSITY_BASED) must not hard-error here. ---*/
  if (kindRegime == EnumRegime::INCOMPRESSIBLE && kindIncompSystem == IncompSystem::PRESSURE_BASED) {
    if (nMGLevels > 0) {
      SU2_MPI::Error(
          "KIND_INCOMP_SYSTEM= PRESSURE_BASED does not support MGLEVEL > 0,\n"
          "       the Poisson solver is single-grid only.",
          CURRENT_FUNCTION);
    }
    if (discreteAdjoint || continuousAdjoint) {
      SU2_MPI::Error("KIND_INCOMP_SYSTEM= PRESSURE_BASED has no adjoint formulation.", CURRENT_FUNCTION);
    }
    if (nMarkerPerBound > 0) {
      SU2_MPI::Error("KIND_INCOMP_SYSTEM= PRESSURE_BASED does not support MARKER_PERIODIC.", CURRENT_FUNCTION);
    }
    if (kindStreamwisePeriodic != EnumStreamwisePeriodic::NONE) {
      SU2_MPI::Error("KIND_INCOMP_SYSTEM= PRESSURE_BASED does not support streamwise periodicity.", CURRENT_FUNCTION);
    }
    /*--- The solution of the previous time step is only stored with dual time stepping. ---*/
    if (timeMarching == TimeMarching::TIME_STEPPING) {
      SU2_MPI::Error(
          "KIND_INCOMP_SYSTEM= PRESSURE_BASED does not support TIME_MARCHING= TIME_STEPPING,\n"
          "       use DUAL_TIME_STEPPING-1ST_ORDER or DUAL_TIME_STEPPING-2ND_ORDER.",
          CURRENT_FUNCTION);
    }

    /*--- With SIMPLEC the momentum coefficient a_P - sum(a_nb) is the pseudo-time term alone, removing
     * it leaves nothing. ---*/
    if (kindPBIter == PBITER::SIMPLEC && simpleOptions.transientTermRemovalFactor != 0.0) {
      SU2_MPI::Error("KIND_PB_ITER= SIMPLEC requires TRANSIENT_TERM_REMOVAL_FACTOR= 0.", CURRENT_FUNCTION);
    }
  }

  /*--- Check for Fluid model consistency ---*/

  if (standardAir) {
    if (gamma != 1.4 || gasConstant != 287.058) {
      gamma = 1.4;
      gasConstant = 287.058;
    }
  }

  /*--- Set default values for various fluid properties. ---*/

  const su2double molecularWeightDefault = 28.96;
  const su2double muConstantDefault = (systemMeasurements == SI) ? 1.716E-5 : (1.716E-5 / 47.88025898);
  const su2double muRefDefault = muConstantDefault;
  const su2double muTemperatureRefDefault = (systemMeasurements == SI) ? 273.15 : (273.15 * 1.8);
  const su2double muSDefault = (systemMeasurements == SI) ? 110.4 : (110.4 * 1.8);
  const su2double specificHeatCpDefault = 1004.703;
  const su2double thermalConductivityConstantDefault = (systemMeasurements == SI) ? 2.57E-2 : (2.57E-2 * 0.577789317);
  const su2double prandtlLamDefault = 0.72;
  const su2double prandtlTurbDefault = 0.9;
  const su2double lewisNumberDefault = 1.0;

  auto setDefaultIfEmpty = [](su2double*& array, unsigned short& size, const su2double& defaultVal) {
    if (array == nullptr) {
      array = new su2double[1];
      array[0] = defaultVal;
      size = 1;
    }
  };

  setDefaultIfEmpty(molecularWeight, nMolecularWeight, molecularWeightDefault);
  setDefaultIfEmpty(specificHeatCp, nSpecificHeatCp, specificHeatCpDefault);
  setDefaultIfEmpty(muConstant, nMuConstant, muConstantDefault);
  if (muRef == nullptr && muTemperatureRef == nullptr && muS == nullptr) {
    setDefaultIfEmpty(muRef, nMuRef, muRefDefault);
    setDefaultIfEmpty(muTemperatureRef, nMuTemperatureRef, muTemperatureRefDefault);
    setDefaultIfEmpty(muS, nMuS, muSDefault);
  }
  setDefaultIfEmpty(thermalConductivityConstant, nThermalConductivityConstant, thermalConductivityConstantDefault);
  setDefaultIfEmpty(prandtlLam, nPrandtlLam, prandtlLamDefault);
  setDefaultIfEmpty(prandtlTurb, nPrandtlTurb, prandtlTurbDefault);
  setDefaultIfEmpty(constantLewisNumber, nConstantLewisNumber, lewisNumberDefault);

  variableDensity =
      ((kindDensityModel == IncDensitymodel::VARIABLE) || (kindDensityModel == IncDensitymodel::FLAMELET));

  /*--- Check whether inputs for FLUID_MIXTURE are correctly specified. ---*/

  if (kindFluidModel == FLUID_MIXTURE) {
    /*--- Check whether the number of entries of each specified fluid property equals the number of transported scalar
     equations solved + 1. nMolecular_Weight and nSpecific_Heat_Cp are used because it is required for the fluid mixing
     models.
     * Cp is required in case of MIXTURE_FLUID_MODEL because the energy equation needs to be active.--- */
    if (nMolecularWeight != nSpeciesInit + 1 || nSpecificHeatCp != nSpeciesInit + 1) {
      SU2_MPI::Error(
          "The use of FLUID_MIXTURE requires the number of entries for MOLECULAR_WEIGHT and SPECIFIC_HEAT_CP,\n"
          "to be equal to the number of entries of SPECIES_INIT + 1",
          CURRENT_FUNCTION);
    }
    for (unsigned short i = 0; i < canteraParsedOptions.nSpeciesNames; i++) {
      for (unsigned short j = 0; j < i; j++) {
        if (canteraParsedOptions.speciesNames[i] == canteraParsedOptions.speciesNames[j]) {
          SU2_MPI::Error(
              "Species '" + canteraParsedOptions.speciesNames[i] + "' appears more than once in CANTERA_SPECIES_NAMES.",
              CURRENT_FUNCTION);
        }
      }
    }
    /*--- Check whether the density model used is correct, in the case of FLUID_MIXTURE the density model must be
     VARIABLE. Otherwise, if the density model is CONSTANT, the scalars will not have influence the mixture density
     and it will remain constant through the complete domain. --- */
    if (kindDensityModel != IncDensitymodel::VARIABLE) {
      SU2_MPI::Error("The use of FLUID_MIXTURE requires the INC_DENSITY_MODEL option to be VARIABLE", CURRENT_FUNCTION);
    }
    /*--- Check whether the Kind scalar model used is correct, in the case of FLUID_MIXTURE the kind scalar model must
     be SPECIES_TRANSPORT. Otherwise, if the scalar model is NONE, the species transport equations will not be solved.
     --- */
    if (kindSpeciesModel != SpeciesModel::SPECIES_TRANSPORT) {
      SU2_MPI::Error("The use of FLUID_MIXTURE requires the KIND_SCALAR_MODEL option to be SPECIES_TRANSPORT",
                     CURRENT_FUNCTION);
    }

    switch (kindViscosityModel) {
      case VISCOSITYMODEL::CONSTANT:
        if (nMuConstant != nSpeciesInit + 1) {
          SU2_MPI::Error(
              "The use of FLUID_MIXTURE requires the number of entries for MU_CONSTANT,\n"
              "to be equal to the number of entries of SPECIES_INIT + 1",
              CURRENT_FUNCTION);
        }
        break;
      case VISCOSITYMODEL::SUTHERLAND:
        if ((nMuRef != nSpeciesInit + 1) || (nMuTemperatureRef != nSpeciesInit + 1) || (nMuS != nSpeciesInit + 1)) {
          SU2_MPI::Error(
              "The use of FLUID_MIXTURE requires the number of entries for MU_REF, MU_T_REF and "
              "SUTHERLAND_CONSTANT,\n"
              "to be equal to the number of entries of SPECIES_INIT + 1",
              CURRENT_FUNCTION);
        }
        break;
      default:
        if (nSpeciesInit + 1 != 1) SU2_MPI::Error("Fluid mixture: viscosity model not available.", CURRENT_FUNCTION);
        break;
    }

    switch (kindConductivityModel) {
      case CONDUCTIVITYMODEL::CONSTANT:
        if ((kindConductivityModelTurb == ConductivitymodelTurb::CONSTANT_PRANDTL) &&
            (kindTurbModel != TurbModel::NONE)) {
          if ((nThermalConductivityConstant != nSpeciesInit + 1) || (nPrandtlTurb != nSpeciesInit + 1)) {
            SU2_MPI::Error(
                "The use of FLUID_MIXTURE requires the number of entries for THERMAL_CONDUCTIVITY_CONSTANT and "
                "PRANDTL_TURB,\n"
                "to be equal to the number of entries of SPECIES_INIT + 1",
                CURRENT_FUNCTION);
          }
        } else {
          if (nThermalConductivityConstant != nSpeciesInit + 1) {
            SU2_MPI::Error(
                "The use of FLUID_MIXTURE requires the number of entries for THERMAL_CONDUCTIVITY_CONSTANT,\n"
                "to be equal to the number of entries of SPECIES_INIT + 1",
                CURRENT_FUNCTION);
          }
        }
        break;
      case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
        if (kindConductivityModelTurb == ConductivitymodelTurb::CONSTANT_PRANDTL) {
          if ((nPrandtlLam != nSpeciesInit + 1) || (nPrandtlTurb != nSpeciesInit + 1)) {
            SU2_MPI::Error(
                "The use of FLUID_MIXTURE requires the number of entries for PRANDTL_LAM and PRANDTL_TURB,\n"
                "to be equal to the number of entries of SPECIES_INIT + 1",
                CURRENT_FUNCTION);
          }
        } else {
          if (nPrandtlLam != nSpeciesInit + 1) {
            SU2_MPI::Error(
                "The use of FLUID_MIXTURE requires the number of entries for PRANDTL_LAM,\n"
                "to be equal to the number of entries of SPECIES_INIT + 1",
                CURRENT_FUNCTION);
          }
        }
        break;
      default:
        if (nSpeciesInit + 1 != 1) SU2_MPI::Error("Conductivity model not available.", CURRENT_FUNCTION);
        break;
    }
  }

  if ((kindFluidModel != FLUID_CANTERA) && canteraParsedOptions.combustion) {
    SU2_MPI::Error(
        "The use of CANTERA_COMBUSTION=YES requires the use of FLUID_MODEL=FLUID_CANTERA,\n"
        "detailed chemistry cannot be performed with other fluid models",
        CURRENT_FUNCTION);
  }

  if ((flameletParsedOptions.ignitionMethod != FlameletInitType::SPARK) && canteraParsedOptions.combustion) {
    SU2_MPI::Error(
        "The use of CANTERA_COMBUSTION=YES requires the use of FLAME_INIT_METHOD=SPARK,\n"
        "Other ignition methods are not currently available",
        CURRENT_FUNCTION);
  }

  if (kindFluidModel == FLUID_CANTERA) {
    if (kindRegime != EnumRegime::INCOMPRESSIBLE || kindSolver == MainSolver::INC_EULER) {
      SU2_MPI::Error(
          "FLUID_CANTERA is only available for the incompressible viscous solvers, "
          "SOLVER= INC_NAVIER_STOKES or INC_RANS.",
          CURRENT_FUNCTION);
    }
    if (canteraParsedOptions.mechanismFile.empty() || canteraParsedOptions.phaseName.empty()) {
      SU2_MPI::Error(
          "The use of FLUID_CANTERA requires CANTERA_MECHANISM_FILE and CANTERA_PHASE_NAME to be set,\n"
          "there are no default values.",
          CURRENT_FUNCTION);
    }
    /*--- Without CANTERA_SPECIES_NAMES all species of the mechanism are used, otherwise the number of names must
     equal the number of transported scalar equations solved + 1.--- */
    if (canteraParsedOptions.nSpeciesNames != 0 && canteraParsedOptions.nSpeciesNames != nSpeciesInit + 1) {
      SU2_MPI::Error(
          "The use of FLUID_CANTERA requires the number of entries for CANTERA_SPECIES_NAMES,\n"
          "to be equal to the number of entries of SPECIES_INIT + 1 (or CANTERA_SPECIES_NAMES to be omitted).",
          CURRENT_FUNCTION);
    }
    /*--- Check whether the density model used is correct, in the case of FLUID_CANTERA the density model must be
     VARIABLE. Otherwise, if the density model is CONSTANT, the scalars will not have influence the mixture density
     and it will remain constant through the complete domain. --- */
    if (kindDensityModel != IncDensitymodel::VARIABLE) {
      SU2_MPI::Error("The use of FLUID_CANTERA requires the INC_DENSITY_MODEL option to be VARIABLE", CURRENT_FUNCTION);
    }
    /*--- Check whether the Kind scalar model used is correct, in the case of FLUID_CANTERA the kind scalar model must
     be SPECIES_TRANSPORT. Otherwise, if the scalar model is NONE, the species transport equations will not be solved.
     --- */
    if (kindSpeciesModel != SpeciesModel::SPECIES_TRANSPORT) {
      SU2_MPI::Error("The use of FLUID_CANTERA requires the KIND_SCALAR_MODEL option to be SPECIES_TRANSPORT",
                     CURRENT_FUNCTION);
    }

    if (refIncNonDim != DIMENSIONAL) {
      SU2_MPI::Error(
          "The use of FLUID_CANTERA requires the option INC_NONDIM= DIMENSIONAL, the nondimensionalization is "
          "currently unavailable.",
          CURRENT_FUNCTION);
    }

    if (kindConductivityModel != CONDUCTIVITYMODEL::CANTERA) {
      SU2_MPI::Error("The use of FLUID_CANTERA requires the CONDUCTIVITY_MODEL option to be CANTERA", CURRENT_FUNCTION);
    }

    if (kindViscosityModel != VISCOSITYMODEL::CANTERA) {
      SU2_MPI::Error("The use of FLUID_CANTERA requires the VISCOSITY_MODEL option to be CANTERA", CURRENT_FUNCTION);
    }

    if (kindDiffusivityModel != DIFFUSIVITYMODEL::CANTERA) {
      SU2_MPI::Error("The use of FLUID_CANTERA requires the DIFFUSIVITY_MODEL option to be CANTERA", CURRENT_FUNCTION);
    }
  }

  if (kindSpeciesModel == SpeciesModel::FLAMELET) {
    if (kindFluidModel != FLUID_FLAMELET) {
      SU2_MPI::Error("The use of SCALAR_MODEL= FLAMELET requires the FLUID_MODEL option to be FLUID_FLAMELET",
                     CURRENT_FUNCTION);
    }

    if (!variableDensity) {
      SU2_MPI::Error("The use of FLUID_FLAMELET requires the INC_DENSITY_MODEL option to be VARIABLE or FLAMELET",
                     CURRENT_FUNCTION);
    }

    if (kindConductivityModel != CONDUCTIVITYMODEL::FLAMELET) {
      SU2_MPI::Error("The use of FLUID_FLAMELET requires the CONDUCTIVITY_MODEL option to be FLAMELET",
                     CURRENT_FUNCTION);
    }

    if (kindDiffusivityModel != DIFFUSIVITYMODEL::FLAMELET) {
      SU2_MPI::Error("The use of FLUID_FLAMELET requires the DIFFUSIVITY_MODEL option to be FLAMELET",
                     CURRENT_FUNCTION);
    }

    if (kindViscosityModel != VISCOSITYMODEL::FLAMELET) {
      SU2_MPI::Error("The use of FLUID_FLAMELET requires the VISCOSITY_MODEL option to be FLAMELET", CURRENT_FUNCTION);
    }

    if (weaklyCoupledHeat) {
      SU2_MPI::Error("The use of FLUID_FLAMELET is incompatible with WEAKLY_COUPLED_HEAT in the same zone.",
                     CURRENT_FUNCTION);
    }
  }

  /*--- Check for Measurement System ---*/

  if (systemMeasurements == US && !standardAir) {
    SU2_MPI::Error("Only STANDARD_AIR fluid model can be used with US Measurement System", CURRENT_FUNCTION);
  }

  /* --- Check for NEMO compatibility issues ---*/
  if (nemo && kindTurbModel != TurbModel::NONE) {
    SU2_MPI::Error("A turbulence model is not yet available for the NEMO solver.", CURRENT_FUNCTION);
  }

  if (kindFluidModel == SU2_NONEQ &&
      (kindTransCoeffModel != TRANSCOEFFMODEL::WILKE && kindTransCoeffModel != TRANSCOEFFMODEL::SUTHERLAND &&
       kindTransCoeffModel != TRANSCOEFFMODEL::GUPTAYOS)) {
    SU2_MPI::Error(
        "Transport model not available for NEMO solver using SU2TCLIB. Please use the WILKE, SUTHERLAND or GUPTAYOS "
        "transport model instead.",
        CURRENT_FUNCTION);
  }

  if (kindSolver == MainSolver::NEMO_NAVIER_STOKES) {
    if (kindFluidModel == SU2_NONEQ && gasModel == "AIR-7" && kindTransCoeffModel != TRANSCOEFFMODEL::GUPTAYOS) {
      SU2_MPI::Error("Only Gupta-Yos transport model available for ionized flows using SU2TCLIB.", CURRENT_FUNCTION);
    }
  }

  if (kindFluidModel == MUTATIONPP && (kindTransCoeffModel == TRANSCOEFFMODEL::SUTHERLAND)) {
    SU2_MPI::Error(
        "Transport model not available for NEMO solver using MUTATIONPP. Please use the WILKE, GUPTAYOS, or "
        "CHAPMANN_ENSKOG transport model instead.",
        CURRENT_FUNCTION);
  }

  if (kindFluidModel == SU2_NONEQ && gasModel == "AIR-7" && nWallCatalytic != 0) {
    SU2_MPI::Error("Catalytic wall recombination is not yet available for ionized flows in SU2_NEMO.",
                   CURRENT_FUNCTION);
  }

  if (!idealGas && !nemo) {
    if (kindUpwindFlow != UPWIND::ROE && kindUpwindFlow != UPWIND::HLLC && kindCenteredFlow != CENTERED::JST) {
      SU2_MPI::Error(
          "Only ROE Upwind, HLLC Upwind scheme, and JST scheme can be used for Non-Ideal Compressible Fluids",
          CURRENT_FUNCTION);
    }
  }

  if (GetBoolTurbomachinery()) {
    nBlades = new su2double[nZone];
    freeStreamTurboNormal = new su2double[3];
  }

  /*--- Check if Giles are used with turbo markers ---*/

  if (nMarkerGiles > 0 && !GetBoolTurbomachinery()) {
    SU2_MPI::Error("Giles Boundary conditions can only be used with turbomachinery markers", CURRENT_FUNCTION);
  }

  /*--- Check if turbomachinery performance kind is specified with turbo markers ---*/
  if (GetBoolTurbomachinery() && !(nTurboMachineryKind / nZone == 1)) {
    SU2_MPI::Error("Insufficient TURBO_PERF_KIND options specified with turbomachinery markers", CURRENT_FUNCTION);
  }

  /*--- Check for Boundary condition available for NICFD ---*/

  if ((!idealGas) && (!noneqGas)) {
    if (nMarkerInlet != 0) {
      SU2_MPI::Error(
          "Riemann Boundary conditions or Giles must be used for inlet and outlet with Not Ideal Compressible "
          "Fluids ",
          CURRENT_FUNCTION);
    }
    if (nMarkerOutlet != 0) {
      SU2_MPI::Error("Riemann Boundary conditions or Giles must be used outlet with Not Ideal Compressible Fluids ",
                     CURRENT_FUNCTION);
    }

    if (nMarkerFarField != 0) {
      SU2_MPI::Error("Riemann Boundary conditions or Giles must be used outlet with Not Ideal Compressible Fluids ",
                     CURRENT_FUNCTION);
    }
  }

  /*--- Check for Boundary condition available for NICF ---*/

  if (idealGas && (kindSolver != MainSolver::INC_EULER && kindSolver != MainSolver::INC_NAVIER_STOKES &&
                   kindSolver != MainSolver::INC_RANS)) {
    if (systemMeasurements == US && standardAir) {
      if (kindViscosityModel != VISCOSITYMODEL::SUTHERLAND) {
        SU2_MPI::Error("Only SUTHERLAND viscosity model can be used with US Measurement", CURRENT_FUNCTION);
      }
    }
  }
  /*--- Check for Boundary condition option agreement ---*/
  if (kindInitOption == REYNOLDS) {
    if ((kindSolver == MainSolver::NAVIER_STOKES || kindSolver == MainSolver::RANS) && reynolds <= 0) {
      SU2_MPI::Error("Reynolds number required for NAVIER_STOKES and RANS !!", CURRENT_FUNCTION);
    }
  }

  if (nKindSurfaceMovement != nMarkerMoving) {
    SU2_MPI::Error("Number of SURFACE_MOVEMENT must match number of MARKER_MOVING", CURRENT_FUNCTION);
  }

  if (timeMarching == TimeMarching::TIME_STEPPING) {
    nIter = 1;
    nInnerIter = 1;
  }

  if (!multizoneProblem) {
    screenWrtFreq[1] = 0;
    historyWrtFreq[1] = 0;
    if (!timeDomain) {
      /*--- If not running multizone or unsteady, INNER_ITER and ITER are interchangeable,
       * but precedence will be given to INNER_ITER if both options are present. ---*/
      if (!OptionIsSet("INNER_ITER")) {
        nInnerIter = nIter;
      }
    }
  }

  if ((multizoneProblem || timeDomain) && OptionIsSet("ITER")) {
    SU2_MPI::Error(
        "ITER must not be used when running multizone and/or unsteady problems.\n"
        "Use TIME_ITER, OUTER_ITER or INNER_ITER to specify number of time iterations,\n"
        "outer iterations or inner iterations, respectively.",
        CURRENT_FUNCTION);
  }

  /*--- If we're solving a purely steady problem with no prescribed grid
   movement (both rotating frame and moving walls can be steady), make sure that
   there is no grid motion ---*/

  if (GetGridMovement()) {
    if ((kindSU2 == Su2Component::SU2_CFD || kindSU2 == Su2Component::SU2_SOL) &&
        (timeMarching == TimeMarching::STEADY && !timeDomain)) {
      if ((kindGridMovement != ROTATING_FRAME) && (kindGridMovement != STEADY_TRANSLATION) &&
          (kindGridMovement != NONE)) {
        SU2_MPI::Error("Unsupported kind of grid movement for steady state problems.", CURRENT_FUNCTION);
      }
      for (iMarker = 0; iMarker < nMarkerMoving; iMarker++) {
        if (kindSurfaceMovement[iMarker] != MOVING_WALL) {
          SU2_MPI::Error("Unsupported kind of surface movement for steady state problems.", CURRENT_FUNCTION);
        }
      }
    }
  }

  /*--- The Line Search should be applied only in the deformation stage. ---*/

  if (kindSU2 != Su2Component::SU2_DEF) {
    optRelaxFactor = 1.0;
  }

  /*--- If it is not specified, set the mesh motion mach number
   equal to the freestream value. ---*/

  if (GetDynamicGrid() && machMotion == 0.0) machMotion = mach;

  /*--- Set the boolean flag if we are in a rotating frame (source term). ---*/

  rotatingFrame = (kindGridMovement == ROTATING_FRAME);

  /*--- In case the grid movement parameters have not been declared in the
   config file, set them equal to zero for safety. Also check to make sure
   that for each option, a value has been declared for each moving marker. ---*/

  if (nMarkerMoving > 0) {
    if (nMarkerMotionOrigin == 0) {
      nMarkerMotionOrigin = 3 * nMarkerMoving;
      markerMotionOrigin = new su2double[nMarkerMotionOrigin]();
    }
    if (nMarkerMotionOrigin / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_MOTION_ORIGIN must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerTranslation == 0) {
      nMarkerTranslation = 3 * nMarkerMoving;
      markerTranslationRate = new su2double[nMarkerTranslation]();
    }
    if (nMarkerTranslation / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_TRANSLATION_RATE must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerRotationRate == 0) {
      nMarkerRotationRate = 3 * nMarkerMoving;
      markerRotationRate = new su2double[nMarkerRotationRate]();
    }
    if (nMarkerRotationRate / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_ROTATION_RATE must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerPlungingAmpl == 0) {
      nMarkerPlungingAmpl = 3 * nMarkerMoving;
      markerPlungingAmpl = new su2double[nMarkerPlungingAmpl]();
    }
    if (nMarkerPlungingAmpl / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_PLUNGING_AMPL must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerPlungingOmega == 0) {
      nMarkerPlungingOmega = 3 * nMarkerMoving;
      markerPlungingOmega = new su2double[nMarkerPlungingOmega]();
    }
    if (nMarkerPlungingOmega / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_PLUNGING_OMEGA must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerPitchingAmpl == 0) {
      nMarkerPitchingAmpl = 3 * nMarkerMoving;
      markerPitchingAmpl = new su2double[nMarkerPitchingAmpl]();
    }
    if (nMarkerPitchingAmpl / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_PITCHING_AMPL must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerPitchingOmega == 0) {
      nMarkerPitchingOmega = 3 * nMarkerMoving;
      markerPitchingOmega = new su2double[nMarkerPitchingOmega]();
    }
    if (nMarkerPitchingOmega / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_PITCHING_OMEGA must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }
    if (nMarkerPitchingPhase == 0) {
      nMarkerPitchingPhase = 3 * nMarkerMoving;
      markerPitchingPhase = new su2double[nMarkerPitchingPhase]();
    }
    if (nMarkerPitchingPhase / 3 != nMarkerMoving) {
      SU2_MPI::Error(
          "Number of SURFACE_PITCHING_PHASE must be three times the number of MARKER_MOVING, (x,y,z) per marker.",
          CURRENT_FUNCTION);
    }

    if (nMoveMotionOrigin == 0) {
      nMoveMotionOrigin = nMarkerMoving;
      moveMotionOrigin = new unsigned short[nMoveMotionOrigin];
      for (iMarker = 0; iMarker < nMarkerMoving; iMarker++) {
        moveMotionOrigin[iMarker] = NO;
      }
    }
    if (nMoveMotionOrigin != nMarkerMoving) {
      SU2_MPI::Error("Number of MOVE_MOTION_ORIGIN must match number of MARKER_MOVING.", CURRENT_FUNCTION);
    }
  }

  /*-- Setting Harmonic Balance period from the config file */

  if (timeMarching == TimeMarching::HARMONIC_BALANCE) {
    harmonicBalancePeriod = GetHarmonicBalancePeriod();
    if (harmonicBalancePeriod < 0) {
      SU2_MPI::Error("Not a valid value for time period!!", CURRENT_FUNCTION);
    }
    /* Initialize the Harmonic balance Frequency pointer */
    if (omegaHB == nullptr) {
      omegaHB = new su2double[nOmegaHB];
      for (unsigned short iZone = 0; iZone < nOmegaHB; iZone++) omegaHB[iZone] = 0.0;
    } else {
      if (nOmegaHB != nTimeInstances) {
        SU2_MPI::Error("Length of omega_HB  must match the number TIME_INSTANCES!!", CURRENT_FUNCTION);
      }
    }
  }

  /*--- Force number of span-wise section to 1 if 2D case ---*/
  if (nDim == 2) {
    nSpanWiseSectionsUser = 1;
    kindSpanWise = EQUISPACED;
  }

  /*--- Set number of TurboPerformance markers ---*/
  if (nMarkerTurbomachinery > 0) {
    if (nMarkerTurbomachinery > 1) {
      nMarkerTurboPerformance = nMarkerTurbomachinery + SU2_TYPE::Int(nMarkerTurbomachinery / 2) + 1;
    } else {
      nMarkerTurboPerformance = nMarkerTurbomachinery;
    }
  } else {
    nMarkerTurboPerformance = 0;
    nSpanWiseSections = 1;
  }

  /*--- Set number of TurboPerformance markers ---*/
  if (nMarkerTurbomachinery != 0) {
    nSpanIZones = new unsigned short[nZone];
  }

  rampOutletPressure = false;
  rampOutletMassFlow = false;
  rampRotatingFrame = false;
  rampTranslationFrame = false;

  /*--- Interface for handling turbo ramps ---*/
  if (GetGridMovement() && rampMotionFrame && !discreteAdjoint) {
    if (kindGridMovement == EnumGridmovement::ROTATING_FRAME)
      rampRotatingFrame = true;
    else if (kindGridMovement == EnumGridmovement::STEADY_TRANSLATION)
      rampTranslationFrame = true;
  }

  if (rampOutlet && !discreteAdjoint) {
    for (iMarker = 0; iMarker < nMarkerGiles; iMarker++) {
      switch (kindDataGiles[iMarker]) {
        case STATIC_PRESSURE:
        case STATIC_PRESSURE_1D:
        case RADIAL_EQUILIBRIUM:
          rampOutletPressure = true;
          break;
        case MASS_FLOW_OUTLET:
          rampOutletMassFlow = true;
          break;
      }
    }
  }

  /*--- Set number of TurboPerformance markers ---*/
  if (GetGridMovement() && rampRotatingFrame && !discreteAdjoint) {
    finalRotationRateZ = rotationRate[2];
    if (abs(finalRotationRateZ) > 0.0) {
      rotationRate[2] = rampMotionFrameCoeff[RampCoeff::INITIAL_VALUE];
    }
  }

  if (GetGridMovement() && rampTranslationFrame && !discreteAdjoint) {
    finalTranslationRateY = translationRate[1];
    if (abs(finalTranslationRateY) > 0.0) {
      translationRate[1] = rampMotionFrameCoeff[RampCoeff::INITIAL_VALUE];
    }
  }

  if (rampOutletPressure && !discreteAdjoint) {
    for (iMarker = 0; iMarker < nMarkerGiles; iMarker++) {
      if (kindDataGiles[iMarker] == STATIC_PRESSURE || kindDataGiles[iMarker] == STATIC_PRESSURE_1D ||
          kindDataGiles[iMarker] == RADIAL_EQUILIBRIUM) {
        finalOutletPressure = gilesVar1[iMarker];
        gilesVar1[iMarker] = rampOutletCoeff[RampCoeff::INITIAL_VALUE];
      }
    }
    for (iMarker = 0; iMarker < nMarkerRiemann; iMarker++) {
      if (kindDataRiemann[iMarker] == STATIC_PRESSURE || kindDataRiemann[iMarker] == RADIAL_EQUILIBRIUM) {
        finalOutletPressure = riemannVar1[iMarker];
        riemannVar1[iMarker] = rampOutletCoeff[RampCoeff::INITIAL_VALUE];
      }
    }
  }

  if (rampOutletMassFlow && !discreteAdjoint) {
    for (iMarker = 0; iMarker < nMarkerGiles; iMarker++) {
      if (kindDataGiles[iMarker] == MASS_FLOW_OUTLET) {
        finalOutletMassFlow = gilesVar1[iMarker];
        gilesVar1[iMarker] = rampOutletCoeff[RampCoeff::INITIAL_VALUE];
      }
    }
  }

  if (rampMUSCL && !discreteAdjoint) {
    if (rampMUSCLParam.rampMUSCLPower <= 0.0)
      SU2_MPI::Error("RAMP_MUSCL_POWER cannot be less than or equal to zero!", CURRENT_FUNCTION);
    rampMUSCLValue = 0.0;
  } else {
    rampMUSCLValue = 1.0;
  }

  /*--- Check on extra Relaxation factor for Giles---*/
  if (extrarelfac[1] > 0.5) {
    extrarelfac[1] = 0.5;
  }
  /*--- Use the various rigid-motion input frequencies to determine the period to be used with harmonic balance cases.
   There are THREE types of motion to consider, namely: rotation, pitching, and plunging.
   The largest period of motion is the one to be used for harmonic balance  calculations. ---*/

  /*if (Unsteady_Simulation == HARMONIC_BALANCE) {
    if (!(GetGrid_Movement())) {
      // No grid movement - Time period from config file //
      HarmonicBalance_Period = GetHarmonicBalance_Period();
    }

    else {
      unsigned short N_MOTION_TYPES = 3;
      su2double *periods;
      periods = new su2double[N_MOTION_TYPES];

      //--- rotation: ---//

      su2double Omega_mag_rot =
  sqrt(pow(Rotation_Rate_X[ZONE_0],2)+pow(Rotation_Rate_Y[ZONE_0],2)+pow(Rotation_Rate_Z[ZONE_0],2)); if (Omega_mag_rot
  > 0) periods[0] = 2*PI_NUMBER/Omega_mag_rot; else periods[0] = 0.0;

      //--- pitching: ---//

      su2double Omega_mag_pitch =
  sqrt(pow(Pitching_Omega_X[ZONE_0],2)+pow(Pitching_Omega_Y[ZONE_0],2)+pow(Pitching_Omega_Z[ZONE_0],2)); if
  (Omega_mag_pitch > 0) periods[1] = 2*PI_NUMBER/Omega_mag_pitch; else periods[1] = 0.0;

      //--- plunging: ---//

      su2double Omega_mag_plunge =
  sqrt(pow(Plunging_Omega_X[ZONE_0],2)+pow(Plunging_Omega_Y[ZONE_0],2)+pow(Plunging_Omega_Z[ZONE_0],2)); if
  (Omega_mag_plunge > 0) periods[2] = 2*PI_NUMBER/Omega_mag_plunge; else periods[2] = 0.0;

      //--- determine which period is largest ---//

      unsigned short iVar;
      HarmonicBalance_Period = 0.0;
      for (iVar = 0; iVar < N_MOTION_TYPES; iVar++) {
          if (periods[iVar] > HarmonicBalance_Period)
              HarmonicBalance_Period = periods[iVar];
      }

      delete periods;
    }

  }*/

  /*--- In case the moment origin coordinates have not been declared in the
   config file, set them equal to zero for safety. Also check to make sure
   that for each marker, a value has been declared for the moment origin.
   Unless only one value was specified, then set this value for all the markers
   being monitored. ---*/

  if ((nRefOriginMomentX != nRefOriginMomentY) || (nRefOriginMomentX != nRefOriginMomentZ)) {
    SU2_MPI::Error(
        "ERROR: Length of REF_ORIGIN_MOMENT_X, REF_ORIGIN_MOMENT_Y and REF_ORIGIN_MOMENT_Z must be the same!!",
        CURRENT_FUNCTION);
  }

  if (refOriginMomentX == nullptr) {
    refOriginMomentX = new su2double[nMarkerMonitoring];
    for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) refOriginMomentX[iMarker] = 0.0;
  } else {
    if (nRefOriginMomentX == 1) {
      su2double auxRefOriginMomentX = refOriginMomentX[0];
      delete[] refOriginMomentX;
      refOriginMomentX = new su2double[nMarkerMonitoring];
      nRefOriginMomentX = nMarkerMonitoring;

      for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) refOriginMomentX[iMarker] = auxRefOriginMomentX;
    } else if (nRefOriginMomentX != nMarkerMonitoring) {
      SU2_MPI::Error("ERROR: Length of REF_ORIGIN_MOMENT_X must match number of Monitoring Markers!!",
                     CURRENT_FUNCTION);
    }
  }

  if (refOriginMomentY == nullptr) {
    refOriginMomentY = new su2double[nMarkerMonitoring];
    for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) refOriginMomentY[iMarker] = 0.0;
  } else {
    if (nRefOriginMomentY == 1) {
      su2double auxRefOriginMomentY = refOriginMomentY[0];
      delete[] refOriginMomentY;
      refOriginMomentY = new su2double[nMarkerMonitoring];
      nRefOriginMomentY = nMarkerMonitoring;

      for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) refOriginMomentY[iMarker] = auxRefOriginMomentY;
    } else if (nRefOriginMomentY != nMarkerMonitoring) {
      SU2_MPI::Error("ERROR: Length of REF_ORIGIN_MOMENT_Y must match number of Monitoring Markers!!",
                     CURRENT_FUNCTION);
    }
  }

  if (refOriginMomentZ == nullptr) {
    refOriginMomentZ = new su2double[nMarkerMonitoring];
    for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) refOriginMomentZ[iMarker] = 0.0;
  } else {
    if (nRefOriginMomentZ == 1) {
      su2double auxRefOriginMomentZ = refOriginMomentZ[0];
      delete[] refOriginMomentZ;
      refOriginMomentZ = new su2double[nMarkerMonitoring];
      nRefOriginMomentZ = nMarkerMonitoring;

      for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) refOriginMomentZ[iMarker] = auxRefOriginMomentZ;
    } else if (nRefOriginMomentZ != nMarkerMonitoring) {
      SU2_MPI::Error("ERROR: Length of REF_ORIGIN_MOMENT_Z must match number of Monitoring Markers!!",
                     CURRENT_FUNCTION);
    }
  }

  /*--- Set the boolean flag if we are carrying out an aeroelastic simulation. ---*/

  aeroelasticSimulation =
      GetGridMovement() && (GetSurfaceMovement(AEROELASTIC) || GetSurfaceMovement(AEROELASTIC_RIGID_MOTION));

  /*--- Initializing the size for the solutions of the Aeroelastic problem. ---*/

  if (GetGridMovement() && aeroelasticSimulation) {
    aeroelasticNp1.resize(nMarkerMonitoring);
    aeroelasticN.resize(nMarkerMonitoring);
    aeroelasticN1.resize(nMarkerMonitoring);
    for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) {
      aeroelasticNp1[iMarker].resize(2);
      aeroelasticN[iMarker].resize(2);
      aeroelasticN1[iMarker].resize(2);
      for (int i = 0; i < 2; i++) {
        aeroelasticNp1[iMarker][i].resize(2);
        aeroelasticN[iMarker][i].resize(2);
        aeroelasticN1[iMarker][i].resize(2);
        for (int j = 0; j < 2; j++) {
          aeroelasticNp1[iMarker][i][j] = 0.0;
          aeroelasticN[iMarker][i][j] = 0.0;
          aeroelasticN1[iMarker][i][j] = 0.0;
        }
      }
    }
  }

  /*--- Allocate memory for the plunge and pitch and initialized them to zero ---*/

  if (GetGridMovement() && aeroelasticSimulation) {
    aeroelasticPitch = new su2double[nMarkerMonitoring];
    aeroelasticPlunge = new su2double[nMarkerMonitoring];
    for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) {
      aeroelasticPitch[iMarker] = 0.0;
      aeroelasticPlunge[iMarker] = 0.0;
    }
  }

  /*--- Only the direct problem promotes a Full-MG startup. Downgrade before FinestMesh is
   *    derived from the cycle, or it stays on the coarsest level for the entire run. ---*/

  if (restart || ((kindMGCycle == MgCycle::FULL) && continuousAdjoint)) kindMGCycle = MgCycle::V;

  finestMesh = MESH_0;
  if (kindMGCycle == MgCycle::FULL) finestMesh = nMGLevels;

  if ((kindSolver == MainSolver::NAVIER_STOKES) && (kindTurbModel != TurbModel::NONE)) kindSolver = MainSolver::RANS;

  if ((kindSolver == MainSolver::INC_NAVIER_STOKES) && (kindTurbModel != TurbModel::NONE))
    kindSolver = MainSolver::INC_RANS;

  if (kindSolver == MainSolver::EULER || kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::NEMO_EULER ||
      kindSolver == MainSolver::FEM_EULER)
    kindTurbModel = TurbModel::NONE;

  kappa2ndFlow = jstCoeff[0];
  kappa4thFlow = jstCoeff[1];
  kappa2ndAdjFlow = jstAdjCoeff[0];
  kappa4thAdjFlow = jstAdjCoeff[1];

  /*--- Fill MG smooth vectors to size nMGLevels+1.
   Use parsed values (truncating or extending by repeat) or defaults if not set. ---*/

  {
    auto fillSmooth = [&](unsigned short n, unsigned short* buf, std::vector<unsigned short>& vec, auto getDefault) {
      const unsigned short nNew = nMGLevels + 1;
      vec.resize(nNew);
      if (n != 0)
        for (unsigned short i = 0; i < nNew; i++) vec[i] = (i < n) ? buf[i] : buf[n - 1];
      else
        for (unsigned short i = 0; i < nNew; i++) vec[i] = getDefault(i);
    };

    fillSmooth(nMGPreSmoothP, mgPreSmoothP, mgOptions.mgPreSmooth,
               [](unsigned short i) { return static_cast<unsigned short>(i + 1); });
    fillSmooth(nMGPostSmoothP, mgPostSmoothP, mgOptions.mgPostSmooth, [](unsigned short) { return (unsigned short)0; });
    fillSmooth(nMGCorrecSmoothP, mgCorrecSmoothP, mgOptions.mgCorrecSmooth,
               [](unsigned short) { return (unsigned short)0; });

    /*--- Fill MG_CflScaling to size nMGLevels (one entry per coarse level transition). ---*/
    mgOptions.mgCflScaling.resize(nMGLevels);
    if (nMGCflScalingP != 0) {
      for (unsigned short i = 0; i < nMGLevels; ++i)
        mgOptions.mgCflScaling[i] = (i < nMGCflScalingP) ? mgCflScalingP[i] : mgCflScalingP[nMGCflScalingP - 1];
    } else {
      for (unsigned short i = 0; i < nMGLevels; ++i) mgOptions.mgCflScaling[i] = 0.25;
    }
  }

  /*--- Override MG Smooth parameters ---*/

  mgOptions.mgPreSmooth[MESH_0] = 1;
  mgOptions.mgPostSmooth[MESH_0] = 0;
  mgOptions.mgPostSmooth[nMGLevels] = 0;
  mgOptions.mgCorrecSmooth[nMGLevels] = 0;

  if (continuousAdjoint) {
    if (kindSolver == MainSolver::EULER) kindSolver = MainSolver::ADJ_EULER;
    if (kindSolver == MainSolver::NAVIER_STOKES) kindSolver = MainSolver::ADJ_NAVIER_STOKES;
    if (kindSolver == MainSolver::RANS) kindSolver = MainSolver::ADJ_RANS;
  }

  nCFL = nMGLevels + 1;
  cfl = new su2double[nCFL];
  cfl[0] = cflFineGrid;

  /*--- Handle optional CFL adapt parameter values ---*/

  if (nCFLAdaptParam < defaultCflAdapt.size()) {
    auto newParam = new su2double[defaultCflAdapt.size()];
    for (iCFL = 0; iCFL < defaultCflAdapt.size(); ++iCFL) {
      if (iCFL < nCFLAdaptParam)
        newParam[iCFL] = cflAdaptParam[iCFL];
      else
        newParam[iCFL] = defaultCflAdapt[iCFL];
    }
    swap(newParam, cflAdaptParam);
    delete[] newParam;
    nCFLAdaptParam = defaultCflAdapt.size();
  }

  /*--- Evaluate when the Cl should be evaluated ---*/

  iterFixedCM = SU2_TYPE::Int(nInnerIter / (su2double(updateIH) + 1));
  iterFixedNetThrust = SU2_TYPE::Int(nInnerIter / (su2double(updateBCThrust) + 1));

  /*--- Setting relaxation factor and CFL for the adjoint runs ---*/

  if (continuousAdjoint) {
    cfl[0] = cfl[0] * cflRedCoeffAdjFlow;
    cflAdaptParam[2] *= cflRedCoeffAdjFlow;
    cflAdaptParam[3] *= cflRedCoeffAdjFlow;
    iterFixedCM = SU2_TYPE::Int(su2double(iterFixedCM) / cflRedCoeffAdjFlow);
    iterFixedNetThrust = SU2_TYPE::Int(su2double(iterFixedNetThrust) / cflRedCoeffAdjFlow);
  }

  if ((discreteAdjoint) && (inconsistentDisc)) {
    kindConvNumSchemeFlow = kindConvNumSchemeAdjFlow;
    kindCenteredFlow = kindCenteredAdjFlow;
    kindUpwindFlow = kindUpwindAdjFlow;
    kappa2ndFlow = jstAdjCoeff[0];
    kappa4thFlow = jstAdjCoeff[1];
  }

  if (updateAoAIterLimit == 0 && fixedCLMode) {
    SU2_MPI::Error("ERROR: Please specify non-zero UPDATE_AOA_ITER_LIMIT.", CURRENT_FUNCTION);
  }
  if (iterFixedCM == 0) {
    iterFixedCM = nInnerIter + 1;
    updateIH = 0;
  }
  if (iterFixedNetThrust == 0) {
    iterFixedNetThrust = nInnerIter + 1;
    updateBCThrust = 0;
  }

  for (iCFL = 1; iCFL < nCFL; iCFL++) cfl[iCFL] = cfl[iCFL - 1];

  if (nRKStep == 0) {
    nRKStep = 1;
    rkAlphaStep = new su2double[1];
    rkAlphaStep[0] = 1.0;
  }

  /* Check if the byte alignment of the matrix multiplications is a
     multiple of 64. */
  if (byteAlignmentMatMul % 64) {
    SU2_MPI::Error("ALIGNED_BYTES_MATMUL must be a multiple of 64.", CURRENT_FUNCTION);
  }

  /* Determine the value of sizeMatMulPadding, which is the matrix size in
     the vectorization direction when padding is applied to have optimal
     performance in the matrix multiplications. */
  sizeMatMulPadding = byteAlignmentMatMul / sizeof(passivedouble);

  /* Correct the number of time levels for time accurate local time
     stepping, if needed.  */
  if (nLevelsTimeAccurateLTS == 0) nLevelsTimeAccurateLTS = 1;
  if (nLevelsTimeAccurateLTS > 15) nLevelsTimeAccurateLTS = 15;

  /* Check that no time accurate local time stepping is specified for time
     integration schemes other than ADER. */
  if (kindTimeIntSchemeFEMFlow != ADER_DG && nLevelsTimeAccurateLTS != 1) {
    if (rank == MASTER_NODE) {
      cout << endl
           << "WARNING: " << nLevelsTimeAccurateLTS << " levels specified for time accurate local time stepping."
           << endl
           << "Time accurate local time stepping is only possible for ADER, hence this option is not used." << endl
           << endl;
    }

    nLevelsTimeAccurateLTS = 1;
  }

  if (kindTimeIntSchemeFEMFlow == ADER_DG) {
    timeMarching = TimeMarching::TIME_STEPPING;  // Only time stepping for ADER.

    /* If time accurate local time stepping is used, make sure that an unsteady
       CFL is specified. If not, terminate. */
    if (nLevelsTimeAccurateLTS != 1) {
      if (unstCFL == 0.0)
        SU2_MPI::Error("ERROR: Unsteady CFL not specified for time accurate local time stepping.", CURRENT_FUNCTION);
    }

    /* Determine the location of the ADER time DOFs, which are the Gauss-Legendre
       integration points corresponding to the number of time DOFs. */
    vector<passivedouble> glPoints(nTimeDOFsADERDG), glWeights(nTimeDOFsADERDG);
    CGaussJacobiQuadrature gaussJacobi;
    gaussJacobi.GetQuadraturePoints(0.0, 0.0, -1.0, 1.0, glPoints, glWeights);

    timeDOFsADERDG = new su2double[nTimeDOFsADERDG];
    for (unsigned short i = 0; i < nTimeDOFsADERDG; ++i) timeDOFsADERDG[i] = glPoints[i];

    /* Determine the number of integration points in time, their locations
       on the interval [-1..1] and their integration weights. */
    unsigned short orderExact = ceil(quadratureFactorTimeADERDG * (nTimeDOFsADERDG - 1));
    nTimeIntegrationADERDG = orderExact / 2 + 1;
    nTimeIntegrationADERDG = max(nTimeIntegrationADERDG, nTimeDOFsADERDG);
    glPoints.resize(nTimeIntegrationADERDG);
    glWeights.resize(nTimeIntegrationADERDG);
    gaussJacobi.GetQuadraturePoints(0.0, 0.0, -1.0, 1.0, glPoints, glWeights);

    timeIntegrationADERDG = new su2double[nTimeIntegrationADERDG];
    weightsIntegrationADERDG = new su2double[nTimeIntegrationADERDG];
    for (unsigned short i = 0; i < nTimeIntegrationADERDG; ++i) {
      timeIntegrationADERDG[i] = glPoints[i];
      weightsIntegrationADERDG[i] = glWeights[i];
    }
  }

  if (kindTimeIntSchemeTurb != EULER_IMPLICIT && kindTimeIntSchemeTurb != EULER_EXPLICIT) {
    SU2_MPI::Error("Only TIME_DISCRE_TURB = EULER_IMPLICIT, EULER_EXPLICIT have been implemented.", CURRENT_FUNCTION);
  }

  if (nIntCoeffs == 0) {
    nIntCoeffs = 2;
    intCoeffs = new su2double[2];
    intCoeffs[0] = 0.25;
    intCoeffs[1] = 0.5;
  }

  if (nElasticityMod == 0) {
    nElasticityMod = 1;
    elasticityMod = new su2double[1];
    elasticityMod[0] = 2E11;
  }

  if (nPoissonRatio == 0) {
    nPoissonRatio = 1;
    poissonRatio = new su2double[1];
    poissonRatio[0] = 0.30;
  }

  if (nMaterialDensity == 0) {
    nMaterialDensity = 1;
    materialDensity = new su2double[1];
    materialDensity[0] = 7854;
  }

  if (nMaterialThermalExpansion == 0) {
    nMaterialThermalExpansion = 1;
    materialThermalExpansion = new su2double[1]();
  }

  if (nElasticityMod != nPoissonRatio || nElasticityMod != nMaterialDensity ||
      nElasticityMod != nMaterialThermalExpansion) {
    SU2_MPI::Error(
        "ELASTICITY_MODULUS, POISSON_RATIO, MATERIAL_DENSITY, and THERMAL_EXPANSION_COEFF need "
        "to have the same number of entries (the number of materials).",
        CURRENT_FUNCTION);
  }

  if (nElectricConstant == 0) {
    nElectricConstant = 1;
    electricConstant = new su2double[1];
    electricConstant[0] = 0.0;
  }

  if (nElectricField == 0) {
    nElectricField = 1;
    electricFieldMod = new su2double[1];
    electricFieldMod[0] = 0.0;
  }

  if (nDimRefNode == 0) {
    nDimRefNode = 3;
    refNodeDisplacement = new su2double[3];
    refNodeDisplacement[0] = 0.0;
    refNodeDisplacement[1] = 0.0;
    refNodeDisplacement[2] = 0.0;
  }

  if (nDimElectricField == 0) {
    nDimElectricField = 2;
    electricFieldDir = new su2double[2];
    electricFieldDir[0] = 0.0;
    electricFieldDir[1] = 1.0;
  }

  if ((kindSU2 == Su2Component::SU2_CFD) && (kindSolver == MainSolver::NONE)) {
    SU2_MPI::Error("PHYSICAL_PROBLEM must be set in the configuration file", CURRENT_FUNCTION);
  }

  /*--- Set a flag for viscous simulations ---*/

  viscous = ((kindSolver == MainSolver::NAVIER_STOKES) || (kindSolver == MainSolver::NEMO_NAVIER_STOKES) ||
             (kindSolver == MainSolver::ADJ_NAVIER_STOKES) || (kindSolver == MainSolver::RANS) ||
             (kindSolver == MainSolver::ADJ_RANS) || (kindSolver == MainSolver::FEM_NAVIER_STOKES) ||
             (kindSolver == MainSolver::FEM_RANS) || (kindSolver == MainSolver::FEM_LES) ||
             (kindSolver == MainSolver::INC_NAVIER_STOKES) || (kindSolver == MainSolver::INC_RANS));

  /*--- To avoid boundary intersections, let's add a small constant to the planes. ---*/

  if (geoDescription == NACELLE) {
    for (unsigned short iSections = 0; iSections < nLocationStations; iSections++) {
      if (locationStations[iSections] == 0) locationStations[iSections] = 1E-6;
      if (locationStations[iSections] == 360) locationStations[iSections] = 359.999999;
    }
  } else {
    for (unsigned short iSections = 0; iSections < nLocationStations; iSections++) {
      locationStations[iSections] += EPS;
    }
    geoLoc[0] += EPS;
    geoLoc[1] += EPS;
  }

  /*--- Length based parameter for slope limiters uses a default value of
   1.0m ---*/

  refElemLength = 1.0;
  if (systemMeasurements == US) refElemLength /= 0.3048;

  /*--- Re-scale the length based parameters. The US system uses feet,
   but SU2 assumes that the grid is in inches ---*/

  if ((systemMeasurements == US) && (kindSU2 == Su2Component::SU2_CFD)) {
    for (iMarker = 0; iMarker < nMarkerMonitoring; iMarker++) {
      refOriginMomentX[iMarker] = refOriginMomentX[iMarker] / 12.0;
      refOriginMomentY[iMarker] = refOriginMomentY[iMarker] / 12.0;
      refOriginMomentZ[iMarker] = refOriginMomentZ[iMarker] / 12.0;
    }

    for (iMarker = 0; iMarker < nMarkerMoving; iMarker++) {
      for (unsigned short iDim = 0; iDim < 3; iDim++) {
        markerMotionOrigin[3 * iMarker + iDim] /= 12.0;
      }
    }

    refLength = refLength / 12.0;

    if ((nDim == 2) && (!axisymmetric))
      refArea = refArea / 12.0;
    else
      refArea = refArea / 144.0;
    lengthReynolds = lengthReynolds / 12.0;
    highliteArea = highliteArea / 144.0;
    semiSpan = semiSpan / 12.0;

    eaLim[0] /= 12.0;
    eaLim[1] /= 12.0;
    eaLim[2] /= 12.0;

    if (geoDescription != NACELLE) {
      for (unsigned short iSections = 0; iSections < nLocationStations; iSections++) {
        locationStations[iSections] = locationStations[iSections] / 12.0;
      }
      geoLoc[0] /= 12.0;
      geoLoc[1] /= 12.0;
    }

    for (int i = 0; i < 7; ++i) engCyl[i] /= 12.0;
  }

  if (turbFixedValues && !OptionIsSet("TURB_FIXED_VALUES_DOMAIN")) {
    SU2_MPI::Error("TURB_FIXED_VALUES activated, but no domain set with TURB_FIXED_VALUES_DOMAIN.", CURRENT_FUNCTION);
  }

  /*--- Check for constant lift mode. Initialize the update flag for
   the AoA with each iteration to false  ---*/

  if (fixedCLMode) updateAoA = false;

  if (directDiff != NO_DERIVATIVE) {
#ifndef CODI_FORWARD_TYPE
    if (kindSU2 == Su2Component::SU2_CFD) {
      SU2_MPI::Error(
          "SU2_CFD: Config option DIRECT_DIFF= YES requires AD support.\n"
          "Please use SU2_CFD_DIRECTDIFF (meson.py ... -Denable-directdiff=true ...).",
          CURRENT_FUNCTION);
    }
#endif
    /*--- Initialize the derivative values ---*/
    switch (directDiff) {
      case D_MACH:
        SU2_TYPE::SetDerivative(mach, 1.0);
        break;
      case D_AOA:
        SU2_TYPE::SetDerivative(aoA, 1.0);
        break;
      case D_SIDESLIP:
        SU2_TYPE::SetDerivative(aoS, 1.0);
        break;
      case D_REYNOLDS:
        SU2_TYPE::SetDerivative(reynolds, 1.0);
        break;
      case D_TURB2LAM:
        SU2_TYPE::SetDerivative(turbIntensityAndViscRatioFreeStream[1], 1.0);
        break;
      default:
        /*--- All other cases are handled in the specific solver ---*/
        break;
    }
  }

#if defined CODI_REVERSE_TYPE
  adMode = YES;

  AD::preaccEnabled = adPreaccumulation;

#else
  if (adMode == YES) {
    SU2_MPI::Error(
        "Config option AUTO_DIFF= YES requires AD support.\n"
        "Please use SU2_???_AD (meson.py ... -Denable-autodiff=true ...).",
        CURRENT_FUNCTION);
  }
#endif

  /*--- Make sure that implicit time integration is disabled
        for the FEM fluid solver (numerics). ---*/
  if ((kindSolver == MainSolver::FEM_EULER) || (kindSolver == MainSolver::FEM_NAVIER_STOKES) ||
      (kindSolver == MainSolver::FEM_RANS) || (kindSolver == MainSolver::FEM_LES)) {
    kindTimeIntSchemeFlow = kindTimeIntSchemeFEMFlow;
  }

  /*--- Set up the time stepping / unsteady CFL options. ---*/
  if ((timeMarching == TimeMarching::TIME_STEPPING) && (unstCFL != 0.0)) {
    for (iCFL = 0; iCFL < nCFL; iCFL++) cfl[iCFL] = unstCFL;
  }

  /*--- If it is a fixed mode problem, then we will add Iter_dCL_dAlpha iterations to
    evaluate the derivatives with respect to a change in the AoA and CL ---*/

  if (!continuousAdjoint & !discreteAdjoint) {
    if (fixedCLMode) nInnerIter += iterDCLDAlpha;
  }

  /* --- Set Finite Difference mode to false by default --- */

  finiteDifferenceMode = false;

  /*--- If there are not design variables defined in the file ---*/

  if (nDV == 0) {
    nDV = 1;
    designVariable = new unsigned short[nDV];
    designVariable[0] = NO_DEFORMATION;
  }

  /*--- Checks for incompressible flow problems. ---*/

  if (kindSolver == MainSolver::INC_EULER) {
    /*--- Force inviscid problems to use constant density and disable energy. ---*/
    if (kindDensityModel != IncDensitymodel::CONSTANT || energyEquation) {
      SU2_MPI::Error(
          "Inviscid incompressible problems must be constant density (no energy eqn.).\n Use DENSITY_MODEL= CONSTANT "
          "and ENERGY_EQUATION= NO.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Default values should recover original incompressible behavior (for old config files). ---*/

  if (kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
      kindSolver == MainSolver::INC_RANS) {
    if ((kindDensityModel == IncDensitymodel::CONSTANT) || (kindDensityModel == IncDensitymodel::BOUSSINESQ))
      kindFluidModel = CONSTANT_DENSITY;
  }

  if ((kindDensityModel != IncDensitymodel::CONSTANT) && (kindSpeciesModel == SpeciesModel::NONE))
    energyEquation = true;
  /*--- For the flamelet combustion model, energy equation is a passive field, we lookup T and write it to the field
   * ---*/
  if (kindSpeciesModel == SpeciesModel::FLAMELET) energyEquation = false;

  if (kindDensityModel == IncDensitymodel::BOUSSINESQ) {
    energyEquation = true;
    if (hasBodyForce) {
      SU2_MPI::Error("Body force and Boussinesq source terms are not currently compatible.", CURRENT_FUNCTION);
    }
  }

  if (kindDensityModel == IncDensitymodel::VARIABLE) {
    if (kindFluidModel != INC_IDEAL_GAS && kindFluidModel != INC_IDEAL_GAS_POLY && kindFluidModel != FLUID_MIXTURE &&
        kindFluidModel != FLUID_FLAMELET && kindFluidModel != FLUID_CANTERA) {
      SU2_MPI::Error(
          "Variable density incompressible solver limited to ideal gases.\n Check the fluid model options (use "
          "INC_IDEAL_GAS, INC_IDEAL_GAS_POLY).",
          CURRENT_FUNCTION);
    }
  }

  /*--- Without an explicit INIT_OPTION_INC each fluid model keeps the density it used before the option existed. ---*/

  if (!OptionIsSet("INIT_OPTION_INC")) {
    if (kindFluidModel == FLUID_MIXTURE || kindFluidModel == FLUID_FLAMELET) {
      kindInitOptionInc = InitOptionInc::OPERATING_PRESSURE;
    } else {
      kindInitOptionInc = InitOptionInc::DENSITY_INIT;
    }
  } else if (kindFluidModel == CONSTANT_DENSITY && kindInitOptionInc == InitOptionInc::OPERATING_PRESSURE) {
    SU2_MPI::Error("CONSTANT_DENSITY fluid model can only be used with INIT_OPTION_INC= DENSITY_INIT.",
                   CURRENT_FUNCTION);
  }

  if (kindSolver != MainSolver::INC_EULER && kindSolver != MainSolver::INC_NAVIER_STOKES &&
      kindSolver != MainSolver::INC_RANS) {
    if ((kindFluidModel == CONSTANT_DENSITY) || (kindFluidModel == INC_IDEAL_GAS) ||
        (kindFluidModel == INC_IDEAL_GAS_POLY)) {
      SU2_MPI::Error(
          "Fluid model not compatible with compressible flows.\n CONSTANT_DENSITY/INC_IDEAL_GAS/INC_IDEAL_GAS_POLY are "
          "for incompressible only.",
          CURRENT_FUNCTION);
    }
  }

  if (kindSolver == MainSolver::INC_NAVIER_STOKES || kindSolver == MainSolver::INC_RANS) {
    if (kindViscosityModel == VISCOSITYMODEL::SUTHERLAND) {
      if ((kindFluidModel != INC_IDEAL_GAS) && (kindFluidModel != INC_IDEAL_GAS_POLY) &&
          (kindFluidModel != FLUID_MIXTURE)) {
        SU2_MPI::Error(
            "Sutherland's law only valid for ideal gases in incompressible flows.\n Must use "
            "VISCOSITY_MODEL=CONSTANT_VISCOSITY and set viscosity with\n MU_CONSTANT, or use DENSITY_MODEL= VARIABLE "
            "with FLUID_MODEL= INC_IDEAL_GAS or INC_IDEAL_GAS_POLY for VISCOSITY_MODEL=SUTHERLAND.\n NOTE: "
            "FREESTREAM_VISCOSITY is no longer used for incompressible flows!",
            CURRENT_FUNCTION);
      }
    }
  }

  /*--- Vorticity confinement feature currently not supported for incompressible or non-equilibrium model or
   * axisymmetric flows. ---*/

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS || kindSolver == MainSolver::NEMO_EULER ||
       kindSolver == MainSolver::NEMO_NAVIER_STOKES || axisymmetric) &&
      vorticityConfinement) {
    SU2_MPI::Error(
        "Vorticity confinement feature currently not supported for incompressible or non-equilibrium model or "
        "axisymmetric flows.",
        CURRENT_FUNCTION);
  }

  /*--- Actuator disk BEM method for propellers feature currently not supported for incompressible or non-equilibrium
   * model or axisymmetric flows. ---*/

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS || kindSolver == MainSolver::NEMO_EULER ||
       kindSolver == MainSolver::NEMO_NAVIER_STOKES || axisymmetric) &&
      actDiskDoubleSurface) {
    SU2_MPI::Error(
        "Actuator disk BEM method for propellers feature currently not supported for incompressible or non-equilibrium "
        "model or axisymmetric flows.",
        CURRENT_FUNCTION);
  }

  /*--- Check the coefficients for the polynomial models. ---*/

  if (kindSolver != MainSolver::INC_EULER && kindSolver != MainSolver::INC_NAVIER_STOKES &&
      kindSolver != MainSolver::INC_RANS) {
    if ((kindViscosityModel == VISCOSITYMODEL::POLYNOMIAL) ||
        (kindConductivityModel == CONDUCTIVITYMODEL::POLYNOMIAL) || (kindFluidModel == INC_IDEAL_GAS_POLY)) {
      SU2_MPI::Error("POLYNOMIAL_VISCOSITY and POLYNOMIAL_CONDUCTIVITY are for incompressible only currently.",
                     CURRENT_FUNCTION);
    }
  }

  /*--- Data-driven fluid model is currently only supported for compressible flow problems. ---*/
  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS) &&
      (kindFluidModel == DATADRIVEN_FLUID)) {
    SU2_MPI::Error("Data-driven fluid model can only be used for compressible flows.", CURRENT_FUNCTION);
  }

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS) &&
      (kindFluidModel == INC_IDEAL_GAS_POLY)) {
    su2double sum = 0.0;
    for (unsigned short iVar = 0; iVar < N_POLY_COEFFS; iVar++) {
      sum += GetCpPolyCoeff(iVar);
    }
    if ((N_POLY_COEFFS < 1) || (sum == 0.0))
      SU2_MPI::Error(string("CP_POLYCOEFFS not set for fluid model INC_IDEAL_GAS_POLY. \n"), CURRENT_FUNCTION);
  }

  if (((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
        kindSolver == MainSolver::INC_RANS)) &&
      (kindViscosityModel == VISCOSITYMODEL::POLYNOMIAL)) {
    su2double sum = 0.0;
    for (unsigned short iVar = 0; iVar < N_POLY_COEFFS; iVar++) {
      sum += GetMuPolyCoeff(iVar);
    }
    if ((N_POLY_COEFFS < 1) || (sum == 0.0))
      SU2_MPI::Error(string("MU_POLYCOEFFS not set for viscosity model POLYNOMIAL_VISCOSITY. \n"), CURRENT_FUNCTION);
  }

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS) &&
      (kindConductivityModel == CONDUCTIVITYMODEL::POLYNOMIAL)) {
    su2double sum = 0.0;
    for (unsigned short iVar = 0; iVar < N_POLY_COEFFS; iVar++) {
      sum += GetKtPolyCoeff(iVar);
    }
    if ((N_POLY_COEFFS < 1) || (sum == 0.0))
      SU2_MPI::Error(string("KT_POLYCOEFFS not set for conductivity model POLYNOMIAL_CONDUCTIVITY. \n"),
                     CURRENT_FUNCTION);
  }

  /*--- Incompressible solver currently limited to SI units. ---*/

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS) &&
      (systemMeasurements == US)) {
    SU2_MPI::Error("Must use SI units for incompressible solver.", CURRENT_FUNCTION);
  }

  /*--- Check that the non-dim type is valid. ---*/

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS)) {
    if ((refIncNonDim != INITIAL_VALUES) && (refIncNonDim != REFERENCE_VALUES) && (refIncNonDim != DIMENSIONAL)) {
      SU2_MPI::Error(
          "Incompressible non-dim. scheme invalid.\n Must use INITIAL_VALUES, REFERENCE_VALUES, or DIMENSIONAL.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Check that the incompressible inlets are correctly specified. ---*/

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS) &&
      (nMarkerInlet != 0)) {
    if (nMarkerInlet != nIncInlet) {
      SU2_MPI::Error(
          "Inlet types for incompressible problem improperly specified.\n Use INC_INLET_TYPE= VELOCITY_INLET or "
          "PRESSURE_INLET.\n Must list a type for each inlet marker, including duplicates, e.g.,\n INC_INLET_TYPE= "
          "VELOCITY_INLET VELOCITY_INLET PRESSURE_INLET",
          CURRENT_FUNCTION);
    }
    for (unsigned short iInlet = 0; iInlet < nIncInlet; iInlet++) {
      if ((kindIncInlet[iInlet] != InletType::VELOCITY_INLET) && (kindIncInlet[iInlet] != InletType::PRESSURE_INLET)) {
        SU2_MPI::Error("Undefined incompressible inlet type. VELOCITY_INLET or PRESSURE_INLET possible.",
                       CURRENT_FUNCTION);
      }
    }
  }

  /*--- Check that the incompressible inlets are correctly specified. ---*/

  if ((kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
       kindSolver == MainSolver::INC_RANS) &&
      (nMarkerOutlet != 0)) {
    if (nMarkerOutlet != nIncOutlet) {
      SU2_MPI::Error(
          "Outlet types for incompressible problem improperly specified.\n Use INC_OUTLET_TYPE= PRESSURE_OUTLET or "
          "MASS_FLOW_OUTLET.\n Must list a type for each inlet marker, including duplicates, e.g.,\n INC_OUTLET_TYPE= "
          "PRESSURE_OUTLET PRESSURE_OUTLET MASS_FLOW_OUTLET",
          CURRENT_FUNCTION);
    }
    for (unsigned short iInlet = 0; iInlet < nIncOutlet; iInlet++) {
      if ((kindIncOutlet[iInlet] != IncOutletType::PRESSURE_OUTLET) &&
          (kindIncOutlet[iInlet] != IncOutletType::MASS_FLOW_OUTLET)) {
        SU2_MPI::Error("Undefined incompressible outlet type. PRESSURE_OUTLET or MASS_FLOW_OUTLET possible.",
                       CURRENT_FUNCTION);
      }
    }
  }

  /*--- Assert that there are two markers being analyzed if the
   pressure drop objective function is selected. ---*/

  for (unsigned short iObj = 0; iObj < nObj; iObj++) {
    if ((kindObjFunc[iObj] == SURFACE_PRESSURE_DROP) && (nMarkerAnalyze < 2)) {
      SU2_MPI::Error(
          "Must list the first two markers for the pressure drop objective function.\n Expected format: "
          "MARKER_ANALYZE= (outlet_name, inlet_name, ...).",
          CURRENT_FUNCTION);
    }
  }

  /*--- Check feasibility for Streamwise Periodic flow ---*/
  if (kindStreamwisePeriodic != EnumStreamwisePeriodic::NONE) {
    if (kindRegime != EnumRegime::INCOMPRESSIBLE)
      SU2_MPI::Error("Streamwise Periodic Flow currently only implemented for incompressible flow.", CURRENT_FUNCTION);
    if (kindSolver == MainSolver::INC_EULER)
      SU2_MPI::Error("Streamwise Periodic Flow + Incompressible Euler: Not tested yet.", CURRENT_FUNCTION);
    if (nMarkerPerBound == 0)
      SU2_MPI::Error("A MARKER_PERIODIC pair has to be set with KIND_STREAMWISE_PERIODIC != NONE.", CURRENT_FUNCTION);
    if (energyEquation && streamwisePeriodicTemperature && nMarkerIsothermal != 0)
      SU2_MPI::Error(
          "No MARKER_ISOTHERMAL marker allowed with STREAMWISE_PERIODIC_TEMPERATURE= YES, only MARKER_HEATFLUX & "
          "MARKER_SYM.",
          CURRENT_FUNCTION);
    if (refIncNonDim != DIMENSIONAL)
      SU2_MPI::Error(
          "Streamwise Periodicity only works with \"INC_NONDIM= DIMENSIONAL\", the nondimensionalization with source "
          "terms doesn;t work in general.",
          CURRENT_FUNCTION);
    if (axisymmetric)
      SU2_MPI::Error("Streamwise Periodicity terms does not not have axisymmetric corrections.", CURRENT_FUNCTION);
    if (!energyEquation) streamwisePeriodicTemperature = false;
  } else {
    /*--- Safety measure ---*/
    streamwisePeriodicTemperature = false;
  }

  if (nRoughWall > 0) {
    /*--- Validate name of the markers. ---*/
    for (iMarker = 0; iMarker < nRoughWall; ++iMarker) {
      auto checkMarker = [&](unsigned short nMarker, const string* markerName) {
        for (auto jMarker = 0u; jMarker < nMarker; ++jMarker) {
          if (markerName[jMarker].compare(markerRoughWall[iMarker]) == 0) {
            return true;
          }
        }
        return false;
      };
      if (!checkMarker(nMarkerHeatFlux, markerHeatFlux) && !checkMarker(nMarkerIsothermal, markerIsothermal) &&
          !checkMarker(nMarkerHeatTransfer, markerHeatTransfer) &&
          !checkMarker(nMarkerCHTInterface, markerCHTInterface)) {
        SU2_MPI::Error("Marker " + markerRoughWall[iMarker] + " is not a viscous wall.", CURRENT_FUNCTION);
      }
    }
  }

  /*--- Handle default options for topology optimization ---*/

  if (topologyOptimization && topOptimNKernel == 0) {
    topOptimNKernel = 1;
    topOptimKernels = new EnumFilterKernel[1];
    topOptimKernels[0] = EnumFilterKernel::CONICAL_WEIGHT;
  }

  if (topOptimNKernel != 0) {
    /*--- Set default value of kernel parameters ---*/
    if (topOptimNKernelParams == 0) {
      topOptimNKernelParams = topOptimNKernel;
      topOptimKernelParams = new su2double[topOptimNKernel];
      for (unsigned short i = 0; i < topOptimNKernel; ++i) topOptimKernelParams[i] = 1.0;
    }
    /*--- Broadcast the only value provided ---*/
    else if (topOptimNKernelParams == 1 && topOptimNKernel > 1) {
      su2double tmp = topOptimKernelParams[0];
      delete[] topOptimKernelParams;
      topOptimNKernelParams = topOptimNKernel;
      topOptimKernelParams = new su2double[topOptimNKernel];
      for (unsigned short i = 0; i < topOptimNKernel; ++i) topOptimKernelParams[i] = tmp;
    }
    /*--- Numbers do not match ---*/
    else if (topOptimNKernelParams != topOptimNKernel) {
      SU2_MPI::Error("Different number of topology filter kernels and respective parameters.", CURRENT_FUNCTION);
    }

    /*--- Set default value of filter radius ---*/
    if (topOptimNRadius == 0) {
      topOptimNRadius = topOptimNKernel;
      topOptimFilterRadius = new su2double[topOptimNKernel];
      for (unsigned short i = 0; i < topOptimNKernel; ++i) topOptimFilterRadius[i] = 1.0e-6;
    }
    /*--- Broadcast the only value provided ---*/
    else if (topOptimNRadius == 1 && topOptimNKernel > 1) {
      su2double tmp = topOptimFilterRadius[0];
      delete[] topOptimFilterRadius;
      topOptimNRadius = topOptimNKernel;
      topOptimFilterRadius = new su2double[topOptimNKernel];
      for (unsigned short i = 0; i < topOptimNKernel; ++i) topOptimFilterRadius[i] = tmp;
    }
    /*--- Numbers do not match ---*/
    else if (topOptimNRadius != topOptimNKernel) {
      SU2_MPI::Error("Different number of topology filter kernels and respective radii.", CURRENT_FUNCTION);
    }
  }

  /*--- If we are executing SU2_DOT in surface file mode, then
   force the projected surface sensitivity file to be written. ---*/

  wrtProjectedSensitivity = false;
  if ((kindSU2 == Su2Component::SU2_DOT) && (designVariable[0] == SURFACE_FILE)) {
    wrtProjectedSensitivity = true;
  }

  /*--- Delay the output until exit for minimal communication mode. ---*/

  if (commLevel != COMM_FULL) {
    /*--- Disable the use of Comm_Level = NONE until we have properly
     implemented it. ---*/

    if (commLevel == COMM_NONE) SU2_MPI::Error("COMM_LEVEL = NONE not yet implemented.", CURRENT_FUNCTION);
  }

  /*--- Check the conductivity model. Deactivate the turbulent component
   if we are not running RANS. ---*/

  if ((kindSolver != MainSolver::RANS) && (kindSolver != MainSolver::ADJ_RANS) &&
      (kindSolver != MainSolver::DISC_ADJ_RANS) && (kindSolver != MainSolver::INC_RANS) &&
      (kindSolver != MainSolver::DISC_ADJ_INC_RANS)) {
    kindConductivityModelTurb = ConductivitymodelTurb::NONE;
  }

  /* Set a default for the size of the RECTANGLE / BOX grid sizes. */

  if (nMeshBoxSize == 0) {
    nMeshBoxSize = 3;
    meshBoxSize = new short[nMeshBoxSize];
    meshBoxSize[0] = 33;
    meshBoxSize[1] = 33;
    meshBoxSize[2] = 33;
  } else if (nMeshBoxSize != 3) {
    SU2_MPI::Error("MESH_BOX_SIZE specified without 3 values.\n", CURRENT_FUNCTION);
  }

  /* Force the lowest memory preconditioner when direct solvers are used. */

  auto isPastix = [](unsigned short valKindSolver) {
    return valKindSolver == PASTIX_LDLT || valKindSolver == PASTIX_LU;
  };

  if (isPastix(kindLinearSolver)) kindLinearSolverPrec = LU_SGS;
  if (isPastix(kindDiscAdjLinearSolver)) kindDiscAdjLinearPrec = LU_SGS;
  if (isPastix(kindDeformLinearSolver)) kindDeformLinearSolverPrec = LU_SGS;

  if (discreteAdjoint) {
#if !defined CODI_REVERSE_TYPE
    if (kindSU2 == Su2Component::SU2_CFD) {
      SU2_MPI::Error(
          "SU2_CFD: Config option MATH_PROBLEM= DISCRETE_ADJOINT requires AD support!\n"
          "Please use SU2_CFD_AD (configuration/compilation is done using the preconfigure.py script).",
          CURRENT_FUNCTION);
    }
#endif

    /*--- Use the same linear solver on the primal as the one used in the adjoint. ---*/
    kindLinearSolver = kindDiscAdjLinearSolver;
    kindLinearSolverPrec = kindDiscAdjLinearPrec;

    if (timeDomain) {
      restartFlow = false;

      if (unstAdjointIter - long(nTimeIter) < 0) {
        SU2_MPI::Error(
            "Invalid iteration number requested for unsteady adjoint.\n"
            "Make sure EXT_ITER is larger or equal than UNST_ADJOINT_ITER.",
            CURRENT_FUNCTION);
      }

      /*--- If the averaging interval is not set, we average over all time-steps ---*/

      if (iterAvgObjective == 0.0) {
        iterAvgObjective = nTimeIter;
      }
    }

    /*--- Note that this is deliberately done at the end of this routine! ---*/
    switch (kindSolver) {
      case MainSolver::EULER:
        kindSolver = MainSolver::DISC_ADJ_EULER;
        break;
      case MainSolver::RANS:
        kindSolver = MainSolver::DISC_ADJ_RANS;
        break;
      case MainSolver::NAVIER_STOKES:
        kindSolver = MainSolver::DISC_ADJ_NAVIER_STOKES;
        break;
      case MainSolver::INC_EULER:
        kindSolver = MainSolver::DISC_ADJ_INC_EULER;
        break;
      case MainSolver::INC_RANS:
        kindSolver = MainSolver::DISC_ADJ_INC_RANS;
        break;
      case MainSolver::INC_NAVIER_STOKES:
        kindSolver = MainSolver::DISC_ADJ_INC_NAVIER_STOKES;
        break;
      case MainSolver::FEM_EULER:
        kindSolver = MainSolver::DISC_ADJ_FEM_EULER;
        break;
      case MainSolver::FEM_RANS:
        kindSolver = MainSolver::DISC_ADJ_FEM_RANS;
        break;
      case MainSolver::FEM_NAVIER_STOKES:
        kindSolver = MainSolver::DISC_ADJ_FEM_NS;
        break;
      case MainSolver::FEM_ELASTICITY:
        kindSolver = MainSolver::DISC_ADJ_FEM;
        break;
      case MainSolver::HEAT_EQUATION:
        kindSolver = MainSolver::DISC_ADJ_HEAT;
        break;
      default:
        break;
    }
  }

  /* 2nd-order MUSCL is not possible for the continuous adjoint
   turbulence model. */

  if (musclAdjTurb) {
    SU2_MPI::Error("MUSCL_ADJTURB= YES not currently supported.\nPlease select MUSCL_ADJTURB= NO (first-order).",
                   CURRENT_FUNCTION);
  }

  /* Check MUSCL blending coefficients. */
  if (musclFlow && (musclKappaFlow < -1.0 || musclKappaFlow > 1.0)) {
    SU2_MPI::Error("MUSCL_KAPPA_FLOW should be in range [-1.0, 1.0].", CURRENT_FUNCTION);
  }
  if (musclTurb && (musclKappaTurb < -1.0 || musclKappaTurb > 1.0)) {
    SU2_MPI::Error("MUSCL_KAPPA_TURB should be in range [-1.0, 1.0].", CURRENT_FUNCTION);
  }
  if (musclHeat && (musclKappaHeat < -1.0 || musclKappaHeat > 1.0)) {
    SU2_MPI::Error("MUSCL_KAPPA_HEAT should be in range [-1.0, 1.0].", CURRENT_FUNCTION);
  }
  if (musclAdjFlow && (musclKappaAdjFlow < -1.0 || musclKappaAdjFlow > 1.0)) {
    SU2_MPI::Error("MUSCL_KAPPA_ADJFLOW should be in range [-1.0, 1.0].", CURRENT_FUNCTION);
  }
  if (musclSpecies && (musclKappaSpecies < -1.0 || musclKappaSpecies > 1.0)) {
    SU2_MPI::Error("MUSCL_KAPPA_SPECIES should be in range [-1.0, 1.0].", CURRENT_FUNCTION);
  }

  /* Check for whether we need a second gradient method to calculate
   gradients for uwpind reconstruction. Set additional booleans to
   minimize overhead as appropriate. */

  if (musclFlow || musclTurb || musclSpecies || musclHeat || musclAdjFlow) {
    reconstructionGradientRequired = true;

    if ((kindGradientMethodRecon == NO_GRADIENT) || (kindGradientMethodRecon == kindGradientMethod)) {
      /* The default behavior if no reconstruction gradient is specified
       is to use the same gradient as needed for the viscous/source terms
       without recomputation. If they are using the same method, then
       we also want to avoid recomputation. */

      reconstructionGradientRequired = false;
      kindGradientMethodRecon = kindGradientMethod;
    }

  } else {
    reconstructionGradientRequired = false;
  }

  if (reconstructionGradientRequired && GetFluidProblem() && kindConvNumSchemeFlow == SPACE_CENTERED)
    SU2_MPI::Error("For centered schemes the option NUM_METHOD_GRAD_RECON should not be set.", CURRENT_FUNCTION);

  /* Simpler boolean to control allocation of least-squares memory. */

  leastSquaresRequired = false;
  if ((kindGradientMethodRecon == LEAST_SQUARES) || (kindGradientMethodRecon == WEIGHTED_LEAST_SQUARES) ||
      (kindGradientMethod == LEAST_SQUARES) || (kindGradientMethod == WEIGHTED_LEAST_SQUARES)) {
    leastSquaresRequired = true;
  }

  if (kindGradientMethod == LEAST_SQUARES) {
    SU2_MPI::Error(string("LEAST_SQUARES gradient method not allowed for viscous / source terms.\n") +
                       string("Please select either WEIGHTED_LEAST_SQUARES or GREEN_GAUSS."),
                   CURRENT_FUNCTION);
  }

  /* Protect against using CFL adaption for non-flow or certain
   unsteady flow problems. */

  if (cflAdapt && !GetFluidProblem()) {
    SU2_MPI::Error(string("CFL adaption only available for finite-volume fluid solvers.\n") +
                       string("Please select CFL_ADAPT = NO."),
                   CURRENT_FUNCTION);
  }

  if (cflAdapt && (timeMarching == TimeMarching::TIME_STEPPING)) {
    SU2_MPI::Error(
        string("CFL adaption not available for TIME_STEPPING integration.\n") + string("Please select CFL_ADAPT = NO."),
        CURRENT_FUNCTION);
  }

  /* Protect against using incorrect CFL adaption parameters. */

  if (cflAdapt && (cflAdaptParam[0] > 1.0)) {
    SU2_MPI::Error(string("CFL adaption factor down should be less than 1.0."), CURRENT_FUNCTION);
  }

  if (cflAdapt && (cflAdaptParam[1] < 1.0)) {
    SU2_MPI::Error(string("CFL adaption factor up should be greater than 1.0."), CURRENT_FUNCTION);
  }

  if (cflAdapt && (cflAdaptParam[2] > cflAdaptParam[3])) {
    SU2_MPI::Error(string("CFL adaption minimum CFL is larger than the maximum CFL."), CURRENT_FUNCTION);
  }

  /*--- 0 in the config file means "disable" which can be done using a very large group. ---*/
  if (edgeColorGroupSize == 0) edgeColorGroupSize = 1 << 30;

  /*--- Specifying a deforming surface requires a mesh deformation solver. ---*/
  if (GetSurfaceMovement(DEFORMING)) deformMesh = true;

  monoatomic = GetGasModel() == "ARGON";

  /*--- Set number of Turbulence Variables. ---*/
  switch (TurbModelFamily(kindTurbModel)) {
    case TurbFamily::NONE:
      nTurbVar = 0;
      break;
    case TurbFamily::SA:
      nTurbVar = 1;
      break;
    case TurbFamily::KW:
      nTurbVar = 2;
      break;
  }
  /*--- Check whether the number of entries of the MARKER_INLET_TURBULENT equals the number of turbulent properties
       used for the respective turbulent model. nTurb_Properties must be equal to 1 or 2 depending on whether SA or
       SST model are used.--- */
  if (markerInletTurb != nullptr && kindTurbModel == TurbModel::SST && nTurbProperties != 2)
    SU2_MPI::Error(
        "The use of MARKER_INLET_TURBULENT requires the number of entries when SST Model is used \n"
        "to be equal to 2 : Turbulent intensity and ratio turbulent to laminar viscosity",
        CURRENT_FUNCTION);
  if (markerInletTurb != nullptr && kindTurbModel == TurbModel::SA && nTurbProperties != 1)
    SU2_MPI::Error(
        "The use of MARKER_INLET_TURBULENT requires the number of entries when SA Model is used \n"
        "to be equal to 1 : ratio turbulent to laminar viscosity",
        CURRENT_FUNCTION);

  /*--- Checks for additional species transport. ---*/
  if ((kindSpeciesModel == SpeciesModel::SPECIES_TRANSPORT) || (kindSpeciesModel == SpeciesModel::FLAMELET)) {
    if (kindSolver != MainSolver::INC_NAVIER_STOKES && kindSolver != MainSolver::INC_RANS &&
        kindSolver != MainSolver::DISC_ADJ_INC_NAVIER_STOKES && kindSolver != MainSolver::DISC_ADJ_INC_RANS &&
        kindSolver != MainSolver::NAVIER_STOKES && kindSolver != MainSolver::RANS &&
        kindSolver != MainSolver::DISC_ADJ_NAVIER_STOKES && kindSolver != MainSolver::DISC_ADJ_RANS &&
        kindSolver != MainSolver::MULTIPHYSICS)
      SU2_MPI::Error("Species transport currently only available for compressible and incompressible flow.",
                     CURRENT_FUNCTION);

    /*--- The dual-time density history is recomputed via the fluid model, which needs the species
          solution; the species solver only exists on the finest grid. ---*/
    if ((kindRegime == EnumRegime::INCOMPRESSIBLE) && (kindDensityModel != IncDensitymodel::CONSTANT) &&
        (timeMarching == TimeMarching::DT_STEPPING_1ST || timeMarching == TimeMarching::DT_STEPPING_2ND) &&
        (nMGLevels > 0))
      SU2_MPI::Error("Dual-time stepping with species-dependent variable density does not support MGLEVEL > 0.",
                     CURRENT_FUNCTION);

    /*--- Species specific OF currently can only handle one entry in Marker_Analyze. ---*/
    for (unsigned short iObj = 0; iObj < nObj; iObj++) {
      if ((kindObjFunc[iObj] == SURFACE_SPECIES_0 || kindObjFunc[iObj] == SURFACE_SPECIES_VARIANCE) &&
          nMarkerAnalyze > 1) {
        SU2_MPI::Error(
            "SURFACE_SPECIES_0 and SURFACE_SPECIES_VARIANCE currently can only handle one entry to MARKER_ANALYZE.",
            CURRENT_FUNCTION);
      }
    }

    if (kindTimeIntSchemeSpecies != EULER_IMPLICIT && kindTimeIntSchemeSpecies != EULER_EXPLICIT) {
      SU2_MPI::Error(
          "Only TIME_DISCRE_TURB = EULER_IMPLICIT, EULER_EXPLICIT have been implemented in the scalar solver.",
          CURRENT_FUNCTION);
    }

    /*--- If Species clipping is on, make sure bounds are given by the user. ---*/
    if (speciesClipping)
      if (!(OptionIsSet("SPECIES_CLIPPING_MIN") && OptionIsSet("SPECIES_CLIPPING_MAX")))
        SU2_MPI::Error(
            "SPECIES_CLIPPING= YES requires the options SPECIES_CLIPPING_MIN/MAX to set the clipping values.",
            CURRENT_FUNCTION);

    /*--- Make sure a Diffusivity has been set for Constant Diffusivity. ---*/
    if (kindDiffusivityModel == DIFFUSIVITYMODEL::CONSTANT_DIFFUSIVITY && !(OptionIsSet("DIFFUSIVITY_CONSTANT")))
      SU2_MPI::Error("A DIFFUSIVITY_CONSTANT=<value> has to be set with DIFFUSIVITY_MODEL= CONSTANT_DIFFUSIVITY.",
                     CURRENT_FUNCTION);

    /*--- Check whether the number of entries of the constant Lewis number equals the number of transported scalar
       equations solved. nConstant_Lewis_Number is used because it is required for the diffusivity fluid mixing
       models--- */
    if (kindDiffusivityModel == DIFFUSIVITYMODEL::CONSTANT_LEWIS && nConstantLewisNumber != nSpeciesInit + 1)
      SU2_MPI::Error(
          "The use of CONSTANT_LEWIS requires the number of entries for CONSTANT_LEWIS_NUMBER ,\n"
          "to be equal to the number of entries of SPECIES_INIT +1",
          CURRENT_FUNCTION);

    /*--- Helper function that checks scalar variable bounds. ---*/
    auto checkScalarBounds = [&](su2double scalar, const string& name, su2double lowerBound, su2double upperBound) {
      if (scalar < lowerBound || scalar > upperBound)
        cout << "Value: " << scalar << " for " << name << " is out of bounds [" << lowerBound << "," << upperBound
             << "]." << endl;
    };

    /*--- Some options have to provide as many entries as there are additional species equations. ---*/
    /*--- Fill a vector with the entires and then check if each element is equal to the first one. ---*/
    std::vector<unsigned short> nSpeciesOptions;
    nSpeciesOptions.push_back(nSpeciesInit);
    if (speciesClipping) nSpeciesOptions.insert(nSpeciesOptions.end(), {nSpeciesClippingMin, nSpeciesClippingMax});
    if (nMarkerInletSpecies > 0) nSpeciesOptions.push_back(nSpeciesPerInlet);
    if (nMarkerWallSpecies > 0) nSpeciesOptions.push_back(nSpeciesPerWall);
    // Add more options for size check here.

    /*--- nSpecies_Init is the master, but it simply checks for consistency. ---*/
    for (auto elem : nSpeciesOptions)
      if (nSpeciesOptions[0] != elem)
        SU2_MPI::Error("Make sure all species inputs have the same size.", CURRENT_FUNCTION);

    /*--- Once consistency is checked set the var that is used throughout the code. ---*/
    nSpecies = nSpeciesInit;

    if (nSpecies > MAX_TRANSPORTED_SPECIES) {
      SU2_MPI::Error(
          "The species model supports at most " + to_string(MAX_TRANSPORTED_SPECIES) +
              " transported species equations (the number of SPECIES_INIT entries, one less than the species of a\n"
              "mixture), but " +
              to_string(nSpecies) +
              " were given.\n"
              "To run more species, increase MAX_TRANSPORTED_SPECIES in Common/include/option_structure.hpp and\n"
              "recompile. If the compiler then reports a failed static_assert, raise the limit it names as well\n"
              "(for example MAXNVAR of CSysMatrix in Common/include/linear_algebra/CSysMatrix.hpp).",
          CURRENT_FUNCTION);
    }

    /*--- Check whether some variables (or their sums) are in physical bounds. [0,1] for species related quantities.
     * ---*/
    /*--- Note, only for species transport, not for flamelet model ---*/
    if (kindSpeciesModel == SpeciesModel::SPECIES_TRANSPORT) {
      su2double speciesInitSum = 0.0;
      for (unsigned short iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        checkScalarBounds(speciesInit[iSpecies], "SPECIES_INIT individual", 0.0, 1.0);
        speciesInitSum += speciesInit[iSpecies];
      }
      checkScalarBounds(speciesInitSum, "SPECIES_INIT sum", 0.0, 1.0);

      for (iMarker = 0; iMarker < nMarkerInletSpecies; iMarker++) {
        su2double inletSpeciesValSum = 0.0;
        for (unsigned short iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
          checkScalarBounds(inletSpeciesVal[iMarker][iSpecies], "MARKER_INLET_SPECIES individual", 0.0, 1.0);
          inletSpeciesValSum += inletSpeciesVal[iMarker][iSpecies];
        }
        checkScalarBounds(inletSpeciesValSum, "MARKER_INLET_SPECIES sum", 0.0, 1.0);
      }
    }

  }  // species transport checks

  /*--- Define some variables for flamelet model. ---*/
  if (kindSpeciesModel == SpeciesModel::FLAMELET) {
    /*--- The controlling variables are progress variable, total enthalpy, and optionally mixture fraction ---*/
    if (flameletParsedOptions.nControlVars != (nSpecies - flameletParsedOptions.nUserScalars))
      SU2_MPI::Error("Number of initial species incompatible with number of controlling variables and user scalars.",
                     CURRENT_FUNCTION);
    /*--- We can have additional user defined transported scalars ---*/
    flameletParsedOptions.nScalars = flameletParsedOptions.nControlVars + flameletParsedOptions.nUserScalars;

    /*--- Check that spark ignition has required parameters defined ---*/
    if (flameletParsedOptions.ignitionMethod == FlameletInitType::SPARK) {
      /*--- Check if SPARK_INIT was explicitly set in config file ---*/
      if (!OptionIsSet("SPARK_INIT")) {
        SU2_MPI::Error("FLAME_INIT_METHOD= SPARK requires SPARK_INIT to be defined in the config file.",
                       CURRENT_FUNCTION);
      }
      /*--- Check if SPARK_REACTION_RATES was explicitly set in config file ---*/
      if (!OptionIsSet("SPARK_REACTION_RATES")) {
        SU2_MPI::Error("FLAME_INIT_METHOD= SPARK requires SPARK_REACTION_RATES to be defined in the config file.",
                       CURRENT_FUNCTION);
      }
      if (flameletParsedOptions.nspark < flameletParsedOptions.nScalars) {
        SU2_MPI::Error("SPARK_REACTION_RATES must have at least " + to_string(flameletParsedOptions.nScalars) +
                           " values (one for each scalar variable), but only " +
                           to_string(flameletParsedOptions.nspark) + " were provided.",
                       CURRENT_FUNCTION);
      }
    }
    /*--- Check if flame ignition temperature is valid ---*/
    if (flameletParsedOptions.flameTIgnition <= incTemperatureInit) {
      SU2_MPI::Error("Flame ignition temperature must be higher than the initial temperature of the flow field.",
                     CURRENT_FUNCTION);
    }
  }
}

void CConfig::SetMarkers(Su2Component software) {
  unsigned short iMarkerAll, iMarkerCfgFile, iMarkerEuler, iMarkerCustom, iMarkerFarField, iMarkerSymWall,
      iMarkerPerBound, iMarkerNearFieldBound, iMarkerFluidInterfaceBound, iMarkerInlet, iMarkerRiemann, iMarkerGiles,
      iMarkerOutlet, iMarkerSmoluchowskiMaxwell, iMarkerIsothermal, iMarkerHeatFlux, iMarkerHeatTansfer,
      iMarkerEngineInflow, iMarkerEngineExhaust, iMarkerDamper, iMarkerDisplacement, iMarkerLoad, iMarkerInternal,
      iMarkerMonitoring, iMarkerDesigning, iMarkerGeoEval, iMarkerPlotting, iMarkerAnalyze, iMarkerDV, iMarkerMoving,
      iMarkerSobolevBC, iMarkerPyCustom, iMarkerSupersonicInlet, iMarkerSupersonicOutlet, iMarkerClamped,
      iMarkerZoneInterface, iMarkerCHTInterface, iMarkerLoadDir, iMarkerDispDir, iMarkerFluidLoad, iMarkerDeformMesh,
      iMarkerDeformMeshSymPlane, iMarkerDeformMeshInternal, iMarkerActDiskInlet, iMarkerActDiskOutlet,
      iMarkerTurbomachinery, iMarkerMixingPlaneInterface;

  int size = SINGLE_NODE;
  SU2_MPI::CommSize(SU2_MPI::GetComm(), &size);

  /*--- Compute the total number of markers in the config file ---*/
  nMarkerCfgFile = nMarkerEuler + nMarkerFarField + nMarkerSymWall + nMarkerPerBound + nMarkerNearFieldBound +
                   nMarkerFluidInterfaceBound + nMarkerCHTInterface + nMarkerInlet + nMarkerRiemann +
                   nMarkerSmoluchowskiMaxwell + nMarkerGiles + nMarkerOutlet + nMarkerIsothermal + nMarkerHeatFlux +
                   nMarkerHeatTransfer + nMarkerEngineInflow + nMarkerEngineExhaust + nMarkerInternal +
                   nMarkerSupersonicInlet + nMarkerSupersonicOutlet + nMarkerDisplacement + nMarkerLoad +
                   nMarkerCustom + nMarkerDamper + nMarkerFluidLoad + nMarkerClamped + nMarkerLoadDir + nMarkerDispDir +
                   nMarkerActDiskInlet + nMarkerActDiskOutlet + nMarkerActDiskBemInletCG + nMarkerActDiskBemOutletCG +
                   nMarkerZoneInterface;

  /*--- Add the possible send/receive domains ---*/

  nMarkerMax = nMarkerCfgFile + OVERHEAD * size;

  /*--- Basic dimensionalization of the markers (worst scenario) ---*/

  nMarkerAll = nMarkerMax;

  /*--- Allocate the memory (markers in each domain) ---*/

  markerAllTagBound = new string[nMarkerAll];                 // Store the tag that correspond with each marker.
  markerAllSendRecv = new short[nMarkerAll]();                // +#domain (send), -#domain (receive).
  markerAllKindBC = new unsigned short[nMarkerAll]();         // Store the kind of boundary condition.
  markerAllMonitoring = new unsigned short[nMarkerAll]();     // Store whether the boundary should be monitored.
  markerAllDesigning = new unsigned short[nMarkerAll]();      // Store whether the boundary should be designed.
  markerAllPlotting = new unsigned short[nMarkerAll]();       // Store whether the boundary should be plotted.
  markerAllAnalyze = new unsigned short[nMarkerAll]();        // Store whether the boundary should be plotted.
  markerAllZoneInterface = new unsigned short[nMarkerAll]();  // Store whether the boundary is in the FSI interface.
  markerAllGeoEval = new unsigned short[nMarkerAll]();  // Store whether the boundary should be geometry evaluation.
  markerAllDV = new unsigned short[nMarkerAll]();  // Store whether the boundary should be affected by design variables.
  markerAllMoving = new unsigned short[nMarkerAll]();      // Store whether the boundary should be in motion.
  markerAllDeformMesh = new unsigned short[nMarkerAll]();  // Store whether the boundary is deformable.
  markerAllDeformMeshSymPlane =
      new unsigned short[nMarkerAll]();  // Store wheter the boundary will follow the deformation
  markerAllDeformMeshInternal =
      new unsigned short[nMarkerAll]();                   // Store wheter the boundary will follow the deformation
  markerAllFluidLoad = new unsigned short[nMarkerAll]();  // Store whether the boundary computes/applies fluid loads.
  markerAllPyCustom = new unsigned short[nMarkerAll]();   // Store whether the boundary is Python customizable.
  markerAllPerBound = new short[nMarkerAll]();            // Store whether the boundary belongs to a periodic boundary.
  markerAllTurbomachinery =
      new unsigned short[nMarkerAll]();  // Store whether the boundary is in needed for Turbomachinery computations.
  markerAllTurbomachineryFlag =
      new unsigned short[nMarkerAll]();  // Store whether the boundary has a flag for Turbomachinery computations.
  markerAllMixingPlaneInterface =
      new unsigned short[nMarkerAll]();               // Store whether the boundary has a in the MixingPlane interface.
  markerAllGiles = new unsigned short[nMarkerAll]();  // Store whether the boundary has is a Giles boundary.
  markerAllSobolevBC =
      new unsigned short[nMarkerAll]();  // Store wether the boundary should apply to the gradient smoothing.

  for (iMarkerAll = 0; iMarkerAll < nMarkerAll; iMarkerAll++) {
    markerAllTagBound[iMarkerAll] = "SEND_RECEIVE";
  }

  /*--- Allocate the memory (markers in the config file) ---*/

  markerCfgFileTagBound = new string[nMarkerCfgFile];
  markerCfgFileKindBC = new unsigned short[nMarkerCfgFile]();
  markerCfgFileMonitoring = new unsigned short[nMarkerCfgFile]();
  markerCfgFileDesigning = new unsigned short[nMarkerCfgFile]();
  markerCfgFilePlotting = new unsigned short[nMarkerCfgFile]();
  markerCfgFileAnalyze = new unsigned short[nMarkerCfgFile]();
  markerCfgFileGeoEval = new unsigned short[nMarkerCfgFile]();
  markerCfgFileZoneInterface = new unsigned short[nMarkerCfgFile]();
  markerCfgFileDV = new unsigned short[nMarkerCfgFile]();
  markerCfgFileMoving = new unsigned short[nMarkerCfgFile]();
  markerCfgFileDeformMesh = new unsigned short[nMarkerCfgFile]();
  markerCfgFileDeformMeshSymPlane = new unsigned short[nMarkerCfgFile]();
  markerCfgFileDeformMeshInternal = new unsigned short[nMarkerCfgFile]();
  markerCfgFileFluidLoad = new unsigned short[nMarkerCfgFile]();
  markerCfgFilePerBound = new unsigned short[nMarkerCfgFile]();
  markerCfgFileTurbomachinery = new unsigned short[nMarkerCfgFile]();
  markerCfgFileTurbomachineryFlag = new unsigned short[nMarkerCfgFile]();
  markerCfgFileMixingPlaneInterface = new unsigned short[nMarkerCfgFile]();
  markerCfgFileGiles = new unsigned short[nMarkerCfgFile]();
  markerCfgFilePyCustom = new unsigned short[nMarkerCfgFile]();
  markerCfgFileSobolevBC = new unsigned short[nMarkerCfgFile]();

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileTagBound[iMarkerCfgFile] = "SEND_RECEIVE";
  }

  /*--- Allocate memory to store surface information (Analyze BC) ---*/

  surfaceMassFlow = new su2double[nMarkerAnalyze]();
  surfaceMach = new su2double[nMarkerAnalyze]();
  surfaceTemperature = new su2double[nMarkerAnalyze]();
  surfacePressure = new su2double[nMarkerAnalyze]();
  surfaceDensity = new su2double[nMarkerAnalyze]();
  surfaceEnthalpy = new su2double[nMarkerAnalyze]();
  surfaceNormalVelocity = new su2double[nMarkerAnalyze]();
  surfaceUniformity = new su2double[nMarkerAnalyze]();
  surfaceSecondaryStrength = new su2double[nMarkerAnalyze]();
  surfaceSecondOverUniform = new su2double[nMarkerAnalyze]();
  surfaceMomentumDistortion = new su2double[nMarkerAnalyze]();
  surfaceTotalTemperature = new su2double[nMarkerAnalyze]();
  surfaceTotalPressure = new su2double[nMarkerAnalyze]();
  surfacePressureDrop = new su2double[nMarkerAnalyze]();
  surfaceSpecies0 = new su2double[nMarkerAnalyze]();
  surfaceSpeciesVariance = new su2double[nMarkerAnalyze]();
  surfaceDC60 = new su2double[nMarkerAnalyze]();
  surfaceIDC = new su2double[nMarkerAnalyze]();
  surfaceIDCMach = new su2double[nMarkerAnalyze]();
  surfaceIDR = new su2double[nMarkerAnalyze]();

  /*--- Populate the marker information in the config file (all domains) ---*/

  iMarkerCfgFile = 0;
  for (iMarkerEuler = 0; iMarkerEuler < nMarkerEuler; iMarkerEuler++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerEuler[iMarkerEuler];
    markerCfgFileKindBC[iMarkerCfgFile] = EULER_WALL;
    iMarkerCfgFile++;
  }

  for (iMarkerFarField = 0; iMarkerFarField < nMarkerFarField; iMarkerFarField++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerFarField[iMarkerFarField];
    markerCfgFileKindBC[iMarkerCfgFile] = FAR_FIELD;
    iMarkerCfgFile++;
  }

  for (iMarkerSymWall = 0; iMarkerSymWall < nMarkerSymWall; iMarkerSymWall++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerSymWall[iMarkerSymWall];
    markerCfgFileKindBC[iMarkerCfgFile] = SYMMETRY_PLANE;
    iMarkerCfgFile++;
  }

  for (iMarkerPerBound = 0; iMarkerPerBound < nMarkerPerBound; iMarkerPerBound++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerPerBound[iMarkerPerBound];
    markerCfgFileKindBC[iMarkerCfgFile] = PERIODIC_BOUNDARY;
    markerCfgFilePerBound[iMarkerCfgFile] = iMarkerPerBound + 1;
    iMarkerCfgFile++;
  }

  actDiskDeltaPress = new su2double[nMarkerActDiskInlet]();
  actDiskDeltaTemp = new su2double[nMarkerActDiskInlet]();
  actDiskTotalPressRatio = new su2double[nMarkerActDiskInlet]();
  actDiskTotalTempRatio = new su2double[nMarkerActDiskInlet]();
  actDiskStaticPressRatio = new su2double[nMarkerActDiskInlet]();
  actDiskStaticTempRatio = new su2double[nMarkerActDiskInlet]();
  actDiskPower = new su2double[nMarkerActDiskInlet]();
  actDiskMassFlow = new su2double[nMarkerActDiskInlet]();
  actDiskMach = new su2double[nMarkerActDiskInlet]();
  actDiskForce = new su2double[nMarkerActDiskInlet]();
  actDiskNetThrust = new su2double[nMarkerActDiskInlet]();
  actDiskBCThrust = new su2double[nMarkerActDiskInlet]();
  actDiskBCThrustOld = new su2double[nMarkerActDiskInlet]();
  actDiskGrossThrust = new su2double[nMarkerActDiskInlet]();
  actDiskArea = new su2double[nMarkerActDiskInlet]();
  actDiskReverseMassFlow = new su2double[nMarkerActDiskInlet]();

  actDiskInletMassFlow = new su2double[nMarkerActDiskInlet]();
  actDiskInletTemperature = new su2double[nMarkerActDiskInlet]();
  actDiskInletTotalTemperature = new su2double[nMarkerActDiskInlet]();
  actDiskInletPressure = new su2double[nMarkerActDiskInlet]();
  actDiskInletTotalPressure = new su2double[nMarkerActDiskInlet]();
  actDiskInletRamDrag = new su2double[nMarkerActDiskInlet]();
  actDiskInletForce = new su2double[nMarkerActDiskInlet]();
  actDiskInletPower = new su2double[nMarkerActDiskInlet]();

  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerActDiskInlet[iMarkerActDiskInlet];
    markerCfgFileKindBC[iMarkerCfgFile] = ACTDISK_INLET;
    iMarkerCfgFile++;
  }

  actDiskOutletMassFlow = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletTemperature = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletTotalTemperature = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletPressure = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletTotalPressure = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletGrossThrust = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletForce = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletPower = new su2double[nMarkerActDiskOutlet]();

  actDiskOutletThrustBEM = new su2double[nMarkerActDiskOutlet]();
  actDiskOutletTorqueBEM = new su2double[nMarkerActDiskOutlet]();

  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerActDiskOutlet[iMarkerActDiskOutlet];
    markerCfgFileKindBC[iMarkerCfgFile] = ACTDISK_OUTLET;
    iMarkerCfgFile++;
  }

  outletMassFlow = new su2double[nMarkerOutlet]();
  outletDensity = new su2double[nMarkerOutlet]();
  outletArea = new su2double[nMarkerOutlet]();

  for (iMarkerNearFieldBound = 0; iMarkerNearFieldBound < nMarkerNearFieldBound; iMarkerNearFieldBound++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerNearFieldBound[iMarkerNearFieldBound];
    markerCfgFileKindBC[iMarkerCfgFile] = NEARFIELD_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerFluidInterfaceBound = 0; iMarkerFluidInterfaceBound < nMarkerFluidInterfaceBound;
       iMarkerFluidInterfaceBound++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerFluidInterfaceBound[iMarkerFluidInterfaceBound];
    markerCfgFileKindBC[iMarkerCfgFile] = BcType::FLUID_INTERFACE;
    iMarkerCfgFile++;
  }

  for (iMarkerCHTInterface = 0; iMarkerCHTInterface < nMarkerCHTInterface; iMarkerCHTInterface++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerCHTInterface[iMarkerCHTInterface];
    markerCfgFileKindBC[iMarkerCfgFile] = CHT_WALL_INTERFACE;
    iMarkerCfgFile++;
  }

  for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerInlet[iMarkerInlet];
    markerCfgFileKindBC[iMarkerCfgFile] = INLET_FLOW;
    iMarkerCfgFile++;
  }

  for (iMarkerRiemann = 0; iMarkerRiemann < nMarkerRiemann; iMarkerRiemann++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerRiemann[iMarkerRiemann];
    markerCfgFileKindBC[iMarkerCfgFile] = RIEMANN_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerGiles[iMarkerGiles];
    markerCfgFileKindBC[iMarkerCfgFile] = GILES_BOUNDARY;
    iMarkerCfgFile++;
  }

  enginePower = new su2double[nMarkerEngineInflow]();
  engineMach = new su2double[nMarkerEngineInflow]();
  engineForce = new su2double[nMarkerEngineInflow]();
  engineNetThrust = new su2double[nMarkerEngineInflow]();
  engineGrossThrust = new su2double[nMarkerEngineInflow]();
  engineArea = new su2double[nMarkerEngineInflow]();

  inflowMach = new su2double[nMarkerEngineInflow]();
  inflowPressure = new su2double[nMarkerEngineInflow]();
  inflowMassFlow = new su2double[nMarkerEngineInflow]();
  inflowReverseMassFlow = new su2double[nMarkerEngineInflow]();
  inflowTotalPressure = new su2double[nMarkerEngineInflow]();
  inflowTemperature = new su2double[nMarkerEngineInflow]();
  inflowTotalTemperature = new su2double[nMarkerEngineInflow]();
  inflowRamDrag = new su2double[nMarkerEngineInflow]();
  inflowForce = new su2double[nMarkerEngineInflow]();
  inflowPower = new su2double[nMarkerEngineInflow]();

  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerEngineInflow[iMarkerEngineInflow];
    markerCfgFileKindBC[iMarkerCfgFile] = ENGINE_INFLOW;
    iMarkerCfgFile++;
  }

  exhaustPressure = new su2double[nMarkerEngineExhaust]();
  exhaustTemperature = new su2double[nMarkerEngineExhaust]();
  exhaustMassFlow = new su2double[nMarkerEngineExhaust]();
  exhaustTotalPressure = new su2double[nMarkerEngineExhaust]();
  exhaustTotalTemperature = new su2double[nMarkerEngineExhaust]();
  exhaustGrossThrust = new su2double[nMarkerEngineExhaust]();
  exhaustForce = new su2double[nMarkerEngineExhaust]();
  exhaustPower = new su2double[nMarkerEngineExhaust]();

  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerEngineExhaust[iMarkerEngineExhaust];
    markerCfgFileKindBC[iMarkerCfgFile] = ENGINE_EXHAUST;
    iMarkerCfgFile++;
  }

  for (iMarkerSupersonicInlet = 0; iMarkerSupersonicInlet < nMarkerSupersonicInlet; iMarkerSupersonicInlet++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerSupersonicInlet[iMarkerSupersonicInlet];
    markerCfgFileKindBC[iMarkerCfgFile] = SUPERSONIC_INLET;
    iMarkerCfgFile++;
  }

  for (iMarkerSupersonicOutlet = 0; iMarkerSupersonicOutlet < nMarkerSupersonicOutlet; iMarkerSupersonicOutlet++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerSupersonicOutlet[iMarkerSupersonicOutlet];
    markerCfgFileKindBC[iMarkerCfgFile] = SUPERSONIC_OUTLET;
    iMarkerCfgFile++;
  }

  for (iMarkerInternal = 0; iMarkerInternal < nMarkerInternal; iMarkerInternal++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerInternal[iMarkerInternal];
    markerCfgFileKindBC[iMarkerCfgFile] = INTERNAL_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerCustom = 0; iMarkerCustom < nMarkerCustom; iMarkerCustom++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerCustom[iMarkerCustom];
    markerCfgFileKindBC[iMarkerCfgFile] = CUSTOM_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerOutlet[iMarkerOutlet];
    markerCfgFileKindBC[iMarkerCfgFile] = OUTLET_FLOW;
    iMarkerCfgFile++;
  }

  for (iMarkerIsothermal = 0; iMarkerIsothermal < nMarkerIsothermal; iMarkerIsothermal++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerIsothermal[iMarkerIsothermal];
    markerCfgFileKindBC[iMarkerCfgFile] = ISOTHERMAL;
    iMarkerCfgFile++;
  }

  for (iMarkerSmoluchowskiMaxwell = 0; iMarkerSmoluchowskiMaxwell < nMarkerSmoluchowskiMaxwell;
       iMarkerSmoluchowskiMaxwell++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerSmoluchowskiMaxwell[iMarkerSmoluchowskiMaxwell];
    markerCfgFileKindBC[iMarkerCfgFile] = SMOLUCHOWSKI_MAXWELL;
    iMarkerCfgFile++;
  }

  for (iMarkerHeatFlux = 0; iMarkerHeatFlux < nMarkerHeatFlux; iMarkerHeatFlux++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerHeatFlux[iMarkerHeatFlux];
    markerCfgFileKindBC[iMarkerCfgFile] = HEAT_FLUX;
    iMarkerCfgFile++;
  }

  for (iMarkerHeatTansfer = 0; iMarkerHeatTansfer < nMarkerHeatTransfer; iMarkerHeatTansfer++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerHeatTransfer[iMarkerHeatTansfer];
    markerCfgFileKindBC[iMarkerCfgFile] = HEAT_TRANSFER;
    iMarkerCfgFile++;
  }

  for (iMarkerClamped = 0; iMarkerClamped < nMarkerClamped; iMarkerClamped++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerClamped[iMarkerClamped];
    markerCfgFileKindBC[iMarkerCfgFile] = CLAMPED_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerDisplacement = 0; iMarkerDisplacement < nMarkerDisplacement; iMarkerDisplacement++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerDisplacement[iMarkerDisplacement];
    markerCfgFileKindBC[iMarkerCfgFile] = DISPLACEMENT_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerLoad = 0; iMarkerLoad < nMarkerLoad; iMarkerLoad++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerLoad[iMarkerLoad];
    markerCfgFileKindBC[iMarkerCfgFile] = LOAD_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerDamper = 0; iMarkerDamper < nMarkerDamper; iMarkerDamper++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerDamper[iMarkerDamper];
    markerCfgFileKindBC[iMarkerCfgFile] = DAMPER_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerLoadDir = 0; iMarkerLoadDir < nMarkerLoadDir; iMarkerLoadDir++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerLoadDir[iMarkerLoadDir];
    markerCfgFileKindBC[iMarkerCfgFile] = LOAD_DIR_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerDispDir = 0; iMarkerDispDir < nMarkerDispDir; iMarkerDispDir++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerDispDir[iMarkerDispDir];
    markerCfgFileKindBC[iMarkerCfgFile] = DISP_DIR_BOUNDARY;
    iMarkerCfgFile++;
  }

  for (iMarkerFluidLoad = 0; iMarkerFluidLoad < nMarkerFluidLoad; iMarkerFluidLoad++) {
    markerCfgFileTagBound[iMarkerCfgFile] = markerFluidLoad[iMarkerFluidLoad];
    iMarkerCfgFile++;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileMonitoring[iMarkerCfgFile] = NO;
    for (iMarkerMonitoring = 0; iMarkerMonitoring < nMarkerMonitoring; iMarkerMonitoring++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerMonitoring[iMarkerMonitoring])
        markerCfgFileMonitoring[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileGeoEval[iMarkerCfgFile] = NO;
    for (iMarkerGeoEval = 0; iMarkerGeoEval < nMarkerGeoEval; iMarkerGeoEval++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerGeoEval[iMarkerGeoEval])
        markerCfgFileGeoEval[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileDesigning[iMarkerCfgFile] = NO;
    for (iMarkerDesigning = 0; iMarkerDesigning < nMarkerDesigning; iMarkerDesigning++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerDesigning[iMarkerDesigning])
        markerCfgFileDesigning[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFilePlotting[iMarkerCfgFile] = NO;
    for (iMarkerPlotting = 0; iMarkerPlotting < nMarkerPlotting; iMarkerPlotting++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerPlotting[iMarkerPlotting])
        markerCfgFilePlotting[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileAnalyze[iMarkerCfgFile] = NO;
    for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerAnalyze[iMarkerAnalyze])
        markerCfgFileAnalyze[iMarkerCfgFile] = YES;
  }

  /*--- Identification of multi-physics interface markers ---*/

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileZoneInterface[iMarkerCfgFile] = NO;
    for (iMarkerZoneInterface = 0; iMarkerZoneInterface < nMarkerZoneInterface; iMarkerZoneInterface++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerZoneInterface[iMarkerZoneInterface])
        markerCfgFileZoneInterface[iMarkerCfgFile] = YES;
  }

  /*--- Identification of Turbomachinery markers and flag them---*/

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    unsigned short indexMarker = 0;
    markerCfgFileTurbomachinery[iMarkerCfgFile] = NO;
    markerCfgFileTurbomachineryFlag[iMarkerCfgFile] = NO;
    for (iMarkerTurbomachinery = 0; iMarkerTurbomachinery < nMarkerTurbomachinery; iMarkerTurbomachinery++) {
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerTurboBoundIn[iMarkerTurbomachinery]) {
        indexMarker = (iMarkerTurbomachinery + 1);
        markerCfgFileTurbomachinery[iMarkerCfgFile] = indexMarker;
        markerCfgFileTurbomachineryFlag[iMarkerCfgFile] = INFLOW;
      }
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerTurboBoundOut[iMarkerTurbomachinery]) {
        indexMarker = (iMarkerTurbomachinery + 1);
        markerCfgFileTurbomachinery[iMarkerCfgFile] = indexMarker;
        markerCfgFileTurbomachineryFlag[iMarkerCfgFile] = OUTFLOW;
      }
    }
  }

  /*--- Identification of Giles Markers ---*/
  // This is separate from MP and Turbomachinery Markers as all mixing plane markers are Giles,
  // but not all Giles markers are mixing plane
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileGiles[iMarkerCfgFile] = NO;
    for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++) {
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerGiles[iMarkerGiles]) markerCfgFileGiles[iMarkerCfgFile] = YES;
    }
  }

  /*--- Identification of MixingPlane interface markers ---*/

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    unsigned short indexMarker = 0;
    markerCfgFileMixingPlaneInterface[iMarkerCfgFile] = NO;
    for (iMarkerMixingPlaneInterface = 0; iMarkerMixingPlaneInterface < nMarkerMixingPlaneInterface;
         iMarkerMixingPlaneInterface++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerMixingPlaneInterface[iMarkerMixingPlaneInterface])
        indexMarker = (int)(iMarkerMixingPlaneInterface / 2 + 1);
    markerCfgFileMixingPlaneInterface[iMarkerCfgFile] = indexMarker;
  }

  /*--- Once we have identified the MixingPlane and Turbomachinery markers
   *    we next need to determine what type of interface between zones is
   *    used. It is convenient to do this here as it tidies up the interface
   *    preproccesing in CDriver ---*/
  if (nMarkerTurbomachinery != 0) {
    nTurboInterfaces = (nMarkerTurbomachinery - 1) * 2;  // Two markers per zone minus inlet & outlet
    kindTurboInterface.resize(nTurboInterfaces);
    /*--- Loop over all markers ---*/
    for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
      /*--- Identify mixing plane markers ---*/
      if (markerMixingPlaneInterface != nullptr) {  // Necessary in cases where no mixing plane interfaces are defined
        if (markerCfgFileMixingPlaneInterface[iMarkerCfgFile] != 0) {  // Is a mixing plane
          /*--- Find which list position this marker is in turbomachinery markers ---*/
          const auto* target = std::find(markerTurbomachinery, &markerTurbomachinery[nMarkerTurbomachinery * 2 - 1],
                                         markerCfgFileTagBound[iMarkerCfgFile]);
          const auto targetIndex = target - markerTurbomachinery;
          /*--- Assert that we find the marker within the turbomachienry markers ---*/
          assert(target != &markerTurbomachinery[nMarkerTurbomachinery * 2 - 1]);
          /*--- Assign the correct interface ---*/
          kindTurboInterface[targetIndex - 1] =
              TurboInterfaceKind::MIXING_PLANE;  // Need to subtract 1 from index as to not consider the inlet an
                                                 // interface
        }
      }
      if (markerFluidInterfaceBound !=
          nullptr) {  // No fluid interfaces are defined in the config file (nullptr if no interfaces defined)
        if (markerCfgFileKindBC[iMarkerCfgFile] == BcType::FLUID_INTERFACE) {  // iMarkerCfgFile is a fluid interface
          const auto* target = std::find(markerTurbomachinery, &markerTurbomachinery[nMarkerTurbomachinery * 2 - 1],
                                         markerCfgFileTagBound[iMarkerCfgFile]);
          const auto targetIndex = target - markerTurbomachinery;
          kindTurboInterface[targetIndex - 1] = TurboInterfaceKind::FROZEN_ROTOR;
        }
      }
    }
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileDV[iMarkerCfgFile] = NO;
    for (iMarkerDV = 0; iMarkerDV < nMarkerDV; iMarkerDV++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerDV[iMarkerDV]) markerCfgFileDV[iMarkerCfgFile] = YES;
  }

  /*--- Add an extra check for DV_MARKER to make sure that any given marker
   *    name is recognized as an existing boundary in the problem. ---*/

  for (iMarkerDV = 0; iMarkerDV < nMarkerDV; iMarkerDV++) {
    bool found = false;
    for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerDV[iMarkerDV]) {
        found = true;
        break;
      }
    }

    if (!found) {
      if (nZone == 1)
        SU2_MPI::Error("DV_MARKER contains marker names that do not exist in the lists of BCs in the config file.",
                       CURRENT_FUNCTION);
      // In case of multiple zones, the markers might appear only in zonal config and not in the Master.
      // A loop over all zones would need to be included which is not straight forward as this can only be
      // checked once all zonal configs are read.
      else if (rank == MASTER_NODE)
        cout << "Warning: DV_MARKER contains marker names that do not exist in the lists of BCs of the master config "
                "file.\n"
                "Make sure the marker names exist in the zonal config files"
             << endl;
    }
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileMoving[iMarkerCfgFile] = NO;
    for (iMarkerMoving = 0; iMarkerMoving < nMarkerMoving; iMarkerMoving++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerMoving[iMarkerMoving])
        markerCfgFileMoving[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileDeformMesh[iMarkerCfgFile] = NO;
    for (iMarkerDeformMesh = 0; iMarkerDeformMesh < nMarkerDeformMesh; iMarkerDeformMesh++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerDeformMesh[iMarkerDeformMesh])
        markerCfgFileDeformMesh[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileDeformMeshSymPlane[iMarkerCfgFile] = NO;
    for (iMarkerDeformMeshSymPlane = 0; iMarkerDeformMeshSymPlane < nMarkerDeformMeshSymPlane;
         iMarkerDeformMeshSymPlane++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerDeformMeshSymPlane[iMarkerDeformMeshSymPlane])
        markerCfgFileDeformMeshSymPlane[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileDeformMeshInternal[iMarkerCfgFile] = NO;
    for (iMarkerDeformMeshInternal = 0; iMarkerDeformMeshInternal < nMarkerDeformMeshInternal;
         iMarkerDeformMeshInternal++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerDeformMeshInternal[iMarkerDeformMeshInternal])
        markerCfgFileDeformMeshInternal[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileFluidLoad[iMarkerCfgFile] = NO;
    for (iMarkerFluidLoad = 0; iMarkerFluidLoad < nMarkerFluidLoad; iMarkerFluidLoad++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerFluidLoad[iMarkerFluidLoad])
        markerCfgFileFluidLoad[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFilePyCustom[iMarkerCfgFile] = NO;
    for (iMarkerPyCustom = 0; iMarkerPyCustom < nMarkerPyCustom; iMarkerPyCustom++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerPyCustom[iMarkerPyCustom])
        markerCfgFilePyCustom[iMarkerCfgFile] = YES;
  }

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    markerCfgFileSobolevBC[iMarkerCfgFile] = NO;
    for (iMarkerSobolevBC = 0; iMarkerSobolevBC < nMarkerSobolevBC; iMarkerSobolevBC++)
      if (markerCfgFileTagBound[iMarkerCfgFile] == markerSobolevBC[iMarkerSobolevBC])
        markerCfgFileSobolevBC[iMarkerCfgFile] = YES;
  }
}

void CConfig::SetOutput(Su2Component software, unsigned short izone) {
  unsigned short iMarkerEuler, iMarkerCustom, iMarkerFarField, iMarkerSymWall, iMarkerPerBound, iMarkerNearFieldBound,
      iMarkerFluidInterfaceBound, iMarkerInlet, iMarkerRiemann, iMarkerDeformMesh, iMarkerDeformMeshSymPlane,
      iMarkerDeformMeshInternal, iMarkerFluidLoad, iMarkerSmoluchowskiMaxwell, valIWallCatalytic, iMarkerGiles,
      iMarkerOutlet, iMarkerIsothermal, iMarkerHeatFlux, iMarkerHeatTransfer, iMarkerEngineInflow, iMarkerEngineExhaust,
      iMarkerDisplacement, iMarkerDamper, iMarkerLoad, iMarkerInternal, iMarkerMonitoring, iMarkerDesigning,
      iMarkerGeoEval, iMarkerPlotting, iMarkerAnalyze, iMarkerDV, iDVValue, iMarkerZoneInterface, iMarkerPyCustom,
      iMarkerLoadDir, iMarkerDispDir, iMarkerClamped, iMarkerMoving, iMarkerSupersonicInlet, iMarkerSupersonicOutlet,
      iMarkerActDiskInlet, iMarkerEmissivity, iMarkerStrongBC, iMarkerActDiskOutlet, iMarkerMixingPlaneInterface,
      iMarkerSobolevBC;

  bool fea = ((kindSolver == MainSolver::FEM_ELASTICITY) || (kindSolver == MainSolver::DISC_ADJ_FEM));

  cout << endl << "----------------- Physical Case Definition ( Zone " << iZone << " ) -------------------" << endl;
  if (software == Su2Component::SU2_CFD) {
    if (fsiProblem) cout << "Fluid-Structure Interaction." << endl;

    if (discreteAdjoint) {
      cout << "Discrete Adjoint equations using Algorithmic Differentiation\n";
      cout << "based on the physical case: ";
    }
    switch (kindSolver) {
      case MainSolver::EULER:
      case MainSolver::DISC_ADJ_EULER:
      case MainSolver::INC_EULER:
      case MainSolver::DISC_ADJ_INC_EULER:
      case MainSolver::FEM_EULER:
      case MainSolver::DISC_ADJ_FEM_EULER:
        if (kindRegime == EnumRegime::COMPRESSIBLE) cout << "Compressible Euler equations." << endl;
        if (kindRegime == EnumRegime::INCOMPRESSIBLE) cout << "Incompressible Euler equations." << endl;
        break;
      case MainSolver::NAVIER_STOKES:
      case MainSolver::DISC_ADJ_NAVIER_STOKES:
      case MainSolver::INC_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      case MainSolver::FEM_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_FEM_NS:
        if (kindRegime == EnumRegime::COMPRESSIBLE) cout << "Compressible Laminar Navier-Stokes' equations." << endl;
        if (kindRegime == EnumRegime::INCOMPRESSIBLE)
          cout << "Incompressible Laminar Navier-Stokes' equations." << endl;
        break;
      case MainSolver::RANS:
      case MainSolver::DISC_ADJ_RANS:
      case MainSolver::INC_RANS:
      case MainSolver::DISC_ADJ_INC_RANS:
      case MainSolver::FEM_RANS:
      case MainSolver::DISC_ADJ_FEM_RANS:
        if (kindRegime == EnumRegime::COMPRESSIBLE) cout << "Compressible RANS equations." << endl;
        if (kindRegime == EnumRegime::INCOMPRESSIBLE) cout << "Incompressible RANS equations." << endl;
        cout << "Turbulence model: ";
        switch (kindTurbModel) {
          case TurbModel::NONE:
            break;
          case TurbModel::SA:
            switch (saParsedOptions.version) {
              case SaOptions::NEG:
                cout << "Negative-";
                break;
              case SaOptions::EDW:
                cout << "Edwards-";
                break;
              default:
                break;
            }
            cout << "Spalart-Allmaras";

            if (!saParsedOptions.ft2) cout << "-noft2";
            if (saParsedOptions.rot) cout << "-R";
            if (saParsedOptions.comp) cout << "-comp";
            if (saParsedOptions.qcr2000) cout << "-QCR2000";
            if (saParsedOptions.bc) cout << "-BCM";
            cout << endl;
            break;
          case TurbModel::SST:
            cout << "Menter's k-omega SST";
            if (sstParsedOptions.version == SstOptions::V1994)
              cout << "-1994";
            else
              cout << "-2003";
            if (sstParsedOptions.modified) cout << "m";
            if (sstParsedOptions.sust) cout << " with sustaining terms,";

            switch (sstParsedOptions.production) {
              case SstOptions::KL:
                cout << " with Kato-Launder production";
                break;
              case SstOptions::V:
                cout << " with Vorticity production";
                break;
              case SstOptions::UQ:
                cout << "\nperturbing the Reynold's Stress Matrix towards " << eigValComp << " component turbulence";
                if (uqPermute) cout << " (permuting eigenvectors)";
                break;
              case SstOptions::COMP_WILCOX:
                cout << " with compressibility correction of Wilcox";
                break;
              case SstOptions::COMP_SARKAR:
                cout << " with compressibility correction of Sarkar";
                break;
              default:
                cout << " with no production modification";
                break;
            }

            if (sstParsedOptions.dll) {
              cout << "\nusing non dimensional lower limits relative to infinity values clipping by Coefficients:";
              cout << " C_w= " << omegaFactorLowerLimit << " and C_k= " << kFactorLowerLimit;
            } else
              cout << "\nusing default hard coded lower limit clipping";

            cout << "." << endl;
            break;
        }
        switch (kindTransModel) {
          case TurbTransModel::NONE:
            break;
          case TurbTransModel::LM: {
            cout << "Transition model: Langtry and Menter's 4 equation model";
            if (lmParsedOptions.lm2015) {
              cout << " w/ cross-flow corrections (2015)" << endl;
            } else {
              cout << " (2009)" << endl;
            }
            break;
          }
        }
        if (kindTransModel == TurbTransModel::LM) {
          cout << "Correlation Functions: ";
          switch (lmParsedOptions.correlation) {
            case TurbTransCorrelation::MALAN:
              cout << "Malan et al. (2009)" << endl;
              break;
            case TurbTransCorrelation::SULUKSNA:
              cout << "Suluksna et al. (2009)" << endl;
              break;
            case TurbTransCorrelation::KRAUSE:
              cout << "Krause et al. (2008)" << endl;
              break;
            case TurbTransCorrelation::KRAUSE_HYPER:
              cout << "Krause et al. (2008, paper)" << endl;
              break;
            case TurbTransCorrelation::MEDIDA_BAEDER:
              cout << "Medida and Baeder (2011)" << endl;
              break;
            case TurbTransCorrelation::MEDIDA:
              cout << "Medida PhD (2014)" << endl;
              break;
            case TurbTransCorrelation::MENTER_LANGTRY:
              cout << "Menter and Langtry (2009)" << endl;
              break;
            case TurbTransCorrelation::DEFAULT:
              switch (kindTurbModel) {
                case TurbModel::SA:
                  cout << "Malan et al. (2009)" << endl;
                  break;
                case TurbModel::SST:
                  cout << "Menter and Langtry (2009)" << endl;
                  break;
                case TurbModel::NONE:
                  SU2_MPI::Error("No turbulence model has been selected but LM transition model is active.",
                                 CURRENT_FUNCTION);
                  break;
              }
              break;
          }
        }
        cout << "Hybrid RANS/LES: ";
        switch (kindHybridRANSLES) {
          case NO_HYBRIDRANSLES:
            cout << "No Hybrid RANS/LES" << endl;
            break;
          case SA_DES:
            cout << "Detached Eddy Simulation (DES97) " << endl;
            break;
          case SA_DDES:
            cout << "Delayed Detached Eddy Simulation (DDES) with Standard SGS" << endl;
            break;
          case SA_ZDES:
            cout << "Delayed Detached Eddy Simulation (DDES) with Vorticity-based SGS" << endl;
            break;
          case SA_EDDES:
            cout << "Delayed Detached Eddy Simulation (DDES) with Shear-layer Adapted SGS" << endl;
            break;
        }
        if (kindHybridRANSLES != NO_HYBRIDRANSLES) {
          if (lesFilterWidth > 0.0) cout << "User-specified LES filter width: " << lesFilterWidth << endl;
          cout << "Stochastic Backscatter: ";
          if (sbsParam.stochasticBackscatter) {
            cout << "ON" << endl;
            if (GetnDim(GetMeshFileName(), meshFileFormat) < 3)
              SU2_MPI::Error("Stochastic Backscatter Model available for 3D flow simulations only.", CURRENT_FUNCTION);
            cout << "Backscatter intensity coefficient: " << sbsParam.sbsCmag << endl;
            if (sbsParam.sbsCmag < 0.0)
              SU2_MPI::Error("Backscatter intensity coefficient must be non-negative.", CURRENT_FUNCTION);
            if (sbsParam.sbsCtau > 0.0)
              cout << "Backscatter timescale coefficient: " << sbsParam.sbsCtau << endl;
            else
              cout << "Langevin equations not integrated (temporally uncorrelated stochastic field)." << endl;
            if (sbsParam.sbsMaxIterSmooth > 0) {
              cout << "Maximum number of iterations for implicit smoothing: " << sbsParam.sbsMaxIterSmooth << endl;
              cout << "Backscatter lengthscale coefficient: " << sbsParam.sbsCdelta << endl;
              if (sbsParam.sbsCdelta < 0.0)
                SU2_MPI::Error("Backscatter lengthscale coefficient must be non-negative.", CURRENT_FUNCTION);
            } else {
              cout << "No smoothing applied to stochastic source terms in Langevin equations." << endl;
            }
            if (sbsParam.stochSourceNu)
              cout << "Stochastic source term included in turbulence model equation." << endl;
            else
              cout << "Stochastic source term NOT included in turbulence model equation." << endl;
            if (sbsParam.stochSourceRelax > 0.0)
              cout << "Relaxation factor for stochastic source term: " << sbsParam.stochSourceRelax << endl;
            else
              cout << "No relaxation factor for stochastic source term." << endl;
            if (sbsParam.stochBackscatterInBox) {
              cout << "Stochastic Backscatter Model activated only in a bounded box." << endl;
              cout << "Box bounds: " << endl;
              cout << "  X: " << setw(10) << fixed << setprecision(4) << sbsParam.stochBackscatterBoxBounds[0] << " , "
                   << setw(10) << fixed << setprecision(4) << sbsParam.stochBackscatterBoxBounds[1] << endl;
              cout << "  Y: " << setw(10) << fixed << setprecision(4) << sbsParam.stochBackscatterBoxBounds[2] << " , "
                   << setw(10) << fixed << setprecision(4) << sbsParam.stochBackscatterBoxBounds[3] << endl;
              cout << "  Z: " << setw(10) << fixed << setprecision(4) << sbsParam.stochBackscatterBoxBounds[4] << " , "
                   << setw(10) << fixed << setprecision(4) << sbsParam.stochBackscatterBoxBounds[5] << endl;
            }
            if (kindHybridRANSLES != SA_DES)
              cout << "Stochastic source terms suppressed where the shielding function is lower than: " << setw(5)
                   << setprecision(3) << sbsParam.stochFdThreshold << endl;
          } else {
            cout << "OFF" << endl;
          }
        }
        if (kindHybridRANSLES == NO_HYBRIDRANSLES && sbsParam.stochasticBackscatter)
          SU2_MPI::Error("Stochastic Backscatter can only be activated with Hybrid RANS/LES.", CURRENT_FUNCTION);
        if (enforceLES) {
          if (kindHybridRANSLES == NO_HYBRIDRANSLES)
            SU2_MPI::Error("ENFORCE_LES can only be activated with Hybrid RANS/LES.", CURRENT_FUNCTION);
          else
            cout << "LES enforced in the whole computational domain." << endl;
        }
        break;
      case MainSolver::NEMO_EULER:
        if (kindRegime == EnumRegime::COMPRESSIBLE)
          cout << "Compressible two-temperature thermochemical non-equilibrium Euler equations." << endl;
        if (kindFluidModel == SU2_NONEQ) {
          if ((gasModel != "N2") && (gasModel != "AIR-5") && (gasModel != "AIR-7") && (gasModel != "ARGON"))
            SU2_MPI::Error(
                "The GAS_MODEL given is unavailable using CSU2TCLIB. Choose one of the options: N2, AIR-5, AIR-7, or "
                "ARGON.",
                CURRENT_FUNCTION);
        }
        break;
      case MainSolver::NEMO_NAVIER_STOKES:
        if (kindRegime == EnumRegime::COMPRESSIBLE)
          cout << "Compressible two-temperature thermochemical non-equilibrium Navier-Stokes equations." << endl;
        if (kindFluidModel == SU2_NONEQ) {
          if ((gasModel != "N2") && (gasModel != "AIR-5") && (gasModel != "AIR-7") && (gasModel != "ARGON"))
            SU2_MPI::Error(
                "The GAS_MODEL given is unavailable using CSU2TCLIB. Choose one of the options: N2, AIR-5, AIR-7, or "
                "ARGON.",
                CURRENT_FUNCTION);
        }
        break;
      case MainSolver::FEM_LES:
        if (kindRegime == EnumRegime::COMPRESSIBLE) cout << "Compressible LES equations." << endl;
        if (kindRegime == EnumRegime::INCOMPRESSIBLE) cout << "Incompressible LES equations." << endl;
        cout << "LES Subgrid Scale model: ";
        switch (kindSGSModel) {
          case TurbSgsModel::IMPLICIT_LES:
            cout << "Implicit LES" << endl;
            break;
          case TurbSgsModel::SMAGORINSKY:
            cout << "Smagorinsky " << endl;
            break;
          case TurbSgsModel::WALE:
            cout << "WALE" << endl;
            break;
          case TurbSgsModel::VREMAN:
            cout << "VREMAN" << endl;
            break;
          default:
            SU2_MPI::Error("Subgrid Scale model not specified.", CURRENT_FUNCTION);
        }
        break;
      case MainSolver::FEM_ELASTICITY:
      case MainSolver::DISC_ADJ_FEM:
        if (kindStructSolver == StructDeformation::SMALL) cout << "Geometrically linear elasticity solver." << endl;
        if (kindStructSolver == StructDeformation::LARGE) cout << "Geometrically non-linear elasticity solver." << endl;
        if (kindMaterial == StructModel::LINEAR_ELASTIC) cout << "Linear elastic material." << endl;
        if (kindMaterial == StructModel::NEO_HOOKEAN) {
          if (kindMaterialCompress == StructCompress::COMPRESSIBLE)
            cout << "Compressible Neo-Hookean material model." << endl;
        }
        break;
      case MainSolver::ADJ_EULER:
        cout << "Continuous Euler adjoint equations." << endl;
        break;
      case MainSolver::ADJ_NAVIER_STOKES:
        if (frozenViscCont)
          cout << "Continuous Navier-Stokes adjoint equations with frozen (laminar) viscosity." << endl;
        else
          cout << "Continuous Navier-Stokes adjoint equations." << endl;
        break;
      case MainSolver::ADJ_RANS:
        if (frozenViscCont)
          cout << "Continuous RANS adjoint equations with frozen (laminar and eddy) viscosity." << endl;
        else
          cout << "Continuous RANS adjoint equations." << endl;
        break;
      case MainSolver::HEAT_EQUATION:
      case MainSolver::DISC_ADJ_HEAT:
        cout << "Heat solver" << endl;
        break;
      case MainSolver::MULTIPHYSICS:
        cout << "Multiphysics solver" << endl;
        break;
      default:
        SU2_MPI::Error("No valid solver was chosen", CURRENT_FUNCTION);
    }

    if ((kindRegime == EnumRegime::COMPRESSIBLE) && (kindSolver != MainSolver::FEM_ELASTICITY)) {
      cout << "Mach number: " << mach << "." << endl;
      cout << "Angle of attack (AoA): " << aoA << " deg, and angle of sideslip (AoS): " << aoS << " deg." << endl;
      if ((kindSolver == MainSolver::NAVIER_STOKES) || (kindSolver == MainSolver::ADJ_NAVIER_STOKES) ||
          (kindSolver == MainSolver::RANS) || (kindSolver == MainSolver::ADJ_RANS) ||
          (kindSolver == MainSolver::NEMO_NAVIER_STOKES))
        cout << "Reynolds number: " << reynolds << ". Reference length " << lengthReynolds << "." << endl;
      if (fixedCLMode) {
        cout << "Fixed CL mode, target value: " << targetCL << "." << endl;
      }
    }

    if (equivArea) {
      cout << "The equivalent area is going to be evaluated on the near-field." << endl;
      cout << "The lower integration limit is " << eaLim[0] << ", and the upper is " << eaLim[1] << "." << endl;
      cout << "The near-field is situated at " << eaLim[2] << "." << endl;
    }

    if (GetGridMovement()) {
      cout << "Performing a dynamic mesh simulation: ";
      switch (kindGridMovement) {
        case NO_MOVEMENT:
          cout << "no direct movement." << endl;
          break;
        case RIGID_MOTION:
          cout << "rigid mesh motion." << endl;
          break;
        case ROTATING_FRAME:
          cout << "rotating reference frame." << endl;
          break;
        case EXTERNAL:
          cout << "externally prescribed motion." << endl;
          break;
      }
    }

    if (restart) {
      if (readBinaryRestart)
        cout << "Reading and writing binary SU2 native restart files." << endl;
      else
        cout << "Reading and writing ASCII SU2 native restart files." << endl;
      if (!continuousAdjoint && kindSolver != MainSolver::FEM_ELASTICITY)
        cout << "Read flow solution from: " << solutionFileName << "." << endl;
      if (continuousAdjoint) cout << "Read adjoint solution from: " << solutionAdjFileName << "." << endl;
    } else {
      if (fea)
        cout << "No restart solution, initialize from undeformed configuration." << endl;
      else
        cout << "No restart solution, use the values at infinity (freestream)." << endl;
    }

    if (continuousAdjoint) cout << "Read flow solution from: " << solutionFileName << "." << endl;

    if (!fea) {
      if (kindRegime == EnumRegime::COMPRESSIBLE) {
        if (refNonDim == DIMENSIONAL) {
          cout << "Dimensional simulation." << endl;
        } else if (refNonDim == FREESTREAM_PRESS_EQ_ONE) {
          cout << "Non-Dimensional simulation (P=1.0, Rho=1.0, T=1.0 at the farfield)." << endl;
        } else if (refNonDim == FREESTREAM_VEL_EQ_MACH) {
          cout << "Non-Dimensional simulation (V=Mach, Rho=1.0, T=1.0 at the farfield)." << endl;
        } else if (refNonDim == FREESTREAM_VEL_EQ_ONE) {
          cout << "Non-Dimensional simulation (V=1.0, Rho=1.0, T=1.0 at the farfield)." << endl;
        }
      } else if (kindRegime == EnumRegime::INCOMPRESSIBLE) {
        if (refIncNonDim == DIMENSIONAL) {
          cout << "Dimensional simulation." << endl;
        } else if (refIncNonDim == INITIAL_VALUES) {
          cout << "Non-Dimensional simulation using intialization values." << endl;
        } else if (refIncNonDim == REFERENCE_VALUES) {
          cout << "Non-Dimensional simulation using user-specified reference values." << endl;
        }
      }

      if (refArea == 0.0)
        cout << "The reference area will be computed using y(2D) or z(3D) projection." << endl;
      else {
        cout << "The reference area is " << refArea;
        if (systemMeasurements == US)
          cout << " ft^2." << endl;
        else
          cout << " m^2." << endl;
      }

      if (semiSpan == 0.0)
        cout << "The semi-span will be computed using the max y(3D) value." << endl;
      else {
        cout << "The semi-span length area is " << semiSpan;
        if (systemMeasurements == US)
          cout << " ft." << endl;
        else
          cout << " m." << endl;
      }

      cout << "The reference length is " << refLength;
      if (systemMeasurements == US)
        cout << " ft." << endl;
      else
        cout << " m." << endl;

      if (nMarkerMonitoring != 0) {
        if ((nRefOriginMomentX > 1) || (nRefOriginMomentY > 1) || (nRefOriginMomentZ > 1)) {
          cout << "Surface(s) where the force coefficients are evaluated and \n";
          cout << "their reference origin for moment computation: \n";

          for (iMarkerMonitoring = 0; iMarkerMonitoring < nMarkerMonitoring; iMarkerMonitoring++) {
            cout << "   - " << markerMonitoring[iMarkerMonitoring] << " (" << refOriginMomentX[iMarkerMonitoring]
                 << ", " << refOriginMomentY[iMarkerMonitoring] << ", " << refOriginMomentZ[iMarkerMonitoring] << ")";
            if (iMarkerMonitoring < nMarkerMonitoring - 1)
              cout << ".\n";
            else {
              if (systemMeasurements == US)
                cout << " ft." << endl;
              else
                cout << " m." << endl;
            }
          }
        } else {
          cout << "Reference origin for moment evaluation is (" << refOriginMomentX[0] << ", " << refOriginMomentY[0]
               << ", " << refOriginMomentZ[0] << ")." << endl;
          cout << "Surface(s) where the force coefficients are evaluated: ";
          for (iMarkerMonitoring = 0; iMarkerMonitoring < nMarkerMonitoring; iMarkerMonitoring++) {
            cout << markerMonitoring[iMarkerMonitoring];
            if (iMarkerMonitoring < nMarkerMonitoring - 1)
              cout << ", ";
            else
              cout << "." << endl;
          }
          cout << endl;
        }
      }
    }

    if (nMarkerDesigning != 0) {
      cout << "Surface(s) where the objective function is evaluated: ";
      for (iMarkerDesigning = 0; iMarkerDesigning < nMarkerDesigning; iMarkerDesigning++) {
        cout << markerDesigning[iMarkerDesigning];
        if (iMarkerDesigning < nMarkerDesigning - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }

    if (nMarkerPlotting != 0) {
      cout << "Surface(s) plotted in the output file: ";
      for (iMarkerPlotting = 0; iMarkerPlotting < nMarkerPlotting; iMarkerPlotting++) {
        cout << markerPlotting[iMarkerPlotting];
        if (iMarkerPlotting < nMarkerPlotting - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }

    if (nMarkerAnalyze != 0) {
      cout << "Surface(s) to be analyzed in detail: ";
      for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
        cout << markerAnalyze[iMarkerAnalyze];
        if (iMarkerAnalyze < nMarkerAnalyze - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }

    if (nMarkerZoneInterface != 0) {
      cout << "Surface(s) acting as an interface among zones: ";
      for (iMarkerZoneInterface = 0; iMarkerZoneInterface < nMarkerZoneInterface; iMarkerZoneInterface++) {
        cout << markerZoneInterface[iMarkerZoneInterface];
        if (iMarkerZoneInterface < nMarkerZoneInterface - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }

    if (nMarkerPyCustom != 0) {
      cout << "Surface(s) that are customizable in Python: ";
      for (iMarkerPyCustom = 0; iMarkerPyCustom < nMarkerPyCustom; iMarkerPyCustom++) {
        cout << markerPyCustom[iMarkerPyCustom];
        if (iMarkerPyCustom < nMarkerPyCustom - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }

    if (nMarkerDV != 0) {
      cout << "Surface(s) affected by the design variables: ";
      for (iMarkerDV = 0; iMarkerDV < nMarkerDV; iMarkerDV++) {
        cout << markerDV[iMarkerDV];
        if (iMarkerDV < nMarkerDV - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }

    if (nMarkerMoving != 0) {
      cout << "Surface(s) in motion: ";
      for (iMarkerMoving = 0; iMarkerMoving < nMarkerMoving; iMarkerMoving++) {
        cout << markerMoving[iMarkerMoving];
        if (iMarkerMoving < nMarkerMoving - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }
  }

  if (software == Su2Component::SU2_GEO) {
    if (nMarkerGeoEval != 0) {
      cout << "Surface(s) where the geometrical based functions is evaluated: ";
      for (iMarkerGeoEval = 0; iMarkerGeoEval < nMarkerGeoEval; iMarkerGeoEval++) {
        cout << markerGeoEval[iMarkerGeoEval];
        if (iMarkerGeoEval < nMarkerGeoEval - 1)
          cout << ", ";
        else
          cout << ".";
      }
      cout << endl;
    }
  }

  cout << "Input mesh file name: " << GetMeshFileName() << endl;

  if (software == Su2Component::SU2_DOT) {
    if (discreteAdjoint) {
      cout << "Input sensitivity file name: " << GetObjFuncExtension(solutionAdjFileName) << "." << endl;
    } else {
      cout << "Input sensitivity file name: " << surfAdjCoeffFileName << "." << endl;
    }
  }

  if (software == Su2Component::SU2_DEF) {
    cout << endl << "---------------- Grid deformation parameters ( Zone " << iZone << " )  ----------------" << endl;
    cout << "Grid deformation using ";
    if (deformKind == DeformKind::RBF) {
      cout << "Radial Basis Function interpolation method.\nRadial Basis Function: ";
      switch (kindRadialBasisFunction) {
        case RadialBasis::WENDLAND_C2:
          cout << "Wendland C2." << endl;
          break;
        case RadialBasis::INV_MULTI_QUADRIC:
          cout << "inversed multi quartic biharmonic spline." << endl;
          break;
        case RadialBasis::GAUSSIAN:
          cout << "Guassian." << endl;
          break;
        case RadialBasis::THIN_PLATE_SPLINE:
          cout << "thin plate spline." << endl;
          break;
        case RadialBasis::MULTI_QUADRIC:
          cout << "multi quartic biharmonic spline." << endl;
          break;
      }
    } else {
      cout << "linear elasticity method." << endl;
    }

    if (holdGridFixed == YES) cout << "Hold some regions of the mesh fixed (hardcode implementation)." << endl;
  }

  if (software == Su2Component::SU2_DOT) {
    cout << endl << "-------------- Surface deformation parameters ( Zone " << iZone << " ) ----------------" << endl;
  }

  if (((software == Su2Component::SU2_DEF) || (software == Su2Component::SU2_DOT)) &&
      (designVariable[0] != NO_DEFORMATION)) {
    for (unsigned short iDV = 0; iDV < nDV; iDV++) {
      if ((designVariable[iDV] != NO_DEFORMATION) && (designVariable[iDV] != FFD_SETTING) &&
          (designVariable[iDV] != SCALE_GRID) && (designVariable[iDV] != TRANSLATE_GRID) &&
          (designVariable[iDV] != ROTATE_GRID) && (designVariable[iDV] != SURFACE_FILE)) {
        if (iDV == 0) cout << "Design variables definition (markers <-> value <-> param):" << endl;

        switch (designVariable[iDV]) {
          case FFD_CONTROL_POINT_2D:
            cout << "FFD 2D (control point) <-> ";
            break;
          case FFD_CAMBER_2D:
            cout << "FFD 2D (camber) <-> ";
            break;
          case FFD_THICKNESS_2D:
            cout << "FFD 2D (thickness) <-> ";
            break;
          case HICKS_HENNE:
            cout << "Hicks Henne <-> ";
            break;
          case HICKS_HENNE_CAMBER:
            cout << "Hicks Henne (camber) <-> ";
            break;
          case SURFACE_BUMP:
            cout << "Surface bump <-> ";
            break;
          case ANGLE_OF_ATTACK:
            cout << "Angle of attack <-> ";
            break;
          case CST:
            cout << "Kulfan parameter number (CST) <-> ";
            break;
          case TRANSLATION:
            cout << "Translation design variable.";
            break;
          case SCALE:
            cout << "Scale design variable.";
            break;
          case NACA_4DIGITS:
            cout << "NACA four digits <-> ";
            break;
          case PARABOLIC:
            cout << "Parabolic <-> ";
            break;
          case AIRFOIL:
            cout << "Airfoil <-> ";
            break;
          case ROTATION:
            cout << "Rotation <-> ";
            break;
          case FFD_CONTROL_POINT:
            cout << "FFD (control point) <-> ";
            break;
          case FFD_NACELLE:
            cout << "FFD (nacelle) <-> ";
            break;
          case FFD_GULL:
            cout << "FFD (gull) <-> ";
            break;
          case FFD_TWIST:
            cout << "FFD (twist) <-> ";
            break;
          case FFD_ROTATION:
            cout << "FFD (rotation) <-> ";
            break;
          case FFD_CONTROL_SURFACE:
            cout << "FFD (control surface) <-> ";
            break;
          case FFD_CAMBER:
            cout << "FFD (camber) <-> ";
            break;
          case FFD_THICKNESS:
            cout << "FFD (thickness) -> ";
            break;
          case FFD_ANGLE_OF_ATTACK:
            cout << "FFD (angle of attack) <-> ";
            break;
        }

        for (iMarkerDV = 0; iMarkerDV < nMarkerDV; iMarkerDV++) {
          cout << markerDV[iMarkerDV];
          if (iMarkerDV < nMarkerDV - 1)
            cout << ", ";
          else
            cout << " <-> ";
        }

        for (iDVValue = 0; iDVValue < nDVValue[iDV]; iDVValue++) {
          cout << dvValue[iDV][iDVValue];
          if (iDVValue != nDVValue[iDV] - 1) cout << ", ";
        }
        cout << " <-> ";

        if ((designVariable[iDV] == NO_DEFORMATION) || (designVariable[iDV] == FFD_SETTING) ||
            (designVariable[iDV] == SCALE))
          nParamDV = 0;
        if ((designVariable[iDV] == ANGLE_OF_ATTACK) || (designVariable[iDV] == HICKS_HENNE_CAMBER)) nParamDV = 1;
        if ((designVariable[iDV] == FFD_CAMBER_2D) || (designVariable[iDV] == FFD_THICKNESS_2D) ||
            (designVariable[iDV] == HICKS_HENNE) || (designVariable[iDV] == PARABOLIC) ||
            (designVariable[iDV] == AIRFOIL) || (designVariable[iDV] == FFD_GULL) ||
            (designVariable[iDV] == FFD_ANGLE_OF_ATTACK))
          nParamDV = 2;
        if ((designVariable[iDV] == TRANSLATION) || (designVariable[iDV] == NACA_4DIGITS) ||
            (designVariable[iDV] == CST) || (designVariable[iDV] == SURFACE_BUMP) ||
            (designVariable[iDV] == FFD_CAMBER) || (designVariable[iDV] == FFD_THICKNESS))
          nParamDV = 3;
        if (designVariable[iDV] == FFD_CONTROL_POINT_2D) nParamDV = 5;
        if (designVariable[iDV] == ROTATION) nParamDV = 6;
        if ((designVariable[iDV] == FFD_CONTROL_POINT) || (designVariable[iDV] == FFD_ROTATION) ||
            (designVariable[iDV] == FFD_CONTROL_SURFACE))
          nParamDV = 7;
        if (designVariable[iDV] == FFD_TWIST) nParamDV = 8;

        for (unsigned short iParamDV = 0; iParamDV < nParamDV; iParamDV++) {
          if (iParamDV == 0) cout << "( ";

          if ((iParamDV == 0) &&
              ((designVariable[iDV] == NO_DEFORMATION) || (designVariable[iDV] == FFD_SETTING) ||
               (designVariable[iDV] == FFD_ANGLE_OF_ATTACK) || (designVariable[iDV] == FFD_CONTROL_POINT_2D) ||
               (designVariable[iDV] == FFD_CAMBER_2D) || (designVariable[iDV] == FFD_THICKNESS_2D) ||
               (designVariable[iDV] == FFD_CONTROL_POINT) || (designVariable[iDV] == FFD_NACELLE) ||
               (designVariable[iDV] == FFD_GULL) || (designVariable[iDV] == FFD_TWIST) ||
               (designVariable[iDV] == FFD_ROTATION) || (designVariable[iDV] == FFD_CONTROL_SURFACE) ||
               (designVariable[iDV] == FFD_CAMBER) || (designVariable[iDV] == FFD_THICKNESS)))
            cout << ffdTag[iDV];
          else
            cout << paramDV[iDV][iParamDV];

          if (iParamDV < nParamDV - 1)
            cout << ", ";
          else
            cout << " )" << endl;
        }

      }

      else if (designVariable[iDV] == NO_DEFORMATION) {
        cout << "No deformation of the numerical grid. Just output .su2 file." << endl;
      }

      else if (designVariable[iDV] == SCALE_GRID) {
        nParamDV = 0;
        cout << "Scaling of the volume grid by a constant factor." << endl;
      }

      else if (designVariable[iDV] == TRANSLATE_GRID) {
        nParamDV = 3;
        cout << "Rigid translation of the volume grid." << endl;
      }

      else if (designVariable[iDV] == ROTATE_GRID) {
        nParamDV = 6;
        cout << "Rigid rotation of the volume grid." << endl;
      }

      else if (designVariable[iDV] == FFD_SETTING) {
        cout << "Setting the FFD box structure." << endl;
        cout << "FFD boxes definition (FFD tag <-> degree <-> coord):" << endl;

        for (unsigned short iFFDBox = 0; iFFDBox < nFFDBox; iFFDBox++) {
          cout << tagFFDBox[iFFDBox] << " <-> ";

          for (unsigned short iDegreeFFD = 0; iDegreeFFD < 3; iDegreeFFD++) {
            if (iDegreeFFD == 0) cout << "( ";
            cout << degreeFFDBox[iFFDBox][iDegreeFFD];
            if (iDegreeFFD < 2)
              cout << ", ";
            else
              cout << " )";
          }

          cout << " <-> ";

          for (unsigned short iCoordFFD = 0; iCoordFFD < 24; iCoordFFD++) {
            if (iCoordFFD == 0) cout << "( ";
            cout << coordFFDBox[iFFDBox][iCoordFFD];
            if (iCoordFFD < 23)
              cout << ", ";
            else
              cout << " )" << endl;
          }
        }

      }

      else
        cout << endl;
    }
  }

  if (((software == Su2Component::SU2_CFD) && (continuousAdjoint || discreteAdjoint)) ||
      (software == Su2Component::SU2_DOT)) {
    cout << endl << "---------------- Design problem definition  ( Zone " << iZone << " ) ------------------" << endl;
    if (nObj == 1) {
      switch (kindObjFunc[0]) {
        case DRAG_COEFFICIENT:
          cout << "CD objective function";
          if (fixedCLMode) {
            cout << " using fixed CL mode, dCD/dCL = " << dCDDCL << "." << endl;
          } else {
            cout << "." << endl;
          }
          break;
        case LIFT_COEFFICIENT:
          cout << "CL objective function." << endl;
          break;
        case MOMENT_X_COEFFICIENT:
          cout << "CMx objective function" << endl;
          if (fixedCLMode) {
            cout << " using fixed CL mode, dCMx/dCL = " << dCMxDCL << "." << endl;
          } else {
            cout << "." << endl;
          }
          break;
        case MOMENT_Y_COEFFICIENT:
          cout << "CMy objective function" << endl;
          if (fixedCLMode) {
            cout << " using fixed CL mode, dCMy/dCL = " << dCMyDCL << "." << endl;
          } else {
            cout << "." << endl;
          }
          break;
        case MOMENT_Z_COEFFICIENT:
          cout << "CMz objective function" << endl;
          if (fixedCLMode) {
            cout << " using fixed CL mode, dCMz/dCL = " << dCMzDCL << "." << endl;
          } else {
            cout << "." << endl;
          }
          break;
        case INVERSE_DESIGN_PRESSURE:
          cout << "Inverse design (Cp) objective function." << endl;
          break;
        case INVERSE_DESIGN_HEATFLUX:
          cout << "Inverse design (Heat Flux) objective function." << endl;
          break;
        case SIDEFORCE_COEFFICIENT:
          cout << "Side force objective function." << endl;
          break;
        case EFFICIENCY:
          cout << "CL/CD objective function." << endl;
          break;
        case EQUIVALENT_AREA:
          cout << "Equivalent area objective function. CD weight: " << weightCd << "." << endl;
          break;
        case NEARFIELD_PRESSURE:
          cout << "Nearfield pressure objective function. CD weight: " << weightCd << "." << endl;
          break;
        case FORCE_X_COEFFICIENT:
          cout << "X-force objective function." << endl;
          break;
        case FORCE_Y_COEFFICIENT:
          cout << "Y-force objective function." << endl;
          break;
        case FORCE_Z_COEFFICIENT:
          cout << "Z-force objective function." << endl;
          break;
        case THRUST_COEFFICIENT:
          cout << "Thrust objective function." << endl;
          break;
        case TORQUE_COEFFICIENT:
          cout << "Torque efficiency objective function." << endl;
          break;
        case TOTAL_HEATFLUX:
          cout << "Total heat flux objective function." << endl;
          break;
        case MAXIMUM_HEATFLUX:
          cout << "Maximum heat flux objective function." << endl;
          break;
        case FIGURE_OF_MERIT:
          cout << "Rotor Figure of Merit objective function." << endl;
          break;
        case BUFFET_SENSOR:
          cout << "Buffet sensor objective function." << endl;
          break;
        case SURFACE_TOTAL_PRESSURE:
          cout << "Average total pressure objective function." << endl;
          break;
        case SURFACE_STATIC_PRESSURE:
          cout << "Average static pressure objective function." << endl;
          break;
        case SURFACE_STATIC_TEMPERATURE:
          cout << "Average static temperature objective function." << endl;
          break;
        case SURFACE_MASSFLOW:
          cout << "Mass flow rate objective function." << endl;
          break;
        case SURFACE_MACH:
          cout << "Mach number objective function." << endl;
          break;
        case CUSTOM_OBJFUNC:
          cout << "Custom objective function." << endl;
          break;
        case REFERENCE_GEOMETRY:
          cout << "Target geometry objective function." << endl;
          break;
        case REFERENCE_NODE:
          cout << "Target node displacement objective function." << endl;
          break;
        case VOLUME_FRACTION:
          cout << "Volume fraction objective function." << endl;
          break;
        case TOPOL_DISCRETENESS:
          cout << "Topology discreteness objective function." << endl;
          break;
        case TOPOL_COMPLIANCE:
          cout << "Topology compliance objective function." << endl;
          break;
        case STRESS_PENALTY:
          cout << "Stress penalty objective function." << endl;
          break;
        case ENTROPY_GENERATION:
          cout << "Entropy generation objective function." << endl;
          break;
      }
    } else {
      cout << "Weighted sum objective function." << endl;
    }
  }

  if (software == Su2Component::SU2_CFD) {
    auto printLimiterInfo = [&](const LIMITER kindLimiter, const su2double kappa) {
      cout << "Second order integration in space, with slope limiter.\n";
      if (rampMUSCL) {
        cout << "Ramping MUSCL sheme from first to second order starting at iter "
             << rampMUSCLParam.rampMUSCLCoeff[RampCoeff::INITIAL_VALUE] << ", ending at iter "
             << rampMUSCLParam.rampMUSCLCoeff[RampCoeff::FINAL_ITER] +
                    rampMUSCLParam.rampMUSCLCoeff[RampCoeff::INITIAL_VALUE]
             << ", updating every " << rampMUSCLParam.rampMUSCLCoeff[RampCoeff::UPDATE_FREQ] << " iterations." << endl;
        string musclRampType;
        switch (rampMUSCLParam.kindMUSCLRamp) {
          case MusclRampType::ITERATION:
            musclRampType = "linear";
            break;
          case MusclRampType::SMOOTH_FUNCTION:
            musclRampType = "cosine";
            break;
        }
        cout << "Ramp applied according to a " << musclRampType << " function, raised to the power "
             << rampMUSCLParam.rampMUSCLPower << "." << endl;
      }
      if (kappa != 0.0) cout << "U-MUSCL reconstruction, with coefficient: " << kappa << ".\n";
      switch (kindLimiter) {
        case LIMITER::NONE:
          cout << "No slope-limiting method. " << endl;
          break;
        case LIMITER::VENKATAKRISHNAN:
          cout << "Venkatakrishnan slope-limiting method, with constant: " << venkatLimiterCoeff << ".\n";
          cout << "The reference element size is: " << refElemLength << ". " << endl;
          break;
        case LIMITER::NISHIKAWA_R3:
          cout << "Nishikawa's R3 slope-limiting method, with constant: " << venkatLimiterCoeff << ".\n";
          cout << "The reference element size is: " << refElemLength << ". " << endl;
          break;
        case LIMITER::NISHIKAWA_R4:
          cout << "Nishikawa's R4 slope-limiting method, with constant: " << venkatLimiterCoeff << ".\n";
          cout << "The reference element size is: " << refElemLength << ". " << endl;
          break;
        case LIMITER::NISHIKAWA_R5:
          cout << "Nishikawa's R5 slope-limiting method, with constant: " << venkatLimiterCoeff << ".\n";
          cout << "The reference element size is: " << refElemLength << ". " << endl;
          break;
        case LIMITER::VENKATAKRISHNAN_WANG:
          cout << "Venkatakrishnan-Wang slope-limiting method, with constant: " << venkatLimiterCoeff << "." << endl;
          break;
        case LIMITER::BARTH_JESPERSEN:
          cout << "Barth-Jespersen slope-limiting method." << endl;
          break;
        case LIMITER::VAN_ALBADA_EDGE:
          cout << "Van Albada slope-limiting method implemented by edges." << endl;
          break;
        case LIMITER::SHARP_EDGES:
          cout << "Sharp edges slope-limiting method, with constant: " << venkatLimiterCoeff << ".\n";
          cout << "The reference element size is: " << refElemLength << ".\n";
          cout << "The reference sharp edge distance is: " << adjSharpLimiterCoeff * refElemLength * venkatLimiterCoeff
               << "." << endl;
          break;
        case LIMITER::WALL_DISTANCE:
          cout << "Wall distance slope-limiting method, with constant: " << venkatLimiterCoeff << ".\n";
          cout << "The reference element size is: " << refElemLength << ".\n";
          cout << "The reference wall distance is: " << adjSharpLimiterCoeff * refElemLength * venkatLimiterCoeff << "."
               << endl;
          break;
        default:
          SU2_MPI::Error("Unknown or invalid limiter type.", CURRENT_FUNCTION);
          break;
      }
    };

    cout << endl << "--------------- Space Numerical Integration ( Zone " << iZone << " ) ------------------" << endl;

    if ((kindSolver == MainSolver::EULER) || (kindSolver == MainSolver::NAVIER_STOKES) ||
        (kindSolver == MainSolver::RANS) || (kindSolver == MainSolver::INC_EULER) ||
        (kindSolver == MainSolver::INC_NAVIER_STOKES) || (kindSolver == MainSolver::INC_RANS) ||
        (kindSolver == MainSolver::NEMO_EULER) || (kindSolver == MainSolver::NEMO_NAVIER_STOKES) ||
        (kindSolver == MainSolver::DISC_ADJ_EULER) || (kindSolver == MainSolver::DISC_ADJ_NAVIER_STOKES) ||
        (kindSolver == MainSolver::DISC_ADJ_RANS)) {
      if (kindConvNumSchemeFlow == SPACE_CENTERED) {
        if (kindCenteredFlow == CENTERED::LAX) {
          cout << "Lax-Friedrich scheme (1st order in space) for the flow inviscid terms.\n";
          cout << "Lax viscous coefficients (1st): " << kappa1stFlow << ".\n";
          cout << "First order integration." << endl;
        } else if (kindCenteredFlow == CENTERED::LD2) {
          cout << "Low-Dissipation Low-Dispersion (LD2) scheme for the flow inviscid terms." << endl;
          if (!(kindSolver == MainSolver::INC_EULER || kindSolver == MainSolver::INC_NAVIER_STOKES ||
                kindSolver == MainSolver::INC_RANS))
            SU2_MPI::Error("LD2 scheme not yet implemented for the compressible flow solver.", CURRENT_FUNCTION);
          if (kindFluidModel != CONSTANT_DENSITY)
            SU2_MPI::Error("LD2 scheme available for constant density flows only.", CURRENT_FUNCTION);
          if (energyEquation)
            cout << "WARNING: Current implementation of the LD2 scheme not compatible with the energy equation. JST "
                    "employed in energy equation instead."
                 << endl;
        } else {
          cout << "Jameson-Schmidt-Turkel scheme (2nd order in space) for the flow inviscid terms.\n";
        }
        cout << "JST viscous coefficients (2nd & 4th): " << kappa2ndFlow << ", " << kappa4thFlow << ".\n";
        cout << "The method includes a grid stretching correction (p = 0.3)." << endl;
      }

      if (kindConvNumSchemeFlow == SPACE_UPWIND) {
        if (kindUpwindFlow == UPWIND::ROE)
          cout << "Roe (with entropy fix = " << entropyFixCoeff << ") solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::TURKEL) cout << "Roe-Turkel solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::AUSM) cout << "AUSM solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::HLLC) cout << "HLLC solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::SW) cout << "Steger-Warming solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::MSW)
          cout << "Modified Steger-Warming solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::L2ROE) cout << "L2ROE Low Mach ROE solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::LMROE) cout << "Rieper Low Mach ROE solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::SLAU)
          cout << "Simple Low-Dissipation AUSM solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::SLAU2)
          cout << "Simple Low-Dissipation AUSM 2 solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::FDS)
          cout << "Flux difference splitting (FDS) upwind scheme for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::AUSMPLUSUP) cout << "AUSM+-up solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::AUSMPLUSUP2) cout << "AUSM+-up2 solver for the flow inviscid terms." << endl;
        if (kindUpwindFlow == UPWIND::AUSMPLUSM) cout << "AUSM+M solver for the flow inviscid terms." << endl;

        if (kindSolver == MainSolver::EULER || kindSolver == MainSolver::DISC_ADJ_EULER ||
            kindSolver == MainSolver::NAVIER_STOKES || kindSolver == MainSolver::DISC_ADJ_NAVIER_STOKES ||
            kindSolver == MainSolver::RANS || kindSolver == MainSolver::DISC_ADJ_RANS) {
          switch (kindRoeLowDiss) {
            case NO_ROELOWDISS:
              cout << "Standard Roe without low-dissipation function." << endl;
              break;
            case NTS:
              cout << "Roe with NTS low-dissipation function." << endl;
              break;
            case FD:
              cout << "Roe with DDES's FD low-dissipation function." << endl;
              break;
            case NTS_DUCROS:
              cout << "Roe with NTS low-dissipation function + Ducros shock sensor." << endl;
              break;
            case FD_DUCROS:
              cout << "Roe with DDES's FD low-dissipation function + Ducros shock sensor." << endl;
              break;
          }
        }

        if (musclFlow) {
          printLimiterInfo(kindSlopeLimitFlow, musclKappaFlow);
        } else {
          cout << "First order integration in space." << endl;
        }
      }
    }

    if ((kindSolver == MainSolver::RANS) || (kindSolver == MainSolver::DISC_ADJ_RANS)) {
      if (kindConvNumSchemeTurb == SPACE_UPWIND) {
        if (kindUpwindTurb == UPWIND::SCALAR_UPWIND) cout << "Scalar upwind solver for the turbulence model." << endl;
        if (musclTurb) {
          printLimiterInfo(kindSlopeLimitTurb, musclKappaTurb);
        } else {
          cout << "First order integration in space." << endl;
        }
      }
    }

    if ((kindSolver == MainSolver::ADJ_EULER) || (kindSolver == MainSolver::ADJ_NAVIER_STOKES) ||
        (kindSolver == MainSolver::ADJ_RANS)) {
      if (kindConvNumSchemeAdjFlow == SPACE_CENTERED) {
        if (kindCenteredAdjFlow == CENTERED::JST) {
          cout << "Jameson-Schmidt-Turkel scheme for the adjoint inviscid terms." << endl;
          cout << "JST viscous coefficients (1st, 2nd, & 4th): " << kappa1stAdjFlow << ", " << kappa2ndAdjFlow << ", "
               << kappa4thAdjFlow << "." << endl;
          cout << "The method includes a grid stretching correction (p = 0.3)." << endl;
          cout << "Second order integration." << endl;
        }
        if (kindCenteredAdjFlow == CENTERED::LAX) {
          cout << "Lax-Friedrich scheme for the adjoint inviscid terms." << endl;
          cout << "First order integration." << endl;
        }
      }

      if (kindConvNumSchemeAdjFlow == SPACE_UPWIND) {
        if (kindUpwindAdjFlow == UPWIND::ROE)
          cout << "Roe (with entropy fix = " << entropyFixCoeff << ") solver for the adjoint inviscid terms." << endl;
        if (musclAdjFlow) {
          printLimiterInfo(kindSlopeLimitAdjFlow, musclKappaAdjFlow);
        } else {
          cout << "First order integration." << endl;
        }
      }

      cout << "The reference sharp edge distance is: " << adjSharpLimiterCoeff * refElemLength * venkatLimiterCoeff
           << ". " << endl;
    }

    if ((kindSolver == MainSolver::ADJ_RANS) && (!frozenViscCont)) {
      if (kindConvNumSchemeAdjTurb == SPACE_UPWIND) {
        if (kindUpwindTurb == UPWIND::SCALAR_UPWIND)
          cout << "Scalar upwind solver for the adjoint turbulence model." << endl;
        if (musclAdjTurb) {
          printLimiterInfo(kindSlopeLimitAdjTurb, 0.0);
        } else {
          cout << "First order integration." << endl;
        }
      }
    }

    if ((kindSolver == MainSolver::NAVIER_STOKES) || (kindSolver == MainSolver::RANS) ||
        (kindSolver == MainSolver::INC_NAVIER_STOKES) || (kindSolver == MainSolver::INC_RANS) ||
        (kindSolver == MainSolver::NEMO_NAVIER_STOKES) || (kindSolver == MainSolver::DISC_ADJ_INC_NAVIER_STOKES) ||
        (kindSolver == MainSolver::DISC_ADJ_INC_RANS) || (kindSolver == MainSolver::DISC_ADJ_NAVIER_STOKES) ||
        (kindSolver == MainSolver::DISC_ADJ_RANS)) {
      cout << "Average of gradients with correction (viscous flow terms)." << endl;
    }

    if ((kindSolver == MainSolver::ADJ_NAVIER_STOKES) || (kindSolver == MainSolver::ADJ_RANS)) {
      cout << "Average of gradients with correction (viscous adjoint terms)." << endl;
    }

    if ((kindSolver == MainSolver::RANS) || (kindSolver == MainSolver::DISC_ADJ_RANS) ||
        (kindSolver == MainSolver::INC_RANS) || (kindSolver == MainSolver::DISC_ADJ_INC_RANS)) {
      cout << "Average of gradients with correction (viscous turbulence terms)." << endl;
    }

    if ((kindSolver == MainSolver::ADJ_RANS) && (!frozenViscCont)) {
      cout << "Average of gradients with correction (2nd order) for computation of adjoint viscous turbulence terms."
           << endl;
      if (kindTimeIntSchemeAdjTurb == EULER_IMPLICIT)
        cout << "Euler implicit method for the turbulent adjoint equation." << endl;
    }

    if (kindSolver != MainSolver::FEM_EULER && kindSolver != MainSolver::FEM_NAVIER_STOKES &&
        kindSolver != MainSolver::FEM_RANS && kindSolver != MainSolver::FEM_LES &&
        kindSolver != MainSolver::DISC_ADJ_FEM_EULER && kindSolver != MainSolver::DISC_ADJ_FEM_NS &&
        kindSolver != MainSolver::DISC_ADJ_FEM_RANS) {
      if (!fea) {
        switch (kindGradientMethodRecon) {
          case GREEN_GAUSS:
            cout << "Gradient for upwind reconstruction: Green-Gauss." << endl;
            break;
          case LEAST_SQUARES:
            cout << "Gradient for upwind reconstruction: unweighted Least-Squares." << endl;
            break;
          case WEIGHTED_LEAST_SQUARES:
            cout << "Gradient for upwind reconstruction: inverse-distance weighted Least-Squares." << endl;
            break;
        }
        switch (kindGradientMethod) {
          case GREEN_GAUSS:
            cout << "Gradient for viscous and source terms: Green-Gauss." << endl;
            break;
          case LEAST_SQUARES:
            cout << "Gradient for viscous and source terms: unweighted Least-Squares." << endl;
            break;
          case WEIGHTED_LEAST_SQUARES:
            cout << "Gradient for viscous and source terms: inverse-distance weighted Least-Squares." << endl;
            break;
        }
      } else {
        cout << "Spatial discretization using the Finite Element Method." << endl;
      }
    }

    if (kindSolver == MainSolver::FEM_EULER || kindSolver == MainSolver::FEM_NAVIER_STOKES ||
        kindSolver == MainSolver::FEM_RANS || kindSolver == MainSolver::FEM_LES ||
        kindSolver == MainSolver::DISC_ADJ_FEM_EULER || kindSolver == MainSolver::DISC_ADJ_FEM_NS ||
        kindSolver == MainSolver::DISC_ADJ_FEM_RANS) {
      if (kindFEMFlow == DG) {
        cout << "Discontinuous Galerkin Finite element solver" << endl;

        switch (riemannSolverFEM) {
          case UPWIND::ROE:
            cout << "Roe (with entropy fix) solver for inviscid fluxes over the faces" << endl;
            break;
          case UPWIND::LAX_FRIEDRICH:
            cout << "Lax-Friedrich solver for inviscid fluxes over the faces" << endl;
            break;
          case UPWIND::AUSM:
            cout << "AUSM solver inviscid fluxes over the faces" << endl;
            break;
          case UPWIND::HLLC:
            cout << "HLLC solver inviscid fluxes over the faces" << endl;
            break;
          default:
            break;
        }

        if (kindSolver != MainSolver::FEM_EULER && kindSolver != MainSolver::DISC_ADJ_FEM_EULER) {
          cout << "Theta symmetrizing terms interior penalty: " << thetaInteriorPenaltyDGFEM << endl;
        }
      }

      cout << "Quadrature factor for elements with constant Jacobian:     " << quadratureFactorStraight << endl;
      cout << "Quadrature factor for elements with non-constant Jacobian: " << quadratureFactorCurved << endl;

      cout << "Byte alignment matrix multiplications:      " << byteAlignmentMatMul << endl;
      cout << "Padded matrix size for optimal performance: " << sizeMatMulPadding << endl;
    }

    cout << endl << "--------------- Time Numerical Integration  ( Zone " << iZone << " ) ------------------" << endl;

    if (!fea) {
      switch (timeMarching) {
        case TimeMarching::STEADY:
          cout << "Local time stepping (steady state simulation)." << endl;
          break;

        case TimeMarching::TIME_STEPPING:
          cout << "Unsteady simulation using a time stepping strategy." << endl;
          if (unstCFL != 0.0) {
            cout << "Time step computed by the code. Unsteady CFL number: " << unstCFL << "." << endl;
            if (deltaUnstTime != 0.0) {
              cout << "Synchronization time provided by the user (s): " << deltaUnstTime << "." << endl;
            }
          } else
            cout << "Unsteady time step provided by the user (s): " << deltaUnstTime << "." << endl;
          break;

        case TimeMarching::DT_STEPPING_1ST:
        case TimeMarching::DT_STEPPING_2ND:
          if (timeMarching == TimeMarching::DT_STEPPING_1ST)
            cout << "Unsteady simulation, dual time stepping strategy (first order in time)." << endl;
          if (timeMarching == TimeMarching::DT_STEPPING_2ND)
            cout << "Unsteady simulation, dual time stepping strategy (second order in time)." << endl;
          if (unstCFL != 0.0)
            cout << "Time step computed by the code. Unsteady CFL number: " << unstCFL << "." << endl;
          else
            cout << "Unsteady time step provided by the user (s): " << deltaUnstTime << "." << endl;
          break;

        default:
          break;
      }
    } else {
      if (timeDomain) {
        cout << "Dynamic structural analysis." << endl;
        cout << "Time step provided by the user for the dynamic analysis(s): " << timeStep << "." << endl;
      } else {
        cout << "Static structural analysis." << endl;
      }
    }

    if ((kindSolver == MainSolver::EULER) || (kindSolver == MainSolver::NAVIER_STOKES) ||
        (kindSolver == MainSolver::RANS) || (kindSolver == MainSolver::INC_EULER) ||
        (kindSolver == MainSolver::INC_NAVIER_STOKES) || (kindSolver == MainSolver::INC_RANS) ||
        (kindSolver == MainSolver::NEMO_EULER) || (kindSolver == MainSolver::NEMO_NAVIER_STOKES) ||
        (kindSolver == MainSolver::DISC_ADJ_INC_EULER) || (kindSolver == MainSolver::DISC_ADJ_INC_NAVIER_STOKES) ||
        (kindSolver == MainSolver::DISC_ADJ_INC_RANS) || (kindSolver == MainSolver::DISC_ADJ_EULER) ||
        (kindSolver == MainSolver::DISC_ADJ_NAVIER_STOKES) || (kindSolver == MainSolver::DISC_ADJ_RANS) ||
        (kindSolver == MainSolver::DISC_ADJ_FEM_EULER) || (kindSolver == MainSolver::DISC_ADJ_FEM_NS) ||
        (kindSolver == MainSolver::DISC_ADJ_FEM_RANS)) {
      switch (kindTimeIntSchemeFlow) {
        case RUNGE_KUTTA_EXPLICIT:
          cout << "Runge-Kutta explicit method for the flow equations." << endl;
          cout << "Number of steps: " << nRKStep << endl;
          cout << "Alpha coefficients: ";
          for (unsigned short iRKStep = 0; iRKStep < nRKStep; iRKStep++) {
            cout << "\t" << rkAlphaStep[iRKStep];
          }
          cout << endl;
          break;
        case EULER_EXPLICIT:
          cout << "Euler explicit method for the flow equations." << endl;
          break;
        case EULER_IMPLICIT:
          cout << "Euler implicit method for the flow equations." << endl;
          if (kindFluidModel == MUTATIONPP)
            SU2_MPI::Error("Implicit time scheme is not yet implemented with Mutation++. Use EULER_EXPLICIT.",
                           CURRENT_FUNCTION);
          switch (kindLinearSolver) {
            case BCGSTAB:
            case FGMRES:
            case RESTARTED_FGMRES:
              if (kindLinearSolver == BCGSTAB) {
                cout << "BCGSTAB is used for solving the linear system." << endl;
              } else {
                const std::string name = kindLinearSolver == FGCRODR ? "FGCRODR" : "FGMRES";
                if (kindLinearSolverInner == LinearSolverInner::BCGSTAB) {
                  cout << "Nested " << name << " (with inner BiCGSTAB) is used for solving the linear system." << endl;
                } else {
                  cout << name << " is used for solving the linear system." << endl;
                }
              }
              switch (kindLinearSolverPrec) {
                case ILU:
                  cout << "Using ILU(" << iluOptions.fillIn << ") preconditioning." << endl;
                  break;
                case LINELET:
                  cout << "Using linelet preconditioning." << endl;
                  break;
                case LU_SGS:
                  cout << "Using LU-SGS preconditioning." << endl;
                  break;
                case Q_LU_SGS:
                  cout << "Using LU-SGS preconditioning with matrix quantization." << endl;
                  break;
                case JACOBI:
                  cout << "Using Jacobi preconditioning." << endl;
                  break;
                case Q_JACOBI:
                  cout << "Using Jacobi preconditioning with matrix quantization." << endl;
                  break;
              }
              break;
            case SMOOTHER:
              switch (kindLinearSolverPrec) {
                case ILU:
                  cout << "A ILU(" << iluOptions.fillIn << ")";
                  break;
                case LINELET:
                  cout << "A Linelet";
                  break;
                case LU_SGS:
                  cout << "A LU-SGS";
                  break;
                case Q_LU_SGS:
                  cout << "A quantized LU-SGS";
                  break;
                case JACOBI:
                  cout << "A Jacobi";
                  break;
                case Q_JACOBI:
                  cout << "A quantized Jacobi";
                  break;
              }
              cout << " method is used for smoothing the linear system." << endl;
              break;
          }
          cout << "Convergence criteria of the linear solver: " << linearSolverError << "." << endl;
          cout << "Max number of linear iterations: " << linearSolverIter << "." << endl;
          break;
        case CLASSICAL_RK4_EXPLICIT:
          cout << "Classical RK4 explicit method for the flow equations." << endl;
          cout << "Number of steps: " << 4 << endl;
          cout << "Time coefficients: {0.5, 0.5, 1, 1}" << endl;
          cout << "Function coefficients: {1/6, 1/3, 1/3, 1/6}" << endl;
          break;
      }
    }

    if (fea) {
      switch (kindTimeIntSchemeFEA) {
        case StructTimeInt::GENERALIZED_ALPHA:
          cout << "Generalized-alpha method." << endl;
          break;
        case StructTimeInt::NEWMARK_IMPLICIT:
          if (timeDomain) cout << "Newmark implicit method for the structural time integration." << endl;
          switch (kindLinearSolver) {
            case BCGSTAB:
              cout << "BCGSTAB is used for solving the linear system." << endl;
              cout << "Convergence criteria of the linear solver: " << linearSolverError << "." << endl;
              cout << "Max number of iterations: " << linearSolverIter << "." << endl;
              break;
            case FGMRES:
            case RESTARTED_FGMRES:
              cout << "FGMRES is used for solving the linear system." << endl;
              cout << "Convergence criteria of the linear solver: " << linearSolverError << "." << endl;
              cout << "Max number of iterations: " << linearSolverIter << "." << endl;
              if (kindLinearSolverInner == LinearSolverInner::BCGSTAB)
                cout << "Nested BiCGSTAB is used as the inner solver." << endl;
              break;
            case FGCRODR:
              cout << "FGCRODR is used for solving the linear system." << endl;
              cout << "Convergence criteria of the linear solver: " << linearSolverError << "." << endl;
              cout << "Max number of iterations: " << linearSolverIter << "." << endl;
              break;
            case CONJUGATE_GRADIENT:
              cout << "A Conjugate Gradient method is used for solving the linear system." << endl;
              cout << "Convergence criteria of the linear solver: " << linearSolverError << "." << endl;
              cout << "Max number of iterations: " << linearSolverIter << "." << endl;
              break;
          }
          break;
      }
    }

    if ((kindSolver == MainSolver::ADJ_EULER) || (kindSolver == MainSolver::ADJ_NAVIER_STOKES) ||
        (kindSolver == MainSolver::ADJ_RANS)) {
      switch (kindTimeIntSchemeAdjFlow) {
        case RUNGE_KUTTA_EXPLICIT:
          cout << "Runge-Kutta explicit method for the adjoint equations." << endl;
          cout << "Number of steps: " << nRKStep << endl;
          cout << "Alpha coefficients: ";
          for (unsigned short iRKStep = 0; iRKStep < nRKStep; iRKStep++) {
            cout << "\t" << rkAlphaStep[iRKStep];
          }
          cout << endl;
          break;
        case EULER_EXPLICIT:
          cout << "Euler explicit method for the adjoint equations." << endl;
          break;
        case EULER_IMPLICIT:
          cout << "Euler implicit method for the adjoint equations." << endl;
          break;
      }
    }

    if (kindSolver == MainSolver::FEM_EULER || kindSolver == MainSolver::FEM_NAVIER_STOKES ||
        kindSolver == MainSolver::FEM_RANS || kindSolver == MainSolver::FEM_LES) {
      switch (kindTimeIntSchemeFEMFlow) {
        case RUNGE_KUTTA_EXPLICIT:
          cout << "Runge-Kutta explicit method for the flow equations." << endl;
          cout << "Number of steps: " << nRKStep << endl;
          cout << "Alpha coefficients: ";
          for (unsigned short iRKStep = 0; iRKStep < nRKStep; iRKStep++) {
            cout << "\t" << rkAlphaStep[iRKStep];
          }
          cout << endl;
          break;
        case CLASSICAL_RK4_EXPLICIT:
          cout << "Classical RK4 explicit method for the flow equations." << endl;
          cout << "Number of steps: " << 4 << endl;
          cout << "Time coefficients: {0.5, 0.5, 1, 1}" << endl;
          cout << "Function coefficients: {1/6, 1/3, 1/3, 1/6}" << endl;
          break;

        case ADER_DG:
          if (nLevelsTimeAccurateLTS == 1)
            cout << "ADER-DG for the flow equations with global time stepping." << endl;
          else
            cout << "ADER-DG for the flow equations with " << nLevelsTimeAccurateLTS
                 << " levels for time accurate local time stepping." << endl;

          switch (kindADERPredictor) {
            case ADER_ALIASED_PREDICTOR:
              cout << "An aliased approach is used in the predictor step. " << endl;
              break;
            case ADER_NON_ALIASED_PREDICTOR:
              cout << "A non-aliased approach is used in the predictor step. " << endl;
              break;
          }
          cout << "Number of time DOFs ADER-DG predictor step: " << nTimeDOFsADERDG << endl;
          cout << "Location of time DOFs ADER-DG on the interval [-1,1]: ";
          for (unsigned short iDOF = 0; iDOF < nTimeDOFsADERDG; iDOF++) {
            cout << "\t" << timeDOFsADERDG[iDOF];
          }
          cout << endl;
          cout << "Time quadrature factor for ADER-DG: " << quadratureFactorTimeADERDG << endl;
          cout << "Number of time integration points ADER-DG: " << nTimeIntegrationADERDG << endl;
          cout << "Location of time integration points ADER-DG on the interval [-1,1]: ";
          for (unsigned short iDOF = 0; iDOF < nTimeIntegrationADERDG; iDOF++) {
            cout << "\t" << timeIntegrationADERDG[iDOF];
          }
          cout << endl;
          cout << "Weights of time integration points ADER-DG on the interval [-1,1]: ";
          for (unsigned short iDOF = 0; iDOF < nTimeIntegrationADERDG; iDOF++) {
            cout << "\t" << weightsIntegrationADERDG[iDOF];
          }
          cout << endl;
          break;
      }
    }

    if (nMGLevels != 0) {
      if (kindMGCycle == MgCycle::V) cout << "V Multigrid Cycle, with " << nMGLevels << " multigrid levels." << endl;
      if (kindMGCycle == MgCycle::W) cout << "W Multigrid Cycle, with " << nMGLevels << " multigrid levels." << endl;
      if (kindMGCycle == MgCycle::FULL)
        cout << "Full Multigrid Cycle, with " << nMGLevels << " multigrid levels." << endl;

      cout << "Damping factor for the residual restriction: " << dampResRestric << "." << endl;
      cout << "Damping factor for the correction prolongation: " << dampCorrecProlong << "." << endl;
    }

    if ((kindSolver != MainSolver::FEM_ELASTICITY) && (kindSolver != MainSolver::DISC_ADJ_FEM)) {
      if (!cflAdapt)
        cout << "No CFL adaptation." << endl;
      else
        cout << "CFL adaptation. Factor down: " << cflAdaptParam[0] << ", factor up: " << cflAdaptParam[1]
             << ",\n                lower limit: " << cflAdaptParam[2] << ", upper limit: " << cflAdaptParam[3]
             << ",\n                acceptable linear residual: " << cflAdaptParam[4]
             << "'\n                starting iteration: " << cflAdaptParam[5] << "." << endl;

      if (nMGLevels != 0) {
        PrintingToolbox::CTablePrinter mgTable(&std::cout);

        mgTable.AddColumn("MG Level", 10);
        mgTable.AddColumn("Presmooth", 10);
        mgTable.AddColumn("PostSmooth", 10);
        mgTable.AddColumn("CorrectSmooth", 10);
        mgTable.AddColumn("CFL Scaling", 12);
        mgTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
        mgTable.PrintHeader();
        for (unsigned short iLevel = 0; iLevel < nMGLevels + 1; iLevel++) {
          const string cflStr = (iLevel == 0) ? "-" : std::to_string(mgOptions.mgCflScaling[iLevel - 1]).substr(0, 6);
          mgTable << iLevel << mgOptions.mgPreSmooth[iLevel] << mgOptions.mgPostSmooth[iLevel]
                  << mgOptions.mgCorrecSmooth[iLevel] << cflStr;
        }
        mgTable.PrintFooter();
      }
      if (timeMarching != TimeMarching::TIME_STEPPING) {
        cout << "Courant-Friedrichs-Lewy number:   ";
        cout.precision(3);
        cout.width(6);
        cout << cfl[0];
        cout << endl;
      }
    }

    if ((kindSolver == MainSolver::RANS) || (kindSolver == MainSolver::DISC_ADJ_RANS) ||
        (kindSolver == MainSolver::INC_RANS) || (kindSolver == MainSolver::DISC_ADJ_INC_RANS))
      if (kindTimeIntSchemeTurb == EULER_IMPLICIT)
        cout << "Euler implicit time integration for the turbulence model." << endl;
  }

  if (software == Su2Component::SU2_CFD) {
    cout << endl << "------------------ Convergence Criteria  ( Zone " << iZone << " ) ---------------------" << endl;

    cout << "Maximum number of solver subiterations: " << nInnerIter << "." << endl;
    if (multizoneProblem) cout << "Maximum number of solver outer iterations: " << nOuterIter << "." << endl;
    if (timeDomain) cout << "Maximum number of physical time-steps: " << nTimeIter << "." << endl;

    cout << "Begin convergence monitoring at iteration " << startConvIter << "." << endl;
    cout << "Residual minimum value: 1e" << minLogResidual << "." << endl;
    cout << "Cauchy series min. value: " << cauchyEps << "." << endl;
    cout << "Number of Cauchy elements: " << cauchyElems << "." << endl;
    if (cauchyElems < 1) {
      SU2_MPI::Error(to_string(cauchyElems) +
                         string(" Cauchy elements are no viable input. Please check your configuration file."),
                     CURRENT_FUNCTION);
    }
    cout << "Begin windowed time average at iteration " << startWindowIteration << "." << endl;

    if (wndCauchyCrit) {
      cout << "Begin time convergence monitoring at iteration " << wndStartConvIter + startWindowIteration << "."
           << endl;
      cout << "Time cauchy series min. value: " << wndCauchyEps << "." << endl;
      cout << "Number of Cauchy elements: " << wndCauchyElems << "." << endl;
      if (wndCauchyElems < 1) {
        SU2_MPI::Error(to_string(wndCauchyElems) +
                           string(" Cauchy elements are no viable input. Please check your configuration file."),
                       CURRENT_FUNCTION);
      }
    }
  }

  cout << endl << "-------------------- Output Information ( Zone " << iZone << " ) ----------------------" << endl;

  if (software == Su2Component::SU2_CFD) {
    if (nVolumeOutputFiles != 0) {
      cout << "File writing frequency: " << endl;
      PrintingToolbox::CTablePrinter fileFreqTable(&std::cout);
      fileFreqTable.AddColumn("File", 25);
      fileFreqTable.AddColumn("Frequency", 10);
      fileFreqTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
      fileFreqTable.PrintHeader();

      for (auto iFreq = 0; iFreq < nVolumeOutputFiles; iFreq++) {
        /*--- find the key belonging to the value in the map---*/
        for (auto& it : OUTPUT_MAP) {
          if (it.second == volumeOutputFiles[iFreq]) {
            fileFreqTable << it.first << volumeOutputFrequencies[iFreq];
            break;
          }
        }
      }

      fileFreqTable.PrintFooter();
    }

    cout << "Writing the convergence history file every " << historyWrtFreq[2] << " inner iterations." << endl;
    if (multizoneProblem) {
      cout << "Writing the convergence history file every " << historyWrtFreq[1] << " outer iterations." << endl;
    }
    if (timeDomain) {
      cout << "Writing the convergence history file every " << historyWrtFreq[0] << " time iterations." << endl;
    }
    cout << "Writing the screen convergence history every " << screenWrtFreq[2] << " inner iterations." << endl;
    if (multizoneProblem) {
      cout << "Writing the screen convergence history every " << screenWrtFreq[1] << " outer iterations." << endl;
    }
    if (timeDomain) {
      cout << "Writing the screen convergence history every " << screenWrtFreq[0] << " time iterations." << endl;
    }

    switch (tabFileFormat) {
      case TabOutput::TAB_CSV:
        cout << "The tabular file format is CSV (.csv)." << endl;
        break;
      case TabOutput::TAB_TECPLOT:
        cout << "The tabular file format is Tecplot (.dat)." << endl;
        break;
    }

    cout << "Convergence history file name: " << convFileName << "." << endl;

    cout << "Forces breakdown file name: " << breakdownFileName << "." << endl;

    if (!continuousAdjoint && !discreteAdjoint) {
      cout << "Surface file name: " << surfCoeffFileName << "." << endl;
      cout << "Volume file name: " << volumeFileName << "." << endl;
      cout << "Restart file name: " << restartFileName << "." << endl;
    }

    if (continuousAdjoint || discreteAdjoint) {
      cout << "Adjoint solution file name: " << solutionAdjFileName << "." << endl;
      cout << "Restart adjoint file name: " << restartAdjFileName << "." << endl;
      cout << "Adjoint variables file name: " << adjFileName << "." << endl;
      cout << "Surface adjoint file name: " << surfAdjCoeffFileName << "." << endl;
    }
  }

  if (software == Su2Component::SU2_SOL) {
    switch (tabFileFormat) {
      case TabOutput::TAB_CSV:
        cout << "The tabular file format is CSV (.csv)." << endl;
        break;
      case TabOutput::TAB_TECPLOT:
        cout << "The tabular file format is Tecplot (.dat)." << endl;
        break;
    }
    cout << "Flow variables file name: " << volumeFileName << "." << endl;
  }

  if (software == Su2Component::SU2_DEF) {
    cout << "Output mesh file name: " << GetMeshOutFileName() << GetMeshOutFileExtension() << ". " << endl;
    switch (GetDeformStiffnessType()) {
      case INVERSE_VOLUME:
        cout << "Cell stiffness scaled by inverse of the cell volume." << endl;
        break;
      case SOLID_WALL_DISTANCE:
        cout << "Cell stiffness scaled by distance to nearest solid surface." << endl;
        break;
      case CONSTANT_STIFFNESS:
        cout << "Imposing constant cell stiffness." << endl;
        break;
    }
  }

  if (software == Su2Component::SU2_DOT) {
    if (discreteAdjoint) {
      cout << "Output Volume Sensitivity file name: " << volSensFileName << ". " << endl;
      cout << "Output Surface Sensitivity file name: " << surfSensFileName << ". " << endl;
    }
    cout << "Output gradient file name: " << objFuncGradFileName << ". " << endl;
  }

  cout << endl << "------------- Config File Boundary Information ( Zone " << iZone << " ) ---------------" << endl;

  PrintingToolbox::CTablePrinter boundaryTable(&std::cout);
  boundaryTable.AddColumn("Marker Type", 35);
  boundaryTable.AddColumn("Marker Name", 35);

  boundaryTable.PrintHeader();

  if (nMarkerEuler != 0) {
    boundaryTable << "Euler wall";
    for (iMarkerEuler = 0; iMarkerEuler < nMarkerEuler; iMarkerEuler++) {
      boundaryTable << markerEuler[iMarkerEuler];
      if (iMarkerEuler < nMarkerEuler - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerFarField != 0) {
    boundaryTable << "Far-field";
    for (iMarkerFarField = 0; iMarkerFarField < nMarkerFarField; iMarkerFarField++) {
      boundaryTable << markerFarField[iMarkerFarField];
      if (iMarkerFarField < nMarkerFarField - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerSymWall != 0) {
    boundaryTable << "Symmetry plane";
    for (iMarkerSymWall = 0; iMarkerSymWall < nMarkerSymWall; iMarkerSymWall++) {
      boundaryTable << markerSymWall[iMarkerSymWall];
      if (iMarkerSymWall < nMarkerSymWall - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerPerBound != 0) {
    boundaryTable << "Periodic boundary";
    for (iMarkerPerBound = 0; iMarkerPerBound < nMarkerPerBound; iMarkerPerBound++) {
      boundaryTable << markerPerBound[iMarkerPerBound];
      if (iMarkerPerBound < nMarkerPerBound - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerNearFieldBound != 0) {
    boundaryTable << "Near-field boundary";
    for (iMarkerNearFieldBound = 0; iMarkerNearFieldBound < nMarkerNearFieldBound; iMarkerNearFieldBound++) {
      boundaryTable << markerNearFieldBound[iMarkerNearFieldBound];
      if (iMarkerNearFieldBound < nMarkerNearFieldBound - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerDeformMesh != 0) {
    boundaryTable << "Deformable mesh boundary";
    for (iMarkerDeformMesh = 0; iMarkerDeformMesh < nMarkerDeformMesh; iMarkerDeformMesh++) {
      boundaryTable << markerDeformMesh[iMarkerDeformMesh];
      if (iMarkerDeformMesh < nMarkerDeformMesh - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerDeformMeshSymPlane != 0) {
    boundaryTable << "Symmetric deformable mesh boundary";
    for (iMarkerDeformMeshSymPlane = 0; iMarkerDeformMeshSymPlane < nMarkerDeformMeshSymPlane;
         iMarkerDeformMeshSymPlane++) {
      boundaryTable << markerDeformMeshSymPlane[iMarkerDeformMeshSymPlane];
      if (iMarkerDeformMeshSymPlane < nMarkerDeformMeshSymPlane - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerDeformMeshInternal != 0) {
    boundaryTable << "Internal freely deformable mesh boundary";
    for (iMarkerDeformMeshInternal = 0; iMarkerDeformMeshInternal < nMarkerDeformMeshInternal;
         iMarkerDeformMeshInternal++) {
      boundaryTable << markerDeformMeshInternal[iMarkerDeformMeshInternal];
      if (iMarkerDeformMeshInternal < nMarkerDeformMeshInternal - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerFluidLoad != 0) {
    boundaryTable << "Fluid loads boundary";
    for (iMarkerFluidLoad = 0; iMarkerFluidLoad < nMarkerFluidLoad; iMarkerFluidLoad++) {
      boundaryTable << markerFluidLoad[iMarkerFluidLoad];
      if (iMarkerFluidLoad < nMarkerFluidLoad - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerFluidInterfaceBound != 0) {
    boundaryTable << "Fluid interface boundary";
    for (iMarkerFluidInterfaceBound = 0; iMarkerFluidInterfaceBound < nMarkerFluidInterfaceBound;
         iMarkerFluidInterfaceBound++) {
      boundaryTable << markerFluidInterfaceBound[iMarkerFluidInterfaceBound];
      if (iMarkerFluidInterfaceBound < nMarkerFluidInterfaceBound - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerInternal != 0) {
    boundaryTable << "Internal boundary";
    for (iMarkerInternal = 0; iMarkerInternal < nMarkerInternal; iMarkerInternal++) {
      boundaryTable << markerInternal[iMarkerInternal];
      if (iMarkerInternal < nMarkerInternal - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerInlet != 0) {
    boundaryTable << "Inlet boundary";
    for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++) {
      boundaryTable << markerInlet[iMarkerInlet];
      if (iMarkerInlet < nMarkerInlet - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerInletSpecies != 0) {
    boundaryTable << "Species Inlet boundary";
    for (iMarkerInlet = 0; iMarkerInlet < nMarkerInletSpecies; iMarkerInlet++) {
      boundaryTable << markerInletSpecies[iMarkerInlet];
      if (iMarkerInlet < nMarkerInletSpecies - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerRiemann != 0) {
    boundaryTable << "Riemann boundary";
    for (iMarkerRiemann = 0; iMarkerRiemann < nMarkerRiemann; iMarkerRiemann++) {
      boundaryTable << markerRiemann[iMarkerRiemann];
      if (iMarkerRiemann < nMarkerRiemann - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerGiles != 0) {
    boundaryTable << "Giles boundary";
    for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++) {
      boundaryTable << markerGiles[iMarkerGiles];
      if (iMarkerGiles < nMarkerGiles - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerMixingPlaneInterface != 0) {
    boundaryTable << "MixingPlane boundary";
    for (iMarkerMixingPlaneInterface = 0; iMarkerMixingPlaneInterface < nMarkerMixingPlaneInterface;
         iMarkerMixingPlaneInterface++) {
      boundaryTable << markerMixingPlaneInterface[iMarkerMixingPlaneInterface];
      if (iMarkerMixingPlaneInterface < nMarkerMixingPlaneInterface - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerEngineInflow != 0) {
    boundaryTable << "Engine inflow boundary";
    for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++) {
      boundaryTable << markerEngineInflow[iMarkerEngineInflow];
      if (iMarkerEngineInflow < nMarkerEngineInflow - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerEngineExhaust != 0) {
    boundaryTable << "Engine exhaust boundary";
    for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++) {
      boundaryTable << markerEngineExhaust[iMarkerEngineExhaust];
      if (iMarkerEngineExhaust < nMarkerEngineExhaust - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerSupersonicInlet != 0) {
    boundaryTable << "Supersonic inlet boundary";
    for (iMarkerSupersonicInlet = 0; iMarkerSupersonicInlet < nMarkerSupersonicInlet; iMarkerSupersonicInlet++) {
      boundaryTable << markerSupersonicInlet[iMarkerSupersonicInlet];
      if (iMarkerSupersonicInlet < nMarkerSupersonicInlet - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerSupersonicOutlet != 0) {
    boundaryTable << "Supersonic outlet boundary";
    for (iMarkerSupersonicOutlet = 0; iMarkerSupersonicOutlet < nMarkerSupersonicOutlet; iMarkerSupersonicOutlet++) {
      boundaryTable << markerSupersonicOutlet[iMarkerSupersonicOutlet];
      if (iMarkerSupersonicOutlet < nMarkerSupersonicOutlet - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerOutlet != 0) {
    boundaryTable << "Outlet boundary";
    for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++) {
      boundaryTable << markerOutlet[iMarkerOutlet];
      if (iMarkerOutlet < nMarkerOutlet - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerIsothermal != 0) {
    boundaryTable << "Isothermal wall";
    for (iMarkerIsothermal = 0; iMarkerIsothermal < nMarkerIsothermal; iMarkerIsothermal++) {
      boundaryTable << markerIsothermal[iMarkerIsothermal];
      if (iMarkerIsothermal < nMarkerIsothermal - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerSmoluchowskiMaxwell != 0) {
    boundaryTable << "Smoluchowski/Maxwell jump wall";
    for (iMarkerSmoluchowskiMaxwell = 0; iMarkerSmoluchowskiMaxwell < nMarkerSmoluchowskiMaxwell;
         iMarkerSmoluchowskiMaxwell++) {
      boundaryTable << markerSmoluchowskiMaxwell[iMarkerSmoluchowskiMaxwell];
      if (iMarkerSmoluchowskiMaxwell < nMarkerSmoluchowskiMaxwell - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerHeatFlux != 0) {
    boundaryTable << "Heat flux wall";
    for (iMarkerHeatFlux = 0; iMarkerHeatFlux < nMarkerHeatFlux; iMarkerHeatFlux++) {
      boundaryTable << markerHeatFlux[iMarkerHeatFlux];
      if (iMarkerHeatFlux < nMarkerHeatFlux - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerHeatTransfer != 0) {
    boundaryTable << "Heat transfer wall";
    for (iMarkerHeatTransfer = 0; iMarkerHeatTransfer < nMarkerHeatTransfer; iMarkerHeatTransfer++) {
      boundaryTable << markerHeatTransfer[iMarkerHeatTransfer];
      if (iMarkerHeatTransfer < nMarkerHeatTransfer - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nWallCatalytic != 0) {
    boundaryTable << "Catalytic wall";
    for (valIWallCatalytic = 0; valIWallCatalytic < nWallCatalytic; valIWallCatalytic++) {
      boundaryTable << wallCatalytic[valIWallCatalytic];
      if (valIWallCatalytic < nWallCatalytic - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerClamped != 0) {
    boundaryTable << "Clamped boundary";
    for (iMarkerClamped = 0; iMarkerClamped < nMarkerClamped; iMarkerClamped++) {
      boundaryTable << markerClamped[iMarkerClamped];
      if (iMarkerClamped < nMarkerClamped - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerDisplacement != 0) {
    boundaryTable << "Displacement boundary";
    for (iMarkerDisplacement = 0; iMarkerDisplacement < nMarkerDisplacement; iMarkerDisplacement++) {
      boundaryTable << markerDisplacement[iMarkerDisplacement];
      if (iMarkerDisplacement < nMarkerDisplacement - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerLoad != 0) {
    boundaryTable << "Normal load boundary";
    for (iMarkerLoad = 0; iMarkerLoad < nMarkerLoad; iMarkerLoad++) {
      boundaryTable << markerLoad[iMarkerLoad];
      if (iMarkerLoad < nMarkerLoad - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerDamper != 0) {
    boundaryTable << "Damper boundary";
    for (iMarkerDamper = 0; iMarkerDamper < nMarkerDamper; iMarkerDamper++) {
      boundaryTable << markerDamper[iMarkerDamper];
      if (iMarkerDamper < nMarkerDamper - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerLoadDir != 0) {
    boundaryTable << "Load boundary";
    for (iMarkerLoadDir = 0; iMarkerLoadDir < nMarkerLoadDir; iMarkerLoadDir++) {
      boundaryTable << markerLoadDir[iMarkerLoadDir];
      if (iMarkerLoadDir < nMarkerLoadDir - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerDispDir != 0) {
    boundaryTable << "Disp boundary";
    for (iMarkerDispDir = 0; iMarkerDispDir < nMarkerDispDir; iMarkerDispDir++) {
      boundaryTable << markerDispDir[iMarkerDispDir];
      if (iMarkerDispDir < nMarkerDispDir - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerEmissivity != 0) {
    boundaryTable << "Radiative boundary";
    for (iMarkerEmissivity = 0; iMarkerEmissivity < nMarkerEmissivity; iMarkerEmissivity++) {
      boundaryTable << markerEmissivity[iMarkerEmissivity];  // << "(" << Wall_Emissivity[iMarkerEmissivity] << ")";
      if (iMarkerEmissivity < nMarkerEmissivity - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerStrongBC != 0) {
    boundaryTable << "Strong boundary";
    for (iMarkerStrongBC = 0; iMarkerStrongBC < nMarkerStrongBC; iMarkerStrongBC++) {
      boundaryTable << markerStrongBC[iMarkerStrongBC];
      if (iMarkerStrongBC < nMarkerStrongBC - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerCustom != 0) {
    boundaryTable << "Custom boundary";
    for (iMarkerCustom = 0; iMarkerCustom < nMarkerCustom; iMarkerCustom++) {
      boundaryTable << markerCustom[iMarkerCustom];
      if (iMarkerCustom < nMarkerCustom - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerActDiskInlet != 0) {
    boundaryTable << "Actuator disk (inlet) boundary";
    for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++) {
      boundaryTable << markerActDiskInlet[iMarkerActDiskInlet];
      if (iMarkerActDiskInlet < nMarkerActDiskInlet - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerActDiskOutlet != 0) {
    boundaryTable << "Actuator disk (outlet) boundary";
    for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++) {
      boundaryTable << markerActDiskOutlet[iMarkerActDiskOutlet];
      if (iMarkerActDiskOutlet < nMarkerActDiskOutlet - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerSobolevBC != 0) {
    boundaryTable << "Sobolev boundary";
    for (iMarkerSobolevBC = 0; iMarkerSobolevBC < nMarkerSobolevBC; iMarkerSobolevBC++) {
      boundaryTable << markerSobolevBC[iMarkerSobolevBC];
      if (iMarkerSobolevBC < nMarkerSobolevBC - 1) boundaryTable << " ";
    }
    boundaryTable.PrintFooter();
  }

  if (nMarkerActDiskOutlet != 0) {
    if (GetKindActDisk() == VARIABLE_LOAD) {
      cout << endl << "Actuator disk with variable load." << endl;
      cout << "Actuator disk data read from file: " << GetActDiskFileName() << endl;
    }
  }

  if (nMarkerActDiskOutlet != 0) {
    if (GetKindActDisk() == BLADE_ELEMENT) {
      cout << endl << "Actuator disk with blade element momentum (BEM) method." << endl;
      cout << "Actuator disk BEM method propeller data read from file: " << GetBEMPropFilename() << endl;
    }
  }
}

bool CConfig::TokenizeString(string& str, string& optionName, vector<string>& optionValue) {
  const string delimiters(" (){}:,\t\n\v\f\r");
  // check for comments or empty string
  string::size_type pos, lastPos;
  pos = str.find_first_of('%');
  if ((str.length() == 0) || (pos == 0)) {
    // str is empty or a comment line, so no option here
    return false;
  }
  if (pos != string::npos) {
    // remove comment at end if necessary
    str.erase(pos);
  }

  // look for line composed on only delimiters (usually whitespace)
  pos = str.find_first_not_of(delimiters);
  if (pos == string::npos) {
    return false;
  }

  // find the equals sign and split string
  string namePart, valuePart;
  pos = str.find('=');
  if (pos == string::npos) {
    cerr << "Error in TokenizeString(): "
         << "line in the configuration file with no \"=\" sign." << endl;
    cout << "Look for: " << str << endl;
    cout << "str.length() = " << str.length() << endl;
    throw(-1);
  }
  namePart = str.substr(0, pos);
  valuePart = str.substr(pos + 1, string::npos);
  // cout << "namePart  = |" << namePart  << "|" << endl;
  // cout << "valuePart = |" << valuePart << "|" << endl;

  // the first_part should consist of one string with no interior delimiters
  lastPos = namePart.find_first_not_of(delimiters, 0);
  pos = namePart.find_first_of(delimiters, lastPos);
  if ((namePart.length() == 0) || (lastPos == string::npos)) {
    cerr << "Error in CConfig::TokenizeString(): "
         << "line in the configuration file with no name before the \"=\" sign." << endl;
    throw(-1);
  }
  if (pos == string::npos) pos = namePart.length();
  optionName = namePart.substr(lastPos, pos - lastPos);
  lastPos = namePart.find_first_not_of(delimiters, pos);
  if (lastPos != string::npos) {
    cerr << "Error in TokenizeString(): "
         << "two or more options before an \"=\" sign in the configuration file." << endl;
    throw(-1);
  }
  StringToUpperCase(optionName);

  // cout << "optionName = |" << optionName << "|" << endl;
  // cout << "pos = " << pos << ": lastPos = " << lastPos << endl;

  // now fill the option value vector
  optionValue.clear();
  lastPos = valuePart.find_first_not_of(delimiters, 0);

  // detect a raw string
  if (valuePart[lastPos] == '\'' && valuePart.back() == '\'') {
    optionValue.push_back(valuePart.substr(lastPos + 1, valuePart.size() - lastPos - 2));
    return true;
  }

  pos = valuePart.find_first_of(delimiters, lastPos);
  while (string::npos != pos || string::npos != lastPos) {
    // add token to the vector<string>
    optionValue.push_back(valuePart.substr(lastPos, pos - lastPos));
    // skip delimiters
    lastPos = valuePart.find_first_not_of(delimiters, pos);
    // find next "non-delimiter"
    pos = valuePart.find_first_of(delimiters, lastPos);
  }
  if (optionValue.empty()) {
    cerr << "Error in TokenizeString(): "
         << "option " << optionName << " in configuration file with no value assigned." << endl;
    throw(-1);
  }

#if 0
  cout << "option value(s) = ";
  for (unsigned int i = 0; i < optionValue.size(); i++)
    cout << optionValue[i] << " ";
  cout << endl;
#endif

  // look for ';' DV delimiters attached to values
  vector<string>::iterator it;
  it = optionValue.begin();
  while (it != optionValue.end()) {
    if (it->compare(";") == 0) {
      it++;
      continue;
    }

    pos = it->find(';');
    if (pos != string::npos) {
      string beforeSemi = it->substr(0, pos);
      string afterSemi = it->substr(pos + 1, string::npos);
      if (beforeSemi.empty()) {
        *it = ";";
        it++;
        optionValue.insert(it, afterSemi);
      } else {
        *it = beforeSemi;
        it++;
        vector<string> toInsert;
        toInsert.emplace_back(";");
        if (!afterSemi.empty()) toInsert.push_back(afterSemi);
        optionValue.insert(it, toInsert.begin(), toInsert.end());
      }
      it = optionValue.begin();  // go back to beginning; not efficient
      continue;
    }
    it++;
  }
#if 0
  cout << "option value(s) = ";
  for (unsigned int i = 0; i < optionValue.size(); i++)
    cout << optionValue[i] << " ";
  cout << endl;
#endif
  // remove any consecutive ";"
  it = optionValue.begin();
  bool semiAtPrev = false;
  while (it != optionValue.end()) {
    if (semiAtPrev) {
      if (it->compare(";") == 0) {
        optionValue.erase(it);
        it = optionValue.begin();
        semiAtPrev = false;
        continue;
      }
    }
    semiAtPrev = it->compare(";") == 0;
    it++;
  }

#if 0
  cout << "option value(s) = ";
  for (unsigned int i = 0; i < optionValue.size(); i++)
    cout << optionValue[i] << " ";
  cout << endl;
#endif
  return true;
}

unsigned short CConfig::GetMarkerCfgFileTagBound(const string& marker) const {
  unsigned short iMarkerCfgFile;

  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++) {
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) return iMarkerCfgFile;
  }
  SU2_MPI::Error(string("The configuration file doesn't have any definition for marker ") + marker, CURRENT_FUNCTION);
  return 0;
}

string CConfig::GetMarkerCfgFileTagBound(unsigned short marker) const { return markerCfgFileTagBound[marker]; }

unsigned short CConfig::GetMarkerCfgFileKindBC(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileKindBC[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileMonitoring(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileMonitoring[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileGeoEval(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileGeoEval[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileDesigning(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileDesigning[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFilePlotting(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFilePlotting[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileAnalyze(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileAnalyze[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileZoneInterface(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileZoneInterface[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileTurbomachinery(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileTurbomachinery[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileTurbomachineryFlag(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileTurbomachineryFlag[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileMixingPlaneInterface(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileMixingPlaneInterface[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileGiles(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileGiles[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileDV(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileDV[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileMoving(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileMoving[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileDeformMesh(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileDeformMesh[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileDeformMeshSymPlane(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileDeformMeshSymPlane[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileDeformMeshInternal(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileDeformMeshInternal[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileFluidLoad(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileFluidLoad[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFilePyCustom(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFilePyCustom[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFilePerBound(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFilePerBound[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerZoneInterface(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileZoneInterface[iMarkerCfgFile];
}

unsigned short CConfig::GetMarkerCfgFileSobolevBC(const string& marker) const {
  unsigned short iMarkerCfgFile;
  for (iMarkerCfgFile = 0; iMarkerCfgFile < nMarkerCfgFile; iMarkerCfgFile++)
    if (markerCfgFileTagBound[iMarkerCfgFile] == marker) break;
  return markerCfgFileSobolevBC[iMarkerCfgFile];
}

bool CConfig::GetViscousWall(unsigned short iMarker) const {
  return (markerAllKindBC[iMarker] == HEAT_FLUX || markerAllKindBC[iMarker] == ISOTHERMAL ||
          markerAllKindBC[iMarker] == HEAT_TRANSFER || markerAllKindBC[iMarker] == SMOLUCHOWSKI_MAXWELL ||
          markerAllKindBC[iMarker] == CHT_WALL_INTERFACE);
}

bool CConfig::GetCatalyticWall(unsigned short iMarker) const {
  bool catalytic = false;
  for (unsigned short iMarkerCatalytic = 0; iMarkerCatalytic < nWallCatalytic; iMarkerCatalytic++) {
    string catalyticTag = wallCatalytic[iMarkerCatalytic];
    if (catalyticTag == markerAllTagBound[iMarker]) {
      catalytic = true;
      break;
    }
  }

  return catalytic;
}

bool CConfig::GetSolidWall(unsigned short iMarker) const {
  return GetViscousWall(iMarker) || markerAllKindBC[iMarker] == EULER_WALL;
}

void CConfig::SetSurfaceMovement(unsigned short iMarker, unsigned short kindMovement) {
  auto* newSurfaceMovement = new unsigned short[nMarkerMoving + 1];
  auto* newMarkerMoving = new string[nMarkerMoving + 1];

  for (unsigned short iMarkerMoving = 0; iMarkerMoving < nMarkerMoving; iMarkerMoving++) {
    newSurfaceMovement[iMarkerMoving] = kindSurfaceMovement[iMarkerMoving];
    newMarkerMoving[iMarkerMoving] = markerMoving[iMarkerMoving];
  }

  if (nKindSurfaceMovement > 0) {
    delete[] markerMoving;
    delete[] kindSurfaceMovement;
  }

  kindSurfaceMovement = newSurfaceMovement;
  markerMoving = newMarkerMoving;

  kindSurfaceMovement[nMarkerMoving] = kindMovement;
  markerMoving[nMarkerMoving] = markerAllTagBound[iMarker];

  nMarkerMoving++;
  nKindSurfaceMovement++;
}

CConfig::~CConfig() {
  unsigned long iDV, iMarker;

  /*--- Delete all of the option objects in the global option map ---*/

  for (auto itr = optionMap.begin(); itr != optionMap.end(); itr++) {
    delete itr->second;
  }

  delete[] timeDOFsADERDG;
  delete[] timeIntegrationADERDG;
  delete[] weightsIntegrationADERDG;

  /*--- Free memory for Aeroelastic problems. ---*/

  delete[] aeroelasticPitch;
  delete[] aeroelasticPlunge;

  /*--- Marker pointers ---*/

  delete[] markerCfgFileGeoEval;
  delete[] markerAllGeoEval;

  delete[] markerCfgFileTagBound;
  delete[] markerAllTagBound;

  delete[] markerCfgFileKindBC;
  delete[] markerAllKindBC;

  delete[] markerCfgFileMonitoring;
  delete[] markerAllMonitoring;

  delete[] markerCfgFileDesigning;
  delete[] markerAllDesigning;

  delete[] markerCfgFilePlotting;
  delete[] markerAllPlotting;

  delete[] markerCfgFileAnalyze;
  delete[] markerAllAnalyze;

  delete[] markerCfgFileZoneInterface;
  delete[] markerAllZoneInterface;

  delete[] markerCfgFileDV;
  delete[] markerAllDV;

  delete[] markerCfgFileMoving;
  delete[] markerAllMoving;

  delete[] markerCfgFileDeformMesh;
  delete[] markerAllDeformMesh;

  delete[] markerCfgFileDeformMeshSymPlane;
  delete[] markerAllDeformMeshSymPlane;

  delete[] markerCfgFileDeformMeshInternal;
  delete[] markerAllDeformMeshInternal;

  delete[] markerCfgFileFluidLoad;
  delete[] markerAllFluidLoad;

  delete[] markerCfgFilePyCustom;
  delete[] markerAllPyCustom;

  delete[] markerCfgFilePerBound;
  delete[] markerAllPerBound;

  delete[] markerCfgFileTurbomachinery;
  delete[] markerAllTurbomachinery;

  delete[] markerCfgFileTurbomachineryFlag;
  delete[] markerAllTurbomachineryFlag;

  delete[] markerCfgFileGiles;
  delete[] markerAllGiles;

  delete[] markerCfgFileMixingPlaneInterface;
  delete[] markerAllMixingPlaneInterface;

  delete[] markerCfgFileSobolevBC;
  delete[] markerAllSobolevBC;

  delete[] markerAllSendRecv;

  if (dvValue != nullptr) {
    for (iDV = 0; iDV < nDV; iDV++) delete[] dvValue[iDV];
    delete[] dvValue;
  }

  if (paramDV != nullptr) {
    for (iDV = 0; iDV < nDV; iDV++) delete[] paramDV[iDV];
    delete[] paramDV;
  }

  delete[] exhaustPressure;
  delete[] exhaustTemperature;
  delete[] exhaustMassFlow;
  delete[] exhaustTotalPressure;
  delete[] exhaustTotalTemperature;
  delete[] exhaustGrossThrust;
  delete[] exhaustForce;
  delete[] exhaustPower;

  delete[] inflowMach;
  delete[] inflowPressure;
  delete[] inflowMassFlow;
  delete[] inflowReverseMassFlow;
  delete[] inflowTotalPressure;
  delete[] inflowTemperature;
  delete[] inflowTotalTemperature;
  delete[] inflowRamDrag;
  delete[] inflowForce;
  delete[] inflowPower;

  delete[] enginePower;
  delete[] engineMach;
  delete[] engineForce;
  delete[] engineNetThrust;
  delete[] engineGrossThrust;
  delete[] engineArea;

  delete[] actDiskInletMassFlow;
  delete[] actDiskInletTemperature;
  delete[] actDiskInletTotalTemperature;
  delete[] actDiskInletPressure;
  delete[] actDiskInletTotalPressure;
  delete[] actDiskInletRamDrag;
  delete[] actDiskInletForce;
  delete[] actDiskInletPower;

  delete[] actDiskOutletMassFlow;
  delete[] actDiskOutletTemperature;
  delete[] actDiskOutletTotalTemperature;
  delete[] actDiskOutletPressure;
  delete[] actDiskOutletTotalPressure;
  delete[] actDiskOutletGrossThrust;
  delete[] actDiskOutletForce;
  delete[] actDiskOutletPower;

  delete[] actDiskOutletThrustBEM;
  delete[] actDiskOutletTorqueBEM;

  delete[] outletMassFlow;
  delete[] outletDensity;
  delete[] outletArea;

  delete[] actDiskDeltaPress;
  delete[] actDiskDeltaTemp;
  delete[] actDiskTotalPressRatio;
  delete[] actDiskTotalTempRatio;
  delete[] actDiskStaticPressRatio;
  delete[] actDiskStaticTempRatio;
  delete[] actDiskPower;
  delete[] actDiskMassFlow;
  delete[] actDiskMach;
  delete[] actDiskForce;
  delete[] actDiskNetThrust;
  delete[] actDiskBCThrust;
  delete[] actDiskBCThrustOld;
  delete[] actDiskGrossThrust;
  delete[] actDiskArea;
  delete[] actDiskReverseMassFlow;

  delete[] surfaceMassFlow;
  delete[] surfaceMach;
  delete[] surfaceTemperature;
  delete[] surfacePressure;
  delete[] surfaceDensity;
  delete[] surfaceEnthalpy;
  delete[] surfaceNormalVelocity;
  delete[] surfaceUniformity;
  delete[] surfaceSecondaryStrength;
  delete[] surfaceSecondOverUniform;
  delete[] surfaceMomentumDistortion;
  delete[] surfaceTotalTemperature;
  delete[] surfaceTotalPressure;
  delete[] surfacePressureDrop;
  delete[] surfaceSpecies0;
  delete[] surfaceSpeciesVariance;
  delete[] surfaceDC60;
  delete[] surfaceIDC;
  delete[] surfaceIDCMach;
  delete[] surfaceIDR;

  if (riemannFlowDir != nullptr) {
    for (iMarker = 0; iMarker < nMarkerRiemann; iMarker++) delete[] riemannFlowDir[iMarker];
    delete[] riemannFlowDir;
  }

  if (gilesFlowDir != nullptr) {
    for (iMarker = 0; iMarker < nMarkerGiles; iMarker++) delete[] gilesFlowDir[iMarker];
    delete[] gilesFlowDir;
  }

  delete[] planeTag;
  delete[] cfl;

  /*--- Delete some arrays needed just for initializing options. ---*/

  delete[] ffdTag;
  delete[] nDVValue;

  delete[] kindDataRiemann;
  delete[] riemannVar1;
  delete[] riemannVar2;
  delete[] kindDataGiles;
  delete[] gilesVar1;
  delete[] gilesVar2;
  delete[] relaxFactorAverage;
  delete[] relaxFactorFourier;
  delete[] nSpanIZones;

  delete[] markerTurboBoundIn;
  delete[] markerTurboBoundOut;
  delete[] markerTurbomachinery;
  delete[] markerRiemann;
  delete[] markerGiles;

  delete[] nBlades;
  delete[] freeStreamTurboNormal;
}

/*--- Input is the filename base, output is the completed filename. ---*/
string CConfig::GetFilename(string filename, const string& ext, int valTimeIter) const {
  /*--- strip the extension in case it is still there ---*/
  PrintingToolbox::TrimExtension(ext, filename);

  /*--- Append the zone number if multizone problems ---*/
  if (multizoneProblem && multizoneAdaptFileName) filename = GetMultizoneFileName(filename, GetiZone(), "");

  /*--- Append the zone number if multiple instance problems ---*/
  if (GetnTimeInstances() > 1) filename = GetMultiInstanceFileName(filename, GetiInst(), "");

  /*--- Append the iteration number for unsteady problems ---*/
  if (GetTimeDomain()) filename = GetUnsteadyFileName(filename, valTimeIter, "");

  /*--- Add the extension --- */

  filename += ext;

  return filename;
}

string CConfig::GetFilenameIter(const string& filenameIter, unsigned long curInnerIter,
                                unsigned long curOuterIter) const {
  const auto iter = GetMultizoneProblem() ? curOuterIter : curInnerIter;
  std::stringstream iterSs;
  iterSs << filenameIter << "_" << std::setw(6) << std::setfill('0') << iter;
  return iterSs.str();
}

string CConfig::GetUnsteadyFileName(string filename, int iter, const string& ext) const {
  string unstExt, unstFilename = std::move(filename);
  char buffer[50];

  /*--- Check that a positive value iteration is requested (for now). ---*/

  if (iter < 0) {
    SU2_MPI::Error("Requesting a negative iteration number for the restart file!!", CURRENT_FUNCTION);
  }

  /*--- Append iteration number for unsteady cases ---*/

  if (timeDomain) {
    /*--- Determine dynamic number of zeroes, note that we always add 5 digits. ---*/
    const int numberDigits = 5;
    SPRINTF(buffer, "_%0*ld", numberDigits, iter);

    unstExt = string(buffer);
  }
  unstExt += ext;
  unstFilename.append(unstExt);

  return unstFilename;
}

string CConfig::GetMultizoneFileName(string filename, int valIZone, const string& ext) const {
  string multizoneFilename = std::move(filename);
  char buffer[50];

  if (multizoneProblem) {
    SPRINTF(buffer, "_%d", SU2_TYPE::Int(valIZone));
    multizoneFilename.append(string(buffer));
  }

  multizoneFilename += ext;
  return multizoneFilename;
}

string CConfig::GetMultiInstanceFileName(string filename, int valIInst, const string& ext) const {
  string multizoneFilename = std::move(filename);
  char buffer[50];

  SPRINTF(buffer, "_%d", SU2_TYPE::Int(valIInst));
  multizoneFilename.append(string(buffer));
  multizoneFilename += ext;
  return multizoneFilename;
}

string CConfig::GetMultiInstanceHistoryFileName(string filename, int valIInst) const {
  string multizoneFilename = std::move(filename);
  char buffer[50];

  SPRINTF(buffer, "_%d", SU2_TYPE::Int(valIInst));
  multizoneFilename.append(string(buffer));
  return multizoneFilename;
}

string CConfig::GetObjFuncExtension(string valFilename) const {
  string adjExt, filename = std::move(valFilename);

  if (continuousAdjoint || discreteAdjoint) {
    if (nObj == 1) {
      switch (kindObjFunc[0]) {
        case DRAG_COEFFICIENT:
          adjExt = "_cd";
          break;
        case LIFT_COEFFICIENT:
          adjExt = "_cl";
          break;
        case SIDEFORCE_COEFFICIENT:
          adjExt = "_csf";
          break;
        case INVERSE_DESIGN_PRESSURE:
          adjExt = "_invpress";
          break;
        case INVERSE_DESIGN_HEATFLUX:
          adjExt = "_invheat";
          break;
        case MOMENT_X_COEFFICIENT:
          adjExt = "_cmx";
          break;
        case MOMENT_Y_COEFFICIENT:
          adjExt = "_cmy";
          break;
        case MOMENT_Z_COEFFICIENT:
          adjExt = "_cmz";
          break;
        case EFFICIENCY:
          adjExt = "_eff";
          break;
        case EQUIVALENT_AREA:
          adjExt = "_ea";
          break;
        case NEARFIELD_PRESSURE:
          adjExt = "_nfp";
          break;
        case FORCE_X_COEFFICIENT:
          adjExt = "_cfx";
          break;
        case FORCE_Y_COEFFICIENT:
          adjExt = "_cfy";
          break;
        case FORCE_Z_COEFFICIENT:
          adjExt = "_cfz";
          break;
        case THRUST_COEFFICIENT:
          adjExt = "_ct";
          break;
        case TORQUE_COEFFICIENT:
          adjExt = "_cq";
          break;
        case TOTAL_HEATFLUX:
          adjExt = "_totheat";
          break;
        case MAXIMUM_HEATFLUX:
          adjExt = "_maxheat";
          break;
        case AVG_TEMPERATURE:
          adjExt = "_avtp";
          break;
        case FIGURE_OF_MERIT:
          adjExt = "_merit";
          break;
        case BUFFET_SENSOR:
          adjExt = "_buffet";
          break;
        case SURFACE_TOTAL_PRESSURE:
          adjExt = "_pt";
          break;
        case SURFACE_STATIC_PRESSURE:
          adjExt = "_pe";
          break;
        case SURFACE_STATIC_TEMPERATURE:
          adjExt = "_T";
          break;
        case SURFACE_MASSFLOW:
          adjExt = "_mfr";
          break;
        case SURFACE_UNIFORMITY:
          adjExt = "_uniform";
          break;
        case SURFACE_SECONDARY:
          adjExt = "_second";
          break;
        case SURFACE_MOM_DISTORTION:
          adjExt = "_distort";
          break;
        case SURFACE_SECOND_OVER_UNIFORM:
          adjExt = "_sou";
          break;
        case SURFACE_PRESSURE_DROP:
          adjExt = "_dp";
          break;
        case SURFACE_SPECIES_0:
          adjExt = "_avgspec0";
          break;
        case SURFACE_SPECIES_VARIANCE:
          adjExt = "_specvar";
          break;
        case SURFACE_MACH:
          adjExt = "_mach";
          break;
        case CUSTOM_OBJFUNC:
          adjExt = "_custom";
          break;
        case REFERENCE_GEOMETRY:
          adjExt = "_refgeom";
          break;
        case REFERENCE_NODE:
          adjExt = "_refnode";
          break;
        case VOLUME_FRACTION:
          adjExt = "_volfrac";
          break;
        case TOPOL_DISCRETENESS:
          adjExt = "_topdisc";
          break;
        case TOPOL_COMPLIANCE:
          adjExt = "_topcomp";
          break;
        case STRESS_PENALTY:
          adjExt = "_stress";
          break;
        case ENTROPY_GENERATION:
          adjExt = "_entg";
          break;
        case TOTAL_PRESSURE_LOSS:
          adjExt = "_tot_press_loss";
          break;
        case KINETIC_ENERGY_LOSS:
          adjExt = "_kin_en_loss";
          break;
      }
    } else {
      adjExt = "_combo";
    }
    filename.append(adjExt);
  }

  return filename;
}

unsigned short CConfig::GetContainerPosition(unsigned short eqsystem) {
  switch (eqsystem) {
    case RUNTIME_FLOW_SYS:
      return FLOW_SOL;
    case RUNTIME_TURB_SYS:
      return TURB_SOL;
    case RUNTIME_TRANS_SYS:
      return TRANS_SOL;
    case RUNTIME_SPECIES_SYS:
      return SPECIES_SOL;
    case RUNTIME_HEAT_SYS:
      return HEAT_SOL;
    case RUNTIME_FEA_SYS:
      return FEA_SOL;
    case RUNTIME_ADJFLOW_SYS:
      return ADJFLOW_SOL;
    case RUNTIME_ADJTURB_SYS:
      return ADJTURB_SOL;
    case RUNTIME_ADJSPECIES_SYS:
      return ADJSPECIES_SOL;
    case RUNTIME_ADJFEA_SYS:
      return ADJFEA_SOL;
    case RUNTIME_RADIATION_SYS:
      return RAD_SOL;
    case RUNTIME_POISSON_SYS:
      return POISSON_SOL;
    case RUNTIME_MULTIGRID_SYS:
      return 0;
  }
  return 0;
}

void CConfig::SetKindConvNumScheme(unsigned short kindConvnumscheme, CENTERED valKindCentered, UPWIND valKindUpwind,
                                   LIMITER kindSlopelimit, bool valMuscl, su2double valMusclKappa,
                                   unsigned short kindFem) {
  kindConvNumScheme = kindConvnumscheme;
  kindCentered = valKindCentered;
  kindUpwind = valKindUpwind;
  kindFEM = kindFem;
  kindSlopeLimit = kindSlopelimit;
  muscl = valMuscl;
  musclKappa = valMusclKappa;
}

void CConfig::SetGlobalParam(MainSolver solver, unsigned short system) {
  /*--- Set the simulation global time ---*/

  currentUnstTime = static_cast<su2double>(timeIter) * deltaUnstTime;
  currentUnstTimeND = static_cast<su2double>(timeIter) * deltaUnstTimeND;

  /*--- Set the solver methods ---*/

  auto setFlowParam = [&]() {
    if (system == RUNTIME_FLOW_SYS) {
      SetKindConvNumScheme(kindConvNumSchemeFlow, kindCenteredFlow, kindUpwindFlow, kindSlopeLimitFlow, musclFlow,
                           musclKappaFlow, NONE);
      SetKindTimeIntScheme(kindTimeIntSchemeFlow);
    }
  };

  auto setTurbParam = [&]() {
    if (system == RUNTIME_TURB_SYS) {
      SetKindConvNumScheme(kindConvNumSchemeTurb, kindCenteredTurb, kindUpwindTurb, kindSlopeLimitTurb, musclTurb,
                           musclKappaTurb, NONE);
      SetKindTimeIntScheme(kindTimeIntSchemeTurb);
    }
  };

  auto setHeatParam = [&]() {
    if (system == RUNTIME_HEAT_SYS) {
      SetKindConvNumScheme(kindConvNumSchemeHeat, kindCenteredHeat, kindUpwindHeat, kindSlopeLimitHeat, musclHeat,
                           musclKappaHeat, NONE);
      SetKindTimeIntScheme(kindTimeIntSchemeHeat);
    }
  };

  auto setSpeciesParam = [&]() {
    if (system == RUNTIME_SPECIES_SYS) {
      SetKindConvNumScheme(kindConvNumSchemeSpecies, kindCenteredSpecies, kindUpwindSpecies, kindSlopeLimitSpecies,
                           musclSpecies, musclKappaSpecies, NONE);
      SetKindTimeIntScheme(kindTimeIntSchemeSpecies);
    }
  };

  auto setAdjFlowParam = [&]() {
    if (system == RUNTIME_ADJFLOW_SYS) {
      SetKindConvNumScheme(kindConvNumSchemeAdjFlow, kindCenteredAdjFlow, kindUpwindAdjFlow, kindSlopeLimitAdjFlow,
                           musclAdjFlow, musclKappaAdjFlow, NONE);
      SetKindTimeIntScheme(kindTimeIntSchemeAdjFlow);
    }
  };

  switch (solver) {
    case MainSolver::EULER:
    case MainSolver::INC_EULER:
    case MainSolver::NEMO_EULER:
    case MainSolver::DISC_ADJ_EULER:
    case MainSolver::DISC_ADJ_INC_EULER:
      setFlowParam();
      break;
    case MainSolver::NAVIER_STOKES:
    case MainSolver::INC_NAVIER_STOKES:
    case MainSolver::NEMO_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      setFlowParam();
      setSpeciesParam();
      setHeatParam();
      break;
    case MainSolver::RANS:
    case MainSolver::INC_RANS:
    case MainSolver::DISC_ADJ_RANS:
    case MainSolver::DISC_ADJ_INC_RANS:
      setFlowParam();
      setTurbParam();
      setSpeciesParam();
      setHeatParam();

      if (system == RUNTIME_TRANS_SYS) {
        SetKindConvNumScheme(kindConvNumSchemeTurb, kindCenteredTurb, kindUpwindTurb, kindSlopeLimitTurb, musclTurb,
                             musclKappaTurb, NONE);
        SetKindTimeIntScheme(kindTimeIntSchemeTurb);
      }
      break;
    case MainSolver::FEM_EULER:
    case MainSolver::FEM_NAVIER_STOKES:
    case MainSolver::FEM_RANS:
    case MainSolver::FEM_LES:
    case MainSolver::DISC_ADJ_FEM_EULER:
    case MainSolver::DISC_ADJ_FEM_NS:
    case MainSolver::DISC_ADJ_FEM_RANS:
      if (system == RUNTIME_FLOW_SYS) {
        SetKindConvNumScheme(kindConvNumSchemeFEMFlow, kindCenteredFlow, kindUpwindFlow, kindSlopeLimitFlow, musclFlow,
                             musclKappaFlow, kindFEMFlow);
        SetKindTimeIntScheme(kindTimeIntSchemeFEMFlow);
      }
      break;
    case MainSolver::ADJ_EULER:
    case MainSolver::ADJ_NAVIER_STOKES:
      setFlowParam();
      setAdjFlowParam();
      break;
    case MainSolver::ADJ_RANS:
      setFlowParam();
      setTurbParam();
      setAdjFlowParam();

      if (system == RUNTIME_ADJTURB_SYS) {
        SetKindConvNumScheme(kindConvNumSchemeAdjTurb, kindCenteredAdjTurb, kindUpwindAdjTurb, kindSlopeLimitAdjTurb,
                             musclAdjTurb, 0.0, NONE);
        SetKindTimeIntScheme(kindTimeIntSchemeAdjTurb);
      }
      break;
    case MainSolver::HEAT_EQUATION:
    case MainSolver::DISC_ADJ_HEAT:
      if (system == RUNTIME_HEAT_SYS) {
        SetKindConvNumScheme(NONE, CENTERED::NONE, UPWIND::NONE, LIMITER::NONE, NONE, 0.0, NONE);
        SetKindTimeIntScheme(kindTimeIntSchemeHeat);
      }
      break;

    case MainSolver::POISSON_EQUATION:
      if (system == RUNTIME_POISSON_SYS) {
        SetKindConvNumScheme(NONE, CENTERED::NONE, UPWIND::NONE, LIMITER::NONE, NONE, 0.0, NONE);
        SetKindTimeIntScheme(EULER_IMPLICIT);
      }
      break;

    case MainSolver::FEM_ELASTICITY:
    case MainSolver::DISC_ADJ_FEM:
      if (system == RUNTIME_FEA_SYS) {
        SetKindConvNumScheme(NONE, CENTERED::NONE, UPWIND::NONE, LIMITER::NONE, NONE, 0.0, NONE);
        SetKindTimeIntScheme(NONE);
      }
      break;

    default:
      break;
  }
}

const su2double* CConfig::GetPeriodicRotCenter(const string& marker) const {
  unsigned short iMarkerPerBound;
  for (iMarkerPerBound = 0; iMarkerPerBound < nMarkerPerBound; iMarkerPerBound++)
    if (markerPerBound[iMarkerPerBound] == marker) break;
  return periodicRotCenter[iMarkerPerBound];
}

const su2double* CConfig::GetPeriodicRotAngles(const string& marker) const {
  unsigned short iMarkerPerBound;
  for (iMarkerPerBound = 0; iMarkerPerBound < nMarkerPerBound; iMarkerPerBound++)
    if (markerPerBound[iMarkerPerBound] == marker) break;
  return periodicRotAngles[iMarkerPerBound];
}

const su2double* CConfig::GetPeriodicTranslation(const string& marker) const {
  unsigned short iMarkerPerBound;
  for (iMarkerPerBound = 0; iMarkerPerBound < nMarkerPerBound; iMarkerPerBound++)
    if (markerPerBound[iMarkerPerBound] == marker) break;
  return periodicTranslation[iMarkerPerBound];
}

unsigned short CConfig::GetMarkerPeriodicDonor(const string& marker) const {
  unsigned short iMarkerPerBound, jMarkerPerBound, kMarkerAll;

  /*--- Find the marker for this periodic boundary. ---*/
  for (iMarkerPerBound = 0; iMarkerPerBound < nMarkerPerBound; iMarkerPerBound++)
    if (markerPerBound[iMarkerPerBound] == marker) break;

  /*--- Find corresponding donor. ---*/
  for (jMarkerPerBound = 0; jMarkerPerBound < nMarkerPerBound; jMarkerPerBound++)
    if (markerPerBound[jMarkerPerBound] == markerPerDonor[iMarkerPerBound]) break;

  /*--- Find and return global marker index for donor boundary. ---*/
  for (kMarkerAll = 0; kMarkerAll < nMarkerCfgFile; kMarkerAll++)
    if (markerPerBound[jMarkerPerBound] == markerAllTagBound[kMarkerAll]) break;

  return kMarkerAll;
}

su2double CConfig::GetActDiskNetThrust(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskNetThrust[iMarkerActDisk];
}

su2double CConfig::GetActDiskPower(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskPower[iMarkerActDisk];
}

su2double CConfig::GetActDiskMassFlow(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskMassFlow[iMarkerActDisk];
}

su2double CConfig::GetActDiskMach(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskMach[iMarkerActDisk];
}

su2double CConfig::GetActDiskForce(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskForce[iMarkerActDisk];
}

su2double CConfig::GetActDiskBCThrust(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskBCThrust[iMarkerActDisk];
}

su2double CConfig::GetActDiskBCThrustOld(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskBCThrustOld[iMarkerActDisk];
}

void CConfig::SetActDiskBCThrust(const string& marker, su2double actdiskBcthrust) {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  actDiskBCThrust[iMarkerActDisk] = actdiskBcthrust;
}

void CConfig::SetActDiskBCThrustOld(const string& marker, su2double actdiskBcthrustOld) {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  actDiskBCThrustOld[iMarkerActDisk] = actdiskBcthrustOld;
}

su2double CConfig::GetActDiskArea(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskArea[iMarkerActDisk];
}

su2double CConfig::GetActDiskReverseMassFlow(const string& marker) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskReverseMassFlow[iMarkerActDisk];
}

su2double CConfig::GetActDiskPressJump(const string& marker, unsigned short valValue) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskPressJump[iMarkerActDisk][valValue];
}

su2double CConfig::GetActDiskTempJump(const string& marker, unsigned short valValue) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskTempJump[iMarkerActDisk][valValue];
  ;
}

su2double CConfig::GetActDiskOmega(const string& marker, unsigned short valValue) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if ((markerActDiskInlet[iMarkerActDisk] == marker) || (markerActDiskOutlet[iMarkerActDisk] == marker)) break;
  return actDiskOmega[iMarkerActDisk][valValue];
  ;
}

su2double CConfig::GetActDiskBemCG(unsigned short iDim, string marker, unsigned short valValue) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskBemInletCG; iMarkerActDisk++)
    if ((markerActDiskBemInletCG[iMarkerActDisk] == marker) || (markerActDiskBemOutletCG[iMarkerActDisk] == marker))
      break;
  return actDiskBemCG[iDim][iMarkerActDisk][valValue];
}

su2double CConfig::GetActDiskBemAxis(unsigned short iDim, string marker, unsigned short valValue) const {
  unsigned short iMarkerActDisk;
  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskBemInletAxis; iMarkerActDisk++)
    if ((markerActDiskBemInletAxis[iMarkerActDisk] == marker) || (markerActDiskBemOutletAxis[iMarkerActDisk] == marker))
      break;
  return actDiskBemAxis[iDim][iMarkerActDisk][valValue];
}

su2double CConfig::GetOutletMassFlow(const string& marker) const {
  unsigned short iMarkerOutlet;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++)
    if ((markerOutlet[iMarkerOutlet] == marker)) break;
  return outletMassFlow[iMarkerOutlet];
}

su2double CConfig::GetOutletDensity(const string& marker) const {
  unsigned short iMarkerOutlet;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++)
    if ((markerOutlet[iMarkerOutlet] == marker)) break;
  return outletDensity[iMarkerOutlet];
}

su2double CConfig::GetOutletArea(const string& marker) const {
  unsigned short iMarkerOutlet;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++)
    if ((markerOutlet[iMarkerOutlet] == marker)) break;
  return outletArea[iMarkerOutlet];
}

unsigned short CConfig::GetMarkerCfgFileActDiskOutlet(const string& marker) const {
  unsigned short iMarkerActDisk, kMarkerAll;

  /*--- Find the marker for this actuator disk inlet. ---*/

  for (iMarkerActDisk = 0; iMarkerActDisk < nMarkerActDiskInlet; iMarkerActDisk++)
    if (markerActDiskInlet[iMarkerActDisk] == marker) break;

  /*--- Find and return global marker index for the actuator disk outlet. ---*/

  for (kMarkerAll = 0; kMarkerAll < nMarkerCfgFile; kMarkerAll++)
    if (markerActDiskOutlet[iMarkerActDisk] == markerCfgFileTagBound[kMarkerAll]) break;

  return kMarkerAll;
}

unsigned short CConfig::GetMarkerCfgFileEngineExhaust(const string& marker) const {
  unsigned short iMarkerEngine, kMarkerAll;

  /*--- Find the marker for this engine inflow. ---*/

  for (iMarkerEngine = 0; iMarkerEngine < nMarkerEngineInflow; iMarkerEngine++)
    if (markerEngineInflow[iMarkerEngine] == marker) break;

  /*--- Find and return global marker index for the engine exhaust. ---*/

  for (kMarkerAll = 0; kMarkerAll < nMarkerCfgFile; kMarkerAll++)
    if (markerEngineExhaust[iMarkerEngine] == markerCfgFileTagBound[kMarkerAll]) break;

  return kMarkerAll;
}

bool CConfig::GetVolumetricMovement() const {
  bool volumetricMovement = false;

  if (GetSurfaceMovement(AEROELASTIC) || GetSurfaceMovement(AEROELASTIC_RIGID_MOTION) || GetSurfaceMovement(EXTERNAL) ||
      GetSurfaceMovement(EXTERNAL_ROTATION)) {
    volumetricMovement = true;
  }

  if (kindSU2 == Su2Component::SU2_DEF || kindSU2 == Su2Component::SU2_DOT || directDiff) {
    volumetricMovement = true;
  }

  return volumetricMovement;
}

bool CConfig::GetSurfaceMovement(unsigned short kindMovement) const {
  for (unsigned short iMarkerMoving = 0; iMarkerMoving < nKindSurfaceMovement; iMarkerMoving++) {
    if (kindSurfaceMovement[iMarkerMoving] == kindMovement) {
      return true;
    }
  }
  return false;
}

unsigned short CConfig::GetMarkerMoving(const string& marker) const {
  unsigned short iMarker;

  /*--- Find the marker for this moving boundary. ---*/
  for (iMarker = 0; iMarker < nMarkerMoving; iMarker++)
    if (markerMoving[iMarker] == marker) break;

  return iMarker;
}

unsigned short CConfig::GetMarkerDeformMesh(const string& marker) const {
  unsigned short iMarker;

  /*--- Find the marker for this interface boundary. ---*/
  for (iMarker = 0; iMarker < nMarkerDeformMesh; iMarker++)
    if (markerDeformMesh[iMarker] == marker) break;

  return iMarker;
}

unsigned short CConfig::GetMarkerDeformMeshSymPlane(const string& marker) const {
  unsigned short iMarker;

  /*--- Find the marker for this interface boundary. ---*/
  for (iMarker = 0; iMarker < nMarkerDeformMeshSymPlane; iMarker++)
    if (markerDeformMeshSymPlane[iMarker] == marker) break;

  return iMarker;
}

unsigned short CConfig::GetMarkerDeformMeshInternal(const string& marker) const {
  unsigned short iMarker;

  /*--- Find the marker for this internal boundary. ---*/
  for (iMarker = 0; iMarker < nMarkerDeformMeshInternal; iMarker++)
    if (markerDeformMeshInternal[iMarker] == marker) break;
  return iMarker;
}

unsigned short CConfig::GetMarkerFluidLoad(const string& marker) const {
  unsigned short iMarkerFluidLoad;

  /*--- Find the marker for this interface boundary. ---*/
  for (iMarkerFluidLoad = 0; iMarkerFluidLoad < nMarkerFluidLoad; iMarkerFluidLoad++)
    if (markerFluidLoad[iMarkerFluidLoad] == marker) break;

  return iMarkerFluidLoad;
}

unsigned short CConfig::GetMarkerSobolevBC(const string& marker) const {
  unsigned short iMarkerSobolev;

  /*--- Find the marker for this moving boundary. ---*/
  for (iMarkerSobolev = 0; iMarkerSobolev < nMarkerSobolevBC; iMarkerSobolev++)
    if (markerSobolevBC[iMarkerSobolev] == marker) break;

  return iMarkerSobolev;
}

su2double CConfig::GetExhaustTemperatureTarget(const string& valMarker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == valMarker) break;
  return exhaustTemperatureTarget[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustPressureTarget(const string& valMarker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == valMarker) break;
  return exhaustPressureTarget[iMarkerEngineExhaust];
}

InletType CConfig::GetKindIncInlet(const string& marker) const {
  unsigned short iMarkerInlet;
  for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++)
    if (markerInlet[iMarkerInlet] == marker) break;
  return kindIncInlet[iMarkerInlet];
}

IncOutletType CConfig::GetKindIncOutlet(const string& marker) const {
  unsigned short iMarkerOutlet;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++)
    if (markerOutlet[iMarkerOutlet] == marker) break;
  return kindIncOutlet[iMarkerOutlet];
}

su2double CConfig::GetInletTtotal(const string& valMarker) const {
  unsigned short iMarkerInlet;
  for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++)
    if (markerInlet[iMarkerInlet] == valMarker) break;
  return inletTtotal[iMarkerInlet];
}

su2double CConfig::GetInletPtotal(const string& valMarker) const {
  unsigned short iMarkerInlet;
  for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++)
    if (markerInlet[iMarkerInlet] == valMarker) break;
  return inletPtotal[iMarkerInlet];
}

void CConfig::SetInletPtotal(su2double pressure, const string& marker) {
  unsigned short iMarkerInlet;
  for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++)
    if (markerInlet[iMarkerInlet] == marker) inletPtotal[iMarkerInlet] = pressure;
}

const su2double* CConfig::GetInletFlowDir(const string& valMarker) const {
  unsigned short iMarkerInlet;
  for (iMarkerInlet = 0; iMarkerInlet < nMarkerInlet; iMarkerInlet++)
    if (markerInlet[iMarkerInlet] == valMarker) break;
  return inletFlowDir[iMarkerInlet];
}

su2double CConfig::GetInletTemperature(const string& valMarker) const {
  unsigned short iMarkerSupersonicInlet;
  for (iMarkerSupersonicInlet = 0; iMarkerSupersonicInlet < nMarkerSupersonicInlet; iMarkerSupersonicInlet++)
    if (markerSupersonicInlet[iMarkerSupersonicInlet] == valMarker) break;
  return inletTemperature[iMarkerSupersonicInlet];
}

su2double CConfig::GetInletPressure(const string& valMarker) const {
  unsigned short iMarkerSupersonicInlet;
  for (iMarkerSupersonicInlet = 0; iMarkerSupersonicInlet < nMarkerSupersonicInlet; iMarkerSupersonicInlet++)
    if (markerSupersonicInlet[iMarkerSupersonicInlet] == valMarker) break;
  return inletPressure[iMarkerSupersonicInlet];
}

const su2double* CConfig::GetInletVelocity(const string& valMarker) const {
  unsigned short iMarkerSupersonicInlet;
  for (iMarkerSupersonicInlet = 0; iMarkerSupersonicInlet < nMarkerSupersonicInlet; iMarkerSupersonicInlet++)
    if (markerSupersonicInlet[iMarkerSupersonicInlet] == valMarker) break;
  return inletVelocity[iMarkerSupersonicInlet];
}

const su2double* CConfig::GetInletSpeciesVal(const string& valMarker) const {
  unsigned short iMarkerInletSpecies;
  for (iMarkerInletSpecies = 0; iMarkerInletSpecies < nMarkerInletSpecies; iMarkerInletSpecies++)
    if (markerInletSpecies[iMarkerInletSpecies] == valMarker) break;
  return inletSpeciesVal[iMarkerInletSpecies];
}

su2double CConfig::GetWallSpeciesVal(const string& marker, unsigned short iSpecies) const {
  /*--- Search for the marker in the wall species list ---*/
  for (unsigned short iMarkerWallSpecies = 0; iMarkerWallSpecies < nMarkerWallSpecies; iMarkerWallSpecies++) {
    if (markerWallSpecies[iMarkerWallSpecies] == marker) {
      return wallSpeciesVal[iMarkerWallSpecies][iSpecies];
    }
  }
  /*--- If marker not found (MARKER_WALL_SPECIES=NONE), return zero flux ---*/
  return 0.0;
}

WallSpeciesType CConfig::GetWallSpeciesType(const string& marker, unsigned short iSpecies) const {
  /*--- Search for the marker in the wall species list ---*/
  for (unsigned short iMarkerWallSpecies = 0; iMarkerWallSpecies < nMarkerWallSpecies; iMarkerWallSpecies++) {
    if (markerWallSpecies[iMarkerWallSpecies] == marker) {
      return kindWallSpecies[iMarkerWallSpecies][iSpecies];
    }
  }
  /*--- If marker not found (MARKER_WALL_SPECIES=NONE), return FLUX type (zero flux BC) ---*/
  return WallSpeciesType::FLUX;
}

const su2double* CConfig::GetInletTurbVal(const string& valMarker) const {
  /*--- If Turbulent Inlet is not provided for the marker, return free stream values. ---*/
  for (auto iMarker = 0u; iMarker < nMarkerInletTurb; iMarker++) {
    if (markerInletTurb[iMarker] == valMarker) return inletTurbVal[iMarker];
  }
  if (kindTurbModel == TurbModel::SST) {
    return turbIntensityAndViscRatioFreeStream;
  }
  return &nuFactorFreeStream;
}

su2double CConfig::GetOutletPressure(const string& valMarker) const {
  unsigned short iMarkerOutlet;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++)
    if (markerOutlet[iMarkerOutlet] == valMarker) break;
  return outletPressure[iMarkerOutlet];
}

void CConfig::SetOutletPressure(su2double pressure, const string& marker) {
  unsigned short iMarkerOutlet;
  for (iMarkerOutlet = 0; iMarkerOutlet < nMarkerOutlet; iMarkerOutlet++)
    if (markerOutlet[iMarkerOutlet] == marker) outletPressure[iMarkerOutlet] = pressure;
}

su2double CConfig::GetRiemannVar1(const string& marker) const {
  unsigned short iMarkerRiemann;
  for (iMarkerRiemann = 0; iMarkerRiemann < nMarkerRiemann; iMarkerRiemann++)
    if (markerRiemann[iMarkerRiemann] == marker) break;
  return riemannVar1[iMarkerRiemann];
}

su2double CConfig::GetRiemannVar2(const string& marker) const {
  unsigned short iMarkerRiemann;
  for (iMarkerRiemann = 0; iMarkerRiemann < nMarkerRiemann; iMarkerRiemann++)
    if (markerRiemann[iMarkerRiemann] == marker) break;
  return riemannVar2[iMarkerRiemann];
}

const su2double* CConfig::GetRiemannFlowDir(const string& marker) const {
  unsigned short iMarkerRiemann;
  for (iMarkerRiemann = 0; iMarkerRiemann < nMarkerRiemann; iMarkerRiemann++)
    if (markerRiemann[iMarkerRiemann] == marker) break;
  return riemannFlowDir[iMarkerRiemann];
}

unsigned short CConfig::GetKindDataRiemann(const string& marker) const {
  unsigned short iMarkerRiemann;
  for (iMarkerRiemann = 0; iMarkerRiemann < nMarkerRiemann; iMarkerRiemann++)
    if (markerRiemann[iMarkerRiemann] == marker) break;
  return kindDataRiemann[iMarkerRiemann];
}

su2double CConfig::GetGilesVar1(const string& marker) const {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  return gilesVar1[iMarkerGiles];
}

void CConfig::SetGilesVar1(su2double newVar1, const string& marker) {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  gilesVar1[iMarkerGiles] = newVar1;
}

su2double CConfig::GetGilesVar2(const string& marker) const {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  return gilesVar2[iMarkerGiles];
}

su2double CConfig::GetGilesRelaxFactorAverage(const string& marker) const {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  return relaxFactorAverage[iMarkerGiles];
}

su2double CConfig::GetGilesRelaxFactorFourier(const string& marker) const {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  return relaxFactorFourier[iMarkerGiles];
}

const su2double* CConfig::GetGilesFlowDir(const string& marker) const {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  return gilesFlowDir[iMarkerGiles];
}

unsigned short CConfig::GetKindDataGiles(const string& marker) const {
  unsigned short iMarkerGiles;
  for (iMarkerGiles = 0; iMarkerGiles < nMarkerGiles; iMarkerGiles++)
    if (markerGiles[iMarkerGiles] == marker) break;
  return kindDataGiles[iMarkerGiles];
}

su2double CConfig::GetPressureOutBC() const {
  unsigned short iMarkerBC;
  su2double presOut = 0.0;
  for (iMarkerBC = 0; iMarkerBC < nMarkerGiles; iMarkerBC++) {
    if (kindDataGiles[iMarkerBC] == STATIC_PRESSURE || kindDataGiles[iMarkerBC] == STATIC_PRESSURE_1D ||
        kindDataGiles[iMarkerBC] == RADIAL_EQUILIBRIUM) {
      presOut = gilesVar1[iMarkerBC];
    }
  }
  for (iMarkerBC = 0; iMarkerBC < nMarkerRiemann; iMarkerBC++) {
    if (kindDataRiemann[iMarkerBC] == STATIC_PRESSURE || kindDataRiemann[iMarkerBC] == RADIAL_EQUILIBRIUM) {
      presOut = riemannVar1[iMarkerBC];
    }
  }
  return presOut / pressureRef;
}

void CConfig::SetPressureOutBC(su2double press) {
  unsigned short iMarkerBC;
  for (iMarkerBC = 0; iMarkerBC < nMarkerGiles; iMarkerBC++) {
    if (kindDataGiles[iMarkerBC] == STATIC_PRESSURE || kindDataGiles[iMarkerBC] == STATIC_PRESSURE_1D ||
        kindDataGiles[iMarkerBC] == RADIAL_EQUILIBRIUM) {
      gilesVar1[iMarkerBC] = press * pressureRef;
    }
  }
  for (iMarkerBC = 0; iMarkerBC < nMarkerRiemann; iMarkerBC++) {
    if (kindDataRiemann[iMarkerBC] == STATIC_PRESSURE || kindDataRiemann[iMarkerBC] == RADIAL_EQUILIBRIUM) {
      riemannVar1[iMarkerBC] = press * pressureRef;
    }
  }
}

su2double CConfig::GetTotalPressureInBC() const {
  unsigned short iMarkerBC;
  su2double totPresIn = 0.0;
  for (iMarkerBC = 0; iMarkerBC < nMarkerGiles; iMarkerBC++) {
    if (kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT || kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT_1D) {
      totPresIn = gilesVar1[iMarkerBC];
    }
  }
  for (iMarkerBC = 0; iMarkerBC < nMarkerRiemann; iMarkerBC++) {
    if (kindDataRiemann[iMarkerBC] == TOTAL_CONDITIONS_PT) {
      totPresIn = riemannVar1[iMarkerBC];
    }
  }
  if (nMarkerInlet == 1 && kindInlet == InletType::TOTAL_CONDITIONS) {
    totPresIn = inletPtotal[0];
  }
  return totPresIn / pressureRef;
}

su2double CConfig::GetTotalTemperatureInBC() const {
  unsigned short iMarkerBC;
  su2double totTempIn = 0.0;
  for (iMarkerBC = 0; iMarkerBC < nMarkerGiles; iMarkerBC++) {
    if (kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT || kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT_1D) {
      totTempIn = gilesVar2[iMarkerBC];
    }
  }
  for (iMarkerBC = 0; iMarkerBC < nMarkerRiemann; iMarkerBC++) {
    if (kindDataRiemann[iMarkerBC] == TOTAL_CONDITIONS_PT) {
      totTempIn = riemannVar2[iMarkerBC];
    }
  }

  if (nMarkerInlet == 1 && kindInlet == InletType::TOTAL_CONDITIONS) {
    totTempIn = inletTtotal[0];
  }
  return totTempIn / temperatureRef;
}

void CConfig::SetTotalTemperatureInBC(su2double temp) {
  unsigned short iMarkerBC;
  for (iMarkerBC = 0; iMarkerBC < nMarkerGiles; iMarkerBC++) {
    if (kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT || kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT_1D) {
      gilesVar2[iMarkerBC] = temp * temperatureRef;
    }
  }
  for (iMarkerBC = 0; iMarkerBC < nMarkerRiemann; iMarkerBC++) {
    if (kindDataRiemann[iMarkerBC] == TOTAL_CONDITIONS_PT) {
      riemannVar2[iMarkerBC] = temp * temperatureRef;
    }
  }

  if (nMarkerInlet == 1 && kindInlet == InletType::TOTAL_CONDITIONS) {
    inletTtotal[0] = temp * temperatureRef;
  }
}

su2double CConfig::GetFlowAngleInBC() const {
  unsigned short iMarkerBC;
  su2double alphaIn = 0.0;
  for (iMarkerBC = 0; iMarkerBC < nMarkerGiles; iMarkerBC++) {
    if (kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT || kindDataGiles[iMarkerBC] == TOTAL_CONDITIONS_PT_1D) {
      alphaIn = atan(gilesFlowDir[iMarkerBC][1] / gilesFlowDir[iMarkerBC][0]);
    }
  }
  for (iMarkerBC = 0; iMarkerBC < nMarkerRiemann; iMarkerBC++) {
    if (kindDataRiemann[iMarkerBC] == TOTAL_CONDITIONS_PT) {
      alphaIn = atan(riemannFlowDir[iMarkerBC][1] / riemannFlowDir[iMarkerBC][0]);
    }
  }

  if (nMarkerInlet == 1 && kindInlet == InletType::TOTAL_CONDITIONS) {
    alphaIn = atan(inletFlowDir[0][1] / inletFlowDir[0][0]);
  }

  return alphaIn;
}

su2double CConfig::GetIncInletBC() const {
  su2double valOut = 0.0;

  if (nMarkerInlet > 0) {
    if (kindIncInlet[0] == InletType::VELOCITY_INLET)
      valOut = inletPtotal[0] / velocityRef;
    else if (kindIncInlet[0] == InletType::PRESSURE_INLET)
      valOut = inletPtotal[0] / pressureRef;
  }

  return valOut;
}

void CConfig::SetIncInletBC(su2double in) {
  if (nMarkerInlet > 0) {
    if (kindIncInlet[0] == InletType::VELOCITY_INLET)
      inletPtotal[0] = in * velocityRef;
    else if (kindIncInlet[0] == InletType::PRESSURE_INLET)
      inletPtotal[0] = in * pressureRef;
  }
}

su2double CConfig::GetIncTemperatureBC() const {
  su2double valOut = 0.0;

  if (nMarkerInlet > 0) valOut = inletTtotal[0] / temperatureRef;

  return valOut;
}

void CConfig::SetIncTemperatureBC(su2double temperature) {
  if (nMarkerInlet > 0) inletTtotal[0] = temperature * temperatureRef;
}

su2double CConfig::GetIncPressureOutBC() const {
  su2double pressureOut = 0.0;

  if (nMarkerFarField > 0) {
    pressureOut = pressureFreeStreamND;
  } else if (nMarkerOutlet > 0) {
    pressureOut = outletPressure[0] / pressureRef;
  }

  return pressureOut;
}

void CConfig::SetIncPressureOutBC(su2double pressure) {
  if (nMarkerFarField > 0) {
    pressureFreeStreamND = pressure;
  } else if (nMarkerOutlet > 0) {
    outletPressure[0] = pressure * pressureRef;
  }
}

su2double CConfig::GetIsothermalTemperature(const string& valMarker) const {
  for (unsigned short iMarkerIsothermal = 0; iMarkerIsothermal < nMarkerIsothermal; iMarkerIsothermal++)
    if (markerIsothermal[iMarkerIsothermal] == valMarker) return isothermalTemperature[iMarkerIsothermal];

  return isothermalTemperature[0];
}

su2double CConfig::GetWallHeatFlux(const string& valMarker) const {
  for (unsigned short iMarkerHeatFlux = 0; iMarkerHeatFlux < nMarkerHeatFlux; iMarkerHeatFlux++)
    if (markerHeatFlux[iMarkerHeatFlux] == valMarker) return heatFlux[iMarkerHeatFlux];

  return heatFlux[0];
}

su2double CConfig::GetWallHeatTransferCoefficient(const string& valMarker) const {
  for (unsigned short iMarkerHeatTransfer = 0; iMarkerHeatTransfer < nMarkerHeatTransfer; iMarkerHeatTransfer++)
    if (markerHeatTransfer[iMarkerHeatTransfer] == valMarker) return heatTransferCoeff[iMarkerHeatTransfer];

  return heatTransferCoeff[0];
}

su2double CConfig::GetWallHeatTransferTemperature(const string& valMarker) const {
  for (unsigned short iMarkerHeatTransfer = 0; iMarkerHeatTransfer < nMarkerHeatTransfer; iMarkerHeatTransfer++)
    if (markerHeatTransfer[iMarkerHeatTransfer] == valMarker) return heatTransferWallTemp[iMarkerHeatTransfer];

  return heatTransferWallTemp[0];
}

pair<WallType, su2double> CConfig::GetWallRoughnessProperties(const string& marker) const {
  su2double roughness = 0.0;
  for (auto iMarker = 0u; iMarker < nRoughWall; iMarker++) {
    if (marker.compare(markerRoughWall[iMarker]) == 0) {
      roughness = roughnessHeight[iMarker];
      break;
    }
  }
  return make_pair(roughness > 0 ? WallType::ROUGH : WallType::SMOOTH, roughness);
}

WallFunctions CConfig::GetWallFunctionTreatment(const string& marker) const {
  WallFunctions wallFunction = WallFunctions::NONE;

  for (unsigned short iMarker = 0; iMarker < nMarkerWallFunctions; iMarker++) {
    if (markerWallFunctions[iMarker] == marker) {
      wallFunction = kindWallFunctions[iMarker];
      break;
    }
  }

  return wallFunction;
}

const unsigned short* CConfig::GetWallFunctionIntInfo(const string& marker) const {
  unsigned short* intInfo = nullptr;

  for (unsigned short iMarker = 0; iMarker < nMarkerWallFunctions; iMarker++) {
    if (markerWallFunctions[iMarker] == marker) {
      intInfo = intInfoWallFunctions[iMarker];
      break;
    }
  }

  return intInfo;
}

const su2double* CConfig::GetWallFunctionDoubleInfo(const string& marker) const {
  su2double* doubleInfo = nullptr;

  for (unsigned short iMarker = 0; iMarker < nMarkerWallFunctions; iMarker++) {
    if (markerWallFunctions[iMarker] == marker) {
      doubleInfo = doubleInfoWallFunctions[iMarker];
      break;
    }
  }

  return doubleInfo;
}

su2double CConfig::GetEngineInflowTarget(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return engineInflowTarget[iMarkerEngineInflow];
}

su2double CConfig::GetInflowPressure(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowPressure[iMarkerEngineInflow];
}

su2double CConfig::GetInflowMassFlow(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowMassFlow[iMarkerEngineInflow];
}

su2double CConfig::GetInflowReverseMassFlow(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowReverseMassFlow[iMarkerEngineInflow];
}

su2double CConfig::GetInflowTotalPressure(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowTotalPressure[iMarkerEngineInflow];
}

su2double CConfig::GetInflowTemperature(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowTemperature[iMarkerEngineInflow];
}

su2double CConfig::GetInflowTotalTemperature(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowTotalTemperature[iMarkerEngineInflow];
}

su2double CConfig::GetInflowRamDrag(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowRamDrag[iMarkerEngineInflow];
}

su2double CConfig::GetInflowForce(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowForce[iMarkerEngineInflow];
}

su2double CConfig::GetInflowPower(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowPower[iMarkerEngineInflow];
}

su2double CConfig::GetInflowMach(const string& marker) const {
  unsigned short iMarkerEngineInflow;
  for (iMarkerEngineInflow = 0; iMarkerEngineInflow < nMarkerEngineInflow; iMarkerEngineInflow++)
    if (markerEngineInflow[iMarkerEngineInflow] == marker) break;
  return inflowMach[iMarkerEngineInflow];
}

su2double CConfig::GetExhaustPressure(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustPressure[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustTemperature(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustTemperature[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustMassFlow(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustMassFlow[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustTotalPressure(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustTotalPressure[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustTotalTemperature(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustTotalTemperature[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustGrossThrust(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustGrossThrust[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustForce(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustForce[iMarkerEngineExhaust];
}

su2double CConfig::GetExhaustPower(const string& marker) const {
  unsigned short iMarkerEngineExhaust;
  for (iMarkerEngineExhaust = 0; iMarkerEngineExhaust < nMarkerEngineExhaust; iMarkerEngineExhaust++)
    if (markerEngineExhaust[iMarkerEngineExhaust] == marker) break;
  return exhaustPower[iMarkerEngineExhaust];
}

su2double CConfig::GetActDiskInletPressure(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletPressure[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskInletTotalPressure(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletTotalPressure[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskInletRamDrag(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletRamDrag[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskInletForce(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletForce[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskInletPower(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletPower[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskOutletPressure(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletPressure[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletTotalPressure(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletTotalPressure[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletGrossThrust(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletGrossThrust[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletForce(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletForce[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletPower(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletPower[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletThrustBEM(string marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletThrustBEM[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletTorqueBEM(string marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletTorqueBEM[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskInletTemperature(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletTemperature[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskInletTotalTemperature(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletTotalTemperature[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskOutletTemperature(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletTemperature[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskOutletTotalTemperature(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletTotalTemperature[iMarkerActDiskOutlet];
}

su2double CConfig::GetActDiskInletMassFlow(const string& marker) const {
  unsigned short iMarkerActDiskInlet;
  for (iMarkerActDiskInlet = 0; iMarkerActDiskInlet < nMarkerActDiskInlet; iMarkerActDiskInlet++)
    if (markerActDiskInlet[iMarkerActDiskInlet] == marker) break;
  return actDiskInletMassFlow[iMarkerActDiskInlet];
}

su2double CConfig::GetActDiskOutletMassFlow(const string& marker) const {
  unsigned short iMarkerActDiskOutlet;
  for (iMarkerActDiskOutlet = 0; iMarkerActDiskOutlet < nMarkerActDiskOutlet; iMarkerActDiskOutlet++)
    if (markerActDiskOutlet[iMarkerActDiskOutlet] == marker) break;
  return actDiskOutletMassFlow[iMarkerActDiskOutlet];
}

su2double CConfig::GetDisplValue(const string& valMarker) const {
  unsigned short iMarkerDisplacement;
  for (iMarkerDisplacement = 0; iMarkerDisplacement < nMarkerDisplacement; iMarkerDisplacement++)
    if (markerDisplacement[iMarkerDisplacement] == valMarker) break;
  return displValue[iMarkerDisplacement];
}

su2double CConfig::GetLoadValue(const string& valMarker) const {
  unsigned short iMarkerLoad;
  for (iMarkerLoad = 0; iMarkerLoad < nMarkerLoad; iMarkerLoad++)
    if (markerLoad[iMarkerLoad] == valMarker) break;
  return loadValue[iMarkerLoad];
}

su2double CConfig::GetDamperConstant(const string& valMarker) const {
  unsigned short iMarkerDamper;
  for (iMarkerDamper = 0; iMarkerDamper < nMarkerDamper; iMarkerDamper++)
    if (markerDamper[iMarkerDamper] == valMarker) break;
  return damperConstant[iMarkerDamper];
}

su2double CConfig::GetLoadDirValue(const string& valMarker) const {
  unsigned short iMarkerLoadDir;
  for (iMarkerLoadDir = 0; iMarkerLoadDir < nMarkerLoadDir; iMarkerLoadDir++)
    if (markerLoadDir[iMarkerLoadDir] == valMarker) break;
  return loadDirValue[iMarkerLoadDir];
}

su2double CConfig::GetLoadDirMultiplier(const string& valMarker) const {
  unsigned short iMarkerLoadDir;
  for (iMarkerLoadDir = 0; iMarkerLoadDir < nMarkerLoadDir; iMarkerLoadDir++)
    if (markerLoadDir[iMarkerLoadDir] == valMarker) break;
  return loadDirMultiplier[iMarkerLoadDir];
}

su2double CConfig::GetDispDirValue(const string& valMarker) const {
  unsigned short iMarkerDispDir;
  for (iMarkerDispDir = 0; iMarkerDispDir < nMarkerDispDir; iMarkerDispDir++)
    if (markerDispDir[iMarkerDispDir] == valMarker) break;
  return dispDirValue[iMarkerDispDir];
}

su2double CConfig::GetDispDirMultiplier(const string& valMarker) const {
  unsigned short iMarkerDispDir;
  for (iMarkerDispDir = 0; iMarkerDispDir < nMarkerDispDir; iMarkerDispDir++)
    if (markerDispDir[iMarkerDispDir] == valMarker) break;
  return dispDirMultiplier[iMarkerDispDir];
}

const su2double* CConfig::GetLoadDir(const string& valMarker) const {
  unsigned short iMarkerLoadDir;
  for (iMarkerLoadDir = 0; iMarkerLoadDir < nMarkerLoadDir; iMarkerLoadDir++)
    if (markerLoadDir[iMarkerLoadDir] == valMarker) break;
  return loadDir[iMarkerLoadDir];
}

const su2double* CConfig::GetDispDir(const string& valMarker) const {
  unsigned short iMarkerDispDir;
  for (iMarkerDispDir = 0; iMarkerDispDir < nMarkerDispDir; iMarkerDispDir++)
    if (markerDispDir[iMarkerDispDir] == valMarker) break;
  return dispDir[iMarkerDispDir];
}

su2double CConfig::GetWallEmissivity(const string& valMarker) const {
  for (auto iMarker = 0u; iMarker < nMarkerEmissivity; iMarker++)
    if (markerEmissivity[iMarker] == valMarker) return wallEmissivity[iMarker];
  return 0;
}

bool CConfig::GetMarkerStrongBC(const string& valMarker) const {
  unsigned short iMarkerStrongBC = 0;

  for (iMarkerStrongBC = 0; iMarkerStrongBC < nMarkerStrongBC; iMarkerStrongBC++)
    if (markerStrongBC[iMarkerStrongBC] == valMarker) return true;

  return false;
}

short CConfig::FindInterfaceMarker(unsigned short iInterface) const {
  /*--- The names of the two markers that form the interface. ---*/
  const auto& sideA = markerZoneInterface[2 * iInterface];
  const auto& sideB = markerZoneInterface[2 * iInterface + 1];
  for (unsigned short iMarker = 0; iMarker < nMarkerAll; iMarker++) {
    /*--- If the marker is sideA or sideB of the interface (order does not matter). ---*/
    const auto& tag = markerAllTagBound[iMarker];
    if ((tag == sideA) || (tag == sideB)) return iMarker;
  }
  return -1;
}

short CConfig::FindMixingPlaneInterfaceMarker(unsigned short nMarker, unsigned short iMarkerInt) const {
  short mark;
  for (auto iMarker = 0; iMarker < nMarker; iMarker++) {
    /*--- If the tag GetMarker_All_MixingPlaneInterface equals the index we are looping at ---*/
    if (GetMarkerAllMixingPlaneInterface(iMarker) == iMarkerInt) {
      /*--- We have identified the local index of the marker ---*/
      /*--- Store the identifier for the marker ---*/
      mark = iMarker;
      /*--- Exit the for loop: we have found the local index for Mixing-Plane interface ---*/
      return mark;
    }
    /*--- If the tag hasn't matched any tag within the donor markers ---*/
    mark = -1;
  }
  return mark;
}

void CConfig::GEMMTick(double* valStartTime) const {
#ifdef PROFILE

#ifdef HAVE_MKL
  *valStartTime = dsecnd();
#else
  *valStartTime = SU2_MPI::Wtime();
#endif

#endif
}

void CConfig::GEMMTock(double valStartTime, int m, int n, int k) const {
#ifdef PROFILE

  /* Determine the timing value. The actual function called depends on
     the type of executable. */
  double val_stop_time = 0.0;

#ifdef HAVE_MKL
  val_stop_time = dsecnd();
#else
  val_stop_time = SU2_MPI::Wtime();
#endif

  /* Compute the elapsed time. */
  const double val_elapsed_time = val_stop_time - valStartTime;

  /* Create the CLong3T from the m-n-k values and check if it is already
     stored in the map GEMM_Profile_MNK. */
  CLong3T MNK(m, n, k);
  map<CLong3T, int>::iterator MI = GEMM_Profile_MNK.find(MNK);

  if (MI == GEMM_Profile_MNK.end()) {
    /* Entry is not present yet. Create it. */
    const int ind = GEMM_Profile_MNK.size();
    GEMM_Profile_MNK[MNK] = ind;

    GEMM_Profile_NCalls.push_back(1);
    GEMM_Profile_TotTime.push_back(val_elapsed_time);
    GEMM_Profile_MinTime.push_back(val_elapsed_time);
    GEMM_Profile_MaxTime.push_back(val_elapsed_time);
  } else {
    /* Entry is already present. Determine its index in the
       map and update the corresponding vectors. */
    const int ind = MI->second;
    ++GEMM_Profile_NCalls[ind];
    GEMM_Profile_TotTime[ind] += val_elapsed_time;
    GEMM_Profile_MinTime[ind] = min(GEMM_Profile_MinTime[ind], val_elapsed_time);
    GEMM_Profile_MaxTime[ind] = max(GEMM_Profile_MaxTime[ind], val_elapsed_time);
  }

#endif
}

void CConfig::GEMMProfilingCSV() {
#ifdef PROFILE

  /* Initialize the rank to the master node. */
  int rank = MASTER_NODE;

#ifdef HAVE_MPI
  /* Parallel executable. The profiling data must be sent to the master node.
     First determine the rank and size. */
  int size;
  SU2_MPI::Comm_rank(SU2_MPI::GetComm(), &rank);
  SU2_MPI::Comm_size(SU2_MPI::GetComm(), &size);

  /* Check for the master node. */
  if (rank == MASTER_NODE) {
    /* Master node. Loop over the other ranks to receive their data. */
    for (int proc = 1; proc < size; ++proc) {
      /* Block until a message from this processor arrives. Determine
         the number of entries in the receive buffers. */
      SU2_MPI::Status status;
      SU2_MPI::Probe(proc, 0, SU2_MPI::GetComm(), &status);

      int nEntries;
      SU2_MPI::Get_count(&status, MPI_LONG, &nEntries);

      /* Allocate the memory for the receive buffers and receive the
         three messages using blocking receives. */
      vector<long> recvBufNCalls(nEntries);
      vector<double> recvBufTotTime(nEntries);
      vector<double> recvBufMinTime(nEntries);
      vector<double> recvBufMaxTime(nEntries);
      vector<long> recvBufMNK(3 * nEntries);

      SU2_MPI::Recv(recvBufNCalls.data(), recvBufNCalls.size(), MPI_LONG, proc, 0, SU2_MPI::GetComm(), &status);
      SU2_MPI::Recv(recvBufTotTime.data(), recvBufTotTime.size(), MPI_DOUBLE, proc, 1, SU2_MPI::GetComm(), &status);
      SU2_MPI::Recv(recvBufMinTime.data(), recvBufMinTime.size(), MPI_DOUBLE, proc, 2, SU2_MPI::GetComm(), &status);
      SU2_MPI::Recv(recvBufMaxTime.data(), recvBufMaxTime.size(), MPI_DOUBLE, proc, 3, SU2_MPI::GetComm(), &status);
      SU2_MPI::Recv(recvBufMNK.data(), recvBufMNK.size(), MPI_LONG, proc, 4, SU2_MPI::GetComm(), &status);

      /* Loop over the number of entries. */
      for (int i = 0; i < nEntries; ++i) {
        /* Create the CLong3T from the M-N-K values and check if it is already
           stored in the map GEMM_Profile_MNK. */
        CLong3T MNK(recvBufMNK[3 * i], recvBufMNK[3 * i + 1], recvBufMNK[3 * i + 2]);
        map<CLong3T, int>::iterator MI = GEMM_Profile_MNK.find(MNK);

        if (MI == GEMM_Profile_MNK.end()) {
          /* Entry is not present yet. Create it. */
          const int ind = GEMM_Profile_MNK.size();
          GEMM_Profile_MNK[MNK] = ind;

          GEMM_Profile_NCalls.push_back(recvBufNCalls[i]);
          GEMM_Profile_TotTime.push_back(recvBufTotTime[i]);
          GEMM_Profile_MinTime.push_back(recvBufMinTime[i]);
          GEMM_Profile_MaxTime.push_back(recvBufMaxTime[i]);
        } else {
          /* Entry is already present. Determine its index in the
             map and update the corresponding vectors. */
          const int ind = MI->second;
          GEMM_Profile_NCalls[ind] += recvBufNCalls[i];
          GEMM_Profile_TotTime[ind] += recvBufTotTime[i];
          GEMM_Profile_MinTime[ind] = min(GEMM_Profile_MinTime[ind], recvBufMinTime[i]);
          GEMM_Profile_MaxTime[ind] = max(GEMM_Profile_MaxTime[ind], recvBufMaxTime[i]);
        }
      }
    }
  } else {
    /* Not the master node. Create the send buffer for the MNK data. */
    vector<long> sendBufMNK(3 * GEMM_Profile_NCalls.size());
    for (map<CLong3T, int>::iterator MI = GEMM_Profile_MNK.begin(); MI != GEMM_Profile_MNK.end(); ++MI) {
      const int ind = 3 * MI->second;
      sendBufMNK[ind] = MI->first.long0;
      sendBufMNK[ind + 1] = MI->first.long1;
      sendBufMNK[ind + 2] = MI->first.long2;
    }

    /* Send the data to the master node using blocking sends. */
    SU2_MPI::Send(GEMM_Profile_NCalls.data(), GEMM_Profile_NCalls.size(), MPI_LONG, MASTER_NODE, 0, SU2_MPI::GetComm());
    SU2_MPI::Send(GEMM_Profile_TotTime.data(), GEMM_Profile_TotTime.size(), MPI_DOUBLE, MASTER_NODE, 1,
                  SU2_MPI::GetComm());
    SU2_MPI::Send(GEMM_Profile_MinTime.data(), GEMM_Profile_MinTime.size(), MPI_DOUBLE, MASTER_NODE, 2,
                  SU2_MPI::GetComm());
    SU2_MPI::Send(GEMM_Profile_MaxTime.data(), GEMM_Profile_MaxTime.size(), MPI_DOUBLE, MASTER_NODE, 3,
                  SU2_MPI::GetComm());
    SU2_MPI::Send(sendBufMNK.data(), sendBufMNK.size(), MPI_LONG, MASTER_NODE, 4, SU2_MPI::GetComm());
  }

#endif

  /*--- The master rank will write the file ---*/
  if (rank == MASTER_NODE) {
    /* Store the elements of the map GEMM_Profile_MNK in
       vectors for post processing reasons. */
    const unsigned int nItems = GEMM_Profile_MNK.size();
    vector<long> M(nItems), N(nItems), K(nItems);
    for (map<CLong3T, int>::iterator MI = GEMM_Profile_MNK.begin(); MI != GEMM_Profile_MNK.end(); ++MI) {
      const int ind = MI->second;
      M[ind] = MI->first.long0;
      N[ind] = MI->first.long1;
      K[ind] = MI->first.long2;
    }

    /* In order to create a nicer output the profiling data is sorted in
       terms of CPU time spent. Create a vector of pairs for carrying
       out this sort. */
    vector<pair<double, unsigned int> > sortedTime;

    for (unsigned int i = 0; i < GEMM_Profile_TotTime.size(); ++i)
      sortedTime.push_back(make_pair(GEMM_Profile_TotTime[i], i));

    sort(sortedTime.begin(), sortedTime.end());

    /* Open the profiling file. */
    ofstream Profile_File;
    Profile_File.precision(15);
    Profile_File.open("gemm_profiling.csv");

    /* Create the CSV header */
    Profile_File
        << "\"Total_Time\", \"N_Calls\", \"Avg_Time\", \"Min_Time\", \"Max_Time\", \"M\", \"N\", \"K\", \"Avg GFLOPs\""
        << endl;

    /* Loop through the different items, where the item with the largest total time is
       written first. As sortedTime is sorted in increasing order, the sequence of
       sortedTime must be reversed. */
    for (vector<pair<double, unsigned int> >::reverse_iterator rit = sortedTime.rbegin(); rit != sortedTime.rend();
         ++rit) {
      /* Determine the original index in the profiling vectors. */
      const unsigned int ind = rit->second;
      const double AvgTime = GEMM_Profile_TotTime[ind] / GEMM_Profile_NCalls[ind];
      const double GFlops = 2.0e-9 * M[ind] * N[ind] * K[ind] / AvgTime;

      /* Write the data. */
      Profile_File << scientific << GEMM_Profile_TotTime[ind] << ", " << GEMM_Profile_NCalls[ind] << ", " << AvgTime
                   << ", " << GEMM_Profile_MinTime[ind] << ", " << GEMM_Profile_MaxTime[ind] << ", " << M[ind] << ", "
                   << N[ind] << ", " << K[ind] << ", " << GFlops << endl;
    }

    /* Close the file. */
    Profile_File.close();
  }

#endif
}

void CConfig::SetFreeStreamTurboNormal(const su2double* turboNormal) {
  freeStreamTurboNormal[0] = turboNormal[0];
  freeStreamTurboNormal[1] = turboNormal[1];
  freeStreamTurboNormal[2] = 0.0;
}

void CConfig::SetMultizone(const CConfig* driverConfig, const CConfig* const* configContainer) {
  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    if (configContainer[iZone]->GetTimeDomain() != GetTimeDomain()) {
      SU2_MPI::Error("Option TIME_DOMAIN must be the same in all zones.", CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetnTimeIter() != GetnTimeIter()) {
      SU2_MPI::Error("Option TIME_ITER must be the same in all zones.", CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetnOuterIter() != GetnOuterIter()) {
      SU2_MPI::Error("Option OUTER_ITER must be the same in all zones.", CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetTimeStep() != GetTimeStep()) {
      SU2_MPI::Error("Option TIME_STEP must be the same in all zones.", CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetUnstCFL() != 0.0) {
      SU2_MPI::Error(
          "Option UNST_CFL_NUMBER cannot be used in multizone problems (must be 0),"
          " use a fixed TIME_STEP instead.",
          CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetMultizoneProblem() != GetMultizoneProblem()) {
      SU2_MPI::Error("Option MULTIZONE must be the same in all zones.", CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetMultizoneMesh() != GetMultizoneMesh()) {
      SU2_MPI::Error("Option MULTIZONE_MESH must be the same in all zones.", CURRENT_FUNCTION);
    }
    if (configContainer[iZone]->GetWndCauchyCrit()) {
      SU2_MPI::Error("Option WINDOW_CAUCHY_CRIT must be deactivated for multizone problems.", CURRENT_FUNCTION);
    }
  }
  if (driverConfig->GetWndCauchyCrit()) {
    SU2_MPI::Error("Option WINDOW_CAUCHY_CRIT must be deactivated for multizone problems.", CURRENT_FUNCTION);
  }

  bool multiblockDriver = false;
  for (unsigned short iFiles = 0; iFiles < driverConfig->GetnVolumeOutputFiles(); iFiles++) {
    if (driverConfig->GetVolumeOutputFiles()[iFiles] == OutputType::PARAVIEW_MULTIBLOCK) {
      multiblockDriver = true;
    }
  }

  bool multiblockZone = false;
  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    multiblockZone = false;
    for (unsigned short iFiles = 0; iFiles < configContainer[iZone]->GetnVolumeOutputFiles(); iFiles++) {
      if (configContainer[iZone]->GetVolumeOutputFiles()[iFiles] == OutputType::PARAVIEW_MULTIBLOCK) {
        multiblockZone = true;
      }
    }
    if (multiblockZone != multiblockDriver) {
      SU2_MPI::Error(
          "To enable PARAVIEW_MULTIBLOCK output, add it to OUTPUT_FILES option in main config and\n"
          "remove option from sub-config files.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Fix the Time Step for all subdomains, for the case of time-dependent problems ---*/
  if (driverConfig->GetTimeDomain()) {
    deltaUnstTime = driverConfig->GetTimeStep();

    timeDomain = true;
  }

  /*------------------------------------------------------------*/
  /*------ Determine the special properties of the problem -----*/
  /*------------------------------------------------------------*/

  bool fluidZone = false;
  bool structuralZone = false;

  /*--- If there is at least a fluid and a structural zone ---*/
  for (auto iZone = 0u; iZone < nZone; iZone++) {
    fluidZone |= configContainer[iZone]->GetFluidProblem();
    structuralZone |= configContainer[iZone]->GetStructuralProblem();
  }

  if (structuralZone) relaxation = true;

  /*--- If the problem has FSI properties ---*/
  fsiProblem = fluidZone && structuralZone;

  multizoneResidual = true;
}
