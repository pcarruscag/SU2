/*!
 * \file CMultizoneOutput.cpp
 * \brief Main subroutines for multizone output
 * \author R. Sanchez, T. Albring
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

#include "../../include/output/CMultizoneOutput.hpp"

CMultizoneOutput::CMultizoneOutput(const CConfig* driverConfig, const CConfig* const* config, unsigned short nDim)
    : COutput(driverConfig, nDim, false) {
  unsigned short iZone = 0;

  nZone = driverConfig->GetnZone();

  bgsResName = "BGS_RES";

  writeZone = false;

  /*--- If the zone output is disabled for every zone ---*/
  for (iZone = 0; iZone < nZone; iZone++) {
    writeZone = config[iZone]->GetWrtZoneConv();
  }

  if (nRequestedHistoryFields == 0) {
    requestedHistoryFields.emplace_back("ITER");
    if (config[ZONE_0]->GetTimeDomain()) requestedHistoryFields.emplace_back("CUR_TIME");
    for (iZone = 0; iZone < nZone; iZone++) {
      requestedHistoryFields.emplace_back(bgsResName + "[" + PrintingToolbox::to_string(iZone) + "]");
      requestedHistoryFields.emplace_back("AVG_RES[" + PrintingToolbox::to_string(iZone) + "]");
    }
    nRequestedHistoryFields = requestedHistoryFields.size();
  }

  if (nRequestedScreenFields == 0) {
    if (config[ZONE_0]->GetTimeDomain()) requestedScreenFields.emplace_back("TIME_ITER");
    requestedScreenFields.emplace_back("OUTER_ITER");
    for (iZone = 0; iZone < nZone; iZone++) {
      requestedScreenFields.emplace_back("AVG_" + bgsResName + "[" + PrintingToolbox::to_string(iZone) + "]");
    }
    nRequestedScreenFields = requestedScreenFields.size();
  }

  multiZoneHeaderString = "Multizone Summary";

  historyFilename = driverConfig->GetCaseName();

  /*--- Add the correct file extension depending on the file format ---*/

  string histExt = ".csv";
  if (driverConfig->GetTabularFileFormat() == TabOutput::TAB_TECPLOT) histExt = ".dat";

  historyFilename += histExt;

  /*--- Set the default convergence field --- */

  if (convFields.empty()) convFields.emplace_back("AVG_BGS_RES[0]");
}

void CMultizoneOutput::LoadMultizoneHistoryData(const COutput* const* output, const CConfig* const* config) {
  string nameMultizone, zoneIndex;
  su2double comboValue = 0;

  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    zoneIndex = "[" + PrintingToolbox::to_string(iZone) + "]";

    /*--- For all the variables per solver ---*/
    for (const auto& item : output[iZone]->GetHistoryFields()) {
      const auto& name = item.first;
      if (name != "TIME_ITER" && name != "OUTER_ITER") {
        nameMultizone = name + zoneIndex;
        SetHistoryOutputValue(nameMultizone, item.second.value);
      }
      if (name == "COMBO") {
        comboValue += item.second.value;
      }
    }

    /*-- Load the PerSurface values.- ---*/
    for (const auto& item : output[iZone]->GetHistoryPerSurfaceFields()) {
      const auto& name = item.first;
      nameMultizone = name + zoneIndex;

      unsigned short iMarker = 0;
      for (const auto& field : item.second) {
        SetHistoryOutputPerSurfaceValue(nameMultizone, field.value, iMarker++);
      }
    }
  }
  SetHistoryOutputValue("COMBO", comboValue);
}

void CMultizoneOutput::SetMultizoneHistoryOutputFields(const COutput* const* output, const CConfig* const* config) {
  string name, header, group, zoneIndex;

  /*--- Set the fields ---*/
  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    const auto& zoneHistoryFields = output[iZone]->GetHistoryFields();
    zoneIndex = "[" + PrintingToolbox::to_string(iZone) + "]";

    /*--- For all the variables per solver ---*/
    for (const auto& nameSinglezone : output[iZone]->GetHistoryOutputList()) {
      if (nameSinglezone != "TIME_ITER" && nameSinglezone != "OUTER_ITER") {
        const auto& field = zoneHistoryFields.at(nameSinglezone);

        name = nameSinglezone + zoneIndex;
        header = field.fieldName + zoneIndex;
        group = field.outputGroup + zoneIndex;

        AddHistoryOutput(name, header, field.screenFormat, group, "", field.fieldType);
      }
    }

    /*--- Prepare marker lists that are passed to 'AddHistoryOutputPerSurface'. ---*/
    vector<string> markerAnalyze;
    for (unsigned short iMarkerAnalyze = 0; iMarkerAnalyze < config[iZone]->GetnMarkerAnalyze(); iMarkerAnalyze++) {
      markerAnalyze.push_back(config[iZone]->GetMarkerAnalyzeTagBound(iMarkerAnalyze));
    }

    vector<string> markerMonitoring;
    for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config[iZone]->GetnMarkerMonitoring();
         iMarkerMonitoring++) {
      markerMonitoring.push_back(config[iZone]->GetMarkerMonitoringTagBound(iMarkerMonitoring));
    }

    /*--- Add the PerSurface outputs. ---*/
    const auto& zoneHistoryPerSurfaceFields = output[iZone]->GetHistoryPerSurfaceFields();

    for (const auto& nameSinglezone : output[iZone]->GetHistoryOutputPerSurfaceList()) {
      const auto& field = zoneHistoryPerSurfaceFields.at(nameSinglezone);

      name = nameSinglezone + zoneIndex;

      /*--- Remove the unnecessary marker name from the fieldName, i.e. "Avg_Massflow(inlet)"->"Avg_Massflow". ---*/
      /*--- Note that index zero in 'field[0]' refers to a specific marker. Some attributes remain constant over the
         markers like the first part of the name, the screenFormat and the fieldType. ---*/
      string baseheader;
      const auto pos = field[0].fieldName.find('(');
      if (pos != std::string::npos)
        baseheader = field[0].fieldName.substr(0, pos);
      else
        SU2_MPI::Error("Cannot process PerSurface *_SURF history output: " + baseheader, CURRENT_FUNCTION);

      header = baseheader + zoneIndex;
      /*--- Attach zone-index to the group after determining which group it is. ---*/
      group = field[0].outputGroup;

      /*--- Determine whether Maker_Analyze/Monitoring has to be used. ---*/
      auto* marker = &markerMonitoring;
      if ((group == "FLOW_COEFF_SURF") || (group == "SPECIES_COEFF_SURF"))
        marker = &markerAnalyze;
      else if (group != "AERO_COEFF_SURF" && group != "HEAT_SURF")
        SU2_MPI::Error("Per Surface output group unknown: " + group, CURRENT_FUNCTION);

      group += zoneIndex;

      AddHistoryOutputPerSurface(name, header, field[0].screenFormat, group, *marker, field[0].fieldType);
    }
  }
  AddHistoryOutput("COMBO", "ComboObj", ScreenOutputFormat::SCIENTIFIC, "COMBO", "Combined obj. function value.",
                   HistoryFieldType::COEFFICIENT);
}

bool CMultizoneOutput::WriteScreenHeader(const CConfig* config) {
  /*--- Print header if the outer iteration is zero or zonal convergence is printed ---*/

  return curOuterIter == 0 || writeZone;

  /*--- Always print header if it is forced ---*/

  if (headerNeeded) {
    headerNeeded = false;
    return true;
  }

  return false;
}

bool CMultizoneOutput::WriteScreenOutput(const CConfig* config) {
  unsigned long screenWrtFreqOuter = config->GetScreenWrtFreq(1);
  unsigned long screenWrtFreqTime = config->GetScreenWrtFreq(0);

  /*--- Check if screen output should be written --- */

  if (!PrintOutput(curTimeIter, screenWrtFreqTime) && !(curTimeIter == config->GetnTimeIter() - 1)) {
    return false;
  }

  if (convergence) {
    return true;
  }

  if (!PrintOutput(curOuterIter, screenWrtFreqOuter) && !(curOuterIter == config->GetnOuterIter() - 1)) {
    return false;
  }

  return true;
}

bool CMultizoneOutput::WriteHistoryFileOutput(const CConfig* config) {
  unsigned long historyWrtFreqOuter = config->GetHistoryWrtFreq(1);
  unsigned long historyWrtFreqTime = config->GetHistoryWrtFreq(0);

  /*--- Check if screen output should be written --- */

  if (!PrintOutput(curTimeIter, historyWrtFreqTime) && !(curTimeIter == config->GetnTimeIter() - 1)) {
    return false;
  }

  if (convergence) {
    return true;
  }

  if (!PrintOutput(curOuterIter, historyWrtFreqOuter) && !(curOuterIter == config->GetnOuterIter() - 1)) {
    return false;
  }

  return true;
}
