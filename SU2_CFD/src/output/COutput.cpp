/*!
 * \file COutput.cpp
 * \brief Main subroutines for output solver information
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

#include <iostream>
#include <csignal>

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

#include "../../include/output/COutput.hpp"
#include "../../include/output/CTurboOutput.hpp"
#include "../../include/output/filewriter/CFVMDataSorter.hpp"
#include "../../include/output/filewriter/CFEMDataSorter.hpp"
#include "../../include/output/filewriter/CCGNSFileWriter.hpp"
#include "../../include/output/filewriter/CSurfaceFVMDataSorter.hpp"
#include "../../include/output/filewriter/CSurfaceFEMDataSorter.hpp"
#include "../../include/output/filewriter/CParaviewFileWriter.hpp"
#include "../../include/output/filewriter/CSTLFileWriter.hpp"
#include "../../include/output/filewriter/CParaviewBinaryFileWriter.hpp"
#include "../../include/output/filewriter/CParaviewXMLFileWriter.hpp"
#include "../../include/output/filewriter/CParaviewVTMFileWriter.hpp"
#include "../../include/output/filewriter/CTecplotFileWriter.hpp"
#include "../../include/output/filewriter/CTecplotBinaryFileWriter.hpp"
#include "../../include/output/filewriter/CCSVFileWriter.hpp"
#include "../../include/output/filewriter/CSU2FileWriter.hpp"
#include "../../include/output/filewriter/CSU2BinaryFileWriter.hpp"
#include "../../include/output/filewriter/CSU2MeshFileWriter.hpp"
#include "../../include/output/filewriter/CSU2MeshBinaryFileWriter.hpp"

namespace {
volatile sig_atomic_t stop;

void SignalHandler(int signum) {
  std::cout << "Interrupt signal (" << signum << ") received, saving files and exiting.\n";
  stop = 1;
}
}  // namespace

COutput::COutput(const CConfig* config, unsigned short ndim, bool valFemOutput)
    : rank(SU2_MPI::GetRank()),
      size(SU2_MPI::GetSize()),
      nDim(ndim),
      multiZone(config->GetMultizoneProblem()),
      gridMovement(config->GetDynamicGrid()),
      femOutput(valFemOutput),
      siUnits(config->GetSystemMeasurements() == SI),
      usUnits(config->GetSystemMeasurements() == US) {
  cauchyTimeConverged = false;
  maxTimeDelayActive = false;
  prevStopTime = 0.0;

  convergenceTable = new PrintingToolbox::CTablePrinter(&std::cout);
  multiZoneHeaderTable = new PrintingToolbox::CTablePrinter(&std::cout);
  fileWritingTable = new PrintingToolbox::CTablePrinter(&std::cout);
  historyFileTable = new PrintingToolbox::CTablePrinter(&histFile, "");

  /*--- Set default filenames ---*/

  surfaceFilename = "surface";
  volumeFilename = "volume";
  restartFilename = "restart";

  /*--- Retrieve the history filename, including extension ---*/

  historyFilename = config->GetHistoryFileName();

  historySep = ",";

  /*--- Initialize residual ---*/

  rhoResNew = EPS;
  rhoResOld = EPS;

  nRequestedHistoryFields = config->GetnHistoryOutput();
  for (unsigned short iField = 0; iField < nRequestedHistoryFields; iField++) {
    requestedHistoryFields.push_back(config->GetHistoryOutputField(iField));
  }

  nRequestedScreenFields = config->GetnScreenOutput();
  for (unsigned short iField = 0; iField < nRequestedScreenFields; iField++) {
    requestedScreenFields.push_back(config->GetScreenOutputField(iField));
  }

  nRequestedVolumeFields = config->GetnVolumeOutput();
  for (unsigned short iField = 0; iField < nRequestedVolumeFields; iField++) {
    requestedVolumeFields.push_back(config->GetVolumeOutputField(iField));
  }

  /*--- Default is to write history to file and screen --- */

  noWriting = false;

  /*--- Initialize convergence monitoring structure ---*/

  nCauchyElems = config->GetCauchyElems();
  cauchyEps = config->GetCauchyEps();
  minLogResidual = config->GetMinLogResidual();

  for (unsigned short iField = 0; iField < config->GetnConvField(); iField++) {
    convFields.emplace_back(config->GetConvField(iField));
  }

  newFunc = vector<su2double>(convFields.size());
  oldFunc = vector<su2double>(convFields.size());
  cauchySerie = vector<vector<su2double>>(convFields.size(), vector<su2double>(nCauchyElems, 0.0));
  cauchyValue = 0.0;
  convergence = false;
  convergenceInterrupted = false;

  /*--- Initialize time convergence monitoring structure ---*/

  nWndCauchyElems = config->GetWndCauchyElems();
  wndCauchyEps = config->GetWndCauchyEps();

  wndConvFields.reserve(config->GetnWndConvField());
  for (unsigned short iField = 0; iField < config->GetnWndConvField(); iField++) {
    wndConvFields.emplace_back(config->GetWndConvField(iField));
  }

  wndOldFunc = vector<su2double>(wndConvFields.size());
  wndNewFunc = vector<su2double>(wndConvFields.size());
  wndCauchySerie = vector<vector<su2double>>(wndConvFields.size(), vector<su2double>(nWndCauchyElems, 0.0));
  wndCauchyValue = 0.0;
  timeConvergence = false;

  /*--- Check that the number of cauchy elems is not too large ---*/

  if (nCauchyElems > 1000) {
    SU2_MPI::Error("Number of Cauchy Elems must be smaller than 1000", CURRENT_FUNCTION);
  }
  if (nWndCauchyElems > 1000) {
    SU2_MPI::Error("Number of Time Cauchy Elems must be smaller than 1000", CURRENT_FUNCTION);
  }

  /*--- Initialize all convergence flags to false. ---*/

  convergence = false;

  buildFieldIndexCache = false;
  curInnerIter = 0;
  curOuterIter = 0;
  curTimeIter = 0;

  volumeDataSorter = nullptr;
  volumeDataSorterCompact = nullptr;
  surfaceDataSorter = nullptr;

  headerNeeded = false;

  /*--- Setup a signal handler for SIGTERM. ---*/

  signal(SIGTERM, SignalHandler);
}

COutput::~COutput() {
  delete convergenceTable;
  delete multiZoneHeaderTable;
  delete fileWritingTable;
  delete historyFileTable;
  delete volumeDataSorter;
  delete volumeDataSorterCompact;
  delete surfaceDataSorter;
}

void COutput::SetHistoryOutput(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned long timeIter,
                               unsigned long outerIter, unsigned long innerIter) {
  curTimeIter = timeIter;
  curAbsTimeIter = max(timeIter, config->GetStartWindowIteration()) - config->GetStartWindowIteration();
  curOuterIter = outerIter;
  curInnerIter = innerIter;

  /*--- Retrieve residual and extra data -----------------------------------------------------------------*/

  LoadCommonHistoryData(config);

  LoadHistoryData(config, geometry, solverContainer);

  ConvergenceMonitoring(config, curInnerIter);

  PostprocessHistoryData(config);

  MonitorTimeConvergence(config, curTimeIter);

  OutputScreenAndHistory(config);
}

void COutput::SetHistoryOutput(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  /*--- Retrieve residual and extra data -----------------------------------------------------------------*/

  LoadCommonHistoryData(config);

  LoadHistoryData(config, geometry, solverContainer);

  ConvergenceMonitoring(config, curInnerIter);

  PostprocessHistoryData(config);
}

void COutput::SetObjectiveFunctionValues(CGeometry* geometry, CSolver** solverContainer, CConfig* config) {
  LoadCustomAndComboObjectiveFunctions(config, geometry, solverContainer);
}

void COutput::SetHistoryOutput(CGeometry**** geometry, CSolver***** solver, CConfig** config,
                               std::shared_ptr<CTurbomachineryStagePerformance>(turboStagePerf),
                               su2vector<std::shared_ptr<CTurboOutput>> turboBladePerfs, unsigned short valIZone,
                               unsigned long timeIter, unsigned long outerIter, unsigned long innerIter,
                               unsigned short iInst) {
  unsigned long iter = innerIter;

  if (config[ZONE_0]->GetMultizoneProblem()) iter = outerIter;

  /*--- Turbomachinery Performance Screen summary output---*/
  if (iter % 100 == 0 && rank == MASTER_NODE) {
    SetTurboPerformanceOutput(turboBladePerfs, config[valIZone], timeIter, outerIter,
                              innerIter);                                                   // Blade-row index scree
    SetTurboMultiZonePerformanceOutput(turboStagePerf, turboBladePerfs, config[valIZone]);  // Stage performance screen
  }

  for (int iZone = 0; iZone < config[ZONE_0]->GetnZone(); iZone++) {
    if (rank == MASTER_NODE) {
      WriteTurboSpanwisePerformance(turboBladePerfs, geometry[iZone][iInst][MESH_0], config, iZone);  // Spanwise files
    }
  }

  /*--- Update turboperformance history file*/
  if (rank == MASTER_NODE) {
    LoadTurboHistoryData(turboStagePerf, turboBladePerfs, config[valIZone]);  // History files
  }
}

void COutput::SetMultizoneHistoryOutput(COutput** output, CConfig** config, CConfig* driverConfig,
                                        unsigned long timeIter, unsigned long outerIter) {
  curTimeIter = timeIter;
  curAbsTimeIter = max(timeIter, driverConfig->GetStartWindowIteration()) - driverConfig->GetStartWindowIteration();
  curOuterIter = outerIter;

  /*--- Retrieve residual and extra data -----------------------------------------------------------------*/

  LoadCommonHistoryData(driverConfig);

  LoadMultizoneHistoryData(output, config);

  ConvergenceMonitoring(driverConfig, curOuterIter);

  PostprocessHistoryData(driverConfig);

  MonitorTimeConvergence(driverConfig, curTimeIter);

  OutputScreenAndHistory(driverConfig);
}

void COutput::OutputScreenAndHistory(CConfig* config) {
  if (rank == MASTER_NODE && !noWriting) {
    if (WriteHistoryFileOutput(config)) SetHistoryFileOutput(config);

    if (WriteScreenHeader(config)) SetScreenHeader(config);

    if (WriteScreenOutput(config)) SetScreenOutput(config);
  }
}

void COutput::SetupCustomHistoryOutput(const std::string& expression, CustomHistoryOutput& output) const {
  std::vector<std::string> symbols;
  output.expression = mel::Parse<passivedouble>(expression, symbols);

  output.symbolValues.reserve(symbols.size());
  for (const auto& symbol : symbols) {
    const auto* ptr = GetPtrToHistoryOutput(symbol);
    if (ptr == nullptr) {
      SU2_MPI::Error(
          std::string("Invalid history output (") + symbol + std::string(") used in expression:\n") + expression,
          CURRENT_FUNCTION);
    }
    output.symbolValues.push_back(ptr);
  }
  output.ready = true;
}

void COutput::SetCustomAndComboObjectives(int idxSol, const CConfig* config, CSolver** solver) {
  if (config->GetKindObjFunc() == CUSTOM_OBJFUNC && !config->GetCustomObjFunc().empty()) {
    if (!customObjFunc.ready) {
      SetupCustomHistoryOutput(config->GetCustomObjFunc(), customObjFunc);
    }
    solver[idxSol]->SetTotalCustomObjFunc(customObjFunc.Eval());
  }
  solver[idxSol]->EvaluateObjFunc(config, solver);
  SetHistoryOutputValue("COMBO", solver[idxSol]->GetTotalComboObj());
}

void COutput::AllocateDataSorters(CConfig* config, CGeometry* geometry) {
  /*---- Construct a data sorter object to partition and distribute
   *  the local data into linear chunks across the processors ---*/

  if (femOutput) {
    if (volumeDataSorter == nullptr) volumeDataSorter = new CFEMDataSorter(config, geometry, volumeFieldNames);

    if (config->GetWrtRestartCompact() && volumeDataSorterCompact == nullptr)
      volumeDataSorterCompact = new CFEMDataSorter(config, geometry, requiredVolumeFieldNames);

    if (surfaceDataSorter == nullptr)
      surfaceDataSorter = new CSurfaceFEMDataSorter(config, geometry, dynamic_cast<CFEMDataSorter*>(volumeDataSorter));

  } else {
    if (volumeDataSorter == nullptr) volumeDataSorter = new CFVMDataSorter(config, geometry, volumeFieldNames);

    if (config->GetWrtRestartCompact() && volumeDataSorterCompact == nullptr)
      volumeDataSorterCompact = new CFVMDataSorter(config, geometry, requiredVolumeFieldNames);

    if (surfaceDataSorter == nullptr)
      surfaceDataSorter = new CSurfaceFVMDataSorter(config, geometry, dynamic_cast<CFVMDataSorter*>(volumeDataSorter));
  }
}

void COutput::LoadData(CGeometry* geometry, CConfig* config, CSolver** solverContainer) {
  /*--- Check if the data sorters are allocated, if not, allocate them. --- */

  AllocateDataSorters(config, geometry);

  /*--- Loop over all points and store the requested volume output data into the data sorter objects ---*/

  LoadDataIntoSorter(config, geometry, solverContainer);

  /*--- Partition and sort the volume output data -- */

  volumeDataSorter->SortOutputData();
  if (volumeDataSorterCompact != nullptr) volumeDataSorterCompact->SortOutputData();
}

void COutput::WriteToFile(CConfig* config, CGeometry* geometry, OutputType format, string fileName) {
  /*--- File writer that will later be used to write the file to disk. Created below in the "switch" ---*/
  CFileWriter* fileWriter = nullptr;

  /*--- Set current time iter even if history file is not written ---*/
  curTimeIter = config->GetTimeIter();

  /*--- If the filename with appended iteration is set (depending on the WRT_*_OVERWRITE options)
   *    two files are writen, the normal one and a copy to avoid overwriting previous outputs. ---*/
  string filenameIter, extension;

  /*--- Write output information to screen ---*/

  auto logOutputFiles = [&](const std::string& message) {
    if (rank == MASTER_NODE) {
      (*fileWritingTable) << message << fileName + extension;
      if (!filenameIter.empty()) (*fileWritingTable) << message + " + iter" << filenameIter + extension;
    }
  };

  /*--- Write files depending on the format --- */

  switch (format) {
    case OutputType::SURFACE_CSV:

      extension = CSU2FileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- If we have compact restarts, we use only the required fields. ---*/
      if (config->GetWrtRestartCompact()) surfaceDataSorter->SetRequiredFieldNames(requiredVolumeFieldNames);

      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("CSV file");
      fileWriter = new CSU2FileWriter(surfaceDataSorter);

      break;

    case OutputType::RESTART_ASCII:
    case OutputType::CSV:

      extension = CSU2FileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(restartFilename, "", curTimeIter);

      if (!config->GetWrtRestartOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      logOutputFiles("SU2 ASCII restart");

      if (config->GetWrtRestartCompact()) {
        /*--- If we have compact restarts, we use only the required fields. ---*/
        volumeDataSorterCompact->SetRequiredFieldNames(requiredVolumeFieldNames);
        fileWriter = new CSU2FileWriter(volumeDataSorterCompact);
      } else {
        fileWriter = new CSU2FileWriter(volumeDataSorter);
      }

      break;

    case OutputType::RESTART_BINARY:

      extension = CSU2BinaryFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(restartFilename, "", curTimeIter);

      if (!config->GetWrtRestartOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      logOutputFiles("SU2 binary restart");
      if (config->GetWrtRestartCompact()) {
        /*--- If we have compact restarts, we use only the required fields. ---*/
        volumeDataSorterCompact->SetRequiredFieldNames(requiredVolumeFieldNames);
        fileWriter = new CSU2BinaryFileWriter(volumeDataSorterCompact);
      } else {
        fileWriter = new CSU2BinaryFileWriter(volumeDataSorter);
      }
      break;

    case OutputType::MESH:

      extension = CSU2MeshFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("SU2 mesh");
      fileWriter = new CSU2MeshFileWriter(volumeDataSorter, config->GetiZone(), config->GetnZone());

      break;

    case OutputType::MESH_BINARY:

      extension = CSU2MeshBinaryFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("SU2 binary mesh");
      fileWriter = new CSU2MeshBinaryFileWriter(volumeDataSorter, config->GetiZone(), config->GetnZone());

      break;

    case OutputType::TECPLOT_BINARY:

      extension = CTecplotBinaryFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, false);

      logOutputFiles("Tecplot binary");
      fileWriter = new CTecplotBinaryFileWriter(volumeDataSorter, curTimeIter, GetHistoryFieldValue("TIME_STEP"));

      break;

    case OutputType::TECPLOT_ASCII:

      extension = CTecplotFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("Tecplot ASCII");
      fileWriter = new CTecplotFileWriter(volumeDataSorter, curTimeIter, GetHistoryFieldValue("TIME_STEP"));

      break;

    case OutputType::PARAVIEW_XML:

      extension = CParaviewXMLFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("Paraview");
      fileWriter = new CParaviewXMLFileWriter(volumeDataSorter, config->GetVolumeOutputDoublePrecision());

      break;

    case OutputType::PARAVIEW_LEGACY_BINARY:

      extension = CParaviewBinaryFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("Paraview binary (legacy)");
      fileWriter = new CParaviewBinaryFileWriter(volumeDataSorter);

      break;

    case OutputType::PARAVIEW_MULTIBLOCK: {
      extension = CParaviewVTMFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetUnsteadyFileName(volumeFilename, curTimeIter, "");

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Sort volume connectivity ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("Paraview Multiblock");
      auto* vtmWriter =
          new CParaviewVTMFileWriter(GetHistoryFieldValue("CUR_TIME"), config->GetiZone(), config->GetnZone());
      fileWriter = vtmWriter;

      /*--- then we write the data into the folder---*/
      vtmWriter->WriteFolderData(fileName, config, multiZoneHeaderString, volumeDataSorter, surfaceDataSorter,
                                 geometry);

      /*--- and we write the data into the folder with the iteration number ---*/
      if (!config->GetWrtVolumeOverwrite())
        vtmWriter->WriteFolderData(filenameIter, config, multiZoneHeaderString, volumeDataSorter, surfaceDataSorter,
                                   geometry);
    } break;

    case OutputType::PARAVIEW_ASCII:

      extension = CParaviewFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("Paraview ASCII");
      fileWriter = new CParaviewFileWriter(volumeDataSorter);

      break;

    case OutputType::SURFACE_PARAVIEW_ASCII:

      extension = CParaviewFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("Paraview ASCII surface");
      fileWriter = new CParaviewFileWriter(surfaceDataSorter);

      break;

    case OutputType::SURFACE_PARAVIEW_LEGACY_BINARY:

      extension = CParaviewBinaryFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("Paraview binary surface (legacy)");
      fileWriter = new CParaviewBinaryFileWriter(surfaceDataSorter);

      break;

    case OutputType::SURFACE_PARAVIEW_XML:

      extension = CParaviewXMLFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("Paraview surface");
      fileWriter = new CParaviewXMLFileWriter(surfaceDataSorter, config->GetVolumeOutputDoublePrecision());

      break;

    case OutputType::SURFACE_TECPLOT_ASCII:

      extension = CTecplotFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("Tecplot ASCII surface");
      fileWriter = new CTecplotFileWriter(surfaceDataSorter, curTimeIter, GetHistoryFieldValue("TIME_STEP"));

      break;

    case OutputType::SURFACE_TECPLOT_BINARY:

      extension = CTecplotBinaryFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/

      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("Tecplot binary surface");
      fileWriter = new CTecplotBinaryFileWriter(surfaceDataSorter, curTimeIter, GetHistoryFieldValue("TIME_STEP"));

      break;

    case OutputType::STL_ASCII:

      extension = CSTLFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/
      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("STL ASCII");
      fileWriter = new CSTLFileWriter(surfaceDataSorter);

      break;

    case OutputType::CGNS:

      extension = CCGNSFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(volumeFilename, "", curTimeIter);

      if (!config->GetWrtVolumeOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/
      volumeDataSorter->SortConnectivity(config, geometry, true);

      logOutputFiles("CGNS");
      {
        auto* cgnsWriter = new CCGNSFileWriter(volumeDataSorter, false, config->GetVolumeOutputDoublePrecision());

        /*--- Write the boundaries, named as the markers. This needs to know which boundary elements are halo copies,
         which only the finite volume data sorter knows: the files of the FEM solver have no boundaries. ---*/
        if (!femOutput)
          cgnsWriter->SetBoundaryMarkers(config, geometry, static_cast<const CFVMDataSorter*>(volumeDataSorter));

        fileWriter = cgnsWriter;
      }
      break;

    case OutputType::SURFACE_CGNS:

      extension = CCGNSFileWriter::FILE_EXT;

      if (fileName.empty()) fileName = config->GetFilename(surfaceFilename, "", curTimeIter);

      if (!config->GetWrtSurfaceOverwrite())
        filenameIter = config->GetFilenameIter(fileName, curInnerIter, curOuterIter);

      /*--- Load and sort the output data and connectivity. ---*/
      surfaceDataSorter->SortConnectivity(config, geometry);
      surfaceDataSorter->SortOutputData();

      logOutputFiles("CGNS surface");
      {
        auto* cgnsWriter = new CCGNSFileWriter(surfaceDataSorter, true, config->GetVolumeOutputDoublePrecision());

        /*--- One zone per plotted marker, named as the marker. ---*/
        cgnsWriter->SetSurfaceMarkers(config, geometry);

        fileWriter = cgnsWriter;
      }
      break;

    default:
      break;
  }

  if (fileWriter != nullptr) {
    /*--- Write data to file ---*/

    fileWriter->WriteData(fileName);

    su2double bandWidth = fileWriter->GetBandwidth();

    /*--- Write data with iteration number to file if required ---*/

    if (!filenameIter.empty()) {
      fileWriter->WriteData(filenameIter);

      /*--- Average bandwidth ---*/
      bandWidth = (bandWidth + fileWriter->GetBandwidth()) / 2;
    }

    /*--- Compute and store the bandwidth ---*/

    if (format == OutputType::RESTART_BINARY) {
      config->SetRestartBandwidthAgg(config->GetRestartBandwidthAgg() + bandWidth);
    }

    if (config->GetWrtPerformance() && (rank == MASTER_NODE)) {
      fileWritingTable->SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
      (*fileWritingTable) << " "
                          << "(" + PrintingToolbox::to_string(bandWidth) + " MB/s)";
      fileWritingTable->SetAlign(PrintingToolbox::CTablePrinter::LEFT);
    }

    delete fileWriter;
  }
}

bool COutput::GetCauchyCorrectedTimeConvergence(const CConfig* config) {
  // Handle Cauchy convergence delay for 2nd order time stepping
  if (!cauchyTimeConverged && timeConvergence && config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) {
    // Change flags for 2nd order Time stepping: In case of convergence, this iter and next iter gets written out. then
    // solver stops
    cauchyTimeConverged = timeConvergence;
    timeConvergence = false;
  } else if (cauchyTimeConverged) {
    timeConvergence = cauchyTimeConverged;
  }

  // Handle max time delay for 2nd order time stepping
  // Delay stopping at maxTime to ensure both timestep N and N-1 are written for proper restart
  if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) {
    const su2double curTime = GetHistoryFieldValue("CUR_TIME");
    const su2double maxTime = config->GetMaxTime();
    const bool finalTimeReached = (curTime >= maxTime);

    // If maxTime is reached on first detection, delay the stop
    if (finalTimeReached && !maxTimeDelayActive) {
      maxTimeDelayActive = true;
      timeConvergence = false;  // Delay stop to run one more iteration
    } else if (maxTimeDelayActive) {
      timeConvergence = true;      // Now allow stop
      maxTimeDelayActive = false;  // Reset for next run
    }
  }

  return timeConvergence;
}

bool COutput::SetResultFiles(CGeometry* geometry, CConfig* config, CSolver** solverContainer, unsigned long iter,
                             bool forceWriting) {
  bool isFileWrite = false, dataIsLoaded = false;
  const auto nVolumeFiles = config->GetnVolumeOutputFiles();
  const auto* volumeFiles = config->GetVolumeOutputFiles();

  /*--- Check if the data sorters are allocated, if not, allocate them. --- */
  AllocateDataSorters(config, geometry);

  for (unsigned short iFile = 0; iFile < nVolumeFiles; iFile++) {
    /*--- Collect the volume data from the solvers.
     *  If time-domain is enabled, we also load the data although we don't output it,
     *  since we might want to do time-averaging. ---*/
    const bool writeFile = WriteVolumeOutput(config, iter, forceWriting || cauchyTimeConverged, iFile);

    if ((writeFile || config->GetTimeDomain()) && !dataIsLoaded) {
      LoadDataIntoSorter(config, geometry, solverContainer);
      dataIsLoaded = true;
    }
    if (!writeFile) continue;

    /*--- Partition and sort the data --- */

    volumeDataSorter->SortOutputData();
    if (volumeDataSorterCompact != nullptr) volumeDataSorterCompact->SortOutputData();

    if (rank == MASTER_NODE && !isFileWrite) {
      fileWritingTable->SetAlign(PrintingToolbox::CTablePrinter::CENTER);
      fileWritingTable->PrintHeader();
      fileWritingTable->SetAlign(PrintingToolbox::CTablePrinter::LEFT);
    }

    /*--- Loop through all requested output files and write
     * the partitioned and sorted data stored in the data sorters. ---*/

    WriteToFile(config, geometry, volumeFiles[iFile]);

    /*--- Write any additonal files defined in the child class ----*/

    WriteAdditionalFiles(config, geometry, solverContainer);

    isFileWrite = true;
  }

  if (rank == MASTER_NODE && isFileWrite) {
    fileWritingTable->PrintFooter();
    headerNeeded = true;
  }

  return isFileWrite;
}

void COutput::PrintConvergenceSummary() {
  PrintingToolbox::CTablePrinter convSummary(&cout);

  convSummary.AddColumn("Convergence Field", 28);
  convSummary.AddColumn("Value", 14);
  convSummary.AddColumn("Criterion", 14);
  convSummary.AddColumn("Converged", 12);
  convSummary.SetAlign(PrintingToolbox::CTablePrinter::CENTER);
  convSummary.PrintHeader();
  for (unsigned short iFieldConv = 0; iFieldConv < convFields.size(); iFieldConv++) {
    const string& convField = convFields[iFieldConv];
    if (historyOutputMap.at(convField).fieldType == HistoryFieldType::COEFFICIENT) {
      string convMark = "No";
      if (historyOutputMap.at("CAUCHY_" + convField).value < cauchyEps) convMark = "Yes";
      convSummary << historyOutputMap.at("CAUCHY_" + convField).fieldName
                  << historyOutputMap.at("CAUCHY_" + convField).value << " < " + PrintingToolbox::to_string(cauchyEps)
                  << convMark;
    } else if (historyOutputMap.at(convField).fieldType == HistoryFieldType::RESIDUAL ||
               historyOutputMap.at(convField).fieldType == HistoryFieldType::AUTO_RESIDUAL) {
      string convMark = "No";
      if (historyOutputMap.at(convField).value < minLogResidual) convMark = "Yes";
      convSummary << historyOutputMap.at(convField).fieldName << historyOutputMap.at(convField).value
                  << " < " + PrintingToolbox::to_string(minLogResidual) << convMark;
    }
  }
  convSummary.PrintFooter();
}

bool COutput::ConvergenceMonitoring(CConfig* config, unsigned long iteration) {
  convergence = true;

  /*--- Count from wherever the history was last restarted. ---*/

  if (iteration >= convergenceStartIter)
    iteration -= convergenceStartIter;
  else
    iteration = 0;

  for (auto iFieldConv = 0ul; iFieldConv < convFields.size(); iFieldConv++) {
    const auto& convField = convFields[iFieldConv];
    const auto it = historyOutputMap.find(convField);

    if (it == historyOutputMap.end()) continue;

    const auto& field = it->second;
    const su2double monitor = field.value;

    /*--- Stop the simulation in case a nan appears, do not save the solution. ---*/
    if (std::isnan(SU2_TYPE::GetValue(monitor))) {
      SU2_MPI::Error("SU2 has diverged (NaN detected).", CURRENT_FUNCTION);
    }

    bool fieldConverged = false;

    switch (field.fieldType) {
      /*--- Cauchy based convergence criteria ---*/
      case HistoryFieldType::COEFFICIENT: {
        if (iteration == 0) {
          for (auto iCounter = 0ul; iCounter < nCauchyElems; iCounter++) {
            cauchySerie[iFieldConv][iCounter] = 0.0;
          }
          newFunc[iFieldConv] = monitor;
        }

        oldFunc[iFieldConv] = newFunc[iFieldConv];
        newFunc[iFieldConv] = monitor;
        /*--- Automatically modify the scaling factor of relative Cauchy convergence for
         * coefficients that are close to zero. Example: For the clean aircraft, the rolling
         * moment coefficient MOMENT_X is close to zero and thus will never reach a relative
         * cauchy convergence ->> dividing tiny numbers is not a good idea. Using absolute
         * cauchy convergence is more robust in this case. ---*/
        cauchyFunc = fabs(newFunc[iFieldConv] - oldFunc[iFieldConv]) / fmax(fabs(monitor), 0.1);

        cauchySerie[iFieldConv][iteration % nCauchyElems] = cauchyFunc;
        cauchyValue = 0.0;
        for (auto iCounter = 0ul; iCounter < nCauchyElems; iCounter++) cauchyValue += cauchySerie[iFieldConv][iCounter];

        cauchyValue /= nCauchyElems;

        /*--- Start monitoring only if the current iteration
         *    is larger than the number of cauchy elements. --- */
        fieldConverged = (cauchyValue < cauchyEps) && (iteration >= nCauchyElems);

        if (iteration == 0) cauchyValue = 1.0;
        SetHistoryOutputValue("CAUCHY_" + convField, cauchyValue);

      } break;

      /*--- Residual based convergence criteria ---*/
      case HistoryFieldType::RESIDUAL:
      case HistoryFieldType::AUTO_RESIDUAL:

        fieldConverged = (iteration != 0) && (monitor <= minLogResidual);
        break;

      default:
        break;
    }

    convergence = fieldConverged && convergence;
  }

  /*--- Do not apply any convergence criteria if the number
   *    of iterations is less than a particular value. ---*/

  if (convFields.empty() || iteration < config->GetStartConvIter()) convergence = false;

  /*--- If a SIGTERM signal is sent to one of the processes, we set convergence to true so the
   *    solver stops and saves the solution, but remember that the exit was forced by the signal
   *    rather than by the convergence criteria so the exit message stays truthful. ---*/
  if (stop) {
    if (!convergence) convergenceInterrupted = true;
    convergence = true;
  }

  /*--- Apply the same convergence criteria to all processors, and propagate an
   *    interrupt received on any rank. ---*/

  unsigned short local[2] = {static_cast<unsigned short>(convergence),
                             static_cast<unsigned short>(convergenceInterrupted)};
  unsigned short global[2] = {0, 0};

  SU2_MPI::Allreduce(local, global, 2, MPI_UNSIGNED_SHORT, MPI_MAX, SU2_MPI::GetComm());
  convergence = global[0] > 0;
  convergenceInterrupted = global[1] > 0;

  return convergence;
}

bool COutput::MonitorTimeConvergence(CConfig* config, unsigned long timeIteration) {
  bool innerIterConv =
      GetConvergence() || config->GetnInnerIter() - 1 <= curInnerIter;  // Check, if Inner_Iter is converged

  if (timeIteration == 0) {
    for (unsigned short iFieldConv = 0; iFieldConv < wndConvFields.size(); iFieldConv++) {
      const string wndConvField = wndConvFields[iFieldConv];
      if (historyOutputMap.count(wndConvField) > 0) {
        SetHistoryOutputValue("CAUCHY_" + wndConvField, 1.0);
      }
    }
  }
  if (innerIterConv && timeIteration >= config->GetStartWindowIteration()) {
    timeConvergence = true;
    unsigned short iCounter;

    for (unsigned short iFieldConv = 0; iFieldConv < wndConvFields.size(); iFieldConv++) {
      bool fieldConverged = false;
      const string wndConvField = wndConvFields[iFieldConv];

      if (historyOutputMap.count(wndConvField) > 0) {
        su2double monitor = historyOutputMap[wndConvField].value;

        /*--- Stop the simulation in case a nan appears, do not save the solution ---*/
        if (std::isnan(SU2_TYPE::GetValue(monitor))) {
          SU2_MPI::Error("SU2 has diverged (NaN detected).", CURRENT_FUNCTION);
        }

        /*--- Cauchy based convergence criteria ---*/

        if (historyOutputMap[wndConvField].fieldType ==
            HistoryFieldType::AUTO_COEFFICIENT) {  // TAVG values are AUTO_COEFF
          if (timeIteration == config->GetStartWindowIteration()) {
            for (iCounter = 0; iCounter < nWndCauchyElems; iCounter++) {
              wndCauchySerie[iFieldConv][iCounter] = 0.0;
            }
            wndNewFunc[iFieldConv] = monitor;
          }
          wndOldFunc[iFieldConv] = wndNewFunc[iFieldConv];
          wndNewFunc[iFieldConv] = monitor;
          wndCauchyFunc = fabs(wndNewFunc[iFieldConv] - wndOldFunc[iFieldConv]);
          wndCauchySerie[iFieldConv][timeIteration % nWndCauchyElems] = wndCauchyFunc;
          wndCauchyValue = 1.0;

          if (timeIteration >= nWndCauchyElems + config->GetStartWindowIteration()) {
            wndCauchyValue = 0.0;
            for (iCounter = 0; iCounter < nWndCauchyElems; iCounter++) {
              wndCauchyValue += wndCauchySerie[iFieldConv][iCounter];
            }
            wndCauchyValue /= nWndCauchyElems;
          }
          fieldConverged = wndCauchyValue < wndCauchyEps;

          /*--- Start monitoring only if the current iteration is larger than the
           *  number of cauchy elements and the number of start-up iterations ---*/

          if (timeIteration < config->GetStartWindowIteration() + max(config->GetWndStartConvIter(), nWndCauchyElems)) {
            fieldConverged = false;
          }
          SetHistoryOutputValue("CAUCHY_" + wndConvField, wndCauchyValue);
        }
        timeConvergence = fieldConverged && timeConvergence;
      }
    }

    /*--- Do not apply any convergence criterion if the option is disabled. */
    if (!config->GetWndCauchyCrit()) {
      timeConvergence = false;
    }
    if (wndConvFields.empty()) {
      timeConvergence = false;
    }
  }
  return timeConvergence;
}

void COutput::SetHistoryFileHeader(const CConfig* config) {
  unsigned short iFieldOutput = 0, iReqField = 0, iMarker = 0;
  stringstream out;
  int width = 20;

  for (iFieldOutput = 0; iFieldOutput < historyOutputList.size(); iFieldOutput++) {
    const string& fieldIdentifier = historyOutputList[iFieldOutput];
    const HistoryOutputField& field = historyOutputMap.at(fieldIdentifier);
    for (iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
      const string& requestedField = requestedHistoryFields[iReqField];
      if (requestedField == field.outputGroup || (requestedField == fieldIdentifier)) {
        if (field.screenFormat == ScreenOutputFormat::INTEGER)
          width = std::max((int)field.fieldName.size() + 2, 10);
        else {
          width = std::max((int)field.fieldName.size() + 2, 18);
        }
        historyFileTable->AddColumn("\"" + field.fieldName + "\"", width);
      }
    }
  }

  for (iFieldOutput = 0; iFieldOutput < historyOutputPerSurfaceList.size(); iFieldOutput++) {
    const string& fieldIdentifier = historyOutputPerSurfaceList[iFieldOutput];
    for (iMarker = 0; iMarker < historyOutputPerSurfaceMap[fieldIdentifier].size(); iMarker++) {
      const HistoryOutputField& field = historyOutputPerSurfaceMap.at(fieldIdentifier)[iMarker];
      for (iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
        const string& requestedField = requestedHistoryFields[iReqField];
        if (requestedField == field.outputGroup || (requestedField == fieldIdentifier)) {
          if (field.screenFormat == ScreenOutputFormat::INTEGER)
            width = std::max((int)field.fieldName.size() + 2, 10);
          else {
            width = std::max((int)field.fieldName.size() + 2, 18);
          }
          historyFileTable->AddColumn("\"" + field.fieldName + "\"", width);
        }
      }
    }
  }

  if (config->GetTabularFileFormat() == TabOutput::TAB_TECPLOT) {
    histFile << "VARIABLES = \\" << endl;
  }
  historyFileTable->PrintHeader();
  histFile.flush();
}

void COutput::SetHistoryFileOutput(const CConfig* config) {
  if (requestedHistoryFieldCache.empty()) {
    for (const auto& fieldIdentifier : historyOutputList) {
      const auto& field = historyOutputMap.at(fieldIdentifier);
      for (const auto& requestedField : requestedHistoryFields) {
        if ((requestedField == field.outputGroup) || (requestedField == fieldIdentifier)) {
          requestedHistoryFieldCache.push_back(&field.value);
        }
      }
    }

    for (const auto& fieldIdentifier : historyOutputPerSurfaceList) {
      for (const auto& field : historyOutputPerSurfaceMap.at(fieldIdentifier)) {
        for (const auto& requestedField : requestedHistoryFields) {
          if ((requestedField == field.outputGroup) || (requestedField == fieldIdentifier)) {
            requestedHistoryFieldCache.push_back(&field.value);
          }
        }
      }
    }
  }

  for (const auto* valPtr : requestedHistoryFieldCache) {
    (*historyFileTable) << *valPtr;
  }

  /*--- Print the string to file and remove the last two characters (a separator and a space) ---*/

  histFile.flush();
}

void COutput::SetScreenHeader(const CConfig* config) {
  if (config->GetMultizoneProblem()) multiZoneHeaderTable->PrintHeader();
  convergenceTable->PrintHeader();
}

void COutput::SetScreenOutput(const CConfig* config) {
  if (requestedScreenFieldCache.empty()) {
    for (const auto& requestedField : requestedScreenFields) {
      const auto it1 = historyOutputMap.find(requestedField);
      if (it1 != historyOutputMap.end()) {
        requestedScreenFieldCache.push_back(&it1->second);
      }
      const auto it2 = historyOutputPerSurfaceMap.find(requestedField);
      if (it2 != historyOutputPerSurfaceMap.end()) {
        for (size_t i = 0; i < it2->second.size(); ++i) {
          requestedScreenFieldCache.push_back(&it2->second[i]);
        }
      }
    }
  }

  for (const auto* fieldPtr : requestedScreenFieldCache) {
    const auto& field = *fieldPtr;
    stringstream out;
    switch (field.screenFormat) {
      case ScreenOutputFormat::INTEGER:
        PrintingToolbox::PrintScreenInteger(out, SU2_TYPE::Int(field.value), fieldWidth);
        break;
      case ScreenOutputFormat::FIXED:
        PrintingToolbox::PrintScreenFixed(out, field.value, fieldWidth);
        break;
      case ScreenOutputFormat::SCIENTIFIC:
        PrintingToolbox::PrintScreenScientific(out, field.value, fieldWidth);
        break;
      case ScreenOutputFormat::PERCENT:
        PrintingToolbox::PrintScreenPercent(out, field.value, fieldWidth);
        break;
    }
    (*convergenceTable) << out.str();
  }

  SetAdditionalScreenOutput(config);
}

void COutput::PreprocessHistoryOutput(CConfig* config, bool wrt) {
  noWriting = !wrt;

  /*--- Set the common output fields ---*/

  SetCommonHistoryFields();

  /*--- Set the History output fields using a virtual function call to the child implementation ---*/

  SetHistoryOutputFields(config);

  /*--- Detect user-defined outputs ---*/

  SetCustomOutputs(config);

  /*--- Postprocess the history fields. Creates new fields based on the ones set in the child classes ---*/

  PostprocessHistoryFields(config);

  /*--- We use a fixed size of the file output summary table ---*/

  int totalWidth = 72;
  fileWritingTable->AddColumn("File Writing Summary", (totalWidth) / 2 - 1);
  fileWritingTable->AddColumn("Filename", totalWidth / 2 - 1);
  fileWritingTable->SetAlign(PrintingToolbox::CTablePrinter::LEFT);

  /*--- Check for consistency and remove fields that are requested but not available --- */

  CheckHistoryOutput(config->GetnZone());

  CheckFullMGStartup(config);

  if (rank == MASTER_NODE && !noWriting) {
    /*--- Open history file and print the header ---*/
    if (!config->GetMultizoneProblem() || config->GetWrtZoneHist()) PrepareHistoryFile(config);

    totalWidth = nRequestedScreenFields * fieldWidth + (nRequestedScreenFields - 1);

    /*--- Set the multizone screen header ---*/

    if (config->GetMultizoneProblem()) {
      multiZoneHeaderTable->AddColumn(multiZoneHeaderString, totalWidth);
      multiZoneHeaderTable->SetAlign(PrintingToolbox::CTablePrinter::CENTER);
      multiZoneHeaderTable->SetPrintHeaderBottomLine(false);
    }
  }
}

void COutput::PreprocessMultizoneHistoryOutput(COutput** output, CConfig** config, CConfig* driverConfig, bool wrt) {
  noWriting = !wrt;

  /*--- Set the common history fields for all solvers ---*/

  SetCommonHistoryFields();

  /*--- Set the History output fields using a virtual function call to the child implementation ---*/

  SetMultizoneHistoryOutputFields(output, config);

  /*--- Postprocess the history fields. Creates new fields based on the ones set in the child classes ---*/

  PostprocessHistoryFields(driverConfig);

  /*--- We use a fixed size of the file output summary table ---*/

  int totalWidth = 72;
  fileWritingTable->AddColumn("File Writing Summary", (totalWidth - 1) / 2);
  fileWritingTable->AddColumn("Filename", totalWidth / 2);
  fileWritingTable->SetAlign(PrintingToolbox::CTablePrinter::LEFT);

  /*--- Check for consistency and remove fields that are requested but not available --- */

  CheckHistoryOutput(config[ZONE_0]->GetnZone());

  if (rank == MASTER_NODE && !noWriting) {
    /*--- Open history file and print the header ---*/

    PrepareHistoryFile(driverConfig);

    totalWidth = nRequestedScreenFields * fieldWidth + (nRequestedScreenFields - 1);

    /*--- Set the multizone screen header ---*/

    if (config[ZONE_0]->GetMultizoneProblem()) {
      multiZoneHeaderTable->AddColumn(multiZoneHeaderString,
                                      nRequestedScreenFields * fieldWidth + (nRequestedScreenFields - 1));
      multiZoneHeaderTable->SetAlign(PrintingToolbox::CTablePrinter::CENTER);
      multiZoneHeaderTable->SetPrintHeaderBottomLine(false);
    }
  }
}

void COutput::CheckFullMGStartup(const CConfig* config) const {
  if (config->GetMGCycle() != MgCycle::FULL) return;

  /*--- With a residual to monitor the startup always has MG_STARTUP_CONVERGENCE to promote on. ---*/

  if (!GetResidualConvFields().empty()) return;

  const auto& mgOpts = config->GetMGOptions();
  const bool stagnationOn = (mgOpts.mgStartupStagnation > 0.0) && (mgOpts.mgStartupStagnationIter > 0);

  if ((mgOpts.mgStartupIter == 0) && !stagnationOn) {
    SU2_MPI::Error(
        "The Full-MG startup has no criterion left to promote on and would stay on the "
        "coarsest grid: MG_STARTUP_ITER is 0, MG_STARTUP_STAGNATION is off, and "
        "CONV_FIELD holds no residual field for MG_STARTUP_CONVERGENCE to use.",
        CURRENT_FUNCTION);
  }

  if (rank == MASTER_NODE) {
    cout << "WARNING: no residual CONV_FIELD to monitor, the Full-MG startup advances on "
         << (stagnationOn ? "MG_STARTUP_STAGNATION and MG_STARTUP_ITER" : "MG_STARTUP_ITER") << " alone." << endl;
  }
}

void COutput::PrepareHistoryFile(CConfig* config) {
  /*--- Open the history file ---*/

  histFile.open(historyFilename, ios::out);

  /*--- Create and format the history file table ---*/

  historyFileTable->SetInnerSeparator(historySep);
  historyFileTable->SetAlign(PrintingToolbox::CTablePrinter::CENTER);
  historyFileTable->SetPrintHeaderTopLine(false);
  historyFileTable->SetPrintHeaderBottomLine(false);
  historyFileTable->SetPrecision(config->GetOutputPrecision());

  /*--- Add the header to the history file. ---*/

  SetHistoryFileHeader(config);
}

void COutput::CheckHistoryOutput(unsigned short nZone) {
  /*--- Set screen convergence output header and remove unavailable fields ---*/

  vector<string> requestWithExpandedGroups;

  for (const auto& requestedField : requestedScreenFields) {
    bool isGroup = false;
    for (const auto& name : historyOutputList) {
      if (requestedField == historyOutputMap.at(name).outputGroup) {
        isGroup = true;
        requestWithExpandedGroups.push_back(name);
      }
    }
    for (const auto& name : historyOutputPerSurfaceList) {
      if (requestedField == historyOutputPerSurfaceMap.at(name).front().outputGroup) {
        isGroup = true;
        requestWithExpandedGroups.push_back(name);
      }
    }
    if (!isGroup) {
      requestWithExpandedGroups.push_back(requestedField);
    }
  }
  requestedScreenFields = std::move(requestWithExpandedGroups);

  vector<string> fieldsToRemove;

  for (const auto& requestedField : requestedScreenFields) {
    const auto it1 = historyOutputMap.find(requestedField);
    if (it1 != historyOutputMap.end()) {
      convergenceTable->AddColumn(it1->second.fieldName, fieldWidth);
    }
    const auto it2 = historyOutputPerSurfaceMap.find(requestedField);
    if (it2 != historyOutputPerSurfaceMap.end()) {
      for (const auto& field : it2->second) {
        convergenceTable->AddColumn(field.fieldName, fieldWidth);
      }
    }
    if (it1 == historyOutputMap.end() && it2 == historyOutputPerSurfaceMap.end()) {
      fieldsToRemove.push_back(requestedField);
    }
  }

  /*--- Remove fields which are not defined --- */

  for (unsigned short iReqField = 0; iReqField < fieldsToRemove.size(); iReqField++) {
    if (rank == MASTER_NODE) {
      if (iReqField == 0) {
        cout << "  Info: Ignoring the following screen output fields:\n  ";
      }
      cout << fieldsToRemove[iReqField];
      if (iReqField != fieldsToRemove.size() - 1) {
        cout << ", ";
      } else {
        cout << endl;
      }
    }
    requestedScreenFields.erase(
        std::find(requestedScreenFields.begin(), requestedScreenFields.end(), fieldsToRemove[iReqField]));
  }

  nRequestedScreenFields = requestedScreenFields.size();

  if (rank == MASTER_NODE) {
    cout << "Screen output fields: ";
    for (unsigned short iReqField = 0; iReqField < nRequestedScreenFields; iReqField++) {
      cout << requestedScreenFields[iReqField];
      if (iReqField != nRequestedScreenFields - 1) cout << ", ";
    }
    cout << endl;
  }

  /*--- Remove unavailable fields from the history file output ---*/

  fieldsToRemove.clear();
  vector<bool> foundField(nRequestedHistoryFields, false);

  /*--- Checks if TURBO_PERF is enabled in config and sets the final zone calculations to be output ---*/

  for (unsigned short iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
    if (requestedHistoryFields[iReqField] == "TURBO_PERF" && nZone > 1) {
      std::stringstream reqField;
      std::string strZones = std::to_string(nZone - 1);
      reqField << "TURBO_PERF[" << strZones << "]";
      reqField >> requestedHistoryFields[iReqField];
    }
  }

  for (const auto& fieldReference : historyOutputList) {
    const auto& field = historyOutputMap.at(fieldReference);
    for (unsigned short iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
      const auto& requestedField = requestedHistoryFields[iReqField];
      if ((requestedField == field.outputGroup) || (requestedField == fieldReference)) {
        foundField[iReqField] = true;
      }
    }
  }

  for (const auto& fieldReference : historyOutputPerSurfaceList) {
    for (const auto& field : historyOutputPerSurfaceMap.at(fieldReference)) {
      for (unsigned short iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
        const auto& requestedField = requestedHistoryFields[iReqField];
        if ((requestedField == field.outputGroup) || (requestedField == fieldReference)) {
          foundField[iReqField] = true;
        }
      }
    }
  }

  for (unsigned short iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
    if (!foundField[iReqField]) {
      fieldsToRemove.push_back(requestedHistoryFields[iReqField]);
    }
  }

  /*--- Remove fields which are not defined --- */

  for (unsigned short iReqField = 0; iReqField < fieldsToRemove.size(); iReqField++) {
    if (rank == MASTER_NODE) {
      if (iReqField == 0) {
        cout << "  Info: Ignoring the following history output groups:\n  ";
      }
      cout << fieldsToRemove[iReqField];
      if (iReqField != fieldsToRemove.size() - 1) {
        cout << ", ";
      } else {
        cout << endl;
      }
    }
    requestedHistoryFields.erase(
        std::find(requestedHistoryFields.begin(), requestedHistoryFields.end(), fieldsToRemove[iReqField]));
  }

  nRequestedHistoryFields = requestedHistoryFields.size();

  if (rank == MASTER_NODE) {
    cout << "History output group(s): ";
    for (unsigned short iReqField = 0; iReqField < nRequestedHistoryFields; iReqField++) {
      cout << requestedHistoryFields[iReqField];
      if (iReqField != nRequestedHistoryFields - 1) cout << ", ";
    }
    cout << endl;
  }

  /*--- Check that the requested convergence monitoring field is available ---*/
  bool removedField = false;
  fieldsToRemove.clear();
  for (unsigned short iFieldConv = 0; iFieldConv < convFields.size(); iFieldConv++) {
    if (historyOutputMap.count(convFields[iFieldConv]) == 0) {
      /*--- NEMO density residuals now identify each species explicitly. Do not
       * discard an obsolete selector, which could weaken a mixed stopping criterion.
       * Check the registered replacement so other solvers and zones are unaffected. ---*/
      const auto& field = convFields[iFieldConv];
      const auto zonePos = field.find('[');
      const auto base = field.substr(0, zonePos);
      if (base == "MAX_DENSITY" || base == "BGS_DENSITY" || base == "REL_MAX_DENSITY" || base == "REL_BGS_DENSITY") {
        const auto replacement = base + "_0" + (zonePos == string::npos ? "" : field.substr(zonePos));
        if (historyOutputMap.count(replacement) != 0) {
          SU2_MPI::Error("Obsolete NEMO CONV_FIELD '" + field +
                             "': select explicit species density residuals, "
                             "for example '" +
                             replacement +
                             "' for species 0. List every species that must meet "
                             "CONV_RESIDUAL_MINVAL; the obsolete field cannot be ignored.",
                         CURRENT_FUNCTION);
        }
      }
      if (!removedField) {
        if (rank == MASTER_NODE) cout << "Ignoring Convergence Field(s): ";
        removedField = true;
      }
      if (rank == MASTER_NODE) cout << convFields[iFieldConv] << " ";
      fieldsToRemove.push_back(convFields[iFieldConv]);
    }
  }
  if (removedField && (rank == MASTER_NODE)) cout << endl;
  for (unsigned short iFieldConv = 0; iFieldConv < fieldsToRemove.size(); iFieldConv++) {
    convFields.erase(std::find(convFields.begin(), convFields.end(), fieldsToRemove[iFieldConv]));
  }

  if (rank == MASTER_NODE) {
    if (convFields.empty()) {
      cout << "Warning: No (valid) fields chosen for convergence monitoring. Convergence monitoring inactive." << endl;
    } else {
      cout << "Convergence field(s): ";
      for (unsigned short iFieldConv = 0; iFieldConv < convFields.size(); iFieldConv++) {
        cout << convFields[iFieldConv];
        if (iFieldConv != convFields.size() - 1) cout << ", ";
      }
      cout << endl;
    }
  }

  /*--- Check that the requested time convergene monitoring field(s) are available*/
  removedField = false;
  fieldsToRemove.clear();
  for (unsigned short iFieldConv = 0; iFieldConv < wndConvFields.size(); iFieldConv++) {
    if (historyOutputMap.count(wndConvFields[iFieldConv]) == 0) {
      if (!removedField) {
        if (rank == MASTER_NODE) cout << "Ignoring Time Convergence Field(s): ";
        removedField = true;
      }
      if (rank == MASTER_NODE) cout << wndConvFields[iFieldConv] << " ";
      fieldsToRemove.push_back(wndConvFields[iFieldConv]);
    }
  }
  if (removedField && rank == MASTER_NODE) cout << endl;

  for (unsigned short iFieldConv = 0; iFieldConv < fieldsToRemove.size(); iFieldConv++) {
    wndConvFields.erase(std::find(wndConvFields.begin(), wndConvFields.end(), fieldsToRemove[iFieldConv]));
  }
  if (rank == MASTER_NODE) {
    if (wndConvFields.empty()) {
      cout << "Warning: No (valid) fields chosen for time convergence monitoring. Time convergence monitoring inactive."
           << endl;
    } else {
      cout << "Time Convergence field(s): ";
      for (unsigned short iFieldConv = 0; iFieldConv < wndConvFields.size(); iFieldConv++) {
        cout << wndConvFields[iFieldConv];
        if (iFieldConv != wndConvFields.size() - 1) cout << ", ";
      }
      cout << endl;
    }
  }
}

void COutput::PreprocessVolumeOutput(CConfig* config) {
  /*--- Set the volume output fields using a virtual function call to the child implementation ---*/

  SetVolumeOutputFields(config);

  /*--- Coordinates must be always in the output. If they are not requested, add them here. ---*/
  auto itCoord = std::find(requestedVolumeFields.begin(), requestedVolumeFields.end(), "COORDINATES");
  if (itCoord == requestedVolumeFields.end()) {
    requestedVolumeFields.emplace_back("COORDINATES");
    nRequestedVolumeFields++;
  }

  /*--- Add the solution if it was not requested for backwards compatibility, unless the COMPACT keyword was used to
   * request exclusively the specified fields. ---*/
  auto itSol = std::find(requestedVolumeFields.begin(), requestedVolumeFields.end(), "SOLUTION");
  if (itSol == requestedVolumeFields.end()) {
    auto itCompact = std::find(requestedVolumeFields.begin(), requestedVolumeFields.end(), "COMPACT");
    if (itCompact == requestedVolumeFields.end()) {
      requestedVolumeFields.emplace_back("SOLUTION");
      nRequestedVolumeFields++;
    }
  }

  std::vector<bool> foundField(nRequestedVolumeFields, false);
  vector<string> fieldsToRemove;

  /*--- Loop through all fields defined in the corresponding SetVolumeOutputFields().
   * If it is also defined in the config (either as part of a group or a single field), the field
   * object gets an offset so that we know where to find the data in the Local_Data() array.
   * Note that the default offset is -1. An index !=-1 defines this field as part of the output. ---*/

  unsigned short nVolumeFields = 0, nVolumeFieldsCompact = 0;

  for (size_t iFieldOutput = 0; iFieldOutput < volumeOutputList.size(); iFieldOutput++) {
    const string& fieldReference = volumeOutputList[iFieldOutput];
    const auto it = volumeOutputMap.find(fieldReference);
    if (it != volumeOutputMap.end()) {
      VolumeOutputField& field = it->second;

      /*--- Loop through the minimum required fields for restarts. ---*/

      for (const auto& requiredField : restartVolumeFields) {
        if ((requiredField == field.outputGroup || requiredField == fieldReference) && field.offsetCompact == -1) {
          field.offsetCompact = nVolumeFieldsCompact++;
          requiredVolumeFieldNames.push_back(field.fieldName);
        }
      }

      /*--- Loop through all fields specified in the config. ---*/

      for (size_t iReqField = 0; iReqField < nRequestedVolumeFields; iReqField++) {
        const auto& requestedField = requestedVolumeFields[iReqField];

        if ((requestedField == field.outputGroup || requestedField == fieldReference) && field.offset == -1) {
          field.offset = nVolumeFields++;
          volumeFieldNames.push_back(field.fieldName);
          foundField[iReqField] = true;
        }
      }
    }
  }

  for (size_t iReqField = 0; iReqField < nRequestedVolumeFields; iReqField++) {
    if (!foundField[iReqField]) {
      fieldsToRemove.push_back(requestedVolumeFields[iReqField]);
    }
  }

  /*--- Remove fields which are not defined --- */

  for (size_t iReqField = 0; iReqField < fieldsToRemove.size(); iReqField++) {
    if (rank == MASTER_NODE) {
      if (iReqField == 0) {
        cout << "  Info: Ignoring the following volume output fields/groups:" << endl;
        cout << "  ";
      }
      cout << fieldsToRemove[iReqField];
      if (iReqField != fieldsToRemove.size() - 1) {
        cout << ", ";
      } else {
        cout << endl;
      }
    }
    requestedVolumeFields.erase(
        std::find(requestedVolumeFields.begin(), requestedVolumeFields.end(), fieldsToRemove[iReqField]));
  }

  nRequestedVolumeFields = requestedVolumeFields.size();

  if (rank == MASTER_NODE) {
    cout << "Volume output fields: ";
    for (unsigned short iReqField = 0; iReqField < nRequestedVolumeFields; iReqField++) {
      cout << requestedVolumeFields[iReqField];
      if (iReqField != nRequestedVolumeFields - 1) cout << ", ";
    }
    cout << endl;
  }
}

void COutput::LoadDataIntoSorter(CConfig* config, CGeometry* geometry, CSolver** solver) {
  unsigned short iMarker = 0;
  unsigned long iPoint = 0, jPoint = 0;
  unsigned long iVertex = 0;

  /*--- Reset the offset cache and index --- */
  cachePosition = 0;
  fieldIndexCache.clear();
  fieldIndexCacheCompact.clear();
  curGetFieldIndex = 0;
  fieldGetIndexCache.clear();

  if (femOutput) {
    /*--- Create an object of the class CMeshFEM_DG and retrieve the necessary
     geometrical information for the FEM DG solver. ---*/

    auto* dgGeometry = dynamic_cast<CMeshFEMDG*>(geometry);

    unsigned long nVolElemOwned = dgGeometry->GetNVolElemOwned();

    CVolumeElementFEM* volElem = dgGeometry->GetVolElem();

    /*--- Access the solution by looping over the owned volume elements. ---*/

    for (unsigned long l = 0; l < nVolElemOwned; ++l) {
      for (unsigned short j = 0; j < volElem[l].nDOFsSol; ++j) {
        buildFieldIndexCache = fieldIndexCache.empty();
        LoadVolumeDataFEM(config, geometry, solver, l, jPoint, j);
        jPoint++;
      }
    }

  } else {
    for (iPoint = 0; iPoint < geometry->GetnPointDomain(); iPoint++) {
      buildFieldIndexCache = fieldIndexCache.empty();
      LoadVolumeData(config, geometry, solver, iPoint);
    }

    /*--- Reset the offset cache and index --- */
    cachePosition = 0;
    fieldIndexCache.clear();
    fieldIndexCacheCompact.clear();
    curGetFieldIndex = 0;
    fieldGetIndexCache.clear();

    for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      /*--- We only want to have surface values on solid walls ---*/

      if (config->GetSolidWall(iMarker)) {
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          /*--- Load the surface data into the data sorter. --- */

          if (geometry->nodes->GetDomain(iPoint)) {
            buildFieldIndexCache = fieldIndexCache.empty();
            LoadSurfaceData(config, geometry, solver, iPoint, iMarker, iVertex);
          }
        }
      }
    }
  }
}

void COutput::SetVolumeOutputValue(const string& name, unsigned long iPoint, su2double value) {
  if (buildFieldIndexCache) {
    /*--- Build up the offset cache to speed up subsequent
     * calls of this routine since the order of calls is
     * the same for every value of iPoint. ---*/

    const auto it = volumeOutputMap.find(name);
    if (it != volumeOutputMap.end()) {
      const short offset = it->second.offset;
      fieldIndexCache.push_back(offset);
      if (offset != -1) {
        volumeDataSorter->SetUnsortedData(iPoint, offset, value);
      }
      /*--- Note that the compact fields are a subset of the full fields. ---*/
      const short offsetCompact = it->second.offsetCompact;
      fieldIndexCacheCompact.push_back(offsetCompact);
      if (volumeDataSorterCompact != nullptr && offsetCompact != -1) {
        volumeDataSorterCompact->SetUnsortedData(iPoint, offsetCompact, value);
      }
    } else {
      SU2_MPI::Error("Cannot find output field with name " + name, CURRENT_FUNCTION);
    }
  } else {
    /*--- Use the offset caches for the access. ---*/
    const short offset = fieldIndexCache[cachePosition];
    const short offsetCompact = fieldIndexCacheCompact[cachePosition++];
    if (cachePosition == fieldIndexCache.size()) {
      cachePosition = 0;
    }
    if (offset != -1) {
      volumeDataSorter->SetUnsortedData(iPoint, offset, value);
    }
    if (volumeDataSorterCompact != nullptr && offsetCompact != -1) {
      volumeDataSorterCompact->SetUnsortedData(iPoint, offsetCompact, value);
    }
  }
}

su2double COutput::GetVolumeOutputValue(const string& name, unsigned long iPoint) {
  if (buildFieldIndexCache) {
    /*--- Build up the offset cache to speed up subsequent
     * calls of this routine since the order of calls is
     * the same for every value of iPoint. ---*/

    const auto it = volumeOutputMap.find(name);
    if (it != volumeOutputMap.end()) {
      const short offset = it->second.offset;
      fieldGetIndexCache.push_back(offset);
      if (offset != -1) {
        return volumeDataSorter->GetUnsortedData(iPoint, offset);
      }
    } else {
      SU2_MPI::Error("Cannot find output field with name " + name, CURRENT_FUNCTION);
    }
  } else {
    /*--- Use the offset cache for the access, ---*/

    const short offset = fieldGetIndexCache[curGetFieldIndex++];

    if (curGetFieldIndex == fieldGetIndexCache.size()) {
      curGetFieldIndex = 0;
    }
    if (offset != -1) {
      return volumeDataSorter->GetUnsortedData(iPoint, offset);
    }
  }
  return 0.0;
}

void COutput::SetAvgVolumeOutputValue(const string& name, unsigned long iPoint, su2double value) {
  const su2double scaling = 1.0 / su2double(curAbsTimeIter + 1);

  if (buildFieldIndexCache) {
    /*--- Build up the offset cache to speed up subsequent
     * calls of this routine since the order of calls is
     * the same for every value of iPoint. ---*/

    const auto it = volumeOutputMap.find(name);
    if (it != volumeOutputMap.end()) {
      const short offset = it->second.offset;
      fieldIndexCache.push_back(offset);
      /*--- This function is used for time-averaged fields and we know
       * those are not part of the compact restart fields. ---*/
      fieldIndexCacheCompact.push_back(-1);
      if (offset != -1) {
        const su2double oldValue = volumeDataSorter->GetUnsortedData(iPoint, offset);
        const su2double newValue = value * scaling + oldValue * (1.0 - scaling);

        volumeDataSorter->SetUnsortedData(iPoint, offset, newValue);
      }
    } else {
      SU2_MPI::Error("Cannot find output field with name " + name, CURRENT_FUNCTION);
    }
  } else {
    /*--- Use the offset cache for the access ---*/

    const short offset = fieldIndexCache[cachePosition++];
    if (offset != -1) {
      const su2double oldValue = volumeDataSorter->GetUnsortedData(iPoint, offset);
      const su2double newValue = value * scaling + oldValue * (1.0 - scaling);

      volumeDataSorter->SetUnsortedData(iPoint, offset, newValue);
    }
    if (cachePosition == fieldIndexCache.size()) {
      cachePosition = 0;
    }
  }
}

void COutput::PostprocessHistoryData(CConfig* config) {
  map<string, pair<su2double, int>> capAverage;
  map<string, int> capCount;

  for (unsigned short iField = 0; iField < historyOutputList.size(); iField++) {
    const string& fieldIdentifier = historyOutputList[iField];
    const HistoryOutputField& currentField = historyOutputMap.at(fieldIdentifier);
    if (currentField.fieldType == HistoryFieldType::RESIDUAL) {
      if (SetInitResiduals(config) || (currentField.value > initialResiduals[fieldIdentifier])) {
        initialResiduals[fieldIdentifier] = currentField.value;
      }
      SetHistoryOutputValue("REL_" + fieldIdentifier, currentField.value - initialResiduals[fieldIdentifier]);

      capAverage[currentField.outputGroup].first += currentField.value;
      capAverage[currentField.outputGroup].second++;
    }

    if (currentField.fieldType == HistoryFieldType::COEFFICIENT) {
      if (config->GetTimeDomain()) {
        auto it = windowedTimeAverages.find(fieldIdentifier);
        if (it == windowedTimeAverages.end()) {
          it = windowedTimeAverages.insert({fieldIdentifier, CWindowedAverage(config->GetKindWindow())}).first;
        }
        auto& timeAverage = it->second;
        timeAverage.AddValue(currentField.value, config->GetTimeIter(),
                             config->GetStartWindowIteration());  // Collecting Values for Windowing
        SetHistoryOutputValue("TAVG_" + fieldIdentifier, timeAverage.GetVal());
        if (config->GetDirectDiff() != NO_DERIVATIVE) {
          SetHistoryOutputValue("D_TAVG_" + fieldIdentifier, SU2_TYPE::GetDerivative(timeAverage.GetVal()));
        }
      }
      if (config->GetDirectDiff() != NO_DERIVATIVE) {
        SetHistoryOutputValue("D_" + fieldIdentifier, SU2_TYPE::GetDerivative(currentField.value));
      }
    }
  }

  auto it = capAverage.begin();
  for (it = capAverage.begin(); it != capAverage.end(); it++) {
    const su2double& value = it->second.first;
    const int& count = it->second.second;
    const su2double average = value / count;
    if (historyOutputMap.count("AVG_" + it->first) > 0) SetHistoryOutputValue("AVG_" + it->first, average);
  }
}

void COutput::PostprocessHistoryFields(CConfig* config) {
  map<string, bool> average;
  map<string, string> averageGroupName = {{"BGS_RES", "bgs"}, {"RMS_RES", "rms"}, {"MAX_RES", "max"}};

  for (unsigned short iField = 0; iField < historyOutputList.size(); iField++) {
    const string& fieldIdentifier = historyOutputList[iField];
    const HistoryOutputField& currentField = historyOutputMap.at(fieldIdentifier);
    if (currentField.fieldType == HistoryFieldType::RESIDUAL) {
      AddHistoryOutput("REL_" + fieldIdentifier, "rel" + currentField.fieldName, currentField.screenFormat,
                       "REL_" + currentField.outputGroup, "Relative residual.", HistoryFieldType::AUTO_RESIDUAL);
      average[currentField.outputGroup] = true;
    }
  }

  auto it = average.begin();
  for (it = average.begin(); it != average.end(); it++) {
    if (averageGroupName.count(it->first) > 0) {
      AddHistoryOutput("AVG_" + it->first, "avg[" + averageGroupName[it->first] + "]", ScreenOutputFormat::FIXED,
                       "AVG_" + it->first, "Average residual over all solution variables.",
                       HistoryFieldType::AUTO_RESIDUAL);
    }
  }

  if (config->GetTimeDomain()) {
    for (unsigned short iField = 0; iField < historyOutputList.size(); iField++) {
      const string& fieldIdentifier = historyOutputList[iField];
      const HistoryOutputField& currentField = historyOutputMap.at(fieldIdentifier);
      if (currentField.fieldType == HistoryFieldType::COEFFICIENT) {
        AddHistoryOutput("TAVG_" + fieldIdentifier, "tavg[" + currentField.fieldName + "]", currentField.screenFormat,
                         "TAVG_" + currentField.outputGroup, "Time averaged values.",
                         HistoryFieldType::AUTO_COEFFICIENT);
      }
    }
  }

  if (config->GetDirectDiff()) {
    for (unsigned short iField = 0; iField < historyOutputList.size(); iField++) {
      const string& fieldIdentifier = historyOutputList[iField];
      const HistoryOutputField& currentField = historyOutputMap.at(fieldIdentifier);
      if (currentField.fieldType == HistoryFieldType::COEFFICIENT) {
        AddHistoryOutput("D_" + fieldIdentifier, "d[" + currentField.fieldName + "]", currentField.screenFormat,
                         "D_" + currentField.outputGroup, "Derivative value (DIRECT_DIFF=YES)",
                         HistoryFieldType::AUTO_COEFFICIENT);
      }
    }
  }

  if (config->GetTimeDomain() && config->GetDirectDiff()) {
    for (unsigned short iField = 0; iField < historyOutputList.size(); iField++) {
      const string& fieldIdentifier = historyOutputList[iField];
      const HistoryOutputField& currentField = historyOutputMap.at(fieldIdentifier);
      if (currentField.fieldType == HistoryFieldType::COEFFICIENT) {
        AddHistoryOutput("D_TAVG_" + fieldIdentifier, "dtavg[" + currentField.fieldName + "]",
                         currentField.screenFormat, "D_TAVG_" + currentField.outputGroup,
                         "Derivative of the time averaged value (DIRECT_DIFF=YES)", HistoryFieldType::AUTO_COEFFICIENT);
      }
    }
  }

  for (unsigned short iFieldConv = 0; iFieldConv < convFields.size(); iFieldConv++) {
    const string& convField = convFields[iFieldConv];
    if (historyOutputMap.count(convField) > 0) {
      if (historyOutputMap[convField].fieldType == HistoryFieldType::COEFFICIENT) {
        AddHistoryOutput("CAUCHY_" + convField, "Cauchy[" + historyOutputMap.at(convField).fieldName + "]",
                         ScreenOutputFormat::SCIENTIFIC, "CAUCHY",
                         "Cauchy residual value of field set with CONV_FIELD.", HistoryFieldType::AUTO_COEFFICIENT);
      }
    }
  }
  for (unsigned short iFieldConv = 0; iFieldConv < wndConvFields.size(); iFieldConv++) {
    const string& wndConvField = wndConvFields[iFieldConv];
    if (historyOutputMap.count(wndConvField) > 0) {
      AddHistoryOutput("CAUCHY_" + wndConvField, "Cauchy[" + historyOutputMap[wndConvField].fieldName + "]",
                       ScreenOutputFormat::SCIENTIFIC, "CAUCHY",
                       "Cauchy residual value of field set with WND_CONV_FIELD.", HistoryFieldType::AUTO_COEFFICIENT);
    }
  }
}

bool COutput::WriteScreenHeader(const CConfig* config) {
  unsigned long restartIter = 0;

  if (config->GetRestart() && config->GetTimeDomain()) {
    restartIter = config->GetRestartIter();
  }

  unsigned long screenWrtFreqInner = config->GetScreenWrtFreq(2);
  unsigned long screenWrtFreqOuter = config->GetScreenWrtFreq(1);
  unsigned long screenWrtFreqTime = config->GetScreenWrtFreq(0);

  /*--- Header is always disabled for multizone problems unless explicitely requested --- */

  if (config->GetMultizoneProblem() && !config->GetWrtZoneConv()) {
    return false;
  }

  /*--- Always print header if it is forced ---*/

  if (headerNeeded) {
    headerNeeded = false;
    return true;
  }

  /* --- Always print header in the first iteration --- */

  if ((curInnerIter == 0) && (curOuterIter == 0) && (curTimeIter == restartIter)) {
    return true;
  }

  if (!PrintOutput(curTimeIter, screenWrtFreqTime) && !(curTimeIter == config->GetnTimeIter() - 1)) {
    return false;
  }

  /*--- If there is no inner or outer iteration, don't print header ---*/
  if (screenWrtFreqOuter == 0 && screenWrtFreqInner == 0) {
    return false;
  }

  /*--- Print header if we are at the first inner iteration ---*/

  if (curInnerIter == 0) {
    return true;
  }

  return false;
}

bool COutput::WriteScreenOutput(const CConfig* config) {
  unsigned long screenWrtFreqInner = config->GetScreenWrtFreq(2);
  unsigned long screenWrtFreqOuter = config->GetScreenWrtFreq(1);
  unsigned long screenWrtFreqTime = config->GetScreenWrtFreq(0);

  if (config->GetMultizoneProblem() && !config->GetWrtZoneConv()) {
    return false;
  }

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

  if (!PrintOutput(curInnerIter, screenWrtFreqInner) && !(curInnerIter == config->GetnInnerIter() - 1)) {
    return false;
  }

  return true;
}

bool COutput::WriteHistoryFileOutput(const CConfig* config) {
  unsigned long historyWrtFreqInner = config->GetHistoryWrtFreq(2);
  unsigned long historyWrtFreqOuter = config->GetHistoryWrtFreq(1);
  unsigned long historyWrtFreqTime = config->GetHistoryWrtFreq(0);

  if (config->GetMultizoneProblem() && !config->GetWrtZoneHist()) {
    return false;
  }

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

  if (!PrintOutput(curInnerIter, historyWrtFreqInner) && !(curInnerIter == config->GetnInnerIter() - 1)) {
    return false;
  }

  return true;
}

bool COutput::WriteVolumeOutput(CConfig* config, unsigned long iter, bool forceWriting, unsigned short iFile) {
  if (config->GetTimeDomain()) {
    return ((iter % config->GetVolumeOutputFrequency(iFile) == 0)) || forceWriting;
  }
  return ((iter > 0) && (iter % config->GetVolumeOutputFrequency(iFile) == 0)) || forceWriting;
}

void COutput::SetCommonHistoryFields() {
  /// BEGIN_GROUP: ITERATION, DESCRIPTION: Iteration identifier.
  /// DESCRIPTION: The time iteration index.
  AddHistoryOutput("TIME_ITER", "Time_Iter", ScreenOutputFormat::INTEGER, "ITER", "Time iteration index");
  /// DESCRIPTION: The outer iteration index.
  AddHistoryOutput("OUTER_ITER", "Outer_Iter", ScreenOutputFormat::INTEGER, "ITER", "Outer iteration index");
  /// DESCRIPTION: The inner iteration index.
  AddHistoryOutput("INNER_ITER", "Inner_Iter", ScreenOutputFormat::INTEGER, "ITER", "Inner iteration index");
  /// END_GROUP

  /// BEGIN_GROUP: TIME_DOMAIN, DESCRIPTION: Time integration information
  /// Description: The current time
  AddHistoryOutput("CUR_TIME", "Cur_Time", ScreenOutputFormat::SCIENTIFIC, "TIME_DOMAIN", "Current physical time (s)");
  /// Description: The current time step
  AddHistoryOutput("TIME_STEP", "Time_Step", ScreenOutputFormat::SCIENTIFIC, "TIME_DOMAIN", "Current time step (s)");

  /// BEGIN_GROUP: WALL_TIME, DESCRIPTION: Wall-clock timing information.
  /// DESCRIPTION: The current iteration wall-clock time.
  AddHistoryOutput("ITER_TIME", "Time(sec)", ScreenOutputFormat::FIXED, "WALL_TIME", "Time per iteration (s)");
  /// DESCRIPTION: Currently used wall-clock time.
  AddHistoryOutput("WALL_TIME", "Time(sec)", ScreenOutputFormat::SCIENTIFIC, "WALL_TIME",
                   "Average wall-clock time since the start of inner iterations.");
  /// END_GROUP

  AddHistoryOutput("NONPHYSICAL_POINTS", "Nonphysical_Points", ScreenOutputFormat::INTEGER, "NONPHYSICAL_POINTS",
                   "The number of non-physical points in the solution");
}

void COutput::RequestCommonHistory(bool dynamic) {
  requestedHistoryFields.emplace_back("ITER");
  if (dynamic) requestedHistoryFields.emplace_back("CUR_TIME");
  requestedHistoryFields.emplace_back("RMS_RES");
}

void COutput::SetCustomOutputs(const CConfig* config) {
  const auto& inputString = config->GetCustomOutputs();
  if (inputString.empty()) return;

  /*--- Split the different functions. ---*/

  auto debugPrint = [](const std::string& str) {
#ifndef NDEBUG
    std::cout << str << std::endl;
#endif
  };
  debugPrint(inputString);

  const std::map<std::string, OperationType> opMap = {
      {"Macro", OperationType::MACRO},
      {"Function", OperationType::FUNCTION},
      {"AreaAvg", OperationType::AREA_AVG},
      {"AreaInt", OperationType::AREA_INT},
      {"MassFlowAvg", OperationType::MASSFLOW_AVG},
      {"MassFlowInt", OperationType::MASSFLOW_INT},
      {"Probe", OperationType::PROBE},
  };
  std::stringstream knownOps;
  for (const auto& item : opMap) knownOps << item.first << ", ";

  /*--- Split the input string into functions delimited by ";". ---*/
  std::vector<std::string> functions;

  const auto last = inputString.end();
  for (auto it = inputString.begin(); it != last;) {
    /*--- Find the start of the function name. ---*/
    while (it != last && (*it == ' ' || *it == ';')) ++it;
    if (it == last) break;

    /*--- Find the end of the function. ---*/
    const auto start = it;
    while (it != last && *it != ';') ++it;

    functions.emplace_back(start, it);
  }

  /*--- Process each function. ---*/
  size_t iFunc = 0;
  for (const auto& functionString : functions) {
    ++iFunc;
    debugPrint(functionString);
    const auto last = functionString.end();
    for (auto it = functionString.begin(); it != last;) {
      /*--- Find the end of the function name. ---*/
      auto start = it;
      while (it != last && *it != ' ' && *it != ':') ++it;
      auto name = std::string(start, it);
      debugPrint(name);

      /*--- Find the start and end of the operation type. ---*/
      while (it != last && (*it == ' ' || *it == ':')) ++it;
      start = it;
      while (it != last && *it != ' ' && *it != '{') ++it;
      const auto opType = std::string(start, it);
      debugPrint(opType);

      auto item = opMap.find(opType);
      if (item == opMap.end()) {
        SU2_MPI::Error("Invalid operation type '" + opType + "', must be one of: " + knownOps.str(), CURRENT_FUNCTION);
      }
      const auto type = item->second;

      /*--- Find the user expression. ---*/
      while (it != last && (*it == ' ' || *it == '{')) ++it;
      start = it;
      while (it != last && *it != '}') ++it;
      auto func = std::string(start, it);
      debugPrint(func);

      if (type == OperationType::MACRO) {
        /*--- Replace the expression in downstream functions, do not create a custom output for it. ---*/
        const auto key = '$' + name;
        for (auto i = iFunc; i < functions.size(); ++i) {
          size_t pos = 0;
          while ((pos = functions[i].find(key)) != std::string::npos) {
            functions[i].replace(pos, key.length(), func);
            debugPrint(functions[i]);
          }
        }
        break;
      }

      customOutputs.emplace_back();
      auto& output = customOutputs.back();

      output.name = std::move(name);
      output.type = type;
      output.func = std::move(func);
      output.expression = mel::Parse<passivedouble>(output.func, output.varSymbols);
#ifndef NDEBUG
      mel::Print(output.expression, output.varSymbols, std::cout);
#endif

      if (type == OperationType::FUNCTION) {
        AddHistoryOutput(output.name, output.name, ScreenOutputFormat::SCIENTIFIC, "CUSTOM", "Custom output",
                         HistoryFieldType::COEFFICIENT);
        break;
      }

      /*--- Find the marker names. ---*/
      while (it != last && (*it == ' ' || *it == '}' || *it == '[')) ++it;
      while (it != last && *it != ']') {
        start = it;
        while (it != last && *it != ' ' && *it != ',' && *it != ']') ++it;
        output.markers.emplace_back(start, it);
        debugPrint(output.markers.back());

        while (it != last && (*it == ' ' || *it == ',')) ++it;
      }
      /*--- Skip the terminating "]". ---*/
      if (it != last) ++it;

      AddHistoryOutput(output.name, output.name, ScreenOutputFormat::SCIENTIFIC, "CUSTOM", "Custom output",
                       HistoryFieldType::COEFFICIENT);
    }
  }
}

void COutput::ComputeSimpleCustomOutputs(const CConfig* config) {
  const bool adjoint = config->GetDiscreteAdjoint();

  for (auto& output : customOutputs) {
    if (output.type != OperationType::FUNCTION) {
      if (adjoint) continue;
      SU2_MPI::Error("The current solver can only use 'Function' custom outputs.", CURRENT_FUNCTION);
    }

    if (output.varIndices.empty()) {
      output.varIndices.reserve(output.varSymbols.size());
      output.otherOutputs.reserve(output.varSymbols.size());

      for (const auto& var : output.varSymbols) {
        output.varIndices.push_back(output.varIndices.size());
        output.otherOutputs.push_back(GetPtrToHistoryOutput(var));
        if (output.otherOutputs.back() == nullptr) {
          if (!adjoint) {
            // In primal mode all functions must be valid.
            SU2_MPI::Error("Invalid history output (" + var + ") used in function " + output.name, CURRENT_FUNCTION);
          } else {
            if (rank == MASTER_NODE) {
              std::cout << "Info: Ignoring function " + output.name +
                               " because it may be used by the primal/adjoint "
                               "solver.\n      If the function is ignored twice it is invalid."
                        << std::endl;
            }
            output.skip = true;
            break;
          }
        }
      }
    }
    if (output.skip) continue;

    auto functor = [&](unsigned long i) { return *output.otherOutputs[i]; };
    SetHistoryOutputValue(output.name, output.Eval(functor));
  }
}

void COutput::LoadCommonHistoryData(const CConfig* config) {
  SetHistoryOutputValue("TIME_STEP", config->GetDeltaUnstTimeND() * config->GetTimeRef());

  /*--- Update the current time only if the time iteration has changed ---*/

  if (SU2_TYPE::Int(GetHistoryFieldValue("TIME_ITER")) != static_cast<int>(curTimeIter)) {
    SetHistoryOutputValue("CUR_TIME", GetHistoryFieldValue("CUR_TIME") + GetHistoryFieldValue("TIME_STEP"));
  }

  SetHistoryOutputValue("TIME_ITER", curTimeIter);
  SetHistoryOutputValue("INNER_ITER", curInnerIter);
  SetHistoryOutputValue("OUTER_ITER", curOuterIter);

  su2double stopTime, usedTime, iterTime;

  stopTime = SU2_MPI::Wtime();

  usedTime = (stopTime - config->GetStartTime()) / (curInnerIter + 1);

  if (curInnerIter == 0) {
    iterTime = stopTime - config->GetStartTime();  // First iteration measured from start
  } else {
    iterTime = stopTime - prevStopTime;
  }
  prevStopTime = stopTime;

  SetHistoryOutputValue("WALL_TIME", usedTime);
  SetHistoryOutputValue("ITER_TIME", iterTime);

  SetHistoryOutputValue("NONPHYSICAL_POINTS", config->GetNonphysicalPoints());
}

void COutput::PrintHistoryFields() const {
  if (rank != MASTER_NODE) return;

  PrintingToolbox::CTablePrinter historyFieldTable(&std::cout);

  size_t nameSize = 0, groupSize = 0, descrSize = 0;

  for (int perSurf = 0; perSurf < 2; ++perSurf) {
    const auto& outputList = perSurf ? historyOutputPerSurfaceList : historyOutputList;

    for (const auto& outputName : outputList) {
      const HistoryOutputField* field = nullptr;
      if (!perSurf) {
        field = &historyOutputMap.at(outputName);
      } else {
        field = historyOutputPerSurfaceMap.at(outputName).data();
      }
      if (perSurf || !field->description.empty()) {
        nameSize = std::max(nameSize, outputName.size());
        groupSize = std::max(groupSize, field->outputGroup.size());
        descrSize = std::max(descrSize, field->description.size());
      }
    }
  }

  cout << "Available screen/history output fields for the current configuration in " << multiZoneHeaderString << ":\n";

  historyFieldTable.AddColumn("Name", nameSize);
  historyFieldTable.AddColumn("Group Name", groupSize);
  historyFieldTable.AddColumn("Type", 5);
  historyFieldTable.AddColumn("Description", descrSize);
  historyFieldTable.SetAlign(PrintingToolbox::CTablePrinter::LEFT);

  historyFieldTable.PrintHeader();
  string type;

  for (int perSurf = 0; perSurf < 2; ++perSurf) {
    const auto& outputList = perSurf ? historyOutputPerSurfaceList : historyOutputList;

    for (const auto& outputName : outputList) {
      const HistoryOutputField* field = nullptr;
      if (!perSurf) {
        field = &historyOutputMap.at(outputName);
      } else {
        field = historyOutputPerSurfaceMap.at(outputName).data();
      }

      if (!perSurf && field->description.empty()) continue;

      if (field->fieldType == HistoryFieldType::DEFAULT || field->fieldType == HistoryFieldType::COEFFICIENT ||
          field->fieldType == HistoryFieldType::RESIDUAL) {
        switch (field->fieldType) {
          case HistoryFieldType::COEFFICIENT:
            type = "C";
            break;
          case HistoryFieldType::RESIDUAL:
            type = "R";
            break;
          default:
            type = "D";
            break;
        }
        historyFieldTable << outputName << field->outputGroup << type << field->description;
      }
    }
  }

  historyFieldTable.PrintFooter();

  cout << "Type legend: Default (D), Residual (R), Coefficient (C)\n";
  cout << "Generated screen/history fields (only first field of every group is shown):\n";

  PrintingToolbox::CTablePrinter modifierTable(&std::cout);

  modifierTable.AddColumn("Name", nameSize);
  modifierTable.AddColumn("Group Name", groupSize);
  modifierTable.AddColumn("Type", 5);
  modifierTable.AddColumn("Description", descrSize);
  modifierTable.SetAlign(PrintingToolbox::CTablePrinter::LEFT);
  modifierTable.PrintHeader();

  std::map<string, bool> groupVisited;

  for (unsigned short iField = 0; iField < historyOutputList.size(); iField++) {
    const auto& field = historyOutputMap.at(historyOutputList[iField]);

    if ((field.fieldType == HistoryFieldType::AUTO_COEFFICIENT || field.fieldType == HistoryFieldType::AUTO_RESIDUAL) &&
        (groupVisited.count(field.outputGroup) == 0)) {
      switch (field.fieldType) {
        case HistoryFieldType::AUTO_COEFFICIENT:
          type = "AC";
          break;
        case HistoryFieldType::AUTO_RESIDUAL:
          type = "AR";
          break;
        default:
          type = "AD";
          break;
      }

      if (!field.description.empty())
        modifierTable << historyOutputList[iField] << field.outputGroup << type << field.description;

      groupVisited[field.outputGroup] = true;
    }
  }

  modifierTable.PrintFooter();
}

void COutput::PrintVolumeFields() {
  if (rank == MASTER_NODE) {
    PrintingToolbox::CTablePrinter volumeFieldTable(&std::cout);

    unsigned short nameSize = 0, groupSize = 0, descrSize = 0;

    for (unsigned short iField = 0; iField < volumeOutputList.size(); iField++) {
      VolumeOutputField& field = volumeOutputMap.at(volumeOutputList[iField]);

      if (!field.description.empty()) {
        if (volumeOutputList[iField].size() > nameSize) {
          nameSize = volumeOutputList[iField].size();
        }
        if (field.outputGroup.size() > groupSize) {
          groupSize = field.outputGroup.size();
        }
        if (field.description.size() > descrSize) {
          descrSize = field.description.size();
        }
      }
    }

    cout << "Available volume output fields for the current configuration in " << multiZoneHeaderString << ":" << endl;
    cout << "Note: COORDINATES are always included, and so is SOLUTION unless you add the keyword COMPACT to the list "
            "of fields."
         << endl;
    volumeFieldTable.AddColumn("Name", nameSize);
    volumeFieldTable.AddColumn("Group Name", groupSize);
    volumeFieldTable.AddColumn("Description", descrSize);
    volumeFieldTable.SetAlign(PrintingToolbox::CTablePrinter::LEFT);

    volumeFieldTable.PrintHeader();

    for (unsigned short iField = 0; iField < volumeOutputList.size(); iField++) {
      VolumeOutputField& field = volumeOutputMap.at(volumeOutputList[iField]);

      if (!field.description.empty())
        volumeFieldTable << volumeOutputList[iField] << field.outputGroup << field.description;
    }

    volumeFieldTable.PrintFooter();
  }
}
